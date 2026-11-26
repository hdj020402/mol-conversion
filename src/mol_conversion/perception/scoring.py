"""Vectorised scoring for perception states.

Per-molecule arrays are precompiled once; scoring a state is a handful
of numpy operations. Lower score is better. The scoring-term structure
(penalty terms, weights, the polar-bond fold) borrows from xyzgraph
(https://github.com/aligfellow/xyzgraph, MIT); deviations are recorded
in docs/perception-notes.md.

Terms (weight, per-unit semantics):

=========================  ========  =====================================
violation                    1000    legality-gate breaches, squared per
                                     unit (see _violation_units)
formal_charge                 10     per-atom charge penalty
                                     (shape-configurable)
charged_atoms                 10     charged-site count (bonded
                                     opposite-sign pairs fold to one
                                     polar bond)
electronegativity              2     charge on the wrong element
valence_error                  6     cubic distance to the nearest
                                     reachable valence
radical                        2     ceil(rad/2) per atom
=========================  ========  =====================================

Legality gates (scored as violation units, never exceptions — the
least-bad state is always returnable):
(1) valence cap ``bond_order_sum + rad <= cap`` (periods 1-2);
(2) atom electron-ledger parity ``rad ≡ VE - q - BO (mod 2)``;
(3) ledger non-negativity ``VE - q - BO >= rad``;
(4) total charge equals the target when one is given;
(5) total radicals >= multiplicity - 1 when one is given.
"""

from __future__ import annotations

import numpy as np

from . import tables
from .config import ScoringConfig
from .state import MoleculeFacts, PerceptionState


def _polar_pairs(q: np.ndarray, edge_u: np.ndarray, edge_v: np.ndarray) -> int:
    """Bonded opposite-sign charge pairs (each folds two charged sites
    into one polar bond; reference: xyzgraph scoring_arrays.py)."""
    charged = q != 0
    return int(
        np.count_nonzero(
            charged[edge_u] & charged[edge_v] & (q[edge_u] * q[edge_v] < 0)
        )
    )


class Scorer:
    """Precompiled vectorised scorer for one molecule."""

    def __init__(self, facts: MoleculeFacts, cfg: ScoringConfig) -> None:
        self.facts = facts
        self.cfg = cfg
        n = facts.n_atoms
        e = facts.n_bonds

        self.ve = facts.valence_electrons.astype(np.int64)
        self.chi = np.where(
            np.isnan(facts.electronegativity), 0.0, facts.electronegativity
        )

        self.edge_u = facts.edges[:, 0].astype(np.int64)
        self.edge_v = facts.edges[:, 1].astype(np.int64)

        self.shells = facts.shells

        self.typical = [
            tables.typical_valences(int(v), int(sh))
            for v, sh in zip(facts.valence_electrons, facts.shells)
        ]

        self.chi_lo = cfg.chi_lo
        self.chi_hi = cfg.chi_hi

        self.charge_target = facts.charge

        self.min_total_rad = (
            facts.multiplicity - 1 if facts.multiplicity is not None else 0
        )

        self.n = n
        self.e = e

        self._charge_shape = cfg.charge_penalty_shape

    # ------------------------------------------------------------------
    # charge penalty shape
    # ------------------------------------------------------------------

    def _charge_penalty(self, q: np.ndarray) -> np.ndarray:
        """Per-atom formal charge penalty (before weight)."""
        a = np.abs(q)
        if self._charge_shape == "quadratic":
            return q * q
        if self._charge_shape == "linear":
            return a
        # hybrid: quadratic above 1, linear below
        return np.maximum(q * q, a)

    # ------------------------------------------------------------------
    # legality gates (violation units)
    # ------------------------------------------------------------------

    def _violation_units(self, state: PerceptionState) -> tuple[np.ndarray, np.ndarray]:
        """Return (per-atom violation units, charge_impossible_units).

        Violation units combine the valence cap, ledger parity, ledger
        non-negativity, total-charge and multiplicity constraints, each
        in integer units of severity.
        """
        bo = state.bond_orders
        q = state.charges
        rad = state.radicals

        # per-atom bond order sum
        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)

        # Gate 1: valence cap
        cap = tables.valence_cap(self.ve, self.shells, q)
        total_valence = bo_sum + rad
        cap_units = np.maximum(total_valence - cap, 0)

        # Gate 2+3: electron ledger. nb_total = VE - q - bo_sum.
        nb_total = self.ve - q - bo_sum
        # parity: rad ≡ nb_total (mod 2)
        parity_units = (rad - nb_total) % 2  # 0 or 1 per atom
        # non-negativity: nb_total >= rad
        neg_units = np.maximum(rad - nb_total, 0)

        atom_units = cap_units + parity_units + neg_units

        # total-charge gate (perceive() raises if the final state misses it)
        charge_units = np.int64(0)
        if self.charge_target is not None:
            charge_units = abs(int(q.sum()) - self.charge_target)

        # Multiplicity lower bound: total rad >= mult - 1
        mult_units = max(0, self.min_total_rad - int(rad.sum()))

        return atom_units, charge_units + mult_units

    # ------------------------------------------------------------------
    # effective valence reference (charge-aware)
    # ------------------------------------------------------------------

    def _eff_valences(self, i: int, qi: int) -> list[int]:
        """Typical valences at the atom's current charge: the neutral
        ladder filtered by the charge-aware cap, plus the cap itself
        (the cap is a legal valence at that charge — oxonium O+ holds
        3 bonds, carbanion C- holds 3)."""
        cap = int(tables.valence_cap(self.ve[i], self.shells[i], qi))
        return sorted({a for a in self.typical[i] if a <= cap} | {cap})

    # ------------------------------------------------------------------
    # main entry
    # ------------------------------------------------------------------

    def score(self, state: PerceptionState) -> float:
        """Total score of a state (lower is better)."""
        cfg = self.cfg
        q = state.charges
        rad = state.radicals
        bo = state.bond_orders

        atom_units, global_units = self._violation_units(state)
        violation = float(atom_units.sum() + global_units)
        score = cfg.violation_weight * violation**2

        # --- formal charge / charged sites --------------------------------
        # charged-atoms term with the polar-bond fold (reference:
        # xyzgraph scoring_arrays.py, opposite charges across a bond
        # write one polar bond, not two separate charges): each
        # bonded opposite-sign pair reduces the site count by one.
        charge_pen = self._charge_penalty(q)
        score += cfg.formal_charge_weight * float(charge_pen.sum())
        score += cfg.charged_atoms_weight * (
            int((q != 0).sum()) - _polar_pairs(q, self.edge_u, self.edge_v)
        )

        # --- electronegativity ---------------------------------------------
        # negative charge on a low-chi atom is expensive, positive on
        # a high-chi one (reference: xyzgraph scoring_arrays.py —
        # fc<0 pays 0.5*(chi_hi-chi), fc>0 pays 0.5*(chi-chi_lo))
        chi = self.chi
        neg = np.clip(-q, 0, None)
        pos = np.clip(q, 0, None)
        en_cost = 0.5 * (
            neg * np.clip(self.chi_hi - chi, 0, None)
            + pos * np.clip(chi - self.chi_lo, 0, None)
        )
        score += cfg.electronegativity_weight * float(en_cost.sum())

        # --- valence_error: distance to the nearest reachable valence -------
        # (charge-aware reference — see _eff_valences)
        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)
        ve_err = np.zeros(self.n, dtype=np.int64)
        for i in range(self.n):
            v = int(bo_sum[i]) + int(rad[i])
            eff = self._eff_valences(i, int(q[i]))
            if not eff:
                continue
            gap = min(abs(v - a) for a in eff)
            # cubic: gap 1 is ordinary (aromatic S, onium), gap >= 2 is an
            # "atomised" reading the cap/parity gates cannot catch
            ve_err[i] = gap**3
        score += cfg.valence_error_weight * int(ve_err.sum())

        # --- radicals: ceil(rad/2) per atom — same-atom diradical costs the
        # same as a lone single radical (fate ladder; see docs)
        score += cfg.radical_weight * float(np.ceil(rad / 2.0).sum())

        return float(score)

    # ------------------------------------------------------------------
    # diagnostics
    # ------------------------------------------------------------------

    def breakdown(self, state: PerceptionState) -> dict[str, float]:
        """Per-term score breakdown (diagnostics/calibration aid)."""
        cfg = self.cfg
        q, rad, bo = state.charges, state.radicals, state.bond_orders
        atom_units, global_units = self._violation_units(state)
        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)

        charge_pen = self._charge_penalty(q)
        neg = np.clip(-q, 0, None)
        pos = np.clip(q, 0, None)
        chi = self.chi
        en_cost = 0.5 * (
            neg * np.clip(self.chi_hi - chi, 0, None)
            + pos * np.clip(chi - self.chi_lo, 0, None)
        )
        return {
            "violation": cfg.violation_weight
            * float((atom_units.sum() + global_units) ** 2),
            "formal_charge": cfg.formal_charge_weight * float(charge_pen.sum()),
            "charged_atoms": cfg.charged_atoms_weight
            * (int((q != 0).sum()) - _polar_pairs(q, self.edge_u, self.edge_v)),
            "electronegativity": cfg.electronegativity_weight * float(en_cost.sum()),
            "valence_error": cfg.valence_error_weight
            * int(
                sum(
                    min(
                        (
                            abs(int(bo_sum[i]) + int(rad[i]) - a)
                            for a in self._eff_valences(i, int(q[i]))
                        ),
                        default=0,
                    )
                    ** 3
                    for i, _av in enumerate(self.typical)
                )
            ),
            "radical": cfg.radical_weight * float(np.ceil(rad / 2.0).sum()),
        }
