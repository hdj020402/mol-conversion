"""Vectorised scoring for perception states.

Following xyzgraph's ``ScoringArrays`` design: per-molecule arrays are
precompiled once, and scoring a state is a handful of numpy operations.
Lower score is better.

Terms (spec §3, conjugation term dropped per §2.5; radical term new):

=========================  ========  =====================================
term                        weight    semantics
=========================  ========  =====================================
violation                    1000    valence-cap breaches, charge
                                     "impossible" (squared amplification)
protonation                  -1.5    reward per protonated N/O/S (q>0
                                     with H neighbour)
formal_charge                 10     per-atom q penalty (shape-configurable)
charged_atoms                 10     charged-site count
charge_error                  10     total-charge drift per unit
electronegativity              2     charge on the wrong element
valence_error                  5     off-valence soft penalty
geometry                      10     pi bonds on stretched bonds penalised
radical                        2     per unpaired electron (new)
invalid                     1e6     non-representable states
=========================  ========  =====================================

State legality gates (scored as violations, not exceptions):
(1) valence cap ``bond_order_sum + rad <= cap`` (period 1/2);
(2) atom electron-ledger parity ``rad ≡ VE - q - BO (mod 2)``;
(3) ledger non-negativity ``VE - q - BO >= rad``.
"""

from __future__ import annotations

import numpy as np

from .config import ScoringConfig
from .state import MoleculeFacts, PerceptionState

# Elements participating in the protonation / EN special rules.
_PROTONATION_ELEMENTS = frozenset((7, 8, 16))  # N, O, S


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

        # cap components for the per-state formula in _violation_units
        caps = np.array(
            [np.inf if c is None else c for c in facts.valence_caps], dtype=float
        )
        self.has_cap = np.isfinite(caps)
        shell = np.where(
            (facts.atomic_numbers >= 1) & (facts.atomic_numbers <= 2), 2, 8
        )
        self.cap_ve = np.where(self.has_cap, self.ve, 0)
        self.cap_shell = np.where(self.has_cap, shell - self.ve, 0)

        self.allowed_valences = facts.allowed_valences
        self.d_ratio = facts.distances / np.where(
            facts.vdw_sums > 0, facts.vdw_sums, 1.0
        )

        self.chi_lo = cfg.chi_lo
        self.chi_hi = cfg.chi_hi

        self.protonation_eligible = np.isin(
            facts.atomic_numbers, list(_PROTONATION_ELEMENTS)
        )
        is_h = facts.atomic_numbers == 1
        h_neighbours = np.zeros(n, dtype=np.int64)
        for u, v in facts.edges:
            if is_h[v]:
                h_neighbours[u] += 1
            if is_h[u]:
                h_neighbours[v] += 1
        self.h_neighbours = h_neighbours

        self.charge_target = facts.charge

        self.min_total_rad = (
            facts.multiplicity - 1 if facts.multiplicity is not None else 0
        )

        self.n = n
        self.e = e
        # geometry reference per bond order (single/double/triple)
        self._ref = np.array(
            [
                cfg.geometry_reference_single,
                cfg.geometry_reference_double,
                cfg.geometry_reference_triple,
            ]
        )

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
        non-negativity, and total-charge constraints, each in integer
        units of severity (spec §3 three gates + §2.4 charge terms).
        """
        bo = state.bond_orders
        q = state.charges
        rad = state.radicals

        # per-atom bond order sum
        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)

        # Gate 1: valence cap
        cap = np.where(
            self.has_cap,
            np.minimum(self.cap_ve - q, self.cap_shell + q),
            np.inf,
        )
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
        """Allowed valences at the atom's current charge: the neutral
        list filtered by the analytic cap, plus the cap itself (the cap
        is a legal valence at that charge — oxonium O+ holds 3 bonds,
        carbanion C- holds 3)."""
        allowed = self.allowed_valences[i]
        if not allowed:
            return []
        if not self.has_cap[i]:
            return list(allowed)
        cap = int(min(self.cap_ve[i] - qi, self.cap_shell[i] + qi))
        return sorted({a for a in allowed if a <= cap} | {cap})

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
        score = cfg.violation_weight * (violation**cfg.violation_exponent)

        # --- formal charge / charged sites --------------------------------
        charge_pen = self._charge_penalty(q)
        score += cfg.formal_charge_weight * float(charge_pen.sum())
        charged = q != 0
        score += cfg.charged_atoms_weight * int(charged.sum())

        # --- total charge drift (soft echo of the hard constraint) --------
        if self.charge_target is not None:
            score += cfg.charge_error_weight * abs(int(q.sum()) - self.charge_target)

        # --- electronegativity ---------------------------------------------
        chi = self.chi
        neg = np.clip(q, 0, None)
        pos = np.clip(-q, 0, None)
        en_cost = 0.5 * (
            neg * np.clip(self.chi_hi - chi, 0, None)
            + pos * np.clip(chi - self.chi_lo, 0, None)
        )
        score += cfg.electronegativity_weight * float(en_cost.sum())

        # protonated N/O/S reward
        protonated = self.protonation_eligible & (q > 0) & (self.h_neighbours > 0)
        score -= 1.5 * int(protonated.sum())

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

        # --- geometry: pi content on bonds longer than their order's
        # reference d_ratio is penalised (shorter is rewarded)
        ref = self._ref[np.clip(bo, 1, 3) - 1]
        stretch = self.d_ratio - ref
        pi_content = bo - 1
        geo = float(np.sum(pi_content * stretch))
        score += cfg.geometry_weight * geo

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
        neg = np.clip(q, 0, None)
        pos = np.clip(-q, 0, None)
        chi = self.chi
        en_cost = 0.5 * (
            neg * np.clip(self.chi_hi - chi, 0, None)
            + pos * np.clip(chi - self.chi_lo, 0, None)
        )
        ref = self._ref[np.clip(bo, 1, 3) - 1]
        stretch = self.d_ratio - ref
        pi_content = bo - 1

        return {
            "violation": cfg.violation_weight
            * float((atom_units.sum() + global_units) ** cfg.violation_exponent),
            "formal_charge": cfg.formal_charge_weight * float(charge_pen.sum()),
            "charged_atoms": cfg.charged_atoms_weight * int((q != 0).sum()),
            "charge_error": (
                cfg.charge_error_weight * abs(int(q.sum()) - self.charge_target)
                if self.charge_target is not None
                else 0.0
            ),
            "electronegativity": cfg.electronegativity_weight * float(en_cost.sum()),
            "protonation_reward": -1.5
            * int(
                (self.protonation_eligible & (q > 0) & (self.h_neighbours > 0)).sum()
            ),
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
                    for i, _av in enumerate(self.allowed_valences)
                )
            ),
            "geometry": cfg.geometry_weight * float(np.sum(pi_content * stretch)),
            "radical": cfg.radical_weight * float(np.ceil(rad / 2.0).sum()),
        }
