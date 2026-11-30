"""Vectorised scoring for perception states.

Per-molecule arrays are precompiled once; scoring a state is a handful
of numpy operations. Lower score is better.

Terms (weight, per-unit semantics):

=========================  ========  =====================================
violation                    1000    legality-gate breaches, squared per
                                     unit (see _violation_units)
formal_charge                 10     per-atom squared charge penalty
charged_atoms                 10     charged-site count (bonded
                                     opposite-sign pairs fold to one
                                     polar bond)
electronegativity              1     charge on the wrong element
valence_error                  6     cubic distance to the nearest
                                     reachable valence
radical                       20     ceil(rad/2) per atom
=========================  ========  =====================================

Legality gates (scored as violation units, never exceptions — the
least-bad state is always returnable):
(1) valence cap ``bond_order_sum + rad <= cap`` (periods 1-2);
(2) atom electron-ledger parity ``rad ≡ VE - q - BO (mod 2)``;
(3) ledger non-negativity ``VE - q - BO >= rad``;
(4) total charge equals the target;
(5) total radicals >= multiplicity - 1.
"""

from __future__ import annotations

import numpy as np

from . import tables
from .config import ScoringConfig
from .state import MoleculeFacts, PerceptionState


def _polar_pairs(q: np.ndarray, edge_u: np.ndarray, edge_v: np.ndarray) -> int:
    """Bonded opposite-sign charge pairs (each folds two charged sites
    into one polar bond)."""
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
        self.n = facts.n_atoms
        self.e = facts.n_bonds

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

        self.min_total_rad = facts.multiplicity - 1

    def _violation_units(self, state: PerceptionState) -> tuple[int, int]:
        """Return (total_atom_units, total_global_units).

        Violation units combine the valence cap, ledger parity, ledger
        non-negativity, total-charge and multiplicity constraints, each
        in integer units of severity.
        """
        bo = state.bond_orders
        q = state.charges
        rad = state.radicals

        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)

        cap = tables.valence_cap(self.ve, self.shells, q)
        total_valence = bo_sum + rad
        cap_units = np.maximum(total_valence - cap, 0)

        nb_total = self.ve - q - bo_sum
        parity_units = (rad - nb_total) % 2
        neg_units = np.maximum(rad - nb_total, 0)

        atom_units = int((cap_units + parity_units + neg_units).sum())

        charge_units = abs(int(q.sum()) - self.charge_target)
        mult_units = max(0, self.min_total_rad - int(rad.sum()))

        return atom_units, charge_units + mult_units

    def _eff_valences(self, i: int, qi: int) -> list[int]:
        """Typical valences at the atom's current charge: the neutral
        ladder filtered by the charge-aware cap, plus the cap itself
        (the cap is a legal valence at that charge — oxonium O+ holds
        3 bonds, carbanion C- holds 3)."""
        cap = int(tables.valence_cap(self.ve[i], self.shells[i], qi))
        return sorted({a for a in self.typical[i] if a <= cap} | {cap})

    def _score_terms(self, state: PerceptionState) -> dict[str, float]:
        """Weighted score terms, shared by scoring and diagnostics."""
        cfg = self.cfg
        q = state.charges
        rad = state.radicals
        bo = state.bond_orders

        atom_units, global_units = self._violation_units(state)
        violation_units = atom_units + global_units

        bo_sum = np.zeros(self.n, dtype=np.int64)
        np.add.at(bo_sum, self.edge_u, bo)
        np.add.at(bo_sum, self.edge_v, bo)

        charged_sites = int((q != 0).sum()) - _polar_pairs(q, self.edge_u, self.edge_v)

        chi = self.chi
        neg = np.clip(-q, 0, None)
        pos = np.clip(q, 0, None)
        en_cost = neg * np.clip(self.chi_hi - chi, 0, None) + pos * np.clip(
            chi - self.chi_lo, 0, None
        )

        valence_error = 0
        for i, total in enumerate(bo_sum + rad):
            eff = self._eff_valences(i, int(q[i]))
            gap = min(abs(int(total) - a) for a in eff)
            valence_error += gap**3

        return {
            "violation": cfg.violation_weight * violation_units**2,
            "formal_charge": cfg.formal_charge_weight * float(np.square(q).sum()),
            "charged_atoms": cfg.charged_atoms_weight * charged_sites,
            "electronegativity": cfg.electronegativity_weight * float(en_cost.sum()),
            "valence_error": cfg.valence_error_weight * valence_error,
            "radical": cfg.radical_weight * float(np.ceil(rad / 2.0).sum()),
        }

    def score(self, state: PerceptionState) -> float:
        """Total score of a state (lower is better)."""
        return float(sum(self._score_terms(state).values()))

    def breakdown(self, state: PerceptionState) -> dict[str, float]:
        """Per-term score breakdown (diagnostics/calibration aid)."""
        return self._score_terms(state)
