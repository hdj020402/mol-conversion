"""Electron-accounting state for the perception search.

The state space (spec §2.2 unified formulation): under the
all-single-bond skeleton, each atom's valence deficit is a pool of
*unpaired electrons*.  Each unpaired electron has three fates:

1. pair with an unpaired electron on a bonded neighbour → pi bond
   (bond order +1);
2. pair with another unpaired electron on the same atom → lone pair;
3. stay unpaired → radical electron.

A ``PerceptionState`` therefore records, per atom: bond orders (per
skeleton edge), radical-electron count, and formal charge.  Lone pairs
and the rest of the electron ledger are *derived* quantities, not
searched.  The atom-level electron ledger is closed by construction:

    VE - q - bond_order_sum = nb_total   (electrons not in bonds)
    nb_total = 2 * lone_pairs + rad
    => rad ≡ nb_total (mod 2)  and  nb_total >= rad

so states are validated against this parity/non-negativity rule plus
the valence cap (tables.valence_cap) — three independent gates (spec
§3).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class PerceptionState:
    """A candidate Lewis assignment.

    Attributes:
        bond_orders: (E,) int array, per skeleton edge, 1..3.
        charges: (N,) int array, per-atom formal charge.
        radicals: (N,) int array, per-atom radical-electron count.
    """

    bond_orders: np.ndarray
    charges: np.ndarray
    radicals: np.ndarray

    def copy(self) -> "PerceptionState":
        return PerceptionState(
            self.bond_orders.copy(), self.charges.copy(), self.radicals.copy()
        )


@dataclass
class MoleculeFacts:
    """Immutable facts about the molecule being perceived.

    Attributes:
        n_atoms: number of atoms.
        atomic_numbers: (N,) int.
        edges: (E, 2) int, skeleton edges (i < j).
        distances: (E,) float, edge lengths in Angstrom.
        vdw_sums: (E,) float, vdW radii sums per edge (geometry term).
        valence_electrons: (N,) int.
        electronegativity: (N,) float, NaN where unknown.
        valence_caps: (N,) int or None-entry list, per-atom cap at
            neutral charge (period-1/2 elements only); None elsewhere.
        allowed_valences: list of tuple[int, ...] per atom.
        charge: user-specified total charge (hard constraint) or None.
        multiplicity: user-specified spin multiplicity or None.
    """

    n_atoms: int
    atomic_numbers: np.ndarray
    edges: np.ndarray
    distances: np.ndarray
    vdw_sums: np.ndarray
    valence_electrons: np.ndarray
    electronegativity: np.ndarray
    valence_caps: list[int | None]
    allowed_valences: list[tuple[int, ...]]
    charge: int | None
    multiplicity: int | None

    @property
    def n_bonds(self) -> int:
        return len(self.edges)
