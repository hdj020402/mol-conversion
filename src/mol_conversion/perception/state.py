"""Electron-accounting state for the perception search.

Under the all-single-bond skeleton, each atom's valence deficit is a
pool of unpaired electrons with three fates: pair with a neighbour's
(pi bond, order +1), pair with a same-atom electron (lone pair), or
stay unpaired (radical). A ``PerceptionState`` records the searched
variables — bond orders per edge, per-atom charges, per-atom radical
counts; lone pairs and the full electron ledger are derived:

    VE - q - bond_order_sum = nb_total = 2 * lone_pairs + rad
    => rad ≡ nb_total (mod 2) and nb_total >= rad

which is the parity/non-negativity rule the Scorer enforces.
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
        vdw_sums: (E,) float, vdW radii sums per edge (seed weights).
        valence_electrons: (N,) int.
        electronegativity: (N,) float, NaN where unknown.
        valence_caps: per-atom neutral-charge valence cap or None.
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
