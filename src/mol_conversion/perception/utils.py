"""Shared array and valence calculations for perception."""

from __future__ import annotations

from functools import lru_cache

import numpy as np


def degrees(edges: np.ndarray, n_atoms: int) -> np.ndarray:
    """Number of skeleton edges incident on each atom."""
    return np.bincount(edges.ravel(), minlength=n_atoms).astype(np.int64)


def bo_sum(edges: np.ndarray, bond_orders: np.ndarray, n_atoms: int) -> np.ndarray:
    """Sum bond orders at both endpoints of every skeleton edge."""
    result = np.zeros(n_atoms, dtype=np.int64)
    np.add.at(result, edges[:, 0], bond_orders)
    np.add.at(result, edges[:, 1], bond_orders)
    return result


def nonbonding(
    valence_electrons: np.ndarray, charges: np.ndarray, bond_sums: np.ndarray
) -> np.ndarray:
    """Electrons outside bonds, including lone pairs and radicals."""
    return valence_electrons - charges - bond_sums


def valence_cap(
    ve: int | np.integer | np.ndarray,
    shell: int | np.integer | np.ndarray,
    charge: int | np.integer | np.ndarray,
) -> int | np.ndarray:
    """Maximum explicit valence at the given charge: bond-order sum plus
    radicals, ``min(ve - charge, shell - ve + charge)``. Scalars return a
    scalar; broadcast-compatible arrays return an array."""
    ve_array = np.asarray(ve)
    shell_array = np.asarray(shell)
    charge_array = np.asarray(charge)
    cap: np.ndarray = np.minimum(
        ve_array - charge_array, shell_array - ve_array + charge_array
    )
    if ve_array.ndim == 0 and shell_array.ndim == 0 and charge_array.ndim == 0:
        return int(cap)
    return cap


@lru_cache(maxsize=None)
def effective_valences(ve: int, shell: int, charge: int) -> tuple[int, ...]:
    """Typical-valence ladder for the charge-adjusted electron count.

    Start at the octet complement of ``ve - charge`` (clipped to the cap),
    then step by two — one lone pair exchanged for one double bond. N+ has
    a carbon-like valence 4; O+ has a nitrogen-like valence 3. Neutral S
    gives (2, 4, 6), and neutral Cl gives (1, 3, 5, 7).
    """
    electrons = ve - charge
    cap = valence_cap(electrons, shell, 0)
    lowest = min(max(8 - electrons, 0), cap)
    return tuple(range(lowest, cap + 1, 2))
