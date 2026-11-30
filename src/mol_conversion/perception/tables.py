"""Element data tables for the perception subpackage.

Valence-electron counts and van der Waals radii come from RDKit's
``PeriodicTable``. RDKit has no built-in Pauling electronegativity
table, so one is bundled here.

This module is a data holder, not a public API — import it through
``mol_conversion.perception``.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from rdkit import Chem

PT = Chem.GetPeriodicTable()

# Pauling electronegativity. Not all elements have a measured value;
# the coverage matches the source.
# National Center for Biotechnology Information (2026). Electronegativity in
# the Periodic Table of Elements. Retrieved November 13, 2026, from
# https://pubchem.ncbi.nlm.nih.gov/periodic-table/electronegativity.
ELECTRONEGATIVITY: dict[int, float] = {
    1: 2.20,  # H
    3: 0.98,  # Li
    4: 1.57,  # Be
    5: 2.04,  # B
    6: 2.55,  # C
    7: 3.04,  # N
    8: 3.44,  # O
    9: 3.98,  # F
    11: 0.93,  # Na
    12: 1.31,  # Mg
    13: 1.61,  # Al
    14: 1.90,  # Si
    15: 2.19,  # P
    16: 2.58,  # S
    17: 3.16,  # Cl
    19: 0.82,  # K
    20: 1.00,  # Ca
    21: 1.36,  # Sc
    22: 1.54,  # Ti
    23: 1.63,  # V
    24: 1.66,  # Cr
    25: 1.55,  # Mn
    26: 1.83,  # Fe
    27: 1.88,  # Co
    28: 1.91,  # Ni
    29: 1.90,  # Cu
    30: 1.65,  # Zn
    31: 1.81,  # Ga
    32: 2.01,  # Ge
    33: 2.18,  # As
    34: 2.55,  # Se
    35: 2.96,  # Br
    36: 3.00,  # Kr
    37: 0.82,  # Rb
    38: 0.95,  # Sr
    39: 1.22,  # Y
    40: 1.33,  # Zr
    41: 1.60,  # Nb
    42: 2.16,  # Mo
    43: 1.90,  # Tc
    44: 2.20,  # Ru
    45: 2.28,  # Rh
    46: 2.20,  # Pd
    47: 1.93,  # Ag
    48: 1.69,  # Cd
    49: 1.78,  # In
    50: 1.96,  # Sn
    51: 2.05,  # Sb
    52: 2.10,  # Te
    53: 2.66,  # I
    54: 2.60,  # Xe
    55: 0.79,  # Cs
    56: 0.89,  # Ba
    57: 1.10,  # La
    58: 1.12,  # Ce
    59: 1.13,  # Pr
    60: 1.14,  # Nd
    62: 1.17,  # Sm
    64: 1.20,  # Gd
    66: 1.22,  # Dy
    67: 1.23,  # Ho
    68: 1.24,  # Er
    69: 1.25,  # Tm
    71: 1.27,  # Lu
    72: 1.30,  # Hf
    73: 1.50,  # Ta
    74: 2.36,  # W
    75: 1.90,  # Re
    76: 2.20,  # Os
    77: 2.20,  # Ir
    78: 2.28,  # Pt
    79: 2.54,  # Au
    80: 2.00,  # Hg
    81: 1.62,  # Tl
    82: 2.33,  # Pb
    83: 2.02,  # Bi
    84: 2.00,  # Po
    85: 2.20,  # At
    87: 0.70,  # Fr
    88: 0.90,  # Ra
    89: 1.10,  # Ac
    90: 1.30,  # Th
    91: 1.50,  # Pa
    92: 1.38,  # U
    93: 1.36,  # Np
    94: 1.28,  # Pu
    95: 1.30,  # Am
    96: 1.30,  # Cm
    97: 1.30,  # Bk
    98: 1.30,  # Cf
    99: 1.30,  # Es
    100: 1.30,  # Fm
    101: 1.30,  # Md
    102: 1.30,  # No
    103: 1.30,  # Lr
}

_PERIOD_1 = frozenset((1, 2))
_PERIOD_2 = frozenset(range(3, 11))


@lru_cache(maxsize=None)
def vdw_radius(atomic_number: int) -> float:
    """Van der Waals radius in angstrom from RDKit's periodic table."""
    return PT.GetRvdw(atomic_number)


@lru_cache(maxsize=None)
def valence_electrons(atomic_number: int) -> int:
    """Valence-electron count from RDKit's periodic table."""
    return PT.GetNOuterElecs(atomic_number)


@lru_cache(maxsize=None)
def shell(atomic_number: int) -> int:
    """Valence-shell electron capacity: 2 (H/He), 8 (Li..Ne), 18 for
    period >= 3 — main-group bonding involves at most ns/np/nd, so the
    layer cap 2n² is truncated at the d block; f participation is out
    of scope."""
    if atomic_number in _PERIOD_1:
        return 2
    elif atomic_number in _PERIOD_2:
        return 8
    else:
        return 18


def valence_cap(
    ve: int | np.integer | np.ndarray,
    shell: int | np.integer | np.ndarray,
    charge: int | np.integer | np.ndarray,
) -> int | np.ndarray:
    """Maximum total explicit valence (bond-order sum + radical
    electrons): ``min(ve - charge, shell - ve + charge)``. Accepts
    scalars (returns scalar) or broadcast-compatible arrays (returns
    array)."""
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
def typical_valences(ve: int, shell: int) -> tuple[int, ...]:
    """Typical-valence ladder for radical-level selection and the
    valence-error soft penalty: start at the octet complement
    ``8 - ve`` (clipped to the cap), step 2 — one lone pair exchanged
    for one double bond — up to the neutral cap. S -> (2, 4, 6),
    Cl -> (1, 3, 5, 7), N -> (3,). Known gaps: inert-pair 2-valence of
    heavy p-block (Sn/Pb) and odd d-block valences are not in the
    ladder and take a soft gap penalty."""
    cap = valence_cap(ve, shell, 0)
    v0 = min(max(8 - ve, 0), cap)
    return tuple(range(v0, cap + 1, 2))
