"""XYZ-geometry perception: bond orders, formal charges, radicals.

``perceive`` assigns integer bond orders, per-atom formal charges and
radical-electron counts on a Mol with a 3D conformer and skeleton
connectivity, by minimising an explicit scoring function over the
electron-ledger state space.

The scoring-term structure and several defaults are adapted from
xyzgraph (https://github.com/aligfellow/xyzgraph, MIT); deviations
are recorded in docs/perception-notes.md.
"""

from __future__ import annotations

import logging
import warnings

import numpy as np
from rdkit import Chem

from .config import PerceptionConfig
from .scoring import Scorer
from .searching import SearchResult, search
from .state import MoleculeFacts
from . import tables

__all__ = ["perceive", "PerceptionConfig"]

logger = logging.getLogger("mol_conversion")


class PerceptionError(ValueError):
    """Constraint conflict the scorer cannot express (e.g. parity
    mismatch between the given charge and multiplicity)."""


def perceive(
    mol: Chem.Mol,
    charge: int | None = None,
    multiplicity: int | None = None,
    config: PerceptionConfig | None = None,
) -> Chem.Mol:
    """Perceive bond orders / charges / radicals on a connected mol.

    Args:
        mol: Mol with one 3D conformer and skeleton bonds (e.g. from
            ``DetermineConnectivity``).  Not modified.
        charge: optional total formal charge (hard constraint);
            ``None`` is an alias for 0.
        multiplicity: optional spin multiplicity, normalised to 1 when
            omitted. Requires at least ``multiplicity - 1`` radical
            electrons with matching total-electron parity. This is a
            lower bound, not an exact spin-state assignment.
        config: :class:`PerceptionConfig` override.

    Returns:
        A new Mol (copy of the input) with bond orders, formal charges
        and radical electron counts written back.  Hydrogens implicit
        by default; sanitisation per the config's ``sanitize_tier``
        (default: off — the output is faithful to the xyz composition).

    Raises:
        PerceptionError: on parity conflicts between the charge /
            multiplicity inputs and the electron count, or when the
            configured search space contains no legal assignment.
    """
    cfg = config if config is not None else PerceptionConfig()
    charge = 0 if charge is None else charge
    multiplicity = 1 if multiplicity is None else multiplicity
    facts = _facts_from_mol(mol, charge, multiplicity)

    _check_multiplicity(facts, multiplicity)

    scorer = Scorer(facts, cfg.scoring)
    result = search(facts, cfg, scorer)
    if result is None:
        raise PerceptionError(
            "perception found no legal bond-order/charge/radical assignment "
            f"in the configured search space (charge={charge}, "
            f"multiplicity={multiplicity})"
        )

    # search() returns only complete legal states. Keep these checks as
    # defensive assertions of the global constraints at the public boundary.
    if int(result.state.charges.sum()) != facts.charge:
        raise PerceptionError(
            f"perception could not satisfy the requested total "
            f"charge={charge} under the given connectivity "
            f"(best state has total formal charge "
            f"{int(result.state.charges.sum())}); no legal "
            f"bond-order/charge/radical assignment exists"
        )
    if int(result.state.radicals.sum()) < multiplicity - 1:
        raise PerceptionError(
            f"perception could not satisfy the requested "
            f"multiplicity={multiplicity} under the given "
            f"connectivity: no atom can host enough unpaired "
            f"electrons (best state has "
            f"{int(result.state.radicals.sum())}, needs >= "
            f"{multiplicity - 1})"
        )

    out = _write_back(mol, facts, result)

    tier = cfg.sanitize_tier
    if tier != "off":
        try:
            Chem.SanitizeMol(out)
        except Exception as exc:  # noqa: BLE001 - degrade, don't crash
            if tier == "strict":
                raise
            warnings.warn(
                f"perception output failed sanitisation ({exc}); "
                "returning the unsanitised form",
                stacklevel=2,
            )
            out = _write_back(mol, facts, result)  # fresh unsanitised copy
    return out


# ---------------------------------------------------------------------------
# mol <-> facts
# ---------------------------------------------------------------------------


def _facts_from_mol(mol: Chem.Mol, charge: int, multiplicity: int) -> MoleculeFacts:
    conf = mol.GetConformer()
    if conf is None or not conf.Is3D():
        raise ValueError("perceive() requires a Mol with a 3D conformer")

    n = mol.GetNumAtoms()
    zs = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], dtype=np.int64)
    pos = np.array([list(conf.GetAtomPosition(i)) for i in range(n)], dtype=float)

    edges = np.array(
        [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()],
        dtype=np.int64,
    ).reshape(-1, 2)

    if len(edges):
        edges = np.sort(edges, axis=1)  # canonical orientation i < j
        d = np.linalg.norm(pos[edges[:, 0]] - pos[edges[:, 1]], axis=1)
        vdw = np.array([tables.vdw_radius(int(z)) for z in zs], dtype=float)
        vdw_sums = vdw[edges[:, 0]] + vdw[edges[:, 1]]
    else:
        d = np.zeros(0, dtype=float)
        vdw_sums = np.zeros(0, dtype=float)

    return MoleculeFacts(
        n_atoms=n,
        atomic_numbers=zs,
        edges=edges,
        distances=d,
        vdw_sums=vdw_sums,
        valence_electrons=np.array(
            [tables.valence_electrons(int(z)) for z in zs], dtype=np.int64
        ),
        shells=np.array([tables.shell(int(z)) for z in zs], dtype=np.int64),
        electronegativity=np.array(
            [tables.ELECTRONEGATIVITY.get(int(z), 0.0) for z in zs], dtype=float
        ),
        charge=charge,
        multiplicity=multiplicity,
    )


def _check_multiplicity(facts: MoleculeFacts, multiplicity: int) -> None:
    """Parity pre-check: exists R >= mult-1 with R ≡ N (mod 2),
    where N = sum(VE) - charge."""
    n_elec = int(facts.valence_electrons.sum()) - facts.charge
    r_min = multiplicity - 1
    if r_min < 0:
        raise PerceptionError(f"multiplicity must be >= 1, got {multiplicity}")
    if (r_min - n_elec) % 2 != 0:
        raise PerceptionError(
            f"multiplicity={multiplicity} requires {r_min} unpaired "
            f"electrons but the molecule has N={n_elec} total electrons "
            f"(charge={facts.charge}); parity conflict"
        )


def _write_back(mol: Chem.Mol, facts: MoleculeFacts, result: SearchResult) -> Chem.Mol:
    """Copy the input mol and write bond orders / charges / radicals."""
    out = Chem.RWMol(mol)
    for bond, order in zip(out.GetBonds(), result.state.bond_orders):
        order = int(order)
        bond.SetBondType(
            {
                1: Chem.BondType.SINGLE,
                2: Chem.BondType.DOUBLE,
                3: Chem.BondType.TRIPLE,
            }[order]
        )
    for atom, q, rad in zip(
        out.GetAtoms(), result.state.charges, result.state.radicals
    ):
        atom.SetFormalCharge(int(q))
        atom.SetNumRadicalElectrons(int(rad))
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
    return out.GetMol()
