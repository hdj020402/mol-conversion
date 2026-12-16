"""Unified molecular reader with dual-backend support."""

import logging
from typing import Literal
from openbabel import pybel
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

logger = logging.getLogger("mol_conversion")

Backend = Literal["rdkit", "openbabel"]

_RDKIT_FORMATS = {"smi", "inchi", "sdf", "mol"}
_OB_FORMATS = {"mol2", "pdb", "cif"}
_SUPPORTED_FORMATS = {"xyz", *_RDKIT_FORMATS, *_OB_FORMATS}


class MolecularReader:
    """Read molecular structure strings into RDKit ``Chem.Mol`` objects.

    Supports 8 formats: XYZ, SMI, InChI, SDF, MOL, MOL2, PDB, CIF.

    Usage::

        >>> from mol_conversion import MolecularReader
        >>> mol = MolecularReader.read("CCO", "smi")
        >>> mol = MolecularReader.read(xyz_str, "xyz", total_charge=1)
        >>> mol = MolecularReader.read(pdb_str, "pdb")
    """

    @staticmethod
    def read(
        mol_str: str,
        fmt: str,
        backend: Backend = "rdkit",
        formal_charges: dict[int, int] | None = None,
        total_charge: int | None = None,
        max_iterations: int = 0,
    ) -> Chem.Mol:
        """Read a molecular structure string into an RDKit ``Chem.Mol``.

        Args:
            mol_str: Molecular structure string.
            fmt: ``"xyz"``, ``"smi"``, ``"inchi"``, ``"sdf"``, ``"mol"``,
                ``"mol2"``, ``"pdb"``, ``"cif"`` (case-insensitive).
            backend: Bond-perception engine for XYZ; parser for other
                formats (``"rdkit"`` or ``"openbabel"``).
            formal_charges: Per-atom formal charges (XYZ only).
            total_charge: Molecule total charge (XYZ only).
            max_iterations: Maximum bond-order optimisation steps for
                RDKit's ``DetermineBonds`` (XYZ only).  ``0`` means no
                limit.  Also applied to the internal RDKit charge-
                inference pass the Open Babel backend runs under
                ``total_charge``.
        """
        fmt = fmt.lower()
        if fmt not in _SUPPORTED_FORMATS:
            raise ValueError(
                f"Unknown format {fmt!r}. Supported: "
                f"{', '.join(sorted(_SUPPORTED_FORMATS))}"
            )
        if backend not in ("rdkit", "openbabel"):
            raise ValueError(
                f"Unknown backend: {backend!r}, expected 'rdkit' or 'openbabel'"
            )

        if fmt == "xyz":
            return _read_xyz(
                mol_str, backend, formal_charges, total_charge,
                max_iterations=max_iterations,
            )
        elif fmt in _RDKIT_FORMATS and backend == "rdkit":
            return _read_rdkit(mol_str, fmt)
        else:
            logger.info(
                "%s input: parsing via Open Babel", fmt.upper()
            )
            return _read_ob(mol_str, fmt)


def _first_xyz_frame(xyz_str: str) -> str:
    """Extract the first frame from a (possibly multi-frame) XYZ string."""
    lines = xyz_str.splitlines()
    n_atoms = int(lines[0].strip())
    return "\n".join(lines[: n_atoms + 2]) + "\n"


def _read_xyz(
    xyz_str: str,
    backend: Backend,
    formal_charges: dict[int, int] | None,
    total_charge: int | None,
    max_iterations: int,
) -> Chem.Mol:
    """Read XYZ with bond perception.

    RDKit backend: ``DetermineBonds`` jointly solves bond orders and
    per-atom formal charges under the given ``total_charge`` constraint.
    ``formal_charges`` is **not** applied — the user-provided per-atom
    distribution is ignored with a warning.  Use ``total_charge`` and
    let RDKit assign the charges; manually adjust them on the returned
    ``Chem.Mol`` if needed.

    Open Babel backend: ``formal_charges`` is applied directly (OB has
    no charge-aware bond perception).  ``total_charge`` triggers an
    internal RDKit inference pass to obtain per-atom charges.
    """
    if formal_charges is not None and total_charge is not None:
        observed = sum(formal_charges.values())
        if observed != total_charge:
            raise ValueError(
                f"total_charge={total_charge} contradicts "
                f"sum(formal_charges)={observed}"
            )

    if backend == "rdkit":
        if formal_charges is not None:
            logger.warning(
                "formal_charges is ignored with RDKit backend — "
                "DetermineBonds jointly assigns bonds and per-atom charges "
                "under the total_charge constraint. Use total_charge instead; "
                "manually adjust charges on the returned Chem.Mol if needed."
            )
        charge = total_charge if total_charge is not None else 0

        frame = _first_xyz_frame(xyz_str)
        mol = Chem.MolFromXYZBlock(frame)
        if mol is None:
            raise ValueError(
                "RDKit could not parse the XYZ block (invalid element or format)"
            )
        try:
            rdDetermineBonds.DetermineBonds(
                mol, charge=charge, maxIterations=max_iterations,
            )
            return mol
        except (ValueError, RuntimeError) as exc:
            logger.info(
                "DetermineBonds failed (%s); falling back to the "
                "perception optimizer", exc,
            )
            return _perceive_xyz(mol, charge)

    elif backend == "openbabel":
        mol = pybel.readstring("xyz", xyz_str)
        if formal_charges:
            obmol = mol.OBMol
            for atom_idx, fc in formal_charges.items():
                obmol.GetAtom(atom_idx + 1).SetFormalCharge(fc)
            obmol.SetTotalCharge(sum(formal_charges.values()))
        elif total_charge is not None:
            logger.info(
                "Open Babel backend with total_charge=%d: "
                "per-atom formal charges inferred via RDKit internally",
                total_charge,
            )
            frame = _first_xyz_frame(xyz_str)
            rdmol = Chem.MolFromXYZBlock(frame)
            if rdmol is None:
                raise ValueError(
                    "RDKit could not parse the XYZ block "
                    "(invalid element or format)"
                )
            rdDetermineBonds.DetermineBonds(
                rdmol, charge=total_charge, embedChiral=False,
                maxIterations=max_iterations,
            )
            obmol = mol.OBMol
            for atom in rdmol.GetAtoms():
                fc = atom.GetFormalCharge()
                if fc != 0:
                    obmol.GetAtom(atom.GetIdx() + 1).SetFormalCharge(fc)
            obmol.SetTotalCharge(total_charge)
        return _ob_mol_to_rdkit(mol)


def _perceive_xyz(mol: Chem.Mol, charge: int) -> Chem.Mol:
    """Fallback path: DetermineConnectivity + perception optimizer.

    ``DetermineBonds`` solves nothing for open-shell / non-standard
    valence structures and raises; the perception subpackage assigns
    bond orders, formal charges and radical electrons by minimising an
    explicit scoring function over the electron-ledger state space.
    """
    from .perception import perceive

    rdDetermineBonds.DetermineConnectivity(mol)
    return perceive(mol, charge=charge)


def _read_rdkit(mol_str: str, fmt: str) -> Chem.Mol:
    """Read a format RDKit handles natively."""
    if fmt == "smi":
        mol = Chem.MolFromSmiles(mol_str)
    elif fmt == "inchi":
        mol = Chem.MolFromInchi(mol_str)
    elif fmt in ("sdf", "mol"):
        mol = Chem.MolFromMolBlock(mol_str, removeHs=False)
    else:
        raise ValueError(
            f"RDKit cannot natively read {fmt!r} format"
        )

    if mol is None:
        raise ValueError(f"RDKit failed to parse the {fmt} input")
    return mol


def _read_ob(mol_str: str, fmt: str) -> Chem.Mol:
    """Read via Open Babel → MOL block → RDKit."""
    mol = pybel.readstring(fmt, mol_str)
    return _ob_mol_to_rdkit(mol)


def _ob_mol_to_rdkit(ob_mol: pybel.Molecule) -> Chem.Mol:
    """Convert a pybel Molecule to an RDKit Mol via MOL-block round-trip."""
    molblock = ob_mol.write("mol")
    return Chem.MolFromMolBlock(molblock, removeHs=False)
