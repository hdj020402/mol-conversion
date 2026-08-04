"""Unified molecular reader with dual-backend support."""

from __future__ import annotations

import logging

from openbabel import pybel
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

logger = logging.getLogger("mol_conversion")

# Formats RDKit reads natively (no OB needed)
_RDKIT_FORMATS = {"smi", "inchi", "sdf", "mol"}

# Formats that always go through OB (RDKit can't read them)
_OB_FORMATS = {"mol2", "pdb", "cif"}

_SUPPORTED_FORMATS = {"xyz", *_RDKIT_FORMATS, *_OB_FORMATS}


class MolecularReader:
    """Read molecular structure strings into RDKit ``Chem.Mol`` objects.

    Supports 8 formats: XYZ, SMI, InChI, SDF, MOL, MOL2, PDB, CIF.

    Usage::

        >>> reader = MolecularReader()
        >>> mol = reader.read("CCO", "smi")
        >>> mol = reader.read(xyz_str, "xyz", total_charge=1)
        >>> mol = reader.read(pdb_str, "pdb")
    """

    @staticmethod
    def read(
        mol_str: str,
        fmt: str,
        backend: str = "rdkit",
        formal_charges: dict[int, int] | None = None,
        total_charge: int | None = None,
    ) -> Chem.Mol:
        """Read a molecular structure string into an RDKit ``Chem.Mol``.

        Args:
            mol_str: Molecular structure string.
            fmt: ``"xyz"``, ``"smi"``, ``"inchi"``, ``"sdf"``, ``"mol"``,
                ``"mol2"``, ``"pdb"``, ``"cif"`` (case-insensitive).
            backend: ``"rdkit"`` (default) or ``"openbabel"``.  For XYZ
                this selects the bond-perception engine; for other formats
                it selects the parser.
            formal_charges: Per-atom formal charges (XYZ only).
            total_charge: Molecule total charge (XYZ only).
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
            return _read_xyz(mol_str, backend, formal_charges, total_charge)

        if fmt in _RDKIT_FORMATS and backend == "rdkit":
            return _read_rdkit(mol_str, fmt)

        # OB fallback: mol2/pdb/cif, or explicit backend="openbabel"
        logger.info(
            "%s input: parsing via Open Babel", fmt.upper()
        )
        return _read_ob(mol_str, fmt)


# -- per-format readers ----------------------------------------------------


def _read_xyz(
    xyz_str: str,
    backend: str,
    formal_charges: dict[int, int] | None,
    total_charge: int | None,
) -> Chem.Mol:
    """Read XYZ with bond perception."""
    if formal_charges is not None and total_charge is not None:
        observed = sum(formal_charges.values())
        if observed != total_charge:
            raise ValueError(
                f"total_charge={total_charge} contradicts "
                f"sum(formal_charges)={observed}"
            )

    if total_charge is not None:
        charge = total_charge
    elif formal_charges is not None:
        charge = sum(formal_charges.values())
    else:
        charge = 0

    lines = xyz_str.splitlines()
    n_atoms = int(lines[0].strip())
    first_frame = "\n".join(lines[: n_atoms + 2]) + "\n"

    if backend == "rdkit":
        mol = Chem.MolFromXYZBlock(first_frame)
        if mol is None:
            raise ValueError(
                "RDKit could not parse the XYZ block (invalid element or format)"
            )
        rdDetermineBonds.DetermineBonds(mol, charge=charge)

        if formal_charges is not None:
            for atom in mol.GetAtoms():
                atom.SetFormalCharge(0)
            for idx, fc in formal_charges.items():
                mol.GetAtomWithIdx(idx).SetFormalCharge(fc)
        return mol

    # backend == "openbabel"
    mol = pybel.readstring("xyz", xyz_str)
    if formal_charges:
        obmol = mol.OBMol
        for atom_idx, fc in formal_charges.items():
            obmol.GetAtom(atom_idx + 1).SetFormalCharge(fc)
        obmol.SetTotalCharge(sum(formal_charges.values()))
    elif total_charge:
        logger.info(
            "Open Babel backend with total_charge=%d: "
            "per-atom formal charges inferred via RDKit internally",
            total_charge,
        )
        inferred = _infer_formal_charges_rdkit(xyz_str, total_charge)
        obmol = mol.OBMol
        for atom_idx, fc in inferred.items():
            obmol.GetAtom(atom_idx + 1).SetFormalCharge(fc)
        obmol.SetTotalCharge(total_charge)
    return _ob_mol_to_rdkit(mol)


def _read_rdkit(mol_str: str, fmt: str) -> Chem.Mol:
    """Read a format RDKit handles natively."""
    if fmt == "smi":
        mol = Chem.MolFromSmiles(mol_str)
    elif fmt == "inchi":
        mol = Chem.MolFromInchi(mol_str)
    else:  # sdf, mol
        mol = Chem.MolFromMolBlock(mol_str, removeHs=False)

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


def _infer_formal_charges_rdkit(
    xyz_str: str, total_charge: int
) -> dict[int, int]:
    """Infer per-atom formal charges via RDKit's DetermineBonds."""
    lines = xyz_str.splitlines()
    n_atoms = int(lines[0].strip())
    first_frame = "\n".join(lines[: n_atoms + 2]) + "\n"

    mol = Chem.MolFromXYZBlock(first_frame)
    if mol is None:
        raise ValueError(
            "RDKit could not parse the XYZ block (invalid element or format)"
        )
    rdDetermineBonds.DetermineBonds(mol, charge=total_charge, embedChiral=False)
    return {
        a.GetIdx(): a.GetFormalCharge()
        for a in mol.GetAtoms()
        if a.GetFormalCharge() != 0
    }
