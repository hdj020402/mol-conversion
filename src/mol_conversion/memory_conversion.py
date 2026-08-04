"""Format writer: Chem.Mol → string for all supported formats."""

from __future__ import annotations

import logging
import numpy as np
from openbabel import pybel
from rdkit import Chem

logger = logging.getLogger("mol_conversion")

__all__ = ["MemoryConverter"]


class MemoryConverter:
    """Write RDKit ``Chem.Mol`` objects to molecular format strings.

    All methods take a ``Chem.Mol`` and return a string (except
    :meth:`to_bond_order_matrix`, which returns a numpy array).

    Usage::

        >>> from mol_conversion import MolecularReader, MemoryConverter
        >>> mol = MolecularReader.read(xyz_str, "xyz", total_charge=1)
        >>> MemoryConverter.to_smiles(mol)
        >>> MemoryConverter.to_inchi(mol, fixed_h=True)
        >>> MemoryConverter.to_sdf(mol)
    """

    # -- RDKit-native writers -----------------------------------------------

    @staticmethod
    def to_smiles(mol: Chem.Mol, canonical: bool = True) -> str:
        """Convert to SMILES (hydrogens implicit)."""
        mol = Chem.RemoveHs(mol, sanitize=False)
        return Chem.MolToSmiles(mol, canonical=canonical)

    @staticmethod
    def to_inchi(mol: Chem.Mol, fixed_h: bool = False) -> str:
        """Convert to InChI."""
        options = "-FixedH" if fixed_h else ""
        return Chem.MolToInchi(mol, options=options).strip()

    @staticmethod
    def to_inchikey(mol: Chem.Mol, fixed_h: bool = False) -> str:
        """Convert to InChIKey (hash of InChI)."""
        options = "-FixedH" if fixed_h else ""
        inchi = Chem.MolToInchi(mol, options=options)
        return Chem.InchiToInchiKey(inchi).strip()

    @staticmethod
    def to_mol_block(mol: Chem.Mol) -> str:
        """Convert to MOL block (V2000)."""
        return Chem.MolToMolBlock(mol)

    @staticmethod
    def to_xyz(mol: Chem.Mol) -> str:
        """Convert to XYZ block."""
        return Chem.MolToXYZBlock(mol)

    @staticmethod
    def to_sdf(mol: Chem.Mol) -> str:
        """Convert to SDF block (MOL block + ``$$$$`` delimiter)."""
        return Chem.MolToMolBlock(mol) + "$$$$\n"

    @staticmethod
    def to_bond_order_matrix(mol: Chem.Mol) -> np.ndarray:
        """Build integer bond-order matrix (``n_atoms × n_atoms``)."""
        n = mol.GetNumAtoms()
        matrix = np.zeros((n, n), dtype=int)
        for bond in mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            bo = int(bond.GetBondTypeAsDouble())
            matrix[i, j] = bo
            matrix[j, i] = bo
        return matrix

    # -- Writers routed through Open Babel ----------------------------------
    # RDKit cannot write these formats natively.

    @staticmethod
    def to_pdb(mol: Chem.Mol) -> str:
        """Convert to PDB block (written via Open Babel)."""
        logger.info("PDB output: format written via Open Babel")
        return _rdkit_mol_to_ob_mol(mol).write("pdb")

    @staticmethod
    def to_mol2(mol: Chem.Mol) -> str:
        """Convert to MOL2 block (written via Open Babel)."""
        logger.info("MOL2 output: format written via Open Babel")
        return _rdkit_mol_to_ob_mol(mol).write("mol2")

    @staticmethod
    def to_cif(mol: Chem.Mol) -> str:
        """Convert to CIF block (written via Open Babel)."""
        logger.info("CIF output: format written via Open Babel")
        return _rdkit_mol_to_ob_mol(mol).write("cif")


def _rdkit_mol_to_ob_mol(mol: Chem.Mol) -> pybel.Molecule:
    """Convert an RDKit Mol to a pybel Molecule via MOL-block round-trip."""
    molblock = Chem.MolToMolBlock(mol)
    return pybel.readstring("mol", molblock)
