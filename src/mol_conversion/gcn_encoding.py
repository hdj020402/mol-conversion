from __future__ import annotations
import logging
import numpy as np
from rdkit import Chem

from .reader import Backend, MolecularReader

logger = logging.getLogger("mol_conversion")


class GCNEncoder:
    """
    Generate atom-level GCN-style encodings (GCN0, GCN1, GCN2) from molecular structures.
    Hydrogen atoms are encoded as empty strings ('').

    Usage::

        >>> encoder = GCNEncoder.from_string(xyz_str, "xyz")
        >>> encoder = GCNEncoder.from_string("CCO", "smi")
        >>> encoder = GCNEncoder.from_string(inchi, "inchi")
        >>> encoder = GCNEncoder.from_mol(rdkit_mol)
        >>> encoder.encodings  # => {"gcn0": [...], "gcn1": [...], "gcn2": [...]}
    """

    def __init__(self, atoms: list, adjacency: np.ndarray):
        self.atoms = atoms
        self.adjacency = adjacency
        self._compute_encodings()

    @classmethod
    def from_string(
        cls,
        mol_str: str,
        fmt: str,
        backend: Backend = "rdkit",
        formal_charges: dict[int, int] | None = None,
        total_charge: int | None = None,
        max_iterations: int = 0,
    ) -> GCNEncoder:
        """Create GCNEncoder from any supported molecular format string.

        Args:
            mol_str: Molecular structure string.
            fmt: Format identifier — ``"xyz"``, ``"smi"``, ``"inchi"``,
                ``"sdf"``, ``"mol"``, ``"mol2"``, ``"pdb"``, ``"cif"``
                (case-insensitive).
            backend: ``"rdkit"`` (default) or ``"openbabel"``.  Affects
                XYZ bond perception and format parsing.
            formal_charges: Per-atom formal charges (XYZ only).
            total_charge: Molecule total charge (XYZ only).
            max_iterations: Maximum bond-order optimisation steps for
                RDKit's ``DetermineBonds`` (XYZ only).  ``0`` means no
                limit.  Also applied to the internal RDKit charge-
                inference pass the Open Babel backend runs under
                ``total_charge``.
        """
        mol = MolecularReader.read(
            mol_str, fmt,
            backend=backend,
            formal_charges=formal_charges,
            total_charge=total_charge,
            max_iterations=max_iterations,
        )
        if fmt.lower() in ("smi", "inchi"):
            mol = Chem.AddHs(mol)
        return cls.from_mol(mol)

    @classmethod
    def from_mol(cls, mol: Chem.Mol) -> GCNEncoder:
        """Create GCNEncoder from an existing RDKit Mol object.

        The molecule **must** have explicit hydrogens.  GCN encoding
        counts hydrogen neighbours for every heavy atom; implicit
        hydrogens are not represented in the atom/adjacency lists and
        will produce incorrect encodings (e.g. ``"C00"`` instead of
        ``"C04"`` for methane).
        """
        has_implicit_h = any(
            a.GetNumImplicitHs() > 0 for a in mol.GetAtoms()
        )
        if has_implicit_h:
            logger.warning(
                "Input mol has implicit hydrogens — GCN encoding "
                "counts H neighbours; heavy-atom encodings will be "
                "incorrect. Use Chem.AddHs(mol) before calling from_mol."
            )
        atoms, adjacency = cls._extract_atoms_and_adjacency(mol)
        return cls(atoms, adjacency)

    @staticmethod
    def _extract_atoms_and_adjacency(
        mol: Chem.Mol,
    ) -> tuple[list[str], np.ndarray]:
        n = mol.GetNumAtoms()
        atoms = [atom.GetSymbol() for atom in mol.GetAtoms()]

        adjacency = np.zeros((n, n), dtype=bool)
        for bond in mol.GetBonds():
            i = bond.GetBeginAtomIdx()
            j = bond.GetEndAtomIdx()
            adjacency[i, j] = True
            adjacency[j, i] = True

        return atoms, adjacency

    def _compute_encodings(self):
        self._compute_gcn0()
        self._compute_gcn1()
        self._compute_gcn2()

    @property
    def encodings(self):
        return {"gcn0": self.gcn0, "gcn1": self.gcn1, "gcn2": self.gcn2}

    def _compute_gcn0(self):
        self.gcn0 = []
        for i, symbol in enumerate(self.atoms):
            if symbol == "H":
                self.gcn0.append("")
            else:
                neighbor_symbols = [
                    self.atoms[j] for j, connected in enumerate(self.adjacency[i]) if connected
                ]
                num_h = neighbor_symbols.count("H")
                num_heavy = len(neighbor_symbols) - num_h
                self.gcn0.append(f"{symbol}{num_heavy}{num_h}")

    def _compute_gcn1(self):
        self.gcn1 = []
        for i, symbol in enumerate(self.atoms):
            if symbol == "H":
                self.gcn1.append("")
            else:
                neighbor_indices = np.where(self.adjacency[i])[0]
                neighbor_encodings = [self.gcn0[j] for j in neighbor_indices if self.gcn0[j] != ""]
                if neighbor_encodings:
                    neighbor_encodings.sort(reverse=True)
                    encoding = f"{self.gcn0[i]}({','.join(neighbor_encodings)})"
                else:
                    encoding = self.gcn0[i]
                self.gcn1.append(encoding)

    def _compute_gcn2(self):
        self.gcn2 = []
        for i, symbol in enumerate(self.atoms):
            if symbol == "H":
                self.gcn2.append("")
            else:
                neighbor_indices = np.where(self.adjacency[i])[0]
                neighbor_encodings = [self.gcn1[j] for j in neighbor_indices if self.gcn1[j] != ""]
                if neighbor_encodings:
                    neighbor_encodings.sort(reverse=True)
                    encoding = f"{self.gcn0[i]}[{','.join(neighbor_encodings)}]"
                else:
                    encoding = self.gcn0[i]
                self.gcn2.append(encoding)
