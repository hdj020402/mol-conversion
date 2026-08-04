"""Tests for memory conversion module"""

import pytest
import numpy as np
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from mol_conversion import MemoryConverter, MolecularReader


class TestMemoryConverter:
    """Test class for MemoryConverter methods"""

    @pytest.fixture
    def test_xyz_string(self):
        """Real XYZ string from test data file"""
        test_file = Path(__file__).parent / "data" / "test.xyz"
        if test_file.exists():
            return test_file.read_text()
        else:
            pytest.skip(f"Test file {test_file} not found")

    # -- helpers -----------------------------------------------------------

    @staticmethod
    def _read(xyz_str, backend="rdkit", **charge_kw):
        """Shorthand: read XYZ into a Chem.Mol via MolecularReader."""
        return MolecularReader.read(xyz_str, "xyz", backend=backend, **charge_kw)

    # -- basic conversions ------------------------------------------------

    def test_to_mol_block(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        result = MemoryConverter.to_mol_block(mol)
        assert isinstance(result, str) and len(result) > 0
        assert "V2000" in result or "M  END" in result

    def test_to_bond_order_matrix(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        bond_matrix = MemoryConverter.to_bond_order_matrix(mol)
        assert isinstance(bond_matrix, np.ndarray)
        assert bond_matrix.shape == (70, 70)
        assert np.all(np.diag(bond_matrix) == 0)
        assert np.allclose(bond_matrix, bond_matrix.T)
        assert np.sum(bond_matrix > 0) > 0

    def test_to_inchi(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        inchi = MemoryConverter.to_inchi(mol)
        assert inchi.startswith("InChI=1S/")
        inchi_fh = MemoryConverter.to_inchi(mol, fixed_h=True)
        assert inchi_fh.startswith("InChI=1/")

    def test_to_inchikey(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        inchikey = MemoryConverter.to_inchikey(mol)
        assert len(inchikey) == 27

    def test_to_smiles(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        smiles = MemoryConverter.to_smiles(mol)
        assert isinstance(smiles, str) and len(smiles) > 0

    def test_to_sdf(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        sdf = MemoryConverter.to_sdf(mol)
        assert "V2000" in sdf or "M  END" in sdf
        # Valid SDF: must be re-readable
        assert Chem.MolFromMolBlock(sdf, sanitize=True, removeHs=False) is not None
        from openbabel import pybel
        mol_ob = pybel.readstring("sdf", sdf)
        assert mol_ob.OBMol.NumAtoms() > 0

    def test_to_pdb(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        pdb = MemoryConverter.to_pdb(mol)
        assert "ATOM" in pdb or "HETATM" in pdb

    def test_to_mol2(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        mol2 = MemoryConverter.to_mol2(mol)
        assert "@<TRIPOS>" in mol2

    def test_to_cif(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        cif = MemoryConverter.to_cif(mol)
        assert "data_" in cif

    def test_to_xyz(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        xyz = MemoryConverter.to_xyz(mol)
        assert int(xyz.strip().split('\n')[0]) == mol.GetNumAtoms()

    def test_all_writers(self, test_xyz_string):
        mol = self._read(test_xyz_string)
        for method_name in [
            "to_mol_block", "to_sdf", "to_inchi", "to_inchikey",
            "to_smiles", "to_pdb", "to_mol2", "to_cif", "to_xyz",
        ]:
            method = getattr(MemoryConverter, method_name)
            result = method(mol)
            assert isinstance(result, str) and len(result) > 0
        bom = MemoryConverter.to_bond_order_matrix(mol)
        assert isinstance(bom, np.ndarray) and bom.size > 0

    # -- reader: XYZ parsing ----------------------------------------------

    def test_read_xyz_basic(self, test_xyz_string):
        mol = MolecularReader.read(test_xyz_string, "xyz")
        assert mol.GetNumAtoms() == 70
        assert mol.GetNumBonds() > 0

    def test_read_xyz_unknown_element_raises(self):
        invalid_xyz = """2
Invalid molecule
X    0.000000    0.000000    0.000000
Y    1.000000    0.000000    0.000000
"""
        with pytest.raises(ValueError):
            MolecularReader.read(invalid_xyz, "xyz", backend="rdkit")

        # OB backend: may parse unknown atoms
        mol = MolecularReader.read(invalid_xyz, "xyz", backend="openbabel")
        assert mol is not None

    def test_read_xyz_invalid_backend_raises(self):
        with pytest.raises(ValueError, match="Unknown backend"):
            MolecularReader.read(
                "3\n\nO  0  0  0\nH  0  0  1\nH  0  1  0\n",
                "xyz", backend="invalid",
            )

    # -- reader: non-XYZ formats ------------------------------------------

    def test_read_smiles(self):
        mol = MolecularReader.read("CCO", "smi")
        assert mol.GetNumAtoms() == 3

    def test_read_inchi(self):
        mol = MolecularReader.read("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "inchi")
        assert mol.GetNumAtoms() == 3

    def test_read_sdf(self):
        sdf = """methane
     RDKit          3D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6292    0.6292    0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6292   -0.6292    0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6292    0.6292   -0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6292   -0.6292   -0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
M  END
"""
        mol = MolecularReader.read(sdf, "sdf")
        assert mol.GetNumAtoms() == 5

    def test_read_mol_block(self):
        # Generate a proper MOL block, then re-read it
        xyz = "3\nwater\nO  0  0  0.1173\nH  0  0.7572 -0.4692\nH  0 -0.7572 -0.4692\n"
        mol = MolecularReader.read(xyz, "xyz")
        molblock = MemoryConverter.to_mol_block(mol)
        mol2 = MolecularReader.read(molblock, "mol")
        assert mol2.GetNumAtoms() == mol.GetNumAtoms()

    # ------------------------------------------------------------------
    # Charged molecules — fixtures
    # ------------------------------------------------------------------
    @pytest.fixture
    def cation_data(self):
        """Ethylammonium [CC-NH3]+ as (xyz_str, formal_charges_dict)."""
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("CC[NH3+]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        n_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
        return xyz, {n_idx: 1}

    @pytest.fixture
    def anion_data(self):
        """Ethoxide CH3-CH2-O- as (xyz_str, formal_charges_dict)."""
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("CC[O-]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        o_idx = next(a.GetIdx() for a in mol.GetAtoms()
                     if a.GetSymbol() == "O" and a.GetFormalCharge() == -1)
        return xyz, {o_idx: -1}

    @pytest.fixture
    def zwitterion_data(self):
        """Glycine zwitterion [NH3+]CC(=O)[O-] as (xyz_str, expected_per_atom_dict)."""
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("[NH3+]CC(=O)[O-]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        expected = {
            a.GetIdx(): a.GetFormalCharge()
            for a in mol.GetAtoms() if a.GetFormalCharge() != 0
        }
        return xyz, expected

    # -- Group A: formal_charges ------------------------------------------

    def test_formal_charges_cation_inchi(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        assert MemoryConverter.to_inchi(mol) == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_formal_charges_cation_inchi_fixed_h(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        inchi = MemoryConverter.to_inchi(mol, fixed_h=True)
        assert inchi == "InChI=1/C2H7N/c1-2-3/h2-3H2,1H3/p+1/fC2H8N/h3H/q+1"

    def test_formal_charges_cation_inchikey(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        assert MemoryConverter.to_inchikey(mol) == "QUSNBJAOOMFDIB-UHFFFAOYSA-O"

    def test_formal_charges_cation_smiles(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        smiles = MemoryConverter.to_smiles(mol)
        rdmol = Chem.MolFromSmiles(smiles)
        assert rdmol is not None and Chem.GetFormalCharge(rdmol) == 1
        assert Chem.MolToInchi(rdmol) == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_formal_charges_cation_mol_block_has_chg_line(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        assert "M  CHG" in MemoryConverter.to_mol_block(mol)

    def test_formal_charges_cation_rdkit_mol(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        assert Chem.GetFormalCharge(mol) == 1

    def test_formal_charges_anion_inchi(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        assert MemoryConverter.to_inchi(mol) == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_formal_charges_anion_inchi_fixed_h(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        assert MemoryConverter.to_inchi(mol, fixed_h=True) == "InChI=1/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_formal_charges_anion_inchikey(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        assert MemoryConverter.to_inchikey(mol) == "HHFAWKCIHAUFRX-UHFFFAOYSA-N"

    def test_formal_charges_anion_smiles(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        smiles = MemoryConverter.to_smiles(mol)
        rdmol = Chem.MolFromSmiles(smiles)
        assert rdmol is not None and Chem.GetFormalCharge(rdmol) == -1
        assert Chem.MolToInchi(rdmol) == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_formal_charges_anion_rdkit_mol(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        assert Chem.GetFormalCharge(mol) == -1

    def test_empty_formal_charges_equiv_none(self, test_xyz_string):
        mol_none = self._read(test_xyz_string)
        mol_empty = self._read(test_xyz_string, formal_charges={})
        assert MemoryConverter.to_inchi(mol_none) == MemoryConverter.to_inchi(mol_empty)

    # -- Group E: total_charge inference ----------------------------------

    def test_total_charge_cation_matches_formal_charges(self, cation_data):
        xyz, charges = cation_data
        mol_total = self._read(xyz, total_charge=1)
        mol_dict = self._read(xyz, formal_charges=charges)
        via_total = MemoryConverter.to_inchi(mol_total)
        via_dict = MemoryConverter.to_inchi(mol_dict)
        assert via_total == via_dict == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_total_charge_anion_matches_formal_charges(self, anion_data):
        xyz, charges = anion_data
        mol_total = self._read(xyz, total_charge=-1)
        mol_dict = self._read(xyz, formal_charges=charges)
        via_total = MemoryConverter.to_inchi(mol_total)
        via_dict = MemoryConverter.to_inchi(mol_dict)
        assert via_total == via_dict == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_total_charge_zwitterion(self, zwitterion_data):
        """Glycine zwitterion: total=0 but per-atom non-zero. Inference must
        find both the +1 N and -1 O without the caller specifying indices."""
        xyz, expected = zwitterion_data
        mol = self._read(xyz, total_charge=0)
        # Verify per-atom charges were correctly inferred
        inferred = {
            a.GetIdx(): a.GetFormalCharge()
            for a in mol.GetAtoms() if a.GetFormalCharge() != 0
        }
        assert inferred == expected
        # SMILES should carry both [N+] and [O-]
        smiles = MemoryConverter.to_smiles(mol)
        assert "[NH3+]" in smiles and "[O-]" in smiles

    def test_total_charge_smiles_cation(self, cation_data):
        xyz, _ = cation_data
        mol = self._read(xyz, total_charge=1)
        smiles = MemoryConverter.to_smiles(mol)
        rdmol = Chem.MolFromSmiles(smiles)
        assert rdmol is not None and Chem.GetFormalCharge(rdmol) == 1

    def test_total_charge_rdkit_mol(self, cation_data):
        xyz, _ = cation_data
        mol = self._read(xyz, total_charge=1)
        assert Chem.GetFormalCharge(mol) == 1

    def test_total_charge_and_formal_charges_consistent(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges, total_charge=1)
        assert MemoryConverter.to_inchi(mol) == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_total_charge_and_formal_charges_contradiction_raises(self, cation_data):
        xyz, charges = cation_data  # sum == +1
        with pytest.raises(ValueError, match="contradicts"):
            self._read(xyz, formal_charges=charges, total_charge=2)

    def test_wrong_total_charge_raises(self, cation_data):
        xyz, _ = cation_data
        with pytest.raises(ValueError):
            self._read(xyz, total_charge=0)  # cation geometry can't be neutral

    def test_total_charge_zero_neutral_equiv(self, test_xyz_string):
        mol_none = self._read(test_xyz_string)
        mol_zero = self._read(test_xyz_string, total_charge=0)
        assert MemoryConverter.to_inchi(mol_none) == MemoryConverter.to_inchi(mol_zero)

    # -- read/write round-trip: MOL block preserves charges ---------------

    def test_xyz_to_mol_to_inchi_same_as_direct_cation(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        via_direct = MemoryConverter.to_inchi(mol, fixed_h=True)
        molblock = MemoryConverter.to_mol_block(mol)
        mol2 = MolecularReader.read(molblock, "mol")
        via_mol = MemoryConverter.to_inchi(mol2, fixed_h=True)
        assert via_direct == via_mol

    def test_xyz_to_mol_to_inchi_same_as_direct_anion(self, anion_data):
        xyz, charges = anion_data
        mol = self._read(xyz, formal_charges=charges)
        via_direct = MemoryConverter.to_inchi(mol, fixed_h=True)
        molblock = MemoryConverter.to_mol_block(mol)
        mol2 = MolecularReader.read(molblock, "mol")
        via_mol = MemoryConverter.to_inchi(mol2, fixed_h=True)
        assert via_direct == via_mol

    def test_mol_to_xyz_roundtrip_atom_count(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        xyz_back = MemoryConverter.to_xyz(mol)
        assert int(xyz_back.strip().split('\n')[0]) == mol.GetNumAtoms()

    # -- Group F: backend consistency -------------------------------------

    def test_backend_inchi_consistency_neutral(self, test_xyz_string):
        mol_rdkit = self._read(test_xyz_string, backend="rdkit")
        mol_ob = self._read(test_xyz_string, backend="openbabel")
        assert MemoryConverter.to_inchi(mol_rdkit) == MemoryConverter.to_inchi(mol_ob)

    def test_backend_inchi_consistency_cation(self, cation_data):
        xyz, charges = cation_data
        mol_rdkit = self._read(xyz, formal_charges=charges, backend="rdkit")
        mol_ob = self._read(xyz, formal_charges=charges, backend="openbabel")
        assert MemoryConverter.to_inchi(mol_rdkit) == MemoryConverter.to_inchi(mol_ob)

    def test_backend_inchi_consistency_anion(self, anion_data):
        xyz, charges = anion_data
        mol_rdkit = self._read(xyz, formal_charges=charges, backend="rdkit")
        mol_ob = self._read(xyz, formal_charges=charges, backend="openbabel")
        assert MemoryConverter.to_inchi(mol_rdkit) == MemoryConverter.to_inchi(mol_ob)

    def test_backend_bond_order_matrix_connectivity(self, test_xyz_string):
        mol_rdkit = self._read(test_xyz_string, backend="rdkit")
        mol_ob = self._read(test_xyz_string, backend="openbabel")
        bom_rdkit = MemoryConverter.to_bond_order_matrix(mol_rdkit)
        bom_ob = MemoryConverter.to_bond_order_matrix(mol_ob)
        assert bom_rdkit.shape == bom_ob.shape
        assert np.array_equal(bom_rdkit > 0, bom_ob > 0)

    def test_backend_pdb_mol2_cif_roundtrip(self, cation_data):
        """PDB/MOL2/CIF round-trip InChI must match across backends."""
        from openbabel import pybel, openbabel

        xyz, charges = cation_data
        for fmt in ["pdb", "mol2", "cif"]:
            mol_rdkit = self._read(xyz, formal_charges=charges, backend="rdkit")
            mol_ob = self._read(xyz, formal_charges=charges, backend="openbabel")
            writer = getattr(MemoryConverter, f"to_{fmt}")
            fmt_rdkit = writer(mol_rdkit)
            fmt_ob = writer(mol_ob)
            mol_r = pybel.readstring(fmt, fmt_rdkit)
            mol_o = pybel.readstring(fmt, fmt_ob)
            ob_conv = openbabel.OBConversion()
            ob_conv.SetOutFormat("inchi")
            inchi_rdkit = ob_conv.WriteString(mol_r.OBMol).strip()
            inchi_ob = ob_conv.WriteString(mol_o.OBMol).strip()
            assert inchi_rdkit == inchi_ob, f"{fmt} round-trip InChI mismatch"

    # -- Group G: chirality -----------------------------------------------

    @pytest.fixture
    def chiral_xyz(self):
        """L-alanine XYZ from chiral SMILES, fixed-seed embedding."""
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](N)C(=O)O"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        return Chem.MolToXYZBlock(mol)

    def test_chirality_smiles_has_marker(self, chiral_xyz):
        mol = self._read(chiral_xyz, backend="rdkit")
        smiles = MemoryConverter.to_smiles(mol)
        assert "@" in smiles

    def test_chirality_inchi_has_chiral_layer(self, chiral_xyz):
        mol = self._read(chiral_xyz, backend="rdkit")
        inchi = MemoryConverter.to_inchi(mol)
        assert "/t" in inchi and "/m" in inchi

    def test_chirality_roundtrip(self, chiral_xyz):
        mol = self._read(chiral_xyz, backend="rdkit")
        smiles = MemoryConverter.to_smiles(mol)
        mol_rt = Chem.MolFromSmiles(smiles)
        assert mol_rt is not None
        assert MemoryConverter.to_inchi(mol) == Chem.MolToInchi(mol_rt)

    def test_chirality_both_backends_inchi_consistent(self, chiral_xyz):
        mol_rdkit = self._read(chiral_xyz, backend="rdkit")
        mol_ob = self._read(chiral_xyz, backend="openbabel")
        inchi_rdkit = MemoryConverter.to_inchi(mol_rdkit)
        inchi_ob = MemoryConverter.to_inchi(mol_ob)
        assert inchi_rdkit == inchi_ob, (
            f"Chiral InChI mismatch:\n  rdkit:     {inchi_rdkit}\n  openbabel: {inchi_ob}"
        )

    # -- Group H: canonical / fixed_h / SDF --------------------------------

    def test_smiles_non_canonical(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges)
        smiles_canon = MemoryConverter.to_smiles(mol, canonical=True)
        smiles_noncanon = MemoryConverter.to_smiles(mol, canonical=False)
        assert Chem.MolFromSmiles(smiles_canon) is not None
        assert Chem.MolFromSmiles(smiles_noncanon) is not None
        assert Chem.MolToInchi(Chem.MolFromSmiles(smiles_canon)) == \
            Chem.MolToInchi(Chem.MolFromSmiles(smiles_noncanon))

    def test_fixed_h_rdkit(self, cation_data):
        xyz, charges = cation_data
        mol = self._read(xyz, formal_charges=charges, backend="rdkit")
        inchi = MemoryConverter.to_inchi(mol, fixed_h=True)
        assert inchi.startswith("InChI=1/")

    def test_sdf_rdkit_backend_format(self, test_xyz_string):
        mol = self._read(test_xyz_string, backend="rdkit")
        sdf = MemoryConverter.to_sdf(mol)
        assert sdf.rstrip().endswith("$$$$")
        assert Chem.MolFromMolBlock(sdf, sanitize=True, removeHs=False) is not None
        from openbabel import pybel
        mol_ob = pybel.readstring("sdf", sdf)
        assert mol_ob.OBMol.NumAtoms() > 0

    # -- helpers -----------------------------------------------------------

    def _is_rdkit_available(self):
        try:
            from rdkit import Chem
            return True
        except ImportError:
            return False
