"""Tests for memory conversion module"""

import pytest
import numpy as np
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from mol_conversion import MemoryConverter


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
    
    def test_xyz_to_mol_string(self, test_xyz_string):
        """Test XYZ to MOL string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        mol_string = MemoryConverter.xyz_to_mol_string(test_xyz_string)
        assert isinstance(mol_string, str)
        assert len(mol_string) > 0
        # Basic MOL file validation
        assert "V2000" in mol_string or "M  END" in mol_string
    
    def test_xyz_to_rdkit_mol(self, test_xyz_string):
        """Test XYZ to RDKit Mol object conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        # Skip test if RDKit is not available
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")
        
        mol = MemoryConverter.xyz_to_rdkit_mol(test_xyz_string)
        assert mol is not None
        # Real file has 70 atoms
        assert mol.GetNumAtoms() == 70
        assert mol.GetNumBonds() > 0
    
    def test_xyz_to_rdkit_mol_invalid_xyz(self):
        """RDKit backend should raise for unknown elements; OB backend may pass."""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")

        # Skip test if RDKit is not available
        if not self._is_rdkit_available():
            pytest.skip("RDKit not available")

        invalid_xyz = """2
Invalid molecule
X    0.000000    0.000000    0.000000
Y    1.000000    0.000000    0.000000
"""

        # RDKit backend: should raise (unknown element)
        with pytest.raises(ValueError):
            MemoryConverter.xyz_to_rdkit_mol(invalid_xyz, backend="rdkit")

        # OB backend: may pass with unknown atoms (legacy behaviour)
        mol = MemoryConverter.xyz_to_rdkit_mol(invalid_xyz, backend="openbabel")
        assert mol is None or mol.GetNumAtoms() == 2
    
    def test_xyz_to_bond_order_matrix(self, test_xyz_string):
        """Test XYZ to bond order matrix conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        bond_matrix = MemoryConverter.xyz_to_bond_order_matrix(test_xyz_string)
        assert isinstance(bond_matrix, np.ndarray)
        # Real file has 70 atoms
        assert bond_matrix.shape == (70, 70)
        
        # Check diagonal is zero
        assert np.all(np.diag(bond_matrix) == 0)
        
        # Check matrix is symmetric
        assert np.allclose(bond_matrix, bond_matrix.T)
        
        # Should have some bonds (non-zero entries)
        assert np.sum(bond_matrix > 0) > 0
    
    def test_xyz_to_inchi_string(self, test_xyz_string):
        """Test XYZ to InChI string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        inchi = MemoryConverter.xyz_to_inchi_string(test_xyz_string)
        inchi_fixedh = MemoryConverter.xyz_to_inchi_string(test_xyz_string, fixed_h=True)
        assert isinstance(inchi, str)
        assert len(inchi) > 0
        assert inchi.startswith("InChI=1S/")
        assert isinstance(inchi_fixedh, str)
        assert len(inchi_fixedh) > 0
        assert inchi_fixedh.startswith("InChI=1/")
    
    def test_xyz_to_inchikey_string(self, test_xyz_string):
        """Test XYZ to InChIKey string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        inchikey = MemoryConverter.xyz_to_inchikey_string(test_xyz_string)
        assert isinstance(inchikey, str)
        assert len(inchikey) == 27  # Standard InChIKey length
    
    def test_xyz_to_smiles_string(self, test_xyz_string):
        """Test XYZ to SMILES string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        smiles = MemoryConverter.xyz_to_smiles_string(test_xyz_string)
        assert isinstance(smiles, str)
        assert len(smiles) > 0
    
    def test_xyz_to_sdf_string(self, test_xyz_string):
        """Test XYZ to SDF string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        sdf_string = MemoryConverter.xyz_to_sdf_string(test_xyz_string)
        assert isinstance(sdf_string, str)
        assert len(sdf_string) > 0
        # Basic SDF validation
        assert "V2000" in sdf_string or "M  END" in sdf_string
    
    def test_xyz_to_pdb_string(self, test_xyz_string):
        """Test XYZ to PDB string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        pdb_string = MemoryConverter.xyz_to_pdb_string(test_xyz_string)
        assert isinstance(pdb_string, str)
        assert len(pdb_string) > 0
        # Basic PDB validation
        assert "ATOM" in pdb_string or "HETATM" in pdb_string
    
    def test_xyz_to_mol2_string(self, test_xyz_string):
        """Test XYZ to MOL2 string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        mol2_string = MemoryConverter.xyz_to_mol2_string(test_xyz_string)
        assert isinstance(mol2_string, str)
        assert len(mol2_string) > 0
        # Basic MOL2 validation
        assert "@<TRIPOS>" in mol2_string
    
    def test_xyz_to_cif_string(self, test_xyz_string):
        """Test XYZ to CIF string conversion"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        cif_string = MemoryConverter.xyz_to_cif_string(test_xyz_string)
        assert isinstance(cif_string, str)
        assert len(cif_string) > 0
        # Basic CIF validation
        assert "data_" in cif_string
    
    def test_all_conversion_methods(self, test_xyz_string):
        """Test all conversion methods"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        
        # Test all conversion methods
        mol_string = MemoryConverter.xyz_to_mol_string(test_xyz_string)
        assert isinstance(mol_string, str) and len(mol_string) > 0
        
        bond_matrix = MemoryConverter.xyz_to_bond_order_matrix(test_xyz_string)
        assert isinstance(bond_matrix, np.ndarray) and bond_matrix.size > 0
        
        inchi = MemoryConverter.xyz_to_inchi_string(test_xyz_string)
        assert isinstance(inchi, str) and len(inchi) > 0
        
        inchikey = MemoryConverter.xyz_to_inchikey_string(test_xyz_string)
        assert isinstance(inchikey, str) and len(inchikey) == 27
        
        smiles = MemoryConverter.xyz_to_smiles_string(test_xyz_string)
        assert isinstance(smiles, str) and len(smiles) > 0
        
        sdf_string = MemoryConverter.xyz_to_sdf_string(test_xyz_string)
        assert isinstance(sdf_string, str) and len(sdf_string) > 0
        
        pdb_string = MemoryConverter.xyz_to_pdb_string(test_xyz_string)
        assert isinstance(pdb_string, str) and len(pdb_string) > 0
        
        mol2_string = MemoryConverter.xyz_to_mol2_string(test_xyz_string)
        assert isinstance(mol2_string, str) and len(mol2_string) > 0
        
        cif_string = MemoryConverter.xyz_to_cif_string(test_xyz_string)
        assert isinstance(cif_string, str) and len(cif_string) > 0
    
    def test_invalid_xyz_string(self):
        """Test conversion methods with invalid XYZ string"""
        # Skip test if Open Babel is not available
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")

        invalid_xyz = """1
Invalid atom
X    0.000000    0.000000    0.000000
"""

        # Should not raise exceptions for invalid input
        # The behavior depends on Open Babel's handling of unknown atoms
        try:
            mol_string = MemoryConverter.xyz_to_mol_string(invalid_xyz)
            assert isinstance(mol_string, str)
        except Exception:
            # It's acceptable if Open Babel raises an exception for invalid input
            pass

    # ------------------------------------------------------------------
    # Charged-molecule fixtures (cation + anion)
    # XYZ generated via RDKit EmbedMolecule with fixed seed for reproducibility.
    # ------------------------------------------------------------------
    @pytest.fixture
    def cation_data(self):
        """Ethylammonium [CC-NH3]+ as (xyz_str, formal_charges_dict)."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("CC[NH3+]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        n_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
        return xyz, {n_idx: 1}

    @pytest.fixture
    def anion_data(self):
        """Ethoxide CH3-CH2-O- as (xyz_str, formal_charges_dict).

        Chosen over carboxylates (e.g. acetate) because the C-O bond is
        unambiguous: there is no resonance for OB's geometry-based bond
        perception to misassign.
        """
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("CC[O-]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        o_idx = next(a.GetIdx() for a in mol.GetAtoms()
                     if a.GetSymbol() == "O" and a.GetFormalCharge() == -1)
        return xyz, {o_idx: -1}

    # ------------------------------------------------------------------
    # Group A: XYZ + formal_charges
    # ------------------------------------------------------------------
    def test_xyz_to_inchi_string_cation(self, cation_data):
        xyz, charges = cation_data
        inchi = MemoryConverter.xyz_to_inchi_string(xyz, formal_charges=charges)
        assert inchi == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_xyz_to_inchi_string_cation_fixed_h(self, cation_data):
        xyz, charges = cation_data
        inchi = MemoryConverter.xyz_to_inchi_string(xyz, fixed_h=True, formal_charges=charges)
        assert inchi == "InChI=1/C2H7N/c1-2-3/h2-3H2,1H3/p+1/fC2H8N/h3H/q+1"

    def test_xyz_to_inchikey_string_cation(self, cation_data):
        xyz, charges = cation_data
        key = MemoryConverter.xyz_to_inchikey_string(xyz, formal_charges=charges)
        assert key == "QUSNBJAOOMFDIB-UHFFFAOYSA-O"

    def test_xyz_to_smiles_string_cation(self, cation_data):
        """Cation SMILES represents [NH3+] (canonicalisation may differ by backend)."""
        xyz, charges = cation_data
        smiles = MemoryConverter.xyz_to_smiles_string(xyz, formal_charges=charges)
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == 1
        # Verify via InChI that it is the right molecule
        inchi = Chem.MolToInchi(mol)
        assert inchi == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_xyz_to_rdkit_mol_cation(self, cation_data):
        xyz, charges = cation_data
        mol = MemoryConverter.xyz_to_rdkit_mol(xyz, formal_charges=charges)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == 1

    def test_xyz_to_mol_string_cation(self, cation_data):
        """MOL block must carry the charge as an M CHG line."""
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        assert "M  CHG" in molblock

    def test_xyz_to_inchi_string_anion(self, anion_data):
        xyz, charges = anion_data
        inchi = MemoryConverter.xyz_to_inchi_string(xyz, formal_charges=charges)
        assert inchi == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_xyz_to_inchi_string_anion_fixed_h(self, anion_data):
        xyz, charges = anion_data
        inchi = MemoryConverter.xyz_to_inchi_string(xyz, fixed_h=True, formal_charges=charges)
        assert inchi == "InChI=1/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_xyz_to_inchikey_string_anion(self, anion_data):
        xyz, charges = anion_data
        key = MemoryConverter.xyz_to_inchikey_string(xyz, formal_charges=charges)
        assert key == "HHFAWKCIHAUFRX-UHFFFAOYSA-N"

    def test_xyz_to_smiles_string_anion(self, anion_data):
        xyz, charges = anion_data
        smiles = MemoryConverter.xyz_to_smiles_string(xyz, formal_charges=charges)
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == -1
        inchi = Chem.MolToInchi(mol)
        assert inchi == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_xyz_to_rdkit_mol_anion(self, anion_data):
        xyz, charges = anion_data
        mol = MemoryConverter.xyz_to_rdkit_mol(xyz, formal_charges=charges)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == -1

    # ------------------------------------------------------------------
    # Group B: molblock_to_* (new methods, cation only)
    # ------------------------------------------------------------------
    def test_molblock_to_inchi_string(self, cation_data):
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        inchi = MemoryConverter.molblock_to_inchi_string(molblock)
        assert inchi == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_molblock_to_inchikey_string(self, cation_data):
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        assert MemoryConverter.molblock_to_inchikey_string(molblock) == "QUSNBJAOOMFDIB-UHFFFAOYSA-O"

    def test_molblock_to_smiles_string(self, cation_data):
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        smiles = MemoryConverter.molblock_to_smiles_string(molblock)
        rdmol = Chem.MolFromSmiles(smiles)
        assert rdmol is not None and Chem.GetFormalCharge(rdmol) == 1

    def test_molblock_to_rdkit_mol(self, cation_data):
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        mol = MemoryConverter.molblock_to_rdkit_mol(molblock)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == 1

    def test_molblock_to_xyz_string(self, cation_data):
        xyz, charges = cation_data
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        xyz_back = MemoryConverter.molblock_to_xyz_string(molblock)
        assert int(xyz_back.strip().split('\n')[0]) == 11

    # ------------------------------------------------------------------
    # Group C: cross-path consistency (the original bug's regression test)
    # ------------------------------------------------------------------
    def test_xyz_path_matches_molblock_path_cation(self, cation_data):
        xyz, charges = cation_data
        via_xyz = MemoryConverter.xyz_to_inchi_string(xyz, fixed_h=True, formal_charges=charges)
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        via_mol = MemoryConverter.molblock_to_inchi_string(molblock, fixed_h=True)
        assert via_xyz == via_mol

    def test_xyz_path_matches_molblock_path_anion(self, anion_data):
        xyz, charges = anion_data
        via_xyz = MemoryConverter.xyz_to_inchi_string(xyz, fixed_h=True, formal_charges=charges)
        molblock = MemoryConverter.xyz_to_mol_string(xyz, formal_charges=charges)
        via_mol = MemoryConverter.molblock_to_inchi_string(molblock, fixed_h=True)
        assert via_xyz == via_mol

    # ------------------------------------------------------------------
    # Group E: XYZ + total_charge (RDKit xyz2mol inference)
    # ------------------------------------------------------------------
    @pytest.fixture
    def zwitterion_data(self):
        """Glycine zwitterion [NH3+]CC(=O)[O-] as (xyz_str, expected_per_atom_dict).

        Total charge is 0 but two atoms carry non-zero formal charges; this is
        the case where total_charge mode shines, since specifying the per-atom
        dict requires the user to know the N and O indices ahead of time.
        """
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("[NH3+]CC(=O)[O-]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        expected = {
            a.GetIdx(): a.GetFormalCharge()
            for a in mol.GetAtoms() if a.GetFormalCharge() != 0
        }
        return xyz, expected

    def test_total_charge_cation_matches_formal_charges(self, cation_data):
        """xyz_to_inchi(total_charge=+1) should match the formal_charges path."""
        xyz, charges = cation_data
        via_total = MemoryConverter.xyz_to_inchi_string(xyz, total_charge=1)
        via_dict = MemoryConverter.xyz_to_inchi_string(xyz, formal_charges=charges)
        assert via_total == via_dict == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_total_charge_anion_matches_formal_charges(self, anion_data):
        xyz, charges = anion_data
        via_total = MemoryConverter.xyz_to_inchi_string(xyz, total_charge=-1)
        via_dict = MemoryConverter.xyz_to_inchi_string(xyz, formal_charges=charges)
        assert via_total == via_dict == "InChI=1S/C2H5O/c1-2-3/h2H2,1H3/q-1"

    def test_total_charge_zwitterion(self, zwitterion_data):
        """Glycine zwitterion: total=0 but per-atom non-zero. Inference must
        find both the +1 N and -1 O without the caller specifying indices."""
        xyz, expected = zwitterion_data
        inferred = MemoryConverter._infer_formal_charges(xyz, total_charge=0)
        assert inferred == expected
        # Round-trip through OB: SMILES should carry both [N+] and [O-]
        smiles = MemoryConverter.xyz_to_smiles_string(xyz, total_charge=0)
        assert "[NH3+]" in smiles and "[O-]" in smiles

    def test_total_charge_smiles_cation(self, cation_data):
        xyz, _ = cation_data
        smiles = MemoryConverter.xyz_to_smiles_string(xyz, total_charge=1)
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == 1

    def test_total_charge_rdkit_mol_cation(self, cation_data):
        xyz, _ = cation_data
        mol = MemoryConverter.xyz_to_rdkit_mol(xyz, total_charge=1)
        assert Chem.GetFormalCharge(mol) == 1

    def test_total_charge_and_formal_charges_consistent(self, cation_data):
        """Passing both with matching sum should succeed (no spurious error)."""
        xyz, charges = cation_data
        inchi = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, total_charge=1
        )
        assert inchi == "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3/p+1"

    def test_total_charge_and_formal_charges_contradiction_raises(self, cation_data):
        """sum(formal_charges) != total_charge is a genuine input error."""
        xyz, charges = cation_data  # sum == +1
        with pytest.raises(ValueError, match="contradicts"):
            MemoryConverter.xyz_to_inchi_string(
                xyz, formal_charges=charges, total_charge=2
            )

    def test_wrong_total_charge_raises(self, cation_data):
        """RDKit's DetermineBonds raises when total_charge is inconsistent
        with what the geometry can support; we propagate that unchanged."""
        xyz, _ = cation_data
        with pytest.raises(ValueError):
            MemoryConverter.xyz_to_inchi_string(xyz, total_charge=0)

    def test_total_charge_zero_neutral_equiv_no_charge(self, test_xyz_string):
        """For a neutral molecule, total_charge=0 should yield the same
        InChI as not specifying any charge info."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        inchi_none = MemoryConverter.xyz_to_inchi_string(test_xyz_string)
        inchi_zero = MemoryConverter.xyz_to_inchi_string(test_xyz_string, total_charge=0)
        assert inchi_none == inchi_zero

    # ------------------------------------------------------------------
    # Group D: edge cases / backward compat
    # ------------------------------------------------------------------
    def test_empty_formal_charges_equiv_none(self, test_xyz_string):
        """formal_charges={} should produce the same output as formal_charges=None."""
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        inchi_none = MemoryConverter.xyz_to_inchi_string(test_xyz_string)
        inchi_empty = MemoryConverter.xyz_to_inchi_string(test_xyz_string, formal_charges={})
        assert inchi_none == inchi_empty

    def test_neutral_methods_backward_compat(self, test_xyz_string):
        """All XYZ-source methods callable with positional XYZ arg only."""
        if not self._is_openbabel_available():
            pytest.skip("Open Babel not available")
        MemoryConverter.xyz_to_mol_string(test_xyz_string)
        MemoryConverter.xyz_to_rdkit_mol(test_xyz_string)
        MemoryConverter.xyz_to_inchi_string(test_xyz_string)
        MemoryConverter.xyz_to_inchikey_string(test_xyz_string)
        MemoryConverter.xyz_to_smiles_string(test_xyz_string)
        MemoryConverter.xyz_to_bond_order_matrix(test_xyz_string)
        MemoryConverter.xyz_to_sdf_string(test_xyz_string)
        MemoryConverter.xyz_to_pdb_string(test_xyz_string)
        MemoryConverter.xyz_to_mol2_string(test_xyz_string)

    # ------------------------------------------------------------------
    # Group F: backend parameter
    # ------------------------------------------------------------------
    def test_backend_inchi_consistency_neutral(self, test_xyz_string):
        """Both backends must produce the same InChI for the same XYZ input."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        inchi_rdkit = MemoryConverter.xyz_to_inchi_string(test_xyz_string, backend="rdkit")
        inchi_ob = MemoryConverter.xyz_to_inchi_string(test_xyz_string, backend="openbabel")
        assert inchi_rdkit == inchi_ob

    def test_backend_inchi_consistency_cation(self, cation_data):
        xyz, charges = cation_data
        inchi_rdkit = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, backend="rdkit"
        )
        inchi_ob = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, backend="openbabel"
        )
        assert inchi_rdkit == inchi_ob

    def test_backend_inchi_consistency_anion(self, anion_data):
        xyz, charges = anion_data
        inchi_rdkit = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, backend="rdkit"
        )
        inchi_ob = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, backend="openbabel"
        )
        assert inchi_rdkit == inchi_ob

    def test_backend_bond_order_matrix_consistency(self, test_xyz_string):
        """Both backends must agree on connectivity (same non-zero pattern).
        Exact bond orders may differ for aromatic bonds (OB encodes as 5,
        RDKit as 1)."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        bom_rdkit = MemoryConverter.xyz_to_bond_order_matrix(test_xyz_string, backend="rdkit")
        bom_ob = MemoryConverter.xyz_to_bond_order_matrix(test_xyz_string, backend="openbabel")
        assert bom_rdkit.shape == bom_ob.shape
        # Same connectivity: bonds exist in the same positions
        assert np.array_equal(bom_rdkit > 0, bom_ob > 0)

    def test_invalid_backend_raises(self):
        with pytest.raises(ValueError, match="Unknown backend"):
            MemoryConverter.xyz_to_smiles_string(
                "3\n\nO  0  0  0\nH  0  0  1\nH  0  1  0\n", backend="invalid"
            )

    def test_backend_rdkit_mol_shortcircuit(self, cation_data):
        """xyz_to_rdkit_mol(backend='rdkit') returns directly from DetermineBonds."""
        xyz, charges = cation_data
        mol = MemoryConverter.xyz_to_rdkit_mol(xyz, formal_charges=charges, backend="rdkit")
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == 1

    # ------------------------------------------------------------------
    # Group G: chirality preservation (embedChiral=True)
    # ------------------------------------------------------------------
    @pytest.fixture
    def chiral_xyz(self):
        """L-alanine XYZ from chiral SMILES, fixed-seed embedding."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](N)C(=O)O"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        return Chem.MolToXYZBlock(mol)

    def test_backend_chirality_smiles_has_marker(self, chiral_xyz):
        """RDKit backend must include @@ or @ marker for a chiral molecule."""
        smiles = MemoryConverter.xyz_to_smiles_string(chiral_xyz, backend="rdkit")
        assert "@" in smiles, f"Expected chiral marker in SMILES, got: {smiles}"

    def test_backend_chirality_inchi_has_chiral_layer(self, chiral_xyz):
        """InChI from RDKit backend must carry the chiral layer (/t.../m...)."""
        inchi = MemoryConverter.xyz_to_inchi_string(chiral_xyz, backend="rdkit")
        assert "/t" in inchi, f"Expected chiral layer /t in InChI, got: {inchi}"
        assert "/m" in inchi, f"Expected stereo layer /m in InChI, got: {inchi}"

    def test_backend_chirality_roundtrip(self, chiral_xyz):
        """SMILES→Mol→InChI round-trip via RDKit must be chemically consistent."""
        smiles = MemoryConverter.xyz_to_smiles_string(chiral_xyz, backend="rdkit")
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        # Round-trip InChI should match direct InChI
        inchi_direct = MemoryConverter.xyz_to_inchi_string(chiral_xyz, backend="rdkit")
        inchi_roundtrip = Chem.MolToInchi(mol)
        assert inchi_direct == inchi_roundtrip

    def test_backend_chirality_both_backends_inchi_consistent(self, chiral_xyz):
        """Both backends must agree on InChI (including chiral layer)."""
        inchi_rdkit = MemoryConverter.xyz_to_inchi_string(chiral_xyz, backend="rdkit")
        inchi_ob = MemoryConverter.xyz_to_inchi_string(chiral_xyz, backend="openbabel")
        assert inchi_rdkit == inchi_ob, (
            f"Chiral InChI mismatch:\n  rdkit:     {inchi_rdkit}\n  openbabel: {inchi_ob}"
        )

    def test_backend_pdb_mol2_cif_roundtrip(self, cation_data):
        """PDB/MOL2/CIF → InChI round-trip must match across backends."""
        from openbabel import pybel, openbabel

        xyz, charges = cation_data
        for fmt in ["pdb", "mol2", "cif"]:
            method = getattr(MemoryConverter, f"xyz_to_{fmt}_string")
            fmt_rdkit = method(xyz, formal_charges=charges, backend="rdkit")
            fmt_ob = method(xyz, formal_charges=charges, backend="openbabel")
            mol_rdkit = pybel.readstring(fmt, fmt_rdkit)
            mol_ob = pybel.readstring(fmt, fmt_ob)
            ob_conv = openbabel.OBConversion()
            ob_conv.SetOutFormat("inchi")
            inchi_rdkit = ob_conv.WriteString(mol_rdkit.OBMol).strip()
            inchi_ob = ob_conv.WriteString(mol_ob.OBMol).strip()
            assert inchi_rdkit == inchi_ob, f"{fmt} round-trip InChI mismatch"

    # ------------------------------------------------------------------
    # Group H: canonical=False, fixed_h + RDKit, SDF format
    # ------------------------------------------------------------------
    def test_smiles_non_canonical(self, cation_data):
        """canonical=False SMILES must be valid and chemically equivalent."""
        xyz, charges = cation_data
        smiles_canon = MemoryConverter.xyz_to_smiles_string(
            xyz, formal_charges=charges, canonical=True
        )
        smiles_noncanon = MemoryConverter.xyz_to_smiles_string(
            xyz, formal_charges=charges, canonical=False
        )
        assert Chem.MolFromSmiles(smiles_canon) is not None
        assert Chem.MolFromSmiles(smiles_noncanon) is not None
        assert Chem.MolToInchi(Chem.MolFromSmiles(smiles_canon)) == Chem.MolToInchi(
            Chem.MolFromSmiles(smiles_noncanon)
        )

    def test_backend_fixed_h_rdkit(self, cation_data):
        """fixed_h=True with RDKit backend must produce InChI=1/ prefix."""
        xyz, charges = cation_data
        inchi = MemoryConverter.xyz_to_inchi_string(
            xyz, formal_charges=charges, backend="rdkit", fixed_h=True
        )
        assert inchi.startswith("InChI=1/")

    def test_sdf_rdkit_backend_format(self, test_xyz_string):
        """RDKit backend SDF must end with $$$$ and be readable as SDF."""
        if not self._is_openbabel_available() or not self._is_rdkit_available():
            pytest.skip("Open Babel or RDKit not available")
        sdf = MemoryConverter.xyz_to_sdf_string(test_xyz_string, backend="rdkit")
        assert sdf.rstrip().endswith("$$$$")
        assert Chem.MolFromMolBlock(sdf, sanitize=True, removeHs=False) is not None
        from openbabel import pybel
        mol = pybel.readstring("sdf", sdf)
        assert mol.OBMol.NumAtoms() > 0

    def _is_openbabel_available(self):
        """Check if Open Babel Python bindings are available"""
        try:
            from openbabel import pybel
            return True
        except ImportError:
            return False
    
    def _is_rdkit_available(self):
        """Check if RDKit is available"""
        try:
            from rdkit import Chem
            return True
        except ImportError:
            return False