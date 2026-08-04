"""Integration tests for mol_conversion package"""

import pytest
import os
from pathlib import Path
from mol_conversion import MemoryConverter, MolecularReader, GCNEncoder, split_multiframe_xyz


class TestIntegration:
    """Integration tests for the entire package"""

    @pytest.fixture
    def test_xyz_file(self):
        test_dir = Path(__file__).parent / "data"
        return str(test_dir / "test.xyz")

    @pytest.fixture
    def test_xyz_string(self):
        test_file = Path(__file__).parent / "data" / "test.xyz"
        if test_file.exists():
            return test_file.read_text()
        else:
            pytest.skip(f"Test file {test_file} not found")

    def test_backend_consistency(self, test_xyz_file):
        if not os.path.exists(test_xyz_file):
            pytest.skip(f"Test file {test_xyz_file} not found")
        with open(test_xyz_file, 'r') as f:
            xyz = f.read()
        mol_rdkit = MolecularReader.read(xyz, "xyz", backend="rdkit")
        mol_ob = MolecularReader.read(xyz, "xyz", backend="openbabel")
        assert MemoryConverter.to_inchi(mol_rdkit) == MemoryConverter.to_inchi(mol_ob)

    def test_memory_conversion_roundtrip(self, test_xyz_file):
        if not os.path.exists(test_xyz_file):
            pytest.skip(f"Test file {test_xyz_file} not found")
        with open(test_xyz_file, 'r') as f:
            xyz = f.read()
        mol = MolecularReader.read(xyz, "xyz")
        molblock = MemoryConverter.to_mol_block(mol)
        assert len(molblock) > 0
        mol2 = MolecularReader.read(molblock, "mol")
        assert mol2.GetNumAtoms() == 70

    def test_gcn_with_memory_conversion(self, test_xyz_string):
        encoder = GCNEncoder.from_string(test_xyz_string, "xyz")
        encodings = encoder.encodings
        assert isinstance(encodings, dict)
        assert "gcn0" in encodings and "gcn1" in encodings and "gcn2" in encodings
        assert len(encodings["gcn0"]) == 70

    def test_multiframe_with_memory_conversion(self, test_xyz_string):
        frames = split_multiframe_xyz(test_xyz_string)
        assert len(frames) > 1
        for frame in frames:
            mol = MolecularReader.read(frame, "xyz")
            inchi = MemoryConverter.to_inchi(mol)
            assert isinstance(inchi, str) and len(inchi) > 0
            bom = MemoryConverter.to_bond_order_matrix(mol)
            assert bom.shape[0] > 0
            encoder = GCNEncoder.from_string(frame, "xyz")
            assert len(encoder.encodings["gcn0"]) == bom.shape[0]

    def test_complete_workflow(self, test_xyz_file):
        if not os.path.exists(test_xyz_file):
            pytest.skip(f"Test file {test_xyz_file} not found")
        with open(test_xyz_file, 'r') as f:
            xyz = f.read()

        mol = MolecularReader.read(xyz, "xyz")
        inchi = MemoryConverter.to_inchi(mol)
        inchikey = MemoryConverter.to_inchikey(mol)
        smiles = MemoryConverter.to_smiles(mol)
        molblock = MemoryConverter.to_mol_block(mol)
        sdf = MemoryConverter.to_sdf(mol)
        pdb = MemoryConverter.to_pdb(mol)
        encoder = GCNEncoder.from_string(xyz, "xyz")
        bom = MemoryConverter.to_bond_order_matrix(mol)

        assert isinstance(inchi, str) and len(inchi) > 0
        assert isinstance(inchikey, str) and len(inchikey) == 27
        assert isinstance(smiles, str) and len(smiles) > 0
        assert isinstance(molblock, str) and len(molblock) > 0
        assert isinstance(sdf, str) and len(sdf) > 0
        assert isinstance(pdb, str) and len(pdb) > 0
        assert isinstance(encoder.encodings, dict) and len(encoder.encodings) == 3
        assert isinstance(bom, object) and bom.size > 0

    def test_large_molecule_handling(self, test_xyz_string):
        mol = MolecularReader.read(test_xyz_string, "xyz")
        inchi = MemoryConverter.to_inchi(mol)
        assert isinstance(inchi, str) and len(inchi) > 0
        bom = MemoryConverter.to_bond_order_matrix(mol)
        assert bom.shape == (70, 70)
        encoder = GCNEncoder.from_string(test_xyz_string, "xyz")
        assert len(encoder.encodings["gcn0"]) == 70
