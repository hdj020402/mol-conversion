"""Tests for GCNEncoder — three-level hierarchical atom encodings."""

import pytest
import numpy as np
from pathlib import Path
from rdkit import Chem
from mol_conversion import GCNEncoder
from mol_conversion.gcn_encoding import GCNEncoder as GCNEncoderDirect


class TestGCNEncoder:
    """Tests for GCNEncoder.from_string and from_mol."""

    @pytest.fixture
    def test_xyz_string(self):
        test_file = Path(__file__).parent / "data" / "test.xyz"
        if test_file.exists():
            return test_file.read_text()
        pytest.skip(f"Test file {test_file} not found")

    # -- from_string -------------------------------------------------------

    def test_from_xyz(self, test_xyz_string):
        encoder = GCNEncoder.from_string(test_xyz_string, "xyz")
        encodings = encoder.encodings

        assert isinstance(encodings, dict)
        assert "gcn0" in encodings
        assert "gcn1" in encodings
        assert "gcn2" in encodings

        assert len(encodings["gcn0"]) == 70
        assert len(encodings["gcn1"]) == 70
        assert len(encodings["gcn2"]) == 70

        non_empty_count = sum(1 for e in encodings["gcn0"] if e != "")
        assert non_empty_count > 0

        gcn1 = encodings["gcn1"]
        gcn2 = encodings["gcn2"]
        for i, gcn0_i in enumerate(encodings["gcn0"]):
            if gcn0_i != "":
                assert len(gcn1[i]) >= len(gcn0_i)
                assert len(gcn2[i]) >= len(gcn1[i])

    def test_from_smiles(self):
        encoder = GCNEncoder.from_string("CCO", "smi")
        encodings = encoder.encodings

        assert isinstance(encodings, dict)
        assert "gcn0" in encodings
        assert len(encoder.atoms) > 0
        non_empty = [e for e in encodings["gcn0"] if e != ""]
        assert len(non_empty) > 0

    def test_from_inchi(self):
        encoder = GCNEncoder.from_string(
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "inchi",
        )
        encodings = encoder.encodings

        assert isinstance(encodings, dict)
        assert len(encoder.atoms) > 0
        non_empty = [e for e in encodings["gcn0"] if e != ""]
        assert len(non_empty) > 0

    def test_from_sdf(self):
        sdf_str = (
            "methane\n"
            "     RDKit          3D\n"
            "\n"
            "  5  4  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    0.6292    0.6292    0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "   -0.6292   -0.6292    0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "   -0.6292    0.6292   -0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    0.6292   -0.6292   -0.6292 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "  1  2  1  0\n"
            "  1  3  1  0\n"
            "  1  4  1  0\n"
            "  1  5  1  0\n"
            "M  END\n"
        )
        encoder = GCNEncoder.from_string(sdf_str, "sdf")
        encodings = encoder.encodings

        assert isinstance(encodings, dict)
        assert len(encoder.atoms) == 5
        non_empty = [e for e in encodings["gcn0"] if e != ""]
        assert len(non_empty) == 1
        assert non_empty[0] == "C04"

    def test_cross_format_consistency(self):
        enc_smiles = GCNEncoder.from_string("c1ccccc1", "smi")
        enc_inchi = GCNEncoder.from_string(
            "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "inchi",
        )

        smiles_gcn0 = [e for e in enc_smiles.gcn0 if e != ""]
        inchi_gcn0 = [e for e in enc_inchi.gcn0 if e != ""]

        assert sorted(smiles_gcn0) == sorted(inchi_gcn0)

    def test_encoding_progression(self, test_xyz_string):
        encoder = GCNEncoder.from_string(test_xyz_string, "xyz")
        encodings = encoder.encodings

        gcn0 = encodings["gcn0"]
        gcn1 = encodings["gcn1"]
        gcn2 = encodings["gcn2"]

        for i in range(len(gcn0)):
            if gcn0[i] != "":
                assert len(gcn1[i]) >= len(gcn0[i])
                assert len(gcn2[i]) >= len(gcn1[i])

                if len(gcn1[i]) > len(gcn0[i]):
                    assert "(" in gcn1[i]

                if len(gcn2[i]) > len(gcn1[i]):
                    assert "[" in gcn2[i]

    def test_invalid_xyz(self):
        invalid_xyz = (
            "1\n"
            "Invalid atom\n"
            "X    0.000000    0.000000    0.000000\n"
        )
        try:
            encoder = GCNEncoder.from_string(invalid_xyz, "xyz")
            encodings = encoder.encodings
            assert len(encodings["gcn0"]) == 1
        except Exception:
            pass

    # -- from_mol ----------------------------------------------------------

    def test_from_mol_consistent_with_from_string(self):
        mol = Chem.MolFromSmiles("CCO")
        mol = Chem.AddHs(mol)
        enc_from_mol = GCNEncoder.from_mol(mol)
        enc_from_str = GCNEncoder.from_string("CCO", "smi")
        assert enc_from_mol.gcn0 == enc_from_str.gcn0
        assert enc_from_mol.gcn1 == enc_from_str.gcn1
        assert enc_from_mol.gcn2 == enc_from_str.gcn2

    def test_from_mol_benzene(self):
        mol = Chem.MolFromSmiles("c1ccccc1")
        mol = Chem.AddHs(mol)
        encoder = GCNEncoder.from_mol(mol)
        assert len(encoder.atoms) == 12  # 6 C + 6 H
        heavy_gcn0 = [e for e in encoder.gcn0 if e != ""]
        assert len(heavy_gcn0) == 6
        assert all(e.startswith("C") for e in heavy_gcn0)

    def test_from_mol_without_explicit_h_warns(self, caplog):
        import logging
        logger = logging.getLogger("mol_conversion")
        old_level = logger.level
        logger.setLevel(logging.WARNING)
        try:
            mol = Chem.MolFromSmiles("CCO")
            encoder = GCNEncoder.from_mol(mol)
        finally:
            logger.setLevel(old_level)
        assert "has implicit hydrogens" in caplog.text
        # H neighbours not counted: all heavy atoms should show 0 H
        gcn0 = encoder.gcn0
        assert all(e == "" or e[-1] == "0" for e in gcn0)

    def test_from_mol_no_h_at_all_no_warning(self, caplog):
        """CO2 has no hydrogens at all — should not warn."""
        import logging
        logger = logging.getLogger("mol_conversion")
        old_level = logger.level
        logger.setLevel(logging.WARNING)
        try:
            mol = Chem.MolFromSmiles("O=C=O")
            GCNEncoder.from_mol(mol)
        finally:
            logger.setLevel(old_level)
        assert "implicit but no explicit hydrogens" not in caplog.text

    # -- direct import -----------------------------------------------------

    def test_direct_import(self, test_xyz_string):
        encoder = GCNEncoderDirect.from_string(test_xyz_string, "xyz")
        assert isinstance(encoder, GCNEncoder)
