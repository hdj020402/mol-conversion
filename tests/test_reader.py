"""Tests for MolecularReader — unified molecular format reader."""

import pytest
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from mol_conversion import MolecularReader


class TestMolecularReader:
    """Tests for MolecularReader.read() covering all 8 formats, both
    backends, format routing, and error cases."""

    # -- fixtures ----------------------------------------------------------

    @pytest.fixture
    def test_xyz_string(self):
        test_file = Path(__file__).parent / "data" / "test.xyz"
        if test_file.exists():
            return test_file.read_text()
        pytest.skip(f"Test file {test_file} not found")

    @pytest.fixture
    def water_xyz(self):
        return (
            "3\n"
            "water\n"
            "O    0.000000    0.000000    0.117300\n"
            "H    0.000000    0.757200   -0.469200\n"
            "H    0.000000   -0.757200   -0.469200\n"
        )

    @pytest.fixture
    def multi_frame_xyz(self):
        return (
            "3\n"
            "frame 1: water\n"
            "O    0.000000    0.000000    0.000000\n"
            "H    0.000000    0.000000    1.000000\n"
            "H    0.000000    1.000000    0.000000\n"
            "7\n"
            "frame 2: ethanol\n"
            "C    1.381157    0.209710    1.978440\n"
            "C    1.326816    0.000000    0.469020\n"
            "H    2.418163    0.209710    2.345014\n"
            "H    0.840388   -0.585457    2.512273\n"
            "H    0.927732    1.169842    2.265422\n"
            "H    1.780241   -0.960131    0.182037\n"
            "H    1.867585    0.795167   -0.064813\n"
        )

    @pytest.fixture
    def methane_sdf(self):
        return (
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

    @pytest.fixture
    def charged_xyz_rdkit(self):
        """Ethylammonium XYZ + total_charge via RDKit SMILES embedding."""
        mol = Chem.AddHs(Chem.MolFromSmiles("CC[NH3+]"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)
        xyz = Chem.MolToXYZBlock(mol)
        n_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "N")
        return xyz, {n_idx: 1}, 1

    @pytest.fixture
    def water_mol_block(self):
        """MOL block generated from water XYZ → reader → to_mol_block."""
        xyz = (
            "3\n"
            "water\n"
            "O    0.000000    0.000000    0.117300\n"
            "H    0.000000    0.757200   -0.469200\n"
            "H    0.000000   -0.757200   -0.469200\n"
        )
        from mol_conversion import MemoryConverter
        mol = MolecularReader.read(xyz, "xyz")
        return MemoryConverter.to_mol_block(mol)

    @pytest.fixture
    def pdb_string(self):
        return (
            "HETATM    1  O   HOH A   1       0.000   0.000   0.117  "
            "1.00  0.00           O\n"
            "HETATM    2  H   HOH A   1       0.000   0.757  -0.469  "
            "1.00  0.00           H\n"
            "HETATM    3  H   HOH A   1       0.000  -0.757  -0.469  "
            "1.00  0.00           H\n"
            "CONECT    1    2    3\n"
            "END\n"
        )

    # -- format routing / validation --------------------------------------

    def test_unknown_format_raises(self):
        with pytest.raises(ValueError, match="Unknown format"):
            MolecularReader.read("CCO", "xyz_super")

    def test_invalid_backend_raises(self, water_xyz):
        with pytest.raises(ValueError, match="Unknown backend"):
            MolecularReader.read(water_xyz, "xyz", backend="gaussian")

    @pytest.mark.parametrize("fmt", ["smi", "SMI", "Smi"])
    def test_format_case_insensitive(self, fmt):
        mol = MolecularReader.read("CCO", fmt)
        assert mol.GetNumAtoms() == 3

    # -- XYZ + RDKit backend ----------------------------------------------

    def test_read_xyz_basic(self, test_xyz_string):
        mol = MolecularReader.read(test_xyz_string, "xyz")
        assert mol.GetNumAtoms() == 70
        assert mol.GetNumBonds() > 0

    def test_read_xyz_water(self, water_xyz):
        mol = MolecularReader.read(water_xyz, "xyz")
        assert mol.GetNumAtoms() == 3
        assert mol.GetNumBonds() == 2

    def test_read_xyz_with_total_charge(self, charged_xyz_rdkit):
        xyz, _, total_charge = charged_xyz_rdkit
        mol = MolecularReader.read(xyz, "xyz", total_charge=total_charge)
        assert Chem.GetFormalCharge(mol) == 1

    def test_read_xyz_max_iterations_forwarded_rdkit(
        self, charged_xyz_rdkit, monkeypatch
    ):
        from mol_conversion import reader as reader_module

        calls = []

        def fake_determine_bonds(mol, **kwargs):
            calls.append(kwargs)

        monkeypatch.setattr(
            reader_module.rdDetermineBonds, "DetermineBonds", fake_determine_bonds
        )
        xyz, _, total_charge = charged_xyz_rdkit
        MolecularReader.read(
            xyz, "xyz", total_charge=total_charge, max_iterations=5,
        )
        assert calls == [{"charge": total_charge, "maxIterations": 5}]

    def test_read_xyz_formal_charges_ignored_with_warning(self, water_xyz, caplog):
        import logging
        logger = logging.getLogger("mol_conversion")
        old_level = logger.level
        logger.setLevel(logging.WARNING)
        try:
            MolecularReader.read(water_xyz, "xyz", formal_charges={0: 1})
        finally:
            logger.setLevel(old_level)
        assert "formal_charges is ignored" in caplog.text

    def test_read_xyz_charge_contradiction_raises(self, charged_xyz_rdkit):
        xyz, charges, _ = charged_xyz_rdkit
        with pytest.raises(ValueError, match="contradicts"):
            MolecularReader.read(
                xyz, "xyz", formal_charges=charges, total_charge=2,
            )

    def test_read_xyz_invalid_element_rdkit_raises(self):
        invalid_xyz = (
            "2\n"
            "invalid\n"
            "Xx    0.000000    0.000000    0.000000\n"
            "Yy    1.000000    0.000000    0.000000\n"
        )
        with pytest.raises(ValueError):
            MolecularReader.read(invalid_xyz, "xyz", backend="rdkit")

    def test_read_xyz_multi_frame_uses_first_only(self, multi_frame_xyz):
        mol = MolecularReader.read(multi_frame_xyz, "xyz")
        assert mol.GetNumAtoms() == 3

    def test_read_xyz_default_backend_is_rdkit(self, water_xyz):
        mol_rdkit_explicit = MolecularReader.read(water_xyz, "xyz", backend="rdkit")
        mol_default = MolecularReader.read(water_xyz, "xyz")
        from mol_conversion import MemoryConverter
        assert (
            MemoryConverter.to_inchi(mol_rdkit_explicit)
            == MemoryConverter.to_inchi(mol_default)
        )

    # -- XYZ + Open Babel backend -----------------------------------------

    def test_read_xyz_ob_basic(self, test_xyz_string):
        mol = MolecularReader.read(test_xyz_string, "xyz", backend="openbabel")
        assert mol.GetNumAtoms() == 70
        assert mol.GetNumBonds() > 0

    def test_read_xyz_ob_with_formal_charges(self, charged_xyz_rdkit):
        xyz, charges, _ = charged_xyz_rdkit
        mol = MolecularReader.read(
            xyz, "xyz", backend="openbabel", formal_charges=charges,
        )
        assert Chem.GetFormalCharge(mol) == 1

    def test_read_xyz_ob_with_total_charge_infers_charges(self, charged_xyz_rdkit):
        xyz, _, total_charge = charged_xyz_rdkit
        mol = MolecularReader.read(
            xyz, "xyz", backend="openbabel", total_charge=total_charge,
        )
        assert Chem.GetFormalCharge(mol) == 1

    def test_read_xyz_ob_total_charge_forwards_max_iterations(
        self, charged_xyz_rdkit, monkeypatch
    ):
        from mol_conversion import reader as reader_module

        calls = []

        def fake_determine_bonds(mol, **kwargs):
            calls.append(kwargs)

        monkeypatch.setattr(
            reader_module.rdDetermineBonds, "DetermineBonds", fake_determine_bonds
        )
        xyz, _, total_charge = charged_xyz_rdkit
        MolecularReader.read(
            xyz, "xyz", backend="openbabel", total_charge=total_charge,
            max_iterations=7,
        )
        assert calls == [
            {"charge": total_charge, "embedChiral": False, "maxIterations": 7}
        ]

    def test_read_xyz_ob_unknown_element_tolerated(self):
        invalid_xyz = (
            "2\n"
            "invalid\n"
            "Xx    0.000000    0.000000    0.000000\n"
            "Yy    1.000000    0.000000    0.000000\n"
        )
        mol = MolecularReader.read(invalid_xyz, "xyz", backend="openbabel")
        assert mol is not None
        assert mol.GetNumAtoms() == 2

    # -- RDKit-native formats (RDKit backend) ------------------------------

    def test_read_smiles(self):
        mol = MolecularReader.read("CCO", "smi")
        assert mol.GetNumAtoms() == 3

    def test_read_smiles_aromatic(self):
        mol = MolecularReader.read("c1ccccc1", "smi")
        assert mol.GetNumAtoms() == 6

    def test_read_inchi(self):
        mol = MolecularReader.read(
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "inchi",
        )
        assert mol.GetNumAtoms() == 3

    def test_read_sdf(self, methane_sdf):
        mol = MolecularReader.read(methane_sdf, "sdf")
        assert mol.GetNumAtoms() == 5

    def test_read_sdf_preserves_explicit_hydrogens(self, methane_sdf):
        mol = MolecularReader.read(methane_sdf, "sdf")
        atom_symbols = [a.GetSymbol() for a in mol.GetAtoms()]
        assert atom_symbols.count("H") == 4

    def test_read_mol_block(self, water_mol_block):
        mol = MolecularReader.read(water_mol_block, "mol")
        assert mol.GetNumAtoms() == 3

    def test_read_mol_block_roundtrip(self, water_xyz):
        from mol_conversion import MemoryConverter
        mol = MolecularReader.read(water_xyz, "xyz")
        molblock = MemoryConverter.to_mol_block(mol)
        mol2 = MolecularReader.read(molblock, "mol")
        assert mol2.GetNumAtoms() == mol.GetNumAtoms()

    def test_read_invalid_smiles_raises(self):
        with pytest.raises(ValueError, match="RDKit failed to parse"):
            MolecularReader.read("not_a_smiles!!!", "smi")

    def test_read_invalid_inchi_raises(self):
        with pytest.raises(ValueError, match="RDKit failed to parse"):
            MolecularReader.read("not_an_inchi", "inchi")

    def test_read_invalid_sdf_raises(self):
        with pytest.raises(ValueError, match="RDKit failed to parse"):
            MolecularReader.read("not an sdf", "sdf")

    # -- OB-routed formats (PDB / MOL2 / CIF) -----------------------------

    def test_read_pdb(self, pdb_string):
        mol = MolecularReader.read(pdb_string, "pdb")
        assert mol.GetNumAtoms() == 3

    def test_read_mol2(self):
        mol2 = (
            "@<TRIPOS>MOLECULE\n"
            "water\n"
            "3 2 0 0 0\n"
            "SMALL\n"
            "GASTEIGER\n"
            "\n"
            "@<TRIPOS>ATOM\n"
            "1 O 0.0000 0.0000 0.1173 o 1 water 0.0000\n"
            "2 H 0.0000 0.7572 -0.4692 h 1 water 0.0000\n"
            "3 H 0.0000 -0.7572 -0.4692 h 1 water 0.0000\n"
            "@<TRIPOS>BOND\n"
            "1 1 2 1\n"
            "2 1 3 1\n"
        )
        mol = MolecularReader.read(mol2, "mol2")
        assert mol.GetNumAtoms() == 3

    def test_read_cif(self):
        cif = (
            "data_water\n"
            "_cell_length_a 1.0\n"
            "_cell_length_b 1.0\n"
            "_cell_length_c 1.0\n"
            "_cell_angle_alpha 90.0\n"
            "_cell_angle_beta 90.0\n"
            "_cell_angle_gamma 90.0\n"
            "loop_\n"
            "_atom_site_label\n"
            "_atom_site_fract_x\n"
            "_atom_site_fract_y\n"
            "_atom_site_fract_z\n"
            "O 0.0 0.0 0.0\n"
            "H 0.0 0.7572 -0.4692\n"
            "H 0.0 -0.7572 -0.4692\n"
        )
        mol = MolecularReader.read(cif, "cif")
        assert mol.GetNumAtoms() == 3

    # -- RDKit-native formats via Open Babel backend -----------------------

    def test_read_smiles_via_ob(self):
        mol = MolecularReader.read("CCO", "smi", backend="openbabel")
        assert mol.GetNumAtoms() == 3

    def test_read_inchi_via_ob(self):
        mol = MolecularReader.read(
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
            "inchi",
            backend="openbabel",
        )
        assert mol.GetNumAtoms() == 3

    def test_read_sdf_via_ob(self, methane_sdf):
        mol = MolecularReader.read(methane_sdf, "sdf", backend="openbabel")
        assert mol.GetNumAtoms() == 5

    def test_read_mol_via_ob(self, water_mol_block):
        mol = MolecularReader.read(water_mol_block, "mol", backend="openbabel")
        assert mol.GetNumAtoms() == 3

    # -- backend consistency -----------------------------------------------

    def test_backend_consistency_neutral(self, test_xyz_string):
        from mol_conversion import MemoryConverter
        mol_rdkit = MolecularReader.read(test_xyz_string, "xyz", backend="rdkit")
        mol_ob = MolecularReader.read(test_xyz_string, "xyz", backend="openbabel")
        assert (
            MemoryConverter.to_inchi(mol_rdkit)
            == MemoryConverter.to_inchi(mol_ob)
        )

    def test_backend_consistency_charged(self, charged_xyz_rdkit):
        from mol_conversion import MemoryConverter
        xyz, charges, total_charge = charged_xyz_rdkit
        mol_rdkit = MolecularReader.read(xyz, "xyz", total_charge=total_charge)
        mol_ob = MolecularReader.read(
            xyz, "xyz", backend="openbabel", formal_charges=charges,
        )
        assert (
            MemoryConverter.to_inchi(mol_rdkit)
            == MemoryConverter.to_inchi(mol_ob)
        )

    # -- edge cases --------------------------------------------------------

    def test_empty_xyz_raises(self):
        with pytest.raises((ValueError, IndexError)):
            MolecularReader.read("", "xyz", backend="rdkit")

    def test_read_xyz_total_charge_zero_equiv_default(self, test_xyz_string):
        from mol_conversion import MemoryConverter
        mol_default = MolecularReader.read(test_xyz_string, "xyz")
        mol_zero = MolecularReader.read(test_xyz_string, "xyz", total_charge=0)
        assert (
            MemoryConverter.to_inchi(mol_default)
            == MemoryConverter.to_inchi(mol_zero)
        )

    def test_formal_charges_empty_dict_equiv_none(self, test_xyz_string):
        mol_none = MolecularReader.read(test_xyz_string, "xyz", backend="openbabel")
        mol_empty = MolecularReader.read(
            test_xyz_string, "xyz", backend="openbabel", formal_charges={},
        )
        from mol_conversion import MemoryConverter
        assert (
            MemoryConverter.to_inchi(mol_none)
            == MemoryConverter.to_inchi(mol_empty)
        )
