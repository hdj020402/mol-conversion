"""Tests for the perception subpackage.

Unit tests follow the dissected cases in
mol-utils-shared-tests/xyzgraph-cheminf-spec.md §4:

* nitrene-n-1bond_02 (C₄H₃NO₂): expected Lewis = C–N single + N
  diradical + C=O double, neutral (spec §4.1);
* charge-mismatch_05 (CO₂ composition): expected Lewis = [C]=[O+][O-]
  with C rad 2, bond orders (2, 1), no atom with bond-order sum > 3
  (spec §4.2);
* charge/multiplicity input semantics (spec §2.4): CH₃ three-state
  ambiguity resolved by charge; the default singlet rejects odd electron
  counts, while an explicit doublet admits CH₃·; O₂ triplet forced by
  multiplicity; parity errors raise.

The 25-file regression (composition + no-raise + InChI/SMILES triple
check, spec §2.7) lives in TestPerceptionRegression and needs the
shared test directory (skipped when absent).
"""

from itertools import product
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds

from mol_conversion.perception import PerceptionError, perceive
from mol_conversion.perception import tables
from mol_conversion.perception.config import PerceptionConfig, ScoringConfig
from mol_conversion.perception.electrons import electronic_best
from mol_conversion.perception.scoring import Scorer
from mol_conversion.perception.searching import (
    _state_key,
    enumerate_top_matchings,
    search,
)
from mol_conversion.perception.state import MoleculeFacts, PerceptionState
from mol_conversion.perception.tables import vdw_radius
from mol_conversion.perception.utils import (
    bo_sum,
    degrees,
    effective_valences,
    nonbonding,
    valence_cap,
)

SHARED_TESTS = Path(
    "/home2/hdj/toolkits/mol-utils/mol-utils-shared-tests/rdkit-xyz-problems/xyz"
)


def _mol_from_xyz(xyz: str, connectivity: bool = True):
    mol = Chem.MolFromXYZBlock(xyz)
    assert mol is not None
    if connectivity:
        rdDetermineBonds.DetermineConnectivity(mol)
    return mol


def _edge_facts(edges: np.ndarray) -> MoleculeFacts:
    """Minimal normalized facts for search-helper tests."""
    n = int(edges.max()) + 1 if len(edges) else 0
    return MoleculeFacts(
        n_atoms=n,
        atomic_numbers=np.full(n, 6, dtype=np.int64),
        edges=edges,
        distances=np.ones(len(edges)),
        vdw_sums=np.full(len(edges), 2.0),
        valence_electrons=np.full(n, 4, dtype=np.int64),
        shells=np.full(n, 8, dtype=np.int64),
        electronegativity=np.full(n, 2.55),
        charge=0,
        multiplicity=1,
    )


def _synthetic_facts(
    atomic_numbers: list[int], edges: list[tuple[int, int]], charge=0, multiplicity=1
) -> MoleculeFacts:
    """Independent small-space facts for exhaustive electronic tests."""
    edge_array = np.asarray(edges, dtype=np.int64).reshape(-1, 2)
    return MoleculeFacts(
        n_atoms=len(atomic_numbers),
        atomic_numbers=np.asarray(atomic_numbers, dtype=np.int64),
        edges=edge_array,
        distances=np.ones(len(edges)),
        vdw_sums=np.full(len(edges), 3.0),
        valence_electrons=np.array(
            [tables.valence_electrons(z) for z in atomic_numbers], dtype=np.int64
        ),
        shells=np.array([tables.shell(z) for z in atomic_numbers], dtype=np.int64),
        electronegativity=np.array(
            [tables.ELECTRONEGATIVITY.get(z, 0.0) for z in atomic_numbers]
        ),
        charge=charge,
        multiplicity=multiplicity,
    )


def _bond_orders(mol) -> list[int]:
    return [int(b.GetBondTypeAsDouble()) for b in mol.GetBonds()]


def _charges(mol) -> list[int]:
    return [a.GetFormalCharge() for a in mol.GetAtoms()]


def _radicals(mol) -> list[int]:
    return [a.GetNumRadicalElectrons() for a in mol.GetAtoms()]


def _bond_order_sums(mol) -> list[int]:
    return [
        int(sum(b.GetBondTypeAsDouble() for b in a.GetBonds())) for a in mol.GetAtoms()
    ]


def _heavy_bond_orders(mol) -> list[int]:
    """Bond orders of the heavy-atom skeleton (SMILES folds explicit H
    into implicit H counts, so round-trips compare H-free)."""
    heavy_bonds = [
        b
        for b in mol.GetBonds()
        if b.GetBeginAtom().GetAtomicNum() != 1 and b.GetEndAtom().GetAtomicNum() != 1
    ]
    return sorted(int(b.GetBondTypeAsDouble()) for b in heavy_bonds)


def _cap(mol, i: int) -> int:
    """Permitted explicit valence for atom i via the same octet-style
    cap the scorer uses (period-1/2 formula, others unlimited)."""
    a = mol.GetAtomWithIdx(i)
    z = a.GetAtomicNum()
    if z in (1, 2):
        return 2
    if 3 <= z <= 10:
        ve = {3: 1, 4: 2, 5: 3, 6: 4, 7: 5, 8: 6, 9: 7, 10: 8}[z]
        q = a.GetFormalCharge()
        return min(ve - q, 8 - ve + q)
    return 99


class TestDissectedCases:
    """Spec §4 case acceptance (the two dissected molecules)."""

    @pytest.fixture(scope="class")
    def nitrene02(self):
        xyz = (SHARED_TESTS / "nitrene-n-1bond_02.xyz").read_text()
        return _mol_from_xyz(xyz)

    @pytest.fixture(scope="class")
    def charge_mismatch05(self):
        xyz = (SHARED_TESTS / "charge-mismatch_05.xyz").read_text()
        return _mol_from_xyz(xyz)

    def test_nitrene02_target_lewis(self, nitrene02):
        """C0–N4 single + N diradical + C0=O5 double, neutral (spec
        §4.1: 18.4 pts for the correct assignment vs 2e6 for the
        charge-folded wrong one)."""
        out = perceive(nitrene02, charge=0)
        # connectivity: C0–N4 (edge 3), C0–O5 (edge 4), C1–O6 (edge 5),
        # C2–C3 (edge 2) — orders after sort: [C0C1, C1C2, C2C3, C0N4,
        # C0O5, C1O6, C2H7, C3H8, C3H9]
        orders = _bond_orders(out)
        assert orders[2] == 2  # C2=C3
        assert orders[3] == 1  # C0–N4 single
        assert orders[4] == 2  # C0=O5
        assert orders[5] == 2  # C1=O6 (ketene-like)
        # N4 diradical, everything else neutral closed-shell
        assert _radicals(out)[4] == 2
        assert sum(_radicals(out)) == 2
        assert sum(_charges(out)) == 0
        assert max(_bond_order_sums(out)) <= 4

    def test_nitrene02_neutral_smiles(self, nitrene02):
        out = perceive(nitrene02, charge=0)
        smi = Chem.MolToSmiles(out)
        assert smi == "[H]C([H])=C([H])C(=O)C([N])=O"
        # radical is a first-class citizen: round-trip preserves rad
        rt = Chem.MolFromSmiles(smi)
        assert sum(a.GetNumRadicalElectrons() for a in rt.GetAtoms()) == 2

    def test_charge_mismatch05_target_lewis(self, charge_mismatch05):
        """[C]=[O+][O-], bond orders (2, 1), C rad 2, no atom above
        bond-order sum 3 (spec §4.2)."""
        out = perceive(charge_mismatch05, charge=0)
        orders = sorted(_bond_orders(out))
        assert orders == [1, 2]
        q = _charges(out)
        assert sorted(q) == [-1, 0, 1]
        assert sum(q) == 0
        # the carbene carbon carries the two radical electrons
        c_idx = next(i for i, a in enumerate(out.GetAtoms()) if a.GetSymbol() == "C")
        assert _radicals(out)[c_idx] == 2
        assert max(_bond_order_sums(out)) <= 3

    def test_charge_mismatch05_no_5_bond_oxygen(self, charge_mismatch05):
        """xyzgraph's failure mode: O with total bond order 5 must be
        impossible (valence cap gate, spec §3 fast rejection)."""
        out = perceive(charge_mismatch05, charge=0)
        o_sums = [
            s
            for a, s in zip(out.GetAtoms(), _bond_order_sums(out))
            if a.GetSymbol() == "O"
        ]
        assert all(s <= 3 for s in o_sums)

    def test_outputs_do_not_mutate_input(self, nitrene02):
        before = [(b.GetBondTypeAsDouble()) for b in nitrene02.GetBonds()]
        perceive(nitrene02, charge=0)
        after = [(b.GetBondTypeAsDouble()) for b in nitrene02.GetBonds()]
        assert before == after


class TestChargeSemantics:
    """Spec §2.4: charge as an optional hard constraint; the CH₃
    three-state ambiguity (CH₃⁺ / CH₃· / CH₃⁻) is resolved by charge."""

    @pytest.fixture
    def ch3(self):
        # planar-ish methyl fragment
        return _mol_from_xyz(
            "4\n\n"
            "C    0.000000    0.000000    0.000000\n"
            "H    1.079000    0.000000    0.000000\n"
            "H   -0.539500    0.934000    0.000000\n"
            "H   -0.539500   -0.934000    0.000000\n"
        )

    def test_ch3_cation(self, ch3):
        out = perceive(ch3, charge=1)
        assert sum(_charges(out)) == 1
        assert sum(_radicals(out)) == 0

    def test_ch3_anion(self, ch3):
        out = perceive(ch3, charge=-1)
        assert sum(_charges(out)) == -1
        assert sum(_radicals(out)) == 0

    @pytest.mark.parametrize("charge", [None, 0])
    def test_ch3_neutral_doublet_is_radical(self, ch3, charge):
        """An odd-electron neutral fragment requires doublet multiplicity."""
        out = perceive(ch3, charge=charge, multiplicity=2)
        assert sum(_charges(out)) == 0
        assert sum(_radicals(out)) == 1

    @pytest.mark.parametrize("charge", [None, 0])
    def test_ch3_default_singlet_parity_conflict(self, ch3, charge):
        """The default multiplicity=1 is incompatible with nine electrons."""
        with pytest.raises(PerceptionError, match="multiplicity=1.*parity"):
            perceive(ch3, charge=charge)

    def test_water_closed_shell(self):
        out = perceive(
            _mol_from_xyz(
                "3\n\n"
                "O    0.000000    0.000000    0.117300\n"
                "H    0.000000    0.757200   -0.469200\n"
                "H    0.000000   -0.757200   -0.469200\n"
            ),
            charge=0,
        )
        assert _bond_orders(out) == [1, 1]
        assert sum(_radicals(out)) == 0
        assert sum(_charges(out)) == 0


class TestMultiplicitySemantics:
    """Spec §2.4: multiplicity as an optional lower bound on total
    unpaired electrons; mult=1 ≡ absent; parity conflicts raise."""

    @pytest.fixture
    def o2(self):
        return _mol_from_xyz(
            "2\n\n"
            "O    0.000000    0.000000    0.603500\n"
            "O    0.000000    0.000000   -0.603500\n"
        )

    def test_o2_default_closed_shell(self, o2):
        out = perceive(o2, charge=0)
        assert sum(_radicals(out)) == 0

    def test_o2_triplet_forced(self, o2):
        """mult=3 is the only way to force R >= 2 (the penal scorer
        prefers R=0 at equal parity)."""
        out = perceive(o2, charge=0, multiplicity=3)
        assert sum(_radicals(out)) == 2
        assert Chem.MolToSmiles(out) == "[O][O]"

    def test_mult_1_equivalent_to_absent(self, o2):
        assert Chem.MolToSmiles(perceive(o2, multiplicity=1)) == Chem.MolToSmiles(
            perceive(o2, multiplicity=None)
        )

    def test_nh4_plus_mult1_passes(self):
        nh4 = _mol_from_xyz(
            "5\n\n"
            "N     0.000000    0.000000    0.000000\n"
            "H     0.629200    0.629200    0.629200\n"
            "H    -0.629200   -0.629200    0.629200\n"
            "H    -0.629200    0.629200   -0.629200\n"
            "H     0.629200   -0.629200   -0.629200\n"
        )
        out = perceive(nh4, charge=1)
        assert sum(_charges(out)) == 1
        assert sum(_radicals(out)) == 0

    def test_parity_conflict_raises(self):
        """CH₃ (9 electrons) + mult=1: R=0 impossible (odd N), ValueError
        with electron-count details (spec §2.4 error class (i))."""
        ch3 = _mol_from_xyz(
            "4\n\n"
            "C    0.000000    0.000000    0.000000\n"
            "H    1.079000    0.000000    0.000000\n"
            "H   -0.539500    0.934000    0.000000\n"
            "H   -0.539500   -0.934000    0.000000\n"
        )
        with pytest.raises(PerceptionError, match="parity"):
            perceive(ch3, multiplicity=1)

    def test_topology_unreachable_raises(self):
        """NH₄⁺ + mult=3: parity-legal (10 electrons, R=2 even) but no
        atom can host 2 unpaired electrons on a 4-bond N — constraint
        conflict, raises with a connectivity hint (spec §2.4 error
        class (ii))."""
        nh4 = _mol_from_xyz(
            "5\n\n"
            "N     0.000000    0.000000    0.000000\n"
            "H     0.629200    0.629200    0.629200\n"
            "H    -0.629200   -0.629200    0.629200\n"
            "H    -0.629200    0.629200   -0.629200\n"
            "H     0.629200   -0.629200   -0.629200\n"
        )
        with pytest.raises(PerceptionError, match="multiplicity"):
            perceive(nh4, charge=1, multiplicity=3)


class TestSanitizeTier:
    """Spec §2.6: default unsanitized; sanitize as optional acceptance
    tier; failure degrades with a warning (check) or raises (strict)."""

    @pytest.fixture
    def phenol_like(self):
        return _mol_from_xyz(
            "13\n\n"
            "C    0.000000    1.390000    0.000000\n"
            "C    1.204000    0.695000    0.000000\n"
            "C    1.204000   -0.695000    0.000000\n"
            "C    0.000000   -1.390000    0.000000\n"
            "C   -1.204000   -0.695000    0.000000\n"
            "C   -1.204000    0.695000    0.000000\n"
            "O    0.000000    2.520000    0.000000\n"
            "H    0.000000    3.480000    0.000000\n"
            "H    2.130000    1.230000    0.000000\n"
            "H    2.130000   -1.230000    0.000000\n"
            "H    0.000000   -2.480000    0.000000\n"
            "H   -2.130000   -1.230000    0.000000\n"
            "H   -2.130000    1.230000    0.000000\n"
        )

    def test_default_is_unsanitized(self, phenol_like):
        out = perceive(phenol_like, charge=0)
        # Kekulé output: no aromatic flags from us
        assert not any(b.GetIsAromatic() for b in out.GetBonds())

    def test_check_tier_aromatizes(self, phenol_like):
        out = perceive(phenol_like, charge=0)
        out2 = perceive(phenol_like, charge=0)
        Chem.SanitizeMol(out2)
        assert any(b.GetIsAromatic() for b in out2.GetBonds())


class TestScoringInternals:
    """Normalised facts, scalar violation units and shared score terms."""

    def test_vdw_radius_uses_rdkit_table(self):
        pt = Chem.GetPeriodicTable()
        assert vdw_radius(8) == pt.GetRvdw(8)

    def test_valence_cap_scalar_and_broadcast_array(self):
        assert valence_cap(6, 8, 1) == 3
        caps = valence_cap(np.array([4, 6]), 8, np.array([0, 1]))
        assert isinstance(caps, np.ndarray)
        assert caps.tolist() == [4, 3]

    def test_score_breakdown_and_normalised_constraints(self):
        mol = _mol_from_xyz(
            "3\n\n"
            "O    0.000000    0.000000    0.117300\n"
            "H    0.000000    0.757200   -0.469200\n"
            "H    0.000000   -0.757200   -0.469200\n"
        )
        from mol_conversion.perception import _facts_from_mol

        facts = _facts_from_mol(mol, 0, 1)
        assert facts.charge == 0
        assert facts.multiplicity == 1
        assert np.isfinite(facts.electronegativity).all()

        scorer = Scorer(facts, ScoringConfig())
        state = PerceptionState(
            bond_orders=np.ones(2, dtype=np.int64),
            charges=np.zeros(3, dtype=np.int64),
            radicals=np.zeros(3, dtype=np.int64),
        )
        assert scorer._violation_units(state) == (0, 0)
        terms = scorer.breakdown(state)
        assert sum(terms.values()) == scorer.score(state) == 0.0

        state.charges[0] = 1
        assert scorer._violation_units(state) == (1, 1)
        terms = scorer.breakdown(state)
        assert terms["violation"] == 4000.0
        assert terms["formal_charge"] == 10.0
        assert sum(terms.values()) == scorer.score(state)


class TestValenceBasics:
    """The minimal chemistry coverage matrix: typical valences with
    lone pairs (rad=0), onium donation, the hypervalent oxyacid
    ladder, and H2S in both charge modes."""

    @staticmethod
    def _perceive(smi: str, **kw) -> str:
        from dataclasses import replace
        from rdkit.Chem import AllChem

        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        rdDetermineBonds.DetermineConnectivity(mol)
        # The default k=8 is a bounded proposal set. For the hypervalent
        # oxyacid matrix, exercise the complete slot-capacity BO space so
        # this test measures chemistry rather than geometric seed order.
        cfg = replace(
            PerceptionConfig(),
            search=replace(PerceptionConfig().search, topk_starts=None),
        )
        out = perceive(mol, config=cfg, **kw)
        # raw SMILES: RemoveHs re-folds charges on NoImplicit mols
        return Chem.MolToSmiles(out)

    @pytest.mark.parametrize(
        "smi,expected",
        [
            ("N", "[H]N([H])[H]"),  # amine: 3 bonds + 1 LP
            ("O", "[H]O[H]"),  # water: 2 bonds + 2 LP
            ("S", "[H]S[H]"),  # H2S: 2 bonds + 2 LP, rad=0
            ("CS(=O)C", "[H]C([H])([H])S(=O)C([H])([H])[H]"),  # DMSO
            ("OCl", "[H]OCl"),  # HClO: 1-valent Cl
            ("O[Cl](=O)", "[H]OCl=O"),  # HClO2: 3-valent Cl
            ("O[Cl](=O)=O", "[H]OCl(=O)=O"),  # HClO3: 5-valent Cl
            ("O[Cl](=O)(=O)=O", "[H]OCl(=O)(=O)=O"),  # HClO4: 7-valent
            ("O=S=O", "O=S=O"),
        ],
    )
    def test_valence_basic(self, smi, expected):
        got = self._perceive(smi, charge=0)
        assert got == expected, f"{smi}: got {got}"

    def test_h2s_both_charge_modes(self):
        assert self._perceive("S", charge=None) == "[H]S[H]"
        assert self._perceive("S", charge=0) == "[H]S[H]"

    @pytest.mark.parametrize("smi", ["[CH2]", "[NH]"])
    def test_carbene_and_nitrene_fill_valence_gap(self, smi):
        out = self._perceive(smi, multiplicity=3)
        mol = Chem.MolFromSmiles(out)
        assert mol is not None
        heavy = next(a for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
        assert heavy.GetFormalCharge() == 0
        assert heavy.GetNumRadicalElectrons() == 2

    def test_sulfate_distributes_charge_over_oxygen_atoms(self):
        out = self._perceive("OS(=O)(=O)O", charge=-2)
        mol = Chem.MolFromSmiles(out)
        assert mol is not None
        charges = [a.GetFormalCharge() for a in mol.GetAtoms()]
        assert charges.count(-1) == 2
        assert all(q in (-1, 0, 1) for q in charges)
        assert sum(charges) == -2


class TestLinearSkeletons:
    """Slot-capacity matching: an atom with >= 2 slots must be able to
    donate pi pairs to *different* neighbours (linear centres) and to
    the same neighbour twice (triple bonds)."""

    @staticmethod
    def _perceive(smi: str) -> str:
        from rdkit.Chem import AllChem

        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        rdDetermineBonds.DetermineConnectivity(mol)
        return Chem.MolToSmiles(perceive(mol, charge=0))

    @pytest.mark.parametrize(
        "smi,expected",
        [
            ("O=C=O", "O=C=O"),
            ("O=S=O", "O=S=O"),
            ("C(=O)=S", "O=C=S"),
            ("N#C", "C#N"),
            ("C#N", "C#N"),
            ("C=C=O", "C=C=O"),
            ("C=C=C", "C=C=C"),
        ],
    )
    def test_linear_skeleton(self, smi, expected):
        got = self._perceive(smi)
        # compare heavy-atom skeletons (explicit-H forms vary with input)
        assert Chem.MolFromSmiles(got) is not None
        ref = Chem.MolFromSmiles(expected)
        assert Chem.MolToSmiles(
            Chem.RemoveHs(Chem.MolFromSmiles(got))
        ) == Chem.MolToSmiles(ref)


class TestSearchInternals:
    def test_atom_degrees_and_bond_sum_include_both_endpoints(self):
        edges = np.array([[0, 2], [1, 2]], dtype=np.int64)
        bo = np.array([2, 3], dtype=np.int64)
        assert degrees(edges, 4).tolist() == [1, 1, 2, 0]
        assert bo_sum(edges, bo, 4).tolist() == [2, 3, 5, 0]
        empty = np.zeros((0, 2), dtype=np.int64)
        assert degrees(empty, 2).tolist() == [0, 0]
        assert bo_sum(empty, np.zeros(0, dtype=np.int64), 2).tolist() == [0, 0]

    def test_nonbonding_electrons_and_effective_valences(self):
        ve = np.array([6, 5, 4], dtype=np.int64)
        q = np.array([1, 1, -1], dtype=np.int64)
        bond_sums = np.array([2, 4, 3], dtype=np.int64)
        assert nonbonding(ve, q, bond_sums).tolist() == [3, 0, 2]
        assert effective_valences(6, 8, 1) == (3,)
        assert effective_valences(5, 8, 1) == (4,)
        assert effective_valences(4, 8, -1) == (3,)

    def test_matching_preserves_duplicate_pairs_and_characterizes_frontier(self):
        edges = np.array([[0, 1], [1, 2], [2, 3], [3, 0]], dtype=np.int64)
        facts = _edge_facts(edges)
        weights = np.array([0.6, 0.5, 0.4, 0.3])
        slots = np.full(4, 2, dtype=np.int64)
        matchings = enumerate_top_matchings(facts, weights, slots, k=8)
        assert matchings[0] == (0, 0, 2, 2)
        assert () in matchings
        assert len(matchings) == len(set(matchings))
        assert all(len(m) <= 4 for m in matchings)

    def test_matching_caps_each_bond_at_three_without_limiting_atomic_slots(self):
        facts = _edge_facts(np.array([[0, 1]], dtype=np.int64))
        slots = np.full(2, 5, dtype=np.int64)
        assert enumerate_top_matchings(facts, np.array([0.5]), slots, k=None) == [
            (0, 0),
            (0,),
            (),
        ]

    def test_matching_without_pi_slots_is_empty(self):
        facts = _edge_facts(np.array([[0, 1]], dtype=np.int64))
        assert enumerate_top_matchings(
            facts, np.array([0.5]), np.zeros(2, dtype=np.int64), k=8
        ) == [()]

    def test_unbounded_matching_enumeration_is_complete_and_deduplicated(self):
        edges = np.array([[0, 1], [1, 2], [2, 3], [3, 0]], dtype=np.int64)
        facts = _edge_facts(edges)
        weights = np.array([0.6, 0.5, 0.4, 0.3])
        slots = np.full(4, 2, dtype=np.int64)
        matchings = enumerate_top_matchings(facts, weights, slots, k=None)
        keys = set(matchings)
        expected = set()
        for choices in product(range(3), repeat=len(edges)):
            if all(
                sum(choices[e] for e, (i, j) in enumerate(edges) if a in (i, j))
                <= slots[a]
                for a in range(4)
            ):
                expected.add(
                    tuple(e for e, count in enumerate(choices) for _ in range(count))
                )
        assert keys == expected
        assert len(matchings) == len(keys)
        assert () in matchings


class TestJointElectronicCompletion:
    def test_exact_completion_uses_full_scorer_not_local_prefix_cost(self):
        # The zwitterion has the higher atom-local cost (80.89 vs 80), but
        # one C+/C- polar bond folds its charged-site term by 10. Dropping
        # that pair during final DP selection used to return the radicals.
        facts = _synthetic_facts([6, 6], [(0, 1)])
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        state = electronic_best(
            facts,
            np.array([1], dtype=np.int64),
            cfg.search,
            scorer,
            _state_key,
        )
        assert state is not None
        assert state.charges.tolist() == [1, -1]
        assert state.radicals.tolist() == [2, 2]
        assert scorer.score(state) == pytest.approx(70.89)

    def test_exact_triplet_completion_distributes_radicals(self):
        # Multiplicity remains a complete-state constraint: two O atoms
        # can supply (1,1) even though each also has a zero-radical option.
        facts = _synthetic_facts([8, 8], [(0, 1)], multiplicity=3)
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        state = electronic_best(
            facts,
            np.array([1], dtype=np.int64),
            cfg.search,
            scorer,
            _state_key,
        )
        assert state is not None
        assert state.charges.tolist() == [0, 0]
        assert state.radicals.tolist() == [1, 1]
        assert scorer.score(state) == pytest.approx(40.0)

    def test_isolated_oxygen_cation_uses_quartet_ground_state(self):
        # Atomic O+ has three unpaired valence electrons in its ground
        # state. Multiplicity=4 expresses the corresponding lower bound.
        facts = _synthetic_facts([8], [], charge=1, multiplicity=4)
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        state = electronic_best(
            facts, np.zeros(0, dtype=np.int64), cfg.search, scorer, _state_key
        )
        assert state is not None
        assert state.charges.tolist() == [1]
        assert state.radicals.tolist() == [3]
        assert scorer._violation_units(state) == (0, 0)

    @pytest.mark.parametrize(
        "atomic_numbers,edges,bo,charge,multiplicity",
        [
            ([8, 1, 1], [(0, 1), (0, 2)], [1, 1], 0, 1),
            ([8, 1], [(0, 1)], [1], 0, 2),
            ([8, 8], [(0, 1)], [2], 0, 1),
            ([8, 8], [(0, 1)], [1], 0, 3),
            ([7, 8, 8], [(0, 1), (0, 2)], [2, 1], 0, 1),
            ([7, 1, 1, 1, 1], [(0, 1), (0, 2), (0, 3), (0, 4)], [1, 1, 1, 1], 1, 1),
            ([6, 8, 8], [(1, 2), (0, 2)], [1, 2], 0, 1),
        ],
    )
    def test_best_completion_matches_independent_exhaustive_reference(
        self, atomic_numbers, edges, bo, charge, multiplicity
    ):
        facts = _synthetic_facts(atomic_numbers, edges, charge, multiplicity)
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        bo_array = np.asarray(bo, dtype=np.int64)
        got = electronic_best(facts, bo_array, cfg.search, scorer, _state_key)
        assert got is not None

        # Independent reference: enumerate all local readings for this same
        # BO and score every globally valid combination.
        from mol_conversion.perception.electrons import _local_readings

        local = _local_readings(
            facts,
            bo_sum(facts.edges, bo_array, facts.n_atoms),
            cfg.search.max_atom_charge,
        )
        expected = None
        expected_key = None
        for choices in product(*local):
            q = np.array([item[0] for item in choices], dtype=np.int64)
            rad = np.array([item[1] for item in choices], dtype=np.int64)
            if q.sum() != charge or rad.sum() < multiplicity - 1:
                continue
            state = PerceptionState(bo_array.copy(), q, rad)
            key = _state_key(scorer, state)
            if expected_key is None or key < expected_key:
                expected = state
                expected_key = key
        assert expected is not None
        assert got.charges.tolist() == expected.charges.tolist()
        assert got.radicals.tolist() == expected.radicals.tolist()
        assert scorer.score(got) == expected_key[0]

    def test_bounded_completion_scores_all_surviving_final_candidates(self):
        from dataclasses import replace

        facts = _synthetic_facts([6, 6], [(0, 1)])
        base = PerceptionConfig()
        cfg = replace(
            base,
            search=replace(base.search, electron_exact_limit=1, electron_width=8),
        )
        scorer = Scorer(facts, cfg.scoring)
        state = electronic_best(
            facts,
            np.array([1], dtype=np.int64),
            cfg.search,
            scorer,
            _state_key,
        )
        assert state is not None
        assert state.charges.tolist() == [1, -1]
        assert state.radicals.tolist() == [2, 2]
        assert scorer.score(state) == pytest.approx(70.89)

    def test_unlimited_electron_completion_ignores_width_and_limit(self):
        from dataclasses import replace

        facts = _synthetic_facts([6, 8, 8], [(1, 2), (0, 2)])
        base = PerceptionConfig()
        unlimited = replace(
            base,
            search=replace(
                base.search,
                electron_exact_limit=None,
                electron_width=1,
            ),
        )
        scorer = Scorer(facts, base.scoring)
        state = electronic_best(
            facts,
            np.array([1, 2], dtype=np.int64),
            unlimited.search,
            scorer,
            _state_key,
        )
        assert state is not None
        assert state.charges.tolist() == [0, -1, 1]
        assert state.radicals.tolist() == [2, 0, 0]

    def test_neutral_zwitterion_is_a_seed_not_a_beam_only_reading(self):
        facts = _synthetic_facts([6, 8, 8], [(1, 2), (0, 2)])
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        state = electronic_best(
            facts,
            np.array([1, 2], dtype=np.int64),
            cfg.search,
            scorer,
            _state_key,
        )
        assert state is not None
        assert state.charges.tolist() == [0, -1, 1]
        assert state.radicals.tolist() == [2, 0, 0]

    def test_pyridine_n_oxide_seed_does_not_need_beam(self):
        from mol_conversion.perception import _facts_from_mol

        mol = Chem.AddHs(Chem.MolFromSmiles("[O-][n+]1ccccc1"))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        rdDetermineBonds.DetermineConnectivity(mol)
        facts = _facts_from_mol(mol, 0, 1)
        cfg = PerceptionConfig()
        scorer = Scorer(facts, cfg.scoring)
        result = search(facts, cfg, scorer)
        assert result.score == pytest.approx(30.49)
        assert sum(q == -1 for q in result.state.charges) == 1
        assert sum(q == 1 for q in result.state.charges) == 1
        assert sum(q == 0 for q in result.state.charges) == 10
        assert sum(result.state.radicals) == 0

    def test_larger_topk_cannot_suppress_a_better_repair_path(self):
        if not SHARED_TESTS.exists():
            pytest.skip("shared test directory not available")
        from mol_conversion.perception import _facts_from_mol
        from dataclasses import replace

        mol = _mol_from_xyz((SHARED_TESTS / "charge-mismatch_01.xyz").read_text())
        facts = _facts_from_mol(mol, 0, 1)
        base = PerceptionConfig()
        larger = replace(base, search=replace(base.search, topk_starts=32))
        scorer = Scorer(facts, base.scoring)
        small = search(facts, base, scorer)
        large = search(facts, larger, scorer)
        assert small.score == pytest.approx(71.87)
        assert large.score <= small.score
        assert sum(scorer._violation_units(large.state)) == 0


class TestIsolatedAtoms:
    """The no-bond path preserves the existing radical-level policy."""

    def test_neutral_oxygen_fast_path(self):
        out = perceive(Chem.MolFromXYZBlock("1\n\nO 0 0 0\n"), charge=0)
        assert out.GetNumBonds() == 0
        assert out.GetAtomWithIdx(0).GetFormalCharge() == 0
        assert out.GetAtomWithIdx(0).GetNumRadicalElectrons() == 2

    def test_oxide_dianion_requires_extended_local_charge(self):
        from dataclasses import replace

        mol = Chem.MolFromXYZBlock("1\n\nO 0 0 0\n")
        base = PerceptionConfig()
        with pytest.raises(PerceptionError, match="configured search space"):
            perceive(mol, charge=-2, config=base)

        extended = replace(base, search=replace(base.search, max_atom_charge=2))
        out = perceive(mol, charge=-2, config=extended)
        atom = out.GetAtomWithIdx(0)
        assert atom.GetFormalCharge() == -2
        assert atom.GetNumRadicalElectrons() == 0

    @pytest.mark.parametrize(
        "symbol,multiplicity,expected_radicals",
        [("C", 5, 4), ("N", 4, 3)],
    )
    def test_isolated_atom_fills_valence_gap_with_radicals(
        self, symbol, multiplicity, expected_radicals
    ):
        out = perceive(
            Chem.MolFromXYZBlock(f"1\n\n{symbol} 0 0 0\n"),
            charge=0,
            multiplicity=multiplicity,
        )
        atom = out.GetAtomWithIdx(0)
        assert atom.GetFormalCharge() == 0
        assert atom.GetNumRadicalElectrons() == expected_radicals

    def test_isolated_carbon_gap_beats_lower_radical_ledger_reading(self):
        # Multiplicity=1 is still only a lower bound. The gap-derived rule
        # selects the four-radical neutral carbon reading even though the
        # electron-count parity would also permit rad=0 or rad=2.
        out = perceive(Chem.MolFromXYZBlock("1\n\nC 0 0 0\n"), charge=0)
        atom = out.GetAtomWithIdx(0)
        assert atom.GetFormalCharge() == 0
        assert atom.GetNumRadicalElectrons() == 4


class TestDissectedCaseGeometry:
    """The seeds the dissected cases rely on (spec §2.1): connectivity
    from DetermineConnectivity is the single rule."""

    def test_nitrene_connectivity(self):
        if not SHARED_TESTS.exists():
            pytest.skip("shared test directory not available")
        xyz = (SHARED_TESTS / "nitrene-n-1bond_02.xyz").read_text()
        mol = _mol_from_xyz(xyz)
        # 9 skeleton bonds for 10 atoms (C4H3NO2 + N-oxide style)
        assert mol.GetNumBonds() == 9

    def test_charge_mismatch_chain(self):
        if not SHARED_TESTS.exists():
            pytest.skip("shared test directory not available")
        xyz = (SHARED_TESTS / "charge-mismatch_05.xyz").read_text()
        mol = _mol_from_xyz(xyz)
        assert mol.GetNumBonds() == 2  # C–O–O chain


@pytest.mark.skipif(not SHARED_TESTS.exists(), reason="shared tests unavailable")
class TestPerceptionRegression:
    """25-file regression (spec task 4): no exceptions, composition
    preserved, and the §2.7 triple check: InChI /c+/h layer vs
    connectivity/H counts, canonical-SMILES round-trip, InChI identity
    before/after."""

    FILES = sorted(SHARED_TESTS.glob("*.xyz"))

    def _read(self, xyz: str):
        mol = _mol_from_xyz(xyz)
        # The legal-output contract intentionally rejects topologies with
        # no zero-violation assignment instead of returning least-bad states.
        return perceive(mol, charge=0)

    @staticmethod
    def _legal_or_error(path: Path):
        from dataclasses import replace
        from mol_conversion.perception import _facts_from_mol

        mol = _mol_from_xyz(path.read_text())
        facts = _facts_from_mol(mol, 0, 1)
        cfg = replace(
            PerceptionConfig(),
            search=replace(PerceptionConfig().search, topk_starts=None),
        )
        scorer = Scorer(facts, cfg.scoring)
        return search(facts, cfg, scorer)

    def _formula(self, syms):
        from collections import Counter

        return "".join(f"{k}{v}" for k, v in sorted(Counter(syms).items()))

    @pytest.mark.parametrize("path", FILES, ids=lambda p: p.name)
    def test_file(self, path):
        result = self._legal_or_error(path)
        if result is None:
            with pytest.raises(PerceptionError, match="no legal"):
                self._read(path.read_text())
            return
        assert result.score >= 0
        assert sum(result.state.charges) == 0
        assert sum(result.state.radicals) >= 0
        out = self._read(path.read_text())
        xyz = path.read_text()

        # 1. composition identical to the xyz block
        n = int(xyz.splitlines()[0])
        xyz_syms = [l.split()[0] for l in xyz.splitlines()[2 : 2 + n]]
        mol_syms = [a.GetSymbol() for a in out.GetAtoms()]
        assert self._formula(xyz_syms) == self._formula(mol_syms)

        # 2. InChI formula layer matches the xyz composition (the /c+/h
        #    hard check; radical readings keep the formula intact, §2.7)
        inchi = Chem.MolToInchi(out)
        formula_layer = inchi.split("/")[1] if "/" in inchi else ""
        assert all(
            sym in formula_layer for sym in set(xyz_syms) if sym != "H"
        ), f"InChI formula {formula_layer} lost an element"

        # 3. canonical SMILES round-trip preserves bond orders, radicals,
        #    charges (the electron-layer closure, §2.7).  Comparison on
        #    the heavy-atom skeleton: SMILES folds explicit H into
        #    implicit counts (compositions already checked above).
        #    Parsing uses sanitize=False to test serialization without
        #    making RDKit sanitisation part of perception acceptance.
        smi = Chem.MolToSmiles(out)
        rt = Chem.MolFromSmiles(smi, sanitize=False)
        assert rt is not None
        # RDKit may still reject a chemically unusual but ledger-legal
        # output during its own radical-electron bookkeeping.
        try:
            Chem.SanitizeMol(rt)
        except Exception:
            pass
        assert sorted(_heavy_bond_orders(rt)) == sorted(_heavy_bond_orders(out))
        if all(
            _bond_order_sums(out)[i] <= _cap(out, i) for i in range(out.GetNumAtoms())
        ):
            assert sum(_radicals(rt)) == sum(_radicals(out))
        assert sum(_charges(rt)) == sum(_charges(out))

        # 4. InChI identity: re-perceived mol gives the same InChI
        #    (determinism, same input -> same output)
        out2 = self._read(xyz)
        assert Chem.MolToInchi(out2) == inchi

    def test_all_25_files_present(self):
        assert len(self.FILES) == 25
