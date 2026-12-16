# mol-conversion

Molecular structure format conversion with a focus on XYZ format processing.
Supports 8 input and 9 output formats with dual bond-perception backends
(RDKit xyz2mol and Open Babel).

## Features

- **MolecularReader** — read any format into `Chem.Mol` (XYZ with charge-aware bond perception)
- **XYZ perception fallback** — `DetermineBonds` fast path + scoring-function optimiser for open-shell / non-standard-valence structures (nitrenes, radicals, zwitterions) that make RDKit raise
- **MemoryConverter** — write `Chem.Mol` to any format (auto-routes PDB/MOL2/CIF through Open Babel)
- **GCN encoding** — three-level hierarchical atom encodings (GCN0/1/2)
- **Dual-backend log control** — set app and library log levels independently
- **Multi-frame XYZ** — split trajectory files into individual frames

## Installation

```bash
pip install mol-conversion
```

Or from source:

```bash
git clone https://github.com/hdj020402/mol-conversion.git
cd mol-conversion
pip install .
```

## Quick Start

```python
from mol_conversion import MolecularReader, MemoryConverter, GCNEncoder

xyz_string = """3
water
O   0.0000   0.0000   0.1173
H   0.0000   0.7572  -0.4692
H   0.0000  -0.7572  -0.4692
"""

# Read → convert (two-step, like RDKit's MolFrom/MolTo)
mol = MolecularReader.read(xyz_string, "xyz")
smiles  = MemoryConverter.to_smiles(mol)
inchi   = MemoryConverter.to_inchi(mol)
mol2    = MemoryConverter.to_mol2(mol)

# XYZ bond perception — choose backend
mol = MolecularReader.read(xyz_string, "xyz", backend="openbabel")

# Charged molecules — RDKit infers per-atom charges from total charge
ammonium = """5
NH4+
N   0.0000   0.0000   0.0000
H   0.6349   0.6349   0.6349
H  -0.6349  -0.6349   0.6349
H  -0.6349   0.6349  -0.6349
H   0.6349  -0.6349  -0.6349
"""
mol = MolecularReader.read(ammonium, "xyz", total_charge=1)
MemoryConverter.to_smiles(mol)  # => "[NH4+]"

# Read other formats too
mol = MolecularReader.read("CCO", "smi")
mol = MolecularReader.read("InChI=1S/C2H6O/...", "inchi")
mol = MolecularReader.read(sdf_string, "sdf")
```

### GCN Encoding

```python
encoder = GCNEncoder.from_string(xyz_string, "xyz")
encoder.encodings  # => {"gcn0": [...], "gcn1": [...], "gcn2": [...]}
```

### Backend Selection

| Backend | Algorithm | Best for |
| ------- | --------- | -------- |
| `"rdkit"` (default) | xyz2mol — charge-aware constraint optimisation | Charged molecules, stereochemistry, reliable valence |
| `"openbabel"` | Distance heuristics (covalent radii) | Speed, exotic elements, legacy compatibility |

See [docs/backend_comparison.md](docs/backend_comparison.md) for algorithm details.

### XYZ Perception Fallback (v0.6)

Structures with open shells or non-standard valences (nitrenes, imine radicals, carbenes, zwitterions) make `DetermineBonds` raise — the RDKit backend now falls back to a self-contained perception optimiser (`mol_conversion.perception`) instead of propagating the error:

```python
from mol_conversion import MolecularReader

# acyl nitrene C4H3NO2 — DetermineBonds raises, perception returns
# C(=O)C([N])=O with the nitrene diradical on N
mol = MolecularReader.read(nitrene_xyz, "xyz")

# direct use with charge / multiplicity constraints
from mol_conversion.perception import perceive
mol = perceive(skeleton_mol, charge=0, multiplicity=3)  # O2 triplet
```

The optimiser searches an explicit electron-ledger state space (pi pairing / lone pair / radical / charge) with a vectorised scoring function — every assignment is auditable. 25/25 hard structures from the shared regression set read without exceptions with composition preserved. Design details and deviations from the reference spec: [docs/perception-notes.md](docs/perception-notes.md).

### Log Level

```python
from mol_conversion import set_log_level, set_backend_log_level

set_log_level("info")              # see mol_conversion routing messages
set_backend_log_level("none")      # silence RDKit/Open Babel noise
```

## API Reference

### MolecularReader

Read any supported format into `rdkit.Chem.Mol`.

```python
MolecularReader.read(mol_str, fmt, backend="rdkit",
                     formal_charges=None, total_charge=None,
                     max_iterations=0)
```

| Format | Identifier | Notes |
| ------ | ---------- | ----- |
| XYZ | `"xyz"` | `DetermineBonds` + perception fallback |
| SMILES | `"smi"` | |
| InChI | `"inchi"` | |
| SDF | `"sdf"` | |
| MOL | `"mol"` | |
| MOL2 | `"mol2"` | Parsed via Open Babel |
| PDB | `"pdb"` | Parsed via Open Babel |
| CIF | `"cif"` | Parsed via Open Babel |

### MemoryConverter

Write `rdkit.Chem.Mol` to any supported format.

| Method | Output | Notes |
| ------ | ------ | ----- |
| `to_smiles(mol, canonical=True)` | `str` | |
| `to_inchi(mol, fixed_h=False)` | `str` | |
| `to_inchikey(mol, fixed_h=False)` | `str` | |
| `to_mol_block(mol)` | `str` | V2000 MOL block |
| `to_sdf(mol)` | `str` | MOL block + `$$$$` |
| `to_pdb(mol)` | `str` | Written via Open Babel |
| `to_mol2(mol)` | `str` | Written via Open Babel |
| `to_cif(mol)` | `str` | Written via Open Babel |
| `to_xyz(mol)` | `str` | |
| `to_bond_order_matrix(mol)` | `np.ndarray` | n_atoms × n_atoms |

### GCNEncoder

```python
GCNEncoder.from_string(mol_str, fmt, backend="rdkit",
                       formal_charges=None, total_charge=None,
                       max_iterations=0)
GCNEncoder.from_mol(mol)
encoder.encodings  # => {"gcn0": [...], "gcn1": [...], "gcn2": [...]}
```

### Utilities

```python
split_multiframe_xyz(xyz_str)               # => list of frame strings
split_multiframe_xyz_with_comments(xyz_str)  # => (frames, comments)
```

## Running Tests

```bash
pytest
```

## License

MIT
