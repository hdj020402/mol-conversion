# mol-conversion

Molecular structure format conversion with a focus on XYZ format processing.
Supports 8+ output formats with dual bond-perception backends (RDKit xyz2mol
and Open Babel).

## Features

- **Memory-to-memory conversion** — dual bond-perception backends (RDKit default, Open Babel fallback)
- **File-to-file conversion** — Open Babel subprocess for large batches
- **GCN molecular encoding** — three-level hierarchical atom encodings (GCN0/1/2)
- **Multi-frame XYZ parsing** — split trajectory files into individual frames
- **Charged molecule support** — per-atom `formal_charges` or molecule-level `total_charge`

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

### File Conversion

```python
from mol_conversion import FileConverter

FileConverter.xyz_to_sdf("molecule.xyz", "molecule.sdf")
inchi    = FileConverter.xyz_to_inchi("molecule.xyz")
inchikey = FileConverter.xyz_to_inchikey("molecule.xyz")
smiles   = FileConverter.xyz_to_smiles("molecule.xyz")
```

### Memory Conversion

```python
from mol_conversion import MemoryConverter

xyz_string = """3
water
O   0.0000   0.0000   0.1173
H   0.0000   0.7572  -0.4692
H   0.0000  -0.7572  -0.4692
"""

# Basic conversion (default: RDKit backend)
mol_string = MemoryConverter.xyz_to_mol_string(xyz_string)
inchi      = MemoryConverter.xyz_to_inchi_string(xyz_string)
smiles     = MemoryConverter.xyz_to_smiles_string(xyz_string)

# Choose backend
smiles = MemoryConverter.xyz_to_smiles_string(xyz_string, backend="openbabel")

# Non-canonical SMILES (follows input atom ordering)
smiles = MemoryConverter.xyz_to_smiles_string(xyz_string, canonical=False)

# Charged molecules — RDKit infers per-atom charges from total charge
ammonium = """5
NH4+
N   0.0000   0.0000   0.0000
H   0.6349   0.6349   0.6349
H  -0.6349  -0.6349   0.6349
H  -0.6349   0.6349  -0.6349
H   0.6349  -0.6349  -0.6349
"""
smiles = MemoryConverter.xyz_to_smiles_string(ammonium, total_charge=1)
# => "[NH4+]"
```

#### Backend Selection

| Backend | Algorithm | Best for |
| ------- | --------- | -------- |
| `"rdkit"` (default) | xyz2mol — charge-aware constraint optimisation | Charged molecules, stereochemistry, reliable valence |
| `"openbabel"` | Distance heuristics (covalent radii) | Speed, exotic elements, legacy compatibility |

See [docs/backend_comparison.md](docs/backend_comparison.md) for algorithm details
and guidance on when to choose which backend.

### GCN Encoding

```python
from mol_conversion import GCNEncoder

encoder = GCNEncoder.from_xyz(xyz_string)
encodings = encoder.encodings
# => {"gcn0": [...], "gcn1": [...], "gcn2": [...]}
# Hydrogen atoms return empty strings
```

### Multi-frame XYZ

```python
from mol_conversion import split_multiframe_xyz

frames = split_multiframe_xyz(multiframe_xyz_string)
```

### Log Level

```python
from mol_conversion import set_log_level

set_log_level("error")   # default
set_log_level("warning")
set_log_level("debug")
set_log_level("none")    # silence all
```

## API Reference

### MemoryConverter

All `xyz_to_*` methods accept optional `formal_charges`, `total_charge`,
and `backend` (`"rdkit"` or `"openbabel"`) keyword arguments.

| Method | Output |
| ------ | ------ |
| `xyz_to_mol_string` | MOL block |
| `xyz_to_sdf_string` | SDF block |
| `xyz_to_inchi_string` | InChI string (`fixed_h` option) |
| `xyz_to_inchikey_string` | InChIKey string |
| `xyz_to_smiles_string` | SMILES string (`canonical` option) |
| `xyz_to_rdkit_mol` | `rdkit.Chem.Mol` |
| `xyz_to_bond_order_matrix` | `np.ndarray` (n_atoms × n_atoms) |
| `xyz_to_pdb_string` | PDB block |
| `xyz_to_mol2_string` | MOL2 block |
| `xyz_to_cif_string` | CIF block |

### FileConverter

Static methods for file-to-file conversion (uses Open Babel CLI):

| Method | Output |
| ------ | ------ |
| `xyz_to_sdf(xyz_file, sdf_file)` | File |
| `xyz_to_pdb(xyz_file, pdb_file)` | File |
| `xyz_to_mol2(xyz_file, mol2_file)` | File |
| `xyz_to_cif(xyz_file, cif_file)` | File |
| `xyz_to_inchi(xyz_file)` | String |
| `xyz_to_inchikey(xyz_file)` | String |
| `xyz_to_smiles(xyz_file)` | String |
| `merge_sdf_files(sdf_list, output_path)` | File |

### GCNEncoder

```python
GCNEncoder.from_xyz(xyz_str)      # from XYZ
GCNEncoder.from_smiles(smiles)    # from SMILES
GCNEncoder.from_sdf(sdf_str)      # from SDF
GCNEncoder.from_mol(mol_str)      # from MOL block
# … also from_inchi, from_mol2, from_pdb, from_cif
encoder.encodings                  # => {"gcn0": [...], "gcn1": [...], "gcn2": [...]}
```

### Utilities

```python
split_multiframe_xyz(xyz_str)              # => list of frame strings
split_multiframe_xyz_with_comments(xyz_str) # => (frames, comments)
```

## Running Tests

```bash
pytest
```

## License

MIT
