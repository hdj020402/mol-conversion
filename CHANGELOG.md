# Changelog

## [0.5.0]

### API redesign: reader + writer

- **MolecularReader** — unified reader for all 8 input formats (XYZ, SMI, InChI, SDF, MOL, MOL2, PDB, CIF) with dual bond-perception backends
- **MemoryConverter** — simplified to `to_*` methods taking `Chem.Mol`, auto-routes PDB/MOL2/CIF through Open Babel
- **GCNEncoder.from_string** — single entry point replacing 8 `from_*` class methods, supports `backend` parameter
- **FileConverter** module removed (unused; replaced by reader + file I/O)

### Logging

- `set_log_level` — controls mol_conversion application messages independently
- `set_backend_log_level` — controls RDKit + Open Babel library noise independently

### GCNEncoder

- `from_mol` warns when the input `Chem.Mol` has implicit hydrogens, since GCN encoding counts H neighbours from explicit atoms
- `Backend` Literal type shared across reader and GCNEncoder

### Charge handling (reader)

- RDKit backend: `formal_charges` is ignored with a warning — `DetermineBonds` jointly assigns bonds and per-atom charges under the `total_charge` constraint
- Open Babel backend: `formal_charges` applied directly; `total_charge` triggers internal RDKit inference

## [0.4.0]

- Add dual bond-perception backends: RDKit xyz2mol (default) and Open Babel
- `backend` parameter on all `xyz_to_*` methods
- `canonical` parameter on `xyz_to_smiles_string`
- RDKit backend writes InChI directly via `MolToInchi`
- Chirality preserved via `embedChiral=True` in RDKit backend
- `xyz_to_cif_string` now supports `formal_charges` / `total_charge`

## [0.3.0]

- Infer per-atom formal charges from total charge via RDKit's xyz2mol

## [0.2.0]

- Add formal charge support to memory conversion
- Update xyz to smiles conversion and remove file existence check

## [0.1.0]

- Initial release with core conversion functionality
- GCN encoding support
- Multi-frame XYZ processing
- Comprehensive test suite
- Modern src layout packaging

[0.5.0]: https://github.com/hdj020402/mol-conversion/compare/v0.4.0...HEAD
[0.4.0]: https://github.com/hdj020402/mol-conversion/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/hdj020402/mol-conversion/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/hdj020402/mol-conversion/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/hdj020402/mol-conversion/releases/tag/v0.1.0
