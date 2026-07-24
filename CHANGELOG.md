# Changelog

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

[0.4.0]: https://github.com/hdj020402/mol-conversion/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/hdj020402/mol-conversion/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/hdj020402/mol-conversion/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/hdj020402/mol-conversion/releases/tag/v0.1.0
