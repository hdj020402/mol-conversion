# Changelog

## v0.4.0

- Add dual bond-perception backends: RDKit xyz2mol (default) and Open Babel
- `backend` parameter on all `xyz_to_*` methods
- `canonical` parameter on `xyz_to_smiles_string`
- RDKit backend writes InChI directly via `MolToInchi`
- Chirality preserved via `embedChiral=True` in RDKit backend
- `xyz_to_cif_string` now supports `formal_charges` / `total_charge`

## v0.3.0

- Infer per-atom formal charges from total charge via RDKit's xyz2mol

## v0.2.0

- Add formal charge support to memory conversion
- Update xyz to smiles conversion and remove file existence check

## v0.1.0

- Initial release with core conversion functionality
- GCN encoding support
- Multi-frame XYZ processing
- Comprehensive test suite
- Modern src layout packaging
