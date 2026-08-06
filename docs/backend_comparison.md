# Bond-Perception Backends

`MolecularReader` provides two backends for inferring chemical bonds from XYZ
coordinates.  XYZ files carry only elements and 3-D positions — no bond, charge,
or stereochemistry information — so bond perception is the critical first step
in any XYZ-to-anything conversion.

The backend choice affects **only** the "XYZ → `Chem.Mol`" step.  Once a
`Chem.Mol` is obtained, `MemoryConverter` writes it to all output formats
deterministically — no backend routing at the writer level.

## Summary

| | RDKit (`"rdkit"`, default) | Open Babel (`"openbabel"`) |
| --- | --- | --- |
| Algorithm | xyz2mol — constraint optimisation | Distance heuristics (covalent radii) |
| Charge input | `total_charge` constrains bond solving | `formal_charges` applied **after** bond perception |
| Stereochemistry | `DetermineBonds` default (`embedChiral=True`) | `pybel.readstring("xyz")` → OB chiral perception |
| Fails when | No valid valence bond graph exists | Almost never (may produce chemically unreasonable bonds) |

## Algorithmic differences

### Open Babel — distance heuristics

OB looks up covalent radii for each atom pair.  If the interatomic distance
falls within a threshold, a bond is created.  Bond *order* is then assigned by
a separate `PerceiveBondOrders` step that distributes available valence
electrons across the connectivity graph.

This is fast and works well for ordinary organic molecules, but has
limitations:

- **No formal-charge awareness during bond perception.**  Charges are applied
  afterwards (`SetFormalCharge`, `SetTotalCharge`), so the bond graph of a
  neutral radical and its charged counterpart are identical.
- **No valence guarantee.**  OB may assign bond orders that violate the octet
  rule or create atoms with impossible valences.

### RDKit — xyz2mol

`rdDetermineBonds.DetermineBonds` implements the xyz2mol algorithm (Kim & Kim,
2015, *J. Cheminform.*).  It enumerates feasible bond graphs and solves for
the one that:

1. Satisfies standard valence rules for every atom,
2. Is consistent with the 3-D interatomic distances, and
3. Respects the given `total_charge` as a global constraint.

Because the charge is part of the constraint system, `DetermineBonds(charge=+1)`
and `DetermineBonds(charge=0)` can produce **different bond graphs** for the
same geometry — which is the correct behaviour for distinguishing e.g.
`[NH4]+` from `NH3`.

## Charge handling

### RDKit backend

`DetermineBonds` jointly solves bond orders and per-atom formal charges under
the `total_charge` constraint.  `formal_charges` is **not** used — the
user-provided per-atom distribution is ignored with a warning.  Use
`total_charge` and let RDKit assign the charges; manually adjust them on the
returned `Chem.Mol` if needed.

### Open Babel backend

`formal_charges` is applied directly: OB perceives bonds first, then
`SetFormalCharge` overwrites the charge on each specified atom.

When only `total_charge` is given (no `formal_charges`), the reader runs an
internal RDKit `DetermineBonds(embedChiral=False)` pass solely to infer
per-atom formal charges, then applies those charges to the OB molecule.  The
charge therefore influences the output formats (SMILES, InChI) but **not** the
bond graph, which was already determined by OB's distance heuristics.

### When both are provided

Both `formal_charges` and `total_charge` may be passed simultaneously for
cross-validation: if `sum(formal_charges) != total_charge`, a `ValueError` is
raised.  If they are consistent, the behaviour depends on the backend:

| Backend | Behaviour |
| --- | --- |
| RDKit | `formal_charges` is ignored (with warning); `total_charge` is used |
| Open Babel | `formal_charges` is applied |

## Stereochemistry

### RDKit backend

`DetermineBonds` runs with `embedChiral=True` (the default).  After bond-order
determination, RDKit inspects the 3-D geometry around each stereogenic centre
and assigns CIP labels.  This means:

- `MolToSmiles` produces `@` / `@@` markers.
- `MolToInchi` includes the `/t` (stereo) and `/m` layers.
- The MOL block carries chiral parity flags.

### Open Babel backend

OB uses the `readconformer` option during InChI generation to detect
stereochemistry from the 3-D coordinates.  OB's own `mol.write("can")`
**may** include chiral markers depending on whether OB's perception assigned
them.

### Consistency note

When both backends detect the same stereochemistry, their InChI strings
(including the chiral layer) should be identical.  The test suite verifies
this.  If they differ, it indicates that one backend assigned a different
bond graph or chiral configuration.

## Architecture

```text
                         ┌──────────────────────┐
                         │  Input string         │
                         │  (XYZ / SMI / InChI / │
                         │   SDF / MOL / MOL2 /  │
                         │   PDB / CIF)          │
                         └──────────┬───────────┘
                                    │
                     MolecularReader.read()
                                    │
                  backend="rdkit"   │   backend="openbabel"
                         ┌──────────┴───────────┐
                         ▼                      ▼
               DetermineBonds()         OB → MOL block →
               (bond + charge + chiral)  Chem.MolFromMolBlock
                         │                      │
                         └──────────┬───────────┘
                                    ▼
                              Chem.Mol
                                    │
                        MemoryConverter.to_*()
                                    │
            ┌───────────────────────┼───────────────────────┐
            ▼                       ▼                       ▼
      RDKit native:       RDKit → MOL block         RDKit native:
      SMILES, InChI,      → OB write:               XYZ, BOM
      InChIKey, MOL,      PDB, MOL2, CIF
      SDF
```

- **All formats** go through `MolecularReader` → `Chem.Mol` first.
- **Backend** only matters for XYZ input (bond perception) and for formats
  routed through OB at read time (MOL2, PDB, CIF, and any format when
  `backend="openbabel"` is explicitly set).
- **MemoryConverter** writes deterministically: RDKit-native formats (SMILES,
  InChI, InChIKey, MOL, SDF, XYZ, BOM) use RDKit directly; PDB, MOL2, and CIF
  go through a MOL-block → OB round-trip for formatting only.

## When to choose which backend

| Scenario | Recommended backend |
| --- | --- |
| Neutral organic molecules | Either (InChI should agree) |
| Charged molecules (ions, zwitterions) | **RDKit** — charge constrains bond solving |
| Transition-metal complexes | **RDKit** — valence rules handle metals better |
| Molecules with stereocentres | **RDKit** — `embedChiral=True` by default |
| Unusual / non-standard bonding | **RDKit** — valence checks catch impossible graphs |
| Batch processing where speed matters | **Open Babel** — distance heuristics are faster |
| XYZ with exotic elements that RDKit rejects | **Open Babel** — more permissive |

## References

- Kim, Y., & Kim, W. Y. (2015). Universal Structure Conversion Method for
  Organic Molecules: From Atomic Coordinates to One-Dimensional and
  Two-Dimensional Representations. *Journal of Cheminformatics*, 7, 53.
- RDKit `rdDetermineBonds` documentation
- Open Babel bond perception: `OBMol::ConnectTheDots` and `OBMol::PerceiveBondOrders`
