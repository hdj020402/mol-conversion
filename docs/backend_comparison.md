# Bond-Perception Backends

`MemoryConverter` provides two backends for inferring chemical bonds from XYZ
coordinates.  XYZ files carry only elements and 3-D positions — no bond, charge,
or stereochemistry information — so bond perception is the critical first step
in any XYZ-to-anything conversion.

## Summary

| | RDKit (`"rdkit"`, default) | Open Babel (`"openbabel"`) |
| --- | --- | --- |
| Algorithm | xyz2mol — constraint optimisation | Distance heuristics (covalent radii) |
| Charge | `total_charge` constrains bond solving | Applied **after** bond perception |
| Stereochemistry | `AssignChiralTypesFrom3D` | `readconformer` → OB chiral perception |
| Sanitisation | Runs during `DetermineBonds` | Not part of bond perception |
| Fails when | No valid valence bond graph exists | Almost never (may produce chemically unreasonable bonds) |
| Formats written directly | SMILES, MOL, SDF, InChI, InChIKey, RDKit Mol | All via Open Babel writers |

## Algorithmic differences

### Open Babel — distance heuristics

OB looks up covalent radii for each atom pair.  If the interatomic distance
falls within a threshold, a bond is created.  Bond *order* is then assigned by
a separate `PerceiveBondOrders` step that distributes available valence
electrons across the connectivity graph.

This is fast and works well for ordinary organic molecules, but has
limitations:

- **No formal-charge awareness during bond perception.**  OB's bond perception
  does not consider `total_charge`.  Charges are applied afterwards (`SetFormalCharge`,
  `SetTotalCharge`), so the bond graph of a neutral radical and its charged
  counterpart are identical.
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

Additionally, `embedChiral=True` (the default used in `_xyz_to_rdkit_mol`)
runs `AssignChiralTypesFrom3D` to detect tetrahedral and E/Z stereochemistry
from the 3-D coordinates, followed by `SanitizeMol`.

## Charge handling paths

### `formal_charges` (explicit per-atom)

Both backends accept a `{atom_idx: charge}` dict.  The user-provided charges
**override** whatever the backend inferred.

| Backend | Behaviour |
| --- | --- |
| RDKit | `DetermineBonds(charge=sum(formal_charges))` → overwrite atom charges |
| Open Babel | OB perceives bonds first → `SetFormalCharge` on each atom |

### `total_charge` (molecule-level)

| Backend | Behaviour |
| --- | --- |
| RDKit | Passed directly as the `charge` constraint to `DetermineBonds`.  Bond orders and per-atom formal charges are jointly determined. |
| Open Babel | Internally calls `_infer_formal_charges` (which runs RDKit's `DetermineBonds` solely for charge inference), then applies the resulting per-atom charges to the OB molecule **after** OB has already perceived bonds.  The charge therefore influences the output formats (SMILES, InChI) but **not** the bond graph. |

### When both are provided

Both backends validate `sum(formal_charges) == total_charge` and raise
`ValueError` on mismatch.

## Stereochemistry

### RDKit backend

`_xyz_to_rdkit_mol` calls `DetermineBonds` with `embedChiral=True` (the
default).  After bond-order determination, RDKit inspects the 3-D geometry
around each stereogenic centre and assigns CIP labels.  This means:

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

## Format output routing

```text
                     ┌──────────────────────┐
                     │  XYZ string           │
                     └──────────┬───────────┘
                                │
              backend="rdkit"   │   backend="openbabel"
                     ┌──────────┴───────────┐
                     ▼                      ▼
           DetermineBonds()          pybel.readstring("xyz")
           (bond + charge + chiral)   (distance heuristics)
                     │                      │
                     ▼                      ▼
               Chem.Mol              pybel.Molecule
                     │                      │
        ┌────────────┼──────────────┐        │
        ▼            ▼              ▼        ▼
    SMILES        MOL block      InChI     (all formats)
    (MolToSmiles) (MolToMolBlock)(MolToInchi)
        │            │              │
        │            ├─ SDF (+$$$$) │
        │            │              │
        │            └─ PDB/MOL2/CIF│
        │              (via OB)     │
        ▼                           │
    RDKit Mol                       │
    (short-circuit)                 │
                                    ▼
                            pybel.Molecule
                            (OB writers)
```

- **Green paths**: RDKit writes the format directly — the backend choice fully
  determines the output.
- **Orange paths**: RDKit perceives bonds, then the MOL block is handed to
  Open Babel for format writing.  The bond graph is RDKit's; the formatting
  is OB's.  PDB, MOL2, and CIF always take this path because RDKit cannot
  write them natively.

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
| Need OB-only output formats (MOL2, CIF) | Either — both go through OB for writing |

## References

- Kim, Y., & Kim, W. Y. (2015). Universal Structure Conversion Method for
  Organic Molecules: From Atomic Coordinates to One-Dimensional and
  Two-Dimensional Representations. *Journal of Cheminformatics*, 7, 53.
- RDKit `rdDetermineBonds` documentation
- Open Babel bond perception: `OBMol::ConnectTheDots` and `OBMol::PerceiveBondOrders`
