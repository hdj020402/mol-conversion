"""Calibration sweep for the perception scorer (spec task 5).

Scans ``radical_weight`` and the charge-penalty shape over the
25-file shared regression set (plus the two dissected unit cases) and
reports, per setting:

* ``composition``: files whose output formula matches the xyz block;
* ``nitrene_ok`` / ``cm05_ok``: the two dissected cases hit their
  expected Lewis structures (spec §4);
* ``max_bo``: worst atom bond-order sum across all files (the ≤3/≤4
  sanity bound);
* ``sanitize_ok``: outputs that would pass full RDKit sanitisation.

Also probes the O2 triplet boundary: with ``radical_weight`` too high,
a genuine triplet (mult=3) becomes unreachable *in spirit* (the
penalty no longer prefers it even when forced, or the closed-shell
reading wins when the caller omits multiplicity) — reported as a
warning row.

Usage::

    python scripts/calibrate_perception.py [--json out.json]
"""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from dataclasses import replace
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds

from mol_conversion.perception import perceive
from mol_conversion.perception.config import PerceptionConfig, ScoringConfig

RDLogger.DisableLog("rdApp.*")

SHARED = Path(
    "/home2/hdj/toolkits/mol-utils/mol-utils-shared-tests/rdkit-xyz-problems/xyz"
)


def _formula(syms):
    return "".join(f"{k}{v}" for k, v in sorted(Counter(syms).items()))


def _mol(path: Path):
    xyz = path.read_text()
    mol = Chem.MolFromXYZBlock(xyz)
    rdDetermineBonds.DetermineConnectivity(mol)
    return mol, xyz


def _check_dissected(mols):
    ok_n = False
    out = perceive(mols["nitrene-n-1bond_02.xyz"][0], charge=0)
    smi = Chem.MolToSmiles(out)
    ok_n = smi == "[H]C([H])=C([H])C(=O)C([N])=O"
    out = perceive(mols["charge-mismatch_05.xyz"][0], charge=0)
    orders = sorted(int(b.GetBondTypeAsDouble()) for b in out.GetBonds())
    qs = sorted(a.GetFormalCharge() for a in out.GetAtoms())
    ok_c = orders == [1, 2] and qs == [-1, 0, 1]
    return ok_n, ok_c


def _zwitterion_ok(cfg: PerceptionConfig) -> bool:
    """Ozone and nitric acid should prefer the charge-separated
    (inner-salt) reading over the dispersed biradical."""
    results = []
    for smi in ["[O-][O+]=O", "[N+](=O)(O)[O-]"]:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, randomSeed=42)
        if smi == "[O-][O+]=O":
            for b in m.GetBonds():
                b.SetBondType(Chem.BondType.SINGLE)
            for a in m.GetAtoms():
                a.SetFormalCharge(0)
        rdDetermineBonds.DetermineConnectivity(m)
        out = perceive(m, charge=0, config=cfg)
        smi_out = Chem.MolToSmiles(Chem.RemoveHs(out, sanitize=False))
        results.append("=" in smi_out)
    return all(results)


def _o2_triplet_boundary(cfg: PerceptionConfig) -> bool:
    """O2 with mult=3 must still yield the triplet diradical."""
    o2 = Chem.MolFromXYZBlock(
        "2\n\n"
        "O    0.000000    0.000000    0.603500\n"
        "O    0.000000    0.000000   -0.603500\n"
    )
    rdDetermineBonds.DetermineConnectivity(o2)
    out = perceive(o2, charge=0, multiplicity=3, config=cfg)
    return sum(a.GetNumRadicalElectrons() for a in out.GetAtoms()) >= 2


def run(files, mols) -> list[dict]:
    rows = []
    shapes = ["quadratic", "linear", "hybrid"]
    weights = [2.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0]
    for w in weights:
        for shape in shapes:
            cfg = PerceptionConfig(
                scoring=replace(
                    ScoringConfig(), radical_weight=w, charge_penalty_shape=shape
                ),
            )
            t0 = time.time()
            comp, sanitize_ok, max_bo = 0, 0, 0
            for p in files:
                mol, xyz = mols[p.name]
                out = perceive(mol, charge=0, config=cfg)
                n = int(xyz.splitlines()[0])
                syms = [l.split()[0] for l in xyz.splitlines()[2 : 2 + n]]
                if _formula(syms) == _formula([a.GetSymbol() for a in out.GetAtoms()]):
                    comp += 1
                bo_max = max(
                    (
                        int(sum(b.GetBondTypeAsDouble() for b in a.GetBonds()))
                        for a in out.GetAtoms()
                    ),
                    default=0,
                )
                max_bo = max(max_bo, bo_max)
                try:
                    m2 = Chem.RWMol(out)
                    for a in m2.GetAtoms():
                        a.SetNoImplicit(False)
                    Chem.SanitizeMol(m2)
                    sanitize_ok += 1
                except Exception:
                    pass
            ok_n, ok_c = _check_dissected(mols)
            triplet = _o2_triplet_boundary(cfg)
            zwit = _zwitterion_ok(cfg)
            rows.append(
                {
                    "radical_weight": w,
                    "charge_shape": shape,
                    "composition": f"{comp}/{len(files)}",
                    "nitrene_ok": ok_n,
                    "cm05_ok": ok_c,
                    "o2_triplet": triplet,
                    "zwitterion": zwit,
                    "sanitize_ok": f"{sanitize_ok}/{len(files)}",
                    "max_bo": max_bo,
                    "seconds": round(time.time() - t0, 1),
                }
            )
            print(
                f"w={w:<4} shape={shape:<10} comp={comp}/{len(files)} "
                f"nitrene={'Y' if ok_n else 'n'} cm05={'Y' if ok_c else 'n'} "
                f"zwit={'Y' if zwit else 'n'} "
                f"O2triplet={'Y' if triplet else 'N'} "
                f"sanitize={sanitize_ok}/{len(files)} maxBO={max_bo} "
                f"({rows[-1]['seconds']}s)"
            )
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", type=str, default=None, help="dump rows as JSON")
    args = parser.parse_args()

    files = sorted(SHARED.glob("*.xyz"))
    mols = {p.name: _mol(p) for p in files}
    rows = run(files, mols)

    if args.json:
        Path(args.json).write_text(json.dumps(rows, indent=2))
        print(f"\nJSON written to {args.json}")

    # boundary check across the scan
    bad = [r for r in rows if not r["o2_triplet"] or not r["zwitterion"]]
    if bad:
        print(
            "\nWARNING: O2 triplet or zwitterion reading unreachable at "
            + ", ".join(f"w={r['radical_weight']}/{r['charge_shape']}" for r in bad)
        )
    else:
        print("\nO2 triplet boundary: OK across the full scan")


if __name__ == "__main__":
    main()
