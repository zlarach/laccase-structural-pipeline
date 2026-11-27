#!/usr/bin/env python
"""Prepare the receptor, a docking box at the T1 site, and 3D substrates.

The box is centred on the T1 copper detected by copper_sites.py - that is the
site where laccases oxidise their reducing substrates, and it sits in a
shallow solvent-exposed cleft rather than a buried cavity, so the box is kept
generous.
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def fetch_pdb(pdb_id: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        print(f"  using cached {dest}")
        return dest
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    print(f"  downloading {url}")
    urllib.request.urlretrieve(url, dest)
    return dest


def write_receptor(pdb: Path, chain: str, keep_copper: bool, out: Path) -> int:
    kept = []
    for ln in pdb.read_text().splitlines(keepends=True):
        if ln.startswith("ATOM") and ln[21] == chain:
            kept.append(ln)
        elif ln.startswith("HETATM") and ln[17:20].strip() == "CU" and keep_copper:
            kept.append(ln)
    out.write_text("".join(kept) + "END\n")
    return len(kept)


def embed(smiles, names, out_sdf: Path, n_confs=20, seed=42) -> int:
    w = Chem.SDWriter(str(out_sdf))
    ok = 0
    for smi, name in zip(smiles, names):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.pruneRmsThresh = 0.5
        ids = AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=params)
        if not ids:
            print(f"  [warn] embedding failed: {name}", file=sys.stderr)
            continue
        try:
            res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
            best = int(np.argmin([e for _, e in res]))
        except Exception:
            best = 0
        mol.SetProp("_Name", str(name))
        w.write(mol, confId=ids[best])
        ok += 1
    w.close()
    return ok


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", required=True)
    p.add_argument("--pdb", required=True)
    p.add_argument("--copper-sites", required=True)
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    cfg = yaml.safe_load(open(a.config))
    dcfg, ref = cfg["docking"], cfg["reference"]
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    sites = json.load(open(a.copper_sites))
    t1 = [s for s in sites["sites"] if s["type"].rstrip("?") == "T1"]
    if not t1:
        raise SystemExit("No T1 copper found - cannot place the docking box.")
    centre = np.array(t1[0]["coord"], dtype=float)
    size = np.full(3, 2 * dcfg["box_padding"])

    n = write_receptor(Path(a.pdb), ref["chain"], not dcfg["strip_copper"],
                       out / "receptor.pdb")
    print(f"  receptor: chain {ref['chain']}, {n} atoms "
          f"({'copper kept' if not dcfg['strip_copper'] else 'copper stripped'})")
    print(f"  box centre {np.round(centre, 2)}  size {size[0]:.0f} A")

    (out / "box.txt").write_text(
        f"center_x = {centre[0]:.3f}\ncenter_y = {centre[1]:.3f}\ncenter_z = {centre[2]:.3f}\n"
        f"size_x = {size[0]:.1f}\nsize_y = {size[1]:.1f}\nsize_z = {size[2]:.1f}\n"
        f"exhaustiveness = {dcfg['exhaustiveness']}\nnum_modes = {dcfg['n_poses']}\n")

    subs = pd.read_csv(dcfg["substrates"], sep="\t")
    k = embed(subs["smiles"], subs["name"], out / "substrates.sdf")
    print(f"  substrates: {k}/{len(subs)} embedded")


if __name__ == "__main__":
    main()
