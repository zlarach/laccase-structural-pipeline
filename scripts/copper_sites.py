#!/usr/bin/env python
"""Detect and classify the copper sites of a multicopper oxidase.

Nothing about the copper architecture is hardcoded. Every CU atom in the
structure is located, its protein ligands are found within a distance cutoff,
and the sites are then classified from their own coordination chemistry:

  T1  - the blue, mononuclear copper: 2 His + 1 Cys, and no other Cu nearby.
        This is where substrate oxidation happens.
  T2  - 2 His, part of the trinuclear cluster.
  T3  - 3 His each; the two T3 coppers sit close together and are bridged.

The T2 and T3 coppers together form the trinuclear cluster where O2 is reduced
to water. Grouping is done by Cu-Cu distance, so a structure missing its type-2
copper (a common crystallographic artefact) is reported as such rather than
silently mis-assigned.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.PDB import NeighborSearch, PDBParser, Selection

LIGATING_ATOMS = {"N", "O", "S"}


def load_chain(pdb_path: str, chain_id: str):
    s = PDBParser(QUIET=True).get_structure("x", pdb_path)
    model = next(s.get_models())
    if chain_id not in [c.id for c in model]:
        raise SystemExit(f"Chain {chain_id} not in {pdb_path}")
    return model, model[chain_id]


def copper_atoms(model):
    out = []
    for atom in model.get_atoms():
        if atom.element.upper() == "CU":
            out.append(atom)
    return out


def ligands_of(atom, all_atoms, cutoff, min_distance=1.6):
    """Protein atoms coordinating `atom`.

    Contacts shorter than `min_distance` are physically impossible for a
    Cu-N/O/S bond (typical range 1.9-2.5 A) and indicate a modelling or
    refinement problem rather than coordination, so they are reported
    separately instead of being counted as ligands.
    """
    ns = NeighborSearch(all_atoms)
    found, clashes = [], []
    for nb in ns.search(atom.coord, cutoff):
        if nb is atom or nb.element.upper() == "CU":
            continue
        if nb.element.upper() not in LIGATING_ATOMS:
            continue
        res = nb.get_parent()
        if res.id[0] != " ":        # skip waters/heteroatoms as formal ligands
            continue
        entry = {
            "resname": res.get_resname(),
            "resnum": res.id[1],
            "chain": res.get_parent().id,
            "atom": nb.get_id(),
            "distance": float(np.linalg.norm(nb.coord - atom.coord)),
        }
        (clashes if entry["distance"] < min_distance else found).append(entry)
    return (sorted(found, key=lambda d: d["distance"]),
            sorted(clashes, key=lambda d: d["distance"]))


def assign_types(sites, coords, cluster_distance):
    """Assign T1/T2/T3 using the structural definition, not ligand counts alone.

    Counting histidines alone is unreliable: the T3 coppers are bridged, so a
    single His can fall inside the cutoff of two metals at once. Instead:

      * T1  - carries a cysteine thiolate, which no other copper in a
              multicopper oxidase does, and is isolated from the others.
      * T3  - the closest copper pair inside the trinuclear cluster.
      * T2  - the remaining cluster copper (the one with only two histidines).

    Ligand composition is still used as a fallback when the cluster is
    incomplete, which happens often in type-2-depleted crystal forms.
    """
    for s in sites:
        s["type"] = "unassigned"

    for s in sites:
        has_cys = any(l["resname"] == "CYS" for l in s["ligands"])
        if has_cys and not s["in_cluster"]:
            s["type"] = "T1"

    cluster = [s for s in sites if s["in_cluster"]]
    ambiguity = None
    if len(cluster) >= 2:
        dists = sorted(
            ((float(np.linalg.norm(coords[x["index"]] - coords[y["index"]])), x, y)
             for x, y in combinations(cluster, 2)), key=lambda z: z[0])
        best, x, y = dists[0]
        if len(dists) > 1 and dists[1][0] - best < 0.3:
            ambiguity = (f"the two shortest Cu-Cu distances in the cluster differ by only "
                         f"{dists[1][0] - best:.2f} A ({best:.2f} vs {dists[1][0]:.2f}); "
                         f"the T2/T3 assignment is not confident")
        for s in (x, y):
            s["type"] = "T3"
        for s in cluster:
            if s["type"] == "unassigned":
                s["type"] = "T2"

    # fallback for anything still unassigned (isolated or partial sites)
    for s in sites:
        if s["type"] != "unassigned":
            continue
        names = [l["resname"] for l in s["ligands"]]
        if "CYS" in names:
            s["type"] = "T1?"
        elif names.count("HIS") >= 3:
            s["type"] = "T3?"
        elif names.count("HIS") == 2:
            s["type"] = "T2?"
    return sites, ambiguity


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdb", required=True)
    p.add_argument("--chain", default="A")
    p.add_argument("--cutoff", type=float, default=2.8)
    p.add_argument("--cluster-distance", type=float, default=5.0)
    p.add_argument("--min-distance", type=float, default=1.6,
                   help="contacts shorter than this are treated as clashes")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    model, _ = load_chain(a.pdb, a.chain)
    atoms = Selection.unfold_entities(model, "A")
    cus = copper_atoms(model)
    if not cus:
        raise SystemExit("No copper atoms found - is this the right structure?")

    sites = []
    for i, cu in enumerate(cus):
        lig, clash = ligands_of(cu, atoms, a.cutoff, a.min_distance)
        sites.append({
            "index": i,
            "coord": [round(float(x), 3) for x in cu.coord],
            "n_ligands": len(lig),
            "n_his": sum(1 for l in lig if l["resname"] == "HIS"),
            "n_cys": sum(1 for l in lig if l["resname"] == "CYS"),
            "ligands": lig,
            "clashes": clash,
        })

    # Trinuclear cluster: coppers within cluster_distance of each other
    coords = [cu.coord for cu in cus]
    close = {i: set() for i in range(len(cus))}
    for i, j in combinations(range(len(cus)), 2):
        d = float(np.linalg.norm(coords[i] - coords[j]))
        if d <= a.cluster_distance:
            close[i].add(j)
            close[j].add(i)
    for s in sites:
        s["neighbours"] = sorted(close[s["index"]])
        s["in_cluster"] = len(close[s["index"]]) > 0

    _, ambiguity = assign_types(sites, coords, a.cluster_distance)

    # A T1 copper must be isolated; flag anything inconsistent instead of fixing it
    warnings = [ambiguity] if ambiguity else []
    for s in sites:
        if s["clashes"]:
            worst = s["clashes"][0]
            warnings.append(
                f"Cu{s['index']}: {len(s['clashes'])} contact(s) below "
                f"{a.min_distance} A, closest {worst['resname']}{worst['resnum']}:"
                f"{worst['atom']} at {worst['distance']:.2f} A - not counted as ligands")
    t1 = [s for s in sites if s["type"].startswith("T1")]
    if len(t1) != 1:
        warnings.append(f"expected exactly one T1 copper, found {len(t1)}")
    for s in t1:
        if s["in_cluster"]:
            warnings.append("T1 copper is close to another copper - check the structure")
    cluster = [s for s in sites if s["in_cluster"]]
    if len(cluster) != 3:
        warnings.append(f"trinuclear cluster has {len(cluster)} coppers "
                        f"(a missing T2 copper is a common crystallographic artefact)")

    result = {"pdb": a.pdb, "chain": a.chain, "n_copper": len(cus),
              "sites": sites, "warnings": warnings}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    json.dump(result, open(a.out, "w"), indent=2)

    print(f"{len(cus)} copper atoms in {Path(a.pdb).name} chain {a.chain}")
    for s in sites:
        lig = ", ".join(f"{l['resname']}{l['resnum']}:{l['atom']}({l['distance']:.2f})"
                        for l in s["ligands"])
        tag = "cluster" if s["in_cluster"] else "isolated"
        print(f"  Cu{s['index']}  {s['type']:5s} {tag:9s} {lig}")
    for w in warnings:
        print(f"  [warning] {w}")


if __name__ == "__main__":
    main()
