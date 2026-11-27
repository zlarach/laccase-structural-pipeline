#!/usr/bin/env python
"""Describe the substrate-binding pocket around the T1 copper.

For every residue near the T1 site this reports its distance to the copper,
its relative solvent accessibility, whether it is a copper ligand, and - by
mapping the structure onto the family alignment - how conserved that position
is across laccases. That combination is what makes a position a sensible
mutagenesis target: close enough to the substrate to matter, exposed enough to
contact it, not part of the metal machinery, and already variable in nature.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import AlignIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser, Selection
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio.PDB.SASA import ShrakeRupley

# Theoretical maximum accessible surface areas (Tien et al., PLoS ONE 2013)
MAX_ASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "E": 223, "Q": 225,
           "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
           "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174}


def one_letter(resname: str) -> str | None:
    try:
        return index_to_one(three_to_index(resname))
    except Exception:
        return None


def chain_sequence(chain):
    seq, numbers = [], []
    for res in chain:
        if res.id[0] != " ":
            continue
        aa = one_letter(res.get_resname())
        if aa is None:
            continue
        seq.append(aa)
        numbers.append(res.id[1])
    return "".join(seq), numbers


def map_to_alignment(pdb_seq, aligned_ref):
    """Map each PDB residue index to a column of the family alignment.

    The construct in a crystal structure rarely matches the database sequence
    exactly (signal peptides, engineered mutations, disordered loops), so the
    two are aligned rather than assumed to correspond position by position.
    """
    ref_ungapped = aligned_ref.replace("-", "")
    col_of_ref_index = [i for i, c in enumerate(aligned_ref) if c != "-"]

    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score, al.mode = -11, -1, "global"
    aln = al.align(pdb_seq, ref_ungapped)[0]

    mapping = {}
    p_idx = r_idx = 0
    for p_char, r_char in zip(str(aln[0]), str(aln[1])):
        if p_char != "-" and r_char != "-":
            mapping[p_idx] = col_of_ref_index[r_idx]
        if p_char != "-":
            p_idx += 1
        if r_char != "-":
            r_idx += 1
    return mapping


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdb", required=True)
    p.add_argument("--chain", default="A")
    p.add_argument("--copper-sites", required=True)
    p.add_argument("--alignment", default=None)
    p.add_argument("--conservation", default=None)
    p.add_argument("--reference-id", default=None,
                   help="id of the reference sequence inside the alignment")
    p.add_argument("--radius", type=float, default=12.0)
    p.add_argument("--anchor", default="T1")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    sites = json.load(open(a.copper_sites))
    anchors = [s for s in sites["sites"] if s["type"].rstrip("?") == a.anchor]
    if not anchors:
        raise SystemExit(f"No {a.anchor} copper in {a.copper_sites}")
    centre = np.array(anchors[0]["coord"], dtype=float)
    ligand_keys = {(l["chain"], l["resnum"]) for s in sites["sites"] for l in s["ligands"]}

    structure = PDBParser(QUIET=True).get_structure("x", a.pdb)
    model = next(structure.get_models())
    ShrakeRupley().compute(model, level="R")
    chain = model[a.chain]

    seq, numbers = chain_sequence(chain)
    index_of_resnum = {n: i for i, n in enumerate(numbers)}

    mapping, cons = {}, None
    if a.alignment and a.reference_id:
        alignment = AlignIO.read(a.alignment, "fasta")
        match = [r for r in alignment if r.id.split("|")[0] == a.reference_id.split("|")[0]
                 or a.reference_id in r.id]
        if match:
            mapping = map_to_alignment(seq, str(match[0].seq))
            print(f"  mapped {len(mapping)}/{len(seq)} residues onto the alignment")
        else:
            print(f"  [warn] reference {a.reference_id} not in the alignment; "
                  f"conservation will be blank")
    if a.conservation:
        cons = pd.read_csv(a.conservation, sep="\t").set_index("column")

    rows = []
    for res in chain:
        if res.id[0] != " ":
            continue
        aa = one_letter(res.get_resname())
        if aa is None:
            continue
        d = min(float(np.linalg.norm(at.coord - centre)) for at in res)
        if d > a.radius:
            continue
        rel = res.sasa / MAX_ASA.get(aa, 200)
        col = mapping.get(index_of_resnum.get(res.id[1], -1))
        row = {
            "resnum": res.id[1], "resname": res.get_resname(), "aa": aa,
            "distance_to_T1": round(d, 2),
            "sasa": round(res.sasa, 1), "relative_sasa": round(rel, 3),
            "is_copper_ligand": (a.chain, res.id[1]) in ligand_keys,
            "alignment_column": col,
        }
        if cons is not None and col is not None and col in cons.index:
            c = cons.loc[col]
            row.update({"modal_residue": c["modal_residue"],
                        "modal_fraction": round(float(c["modal_fraction"]), 3),
                        "entropy": round(float(c["entropy"]), 3),
                        "residues_seen": c.get("residues_seen", "")})
        rows.append(row)

    df = pd.DataFrame(rows).sort_values("distance_to_T1")
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, sep="\t", index=False)

    print(f"{len(df)} residues within {a.radius} A of the {a.anchor} copper "
          f"({int(df['is_copper_ligand'].sum())} are copper ligands)")
    cols = [c for c in ["resnum", "resname", "distance_to_T1", "relative_sasa",
                        "is_copper_ligand", "modal_fraction"] if c in df]
    print(df[cols].head(12).to_string(index=False))


if __name__ == "__main__":
    main()
