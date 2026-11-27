#!/usr/bin/env python
"""Align the laccase family and build a distance tree.

MAFFT is used when it is on PATH. When it is not, a self-contained centre-star
progressive alignment is built with Biopython's pairwise aligner, so the
pipeline still runs offline. The fallback is adequate for a family this
conserved but is clearly inferior to MAFFT, and the choice is reported.

Outputs the alignment, a per-column conservation table (Shannon entropy and
modal-residue frequency) and a neighbour-joining tree.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from collections import Counter
from math import log2
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from Bio import AlignIO, Phylo, SeqIO
from Bio.Align import MultipleSeqAlignment, PairwiseAligner, substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

GAP = "-"


def mafft(fasta: Path, out: Path) -> bool:
    exe = shutil.which("mafft")
    if not exe:
        return False
    with open(out, "w") as fh:
        subprocess.run([exe, "--auto", "--quiet", str(fasta)], stdout=fh, check=True)
    return True


def _aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11
    al.extend_gap_score = -1
    al.mode = "global"
    return al


def centre_star(records) -> MultipleSeqAlignment:
    """Progressive alignment against the most central sequence.

    Each sequence is aligned to the centre; gaps opened in the centre by any
    pairwise alignment are propagated to every sequence already placed, which
    is the standard centre-star merge.
    """
    al = _aligner()
    seqs = [str(r.seq) for r in records]
    n = len(seqs)
    scores = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            s = al.score(seqs[i], seqs[j])
            scores[i][j] = scores[j][i] = s
    centre = max(range(n), key=lambda i: sum(scores[i]))
    print(f"  centre sequence: {records[centre].id}", file=sys.stderr)

    merged_centre = seqs[centre]
    rows = {centre: seqs[centre]}
    for k in range(n):
        if k == centre:
            continue
        aln = al.align(merged_centre.replace(GAP, ""), seqs[k])[0]
        c_aln, o_aln = str(aln[0]), str(aln[1])

        # Re-insert the gaps the merged centre already had, then propagate the
        # new gaps opened in this pairwise alignment to all existing rows.
        new_rows = {i: [] for i in rows}
        new_other = []
        pos = 0
        for c_char, o_char in zip(c_aln, o_aln):
            if c_char == GAP:
                for i in rows:
                    new_rows[i].append(GAP)
                new_other.append(o_char)
                continue
            while pos < len(merged_centre) and merged_centre[pos] == GAP:
                for i in rows:
                    new_rows[i].append(rows[i][pos])
                new_other.append(GAP)
                pos += 1
            for i in rows:
                new_rows[i].append(rows[i][pos])
            new_other.append(o_char)
            pos += 1
        while pos < len(merged_centre):
            for i in rows:
                new_rows[i].append(rows[i][pos])
            new_other.append(GAP)
            pos += 1

        rows = {i: "".join(v) for i, v in new_rows.items()}
        rows[k] = "".join(new_other)
        merged_centre = rows[centre]

    width = max(len(v) for v in rows.values())
    return MultipleSeqAlignment([
        SeqRecord(Seq(rows[i].ljust(width, GAP)), id=records[i].id, description="")
        for i in range(n)])


def conservation(alignment) -> pd.DataFrame:
    rows = []
    n = len(alignment)
    for col in range(alignment.get_alignment_length()):
        column = [rec.seq[col] for rec in alignment]
        residues = [c for c in column if c != GAP]
        counts = Counter(residues)
        total = len(residues)
        if total == 0:
            rows.append({"column": col, "gap_fraction": 1.0, "entropy": 0.0,
                         "modal_residue": GAP, "modal_fraction": 0.0, "n_observed": 0})
            continue
        ent = -sum((c / total) * log2(c / total) for c in counts.values())
        modal, mc = counts.most_common(1)[0]
        rows.append({
            "column": col,
            "gap_fraction": 1 - total / n,
            "entropy": ent,
            "modal_residue": modal,
            "modal_fraction": mc / total,
            "n_observed": total,
            "residues_seen": "".join(sorted(counts)),
        })
    return pd.DataFrame(rows)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--metadata", default=None)
    a = p.parse_args()

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    records = list(SeqIO.parse(a.fasta, "fasta"))
    print(f"{len(records)} sequences")

    aln_path = out / "alignment.fasta"
    if mafft(Path(a.fasta), aln_path):
        print("  aligned with MAFFT")
        alignment = AlignIO.read(aln_path, "fasta")
        method = "mafft"
    else:
        print("  MAFFT not found - using the built-in centre-star aligner")
        alignment = centre_star(records)
        AlignIO.write(alignment, aln_path, "fasta")
        method = "centre-star (fallback)"

    cons = conservation(alignment)
    cons.to_csv(out / "conservation.tsv", sep="\t", index=False)
    print(f"  alignment: {len(alignment)} x {alignment.get_alignment_length()} ({method})")
    print(f"  fully conserved columns: {(cons.modal_fraction == 1).sum()}")

    calc = DistanceCalculator("blosum62")
    dm = calc.get_distance(alignment)
    tree = DistanceTreeConstructor().nj(dm)
    tree.root_at_midpoint()
    Phylo.write(tree, out / "tree.newick", "newick")

    fig, ax = plt.subplots(figsize=(8, max(4, 0.22 * len(records))))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: c.name if c.is_terminal() else "")
    ax.set_title(f"Laccase family ({method})")
    fig.tight_layout()
    fig.savefig(out / "tree.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
