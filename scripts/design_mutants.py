#!/usr/bin/env python
"""Propose in-silico mutations in the T1 substrate pocket.

The selection rule is deliberately conservative, because a mutation that
destroys the enzyme teaches nothing:

1. Never touch a copper ligand, or any residue the alignment shows is
   essentially invariant across the family.
2. Prefer positions that are close to the T1 copper, solvent-accessible, and
   already variable across laccases - nature has demonstrated those tolerate
   substitution.
3. Draw the substitutions from residues actually observed at that alignment
   column in other laccases, rather than from an arbitrary amino-acid menu.
   A substitution seen in a working homologue is far more likely to fold.

The output is a table of proposals with their rationale and a FASTA of mutant
sequences ready to fold with ColabFold/AlphaFold. No empirical stability
predictor (FoldX, Rosetta) is used, so these are hypotheses to test, not
ranked by predicted ddG - see the README.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import yaml
from Bio import AlignIO, SeqIO

# Substitutions that most often break a fold when introduced blind
RISKY = {"P", "G", "C", "W"}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pocket", required=True)
    p.add_argument("--alignment", required=True)
    p.add_argument("--reference-id", required=True)
    p.add_argument("--reference-fasta", required=True,
                   help="ungapped reference sequence to mutate")
    p.add_argument("--config", required=True)
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    cfg = yaml.safe_load(open(a.config))["mutants"]
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    pocket = pd.read_csv(a.pocket, sep="\t")
    alignment = AlignIO.read(a.alignment, "fasta")
    ref_rec = next(SeqIO.parse(a.reference_fasta, "fasta"))
    ref_seq = str(ref_rec.seq)

    if "modal_fraction" not in pocket.columns:
        raise SystemExit("The pocket table has no conservation columns - run "
                         "pocket_residues.py with --alignment and --conservation.")

    cand = pocket[
        (~pocket["is_copper_ligand"])
        & (pocket["alignment_column"].notna())
        & (pocket["modal_fraction"] <= cfg["max_conservation"])
        & (pocket["relative_sasa"] >= 0.05)
    ].copy()

    # rank: close to the copper and variable in the family
    cand["score"] = (1 / (cand["distance_to_T1"] + 1)) * (1 - cand["modal_fraction"])
    cand = cand.nlargest(cfg["max_positions"], "score")

    columns = {int(c): [str(r.seq[int(c)]) for r in alignment]
               for c in cand["alignment_column"]}

    proposals, records = [], []
    for _, r in cand.iterrows():
        col = int(r["alignment_column"])
        observed = pd.Series([c for c in columns[col] if c != "-"]).value_counts()
        wt = r["aa"]
        alts = [aa for aa in observed.index if aa != wt]
        if cfg.get("strategy") == "family":
            alts = [aa for aa in alts if aa not in RISKY or observed[aa] / observed.sum() > 0.1]
        alts = alts[:cfg["substitutions_per_position"]]

        for aa in alts:
            resnum = int(r["resnum"])
            idx = resnum - 1
            if not (0 <= idx < len(ref_seq)):
                continue
            if ref_seq[idx] != wt:
                # numbering offset between structure and reference sequence
                continue
            mutant = ref_seq[:idx] + aa + ref_seq[idx + 1:]
            name = f"{wt}{resnum}{aa}"
            proposals.append({
                "mutation": name,
                "resnum": resnum,
                "wild_type": wt,
                "mutant": aa,
                "distance_to_T1": r["distance_to_T1"],
                "relative_sasa": r["relative_sasa"],
                "family_modal_residue": r.get("modal_residue"),
                "family_modal_fraction": r.get("modal_fraction"),
                "frequency_in_family": round(float(observed[aa] / observed.sum()), 3),
                "rationale": (f"{wt}{resnum} lies {r['distance_to_T1']:.1f} A from the T1 "
                              f"copper with {r['relative_sasa']:.2f} relative exposure; "
                              f"{aa} occurs at this alignment column in "
                              f"{observed[aa]}/{int(observed.sum())} family members"),
            })
            records.append(f">{name}\n{mutant}\n")

    if not proposals:
        raise SystemExit("No mutable positions passed the filters - try relaxing "
                         "mutants.max_conservation or pocket.radius.")

    df = pd.DataFrame(proposals)
    df.to_csv(out / "mutant_proposals.tsv", sep="\t", index=False)
    (out / "mutants.fasta").write_text(f">WT\n{ref_seq}\n" + "".join(records))

    print(f"{len(cand)} mutable positions -> {len(df)} proposals")
    print(df[["mutation", "distance_to_T1", "relative_sasa",
              "frequency_in_family"]].to_string(index=False))
    print(f"\nSequences to fold: {out/'mutants.fasta'}")


if __name__ == "__main__":
    main()
