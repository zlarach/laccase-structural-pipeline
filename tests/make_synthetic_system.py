#!/usr/bin/env python
"""Build a self-consistent synthetic test system: one structure, its own
sequence, and a family of homologues.

The point is to exercise the whole pipeline offline with inputs that actually
correspond to each other - the PDB residue numbering matches the reference
FASTA, and the family alignment maps onto it - so the copper detection, pocket
analysis and mutant design can all be checked without downloading anything.

The structure is a self-avoiding random walk, not a real fold. It reproduces
only the features the pipeline reads: an isolated T1 copper with 2 His + 1 Cys,
a trinuclear T2/T3 cluster, and residues at varying distances and exposures
around the T1 site.
"""
import sys
from pathlib import Path

import numpy as np

AA = list("ACDEFGHIKLMNPQRSTVWY")
SIDECHAIN = {"HIS": ("NE2", "N"), "CYS": ("SG", "S"), "PHE": ("CZ", "C"),
             "ASP": ("OD1", "O"), "GLU": ("OE1", "O"), "ASN": ("ND2", "N"),
             "GLN": ("NE2", "N"), "SER": ("OG", "O"), "THR": ("OG1", "O"),
             "TYR": ("OH", "O"), "TRP": ("NE1", "N"), "ARG": ("NH1", "N"),
             "LYS": ("NZ", "N"), "MET": ("SD", "S")}
ONE2THREE = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
             "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
             "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
             "W": "TRP", "Y": "TYR"}
rng = np.random.default_rng(11)


def random_walk(n, step=3.8, min_dist=3.6, tries=400):
    pts = [np.zeros(3)]
    for _ in range(n - 1):
        for _ in range(tries):
            v = rng.normal(size=3)
            v = v / np.linalg.norm(v) * step
            cand = pts[-1] + v
            if len(pts) < 3 or min(np.linalg.norm(cand - p) for p in pts[:-1]) > min_dist:
                pts.append(cand)
                break
        else:
            pts.append(pts[-1] + v)
    return np.array(pts)


def spatial_neighbours(ca, i, k, exclude_window=3):
    d = np.linalg.norm(ca - ca[i], axis=1)
    order = np.argsort(d)
    out = []
    for j in order:
        if abs(int(j) - i) <= exclude_window:
            continue
        out.append(int(j))
        if len(out) == k:
            break
    return out


def main(outdir, length=240, n_family=14):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    ca = random_walk(length)
    seq = list(rng.choice(AA, length))

    # --- T1 site: one residue plus its two spatial neighbours ----------------
    i = int(rng.integers(30, length - 30))
    t1_res = [i] + spatial_neighbours(ca, i, 2)
    t1_cu = ca[t1_res].mean(axis=0)

    # --- trinuclear cluster, far from T1 ------------------------------------
    far = int(np.argmax(np.linalg.norm(ca - t1_cu, axis=1)))
    cluster_res = [far] + spatial_neighbours(ca, far, 7)
    base = ca[cluster_res].mean(axis=0)
    cu_cluster = [base + np.array([0.0, 0.0, 0.0]),        # T3a
                  base + np.array([3.3, 0.0, 0.0]),        # T3b
                  base + np.array([1.65, 3.65, 0.0])]      # T2

    # keep the coppers clear of backbone atoms: real metals are >3 A from any
    # atom that does not coordinate them
    backbone = np.vstack([ca, ca + np.array([-1.2, 0.3, 0.0]),
                          ca + np.array([1.2, 0.3, 0.0]),
                          ca + np.array([1.9, 1.2, 0.0])])

    def relax(cu, others, min_clear=3.4, steps=300):
        cu = np.array(cu, dtype=float)
        for _ in range(steps):
            d = np.linalg.norm(backbone - cu, axis=1)
            j = int(np.argmin(d))
            if d[j] >= min_clear and all(
                    np.linalg.norm(cu - o) > 2.9 for o in others):
                break
            push = cu - backbone[j]
            cu = cu + push / (np.linalg.norm(push) + 1e-9) * 0.25
        return cu

    t1_cu = relax(t1_cu, [])
    for n in range(len(cu_cluster)):
        cu_cluster[n] = relax(cu_cluster[n],
                              [c for m, c in enumerate(cu_cluster) if m != n])

    for idx, aa in zip(t1_res, "HHC"):
        seq[idx] = aa
    for idx in cluster_res:
        seq[idx] = "H"

    ligand_positions = {}
    for idx, cu in zip(t1_res, [t1_cu] * 3):
        ligand_positions[idx] = cu
    for n, idx in enumerate(cluster_res):
        ligand_positions[idx] = cu_cluster[[0, 0, 0, 1, 1, 1, 2, 2][n]]

    # --- write the PDB -------------------------------------------------------
    lines, serial = [], 1

    def atom(rec, name, resname, rnum, xyz, elem):
        nonlocal serial
        lines.append(f"{rec:<6s}{serial:5d} {name:<4s} {resname:>3s} A{rnum:4d}    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 20.00"
                     f"          {elem:>2s}\n")
        serial += 1

    for k in range(length):
        resname = ONE2THREE[seq[k]]
        atom("ATOM", "N", resname, k + 1, ca[k] + np.array([-1.2, 0.3, 0.0]), "N")
        atom("ATOM", "CA", resname, k + 1, ca[k], "C")
        atom("ATOM", "C", resname, k + 1, ca[k] + np.array([1.2, 0.3, 0.0]), "C")
        atom("ATOM", "O", resname, k + 1, ca[k] + np.array([1.9, 1.2, 0.0]), "O")
        if resname in SIDECHAIN:
            name, elem = SIDECHAIN[resname]
            if k in ligand_positions:
                cu = ligand_positions[k]
                v = ca[k] - cu
                pos = cu + v / np.linalg.norm(v) * 2.1   # coordinating distance
            else:
                v = rng.normal(size=3)
                pos = ca[k] + v / np.linalg.norm(v) * 2.4
            atom("ATOM", name, resname, k + 1, pos, elem)
        else:
            v = rng.normal(size=3)
            atom("ATOM", "CB", resname, k + 1, ca[k] + v / np.linalg.norm(v) * 1.5, "C")

    for n, cu in enumerate([t1_cu] + cu_cluster):
        atom("HETATM", "CU", "CU", 900 + n, cu, "CU")
    (out / "structure.pdb").write_text("".join(lines) + "END\n")

    # --- reference FASTA (numbering matches the PDB) -------------------------
    ref = "".join(seq)
    (out / "reference.fasta").write_text(f">SYNREF_structure\n" +
                                         "\n".join(ref[i:i + 60]
                                                   for i in range(0, len(ref), 60)) + "\n")

    # --- family: mutate the reference, keep the copper ligands invariant -----
    invariant = set(t1_res) | set(cluster_res)
    recs = [("SYNREF_structure", ref)]
    for k in range(n_family - 1):
        s = list(ref)
        rate = rng.uniform(0.05, 0.35)
        for j in range(length):
            if j in invariant:
                continue
            if rng.random() < rate:
                s[j] = rng.choice(AA)
        recs.append((f"SYN{k:02d}_species{k % 4}", "".join(s)))
    with open(out / "family.fasta", "w") as fh:
        for name, s in recs:
            fh.write(f">{name}\n")
            for j in range(0, len(s), 60):
                fh.write(s[j:j + 60] + "\n")

    print(f"structure.pdb: {length} residues, 4 coppers")
    print(f"  T1 ligands at residues {[r + 1 for r in sorted(t1_res)]}")
    print(f"  cluster ligands at residues {[r + 1 for r in sorted(cluster_res)]}")
    print(f"family.fasta: {len(recs)} sequences; reference.fasta matches the PDB numbering")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "/tmp/lac")
