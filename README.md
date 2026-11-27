# Laccase structural pipeline: family, copper sites, substrate pocket, mutants

A structural bioinformatics workflow for fungal laccases (EC 1.10.3.2), built around one question:

> **Which positions in the substrate-binding pocket of a laccase can be mutated to change its substrate preference — without disturbing the copper machinery that makes it an enzyme?**

Answering that needs three things to agree: a family alignment that says which positions nature already varies, a structure that says which residues actually line the oxidation site, and a docking run that says where substrates sit. This repository does all three from public data and proposes mutations only where all three agree.

Everything uses UniProt, the PDB and AlphaFold. No unpublished data.

---

## Why laccases

Laccases are blue multicopper oxidases that oxidise phenolics while reducing O₂ to water, with no peroxide and no cofactor regeneration. That makes them attractive for lignin valorisation, textile dye decolourisation and the degradation of phenolic pollutants — but their substrate range and redox potential are hard to engineer rationally, because the catalytic machinery is four copper ions that must not be touched.

The reference structure is **1GYC**, the *Trametes versicolor* laccase solved at 1.90 Å in its oxidised form with a full complement of coppers (Piontek, Antorini & Choinowski, *J Biol Chem* 277:37663, 2002), UniProt Q12718.

---

## Pipeline

```
UniProt (EC 1.10.3.2) ──► alignment + NJ tree ──► per-column conservation
                                                          │
PDB / AlphaFold ──► copper-site detection ──► T1 pocket ───┤
                      (T1 / T2 / T3)         + SASA        ▼
                                                   mutable positions
                                                          │
                                   ┌──────────────────────┴──────────────┐
                                   ▼                                     ▼
                      substrate docking at T1                 mutant sequences
                      (27 substrates, mediators,              for ColabFold +
                       phenolic pollutants)                   GROMACS setup
```

### Copper sites are detected, not hardcoded

`copper_sites.py` finds every Cu atom in the structure, lists its protein ligands within a distance cutoff, and classifies the sites from their own coordination chemistry:

- **T1** — carries a cysteine thiolate, which no other copper in a multicopper oxidase does, and sits isolated from the rest. This is where substrate oxidation happens.
- **T3** — the closest copper pair inside the trinuclear cluster.
- **T2** — the remaining cluster copper, with only two histidines.

Counting histidines alone would be unreliable, because the bridged T3 coppers can share a histidine inside the cutoff. The script also flags contacts shorter than 1.6 Å as refinement artefacts rather than bonds, warns when the T2/T3 assignment is ambiguous, and warns when the cluster has fewer than three coppers — type-2-depleted crystal forms are common and would otherwise be silently mis-assigned.

A detail worth noting in the output: fungal laccases have **no fourth ligand** at the T1 copper. The axial position holds a non-coordinating Phe or Leu rather than the Met found in lower-potential blue copper proteins, and that is part of why these enzymes reach high redox potentials. The pipeline reports it as an absence, which is the correct result, not a failure.

### Mutations are proposed conservatively

A position becomes a candidate only if it is close to the T1 copper, solvent-accessible, **not** a copper ligand, and **already variable across the family**. Substitutions are drawn from residues actually observed at that alignment column in other laccases — a residue seen in a working homologue is far likelier to fold than one picked from an arbitrary menu.

---

## What this pipeline does *not* do

These are the honest limits, and they matter more than the figures:

**Molecular dynamics here is apo-protein dynamics.** Standard biomolecular force fields (amber99sb-ildn and relatives) have no parameters for the T1, T2 or T3 copper sites. `gromacs/setup.sh` therefore strips the metals and builds the apo protein. That system is informative about the fold, loop flexibility and the shape of the substrate cleft — and says **nothing** about catalysis, electron transfer or metal coordination. Doing it properly means deriving bonded parameters (MCPB.py/Seminario) or a QM/MM treatment, and that is a project in itself. Running copper-containing MD with default parameters produces trajectories that look fine and are meaningless.

**Docking scores are not oxidation rates.** Laccase turnover is governed largely by the *redox potential difference* between the substrate and the T1 copper, with outer-sphere electron transfer across the protein. A good Vina score means a substrate can sit in the cleft at a plausible geometry — a necessary condition, nowhere near a sufficient one. Copper is kept in the receptor for geometry by default, but Vina does not model its coordination chemistry, so poses should be read qualitatively.

**No ΔΔG prediction.** Mutant proposals carry a structural and evolutionary rationale, not a stability or activity prediction. They are hypotheses to fold (ColabFold), then screen, then test at the bench.

**The built-in aligner is a fallback.** When MAFFT is absent, a centre-star progressive alignment is used so the pipeline still runs offline. It is adequate for a family this conserved and clearly inferior to MAFFT; the method used is printed and recorded.

**Crystal constructs are not database sequences.** 1GYC carries an engineered mutation and glycosylation sites, so the structure is mapped onto the alignment by pairwise alignment rather than by assuming the numbering matches.

---

## How to run

```bash
conda env create -f environment.yml && conda activate laccase-pipeline

make demo     # offline end-to-end test, no network, ~1 min
make all      # UniProt + PDB -> alignment, copper sites, pocket, mutant proposals
make dock     # substrate docking at the T1 site (needs vina + openbabel)
make md       # solvated apo system ready for GROMACS
```

`make demo` builds a **self-consistent synthetic system** — a structure, its own reference sequence with matching numbering, and a family of homologues — with an isolated T1 copper and a realistic trinuclear cluster planted in it. The full chain then runs against it. Because the ground truth is known, the demo is a real regression test: it checks that the copper sites are recovered, that the alignment preserves every input sequence exactly, and that the mutant designer refuses to touch the metal ligands.

---

## Substrate library

`data/substrates.smi` holds 27 compounds, every structure validated against its published molecular formula:

| Group | Examples |
|---|---|
| Assay substrates | ABTS, guaiacol, 2,6-dimethoxyphenol, syringaldazine |
| Lignin models | veratryl alcohol, vanillin, ferulic and sinapic acid |
| Mediators | HBT, TEMPO, violuric acid, acetosyringone |
| Endocrine disruptors | bisphenol A, nonylphenol, 17β-estradiol |
| Pharmaceutical pollutants | diclofenac, carbamazepine, sulfamethoxazole |
| Chlorophenols and PAHs | triclosan, pentachlorophenol, pyrene, benzo[a]pyrene |

The pollutant set is there because laccase bioremediation is the application where substrate-range engineering actually pays off.

---

## Repository layout

```
config/config.yaml         targets, cutoffs, pocket and mutant criteria, MD settings
data/substrates.smi        formula-validated substrate library
scripts/
  fetch_sequences.py       UniProt REST, cursor-paginated
  align_and_tree.py        MAFFT or built-in aligner, conservation, NJ tree
  copper_sites.py          T1/T2/T3 detection and classification from coordinates
  pocket_residues.py       T1 pocket, SASA, mapping onto the family alignment
  design_mutants.py        mutation proposals with rationale, mutant FASTA
  prepare_docking.py       receptor, T1 docking box, 3D substrates
  run_docking.sh           AutoDock Vina
gromacs/                   em/nvt/npt/md mdp files and a setup script
tests/make_synthetic_system.py   self-consistent offline test system
```

## Data sources

- UniProtKB — CC BY 4.0
- RCSB PDB — 1GYC (Piontek et al., *J Biol Chem* 2002)
- AlphaFold Protein Structure Database — CC BY 4.0

## Author

Zaida Lara Chavero · PhD in Physics · background in Biochemical Engineering and Biotechnology
