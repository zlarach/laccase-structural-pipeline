#!/usr/bin/env bash
# Build a solvated, neutralised MD system from a prepared receptor.
#
# IMPORTANT: standard biomolecular force fields have no parameters for the
# type-1/type-2/type-3 copper sites. Read the "Molecular dynamics" section of
# the README before using this for anything but the apo protein.
#
# Usage: setup.sh <receptor.pdb> <workdir> [forcefield] [water]
set -euo pipefail
PDB=$1; WORK=$2; FF=${3:-amber99sb-ildn}; WATER=${4:-tip3p}
MDP=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"; cd "$WORK"

grep -v "^HETATM" "$PDB" > protein_only.pdb    # coppers removed, see README

gmx pdb2gmx -f protein_only.pdb -o processed.gro -p topol.top -ff "$FF" -water "$WATER" -ignh
gmx editconf -f processed.gro -o boxed.gro -c -d 1.2 -bt dodecahedron
gmx solvate -cp boxed.gro -cs spc216.gro -o solvated.gro -p topol.top

gmx grompp -f "$MDP/em.mdp" -c solvated.gro -p topol.top -o ions.tpr -maxwarn 1
echo SOL | gmx genion -s ions.tpr -o ionised.gro -p topol.top \
    -pname NA -nname CL -neutral -conc 0.15

gmx grompp -f "$MDP/em.mdp"  -c ionised.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em

gmx grompp -f "$MDP/nvt.mdp" -c em.gro  -r em.gro  -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt

gmx grompp -f "$MDP/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -deffnm npt

gmx grompp -f "$MDP/md.mdp"  -c npt.gro -t npt.cpt -p topol.top -o md.tpr
echo "System ready: run 'gmx mdrun -deffnm md' (ideally on a cluster)."
