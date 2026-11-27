#!/usr/bin/env bash
# Dock the prepared substrates into the T1 site with AutoDock Vina.
# Usage: run_docking.sh <prep_dir> [cpu]
set -euo pipefail
DIR=$1; CPU=${2:-8}
command -v obabel >/dev/null || { echo "obabel not found"; exit 1; }
command -v vina   >/dev/null || { echo "vina not found"; exit 1; }

obabel "$DIR/receptor.pdb" -O "$DIR/receptor.pdbqt" -xr -p 7.4 2>/dev/null
mkdir -p "$DIR/poses" "$DIR/ligands"
obabel "$DIR/substrates.sdf" -O "$DIR/ligands/lig_.pdbqt" -m -p 7.4 2>/dev/null

for lig in "$DIR"/ligands/*.pdbqt; do
    name=$(basename "$lig" .pdbqt)
    vina --receptor "$DIR/receptor.pdbqt" --ligand "$lig" --config "$DIR/box.txt" \
         --cpu "$CPU" --out "$DIR/poses/${name}_out.pdbqt" > "$DIR/poses/${name}.log" 2>&1
    echo "docked $name"
done
