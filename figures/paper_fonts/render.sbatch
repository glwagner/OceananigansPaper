#!/bin/bash
#SBATCH -p gpua100largex4,gpua100,gpuprod
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o /home/greg_aeolus_earth/OceananigansPaper/figures/paper_fonts/logs/%x-%j.out
# CPU-only render (no --gres). usage: PROJECT=<env> sbatch -J <name> render.sbatch <script.jl> [args...]
# Runs in /shared/greg_aeolus_earth/ocepaper-runs/paper_fonts (outputs land there).
set -uo pipefail
export PATH="$HOME/.juliaup/bin:$PATH"
export JULIA_DEPOT_PATH=$HOME/.julia-ocepaper:$HOME/.julia
export JULIA_PKG_PRECOMPILE_AUTO=0
OUT=/shared/greg_aeolus_earth/ocepaper-runs/paper_fonts; mkdir -p $OUT; cd $OUT
P=$HOME/OceananigansPaper/figures/paper_fonts
PROJECT=${PROJECT:-$HOME/ocepaper-v0117}
hostname; date -u; echo "project $PROJECT"; git -C $P rev-parse --short HEAD
t0=$(date +%s)
julia --startup-file=no --project=$PROJECT -t 8 "$P/$1" "${@:2}"
rc=$?
echo "run wall: $(( $(date +%s) - t0 )) s"; echo "=== EXIT $rc ==="; date -u; exit $rc
