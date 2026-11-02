#!/bin/bash
#SBATCH -p gpuprod
#SBATCH --gres=gpu:1
#SBATCH -c 8
#SBATCH -o /home/greg_aeolus_earth/OceananigansPaper/figures/regen/logs/%x-%j.out
# usage: sbatch -J <name> regen.sbatch <name> <julia script> [args...]
# Runs in /shared/greg_aeolus_earth/ocepaper-runs/figures/<name>. Env (e.g. OCEANANIGANS_PAPER_REGEN_HOOK) is inherited.
set -uo pipefail
export PATH="$HOME/.juliaup/bin:$PATH"
export JULIA_DEPOT_PATH=$HOME/.julia-ocepaper:$HOME/.julia
export JULIA_PKG_PRECOMPILE_AUTO=0
P=$HOME/OceananigansPaper
NAME=$1; shift
RUNDIR=/shared/greg_aeolus_earth/ocepaper-runs/figures/$NAME
mkdir -p $RUNDIR; cd $RUNDIR
hostname; date -u; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader; echo "ulimit -v: $(ulimit -v)"
git -C $P rev-parse --short HEAD; git -C $P status --short | head
julia --startup-file=no --project=$P -e 'using Pkg; Pkg.precompile()'
t0=$(date +%s)
julia --startup-file=no --project=$P "$@"
rc=$?
echo "run wall: $(( $(date +%s) - t0 )) s"; echo "=== EXIT $rc ==="; date -u; exit $rc
