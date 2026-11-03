#!/bin/bash
#SBATCH -p gpuprod,gpuprodflex
#SBATCH --gres=gpu:1
#SBATCH -c 8
#SBATCH -o /home/greg_aeolus_earth/OceananigansPaper/figures/regen/logs/%x-%j.out
# usage: [PROJECT=~/ocepaper-wvi] [SMOKE=1] sbatch -J <name> yinyang.sbatch
# Runs regen/baroclinic_wave_yinyang.jl in /shared/greg_aeolus_earth/ocepaper-runs/figures/baroclinic_wave.
# SMOKE=1: CPU at Nφ=32 (the minimum with halo 7 is 26) for 20 steps, then GPU at ¼° for 300 steps, instead of the 60-day run.
set -uo pipefail
export PATH="$HOME/.juliaup/bin:$PATH"
export JULIA_DEPOT_PATH=$HOME/.julia-ocepaper:$HOME/.julia
export JULIA_PKG_PRECOMPILE_AUTO=0
P=$HOME/OceananigansPaper
PROJECT=${PROJECT:-$HOME/ocepaper-wvi}
# SCRIPT=baroclinic_wave_paper.jl runs the other grids (grid type as the sbatch argument)
S=$P/figures/regen/${SCRIPT:-baroclinic_wave_yinyang.jl}
RUNDIR=/shared/greg_aeolus_earth/ocepaper-runs/figures/baroclinic_wave
mkdir -p $RUNDIR; cd $RUNDIR
hostname; date -u; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader; echo "ulimit -v: $(ulimit -v)"
echo "project $PROJECT"; git -C $P rev-parse --short HEAD; git -C $P status --short | head
julia --startup-file=no --project=$PROJECT -e 'using Pkg; Pkg.precompile(); Pkg.status("Oceananigans")'
t0=$(date +%s)
if [ "${SMOKE:-0}" = 1 ]; then
    BAROCLINIC_ARCH=CPU BAROCLINIC_YY_NPHI=32 BAROCLINIC_STOP_ITERATION=20 BAROCLINIC_PROGRESS=10 \
        BAROCLINIC_OUTPUT_DAYS=0.01 BAROCLINIC_FILENAME=smoke_yy_cpu.jld2 julia --startup-file=no --project=$PROJECT $S
    echo "=== CPU EXIT $? ==="
    BAROCLINIC_STOP_ITERATION=300 BAROCLINIC_PROGRESS=50 BAROCLINIC_FILENAME=smoke_yy_gpu.jld2 \
        julia --startup-file=no --project=$PROJECT $S
else
    julia --startup-file=no --project=$PROJECT $S "$@"
fi
rc=$?
echo "run wall: $(( $(date +%s) - t0 )) s"; echo "=== EXIT $rc ==="; date -u; exit $rc
