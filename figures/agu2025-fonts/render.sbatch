#!/bin/bash
#SBATCH -p gpua100largex4,gpua100,gpuprod
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 01:00:00
#SBATCH -o /home/greg_aeolus_earth/OceananigansPaper/figures/agu2025-fonts/%x-%j.log
export PATH="$HOME/.juliaup/bin:$PATH"
export JULIA_DEPOT_PATH=$HOME/.julia-ocepaper:$HOME/.julia
export JULIA_PKG_PRECOMPILE_AUTO=0
cd "$HOME/OceananigansPaper/figures/agu2025-fonts"
julia --startup-file=no --project="$HOME/ocepaper-v0117" -t 8 "$1" "${@:2}"
