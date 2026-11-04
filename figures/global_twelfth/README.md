# 1/12° global ocean–sea ice run (replaces the 1/6° listing; Greg, 2026-11-04)

The figure run is `twelfth_degree_dt10min` on DeltaAI.
- Driver: `/u/glwagner/GlobalKiloMischief/twelfth_degree.jl` + `setup.jl` at commit 0dce119.
- Job: Slurm 3435721, one continuous job (no restart), days 0–120.
- Launch: `mpiexec -n 4 julia --project twelfth_degree.jl 120 10`, with `NCCLDistributed(GPU(); partition = Partition(1, 4))` on 4 GH200 in one node.

Packages (from the run's Manifest):
- Oceananigans 0.113.6 + PR #6208 (66e3dda).
- NumericalEarth 0.8.2, branch glw/global-kilo-mischief (3a1ee30).
- ClimaSeaIce 0.5.11.
- Julia 1.12.7.

Configuration:
- Grid: TripolarGrid 4320 × 2040 × 100, 80°S to the north poles.
  - Vertical: ExponentialDiscretization(scale 1100), z⋆. Halo (7, 7, 4).
  - Bathymetry: ETOPO2022, minimum depth 10 m, 3 interpolation passes. Gibraltar is opened, dead ends are filled and minor basins are removed.
- Forcing and initial state: ERA5 atmosphere and radiation, JRA55-do runoff. GLORYS12 initial T, S, h and ℵ on 2015-01-01, with the ocean at rest.
- Numerics:
  - Δt: starts at 30 s; TimeStepWizard every 10 iterations, horizontal CFL 0.5, max change 1.05, 10-min cap.
  - Advection: WENOVectorInvariant for momentum. WENO(7) for tracers, with `minimum_buffer_upwind_order=1` and an adaptive vertically implicit discretization.
  - Mixing: CATKE.
  - Sea ice: mEVP with 120 substeps, IncrementalRemapping, ForwardEuler.
- Figure snapshot: 2015-05-01 00:00 UTC (day 120).

Timing (from the Delta session's log of job 3435721):
- 17,888 steps; 12.66 h wall for the whole job.
- 0.68 SYPD excluding startup (includes 6-hourly surface and sea-ice output, daily η, ERA5 reloads and 5-day checkpoints).
- 0.62 SYPD including startup.
- No-output figure: not from this run. It comes from a separate benchmark, job 3392037: median 2.19 s/step at a fixed Δt = 10 min, which gives 0.75 SYPD. Delta first reported 0.79 by mistake. It is not in the manuscript patch.

Files:
- `setup_0dce119_transcribed.jl`: setup.jl transcribed from the Delta tmux pane (no direct ssh because of Duo). The indentation is lost; the content is complete (327 lines).
- `../../listings/global_ocean_sea_ice_twelfth.jl`: condensed paper listing.
- `manuscript-1-12-degree.patch`: proposed changes to `~/Oceananigans-paper-tex` (main.tex + refs.bib) for the coordinator to apply. Not applied here.
