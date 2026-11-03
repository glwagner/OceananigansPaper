# Timing re-measurement, November 2026

Measured 2026-11-01 on branch `glw/update-packages-2026-11` with the updated
environment. The manuscript (`~/Oceananigans-paper-tex/main.tex`) was not edited.

## Environment

| Item | Value |
|---|---|
| Julia | 1.12.6 |
| Oceananigans | v0.116.1, tag commit `bdfcbfe30f718113a9be4e37265c5f83953504a2`, tree `39191502f01f3fc58abd09e7f1f97315a3be740e` |
| NumericalEarth | v0.9.0, tag commit `30b5902c0a358a6777ca06f7cf477e52fd1521f9`, tree `0710c61129064f79b4d7befb8682e8c2aa0e5b2d` |
| ClimaSeaIce | v0.7.1, tag commit `90303370d9c72667a83726fee0367a6932349836`, tree `30ad77c57c75383d51a8a3184420ac7444e52bae` |
| CUDA.jl | v6.4.2 |
| Manifest.toml sha256 | `27891ad57c62319a9b6c457a40011fa01810dfb0a09490a624777795365c2e4b` |
| GPU | 1 × NVIDIA H100 80GB HBM3 (`nvidia-smi` and `CUDA.name`, recorded per run) |
| Nodes | GCP Slurm partition `gpuprodflex` (`agcpv2dev-a3hflex-[0-3]`, one H100 per node, no other job on the node; `squeue -w` checked at job start). The `gpuprod` H100 nodes were occupied by other jobs. |

## Method

`benchmarks/sypd_harness.jl`: build the model, run `warmup` iterations
(this covers JIT compilation and lets the adaptive Δt settle), call
`CUDA.synchronize()`, time `timed` iterations, and synchronize again.
Every case has two variants:

* **hot path**: output writers and diagnostics are removed. Callbacks
  (TimeStepWizard, the progress log, NaNChecker) stay.
* **with output**: the paper listing's output writers stay attached
  during warmup and timing.

Neither variant includes startup or compilation time. The JSON records the
total job wall time, including startup and compilation, separately.
The JSON also records `state_finite`. Every timing below is on a finite state.

SDPD = simulated days per wall-clock day = mean Δt / (s per step).
"Measured" means the window was timed at the Δt shown.
"Extrapolated" means s/step was measured at one Δt and divided into a
different Δt. The s/step of these models does not depend on Δt, but the
extrapolated Δt was **not** run.

## Results

| Claim | Variant | Job | Grid / physics | Δt policy | Warmup / timed iters | Simulated in timed window | s / step | SDPD measured (at Δt) | Extrapolated to paper Δt | Paper |
|---|---|---|---|---|---|---|---|---|---|---|
| (a) Eady LES, L677–678 — **N² = 1e-6, superseded (paper: 1e-7)** | hot path | 7171 | 1024×1024×64, 4096 m × 4096 m × 128 m (Δx = 4 m, Δz = 2 m), WENO(9), Nonhydrostatic, f-plane, background shear Ri = 1 | wizard CFL 0.7, max Δt = 21.87 s (see note a) | 20000 / 1000 | 0.242 d (t ≈ 5.0 → 5.2 d) | **0.178** | **117** (mean Δt 20.89 s) | 91 SDPD at 16.2 s | 0.84 s/step, 19.2 SDPD, Δt 16.2 s |
| (a) Eady LES — **N² = 1e-6, superseded** | with output | 7172 | same | same | 20000 / 1000 | 0.239 d | **0.228** | **91** (mean Δt 20.68 s) | 71 SDPD at 16.2 s | — |
| (b) Headland, L753/754 (commented) | hot path | 7179 | 384×128×64 IBG wedge, WENO(9), TEOS10, NormalFlow open BCs + PerturbationAdvection | fixed Δt = 1 s (see note b) | 50 / 1440 | 24 min | **0.0688** | **14.5** (0.61 sim d / h) | 72.7 SDPD = 3.0 sim d/h at 5 s | ~5.7 sim d/h at Δt = 5 s |
| (b) Headland | with output | 7178 | same, plus xy/xz (10 min) and xyz (20 min) JLD2 writers | same | 50 / 1440 | 24 min | **0.0696** | **14.4** | 71.9 SDPD = 3.0 sim d/h at 5 s | — |
| (c) Baroclinic wave, L1039 — **NON-PAPER config (2°, tripolar); paper is ¼° lat-lon, Δt = 2 min** | hot path | 7175 | Tripolar 180×85×10 (2°) IBG with two cylindrical isles, WENOVectorInvariant(9), WENO(7), TEOS10, SplitExplicit 60 substeps | fixed Δt = 300 s (see note c) | 100 / 2880 | 10 d | **0.00118** | **254 000** (697 SYPD) | 1394 SYPD at 600 s | "single H100" (no number) |
| (c) Baroclinic wave — **NON-PAPER (2°)** | with output | 7176 | same, plus surface ζ, T, ∇T writer every 0.5 d (20 writes) | same | 100 / 2880 | 10 d | **0.00138** | **217 000** (593 SYPD) | 1186 SYPD at 600 s | — |
| (d) Global 1/6°, L1101/1153 | both | — | 2160×1080×60 tripolar ocean + sea ice, JRA55 | Δt 15 min | — | — | **not measured** | — | — | 1.9 SYPD |

## Notes

**(a) Eady.** No post-transition checkpoint exists. The run was spun up from
the initial condition for 20000 steps (about 4.9 simulated days) before
timing. The listing's adaptive Δt policy (wizard CFL 0.7, uncapped) goes NaN by
iteration 100 in both the new environment and the previous one (Oceananigans
0.107.4): the wizard ignores the background shear flow U = Λz. The benchmark
therefore caps Δt at the CFL limit of the background flow,
0.7 Δx / (Λ L_z) = 21.87 s, which is above the paper's 16.2 s. In the timed
window the wizard had dropped Δt slightly below that cap (20.7–20.9 s)
because max|w| was growing. The flow is transitioning, **not post-transition**:
Δt has not reached the paper's 16.2 s. s/step should not depend on the flow
state. Previous runs 7137/7138 used the uncapped wizard, went NaN, and are
invalid.

**(b) Headland.** With the new environment, fixed Δt = 5 s (the paper's value)
and 2 s both stop with a `DomainError` in a GPU kernel within 100 steps (jobs
7139/7140 at 5 s, probe 7170 at 2 s). Δt = 1 s survives at least 1490 steps
(jobs 7169, 7178, 7179) but fails between 1490 and 7300 steps (jobs 7173/7174).
The stack trace points at `open_boundary_transport` /
`enforce_net_zero_transport!`. The listing itself (wizard, initial Δt 5 s) went
NaN by step 200 in the previous environment as well (job 7158), so this
instability predates the update. **The paper's 5 s timing is extrapolated, not
measured.** Measured s/step is about 1.9× slower than the commented paper
number implies (0.0365 s/step at 5 s from 5.7 sim d/h).

**(c) Baroclinic wave.** Fixed Δt = 10 min (the listing's value) stops with a
`DomainError` before step 100 in the new environment (jobs 7141/7142, 7155). In
the previous environment it went NaN by step 300 (job 7158). Δt = 300 s and
120 s are stable over 2880 and 720 steps (jobs 7175/7176, probes 7167/7168).
This grid is small, so the time per step is probably dominated by kernel-launch
overhead. One grid (tripolar) was timed.

**(d) Global 1/6°.** Not measured. The ECCO drive
(`ecco.jpl.nasa.gov/drive`) returned HTTP 503 on every attempt between about
18:40 and 21:30 UTC on 2026-11-01, so the ECCO 1993-01 initial T/S could not be
downloaded. No ECCO 1993 or JRA55 files exist in the shared NumericalEarth data
directory on the cluster, and no spun-up 1/6° state exists.
`benchmarks/global_simulation_16th_benchmark.jl` is updated to Δt = 15 min and
the listing's surface writer and checkpointer, but it has not been run with
the new packages.

## Outputs

* JSON: `benchmarks/runs/*_<variant>_<jobid>.json` (gitignored; kept on disk).
* Logs: `benchmarks/runs/logs/` (copies) and `~/ocepaper-smoke-runs/logs/`.
* Run directories, including written JLD2 output: `~/ocepaper-smoke-runs/benchdirs/<jobid>/`.
* Batch script used: `benchmarks/runs/logs/bench.batch.used`.

## Eady LES at N² = 1e-6, restarted from the figure run (2026-11-03)

Restarted from checkpoints of the N² = 1e-6 figure run (job 7379) with `EADY_CHECKPOINT`. Hot path, warmup 500 steps, 2000 timed steps, H100.
Note: the restore resets Δt to the initial 21.87 s, and the wizard brings it back down during warmup.

| Restart | Job | s/step (measured) | mean Δt (measured) | SDPD (measured) | SDPD at paper Δt 16.2 s (extrapolated) | Paper |
|---|---|---|---|---|---|---|
| t = 6 d (iter 24121) | 7418 | 0.1771 | 19.84 s | 112 | 91 | 0.84 s/step, Δt 16.2 s, 19.2 SDPD |
| t = 20 d (iter 102606) | 7453 | 0.1778 | 12.99 s | 73 | 91 | same |

s/step is 4.7x faster than the paper's 0.84. The paper's own numbers agree with each other (16.2 s / 0.84 s = 19.3 SDPD), but its s/step is not reproduced on Oceananigans 0.116.1.
The production run's own average was 20 d / 19774 s wall = 87 SDPD, including hourly output.
At 20 d the flow is the most developed it gets in this run, and Δt (13 s) is below the paper's 16.2 s.
