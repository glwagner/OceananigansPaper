# Listing stability investigation, November 2026 (PARTIAL; destined for ~/OceananigansPaper/benchmarks/)

Status 2026-11-02: incomplete. /home (shared NFS, 2.5 TB) reached 100 % / 0 bytes free during
probes 7195–7200, which killed the Eady spin-up, the -g2 probes, and truncated the headland
probe log. No fix is applied yet; no re-timing done. Probe scripts:
`~/ocepaper-smoke-runs/probes/`, logs `~/ocepaper-smoke-runs/logs/pr-*-<job>.log`.

## Eady LES
* **N² decision (Greg, 2026-11-03): N² = 1e-6** in listings/eady_les.jl and the benchmark (EADY_N2 default),
  Λ = 1e-3, max U = 0.128 m/s, Δt₀ = 21.9 s (commit 55edfbe). Re-run 7379 (20 d, 5.6 H100-h): 1e-6 does
  **not** reproduce the caption's timing either. At 4.6 d and 6 d the surface shows only sub-100 m secondary
  instability streaks, at 7.7 d zonal filaments, and km-scale eddies with fronts appear only by 20 d.
  See figures/REGEN-2026-11.md.
* Measured (job 7195): at t = 0 `cell_advection_timescale(model)` = 31.50 s, equal to
  Δx / (Λ (Lz − Δz/2)). In Oceananigans 0.116.1 the wizard **does** include the background flow
  (`total_velocities` = model + background velocities, `nonhydrostatic_model.jl:378`).
  "The wizard ignores the background shear" is wrong.
* Cause (strongly supported, run not completed): the listing's Δt₀ = 10 min is advective CFL 19.05
  against the background flow. The wizard runs only every 10 iterations and at most halves Δt per call
  (`min_change = 0.5`), so tens of steps run at CFL ≫ 1.
* Proposed minimal fix: Δt₀ = 0.7 · Δx / max|U| ≈ 22 s, wizard uncapped (the `max_Δt` cap becomes
  unnecessary). Spin-up 7196 started at Δt = 22.05 s, CFL 0.70, then died on ENOSPC (not numerically).

## Headland
* Probe 7199 (Δt = 5 s, truncated by ENOSPC after step 4): max|u| grows by a factor of 2–7 per step
  (1.9e-6, 1.3e-5, 3.8e-5, 8.0e-5 m/s) while the imposed boundary velocity is still ~1e-4 m/s. The
  maximum stays at index (194, 33, 63): x ≈ +8 m, y ≈ −504 m, top cell. That is the wedge tip, where
  the bathymetry pierces the surface (y + |x| = −δ).
* Advective CFL ~1e-5 at that point, so this is not a time-step limit. Suspect the approximate FFT
  pressure solver on the immersed boundary grid at the surface-piercing tip. Unconfirmed.
* The DomainError is most likely TEOS10 `s(Sᴬ) = √((Sᴬ + 32)/Sₐᵤ)` (SeawaterPolynomials
  density_computation.jl:74) after a blow-up. `open_boundary_transport` is only the first host
  synchronisation. The -g2 confirmation (7200) died on ENOSPC.

## Baroclinic wave
* No result: 7197 failed on a probe-script bug (`on_architecture` not imported). 7198 died on ENOSPC.

## Listing vs paper mismatch (main.tex, read-only)
| Case | Paper (main.tex) | Repo listing / benchmark |
|---|---|---|
| Eady | 1024²×64, z = (0, 128), WENO(9), **N² = 1e-7** (Λ = 3.16e-4, max U ≈ 0.040 m/s) | listing: 512²×64, z = (−256, 0), WENO(5), N² = 1e-6; benchmark: 1024²×64, 128 m, WENO(9), **N² = 1e-6** (Λ = 1e-3, max U = 0.128 m/s, 3.2× stronger), so its Δt is not comparable with the paper's 16.2 s |
| Eady text | "Ri = N²/∂zU = N²/Λ" | should be N²/Λ² (text typo) |
| Headland | text: H = 128 m, U₂ = 0.15 m/s; paper listing: H = 256 m, U₂ = 0.1 | H = 256 m, U₂ = 0.1 (matches the paper listing; the paper text disagrees with its own listing) |
| Headland | `OpenBoundaryCondition`, `u` not set | `NormalFlowBoundaryCondition` (API rename), `u` = U(0) = 0 (equivalent) |
| Baroclinic wave | **1440×680×10 (¼°), Δt = 2 min**, lat-lon grid shown, isles top at z = 0 | **180×85×10 (2°), Δt = 10 min**, tripolar, isles top at +100 m |

The baroclinic-wave timing in RESULTS-2026-11.md (2°, 300 s) does not represent the paper's ¼° configuration.

## Update 2026-11-02 (after /home space freed)
* Eady: listings/eady_les.jl now matches the paper (1024²×64, z = (0, 128), WENO(9), halo 5, N² = 1e-7,
  Δt₀ = 0.7 Δx/(Λ Lz) ≈ 69.7 s, wizard uncapped, 30 days). The old listing is kept as eady_les_512_weno5.jl
  (unchanged apart from its output filename; it keeps the old 10-minute Δt₀).
  The benchmark uses N² = 1e-7 (EADY_N2), z = (0, Lz), and the same Δt₀ with no cap.
  **The production run's N² is unverified** (paper text says 1e-7; the earlier benchmark used 1e-6).
  Job 7211 (H100, pre-transition, 200 warmup + 1000 timed): stable, Δt 69.7 s, **0.180 s/step**
  (paper: 0.84 s/step). At the paper's post-transition 16.2 s that is ≈ 90 SDPD. Timing is still pre-transition;
  no spin-up was run (≈ 6 H100-h estimated to reach transition at N² = 1e-7).
* Baroclinic wave: the benchmark now defaults to the paper config (¼° lat-lon 1440×680×10, Δt = 2 min; paper isles
  for tripolar). Job 7212 (50 + 500 steps): stable, **0.0153 s/step, 21.5 SYPD**. 10-day runs (hot path 7219, with output 7220)
  were submitted. The 2° numbers in RESULTS-2026-11.md are labelled non-paper. The 2° tripolar probe at 600 s (7213) survived 150 steps,
  with |u| up to 2.8 m/s at the fold point (180, 84).
* Headland: handed to the coordinator. Probe 7209 (5 s, 120 steps) did not blow up; |u| at the wedge tip grows roughly
  linearly to ~5× the imposed U(t). The earlier benchmark failures happened after step 100.
