# The near-global baroclinic wave of regen/baroclinic_wave_paper.jl on a Yin-Yang grid (Oceananigans ≥ 0.116,
# PR #6271). Same physics, initial condition, output and env knobs; the differences, all forced by the Yin-Yang API
# or by its geometry, are:
#
#  1. Grid: YinYangGrid at ¼°: two RotatedLatitudeLongitudeGrid panels, each with a 270° × 90° core of
#     1080 × 360 cells (Δλ′ = Δφ′ = 0.25°), plus `overlap` cells on every side (5 with halo 7; 1090 × 370 per panel
#     including overlap). 2 × 1080 × 360 = 777,600 core cells vs 979,200 on the 1440 × 680 lat-lon grid.
#  2. Domain: Yin-Yang covers the whole sphere, so there are no walls at ±85° and no islands over the poles. The
#     initial T and S are the same functions of geographic (λ, φ, z); Tᵢ depends on |φ| only and is smooth through
#     the poles (Tᵢ → 30(1 - tanh(45/8))/2 ≈ 4e-4 °C plus the random perturbation), so it is applied unchanged up to
#     φ = ±90°.
#  3. Free surface: SplitExplicitFreeSurface(substeps=60, extend_halos=false). Yin-Yang halos are filled by
#     interpolation from the other panel, and the grid rejects the default extend_halos=true.
#  4. Conservation fixer: add_conservation_fixer!(simulation) adds the YinYangConservationFixer that removes the
#     volume that the two panels' mismatched seam fluxes create. With this static z coordinate it conserves volume
#     only (the tracers then change as on a single grid). BAROCLINIC_YY_FIXER=0 disables it.
#  5. Vorticity: velocities are stored in each panel's basis. The vertical vorticity is invariant under a rotation
#     of the horizontal basis, so a curl computed within each panel in its own basis is the geographic ζ. We use
#     the metric-correct ζ₃ᶠᶠᶜ (circulation / area, Oceananigans.Operators) rather than ∂x(v) - ∂y(u), which drops
#     the cos φ′ metric terms of the panel's spherical coordinates (the lat-lon drivers use ∂x(v) - ∂y(u)). Check
#     with solid-body rotation u = 10 cos φ (Nφ = 32): ζ₃ᶠᶠᶜ matches 2U sin φ / R to 2e-4 (relative to max|ζ|) on both
#     panels; ∂x(v) - ∂y(u) is off by up to 32% (Yin) and 19% (Yang). |∇T| = sqrt(∂x(T)² + ∂y(T)²) is basis invariant.
#  6. Output: JLD2Writer saves each panel (core + overlap); the figure script masks each panel to the cells it
#     owns. Diagnostics use the grid's owned-point reductions (each point of the sphere counted once).
#
# Usage: julia --project regen/baroclinic_wave_yinyang.jl
# Env: BAROCLINIC_DT, BAROCLINIC_STOP_DAYS (default 60), BAROCLINIC_OUTPUT_DAYS (default 0.25) as in the paper driver;
#      BAROCLINIC_YY_NPHI (default 360: ¼°), BAROCLINIC_ARCH (GPU|CPU), BAROCLINIC_STOP_ITERATION, BAROCLINIC_PROGRESS
#      (iterations between progress lines, default 2000), BAROCLINIC_YY_FIXER (1|0).
using Oceananigans
using Oceananigans.Units
using Oceananigans.Operators: ζ₃ᶠᶠᶜ
using Oceananigans.AbstractOperations: KernelFunctionOperation
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using Printf
using CUDA

arch = get(ENV, "BAROCLINIC_ARCH", "GPU") == "GPU" ? GPU() : CPU()
Nφ = parse(Int, get(ENV, "BAROCLINIC_YY_NPHI", "360"))
Nz = 10
H = 3000
halo = (7, 7, 7)
z = (-H, 0)

grid = YinYangGrid(arch; size=(3Nφ, Nφ, Nz), halo, z)
@info "grid" grid

momentum_advection = WENOVectorInvariant(order=9)
tracer_advection = WENO(order=7)
coriolis = HydrostaticSphericalCoriolis()
buoyancy = SeawaterBuoyancy(equation_of_state=TEOS10EquationOfState())
# Adaptive Δt as in baroclinic_wave_paper.jl: wizard at advective CFL BAROCLINIC_CFL (default 0.8) with
# max_Δt = BAROCLINIC_MAX_DT_MINUTES, set just below the explicit internal-gravity-wave limit (c₁ ≈ 5.8 m/s), which
# binds before the advective CFL. BAROCLINIC_CFL=fixed restores the fixed Δt with 60 substeps.
cfl_env = get(ENV, "BAROCLINIC_CFL", "0.8")
adaptive = cfl_env != "fixed"
max_Δt = parse(Float64, get(ENV, "BAROCLINIC_MAX_DT_MINUTES", "45")) * minutes
free_surface = adaptive ? SplitExplicitFreeSurface(grid; cfl=0.7, fixed_Δt=max_Δt, extend_halos=false) :
                          SplitExplicitFreeSurface(grid, substeps=60, extend_halos=false)

# SplitRungeKutta3, as in the corrected paper driver (TIMESTEPPER overrides; the earlier Yin-Yang runs used QAB2)
timestepper = Symbol(get(ENV, "TIMESTEPPER", "SplitRungeKutta3"))
model = HydrostaticFreeSurfaceModel(grid; coriolis, free_surface, timestepper,
                                    buoyancy, tracers=(:T, :S),
                                    momentum_advection, tracer_advection)

# Geographic (λ, φ): set! evaluates these at each panel's cell centres in geographic coordinates
# NOISE_T / NOISE_S (as in baroclinic_wave_diagnose.jl): the paper listing's `+ rand()` (1, 1) drives grid-scale
# pressure gradients ∝ 1/Δx; the default is the coordinator's fixed IC, 1e-2 °C on T and none on S.
noise_T = parse(Float64, get(ENV, "NOISE_T", "1e-2"))
noise_S = parse(Float64, get(ENV, "NOISE_S", "0"))
@info "initial noise" noise_T noise_S
Tᵢ(λ, φ, z) = 30 * (1 - tanh((abs(φ) - 45) / 8)) / 2 + noise_T * rand()
Sᵢ(λ, φ, z) = 28 - 5e-3 * z + noise_S * rand()
set!(model, T=Tᵢ, S=Sᵢ)

Δt = parse(Float64, get(ENV, "BAROCLINIC_DT", "120"))
stop_time = parse(Float64, get(ENV, "BAROCLINIC_STOP_DAYS", "60")) * days
stop_iteration = parse(Float64, get(ENV, "BAROCLINIC_STOP_ITERATION", "Inf"))
output_interval = parse(Float64, get(ENV, "BAROCLINIC_OUTPUT_DAYS", "0.25")) * days
simulation = Simulation(model; Δt, stop_time, stop_iteration)
if adaptive
    conjure_time_step_wizard!(simulation; cfl=parse(Float64, cfl_env), max_Δt, max_change=1.1)
    @info "Adaptive Δt: advective CFL $cfl_env, max_Δt $(prettytime(max_Δt)), initial Δt $(prettytime(Δt))" free_surface
end
get(ENV, "BAROCLINIC_YY_FIXER", "1") == "1" && add_conservation_fixer!(simulation)

wall = Ref(time_ns())
wall0 = time_ns()
last_iter = Ref(0)
function progress(sim)
    u, v, w = sim.model.velocities
    T, S = sim.model.tracers
    umax, vmax = maximum(abs, u), maximum(abs, v)
    n = iteration(sim) - last_iter[]
    sps = n > 0 ? 1e-9 * (time_ns() - wall[]) / n : NaN
    @info @sprintf("iter %d, t = %s, Δt = %s, max|u| = %.3e, max|v| = %.3e, max|w| = %.3e, T ∈ [%.3f, %.3f], S ∈ [%.3f, %.3f], max|η| = %.3f, %.4f s/step, wall %s",
                   iteration(sim), prettytime(sim), prettytime(sim.Δt), umax, vmax, maximum(abs, w), minimum(T), maximum(T), minimum(S), maximum(S),
                   maximum(abs, sim.model.free_surface.displacement), sps, prettytime(1e-9 * (time_ns() - wall0)))
    isfinite(umax) && isfinite(vmax) || error("non-finite velocity")
    wall[] = time_ns()
    last_iter[] = iteration(sim)
end
add_callback!(simulation, progress, IterationInterval(parse(Int, get(ENV, "BAROCLINIC_PROGRESS", "2000"))))

# Record the Oceananigans version and commit (repo-rev of the active Manifest, if any) in the log and the output
manifest = joinpath(dirname(Base.active_project()), "Manifest.toml")
oceananigans_rev = let m = isfile(manifest) ? read(manifest, String) : "",
                       s = match(r"\[\[deps\.Oceananigans\]\]\n(.*?)(\n\n|$)"s, m),
                       r = s === nothing ? nothing : match(r"repo-rev = \"(\w+)\"", s.captures[1])
    r === nothing ? "registered" : r.captures[1]
end
oceananigans_version = string(pkgversion(Oceananigans), " (", oceananigans_rev, ")")
@info "Oceananigans" oceananigans_version
record_version(file, model) = (file["oceananigans_version"] = oceananigans_version)

u, v, w = model.velocities
T = model.tracers.T
ζ = KernelFunctionOperation{Face, Face, Center}(ζ₃ᶠᶠᶜ, grid, u, v)
∇T = sqrt(∂x(T)^2 + ∂y(T)^2)
simulation.output_writers[:surface] = JLD2Writer(model, (; ζ, T, ∇T),
                                                 filename = get(ENV, "BAROCLINIC_FILENAME", "baroclinic_wave_yin_yang_4.jld2"),
                                                 indices = (:, :, grid.Nz),
                                                 schedule = TimeInterval(output_interval),
                                                 init = record_version,
                                                 overwrite_files = true)
run!(simulation)
@info "done" iteration(simulation) prettytime(simulation) prettytime(1e-9 * (time_ns() - wall0))
