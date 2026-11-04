# Paper configuration of the near-global baroclinic wave (main.tex list:near-global):
# ¼° (1440×680×10), WENOVectorInvariant(9), WENO(7), TEOS10, SplitExplicit(60), Δt = 2 min,
# 180 days, surface ζ, T, ∇T every 0.5 days (361 frames; the figure script shows frame 361).
# Model construction copied from benchmarks/baroclinic_wave_benchmark.jl.
# Usage: julia --project regen/baroclinic_wave_paper.jl lat_lon|tripolar|rotated_lat_lon
# Corrected setup (2026-11-03, from regen/baroclinic_wave_diagnose.jl; run in ~/ocepaper-wvi = Oceananigans PR #6402):
#  - timestepper = :SplitRungeKutta3 (QAB2 is unstable in the rows next to the ±85° walls, |w| → 2.4 m/s);
#  - T noise 1e-2, no S noise (NOISE_T / NOISE_S; the listing's rand() drives grid-scale pressure gradients);
#  - tripolar islands use wrapped longitude (otherwise the pole at λ = 430° stays wet and step 1 blows up);
#  - ζ = ζ₃ᶠᶠᶜ (circulation / area) instead of ∂x(v) - ∂y(u), which drops the spherical metric terms.
# BAROCLINIC_FILENAME overrides the output file; BAROCLINIC_PROGRESS the iterations between progress lines.
using Oceananigans
using Oceananigans.Operators: ζ₃ᶠᶠᶜ
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.OrthogonalSphericalShellGrids: RotatedLatitudeLongitudeGrid
using Oceananigans.Units
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using Printf
using CUDA

grid_type = ARGS[1]
arch = GPU()
Nx, Ny, Nz = 1440, 680, 10
H = 3000
halo = (7, 7, 7)
latitude = (-85, 85)
longitude = (0, 360)
z = (-H, 0)
size = (Nx, Ny, Nz)

grid = if grid_type == "lat_lon"
    LatitudeLongitudeGrid(arch; size, halo, latitude, longitude, z)
elseif grid_type == "rotated_lat_lon"
    RotatedLatitudeLongitudeGrid(arch; size, halo, latitude, longitude, z, north_pole=(70, 55))
elseif grid_type == "tripolar"
    dφ, dλ = 4, 8
    λ₀, φ₀ = 70, 55
    wrap(Δλ) = mod(Δλ + 180, 360) - 180
    cylinder(λ, φ) = (wrap(λ - λ₀)^2 / 2dλ^2 + (φ - φ₀)^2 / 2dφ^2) < 1
    cylindrical_isles(λ, φ) = H * (cylinder(λ, φ) + cylinder(λ - 180, φ) - 1)
    underlying_grid = TripolarGrid(arch; size, halo, z)
    ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(cylindrical_isles))
else
    error("Unsupported grid_type $grid_type")
end

momentum_advection = WENOVectorInvariant(order=9)
tracer_advection = WENO(order=7)
coriolis = HydrostaticSphericalCoriolis()
buoyancy = SeawaterBuoyancy(equation_of_state=TEOS10EquationOfState())
# Adaptive Δt at advective CFL 0.7–1 (Greg's standing rule, 2026-11-04). BAROCLINIC_CFL (default 0.8),
# BAROCLINIC_MAX_DT_MINUTES (default 60, meant not to bind). The barotropic substeps are sized for max_Δt.
# BAROCLINIC_CFL=fixed restores the old fixed Δt = BAROCLINIC_DT with 60 substeps.
cfl_env = get(ENV, "BAROCLINIC_CFL", "0.8")
adaptive = cfl_env != "fixed"
max_Δt = parse(Float64, get(ENV, "BAROCLINIC_MAX_DT_MINUTES", "60")) * minutes
free_surface = adaptive ? SplitExplicitFreeSurface(grid; cfl=0.7, fixed_Δt=max_Δt) :
                          SplitExplicitFreeSurface(grid, substeps=60)

timestepper = Symbol(get(ENV, "TIMESTEPPER", "SplitRungeKutta3"))
model = HydrostaticFreeSurfaceModel(grid; coriolis, free_surface, timestepper,
                                    buoyancy, tracers=(:T, :S),
                                    momentum_advection, tracer_advection)

noise_T = parse(Float64, get(ENV, "NOISE_T", "1e-2"))
noise_S = parse(Float64, get(ENV, "NOISE_S", "0"))
Tᵢ(λ, φ, z) = 30 * (1 - tanh((abs(φ) - 45) / 8)) / 2 + noise_T * rand()
Sᵢ(λ, φ, z) = 28 - 5e-3 * z + noise_S * rand()
set!(model, T=Tᵢ, S=Sᵢ)

# BAROCLINIC_DT (s): the paper's 2 min blew up on the lat-lon grid at ≈ 92 days (job 7284).
Δt = parse(Float64, get(ENV, "BAROCLINIC_DT", "120"))
# Δt = 1 min only delayed it to ≈ 110 days (job 7303): max|u| grows to ~10 m/s in the ±45° surface jets and T
# overshoots its initial maximum after ≈ 70 days, independent of Δt. BAROCLINIC_STOP_DAYS shortens the run.
stop_time = parse(Float64, get(ENV, "BAROCLINIC_STOP_DAYS", "180")) * days
output_interval = parse(Float64, get(ENV, "BAROCLINIC_OUTPUT_DAYS", "0.5")) * days
simulation = Simulation(model; Δt, stop_time)
if adaptive
    conjure_time_step_wizard!(simulation; cfl=parse(Float64, cfl_env), max_Δt, max_change=1.1)
    @info "Adaptive Δt: advective CFL $cfl_env, max_Δt $(prettytime(max_Δt)), initial Δt $(prettytime(Δt))" free_surface
end

wall = Ref(time_ns())
function progress(sim)
    u, v, w = sim.model.velocities
    T, S = sim.model.tracers
    umax = maximum(abs, u)
    @info @sprintf("iter %d, t = %s, Δt = %s, max|u| = %.3e, max|v| = %.3e, max|w| = %.3e, T ∈ [%.3f, %.3f], S ∈ [%.3f, %.3f], max|η| = %.3f, wall %s",
                   iteration(sim), prettytime(sim), prettytime(sim.Δt), umax, maximum(abs, v), maximum(abs, w), minimum(T), maximum(T),
                   minimum(S), maximum(S), maximum(abs, sim.model.free_surface.displacement),
                   prettytime(1e-9 * (time_ns() - wall[])))
    isfinite(umax) || error("non-finite velocity")
    wall[] = time_ns()
end
add_callback!(simulation, progress, IterationInterval(parse(Int, get(ENV, "BAROCLINIC_PROGRESS", "2000"))))

u, v, w = model.velocities
T = model.tracers.T
ζ = KernelFunctionOperation{Face, Face, Center}(ζ₃ᶠᶠᶜ, grid, u, v)
∇T = sqrt(∂x(T)^2 + ∂y(T)^2)
simulation.output_writers[:surface] = JLD2Writer(model, (; ζ, T, ∇T),
                                                 filename = get(ENV, "BAROCLINIC_FILENAME", "baroclinic_wave_$(grid_type)_4.jld2"),
                                                 indices = (:, :, grid.Nz),
                                                 schedule = TimeInterval(output_interval),
                                                 overwrite_files = true)
run!(simulation)
