# Paper configuration of the near-global baroclinic wave (main.tex list:near-global):
# ¼° (1440×680×10), WENOVectorInvariant(9), WENO(7), TEOS10, SplitExplicit(60), Δt = 2 min,
# 180 days, surface ζ, T, ∇T every 0.5 days (361 frames; the figure script shows frame 361).
# Model construction copied from benchmarks/baroclinic_wave_benchmark.jl.
# Usage: julia --project regen/baroclinic_wave_paper.jl lat_lon|tripolar|rotated_lat_lon
using Oceananigans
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
    cylinder(λ, φ) = ((λ - λ₀)^2 / 2dλ^2 + (φ - φ₀)^2 / 2dφ^2) < 1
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
free_surface = SplitExplicitFreeSurface(grid, substeps=60)

model = HydrostaticFreeSurfaceModel(grid; coriolis, free_surface,
                                    buoyancy, tracers=(:T, :S),
                                    momentum_advection, tracer_advection)

Tᵢ(λ, φ, z) = 30 * (1 - tanh((abs(φ) - 45) / 8)) / 2 + rand()
Sᵢ(λ, φ, z) = 28 - 5e-3 * z + rand()
set!(model, T=Tᵢ, S=Sᵢ)

# BAROCLINIC_DT (s): the paper's 2 min blew up on the lat-lon grid at ≈ 92 days (job 7284).
Δt = parse(Float64, get(ENV, "BAROCLINIC_DT", "120"))
# Δt = 1 min only delayed it to ≈ 110 days (job 7303): max|u| grows to ~10 m/s in the ±45° surface jets and T
# overshoots its initial maximum after ≈ 70 days, independent of Δt. BAROCLINIC_STOP_DAYS shortens the run.
stop_time = parse(Float64, get(ENV, "BAROCLINIC_STOP_DAYS", "180")) * days
output_interval = parse(Float64, get(ENV, "BAROCLINIC_OUTPUT_DAYS", "0.5")) * days
simulation = Simulation(model; Δt, stop_time)

wall = Ref(time_ns())
function progress(sim)
    u, v, w = sim.model.velocities
    umax = maximum(abs, u)
    imax = argmax(abs.(Array(interior(u))))
    @info @sprintf("iter %d, t = %s, max|u| = %.3e at %s, max T = %.2f, wall %s", iteration(sim), prettytime(sim),
                   umax, string(Tuple(imax)),maximum(sim.model.tracers.T), prettytime(1e-9 * (time_ns() - wall[])))
    isfinite(umax) || error("non-finite velocity")
    wall[] = time_ns()
end
add_callback!(simulation, progress, IterationInterval(2000))

u, v, w = model.velocities
T = model.tracers.T
ζ = ∂x(v) - ∂y(u)
∇T = sqrt(∂x(T)^2 + ∂y(T)^2)
simulation.output_writers[:surface] = JLD2Writer(model, (; ζ, T, ∇T),
                                                 filename = "baroclinic_wave_$(grid_type)_4.jld2",
                                                 indices = (:, :, grid.Nz),
                                                 schedule = TimeInterval(output_interval),
                                                 overwrite_files = true)
run!(simulation)
