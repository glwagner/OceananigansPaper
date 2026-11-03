# Near-global baroclinic wave benchmark (main.tex L1039: "single H100", no number).
# Default = the paper listing (main.tex list:near-global): ¼° lat-lon grid
# (1440×680×10), WENOVectorInvariant(9) momentum, WENO(7) tracers, TEOS10,
# SplitExplicitFreeSurface(substeps=60), fixed Δt = 2 min.
# BAROCLINIC_CELLS_PER_DEGREE (default 4; 0.5 = the repo listing's 2°, NOT the paper),
# BAROCLINIC_GRID (lat_lon | rotated_lat_lon | tripolar, default lat_lon),
# BAROCLINIC_DT (s, default 120). Tripolar isles follow the paper (tops at z = 0).
# BENCHMARK_WITH_OUTPUT=1 attaches the listing's surface writer (ζ, T, ∇T every 0.5 days).

using Oceananigans
using Oceananigans.OrthogonalSphericalShellGrids: RotatedLatitudeLongitudeGrid
using Oceananigans.Units
using Oceananigans.Operators: ζ₃ᶠᶠᶜ
using Oceananigans.AbstractOperations: KernelFunctionOperation
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using Printf
using CUDA

include(joinpath(@__DIR__, "sypd_harness.jl"))

grid_type = get(ENV, "BAROCLINIC_GRID", "lat_lon")
arch = GPU()
cells_per_degree = parse(Float64, get(ENV, "BAROCLINIC_CELLS_PER_DEGREE", "4"))
Nx = round(Int, 360 * cells_per_degree)
Ny = round(Int, 170 * cells_per_degree)
Nz = 10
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
    wrap(Δλ) = mod(Δλ + 180, 360) - 180  # TripolarGrid longitudes run past 360°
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
free_surface = SplitExplicitFreeSurface(grid, substeps=60)

# Corrected setup (figures/regen/baroclinic_wave_paper.jl): SplitRungeKutta3, T noise 1e-2, no S noise.
# TIMESTEPPER=QuasiAdamsBashforth2 reproduces the old (unstable) listing's cost.
timestepper = Symbol(get(ENV, "TIMESTEPPER", "SplitRungeKutta3"))
model = HydrostaticFreeSurfaceModel(grid; coriolis, free_surface, timestepper,
                                    buoyancy, tracers=(:T, :S),
                                    momentum_advection, tracer_advection)

Tᵢ(λ, φ, z) = 30 * (1 - tanh((abs(φ) - 45) / 8)) / 2 + 1e-2 * rand()
Sᵢ(λ, φ, z) = 28 - 5e-3 * z
set!(model, T=Tᵢ, S=Sᵢ)

const Δt_seconds = parse(Float64, get(ENV, "BAROCLINIC_DT", string(2minutes)))
simulation = Simulation(model, Δt=Δt_seconds)

u, v, w = model.velocities
T = model.tracers.T
ζ = KernelFunctionOperation{Face, Face, Center}(ζ₃ᶠᶠᶜ, grid, u, v)
∇T = sqrt(∂x(T)^2 + ∂y(T)^2)
simulation.output_writers[:surface] = JLD2Writer(model, (; ζ, T, ∇T),
                                                 filename = "baroclinic_wave_benchmark_$grid_type.jld2",
                                                 indices = (:, :, grid.Nz),
                                                 schedule = TimeInterval(0.5days),
                                                 overwrite_files = true)

measure_sypd!(simulation; name="baroclinic_wave_$grid_type",
              extra_config=(; grid_type, cells_per_degree, paper_config = (cells_per_degree == 4 && Δt_seconds == 120), Nx, Ny, Nz, dt_seconds=Δt_seconds,
                            timestepper=string(timestepper), setup="corrected (T noise 1e-2, wrapped isles, ζ₃ᶠᶠᶜ)",
                            momentum_advection="WENOVectorInvariant(9)", tracer_advection="WENO(7)",
                            free_surface="SplitExplicitFreeSurface(substeps=60)"))
