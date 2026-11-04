using Oceananigans
using Oceananigans.Units
using SeawaterPolynomials: TEOS10EquationOfState
using CUDA

H, L = 256meters, 1024meters
δ = L / 2
x, y, z = (-3L, 3L), (-L, L), (-H, 0)
Nz = 64

# Oceananigans ≥ 0.117: open boundary conditions go on `Open` sides (the tidal inflow/outflow in x)
grid_kwargs = (; size=(6Nz, 2Nz, Nz), halo=(6, 6, 6), x, y, z, topology=(Open, Bounded, Bounded))
underlying_grid = RectilinearGrid(GPU(); grid_kwargs...)

wedge(x, y) = -H *(1 + (y + abs(x)) / δ)
grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(wedge))

# The default FFT pressure solver ignores the immersed headland, which reaches the
# surface; with it this setup blows up within ~150 steps. A conjugate-gradient solver
# preconditioned by a single-precision FFT solver enforces no flow through the headland.
using Oceananigans.Models.NonhydrostaticModels: ConjugateGradientPoissonSolver
using Oceananigans.Solvers: FFTBasedPoissonSolver
preconditioner = FFTBasedPoissonSolver(RectilinearGrid(GPU(), Float32; grid_kwargs...))
pressure_solver = ConjugateGradientPoissonSolver(grid; maxiter=10, reltol=1e-7, abstol=1e-7, preconditioner)

# Reduce WENO to first-order upwind (not Centered(2)) next to the open boundaries;
# otherwise PerturbationAdvection outflow develops spurious exit velocities (Oceananigans#5232).
advection = WENO(order=9, minimum_buffer_upwind_order=1)

T₂ = 12.421hours
U₂ = 0.1 # m/s

@inline U(x, y, z, t, p) = p.U₂ * sin(2π * t / p.T₂)
@inline U(y, z, t, p) = U(zero(y), y, z, t, p)

open_bc = NormalFlowBoundaryCondition(U; parameters=(; U₂, T₂),
                                   scheme = PerturbationAdvection(inflow_timescale = 2minutes, outflow_timescale = 2minutes))

u_bcs = FieldBoundaryConditions(east = open_bc, west = open_bc)

@inline ambient_temperature(x, z, t, H) = 12 + 4z/H
@inline ambient_temperature(x, y, z, t, H) = ambient_temperature(x, z, t, H)
ambient_temperature_bc = ValueBoundaryCondition(ambient_temperature; parameters = H)
T_bcs = FieldBoundaryConditions(east = ambient_temperature_bc, west = ambient_temperature_bc)

ambient_salinity_bc = ValueBoundaryCondition(32)
S_bcs = FieldBoundaryConditions(east = ambient_salinity_bc, west = ambient_salinity_bc)

model = NonhydrostaticModel(grid; tracers = (:T, :S), pressure_solver,
                              buoyancy = SeawaterBuoyancy(equation_of_state=TEOS10EquationOfState()),
                              advection, coriolis = FPlane(latitude=47.5),
                              boundary_conditions = (; T=T_bcs, u = u_bcs, S = S_bcs))

Tᵢ(x, y, z) = ambient_temperature(x, y, z, 0, H)

set!(model, T=Tᵢ, S=32, u=U(0, 0, 0, 0, (; U₂, T₂)))

simulation = Simulation(model, Δt=5, stop_time=3days)
conjure_time_step_wizard!(simulation, cfl=0.7)

using Printf

wallclock = Ref(time_ns())
T₀ = time_ns()

function progress(sim)
    u, v, w = sim.model.velocities
    ΔT = 1e-9 * (time_ns() - wallclock[])
    ΔT₀ = 1e-9 * (time_ns() - T₀)
    msg = @sprintf("(%d) t: %s, Δt: %s, wall time since last print: %s, total wall time : %s",
                   iteration(sim), prettytime(sim), prettytime(sim.Δt), prettytime(ΔT), prettytime(ΔT₀))
    @info msg
    wallclock[] = time_ns()
    return nothing
end

add_callback!(simulation, progress, IterationInterval(100))

prefix = "flow_past_headland_$Nz"
u, v, w = model.velocities
ζ = ∂x(v) - ∂y(u)

# Ertel potential vorticity of temperature, q = (ω + f ẑ) · ∇T, as Oceanostics' ErtelPotentialVorticity(model;
# tracer_name=:T) computed it (Oceanostics does not support Oceananigans 0.117 yet)
T = model.tracers.T
f = model.coriolis.f
ωx, ωy, ωz = ∂y(w) - ∂z(v), ∂z(u) - ∂x(w), ∂x(v) - ∂y(u)
q = Field(@at (Center, Center, Center) ωx * ∂x(T) + ωy * ∂y(T) + (ωz + f) * ∂z(T))
outputs = merge(model.velocities, model.tracers, (; ζ, q))

xy_writer = JLD2Writer(model, outputs,
                       indices = (:, :, grid.Nz),
                       schedule = TimeInterval(10minutes),
                       filename = prefix * "_xy.jld2",
                       overwrite_files = true)

xz_writer = JLD2Writer(model, outputs,
                       indices = (:, grid.Ny÷2, :),
                       schedule = TimeInterval(10minutes),
                       filename = prefix * "_xz.jld2",
                       overwrite_files = true)

xyz_writer = JLD2Writer(model, outputs,
                        schedule = TimeInterval(20minutes),
                        filename = prefix * "_xyz.jld2",
                        overwrite_files = true)

simulation.output_writers[:xy] = xy_writer
simulation.output_writers[:xz] = xz_writer
simulation.output_writers[:xyz] = xyz_writer

include(joinpath(@__DIR__, "_smoke_prelude.jl")); smoke_test_simulation!(simulation)
run!(simulation)
