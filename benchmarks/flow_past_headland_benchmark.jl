# Headland LES SYPD benchmark (paper config: 384×128×64, WENO(9), tidal forcing).
# Mirrors listings/flow_past_headland.jl exactly except that it uses the SYPD
# harness for short timed measurement instead of running the full 3 days.

using Oceananigans
using Oceananigans.Units
using SeawaterPolynomials: TEOS10EquationOfState
using CUDA
using Printf

include(joinpath(@__DIR__, "sypd_harness.jl"))

H, L = 256meters, 1024meters
δ = L / 2
x, y, z = (-3L, 3L), (-L, L), (-H, 0)
Nz = parse(Int, get(ENV, "HEADLAND_NZ", "64"))

grid_kwargs = (; size=(6Nz, 2Nz, Nz), halo=(6, 6, 6), x, y, z, topology=(Open, Bounded, Bounded))  # Open in x (≥ 0.117)
underlying_grid = RectilinearGrid(GPU(); grid_kwargs...)

wedge(x, y) = -H * (1 + (y + abs(x)) / δ)
grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(wedge))

# As in the listing: CG pressure solver preconditioned by FFT. The default FFT solver
# ignores the surface-piercing headland and blows up (~150 steps; job 7221 vs 7222).
using Oceananigans.Models.NonhydrostaticModels: ConjugateGradientPoissonSolver
using Oceananigans.Solvers: FFTBasedPoissonSolver
preconditioner = FFTBasedPoissonSolver(RectilinearGrid(GPU(), Float32; grid_kwargs...))
pressure_solver = ConjugateGradientPoissonSolver(grid; maxiter=10, reltol=1e-7, abstol=1e-7, preconditioner)

T₂ = 12.421hours
U₂ = 0.1

@inline U(x, y, z, t, p) = p.U₂ * sin(2π * t / p.T₂)
@inline U(y, z, t, p) = U(zero(y), y, z, t, p)

open_bc = NormalFlowBoundaryCondition(U; parameters=(; U₂, T₂),
    scheme = PerturbationAdvection(inflow_timescale=2minutes, outflow_timescale=2minutes))

u_bcs = FieldBoundaryConditions(east=open_bc, west=open_bc)

@inline ambient_temperature(x, z, t, H) = 12 + 4z/H
@inline ambient_temperature(x, y, z, t, H) = ambient_temperature(x, z, t, H)
ambient_temperature_bc = ValueBoundaryCondition(ambient_temperature; parameters=H)
T_bcs = FieldBoundaryConditions(east=ambient_temperature_bc, west=ambient_temperature_bc)

ambient_salinity_bc = ValueBoundaryCondition(32)
S_bcs = FieldBoundaryConditions(east=ambient_salinity_bc, west=ambient_salinity_bc)

model = NonhydrostaticModel(grid; tracers=(:T, :S), pressure_solver,
                            buoyancy = SeawaterBuoyancy(equation_of_state=TEOS10EquationOfState()),
                            advection = WENO(order=9, minimum_buffer_upwind_order=1), coriolis=FPlane(latitude=47.5),
                            boundary_conditions = (; T=T_bcs, u=u_bcs, S=S_bcs))

Tᵢ(x, y, z) = ambient_temperature(x, y, z, 0, H)
set!(model, T=Tᵢ, S=32, u=U(0, 0, 0, 0, (; U₂, T₂)))

const Δt_seconds = parse(Float64, get(ENV, "HEADLAND_DT", "5"))
simulation = Simulation(model, Δt=Δt_seconds)
# Same adaptive time stepping as the listing (cfl = 0.7). The earlier "wizard drives
# Δt to NaN" was the FFT pressure solver blowing up, not the wizard.
conjure_time_step_wizard!(simulation, cfl=0.7)

# Output writers from listings/flow_past_headland.jl, attached only when
# BENCHMARK_WITH_OUTPUT=1 (the harness clears them otherwise).
prefix = "flow_past_headland_benchmark_$Nz"
u, v, w = model.velocities
ζ = ∂x(v) - ∂y(u)

# Ertel PV of T, as in listings/flow_past_headland.jl (Oceanostics does not support 0.117 yet)
T = model.tracers.T
f = model.coriolis.f
ωx, ωy, ωz = ∂y(w) - ∂z(v), ∂z(u) - ∂x(w), ∂x(v) - ∂y(u)
q = Field(@at (Center, Center, Center) ωx * ∂x(T) + ωy * ∂y(T) + (ωz + f) * ∂z(T))
outputs = merge(model.velocities, model.tracers, (; ζ, q))

simulation.output_writers[:xy] = JLD2Writer(model, outputs, indices = (:, :, grid.Nz),
                                            schedule = TimeInterval(10minutes),
                                            filename = prefix * "_xy.jld2", overwrite_files = true)
simulation.output_writers[:xz] = JLD2Writer(model, outputs, indices = (:, grid.Ny÷2, :),
                                            schedule = TimeInterval(10minutes),
                                            filename = prefix * "_xz.jld2", overwrite_files = true)
simulation.output_writers[:xyz] = JLD2Writer(model, outputs,
                                             schedule = TimeInterval(20minutes),
                                             filename = prefix * "_xyz.jld2", overwrite_files = true)

measure_sypd!(simulation; name="flow_past_headland",
              extra_config=(; Nz, weno_order=9, initial_dt_seconds=Δt_seconds, dt_policy="wizard cfl=0.7",
                            pressure_solver="CG(maxiter=10, tol=1e-7) + Float32 FFT preconditioner",
                            advection="WENO(order=9, minimum_buffer_upwind_order=1)",
                            U₂, T₂_seconds=Float64(T₂)))
