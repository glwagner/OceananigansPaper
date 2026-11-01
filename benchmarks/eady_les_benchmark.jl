# Eady LES SYPD benchmark (paper config, main.tex L677: 1024×1024×64,
# 4 km × 4 km × 128 m so Δx = 4 m and Δz = 2 m, WENO(9), adaptive Δt at CFL 0.7).
# Run on a single H100. Builds the model at paper resolution and measures SYPD
# over a short timed window via benchmarks/sypd_harness.jl. Writes JSON to
# benchmarks/runs/eady_les_<variant>_<jobid>.json.
#
# BENCHMARK_WITH_OUTPUT=1 attaches the output writer of listings/eady_les.jl
# (top-level xy slice of u, v, w, b, ζ, s, ∇b² every 10 minutes).
# No post-transition checkpoint exists, so the timed window starts from the
# initial condition and Δt is NOT a post-transition time step.

using Oceananigans
using Oceananigans.Units
using CUDA
using Printf

include(joinpath(@__DIR__, "sypd_harness.jl"))

const Nx = parse(Int, get(ENV, "EADY_NX", "1024"))
const Ny = parse(Int, get(ENV, "EADY_NY", "1024"))
const Nz = parse(Int, get(ENV, "EADY_NZ", "64"))
const Lx = parse(Float64, get(ENV, "EADY_LX", "4096"))
const Lz = parse(Float64, get(ENV, "EADY_LZ", "128"))
const weno_order = parse(Int, get(ENV, "EADY_WENO", "9"))
const cfl = parse(Float64, get(ENV, "EADY_CFL", "0.7"))
const Δt₀ = parse(Float64, get(ENV, "EADY_DT0", string(10minutes)))
const checkpoint = get(ENV, "EADY_CHECKPOINT", "")

@info @sprintf("Eady benchmark config: %d×%d×%d, %g×%g×%g m, WENO(%d), CFL %.2f",
               Nx, Ny, Nz, Lx, Lx, Lz, weno_order, cfl)

arch = GPU()
# Oceananigans ≥ 0.116 no longer enlarges the halo automatically; WENO(9) needs 5.
halo = ntuple(_ -> (weno_order + 1) ÷ 2, 3)
grid = RectilinearGrid(arch,
                       size = (Nx, Ny, Nz),
                       halo = halo,
                       x = (0, Lx),
                       y = (0, Lx),
                       z = (-Lz, 0),
                       topology = (Periodic, Periodic, Bounded))

f = 1e-4
N² = 1e-6
Ri = 1
Λ = sqrt(N² / Ri)
parameters = (; Λ, f)

@inline uᵇᵍ(x, y, z, t, p) = + p.Λ * z
@inline bᵇᵍ(x, y, z, t, p) = - p.f * p.Λ * y
background_fields = (u = BackgroundField(uᵇᵍ; parameters),
                     b = BackgroundField(bᵇᵍ; parameters))

model = NonhydrostaticModel(grid; background_fields,
                            coriolis = FPlane(; f),
                            tracers = :b,
                            buoyancy = BuoyancyTracer(),
                            advection = WENO(order=weno_order))

Δz = minimum_zspacing(grid)
bᵢ(x, y, z) = N² * z + 1e-2 * N² * Δz * (2rand() - 1)
set!(model, b=bᵢ)

# The wizard sees only the perturbation velocity, not the background shear
# flow U = Λz (|U| ≤ Λ Lz = 0.128 m/s). Without a cap, Δt grows on the
# near-quiescent initial state until the background flow violates CFL and the
# run goes NaN (job 7137). Cap Δt at the background-flow CFL limit
# cfl Δx / (Λ Lz) ≈ 21.9 s, which is above the paper's post-transition 16.2 s.
Δx = minimum_xspacing(grid)
max_Δt = cfl * Δx / (Λ * Lz)
simulation = Simulation(model, Δt=min(Δt₀, max_Δt))
conjure_time_step_wizard!(simulation; cfl, max_Δt)

# Light progress log (every 500 iterations) to see when Δt drops below the cap,
# i.e. when the wizard becomes limited by the developed turbulence.
progress(sim) = @info @sprintf("iter %d, t = %s, Δt = %.2f s, max|w| = %.3e",
                               iteration(sim), prettytime(sim), sim.Δt,
                               maximum(abs, sim.model.velocities.w))
add_callback!(simulation, progress, IterationInterval(500))

u, v, w = model.velocities
b = model.tracers.b
ζ = ∂x(v) - ∂y(u)
s = @at (Center, Center, Center) sqrt(u^2 + v^2)
∇b² = @at (Center, Center, Center) ∂x(b)^2 + ∂y(b)^2
outputs = merge(model.velocities, model.tracers, (; ζ, s, ∇b²))

simulation.output_writers[:xy] = JLD2Writer(model, outputs,
                                            filename = "eady_les_benchmark_xy.jld2",
                                            schedule = TimeInterval(10minutes),
                                            indices = (:, :, Nz),
                                            overwrite_files = true)

isempty(checkpoint) || error("EADY_CHECKPOINT restart is not implemented yet")

measure_sypd!(simulation; name="eady_les",
              extra_config=(; Nx, Ny, Nz, Lx, Lz, weno_order, cfl,
                            dt_policy = "conjure_time_step_wizard!(cfl=$cfl), initial Δt=$(min(Δt₀, max_Δt)) s, max_Δt=$(max_Δt) s (background-flow CFL cap)",
                            restart = isempty(checkpoint) ? "none (initial condition; Δt is pre-transition)" : checkpoint))
