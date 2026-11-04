# Eady LES SYPD benchmark (paper config, main.tex L677: 1024×1024×64,
# 4 km × 4 km × 128 m so Δx = 4 m and Δz = 2 m, WENO(9), adaptive Δt at CFL 0.7).
# N² = 1e-7 as in the paper text (Greg 2026-11-03, final; EADY_N2=1e-6 reproduces the reference run).
# Run on a single H100. Builds the model at paper resolution and measures SYPD
# over a short timed window via benchmarks/sypd_harness.jl. Writes JSON to
# benchmarks/runs/eady_les_<variant>_<jobid>.json.
#
# BENCHMARK_WITH_OUTPUT=1 attaches the output writer of listings/eady_les.jl
# (top-level xy slice of u, v, w, b, ζ, s, ∇b² every 10 minutes).
# EADY_CHECKPOINT=<path> restores a Checkpointer file (e.g. from the figure run) so the
# timed window is post-transition; without it the window starts from the initial condition.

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
const N² = parse(Float64, get(ENV, "EADY_N2", "1e-7"))
const Δt₀_env = get(ENV, "EADY_DT0", "")  # default: CFL 0.7 w.r.t. the background flow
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
                       z = (0, Lz),
                       topology = (Periodic, Periodic, Bounded))

f = 1e-4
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
# EADY_BNOISE: buoyancy noise in units of N² Δz (paper listing 1e-2). EADY_UNOISE: horizontal velocity noise in
# units of the background velocity scale Λ Lz (default 0 = none). Used to calibrate a stronger perturbation
# so that the transition time matches the published figure (turbulent by 4.6 d).
const bnoise = parse(Float64, get(ENV, "EADY_BNOISE", "1e-2"))
const unoise = parse(Float64, get(ENV, "EADY_UNOISE", "0"))
bᵢ(x, y, z) = N² * z + bnoise * N² * Δz * (2rand() - 1)
uᵢ(x, y, z) = unoise * Λ * Lz * (2rand() - 1)
set!(model, b=bᵢ, u=uᵢ, v=uᵢ)
@info @sprintf("Eady perturbation: b noise %g N² Δz, u/v noise %g Λ Lz = %.2e m/s", bnoise, unoise, unoise * Λ * Lz)

# The wizard includes the background flow U = Λz (total_velocities), but it runs
# only every 10 iterations and at most halves Δt per call, so the initial Δt must
# already satisfy CFL against max|U| = Λ Lz. Start at cfl Δx / (Λ Lz); no cap.
Δx = minimum_xspacing(grid)
Δt₀ = isempty(Δt₀_env) ? cfl * Δx / (Λ * Lz) : parse(Float64, Δt₀_env)
simulation = Simulation(model, Δt=Δt₀)
conjure_time_step_wizard!(simulation; cfl)

# Light progress log (every 500 iterations) to follow Δt,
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

if !isempty(checkpoint)
    set!(simulation; checkpoint)
    @info @sprintf("Restored %s: iter %d, t = %s, Δt = %.2f s", checkpoint,
                   iteration(simulation), prettytime(simulation), simulation.Δt)
end

measure_sypd!(simulation; name="eady_les",
              extra_config=(; Nx, Ny, Nz, Lx, Lz, N², weno_order, cfl,
                            dt_policy = "conjure_time_step_wizard!(cfl=$cfl), initial Δt=$(Δt₀) s (CFL $(cfl) w.r.t. background flow), uncapped",
                            restart = isempty(checkpoint) ? "none (initial condition; Δt is pre-transition)" : checkpoint))
