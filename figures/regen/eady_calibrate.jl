# Calibrate the Eady initial perturbation so the transition time matches the published figure (turbulent by 4.6 d).
# Same model as listings/eady_les.jl (N² = 1e-7, Ri = 1, WENO(9), 4096² × 128 m), at EADY_NX² × 64 (default 512²) to
# save cost. Logs max|w| and max|ζ|/f at the top every 0.25 d; no output files.
#   EADY_NX (512), EADY_BNOISE (b noise in N² Δz, listing 1e-2), EADY_UNOISE (u, v noise in Λ Lz, default 0),
#   STOP_DAYS (8), SEED (1234)
using Oceananigans
using Oceananigans.Units
using Printf, Random
using CUDA

Random.seed!(parse(Int, get(ENV, "SEED", "1234")))
Nx = parse(Int, get(ENV, "EADY_NX", "512"))
bnoise = parse(Float64, get(ENV, "EADY_BNOISE", "1e-2"))
unoise = parse(Float64, get(ENV, "EADY_UNOISE", "0"))
stop_days = parse(Float64, get(ENV, "STOP_DAYS", "8"))

Lz = 128
grid = RectilinearGrid(GPU(), size=(Nx, Nx, 64), halo=(5, 5, 5), x=(0, 4096), y=(0, 4096), z=(0, Lz),
                       topology=(Periodic, Periodic, Bounded))

f, N², Ri = 1e-4, 1e-7, 1
Λ = sqrt(N² / Ri)
parameters = (; Λ, f)
@inline uᵇᵍ(x, y, z, t, p) = + p.Λ * z
@inline bᵇᵍ(x, y, z, t, p) = - p.f * p.Λ * y
background_fields = (u = BackgroundField(uᵇᵍ; parameters), b = BackgroundField(bᵇᵍ; parameters))

model = NonhydrostaticModel(grid; background_fields, coriolis=FPlane(; f), tracers=:b,
                            buoyancy=BuoyancyTracer(), advection=WENO(order=9))

Δz = minimum_zspacing(grid)
bᵢ(x, y, z) = N² * z + bnoise * N² * Δz * (2rand() - 1)
uᵢ(x, y, z) = unoise * Λ * Lz * (2rand() - 1)
set!(model, b=bᵢ, u=uᵢ, v=uᵢ)

Δx = minimum_xspacing(grid)
simulation = Simulation(model, Δt=0.7Δx / (Λ * Lz), stop_time=stop_days * days)
conjure_time_step_wizard!(simulation, cfl=0.7)

u, v, w = model.velocities
ζ = Field(∂x(v) - ∂y(u), indices=(:, :, 64))
function log_state(sim)
    compute!(ζ)
    @info @sprintf("t = %6.2f d  Δt = %7.1f s  max|w| = %.3e m/s  max|ζ|/f = %.3e", time(sim) / day, sim.Δt,
                   maximum(abs, w), maximum(abs, ζ) / f)
end
add_callback!(simulation, log_state, TimeInterval(0.25days))
@info @sprintf("Eady calibration: %d² × 64, b noise %g N² Δz, u/v noise %g Λ Lz = %.2e m/s", Nx, bnoise, unoise, unoise * Λ * Lz)
run!(simulation)
