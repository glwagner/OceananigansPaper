using Oceananigans
using Oceananigans.Units
using Printf
using CUDA

# Paper configuration (main.tex listing "eady-les"): 1024² × 64, 4 km × 4 km × 128 m
# (Δx = 4 m, Δz = 2 m), WENO(9), N² = 1e-7, Ri = 1 (Greg 2026-11-03, final: 1e-7 as in the paper
# text. A 1e-6 run was tried and is kept for reference: it develops more slowly, since its fastest
# Eady wavelength, ≈ 3.9 NH/f ≈ 5 km, does not fit in the 4 km domain).
# The previous 512² × 64, WENO(5), N² = 1e-6 listing is kept as eady_les_512_weno5.jl.
arch = GPU()
x = y = (0, 4096)
z = (0, 128)
Nx = Ny = 1024
Nz = 64

# WENO(9) needs halo 5 (Oceananigans ≥ 0.116 does not enlarge the halo automatically).
grid = RectilinearGrid(arch, size=(Nx, Ny, Nz), halo=(5, 5, 5); x, y, z,
                       topology=(Periodic, Periodic, Bounded))

# Background flow is Ψ = Λ y z
# corresponding to geostrophic shear U = Λ z
# and buoyancy B = - f Λ y satisfying thermal wind.
# Ri = N² / u_z² = N² / Λ²
# so Λ = N / √(Ri)

f = 1e-4
N² = 1e-7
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
                            advection = WENO(order=9))

Δz = minimum_zspacing(grid)
bᵢ(x, y, z) = N² * z + 1e-2 * N² * Δz * (2rand() - 1)
uᵢ(x, y, z) = 1e-2 * Λ * Lz * (2rand() - 1) # seeds the instability so it saturates after ≈ 5-6 days
set!(model, b=bᵢ, u=uᵢ, v=uᵢ)

# Start at CFL 0.7 with respect to the background flow (max|U| = Λ Lz ≈ 0.040 m/s, Δt₀ ≈ 69.7 s).
# A larger initial Δt (e.g. 10 minutes) violates CFL for many steps before the wizard,
# which runs every 10 iterations and at most halves Δt per call, can catch up.
Δx = minimum_xspacing(grid)
Lz = z[2] - z[1]
Δt₀ = 0.7 * Δx / (Λ * Lz)
simulation = Simulation(model, Δt=Δt₀, stop_time=30days)
conjure_time_step_wizard!(simulation, cfl=0.7)

wallclock = Ref(time_ns())
function progress(sim)
    elapsed = 1e-9 * (time_ns() - wallclock[])
    u, v, w = sim.model.velocities
    msg = @sprintf("Iter: %d, time: %s, Δt: %s, wall time: %s, max|𝐮|: (%.2f, %.2f, %.2f)",
                   iteration(sim), prettytime(sim), prettytime(sim.Δt), prettytime(elapsed),
                   maximum(abs, u), maximum(abs, v), maximum(abs, w)) 
    @info msg
    wallclock[] = time_ns()
    return nothing
end

add_callback!(simulation, progress, IterationInterval(100))

u, v, w = model.velocities
b = model.tracers.b
ζ = ∂x(v) - ∂y(u)
s = @at (Center, Center, Center) sqrt(u^2 + v^2)
∇b² = @at (Center, Center, Center) ∂x(b)^2 + ∂y(b)^2
outputs = merge(model.velocities, model.tracers, (; ζ, s, ∇b²))

xy = JLD2Writer(model, outputs,
                filename = "eady_les_512_weno5.jld2",
                schedule = TimeInterval(10minutes),
                indices = (:, :, Nz),
                overwrite_files = true)

simulation.output_writers[:xy] = xy

include(joinpath(@__DIR__, "_smoke_prelude.jl")); smoke_test_simulation!(simulation)
run!(simulation)

