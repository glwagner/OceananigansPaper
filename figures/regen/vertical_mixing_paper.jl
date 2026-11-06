# Vertical mixing figure (main.tex fig:parameterizations, listing list:parameterizations):
# 128³ WENO(9) LES with Stokes drift (La = 0.3) vs CATKE, k-ε, Pacanowski–Philander on 32 levels,
# Δt = 5 min, 2 days. Writes profiles every 15 min (193 frames) for the animation.
# Pacanowski–Philander closure copied from Oceananigans-paper-tex/vertical_mixing_figure.jl.
using Oceananigans
using Oceananigans.Units
using Oceananigans.StokesDrifts: UniformStokesDrift
using Oceananigans.TurbulenceClosures
using Oceananigans.TurbulenceClosures: AbstractScalarDiffusivity, VerticalFormulation,
                                       buoyancy_tracers, buoyancy_force
using Oceananigans.BuoyancyFormulations: ∂z_b
using Oceananigans.Operators: ℑxᶜᵃᵃ, ℑyᵃᶜᵃ, ∂zᶠᶜᶠ, ∂zᶜᶠᶠ
using Oceananigans.Utils: launch!
using Oceananigans.Architectures.KA: @kernel, @index # KernelAbstractions is not a direct dep of the paper env
using CUDA, Printf
struct PacanowskiPhilanderVerticalDiffusivity{TD, FT} <: AbstractScalarDiffusivity{TD, VerticalFormulation, 1}
    ν₀ :: FT  # Background viscosity
    ν₁ :: FT  # Shear-driven viscosity coefficient
    κ₀ :: FT  # Background diffusivity
    c  :: FT  # Richardson number scaling coefficient
    n  :: FT  # Exponent for viscosity
    maximum_diffusivity :: FT
    maximum_viscosity :: FT
end
function PacanowskiPhilanderVerticalDiffusivity(time_discretization = Oceananigans.VerticallyImplicitTimeDiscretization(),
                                                FT = Float64;
                                                ν₀ = 1e-4, ν₁ = 1e-2, κ₀ = 1e-5,
                                                c  = 5.0, n  = 2.0,
                                                maximum_diffusivity = Inf,
                                                maximum_viscosity = Inf)
    TD = typeof(time_discretization)
    return PacanowskiPhilanderVerticalDiffusivity{TD, FT}(
        convert(FT, ν₀), convert(FT, ν₁), convert(FT, κ₀),
        convert(FT, c), convert(FT, n),
        convert(FT, maximum_diffusivity), convert(FT, maximum_viscosity))
end

const PPVD = PacanowskiPhilanderVerticalDiffusivity

# Location and accessor methods
@inline TurbulenceClosures.viscosity_location(::PPVD) = (Center(), Center(), Face())
@inline TurbulenceClosures.diffusivity_location(::PPVD) = (Center(), Center(), Face())
@inline TurbulenceClosures.viscosity(::PPVD, diffusivities) = diffusivities.νz
@inline TurbulenceClosures.diffusivity(::PPVD, diffusivities, id) = diffusivities.κz

# Build closure fields
function TurbulenceClosures.build_closure_fields(grid, clock, tracer_names, bcs, closure::PPVD)
    κz = Field{Center, Center, Face}(grid)
    νz = Field{Center, Center, Face}(grid)
    return (; κz, νz)
end

# Richardson number helpers
@inline ϕ²(i, j, k, grid, ϕ, args...) = ϕ(i, j, k, grid, args...)^2

@inline function shear_squaredᶜᶜᶠ(i, j, k, grid, velocities)
    ∂z_u² = ℑxᶜᵃᵃ(i, j, k, grid, ϕ², ∂zᶠᶜᶠ, velocities.u)
    ∂z_v² = ℑyᵃᶜᵃ(i, j, k, grid, ϕ², ∂zᶜᶠᶠ, velocities.v)
    return ∂z_u² + ∂z_v²
end

@inline function Riᶜᶜᶠ(i, j, k, grid, velocities, buoyancy, tracers)
    S² = shear_squaredᶜᶜᶠ(i, j, k, grid, velocities)
    N² = ∂z_b(i, j, k, grid, buoyancy, tracers)
    S²_min = eps(eltype(grid))
    Ri = max(zero(grid), N²) / max(S², S²_min)
    return Ri
end

# GPU kernel for computing diffusivities
@kernel function compute_pp_diffusivities!(diffusivities, grid, closure, velocities, tracers, buoyancy)
    i, j, k = @index(Global, NTuple)
    Ri = Riᶜᶜᶠ(i, j, k, grid, velocities, buoyancy, tracers)
    ν₀ = closure.ν₀
    ν₁ = closure.ν₁
    κ₀ = closure.κ₀
    c  = closure.c
    n  = closure.n
    denominator = 1 + c * Ri
    νz = ν₀ + ν₁ / denominator^n
    κz = κ₀ + ν₁ / denominator^(n + 1)
    νz = min(νz, closure.maximum_viscosity)
    κz = min(κz, closure.maximum_diffusivity)
    @inbounds diffusivities.νz[i, j, k] = νz
    @inbounds diffusivities.κz[i, j, k] = κz
end

function TurbulenceClosures.compute_closure_fields!(diffusivities, closure::PPVD, model; parameters = :xyz)
    arch = model.architecture
    grid = model.grid
    tracers = buoyancy_tracers(model)
    buoyancy = buoyancy_force(model)
    launch!(arch, grid, parameters, compute_pp_diffusivities!, diffusivities, grid, closure,
            model.velocities, tracers, buoyancy)
    return nothing
end

# Listing list:parameterizations, plus output.
function boundary_layer_simulation(closure, arch=CPU(); les=false, La=0.3, λ=60,
                                   N²=1e-5, Jb=1e-7, τx=-5e-4, f=1e-4, name="column")

    u_bcs = FieldBoundaryConditions(top=FluxBoundaryCondition(τx))
    b_bcs = FieldBoundaryConditions(top=FluxBoundaryCondition(Jb))
    model_kw = (; closure, coriolis = FPlane(; f),
                buoyancy = BuoyancyTracer(), tracers  = :b,
                boundary_conditions = (u=u_bcs, b=b_bcs))

    if les
        x = y = (-200, 200)
        # halo 5: v0.117 requires the halo to fit WENO(order=9) instead of enlarging it
        grid = RectilinearGrid(arch, size=(128, 128, 128), halo=(5, 5, 5); x, y, z=(-200, 0))
        advection = WENO(order=9)
        @inline ∂z_uˢ(z, t, p) = 2 * p.k * p.uˢ * exp(2 * p.k * z)
        stokes_drift = UniformStokesDrift(grid; ∂z_uˢ,
            parameters = (k = 2π/λ, uˢ = sqrt(abs(τx)) / La^2))
        model = NonhydrostaticModel(grid; advection, stokes_drift, model_kw...)
        set!(model, b = (x, y, z) -> N² * z + 1e-6 * rand())
    else
        grid = RectilinearGrid(arch, size=32, z=(-200, 0), topology=(Flat, Flat, Bounded))
        model = HydrostaticFreeSurfaceModel(grid; model_kw...)
        set!(model, b = z -> N² * z)
    end

    # LES: start at Δt = 10 s and let the wizard grow it to advective CFL 0.7. Starting at 5 min (with the fluid at
    # rest the wizard has no velocity to limit it) went NaN within 10 iterations on v0.117 (job 8833).
    simulation = Simulation(model; Δt = les ? 10 : 5minute, stop_time=2days)
    les && conjure_time_step_wizard!(simulation, cfl=0.7, max_change=1.1)
    les && add_callback!(simulation, sim -> isfinite(maximum(abs, sim.model.velocities.w)) || error("LES went NaN at iteration $(iteration(sim))"), IterationInterval(100))

    u, v, w = model.velocities
    b = model.tracers.b
    if les
        wb = @at (Center, Center, Face) w * b
        outputs = (; b = Average(b, dims=(1, 2)), u = Average(u, dims=(1, 2)),
                     wb = Average(wb, dims=(1, 2)))
        # v0.117 has no do-block method of add_callback! (the function must come second)
        les_progress(sim) = @info @sprintf("LES iter %d t %s Δt %s max|w| %.2e", iteration(sim), prettytime(sim),
                                           prettytime(sim.Δt), maximum(abs, w))
        add_callback!(simulation, les_progress, IterationInterval(500))
    else
        cf = model.closure_fields
        # hasproperty, not haskey: in 0.117 CATKE's closure fields are a struct (CATKEClosureFields), not a NamedTuple
        κ = hasproperty(cf, :κc) ? cf.κc : hasproperty(cf, :κz) ? cf.κz : cf.κu
        outputs = (; b, u, κ)
    end
    simulation.output_writers[:profiles] = JLD2Writer(model, outputs, filename = name * ".jld2",
                                                      schedule = TimeInterval(15minutes),
                                                      overwrite_files = true)
    run!(simulation)
    return simulation
end

boundary_layer_simulation(CATKEVerticalDiffusivity(); name="catke")
boundary_layer_simulation(TKEDissipationVerticalDiffusivity(); name="k_epsilon")
boundary_layer_simulation(PacanowskiPhilanderVerticalDiffusivity(ν₁ = 5e-3, c = 5.0); name="pacanowski_philander")
boundary_layer_simulation(nothing, GPU(); les=true, name="les")
