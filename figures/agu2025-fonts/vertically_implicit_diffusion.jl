# vertically_implicit_diffusion at manuscript font size for 0.9\textwidth = 356.4 bp. Numerics identical to
# listings/vertically_implicit_diffusion.jl (20-cell column, stop 0.5; computed in seconds, no saved output).
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans
using Oceananigans.TurbulenceClosures: ExplicitTimeDiscretization, VerticallyImplicitTimeDiscretization

target_bp = APPENDIX_DIFFUSION_BP
W = 1000
u = W / target_bp
set_paper_theme!(W; target_bp, extra = (; Lines = (; linewidth = 1.5u, alpha = 0.6)))
fig = Figure(size=(W, 500))
axκ = Axis(fig[1, 1], xlabel="Tracer diffusivity", ylabel=L"z")
axc = Axis(fig[1, 2], xlabel="Tracer distribution", ylabel=L"z", yaxisposition=:right)

tdname(::ExplicitTimeDiscretization) = "Explicit"
tdname(::VerticallyImplicitTimeDiscretization) = "Vertically implicit"

for (Δt, time_discretization) in [(0.5,  ExplicitTimeDiscretization()),
                                  (1e-4, ExplicitTimeDiscretization()),
                                  (0.5,  VerticallyImplicitTimeDiscretization())]
    grid = RectilinearGrid(size=20, z=(-2, 2), topology=(Flat, Flat, Bounded))
    κ(z, t) = abs(z) < 1
    closure = VerticalScalarDiffusivity(time_discretization; κ)
    model = HydrostaticFreeSurfaceModel(grid; closure, tracers=:c, velocities=PrescribedVelocityFields())
    cᵢ(z) = z
    set!(model, c=cᵢ)
    simulation = Simulation(model; Δt, stop_time=0.5)
    run!(simulation)
    # Same label text as the listing (summary(time_discretization), ", Δt=", Δt), typeset with math Δt
    label = tdname(time_discretization) * "\nΔt = " * string(Δt)
    lines!(axc, model.tracers.c; label)
    if time_discretization isa VerticallyImplicitTimeDiscretization
        z = znodes(model.tracers.c)
        lines!(axκ, κ.(z, 0), z, color=:black)
        lines!(axc, cᵢ.(z), z, linestyle=:dash, color=(:black, 0.5), label="Initial\ncondition")
    end
end

Legend(fig[2, 1:2], axc; tellwidth = false, tellheight = true, orientation = :horizontal, nbanks = 1, colgap = 15, patchsize = (20, 15))
colgap!(fig.layout, 35)
hidespines!(axκ, :t, :r)
hidespines!(axc, :t, :l)
xlims!(axc, -2, 2); ylims!(axc, -2, 2); ylims!(axκ, -2, 2)
rowsize!(fig.layout, 1, Fixed(150u))
save_paper(fig, "vertically_implicit_diffusion"; target_bp)
