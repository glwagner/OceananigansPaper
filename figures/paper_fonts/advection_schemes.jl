# advection_schemes at manuscript font size. Numerics identical to listings/advection_schemes.jl (1-D top hat,
# Nx=128, Δt=0.1/Nx; it computes its own data in seconds, there is no saved output). Same series, colours, order.
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans

function advect_tracer(tracer_advection; closure=nothing, Nx=128, stop_time=1)
    grid = RectilinearGrid(size=Nx, x=(-4, 8), halo=6, topology=(Periodic, Flat, Flat))
    velocities = PrescribedVelocityFields(u=1)
    model = HydrostaticFreeSurfaceModel(grid; closure, velocities, tracer_advection, tracers = :c)
    set!(model, c= x -> abs(x) > 1 ? 0 : 1)
    simulation = Simulation(model; Δt=0.1/Nx, stop_time)
    run!(simulation)
    return model.tracers.c
end

W = 800
u = W / TEXTWIDTH_BP
set_paper_theme!(W; extra = (; linewidth = 1.5u, Lines = (; linewidth = 1.5u, alpha = 0.6)))
fig = Figure(size=(W, 300))
ax = Axis(fig[1, 1], xlabel=L"x")

lines!(ax, advect_tracer(Centered(order=2); stop_time=0.1), label=L"t=0.1,\ \mathrm{Centered(order=2)}")
lines!(ax, advect_tracer(UpwindBiased(order=3); stop_time=0.1), label=L"t=0.1,\ \mathrm{UpwindBiased(order=3)}")
stop_time = 4
local c
for N = (5, 11)
    global c = advect_tracer(WENO(order=N); stop_time)
    lines!(ax, c, label=L"t=4,\ \mathrm{WENO(order=%$N)}")
end
set!(c, x -> abs(x) > 1 ? 0 : 1)
lines!(ax, c, linestyle=:dash, color=(:black, 0.2), label="Initial condition")
set!(c, x -> abs(x - stop_time) > 1 ? 0 : 1)
lines!(ax, c, linestyle=:dash, color=(:black, 0.6), label=L"\mathrm{Exact\ solution\ at\ } t=4")

xlims!(ax, -2, 6)
hidespines!(ax, :t, :r, :l)
hideydecorations!(ax, grid=false)
Legend(fig[1, 0], ax)
rowsize!(fig.layout, 1, Fixed(110u))   # same 10:3 panel feel as the original 800×240
save_paper(fig, "advection_schemes")
