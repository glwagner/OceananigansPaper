# cabbeling at manuscript font size. Same data/time/colours as figures/regen/plot_cabbeling.jl (t = 60 s).
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans

f = "/shared/greg_aeolus_earth/ocepaper-runs/figures/cabbeling117/cabbeling.jld2"
ρt = FieldTimeSeries(f, "ρ"); Tt = FieldTimeSeries(f, "T")
n = findmin(abs.(ρt.times .- 60))[2]
@info "snapshot" ρt.times[n]
x, _, z = nodes(ρt); Nx = length(x); h = Nx ÷ 2

W = 800
set_paper_theme!(W)
fig = Figure(size = (W, 400))
ax = Axis(fig[2, 1:2]; aspect = DataAspect(), xlabel = L"x \ \mathrm{(m)}", ylabel = L"z \ \mathrm{(m)}")
hmρ = heatmap!(ax, x[1:h], z, interior(ρt[n], 1:h, 1, :); colormap = Reverse(:grays), colorrange = (999.90, 999.98))
hmT = heatmap!(ax, x[h+1:Nx], z, interior(Tt[n], h+1:Nx, 1, :); colormap = :batlow, colorrange = (1.2, 7.3))
xlims!(ax, 0, 2); ylims!(ax, -0.5, 0)
Colorbar(fig[1, 1], hmρ; label = L"\rho \ (\mathrm{kg\ m^{-3}})",
         vertical=false, flipaxis=true, width=Relative(0.85), height=12,
         ticks = [999.92, 999.96])
Colorbar(fig[1, 2], hmT; label = L"T \ (^\circ \mathrm{C})",
         vertical=false, flipaxis=true, width=Relative(0.85), height=12)
colsize!(fig.layout, 1, Relative(0.5))
colsize!(fig.layout, 2, Relative(0.5))
rowsize!(fig.layout, 2, Aspect(1, 0.5))
rowgap!(fig.layout, 15)
save_paper(fig, "cabbeling")
