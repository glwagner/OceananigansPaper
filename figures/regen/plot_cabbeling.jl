# cabbeling.png (main.tex fig:cabbeling): density (left half) and temperature (right half) at t = 1 min,
# on ONE axis with the true 4:1 domain aspect (x ∈ (0, 2), z ∈ (-0.5, 0)), vertical colorbars at either side,
# matching the published figure. MP4 over all saved frames.
using Oceananigans, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
mkpath(out)
ρt = FieldTimeSeries("cabbeling.jld2", "ρ")
Tt = FieldTimeSeries("cabbeling.jld2", "T")
t = ρt.times
n60 = findmin(abs.(t .- 60))[2]
@info "snapshot" t[n60] extrema(interior(ρt[n60])) extrema(interior(Tt[n60])) all(isfinite, interior(ρt)) all(isfinite, interior(Tt))
x, _, z = nodes(ρt)
Nx = length(x); h = Nx ÷ 2
n = Observable(n60)
ρn = @lift interior(ρt[$n], 1:h, 1, :)
Tn = @lift interior(Tt[$n], h+1:Nx, 1, :)

set_theme!(Theme(fontsize=16))
fig = Figure(size=(1370, 340))
ax = Axis(fig[1, 2], aspect=DataAspect(), xlabel="x (m)", ylabel="z (m)")
hmρ = heatmap!(ax, x[1:h], z, ρn, colormap=Reverse(:grays), colorrange=(999.90, 999.98))
hmT = heatmap!(ax, x[h+1:Nx], z, Tn, colormap=:batlow, colorrange=(1.2, 7.3))
xlims!(ax, 0, 2); ylims!(ax, -0.5, 0)
Colorbar(fig[1, 1], hmρ, label="Density (kg m⁻³)", flipaxis=false)
Colorbar(fig[1, 3], hmT, label="Temperature (ᵒC)")
resize_to_layout!(fig)
save(joinpath(out, "cabbeling.png"), fig, px_per_unit=2)

title = Label(fig[0, :], @lift(@sprintf("t = %.1f s", t[$n])), tellwidth=false)
resize_to_layout!(fig)
record(fig, joinpath(out, "cabbeling.mp4"), 1:length(t), framerate=24) do nn
    n[] = nn
end
