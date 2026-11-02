# cabbeling.png (main.tex fig:cabbeling): density (left half) and temperature (right half) at t = 1 min.
# Design from the commented plotting block in listings/cabbeling.jl. MP4 over t ∈ [0, 100] s.
using Oceananigans, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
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

fig = Figure(size=(700, 400))
axρ = Axis(fig[2, 1], aspect=1, xlabel="x (m)", ylabel="z (m)")
hm = heatmap!(axρ, x[1:h], z, ρn, colormap=Reverse(:grays), colorrange=(999.90, 999.98))
Colorbar(fig[1, 1], hm, label="Density (kg m⁻³)", vertical=false)
axT = Axis(fig[2, 2], aspect=1, xlabel="x (m)", ylabel="z (m)")
hm = heatmap!(axT, x[h+1:Nx], z, Tn, colormap=:thermal, colorrange=(1.2, 7.3))
Colorbar(fig[1, 2], hm, label="Temperature (ᵒC)", vertical=false)
save(joinpath(out, "cabbeling.png"), fig, px_per_unit=2)

title = Label(fig[0, :], @lift(@sprintf("t = %.1f s", t[$n])), tellwidth=false)
record(fig, joinpath(out, "cabbeling.mp4"), 1:length(t), framerate=24) do nn
    n[] = nn
end
