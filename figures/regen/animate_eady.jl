# Eady LES surface vorticity animation (hourly output, every 2nd frame → 241 frames over 20 days),
# same colormap/limits/ticks as figures/visualize_eady_vorticity.jl.
using Oceananigans, Oceananigans.Units, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
ζt = FieldTimeSeries("eady_les_1024_64_xyN.jld2", "ζ"; backend=OnDisk())
t = ζt.times
f = 1e-4
set_theme!(Theme(fontsize=18))
fig = Figure(size=(720, 800))
ticks = [0, 1, 2, 3, 4]
xticks = yticks = (1e3 .* ticks, string.(ticks))
ax = Axis(fig[1, 1]; aspect=1, xlabel="x (km)", ylabel="y (km)", xticks, yticks)
n = Observable(1)
ζn = @lift interior(ζt[$n], :, :, 1)
x, y, _ = nodes(ζt[1])
hm = heatmap!(ax, x, y, ζn, colorrange=(-1e-3, 1e-3), colormap=:balance)
normed = [-10, -5, 0, 5, 10]
Colorbar(fig[0, 1], hm; ticks=(1e-4 .* normed, string.(normed)), vertical=false,
         label="Rossby number, ζ/f", width=Relative(0.9))
text!(ax, 0.02, 0.98; text=@lift(@sprintf("%.1f days", t[$n] / day)), space=:relative, align=(:left, :top))
frames = 1:2:length(t)
record(fig, joinpath(out, get(ENV, "REGEN_MP4", "eady_vorticity.mp4")), frames, framerate=24) do nn
    n[] = nn
    isfinite(sum(ζn[])) || @warn "non-finite ζ at frame $nn"
end
