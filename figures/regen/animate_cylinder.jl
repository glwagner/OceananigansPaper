# Cylinder vorticity animation: Re = 100 DNS, Re = 1000 DNS, LES, t ∈ [150, 200] every 0.25 (201 frames),
# same panels/limits as figures/visualize_flow_around_cylinder.jl. Frames are Float32 ζ written during the runs.
using Oceananigans, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
files = ARGS[1:3]
labels = ["DNS (Re = 100)", "DNS (Re = 1000)", "LES (Re → ∞)"]
ζts = [FieldTimeSeries(f, "ζ"; backend=OnDisk()) for f in files]
t = ζts[1].times
@assert all(z -> length(z.times) == length(t) && maximum(abs, z.times .- t) < 1e-6, ζts) "frame times differ"
fig = Figure(size=(1110, 600))
n = Observable(1)
for (i, (ζt, label)) in enumerate(zip(ζts, labels))
    ax = Axis(fig[i, 1], aspect=3, xlabel="x", ylabel="y", xaxisposition = i == 1 ? :top : :bottom)
    i == 2 && hidexdecorations!(ax)
    x, y, _ = nodes(ζt[1])
    ζn = @lift interior(ζt[$n], :, :, 1)
    heatmap!(ax, x, y, ζn; nan_color=:gray, colormap=:balance, colorrange=(-4, 4))
    xlims!(ax, -3, 21); ylims!(ax, -4, 4)
    text!(ax, 0.01, 0.95, align=(:left, :top), space=:relative, text=label)
end
Label(fig[0, 1], @lift(@sprintf("t = %.2f", t[$n])), tellwidth=false)
record(fig, joinpath(out, "flow_around_cylinder.mp4"), 1:length(t), framerate=24) do nn
    n[] = nn
end
