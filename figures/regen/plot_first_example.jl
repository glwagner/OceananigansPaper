# first_example.png (main.tex fig:first-impression): (a) vorticity at t = 10, (b) tracer at t = 2.5,
# same design as listings/two_dimensional_turbulence.jl. MP4: both fields evolving, t ∈ [0, 10].
using Oceananigans, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
ζt = FieldTimeSeries("first_example_frames.jld2", "ζ")
ct = FieldTimeSeries("first_example_frames.jld2", "c")
t = ζt.times
nζ = findmin(abs.(t .- 10))[2]; nc = findmin(abs.(t .- 2.5))[2]
@info "snapshot times" t[nζ] t[nc] all(isfinite, interior(ζt)) all(isfinite, interior(ct)) maximum(abs, interior(ζt[nζ])) maximum(interior(ct[nc]))

fig = Figure(size=(800, 400))
axz = Axis(fig[1, 1], aspect=1)
axc = Axis(fig[1, 2], aspect=1)
ζlim = 3/4 * maximum(abs, interior(ζt[nζ]))
heatmap!(axz, ζt[nζ], colormap=:balance, colorrange=(-ζlim, ζlim))
heatmap!(axc, ct[nc], colormap=:magma, colorrange=(0, 0.05))
hidedecorations!(axz); hidedecorations!(axc)
save(joinpath(out, "first_example.png"), fig, px_per_unit=2)

n = Observable(1)
fig = Figure(size=(800, 440))
axz = Axis(fig[1, 1], aspect=1); axc = Axis(fig[1, 2], aspect=1)
heatmap!(axz, @lift(ζt[$n]), colormap=:balance, colorrange=(-ζlim, ζlim))
heatmap!(axc, @lift(ct[$n]), colormap=:magma, colorrange=(0, 0.05))
hidedecorations!(axz); hidedecorations!(axc)
Label(fig[0, :], @lift(@sprintf("t = %.2f", t[$n])), tellwidth=false)
record(fig, joinpath(out, "first_example.mp4"), 1:length(t), framerate=24) do nn
    n[] = nn
end
