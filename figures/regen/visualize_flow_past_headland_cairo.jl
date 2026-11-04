# Headland figure (main.tex fig:headland), CairoMakie port of figures/visualize_flow_past_headland.jl for headless
# GPU nodes: same views, colormaps and limits. CairoMakie has no volume rendering, so the bathymetry is drawn as a
# surface and the Ertel PV absorption volume (panel c) is drawn as three slices with the same transparent-centre map.
# Snapshot: first xyz output at t ≥ HEADLAND_SNAPSHOT_T2 tidal periods (default 4.55, just after the tide turns
# to −x at 4.5 T₂; the old script used frame 154 = 4.11 T₂, when the imposed tide is still +x).
using Oceananigans, Oceananigans.Units, CairoMakie, Printf
using Oceananigans.ImmersedBoundaries: mask_immersed_field!
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
file = "flow_past_headland_64_xyz.jld2"
ut = FieldTimeSeries(file, "u"; backend=OnDisk())
Tt = FieldTimeSeries(file, "T"; backend=OnDisk())
qt = FieldTimeSeries(file, "q"; backend=OnDisk())
times = ut.times
T₂ = 12.421hours
U₂ = 0.1
H, L = 256meters, 1024meters
δ = L / 2
wedge(x, y) = -H * (1 + (y + abs(x)) / δ)
ns = findfirst(t -> t ≥ parse(Float64, get(ENV, "HEADLAND_SNAPSHOT_T2", "4.55")) * T₂ - 1, times)

grid = ut.grid
# Oceananigans 0.117.0: indexing a FieldTimeSeries on a grid with an `Open` side fails in fill_halo_regions!
# (MethodError: objects of type Nothing are not callable). So the snapshots are read straight from the JLD2 file
# and the nodes come from the grid and the field location instead of from fts[n].
using JLD2
jfile = jldopen(file)
iters = sort(parse.(Int, keys(jfile["timeseries/t"])))
function raw(fts, name, n)
    a = jfile["timeseries/$name/$(iters[n])"]
    sz = size(fts)[1:3]
    o = (size(a) .- sz) .÷ 2  # strip halos if the writer saved them
    return a[o[1]+1:o[1]+sz[1], o[2]+1:o[2]+sz[2], o[3]+1:o[3]+sz[3]]
end
fnodes(fts) = nodes(fts.grid, map(L -> L(), Oceananigans.Fields.location(fts))...)
xu, yu, zu = fnodes(ut)
xc, yc, zc = fnodes(Tt)
xq, yq, zq = fnodes(qt)
Ni = findlast(x -> x ≤ 1496, xc)

# Mask cells inside the headland (GridFittedBottom: solid where z ≤ wedge(x, y)). mask_immersed_field! fails on
# fields loaded from file (no halo-fill BCs), so mask by geometry.
solid(x, y, z) = z ≤ wedge(x, y)
umask = [solid(x, y, z) for x in xu[1:Ni], y in yu, z in zu]
Tmask = [solid(x, y, z) for x in xc[1:Ni], y in yc, z in zc]
masked(a, m) = (b = copy(a); b[m] .= NaN; b)
n = Observable(ns)
u_plt = @lift masked(raw(ut, "u", $n)[1:Ni, :, :], umask)
T_plt = @lift masked(raw(Tt, "T", $n)[1:Ni, :, :], Tmask)
q_plt = @lift raw(qt, "q", $n)[1:Ni, :, :]

xb = range(-3072, 1496, length=300); yb = range(-1024, 1024, length=200)
zb = [(h = wedge(x, y); h > -H ? min(h, 0.0) : NaN) for x in xb, y in yb]

azimuth = -1.7π; elevation = 0.1π; perspectiveness = 0.8
fig = Figure(size=(1200, 1150))
axkw = (; aspect = (2, 1, 0.125), azimuth, elevation, perspectiveness, viewmode=:fitzoom,
          xlabel="x [m]", ylabel="y [m]", zlabel="z [m]")

function panel!(row, field, x, y, z; colormap, colorrange, label, ticks=Makie.automatic)
    ax = Axis3(fig[row, 1]; axkw...)
    surface!(ax, xb, yb, zb; color=fill(:papayawhip, size(zb)), shading=NoShading)
    s = volumeslices!(ax, x[1:Ni], y, z, field; colormap, colorrange, bbox_color=:transparent)
    s[:update_yz][](Ni); s[:update_xy][](length(z)); s[:update_xz][](length(y))
    xlims!(ax, -3072, 1496); ylims!(ax, -1024, 1024); zlims!(ax, -256, 0)
    Colorbar(fig[row, 2], s.heatmap_xy[]; label, height=Relative(0.6), ticks)
    return ax
end

colormap_q = to_colormap(:balance)
lc = length(colormap_q) ÷ 2; mc = ceil(Int, 0.4lc)
colormap_q[lc-mc:lc+mc] .= RGBAf(0, 0, 0, 0)

panel!(1, u_plt, xu, yu, zu; colormap=Reverse(:vik), colorrange=(-0.25, 0.25), label="x-velocity (m/s)",
       ticks=[-0.2, -0.1, 0, 0.1, 0.2])
panel!(2, T_plt, xc, yc, zc; colormap=:lajolla, colorrange=(8.75, 12), label="Temperature (°C)", ticks=[8, 9, 10, 11, 12])
panel!(3, q_plt, xq, yq, zq; colormap=colormap_q, colorrange=(-5e-8, 5e-8), label="Ertel Potential Vorticity (1/s³)")
title = @lift @sprintf("t / T₂ = %1.2f, U(t) = %+.3f m/s", times[$n] / T₂, U₂ * sin(2π * times[$n] / T₂))
Label(fig[0, :], title, tellwidth=false)

ui = interior(ut[ns]); Ti = interior(Tt[ns]); qi = interior(qt[ns])
@info "snapshot" ns times[ns] / T₂ U₂ * sin(2π * times[ns] / T₂) extrema(ui) extrema(Ti) extrema(qi) all(isfinite, ui) all(isfinite, Ti) all(isfinite, qi)
save(joinpath(out, "flow_past_headland.png"), fig, px_per_unit=2)
if get(ENV, "HEADLAND_ANIMATE", "1") == "1"
    record(fig, joinpath(out, "flow_past_headland.mp4"), 1:length(times), framerate=24) do nn
        n[] = nn
    end
end
