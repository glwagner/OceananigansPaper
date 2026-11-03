# visualize_baroclinic_wave.jl with a fourth column for the Yin-Yang grid (regen/baroclinic_wave_yinyang.jl).
# Same globes, colour maps, ranges and layout. The Yin-Yang panels are read straight from the JLD2 file (each panel's
# core + overlap), placed on the sphere at the geographic cell centres of a CPU YinYangGrid of the
# same size, and masked to the cells each panel owns (owned_weights > 1/2), so no Makie Yin-Yang recipe is needed (that is PR #6297, after 0.116.1).
#
# Env: BAROCLINIC_SNAPSHOT_DAY (default 60); BAROCLINIC_FILE_{LAT_LON,TRIPOLAR,ROTATED,YINYANG} override the files;
#      BAROCLINIC_OUT (default baroclinic_wave_with_yinyang); BAROCLINIC_FRAME_STRIDE makes an MP4 as well.
# A run whose file ends before the requested day is shown at its last frame and labelled with the day it stopped.
using Oceananigans
using Oceananigans.Units
using JLD2
using CairoMakie
using Printf

function geographic2cartesian(λ, φ, r=1)
    if ndims(λ) == 1
        Nλ = length(λ)
        Nφ = length(φ)
        λ = repeat(reshape(λ, Nλ, 1), 1, Nφ)
        φ = repeat(reshape(φ, 1, Nφ), Nλ, 1)
    end

    λ_azimuthal = λ .+ 180  # Convert to λ ∈ [0°, 360°]
    φ_azimuthal = 90 .- φ   # Convert to φ ∈ [0°, 180°] (0° at north pole)

    x = @. r * cosd(λ_azimuthal) * sind(φ_azimuthal)
    y = @. r * sind(λ_azimuthal) * sind(φ_azimuthal)
    z = @. r * cosd(φ_azimuthal)

    return x, y, z
end

snapshot_day = parse(Float64, get(ENV, "BAROCLINIC_SNAPSHOT_DAY", "60"))
outname = get(ENV, "BAROCLINIC_OUT", "baroclinic_wave_with_yinyang")

#####
##### The three original grids, via FieldTimeSeries (missing or empty files are shown as "no output")
#####

struct GlobeRun
    label :: String
    x; y; z
    times :: Vector{Float64}
    ζ :: Function   # frame -> matrix
    T :: Function
end

function load_standard(filename, label; mask_zeros=false)
    T = FieldTimeSeries(filename, "T"; backend = OnDisk())
    ζ = FieldTimeSeries(filename, "ζ"; backend = OnDisk())
    grid = T.grid
    λ = λnodes(grid, Center(), Center(), Center())
    φ = φnodes(grid, Center(), Center(), Center())
    x, y, z = geographic2cartesian(λ, φ)
    clean(a) = (mask_zeros && (a[a .== 0] .= NaN); a)
    return GlobeRun(label, x, y, z, collect(T.times),
                    n -> clean(1e5 * interior(ζ[n], :, :, 1)),
                    n -> clean(interior(T[n], :, :, 1)))
end

#####
##### Yin-Yang: panel geometry from the grid definition, data from the raw JLD2 panels
#####

using Oceananigans.MultiRegion: getregion, owned_weights
using Oceananigans.Grids: λnode, φnode

# Yang's frame (x, y, z) ↦ (-x, z, y) is a reflection, so its (i, j) surface is inside out and Makie shades it
# dark; reversing i restores the outward orientation
orient(r, arrays...) = r == 2 ? map(a -> reverse(a, dims=1), arrays) : arrays

function load_yinyang(filename, label)
    file = jldopen(filename)
    iterations = sort(parse.(Int, keys(file["timeseries/t"])))
    times = [file["timeseries/t/$i"] for i in iterations]
    # The writer saves each panel with its halos (YINYANG_HALO, default 7 as in the driver); strip them
    h = parse(Int, get(ENV, "YINYANG_HALO", "7"))
    raw(name, n, r) = (a = file["timeseries/$name/$(iterations[n])"].regional_objects[r];
                       a[h+1:end-h, h+1:end-h, :])
    Nx, Ny = size(raw("T", 1, 1))[1:2]
    # Nx = 3Nφ + 2o and Ny = Nφ + 2o, so Nx - 3Ny = -4o
    overlap = (3Ny - Nx) ÷ 4
    Nφ = Ny - 2overlap
    # The same grid on the CPU gives each panel's geographic cell centres and the fraction of each cell the
    # panel owns; a cell is drawn by the panel that owns more than half of it
    grid = YinYangGrid(CPU(); size=(3Nφ, Nφ, 1), z=(0, 1), halo=(h, h, h), overlap)
    weights = owned_weights(grid)
    # Drawing only cells owned > 1/2 leaves a one-cell gap along the seam (the background showed through as a
    # dotted line), so each panel draws every cell it owns any part of; the panels overlap by about a cell there
    owned = [interior(getregion(weights, r), :, :, 1) .> 0 for r in 1:2]
    xyz = map(1:2) do r
        g = getregion(grid, r)
        λ = [λnode(i, j, 1, g, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
        φ = [φnode(i, j, 1, g, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
        orient(r, geographic2cartesian(λ, φ)...)
    end
    # ζ is at (Face, Face) and has the same panel size; it is drawn at the centre positions (a half-cell shift)
    # CairoMakie depth-sorts faces within one surface but paints separate surfaces in order, so the far side of
    # the Yang panel would be painted over Yin: also mask the cells that face away from the camera of `kw` below
    el, az = 70, 180
    view = (cosd(el) * cosd(az), cosd(el) * sind(az), sind(el))
    visible = map(1:2) do r
        x, y, z = xyz[r]
        @. x * view[1] + y * view[2] + z * view[3] > -0.05
    end
    masked(a, r) = (b = Float64.(a[:, :, 1]); b[.!owned[r]] .= NaN; b = only(orient(r, b)); b[.!visible[r]] .= NaN; b)
    ζ = n -> [masked(1e5 .* raw("ζ", n, r), r) for r in 1:2]
    T = n -> [masked(raw("T", n, r), r) for r in 1:2]
    @info "Yin-Yang file" filename Nφ overlap length(times) file["oceananigans_version"]
    return GlobeRun(label, xyz, nothing, nothing, times, ζ, T)
end

rundir = "/shared/greg_aeolus_earth/ocepaper-runs/figures/baroclinic_wave"
# BAROCLINIC_SUFFIX (default "_fixed": the corrected-setup runs) picks baroclinic_wave_<grid><suffix>.jld2;
# BAROCLINIC_GRIDS (default "lat_lon,tripolar,rotated,yinyang") picks the columns and their order
suffix = get(ENV, "BAROCLINIC_SUFFIX", "_fixed")
files = (lat_lon  = get(ENV, "BAROCLINIC_FILE_LAT_LON",  joinpath(rundir, "baroclinic_wave_lat_lon$suffix.jld2")),
         tripolar = get(ENV, "BAROCLINIC_FILE_TRIPOLAR", joinpath(rundir, "baroclinic_wave_tripolar$suffix.jld2")),
         rotated  = get(ENV, "BAROCLINIC_FILE_ROTATED",  joinpath(rundir, "baroclinic_wave_rotated_lat_lon$suffix.jld2")),
         yinyang  = get(ENV, "BAROCLINIC_FILE_YINYANG",  joinpath(rundir, "baroclinic_wave_yin_yang$suffix.jld2")))

loaders = (lat_lon  = () -> load_standard(files.lat_lon, "Latitude-Longitude Grid"),
           tripolar = () -> load_standard(files.tripolar, "Tripolar Grid"; mask_zeros=true),
           rotated  = () -> load_standard(files.rotated, "Rotated Latitude-Longitude Grid"),
           yinyang  = () -> load_yinyang(files.yinyang, "Yin-Yang Grid"))
grids = Symbol.(split(get(ENV, "BAROCLINIC_GRIDS", "lat_lon,tripolar,rotated,yinyang"), ","))
runs = [loaders[g]() for g in grids]
Ncols = length(runs)
footnote = get(ENV, "BAROCLINIC_FOOTNOTE", "")

# The frame of each run closest to time t (its last frame if the run stopped before t)
frame(run, t) = argmin(abs.(run.times .- t))
stopped_early(run, t) = run.times[end] < t - 1

#####
##### Figure
#####

fig = Figure(size=(400 * Ncols, 900))
# viewmode=:fit and no protrusions make each globe fill its cell, so no negative gaps are needed (they pushed
# the bottom row off the figure). All globes are drawn unshaded, so the Yin-Yang column matches the others.
kw = (elevation=deg2rad(70), azimuth=deg2rad(180), aspect=:equal, viewmode=:fit, protrusions=0)
shading = NoShading

global_grid = LatitudeLongitudeGrid(size=(360, 180, 1), longitude=(0, 360), latitude=(-90, 90), z=(0, 1))
λg = λnodes(global_grid, Center(), Center(), Center())
φg = φnodes(global_grid, Center(), Center(), Center())
xg, yg, zg = geographic2cartesian(λg, φg, 0.95)
bg = fill(NaN, length(λg), length(φg))

t = Observable(snapshot_day * days)
nan_color = :black
ζkw = (colorrange=(-4, 4), colormap=:balance)
Tkw = (colorrange=(2, 30), colormap=:thermal)
sf = Dict{Symbol, Any}()

for (c, run) in enumerate(runs)
    axζ = Axis3(fig[1, c]; kw...)
    axT = Axis3(fig[2, c]; kw...)
    surface!(axζ, xg, yg, zg; color=bg, ζkw..., nan_color, shading)
    surface!(axT, xg, yg, zg; color=bg, Tkw..., nan_color, shading)
    n = @lift frame(run, $t)
    if run.y === nothing # Yin-Yang: two panels; NaN outside the owned cells is transparent
        for r in 1:2
            x, y, z = run.x[r]
            sf[:ζ] = surface!(axζ, x, y, z; color=(@lift run.ζ($n)[r]), ζkw..., nan_color=:transparent, shading)
            sf[:T] = surface!(axT, x, y, z; color=(@lift run.T($n)[r]), Tkw..., nan_color=:transparent, shading)
        end
    else
        sf[:ζ] = surface!(axζ, run.x, run.y, run.z; color=(@lift run.ζ($n)), ζkw..., nan_color, shading)
        sf[:T] = surface!(axT, run.x, run.y, run.z; color=(@lift run.T($n)), Tkw..., nan_color, shading)
    end
    for ax in (axζ, axT)
        hidedecorations!(ax)
        hidespines!(ax)
    end
    Label(fig[0, c], run.label, tellwidth=false, fontsize=22)
    note = @lift stopped_early(run, $t) ?
                 @sprintf("blew up: last output %.2f days", run.times[end] / day) : ""
    Label(fig[3, c], note, tellwidth=false, fontsize=18, color=:firebrick)
end

Colorbar(fig[1, Ncols+1], sf[:ζ], height=Relative(0.6), flipaxis=true, vertical=true,
         label="Relative vorticity (10⁻⁵ s⁻¹)", labelsize=20)
Colorbar(fig[2, Ncols+1], sf[:T], height=Relative(0.6), flipaxis=true, vertical=true,
         label="Surface temperature (ᵒC)", labelsize=20)

rowgap!(fig.layout, 1, 0)
rowgap!(fig.layout, 2, 10)
for c in 1:Ncols-1
    colgap!(fig.layout, c, 10)
end
isempty(footnote) || Label(fig[5, 1:Ncols], footnote, fontsize=16, tellwidth=false, color=:gray30)

for run in runs
    n = frame(run, t[])
    @info run.label n run.times[n] / day stopped_early(run, t[])
end
save(outname * ".png", fig)

# Animation: every BAROCLINIC_FRAME_STRIDE-th output time of the longest run, with a day counter.
if haskey(ENV, "BAROCLINIC_FRAME_STRIDE")
    times = runs[argmax([length(r.times) for r in runs])].times
    times = times[times .≤ snapshot_day * days + 1]
    Label(fig[4, 1:Ncols], (@lift @sprintf("%.2f days", $t / day)), fontsize=24, tellwidth=false)
    record(fig, outname * ".mp4", times[1:parse(Int, ENV["BAROCLINIC_FRAME_STRIDE"]):end], framerate=24) do tt
        t[] = tt
    end
end
