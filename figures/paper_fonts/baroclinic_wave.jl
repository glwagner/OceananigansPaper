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
    # Through a polar hole CairoMakie showed the far (warm) side of the same surface as an orange disk; hide the
    # cells facing away from the camera (elevation 70°, azimuth 180°) so the black inner sphere shows instead
    cam = (cosd(70) * cosd(180), cosd(70) * sind(180), sind(70))
    farside = @. x * cam[1] + y * cam[2] + z * cam[3] < -0.05
    clean(a) = (mask_zeros && (a[a .== 0] .= NaN); view(a, axes(farside)...)[farside] .= NaN; a)  # ζ has one more row (Face)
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
    owned = [interior(getregion(weights, r), :, :, 1) .> 1/2 for r in 1:2]
    # Two separate surfaces leave a dark antialiasing line along the seam in CairoMakie, so for display the owned
    # cells are placed on one lat-lon mesh at the panel resolution (90°/Nφ): each bin shows the value of an owned
    # panel cell whose centre falls in it, and bins no centre falls in (mostly near the poles, where bins are
    # small) take a neighbouring bin's cell. Values are copied, never interpolated.
    Δ = 90 / Nφ
    Nλt, Nφt = 4Nφ, 2Nφ
    src = zeros(Int, Nλt, Nφt, 3)  # (panel, i, j); panel 0 = empty
    for r in 1:2
        g = getregion(grid, r)
        for j in 1:Ny, i in 1:Nx
            owned[r][i, j] || continue
            λ = λnode(i, j, 1, g, Center(), Center(), Center())
            φ = φnode(i, j, 1, g, Center(), Center(), Center())
            a = clamp(floor(Int, mod(λ, 360) / Δ) + 1, 1, Nλt)
            b = clamp(floor(Int, (φ + 90) / Δ) + 1, 1, Nφt)
            src[a, b, :] .= (r, i, j)
        end
    end
    while any(==(0), view(src, :, :, 1))
        filled = copy(src)
        for b in 1:Nφt, a in 1:Nλt
            src[a, b, 1] == 0 || continue
            for (da, db) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                a′, b′ = mod1(a + da, Nλt), clamp(b + db, 1, Nφt)
                if src[a′, b′, 1] != 0
                    filled[a, b, :] .= src[a′, b′, :]
                    break
                end
            end
        end
        src = filled
    end
    λt = range(Δ / 2, 360 - Δ / 2, length=Nλt)
    φt = range(-90 + Δ / 2, 90 - Δ / 2, length=Nφt)
    x, y, z = geographic2cartesian(collect(λt), collect(φt))
    # ζ is at (Face, Face) and has the same panel size; it is placed by the centre positions (a half-cell shift)
    function remap(name, n, scale)
        panels = [raw(name, n, r) for r in 1:2]
        return [scale * Float64(panels[src[a, b, 1]][src[a, b, 2], src[a, b, 3], 1]) for a in 1:Nλt, b in 1:Nφt]
    end
    @info "Yin-Yang file" filename Nφ overlap length(times) file["oceananigans_version"]
    return GlobeRun(label, x, y, z, times, n -> remap("ζ", n, 1e5), n -> remap("T", n, 1))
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

include(joinpath(@__DIR__, "paper_theme.jl"))
Wfig = 1000
set_paper_theme!(Wfig)
fig = Figure(size=(Wfig, 560))
# viewmode=:fit and no protrusions make each globe fill its cell, so no negative gaps are needed (they pushed
# the bottom row off the figure). All globes are drawn unshaded, so the Yin-Yang column matches the others.
kw = (elevation=deg2rad(70), azimuth=deg2rad(180), aspect=:equal, viewmode=:fitzoom, protrusions=0)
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
    # Solid black inner sphere: polar holes of the lat-lon and rotated grids (beyond the ±85° walls) show as black
    # disks like the tripolar islands (a NaN-coloured sphere rendered as an orange disk that looked like an eddy)
    for ax in (axζ, axT)
        surface!(ax, xg, yg, zg; color=fill(RGBf(0, 0, 0), size(xg)), shading)
    end
    n = @lift frame(run, $t)
    if run.y === nothing # Yin-Yang: two panels; NaN outside the owned cells is transparent
        for r in 1:2
            x, y, z = run.x[r]
            sf[:ζ] = surface!(axζ, x, y, z; color=(@lift run.ζ($n)[r]), ζkw..., nan_color=:transparent, shading)
            sf[:T] = surface!(axT, x, y, z; color=(@lift run.T($n)[r]), Tkw..., nan_color=:transparent, shading)
        end
    else
        # NaN (land, holes, far side) is transparent: the black inner sphere shows through
        sf[:ζ] = surface!(axζ, run.x, run.y, run.z; color=(@lift run.ζ($n)), ζkw..., nan_color=:transparent, shading)
        sf[:T] = surface!(axT, run.x, run.y, run.z; color=(@lift run.T($n)), Tkw..., nan_color=:transparent, shading)
    end
    for ax in (axζ, axT)
        hidedecorations!(ax)
        hidespines!(ax)
    end
    Label(fig[0, c], run.label, tellwidth=false)
    if stopped_early(run, t[])
        Label(fig[3, c], @sprintf("blew up: last output %.2f days", run.times[end] / day), tellwidth=false, color=:firebrick)
    end
end

Colorbar(fig[1, Ncols+1], sf[:ζ], height=Relative(0.7), flipaxis=true, vertical=true,
         label=L"\mathrm{Relative\ vorticity}\ (10^{-5}\ \mathrm{s^{-1}})")
Colorbar(fig[2, Ncols+1], sf[:T], height=Relative(0.7), flipaxis=true, vertical=true,
         label=L"\mathrm{Surface\ temperature}\ (^\circ \mathrm{C})")

# Width fixed at Wfig; globe rows square relative to the (equal, Auto) columns, so resize_to_layout! only trims height.
for r in 1:2
    rowsize!(fig.layout, r, Aspect(1, 1.0))
end
rowgap!(fig.layout, 1, 0)
rowgap!(fig.layout, 2, 4)
for c in 1:Ncols-1
    colgap!(fig.layout, c, 4)
end
isempty(footnote) || Label(fig[5, 1:Ncols], footnote, tellwidth=false, color=:gray30)

for run in runs
    n = frame(run, t[])
    @info run.label n run.times[n] / day stopped_early(run, t[])
end
save_paper(fig, outname)

# Animation: every BAROCLINIC_FRAME_STRIDE-th output time of the longest run, with a day counter.
if haskey(ENV, "BAROCLINIC_FRAME_STRIDE")
    times = runs[argmax([length(r.times) for r in runs])].times
    times = times[times .≤ snapshot_day * days + 1]
    Label(fig[4, 1:Ncols], (@lift @sprintf("%.2f days", $t / day)), fontsize=24, tellwidth=false)
    record(fig, outname * ".mp4", times[1:parse(Int, ENV["BAROCLINIC_FRAME_STRIDE"]):end], framerate=24) do tt
        t[] = tt
    end
end
