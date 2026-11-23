# Remake the twelfth-degree globe figure from the staged day-120 file, without Oceananigans or the run output.
#   julia --project=. remake_twelfth_figure.jl [stride = 2] [output = global_simulation_twelfth_degree_v2.png]

using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
using JLD2
using Dates
using Printf

# 10 TeX pt at the manuscript width of 5.5 inches.
const global_fs = 8 * 1600 / 387
set_theme!(fonts=stix, font=:regular, fontsize=global_fs)

stride = parse(Int, get(ARGS, 1, "2"))
output_path = get(ARGS, 2, "global_simulation_twelfth_degree_v2.png")

const ocean_speed_range = (0, 0.8)   # m s⁻¹
const ice_speed_range = (0, 0.4)     # m s⁻¹
const minimum_ice_concentration = 1e-3
const land_color = :gray70

data = load(get(ENV, "GLOBAL_FIGURE_DATA", joinpath(@__DIR__, "data", "twelfth_figure_day120.jld2")))
uo, vo, ui, vi = data["u_ocean"], data["v_ocean"], data["u_ice"], data["v_ice"]
ℵ, land = data["ice_concentration"], data["land"]
λ, φ = data["longitude"], data["latitude"]

face_averaged_speed(u, v) = @. sqrt((u[1:end-1, :]^2 + u[2:end, :]^2) / 2 + (v[:, 1:end-1]^2 + v[:, 2:end]^2) / 2)
so = face_averaged_speed(uo, vo)
si = face_averaged_speed(ui, vi)
so[land] .= NaN
si[(ℵ .< minimum_ice_concentration) .| land] .= NaN

# Every `stride`-th cell, closed across the periodic seam and the north fold
function closed(a, stride)
    Nx, Ny = size(a)
    i, j = 1:stride:Nx, 1:stride:Ny
    b = hcat(a[i, j], a[Nx + 1 .- i, Ny])
    return vcat(b, b[1:1, :])
end

cartesian(λ, φ, r) = ((@. r * cosd(φ) * cosd(λ)), (@. r * cosd(φ) * sind(λ)), (@. r * sind(φ)))

xo, yo, zo = cartesian(closed(λ, stride), closed(φ, stride), 1)
xi, yi, zi = cartesian(closed(λ, stride), closed(φ, stride), 1.002)

# A solid sphere just under the ocean: land cells (NaN, so not drawn) show it, so land is continuous rather than holes.
λs = range(-180, 180, length = 721)
φs = range(-90, 90, length = 361)
xs, ys, zs = cartesian([l for l in λs, p in φs], [p for l in λs, p in φs], 0.999)

fig = Figure(size = (1600, 920), figure_padding = 10)
# Axis3 azimuth = longitude the camera looks from; elevation = latitude of the camera
views = ((elevation = deg2rad(40), azimuth = deg2rad(165)),    # Pacific (Kuroshio) and Arctic
         (elevation = deg2rad(-65), azimuth = deg2rad(120)))   # Southern Ocean
# CairoMakie does not depth-test between plots, so the far hemisphere would show through: blank everything facing away
function front(color, x, y, z, view)
    e, a = view.elevation, view.azimuth
    facing = @. x * cos(e) * cos(a) + y * cos(e) * sin(a) + z * sin(e) > 0
    return ifelse.(facing, color, NaN32)
end

cso, csi = closed(so, stride), closed(si, stride)
plots = map(enumerate(views)) do (n, view)
    ax = Axis3(fig[1, n]; view..., aspect = :equal, viewmode = :fit, protrusions = 0,
               limits = (-0.62, 0.62, -0.62, 0.62, -0.62, 0.62))  # tighter than the globe: crops the empty cube corners
    surface!(ax, xs, ys, zs; color = front(zeros(Float32, size(xs)), xs, ys, zs, view), colorrange = (0, 1),
             colormap = [land_color, land_color], nan_color = :transparent, shading = NoShading, clip_planes = Plane3f[])
    ocean = surface!(ax, xo, yo, zo; color = front(cso, xo, yo, zo, view), colorrange = ocean_speed_range, colormap = :magma,
                     nan_color = :transparent, shading = NoShading, clip_planes = Plane3f[])
    ice = surface!(ax, xi, yi, zi; color = front(csi, xi, yi, zi, view), colorrange = ice_speed_range, colormap = cgrad([:white, :lightskyblue, :deepskyblue3, :royalblue3]),
                   nan_color = :transparent, shading = NoShading, clip_planes = Plane3f[])
    hidedecorations!(ax)
    hidespines!(ax)
    (; ocean, ice)
end

Colorbar(fig[2, 1], plots[1].ocean, vertical = false, flipaxis = false, width = Relative(0.8),
         label = "Surface ocean speed (m s⁻¹)", labelsize = global_fs, ticklabelsize = global_fs)
Colorbar(fig[2, 2], plots[1].ice, vertical = false, flipaxis = false, width = Relative(0.8),
         label = "Sea ice speed (m s⁻¹)", labelsize = global_fs, ticklabelsize = global_fs)
colgap!(fig.layout, 1, 10)
rowgap!(fig.layout, 5)
save(joinpath(@__DIR__, output_path), fig; px_per_unit = 2)
@info "Wrote $output_path"
