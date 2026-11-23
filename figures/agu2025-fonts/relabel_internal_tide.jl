# Preserve the published field and color-strip pixels; redraw only axes/labels.
# Source panel inside pixel borders: columns146:2333, rows28:275 (top-down).
# Colorbar ticks at source rows85.5,151.5,217.5 are +.003,0,-.003.
using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
root = joinpath(@__DIR__, "originals")
im = Makie.FileIO.load(joinpath(root,"random_internal_tide.png"))
W = 1600
fs = 8*W/387
set_theme!(fonts=stix, font=:regular, fontsize=fs)
fig = Figure(size=(W,500), figure_padding=(30,90,30,30))
ax = Axis(fig[1,1], xlabel="x (km)", ylabel="z (m)",
          limits=(-1000,1000,-2000,0), xticks=-1000:500:1000,
          yticks=-2000:1000:0, xgridvisible=false, ygridvisible=false)
panel = permutedims(reverse(im[28:275,146:2333],dims=1))
image!(ax,(-1000,1000),(-2000,0),panel; interpolate=false)
# Retain the original sampled color gradient and tick positions, without inferring endpoints.
colors = reverse(im[28:275,2382])
pos = [(275.5-r)/248 for r in (217.5,151.5,85.5)]
Colorbar(fig[2,1]; vertical=false, flipaxis=false, colormap=colors, limits=(0,1),ticks=(pos,["−0.003","0.000","0.003"]),
         label="Vertical velocity (m s⁻¹)", labelsize=fs,ticklabelsize=fs,width=Relative(0.65),height=16)
rowgap!(fig.layout,30)
save(joinpath(@__DIR__,"random_internal_tide.png"),fig;px_per_unit=2)
