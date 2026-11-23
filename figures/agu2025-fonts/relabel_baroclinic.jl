# Keep the four-grid day180 globes exactly as rendered in the installed PNG.
# Rebuild titles and colorbars outside the raster scientific panels.
using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
im=Makie.FileIO.load(joinpath(@__DIR__, "originals", "baroclinic_wave.png"))
W=1600;fs=8*W/387
set_theme!(fonts=stix, font=:regular, fontsize=fs)
fig=Figure(size=(W,1040),figure_padding=25)
names=["Latitude–\nlongitude","Tripolar","Rotated\nlatitude–longitude","Yin–Yang"]
for i in 1:4
    Label(fig[1,i],names[i];font=:regular)
    ax=Axis(fig[2,i];limits=(0,1,0,2),aspect=.5)
    xs=((i-1)*745+1):(i*745)
    image!(ax,(0,1),(0,2),permutedims(reverse(im[150:1630,xs],dims=1));interpolate=false)
    hidedecorations!(ax);hidespines!(ax)
end
Colorbar(fig[3,1:2];colormap=reverse(im[276:736,3047]),limits=(-4,4),ticks=-4:2:4,
    vertical=false,flipaxis=false,label="Relative vorticity\n(10⁻⁵ s⁻¹)",
    width=Relative(.85),height=16,labelsize=fs,ticklabelsize=fs)
Colorbar(fig[3,3:4];colormap=reverse(im[1049:1512,3047]),limits=(0,30),ticks=0:10:30,
    vertical=false,flipaxis=false,label="Surface temperature (°C)",
    width=Relative(.85),height=16,labelsize=fs,ticklabelsize=fs)
for i in 1:4; colsize!(fig.layout,i,Relative(.25)); end
colgap!(fig.layout,10);rowgap!(fig.layout,15)
save(joinpath(@__DIR__,"baroclinic_wave.png"),fig;px_per_unit=2)
