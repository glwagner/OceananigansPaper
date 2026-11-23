# Existing published raster fields and in-panel times are preserved. Only axes
# and colorbar typography are redrawn; tick positions come from original axes.
using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
im=Makie.FileIO.load(joinpath(@__DIR__, "originals", "eady_vorticity.jpg"))
W=1600;fs=8*W/387
set_theme!(fonts=stix, font=:regular, fontsize=fs)
fig=Figure(size=(W,1700),figure_padding=30)
px=([241.5,780.5,1319.5,1858.5,2397.5].-216.5)./2204
py=(2582.5.-[2557.5,2019.5,1481.5,943.5,405.5])./2200
for (r,ys) in enumerate([383:2582,2663:4862]), (c,xs) in enumerate([217:2420,2505:4708])
    ax=Axis(fig[r+1,c];limits=(0,1,0,1),aspect=1,
       xticks=(px,["−2","−1","0","1","2"]),yticks=(py,["−2","−1","0","1","2"]),
       xlabel="x (km)",ylabel="y (km)",yaxisposition=c==1 ? :left : :right,
       xgridvisible=false,ygridvisible=false)
    r==1 && hidexdecorations!(ax)
    image!(ax,(0,1),(0,1),permutedims(reverse(im[ys,xs],dims=1));interpolate=false)
    lower = r==2 && c==1
    label=["4.6 days" "6 days"; "7.7 days" "20 days"][r,c]
    bx=lower ? .70 : .003; by=lower ? .003 : .925
    poly!(ax,Rect2f(bx,by,.297,.072);color=:white,strokewidth=0)
    text!(ax, lower ? .985 : .015, lower ? .015 : .985; text=label,fontsize=fs,align=lower ? (:right,:bottom) : (:left,:top))
end
Colorbar(fig[1,1:2];colormap=vec(im[284,436:4487]),limits=(-10,10),ticks=-10:5:10,
         vertical=false,flipaxis=true,label="Rossby number, ζ/f",width=Relative(.9),height=16,
         labelsize=fs,ticklabelsize=fs)
colgap!(fig.layout,55);rowgap!(fig.layout,15)
save(joinpath(@__DIR__,"eady_vorticity.png"),fig;px_per_unit=2)
