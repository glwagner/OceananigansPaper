# Retain existing plotted curves and gridlines as raster panels. Axis positions
# are read from original pixel gridlines; no profile data are inferred.
using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
im=Makie.FileIO.load(joinpath(@__DIR__, "originals", "vertical_mixing_parameterizations.png"))
# Replace only panel-letter boxes in empty regions. Copy adjacent blank/gridline
# pixels row-by-row, preserving the horizontal gridline beneath each letter.
for (cols, ref) in [(340:420,500),(1555:1645,1700),(2775:2865,2900)]
    for y in 92:175, x in cols
        im[y,x]=im[y,ref]
    end
end
W=1600; fs=8*W/387
set_theme!(fonts=stix, font=:regular, fontsize=fs)
fig=Figure(size=(W,800),figure_padding=(25,50,25,25))
xs=[315:1457,1527:2674,2743:3886]; ys=62:998
xpix=[[352.5,736.5,1120.5],[1881.5,2256.5,2631.5],[3093.5,3465.0,3836.5]]
xtxt=[["−2.0","−1.5","−1.0"],["0.0","0.1","0.2"],[L"10^{-5}",L"10^{-2.5}",L"10^0"]]
xlab=["Buoyancy\n(10⁻³ m s⁻²)","Zonal velocity\n(m s⁻¹)","Tracer diffusivity\n(m² s⁻¹)"]
ypos=[(998.5-r)/937 for r in [961.5,746.5,532.5,318.5,103.5]]
for i in 1:3
    pos=[(x-(first(xs[i])-.5))/length(xs[i]) for x in xpix[i]]
    ax=Axis(fig[1,i];limits=(0,1,0,1),xticks=(pos,xtxt[i]),
       yticks=(ypos,["−200","−150","−100","−50","0"]),
       xlabel=xlab[i],ylabel=i==1 ? "z (m)" : "",xgridvisible=false,ygridvisible=false)
    i>1 && hideydecorations!(ax)
    hidespines!(ax,:t,:r)
    image!(ax,(0,1),(0,1),permutedims(reverse(im[ys,xs[i]],dims=1));interpolate=false)
    text!(ax,.03,.97;text=["(a)","(b)","(c)"][i],space=:relative,align=(:left,:top))
end
colors=[:gray68,"#8ab1d0","#ffbd6e","#7fba9f"]
Legend(fig[2,1:3],[LineElement(color=c,linewidth=5) for c in colors],
       ["LES","CATKE","k-ε","Pacanowski–Philander"];orientation=:horizontal,framevisible=false,
       tellwidth=false)
colgap!(fig.layout,30);rowgap!(fig.layout,20)
save(joinpath(@__DIR__,"vertical_mixing_parameterizations.png"),fig;px_per_unit=2)
