using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
im=Makie.FileIO.load(joinpath(@__DIR__, "..", "typography-2026-11-15", "remote", "flow_around_cylinder.png"))
# Pixel-exact panel interiors bounded by black plot spines. Preserve in-panel labels.
black(c)=c.r<.1 && c.g<.1 && c.b<.1
xs=findall(black,im[330,:]); left=first(xs); right=last(xs)
@info "panel borders" left right
W=1600; set_paper_theme!(W)
fig=Figure(size=(W,1800))
for (i,ys) in enumerate((333:1268,1411:2346,2489:3424))
 ax=Axis(fig[i,1]; limits=(-3,21,-4,4), aspect=3, xlabel=L"x",ylabel=L"y",xticks=0:5:20,yticks=-2:2:2,xaxisposition=i==1 ? :top : :bottom,xgridvisible=false,ygridvisible=false)
 image!(ax,(-3,21),(-4,4),permutedims(reverse(im[ys,left+4:right-4],dims=1));interpolate=false)
 # A bounded annotation box replaces the old text without inventing field values.
 poly!(ax, Rect2f(-2.98,2.65,7.5,1.3); color=im[ys.start+10,left+10], strokewidth=0)
 text!(ax,-2.75,3.7;text=[L"\mathrm{DNS}\ (Re=100)", L"\mathrm{DNS}\ (Re=1000)", L"\mathrm{LES}\ (Re\to\infty)"][i],align=(:left,:top),fontsize=paper_fontsize(W))
 i==2 && hidexdecorations!(ax)
 rowsize!(fig.layout,i,Aspect(1,1/3))
end
save_paper(fig,joinpath(@__DIR__,"flow_around_cylinder"))
