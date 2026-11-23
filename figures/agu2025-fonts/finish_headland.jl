using CairoMakie
include(joinpath(@__DIR__,"paper_theme.jl"))
im=Makie.FileIO.load(joinpath(@__DIR__,"flow_past_headland.png"))
W=1100; H=size(im,1)*W/size(im,2);fs=paper_fontsize(W)
fig=Figure(size=(W,H),figure_padding=0);set_theme!(fonts=stix)
ax=Axis(fig[1,1];limits=(0,W,0,H),yreversed=true);hidedecorations!(ax);hidespines!(ax)
# Protect the complete projected plotting regions, including data and grid lines.
polygons=[[(66.,120.),(590.,29.),(808.,86.),(808.,124.),(211.,299.)],
          [(66.,440.),(590.,348.),(808.,406.),(808.,444.),(211.,618.)],
          [(66.,760.),(590.,668.),(808.,725.),(808.,764.),(211.,937.)]]
function inside(x,y,p)
 c=false;j=length(p)
 for i in eachindex(p)
  xi,yi=p[i];xj,yj=p[j]
  if ((yi>y)!=(yj>y)) && x<(xj-xi)*(y-yi)/(yj-yi)+xi;c=!c;end
  j=i
 end
 c
end
function mask(x,y,w,h)
 for r in max(1,floor(Int,y/H*size(im,1))):min(size(im,1),ceil(Int,(y+h)/H*size(im,1))), c in max(1,floor(Int,x/W*size(im,2))):min(size(im,2),ceil(Int,(x+w)/W*size(im,2)))
  px=c/size(im,2)*W;py=r/size(im,1)*H
  any(p->inside(px,py,p),polygons) || (im[r,c]=Makie.RGBf(1,1,1))
 end
end
labels=[]

label(x,y,t;rot=0,align=(:center,:center))=push!(labels,(x,y,t,rot,align))
# Text-only rectangles outside the rendered 3D data, in preview coordinates.
for dy in (0,319,638)
 for (x,y,w,h) in [(0,112,62,50),(27,165,40,18),(56,190,39,18),(104,220,24,20),(130,253,35,21),(164,297,44,20),(90,245,40,35),(492,237,54,27),(463,222,27,23),(304,269,43,23),(595,181,61,24),(707,150,58,22),(801,124,44,22)]
  mask(x,y+dy,w,h)
 end
 label(32,92+dy,"z (m)")
 for (x,y,t) in [(55,124,"0"),(55,141,"−100"),(55,158,"−200")]
  # Stagger labels slightly to allow full-size type alongside closely spaced ticks.
  label(x,y+dy,t;align=(:right,:center))
 end
 for (x,y,t) in [(42,178,"−1000"),(72,204,"−500"),(113,234,"0"),(147,270,"500"),(183,309,"1000"),(324,286,"1000"),(479,239,"0"),(625,200,"−1000"),(735,169,"−2000"),(825,140,"−3000")]
  label(x,y+dy,t)
 end
 label(87,280+dy,"y (m)";rot=-pi/4)
 label(522,259+dy,"x (m)";rot=pi/10)
end
# Retain original color strips exactly; replace the ticks and labels to their right.
mask(942,0,158,H)
for (ys,vals,title) in [([34,78,122,167,211],["0.2","0.1","0","−0.1","−0.2"],"x-velocity (m s⁻¹)"),([331,399,468,537],["12","11","10","9"],"Temperature (°C)"),([650,761,872],["5×10⁻⁸","0","−5×10⁻⁸"],"Temperature-based Ertel PV\n(K m⁻¹ s⁻¹)")]
 for (y,t) in zip(ys,vals);label(948,y,t;align=(:left,:center));end
 label(1063,(first(ys)+last(ys))/2,title;rot=pi/2)
end
image!(ax,(0,W),(0,H),permutedims(im);interpolate=false)
for (x,y,t,rot,align) in labels
 text!(ax,x,y;text=t,font=stix.regular,fontsize=fs,rotation=rot,align)
end
colgap!(fig.layout,0);rowgap!(fig.layout,0)
save(joinpath(@__DIR__,"flow_past_headland-final.png"),fig;px_per_unit=3.4)
