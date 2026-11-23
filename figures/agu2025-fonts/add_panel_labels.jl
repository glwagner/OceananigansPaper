using CairoMakie
include(joinpath(@__DIR__,"paper_theme.jl"))
for (input,output,kind) in [("../../work/final-format-review/first_example.png","first_example.png",:first),("flow_past_headland-final.png","flow_past_headland-panels.png",:head)]
 im=Makie.FileIO.load(joinpath(@__DIR__,input));W=1100;H=size(im,1)*W/size(im,2)
 fig=Figure(size=(W,H),figure_padding=0)
 ax=Axis(fig[1,1];limits=(0,W,0,H),yreversed=true);hidedecorations!(ax);hidespines!(ax)
 image!(ax,(0,W),(0,H),permutedims(im);interpolate=false)
 if kind==:first
  for (x,s,bg,fg) in [(18,"(a)",:white,:black),(578,"(b)",:black,:white)]
   poly!(ax,Rect2f(x,22,48,35);color=bg,strokewidth=0)
   text!(ax,x+5,27;text=s,font=stix.regular,fontsize=paper_fontsize(W),color=fg,align=(:left,:top))
  end
 else
  for (y,s) in [(20,"(a)"),(339,"(b)"),(658,"(c)")]
   text!(ax,24,y;text=s,font=stix.regular,fontsize=paper_fontsize(W),align=(:left,:top))
  end
 end
 save(joinpath(@__DIR__,output),fig;px_per_unit=3.4)
end
