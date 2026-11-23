using Rsvg
const C=Rsvg.Cairo
const fc=Rsvg.Librsvg_jll.Pango_jll.Fontconfig_jll.libfontconfig
for f in readdir(joinpath(@__DIR__,"fonts");join=true)
 ccall((:FcConfigAppFontAddFile,fc),Cint,(Ptr{Cvoid},Cstring),C_NULL,f)
end
for name in ["cubed-C-grid","transpose-uniform"]
 src=joinpath(@__DIR__,"../../work/template2025",name*".pdf")
 svgfile=joinpath(@__DIR__,name*"-geometry.svg")
 xmlfile=joinpath(@__DIR__,name*"-text.html")
 run(`pdftocairo -svg $src $svgfile`)
 run(`pdftotext -bbox-layout $src $xmlfile`)
 svg=read(svgfile,String); xml=read(xmlfile,String)
 dims=match(r"<page width=\"([\d.]+)\" height=\"([\d.]+)\"",xml)
 W,H=parse.(Float64,dims.captures);fs=8W/387
 # Remove text glyph references only; all diagram paths and fills remain intact.
 svg=replace(svg,r"<use xlink:href=\"#glyph[^\"]*\"[^>]*/>"=>"")
 labels=String[]
 for line in eachmatch(r"<line[^>]*>(.*?)</line>"s,xml)
  words=collect(eachmatch(r"<word xMin=\"([\d.\-]+)\" yMin=\"([\d.\-]+)\" xMax=\"([\d.\-]+)\" yMax=\"([\d.\-]+)\">(.*?)</word>"s,line.captures[1]))
  isempty(words)&&continue
  x,y,x2,y2=parse.(Float64,words[1].captures[1:4]);t=words[1].captures[5]
  ismath=name=="cubed-C-grid" && t in ["u","v","w","T","x","y","z"]
  baseline=y+0.77*(y2-y)
  if ismath && length(words)>1
   sub=join([m.captures[5] for m in words[2:end]],"")
   text="$t<tspan font-size=\"70%\" baseline-shift=\"sub\">$sub</tspan>"
  else
   text=join([m.captures[5] for m in words]," ")
  end
  # Place prose as whole lines, preserving original left edge and baseline.
  push!(labels,"<text x=\"$x\" y=\"$baseline\" font-family=\"STIX Two Text\" font-size=\"$fs\" font-style=\"$(ismath ? "italic" : "normal")\">$text</text>")
 end
 if name=="transpose-uniform"
  empty!(labels)
  function txt(x,y,t)
   push!(labels,"<text x=\"$(x*W/1200)\" y=\"$(y*W/1200)\" text-anchor=\"middle\" font-family=\"STIX Two Text\" font-size=\"$fs\">$t</text>")
  end
  for (x,t) in [(225,"z"),(520,"y"),(810,"x")]
   txt(x,22,"FFT in $t");txt(x,235,"iFFT in $t")
  end
  for (x,y,a,b) in [(360,165,"z","y"),(650,165,"y","x"),(350,385,"y","z"),(650,385,"x","y")]
   txt(x,y,"transpose");txt(x,y+26,"$a to $b")
  end
  for (y,t) in [(70,"Solve Poisson"),(96,"equation in"),(122,"Fourier space")];txt(1090,y,t);end
  txt(25,137,"x");txt(65,137,"z");txt(87,174,"y")
 end
 svg=replace(svg,"</svg>"=>join(labels,"\n")*"</svg>")
 # Small padding avoids clipping the top FFT labels after font substitution.
 pad=fs*.35
 svg=replace(svg,"viewBox=\"0 0 $W $H\""=>"viewBox=\"0 $(-pad) $W $(H+pad)\"")
 write(joinpath(@__DIR__,name*"-stix.svg"),svg)
 handle=Rsvg.handle_new_from_data(svg)
 surface=C.CairoPDFSurface(joinpath(@__DIR__,name*".pdf"),387*72/72.27,(H+pad)/W*387*72/72.27)
 cr=C.CairoContext(surface); C.scale(cr,387*72/72.27/W,387*72/72.27/W)
 Rsvg.handle_render_cairo(cr,handle);C.finish(surface)
 println("Rendered ",name)
end
