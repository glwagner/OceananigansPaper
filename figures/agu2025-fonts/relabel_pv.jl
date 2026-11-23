# Correct only the PV text label; preserve all original scientific pixels.
using CairoMakie
include(joinpath(@__DIR__, "paper_theme.jl"))
input = ARGS[1]
output = ARGS[2]
im = Makie.FileIO.load(input)
@assert size(im) == (3234, 3487)
newwidth = 3717
canvas = fill(im[1,1], size(im,1), newwidth)
canvas[:,1:size(im,2)] .= im
canvas[2280:2850,3371:3487] .= im[1,1]
rows, cols = 2130:3234, 3488:newwidth
fig = Figure(size=(length(cols), length(rows)), figure_padding=0, backgroundcolor=:white)
Label(fig[1, 1], "Temperature-based Ertel PV\n(K m⁻¹ s⁻¹)";
      rotation=pi/2, fontsize=8*newwidth/387, font=stix.regular, tellwidth=false, tellheight=false)
patchfile = joinpath(dirname(output), "label.png")
save(patchfile, fig; px_per_unit=1)
patch = Makie.FileIO.load(patchfile)
@assert size(patch) == (length(rows), length(cols))
corrected = copy(canvas)
corrected[rows, cols] .= patch
Makie.FileIO.save(output, corrected)
@assert corrected[1:2129, 1:3487] == im[1:2129, :]

@assert corrected[:, 1:3370] == im[:, 1:3370]
@assert corrected[3031:end,1:3487] == im[3031:end,:]
println("Verified: all pixels outside text-only rectangle unchanged; size ", size(corrected))
