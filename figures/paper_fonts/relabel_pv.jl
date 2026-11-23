# Correct only the PV text label; preserve all original scientific pixels.
using CairoMakie
input = ARGS[1]
output = ARGS[2]
im = Makie.FileIO.load(input)
@assert size(im) == (3234, 3487)
rows, cols = 2130:3030, 3371:3487
fig = Figure(size=(length(cols), length(rows)), figure_padding=0, backgroundcolor=:white)
Label(fig[1, 1], "Temperature-based Ertel PV (K m⁻¹ s⁻¹)";
      rotation=pi/2, fontsize=38, font="DejaVu Sans", tellwidth=false, tellheight=false)
patchfile = joinpath(dirname(output), "label.png")
save(patchfile, fig; px_per_unit=1)
patch = Makie.FileIO.load(patchfile)
@assert size(patch) == (length(rows), length(cols))
corrected = copy(im)
corrected[rows, cols] .= patch
Makie.FileIO.save(output, corrected)
@assert corrected[1:2129, :] == im[1:2129, :]
@assert corrected[3031:end, :] == im[3031:end, :]
@assert corrected[:, 1:3370] == im[:, 1:3370]
println("Verified: all pixels outside text-only rectangle unchanged; size ", size(corrected))
