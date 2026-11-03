# Side-by-side: published eady_vorticity.jpg (left) vs regenerated PNG (right).
# Usage: julia --project=<paper> compare_eady.jl <published.jpg> <new.png> <out.png>
using CairoMakie
const load = CairoMakie.FileIO.load
pub, new, out = ARGS[1:3]
new_label = length(ARGS) ≥ 4 ? ARGS[4] : "Regenerated, N² = 1e-6"
fig = Figure(size=(2400, 1250))
for (j, (path, title)) in enumerate(((pub, "Published (eady_vorticity.jpg)"), (new, new_label)))
    img = rotr90(load(path))
    ax = Axis(fig[1, j]; aspect=DataAspect(), title, titlesize=28)
    hidedecorations!(ax); hidespines!(ax)
    image!(ax, img)
end
save(out, fig)
