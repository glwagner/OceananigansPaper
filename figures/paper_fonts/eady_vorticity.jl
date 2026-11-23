# eady_vorticity at manuscript font size. Same data/times/shifts/colours as figures/visualize_eady_vorticity.jl
# (eady117_u1e-2 run, panels 6, 8, 12, 20 d, ζ/f ∈ ±10, :balance). Arg 1: path of eady_les_1024_64_xyN.jld2.
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans
using Oceananigans.OutputReaders: OnDisk

ζt = FieldTimeSeries(ARGS[1], "ζ"; backend = OnDisk())

W = 800
set_paper_theme!(W)
fig = Figure(size=(W, 1000))
ticks = [0, 1, 2, 3, 4]
kw = (; aspect = 1, xlabel = L"x \ \mathrm{(km)}", ylabel = L"y \ \mathrm{(km)}",
        xticks = (1e3 .* ticks, string.(ticks)), yticks = (1e3 .* ticks, string.(ticks)))
axs = [Axis(fig[1, 1]; kw...), Axis(fig[1, 2]; kw..., yaxisposition = :right),
       Axis(fig[2, 1]; kw...), Axis(fig[2, 2]; kw..., yaxisposition = :right)]
hidexdecorations!(axs[1]); hidexdecorations!(axs[2])

function xyshift(f, dx = -160, dy = 460)
    interior(f) .= circshift(interior(f), (dx, dy, 0))
    return f
end
function centre_cyclone(f; b = 32)
    ζi = interior(f, :, :, 1)
    Nx, Ny = size(ζi)
    blocks = [sum(@view ζi[(i-1)*b+1:i*b, (j-1)*b+1:j*b]) for i in 1:Nx÷b, j in 1:Ny÷b]
    I = argmax(blocks)
    return xyshift(f, round(Int, Nx/2 - (I[1] - 1/2) * b), round(Int, Ny/2 - (I[2] - 1/2) * b))
end

panel_days = (6, 8, 12, 20)
nearest(d) = argmin(abs.(ζt.times .- d * 86400))
ns = nearest.(panel_days)
ζs = [xyshift(ζt[ns[1]]), xyshift(ζt[ns[2]]), centre_cyclone(ζt[ns[3]]), centre_cyclone(ζt[ns[4]])]
@info "panels" [prettytime(ζt.times[n]) for n in ns]

ζlims = (-1e-3, 1e-3)
local hm
for (ax, ζ) in zip(axs, ζs)
    global hm = heatmap!(ax, ζ, colorrange = ζlims, colormap = :balance)
end
normed = [-10, -5, 0, 5, 10]
Colorbar(fig[0, 1:2], hm; ticks = (1e-4 .* normed, string.(normed)), vertical = false,
         label = L"\mathrm{Rossby\ number},\ \zeta / f", width = Relative(0.9))

lab(d) = "$d days"
text!(axs[1], 0.02, 0.98; align = (:left, :top), space = :relative, text = lab(panel_days[1]))
text!(axs[2], 0.02, 0.98; align = (:left, :top), space = :relative, text = lab(panel_days[2]))
text!(axs[3], 0.98, 0.02; align = (:right, :bottom), space = :relative, text = lab(panel_days[3]))
text!(axs[4], 0.02, 0.98; align = (:left, :top), space = :relative, text = lab(panel_days[4]))
colgap!(fig.layout, 6); rowgap!(fig.layout, 6)
rowsize!(fig.layout, 1, Aspect(1, 1.0)); rowsize!(fig.layout, 2, Aspect(1, 1.0))
save_paper(fig, "eady_vorticity")
