# vertical_mixing_parameterizations.png (main.tex fig:parameterizations) from vertical_mixing_paper.jl output.
# Style follows Oceananigans-paper-tex/vertical_mixing_figure.jl, plus the LES reference (black) that the caption
# describes: horizontally averaged b, u, and an effective LES diffusivity κ = -⟨wb⟩ / ∂z⟨b⟩ (resolved flux only).
using Oceananigans, Oceananigans.Units, CairoMakie, Printf
out = get(ENV, "REGEN_OUT", "/shared/greg_aeolus_earth/ocepaper-runs/figures/out")
names = ["catke", "k_epsilon", "pacanowski_philander"]
labels = ["CATKE", "k-ε", "Pacanowski–Philander"]
colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
styles = [:solid, :dash, :dashdot]
col = Dict(nm => (b=FieldTimeSeries("$nm.jld2", "b"), u=FieldTimeSeries("$nm.jld2", "u"), κ=FieldTimeSeries("$nm.jld2", "κ")) for nm in names)
les = (b=FieldTimeSeries("les.jld2", "b"), u=FieldTimeSeries("les.jld2", "u"), wb=FieldTimeSeries("les.jld2", "wb"))
t = les.b.times
for nm in names; @assert length(col[nm].b.times) == length(t); end
prof(f) = vec(interior(f, 1, 1, :))
function les_κ(n)
    B = prof(les.b[n]); zc = znodes(les.b); wb = prof(les.wb[n]); zf = znodes(les.wb)
    ∂zB = [k == 1 || k == length(zf) ? NaN : (B[k] - B[k-1]) / (zc[k] - zc[k-1]) for k in eachindex(zf)]
    κ = @. -wb / ∂zB
    return [isfinite(k) && k > 0 ? k : NaN for k in κ], zf
end

set_theme!(Theme(fontsize = 14, linewidth = 2.5))
fig = Figure(size = (900, 380), figure_padding = (10, 20, 10, 10))
n = Observable(length(t))
# Buoyancy in units of 10⁻³ m s⁻² so the tick labels (four of them) do not overlap
ax1 = Axis(fig[1, 1], xlabel = "Buoyancy (10⁻³ m s⁻²)", ylabel = "z (m)", title = "(a) Buoyancy",
           xticks = [-2.0, -1.5, -1.0, -0.5])
ax2 = Axis(fig[1, 2], xlabel = "u (m s⁻¹)", ylabel = "z (m)", title = "(b) Zonal velocity")
ax3 = Axis(fig[1, 3], xlabel = "κ (m² s⁻¹)", ylabel = "z (m)", title = "(c) Tracer diffusivity", xscale = log10)
xlims!(ax3, 1e-6, 1)
zc_les = znodes(les.b)
ls = lines!(ax1, @lift(1e3 .* prof(les.b[$n])), zc_les; color=:black, label="LES")
lines!(ax2, @lift(prof(les.u[$n])), zc_les; color=:black)
lines!(ax3, @lift(les_κ($n)[1]), les_κ(1)[2]; color=:black)
handles = Any[ls]
for (nm, c, s) in zip(names, colors, styles)
    d = col[nm]; zc = znodes(d.b); zf = znodes(d.κ)
    push!(handles, lines!(ax1, @lift(1e3 .* prof(d.b[$n])), zc; color=c, linestyle=s))
    lines!(ax2, @lift(prof(d.u[$n])), zc; color=c, linestyle=s)
    lines!(ax3, @lift(max.(prof(d.κ[$n]), 1e-7)), zf; color=c, linestyle=s)
end
Legend(fig[2, :], handles, ["LES (128³, WENO(9))"; labels], orientation = :horizontal, framevisible = false, tellwidth = false)
rowsize!(fig.layout, 2, Auto(0.12)); rowgap!(fig.layout, 8)
@info "final time (days)" t[end] / day
for nm in names; @info nm extrema(prof(col[nm].b[end])) extrema(prof(col[nm].u[end])) extrema(prof(col[nm].κ[end])); end
@info "LES" extrema(prof(les.b[end])) extrema(prof(les.u[end]))
save(joinpath(out, "vertical_mixing_parameterizations.png"), fig, px_per_unit = 4)
supt = Label(fig[0, :], @lift(@sprintf("t = %.2f days", t[$n] / day)), tellwidth=false)
record(fig, joinpath(out, "vertical_mixing_parameterizations.mp4"), 1:length(t), framerate=24) do nn
    n[] = nn
end
