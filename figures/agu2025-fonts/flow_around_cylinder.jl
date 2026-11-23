# flow_around_cylinder at manuscript font size. Same data/time/colormap as figures/visualize_flow_around_cylinder.jl
# (order-4 DNS job 6389 Re100 Ny512 and Re1000 Ny2048; LES ReInf Ny2048; t = 200; ζ ∈ ±4, :balance).
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans
using Oceananigans.Units: Time

d = get(ENV, "CYLINDER_DATA", joinpath(@__DIR__, "data", "cylinder117"))
files = [joinpath(d, "flow_around_cylinder_dns_order4_Re100_Ny512_6389_fields.jld2"),
         joinpath(d, "flow_around_cylinder_dns_order4_Re1000_Ny2048_6389_fields.jld2"),
         joinpath(d, "flow_around_cylinder_les_ReInf_Ny2048_fields.jld2")]
labels = [L"\mathrm{DNS}\ (Re = 100)", L"\mathrm{DNS}\ (Re = 1000)", L"\mathrm{LES}\ (Re \rightarrow \infty)"]

W = 600
set_paper_theme!(W)
fig = Figure(size = (W, 700))
axs = [Axis(fig[i, 1]; aspect = 3, xlabel = L"x", ylabel = L"y", xaxisposition = i == 1 ? :top : :bottom,
            xticks = 0:5:20, yticks = -2:2:2) for i in 1:3]
hidexdecorations!(axs[2]; grid = false)

for (i, f) in enumerate(files)
    ut = FieldTimeSeries(f, "u"); vt = FieldTimeSeries(f, "v")
    u = XFaceField(ut.grid); v = YFaceField(vt.grid)
    parent(u) .= parent(ut[Time(200.0)]); parent(v) .= parent(vt[Time(200.0)])
    ζ = compute!(Field(∂x(v) - ∂y(u)))
    @info "t=200" f extrema(interior(ζ))
    hm = heatmap!(axs[i], ζ; nan_color = :gray, colormap = :balance, colorrange = (-4, 4))
    xlims!(axs[i], -3, 21); ylims!(axs[i], -4, 4)
    text!(axs[i], 0.01, 0.95; align = (:left, :top), space = :relative, text = labels[i])
end
rowgap!(fig.layout, 25)
for r in 1:3
    rowsize!(fig.layout, r, Aspect(1, 1/3))
end
save_paper(fig, "flow_around_cylinder")
