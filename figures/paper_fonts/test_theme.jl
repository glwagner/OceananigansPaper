include(joinpath(@__DIR__, "paper_theme.jl"))
W = 800
set_paper_theme!(W)
fig = Figure(size = (W, 800))
ax = Axis(fig[1, 1]; xlabel = L"x / L", ylabel = "Depth (m)", aspect = 2)
heatmap!(ax, rand(20, 10))
Colorbar(fig[1, 2]; label = L"\zeta / f", limits = (-1, 1))
r = save_paper(fig, "test_theme")
println(r)
