# finite_volumes: identical to listings/finite_volumes.jl (analytic exp(x)·y regridded 1024² → 16² → 4²); the figure has
# no text, so only the canvas is tightened and exported at the printed width (PDF 396 bp + 600 dpi PNG).
include(joinpath(@__DIR__, "paper_theme.jl"))
using Oceananigans

topology = (Bounded, Bounded, Flat)
x = y = (0, 1)
fine_grid   = RectilinearGrid(size=(1024, 1024); x, y, topology)
medium_grid = RectilinearGrid(size=(16, 16); x, y, topology)
coarse_grid = RectilinearGrid(size=(4, 4); x, y, topology)
fine_grid_y   = RectilinearGrid(size=(medium_grid.Nx, fine_grid.Ny); x, y, topology)
medium_grid_y = RectilinearGrid(size=(coarse_grid.Nx, medium_grid.Ny); x, y, topology)

c_fine = CenterField(fine_grid); set!(c_fine, (x, y) -> exp(x) * y)
c_fine_y = CenterField(fine_grid_y); c_medium_y = CenterField(medium_grid_y)
c_medium = CenterField(medium_grid); c_coarse = CenterField(coarse_grid)
regrid!(c_fine_y, c_fine); regrid!(c_medium, c_fine_y); regrid!(c_medium_y, c_medium); regrid!(c_coarse, c_medium_y)

W = 900
set_paper_theme!(W)
fig = Figure(size=(W, 400))
axs = [Axis(fig[1, i], aspect=1) for i in 1:3]
colormap = :magma
colorrange = (minimum(c_fine), maximum(c_fine))
for (ax, c) in zip(axs, (c_fine, c_medium, c_coarse))
    heatmap!(ax, c; colorrange, colormap)
    hidedecorations!(ax)
end
rowsize!(fig.layout, 1, Aspect(1, 1.0))
save_paper(fig, "finite_volumes")
