# Shared configuration for the global ocean--sea ice simulations on a TripolarGrid:
# GLORYS initial conditions, ETOPO bathymetry, ERA5 atmosphere and radiation, JRA55 runoff.

using NumericalEarth
using Oceananigans
using Oceananigans.Units
using Oceananigans.Architectures: architecture
using Oceananigans.Advection: cell_advection_timescale
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.DistributedComputations: @root, all_reduce
using Oceananigans.Fields: ZeroField
using Oceananigans.Grids: λnode, φnode
using Oceananigans.TimeSteppers: AdaptiveVerticallyImplicitDiscretization
using ClimaSeaIce: IncrementalRemapping
using ClimaSeaIce.Rheologies: ElastoViscoPlasticRheology
using ClimaSeaIce.SeaIceDynamics: SplitExplicitSolver
using CUDA
using MPI: MPI
using CDSAPI           # loads the ERA5 download extension
using CopernicusMarine  # loads the GLORYS download extension
using Dates: Dates, Date, DateTime, Day, Millisecond
using Printf
using Statistics

const start_date = DateTime(2015, 1, 1)
const run_directory = get(ENV, "RUN_DIRECTORY", ".")

@inline function squared_angular_distance(i, j, grid, λ₀, φ₀)
  λ = λnode(i, j, 1, grid, Center(), Center(), Center())
  φ = φnode(i, j, 1, grid, Center(), Center(), Center())
  Δλ = mod(λ - λ₀ + 180, 360) - 180
  return (Δλ * cosd(φ₀))^2 + (φ - φ₀)^2
end

nearest_cell(grid, (λ₀, φ₀)) =
  argmin(((i, j),) -> squared_angular_distance(i, j, grid, λ₀, φ₀), Iterators.product(1:size(grid, 1), 1:size(grid, 2)))

"""
  connect_basins!(bottom_height, from, to; depth)

Ensure that the ocean cells nearest from = (λ, φ) and to belong to the same basin, meaning the same region of
wet cells connected through shared faces (diagonal contact carries no flow on a C grid). If they belong to different
basins, the cells along the path between them that needs the least total deepening are deepened to depth. The path
is searched within the index box spanned by the two cells, padded by its own size, so it stays local to the passage
and the result does not depend on resolution. Returns the number of deepened cells.
"""
function connect_basins!(bottom_height, from, to; depth)
  grid = bottom_height.grid
  z = view(interior(bottom_height), :, :, 1)

  i₁, j₁ = nearest_cell(grid, from)
  i₂, j₂ = nearest_cell(grid, to)

  basins = NumericalEarth.Bathymetry.ImageMorphology.label_components(z .< 0)
  basins[i₁, j₁] == basins[i₂, j₂] != 0 && return 0

  pad = max(2, abs(i₂ - i₁), abs(j₂ - j₁))
  is = max(1, min(i₁, i₂) - pad):min(size(grid, 1), max(i₁, i₂) + pad)
  js = max(1, min(j₁, j₂) - pad):min(size(grid, 2), max(j₁, j₂) + pad)
  window = view(z, is, js)

  # Least-deepening path by Bellman-Ford relaxation: the cost of entering a cell is the deepening it needs.
  deepening = @. max(0, window + depth)
  start = CartesianIndex(i₁ - first(is) + 1, j₁ - first(js) + 1)
  stop  = CartesianIndex(i₂ - first(is) + 1, j₂ - first(js) + 1)
  cost = fill(Inf, size(window))
  previous = fill(start, size(window))
  cost[start] = deepening[start]
  faces = (CartesianIndex(1, 0), CartesianIndex(-1, 0), CartesianIndex(0, 1), CartesianIndex(0, -1))

  relaxed = true
  while relaxed
      relaxed = false
      for c in CartesianIndices(cost), d in faces
          n = c + d
          checkbounds(Bool, cost, n) || continue
          if cost[c] + deepening[n] < cost[n]
              cost[n] = cost[c] + deepening[n]
              previous[n] = c
              relaxed = true
          end
      end
  end

  deepened = 0
  c = stop
  while true
      if deepening[c] > 0
          window[c] = -depth
          deepened += 1
      end
      c == start && break
      c = previous[c]
  end

  return deepened
end

"""
 fill_dead_ends!(bottom_height)

Raise every ocean column that is deeper than all but one of its four neighbors to the depth of its second-deepest
neighbor, until every cell has at least two open sides at every level, and return the number of raises. A dead-end
cell exchanges water through one side only, so shortwave radiation absorbed at the seafloor accumulates in it:
pits at the Amazon mouth heated to 37 ᵒC in 30 days, and one-cell inlets on Sumatra and in the Gulf of Martaban
to 35.8 ᵒC. A one-cell inlet fills in from its closed end; a one-cell channel keeps its two open ends.
"""
function fill_dead_ends!(bottom_height)
 zb = view(interior(bottom_height), :, :, 1)
 Nx, Ny = size(zb)
 filled = 0
 while true
     raised = 0
     for j in 2:Ny-1, i in 1:Nx
         deeper_x, shallower_x = minmax(zb[mod1(i - 1, Nx), j], zb[mod1(i + 1, Nx), j])
         deeper_y, shallower_y = minmax(zb[i, j - 1], zb[i, j + 1])
         second_deepest_neighbor = min(max(deeper_x, deeper_y), min(shallower_x, shallower_y))
         if zb[i, j] < second_deepest_neighbor
             zb[i, j] = second_deepest_neighbor
             raised += 1
         end
     end
     raised == 0 && return filled
     filled += raised
 end
end

"""
 global_bottom_height(Nx, Ny; halo, gibraltar_sill_depth = 280)

ETOPO2022 bottom height on the whole Nx × Ny tripolar grid, computed on the CPU, keeping only the world ocean.
Before minor basins are removed, the Mediterranean is connected to the Atlantic through the Strait of Gibraltar if
the regridded bathymetry has closed it (at 1/6ᵒ a single land cell does), carving a channel gibraltar_sill_depth
deep (the Camarinal Sill). Every rank of a distributed run builds the same field, so the regridding must already be
cached (download_data.jl does this).
"""
function global_bottom_height(Nx, Ny; halo, gibraltar_sill_depth = 280)
 grid = TripolarGrid(CPU(); size = (Nx, Ny, 1), halo, z = (-6000, 0))
 bottom_height = regrid_bathymetry(grid; minimum_depth = 10, interpolation_passes = 3, major_basins = Inf)

 gulf_of_cadiz = (-6.8, 35.9)
 alboran_sea = (-4.6, 36.0)
 deepened = connect_basins!(bottom_height, gulf_of_cadiz, alboran_sea; depth = gibraltar_sill_depth)
 deepened > 0 && @info "Opened the Strait of Gibraltar on the $Nx × $Ny grid by deepening $deepened cells"

 filled = fill_dead_ends!(bottom_height)
 @info "Filled the dead ends of the $Nx × $Ny grid ($filled raises)"
 NumericalEarth.Bathymetry.remove_minor_basins!(bottom_height, 1)

 return bottom_height
end

"""
 global_grid(arch; cells_per_degree, Nz = 100, depth = 6000)
 global_grid(arch; Nx, Ny, Nz = 100, depth = 6000)

Tripolar grid from 80°S to the north pole at 1/cells_per_degree degree resolution, or with Nx × Ny horizontal
cells, with Nz z⋆ levels (1.4 m at the surface, 320 m at 6000 m depth) and ETOPO2022 bathymetry
(see global_bottom_height (@ref)).
"""
function global_grid(arch; cells_per_degree = nothing, Nx = 360 * cells_per_degree, Ny = 170 * cells_per_degree,
                  Nz = 100, depth = 6000, halo = (7, 7, 4))
 z = ExponentialDiscretization(Nz, -depth, 0; scale = 1100, mutable = true)
 underlying_grid = TripolarGrid(arch; size = (Nx, Ny, Nz), halo, z)

 # set! partitions a global host array across the ranks of a distributed grid.
 bottom_height = Field{Center, Center, Nothing}(underlying_grid)
 set!(bottom_height, Array(interior(global_bottom_height(Nx, Ny; halo))))
 fill_halo_regions!(bottom_height)

 return ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom_height); active_cells_map = true)
end

"""
 ocean_sea_ice_model(grid; max_Δt, end_date, sea_ice_substeps = 120)

ERA5-forced ocean--sea ice model initialized from GLORYS at start_date and from rest.
The ocean uses the ocean_simulation defaults: WENOVectorInvariant momentum advection, WENO(order=7)
tracer advection (both vertically implicit where the vertical CFL exceeds 0.5) and CATKE vertical mixing only.
The barotropic substep count is sized for max_Δt, so any Δt ≤ max_Δt is stable.
"""
function ocean_sea_ice_model(grid; max_Δt, end_date, sea_ice_substeps = 120)
 arch = architecture(grid)

 land = @time "  JRA55 land" JRA55PrescribedLand(grid; dataset = MultiYearJRA55(), start_date, end_date)

 free_surface = NumericalEarth.Oceans.default_free_surface(grid; fixed_Δt = max_Δt)
 # The ocean_simulation default tracer scheme, except that near walls WENO falls back to first-order upwind
 # instead of second-order centered reconstruction. With centered fluxes on every open face, a bottom corner cell
 # has no damping: overflow cells in the Faroe Bank Channel cooled at 1.7 ᵒC/day to -12.7 ᵒC in 10 days.
 tracer_advection = WENO(order = 7, minimum_buffer_upwind_order = 1,
                         time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 0.5))
 ocean = @time "  ocean simulation" ocean_simulation(grid; free_surface, tracer_advection, river_routing = land.river_routing)

 # mEVP converges only if the substep count is at least the relaxation parameter.
 rheology = ElastoViscoPlasticRheology(max_relaxation_parameter = sea_ice_substeps)
 solver = SplitExplicitSolver(grid; substeps = sea_ice_substeps)
 dynamics = NumericalEarth.SeaIces.sea_ice_dynamics(grid, ocean; rheology, solver)
 # Incremental remapping transports ice volume and concentration together and requires forward Euler.
 # WENO reconstructs them separately, which piles thick ice into coastal cells while ℵ < 1.
 sea_ice = @time "  sea ice simulation" sea_ice_simulation(grid, ocean; advection = IncrementalRemapping(), timestepper = :ForwardEuler, dynamics)

 glorys = MetadataSet(:temperature, :salinity, :sea_ice_thickness, :sea_ice_concentration;
                      dataset = GLORYSDaily(), date = start_date)
 @time "  GLORYS initial condition" begin
     set!(ocean.model, glorys)
     set!(sea_ice.model, glorys)
 end

 # GLORYS marks ice-free ocean as missing rather than zero ice.
 # TODO: move into NumericalEarth's GLORYS sea ice loading.
 for field in (sea_ice.model.ice_thickness, sea_ice.model.ice_concentration)
     parent(field) .= ifelse.(isnan.(parent(field)), 0, parent(field))
 end

 atmosphere = @time "  ERA5 atmosphere" ERA5PrescribedAtmosphere(arch; start_date, end_date, time_indices_in_memory = 48,
                                       pressure = :mean_sea_level_pressure)
 ocean_surface = SurfaceRadiationProperties(albedo = LatitudeDependentAlbedo())
 radiation = @time "  ERA5 radiation" ERA5PrescribedRadiation(arch; start_date, end_date, ocean_surface, time_indices_in_memory = 48)

 # There are no ice-shelf cavities, so supercooling below the upper ocean comes only from numerical undershoots
 # (as at the bottom of steep topography), and must not turn into surface ice.
 return @time "  coupled model" OceanSeaIceModel(ocean, sea_ice; atmosphere, land, radiation, frazil_formation_depth = 50)
end

# Vertical advection is implicit where it would limit Δt, so only horizontal advection sets the time step.
horizontal_advection_timescale(model) =
 cell_advection_timescale(model.ocean.model.grid, (; model.ocean.model.velocities.u,
                                                     model.ocean.model.velocities.v,
                                                     w = ZeroField()))

"""
 global_simulation(model; name, Δt, max_Δt, stop_time, cfl = 0.5)

Coupled simulation with an adaptive time step, a progress message every 50 iterations, surface output (daily by default),
and a checkpoint every 5 days so that a later run with a longer stop_time picks up where this one ended.
"""
function global_simulation(model; name, Δt, max_Δt, stop_time, cfl = 0.5, checkpoint_interval = 5days,
                        surface_output_interval = 1day)
 directory = mkpath(joinpath(run_directory, name))
 # Checkpoints do not store Δt, so it is saved next to them and a pickup starts from it instead of ramping up again.
 # Without a saved Δt a pickup starts at max_Δt, which the wizard first corrects after 10 steps: from a 90-minute
 # cap that blew up runs whose CFL-limited Δt was 40 minutes. The iteration-0 checkpoint is the state at rest.
 picking_up = any(contains(r"^checkpoint.*_iteration[1-9]"), readdir(directory))
 Δt_path = joinpath(directory, "Δt")
 pickup_Δt = isfile(Δt_path) ? min(max_Δt, parse(Float64, read(Δt_path, String))) : max_Δt
 simulation = Simulation(model; Δt = picking_up ? pickup_Δt : Δt, stop_time)
 save_Δt(sim) = (!MPI.Initialized() || MPI.Comm_rank(MPI.COMM_WORLD) == 0) && write(Δt_path, string(sim.Δt))
 add_callback!(simulation, save_Δt, TimeInterval(checkpoint_interval))

 wizard = TimeStepWizard(; cfl, max_Δt, max_change = 1.05, cell_advection_timescale = horizontal_advection_timescale)
 add_callback!(simulation, wizard, IterationInterval(10))
 # On a distributed tripolar grid, reducing a two-dimensional field builds one more field on the fold rank than on the
 # others, after which halo exchanges no longer match across ranks. So progress reduces the interior array instead.
 ice_volume = Field(model.sea_ice.model.ice_thickness * model.sea_ice.model.ice_concentration)
 add_callback!(simulation, progress, IterationInterval(50); parameters = ice_volume)
 add_callback!(simulation, report_slow_step, IterationInterval(1))

 ocean = model.ocean
 sea_ice = model.sea_ice
 Nz = size(ocean.model.grid, 3)
 surface_outputs = merge(ocean.model.tracers, ocean.model.velocities)
 ocean.output_writers[:surface] = JLD2Writer(ocean.model, surface_outputs; dir = directory,
                                             filename = "ocean_surface", indices = (:, :, Nz),
                                             schedule = TimeInterval(surface_output_interval), array_type = Array{Float32},
                                             including = [:grid])

 ocean.output_writers[:free_surface] = JLD2Writer(ocean.model, (; η = ocean.model.free_surface.displacement);
                                                  dir = directory, filename = "ocean_free_surface",
                                                  schedule = TimeInterval(1day), array_type = Array{Float32})

 sea_ice_outputs = merge((; h = sea_ice.model.ice_thickness, ℵ = sea_ice.model.ice_concentration),
                         sea_ice.model.velocities)
 sea_ice.output_writers[:surface] = JLD2Writer(sea_ice.model, sea_ice_outputs; dir = directory,
                                               filename = "sea_ice", schedule = TimeInterval(surface_output_interval),
                                               array_type = Array{Float32})

 simulation.output_writers[:checkpointer] = Checkpointer(model; dir = directory, cleanup = true,
                                                         schedule = TimeInterval(checkpoint_interval))

 return simulation
end

const wall_clock = Ref(time_ns())
const step_clock = Ref(time_ns())

# A step takes about 1.6 s at 1/6ᵒ. Report the slow ones with their model time, to match them with forcing reloads and output.
function report_slow_step(sim)
 elapsed = 1e-9 * (time_ns() - step_clock[])
 step_clock[] = time_ns()
 # Not @root: it ends in an MPI barrier, and elapsed differs between ranks. Ranks just over 3 s waited in that
 # barrier while the rest went on to the next step's halo exchange, which hung 4-rank runs at iteration 10.
 root = !MPI.Initialized() || MPI.Comm_rank(MPI.COMM_WORLD) == 0
 elapsed > 3 && root && @info @sprintf("slow step: iter %d at %s took %.1f s", iteration(sim),
                                       start_date + Millisecond(round(Int, 1000 * time(sim))), elapsed)
 return nothing
end
const last_progress = Ref((iteration = 0, time = 0.0))

function progress(sim, ice_volume)
 ocean = sim.model.ocean.model
 u, v, w = ocean.velocities
 T = ocean.tracers.T
 e = ocean.tracers.e

 elapsed = 1e-9 * (time_ns() - wall_clock[])
 steps = iteration(sim) - last_progress[].iteration
 simulated = time(sim) - last_progress[].time
 sypd = simulated / elapsed / 365  # simulated days per wall-clock second / 365 = simulated years per day

 # The horizontal advective CFL that the time step wizard limits
 cfl = all_reduce(max, CFL(sim.Δt, horizontal_advection_timescale)(sim.model), architecture(ocean.grid))
 msg = @sprintf("%s (iter %d), Δt: %s, CFL: %.2f, wall/step: %s, SYPD: %.2f", Date(start_date + Millisecond(round(Int, 1000 * time(sim)))),
                iteration(sim), prettytime(sim.Δt), cfl, prettytime(elapsed / max(steps, 1)), sypd)
 msg *= @sprintf(", max|u|: (%.2f, %.2f, %.1e) m s⁻¹", maximum(abs, u), maximum(abs, v), maximum(abs, w))
 msg *= @sprintf(", extrema(T): (%.2f, %.2f) ᵒC, max(e): %.1e m² s⁻², max(hᵢℵ): %.2f m",
                 minimum(T), maximum(T), maximum(e), all_reduce(max, maximum(interior(compute!(ice_volume))), architecture(ice_volume)))
 CUDA.functional() && (msg *= @sprintf(", GPU memory: %.1f GiB", (CUDA.total_memory() - CUDA.free_memory()) / 2^30))

 @root @info msg
 flush(stderr)  # batch output is block-buffered, and a crash would discard it

 wall_clock[] = time_ns()
 last_progress[] = (iteration = iteration(sim), time = time(sim))

 return nothing
end
