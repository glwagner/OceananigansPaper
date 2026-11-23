# Paper listing (main.tex list:clima-ocean): the exact physics of the run in the 1/12ᵒ figure, DeltaAI job 3435721.
# Condensed from GlobalKiloMischief setup.jl at 0dce119 (figures/global_twelfth/setup_0dce119_transcribed.jl) and
# `mpiexec -n 4 julia --project twelfth_degree.jl 120 10` (max_Δt = 10 min; cfl = 0.5 is the setup.jl default).
# API: Oceananigans 0.113.6 + #6208, NumericalEarth 0.8.2 (glw/global-kilo-mischief 3a1ee30), ClimaSeaIce 0.5.11.
# It does not run as written on v0.117 (see figures/global_twelfth/LISTING_PROVENANCE.md).
# Omitted, and these DO affect the simulation: bathymetry editing (open Gibraltar to 280 m, fill dead ends, keep
# the world ocean only), which changes the geometry, and replacing missing (NaN) GLORYS ice with zero, which changes
# the initial state. Also omitted: progress and slow-step callbacks, the Δt file for pickup, and output writers.

using NumericalEarth, Oceananigans, Oceananigans.Units, ClimaSeaIce
using Oceananigans.TimeSteppers: AdaptiveVerticallyImplicitDiscretization
using Oceananigans.Advection: cell_advection_timescale
using Oceananigans.Fields: ZeroField
using ClimaSeaIce: IncrementalRemapping
using ClimaSeaIce.Rheologies: ElastoViscoPlasticRheology
using ClimaSeaIce.SeaIceDynamics: SplitExplicitSolver
using Oceananigans.DistributedComputations: NCCLDistributed
using NCCL, MPI, Dates

arch = NCCLDistributed(GPU(); partition = Partition(1, 4)) # 4 GH200, NCCL halo exchange
Nx, Ny, Nz = 4320, 2040, 100                               # 1/12ᵒ, 80ᵒS to the north poles
z = ExponentialDiscretization(Nz, -6000, 0; scale=1100, mutable=true) # z⋆
underlying_grid = TripolarGrid(arch; size=(Nx, Ny, Nz), halo=(7, 7, 4), z)
bottom_height = regrid_bathymetry(underlying_grid; minimum_depth=10, interpolation_passes=3) # ETOPO2022
grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom_height); active_cells_map=true)

start_date, end_date = DateTime(2015, 1, 1), DateTime(2015, 5, 2)
max_Δt = 10minutes
land = JRA55PrescribedLand(grid; dataset=MultiYearJRA55(), start_date, end_date) # runoff

free_surface = NumericalEarth.Oceans.default_free_surface(grid; fixed_Δt=max_Δt)
tracer_advection = WENO(order=7, minimum_buffer_upwind_order=1,
                        time_discretization=AdaptiveVerticallyImplicitDiscretization(cfl=0.5))
ocean = ocean_simulation(grid; free_surface, tracer_advection,      # WENOVectorInvariant momentum, CATKE
                         river_routing=land.river_routing)

dynamics = NumericalEarth.SeaIces.sea_ice_dynamics(grid, ocean;
    rheology = ElastoViscoPlasticRheology(max_relaxation_parameter=120),
    solver = SplitExplicitSolver(grid; substeps=120))
sea_ice = sea_ice_simulation(grid, ocean; dynamics,
                             advection=IncrementalRemapping(), timestepper=:ForwardEuler)

glorys = MetadataSet(:temperature, :salinity, :sea_ice_thickness, :sea_ice_concentration;
                     dataset=GLORYSDaily(), date=start_date)
set!(ocean.model, glorys)   # the ocean starts at rest
set!(sea_ice.model, glorys)

atmosphere = ERA5PrescribedAtmosphere(arch; start_date, end_date, pressure=:mean_sea_level_pressure)
ocean_surface = SurfaceRadiationProperties(albedo=LatitudeDependentAlbedo())
radiation = ERA5PrescribedRadiation(arch; start_date, end_date, ocean_surface)
coupled_model = OceanSeaIceModel(ocean, sea_ice; atmosphere, land, radiation, frazil_formation_depth=50)

simulation = Simulation(coupled_model; Δt=30, stop_time=120days)
# Vertical advection is implicit where needed, so only horizontal advection limits Δt.
horizontal_timescale(model) = cell_advection_timescale(model.ocean.model.grid,
    (; model.ocean.model.velocities.u, model.ocean.model.velocities.v, w=ZeroField()))
wizard = TimeStepWizard(; cfl=0.5, max_Δt, max_change=1.05, cell_advection_timescale=horizontal_timescale)
add_callback!(simulation, wizard, IterationInterval(10))
run!(simulation)
