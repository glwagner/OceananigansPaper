# Paper listing (main.tex list:clima-ocean), condensed from the run shown in the global figure:
# GlobalKiloMischief twelfth_degree.jl + setup.jl at 0dce119 on DeltaAI, Slurm 3435721,
# `mpiexec -n 4 julia --project twelfth_degree.jl 120 10` (4 GH200, one node). Package versions of that run:
# Oceananigans 0.113.6 + PR #6208 (66e3dda), NumericalEarth 0.8.2 branch glw/global-kilo-mischief (3a1ee30),
# ClimaSeaIce 0.5.11, Julia 1.12.7. Omitted here: the bathymetry clean-up helpers (open Gibraltar, fill dead ends,
# remove minor basins), progress/slow-step callbacks, Δt save for pickup, and output writers
# (6-hourly surface ocean + sea ice, daily η, 5-day checkpoints). The full scripts are in figures/global_twelfth/.

using NumericalEarth, Oceananigans, Oceananigans.Units, ClimaSeaIce
using Oceananigans.DistributedComputations: NCCLDistributed
using Dates

arch = NCCLDistributed(GPU(); partition = Partition(1, 4)) # 4 GPUs, NCCL halo exchange
Nx, Ny, Nz = 4320, 2040, 100 # 1/12th degree, 80°S to the north poles
z = ExponentialDiscretization(Nz, -6000, 0; scale=1100, mutable=true) # z⋆
underlying_grid = TripolarGrid(arch; size=(Nx, Ny, Nz), halo=(7, 7, 4), z)
bottom_height = regrid_bathymetry(underlying_grid; minimum_depth=10, interpolation_passes=3)
grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom_height);
                            active_cells_map = true)

start_date, end_date = DateTime(2015, 1, 1), DateTime(2015, 5, 2)
max_Δt = 10minutes
free_surface = NumericalEarth.Oceans.default_free_surface(grid; fixed_Δt=max_Δt)
tracer_advection = WENO(order=7, minimum_buffer_upwind_order=1)
ocean = ocean_simulation(grid; free_surface, tracer_advection) # WENOVectorInvariant, CATKE

dynamics = NumericalEarth.SeaIces.sea_ice_dynamics(grid, ocean;
    rheology = ElastoViscoPlasticRheology(max_relaxation_parameter=120),
    solver = SplitExplicitSolver(grid; substeps=120))
sea_ice = sea_ice_simulation(grid, ocean; dynamics,
                             advection=IncrementalRemapping(), timestepper=:ForwardEuler)

glorys = MetadataSet(:temperature, :salinity, :sea_ice_thickness, :sea_ice_concentration;
                     dataset=GLORYSDaily(), date=start_date)
set!(ocean.model, glorys)
set!(sea_ice.model, glorys)

atmosphere = ERA5PrescribedAtmosphere(arch; start_date, end_date)
radiation  = ERA5PrescribedRadiation(arch; start_date, end_date)
land = JRA55PrescribedLand(grid; dataset=MultiYearJRA55(), start_date, end_date) # runoff
coupled_model = OceanSeaIceModel(ocean, sea_ice; atmosphere, radiation, land)

simulation = Simulation(coupled_model; Δt=30, stop_time=120days)
conjure_time_step_wizard!(simulation; cfl=0.5, max_Δt, max_change=1.05) # horizontal CFL
run!(simulation)
