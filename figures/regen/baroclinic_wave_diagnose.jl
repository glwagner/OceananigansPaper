# Diagnose the near-global baroclinic wave blow-up: which field diverges first, where, and when.
# Same model as regen/baroclinic_wave_paper.jl (paper configuration), with a fixed random seed.
# Every CHECK iterations: device reductions of |u|, |v|, |w|, |η|, T range, S range. At the first sign of
# trouble (non-finite, S < S_ALARM, T outside [T_LO, T_HI], |u| or |v| > U_ALARM), report the location and
# neighbourhood of every offending field and stop.
#   julia --project regen/baroclinic_wave_diagnose.jl lat_lon|tripolar|rotated_lat_lon
using Oceananigans
using Oceananigans.OrthogonalSphericalShellGrids: RotatedLatitudeLongitudeGrid
using Oceananigans.Units
using Oceananigans.Grids: λnode, φnode
using Oceananigans.Architectures: on_architecture
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using Printf, Random
using CUDA

grid_type = ARGS[1]
seed = parse(Int, get(ENV, "SEED", "1234"))
Random.seed!(seed)
Δt = parse(Float64, get(ENV, "BAROCLINIC_DT", "120"))
stop_time = parse(Float64, get(ENV, "STOP_DAYS", "180")) * days
check = parse(Int, get(ENV, "CHECK", "20"))
U_alarm = parse(Float64, get(ENV, "U_ALARM", "20"))
W_alarm = parse(Float64, get(ENV, "W_ALARM", "Inf"))
S_alarm = parse(Float64, get(ENV, "S_ALARM", "20"))
T_lo, T_hi = parse(Float64, get(ENV, "T_LO", "-5")), parse(Float64, get(ENV, "T_HI", "36"))

arch = get(ENV, "ARCH", "GPU") == "CPU" ? CPU() : GPU()
Nx, Ny, Nz = 1440, 680, 10
H = 3000
halo = (7, 7, 7)
φmax = parse(Float64, get(ENV, "LAT_MAX", "85"))
latitude = (-φmax, φmax)
longitude = (0, 360)
z = (-H, 0)
size = (Nx, Ny, Nz)

grid = if grid_type == "lat_lon"
    LatitudeLongitudeGrid(arch; size, halo, latitude, longitude, z)
elseif grid_type == "rotated_lat_lon"
    RotatedLatitudeLongitudeGrid(arch; size, halo, latitude, longitude, z, north_pole=(70, 55))
elseif grid_type == "tripolar"
    dφ, dλ = 4, 8
    λ₀, φ₀ = 70, 55
    # TripolarGrid longitudes run past 360° (the pole at λ₀ = 70° also appears as 430°), so the longitude difference
    # must be wrapped. The paper listing's (λ - λ₀)^2 leaves the pole at λ = 430° uncovered: a wet 116 m × 184 m
    # cell there blows up in the first step at Δt = 2 min. With wrapping, the minimum wet spacing is 4.8 km.
    wrap(Δλ) = get(ENV, "WRAP_ISLES", "1") == "1" ? mod(Δλ + 180, 360) - 180 : Δλ
    cylinder(λ, φ) = (wrap(λ - λ₀)^2 / 2dλ^2 + (φ - φ₀)^2 / 2dφ^2) < 1
    cylindrical_isles(λ, φ) = H * (cylinder(λ, φ) + cylinder(λ - 180, φ) - 1)
    underlying_grid = TripolarGrid(arch; size, halo, z)
    get(ENV, "ISLANDS", "1") == "1" ? ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(cylindrical_isles)) :
                                      underlying_grid
else
    error("Unsupported grid_type $grid_type")
end

# The paper listing has no closure, so nothing removes static instability: a hydrostatic model cannot overturn,
# and an unstable column grows fastest at the grid scale. CLOSURE=convadj adds convective adjustment.
closures = []
get(ENV, "CLOSURE", "none") == "convadj" &&
    push!(closures, ConvectiveAdjustmentVerticalDiffusivity(convective_κz = parse(Float64, get(ENV, "CONV_KZ", "1"))))
# HBIH = horizontal biharmonic viscosity damping timescale in days (ν = Az²/τ), off by default
if haskey(ENV, "HBIH")
    τ = parse(Float64, ENV["HBIH"]) * days
    @inline νbih(i, j, k, grid, clock, fields, τ) = Oceananigans.Operators.Azᶜᶜᶜ(i, j, k, grid)^2 / τ
    push!(closures, HorizontalScalarBiharmonicDiffusivity(ν = νbih, discrete_form = true, parameters = τ))
end
closure = isempty(closures) ? nothing : length(closures) == 1 ? only(closures) : Tuple(closures)

momentum_advection = get(ENV, "MOM_ADV", "weno9") == "weno9" ? WENOVectorInvariant(order=9) :
                     get(ENV, "MOM_ADV", "weno9") == "weno5" ? WENOVectorInvariant(order=5) :
                     VectorInvariant()
timestepper = Symbol(get(ENV, "TIMESTEPPER", "QuasiAdamsBashforth2"))

model = HydrostaticFreeSurfaceModel(grid; coriolis = HydrostaticSphericalCoriolis(), closure, timestepper,
                                    free_surface = SplitExplicitFreeSurface(grid, substeps=parse(Int, get(ENV, "SUBSTEPS", "60"))),
                                    buoyancy = SeawaterBuoyancy(equation_of_state =
                                        get(ENV, "EOS", "teos10") == "linear" ? LinearEquationOfState() : TEOS10EquationOfState()),
                                    tracers = (:T, :S),
                                    momentum_advection,
                                    tracer_advection = WENO(order=7))

@info "grid_type=$grid_type seed=$seed Δt=$Δt latitude=$latitude closure=$(summary(closure))" model.timestepper momentum_advection

# The paper listing adds rand() (amplitude 1 °C and 1 psu, independent in every cell). That grid-scale density
# noise drives pressure gradients ∝ 1/Δx, which are largest where Δx is smallest (the ±85° walls of the lat-lon
# grid): |u| = 0.85 m/s and |w| = 0.29 m/s there after 10 steps. NOISE_T / NOISE_S set the amplitudes.
noise_T = parse(Float64, get(ENV, "NOISE_T", "1"))
noise_S = parse(Float64, get(ENV, "NOISE_S", "1"))
Tᵢ(λ, φ, z) = 30 * (1 - tanh((abs(φ) - 45) / 8)) / 2 + noise_T * rand()
Sᵢ(λ, φ, z) = 28 - 5e-3 * z + noise_S * rand()
set!(model, T=Tᵢ, S=Sᵢ)

u, v, w = model.velocities
η = model.free_surface.displacement
T, S = model.tracers.T, model.tracers.S

function where_is(f, op)
    a = Array(interior(f))
    bad = findfirst(x -> !isfinite(x), a)
    isnothing(bad) || return (:nonfinite, Tuple(bad), NaN)
    val, idx = op(a)
    return (:value, Tuple(idx), val)
end

cpu_grid = on_architecture(CPU(), grid)

function report_locations(sim)
    for (name, f, op) in ((:u, u, a -> findmax(abs, a)), (:v, v, a -> findmax(abs, a)), (:w, w, a -> findmax(abs, a)),
                          (:η, η, a -> findmax(abs, a)), (:Tmax, T, findmax), (:Tmin, T, findmin), (:Smin, S, findmin), (:Smax, S, findmax))
        kind, idx, val = where_is(f, op)
        i, j, k = idx
        λ = λnode(i, j, k, cpu_grid, Center(), Center(), Center())
        φ = φnode(i, j, k, cpu_grid, Center(), Center(), Center())
        @info @sprintf("  %-5s %-9s %.4e at (i,j,k)=%s  (λ, φ) ≈ (%.2f, %.2f)", name, kind, val, string(idx), λ, φ)
    end
end

first_alarm = Ref(true)
log_every = parse(Int, get(ENV, "LOG_EVERY", "2000"))

function monitor(sim)
    um, vm, wm, ηm = maximum(abs, u), maximum(abs, v), maximum(abs, w), maximum(abs, η)
    Tlo, Thi, Slo, Shi = minimum(T), maximum(T), minimum(S), maximum(S)
    vals = (um, vm, wm, ηm, Tlo, Thi, Slo, Shi)
    alarm = !all(isfinite, vals) || um > U_alarm || vm > U_alarm || wm > W_alarm || Slo < S_alarm || Tlo < T_lo || Thi > T_hi
    n = iteration(sim)
    if alarm || n % log_every == 0
        # max|w| in the three rows next to each y-boundary vs the rest of the domain
        wi = interior(w)
        w_wall = max(maximum(abs, view(wi, :, 1:3, :)), maximum(abs, view(wi, :, Ny-2:Ny, :)))
        w_int  = maximum(abs, view(wi, :, 4:Ny-3, :))
        @info @sprintf("iter %7d t=%8.3f d  |u|=%.3e |v|=%.3e |w|=%.3e (wall rows %.3e, interior %.3e) |η|=%.3e  T∈[%.3f, %.3f]  S∈[%.3f, %.3f]%s",
                       n, time(sim) / days, um, vm, wm, w_wall, w_int, ηm, Tlo, Thi, Slo, Shi, alarm ? "  <-- ALARM" : "")
    end
    if alarm && first_alarm[]
        first_alarm[] = false
        report_locations(sim)
        sim.running = false
    end
end

simulation = Simulation(model; Δt, stop_time)
add_callback!(simulation, monitor, IterationInterval(check))
run!(simulation)
@info "stopped at t = $(time(simulation) / days) days, iteration $(iteration(simulation))"
