# Provenance of the 1/12ᵒ listing (2026-11-13)

`listings/global_ocean_sea_ice_twelfth_3435721.jl` is the **trustworthy** listing. It condenses the setup of
the run shown in the figure, DeltaAI job 3435721 (`twelfth_degree_dt10min`).
- Every physics argument was checked line by line against `setup_0dce119_transcribed.jl`.
- The calls use the old API (Oceananigans 0.113.6 + #6208, NumericalEarth 0.8.2 branch, ClimaSeaIce 0.5.11).
- The listing was **not run in condensed form**.
- Initial Δt = 30 s and the `120 10` arguments come from the README record of the driver `twelfth_degree.jl`, which was not transcribed.

`listings/global_ocean_sea_ice_twelfth.jl`, the "latest versions" listing (cbb2e2e), is **illustrative only, NOT the figure's run**. It differs from the run in four ways:

| Item | Run 3435721 | Old listing |
|---|---|---|
| River routing | `river_routing = land.river_routing` | missing |
| Tracer time discretization | `AdaptiveVerticallyImplicitDiscretization(cfl = 0.5)` | missing |
| ERA5 pressure / ocean albedo | `pressure = :mean_sea_level_pressure`; `LatitudeDependentAlbedo()` | missing |
| Frazil | `frazil_formation_depth = 50` | dropped |
| CFL | horizontal-only `cell_advection_timescale` | ordinary wizard; the "horizontal" comment was wrong |

Omitted from both listings. The first two **affect the simulation** and must be mentioned in the text or caption:
- **Bathymetry editing (changes the geometry):** connect Gulf of Cádiz–Alborán at 280 m, fill dead ends, keep the world ocean only.
- **Missing-data handling (changes the initial state):** missing (NaN) GLORYS ice thickness/concentration set to 0.
- **Callbacks:** progress, slow-step, and the saved-Δt pickup.
- **Output:** 6-hourly surface ocean and sea ice, daily η, 5-day checkpoints. In setup.jl the default is daily; the 6-hourly interval comes from the driver, and its source wasn't transcribed.

API differences on v0.117 / current NumericalEarth / ClimaSeaIce 0.7.x are not verified here. The listing can't be run as is.
- Known: `frazil_formation_depth` requires NumericalEarth#770.
- Not checked: the keyword names `river_routing`, `pressure`, and `ocean_surface`/`albedo`.

Suggested caption or footnote: "Listing condensed from the configuration of the simulation in figure X (development versions Oceananigans 0.113.6 + #6208, NumericalEarth 0.8.2 branch, ClimaSeaIce 0.5.11). Omitted for brevity: editing of the regridded bathymetry (opening the Strait of Gibraltar, filling dead-end cells, removing minor basins), setting missing GLORYS sea-ice values to zero, diagnostics, and output."
