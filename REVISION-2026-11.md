# November 2026 manuscript revision

This update collects the simulation and plotting work used during revision. Simulation outputs are not included. Full GPU simulations have not been rerun as part of publishing this repository.

## Simulation drivers and environments

- Cylinder DNS: `listings/flow_around_cylinder.jl`. Set `CYLINDER_CONFIG=dns` to run Re = 100 and 1000; the default remains LES. DNS uses `Centered(order=4)` and `ScalarDiffusivity(ν=1/Re, stencil_order=4)`. These are fourth-order interior operators, not a claim of global fourth-order accuracy. Run in a fresh output directory: the script overwrites output files with matching names.
- The pinned `environments/oceananigans-0117` environment was recovered from the revision machine. Instantiate it with Julia before using the 0.117 drivers. The root environment retains the earlier 0.116.1 pin; it is not suitable for every newer API.
- Baroclinic-wave figure: use `figures/regen/baroclinic_wave_paper.jl`, `figures/regen/baroclinic_wave_yinyang.jl`, and `figures/visualize_baroclinic_wave_with_yinyang.jl`. The original listing is retained; it does not include the separate Yin–Yang driver. Check the drivers' timestep and grid options when reproducing a particular run.
- Eady, headland, cabbeling, and vertical-mixing updates are in `listings` and `figures/regen`. The headland diagnostic is temperature-based Ertel PV.
- Global 1/12°: consult `figures/global_twelfth/LISTING_PROVENANCE.md` before choosing a listing. `listings/global_ocean_sea_ice_twelfth_3435721.jl` describes the Delta AI figure configuration; the newer-version listing is illustrative and was not the source of that figure. The condensed listings omit some setup and output details; the provenance document identifies them.
- Timing measurements and their configurations are recorded in `benchmarks/RESULTS-2026-11.md`. They are measurements of the specified runs, not interchangeable performance claims for all versions.

## Final figure typography

`figures/agu2025-fonts` contains the final Julia scripts for the 2025 AGU template, including the final `finish_*.jl` pass. `figures/paper_fonts` records the preceding rendering work. See the figure directory's README for render order and which plots use saved fields versus existing raster panels. Typography-only passes do not rerun simulations.

The final figure environment is `figures/agu2025-fonts/finish-env`. Install STIX Two OpenType fonts in `figures/agu2025-fonts/fonts` with filenames `STIXTwoText-{Regular,Bold,Italic,BoldItalic}.otf` and `STIXTwoMath-Regular.otf` (available from https://github.com/stipub/stixfonts). Fonts and simulation datasets are not bundled here. Supply the existing figure panels in `originals/` as listed in the scripts. Diagram finishing also requires Poppler's `pdftocairo` and `pdftotext` on PATH.

Raw-data plotting inputs can be specified with `CYLINDER_DATA` (directory), `CABBELING_DATA` (JLD2 file), and `GLOBAL_FIGURE_DATA` (JLD2 file). Their defaults are under the figure script directory's `data/` folder. Run rendering scripts from that directory; output files are written to the current working directory. Scheduler scripts preserve the original cluster launch settings and require adaptation elsewhere.
