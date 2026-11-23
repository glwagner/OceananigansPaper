AGU 2025 typography render
Target: 8 TeX pt labels at manuscript text width 387 TeX pt; diffusion appendix at 0.9 width.
Fonts: bundled STIX Two Text / STIX Two Math from Breeze figure workspace.
Julia CairoMakie only. No DNS/global research simulations rerun.

Raw saved data: cylinder, cabbeling, global.
Existing deterministic 1-D illustration scripts regenerate advection/diffusion curves.
Raster-preserving relabels: Eady, internal tide, vertical mixing, baroclinic wave; raw field pixels and color maps retained.
Eady in-panel times are baked into source raster and remain original typeface.

Unchanged: first_example and finite_volumes have no axis text. Headland old 3-D volume figure lacks the data/source combination required for faithful rerender (corrected PV units already provided separately). cubed-C-grid.pdf and transpose-uniform.pdf are legacy Illustrator diagrams without editable sources here.

Local relabel/global environment: /Users/glwagner/Documents/Codex/2026-09-12/i-wan/work/paper-figures/cloud-comparison-20261115/env
Remote Oceananigans render environment: gcp-slurm ~/ocepaper-v0117; JULIA_DEPOT_PATH=~/.julia-ocepaper:~/.julia.

Final cylinder uses relabel_cylinder.jl: LES fields symlink resolves to missing file, so plotted fields preserved from 2026-11-15 PNG; DNS/LES in-panel annotations remain old raster typography. Axes are STIX8.
Headland PV-label strip is STIX8 with a blank right margin (3717 total width). Bottom colorbar tick exponents and every non-label scientific pixel are preserved by assertions. Other 3-D/old colorbar typography remains original.

Completion pass 2026-11-21: finish_cylinder.jl and finish_eady.jl replace embedded annotations with explicit label boxes (no invented field values). finish_headland.jl redraws all remaining text outside protected projected plot polygons and preserves the original color strips. finish_diagrams.jl uses Julia Rsvg/Cairo to remove PDF text glyphs and insert STIX labels while preserving vector paths. Diagram base labels use 8 pt, indices 70%. All five formerly outstanding figures are now typography-matched. No simulations rerun.
