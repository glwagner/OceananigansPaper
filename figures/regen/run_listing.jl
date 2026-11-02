# Run a paper listing unmodified, except that `using GLMakie` is loaded as CairoMakie
# (GPU nodes are headless). Output lands in the current directory (the job's run dir).
# Usage: julia --project=<paper> run_listing.jl listings/<name>.jl
path = abspath(ARGS[1])
code = replace(read(path, String), "using GLMakie" => "using CairoMakie")
include_string(Main, code, path)
