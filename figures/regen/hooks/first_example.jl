# two_dimensional_turbulence.jl calls the prelude twice (before t=2.5 and t=10); add the writer once.
function regen_hook!(sim)
    haskey(sim.output_writers, :frames) && return nothing
    u, v, w = sim.model.velocities
    ζ = ∂x(v) - ∂y(u)
    sim.output_writers[:frames] = JLD2Writer(sim.model, (; ζ, c=sim.model.tracers.c),
                                             filename = "first_example_frames.jld2",
                                             schedule = TimeInterval(0.05), overwrite_files = true)
    return nothing
end
