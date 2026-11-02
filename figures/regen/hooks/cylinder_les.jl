# Float32 vorticity frames every 0.25 for t ∈ [150, 200] (201 frames) for the animation.
function regen_hook!(sim)
    u, v, w = sim.model.velocities
    sim.output_writers[:frames] = JLD2Writer(sim.model, (; ζ = ∂x(v) - ∂y(u)),
                                             filename = "cylinder_les_frames.jld2",
                                             schedule = SpecifiedTimes(collect(150:0.25:200)),
                                             array_type = Array{Float32},
                                             overwrite_files = true)
    return nothing
end
