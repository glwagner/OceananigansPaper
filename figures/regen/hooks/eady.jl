# Hourly surface output to 20 days (the figure script indexes hourly frames 111, 145, 185, end
# = 4.6, 6, 7.7, 20 days). The listing's own writer has the wrong filename and 10-min cadence.
function regen_hook!(sim)
    delete!(sim.output_writers, :xy)
    rm("eady_les_512_weno5.jld2", force=true)
    sim.stop_time = 20days
    sim.output_writers[:xy] = JLD2Writer(sim.model, Main.outputs,
                                         filename = "eady_les_1024_64_xyN.jld2",
                                         schedule = TimeInterval(1hour),
                                         indices = (:, :, Main.Nz),
                                         overwrite_files = true)
    sim.output_writers[:checkpointer] = Checkpointer(sim.model, schedule=TimeInterval(2days),
                                                     prefix="eady_checkpoint", cleanup=true)
    return nothing
end
