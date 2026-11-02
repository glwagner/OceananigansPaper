# Dense output for the animation (listing: every 10 s); caption snapshot is t = 60 s.
regen_hook!(sim) = (sim.output_writers[:jld2].schedule = TimeInterval(0.5); nothing)
