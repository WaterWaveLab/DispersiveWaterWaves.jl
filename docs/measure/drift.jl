# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# What the time steps do to the four integrals while two waves of half the depth meet.
module Drift
using ..Main: water, together, record, solitary_wave, reverse_flow!, evolve!, conserved_quantities, surface_elevation
using WaveTimeSteppers

p = water(80.0, 641; β=2/15, g=9.81)
start = together(p, solitary_wave(p, 0.5; center=25)[1], reverse_flow!(solitary_wave(p, 0.5; center=55)[1], p))
reference = deepcopy(start)
evolve!(reference, p, 10.0; method=LawsonVerner(8), rtol=1e-12)
record("drift", "rtol,calls,volume,momentum,circulation,energy,error") do row
    for e in 3:11
        w = deepcopy(start)
        before = conserved_quantities(p, w)
        run = evolve!(w, p, 10.0; rtol=10.0^-e)
        after = conserved_quantities(p, w)
        row(10.0^-e, run.evaluations, after.volume / before.volume - 1, after.momentum, after.circulation,
            after.energy / before.energy - 1, maximum(abs, surface_elevation(p, w) .- surface_elevation(p, reference)))
    end
end
end
