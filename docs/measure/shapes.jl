# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The exact waves for the improved equations, up to the highest.
module Shapes
using ..Main: water, record, DispersiveWaterWaves, solitary_wave, cnoidal_wave, surface_elevation, surface_nodes

β = 2/15
p = water(40.0, 4001; β)
fields = [surface_elevation(p, solitary_wave(p, a; center=20)[1]) for a in (0.3, 0.8, 1.2, 1.4494)]
record("solitary_shapes", "place from the crest,elevation for the heights 0.3,0.8,1.2,1.4494") do row
    for (j, x) in enumerate(surface_nodes(p))
        abs(x - 20) <= 6 && isodd(j) && row(round(x - 20; digits=5), (round(η[j]; digits=6) for η in fields)...)
    end
end
highest = DispersiveWaterWaves.steady_train(100.0, 8.0, β, 1/3 + β/2)[3]
p = water(16.0, 1601; β)
fields = [surface_elevation(p, cnoidal_wave(p, part * highest; waves=2, crest=4)[1]) for part in (0.2, 0.6, 0.999)]
record("train_shapes", "place,elevation for 0.2,0.6 and 0.999 of the greatest height $(round(highest; digits=5))") do row
    for (j, x) in enumerate(surface_nodes(p))
        isodd(j) && row(round(x; digits=5), (round(η[j]; digits=6) for η in fields)...)
    end
end
end
