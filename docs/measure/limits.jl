# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The exact waves against those of the full equations, which stand in the tables full_*.csv.
module Limits
using ..Main: water, at, record, solitary_wave, cnoidal_wave, conserved_quantities, excess_volume

numbers(key) = [parse.(Float64, split(line, ',')) for line in readlines(joinpath(@__DIR__, "..", "data", key * ".csv"))[3:end]]
# Twice the distance from the crest to the place of half the height.
function width(p, w, a)
    near, far = 0.0, 30.0
    for _ in 1:60
        middle = (near + far) / 2
        at(p, w.η, middle) > a / 2 ? (near = middle) : (far = middle)
    end
    return 2near
end
record("limits", "beta,height,errors of the speed,width,volume,momentum,energy,then the same values") do row
    for β in (0, 2/15), (a, speed, wide, volume, momentum, _, energy) in numbers("full_solitary")
        p = water(68 / sqrt(6a / (2 + (2 + 3β) * a)), 1025; β)
        w, c = solitary_wave(p, a; center=0)
        q = conserved_quantities(p, w)
        ours = (c, width(p, w, a), excess_volume(p, w), q.momentum, q.energy)
        row(β, a, (ours ./ (speed, wide, volume, momentum, energy) .- 1)..., ours...)
    end
end
p = water(48.0, 1025; β=2/15)
w = solitary_wave(p, 0.5; center=0)[1]
record("half_depth", "distance from the crest,elevation of the wave of height 0.5 for beta = 2/15") do row
    foreach(x -> row(x, at(p, w.η, x)), 0:0.05:6)
end
record("limits_trains", "beta,length,per cent of the greatest height,error of the speed,error of the crest") do row
    for β in (0, 2/15), (ℓ, part, a, speed, crest, _) in numbers("full_trains")
        p = water(ℓ, 257; β)
        w, c = cnoidal_wave(p, a)
        row(β, ℓ, part, c / speed - 1, at(p, w.η, 0) / crest - 1)
    end
end
end
