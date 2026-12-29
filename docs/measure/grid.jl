# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# How many points does a wave need? Exact waves of height a run over 10 / √a depths on finer and finer grids.
module Grid
using ..Main: water, moved, apart, record, solitary_wave, cnoidal_wave, evolve!, surface_elevation
using WaveTimeSteppers

const CASES = [("solitary", β, a) for β in (0, 2/15) for a in (0.1, 0.3, 0.5, 0.8, 1.2)]
const SPACINGS = (1, 0.8, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.08, 0.06)
# The largest of the five shortest waves, over the largest wave.
tail(w) = maximum(abs, w.η[end-4:end]) / maximum(abs, w.η[2:end])
errors = Vector{Any}(undef, length(CASES))
Threads.@threads :greedy for j in eachindex(CASES)
    _, β, a = CASES[j]
    L = 60 / sqrt(6a / (2 + (2 + 3β) * a))
    errors[j] = map(SPACINGS) do h
        n = 2 * round(Int, L / h / 2) + 1
        p = water(L, n; β)
        try
            w, c = solitary_wave(p, a; center=0)
            start, t = deepcopy(w), 10 / c / sqrt(a)
            evolve!(w, p, t; rtol=1e-11)
            (L / n, apart(p, w, moved(p, start, c * t)) / a, tail(w))
        catch
            (L / n, NaN, NaN)                               # the points miss the wave
        end
    end
end
record("grid", "beta,height,spacing over depth,error over height,shortest waves over largest") do row
    for ((_, β, a), found) in zip(CASES, errors), (h, e, s) in found
        row(β, a, h, e, s)
    end
end
end
