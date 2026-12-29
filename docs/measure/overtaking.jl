# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A high solitary wave catches a low one and passes it. The field is kept in a frame that moves with the mean of the
# two speeds. The heights and places afterwards are compared with waves that travel alone.
module Overtaking
using ..Main: water, together, at, crest, record, evolve!, solitary_wave
using WaveTimeSteppers

L, times = 200.0, 0:2:260
const HEIGHTS = (0.5, 0.1)
starts = (-20.0, 0.0)
frame = sum(a -> sqrt(1 + a), HEIGHTS) / 2
results = map((0, 2/15)) do β
    p = water(L, 1601; β)
    w = together(p, (solitary_wave(p, a; center=x)[1] for (a, x) in zip(HEIGHTS, starts))...)
    run = evolve!(w, p, last(times); rtol=1e-9, saveat=times)
    after = map(zip(HEIGHTS, starts)) do (a, x)
        alone = x + sqrt(1 + a) * last(times)
        η = [at(p, w.η, alone + s) for s in -8:0.05:8]
        place, height = crest(p, w, alone + (-8:0.05:8)[argmax(η)])
        (place - alone, height)
    end
    (p, run, after)
end
record("overtaking", "beta,height before,shift of the crest,height after") do row
    for (β, (_, _, after)) in zip((0, 2/15), results), (a, (shift, height)) in zip(HEIGHTS, after)
        row(β, a, shift, height)
    end
end
p, run, _ = first(results)
y = -45:0.25:45
record("overtaking_field", "time then the elevation at the places -45 -44.75 ... 45 of the moving frame") do row
    for (t, w) in zip(times, run.samples)
        row(t, (at(p, w.η, frame * t + s - 10) for s in y)...)
    end
end
end
