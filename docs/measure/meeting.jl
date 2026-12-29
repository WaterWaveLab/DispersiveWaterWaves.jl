# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Two solitary waves of different heights run against each other and would cross at x = 0 if nothing held them up. The
# highest elevation and the lag of each crest behind its free path are compared with the law of low waves.
module Meeting
using ..Main: water, together, at, crest, rate, record, evolve!, solitary_wave, reverse_flow!
using WaveTimeSteppers

climb(a, b, β) = a + b + a * b / 2 + (6 - 15β) / 16 * a * b * (a + b)
lag(a, b, β) = sqrt(b / 3) * (1 + 3a / 4 + (1 - 3β) * b / 4)

function meeting(a, b, β)
    c, e = sqrt(1 + a), sqrt(1 + b)
    before = 18 / sqrt(3b)                                           # b is the lower and longer one
    p = water(800.0, 3201; β)
    middle = 400.0
    w = together(p, solitary_wave(p, a; center=middle - c * before)[1],
                 reverse_flow!(solitary_wave(p, b; center=middle + e * before)[1], p))
    # The rate of the elevation at the crest vanishes when it stands highest.
    evolve!(w, p, before; rtol=1e-9)
    t, x = before, middle
    slope(w) = (x = first(crest(p, w, x)); at(p, rate(p, w), x))
    s, step = slope(w), 0.05
    for _ in 1:20
        evolve!(w, p, step; rtol=1e-9)
        t += step
        former, s = s, slope(w)
        abs(s) < 1e-10 && break
        step *= -s / (s - former)
    end
    highest = last(crest(p, w, x))
    # Each crest is read when the short waves have left it, the higher wave first.
    lags = map(((a, c, 1), (b, e, -1))) do (height, speed, way)
        until = before + 16 / (height * sqrt(3height))
        evolve!(w, p, until - t; rtol=1e-9)
        t = until
        free = middle + way * speed * (t - before)
        place = range(free - way * 4, free + way, length=201)
        found = first(crest(p, w, place[argmax([at(p, w.η, y) for y in place])]))
        way * (free - found)
    end
    return (highest, climb(a, b, β), lags[1], lag(a, b, β), lags[2], lag(b, a, β))
end

jobs = [(β, a, b) for β in (0, 2/15) for (a, b) in ((0.2, 0.1), (0.4, 0.2), (0.4, 0.1))]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    β, a, b = jobs[j]
    found[j] = meeting(a, b, β)
end
record("meeting", "beta,height from the left,from the right,highest elevation,its law,lag from the left,its law,lag from the right,its law") do row
    foreach((job, values) -> row(job..., values...), jobs, found)
end
end
