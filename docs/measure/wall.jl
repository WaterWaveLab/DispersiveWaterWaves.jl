# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A solitary wave meets its mirror image, which is what a vertical wall does to it. The wall stands at x = 0 and the
# water fills x < 0. The rate of the elevation at the wall vanishes at the highest crest.
module Wall
using ..Main: water, together, at, rate, record, evolve!, solitary_wave, reverse_flow!, surface_elevation
using WaveTimeSteppers

function meeting(p, a; from=20)
    wave = solitary_wave(p, a; center=-from)[1]
    return together(p, wave, reverse_flow!(solitary_wave(p, a; center=from)[1], p))
end
# The highest elevation at the wall and its time, by the secant method for a vanishing rate.
function highest(p, a; from=20, rtol=1e-9)
    w = meeting(p, a; from)
    t = from / sqrt(1 + a)
    evolve!(w, p, t; rtol)
    slope, step = at(p, rate(p, w), 0), 0.05
    for _ in 1:20
        evolve!(w, p, step; rtol)
        t += step
        former, slope = slope, at(p, rate(p, w), 0)
        abs(slope) < 1e-10 && break
        step *= -slope / (slope - former)
    end
    abs(slope) < 1e-9 || error("no highest crest was found for a = $a")
    return at(p, w.η, 0), t
end

const HEIGHTS = 0.05:0.05:0.7
jobs = [(β, a) for β in (0, 2/15) for a in HEIGHTS]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    β, a = jobs[j]
    from, L = 12 / sqrt(a), 48 / sqrt(a)                    # a low wave is long
    n = 2 * round(Int, L / 0.05 / 2 * min(1, sqrt(a / 0.2)) ) + 1
    coarse = highest(water(L, 2 * (n ÷ 3) + 1; β), a; from)
    found[j] = (highest(water(L, n; β), a; from), coarse)
end
record("wall", "beta,height,highest,time,highest on a coarser grid") do row
    for ((β, a), (fine, coarse)) in zip(jobs, found)
        row(β, a, fine..., coarse[1])
    end
end

# What the climb adds to 2a + a²/2, over a³, for low waves. Their lengths and the distances grow like 1/√a.
LOW = (0.0125, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3)
jobs = [(β, a) for β in (0, 2/15) for a in LOW]
third = zeros(length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    β, a = jobs[j]
    from, spacing = 16 / sqrt(a), min(0.12 / sqrt(a), 0.4)
    p = water(4from, 2 * round(Int, 2from / spacing) + 1; β)
    third[j] = (highest(p, a; from, rtol=1e-12)[1] - 2a - a^2 / 2) / a^3
end
record("third_order", "beta,height,third coefficient at this height") do row
    foreach(((β, a), c) -> row(β, a, c), jobs, third)
end

# The motion itself for the picture: a wave half as high as the water is deep, in one metre of water.
p = water(80.0, 641; β=2/15, g=9.81)
w = meeting(p, 0.5; from=15)
times = 0:0.05:8
run = evolve!(w, p, 8.0; rtol=1e-9, saveat=times)
x = -30:0.1:0
record("reflection", "time then the elevation at x = -30 -29.9 ... 0") do row
    for (t, v) in zip(times, run.samples)
        row(t, (at(p, v.η, y) for y in x)...)
    end
end
q = water(80.0, 641; g=9.81)
run₀ = evolve!(meeting(q, 0.5; from=15), q, 8.0; rtol=1e-9, saveat=times)
record("at_wall", "time,elevation for beta = 2/15,elevation for beta = 0") do row
    for (t, v, v₀) in zip(times, run.samples, run₀.samples)
        row(t, at(p, v.η, 0), at(q, v₀.η, 0))
    end
end
end
