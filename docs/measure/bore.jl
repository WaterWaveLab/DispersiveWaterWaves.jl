# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A level of depth D runs into still water of depth one. The velocity 2(√H − 1) is that of a hydrostatic wave to the right.
# The first crest is compared with the height of El, Grimshaw and Smyth (2006), Equation (54).
module Bore
using ..Main: water, at, record, coefficients, evolve!, surface_elevation, surface_nodes
using WaveTimeSteppers

function published(D)
    f(a) = (s = sqrt(1 + a); D / sqrt(s) - (3 / (4 - s))^(21/10) * (2 / (1 + s))^(2/5))
    low, high = 0.0, 3.0
    for _ in 1:100
        middle = (low + high) / 2
        f(low) * f(middle) <= 0 ? (high = middle) : (low = middle)
    end
    return low
end

# The level rises slowly at its rear end, so that hardly any wave leaves it backwards and meets the front around the box.
function bore(D, L, n, rear, front)
    p = water(L, n)
    h(x) = (D - 1) / 2 * (tanh((x - rear) / 20) - tanh(x - front))
    return p, coefficients(p, h, x -> 2 * (sqrt(1 + h(x)) - 1))
end

# The crest of the first wave and its place: the last maximum above a tenth of the step.
function first_crest(p, w, D)
    η, x = surface_elevation(p, w), surface_nodes(p)
    j = findlast(j -> η[j] > (D - 1) / 10 && η[j-1] < η[j] > η[j+1], 2:length(η)-1) + 1
    y = x[j]
    for _ in 1:20
        y -= at(p, w.η, y, 1) / at(p, w.η, y, 2)
    end
    return at(p, w.η, y), y
end

steps, times = (1.1, 1.2, 1.3, 1.4), vcat(25, 50, 75, 100:50:400, 500:100:1000)
crests = Vector{Any}(undef, length(steps))
Threads.@threads :greedy for j in eachindex(steps)
    D = steps[j]
    p, w = bore(D, 2700.0, 6751, 100, 1100)
    run = evolve!(w, p, last(times); rtol=1e-6, saveat=times)
    crests[j] = [first_crest(p, v, D) for v in run.samples]
end
record("bore", "depth behind,time,first crest,its place,published height") do row
    for (D, c) in zip(steps, crests), (t, (a, y)) in zip(times, c)
        row(D, t, a, y, published(D))
    end
end
p, w = bore(1.2, 1000.0, 4001, 100, 500)
run = evolve!(w, p, 200.0; rtol=1e-6, saveat=(0, 50, 200))
fields = [round.(surface_elevation(p, v); digits=5) for v in run.samples]
record("bore_profile", "place from the first position of the step,elevation at the times 0,50,200") do row
    for (j, x) in enumerate(surface_nodes(p))
        -40 <= x - 500 <= 265 && row(round(x - 500; digits=4), (η[j] for η in fields)...)
    end
end
end
