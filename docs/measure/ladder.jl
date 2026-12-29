# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Every equation beside the full ones for small waves, for solitary waves, for trains and for the climb at a wall.
module Ladder
using ..Main: EQUATIONS, record, one_way, at, climb, solitary_wave, cnoidal_wave, excess_volume, PeriodicBoxDomain, frequency

numbers(key) = [parse.(Float64, split(line, ',')) for line in readlines(joinpath(@__DIR__, "..", "data", key * ".csv"))[3:end]]
quoted(name) = '"' * name * '"'
box = PeriodicBoxDomain(10, 9; depth=1)

# The speed of small waves over the exact one, and the first kd at which it is wrong by one and by five per cent.
ratio(p, x) = Float64(frequency(p, big(x)) / sqrt(big(x) * tanh(big(x))))
function leaves(p, share)
    grid = 0.01:0.01:40
    j = findfirst(x -> !(abs(ratio(p, x) - 1) < share), grid)
    j === nothing && return Inf
    low, high = j == 1 ? 0.0 : grid[j-1], grid[j]
    for _ in 1:50
        middle = (low + high) / 2
        abs(ratio(p, middle) - 1) < share ? (low = middle) : (high = middle)
    end
    return low
end
exact = [make(PeriodicBoxDomain(big(10), 9; depth=1)) for (_, make) in EQUATIONS]
record("small_waves", "kd," * join((quoted(name) for (name, _) in EQUATIONS), ',') * " speed over the exact one") do row
    foreach(x -> row(x, (ratio(p, x) for p in exact)...), 0.02:0.02:6)
end
record("small_limits", "equation,kd with an error of one per cent,of five per cent") do row
    for ((name, _), p) in zip(EQUATIONS, exact)
        row(quoted(name), leaves(p, 0.01), leaves(p, 0.05))
    end
end

# Solitary waves of the same height. A wave that does not exist leaves a gap.
function width(p, w, a)
    near, far = 0.0, 30.0
    for _ in 1:60
        middle = (near + far) / 2
        at(p, w.η, middle) > a / 2 ? (near = middle) : (far = middle)
    end
    return 2near
end
full = Dict(v[1] => v for v in numbers("full_solitary"))
climbs = Dict(v[1] => v[2] for v in numbers("climb_euler"))
function lone(make, a)
    p = make(PeriodicBoxDomain(56 / sqrt(a), 2049; depth=1))
    w, c = try solitary_wave(p, a; center=0) catch; return (NaN, NaN, NaN) end
    _, speed, wide, volume = full[a]
    return c / speed - 1, width(p, w, a) / wide - 1, excess_volume(p, w) / volume - 1
end
heights = (0.1, 0.3, 0.5)
jobs = [(name, make, a) for (name, make) in EQUATIONS for a in heights]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    _, make, a = jobs[j]
    found[j] = (lone(make, a)..., climb(make, a) / climbs[a] - 1, climb(make, a; n=1537) / climbs[a] - 1)
end
record("ladder", "equation,height,errors of the speed,the width,the volume and the climb at a wall,the last with more points") do row
    foreach(((name, _, a), v) -> row(quoted(name), a, v...), jobs, found)
end

# What the climb of a low wave adds to 2a + a²/2, over a³. As a goes to zero it tends to a number that each equation has of
# its own, see the law of the climb in the manual.
low = (0.0125, 0.025, 0.05, 0.1)
jobs = [(name, make, a) for (name, make) in EQUATIONS if !one_way(make(box)) for a in low]
found = zeros(length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    _, make, a = jobs[j]
    from = 16 / sqrt(a)
    n = 2 * round(Int, 2from / min(0.12 / sqrt(a), 0.4)) + 1
    found[j] = (climb(make, a; n, from, rtol=1e-12) - 2a - a^2 / 2) / a^3
end
record("climb_orders", "equation,height,what the climb adds to 2a + a²/2 over a³") do row
    foreach(((name, _, a), v) -> row(quoted(name), a, v), jobs, found)
end

# Trains of half the greatest height.
trains = [v for v in numbers("full_trains") if v[2] == 50]
jobs = [(name, make, v) for (name, make) in EQUATIONS for v in trains]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    _, make, (ℓ, _, a, speed, crest) = jobs[j]
    p = make(PeriodicBoxDomain(ℓ, 257; depth=1))
    found[j] = try
        w, c = cnoidal_wave(p, a)
        (c / speed - 1, at(p, w.η, 0) / crest - 1)
    catch
        (NaN, NaN)
    end
end
record("ladder_trains", "equation,length,height,error of the speed,error of the crest") do row
    foreach(((name, _, v), e) -> row(quoted(name), v[1], v[3], e...), jobs, found)
end
end
