# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Humps and troughs η₀ = ±(α sech²(fx) − C) that run mostly one way, in every equation and in the full ones, whose flux at
# the start and elevation at the end stand in full_humps.csv. The length λ is that of the hump at half its height, and
# C makes the mean of η₀ zero.
module Humps
import DispersiveWaterWaves
using ..Main: EQUATIONS, record, one_way, coefficients, surface_elevation, evolve!, PeriodicBoxDomain, KortewegDeVries, frequency, Whitham

const WAVES = (A=(0.1, sqrt(2), 100, 5), B=(0.2, 1, 100, 3), C=(0.1, sqrt(10), 100, 30), D=(0.2, sqrt(5), 100, 20),
               E=(0.1, sqrt(50), 100, 30), F=(0.2, 5, 100, 20), G=(0.4, sqrt(5/2), 100, 20), H=(0.4, sqrt(25/2), 100, 20),
               I=(0.2, 10, 200, 60), J=(0.4, sqrt(50), 200, 40))
function start(x, α, λ, L)
    f = 2log(1 + sqrt(2)) / λ
    return α * sech(f * x)^2 - 2α * tanh(f * L / 2) / (f * L)
end

lines = readlines(joinpath(@__DIR__, "..", "data", "full_humps.csv"))[2:end]
names = [first(split(name, ' ')) for name in split(lines[1], ',')[2:2:end]]
table = reduce(vcat, [parse.(Float64, split(line, ','))' for line in lines[2:end]])
# The sum of waves through values at equally spaced places.
through(v, box, x) = (p = KortewegDeVries(PeriodicBoxDomain(only(box.lengths), length(v); depth=1)); surface_elevation(p, coefficients(p, v), x))
places(L, n) = [L * j / n for j in 0:n-1]

# The elevation at the end on the places of the table, from the elevation and the flux H u at the start.
function finish(make, name, flux, n; rtol)
    α, λ, L, T = WAVES[Symbol(first(name))]
    box = PeriodicBoxDomain(L, n; depth=1)
    p, x = make(box), places(L, n)
    η = [(endswith(name, "−") ? -1 : 1) * start(y - L / 2, α, λ, L) for y in x]
    w = one_way(p) ? coefficients(p, η) : coefficients(p, η, through(flux, box, x) ./ (1 .+ η))
    evolve!(w, p, T; rtol, regime_check=:off)
    return surface_elevation(p, w, places(L, 500))
end
# Without any product each wave turns at its own frequency, driven by the elevation and the flux.
function linear(name, flux)
    α, λ, L, T = WAVES[Symbol(first(name))]
    p = Whitham(PeriodicBoxDomain(L, 500; depth=1))
    η = coefficients(p, [(endswith(name, "−") ? -1 : 1) * start(y - L / 2, α, λ, L) for y in places(L, 500)]).η
    q = coefficients(p, flux).η
    ω = [frequency(p, k) for k in p.k]
    q[2:end] ./= ω[2:end]
    return surface_elevation(p, (; η=@. cos(ω * T) * η - im * p.k * sin(ω * T) * q))
end
apart(v, full) = sqrt(sum(abs2, v .- full) / sum(abs2, full))

jobs = [(j, name, make) for j in eachindex(names) for (name, make) in EQUATIONS]
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for i in eachindex(jobs)
    j, _, make = jobs[i]
    flux, full = table[:, 2j], table[:, 2j+1]
    v = finish(make, names[j], flux, 1000; rtol=1e-8)
    found[i] = (v, apart(v, full), try apart(finish(make, names[j], flux, 2000; rtol=1e-10), full) catch; NaN end)
end
record("humps", "wave,height,length,time,equation,error,error with twice the points and a hundredth of the tolerance") do row
    for (j, name) in enumerate(names)
        α, λ, L, T = WAVES[Symbol(first(name))]
        full = table[:, 2j+1]
        e = apart(linear(name, table[:, 2j]), full)
        row(name, α, λ, T, "Linear", e, e)
        for ((i, equation, _), (_, coarse, fine)) in zip(jobs, found)
            i == j && row(name, α, λ, T, '"' * equation * '"', coarse, fine)
        end
    end
end
# What the hump of the height 0.2 and the length 10 costs in each equation, the number of calls of the nonlinear part and
# the time of one call over the time in the equation of Korteweg and de Vries, on a single thread.
function cost(make, flux, n=1000)
    α, λ, L, T = WAVES.I
    box = PeriodicBoxDomain(L, n; depth=1)
    p, x = make(box), places(L, n)
    η = [start(y - L / 2, α, λ, L) for y in x]
    w = one_way(p) ? coefficients(p, η) : coefficients(p, η, through(flux, box, x) ./ (1 .+ η))
    P, r = DispersiveWaterWaves.problem(p, w; regime_check=:off), map(similar, w)
    call!() = @elapsed P.nonlinear!(r, w, 0)
    call!()
    once = minimum(_ -> call!(), 1:400)
    return evolve!(w, p, T; rtol=1e-6, regime_check=:off).evaluations, once
end
record("cost", "equation,calls,time of a call over that of the first equation") do row
    prices = [(name, cost(make, table[:, 2findfirst(==("I+"), names)])...) for (name, make) in EQUATIONS]
    foreach(((name, calls, once),) -> row('"' * name * '"', calls, round(once / prices[1][3]; digits=2)), prices)
end
# Two of them at the end, in the full equations and in four others.
const SHOWN = ("KdV", "Whitham", "Serre, β = 0", "Serre, β = 2/15")
for name in ("C+", "D−", "H+", "I+")
    j = findfirst(==(name), names)
    L = WAVES[Symbol(first(name))][3]
    curves = [found[findfirst(job -> job[1] == j && job[2] == e, jobs)][1] for e in SHOWN]
    record("hump_$(name == "D−" ? "D_minus" : first(name))", "place,start,full equations," * join('"' .* SHOWN .* '"', ',')) do row
        for (i, x) in enumerate(places(L, 500) .- L / 2)
            row(x, (endswith(name, "−") ? -1 : 1) * start(x, WAVES[Symbol(first(name))][1:3]...), table[i, 2j+1], (c[i] for c in curves)...)
        end
    end
end
end
