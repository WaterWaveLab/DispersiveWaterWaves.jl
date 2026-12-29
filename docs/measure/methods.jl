# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Methods
using ..Main: water, together, record, DispersiveWaterWaves, surface_elevation, surface_nodes, coefficients, solitary_wave,
              cnoidal_wave, reverse_flow!, frequency
using WaveTimeSteppers, Random

# Waves of many lengths in both directions, with the root mean square elevation a and the peak near the wavenumber k₀.
function sea(p, a, k₀, seed)
    rng = Xoshiro(seed)
    ks = filter(k -> 0 < k < 4k₀, p.k)
    b = [k * exp(-(k / k₀)^2) for k in ks]
    b .*= a / sqrt(sum(abs2, b) / 2)
    φ, s = 2π .* rand(rng, length(ks)), rand(rng, (-1, 1), length(ks))
    field(c) = x -> sum(c .* cos.(ks .* x .+ φ))
    return coefficients(p, field(b), field(s .* b .* frequency.(Ref(p), ks) ./ ks))
end

# The name, the problem, the state at the start and the duration.
const WAVES = [
    "Solitary wave, 0.2" => () -> (p = water(60.0, 257; g=9.81); (p, solitary_wave(p, 0.2)[1], 15.0)),
    "Solitary wave, 0.8" => () -> (p = water(60.0, 513; g=9.81, β=2/15); (p, solitary_wave(p, 0.8)[1], 10.0)),
    "Train, 0.4" => () -> (p = water(30.0, 129; g=9.81, β=2/15); (p, cnoidal_wave(p, 0.4; waves=3)[1], 20.0)),
    "Ripples" => () -> (p = water(60.0, 257; g=9.81, β=2/15); (p, sea(p, 0.005, 1.0, 1), 20.0)),
    "Two waves meet" => () -> (p = water(80.0, 513; g=9.81, β=2/15); (p, together(p, solitary_wave(p, 0.5; center=25)[1],
                                       reverse_flow!(solitary_wave(p, 0.5; center=55)[1], p)), 8.0)),
    "Bore" => () -> (p = water(300.0, 1025; g=9.81); h(x) = 0.1 * (tanh((x - 75) / 2) - tanh((x - 225) / 2));
                     (p, coefficients(p, h, x -> 2sqrt(9.81) * (sqrt(1 + h(x)) - 1)), 20.0)),
    "Short sea" => () -> (p = water(60.0, 257; g=9.81, β=2/15); (p, sea(p, 0.08, 1.0, 2), 20.0)),
    "Long sea" => () -> (p = water(200.0, 257; g=9.81); (p, sea(p, 0.1, 0.25, 3), 60.0)),
    "Deep trough" => () -> (p = water(30.0, 257; g=9.81); (p, coefficients(p, x -> -0.7exp(-(x - 15)^2 / 8), 0), 8.0)),
    "Damped sea" => () -> (p = water(60.0, 257; g=9.81, β=2/15, damping=k -> 0.02k^2); (p, sea(p, 0.08, 1.0, 4), 20.0))]

# The same equations with nothing left to the exact linear part.
function whole(P)
    (; a, b, c, d) = P.linear
    N! = P.nonlinear!
    function f!(r, w, t)
        N!(r, w, t)
        @. r.η += a * w.η + b * w.q
        @. r.q += c * w.η + d * w.q
        return nothing
    end
    return SemilinearProblem(f!)
end
const METHODS = ["LawsonDP54()" => LawsonDP54(), "GeneralizedLawson(LawsonDP54(), 1)" => GeneralizedLawson(LawsonDP54(), 1),
                 "LawsonVerner(6)" => LawsonVerner(6), "LawsonVerner(8)" => LawsonVerner(8), "ETDRK43()" => ETDRK43(),
                 "Krogstad43()" => Krogstad43(), "Linear part not exact" => nothing]

# Calls of the equations for a given error, between the two trials that enclose it.
function cost(trials, target)
    i = findlast(t -> t[1] > target, trials)
    i === nothing && return trials[1][2]
    i == length(trials) && return Inf
    (e₁, n₁), (e₂, n₂) = trials[i], trials[i+1]
    return exp(log(n₁) + log(n₂ / n₁) * log(e₁ / target) / log(e₁ / e₂))
end

function trials(name, make)
    p, w₀, T = make()
    P = DispersiveWaterWaves.problem(p, w₀)
    damped = any(!iszero, p.damping)
    size = maximum(abs, surface_elevation(p, w₀))
    settings(rtol) = (; rtol, atol=DispersiveWaterWaves.tolerance(p, w₀, rtol))
    function final(Q, method, rtol)
        w = deepcopy(w₀)
        run = evolve!(w, Q, T; method, settings(rtol)...)
        return surface_elevation(p, w), run.evaluations
    end
    reference, _ = final(P, LawsonVerner(damped ? 6 : 8), 1e-12)
    second, _ = final(whole(P), LawsonVerner(9), 1e-12)
    gap = maximum(abs, reference .- second) / size
    gap < 1e-11 || error("$name: the two references differ by $gap")
    rows = []
    for (label, method) in METHODS
        damped && method == LawsonVerner(8) && continue            # refuses damped waves
        Q, m = method === nothing ? (whole(P), LawsonDP54()) : (P, method)
        points = map(2:0.5:11) do e
            η, calls = final(Q, m, 10.0^-e)
            (maximum(abs, η .- reference) / size, calls)
        end
        push!(rows, (name, label, phase_ratio(w₀, P), map(target -> cost(points, target), (1e-3, 1e-6, 1e-9))...))
    end
    return rows
end

results = Vector{Any}(undef, length(WAVES))
Threads.@threads :greedy for j in eachindex(WAVES)
    results[j] = trials(WAVES[j]...)
end
record("methods", "wave,method,phase ratio,calls at 1e-3,calls at 1e-6,calls at 1e-9") do row
    for rows in results, r in rows
        row("\"$(r[1])\"", "\"$(r[2])\"", r[3:end]...)
    end
end
end
