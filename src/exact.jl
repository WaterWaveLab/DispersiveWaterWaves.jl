# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# In the frame of a steady wave the discharge m = H (c − u) is constant, and the depth obeys
#     D(H) H_x² = (H₁ − H)(H − H₂)(H − H₃),   D(H) = γ H₁H₂H₃ − β H³/2,   m² = g H₁H₂H₃,
# with the crest H₁, the trough H₂ and a third root H₃ ⩽ H₂, see the manual. The wave is smooth while D(H₁) > 0.
# The solitary wave has H₂ = H₃ = d.

"""
    solitary_wave(p, a; center = nothing)

Return the state of a solitary wave of height `a > 0` over still water, with its
crest at `center`, and its speed. The wave travels towards larger `x`, and after
[`reverse_flow!`](@ref) towards smaller. The box must be long enough for both
tails of the wave.

In the equations of [`SerreGreenNaghdi`](@ref) the speed is `√(g(d + a))`
([Serre (1953)](@cite:Serre1953a), pp. 861 to 864). For `β = 0` the elevation
is the Rayleigh profile ([Carter and Cienfuegos (2011)](@cite:Carter2011),
p. 261, Eq. (9)):

```text
η = a sech²(κ(x − center)),   κ² = 3a/(4d²(d + a)).
```

For `β > 0` the wave follows from the first integral of
[Clamond et al. (2017)](@cite:Clamond2015c), pp. 250 to 252, has a slightly
different width and exists while `(1 + a/d)² < 1 + 2/(3β)`. The equations of
[`KortewegDeVries`](@ref) ([Korteweg and de Vries (1895)](@cite:Korteweg1895),
p. 429, Eq. (17)) and [`BenjaminBonaMahony`](@ref)
([Benjamin et al. (1972)](@cite:Benjamin1972a)) have a wave of the same form
with the speed `√(gd)(1 + a/2d)`. In all other equations (such as
[`Kawahara`](@ref), where an exact `sech⁴` trough is reviewed in
[Kichenassamy and Olver (1992)](@cite:Kichenassamy1992), p. 1145,
[`Boussinesq`](@ref) with special exact cases in [Chen (1998)](@cite:Chen1998b),
p. 46, [`Whitham`](@ref) up to its cusped limit in
[Ehrnström et al. (2023)](@cite:Ehrnstrom2023), p. 126, and
[`WhithamGreenNaghdi`](@ref), [Duchêne et al. (2017)](@cite:Duchene2017),
p. 1061) Newton's method finds the wave. With `σ/(ρgd²) > 1/3` the solitary
waves are troughs ([Falcon et al. (2002)](@cite:Falcon2002)), and `a` is
negative.

For several waves add their elevations and their velocities. The variable `q`
depends on the whole depth and is found anew:

```text
coefficients(p, surface_elevation(p, a) + surface_elevation(p, b),
                velocity(p, a) + velocity(p, b))
```

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(80.0, 257; depth=1, gravity=9.81); β=2/15);

julia> w, c = solitary_wave(p, 0.3; center=30.0);

julia> c ≈ √(9.81 * 1.3), maximum(surface_elevation(p, w)) < 0.3 + 1e-9
(true, true)
```
"""
function solitary_wave(p::LongWaves{T}, a; center=nothing) where {T}
    center = something(center, length_of(p) / 2)
    m = bend(p)
    iszero(m) && throw(ArgumentError("these equations carry all long waves at the same speed and have no solitary wave"))
    _physical_number(a) && isfinite(T(a)) && T(a) * m > 0 || throw(ArgumentError(
        "give a $(m > 0 ? "positive" : "negative") height a in the unit of the depth (got $a)"))
    center isa Bool && throw(ArgumentError("give a numeric centre"))
    check_place(center)
    return lone_wave(p, fine(T(a)), center)
end
# The speed of long waves is √(gd)(1 − m(kd)²/6) to the first order.
bend(p::LongWaves) = 1 - 3p.τ
bend(p::TwoWay{T,NTuple{4,T}}) where {T} = 3 * (sum(p.form) - p.τ)
bend(p::SerreGreenNaghdi) = 3 * (p.γ - p.β / 2 - p.τ)

function lone_wave(p::SerreGreenNaghdi{T}, a, center) where {T}
    (p.τ > 0 || p.name === :WhithamGreenNaghdi) && return found_wave(p, a, center, nothing)
    g, d, β, γ = fine.((p.domain.gravity, p.domain.depth, p.β, p.γ))
    D(H) = γ * d^2 * (d + a) - β * H^3 / 2
    D(d + a) > 0 || throw(ArgumentError(
        "for β = $(p.β) the solitary waves end at the height $(T(d * (sqrt(1 + 2 / 3β) - 1))) (got $(T(a)))"))
    depth(φ) = d + a * sech(φ)^2
    # Test the elevation before adding the depth, which can erase a small wave.
    phase = profile(φ -> sqrt(a / D(depth(φ))) / 2, distances(p, center, 1))
    η = a .* sech.(phase).^2
    holds_tails(p, minimum(η), a)
    H = d .+ η
    c = sqrt(g * (d + a))
    return steady_state(p, H, H -> c * (1 - d / H), center, d + a, a), T(c)
end
holds_tails(p, rest, a) = abs(rest) < abs(a) / 1000 || throw(ArgumentError(
    "the box, $(length_of(p)) long, cuts the tails of this wave, make it longer or ask for a cnoidal_wave"))

function lone_wave(p::OneWay{T}, a, center) where {T}
    p.name in (:KortewegDeVries, :BenjaminBonaMahony) && p.nonlinearity === :quadratic || return found_wave(p, a, center, nothing)
    d, m = fine(p.domain.depth), 1 - 3fine(p.τ)
    κ = sqrt(p.name === :KortewegDeVries ? 3a / (4m * d) : 3a / (2m * (2d + a))) / d
    η = a .* sech.(κ .* distances(p, center, 1)) .^ 2
    holds_tails(p, argmin(abs, η), a)
    return followed((; η=spectrum(p, T.(@view η[1:2:end]), "η")), p, η, center, a, a), T(sqrt(p.domain.gravity * d) * (1 + a / 2d))
end
lone_wave(p::TwoWay, a, center) = found_wave(p, a, center, nothing)

# A wave found by Newton's method, alone or as one of a train, read off at the nodes and halfway between them.
function found_wave(p::LongWaves{T}, a, crest, waves) where {T}
    d = fine(p.domain.depth)
    U = sqrt(p.domain.gravity * d)
    s, y = steady_wave(p, a / d, waves === nothing ? nothing : fine(length_of(p)) / (waves * d), Float64(bend(p)))
    y !== nothing && s.a ≈ a / d || throw(ArgumentError(missing_wave(p, a / d, waves, s.a)))
    field(j) = (b = view(columns(s, y), :, j); ℓ = only(s.p.domain.lengths);
        map(r -> s.alone && r > ℓ / 2 ? zero(r) : at(s.p, b, r), distances(p, crest, something(waves, 1)) ./ d))
    η, top = d .* field(1), d * first(ends(view(columns(s, y), :, 1)))
    s.alone && holds_tails(p, argmin(abs, η), a)
    w = (; η=spectrum(p, T.(@view η[1:2:end]), "η"))
    both_ways(p) && (w = (; w..., q=spectrum(p, T.(U .* (@view field(2)[1:2:end])), "q")))
    return followed(w, p, η, crest, top, a), T(U * y[end])
end
# Why there is none.
function missing_wave(p, a, waves, reached)
    if waves === nothing
        c = 1 + a / 2
        x = findfirst(x -> (speed(p, x) - c) * a >= 0, 0.01:0.01:20)
        x === nothing || return "this equation has no solitary wave of the height $a depths, since a free wave with " *
            "kd = $(round(x / 100; digits=2)) runs as fast as its crest and drains it"
    end
    return "no smooth wave of the height $(round(Float64(a); sigdigits=4)) depths was found, the highest one that $MOST " *
           "unknowns resolve has $(round(Float64(reached); sigdigits=3))"
end

"""
    cnoidal_wave(p, height; waves=1, crest=0)

Return the state of a steady periodic wave and its speed. Its `height` is measured
from trough to crest, and a number of `waves` fills the box, with a crest at
`crest`. The mean depth is `d` and no water passes through a vertical section on
average, so that the wave travels at its speed over water that is on average at
rest. It moves towards larger `x`. In an equation for waves that run one way the
elevation alone decides the flow of water.

Periodic cnoidal waves go back to [Korteweg and de Vries (1895)](@cite:Korteweg1895),
p. 430, Eq. (20), and for the equations of [Serre (1953)](@cite:Serre1953a),
pp. 861 to 864 (see also [El et al. (2006)](@cite:El2006), p. 4, Eqs. (9) to (11),
and [Carter and Cienfuegos (2011)](@cite:Carter2011), pp. 260 to 261), the
period and mean-depth integrals are evaluated by the exponentially convergent
trapezoidal rule ([Trefethen and Weideman (2014)](@cite:Trefethen2014), p. 400,
Theorem 5.1) and integrated along the crest with an order 8(7) Runge–Kutta pair
([Verner (1978)](@cite:Verner1978), p. 788, Table 7). In the other models
Newton continuation computes the periodic branch.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(24.0, 129; depth=1, gravity=9.81));

julia> w, c = cnoidal_wave(p, 0.4; waves=2);

julia> round(c; digits=3), abs(conserved_quantities(p, w).momentum) < 1e-12
(3.115, true)
```
"""
function cnoidal_wave(p::LongWaves{T}, height; waves=1, crest=0) where {T}
    height isa Real && isfinite(T(height)) && T(height) > 0 || throw(ArgumentError("give a positive height (got $height)"))
    check_place(crest)
    waves isa Integer && waves > 0 || throw(ArgumentError("give a positive whole number of waves (got $waves)"))
    waves < length(p.k) || throw(ArgumentError("for $waves waves use more than $(2waves) points"))
    return train(p, fine(T(height)), waves, crest)
end
train(p::LongWaves, a, waves, crest) = found_wave(p, a, crest, waves)
function train(p::SerreGreenNaghdi{T}, a, waves, crest) where {T}
    (p.τ > 0 || p.name === :WhithamGreenNaghdi) && return found_wave(p, a, crest, waves)
    p.name === :RegularisedSaintVenant && throw(ArgumentError(
        "these equations carry all small waves at the same speed and have no smooth train"))
    g, d, β, γ = fine.((p.domain.gravity, p.domain.depth, p.β, p.γ))
    ℓ = fine(length_of(p)) / waves
    h, λ, highest = steady_train(a / d, ℓ / d, β, γ)
    highest < a / d && throw(ArgumentError(
        "for β = $(p.β) the smooth waves of the length $(T(ℓ)) end near the height $(round(Float64(d * highest); sigdigits=3)) (got $(T(a)))"))
    trough, δ = d * h, d * exp(λ)
    product = (trough + a) * trough * (trough - δ)
    part(ψ) = cos(min(ψ, oftype(ψ, π) / 2))^2                   # in a long trough rounding must not start the next crest
    depth(ψ) = trough + a * part(ψ)
    H = depth.(profile(ψ -> sqrt((δ + a * part(ψ)) / (γ * product - β * depth(ψ)^3 / 2)) / 2, distances(p, crest, waves)))
    m = sqrt(g * product)
    return steady_state(p, H, H -> m * (1 / d - 1 / H), crest, trough + a, a), T(m / d)
end

check_place(x) = x isa Real && isfinite(x) || throw(ArgumentError("give a finite position of the crest (got $x)"))

# The state of a wave of height a from its depth on the nodes and halfway between them.
function steady_state(p, H, u, crest, top, a)
    d, nodes = p.domain.depth, @view H[1:2:end]
    return followed(coefficients(p, nodes .- d, u.(nodes)), p, H .- d, crest, top - d, a)
end
# The sum of waves must follow the elevation halfway between the nodes as well, and at the crest.
function followed(w, p::LongWaves{T}, η, crest, top, a) where {T}
    halfway = on_nodes(p, @. w.η * cis(p.k * $(length_of(p) / length(η))))
    miss = max(maximum(abs, halfway .- view(η, 2:2:length(η))), abs(at(p, w.η, T(crest)) - top))
    miss < abs(a) / 10 || throw(ArgumentError("points $(2length_of(p) / length(η)) apart miss the shape of this wave by " *
        "$(round(Int, 100miss / abs(a))) per cent of its height, use more of them"))
    return w
end

# Exact waves are computed in double precision at least.
fine(x) = convert(promote_type(typeof(x), Float64), x)

# The distance from the nearest crest for every node and for the points halfway between them.
function distances(p, crest, waves)
    n = 2only(p.domain.sizes)
    ℓ = fine(length_of(p)) / waves
    return [abs(x - ℓ * round(x / ℓ)) for x in ((j * waves * ℓ) / n - crest for j in 0:n-1)]
end

# The angle φ with φ(0) = 0 and φ′ = slope(φ) at the given distances, to thirty digits at most.
function profile(slope, distances)
    S = eltype(distances)
    order, tolerance = sortperm(distances), max(8eps(S), S(1e-30))
    equation = SemilinearProblem((rate, φ, x) -> (rate .= slope.(φ)))
    run = evolve!([zero(S)], equation, distances[last(order)];
                  method=LawsonVerner(8), rtol=tolerance, atol=tolerance, saveat=distances[order])
    angles = similar(distances)
    angles[order] = only.(run.samples)
    return angles
end

# In units of the mean depth, the trough h = H₂ and λ = log(H₂ − H₃) of the train of height a and length ℓ. The train is
# followed upwards from the waves of no height. The third number is the height reached, smaller than a when no such train exists.
function steady_train(a, ℓ, β, γ)
    K = 2 * oftype(ℓ, π) / ℓ
    y, reached = [one(K), log(K^2 / (3 * (1 + γ * K^2)))], zero(a)
    rise = min(a, exp(y[2]))
    while reached < a
        height = min(a, reached + rise)
        next = find_zero(y -> misfit(y..., height, ℓ, β, γ), y)
        if next !== nothing
            y, reached, rise = next, height, 2rise
        elseif rise > reached / 1000
            rise /= 4
        else
            break
        end
    end
    return y..., reached
end

# How far this train is from the length ℓ and the mean depth one. Both integrals over half a wave are taken over the real s
# with cot ψ = √(δ/(a + δ)) sinh s, where equal steps converge exponentially for waves of every length.
function misfit(h::S, λ::S, a, ℓ, β, γ) where {S}
    δ = exp(λ)
    m² = γ * (h + a) * h * (h - δ)
    0 < h && δ < h && m² > β * (h + a)^3 / 2 || return [S(NaN), S(NaN)]
    step = 9 / -log(eps(S))
    length = excess = q = zero(S)
    j = 0
    while q < 1 / eps(S)^2
        q = exp(λ + 2j * step) * (1 - exp(-2j * step))^2 / (4 * (a + δ))
        H = h + a * q / (1 + q)
        weight = sqrt((m² - β * H^3 / 2) / (1 + q)) / (j == 0 ? 2 : 1)
        length += weight
        excess += weight * (H - 1)
        j += 1
    end
    return (4step / sqrt(a + δ)) .* [length, excess] .- [ℓ, 0]
end

# Newton's method with divided differences for two equations, or nothing when it fails.
function find_zero(f, y)
    S = eltype(y)
    e = sqrt(eps(S))
    for _ in 1:30
        r = f(y)
        J = [(f(y + [e, 0]) - r) (f(y + [0, e]) - r)] / e
        all(isfinite, J) && !iszero(det(J)) || return nothing
        change = J \ r
        y -= change
        maximum(abs, change) < eps(S)^(3//4) && return y
    end
    return nothing
end
