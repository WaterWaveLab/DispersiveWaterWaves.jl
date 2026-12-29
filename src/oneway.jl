# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Waves that run towards larger x obey η_t + (C η + M f(η))_x = 0. The multipliers C, the speed of small waves, and M
# depend on the wavenumber, and c₀ + f′(η) is the speed of a long wave of the elevation η, with c₀ = √(gd).
struct OneWay{T<:AbstractFloat} <: LongWaves{T}
    name::Symbol
    domain::PeriodicBoxDomain{1,T}
    nonlinearity::Symbol
    τ::T
    k::Vector{T}
    damping::Vector{T}
    noise::Vector{T}
end

function one_way(name, box::PeriodicBoxDomain{1,T}, nonlinearity, surface_tension, damping, noise) where {T}
    nonlinearity in (:quadratic, :cubic, :full) || throw(ArgumentError(
        "give nonlinearity = :quadratic, :cubic or :full (got $(repr(nonlinearity)))"))
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    return OneWay{T}(name, box, nonlinearity, τ, k, damping, noise)
end

"""
    KortewegDeVries(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0)

Define the equation of Korteweg and de Vries for low long waves that run
towards larger `x`. First printed in a footnote of
[Boussinesq (1877)](@cite:Boussinesq1877), p. 360, Eq. (283 bis), and derived
with surface tension in [Korteweg and de Vries (1895)](@cite:Korteweg1895),
p. 428, Eqs. (12) and (13), it reads, with `c₀ = √(gd)` and the Bond number
`τ = σ/(ρgd²)`,

```text
η_t + c₀(η + (3/4d) η² + ((1 − 3τ)/6) d² η_xx)_x = 0
```

Its state holds `η` alone, `w = coefficients(p, η)`. The velocity follows from
the conservation of water.

The option `nonlinearity` chooses the speed `c₀ + f′(η)` of a long wave of the
elevation `η`. With `:quadratic` it is `c₀(1 + 3η/2d)`, as above. With `:cubic`
the flux gains `−c₀η³/(8d²)`, and with `:full` the speed is that of a simple
wave in the shallow water equations, `3√(g(d + η)) − 2√(gd)`
([Whitham (1974)](@cite:Whitham1974), p. 456, Eq. (13.80)). The other options
are those of [`SerreGreenNaghdi`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = KortewegDeVries(PeriodicBoxDomain(60.0, 257; depth=1, gravity=9.81))
Korteweg–de Vries equation, on 257 points, length 60.0, depth 1.0

julia> w, c = solitary_wave(p, 0.2);

julia> c ≈ √9.81 * 1.1
true
```
"""
KortewegDeVries(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0) =
    one_way(:KortewegDeVries, box, nonlinearity, surface_tension, damping, noise)

"""
    BenjaminBonaMahony(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0)

Define the equation of Benjamin, Bona and Mahony, which describes the same
waves as [`KortewegDeVries`](@ref). Used to compute an undular bore in
[Peregrine (1966)](@cite:Peregrine1966), p. 322, Eq. (3), and established
theoretically in [Benjamin et al. (1972)](@cite:Benjamin1972a), pp. 47 to 48,
Eqs. (a) and (1.2), it takes the same options and reads

```text
η_t + c₀(η + (3/4d) η²)_x − ((1 − 3τ)/6) d² η_xxt = 0
```

Its small waves have the speed `c₀/(1 + (1 − 3τ)(kd)²/6)`, positive for every
wavenumber `k`. The Bond number `τ` must stay below 1/3.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = BenjaminBonaMahony(PeriodicBoxDomain(60.0, 257; depth=1));

julia> frequency(p, 3) ≈ 3 / (1 + 9 / 6)
true
```
"""
function BenjaminBonaMahony(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0)
    p = one_way(:BenjaminBonaMahony, box, nonlinearity, surface_tension, damping, noise)
    3p.τ < 1 || throw(ArgumentError("this equation needs σ/(ρgd²) < 1/3 (got $(p.τ)), take KortewegDeVries or Kawahara"))
    return p
end

"""
    Kawahara(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0)

Define the equation of Kawahara, which adds the next term of the speed of small
waves to the equation of [`KortewegDeVries`](@ref). Studied by
[Kawahara (1972)](@cite:Kawahara1972), p. 260, Eq. (1), with the
surface-tension coefficients of [Dinvay et al. (2017)](@cite:Dinvay2017),
p. 1126, Eq. (1.4), it takes the same options and reads

```text
η_t + c₀(η + (3/4d) η² + ((1 − 3τ)/6) d² η_xx + (19/360 − τ/12 − τ²/8) d⁴ η_xxxx)_x = 0
```

It matters where surface tension almost cancels the third derivative, near
`τ = 1/3`, in water about half a centimetre deep, where depression solitary
waves arise ([Kichenassamy and Olver (1992)](@cite:Kichenassamy1992), p. 1145;
[Falcon et al. (2002)](@cite:Falcon2002)).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = Kawahara(PeriodicBoxDomain(60.0, 257; depth=1));

julia> frequency(p, 1) ≈ 1 - 1/6 + 19/360
true
```
"""
Kawahara(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0) =
    one_way(:Kawahara, box, nonlinearity, surface_tension, damping, noise)

"""
    Whitham(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0)

Define the equation of Whitham. Proposed in [Whitham (1967)](@cite:Whitham1967a),
pp. 22 to 23, Eqs. (67) and (68), and extended with surface tension in
[Dinvay et al. (2017)](@cite:Dinvay2017), pp. 1125 to 1126, it lets all small
waves travel at the speed of the full equations, `C(k) = √((g/k + σk/ρ) tanh(kd))`:

```text
η_t + (C η + (3c₀/4d) η²)_x = 0
```

Its high waves can break, their slope becoming vertical while the height stays
finite ([Hur (2017)](@cite:Hur2017), p. 410). The options are those of
[`KortewegDeVries`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = Whitham(PeriodicBoxDomain(60.0, 257; depth=1); nonlinearity=:full)
Whitham equation, full nonlinearity, on 257 points, length 60.0, depth 1.0

julia> frequency(p, 3) ≈ sqrt(3tanh(3))
true
```
"""
Whitham(box; nonlinearity=:quadratic, surface_tension=0, damping=0, noise=0) =
    one_way(:Whitham, box, nonlinearity, surface_tension, damping, noise)

function title(p::OneWay)
    name = p.name === :KortewegDeVries ? "Korteweg–de Vries" :
           p.name === :BenjaminBonaMahony ? "Benjamin–Bona–Mahony" : string(p.name)
    return "$name equation" * (p.nonlinearity === :quadratic ? "" : ", $(p.nonlinearity) nonlinearity")
end
both_ways(::OneWay) = false

# The speed C in units of c₀ and the multiplier M, for x = kd.
function speed(p::OneWay, x)
    p.name === :Whitham && return exact_speed(p, x)
    m = 1 - 3p.τ
    p.name === :BenjaminBonaMahony && return 1 / (1 + m * x^2 / 6)
    next = p.name === :Kawahara ? 19one(p.τ) / 360 - p.τ / 12 - p.τ^2 / 8 : zero(p.τ)
    return 1 - x^2 * (m / 6 - next * x^2)
end
smoothing(p::OneWay, x) = p.name === :BenjaminBonaMahony ? speed(p, x) : one(x)

# With ζ = η/d the flux f(η) is c₀d times the first function, the integral of f from zero to η is c₀d² times the second
# and f′(η) is c₀ times the third. The full ones use e = √(1 + ζ) − 1, without a difference of nearly equal numbers.
root(ζ) = ζ / (1 + sqrt(1 + ζ))
const STEEPENING = (
    quadratic=(ζ -> 3ζ^2 / 4, ζ -> ζ^3 / 4, ζ -> 3ζ / 2),
    cubic=(ζ -> ζ^2 * (6 - ζ) / 8, ζ -> ζ^3 * (8 - ζ) / 32, ζ -> 3ζ * (4 - ζ) / 8),
    full=(ζ -> (e = root(ζ); e^2 * (3 + 2e)), ζ -> (e = root(ζ); e^3 * (20 + 25e + 8e^2) / 10), ζ -> 3root(ζ)))

linear_flux(p::OneWay) = (sqrt(p.domain.gravity * p.domain.depth) .* speed.(Ref(p), p.k .* p.domain.depth),)
function linear_part(p::OneWay)
    C = only(linear_flux(p))
    return DiagonalLinear(@. -im * p.k * C - p.damping)
end
# Half of the push of a pressure goes into the waves that run this way.
gusts(p::OneWay) = (x = p.k .* p.domain.depth;
    ((@. p.k * p.noise * abs($(only(linear_flux(p)))) / (2 * p.domain.gravity * (1 + p.τ * x^2))),))

products(p::OneWay) = p.nonlinearity === :quadratic ? 3 : p.nonlinearity === :cubic ? 4 : 5
multipliers(p::OneWay) = (smoothing.(Ref(p), p.k .* p.domain.depth),)

function flux!(rate, m::Products{T,<:OneWay}, w) where {T}
    p = m.p
    set_depth!(m, w.η)
    p.nonlinearity === :full && !all(>(0), m.H) && return false
    steepen!(m.v, m.H, p.domain.depth, first(STEEPENING[p.nonlinearity]))
    to_waves!(rate.η, m, m.v)
    M, scale = only(m.factors), sqrt(p.domain.gravity * p.domain.depth) * p.domain.depth
    @. rate.η *= scale * M
    return true
end
steepen!(v, H, d, f::F) where {F} = (@. v = f((H - d) / d))

# The integrals that stay constant, per unit length and density. The second is the energy of the water in low waves.
function kept(m::Products{T,<:OneWay}, w) where {T}
    p, M = m.p, only(m.factors)
    g, d = p.domain.gravity, p.domain.depth
    set_depth!(m, w.η)
    steepen!(m.v, m.H, d, STEEPENING[p.nonlinearity][2])
    C = speed.(Ref(p), p.k .* d)
    impulse = weighted_square(w.η, inv.(M))
    return (; momentum=sqrt(g * d) * (real(w.η[1]) + 3impulse / 4d),
              energy=g * (impulse / 2 + weighted_square(w.η, C ./ M) / 2 + d^2 * sum(m.v) / length(m.v)))
end
