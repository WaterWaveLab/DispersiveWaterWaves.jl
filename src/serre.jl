# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SerreGreenNaghdi(box; β=0, surface_tension=0, damping=0, noise=0)

Define the Serre–Green–Naghdi equations over a flat bed on the periodic
interval `box`, a `PeriodicBoxDomain` of finite depth `d`. The unknowns are
the elevation `η` and the velocity variable `q`, with `H = d + η` and the
depth-averaged velocity `u`:

```text
H q = H u − (1/3 + β/2)(H³ u_x)_x
η_t + (H u)_x = 0
q_t + (q u + g η − u²/2 − (1/2 + 3β/4) H² u_x² − (β g/2)(H² H_xx + H H_x²))_x = 0
```

With `β = 0` these are the classical equations of
[Serre (1953)](@cite:Serre1953a), p. 860, Eq. (22),
[Su and Gardner (1969)](@cite:Su1969), p. 536, and
[Green and Naghdi (1976)](@cite:Green1976), p. 244, whose large-time
well-posedness in 1D was proved in [Israwi (2011)](@cite:Israwi2011), p. 89,
Theorem 1. With `β > 0` they form the conservative dispersion-improved family
of [Clamond et al. (2017)](@cite:Clamond2015c), pp. 249 to 251, where
`β = 2/15` matches the linear speed of the full equations through `(kd)⁴`. For
every other positive `β` the check at the start of [`evolve!`](@ref) uses the
speed of that choice. A negative `β` would make some waves grow in still water
and is refused.

A `surface_tension` `σ` in N/m, with the density `ρ` of the box in kg/m³, adds
the pressure `−(σ/ρ)(η_x/√(1 + η_x²))_x` beside `g η`.

The keyword `damping` is a rate per second for both fields and `noise` is the
amplitude, in m²/(s√s), of a random surface pressure divided by the density
(yielding stationary linear spectra via Itô calculus; see
[Gardiner (2004)](@cite:Gardiner2004), pp. 96 to 98 and 106 to 107).
Give each as a number, a function of the angular wavenumber `k > 0` or a vector
for the wavenumbers `1, 2, …` of the box. The mean level is neither damped nor
forced. For numbers of higher precision than `Float64` load GenericFFT.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(40f0, 128; depth=2, gravity=9.81f0); β=2/15)
Serre–Green–Naghdi equations, β = 0.13333334, on 128 points, length 40.0, depth 2.0

julia> eltype(surface_nodes(p))
Float32
```
"""
struct SerreGreenNaghdi{T<:AbstractFloat} <: LongWaves{T}
    name::Symbol
    domain::PeriodicBoxDomain{1,T}
    β::T                                        # the factor of (g/2)(H² H_xx + H H_x²) in the flux of q
    γ::T                                        # the factor of (H³ u_x)_x in H q
    τ::T
    k::Vector{T}
    κ::Vector{T}                                # k times the factor F of the full dispersion, one elsewhere
    damping::Vector{T}
    noise::Vector{T}
end

function SerreGreenNaghdi(box::PeriodicBoxDomain{1,T}; β=0, surface_tension=0, damping=0, noise=0) where {T}
    β isa Real && isfinite(T(β)) && β >= 0 || throw(ArgumentError(
        "give a finite number β ⩾ 0, zero for the classical equations and 2/15 for the improved ones (got $β)"))
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    return SerreGreenNaghdi{T}(:SerreGreenNaghdi, box, β, T(1) / 3 + T(β) / 2, τ, k, k, damping, noise)
end

"""
    RegularisedSaintVenant(box; ε=1/2, surface_tension=0, damping=0, noise=0)

Define the regularised Saint-Venant equations. Derived in
[Clamond and Dutykh (2018)](@cite:Clamond2018), p. 240, Eqs. (18) to (25),
they carry all small waves at the hydrostatic speed `√(gd)`, as in the shallow
water equations, while a conservative regularisation term of size `ε > 0`
spreads each bore over a few depths:

```text
H q = H u − ε(H³ u_x)_x
η_t + (H u)_x = 0
q_t + (q u + g η − u²/2 − (3ε/2) H² u_x² − ε g (H² H_xx + H H_x²))_x = 0
```

They serve for bores and have no smooth solitary wave, only cusped profiles and
weakly singular shocks ([Pu et al. (2018)](@cite:Pu2018), pp. 1361 to 1363).
The slope of a smooth wave of arbitrarily small energy can become vertical in a
finite time ([Liu et al. (2019)](@cite:Liu2019), pp. 4366 to 4367, Theorem 5.2).
The last coefficients of the state then no longer fall, and the run is not to
be trusted beyond that time. The other options are those of
[`SerreGreenNaghdi`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = RegularisedSaintVenant(PeriodicBoxDomain(40.0, 128; depth=1); ε=0.3)
regularised Saint-Venant equations, ε = 0.3, on 128 points, length 40.0, depth 1.0

julia> frequency(p, 2) ≈ 2 && frequency(p, 20) ≈ 20
true
```
"""
function RegularisedSaintVenant(box::PeriodicBoxDomain{1,T}; ε=1//2, surface_tension=0, damping=0, noise=0) where {T}
    ε isa Real && isfinite(T(ε)) && T(ε) > 0 || throw(ArgumentError("give a finite number ε > 0 (got $ε)"))
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    return SerreGreenNaghdi{T}(:RegularisedSaintVenant, box, 2T(ε), ε, τ, k, k, damping, noise)
end

"""
    WhithamGreenNaghdi(box; surface_tension=0, damping=0, noise=0)

Define the Whitham–Green–Naghdi equations. Built with the dispersion-improving
operator introduced for two layers in [Duchêne et al. (2016)](@cite:Duchene2016)
and formulated for one layer in [Duchêne et al. (2017)](@cite:Duchene2017),
pp. 1059 to 1060, Eq. (1.1), they keep every power of the elevation while all
small waves travel at the speed of the full equations:

```text
H q = H u − (1/3) ∂ₓF(H³ F u_x)
η_t + (H u)_x = 0
q_t + (q u + g η − u²/2 − H² (F u_x)²/2)_x = 0
```

Here `F` multiplies the wave of wavenumber `k` by the number with
`F² = 3/(x tanh x) − 3/x²`, `x = kd`, and `F = 1` recovers the classical
equations of [Serre (1953)](@cite:Serre1953a) and
[Green and Naghdi (1976)](@cite:Green1976). The options are those of
[`SerreGreenNaghdi`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = WhithamGreenNaghdi(PeriodicBoxDomain(40.0, 128; depth=1))
Whitham–Green–Naghdi equations, on 128 points, length 40.0, depth 1.0

julia> frequency(p, 3) ≈ sqrt(3tanh(3))
true
```
"""
function WhithamGreenNaghdi(box::PeriodicBoxDomain{1,T}; surface_tension=0, damping=0, noise=0) where {T}
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    return SerreGreenNaghdi{T}(:WhithamGreenNaghdi, box, 0, T(1) / 3, τ, k, strain(k, box.depth), damping, noise)
end
strain(k, d) = @. k * sqrt(full_factor(k * d))

function title(p::SerreGreenNaghdi)
    p.name === :SerreGreenNaghdi && return "Serre–Green–Naghdi equations, β = $(p.β)"
    p.name === :RegularisedSaintVenant && return "regularised Saint-Venant equations, ε = $(p.γ)"
    return "Whitham–Green–Naghdi equations"
end

# F² = 3(x coth x − 1)/x². For small x the difference loses its digits, and the continued fraction of Lambert,
# x coth x = 1 + x²/(3 + x²/(5 + …)), has only positive terms.
function full_factor(x::T) where {T}
    x > 1 && return 3 * (x / tanh(x) - 1) / x^2
    tail = zero(T)
    for j in 8+precision(T)÷8:-1:2
        tail = x^2 / (2j + 1 + tail)
    end
    return 3 / (3 + tail)
end

# Squared phase speed in units of gd. Divide both polynomials by (kd)² for short waves.
function dispersion(p::SerreGreenNaghdi, x)
    F² = p.name === :WhithamGreenNaghdi ? full_factor(x) : one(x)
    a, b = x <= 1 ? (one(x), x^2) : (inv(x)^2, one(x))
    return (a + (p.β / 2 + p.τ) * b) / (a + p.γ * F² * b)
end

# The state with the given coefficients of the elevation and of the velocity.
function state(p::SerreGreenNaghdi, η, û)
    motion, q = Motion(p), similar(û)
    set_depth!(motion, η) || throw(dry(motion))
    find_variable!(q, motion, û) || throw(ArgumentError("the velocity could not be converted, look for a depth close to zero"))
    return (; η, q)
end
