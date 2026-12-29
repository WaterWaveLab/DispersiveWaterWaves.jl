# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Every model holds its name, the box, the wavenumbers and the rates of damping and noise. It is one of three kinds: the
# equations for one direction (oneway.jl), those with products of two fields (twoway.jl) and those with every power of
# the elevation (serre.jl). A state holds the coefficients of η, and of a velocity variable q when waves run both ways.
abstract type LongWaves{T<:AbstractFloat} <: AbstractDispersiveProblem{1,T} end

Base.:(==)(p::LongWaves, q::LongWaves) =
    typeof(p) == typeof(q) && all(name -> getfield(p, name) == getfield(q, name), fieldnames(typeof(p)))
Base.hash(p::LongWaves, h::UInt) =
    foldl((h, name) -> hash(getfield(p, name), h), fieldnames(typeof(p)); init=hash(nameof(typeof(p)), h))

function Base.show(io::IO, p::LongWaves)
    print(io, title(p))
    iszero(p.τ) || print(io, ", surface tension ", p.τ * p.domain.density * p.domain.gravity * p.domain.depth^2)
    print(io, ", on ", only(p.domain.sizes), " points, length ", only(p.domain.lengths), ", depth ", p.domain.depth)
end

_physical_number(x) = x isa Real && !(x isa Bool)
function _finite_wave(::Type{T}, x, name) where {T}
    _physical_number(x) && isfinite(T(x)) || throw(ArgumentError("give a finite real $name"))
    return T(x)
end

# A scalar denotes a wave along x, including on a horizontal plane.
function _wave_components(::Val{D}, ::Type{T}, k) where {D,T}
    k isa Tuple && length(k) != D && throw(ArgumentError("give $D wavenumber components"))
    kx = _finite_wave(T, k isa Tuple ? first(k) : k, "wavenumber")
    ky = D == 2 && k isa Tuple ? _finite_wave(T, last(k), "wavenumber") : zero(T)
    return abs(kx), abs(ky)
end
_wave_number(dim,T,k) = hypot(_wave_components(dim,T,k)...)

# Keep the square root of each quadratic separate. The frequency may be
# representable even when k² overflows or the squared phase speed vanishes.
function _rational_frequency(k,d,g,a,b)
    x = k*d
    num = a < 0 ? sqrt(1 + a*x*x) : hypot(one(x),sqrt(a)*x)
    den = hypot(one(x),sqrt(b)*x)
    return (k/den)*num*sqrt(g)*sqrt(d)
end

# What every model takes from its box and options: the wavenumbers, the Bond number τ = σ/(ρgd²) and the two rates.
function setting(box::PeriodicBoxDomain{1,T}, surface_tension, damping, noise) where {T}
    isfinite(box.depth) || throw(ArgumentError(
        "these are long-wave equations, give the box a finite depth, for example PeriodicBoxDomain(L, n; depth=1)"))
    n = only(box.sizes)
    n >= 3 || throw(ArgumentError("give the box at least 3 points (got $n)"))
    _physical_number(surface_tension) && isfinite(T(surface_tension)) && surface_tension >= 0 ||
        throw(ArgumentError("give a finite surface tension ⩾ 0 in N/m, with the density of the box in kg/m³ (got $surface_tension)"))
    k = T[2T(π) / only(box.lengths) * j for j in 0:(n - 1) ÷ 2]
    return (; k, τ=T(surface_tension) / box.density / box.gravity / box.depth^2,
            damping=rates(damping, k, "damping"), noise=rates(noise, k, "noise"))
end

function rates(given, k::Vector{T}, name) where {T}
    positive = @view k[2:end]
    v = given isa Number ? fill(given, length(positive)) :
        given isa AbstractVector ? collect(given) :
        applicable(given, k[end]) ? map(given, positive) :
        throw(ArgumentError("give $name as a number, a function of the wavenumber or a vector"))
    length(v) == length(positive) || throw(DimensionMismatch(
        "$name has $(length(v)) entries, give $(length(positive)), one for each wavenumber above zero"))
    all(x -> _physical_number(x) && isfinite(T(x)) && x >= 0, v) ||
        throw(ArgumentError("give finite nonnegative values of $name"))
    return T[0; v]
end

domain(p::LongWaves) = p.domain
bathymetry(p::LongWaves) = p.domain.depth
bathymetry(p::LongWaves, x) = p.domain.depth
closed(p) = all(iszero, p.damping) && all(iszero, p.noise)
function capabilities(p::LongWaves)
    free = closed(p)
    return SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain, arbitrary_precision=true,
        time_reversible=free && both_ways(p), conserves_energy=free && conservative(p),
        conserves_momentum=free && conservative(p), well_balanced=true)
end
both_ways(p) = true
conservative(p) = true

"""
    surface_nodes(p)
    surface_nodes(p, w)

Return the positions of the grid from zero up to the period, without its right
end. With a state return `(x, z)`, the points of the surface. These uniformly
spaced collocation nodes support the Fourier spectral representation of each
periodic field ([Gottlieb and Orszag (1977)](@cite:Gottlieb1977);
[Shen et al. (2011)](@cite:Shen2011), Chapter 2).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> surface_nodes(SerreGreenNaghdi(PeriodicBoxDomain(10.0, 5; depth=1))) == 0:2:8
true
```
"""
surface_nodes(p::LongWaves) = (n = only(p.domain.sizes); [only(p.domain.lengths) * j / n for j in 0:n-1])
surface_nodes(p::LongWaves, w) = surface_nodes(p), surface_elevation(p, w)

"""
    frequency(p, k)

Return the angular frequency `ω` of a small wave of angular wavenumber `k` in
the equations `p`. The full water-wave equations give
`√((g k + σ k³/ρ) tanh(kd))` ([Lannes (2013)](@cite:Lannes2013)), which is
matched exactly by the full-dispersion models of [Whitham (1967)](@cite:Whitham1967a),
[Dinvay et al. (2019)](@cite:Dinvay2018) and [Duchêne et al. (2017)](@cite:Duchene2017).
The number is positive except in the equation of
[Korteweg and de Vries (1895)](@cite:Korteweg1895), p. 428, where the crests of
gravity waves shorter than `2πd/√6` run the wrong way.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> box = PeriodicBoxDomain(10.0, 5; depth=1);

julia> ω = [frequency(p, 1) for p in (KortewegDeVries(box), SerreGreenNaghdi(box), Whitham(box))];

julia> round.(ω ./ sqrt(tanh(1)) .- 1; digits=4) .+ 0.0
3-element Vector{Float64}:
 -0.0451
 -0.0076
  0.0
```
"""
function frequency(p::LongWaves{T}, k) where {T}
    K = _wave_number(Val(1),T,k)
    x = K * p.domain.depth
    if p isa SerreGreenNaghdi && p.name !== :WhithamGreenNaghdi && x > sqrt(floatmax(T))
        return _rational_frequency(K,p.domain.depth,p.domain.gravity,p.β/2+p.τ,p.γ)
    end
    return x * sqrt(p.domain.gravity / p.domain.depth) * speed(p, x)
end

# Speeds of small waves in units of √(gd), for x = kd ⩾ 0. The one of the full equations and tanh(x)/x come first.
exact_speed(p, x) = iszero(p.τ) ? sqrt(tanh_ratio(x)) : hypot(one(x),sqrt(p.τ)*x)*sqrt(tanh_ratio(x))
tanh_ratio(x) = iszero(x) ? one(x) : tanh(x) / x
speed(p::LongWaves, x) = sqrt(dispersion(p, x))

"""
    coefficients(p, η, u)
    coefficients(p, η)

Return the state of a wave whose elevation is `η` and whose depth-averaged
velocity is `u`. Give each as a function of `x`, a number or a vector of values
on `surface_nodes(p)`. An equation for waves that run one way takes `η` alone,
from which the velocity follows.

The state holds the Fourier spectral coefficients
([Gottlieb and Orszag (1977)](@cite:Gottlieb1977); [Shen et al. (2011)](@cite:Shen2011),
Chapter 2; computed via FFTW, [Frigo and Johnson (2005)](@cite:Frigo2005)) of `η`
and of the velocity variable `q` of the equations for the wavenumbers
`0, 1, …` of the box, the first being the mean. Negative wavenumbers have the
conjugate numbers. An even number of points leaves out the shortest wave of the
grid, which has no direction. In the bidirectional models, recovering `q` from
`u` solves a symmetric positive definite projected linear system by
preconditioned conjugate gradients ([Hestenes and Stiefel (1952)](@cite:Hestenes1952),
p. 411; depth-ratio conditioning by [Kantorovich (1948)](@cite:Kantorovich1948),
pp. 142 to 143).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(2π, 9; depth=1));

julia> w = coefficients(p, x -> cos(x) / 10, 0);

julia> w.η[2] ≈ 0.05, iszero(w.q)
(true, true)
```
"""
coefficients(p::LongWaves, η, u) = both_ways(p) ? state(p, spectrum(p, η, "η"), spectrum(p, u, "u")) : throw(ArgumentError(
    "the velocity follows from the elevation in an equation for waves that run one way, write coefficients(p, η)"))
coefficients(p::LongWaves, η) = both_ways(p) ? throw(ArgumentError(
    "waves of these equations run both ways, write coefficients(p, η, u) with the depth-averaged velocity u")) : (; η=spectrum(p, η, "η"))

function spectrum(p::LongWaves{T}, given, name) where {T}
    x = surface_nodes(p)
    v = given isa Number ? fill(given, length(x)) :
        given isa AbstractVector ? given :
        applicable(given, first(x)) ? map(given, x) :
        throw(ArgumentError("give $name as a function of x, a number or a vector"))
    length(v) == length(x) || throw(DimensionMismatch("$name has $(length(v)) values, give $(length(x)), one for each node"))
    all(y -> y isa Real && isfinite(T(y)), v) || throw(ArgumentError("give finite real values of $name"))
    # A transform of a constant can leave a sea made entirely of rounding errors.
    if allequal(v)
        flat = zeros(Complex{T}, length(p.k))
        flat[1] = first(v)
        return flat
    end
    half = zeros(Complex{T}, length(v) ÷ 2 + 1)
    mul!(half, first(real_transforms(T, length(v))), Vector{T}(v))
    return half[1:length(p.k)] ./ length(v)
end

function check_state(p::LongWaves{T}, w) where {T}
    names, call = both_ways(p) ? ((:η, :q), "a state (; η, q)") : ((:η,), "a state (; η)")
    w isa NamedTuple && keys(w) == names && all(a -> a isa AbstractVector{Complex{T}} && axes(a) == axes(p.k), w) ||
        throw(ArgumentError("give $call of $(length(p.k)) coefficients in Complex{$T} for each field, made by coefficients(p, η$(both_ways(p) ? ", u" : ""))"))
    all(a -> all(isfinite, a), w) || throw(ArgumentError("the state holds infinite or undefined coefficients"))
    all(a -> isreal(first(Array(view(a, 1:1)))), w) || throw(ArgumentError("the first coefficient of a field is its mean, make it real"))
end
host(w) = map(a -> a isa Vector ? a : Array(a), w)
