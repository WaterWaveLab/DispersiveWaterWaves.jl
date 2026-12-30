# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Low waves in both directions obey η_t + (A q + B(ηq))_x = 0 and q_t + (C η + D(q²/2))_x = 0 with multipliers that depend
# on the wavenumber. The form holds the four numbers of a Boussinesq system or the name of a Whitham–Boussinesq system.
struct TwoWay{T<:AbstractFloat,S<:Union{Symbol,NTuple{4,T}}} <: LongWaves{T}
    name::Symbol
    domain::PeriodicBoxDomain{1,T}
    form::S
    τ::T
    k::Vector{T}
    damping::Vector{T}
    noise::Vector{T}
end

const BOUSSINESQ = (peregrine=(0, 0, 0, 1//3), bbm=(0, 1//6, 0, 1//6), bona_smith=(0, 1//3, -1//3, 1//3),
                    nwogu=(1//3 - 39//100, 0, 0, 39//100), beji_nadaoka=(0, 0, -1//15, 2//5))

"""
    Boussinesq(box, form=:peregrine; surface_tension=0, damping=0, noise=0)

Define a system of Boussinesq type for low long waves that run both ways.
Derived as a four-parameter family in [Bona et al. (2002)](@cite:Bona2002),
pp. 285 to 286, with `τ = σ/(ρgd²)` and four numbers of sum 1/3, it reads

```text
η_t + d q_x + (ηq)_x + a d³ q_xxx − b d² η_xxt = 0
q_t + g η_x + (q²/2)_x + (c − τ) g d² η_xxx − d′ d² q_xxt = 0
```

Give the numbers as `form = (a, b, c, d′)` or name a system:

  - `:peregrine`, `(0, 0, 0, 1/3)`, where `q` is the depth-averaged velocity ([Peregrine (1966)](@cite:Peregrine1966), p. 322, Eqs. (1) and (2))
  - `:bbm`, `(0, 1/6, 0, 1/6)`, the coupled equations of Benjamin–Bona–Mahony type ([Bona and Chen (1998)](@cite:Bona1998), p. 192, Eqs. (3) and (4))
  - `:bona_smith`, `(0, 1/3, −1/3, 1/3)` ([Bona and Smith (1976)](@cite:Bona1976), p. 167)
  - `:nwogu`, `(−0.0567, 0, 0, 0.39)`, with the velocity at the height 0.469 `d` ([Nwogu (1993)](@cite:Nwogu1993), p. 622, Eqs. (25a) and (25b))
  - `:beji_nadaoka`, `(0, 0, −1/15, 2/5)`, accurate for shorter waves ([Beji and Nadaoka (1996)](@cite:Beji1996), p. 694, Eqs. (6) and (7))

The equations keep an energy when `b = d′`. The other options are those of
[`SerreGreenNaghdi`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = Boussinesq(PeriodicBoxDomain(60.0, 257; depth=1))
Boussinesq equations, peregrine, on 257 points, length 60.0, depth 1.0

julia> frequency(p, 1) ≈ 1 / sqrt(1 + 1/3)
true
```
"""
function Boussinesq(box::PeriodicBoxDomain{1,T}, form=:peregrine; surface_tension=0, damping=0, noise=0) where {T}
    form isa Symbol && !haskey(BOUSSINESQ, form) && throw(ArgumentError(
        "name one of $(join(repr.(keys(BOUSSINESQ)), ", ")) or give four numbers (got $(repr(form)))"))
    numbers = form isa Symbol ? BOUSSINESQ[form] : form
    numbers isa NTuple{4,Real} && all(x -> isfinite(T(x)), numbers) || throw(ArgumentError(
        "give the four finite numbers (a, b, c, d′) (got $form)"))
    numbers[2] >= 0 && numbers[4] >= 0 || throw(ArgumentError("give b ⩾ 0 and d′ ⩾ 0 (got $form)"))
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    p = TwoWay{T,NTuple{4,T}}(:Boussinesq, box, T.(numbers), τ, k, damping, noise)
    j = findfirst(k -> dispersion(p, k * box.depth) < 0, k)
    j === nothing || throw(ArgumentError(
        "waves of this system with kd = $(round(Float64(k[j] * box.depth); sigdigits=3)) grow in still water, take a ⩽ 0 and c ⩽ 0"))
    return p
end

"""
    WhithamBoussinesq(box, form=:dinvay; surface_tension=0, damping=0, noise=0)

Define a Whitham–Boussinesq system for low waves that run both ways, in which
all small waves travel at the speed of the full equations. With the linear
Dirichlet–Neumann multiplier `K = tanh(kd)/(kd)` ([Craig and Sulem (1993)](@cite:Craig1993),
p. 75, Eq. (2.7)), the three forms compared in
[Dinvay et al. (2019)](@cite:Dinvay2018), pp. 249 and 253, Eqs. (1.3) to (1.6),
(3.16) and (3.17), are

```text
:dinvay          η_t + d q_x + K(ηq)_x = 0       q_t + g K η_x + K(q²/2)_x = 0
:hur_pandey      η_t + d q_x + (ηq)_x = 0        q_t + g K η_x + (q²/2)_x = 0
:aceves_sanchez  η_t + d K q_x + (ηq)_x = 0      q_t + g η_x + (q²/2)_x = 0
```

Surface tension replaces `g` by `g + σk²/ρ`. The variational derivation of the
last system from the water-wave energy appears in
[Moldabayev et al. (2015)](@cite:Moldabayev2015), p. 102, Eqs. (16) and (17);
in it the shortest waves grow wherever the surface lies below still water, and
a run from such a state is refused unless `regime_check` says otherwise. The
options are those of [`SerreGreenNaghdi`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = WhithamBoussinesq(PeriodicBoxDomain(60.0, 257; depth=1))
Whitham–Boussinesq equations, dinvay, on 257 points, length 60.0, depth 1.0

julia> frequency(p, 2) ≈ sqrt(2tanh(2))
true
```
"""
function WhithamBoussinesq(box::PeriodicBoxDomain{1,T}, form=:dinvay; surface_tension=0, damping=0, noise=0) where {T}
    form in (:dinvay, :hur_pandey, :aceves_sanchez) || throw(ArgumentError(
        "name one of :dinvay, :hur_pandey, :aceves_sanchez (got $(repr(form)))"))
    (; k, τ, damping, noise) = setting(box, surface_tension, damping, noise)
    return TwoWay{T,Symbol}(:WhithamBoussinesq, box, form, τ, k, damping, noise)
end

function title(p::TwoWay)
    p.form isa Symbol && return "Whitham–Boussinesq equations, $(p.form)"
    j = findfirst(==(p.form), map(x -> oftype(p.form, x), values(BOUSSINESQ)))
    return "Boussinesq equations, " * (j === nothing ? "(a, b, c, d′) = $(p.form)" : string(keys(BOUSSINESQ)[j]))
end

# The numbers A/d, B, C/g and D for x = kd.
function symbols(p::TwoWay{T,Symbol}, x) where {T}
    K, stiff = tanh_ratio(x), 1 + p.τ * x^2
    p.form === :dinvay && return one(x), K, K * stiff, K
    p.form === :hur_pandey && return one(x), one(x), K * stiff, one(x)
    return K, one(x), stiff, one(x)
end
function symbols(p::TwoWay{T,NTuple{4,T}}, x) where {T}
    a, b, c, d = p.form
    B, D = 1 / (1 + b * x^2), 1 / (1 + d * x^2)
    return (1 - a * x^2) * B, B, (1 - (c - p.τ) * x^2) * D, D
end
conservative(p::TwoWay) = p.form isa Symbol || p.form[2] == p.form[4]
function dispersion(p::TwoWay, x)
    A, _, C, _ = symbols(p, x)
    return A * C
end

products(::TwoWay) = 3
function linear_flux(p::TwoWay)
    s = symbols.(Ref(p), p.k .* p.domain.depth)
    return p.domain.depth .* getindex.(s, 1), p.domain.gravity .* getindex.(s, 3)
end
function multipliers(p::TwoWay)
    s = symbols.(Ref(p), p.k .* p.domain.depth)
    return getindex.(s, 2), getindex.(s, 4)
end
# A pressure acts beside g η, with the same multiplier.
gusts(p::TwoWay) = (0, @. p.k * p.noise * $(last(linear_flux(p))) / (p.domain.gravity * (1 + p.τ * (p.k * p.domain.depth)^2)))

function flux!(rate, m::Products{T,<:TwoWay}, w) where {T}
    B, D = m.factors
    to_points!(m.v, m, w.q)
    @. m.H = _square(m.v) / 2
    to_waves!(rate.q, m, m.H)
    to_points!(m.H, m, w.η)
    m.H .*= m.v
    to_waves!(rate.η, m, m.H)
    rate.η .*= B
    rate.q .*= D
    return true
end

# The state whose flux of water A q + B(ηq) is H u. Divided by B this is a symmetric system for q.
function state(p::TwoWay, η, û)
    m, q = Products(p), similar(û)
    set_depth!(m, η) || throw(dry(m))
    to_points!(m.v, m, û)
    m.v .*= m.H
    b = to_waves!(similar(û), m, m.v)
    b ./= first(m.factors)
    A = first(linear_flux(p)) ./ first(m.factors)
    carry!(b, m, a) = (to_points!(m.v, m, a); m.v .*= m.H; to_waves!(b, m, m.v); @. b += (A - p.domain.depth) * a)
    divide!(b, m, a) = (@. b = a / A)
    conjugate_gradients!(q, b, m, carry!, divide!, ntuple(_ -> similar(û), 4)) || throw(ArgumentError(
        "no velocity variable of this system gives such a flow, since its short waves grow where the surface lies below still water"))
    return (; η, q)
end

# The integrals that stay constant when B = D, per unit length and density.
function kept(m::Products{T,<:TwoWay}, w) where {T}
    p, B = m.p, first(m.factors)
    A, C = linear_flux(p)
    to_points!(m.H, m, w.η)
    to_points!(m.v, m, w.q)
    kinetic = weighted_square(w.q, A ./ B) / 2 + sum(j -> m.H[j] * m.v[j]^2, eachindex(m.H)) / 2length(m.H)
    return (; momentum=p.domain.depth * real(w.q[1]) + mean_product(w.η, w.q ./ B),
              energy=kinetic + weighted_square(w.η, C ./ B) / 2)
end
