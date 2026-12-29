# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export CubicWhitham, SqrtWhitham, FornbergWhitham, ExtendedKdVWhitham
export WhithamOstrovsky, FractionalKdV, WhithamKP, BidirectionalWhitham

# Scale horizontal distances and elevations by d and speeds by √(gd).
# The two nonlinear coefficients multiply ζ ζ_x and ζ² ζ_x.
struct _ScalarLaw{T}
    quadratic::T
    cubic::T
    parameter::T
end
const _ScalarWave{D,T} = _SpectralWave{D,T,_ScalarLaw{T}}
function _scalar_wave(name,box::PeriodicBoxDomain{D,T},a,b,s,σ,damping,noise;topography=nothing) where {D,T}
    law = _ScalarLaw(_finite_wave(T,a,"quadratic coefficient"),_finite_wave(T,b,"cubic coefficient"),
                     _finite_wave(T,s,"model parameter"))
    return _spectral_wave(name,box,law,σ,damping,noise;topography)
end
both_ways(::_ScalarWave) = false
_weak(p::_ScalarWave) = !(p.name in (:SqrtWhitham,:CamassaHolm,:FractionalKdV))
conservative(p::_ScalarWave) = p.name !== :ExtendedKdVWhitham
_degree(p::_ScalarWave) = p.name === :SqrtWhitham ? 6 : 4

"""
    CubicWhitham(box; vorticity=0, surface_tension=0, damping=0, noise=0)

Use the positive gravity branch over a shear current `U(z) = Ωz`, with
`vorticity = Ω` in inverse seconds. Expand the long-wave speed of
[Kharif et al. (2017)](@cite:Kharif2017), Eq. (7), through second order
in elevation. At zero shear the result is Eq. (6) of
[Carter et al. (2023)](@cite:Carter2023a). The linear capillary term
uses [Hur and Johnson (2015)](@cite:Hur2015), Eqs. (1.5) and (1.6),
with the opposite sign convention for shear. The pure cubic and mixed
normalisations of [Flamarion and Pelinovsky (2024)](@cite:Flamarion2024)
and [Flamarion and Pelinovsky (2025)](@cite:Flamarion2025) use rescaled fields.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = CubicWhitham(b; vorticity=1);

julia> frequency(p,1) ≈ sqrt(tanh(1)+tanh(1)^2/4)-tanh(1)/2
true
```
"""
function CubicWhitham(box::PeriodicBoxDomain{1,T};vorticity=0,surface_tension=0,damping=0,noise=0) where {T}
    Ω = _finite_wave(T,vorticity,"shear")*sqrt(box.depth/box.gravity)
    R = sqrt(4+Ω^2)
    return _scalar_wave(:CubicWhitham,box,(3+Ω^2)/R,-(6+Ω^2)/(2R^3),Ω,surface_tension,damping,noise)
end

"""
    SqrtWhitham(box; surface_tension=0, damping=0, noise=0)

Retain the nonlinear speed increment `3(√(gH) − √(gd))` of
[Carter (2018)](@cite:Carter2018), Eq. (12), with the capillary symbol
of [Dinvay et al. (2017)](@cite:Dinvay2017), Eq. (1.2). The water
column must stay positive.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = SqrtWhitham(b);

julia> frequency(p,2) ≈ sqrt(2tanh(2))
true
```
"""
SqrtWhitham(box::PeriodicBoxDomain{1};surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:SqrtWhitham,box,0,0,0,surface_tension,damping,noise)

"""
    FornbergWhitham(box; damping=0, noise=0)

Choose the exponential kernel with unit dimensionless inverse length
in [Fornberg and Whitham (1978)](@cite:Fornberg1978), Eqs. (27) and (29).
The nonlinear transport has coefficient `3/2` and the linear phase speed
is `√(gd)/(1 + (kd)²)`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = FornbergWhitham(b);

julia> frequency(p,1) ≈ 0.5
true
```
"""
FornbergWhitham(box::PeriodicBoxDomain{1};damping=0,noise=0) =
    _scalar_wave(:FornbergWhitham,box,3//2,0,0,0,damping,noise)

"""
    ExtendedKdVWhitham(box; surface_tension=0, damping=0, noise=0)

Keep the nonlinear dispersive terms and the Serre linear dispersion
of [Martin et al. (2026)](@cite:Martin2026), Table 1, first row, and
Eqs. (31) and (37). The computation uses laboratory coordinates. Optional
surface tension modifies only the linear restoring force.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = ExtendedKdVWhitham(b);

julia> frequency(p,1) ≈ sqrt(3/4)
true
```
"""
ExtendedKdVWhitham(box::PeriodicBoxDomain{1};surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:ExtendedKdVWhitham,box,3//2,-3//8,0,surface_tension,damping,noise)

"""
    WhithamOstrovsky(box; coriolis=0, cubic=0, surface_tension=0, damping=0, noise=0)

Use the rotating equation of [Flamarion and Pelinovsky (2026)](@cite:Flamarion2026),
Eqs. (2) and (4). The Coriolis frequency `f` in inverse seconds adds
`f²/(2k√(gd))` to the frequency. For nonzero rotation the mean must
vanish. The dimensionless cubic coefficient multiplies `ζ² ζ_x` for
`ζ = η/d` in the water-wave scaling with quadratic coefficient `3/2`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = WhithamOstrovsky(b; coriolis=0.1);

julia> frequency(p,1) ≈ sqrt(tanh(1))+0.005
true
```
"""
WhithamOstrovsky(box::PeriodicBoxDomain{1};coriolis=0,cubic=0,surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:WhithamOstrovsky,box,3//2,cubic,coriolis,surface_tension,damping,noise)

"""
    FractionalKdV(box; α=1, nonlinearity=:quadratic, damping=0, noise=0)

Replace the KdV dispersion by a fractional power as in
[Klein et al. (2022)](@cite:Klein2022), Eq. (1.1). Choose `0 < α ⩽ 2` and
`:quadratic` or `:cubic`. The laboratory phase speed is `√(gd)(1 − |kd|^α/6)`.
The endpoints `α = 1` and `α = 2` give the Benjamin–Ono and KdV dispersions
up to the choice of scales and moving frame.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = FractionalKdV(b; α=2);

julia> frequency(p,1) ≈ frequency(KortewegDeVries(b),1)
true
```
"""
function FractionalKdV(box::PeriodicBoxDomain{1};α=1,nonlinearity=:quadratic,damping=0,noise=0)
    _physical_number(α) && 0 < α <= 2 || throw(ArgumentError("use 0 < α ⩽ 2"))
    nonlinearity in (:quadratic,:cubic) || throw(ArgumentError("use :quadratic or :cubic"))
    a,b = nonlinearity === :quadratic ? (3//2,0) : (0,1)
    return _scalar_wave(:FractionalKdV,box,a,b,α,0,damping,noise)
end

"""
    WhithamKP(box2d; surface_tension=0, damping=0, noise=0)

Propagate a weakly transverse wave along the x axis using
[Lannes (2013)](@cite:Lannes2013), Eq. (7.73). The linear frequency
uses the radial wavenumber. The x average must be independent of y.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain((20.0, 20.0), (17, 17); depth=1, gravity=1);

julia> p = WhithamKP(b);

julia> frequency(p,3,4) ≈ sqrt(5tanh(5))
true
```
"""
WhithamKP(box::PeriodicBoxDomain{2};surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:WhithamKP,box,3//2,0,0,surface_tension,damping,noise)

_rotating(p) = p.name in (:Ostrovsky,:WhithamOstrovsky) && !iszero(p.law.parameter)
function _check_modes(p::_ScalarWave{D},w) where {D}
    _rotating(p) && !iszero(w.η[1]) && throw(ArgumentError("rotation requires zero mean"))
    D == 2 && any(i -> iszero(p.grid.axes[1][i]) && !iszero(w.η[i]),2:length(p.k)) &&
        throw(ArgumentError("the x average must be independent of y"))
    return nothing
end
function _initial_scalar(p::_ScalarWave{D,T},η) where {D,T}
    if D == 2 || _rotating(p)
        dead = D == 2 ? (iszero.(p.grid.axes[1]) .& .!iszero.(p.k)) : iszero.(p.k)
        maximum(abs,η[dead]) <= 64eps(T)*max(p.domain.depth,maximum(abs,η)) ||
            throw(ArgumentError(D == 1 ? "rotation requires zero mean" : "the x average must be independent of y"))
        η[dead] .= 0
    end
    p.name === :SqrtWhitham && _depth(p,_quadrature(p),η)
    return (;η)
end
function _omega(p::_ScalarWave,kx,ky)
    iszero(kx) && return zero(kx)
    d,g,s = p.domain.depth,p.domain.gravity,p.law.parameter
    c,x = sqrt(g*d),kx*d
    name = p.name
    if name === :CubicWhitham
        K = tanh_ratio(x)
        z = s*K/2
        h = K + p.τ*(K*x)*x
        return c*kx*(z > 0 ? h/(sqrt(h+z^2)+z) : sqrt(h+z^2)-z)
    elseif name === :FornbergWhitham
        return c*kx/(1+x^2)
    elseif name === :ExtendedKdVWhitham
        return _rational_frequency(kx,d,g,p.τ,one(x)/3)
    elseif name === :FractionalKdV
        return c*kx*(1-x^s/6)
    elseif name === :WhithamKP
        k = hypot(kx,ky)
        return c*k*exact_speed(p,k*d)
    elseif name === :CamassaHolm
        return s*kx/(1+x^2)
    elseif name === :KadomtsevPetviashvili
        return c*(kx*(1-x^2/6)+s*ky^2/(2kx))
    elseif name === :ForcedKdV
        return c*kx*(s-1+(1-3p.τ)*x^2/6)
    end
    C = name in (:Gardner,:Ostrovsky) ? 1-(1-3p.τ)*x^2/6 : exact_speed(p,x)
    return c*kx*C + (_rotating(p) ? s^2/(2c*kx) : zero(kx))
end
_scalar_frequencies(p) = map((k...) -> _omega(p,abs(first(k)),length(k)==1 ? zero(first(k)) : abs(last(k))),p.grid.axes...)
linear_part(p::_ScalarWave) = DiagonalLinear(.-p.damping .- im .* _scalar_frequencies(p))
function _error_model(p::_ScalarWave)
    # Compare the gravity branch in the water frame. Rotation and frame
    # translation have to be the same on both sides of the comparison.
    p.name in (:CubicWhitham,:WhithamKP,:SqrtWhitham,:WhithamOstrovsky,:FractionalKdV,:CamassaHolm) && return zero
    if p.name in (:Gardner,:Ostrovsky,:ForcedKdV,:KadomtsevPetviashvili)
        return x -> (1-(1-3p.τ)*x^2/6)/exact_speed(p,x)-1
    end
    return x -> (p.name === :ExtendedKdVWhitham ? sqrt((1+p.τ*x^2)/(1+x^2/3)) : inv(1+x^2))/exact_speed(p,x)-1
end
function _pressure(p::_ScalarWave,w)
    g,d = p.domain.gravity,p.domain.depth
    amplitude = abs.(_scalar_frequencies(p)) .* p.noise ./ (2g .* (1 .+ p.τ .* (d .* p.k).^2))
    return WhiteNoise(amplitude)
end

# Write the nonlinear terms as a flux so that no rounding residue can
# build up at zero frequency, even in the presence of rotation.
function _scalar_flux(p,m,η)
    d = p.domain.depth
    c = sqrt(p.domain.gravity*d)
    k = first(p.grid.axes)
    u = _values(m,η)
    if p.name === :CamassaHolm
        ux = _values(m,im .* k .* η)
        return _modes(m,u.^2 ./ 2) .+ _modes(m,u.^2 .+ (d^2/2) .* ux.^2) ./ (1 .+ (k .* d).^2)
    end
    ζ = u ./ d
    if p.name === :SqrtWhitham
        minimum(ζ) > -1 || throw(DomainError(minimum(ζ),"the square-root speed requires positive depth"))
        return (c*d) .* _modes(m,STEEPENING.full[1].(ζ))
    end
    f = @. (p.law.quadratic/2 + p.law.cubic/3*ζ)*ζ^2
    if p.name === :ExtendedKdVWhitham
        zx = _values(m,im .* k .* η)
        zxx = _values(m,.-d .* k.^2 .* η)
        @. f += (5ζ*zxx/12 + 13zx^2/48)
    end
    F = (c*d) .* _modes(m,f)
    p.name === :ForcedKdV && (F .-= c/2 .* p.bed)
    return F
end
function _remainder(p::_ScalarWave,m,L,w)
    return (; η=.-im .* first(p.grid.axes) .* _scalar_flux(p,m,w.η))
end
function _rhs(p::_ScalarWave,m,w)
    return (; η=.-im .* (_scalar_frequencies(p) .* w.η .+ first(p.grid.axes) .* _scalar_flux(p,m,w.η)))
end
function _velocity_modes(p::_ScalarWave,m,w)
    p.name === :CamassaHolm && return (w.η,)
    k,ω = first(p.grid.axes),_scalar_frequencies(p)
    C = map((x,y) -> iszero(x) ? sqrt(p.domain.gravity*p.domain.depth) : y/x,k,ω)
    Q = C .* w.η .+ _scalar_flux(p,m,w.η)
    H = _depth(p,m,w.η)
    u = _modes(m,_values(m,Q) ./ H)
    return length(p.grid.axes)==1 ? (u,) : (u,zero(u))
end
function _invariants(p::_ScalarWave,m,w)
    p.name === :CamassaHolm && return _ch_integrals(p,m,w)
    conservative(p) || return (;)
    d,g = p.domain.depth,p.domain.gravity
    c = sqrt(g*d)
    ζ = _values(m,w.η) ./ d
    n = p.name === :SqrtWhitham ? STEEPENING.full[2].(ζ) :
        (@. ζ^3*(p.law.quadratic/6 + p.law.cubic*ζ/12))
    R = map((k,ω) -> iszero(k) ? one(k) : ω/(c*k),first(p.grid.axes),_scalar_frequencies(p))
    I = mean_product(w.η,w.η)
    E = g*(mean_product(w.η,R .* w.η)/2 + d^2*_average(n))
    p.name === :ForcedKdV && return (; energy=E-g*mean_product(p.bed,w.η)/2)
    return (; momentum=c*(real(w.η[1])+3I/(4d)),energy=E+g*I/2)
end

struct _PairLaw{T}
    form::Symbol
    abcd::NTuple{4,T}
    coupled::Bool
end
const _WavePair{D,T} = _SpectralWave{D,T,_PairLaw{T}}
const _whitham_forms = (:dinvay,:right_left,:aceves_sanchez,:hur_pandey,:matsuno)

"""
    BidirectionalWhitham(box, form=:dinvay; coupled=true, surface_tension=0, damping=0, noise=0)

Choose one of five systems from [Dinvay et al. (2019)](@cite:Dinvay2018),
Section 3. The forms `:dinvay` and `:right_left` share Euler dispersion
but use different nonlinear multipliers. For the latter, `η = r + s` and
`q = √(g/d)(r − s)` in the coupled gravity equations (3.19) and (3.20).
Setting `coupled=false` drops the interaction energy (3.21) to give
the two independent equations (3.23) and (3.24) along a line.
The form `:aceves_sanchez` uses [Moldabayev et al. (2015)](@cite:Moldabayev2015),
Eqs. (16) and (17). The form `:hur_pandey` uses Eq. (1.4) of
[Claassen and Johnson (2018)](@cite:Claassen2018). The form `:matsuno`
keeps the quadratic vertical velocity terms in Eqs. (3.12) and (3.13).

On a rectangle, use the radial symbols with gradient and divergence.
Supply the physical mean velocity. Use a pair
of component functions in two dimensions. For an undamped fixed step,
`StormerVerlet()` or `Yoshida6()` composes exact linear propagation and
symmetric implicit midpoint steps for the nonlinear part, following the
composition principle of [Yoshida (1990)](@cite:Yoshida1990), Eq. (4.12).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = BidirectionalWhitham(b, :right_left);

julia> frequency(p,2) ≈ sqrt(2tanh(2))
true
```
"""
function BidirectionalWhitham(box::PeriodicBoxDomain{D,T}, form=:dinvay;
                              coupled=true,surface_tension=0,damping=0,noise=0) where {D,T}
    form in _whitham_forms || throw(ArgumentError("choose one of $(_whitham_forms)"))
    coupled isa Bool && (coupled || form === :right_left) ||
        throw(ArgumentError("use coupled=false only with :right_left"))
    law = _PairLaw(form,ntuple(_ -> zero(T),4),coupled)
    return _spectral_wave(:BidirectionalWhitham,box,law,surface_tension,damping,noise)
end

"""
    Boussinesq(box2d, form=:peregrine; surface_tension=0, damping=0, noise=0)

Extend the four coefficients of [Bona et al. (2002)](@cite:Bona2002),
Eq. (1.6), to a periodic rectangle with a radial Laplacian.
Use the same names or tuple `(a,b,c,d′)` as in one dimension.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain((20.0, 20.0), (17, 17); depth=1, gravity=1);

julia> p = Boussinesq(b, :peregrine);

julia> frequency(p,(0,1)) ≈ sqrt(3/4)
true
```
"""
function Boussinesq(box::PeriodicBoxDomain{2,T}, form=:peregrine;
                    surface_tension=0,damping=0,noise=0) where {T}
    values = form isa Symbol ? get(BOUSSINESQ,form,nothing) : form
    values isa NTuple{4,Real} && all(x -> _physical_number(x) && isfinite(T(x)),values) &&
        values[2] >= 0 && values[4] >= 0 || throw(ArgumentError("use a Boussinesq name or four admissible coefficients"))
    p = _spectral_wave(:Boussinesq,box,_PairLaw(:abcd,T.(values),true),surface_tension,damping,noise)
    all(k -> all(>(0),_linear_flux(p,k)),p.k) || throw(ArgumentError("unstable Boussinesq symbol on this grid"))
    return p
end

function _pressure(p::_WavePair,w)
    C = last.(_linear_flux.(Ref(p),p.k))
    scale = p.domain.gravity .* (1 .+ p.τ .* (p.domain.depth .* p.k).^2)
    return WhiteNoise(0,p.k .* p.noise .* C ./ scale)
end
_degree(::_WavePair) = 3
_weak(::_WavePair) = true
conservative(p::_WavePair) = p.law.abcd[2] == p.law.abcd[4]
function _pair_symbols(p,k)
    x,d,g = p.domain.depth*k,p.domain.depth,p.domain.gravity
    K,S = tanh_ratio(x),1+p.τ*x*x
    f = p.law.form
    f === :dinvay && return d,K,g*S*K,K
    f === :right_left && return d*sqrt(K),sqrt(K),g*S*sqrt(K),sqrt(K)
    f === :hur_pandey && return d,one(K),g*S*K,one(K)
    f !== :abcd && return d*K,one(K),g*S,one(K)
    a,b,c,e = p.law.abcd
    B,D = inv(1+b*x^2),inv(1+e*x^2)
    return d*(1-a*x^2)*B,B,g*(S-c*x^2)*D,D
end
function _linear_flux(p::_WavePair,k)
    A,_,C,_ = _pair_symbols(p,k)
    return A,C
end
function _pair_factors(p)
    s = _pair_symbols.(Ref(p),p.k)
    return ntuple(i -> getindex.(s,i),4)
end

# The real skew derivative W is d K div q. In the Matsuno
# Hamiltonian the cubic term is η (|q|² − W²)/2.
_vertical(p,q) = p.domain.depth .* tanh_ratio.(p.k .* p.domain.depth) .* _div(p,q)
function _pair_products(p,m,η,q)
    z,v = _values(m,η),_lift(m,q)
    flux = _project(m,map(a -> z .* a,v))
    kinetic = _dotfield(v,v)
    if p.law.form === :matsuno
        W = _values(m,_vertical(p,q))
        K = p.domain.depth .* tanh_ratio.(p.k .* p.domain.depth)
        flux = map(+,flux,_grad(p,K .* _modes(m,z .* W)))
        kinetic .-= W.^2
    elseif !p.law.coupled
        flux = map(a -> (3 .* a) ./ 4,flux)
        @. kinetic = 3*(kinetic+p.domain.gravity/p.domain.depth*z^2)/4
    end
    return flux,kinetic ./ 2
end
function _discharge_pair(p,m,η,q)
    A,B,_,_ = _pair_factors(p)
    nonlin,_ = _pair_products(p,m,η,q)
    return map((u,n) -> A .* u .+ B .* n,q,nonlin)
end
function _initial_pair(p::_WavePair,m,η,u)
    H = _depth(p,m,η)
    A,B,_,_ = _pair_factors(p)
    b = map(a -> a ./ B,_weight(m,H,u))
    function carry(v)
        flux,_ = _pair_products(p,m,η,v)
        return map((a,f) -> (A ./ B) .* a .+ f, v,flux)
    end
    q = _wave_cg(carry,v -> map(a -> (B ./ A) .* a,v),b)
    return _pack(p,η,q)
end
function _velocity_modes(p::_WavePair,m,w)
    Q = _discharge_pair(p,m,w.η,_cartesian(p,w))
    H = _depth(p,m,w.η)
    return _wave_cg(a -> _weight(m,H,a),a -> _weight(m,inv.(H),a),Q)
end
function _rhs(p::_WavePair,m,w)
    A,B,C,D = _pair_factors(p)
    q = _cartesian(p,w)
    flux,kinetic = _pair_products(p,m,w.η,q)
    dη = .-A .* _div(p,q) .- B .* _div(p,flux)
    dq = _grad(p,.-C .* w.η .- D .* _modes(m,kinetic))
    return _pack(p,dη,dq)
end
function _invariants(p::_WavePair{D,T},m,w) where {D,T}
    conservative(p) || return (;)
    q = _cartesian(p,w)
    A,B,C,_ = _pair_factors(p)
    _,kinetic = _pair_products(p,m,w.η,q)
    E = (_inner(q,map(a -> a .* A ./ B,q)) + mean_product(w.η,w.η .* C ./ B))/2 +
        _average(_values(m,w.η) .* kinetic)
    if !p.law.coupled
        E -= p.domain.gravity/(4p.domain.depth)*_average(_values(m,w.η).^3)
    end
    # Translation gives this impulse on the potential subspace.
    D == 2 && maximum(abs,view(w.qperp,2:length(w.q))) > 64eps(T)*max(one(T),maximum(abs,w.q)) &&
        return (;energy=E)
    I = map(a -> p.domain.depth*real(a[1])+mean_product(w.η,a ./ B),q)
    return (;energy=E,momentum=_components(p,I))
end
function _additional_guard(p::_WavePair,m,w,mode)
    A,B,_,_ = _pair_factors(p)
    trough = minimum(_values(m,w.η)) * (p.law.coupled ? one(eltype(p.k)) : 3one(eltype(p.k))/4)
    speak(p,mode,false,minimum(A ./ B)+trough <= 0) do
        "The short-wave restoring force changes sign in this trough. Use BidirectionalWhitham(box, :dinvay)."
    end
end

function _symmetric_problem(p::_SpectralWave,m,L,E,model)
    p isa _WavePair && closed(p) || throw(ArgumentError("symmetric splitting needs a closed bidirectional Whitham or Boussinesq system"))
    ω = sqrt.(-real.(L.b .* L.c))
    function linear!(w,t,h)
        for j in eachindex(ω)
            iszero(ω[j]) && continue
            s,c = sincos(h*ω[j])
            a,b = w.η[j],w.q[j]
            w.η[j] = c*a+(s/ω[j])*L.b[j]*b
            w.q[j] = c*b+(s/ω[j])*L.c[j]*a
        end
    end
    function midpoint!(w,t,h)
        T = eltype(p.k)
        tolerance = 8eps(T)*max(eps(T),maximum(a -> maximum(abs,a),w))
        y = map(copy,w)
        for _ in 1:48
            z = map((u,v) -> (u .+ v) ./ 2,w,y)
            f = _remainder(p,m,L,z)
            next = map((a,b) -> a .+ h .* b,w,f)
            if maximum(map((a,b) -> maximum(abs,a .- b),next,y)) <= tolerance
                foreach(copyto!,w,next)
                return nothing
            end
            y = next
        end
        throw(ErrorException("midpoint iteration did not converge, reduce the step"))
    end
    return SplitProblem(linear!,midpoint!;energy=E,model)
end
