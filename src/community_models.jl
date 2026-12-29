# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export Gardner, Ostrovsky, KadomtsevPetviashvili, CamassaHolm, TwoComponentCamassaHolm
export KaupBoussinesq, MadsenSorensen, WeiKirby, SvardKalisch, IsobeKakinuma
export MadsenBinghamLiu, visco_potential_damping, ForcedKdV

"""
    Gardner(box; cubic=-3//8, surface_tension=0, damping=0, noise=0)

Propagate a wave with competing quadratic and cubic steepening as in
[Kamchatnov et al. (2012)](@cite:Kamchatnov2012). The coefficients of
`η/d` and `(η/d)²` in the dimensionless speed are `3/2` and `cubic`.
The solitary crest widens to a plateau as `a/d` approaches `−3/(2 cubic)`
for negative cubic coefficient and positive dispersion.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = Gardner(b);

julia> frequency(p, 1) ≈ 5/6
true
```
"""
Gardner(box::PeriodicBoxDomain{1};cubic=-3//8,surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:Gardner,box,3//2,cubic,0,surface_tension,damping,noise)

"""
    Ostrovsky(box; coriolis, surface_tension=0, damping=0, noise=0)

Follow rotating long waves as in [Grimshaw et al. (2016)](@cite:Grimshaw2016).
Give the Coriolis frequency in radians per second. A nonzero value adds
`f²/(2k√(gd))` to the angular frequency and requires zero mean elevation.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = Ostrovsky(b; coriolis=0.1);

julia> frequency(p, 1) ≈ 5/6 + 0.005
true
```
"""
Ostrovsky(box::PeriodicBoxDomain{1};coriolis,surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:Ostrovsky,box,3//2,0,coriolis,surface_tension,damping,noise)

"""
    ForcedKdV(box; topography, Froude=1, surface_tension=0, damping=0, noise=0)

Follow upstream waves over an obstacle in the frame of the obstacle.
The incident current is `Froude √(gd)` and the bed is `z = −d + b(x)`.
The positive upward displacement `topography` contributes `√(gd) bₓ/2`
to the elevation rate, following [Grimshaw et al. (2007)](@cite:Grimshaw2007a).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = ForcedKdV(b; topography=x -> 0.01cospi(x/10));

julia> frequency(p, 1) ≈ 1/6
true
```
"""
ForcedKdV(box::PeriodicBoxDomain{1};topography,Froude=1,surface_tension=0,damping=0,noise=0) =
    _scalar_wave(:ForcedKdV,box,-3//2,0,Froude,surface_tension,damping,noise;topography)

"""
    KadomtsevPetviashvili(box; kind=:KPII, damping=0, noise=0)

Choose the focusing transverse sign `:KPI` or the defocusing sign `:KPII`
of [Chehab et al. (2016)](@cite:Chehab2016). The longitudinal mean must
be independent of the transverse coordinate. The scaling uses depth as
length unit and `√(gd)` as speed unit. The solitary data sample the line
or lump of [Klein et al. (2007)](@cite:Klein2007) on the finite box.
The lump has algebraic tails. Projection removes its forbidden Fourier
modes and introduces a finite box error.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain((20.0, 20.0), (17, 17); depth=1, gravity=1);

julia> p = KadomtsevPetviashvili(b; kind=:KPI);

julia> frequency(p, 1, 1) ≈ 1/3
true
```
"""
function KadomtsevPetviashvili(box::PeriodicBoxDomain{2};kind=:KPII,damping=0,noise=0)
    kind in (:KPI,:KPII) || throw(ArgumentError("choose :KPI or :KPII"))
    return _scalar_wave(:KadomtsevPetviashvili,box,3//2,0,kind === :KPI ? -1 : 1,0,damping,noise)
end

"""
    CamassaHolm(box; κ=0, damping=0, noise=0)

Follow the velocity in the integrable equation of [Camassa and Holm (1993)](@cite:Camassa1993).
The length scale is the depth and the long-wave speed is `2κ` in m/s.
The scalar field `η` here stores velocity in m/s. The integral of velocity
and the squared Sobolev norm with derivative weight `d²` are conserved.
The solitary wave is peaked for `κ = 0` and smooth for `κ > 0`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = CamassaHolm(b);

julia> last(solitary_wave(p, 0.3)) == 0.3
true
```
"""
function CamassaHolm(box::PeriodicBoxDomain{1,T};κ=0,damping=0,noise=0) where {T}
    return _scalar_wave(:CamassaHolm,box,0,0,2*_finite_wave(T,κ,"κ"),0,damping,noise)
end
function _ch_integrals(p,m,w)
    u = w.η
    return (;energy=mean_product(u,(1 .+ (p.domain.depth .* p.k).^2) .* u)/2,
            momentum=real(u[1]))
end

function solitary_wave(p::_ScalarWave{1,T},a;center=nothing) where {T}
    a = _finite_wave(T,a,"amplitude")
    d,g = p.domain.depth,p.domain.gravity
    s,_,_ = _line_coordinate(p,center,0)
    if p.name === :Gardner
        A,b,D = a/d,p.law.cubic,(1-3p.τ)/6
        δ = A/2+b*A^2/6
        !iszero(D) && δ/D > 0 && 1+b*A^2/(6δ) > 0 ||
            throw(ArgumentError("give a decaying solitary wave below the limiting plateau"))
        L = 1+b*A^2/(6δ)
        η = a ./ (1 .+ L .* sinh.(sqrt(δ/D)/(2d) .* s).^2)
        return coefficients(p,η),sqrt(g*d)*(1+δ)
    elseif p.name === :CamassaHolm
        c = a+p.law.parameter
        iszero(a) && throw(ArgumentError("give a nonzero crest velocity"))
        if iszero(p.law.parameter)
            L = only(p.domain.lengths)
            u = a .* (exp.(.-s ./ d) .+ exp.((s .- L) ./ d)) ./ (1+exp(-L/d))
        else
            a*p.law.parameter > 0 || throw(ArgumentError("the crest velocity and κ must have the same sign"))
            φ = _phase_values(t -> sqrt(a/(c-a*sech(t)^2))/(2d),s)
            u = a .* sech.(φ).^2
        end
        return coefficients(p,u),c
    end
    throw(ArgumentError("no exact solitary profile is supplied for $(p.name)"))
end
function solitary_wave(p::_ScalarWave{2,T},a;center=nothing,angle=0) where {T}
    p.name === :KadomtsevPetviashvili || throw(ArgumentError("use the KP equation for a line or lump"))
    a = _finite_wave(T,a,"amplitude")
    a > 0 || throw(ArgumentError("give a positive crest height"))
    d,c = p.domain.depth,sqrt(p.domain.gravity*p.domain.depth)
    if p.law.parameter < 0
        _physical_number(angle) && iszero(angle) || throw(ArgumentError("the lump travels in the x direction"))
        L = p.domain.lengths
        origin = isnothing(center) ? L ./ 2 : center
        origin isa NTuple{2,Real} && all(x -> _physical_number(x) && isfinite(T(x)),origin) || throw(ArgumentError("give a centre (x,y)"))
        x,y = map((a,l,b) -> (a .- b .- l .* round.((a .- b) ./ l)) ./ d,surface_nodes(p),L,origin)
        r = 3a/(8d)
        η = [a*(1-r*X^2+(r*Y)^2)/(1+r*X^2+(r*Y)^2)^2 for X in x,Y in y]
        speed = c*(1+r/2)
    else
        s,e,_ = _line_coordinate(p,center,angle)
        abs(e[1]) > sqrt(eps(T)) || throw(ArgumentError("a KP line needs a longitudinal wavenumber"))
        η = a .* sech.(sqrt(3a/(4d))/(d*e[1]) .* s).^2
        speed = c*e[1]*(1+a/(2d)+(e[2]/e[1])^2/2)
    end
    z = _sample(p,η,"elevation")
    z[iszero.(first(p.grid.axes)) .& .!iszero.(p.k)] .= 0
    return (;η=z),speed
end

"""
    visco_potential_damping(k, d, ν; g=9.81, surface_tension=0, density=1000)

Return the temporal amplitude decay rate in inverse seconds for wavenumber
`k`, depth `d` and kinematic viscosity `ν` in SI units. The local surface
terms of [Dutykh and Dias (2007)](@cite:DutykhDias2007) give `2νk²`.
Evaluating the bottom history integral of [Dutykh (2009)](@cite:Dutykh2008a)
on a harmonic wave at large time adds `k√(νω/2)/sinh(2kd)` to leading
order in weak viscosity. This rate omits the transient memory and frequency shift.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = visco_potential_damping(1, Inf, 1e-6);

julia> p == 2e-6
true
```
"""
function visco_potential_damping(k,d,ν;g=9.81,surface_tension=0,density=1000)
    all(x -> _physical_number(x) && isfinite(x),(k,ν,g,surface_tension,density)) &&
        _physical_number(d) && d > 0 && g > 0 && density > 0 && ν >= 0 && k >= 0 && surface_tension >= 0 ||
        throw(ArgumentError("give positive depth, gravity, density and nonnegative wavenumber, viscosity and tension"))
    k,d,ν,g,σ,ρ = float.(promote(k,d,ν,g,surface_tension,density))
    rate = 2ν*k^2
    (iszero(k) || iszero(ν) || isinf(d)) && return rate
    x = k*d
    ω = sqrt((g+σ*k^2/ρ)*k*tanh(x))
    return rate + 2k*sqrt(ν*ω/2)*exp(-2x)/(-expm1(-4x))
end

# For the flat-bed systems the second field is the variable that carries
# the time derivative. Its relation to the supplied velocity varies.
struct _CoastalLaw{T}
    a::T
    b::T
    c::T
    order::Int
end
const _CoastalWave{T} = _SpectralWave{1,T,_CoastalLaw{T}}
function _coastal(name,box::PeriodicBoxDomain{1,T},a,b,c,N,σ,damping,noise) where {T}
    law = _CoastalLaw(_finite_wave(T,a,"first coefficient"),_finite_wave(T,b,"second coefficient"),
                      _finite_wave(T,c,"third coefficient"),Int(N))
    return _spectral_wave(name,box,law,σ,damping,noise)
end

"""
    TwoComponentCamassaHolm(box; vorticity=0, damping=0, noise=0)

Couple elevation and horizontal velocity in equations (4) and (5) of
[Dutykh and Ionescu-Kruse (2019)](@cite:Dutykh2019). Give the constant
shear in inverse seconds. The signed shear term on the left is `−Ω d uₓ`.
The solitary crest travels at `√(gd)(1 + a/d)/c⁺` with the dimensionless
root `c⁺` of their equation (13).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = TwoComponentCamassaHolm(b);

julia> frequency(p, 1) ≈ 1/sqrt(2)
true
```
"""
TwoComponentCamassaHolm(box::PeriodicBoxDomain{1};vorticity=0,damping=0,noise=0) =
    _coastal(:TwoComponentCamassaHolm,box,vorticity,0,0,0,0,damping,noise)

"""
    KaupBoussinesq(box; damping=0, noise=0)

Evolve the bottom velocity and elevation of [Cheviakov and Zhao (2024)](@cite:Cheviakov2024),
Section 3.9. Supply the depth average. The flux `H q + d³ qₓₓ/3` determines
the bottom velocity `q`. The Hamiltonian contains the negative derivative term
`−d³ uₓ²/6` per unit density. The short waves with `kd > √3` grow
exponentially. The frequency there is imaginary and strict runs reject
active waves on that branch.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = KaupBoussinesq(b);

julia> frequency(p, 1) ≈ sqrt(2/3)
true
```
"""
KaupBoussinesq(box::PeriodicBoxDomain{1};damping=0,noise=0) =
    _coastal(:KaupBoussinesq,box,0,0,0,0,0,damping,noise)

"""
    MadsenSorensen(box; B=1//15, surface_tension=0, damping=0, noise=0)

Evolve the discharge and free surface of [Madsen and Sørensen (1992)](@cite:Madsen1992)
over a flat bed. The default coefficient gives the Padé approximation
`(1 + x²/15)/(1 + 2x²/5)` to `tanh(x)/x`. Supply depth-averaged velocity.
The integral of discharge is conserved.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = MadsenSorensen(b);

julia> frequency(p, 1)^2 ≈ 16/21
true
```
"""
function MadsenSorensen(box::PeriodicBoxDomain{1,T};B=1//15,surface_tension=0,damping=0,noise=0) where {T}
    _finite_wave(T,B,"B") >= 0 || throw(ArgumentError("give B ⩾ 0"))
    return _coastal(:MadsenSorensen,box,B,0,0,0,surface_tension,damping,noise)
end

"""
    WeiKirby(box; z_alpha=-0.531, surface_tension=0, damping=0, noise=0)

Propagate fully nonlinear long waves using equations (2.13) to (2.16)
of [Wei et al. (1995)](@cite:Wei1995) on a flat bed. The state uses
velocity at `z = z_alpha d`. The input and recovered velocities are depth
averages. Keep the evaluation level submerged throughout the run.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = WeiKirby(b);

julia> 0.87 < frequency(p, 1) < 0.88
true
```
"""
function WeiKirby(box::PeriodicBoxDomain{1,T};z_alpha=-0.531,surface_tension=0,damping=0,noise=0) where {T}
    z = _finite_wave(T,z_alpha,"relative elevation")
    -1 <= z <= inv(sqrt(T(3)))-1 || throw(ArgumentError("use −1 ⩽ z_alpha ⩽ 1/√3 − 1 for stable linear dispersion"))
    return _coastal(:WeiKirby,box,z,0,0,0,surface_tension,damping,noise)
end

"""
    SvardKalisch(box; α_sk=0.0004040404040404049, β_sk=0.492929292929294, γ_sk=0.157070707070708, damping=0, noise=0)

Follow the energy-bounded system of Svärd and Kalisch in the formulation
of [Lampert and Ranocha (2025)](@cite:Lampert2025a), equations (13) and (14).
The defaults are their dimensionless set 2. The velocity is depth averaged.
The two odd derivative terms distinguish the propagation directions.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = SvardKalisch(b; α_sk=0, β_sk=1//3, γ_sk=0);

julia> frequency(p, 1) ≈ sqrt(3/4)
true
```
"""
function SvardKalisch(box::PeriodicBoxDomain{1,T};α_sk=0.0004040404040404049,
                      β_sk=0.492929292929294,γ_sk=0.157070707070708,damping=0,noise=0) where {T}
    _finite_wave(T,β_sk,"β_sk") >= 0 || throw(ArgumentError("give β_sk ⩾ 0"))
    d = box.depth
    c = sqrt(box.gravity*d)
    return _coastal(:SvardKalisch,box,_finite_wave(T,α_sk,"α_sk")*c*d^2,T(β_sk)*d^3,
                    _finite_wave(T,γ_sk,"γ_sk")*c*d^3,0,0,damping,noise)
end

"""
    IsobeKakinuma(box; order=2, surface_tension=0, damping=0, noise=0)

Retain powers `0, 2, …, 2N` of the vertical coordinate measured from the
bed, with `N = order ⩾ 1`. The surface potential of
[Duchêne and Iguchi (2021)](@cite:Duchene2021) gives a Hamiltonian pair
with elevation. The state stores its horizontal derivative. Initialization
and velocity recovery use the depth average. High orders require more
precision because the vertical powers become nearly linearly dependent.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = IsobeKakinuma(b; order=1);

julia> frequency(p, 1)^2 ≈ 16/21
true
```
"""
function IsobeKakinuma(box::PeriodicBoxDomain{1};order=2,surface_tension=0,damping=0,noise=0)
    order isa Integer && !(order isa Bool) && order >= 1 || throw(ArgumentError("give an integer order ⩾ 1"))
    return _coastal(:IsobeKakinuma,box,0,0,0,order,surface_tension,damping,noise)
end

"""
    MadsenBinghamLiu(box; order=2, surface_tension=0, damping=0, noise=0)

Reconstruct the horizontal and vertical surface velocities with the
mid-depth expansion of [Engsig-Karup et al. (2006)](@cite:Engsig-Karup2007)
and [Fuhrman and Madsen (2009)](@cite:Fuhrman2009).
Choose `order=1` for Padé (2,2) or `order=2` for Padé (4,4).
Supply the depth average. The state stores the tangential trace `u + ηₓ w`.
The periodic kinematic condition determines the oscillating discharge
and fixes the mean surface level. Its mean discharge comes from integrating
the reconstructed horizontal velocity through the water column.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> b = PeriodicBoxDomain(20.0, 33; depth=1, gravity=1);

julia> p = MadsenBinghamLiu(b);

julia> abs(frequency(p, 10)/sqrt(10tanh(10)) - 1) < 0.001
true
```
"""
function MadsenBinghamLiu(box::PeriodicBoxDomain{1};order=2,surface_tension=0,damping=0,noise=0)
    order isa Integer && !(order isa Bool) && order in (1,2) || throw(ArgumentError("choose order 1 or 2"))
    return _coastal(:MadsenBinghamLiu,box,0,0,0,order,surface_tension,damping,noise)
end

_degree(p::_CoastalWave) = p.name === :IsobeKakinuma ? 4p.law.order+3 :
    p.name === :MadsenBinghamLiu ? 2p.law.order+4 : 5
conservative(p::_CoastalWave) = p.name in (:TwoComponentCamassaHolm,:KaupBoussinesq,:SvardKalisch,:IsobeKakinuma)
_circulation(p::_CoastalWave,w) = p.name in (:MadsenSorensen,:SvardKalisch) ? (;) :
    (;circulation=only(p.domain.lengths)*real(w.q[1]))
_preserves_impulse(p::_CoastalWave) = conservative(p) || p.name === :MadsenSorensen
_weak(p::_CoastalWave) = p.name in (:KaupBoussinesq,:MadsenSorensen)
_reversible(p::_CoastalWave) = !(p.name in (:SvardKalisch,:TwoComponentCamassaHolm)) ||
                              (iszero(p.law.a) && iszero(p.law.c))

# The flat variational problem is the even-power rational approximant
# to tanh(x)/x. Evaluate its continued fraction without cancellation.
function _ik_ratio(x,N)
    r = zero(x)
    for j in 2N:-1:1
        r = x^2/(2j+1+r)
    end
    return inv(1+r)
end

function _mbl_ratio(x,N)
    y = x/2
    N == 1 && return y*(1+y^2/15)/(1+2y^2/5)
    return y*(1+y^2/9+y^4/945)/(1+4y^2/9+y^4/63)
end
function _coastal_matrix(p,k)
    d,g,l = p.domain.depth,p.domain.gravity,p.law
    x = k*d
    G,z = g*(1+p.τ*x*x),zero(k)
    if p.name === :KaupBoussinesq
        return z,d*(1-x^2/3),g,z
    elseif p.name === :TwoComponentCamassaHolm
        return z,d,g/(1+x^2),-l.a*d/(1+x^2)
    elseif p.name === :MadsenSorensen
        return z,one(x),g*d*(1+(l.a+p.τ)*x^2)/(1+(l.a+one(x)/3)*x^2),z
    elseif p.name === :WeiKirby
        a = ((l.a+1)^2-1)/2
        return z,d*(1-(a+one(x)/3)*x^2),G/(1-a*x^2),z
    elseif p.name === :SvardKalisch
        M = d+l.b*k^2
        return l.a*k^2,d,g*d/M,l.c*k^2/M
    elseif p.name === :IsobeKakinuma
        return z,d*_ik_ratio(x,l.order),G,z
    end
    r = _mbl_ratio(x,l.order)
    return z,iszero(k) ? d : 2r/(k*(1+r^2)),G,z
end
function linear_part(p::_CoastalWave)
    F = _coastal_matrix.(Ref(p),p.k)
    a,b,c,d = ntuple(i -> .-im .* p.k .* getindex.(F,i),4)
    return PairLinear(a .- p.damping,b,c,d .- p.damping)
end
function _omega(p::_CoastalWave,k,ky)
    a,b,c,e = _coastal_matrix(p,k)
    r = b*c+((a-e)/2)^2
    if r < 0
        growth = k*sqrt(-r)
        isfinite(growth) || throw(DomainError(k,"the growth rate exceeds the numerical range"))
        return complex(zero(growth),growth)
    end
    return k*((a+e)/2+sqrt(r))
end
function _error_model(p::_CoastalWave)
    p.name === :TwoComponentCamassaHolm && return zero
    d,g = p.domain.depth,p.domain.gravity
    return x -> iszero(x) ? zero(x) : real(frequency(p,x/d))/(sqrt(g/d)*x*exact_speed(p,x))-1
end
function _additional_guard(p::_CoastalWave,m,w,mode)
    p.name === :KaupBoussinesq || return
    unstable = p.k .* p.domain.depth .>= sqrt(eltype(p.k)(3))
    scale = max(p.domain.depth,maximum(abs,w.η),maximum(abs,w.q))
    active = any(i -> max(abs(w.η[i]),abs(w.q[i])) > 64eps(eltype(p.k))*scale,findall(unstable))
    speak(p,mode,false,active) do
        "The Kaup branch is unstable at kd > √3. Reduce the active wavenumbers or use GeneralizedSGN."
    end
end

function solitary_wave(p::_CoastalWave{T},a;center=nothing) where {T}
    p.name === :TwoComponentCamassaHolm || throw(ArgumentError("no exact solitary profile is supplied for $(p.name)"))
    a = _finite_wave(T,a,"amplitude")
    a > 0 || throw(ArgumentError("give a positive crest height"))
    d,c = p.domain.depth,sqrt(p.domain.gravity*p.domain.depth)
    A,v = a/d,p.law.a*d/c
    cp = (v+sqrt(4+v^2))/2
    C = (1+A)/cp
    s,_,_ = _line_coordinate(p,center,0)
    function slope(t)
        h = 1+A*sech(t)^2
        return h*sqrt(A*(h+C/cp))/(2C*d)
    end
    η = a .* sech.(_phase_values(slope,s)).^2
    return coefficients(p,η,c*C .* η ./ (d .+ η)),c*C
end

# A non-self-adjoint trace map in real Fourier coordinates. Keeping one
# real mean avoids a null column for the imaginary part of that mode.
function _trace_solve(A,b)
    T = real(eltype(b))
    n = 2length(b)-1
    pack(z) = vcat(real.(z),imag.(z[2:end]))
    unpack(x) = complex.(x[1:length(b)],vcat(zero(T),x[length(b)+1:end]))
    M = Matrix{T}(undef,n,n)
    e = zeros(T,n)
    for j in 1:n
        e[j] = 1
        M[:,j] = pack(A(unpack(e)))
        e[j] = 0
    end
    return unpack(lu(M) \ pack(b))
end

function _wei_levels(p,H)
    z = p.domain.depth*(1+p.law.a)
    minimum(H) > z || throw(DomainError(minimum(H),"the velocity level has emerged"))
    return z^2/2 .- H.^2 ./ 6,(z^2 .- H.^2) ./ 2
end
function _wei_mean(p,m,H,u)
    J,_ = _wei_levels(p,H)
    return u .- _modes(m,J .* _values(m,p.k.^2 .* u))
end
function _initial_pair(p::_CoastalWave,m,η,u)
    H = _depth(p,m,η)
    if p.name === :KaupBoussinesq
        target = only(_weight(m,H,u))
        function carry(q)
            return _modes(m,H .* _values(m,q)) .- p.domain.depth^3/3 .* p.k.^2 .* q
        end
        return (;η,q=all(iszero,target) ? target : _trace_solve(carry,target))
    elseif p.name === :MadsenBinghamLiu
        trace = _mbl_trace(p,m,η)
        target = only(_weight(m,H,u))
        a = _trace_solve(v -> trace(v,true).Q,target)
        return (;η,q=trace(a,false).q)
    elseif p.name === :WeiKirby
        return (;η,q=_trace_solve(v -> _wei_mean(p,m,H,v),only(u)))
    elseif p.name === :MadsenSorensen
        return (;η,q=only(_weight(m,H,u)))
    elseif p.name === :IsobeKakinuma
        z = _ik_solve(p,m,η,only(_weight(m,H,u)),true)
        return (;η,q=first(z))
    end
    return (;η,q=only(u))
end
function _velocity_modes(p::_CoastalWave,m,w)
    H = _depth(p,m,w.η)
    p.name === :WeiKirby && return (_wei_mean(p,m,H,w.q),)
    Q = if p.name === :IsobeKakinuma
        _modes(m,_ik_state(p,m,w).Q)
    elseif p.name === :MadsenBinghamLiu
        _mbl_surface(p,m,w,true).Q
    elseif p.name === :KaupBoussinesq
        _modes(m,H .* _values(m,w.q)) .- p.domain.depth^3/3 .* p.k.^2 .* w.q
    elseif p.name === :MadsenSorensen
        w.q
    else
        return (w.q,)
    end
    return _wave_cg(a -> _weight(m,H,a),a -> _weight(m,inv.(H),a),(Q,))
end

# The vertical basis functions X^(2i) − h^(2i) vanish at the free surface,
# where X = (z+d)/d and h = H/d. Minimise kinetic energy in the coefficients
# of these functions at fixed surface potential. All vertical integrations
# below are exact polynomial moments. Keep the products on the padded grid.
function _ik_moments(p::_CoastalWave{T},m,η) where {T}
    d,N = p.domain.depth,p.law.order
    h = _depth(p,m,η) ./ d
    slope = _values(m,im .* p.k .* η)
    power = 2:2:2N
    weights = [i .* h.^(i-1) for i in power]
    powers = [h.^i for i in power]
    v = [T(i)/(i+1) for i in power]
    M = [one(T)/(i+j+1)-one(T)/(i+1)-one(T)/(j+1)+1 for i in power,j in power]
    Z = [T(i*j)/(i+j-1) for i in power,j in power]
    return (;d,N,h,slope,weights,powers,v,M,Z)
end
function _ik_action(p,m,f,q,a)
    (;d,N,h,slope,weights,powers,v,M,Z) = f
    ik = im .* p.k
    A = [_values(m,z) for z in a]
    B = [powers[i] .* _values(m,d .* ik .* a[i]) for i in 1:N]
    W = _dotfield(weights,A)
    U = _values(m,q) .- slope .* W
    Q = d .* h .* (U .- sum(i -> v[i] .* B[i],1:N))
    residual = map(1:N) do i
        S = d .* h .* powers[i] .* (sum(j -> M[i,j] .* B[j],1:N) .- v[i] .* U)
        V = (d .* powers[i] ./ h) .* sum(j -> Z[i,j] .* powers[j] .* A[j],1:N)
        _modes(m,V .- weights[i] .* slope .* Q) .- d .* ik .* _modes(m,S)
    end
    return (;Q,U,W,residual)
end

# The constant-depth Hessian is block diagonal in horizontal frequency.
# Include the first row and column when prescribing discharge at start-up.
function _ik_solve(p,m,η,input,joint)
    f = _ik_moments(p,m,η)
    (;d,N,v,M,Z) = f
    factors = map(p.k) do k
        x = k*d
        B = complex.(Z .+ x^2 .* M)
        if joint
            col = im*x .* v
            B = [one(x) adjoint(col); col B]
        end
        lu(d .* B)
    end
    function inverse(r)
        z = map(similar,r)
        for j in eachindex(factors)
            y = factors[j] \ [b[j] for b in r]
            for i in eachindex(z)
                z[i][j] = y[i]
            end
        end
        return z
    end
    empty_modes = [zero(input) for _ in 1:N]
    b = joint ? vcat([input],empty_modes) : map(-,_ik_action(p,m,f,input,empty_modes).residual)
    function hessian(a)
        r = joint ? _ik_action(p,m,f,a[1],a[2:end]) : _ik_action(p,m,f,zero(input),a)
        return joint ? vcat([_modes(m,r.Q)],r.residual) : r.residual
    end
    z = _wave_cg(hessian,inverse,b)
    return joint ? z : _ik_action(p,m,f,input,z)
end
_ik_state(p,m,w) = _ik_solve(p,m,w.η,w.q,false)

# Differentiate before truncating. Only the modes that couple back into
# the retained band enter the Hamiltonian derivative.
function _padded_dx(p,m,Q)
    n = length(Q)
    k = 2eltype(p.k)(π)/only(p.domain.lengths)
    z = m.forward * complex.(Q)
    for j in 0:n-1
        z[j+1] *= im*k*(2j < n ? j : j-n)/n
    end
    return real.(m.backward * z)
end

# The bed condition eliminates w* mode by mode. In the surface operators
# derivatives act only on the expansion velocities, never on the height.
function _mbl_trace(p,m,η)
    λ = p.domain.depth/2
    y = λ .+ _values(m,η)
    ik = im .* p.k
    slope = _values(m,ik .* η)
    N = p.law.order
    r = _mbl_ratio.(λ*2 .* p.k,N)
    a2 = y.^2 ./ 2 .- λ^2/(N == 1 ? 10 : 18)
    b3 = y.^3 ./ 6 .- λ^2 .* y ./ (N == 1 ? 10 : 18)
    a4 = @. y^4/24 - λ^2*y^2/36 + λ^4/504
    b5 = @. y^5/120 - λ^2*y^3/108 + λ^4*y/504
    function even(u)
        v = _values(m,u) .- a2 .* _values(m,ik.^2 .* u)
        N == 2 && (v .+= a4 .* _values(m,ik.^4 .* u))
        return v
    end
    function odd(u)
        v = y .* _values(m,ik .* u) .- b3 .* _values(m,ik.^3 .* u)
        N == 2 && (v .+= b5 .* _values(m,ik.^5 .* u))
        return v
    end
    function trace(u,discharge)
        v = .-im .* r .* u
        U,W = even(u) .+ odd(v),even(v) .- odd(u)
        q = _modes(m,U .+ slope .* W)
        if discharge
            Q = _modes(m,slope .* U .- W)
            Q[2:end] ./= ik[2:end]
            # In the vertical primitive the lower-limit derivative terms
            # integrate to zero over a period. Keep the undifferentiated term.
            mean_flux = (y .+ λ) .* _values(m,u) .- b3 .* _values(m,ik.^2 .* u) .+
                        y.^2 ./ 2 .* _values(m,ik .* v)
            if N == 2
                b6 = @. y^6/720 - λ^2*y^4/432 + λ^4*y^2/1008
                mean_flux .+= b5 .* _values(m,ik.^4 .* u) .- a4 .* _values(m,ik.^3 .* v) .+
                              b6 .* _values(m,ik.^5 .* v)
            else
                mean_flux .-= (y.^4 ./ 24 .- λ^2 .* y.^2 ./ 20) .* _values(m,ik.^3 .* v)
            end
            Q[1] = _average(mean_flux)
            return (;U,W,slope,q,Q)
        end
        return (;U,W,slope,q)
    end
    return trace
end
function _mbl_surface(p,m,w,discharge=false)
    trace = _mbl_trace(p,m,w.η)
    u = _trace_solve(v -> trace(v,false).q,w.q)
    return trace(u,discharge)
end

function _rhs(p::_CoastalWave,m,w)
    d,g,l = p.domain.depth,p.domain.gravity,p.law
    k,ik = p.k,im .* p.k
    H = _depth(p,m,w.η)
    pressure = g .* (1 .+ p.τ .* (d .* k).^2) .* w.η
    if p.name === :IsobeKakinuma
        (;Q,U,W) = _ik_state(p,m,w)
        B = (U.^2 .+ W.^2) ./ 2 .+ W .* _padded_dx(p,m,Q)
        return (;η=.-ik .* _modes(m,Q),q=.-ik .* (pressure .+ _modes(m,B)))
    elseif p.name === :MadsenBinghamLiu
        (;U,W,slope) = _mbl_surface(p,m,w)
        B = (_values(m,w.q).^2 .- W.^2 .* (1 .+ slope.^2)) ./ 2
        η = _modes(m,W .- slope .* U)
        η[1] = 0
        return (;η,q=.-ik .* (pressure .+ _modes(m,B)))
    end
    u,z = _values(m,w.q),_values(m,w.η)
    if p.name === :MadsenSorensen
        A = 1 .+ (l.a+one(d)/3) .* (k .* d).^2
        B = g*d .* (1 .+ (l.a+p.τ) .* (k .* d).^2) .* w.η
        return (;η=.-ik .* w.q,q=.-ik .* (B .+ _modes(m,u.^2 ./ H .+ g/2 .* z.^2)) ./ A)
    end
    Q = _modes(m,H .* u)
    ux = _values(m,ik .* w.q)
    if p.name === :KaupBoussinesq
        Q .-= d^3/3 .* k.^2 .* w.q
        return (;η=.-ik .* Q,q=.-ik .* (pressure .+ _modes(m,u.^2 ./ 2)))
    elseif p.name === :SvardKalisch
        Q .+= l.a .* k.^2 .* w.η
        F = .-_modes(m,_values(m,Q) .* ux .+ g .* H .* _values(m,ik .* w.η)) .+ l.c .* ik.^3 .* w.q
        M(v) = (_modes(m,H .* _values(m,v[1])) .+ l.b .* k.^2 .* v[1],)
        P(v) = (v[1] ./ (d .+ l.b .* k.^2),)
        return (;η=.-ik .* Q,q=only(_wave_cg(M,P,(F,))))
    end
    uxx = _values(m,ik.^2 .* w.q)
    if p.name === :TwoComponentCamassaHolm
        B = @. 3u^2/2 - d^2*(u*uxx + ux^2/2) + g*z^2/(2d) - l.a*d*u
        return (;η=.-ik .* Q,q=.-ik .* (pressure .+ _modes(m,B)) ./ (1 .+ (k .* d).^2))
    end
    J,K = _wei_levels(p,H)
    Q .+= _modes(m,H .* J .* uxx)
    B = @. u^2/2 + K*u*uxx + (H*ux)^2/2
    F = .-ik .* (pressure .+ _modes(m,B))
    mass(v) = (v[1] .+ ik .* _modes(m,K .* _values(m,ik .* v[1])),)
    flat(v) = (v[1] ./ (1 .- _average(K) .* k.^2),)
    return (;η=.-ik .* Q,q=only(_wave_cg(mass,flat,(F,))))
end

function _invariants(p::_CoastalWave,m,w)
    d,g,l = p.domain.depth,p.domain.gravity,p.law
    p.name === :MadsenSorensen && return (;momentum=real(w.q[1]))
    conservative(p) || return (;)
    I = d*real(w.q[1])+mean_product(w.η,w.q)
    E = g*mean_product(w.η,(1 .+ p.τ .* (d .* p.k).^2) .* w.η)
    if p.name === :IsobeKakinuma
        E += mean_product(w.q,_modes(m,_ik_state(p,m,w).Q))
    elseif p.name === :TwoComponentCamassaHolm
        E += d*mean_product(w.q,(1 .+ (d .* p.k).^2) .* w.q)
        I = d*real(w.q[1])
    else
        β = p.name === :KaupBoussinesq ? -d^3/3 : l.b
        E += _average(_depth(p,m,w.η) .* _values(m,w.q).^2) + β*mean_product(w.q,p.k.^2 .* w.q)
    end
    return (;energy=E/2,momentum=I)
end
