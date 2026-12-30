# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import WaveTimeSteppers as FVTime
using WaterWaveBase: CoastalGridDomain, BoundedBasinDomain

export FiniteVolume, FiniteVolumeSolver, fv_state, cfl_step

"""
    FiniteVolume(N; bounds=(0.0, 1.0), reconstruction=:muscl, limiter=:minmod,
                 flux=:hll, bc=:wall, wet_dry=true, dry_tol=nothing,
                 dispersive_path=:elliptic)

Divide an interval or rectangle into `N` cells. Give one pair of limits
in metres per axis, or one pair for both axes. The limits set the precision.
A domain supplied to `FiniteVolumeSolver` replaces these limits and sets
the precision. A periodic box also imposes periodic boundaries.

Choose a linear MUSCL reconstruction with `:minmod`, `:mc` or `:vanleer`
limiting, the extremum-preserving `:uno` of [Harten and Osher (1987)](@cite:Harten1987),
Eq. (7.3), or the quadratic `:cweno` of [Levy et al. (2000)](@cite:Levy2000),
Eqs. (3.1) to (3.9). The Rusanov, Harten–Lax–van Leer and contact-resolving
fluxes (`:rusanov`, `:hll`, `:hllc`) follow [Toro (2024)](@cite:Toro2024),
Sections 11.3 to 11.5, and [Fernández-Nieto et al. (2008)](@cite:Fernandez-Nieto2008),
p. 797. The latter transports transverse velocity with the mass flux.

Choose `:wall`, `:periodic`, `:transmissive` (or `:outflow`), `:inflow`
or a pair for the lower and upper ends of each axis. The depth threshold
`dry_tol` in metres defaults to the square root of machine epsilon.
The regularisation of [Kurganov and Petrova (2007)](@cite:Kurganov2007),
Eq. (2.17), uses the fourth power of this threshold.

```jldoctest
julia> using DispersiveWaterWaves

julia> mesh = FiniteVolume((8, 4); bounds=((0f0, 2f0), (0f0, 1f0)), flux=:hllc);

julia> x, y = spatial_nodes(mesh); (first(x), last(y))
(0.125f0, 0.875f0)
```
"""
struct FiniteVolume{D,T<:AbstractFloat} <: AbstractDiscretization
    sizes::NTuple{D,Int}
    bounds::NTuple{D,Tuple{T,T}}
    reconstruction::Symbol
    limiter::Symbol
    flux::Symbol
    bc::NTuple{D,Tuple{Symbol,Symbol}}
    wet_dry::Bool
    dry_tol::T
    dispersive_path::Symbol
end

function _fv_bc(bc, D)
    pair = b -> b isa Symbol ? (b,b) : b
    sides = bc isa Symbol || (D == 1 && bc isa Tuple{Symbol,Symbol}) ?
        ntuple(_ -> pair(bc), D) : bc
    sides isa Tuple && length(sides) == D || throw(ArgumentError("give one boundary pair per axis"))
    return map(sides) do b
        s = pair(b)
        s isa Tuple{Symbol,Symbol} &&
            all(x -> x in (:wall,:periodic,:transmissive,:outflow,:inflow), s) ||
            throw(ArgumentError("unknown finite-volume boundary"))
        (s[1] === :periodic) == (s[2] === :periodic) ||
            throw(ArgumentError("periodicity requires both ends of an axis"))
        s
    end
end

function FiniteVolume(N; bounds=(0.0,1.0), reconstruction=:muscl, limiter=:minmod,
                      flux=:hll, bc=:wall, wet_dry=true, dry_tol=nothing,
                      dispersive_path=:elliptic)
    n = N isa Integer ? (N,) : N
    n isa Tuple && length(n) in (1,2) && all(i -> i isa Integer && i >= 3, n) ||
        throw(ArgumentError("give at least three cells on each of one or two axes"))
    D = length(n)
    B = bounds isa Tuple{Real,Real} ? ntuple(_ -> bounds, D) : bounds
    B isa Tuple && length(B) == D && all(b -> b isa Tuple{Real,Real}, B) ||
        throw(ArgumentError("give a pair of bounds for each axis"))
    T = float(promote_type(map(b -> promote_type(typeof(b[1]),typeof(b[2])), B)...))
    B = map(b -> (T(b[1]),T(b[2])), B)
    all(b -> isfinite(b[2]-b[1]) && b[2] > b[1], B) ||
        throw(ArgumentError("the bounds must be finite and increasing"))
    reconstruction in (:muscl,:uno,:cweno) || throw(ArgumentError("unknown reconstruction"))
    limiter in (:minmod,:mc,:vanleer) || throw(ArgumentError("unknown slope limiter"))
    flux in (:rusanov,:hll,:hllc) || throw(ArgumentError("unknown Riemann flux"))
    dispersive_path in (:elliptic,:pressure,:relaxation) || throw(ArgumentError("unknown dispersive path"))
    tol = isnothing(dry_tol) ? sqrt(eps(T)) : T(dry_tol)
    isfinite(tol) && tol > 0 || throw(ArgumentError("give a positive finite dry tolerance"))
    wet_dry isa Bool || throw(ArgumentError("wet_dry must be true or false"))
    return FiniteVolume(map(Int,n), B, reconstruction, limiter, flux, _fv_bc(bc,D),
                        wet_dry, tol, dispersive_path)
end

const _FVDomain = Union{PeriodicBoxDomain,CoastalGridDomain,BoundedBasinDomain}
function _fv_bind(f::FiniteVolume{D,T}, dom::_FVDomain) where {D,T}
    if dom isa PeriodicBoxDomain
        length(dom.lengths) == D || throw(DimensionMismatch("box and grid dimensions differ"))
        B = map(L -> (zero(L),L), dom.lengths)
    else
        length(dom.bounds) == D + (dom isa BoundedBasinDomain) ||
            throw(DimensionMismatch("domain and grid dimensions differ"))
        if dom isa CoastalGridDomain
            dom.coordinates === :cartesian && !dom.unstructured ||
                throw(ArgumentError("choose a structured Cartesian coastal grid"))
        end
        B = ntuple(j -> dom.bounds[j], D)
    end
    return FiniteVolume(f.sizes; bounds=B, f.reconstruction, f.limiter, f.flux, f.wet_dry,
        bc=dom isa PeriodicBoxDomain ? :periodic : f.bc,
        dry_tol=f.dry_tol == sqrt(eps(T)) ? nothing : f.dry_tol, f.dispersive_path)
end

_fv_axes(f) = map(f.bounds, f.sizes) do (a,b), n
    [a + (b-a) * (2i-1) / (2n) for i in 1:n]
end
_fv_unpack(a::Tuple{Any}) = only(a)
_fv_unpack(a::Tuple) = a
spatial_nodes(f::FiniteVolume) = _fv_unpack(_fv_axes(f))
spatial_nodes(f::FiniteVolume, dom::_FVDomain) = spatial_nodes(_fv_bind(f,dom))
_fv_widths(f) = map((b,n) -> fill((b[2]-b[1])/n, n), f.bounds, f.sizes)

# Every stencil reads its neighbours in the same order. At an end use
# constant continuation or wrap, with exterior fluxes imposed separately.
@inline function _fv_offset(I, k, i)
    CartesianIndex(Base.setindex(Tuple(I), i, k))
end
@inline function _fv_near(f, I, k, s)
    n, i = f.sizes[k], I[k]+s
    return _fv_offset(I, k, 1 <= i <= n ? i :
        f.bc[k][1] === :periodic ? mod1(i,n) : clamp(i,1,n))
end
@inline _fv_area(w, I) = prod(ntuple(j -> w[j][I[j]], length(w)))
@inline _fv_gap(w,I,J,k) = (w[k][I[k]] + w[k][J[k]])/2

function _fv_derivative!(out,f,v,w,k,order; fourth=false, onesided=false)
    for I in CartesianIndices(v)
        L,R = _fv_near(f,I,k,-1), _fv_near(f,I,k,1)
        a,b = _fv_gap(w,I,L,k), _fv_gap(w,I,R,k)
        l,r = (v[I]-v[L])/a, (v[R]-v[I])/b
        if onesided && (L == I || R == I)
            s = L == I ? 1 : -1
            j,m = _fv_near(f,I,k,s), _fv_near(f,I,k,2s)
            h,t = _fv_gap(w,I,j,k), _fv_gap(w,j,m,k)
            p,q = (v[j]-v[I])/h, (v[m]-v[j])/t
            out[I] = order == 1 ? s*(p-h*(q-p)/(h+t)) : 2(q-p)/(h+t)
        elseif fourth && f.bc[k][1] === :periodic
            ll,rr = v[_fv_near(f,I,k,-2)], v[_fv_near(f,I,k,2)]
            out[I] = order == 1 ? (8(v[R]-v[L])-(rr-ll))/(12a) :
                (16(v[R]+v[L]-2v[I])-(rr+ll-2v[I]))/(12a^2)
        else
            out[I] = order == 1 ? (b*l+a*r)/(a+b) : 2(r-l)/(a+b)
        end
    end
    out
end

function differentiate!(du, f::FiniteVolume{D}, u; order=1, dim=1, axis=dim) where D
    order in (1,2) && axis in 1:D || throw(ArgumentError("choose order 1 or 2 and a grid axis"))
    size(du) == size(u) == f.sizes || throw(DimensionMismatch("use one value per cell"))
    v = Base.mightalias(du,u) ? copy(u) : u
    _fv_derivative!(du,f,v,_fv_widths(f),axis,order; fourth=f.reconstruction === :cweno, onesided=true)
end

"""
    FiniteVolumeSolver(disc[, dom]; model=:saint_venant, depth=1, bathymetry=depth,
                       gravity=9.81, density=1, method=SSPRK33(), kwargs...)

Follow a wave over a bed at `z = −d`. Give `bathymetry` as a depth in metres,
an array, or a function of the coordinates and optionally time in seconds.
The domain supplies gravity, density and its reference depth when available.
For a moving bed the optional functions `bed_rate` and `bed_acceleration`
supply time derivatives of `d`. The default uses centred differences in time.
A prescribed `inflow(x..., t)` returns elevation and horizontal velocity.
The nonnegative `manning` and `quadratic` coefficients set the two friction
laws in [Delestre et al. (2013)](@cite:Delestre2013b), p. 271, with the
factor of gravity included in `quadratic`.

Choose `:msv` to follow rigid columns along a steep bed without an elliptic
solve. The gradient of the velocity potential is the second variable of
[Dutykh and Clamond (2016)](@cite:Dutykh2013), Eqs. (2.12) to (2.15).
The vertical motion contributes to the energy, as explained by
[Clamond et al. (2024)](@cite:Clamond2024), Section 4.7. The alternative
control-volume formulation of [Guinot et al. (2014)](@cite:Guinot2014),
Eq. (13), uses a matrix acting on discharge.

Choose `:sgn` for [Serre (1953)](@cite:Serre1953a), Eq. (22). With
`dispersive_path=:elliptic` the kinetic coefficient is `γ = 1/3 + β1/2`
and the potential coefficient is `β2/2`. Both parameters default to zero.
Equal positive parameters give the improved model of
[Clamond et al. (2017)](@cite:Clamond2015c), Eqs. (36) and (37).
Choose `model=:rsv, ε=1/2` for the non-dispersive regularisation of
[Clamond and Dutykh (2018)](@cite:Clamond2018), Eqs. (18) to (25).
The elliptic path uses the surface-gradient energy on uneven beds from
[Clamond et al. (2019)](@cite:Clamond2019), Eqs. (2.11) and (2.20).
The solver uses tridiagonal elimination or conjugate gradients as in
[Hestenes and Stiefel (1952)](@cite:Hestenes1952).
Use `:pressure` for the full classical bed terms of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019), Section 2.1.
Call `well_posedness_monitor(p,s)` to check Eq. (2.16). A negative
coefficient in the dispersive region raises a `DomainError` during a step.
The `:relaxation` path advances the extra height and its material rate
of [Favrie and Gavrilyuk (2017)](@cite:Favrie2017), Eq. (21), explicitly.
The parameter `λ` in m²/s² defaults to 100. Increase it with refinement.
This approximation concerns the flat-bed dispersive terms. The two-layer
projection of [Escalante et al. (2019)](@cite:Escalante2019), Eq. (32),
and the pressure relaxation of [Escalante and de Luna (2020)](@cite:Escalante2020),
Eq. (24), are distinct models.

Set `moving_grid=true` for conservative one-dimensional redistribution with
monitor `1 + adaptivity |ηₓ|`. Set `breaking=true` to suppress dispersion
above `slope_threshold` or `froude_threshold` and mix momentum with
`eddy_viscosity` in m²/s. This local closure uses the slope test of
[Kazolea and Ricchiuto (2024)](@cite:Kazolea2024), Section 2.4.
The Boolean switch retains its two original tests and constant mixing.
Pass `breaking=EddyViscosityBreaking()` or `breaking=RollerBreaking()`
for a local viscosity and the full `breaking_criterion` of the closure.
Both use instantaneous wet-cell data. The roller uses compression as
a proxy for the enstrophy of [Kazakova and Richard (2019)](@cite:Kazakova2019).
Use `false` or `nothing` for an undamped front.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> tank = BoundedBasinDomain(((0, 2), (-1, 1)); depth=1);

julia> p = FiniteVolumeSolver(FiniteVolume(8), tank; model=:msv);

julia> first(surface_nodes(p))
0.125
```
"""
struct FiniteVolumeSolver{D,T<:AbstractFloat,Dom,B,R,A,F,M,BM} <: AbstractDispersiveProblem{D,T}
    disc::FiniteVolume{D,T}
    domain::Dom
    model::Symbol
    bed::B
    bed_rate::R
    bed_acceleration::A
    inflow::F
    method::M
    gravity::T
    density::T
    manning::T
    quadratic::T
    γ::T
    potential::T
    λ::T
    moving_grid::Bool
    adaptivity::T
    breaking::Bool
    slope_threshold::T
    froude_threshold::T
    eddy_viscosity::T
    breaking_model::BM
    fixed_mixing::Bool
end

function _fv_method(method)
    method isa Union{FVTime.SSPRK22,FVTime.SSPRK33,FVTime.SSPRK43,FVTime.SSPRK104,
                     FVTime.IMEXARS343,LawsonDP54} || throw(ArgumentError("choose an SSP Runge–Kutta method, IMEXARS343 or LawsonDP54"))
    method
end

FiniteVolumeSolver(dom::_FVDomain, f::FiniteVolume; kwargs...) = FiniteVolumeSolver(f,dom; kwargs...)
function FiniteVolumeSolver(f::FiniteVolume{D,T}; domain=nothing, gravity=nothing, density=nothing, kwargs...) where {D,T}
    dom = isnothing(domain) ? CoastalGridDomain(f.bounds; gravity=T(something(gravity,981//100)),
                                                density=T(something(density,1))) : domain
    return FiniteVolumeSolver(f,dom; gravity=something(gravity,dom.gravity),
                              density=something(density,dom.density), kwargs...)
end

function FiniteVolumeSolver(mesh::FiniteVolume, dom::_FVDomain; model=:saint_venant,
        depth=dom isa CoastalGridDomain ? 1 : dom.depth, bathymetry=depth,
        bed_rate=nothing, bed_acceleration=nothing, gravity=dom.gravity, density=dom.density,
        inflow=nothing, method=FVTime.SSPRK33(), manning=0, quadratic=0,
        β=0, β1=β, β2=β, ε=1//2, λ=100, moving_grid=false, adaptivity=1,
        breaking=false, slope_threshold=nothing, froude_threshold=1, eddy_viscosity=1//100,
        dispersive_path=mesh.dispersive_path)
    f = _fv_bind(mesh,dom)
    T = typeof(dom.gravity)
    if dispersive_path != f.dispersive_path
        f = FiniteVolume(f.sizes; f.bounds, f.reconstruction, f.limiter, f.flux, f.bc,
                         f.wet_dry, f.dry_tol, dispersive_path)
    end
    model in (:saint_venant,:msv,:sgn,:rsv) || throw(ArgumentError("unknown water-wave model"))
    _fv_method(method)
    any(b -> :inflow in b, f.bc) && isnothing(inflow) && throw(ArgumentError("supply inflow(x..., t)"))
    moving_grid && length(f.sizes) != 1 && throw(ArgumentError("redistribution needs one dimension"))
    for v in (bathymetry,bed_rate,bed_acceleration)
        if v isa AbstractArray
            size(v) == f.sizes || throw(DimensionMismatch("bed values must match the grid"))
            moving_grid && throw(ArgumentError("give a function or scalar bed on a moving mesh"))
            all(isfinite,v) || throw(ArgumentError("give finite bed values"))
        elseif v isa Real
            isfinite(T(v)) || throw(ArgumentError("give a finite bed depth or rate"))
        end
    end
    all(x -> isfinite(T(x)) && T(x)>0, (gravity,density,λ,ε)) ||
        throw(ArgumentError("gravity, density, λ and ε must be finite and positive"))
    slope = isnothing(slope_threshold) ? inv(sqrt(T(3))) : T(slope_threshold)
    all(x -> isfinite(T(x)) && T(x)>=0, (manning,quadratic,adaptivity,slope,froude_threshold,eddy_viscosity)) ||
        throw(ArgumentError("give nonnegative finite friction, mixing and threshold values"))
    γ, b = model === :rsv ? (T(ε),T(ε)) : (one(T)/3 + T(β1)/2,T(β2)/2)
    isfinite(γ) && γ >= 0 && isfinite(b) && b >= 0 && (γ > 0 || b == 0) ||
        throw(ArgumentError("the kinetic and potential coefficients must be nonnegative and compatible"))
    (model === :rsv || !iszero(β1) || !iszero(β2)) &&
        !(model in (:rsv,:sgn) && dispersive_path === :elliptic) &&
        throw(ArgumentError("modified coefficients require the momentum formulation"))
    bm = if breaking === true
        # A zero legacy threshold marks every wet cell. Keep that exact
        # threshold on the solver, even below the positive range of the rule.
        lo = nextfloat(zero(T))
        rule = KazoleaRicchiutoCriterion(T;slope_onset=max(lo,slope),
                                         froude_onset=max(lo,T(froude_threshold)))
        EddyViscosityBreaking(;criterion=rule,viscosity_coeff=T(eddy_viscosity))
    elseif breaking === false || isnothing(breaking)
        nothing
    elseif breaking isa AbstractBreakingModel
        breaking
    else
        throw(ArgumentError("give true, false, nothing or an AbstractBreakingModel for breaking"))
    end
    return FiniteVolumeSolver(f,dom,model,bathymetry,bed_rate,bed_acceleration,inflow,method,
        T(gravity),T(density),T(manning),T(quadratic),γ,b,T(λ),moving_grid,T(adaptivity),
        !isnothing(bm),slope,T(froude_threshold),T(eddy_viscosity),bm,breaking === true)
end

"""
    breaking_model(p)

Return the attached closure or `nothing`. An explicit eddy closure
uses local mixing adapted from [Kennedy et al. (2000)](@cite:Kennedy2000).
With `breaking=true` the model records the settings of the original
constant-viscosity switch. Query `breaking_onset(p, state)` for its mask.

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(8); breaking=RollerBreaking());

julia> breaking_model(p) isa RollerBreaking
true
```
"""
breaking_model(p::FiniteVolumeSolver) = p.breaking_model
domain(p::FiniteVolumeSolver) = p.domain
discretization(p::FiniteVolumeSolver) = p.disc
boundary_conditions(p::FiniteVolumeSolver) = p.disc.bc
surface_nodes(p::FiniteVolumeSolver) = spatial_nodes(p.disc)
bathymetry(p::FiniteVolumeSolver) = p.bed
function Base.show(io::IO,p::FiniteVolumeSolver)
    d = p.disc
    print(io,"FiniteVolumeSolver(:",p.model,", ",join(d.sizes,"×"),
          " cells, :",d.reconstruction,", :",d.flux)
    p.model in (:sgn,:rsv) && print(io,", :",_fv_path(p))
    if p.fixed_mixing
        print(io,", breaking=true")
    elseif p.breaking
        print(io,", breaking=",nameof(typeof(breaking_model(p))),"(",nameof(typeof(breaking_criterion(p))),")")
    end
    print(io,")")
end
function capabilities(p::FiniteVolumeSolver{D}) where D
    SolverCapabilities(horizontal_dimension=D,domain_type=typeof(p.domain),
        variable_bed=true,moving_bed=true,arbitrary_precision=true,well_balanced=true)
end
_fv_path(p) = p.model in (:sgn,:rsv) ? p.disc.dispersive_path : p.model
_fv_high(p) = p.disc.reconstruction === :cweno && !p.moving_grid

# Linearization of the periodic, flat, fully wet elliptic path at rest.
# MUSCL and UNO freeze the centred slope in a smooth region. The limiter
# itself has no unique derivative at constant data. CWENO uses its optimal
# weights. At rest all three numerical fluxes have the same jump term.
function _fv_bloch(k,θ,r,rec)
    rec in (:muscl,:uno,:cweno) || throw(ArgumentError("choose :muscl, :uno or :cweno"))
    high = rec == :cweno
    s = sin(θ/2)^2
    c = high ? 3 : 2
    ξ = sin(θ)*(1+2s/c)
    ν = 4s^2/c
    transport = complex(ξ,-ν)
    k in (:advection,:wave) && return transport,transport
    if k in (:sgn,:isgn)
        # The elliptic face gradient and its negative adjoint contribute
        # |G|². Conversion of cell averages to point values cancels its
        # inverse in discharge recovery. Both conserved variables retain
        # the full jump dissipation. Only the off-diagonal fluxes couple.
        χ = 4s*(high ? (1+s/6)^2 : 1)
        δ = k === :sgn ? 0.0 : 1/15
        mass = 1+(1/3+δ)*r^2*χ
        # The gradient-energy stress uses centre differences and a
        # separate conversion back to cell averages.
        pressure = ξ
        if !iszero(δ)
            grad = high ? ξ : sin(θ)
            lap = 4s*(high ? 1+s/3 : 1)
            pressure += δ*r^2*grad*lap*(high ? 1-(s/6)^2 : 1)
        end
        speed = copysign(sqrt(abs(ξ))*sqrt(abs(pressure)/mass),ξ)
        return complex(speed,-ν),transport
    end
    # Scalar comparison curves use the frozen transport symbol.
    gain = k == :bbm ? inv(1+(r*ξ)^2/6) : 1.0
    return complex(_bloch_continuum(k,ξ,r),-ν*gain),transport
end

mutable struct _FVState{D,T}
    H::Array{T,D}
    q::Array{T,D}
    r::Array{T,D}
    a::Array{T,D}
    b::Array{T,D}
    x::NTuple{D,Vector{T}}
    widths::NTuple{D,Vector{T}}
    t::T
end
_fv_data(s) = (; s.H,s.q,s.r,s.a,s.b)
_fv_coord(x,I) = ntuple(k -> x[k][I[k]], length(x))
_fv_vec(v,D) = D == 1 ? (v.q,) : (v.q,v.r)

_fv_norm2(a) = sum(map(abs2,a))
_fv_at(v,I) = map(a -> a[I], v)
_fv_zero(v) = fill!(similar(v),zero(eltype(v)))

function _fv_sample(v, x, I, t)
    v isa Number && return v
    v isa AbstractArray && return v[I]
    coord = _fv_coord(x,I)
    applicable(v,coord...,t) ? v(coord...,t) : v(coord...)
end
function _fv_field(v, x, t::T, n) where T
    v isa AbstractArray && size(v) != n && throw(DimensionMismatch("use one value per cell"))
    a = Array{T}(undef,n)
    for I in CartesianIndices(a)
        a[I] = _fv_sample(v,x,I,t)
        isfinite(a[I]) || throw(ArgumentError("nonfinite value on the grid"))
    end
    a
end
_fv_bed(p,x,t) = _fv_field(p.bed,x,t,p.disc.sizes)
function _fv_rates(p,x,t::T,d) where T
    rate,acc = p.bed_rate,p.bed_acceleration
    moving = !(p.bed isa Union{Number,AbstractArray}) && applicable(p.bed,map(first,x)...,t)
    dt = sqrt(sqrt(eps(T))) * max(one(T),abs(t))
    if moving && (isnothing(rate) || isnothing(acc))
        l,r = _fv_bed(p,x,t-dt),_fv_bed(p,x,t+dt)
    end
    v = !isnothing(rate) ? _fv_field(rate,x,t,size(d)) : moving ? (r.-l)./(2dt) : _fv_zero(d)
    a = !isnothing(acc) ? _fv_field(acc,x,t,size(d)) : moving ? ((r.-d).+(l.-d))./dt^2 : _fv_zero(d)
    v,a
end

# A scalar operator M − div(K grad). Integrate over cells before elimination.
# Each row gathers the same face transmissibilities as its neighbours. A
# periodic seam adds one positive rank-one matrix to a tridiagonal system.
function _fv_tridiagonal(m, e, r)
    n = length(m)
    d, b = copy(m), copy(r)
    z = _fv_zero(m)
    z[1],z[n] = one(eltype(m)),-one(eltype(m))
    for i in 1:n
        i < n && (d[i] += e[i])
        if i > 1
            l = e[i-1]/d[i-1]
            d[i] += e[i-1]*(1-l)
            b[i] += l*b[i-1]
            z[i] += l*z[i-1]
        end
        d[i] > 0 || throw(DomainError(d[i],"the elliptic matrix lost positivity"))
    end
    b[n] /= d[n]
    z[n] /= d[n]
    for i in n-1:-1:1
        b[i] = (b[i]+e[i]*b[i+1])/d[i]
        z[i] = (z[i]+e[i]*z[i+1])/d[i]
    end
    if !iszero(e[n])
        α = e[n]*(b[1]-b[n])/(1+e[n]*(z[1]-z[n]))
        @. b -= α*z
    end
    b
end

# The fourth-order face gradient and its negative transpose compose a
# positive operator. A dry cell closes both neighbouring dispersive faces.
function _fv_facegradient(f,v,w,k,high)
    out = similar(v)
    for I in CartesianIndices(v)
        R = _fv_near(f,I,k,1)
        h = _fv_gap(w,I,R,k)
        out[I] = high && f.bc[k][1] === :periodic ?
            (27(v[R]-v[I])-(v[_fv_near(f,I,k,2)]-v[_fv_near(f,I,k,-1)]))/(24h) :
            (v[R]-v[I])/h
    end
    out
end
function _fv_divface(f,v,w,k,high=false)
    out = similar(v)
    for I in CartesianIndices(v)
        L = _fv_near(f,I,k,-1)
        a = v[I] - (L == I ? zero(eltype(v)) : v[L])
        out[I] = high && f.bc[k][1] === :periodic ?
            (27a - (v[_fv_near(f,I,k,1)]-v[_fv_near(f,I,k,-2)]))/(24w[k][I[k]]) :
            a/w[k][I[k]]
    end
    out
end
function _fv_facevalue(f,v,k,high=false; seal=false)
    out = similar(v)
    for I in CartesianIndices(v)
        R = _fv_near(f,I,k,1)
        a,b = v[I],v[R]
        out[I] = if R == I || (seal && (iszero(a) || iszero(b)))
            zero(a)
        elseif high && f.bc[k][1] === :periodic
            z = (9(a+b)-v[_fv_near(f,I,k,-1)]-v[_fv_near(f,I,k,2)])/16
            seal && z <= 0 ? (a+b)/2 : z
        else
            (a+b)/2
        end
    end
    out
end

function _fv_diffuse(f,w,K,v,high; cross=nothing)
    out = _fv_zero(v)
    for k in eachindex(K)
        h = _fv_facegradient(f,v,w,k,high)
        h .*= _fv_facevalue(f,K[k],k,high; seal=true)
        if !isnothing(cross)
            # The mixed derivative is the sum of two transposed products.
            h .+= _fv_facevalue(f,cross .* _fv_deriv(f,w,v,3-k,high),k,high)
        end
        out .+= _fv_divface(f,h,w,k,high)
    end
    out
end

_fv_deriv(f,w,v,k,high=false,order=1) =
    _fv_derivative!(similar(v),f,v,w,k,order; fourth=high)
_fv_grad(f,w,v,high=false) = ntuple(k -> _fv_deriv(f,w,v,k,high), ndims(v))
_fv_div(f,w,v,high=false) = reduce(+,ntuple(k -> _fv_deriv(f,w,v[k],k,high),length(v)))
_fv_dot(a,b) = reduce(+,map((x,y) -> x.*y,a,b))

# Conjugate gradients with a fixed traversal, also for extended precision.
function _fv_cg(A,r,pre)
    T = eltype(r)
    u = _fv_zero(r)
    s = copy(r)
    z = pre(s)
    p = copy(z)
    δ = _fv_sumprod(s,z)
    tol = (32eps(T))^2*_fv_sumprod(r,r)
    iszero(δ) && return u
    for it in 1:max(32,3length(r))
        v = A(p)
        den = _fv_sumprod(p,v)
        den > 0 || throw(DomainError(den,"the elliptic form is not positive"))
        α = δ/den
        @. u += α*p
        @. s -= α*v
        _fv_sumprod(s,s) <= tol && return u
        z = pre(s)
        next = _fv_sumprod(s,z)
        @. p = z + (next/δ)*p
        δ = next
    end
    throw(ErrorException("the finite-volume elliptic solve failed to converge"))
end
function _fv_sumprod(a,b)
    z = zero(eltype(a))
    for i in eachindex(a,b)
        z += a[i]*b[i]
    end
    z
end

function _fv_solve(f::FiniteVolume{D},w,m,K,r,high=false; cross=nothing) where D
    if D == 1
        e = _fv_facevalue(f,K[1],1; seal=true)
        for i in eachindex(e)
            e[i] /= (w[1][i]+w[1][mod1(i+1,length(e))])/2
        end
        md = m .* w[1]
        pre = b -> _fv_tridiagonal(md,e,b .* w[1])
        (!high || f.bc[1][1] !== :periodic) && return pre(r)
    else
        # A Robin boundary contributes a signed term to the diagonal.
        weight = isnothing(cross) ? m : max.(abs.(m),eps(eltype(m)))
        pre = b -> b ./ weight
    end
    _fv_cg(v -> m.*v .- _fv_diffuse(f,w,K,v,high; cross),r,pre)
end

function elliptic_solve!(u, disc::FiniteVolume{D}, H, γ, rhs; bc=disc.bc) where D
    size(u) == size(H) == size(rhs) == disc.sizes || throw(DimensionMismatch("use one value per cell"))
    T = eltype(H)
    isfinite(T(γ)) && T(γ) >= 0 || throw(ArgumentError("choose finite γ ⩾ 0"))
    all(isfinite,rhs) && all(h -> isfinite(h) && h >= 0,H) || throw(ArgumentError("invalid elliptic data"))
    f = bc == disc.bc ? disc : FiniteVolume(disc.sizes; disc.bounds, bc, disc.dry_tol, disc.reconstruction)
    wet = H .> f.dry_tol
    K = ifelse.(wet,T(γ).*H.^3,zero(T))
    m = ifelse.(wet,H,one(T))
    u .= _fv_solve(f,_fv_widths(f),m,ntuple(_ -> K,D),ifelse.(wet,rhs,zero(T)),
                   f.reconstruction === :cweno && all(wet))
end

# In two dimensions the kinetic energy depends on div(u). Eliminate both
# velocities through the scalar A = γ H³ div(u) with gradient −div*.
function _fv_adjgrad(f,w,v,k,high)
    a = _fv_deriv(f,w,v,k,high)
    if f.bc[k][1] !== :periodic
        for I in CartesianIndices(v)
            I[k] == 1 && (a[I] += v[I]/w[k][1])
            I[k] == f.sizes[k] && (a[I] -= v[I]/w[k][end])
        end
    end
    a
end
function _fv_stress(f,w,H,u,K,high)
    if ndims(H) == 1
        return (_fv_diffuse(f,w,(K,),u[1],high),)
    end
    A = K .* _fv_div(f,w,u,high)
    ntuple(j -> _fv_adjgrad(f,w,A,j,high),2)
end
function _fv_recover(f,w,H,m,K,high)
    wet = H .> f.dry_tol
    h = ifelse.(wet,H,one(eltype(H)))
    if ndims(H) == 1
        return (_fv_solve(f,w,h,(K,),ifelse.(wet,m[1],zero(eltype(H))),high),)
    end
    v = map(a -> a .* wet ./ h,m)
    B = sqrt.(K)
    G = a -> ntuple(j -> _fv_adjgrad(f,w,a,j,high) .* wet ./ h,2)
    z = _fv_cg(a -> a .- B .* _fv_div(f,w,G(B.*a),high), B .* _fv_div(f,w,v,high), identity)
    return map((a,b) -> a.+b,v,G(B.*z))
end

# Average-to-point and point-to-average conversions for nonlinear products.
# The omitted terms are fourth order on a uniform mesh.
function _fv_convert(f,w,a,sgn,high)
    high || return a
    out = copy(a)
    for k in 1:ndims(a)
        f.bc[k][1] === :periodic || continue
        out .+= (sgn*w[k][1]^2/24).*_fv_deriv(f,w,a,k,false,2)
    end
    out
end

# Invert the same averaging correction when forming a state and when
# recovering discharge. A second truncated series here would alter the
# prescribed velocity even before the first time step.
function _fv_average(f,w,a,high)
    high || return a
    if ndims(a)==1
        f.bc[1][1] === :periodic || return a
        t = one(eltype(a))
        return _fv_tridiagonal(fill(t,size(a)),fill(t/24,size(a)),a)
    end
    _fv_cg(v -> _fv_convert(f,w,v,-1,true),a,identity)
end

function _fv_smooth(p,w,H,active)
    _fv_high(p) && all(active) || return false
    # Prevent a negative point value at a sharp, barely wet front.
    h = _fv_convert(p.disc,w,H,-1,true)
    return all(i -> h[i] > max(p.disc.dry_tol,H[i]/2),eachindex(h))
end

@inline function _fv_speed(h,m,tol)
    h >= tol && return m/h
    iszero(h) && return zero(m)
    y = h/tol
    (m/tol)*y*sqrt(2/(1+y^4))
end

# The switch is local. Suppress gradient energy on either side of a
# shore so that extrapolation never draws a pressure through dry land.
function _fv_active(f,H)
    wet = H .> f.dry_tol
    all(wet) && return wet
    active = copy(wet)
    for I in CartesianIndices(H), k in 1:ndims(H)
        active[I] &= wet[_fv_near(f,I,k,-1)] && wet[_fv_near(f,I,k,1)]
    end
    active
end

function _fv_velocity(p,s,w,x,t,d)
    f,H = p.disc,s.H
    m = _fv_vec(s,ndims(H))
    path = _fv_path(p)
    if path === :msv
        grad = _fv_grad(f,w,d,_fv_high(p))
        dt,_ = _fv_rates(p,x,t,d)
        v = .-(dt .+ _fv_dot(grad,m)) ./ (1 .+ _fv_dot(grad,grad))
        return map((a,g) -> ifelse.(H .> f.dry_tol,a .+ v.*g,zero(eltype(H))),m,grad)
    elseif path === :elliptic
        active = _fv_active(f,H)
        high = _fv_smooth(p,w,H,active)
        h = _fv_convert(f,w,H,-1,high)
        mom = map(a -> _fv_convert(f,w,a,-1,high),m)
        K = p.γ .* active .* h.^3
        u = _fv_recover(f,w,h,mom,K,high)
        return map(a -> _fv_speed.(H,_fv_average(f,w,h.*a,high),f.dry_tol),u)
    end
    map(a -> _fv_speed.(H,a,f.dry_tol),m)
end

"""
    fv_state(solver, η, u; time=0)

Start with surface elevation in metres and depth-averaged velocity in m/s.
Give cell data, constants or functions evaluated at the centres. In two
dimensions give a pair of velocities or a function returning a pair.
Use the mean elevation and the ratio of discharge to depth for a comparison
with exact cell averages. Read `state.H` for total depth and `state.t` for
time. The elevation on exposed ground equals the bed height. The hydrostatic
cut follows [Audusse et al. (2004)](@cite:Audusse2004), Eq. (2.13).
For a moving shoreline, try the dam break in [Stoker (1992)](@cite:Stoker1958b),
Section 10.8, or the oscillating bowl of [Thacker (1981)](@cite:Thacker1981),
Eqs. (33) and (34).

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(4); bathymetry=x -> 0.5-x);

julia> w = fv_state(p, 0, 0); w.H == [3/8, 1/8, 0, 0]
true
```
"""
function fv_state(p::FiniteVolumeSolver{D,T},η,u; time=0) where {D,T}
    f,t = p.disc,T(time)
    isfinite(t) || throw(ArgumentError("give a finite initial time"))
    x,w = _fv_axes(f),_fv_widths(f)
    d = _fv_bed(p,x,t)
    H = max.(zero(T),d .+ _fv_field(η,x,t,f.sizes))
    all(isfinite,H) && (f.wet_dry || minimum(H)>f.dry_tol) ||
        throw(ArgumentError("finite wet depths are required with wet_dry=false"))
    if u isa Tuple
        length(u) == D || throw(DimensionMismatch("give one velocity per axis"))
        vel = map(a -> _fv_field(a,x,t,f.sizes),u)
    elseif D == 2 && !(u isa Union{Number,AbstractArray})
        vel = ntuple(k -> _fv_field((z...) -> begin
            z0 = Base.front(z)
            v = applicable(u,z...) ? u(z...) : u(z0...)
            v isa Tuple && length(v) == 2 || throw(ArgumentError("return a pair of velocities"))
            v[k]
        end,x,t,f.sizes),2)
    else
        a = _fv_field(u,x,t,f.sizes)
        vel = D == 1 ? (a,) : (a,_fv_zero(a))
    end
    mom = map(v -> H.*v,vel)
    a,b = _fv_zero(H),_fv_zero(H)
    path = _fv_path(p)
    if path === :msv
        g = _fv_grad(f,w,d,_fv_high(p))
        dt,_ = _fv_rates(p,x,t,d)
        vertical = .-dt .- _fv_dot(g,vel)
        mom = map((v,z) -> ifelse.(H .> f.dry_tol,v .- vertical.*z,zero(T)),vel,g)
    elseif path === :elliptic
        active = _fv_active(f,H)
        high = _fv_smooth(p,w,H,active)
        h = _fv_convert(f,w,H,-1,high)
        U = map(m -> _fv_speed.(h,_fv_convert(f,w,m,-1,high),f.dry_tol),mom)
        stress = _fv_stress(f,w,h,U,p.γ.*active.*h.^3,high)
        mom = map((m,z) -> m .- _fv_average(f,w,z,high),mom,stress)
    elseif path === :relaxation
        a .= H.^2
        b .= .-H.^2 .* _fv_div(f,w,vel,_fv_high(p))
    end
    _FVState(H, mom[1], D == 1 ? _fv_zero(H) : mom[2], a,b,x,w,t)
end

function _fv_check(p::FiniteVolumeSolver{D,T},s) where {D,T}
    s isa _FVState{D,T} && all(a -> size(a)==p.disc.sizes,_fv_data(s)) ||
        throw(DimensionMismatch("use a state on this grid in the solver precision"))
    all(a -> all(isfinite,a),_fv_data(s)) && minimum(s.H)>=0 ||
        throw(DomainError(minimum(s.H),"nonfinite state or negative depth"))
end
function surface_elevation(p::FiniteVolumeSolver,s)
    _fv_check(p,s)
    s.H .- _fv_bed(p,s.x,s.t)
end
surface_nodes(p::FiniteVolumeSolver,s) = (_fv_unpack(s.x),surface_elevation(p,s))
function velocity(p::FiniteVolumeSolver,s)
    _fv_check(p,s)
    _fv_unpack(_fv_velocity(p,s,s.widths,s.x,s.t,_fv_bed(p,s.x,s.t)))
end

@inline _fv_mm(a,b) = (a>0 && b>0) ? min(a,b) : (a<0 && b<0) ? max(a,b) : zero(a)

# The return values are the two traces from this cell. The quadratic
# interpolates means, hence its second difference contributes Δ²v/12
# at either face in the optimal reconstruction.
@inline function _fv_traces(f,w,v,I,k,shore=false)
    c = v[I]
    shore && return (c,c)
    L,R = _fv_near(f,I,k,-1),_fv_near(f,I,k,1)
    a,b = c-v[L],v[R]-c
    h = w[k][I[k]]
    l,r = _fv_gap(w,I,L,k),_fv_gap(w,I,R,k)
    if f.reconstruction === :muscl
        a,b = a*(h/l), b*(h/r)
        slope = if f.limiter === :mc
            _fv_mm(_fv_mm(2a,2b),(a+b)/2)
        elseif f.limiter === :vanleer
            iszero(_fv_mm(a,b)) ? zero(c) : 2a*(b/(a+b))
        else
            _fv_mm(a,b)
        end
        return c-slope/2,c+slope/2
    elseif f.reconstruction === :uno
        LL,RR = _fv_near(f,I,k,-2),_fv_near(f,I,k,2)
        dl,dr = a/l,b/r
        ll,rr = _fv_gap(w,L,LL,k),_fv_gap(w,R,RR,k)
        κ = (dr-dl)/(l+r)
        slope = h*_fv_mm(dl+l*_fv_mm(κ,(dl-(v[L]-v[LL])/ll)/(l+ll)),
                         dr-r*_fv_mm(κ,((v[RR]-v[R])/rr-dr)/(r+rr)))
        return c-slope/2,c+slope/2
    end
    # On unequal cells fit the quadratic by its three integral moments.
    # The linear weights are 1/4, 1/2, 1/4. Scale the indicators before
    # taking reciprocal powers to keep Float32 and thin films in range.
    A,B = a*(h/l),b*(h/r)
    dl,dr = (h+2w[k][L[k]])/(6h),(h+2w[k][R[k]])/(6h)
    κ = (B-A)/(dl+dr)
    slope = A+κ*dl
    mid = 2slope-(A+B)/2
    δ = max(eps(typeof(c)),inv(oftype(c,f.sizes[k]))^2)*max(one(c),abs2(c))
    u,vv,z = δ+A^2,δ+B^2,δ+mid^2+13κ^2/3
    t = min(u,vv,z)
    α,β,γ = (t/u)^2,(t/vv)^2,2(t/z)^2
    norm = α+β+γ
    jump = (α*A+β*B+γ*mid)/(2norm)
    base = c + γ*κ/(6norm)
    base-jump,base+jump
end

# A further closure can implement breaking_onset(model, cell) for the
# same named wet-cell inputs and return a Boolean and a viscosity in m²/s.
_fv_mixing(bm::AbstractBreakingModel,cell) = breaking_onset(bm,cell)
function _fv_mixing(bm::_FrontClosure,cell)
    (;slope,rate,H,g,u,strain) = cell
    c = sqrt(g*H)
    det = _detect(bm.criterion,slope,rate,H,g,u,c)
    ν = if !det.breaking
        zero(H)
    elseif bm isa RollerBreaking
        oftype(H,bm.friction)*H^2*max(-strain,zero(H))
    else
        _eddy_mixing(bm,det,slope,rate,H,c)
    end
    (;breaking=det.breaking,viscosity=ν)
end

function _fv_breakers(p,H,η,u,w)
    f,g,T = p.disc,p.gravity,eltype(H)
    mask = falses(size(H))
    p.breaking || return mask,nothing,zero(T)
    grad = _fv_grad(f,w,η)
    ν = _fv_zero(H)
    if p.fixed_mixing
        for I in CartesianIndices(H)
            mask[I] = H[I] > f.dry_tol &&
                (_fv_norm2(_fv_at(grad,I)) >= p.slope_threshold^2 ||
                 _fv_norm2(_fv_at(u,I)) >= p.froude_threshold^2*g*H[I])
            mask[I] && (ν[I] = p.eddy_viscosity)
        end
        return mask,ν,p.eddy_viscosity
    end
    rate = _fv_div(f,w,map(v -> H.*v,u))
    bm = _field_closure(p.breaking_model,T)
    strain = bm isa EddyViscosityBreaking ? nothing : _fv_div(f,w,u)
    for I in CartesianIndices(H)
        H[I] > f.dry_tol || continue
        cell = (;slope=sqrt(_fv_norm2(_fv_at(grad,I))),rate=-rate[I],H=H[I],
                g,u=_fv_at(u,I),strain=isnothing(strain) ? zero(T) : strain[I])
        result = _fv_mixing(bm,cell)
        mask[I] = result.breaking
        mask[I] || continue
        ν[I] = result.viscosity
        isfinite(ν[I]) && ν[I]>=0 || throw(ArgumentError("give a finite nonnegative breaking viscosity"))
    end
    return mask,ν,maximum(ν)
end

"""
    breaking_onset(solver::FiniteVolumeSolver, state)

Read the exact `breaking` mask (also `indicator`) and `viscosity` in m²/s
used by the solver at this instant. Dry cells stay inactive. Each stage
uses a fresh front, zero reference velocity and the long-wave crest proxy.
For a custom model extend `breaking_onset(model, cell)`. The named tuple
contains `slope`, signed `rate`, `H`, `g`, velocity tuple `u` and divergence
`strain` in SI units. Return `breaking` and a finite nonnegative `viscosity`.

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(8); breaking=RollerBreaking());

julia> any(breaking_onset(p, fv_state(p, 0, 0)).breaking)
false
```
"""
function breaking_onset(p::FiniteVolumeSolver,s::_FVState)
    _fv_check(p,s)
    d = _fv_bed(p,s.x,s.t)
    u = _fv_velocity(p,s,s.widths,s.x,s.t,d)
    flag,ν,_ = _fv_breakers(p,s.H,s.H.-d,u,s.widths)
    (;breaking=flag,indicator=flag,viscosity=isnothing(ν) ? _fv_zero(s.H) : ν)
end

# Staggered pressure diffusion and reaction in Eqs. (2.9) to (2.16).
# The mixed term uses cell gradients. The diagonal retains a face
# difference even on the shortest mode. At a wall Eq. (2.26) cancels
# the boundary flux of the right hand side and the reaction divergence.
function _fv_monitor(f,w,H,d,active,high)
    T = eltype(H)
    h = ifelse.(active,H,one(T))
    grad(a,k) = _fv_derivative!(similar(a),f,a,w,k,1;fourth=high,onesided=true)
    z = ntuple(k -> grad(d,k),ndims(H))
    Y = 4 .+ _fv_dot(z,z)
    c = map(a -> a .* active ./ (h.^2 .* Y),z)
    base = 2 .* (Y .- 3) ./ (Y .* h.^3)
    W,diagonal = copy(base),copy(base)
    for k in eachindex(z)
        # Test the physical coefficient before folding the Robin terms
        # into the matrix. An inclined plane can have a large wall term.
        W .+= grad(c[k],k)
        face = _fv_facevalue(f,c[k],k,high)
        diagonal .+= _fv_divface(f,face,w,k,high)
    end
    return (; h,z,Y,W,diagonal)
end

function well_posedness_monitor(p::FiniteVolumeSolver,s)
    _fv_check(p,s)
    f,H,w = p.disc,s.H,s.widths
    d = _fv_bed(p,s.x,s.t)
    active = _fv_active(f,H)
    high = _fv_smooth(p,w,H,active)
    h = _fv_convert(f,w,H,-1,high)
    M = _fv_monitor(f,w,h,_fv_convert(f,w,d,-1,high),active,high)
    value = ifelse.(active,M.W,oftype(s.t,Inf))
    low = minimum(value)
    return (; coefficient=value, minimum=low, well_posed=low >= 0, active)
end

function _fv_pressure(p,s,u,w,x,t,d,active,high)
    f,g = p.disc,p.gravity
    H = _fv_convert(f,w,s.H,-1,high)
    dt,dtt = _fv_rates(p,x,t,d)
    d = _fv_convert(f,w,d,-1,high)
    η = H.-d
    (; h,z,Y,W,diagonal) = _fv_monitor(f,w,H,d,active,high)
    T,D = eltype(h),ndims(h)
    for I in CartesianIndices(h)
        active[I] && W[I]<0 && throw(DomainError(W[I],
            "the pressure coefficient in Eq. (2.16) is negative at $I"))
    end
    U = map(a -> _fv_convert(f,w,s.H.*a,-1,high)./h,u)
    E = _fv_grad(f,w,η,high)
    R = dtt .+ 2 .* _fv_dot(U,_fv_grad(f,w,dt,high)) .- g .* _fv_dot(E,z)
    for k in 1:D
        R .+= U[k].^2 .* _fv_deriv(f,w,d,k,high,2)
    end
    div = _fv_div(f,w,U,high)
    F = 2 .* div.^2
    cross = nothing
    if D == 2
        R .+= 2 .* U[1].*U[2].*_fv_deriv(f,w,z[1],2,high)
        F .-= 2 .* (_fv_deriv(f,w,U[1],1,high).*_fv_deriv(f,w,U[2],2,high) .-
                    _fv_deriv(f,w,U[1],2,high).*_fv_deriv(f,w,U[2],1,high))
        cross = .-z[1].*z[2].*active ./ (h.*Y)
    end
    F .-= 6 .* R ./ (h.*Y)
    for k in 1:D
        B = _fv_facevalue(f,R.*z[k]./Y,k,high)
        B .+= g .* _fv_facegradient(f,η,w,k,high)
        for I in CartesianIndices(h)
            active[I] && active[_fv_near(f,I,k,1)] || (B[I]=zero(T))
        end
        F .+= _fv_divface(f,B,w,k,high)
    end
    K = map(a -> active .* (1 .- a.^2 ./ Y) ./ h,z)
    P = _fv_solve(f,w,ifelse.(active,6 .* diagonal,one(T)),K,ifelse.(active,.-F,zero(T)),high; cross)
    gradP = _fv_grad(f,w,P,high)
    bottom = (6 .* P ./ h .+ h.*R .+ _fv_dot(gradP,z))./Y
    return map((a,b) -> _fv_convert(f,w,active.*(a.-bottom.*b),1,high),gradP,z)
end

# Noether momentum flux. With one axis this reduces to Eq. (2.20)
# of Clamond, Dutykh and Mitsotakis. In two dimensions the kinetic
# tensor is H³ [(div u)² I + (div u) (grad u)ᵀ]. The gradient energy
# contributes H grad[div(H² grad η) − H |grad η|²].
function _fv_dispersive!(r,p,s,u,w,x,t,d,mask)
    f,H = p.disc,s.H
    active = _fv_active(f,H) .& .!mask
    any(active) || return
    high = _fv_smooth(p,w,H,active)
    dst = _fv_vec(r,ndims(H))
    if _fv_path(p) === :pressure
        acc = _fv_pressure(p,s,u,w,x,t,d,active,high)
        for k in eachindex(dst)
            dst[k] .+= acc[k]
        end
        return
    end
    h = _fv_convert(f,w,H,-1,high)
    U = map(a -> _fv_speed.(h,_fv_convert(f,w,H.*a,-1,high),f.dry_tol),u)
    div = _fv_div(f,w,U,high)
    A = active .* p.γ .* h.^3 .* div
    for j in eachindex(dst), k in eachindex(dst)
        tensor = A .* _fv_deriv(f,w,U[k],j,high)
        j == k && (tensor .+= A .* div)
        dst[j] .+= _fv_convert(f,w,_fv_deriv(f,w,tensor,k,high),1,high) .* active
    end
    iszero(p.potential) && return
    bed = _fv_convert(f,w,d,-1,high)
    η = h .- bed
    E,S = _fv_grad(f,w,η,high),_fv_grad(f,w,bed,high)
    # Put the capillary-type stress in divergence form. The only
    # remaining body force is H² Hess(d) grad(η), zero on flat beds.
    lap = reduce(+,ntuple(k -> _fv_deriv(f,w,η,k,high,2),ndims(H)))
    B = h .* lap .+ 3 .* _fv_dot(E,E)./2 .+ 2 .* _fv_dot(E,S)
    for j in eachindex(dst), k in eachindex(dst)
        stress = .-E[k] .* (E[j].+S[j])
        j == k && (stress .+= B)
        curvature = j == k ? _fv_deriv(f,w,bed,k,high,2) : _fv_deriv(f,w,S[j],k,high)
        term = _fv_deriv(f,w,active .* h.^2 .* stress,k,high) .+ h.^2 .* E[k] .* curvature
        dst[j] .+= (p.potential*p.gravity) .* active .* _fv_convert(f,w,term,1,high)
    end
end

# Supply the states on both sides of a face in the same orientation.
# Transport discharge, not a product of independently averaged factors.
struct _FVTrace{T,D}
    h::T
    d::T
    η::T
    u::NTuple{D,T}
    m::NTuple{D,T}
    a::T
    b::T
    kinetic::T
end

function _fv_primitives(p,s,w,x,t)
    H,f = s.H,p.disc
    d = _fv_bed(p,x,t)
    η = H .- d
    u = _fv_velocity(p,s,w,x,t,d)
    mask,viscosity,νmax = _fv_breakers(p,H,η,u,w)
    path = _fv_path(p)
    m = _fv_vec(s,ndims(H))
    Q = path in (:elliptic,:msv) ? map(a -> H.*a,u) : m
    a,b,K = _fv_zero(H),_fv_zero(H),_fv_zero(H)
    if path === :msv
        dt,_ = _fv_rates(p,x,t,d)
        v = .-dt .- _fv_dot(u,_fv_grad(f,w,d,_fv_high(p)))
        K .= (_fv_dot(u,u) .+ v.^2)./2 .+ v.*dt
    elseif path === :relaxation
        for I in eachindex(H)
            H[I] > f.dry_tol && !mask[I] || continue
            a[I] = s.a[I]/H[I]-H[I]
            b[I] = s.b[I]/H[I]
        end
    end
    return (; H,d,η,u,Q,m,a,b,K,mask,viscosity,νmax)
end

function _fv_pair(p,w,V,I,k)
    f,H = p.disc,V.H
    path = _fv_path(p)
    # At a wet front a high-order discharge divided by an independently
    # reconstructed, nearly zero depth can launch a spurious jet. Revert
    # both traces together when the stencil contains such a large jump.
    h0,hl,hr = H[I],H[_fv_near(f,I,k,-1)],H[_fv_near(f,I,k,1)]
    shore = min(h0,hl,hr) <= max(f.dry_tol,max(h0,hl,hr)/2)
    η = _fv_traces(f,w,V.η,I,k,shore)
    d = _fv_traces(f,w,V.d,I,k,shore)
    if !shore && min(η[1]+d[1],η[2]+d[2]) < h0/2
        shore = true
        η,d = (V.η[I],V.η[I]), (V.d[I],V.d[I])
    end
    Q = map(a -> _fv_traces(f,w,a,I,k,shore),V.Q)
    m = V.Q === V.m ? Q : map(a -> _fv_traces(f,w,a,I,k,shore),V.m)
    a,b = _fv_traces(f,w,V.a,I,k,shore),_fv_traces(f,w,V.b,I,k,shore)
    K = _fv_traces(f,w,V.K,I,k,shore)
    return ntuple(2) do i
        h = max(zero(H[I]),η[i]+d[i])
        if h <= f.dry_tol || h < H[I]/4 || shore
            v = _fv_at(V.u,I)
            M = path === :msv ? _fv_at(V.m,I) : map(z -> z*h,v)
        else
            v = map(z -> z[i]/h,Q)
            M = map(z -> z[i],m)
        end
        _FVTrace(h,d[i],η[i],v,M,a[i],b[i],K[i])
    end
end

function _fv_boundary(p,L,k,side,x,I,t)
    bc = p.disc.bc[k][side]
    if bc === :wall
        v = Base.setindex(L.u,-L.u[k],k)
        m = Base.setindex(L.m,-L.m[k],k)
        return _FVTrace(L.h,L.d,L.η,v,m,L.a,L.b,L.kinetic)
    elseif bc === :inflow
        z = Base.setindex(_fv_coord(x,I),p.disc.bounds[k][side],k)
        η,u = p.inflow(z...,t)
        T = typeof(t)
        h = max(zero(T),T(η)+L.d)
        v = u isa Tuple ? map(T,u) : (T(u),)
        length(v)==length(z) || throw(DimensionMismatch("give a velocity per axis at inflow"))
        m = p.model === :msv ? v : map(q -> h*q,v)
        return _FVTrace(h,L.d,T(η),v,m,zero(T),zero(T),_fv_norm2(v)/2)
    end
    L
end

# One common flux and two hydrostatic pressure differences. Subtract
# the adjacent hydrostatic pressures algebraically before rounding.
function _fv_flux(p,L,R,k)
    g = p.gravity
    path,flux = _fv_path(p),p.disc.flux
    msv,relax = path === :msv,path === :relaxation
    z = zero(g)
    d = min(L.d,R.d)
    l,r = max(z,L.η+d),max(z,R.η+d)
    u,v = L.u[k],R.u[k]
    al,ar = l+L.a,r+R.a
    cl = sqrt(g*l + (relax && l>p.disc.dry_tol ? p.λ*(al/l)^2/3 : z))
    cr = sqrt(g*r + (relax && r>p.disc.dry_tol ? p.λ*(ar/r)^2/3 : z))
    sl,sr = min(z,u-cl,v-cr),max(z,u+cl,v+cr)
    speed = max(-sl,sr)
    if flux === :rusanov
        sl,sr = -speed,speed
    end
    A = sr==sl ? one(g)/2 : sr/(sr-sl)
    B = one(g)-A
    C = sl*A
    left,right = A*l*u-C*l,B*r*v+C*r
    mass = A*l*u + B*r*v + C*(r-l)
    jump = msv ? g*(r-l) : g*(r-l)*(r+l)/2
    pressure = if relax
        pl = l>p.disc.dry_tol ? al*L.a/l : z
        pr = r>p.disc.dry_tol ? ar*R.a/r : z
        -p.λ*(A*pl+B*pr)/3
    else
        z
    end
    momentum = ntuple(length(L.u)) do j
        if msv
            j == k ? A*L.kinetic+B*R.kinetic+C*(R.m[j]-L.m[j]) : z
        elseif j != k && flux === :hllc
            mass*(mass>=0 ? L.u[j] : R.u[j])
        else
            ml = L.h>0 ? L.m[j]*(l/L.h) : z
            mr = R.h>0 ? R.m[j]*(r/R.h) : z
            A*u*ml + B*v*mr + C*(mr-ml) + (j==k ? pressure : z)
        end
    end
    a = relax ? left*al+right*ar : z
    b = relax ? left*L.b+right*R.b : z
    return (; mass,momentum,a,b,minus=B*jump,plus=-A*jump,speed)
end

# A normal reconstruction in two dimensions gives a face mean. In a
# smooth region the mean of uv differs from the product of the means
# by Δu Δv/12 to fourth order, where Δ is a tangential difference.
# Apply the quotient rule to Qₖ mⱼ/H. The pressure uses Δη so the
# correction vanishes at rest, even where the bed changes across a face.
function _fv_transverse(p,V,k,I,J)
    f = p.disc
    l,r = _fv_near(f,I,3-k,-1), _fv_near(f,I,3-k,1)
    a,b = _fv_near(f,J,3-k,-1), _fv_near(f,J,3-k,1)
    h = (V.H[I]+V.H[J])/2
    z = zero(h)
    min(V.H[l],V.H[r],V.H[a],V.H[b],V.H[I],V.H[J]) > max(f.dry_tol,h/2) ||
        return (z,z)
    diff(v) = ((v[r]-v[l])+(v[b]-v[a]))/4
    du,dh,dη = diff(V.u[k]),diff(V.H),diff(V.η)
    ntuple(2) do j
        m = V.m[j]
        du*(diff(m)-(m[I]+m[J])*dh/(2h))/12 + (j==k ? p.gravity*dη^2/24 : z)
    end
end

function _fv_faces(p,V,w,x,t,k)
    f = p.disc
    cells = CartesianIndices(V.H)
    traces = map(I -> _fv_pair(p,w,V,I,k),cells)
    n = Base.setindex(f.sizes,f.sizes[k]+1,k)
    faces = map(CartesianIndices(n)) do J
        I = _fv_offset(J,k,clamp(J[k],1,f.sizes[k]))
        if J[k] == 1
            R = traces[I][1]
            L = f.bc[k][1] === :periodic ? traces[_fv_near(f,I,k,-1)][2] :
                _fv_boundary(p,R,k,1,x,I,t)
        elseif J[k] > f.sizes[k]
            L = traces[I][2]
            R = f.bc[k][2] === :periodic ? traces[_fv_near(f,I,k,1)][1] :
                _fv_boundary(p,L,k,2,x,I,t)
        else
            L,R = traces[_fv_near(f,I,k,-1)][2],traces[I][1]
        end
        flux = _fv_flux(p,L,R,k)
        if ndims(V.H)==2 && _fv_high(p) && _fv_path(p) in (:saint_venant,:pressure,:elliptic) &&
                (f.bc[k][1] === :periodic || 1<J[k]<=f.sizes[k])
            right = J[k]>f.sizes[k] ? _fv_near(f,I,k,1) : I
            left = _fv_near(f,right,k,-1)
            correction = _fv_transverse(p,V,k,left,right)
            return merge(flux,(; momentum=map(+,flux.momentum,correction)))
        end
        flux
    end
    (; traces,faces)
end
@inline _fv_next(I,k) = _fv_offset(I,k,I[k]+1)

function _fv_frict(p,V,I)
    h = V.H[I]
    h <= p.disc.dry_tol && return zero(h)
    speed = sqrt(_fv_norm2(_fv_at(V.u,I)))
    (p.quadratic + p.gravity*p.manning^2/cbrt(h))*speed/h
end

function _fv_evaluate(p,s,w,x,t)
    V = _fv_primitives(p,s,w,x,t)
    F = ntuple(k -> _fv_faces(p,V,w,x,t,k),ndims(s.H))
    return V,F
end

function _fv_limits(p,V,F,w)
    T = eltype(V.H)
    drain = similar(V.H)
    fastest = zero(T)
    for I in CartesianIndices(V.H)
        loss,rate = zero(T),zero(T)
        for k in eachindex(F)
            left,right = F[k].faces[I],F[k].faces[_fv_next(I,k)]
            h = w[k][I[k]]
            loss += (max(right.mass,zero(T))-min(left.mass,zero(T)))/h
            speed = max(left.speed,right.speed)
            if _fv_path(p) === :elliptic && p.potential>p.γ
                speed *= sqrt(p.potential/p.γ)
            end
            rate += speed/h
            p.breaking && (rate += 2V.νmax/h^2)
        end
        drain[I] = loss>0 ? V.H[I]/loss : T(Inf)
        if _fv_path(p) === :relaxation && V.H[I]>p.disc.dry_tol && !V.mask[I]
            rate = max(rate,sqrt(p.λ)/V.H[I])
        end
        fastest = max(fastest,rate+_fv_frict(p,V,I))
    end
    return drain,fastest
end

function _fv_cfl(cfl,T)
    0 < T(cfl) <= one(T)/2 || throw(ArgumentError("choose 0 < cfl ⩽ 1/2"))
    T(cfl)
end
function _fv_stepbound(p,V,F,w,cfl)
    drain,rate = _fv_limits(p,V,F,w)
    T = eltype(V.H)
    wave = iszero(rate) ? T(Inf) : _fv_cfl(cfl,T)/rate
    return min(wave,minimum(drain)*(1-8eps(T)))
end

"""
    cfl_step(solver, state; cfl=0.45)

Return a safe forward Euler step in seconds from the wave speeds and
outgoing discharge. A motionless dry domain has an infinite bound.
At each stage of `evolve!` the donor limits the transfer on both sides
of a shared face, following [Bollermann et al. (2013)](@cite:Bollermann2013),
Eqs. (4.7) to (4.9). Use an SSP method for moving shores. The other
methods lack the convex-combination guarantee and reject negative depths.

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(10); gravity=1);

julia> w = fv_state(p,0,0); cfl_step(p,w) ≈ 0.045
true
```
"""
function cfl_step(p::FiniteVolumeSolver{D,T},s; cfl=9//20) where {D,T}
    _fv_check(p,s)
    _fv_cfl(cfl,T)
    V,F = _fv_evaluate(p,s,s.widths,s.x,s.t)
    _fv_stepbound(p,V,F,s.widths,cfl)
end

@inline function _fv_factor(f,I,k,side,mass,scales)
    if (side==1 && mass<=0) || (side==2 && mass>=0)
        return scales[I]
    end
    J = _fv_near(f,I,k,side==1 ? -1 : 1)
    return J==I ? one(mass) : scales[J]
end

struct _FVNegativeDepth <: Exception end
function _fv_rhs!(out,s,p,w,x,t,step,linear)
    T = eltype(s.H)
    minimum(s.H) >= 0 || throw(_FVNegativeDepth())
    V,F = _fv_evaluate(p,s,w,x,T(t))
    _fv_gather!(out,p,s,V,F,w,step,linear)
    if _fv_path(p) in (:elliptic,:pressure)
        _fv_dispersive!(out,p,s,V.u,w,x,T(t),V.d,V.mask)
    end
    nothing
end

function _fv_gather!(out,p,s,V,F,w,step,linear)
    f,g = p.disc,p.gravity
    H = s.H
    path = _fv_path(p)
    dst = _fv_vec(out,ndims(H))
    T = eltype(H)
    drain,_ = _fv_limits(p,V,F,w)
    scales = min.(one(T),drain .* ((1-8eps(T))/step))
    foreach(a -> fill!(a,zero(T)),out)
    for I in CartesianIndices(H)
        h = H[I]
        for k in eachindex(F)
            a,b = F[k].faces[I],F[k].faces[_fv_next(I,k)]
            l,r = F[k].traces[I]
            dx = w[k][I[k]]
            left = _fv_factor(f,I,k,1,a.mass,scales)
            right = _fv_factor(f,I,k,2,b.mass,scales)
            out.H[I] += (left*a.mass-right*b.mass)/dx
            if path === :relaxation
                out.a[I] += (left*a.a-right*b.a)/dx
                out.b[I] += (left*a.b-right*b.b)/dx
            end
            for j in eachindex(dst)
                flux = left*a.momentum[j]-right*b.momentum[j]
                if j==k
                    # Eq. (3.8) of Audusse et al. combined with the
                    # difference of the two local pressure heads.
                    weight = path === :msv ? one(T) : (l.h+r.h)/2
                    flux += a.plus-b.minus - g*weight*(r.η-l.η)
                end
                if p.breaking && !iszero(V.νmax)
                    for side in (-1,1)
                        J = _fv_near(f,I,k,side)
                        # Use one symmetric face coefficient on the two
                        # sides. Only horizontal momentum crosses this way.
                        ν = max(V.viscosity[I],V.viscosity[J])
                        if !iszero(ν) && (p.fixed_mixing || min(h,H[J])>f.dry_tol)
                            flux += ν*min(h,H[J])*(V.u[j][J]-V.u[j][I])/_fv_gap(w,I,J,k)
                        end
                    end
                end
                dst[j][I] += flux/dx
            end
        end
        if path === :relaxation
            if h>f.dry_tol && !V.mask[I]
                out.a[I] += s.b[I]
                out.b[I] -= p.λ*V.a[I]/h
            else
                out.a[I] = 2h*out.H[I]
                out.b[I] = zero(T)
            end
        end
        drag = _fv_frict(p,V,I)
        for j in eachindex(dst)
            if path === :msv && h<=f.dry_tol
                dst[j][I] = zero(T)
            else
                dst[j][I] -= drag * (path===:msv ? V.m[j][I] : V.Q[j][I])
                isnothing(linear) || (dst[j][I] -= linear[I]*V.m[j][I])
            end
        end
    end
end

# Integrate the frozen, positive, piecewise constant monitor, then invert
# its primitive at equal increments. The overlap integrals below use a
# limited linear reconstruction on the old cells and preserve each mean.
function _fv_redistribute!(p,s)
    f = p.disc
    x,w = only(s.x),only(s.widths)
    lo,hi = only(f.bounds)
    n,T = length(x),eltype(x)
    η = surface_elevation(p,s)
    slope = _fv_deriv(f,s.widths,η,1)
    monitor = 1 .+ p.adaptivity .* abs.(slope)
    old = [lo;lo .+ cumsum(w)]
    old[end] = hi
    accum = [zero(T);cumsum(monitor.*w)]
    edges = similar(old)
    edges[1],edges[end] = lo,hi
    j = 1
    for i in 2:n
        target = accum[end]*((i-1)/T(n))
        while j<n && accum[j+1]<target
            j += 1
        end
        edges[i] = old[j]+(target-accum[j])/monitor[j]
    end
    new_w = diff(edges)
    minimum(new_w)>0 || throw(DomainError(minimum(new_w),"the monitor collapsed a cell"))
    maximum(abs,edges.-old) <= 8eps(T)*(hi-lo) && return s
    for a in _fv_data(s)
        b = similar(a)
        j = 1
        for i in eachindex(x)
            while j<n && old[j+1]<=edges[i]
                j += 1
            end
            b[i] = zero(T)
            k = j
            while k<=n && old[k]<edges[i+1]
                low,high = max(old[k],edges[i]),min(old[k+1],edges[i+1])
                δ = k==1 || k==n ? zero(T) :
                    _fv_mm((a[k]-a[k-1])/(x[k]-x[k-1]),(a[k+1]-a[k])/(x[k+1]-x[k]))
                b[i] += (high-low)*(a[k]+δ*((high+low)/2-x[k]))
                k += 1
            end
            b[i] /= new_w[i]
        end
        a .= b
    end
    w .= new_w
    x .= (edges[1:end-1].+edges[2:end])./2
    s
end

# Freeze the local drag in the implicit diagonal and leave its nonlinear
# remainder in the explicit rate. All time methods use WaveTimeSteppers.
function _fv_integrator(p,s,method,dt)
    u = _fv_data(s)
    if method isa FVTime.IMEXARS343 && (p.manning>0 || p.quadratic>0)
        V = _fv_primitives(p,s,s.widths,s.x,s.t)
        linear = map(I -> -_fv_frict(p,V,I),CartesianIndices(s.H))
        L = DiagonalLinear(nothing,linear,ndims(s.H)==2 ? linear : nothing)
    else
        linear = nothing
        L = FVTime.NoLinear()
    end
    rhs! = (r,y,t) -> _fv_rhs!(r,y,p,s.widths,s.x,t,dt[],linear)
    TimeStepper(SemilinearProblem(rhs!,L),u; method,start_time=s.t)
end

"""
    evolve!(state, solver::FiniteVolumeSolver, duration; cfl=0.45, step=nothing,
            method=solver.method, max_steps=1000000)

Advance by `duration` seconds and return the updated state. A supplied
`step` caps the step computed from the fluxes. The default `SSPRK33()`
and the two-stage `SSPRK22()` are due to [Shu and Osher (1988)](@cite:Shu1988a),
Eqs. (2.18) and (2.15). The four-stage `SSPRK43()` and ten-stage
`SSPRK104()` follow [Spiteri and Ruuth (2002)](@cite:Spiteri2002),
Table A.1, and [Ketcheson (2008)](@cite:Ketcheson2008), Pseudocode 3.
The optional `IMEXARS343()` of [Ascher et al. (1997)](@cite:Ascher1997),
Section 2.7, treats a frozen part of the drag implicitly. With no linear
part, the transformation of [Lawson (1967)](@cite:Lawson1967) in
`LawsonDP54()` gives the explicit method of
[Dormand and Prince (1980)](@cite:Dormand1980).
The moving grid redistributes cells after each step by equidistribution
as in [Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019), Eq. (2.42).
Read the current centres from `first(surface_nodes(solver,state))`.

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(16); gravity=1);

julia> s = fv_state(p, x -> 0.1cospi(2x), 0);

julia> evolve!(s,p,0.05); minimum(s.H)>0 && s.t == 0.05
true
```
"""
function evolve!(s::_FVState,p::FiniteVolumeSolver{D,T},duration::Real;
                 cfl=9//20, step=nothing, method=p.method, max_steps=1000000) where {D,T}
    _fv_check(p,s)
    _fv_method(method)
    c = _fv_cfl(cfl,T)
    cap = isnothing(step) ? T(Inf) : T(step)
    cap>0 && (isnothing(step) || isfinite(cap)) || throw(ArgumentError("choose a positive finite step"))
    finish = s.t+T(duration)
    isfinite(finish) && duration>=0 && (iszero(duration) || finish>s.t) ||
        throw(ArgumentError("give a finite nonnegative duration visible on the clock"))
    iszero(duration) && return s
    u = _fv_data(s)
    dt = Ref(zero(T))
    integrator = _fv_integrator(p,s,method,dt)
    candidate = map(similar,u)
    steps = 0
    while s.t < finish
        steps += 1
        steps<=max_steps || throw(ErrorException("the requested time needs more steps"))
        dt[] = min(cap,finish-s.t,cfl_step(p,s;cfl=c))
        retries = 0
        while true
            s.t+dt[] > s.t || throw(DomainError(dt[],"the time step vanished"))
            foreach(copyto!,candidate,u)
            good = try
                FVTime.step!(candidate,integrator,dt[])
                minimum(candidate.H)>=0
            catch err
                err isa _FVNegativeDepth || rethrow()
                false
            end
            good && break
            retries += 1
            retries<=24 || throw(DomainError(dt[],"negative stage depth, choose an SSP method"))
            dt[] /= 2
            integrator = _fv_integrator(p,s,method,dt)
        end
        f = p.disc
        !f.wet_dry && minimum(candidate.H)<=f.dry_tol &&
            throw(DomainError(minimum(candidate.H),"enable wet_dry to follow a shoreline"))
        foreach(copyto!,u,candidate)
        s.t = dt[] == finish-s.t ? finish : s.t+dt[]
        for i in eachindex(s.H)
            if s.H[i] <= f.dry_tol
                s.q[i] = s.r[i] = zero(T)
            end
        end
        p.moving_grid && _fv_redistribute!(p,s)
    end
    s
end

"""
    conserved_quantities(solver::FiniteVolumeSolver, state)

Integrate volume, mass, horizontal momentum and physical energy with the
current cell measures. Values in one dimension are per metre of crest.
The gravitational datum is `z = 0`, so the potential density per unit mass
density is `g(η² − d²)/2`. The reported energy includes bed-normal motion
for `:msv` and gradient or relaxation energy for `:sgn`. A moving bed can
supply energy, as in [Dutykh and Clamond (2016)](@cite:Dutykh2013),
Eqs. (2.18) and (2.19). Numerical fluxes, breaking and drag can dissipate it.

```jldoctest
julia> using DispersiveWaterWaves

julia> p = FiniteVolumeSolver(FiniteVolume(8); density=1000, depth=2);

julia> conserved_quantities(p,fv_state(p,0,0)).mass
2000.0
```
"""
function conserved_quantities(p::FiniteVolumeSolver{D,T},s) where {D,T}
    _fv_check(p,s)
    f,w,H,g = p.disc,s.widths,s.H,p.gravity
    d = _fv_bed(p,s.x,s.t)
    u = _fv_velocity(p,s,w,s.x,s.t,d)
    path = _fv_path(p)
    kinetic = H .* _fv_dot(u,u) ./ 2
    potential = g .* H .* (H .- 2 .* d) ./ 2
    if path === :msv || path === :pressure
        dt,_ = _fv_rates(p,s.x,s.t,d)
        v = .-dt .- _fv_dot(u,_fv_grad(f,w,d,_fv_high(p)))
        σ = path === :pressure ? H.*_fv_div(f,w,u,_fv_high(p)) : _fv_zero(H)
        kinetic .+= H .* (v.^2 .- v.*σ .+ σ.^2 ./ 3) ./ 2
    elseif path === :elliptic
        E = _fv_grad(f,w,H.-d,_fv_high(p))
        kinetic .= _fv_dot(u,_fv_vec(s,D)) ./ 2
        potential .+= (g*p.potential/2) .* H.^2 .* _fv_dot(E,E)
    elseif path === :relaxation
        for i in eachindex(H)
            H[i]>f.dry_tol || continue
            kinetic[i] += H[i]*((s.b[i]/H[i])^2+p.λ*(s.a[i]/H[i]^2-1)^2)/6
        end
    end
    V,K,P = zero(T),zero(T),zero(T)
    M = ntuple(_ -> zero(T),D)
    for I in CartesianIndices(H)
        area = _fv_area(w,I)
        V += area*H[I]
        K += area*kinetic[I]
        P += area*potential[I]
        M = ntuple(k -> M[k]+area*H[I]*u[k][I],D)
    end
    ρ = p.density
    return (; volume=V,mass=ρ*V,momentum=_fv_unpack(map(m -> ρ*m,M)),
             kinetic_energy=ρ*K,potential_energy=ρ*P,energy=ρ*(K+P))
end

volume(p::FiniteVolumeSolver,s) = conserved_quantities(p,s).volume
momentum(p::FiniteVolumeSolver,s) = conserved_quantities(p,s).momentum
kinetic_energy(p::FiniteVolumeSolver,s) = conserved_quantities(p,s).kinetic_energy
potential_energy(p::FiniteVolumeSolver,s) = conserved_quantities(p,s).potential_energy
energy(p::FiniteVolumeSolver,s) = conserved_quantities(p,s).energy
