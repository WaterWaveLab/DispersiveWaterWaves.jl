# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export SaintVenant, ModifiedShallowWater, msv_steady_flow, FNWDBaseModel, nonhydrostatic_pressure
export ModifiedBoussinesq, HyperbolicSGN, AdaptiveMovingGrid, adapt_grid!

using WaterWaveBase: CoastalGridDomain, BoundedBasinDomain
using LinearAlgebra: Tridiagonal
import WaterWaveBase: subsurface_velocity

const _BedDomain{D,T} = Union{PeriodicBoxDomain{D,T},CoastalGridDomain{D,T},BoundedBasinDomain{D,T}}
abstract type _BedProblem{D,T} <: AbstractDispersiveProblem{D,T} end
abstract type _ColumnProblem{D,T} <: _BedProblem{D,T} end

struct _BedMesh{D,T,B,F,S,R,A,G<:NTuple{D,AbstractMatrix{T}}}
    domain::B
    bathymetry::F
    disc::S
    rate::R
    acceleration::A
    x::NTuple{D,Vector{T}}
    derivative::G
    measure::T
end

# A periodic trigonometric interpolant, or the gradient between neighbouring
# cell centres on a closed interval. The negative transpose takes fluxes
# back to cells, with zero exterior flux at both ends.
function _bed_matrix(x::Vector{T}, periodic) where {T}
    n = length(x)
    n >= 3 && all(>(0),diff(x)) || throw(ArgumentError("use at least three ordered nodes per axis"))
    if periodic
        A = zeros(T,n,n)
        L = n*(x[2]-x[1])
        for i in 1:n, j in 1:n
            i == j && continue
            s = T(i-j)/n
            A[i,j] = (isodd(i-j) ? -1 : 1)*T(π)/L * (iseven(n) ? cospi(s) : one(T))/sinpi(s)
        end
    else
        A = Tridiagonal(zeros(T,n-1),zeros(T,n),zeros(T,n-1))
        for i in 1:n
            l,r = max(1,i-1),min(n,i+1)
            A[i,r] = inv(x[r]-x[l])
            A[i,l] = -A[i,r]
        end
    end
    return A
end

# A tensor grid may supply one vector per direction or two coordinate
# arrays. Extract each line once. Repeated element traces remain distinct.
_bed_line(a::AbstractVector,j) = a
_bed_line(a::AbstractMatrix,j) = selectdim(a,3-j,1)
function _bed_axes(nodes,::Val{D},::Type{T}) where {D,T}
    data = D==1 && !(nodes isa Tuple) ? (nodes,) : nodes
    data isa Tuple && length(data)==D || throw(DimensionMismatch("give one coordinate array per axis"))
    x = ntuple(j -> Vector{T}(_bed_line(data[j],j)),D)
    for j in 1:D
        all(isfinite,x[j]) && length(x[j])>=2 && issorted(x[j]) && first(x[j])<last(x[j]) ||
            throw(ArgumentError("give ordered finite coordinates in each direction"))
        if data[j] isa AbstractMatrix
            size(data[j])==length.(x) && all(I -> T(data[j][I])==x[j][I[j]],CartesianIndices(data[j])) ||
                throw(ArgumentError("the column solver needs a tensor grid"))
        end
    end
    return x
end

# A user-supplied derivative must act on the actual physical coordinates.
# In particular a unit grid cannot be silently attached to a longer tank.
function _bed_nodes(disc,dom,::Val{D},::Type{T}) where {D,T}
    periodic = dom isa PeriodicBoxDomain
    if disc isa FourierSpectral
        periodic || throw(ArgumentError("Fourier differentiation requires a periodic box"))
        return _l2axes(dom)
    end
    if disc isa ChebyshevUltraspherical
        !periodic && D == 1 && disc.mapping === :bounded ||
            throw(ArgumentError("use a bounded Chebyshev line on a bounded interval"))
        bounds = (disc.bounds,)
    elseif disc isa Union{CompactFD,SBPSATFD,ContinuousGalerkin,DiscontinuousGalerkin}
        periodic == disc.periodic || throw(ArgumentError("match the domain and grid periodicity"))
        bounds = disc.bounds
    elseif disc isa FiniteVolume
        all(s -> (s === :periodic) == periodic,Iterators.flatten(disc.bc)) ||
            throw(ArgumentError("match the domain and grid periodicity"))
        bounds = disc.bounds
    else
        throw(ArgumentError("supply a supported tensor discretisation"))
    end
    length(bounds) == D || throw(ArgumentError("match the horizontal dimensions of domain and grid"))
    for j in 1:D
        l,r = periodic ? (zero(T),dom.lengths[j]) : dom.bounds[j]
        a,b = bounds[j]
        tol = 16max(eps(T),eps(typeof(a)))*(r-l)
        abs(a-l) <= tol && abs(b-r) <= tol || throw(ArgumentError("match grid bounds to the domain"))
    end
    return _bed_axes(spatial_nodes(disc),Val(D),T)
end

# A directional derivative on a tensor grid is determined by its action
# on a single line. Its transpose gives the corresponding conservative
# divergence on the same grid.
function _bed_operator(disc,x,j,periodic)
    (isnothing(disc) || disc isa FourierSpectral) && return _bed_matrix(x[j],periodic)
    T = eltype(x[j])
    v = zeros(T,length.(x))
    y = similar(v)
    n = length(x[j])
    A = zeros(T,n,n)
    line = _bed_line(v,j)
    for i in eachindex(line)
        line[i] = 1
        if length(x)==1
            differentiate!(y,disc,v)
        else
            differentiate!(y,disc,v;dim=j)
        end
        A[:,i] .= _bed_line(y,j)
        line[i] = 0
    end
    return A
end

function _bed_mesh(dom::_BedDomain{D,T}, bathymetry, discretization;
                   sizes=nothing, bed_rate=nothing, bed_acceleration=nothing) where {D,T}
    dom isa CoastalGridDomain && (dom.coordinates != :cartesian || dom.unstructured) &&
        throw(ArgumentError("choose a structured Cartesian coastal grid"))
    periodic = dom isa PeriodicBoxDomain
    periodic && !isfinite(dom.depth) && throw(ArgumentError("a shallow-water box needs a finite depth"))
    d = something(bathymetry, dom isa CoastalGridDomain ? one(T) : dom.depth)
    D in (1,2) || throw(ArgumentError("use one or two horizontal dimensions"))
    ns = sizes isa Integer ? (sizes,) : sizes
    if !isnothing(ns)
        ns isa Tuple && length(ns)==D && all(n -> n isa Integer && n>=3,ns) ||
            throw(ArgumentError("supply one grid size of at least three per horizontal direction"))
    end
    if periodic && isnothing(discretization)
        discretization = FourierSpectral()
    end
    if isnothing(discretization)
        ns = something(ns,ntuple(_ -> 32,D))
        x = ntuple(D) do j
            l,r = dom.bounds[j]
            [l+(i-one(T)/2)*(r-l)/ns[j] for i in 1:ns[j]]
        end
    else
        x = _bed_nodes(discretization,dom,Val(D),T)
    end
    counts = length.(x)
    all(>=(3),counts) && (!periodic || counts == dom.sizes) && (isnothing(ns) || counts == ns) ||
        throw(ArgumentError("match the domain and grid node counts with at least three points per axis"))
    A = ntuple(j -> _bed_operator(discretization,x,j,periodic),D)
    volume = periodic ? prod(dom.lengths) : prod(j -> dom.bounds[j][2]-dom.bounds[j][1],1:D)
    mesh = _BedMesh(dom,d,discretization,bed_rate,bed_acceleration,x,A,volume/prod(length,x))
    minimum(_bed_sample(mesh,d,zero(T))) > 0 || throw(ArgumentError("the reference depth must be positive"))
    return mesh
end

function _bed_sample(m::_BedMesh{D,T}, f, t) where {D,T}
    args = applicable(f,map(first,m.x)...,T(t)) ? (T(t),) : ()
    return _l2field(T,m.x,f,args...)
end
# Compare the equation and the actual spatial operators by value when
# restarting. Newly constructed meshes own different arrays.
function _bed_settings(p)
    m = p.mesh
    options = map(k -> getfield(p,k),Base.tail(fieldnames(typeof(p))))
    return (typeof(p),m.domain,m.bathymetry,m.rate,m.acceleration,m.x,m.derivative,options)
end
Base.:(==)(p::_BedProblem,q::_BedProblem) = _bed_settings(p) == _bed_settings(q)
Base.isequal(p::_BedProblem,q::_BedProblem) = isequal(_bed_settings(p),_bed_settings(q))
Base.hash(p::_BedProblem,h::UInt) = hash(_bed_settings(p),h)
function Base.show(io::IO,p::_BedProblem)
    print(io,nameof(typeof(p))," on ",join(length.(p.mesh.x)," × ")," nodes")
    hasproperty(p,:layers) && print(io,", ",p.layers," layers")
    hasproperty(p,:closure) && print(io,", ",p.closure," closure")
    hasproperty(p,:variant) && print(io,", ",p.variant," variant")
end
domain(p::_BedProblem) = p.mesh.domain
discretization(p::_BedProblem) = p.mesh.disc
surface_nodes(p::_BedProblem) = _l2single(p.mesh.x)
surface_nodes(p::_BedProblem,w) = surface_nodes(p),surface_elevation(p,w)
bathymetry(p::_BedProblem) = p.mesh.bathymetry
function bathymetry(p::_BedProblem{D,T},x,t=0) where {D,T}
    f = bathymetry(p)
    f isa Real && return T(f)
    f isa AbstractArray && return _bed_interpolate(p,f,x)
    a = x isa Tuple ? x : (x,)
    return T(applicable(f,a...,T(t)) ? f(a...,T(t)) : f(a...))
end
capabilities(p::_BedProblem{D}) where {D} = SolverCapabilities(horizontal_dimension=D,
    domain_type=typeof(domain(p)),variable_bed=true,moving_bed=true,arbitrary_precision=true,well_balanced=true)

_bed_mul(A,x,j) = j == 1 ? A*x : x*transpose(A)
_bed_grad(p,x) = map((A,j) -> _bed_mul(A,x .- first(x),j),p.mesh.derivative,ntuple(identity,ndims(x)))
function _bed_div(p,X)
    return -reduce(+,map((A,x,j) -> _bed_mul(transpose(A),x,j),p.mesh.derivative,X,ntuple(identity,length(X))))
end
_bed_adv(p,u,f) = _l2dot(u,_bed_grad(p,f))
_bed_scale(H,u) = map(v -> H .* v,u)
_bed_add(u,v) = map(+,u,v)
_bed_sub(u,v) = map(-,u,v)

# Explicit derivatives are preferable for prescribed rapid bottom motions.
# Otherwise use centred differences in time with separate roundoff scales.
function _bed_data(p::_BedProblem{D,T},t) where {D,T}
    m = p.mesh
    f = m.bathymetry
    t = T(t)
    d = _bed_sample(m,f,t)
    dt = isnothing(m.rate) ? zero(d) : _bed_sample(m,m.rate,t)
    dtt = isnothing(m.acceleration) ? zero(d) : _bed_sample(m,m.acceleration,t)
    if applicable(f,map(first,m.x)...,t)
        # Cancelling the cubic term in a symmetric difference and the
        # quartic term in a symmetric sum gives fourth-order derivatives.
        # Balance their errors with eps/h and eps/h², respectively.
        scale = max(one(T),abs(t))
        if isnothing(m.rate)
            δ = scale*eps(T)^(one(T)/5)
            odd(h) = _bed_sample(m,f,t+h) .- _bed_sample(m,f,t-h)
            dt = (8 .* odd(δ) .- odd(2δ)) ./ (12δ)
        end
        if isnothing(m.acceleration)
            δ = scale*eps(T)^(one(T)/6)
            even(h) = (_bed_sample(m,f,t+h) .- d) .+ (_bed_sample(m,f,t-h) .- d)
            dtt = (16 .* even(δ) .- even(2δ)) ./ (12δ^2)
        end
    end
    return (; d,dt,dtt,b=_bed_grad(p,d))
end
function _water_height(d,η)
    H = d .+ η
    all(isfinite,H) && minimum(H)>0 || throw(DomainError(minimum(H),"a water column has gone dry"))
    return H
end
function _bed_vector(p::_BedProblem{D,T},u) where {D,T}
    f = u isa Tuple ? u : ntuple(_ -> u,D)
    length(f) == D || throw(DimensionMismatch("give $D horizontal velocity components"))
    return map(v -> _l2field(T,p.mesh.x,v),f)
end
_bed_q(p::_BedProblem{1},w) = (w.q,)
_bed_q(p::_BedProblem{2},w) = (w.q,w.r)
_bed_state(η,q) = length(q)==1 ? (; η,q=only(q)) : (; η,q=q[1],r=q[2])

for name in (:SaintVenant,:ModifiedShallowWater)
    @eval struct $name{D,T<:AbstractFloat,M} <: _ColumnProblem{D,T}
        mesh::M
        friction::T
    end
end
function _shallow(P,dom::_BedDomain{D,T},bathymetry,friction,disc;kwargs...) where {D,T}
    _physical_number(friction) && isfinite(T(friction)) && friction>=0 || throw(ArgumentError("use a finite nonnegative drag rate"))
    m = _bed_mesh(dom,bathymetry,disc;kwargs...)
    return P{D,T,typeof(m)}(m,friction)
end

"""
    SaintVenant(domain; bathymetry=nothing, friction=0, discretization=nothing, sizes=nothing)

Advance hydrostatic waves with the mass and momentum balances of
[de Saint-Venant (1871)](@cite:SV1871), Eqs. (19) and (20). The bed is
z = −d with d positive in metres. Supply a number, an array, or a function
of coordinates and optionally time in seconds. Coastal and basin domains
default to 32 cells per axis and coastal depth defaults to one metre.
A supplied tensor discretisation provides the nodes and first derivatives.
The built-in solver uses equal cell volumes and zero exterior mass flux
on a bounded grid. The fields in `coefficients(p, η, u)` are
nodal elevation and discharge. Give a pair of velocities for a plane.
On a flat periodic bed the initial elevation peak warns for kd > 0.4
and stops for kd > 1 in strict mode. Pass `regime_check=:warn` or
`regime_check=:off` to `evolve!` for deliberate short-wave experiments.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SaintVenant(PeriodicBoxDomain(10.0, 9; depth=2));

julia> volume(p, coefficients(p,0,1)) ≈ 20
true
```
"""
SaintVenant(dom::_BedDomain; bathymetry=nothing,friction=0,discretization=nothing,kwargs...) =
    _shallow(SaintVenant,dom,bathymetry,friction,discretization;kwargs...)

"""
    ModifiedShallowWater(domain; bathymetry=nothing, friction=0, discretization=nothing)

Follow rigid columns on a moving slope as in [Clamond and Dutykh (2014)](@cite:Clamond2014),
[Guinot, Clamond and Dutykh (2014)](@cite:Guinot2014) and
[Dutykh and Clamond (2016)](@cite:Dutykh2013), Eqs. (2.12) to (2.19).
The stored horizontal field is u − v∇d. The slope metric recovers u locally.
Pass `bed_rate` and `bed_acceleration` to supply exact time derivatives.
The energy includes the work of the bed through its changing elevation.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = ModifiedShallowWater(PeriodicBoxDomain(2π, 17; depth=1); bathymetry=x->1+0.3sin(x));

julia> velocity(p, coefficients(p,0,1)) ≈ ones(17)
true
```
"""
ModifiedShallowWater(dom::_BedDomain; bathymetry=nothing,friction=0,discretization=nothing,kwargs...) =
    _shallow(ModifiedShallowWater,dom,bathymetry,friction,discretization;kwargs...)

struct FNWDBaseModel{D,T<:AbstractFloat,M} <: _ColumnProblem{D,T}
    mesh::M
    closure::Symbol
    pressure_solver::Bool
    β::T
end
"""
    FNWDBaseModel(domain; closure=:sgn, bathymetry=nothing, pressure_solver=true, discretization=nothing, β=0.531)

Choose the representative horizontal velocity in the conservative base
model of [Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019), Eqs. (1.40),
(1.41), (1.53) and (1.58). Use :sgn for a depth average, :mei_lemehaute
for the bed, :aleshkov for the gradient of the bed potential, :peregrine
for the surface, or :nwogu for a fraction β below the surface.
The scalar pressure reduction applies to the depth average. The other
closures retain the time derivative of their discharge correction.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = FNWDBaseModel(PeriodicBoxDomain(2π, 9; depth=1));

julia> well_posedness_monitor(p, coefficients(p,0,0)).well_posed
true
```
"""
function FNWDBaseModel(dom::_BedDomain{D,T}; closure=:sgn,bathymetry=nothing,pressure_solver=true,
                       discretization=nothing,β=531//1000,kwargs...) where {D,T}
    closure in (:sgn,:mei_lemehaute,:aleshkov,:peregrine,:nwogu) || throw(ArgumentError("unknown velocity closure"))
    _physical_number(β) && 0 <= β <= 1 || throw(ArgumentError("choose a depth fraction in [0,1]"))
    pressure_solver isa Bool || throw(ArgumentError("choose a Boolean pressure_solver"))
    m = _bed_mesh(dom,bathymetry,discretization;kwargs...)
    return FNWDBaseModel{D,T,typeof(m)}(m,closure,pressure_solver,β)
end

struct ModifiedBoussinesq{D,T<:AbstractFloat,M} <: _ColumnProblem{D,T}
    mesh::M
    variant::Symbol
end
"""
    ModifiedBoussinesq(domain; bathymetry=nothing, variant=:consistent_peregrine, discretization=nothing)

Advance the intermediate water-wave equations of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019), Appendix B.
The material derivatives in (B.2) and (B.3) give a moving-bed energy
balance. The alternative :wnbm uses the depth-averaged weakly nonlinear
pressures of Section 1.2. The moving-bottom :pelinovsky_zheleznyak reduces
to the fully nonlinear depth-averaged equations by (A.16).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = ModifiedBoussinesq(PeriodicBoxDomain(40.0, 81; depth=1));

julia> w,c = solitary_wave(p,0.25; center=0); c ≈ sqrt(1.25)
true
```
"""
function ModifiedBoussinesq(dom::_BedDomain{D,T};bathymetry=nothing,variant=:consistent_peregrine,
                            discretization=nothing,kwargs...) where {D,T}
    variant in (:consistent_peregrine,:wnbm,:pelinovsky_zheleznyak) || throw(ArgumentError("unknown Boussinesq variant"))
    m = _bed_mesh(dom,bathymetry,discretization;kwargs...)
    return ModifiedBoussinesq{D,T,typeof(m)}(m,variant)
end

struct HyperbolicSGN{D,T<:AbstractFloat,M} <: _ColumnProblem{D,T}
    mesh::M
    λ::T
    variant::Symbol
end
"""
    HyperbolicSGN(domain; λ=100, bathymetry=nothing, discretization=nothing, variant=:favrie)

Use the enlarged system of [Favrie and Gavrilyuk (2017)](@cite:Favrie2017),
Eq. (21), with stiffness λ in m²/s² and hydrostatic topographic forcing.
The acoustic pair is separated from a repeated material speed. The slow
branch approaches classical Serre over a flat bed. The alternative
:escalante uses Eq. (4) of [Escalante, Dumbser and Castro (2019)](@cite:Escalante2019a)
with γ = 3/2 and squared artificial wave speed λ. Both are explicit and
require time steps resolving the fast oscillations.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = HyperbolicSGN(PeriodicBoxDomain(8.0, 15; depth=1); λ=1000);

julia> 0 < frequency(p,1) < 1
true
```
"""
function HyperbolicSGN(dom::_BedDomain{D,T}; λ=100,bathymetry=nothing,discretization=nothing,
                       variant=:favrie,kwargs...) where {D,T}
    _physical_number(λ) && isfinite(T(λ)) && T(λ)>0 || throw(ArgumentError("give a finite λ > 0"))
    variant in (:favrie,:escalante) || throw(ArgumentError("choose :favrie or :escalante"))
    m = _bed_mesh(dom,bathymetry,discretization;kwargs...)
    return HyperbolicSGN{D,T,typeof(m)}(m,λ,variant)
end

const _DispersiveColumn = Union{FNWDBaseModel,ModifiedBoussinesq}

function coefficients(p::_ColumnProblem{D,T},η,u=0; t=0) where {D,T}
    B = _bed_data(p,t)
    a = _l2field(T,p.mesh.x,η)
    H = _water_height(B.d,a)
    U = _bed_vector(p,u)
    if p isa ModifiedShallowWater
        v = -B.dt .- _l2dot(U,B.b)
        return _bed_state(a,_bed_sub(U,_bed_scale(v,B.b)))
    elseif p isa _DispersiveColumn
        return _bed_state(a,U)
    end
    w = _bed_state(a,_bed_scale(H,U))
    p isa HyperbolicSGN || return w
    s = _bed_div(p,U)
    if p.variant === :favrie
        return (; w...,ξ=H.^2,ζ=-H.^2 .* s)
    end
    return (; w...,ξ=zero(H),ζ=-H .* (B.dt .+ _l2dot(U,B.b) .+ H .* s ./ 2))
end
_bed_shape(p::_BedProblem) = length.(p.mesh.x)
function check_state(p::_BedProblem{D,T},w) where {D,T}
    fields = D == 1 ? (:η,:q) : (:η,:q,:r)
    p isa HyperbolicSGN && (fields = (fields...,:ξ,:ζ))
    shape = _bed_shape(p)
    w isa NamedTuple && keys(w) == fields &&
        all(a -> a isa AbstractArray{T} && size(a) == shape && all(isfinite,a),w) ||
        throw(ArgumentError("use coefficients to supply finite fields $fields of size $shape"))
    return nothing
end
surface_elevation(p::_ColumnProblem,w) = (check_state(p,w); copy(w.η))
function _column(p,w,t)
    check_state(p,w)
    B = _bed_data(p,t)
    H = _water_height(B.d,w.η)
    q = _bed_q(p,w)
    if p isa ModifiedShallowWater
        v = -(B.dt .+ _l2dot(q,B.b)) ./ (1 .+ _l2dot(B.b,B.b))
        u = _bed_add(q,_bed_scale(v,B.b))
    else
        u = p isa _DispersiveColumn ? q : _bed_scale(inv.(H),q)
        v = -B.dt .- _l2dot(u,B.b)
    end
    return (; B..., H, q, u, v, η=w.η, g=domain(p).gravity)
end
velocity(p::_ColumnProblem,w;t=0) = _l2single(_column(p,w,t).u)
volume(p::_ColumnProblem,w;t=0) = p.mesh.measure*sum(_column(p,w,t).H)
excess_volume(p::_ColumnProblem,w) = (check_state(p,w); p.mesh.measure*sum(w.η))
function _flat_depth(p)
    d = bathymetry(p)
    d isa Real && d>0 || throw(ArgumentError("give a positive constant bathymetry for a flat-bed formula"))
    return typeof(domain(p).gravity)(d)
end
function _column_inertia(p,::Type{T}) where {T}
    p isa FNWDBaseModel && p.closure !== :sgn || return one(T)/3
    level = p.closure === :peregrine ? one(T) : p.closure === :nwogu ? 1-p.β : zero(T)
    return (1-level^2)/2
end
frequency(p::_ColumnProblem{2},kx,ky) = frequency(p,(kx,ky))
function frequency(p::_ColumnProblem{D,T},k) where {D,T}
    d,g = _flat_depth(p),domain(p).gravity
    K = _wave_number(Val(D),T,k)
    if p isa HyperbolicSGN
        # The two frequencies have product A*B and squared sum A²+B²+C².
        # Recover the larger from their sum and difference, then divide.
        root = sqrt(p.λ)*(p.variant === :favrie ? one(T) : sqrt(T(3)))
        A,B,C = K*sqrt(g)*sqrt(d),root/d,root*(K/sqrt(T(3)))
        high = hypot(A+B,C)/2 + hypot(A-B,C)/2
        return min(A,B)*(max(A,B)/high)
    end
    if p isa _DispersiveColumn
        b = _column_inertia(p,T)
        return _rational_frequency(K,d,g,b-one(T)/3,b)
    end
    return K*sqrt(g)*sqrt(d)
end

function _column_rate(p::ModifiedShallowWater,w,C)
    (; H,u,v,dt,g,η) = C
    F = g .* η .+ (_l2dot(u,u) .+ v.^2) ./ 2 .+ v .* dt
    qt = _bed_sub(map(-,_bed_grad(p,F)),_bed_scale(p.friction,u))
    return _bed_state(-_bed_div(p,_bed_scale(H,u)) .- dt,qt)
end

function _hydro_rate(p,C,friction)
    (; H,u,η,g) = C
    Q = _bed_scale(H,u)
    grad = _bed_grad(p,η)
    return map(u,grad) do v,s
        -_bed_div(p,_bed_scale(v,Q)) .- H .* (g .* s .+ friction .* v)
    end
end
function _column_rate(p::SaintVenant,w,C)
    return _bed_state(-_bed_div(p,C.q) .- C.dt,_hydro_rate(p,C,p.friction))
end
function _column_rate(p::HyperbolicSGN,w,C)
    (; H,u,v,b,q,dt) = C
    ξ,ζ = w.ξ ./ H,w.ζ ./ H
    a = -_bed_div(p,_bed_scale(ξ,q))
    z = -_bed_div(p,_bed_scale(ζ,q))
    λ = p.λ
    if p.variant === :favrie
        δ = ξ ./ H .- 1
        P = -(λ/3) .* ξ .* δ
        a .+= w.ζ
        z .-= λ .* δ
        source = map(zero,q)
    else
        P = w.ξ
        a .-= λ .* (H .* _bed_div(p,u) .+ 2 .* (ζ .- v))
        z .+= 3 .* ξ ./ 2
        source = _bed_scale(3 .* ξ ./ 2,b)
    end
    qt = _bed_add(_bed_sub(_hydro_rate(p,C,0),_bed_grad(p,P)),source)
    return (; _bed_state(-_bed_div(p,q) .- dt,qt)..., ξ=a, ζ=z)
end

# The flux in (2.13) contains gη. For a steady solution of the PDE the
# available specific head is therefore H0 + d(x). The depth-only head in
# the printed (2.24) is available separately for comparison.
function _steady_root(L::T,q,g,slope,subcritical) where {T}
    isfinite(L) && L > 0 || throw(DomainError(L,"the available head must be positive and finite"))
    iszero(q) && return subcritical ? L : throw(DomainError(q,"zero discharge has no wet supercritical branch"))
    # With h = H/L the cubic is h²(1-h) = 4r²/27. Form r directly,
    # without ever squaring the dimensional discharge or cubing L.
    r = (abs(q)/L)/sqrt(g)/sqrt(L) * hypot(one(T),slope) * sqrt(T(27)/8)
    r <= 1+16eps(T) || throw(DomainError(L,"the flow is choked on this slope"))
    θ = 2asin(min(one(T),r))/3
    h = subcritical ? (1+2cos(θ))/3 : (2sin(θ/2)^2+sqrt(T(3))*sin(θ))/3
    H = L*h
    isfinite(H) && H > 0 || throw(DomainError(H,"wet depth outside the representable range"))
    return H
end

# Use the physical span for the stencil and the representable separation
# for its denominator. Near a wall take both samples on the wet side.
function _steady_slope(p,y::T,wrap=false) where {T}
    dom = domain(p)
    l,r = dom isa PeriodicBoxDomain ? (zero(T),only(dom.lengths)) : first(dom.bounds)
    h = (r-l)*eps(T)^(one(T)/5)/(2T(π))
    if !wrap && l <= y <= r && (y-h < l || y+h > r)
        δ = (y-l < r-y ? 1 : -1)*(r-l)*cbrt(eps(T))
        a,b = y+δ,y+2δ
        a != y && b != a || throw(ArgumentError("supply a bed slope at this coordinate precision"))
        d = bathymetry(p,y)
        u,v = (bathymetry(p,a)-d)/(a-y),(bathymetry(p,b)-d)/(b-y)
        return ((b-y)*u-(a-y)*v)/(b-a)
    end
    function secant(step)
        a,b = y-step,y+step
        a < y < b || throw(ArgumentError("supply a bed slope at this coordinate precision"))
        left,right = wrap ? (mod(a,r),mod(b,r)) : (a,b)
        return (bathymetry(p,right)-bathymetry(p,left))/(b-a)
    end
    return (4secant(h/2)-secant(h))/3
end

function _steady_slopes(p,x)
    dom,f,nodes = domain(p),bathymetry(p),surface_nodes(p)
    T = eltype(nodes)
    f isa Real && return zeros(T,length(x))
    # A sampled bed has only its discrete derivative. At mesh points a
    # subset query must recover exactly the same values as the full grid.
    # A function describing an open transect may have different endpoint
    # depths. Do not differentiate the artificial jump at the periodic seam.
    periodic = dom isa PeriodicBoxDomain
    if periodic && !(f isa AbstractArray)
        L = only(dom.lengths)
        isapprox(bathymetry(p,zero(T)),bathymetry(p,prevfloat(L))) ||
            return map(y -> _steady_slope(p,T(y)),x)
    end
    slopes = only(_bed_grad(p,_bed_sample(p.mesh,f,zero(T))))
    x == nodes && return slopes
    return map(x) do y
        z = periodic ? mod(T(y),only(dom.lengths)) : T(y)
        i = searchsortedfirst(nodes,z)
        i <= length(nodes) && nodes[i] == z && return slopes[i]
        f isa AbstractArray && return _bed_interpolate(p,slopes,y)
        _steady_slope(p,T(y),periodic && z == y)
    end
end

"""
    msv_steady_flow(p, q0, H0; x=surface_nodes(p), branch=:subcritical, datum=:surface, slope=nothing)

Find both wet roots for constant discharge q0 in m²/s and Bernoulli head
H0 in metres. The default fixes η + (1 + dₓ²)u²/(2g) by Eq. (2.13) of
[Dutykh and Clamond (2016)](@cite:Dutykh2013). Choosing `datum=:depth`
reproduces the depth-based cubic (2.24) and the Z branches in Eq. (4.87)
of [Clamond, Dutykh and Mitsotakis (2024)](@cite:Clamond2024). That convention
omits the varying bed elevation from the head. A choked section raises an error.
Supply the dimensionless derivative of depth as `slope` (a function, constant
or values at `x`) to override the grid derivative or off-grid differences.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = ModifiedShallowWater(PeriodicBoxDomain(8.0, 9; depth=1));

julia> f = msv_steady_flow(p, 0.5, 0.125); f.H ≈ ones(9)
true
```
"""
function msv_steady_flow(p::ModifiedShallowWater{1,T},q0,H0; x=surface_nodes(p),
                         branch=:subcritical,datum=:surface,slope=nothing) where {T}
    branch in (:subcritical,:supercritical) || throw(ArgumentError("choose a subcritical or supercritical branch"))
    datum in (:surface,:depth) || throw(ArgumentError("choose :surface or :depth"))
    iszero(p.friction) || throw(ArgumentError("use zero drag for steady flow"))
    q,E = _finite_wave(T,q0,"discharge"),_finite_wave(T,H0,"head")
    all(y -> _physical_number(y) && isfinite(T(y)),x) || throw(ArgumentError("give finite coordinates"))
    dom = domain(p)
    if !(dom isa PeriodicBoxDomain)
        l,r = first(dom.bounds)
        all(y -> l <= y <= r,x) || throw(ArgumentError("keep the transect within the basin"))
    end
    f = bathymetry(p)
    applicable(f,zero(T),zero(T)) && throw(ArgumentError("steady profiles require a stationary bed"))
    d = map(y -> bathymetry(p,y),x)
    all(y -> isfinite(y) && y>0,d) || throw(DomainError(d,"use positive finite depths"))
    slope = isnothing(slope) ? _steady_slopes(p,x) : _l2field(T,(x,),slope)
    all(isfinite,slope) || throw(ArgumentError("give finite bed slopes"))
    head = datum === :surface ? E .+ d : E .+ zero.(d)
    H = _steady_root.(head,q,dom.gravity,slope,branch===:subcritical)
    u = q ./ H
    return (; x,d,slope,H,η=H.-d,u,v=-u.*slope,branch)
end

# Matrix-free conjugate gradients on tuples of equally sampled fields.
function _bed_cg(A,b)
    T = eltype(first(b))
    inner(x,y) = sum(map(dot,x,y))
    x = map(zero,b)
    r,v = b,b
    rr = inner(r,r)
    iszero(rr) && return x
    tol = (128eps(T))^2*rr
    for _ in 1:max(60,4sum(length,b))
        Av = A(v)
        den = inner(v,Av)
        den > 0 || throw(DomainError(den,"loss of positive definiteness in the water column solve"))
        α = rr/den
        x = _bed_add(x,_bed_scale(α,v))
        r = _bed_sub(r,_bed_scale(α,Av))
        next = inner(r,r)
        next <= tol && return x
        v = _bed_add(r,_bed_scale(next/rr,v))
        rr = next
    end
    throw(ErrorException("the water column solve failed to converge"))
end

function _pressure_monitor(p,C)
    (; H,b) = C
    Y = 4 .+ _l2dot(b,b)
    star = 2 .* (Y .- 3) ./ (Y .* H.^3) .+ _bed_div(p,_bed_scale(inv.(H.^2 .* Y),b))
    return (; coefficient=star, minimum=minimum(star), well_posed=minimum(star)>=0, Y)
end

"""
    well_posedness_monitor(p, w; t=0)

Return the pointwise coefficient, its minimum, and the sufficient sign
test for the scalar pressure problem in Eq. (2.16) of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019). The test includes
surface gradients and bed curvature. Failure alone does not prove instability.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = FNWDBaseModel(PeriodicBoxDomain(10.0, 9; depth=2));

julia> well_posedness_monitor(p, coefficients(p,0,0)).minimum ≈ 1/16
true
```
"""
well_posedness_monitor(p::_DispersiveColumn,w;t=0) = _pressure_monitor(p,_column(p,w,t))

# Equations (2.9) to (2.13). The pressure sign here is the amount subtracted
# from the hydrostatic pressure per unit density, both in the column and at the bed.
function _scalar_pressure(p,C)
    (; H,b,dtt,dt,η,u,g) = C
    M = _pressure_monitor(p,C)
    M.well_posed || throw(DomainError(M.minimum,"condition (2.16) fails, use pressure_solver=false for the velocity formulation"))
    Y = M.Y
    s = _bed_grad(p,η)
    curvature = _l2dot(u,map(a -> _bed_adv(p,u,a),b))
    R = dtt .+ 2 .* _bed_adv(p,u,dt) .+ curvature .- g .* _l2dot(s,b)
    J = map(a -> _bed_grad(p,a),u)
    detJ = length(u)==1 ? zero(H) : J[1][1].*J[2][2] .- J[1][2].*J[2][1]
    F = _bed_div(p,_bed_add(_bed_scale(g,s),_bed_scale(R ./ Y,b))) .-
        6 .* R ./ (H .* Y) .+ 2 .* (_bed_div(p,u).^2 .- detJ)
    function elliptic(X)
        P = only(X)
        grad = _bed_grad(p,P)
        flux = _bed_sub(grad,_bed_scale(_l2dot(b,grad) ./ Y,b))
        return (6 .* M.coefficient .* P .- _bed_div(p,_bed_scale(inv.(H),flux)),)
    end
    P = only(_bed_cg(elliptic,(-F,)))
    Pb = (6 .* P ./ H .+ H .* R .+ _l2dot(_bed_grad(p,P),b)) ./ Y
    return (; integrated=P, bottom=Pb)
end

# The correction U in (1.53), together with its exact directional derivative
# for a changing elevation, reference depth and representative velocity.
function _fnwd_correction(p,C,Ht,ut)
    (; H,u,v,b,dt,dtt) = C
    p.closure === :sgn && return map(zero,u),map(zero,u)
    β = p.closure === :nwogu ? p.β : p.closure === :peregrine ? zero(p.β) : one(p.β)
    a,c = β-1//2, 1//6-(1-β)^2/2
    s,st = _bed_div(p,u),_bed_div(p,ut)
    bt = _bed_grad(p,dt)
    vt = -dtt .- _l2dot(ut,b) .- _l2dot(u,bt)
    A = _bed_sub(_bed_grad(p,v),_bed_scale(s,b))
    At = _bed_sub(_bed_grad(p,vt),_bed_add(_bed_scale(st,b),_bed_scale(s,bt)))
    B,Bt = _bed_grad(p,s),_bed_grad(p,st)
    U = _bed_sub(_bed_scale(a .* H,A),_bed_scale(c .* H.^2,B))
    Ut = _bed_sub(_bed_add(_bed_scale(a .* Ht,A),_bed_scale(a .* H,At)),
                  _bed_add(_bed_scale(2c .* H .* Ht,B),_bed_scale(c .* H.^2,Bt)))
    if p.closure === :aleshkov
        U = _bed_add(U,_bed_scale(v,b))
        Ut = _bed_add(Ut,_bed_add(_bed_scale(vt,b),_bed_scale(v,bt)))
    end
    return U,Ut
end

# The split transport has the discrete product rule in the depth-weighted
# energy integral. Use it on all three material rates in Appendix B.
function _transport(p,H,Q,Ht,f)
    return (_bed_div(p,_bed_scale(f,Q)) .+ f .* Ht .+ _bed_adv(p,Q,f)) ./ (2 .* H)
end
function _pressure_terms(p,C,Q,Ht)
    (; u,v,H,d,dt,dtt,b) = C
    s = _bed_div(p,u)
    if p isa ModifiedBoussinesq && p.variant === :consistent_peregrine
        X = dt .* s .+ _transport(p,H,Q,Ht,d .* s)
        Y = dtt .+ _bed_adv(p,u,dt) .- _transport(p,H,Q,Ht,v)
        return (; L=H,r=d,X,Y)
    elseif p isa ModifiedBoussinesq && p.variant === :wnbm
        return (; L=d,r=d,X=zero(H),Y=dtt .+ 2 .* _bed_adv(p,u,dt))
    end
    X = H .* (_bed_adv(p,u,s) .- s.^2)
    Y = dtt .+ _bed_adv(p,u,dt) .- _bed_adv(p,u,v)
    return (; L=H,r=H,X,Y)
end
function _pressure_pair(p,C,terms,ut,homogeneous)
    (; L,r,X,Y) = terms
    R = r .* _bed_div(p,ut)
    S = _l2dot(ut,C.b)
    if !homogeneous
        R .+= X
        S .+= Y
    end
    return (; integrated=L .* r .* (R ./ 3 .+ S ./ 2), bottom=L .* (R ./ 2 .+ S))
end
_pressure_force(p,C,P) = _bed_sub(_bed_grad(p,P.integrated),_bed_scale(P.bottom,C.b))

# A surface-velocity closure adds a nonsymmetric, differential mass matrix.
# Form it explicitly on these reference grids, without discarding ∂t(H U).
function _bed_direct(A,b)
    n = length(first(b))
    flatten(v) = reduce(vcat,map(vec,v))
    unpack(x) = ntuple(i -> reshape(x[(i-1)*n+1:i*n],size(first(b))),length(b))
    rhs = flatten(b)
    iszero(rhs) && return map(zero,b)
    mat = similar(rhs,length(rhs),length(rhs))
    e = zero(rhs)
    for i in eachindex(rhs)
        e[i] = 1
        mat[:,i] = flatten(A(unpack(e)))
        e[i] = 0
    end
    return unpack(mat \ rhs)
end

function _dispersive_column(p,C)
    (; H,u,g,η,dt) = C
    Z = map(zero,u)
    other = p isa FNWDBaseModel && p.closure !== :sgn
    U = other ? first(_fnwd_correction(p,C,zero(H),Z)) : Z
    Q = _bed_scale(H,_bed_add(u,U))
    Ht = -_bed_div(p,Q)
    grad = _bed_grad(p,η)
    if p isa ModifiedBoussinesq && p.variant === :consistent_peregrine
        free = map((f,s) -> -H .* (_transport(p,H,Q,Ht,f) .+ g .* s),u,grad)
    else
        free = map(u,U,grad) do a,c,s
            flux = _bed_add(_bed_scale(a,Q),_bed_scale(H .* c,u))
            -_bed_div(p,flux) .- Ht .* (a .+ c) .- g .* H .* s
        end
    end
    if !other && ((p isa FNWDBaseModel && p.pressure_solver) ||
                  (p isa ModifiedBoussinesq && p.variant === :pelinovsky_zheleznyak))
        P = _scalar_pressure(p,C)
        ut = _bed_scale(inv.(H),_bed_add(free,_pressure_force(p,C,P)))
    else
        terms = _pressure_terms(p,C,Q,Ht)
        correction = other ? last(_fnwd_correction(p,C,Ht,Z)) : Z
        rhs = _bed_sub(_bed_add(free,_pressure_force(p,C,_pressure_pair(p,C,terms,Z,false))),
                       _bed_scale(H,correction))
        function mass(a)
            Pa = _pressure_pair(p,C,terms,a,true)
            change = other ? _bed_sub(last(_fnwd_correction(p,C,Ht,a)),correction) : Z
            return _bed_sub(_bed_scale(H,_bed_add(a,change)),_pressure_force(p,C,Pa))
        end
        ut = other ? _bed_direct(mass,rhs) : _bed_cg(mass,rhs)
        P = _pressure_pair(p,C,terms,ut,false)
    end
    return (; rate=_bed_state(Ht.-dt,ut), pressure=P, discharge=Q)
end
_column_rate(p::_DispersiveColumn,w,C) = _dispersive_column(p,C).rate

"""
    nonhydrostatic_pressure(p, w; t=0)

Return the integrated and bottom corrections per density in m³/s² and
m²/s². Subtract them from gH²/2 and gH respectively. The scalar equation
and bed trace follow Eqs. (2.9) and (2.13) of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019). Other closures use
their own coupled acceleration and pressure laws.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = FNWDBaseModel(PeriodicBoxDomain(2π, 17; depth=1); bathymetry=x->1+0.1cos(x));

julia> iszero(nonhydrostatic_pressure(p, coefficients(p,0,0)).bottom)
true
```
"""
function nonhydrostatic_pressure(p::_DispersiveColumn,w;t=0)
    C = _column(p,w,t)
    return _dispersive_column(p,C).pressure
end

function _bed_rhs(p::_ColumnProblem,w,t)
    return _column_rate(p,w,_column(p,w,t))
end
# A flat periodic state admits an unambiguous comparison with the
# linear dispersion relation. A varying bed or a closed basin does not
# have this Fourier basis of normal modes.
function _bed_regime(p,w,check)
    check in (:strict,:warn,:off) || throw(ArgumentError("choose :strict, :warn or :off"))
    b = domain(p)
    report = (; equations=p, regime_check=check)
    p isa _ColumnProblem && b isa PeriodicBoxDomain && bathymetry(p) isa Real &&
        discretization(p) isa Union{FourierSpectral,CompactFD,SBPSATFD,FiniteVolume} || return report
    T = eltype(w.η)
    d = _flat_depth(p)
    c = sqrt(b.gravity*d)
    C = _column(p,w,zero(T))
    # Combine dimensionless amplitudes, keeping both directions and the
    # relaxation modes. The latter have the units in the kinetic energy.
    strength = zeros(T,b.sizes)
    function add_modes!(field,scale)
        allequal(field) && return
        waves = complex.((field .- first(field)) ./ scale)
        modes = plan_fft!(waves)*waves
        modes[1] = 0
        strength .= hypot.(strength,abs.(modes))
    end
    add_modes!(w.η,d)
    for u in C.u
        add_modes!(u,c)
    end
    if p isa HyperbolicSGN
        add_modes!(w.ζ ./ C.H,c)
        if p.variant === :favrie
            add_modes!(w.ξ ./ C.H.^2 .- 1,c/sqrt(p.λ))
        else
            add_modes!(w.ξ ./ C.H,c*sqrt(p.λ))
        end
    end
    peak = maximum(strength)
    iszero(peak) && return (;report...,peak_kd=zero(T))
    function wavenumber(I)
        axes = ntuple(length(b.sizes)) do j
            2T(π)*min(I[j]-1,b.sizes[j]+1-I[j])/b.lengths[j]
        end
        return length(axes) == 1 ? first(axes) : hypot(axes...)
    end
    indices = CartesianIndices(strength)
    k = wavenumber(indices[argmax(strength)])
    kd = k*d
    hydro = p isa Union{SaintVenant,ModifiedShallowWater}
    warn,stop = hydro ? (T(2)/5,one(T)) : (T(3)/2,T(3))
    # A weaker unstable mode can coexist with a well resolved long wave.
    # Ignore only spectral leakage at the scale of transform roundoff.
    a = _column_inertia(p,T)-one(T)/3
    unstable = a < 0 && any(I -> strength[I] > 32eps(T)*peak &&
                            wavenumber(I)*d > inv(sqrt(-a)),indices)
    speak(p,check,kd>warn,kd>stop || unstable) do
        reason = if unstable
            "An excited mode has no real frequency for this velocity closure."
        else
            exact = sqrt(b.gravity*k*tanh(kd))
            "The linear phase speed error is $(percent(abs(frequency(p,k)/exact-1))) per cent."
        end
        "The peak has kd = $kd. $reason Consider a higher-order dispersive or full-Euler solver for shorter waves."
    end
    return (; report...,peak_kd=kd)
end
function problem(p::_BedProblem,w;regime_check=:strict,restart=nothing)
    check_state(p,w)
    model = isnothing(restart) ? _bed_regime(p,w,regime_check) : resumed_model(p,restart,regime_check)
    function rate!(r,x,t)
        f = _bed_rhs(p,x,t)
        foreach(copyto!,r,f)
        return nothing
    end
    return SemilinearProblem(rate!;model)
end
function TimeStepper(p::_BedProblem,w;regime_check=:strict,kwargs...)
    _wave_time(0,kwargs)
    return TimeStepper(problem(p,w;regime_check),w;kwargs...)
end
function evolve!(w,p::_BedProblem,time;regime_check=starting_check(time),kwargs...)
    _wave_time(time,kwargs)
    restart = time isa EvolutionRestart ? time : nothing
    return evolve!(w,problem(p,w;regime_check,restart),time;kwargs...)
end

function _column_energy(p,C,w)
    (; H,d,η,g,u,v) = C
    E = _l2dot(u,u) ./ 2
    if p isa ModifiedShallowWater
        E .+= v.^2 ./ 2
    elseif p isa _DispersiveColumn
        r = p isa ModifiedBoussinesq && p.variant !== :pelinovsky_zheleznyak ? d : H
        z = r .* _bed_div(p,u)
        E .+= z.^2 ./ 6 .- z .* v ./ 2 .+ v.^2 ./ 2
    elseif p isa HyperbolicSGN
        if p.variant === :favrie
            E .+= ((w.ζ ./ H).^2 .+ p.λ .* (w.ξ ./ H.^2 .- 1).^2) ./ 6
        else
            E .+= (2 .* (w.ζ ./ H).^2 ./ 3 .+ (w.ξ ./ H).^2 ./ (2p.λ))
        end
    end
    return H .* E .+ (g/2) .* (η.^2 .- d.^2)
end
energy(p::_ColumnProblem,w;t=0) = domain(p).density*p.mesh.measure*sum(_column_energy(p,_column(p,w,t),w))
function momentum(p::_ColumnProblem,w;t=0)
    C = _column(p,w,t)
    U = p isa FNWDBaseModel ? first(_fnwd_correction(p,C,zero(C.H),map(zero,C.u))) : map(zero,C.u)
    return _l2single(map(a -> domain(p).density*p.mesh.measure*sum(C.H .* a),_bed_add(C.u,U)))
end
conserved_quantities(p::_ColumnProblem,w;t=0) = (; volume=volume(p,w;t), momentum=momentum(p,w;t), energy=energy(p,w;t))

# Physical work rate of the moving bed. The material vertical acceleration
# includes the time derivative of the slope in the canonical velocity.
function _bed_work(p::ModifiedShallowWater,w;t=0)
    C = _column(p,w,t)
    (; H,b,dt,dtt,u,v,g) = C
    qt = _bed_q(p,_column_rate(p,w,C))
    bt = _bed_grad(p,dt)
    vt = -(dtt .+ _l2dot(qt,b) .+ _l2dot(u,bt) .+ v .* _l2dot(b,bt)) ./ (1 .+ _l2dot(b,b))
    γ = vt .+ _bed_adv(p,u,v)
    E = _column_energy(p,C,w)
    flux = _bed_scale(E .+ (g/2).*H.^2,u)
    return (; γ,flux,work=-(g .+ γ) .* H .* dt)
end
function _bed_work(p::_DispersiveColumn,w;t=0)
    C = _column(p,w,t)
    P = _dispersive_column(p,C).pressure
    E = _column_energy(p,C,w)
    flux = _bed_scale(E .+ (C.g/2).*C.H.^2 .- P.integrated,C.u)
    return (; flux,work=-(C.g .* C.H .- P.bottom) .* C.dt)
end

# Interpolate in the periodic spectral basis or between neighbouring nodes.
function _bed_interpolate(p::_BedProblem{D,T},a,x) where {D,T}
    point = x isa Tuple ? x : (x,)
    length(point)==D || throw(DimensionMismatch("give $D horizontal coordinates"))
    if domain(p) isa PeriodicBoxDomain && (isnothing(discretization(p)) || discretization(p) isa FourierSpectral)
        # Use the same trigonometric space as the periodic derivative. On
        # an even grid split the highest mode equally between both signs.
        weights = ntuple(D) do j
            L = domain(p).lengths[j]
            nodes = p.mesh.x[j]
            n = length(nodes)
            map(nodes) do y
                s = (T(point[j])-y)/L
                s -= round(s)
                iszero(s) && return one(T)
                sinpi(n*s)/(n*sinpi(s)) * (iseven(n) ? cospi(s) : one(T))
            end
        end
        b = a .- first(a)
        return first(a) + (D == 1 ? dot(only(weights),b) : dot(weights[1],b*weights[2]))
    end
    pairs = ntuple(D) do j
        nodes = p.mesh.x[j]
        y = T(point[j])
        n = length(nodes)
        if domain(p) isa PeriodicBoxDomain
            L = domain(p).lengths[j]
            y = first(nodes)+mod(y-first(nodes),L)
            i = min(n,searchsortedlast(nodes,y))
            k = mod1(i+1,n)
            α = (y-nodes[i])/(i==n ? L+nodes[1]-nodes[i] : nodes[k]-nodes[i])
        else
            l,r = domain(p).bounds[j]
            l<=y<=r || throw(DomainError(y,"point outside basin"))
            i = clamp(searchsortedlast(nodes,y),1,n-1)
            k = i+1
            α = clamp((y-nodes[i])/(nodes[k]-nodes[i]),zero(T),one(T))
        end
        ((i,1-α),(k,α))
    end
    return sum(prod(last,t)*a[map(first,t)...] for t in Iterators.product(pairs...))
end

# For Y = z+d, integrate the linear vertical velocity and centre each
# horizontal correction about its depth mean as in (1.52) to (1.54).
function _reconstruct(H,Y,u,Dd,s,A,B)
    zero(H)<=Y<=H || throw(DomainError(Y,"the point must be between the bed and the free surface"))
    horizontal = map((v,a,b) -> v+(H/2-Y)*a+(H^2/6-Y^2/2)*b,u,A,B)
    return (horizontal...,-Dd-Y*s)
end

"""
    subsurface_velocity(p, w, x, z; t=0)

Evaluate velocity in m/s, vertical component last and positive upwards.
Give x as a pair for two horizontal dimensions. The quadratic horizontal
profile assumes vanishing horizontal vorticity as in Eq. (1.54) of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019). The vertical velocity
is linear to the retained order.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(2π, 17; depth=1));

julia> subsurface_velocity(p, coefficients(p,0,0), 0, -0.5)
(0.0, -0.0)
```
"""
function subsurface_velocity(p::_DispersiveColumn,w,x,z;t=0)
    C = _column(p,w,t)
    u = C.u
    if p isa FNWDBaseModel && p.closure !== :sgn
        u = _bed_add(u,first(_fnwd_correction(p,C,zero(C.H),map(zero,u))))
    end
    Dd = C.dt .+ _l2dot(u,C.b)
    s = _bed_div(p,u)
    A = _bed_add(_bed_grad(p,Dd),_bed_scale(s,C.b))
    B = _bed_grad(p,s)
    val(a) = _bed_interpolate(p,a,x)
    return _reconstruct(val(C.H),eltype(C.H)(z)+val(C.d),map(val,u),val(Dd),val(s),map(val,A),map(val,B))
end
function subsurface_velocity(p::SerreGreenNaghdi{T},w,x,z;t=0) where {T}
    a = T(x)
    U = flow(p,w)
    H = p.domain.depth+at(p,w.η,a)
    s = at(p,im .* p.k .* U,a)
    b = at(p,-p.k.^2 .* U,a)
    return _reconstruct(H,T(z)+p.domain.depth,(at(p,U,a),),zero(T),s,(zero(T),),(b,))
end
function subsurface_velocity(p::Union{SerreGreenNaghdi,_DispersiveColumn},w,points)
    return map(points) do x
        subsurface_velocity(p,w,length(x)==2 ? first(x) : Base.front(x),last(x))
    end
end

# In (2.39) set q = √a tanh(r). The left side r − γ atanh(γ tanh(r))
# increases from zero and the bracket is independent of the tail length.
function _intermediate_wave(a,d,g,c,x)
    T = typeof(a)
    γ = sqrt(a/(a+d))
    z = sqrt(3a*g)*abs(x)/(2c*d)
    l,r = z,z+γ*atanh(γ)
    for _ in 1:precision(T)+4
        m = (l+r)/2
        if m-γ*atanh(γ*tanh(m)) < z
            l = m
        else
            r = m
        end
        l == r && break
    end
    e = exp(-(l+r))
    return 4a*e/(1+e)^2
end

"""
    solitary_wave(p::ModifiedBoussinesq, a; center=nothing)

Sample the solitary profile of [Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019),
Eq. (2.39), on a constant bed. Give 0 < a/d ⩽ 9/16 and choose the consistent
variant. The returned speed is in m/s. A periodic interval should be long
enough for the tails to decay before they meet.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = ModifiedBoussinesq(PeriodicBoxDomain(60.0, 121; depth=1));

julia> w,c = solitary_wave(p,9/16; center=0); maximum(w.η) ≈ 9/16
true
```
"""
function solitary_wave(p::ModifiedBoussinesq{1,T},a;center=nothing) where {T}
    p.variant === :consistent_peregrine || throw(ArgumentError("choose :consistent_peregrine for Eq. (2.39)"))
    d,g = _flat_depth(p),domain(p).gravity
    a = _finite_wave(T,a,"amplitude")
    0<a<=9d/16 || throw(ArgumentError("give a crest height with 0 < a/d ⩽ 9/16"))
    c = sqrt(g*(d+a))
    dom = domain(p)
    L = dom isa PeriodicBoxDomain ? only(dom.lengths) : nothing
    origin = _finite_wave(T,something(center,isnothing(L) ? sum(first(dom.bounds))/2 : L/2),"centre")
    dist(x) = isnothing(L) ? x-origin : mod(x-origin+L/2,L)-L/2
    η = [_intermediate_wave(a,d,g,c,dist(x)) for x in surface_nodes(p)]
    return coefficients(p,η,c .* η ./ (d .+ η)),c
end

struct AdaptiveMovingGrid{T,F}
    x::Vector{T}
    velocity::Vector{T}
    monitor::F
    α::T
    iterations::Int
end
Base.show(io::IO,g::AdaptiveMovingGrid) = print(io,"AdaptiveMovingGrid on ",length(g.x)," nodes")

"""
    AdaptiveMovingGrid(x0; monitor=:gradient, α=1, iterations=5)

Redistribute a one-dimensional grid with fixed ends by the positive monitor
of [Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019), Section 2.2.
The default uses the magnitudes of both slopes. A custom function receives
the two slopes and returns a nonnegative excess density.

```jldoctest
julia> using DispersiveWaterWaves

julia> grid = AdaptiveMovingGrid(0:0.1:1); length(grid.x)
11
```
"""
function AdaptiveMovingGrid(x0;monitor=:gradient,α=1,iterations=5)
    x = collect(float.(x0))
    T = eltype(x)
    length(x)>=3 && all(isfinite,x) && all(>(0),diff(x)) || throw(ArgumentError("give increasing finite nodes"))
    iterations isa Integer && !(iterations isa Bool) && iterations>0 && _physical_number(α) && isfinite(T(α)) && α>=0 ||
        throw(ArgumentError("give positive iterations and a finite nonnegative strength"))
    return AdaptiveMovingGrid(x,zero(x),monitor,T(α),Int(iterations))
end

"""
    adapt_grid!(grid, η, d; dt=1, β=0)

Equidistribute the monitor integral of Eq. (2.42) of
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019). Positive β advances
the implicit grid diffusion equation (2.45) instead. Return the ordered
nodes and their velocities in length units per unit time.

```jldoctest
julia> using DispersiveWaterWaves

julia> g = AdaptiveMovingGrid(0:0.1:1);

julia> a = adapt_grid!(g, zeros(11), ones(11)); a.x ≈ collect(0:0.1:1)
true
```
"""
function adapt_grid!(grid::AdaptiveMovingGrid{T},η,d;dt=1,β=0) where {T}
    x = grid.x
    n = length(x)
    length(η)==length(d)==n || throw(DimensionMismatch("give elevation and bed at all nodes"))
    _physical_number(dt) && _physical_number(β) && isfinite(T(dt)) && T(dt)>0 && isfinite(T(β)) && β>=0 || throw(ArgumentError("use dt > 0 and β ⩾ 0"))
    widths = diff(x)
    a,b = diff(T.(η))./widths,diff(T.(d))./widths
    monitor = grid.monitor
    density = monitor === :gradient ? abs.(a) .+ abs.(b) :
              monitor === :surface ? abs.(a) :
              monitor isa AbstractVector ? T.(monitor) :
              applicable(monitor,a,b,x) ? T.(monitor(a,b,x)) :
              applicable(monitor,a[1],b[1]) ? T.(monitor.(a,b)) :
              throw(ArgumentError("choose :surface, :gradient, cell values or a slope function"))
    length(density)==n-1 && all(y -> isfinite(y) && y>=0,density) ||
        throw(ArgumentError("the monitor must give finite nonnegative cell weights"))
    ρ = 1 .+ grid.α .* density
    mass = cumsum(vcat(zero(T),ρ .* widths))
    nodes = copy(x)
    if iszero(β)
        # Invert the piecewise linear cumulative distribution. The integral
        # across a cell crossing a monitor jump includes both subintervals.
        for i in 2:n-1
            m = last(mass)*(i-1)/(n-1)
            j = min(n-1,searchsortedlast(mass,m))
            nodes[i] = x[j] + (m-mass[j])/ρ[j]
        end
    else
        λ = T(β)/(T(dt)*(n-1)^2)
        for _ in 1:grid.iterations
            mid = (nodes[1:end-1].+nodes[2:end])./2
            c = ρ[clamp.(searchsortedlast.(Ref(x),mid),1,n-1)]
            diag = c[1:end-1] .+ c[2:end] .+ λ
            rhs = λ .* x[2:end-1]
            rhs[1] += c[1]*x[1]
            rhs[end] += c[end]*x[end]
            for j in 2:n-2
                factor = c[j]/diag[j-1]
                diag[j] -= factor*c[j]
                rhs[j] += factor*rhs[j-1]
            end
            nodes[end-1] = rhs[end]/diag[end]
            for j in n-3:-1:1
                nodes[j+1] = (rhs[j]+c[j+1]*nodes[j+2])/diag[j]
            end
        end
    end
    all(isfinite,nodes) && all(>(0),diff(nodes)) || throw(DomainError(ρ,"reduce the monitor strength to separate nodes"))
    grid.velocity .= (nodes .- x) ./ T(dt)
    copyto!(x,nodes)
    return (; x,velocity=grid.velocity)
end
