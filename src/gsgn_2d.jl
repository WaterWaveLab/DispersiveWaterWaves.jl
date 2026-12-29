# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export GeneralizedSGN, adaptive_beta

using WaveTimeSteppers: SplitProblem, Yoshida6, StormerVerlet

# A rectangular real Fourier polynomial needs just one coefficient from
# each conjugate pair. Keep the positive x half-plane and the positive y
# half of the x-zero axis. Drop the Nyquist planes on even grids.
struct _WaveGrid{D,T}
    domain::PeriodicBoxDomain{D,T}
    modes::Vector{NTuple{D,Int}}
    axes::NTuple{D,Vector{T}}
    k::Vector{T}
    direction::NTuple{D,Vector{T}}
end

function _wave_grid(box::PeriodicBoxDomain{D,T}) where {D,T}
    isfinite(box.depth) || throw(ArgumentError("give a finite still-water depth"))
    D in (1,2) || throw(ArgumentError("use one or two horizontal dimensions"))
    all(>=(3), box.sizes) || throw(ArgumentError("use at least three points per direction"))
    m = map(n -> (n-1) ÷ 2, box.sizes)
    modes = D == 1 ? [(i,) for i in 0:m[1]] :
        [(i,j) for i in 0:m[1] for j in (i == 0 ? 0 : -m[2]):m[2]]
    axes = ntuple(j -> (2T(π) / box.lengths[j]) .* getindex.(modes, j), D)
    k = D == 1 ? axes[1] : hypot.(axes...)
    direction = ntuple(j -> [i == 1 ? T(j == 1) : axes[j][i]/k[i] for i in eachindex(k)], D)
    return _WaveGrid(box, modes, axes, k, direction)
end

struct _SpectralWave{D,T,M} <: AbstractDispersiveProblem{D,T}
    name::Symbol
    domain::PeriodicBoxDomain{D,T}
    grid::_WaveGrid{D,T}
    k::Vector{T}
    τ::T
    damping::Vector{T}
    noise::Vector{T}
    law::M
    bed::Vector{Complex{T}}
end

# A saved evolution can resume with an independently reconstructed model.
# The Fourier grid follows from the box, including its parity convention.
function _wave_settings(p::_SpectralWave)
    b = p.domain
    parameters = map(k -> getfield(p.law,k),fieldnames(typeof(p.law)))
    return (typeof(p),p.name,b.lengths,b.sizes,b.depth,b.gravity,b.density,
            p.τ,p.damping,p.noise,parameters,p.bed)
end
Base.:(==)(p::_SpectralWave,q::_SpectralWave) = _wave_settings(p) == _wave_settings(q)
Base.isequal(p::_SpectralWave,q::_SpectralWave) = isequal(_wave_settings(p),_wave_settings(q))
Base.hash(p::_SpectralWave,h::UInt) = hash(_wave_settings(p),h)

function _spectral_wave(name, box::PeriodicBoxDomain{D,T}, law, tension, damping, noise;
                        topography=nothing) where {D,T}
    grid = _wave_grid(box)
    σ = _finite_wave(T, tension, "surface tension")
    σ >= 0 || throw(ArgumentError("surface tension must be nonnegative"))
    k = grid.k
    bed = zeros(Complex{T}, length(k))
    p = _SpectralWave(name, box, grid, k, σ / box.density / box.gravity / box.depth^2,
                      rates(damping, k, "damping"), rates(noise, k, "noise"), law, bed)
    if topography !== nothing
        bed .= _sample(p, topography, "bed")
        maximum(_values(_quadrature(p), bed)) < box.depth ||
            throw(ArgumentError("the bed must lie below still water"))
    end
    return p
end

domain(p::_SpectralWave) = p.domain
bathymetry(p::_SpectralWave) = all(iszero, p.bed) ? p.domain.depth : p.domain.depth .- _nodes(p, p.bed)
bathymetry(p::_SpectralWave, x) = p.domain.depth .- _gauge(p, p.bed, x)
bathymetry(p::_SpectralWave{2}, x, y) = bathymetry(p, (x,y))
function surface_nodes(p::_SpectralWave{D,T}) where {D,T}
    nodes = map((l,n) -> [l*j/n for j in 0:n-1], p.domain.lengths, p.domain.sizes)
    return D == 1 ? only(nodes) : nodes
end
surface_nodes(p::_SpectralWave, w) = surface_nodes(p), surface_elevation(p,w)
function Base.show(io::IO, p::_SpectralWave)
    print(io, p.name, " on ", join(p.domain.sizes, " × "), " periodic nodes, depth ", p.domain.depth)
end

# Each integration owns its plans. Forward coefficients include the
# normalisation. The synthesis is an unnormalised backward transform.
struct _WaveTransform{D,T,F,B}
    shape::NTuple{D,Int}
    pos::Vector{Int}
    neg::Vector{Int}
    forward::F
    backward::B
end
function _wave_transform(p::_SpectralWave{D,T}, shape) where {D,T}
    a = zeros(Complex{T}, shape)
    applicable(plan_fft!, a, 1:D) || throw(ArgumentError("load GenericFFT for $T transforms"))
    index = LinearIndices(a)
    indices(s) = [index[ntuple(j -> 1 + mod(s*i[j], shape[j]), D)...] for i in p.grid.modes]
    f, b = plan_fft!(a), plan_bfft!(a)
    return _WaveTransform{D,T,typeof(f),typeof(b)}(shape, indices(1), indices(-1), f, b)
end
function _quadrature(p::_SpectralWave{D,T}, degree=_degree(p)) where {D,T}
    shape = map(n -> enough_points(T, degree*((n-1)÷2)+1), p.domain.sizes)
    return _wave_transform(p,shape)
end
_degree(p::_SpectralWave) = 5
function _values(m::_WaveTransform{D,T}, a) where {D,T}
    length(a) == length(m.pos) || throw(DimensionMismatch("give one entry per retained mode"))
    z = zeros(Complex{T}, m.shape)
    @inbounds for j in eachindex(m.pos)
        z[m.pos[j]] = a[j]
        z[m.neg[j]] = conj(a[j])
    end
    return real.(m.backward * z)
end
function _modes(m::_WaveTransform{D,T}, x) where {D,T}
    a = (m.forward * Complex{T}.(x))[m.pos] ./ length(x)
    a[1] = real(a[1])
    return a
end
_nodes(p, a) = _values(_wave_transform(p,p.domain.sizes), a)
function _sample(p::_SpectralWave{D,T}, f, name) where {D,T}
    x = surface_nodes(p)
    v = if f isa Real
        fill(f, p.domain.sizes)
    elseif f isa AbstractArray
        size(f) == p.domain.sizes || throw(DimensionMismatch("give $name on $(p.domain.sizes) nodes"))
        Array(f)
    elseif D == 1 && applicable(f, first(x))
        map(f, x)
    elseif D == 2 && applicable(f, first(x[1]), first(x[2]))
        [f(a,b) for a in x[1], b in x[2]]
    else
        throw(ArgumentError("give $name as a number, a nodal array or a function of $D coordinates"))
    end
    all(y -> _physical_number(y) && isfinite(T(y)), v) || throw(ArgumentError("give finite real values of $name"))
    if allequal(v)
        a = zeros(Complex{T}, length(p.k))
        a[1] = first(v)
        return a
    end
    return _modes(_wave_transform(p,p.domain.sizes), v)
end

function _gauge(p::_SpectralWave{D,T}, a, x) where {D,T}
    x isa AbstractArray && return map(y -> _gauge(p,a,y), x)
    if D == 2 && x isa Tuple && length(x) == 2 && all(y -> y isa AbstractVector,x)
        return [_gauge(p,a,(u,v)) for u in x[1],v in x[2]]
    end
    point = D == 1 ? (x,) : x
    point isa NTuple{D,Real} && all(isfinite,point) || throw(ArgumentError("give $D finite coordinates for each gauge"))
    return real(a[1]) + 2sum(real(a[i]*cis(sum(p.grid.axes[j][i]*T(point[j]) for j in 1:D)))
                             for i in 2:length(a))
end

# The first two fields carry the propagating mode. The transverse field
# is a separate degree of freedom, including the mean cross-current.
_cartesian(p::_SpectralWave{1}, w) = (w.q,)
function _cartesian(p::_SpectralWave{2}, w)
    a,b = p.grid.direction
    return (a .* w.q .- b .* w.qperp, b .* w.q .+ a .* w.qperp)
end
_pack(p::_SpectralWave{1}, η, q) = (; η, q=only(q))
function _pack(p::_SpectralWave{2}, η, q)
    a,b = p.grid.direction
    return (; η, q=a .* q[1] .+ b .* q[2], qperp=a .* q[2] .- b .* q[1])
end
_components(p::_SpectralWave{1}, a) = only(a)
_components(p::_SpectralWave{2}, a) = a
_grad(p, a) = map(k -> im .* k .* a, p.grid.axes)
_div(p, v) = reduce(+, map((k,u) -> im .* k .* u, p.grid.axes, v))
_dotfield(a,b) = reduce(+, map((x,y) -> x .* y, a,b))
_average(x) = sum(x)/length(x)
_inner(a,b) = sum(map(mean_product,a,b))
_lift(m, v) = map(a -> _values(m,a), v)
_project(m,v) = map(a -> _modes(m,a), v)
_weight(m,h,v) = map(a -> _modes(m,h .* _values(m,a)), v)
function _depth(p,m,η)
    H = p.domain.depth .+ _values(m,η .- p.bed)
    minimum(H) > 0 || throw(DomainError(minimum(H), "the water column must stay positive"))
    return H
end

# Real Hilbert product on a tuple of independent half spectra, with a
# single copy of the mean. The preconditioner uses the still-water symbol.
function _wave_cg(A, P, b)
    T = real(eltype(first(b)))
    scale = maximum(x -> maximum(abs,x), b)
    x = map(zero,b)
    iszero(scale) && return x
    r = map(a -> a ./ scale, b)
    s = P(r)
    z = map(copy,s)
    δ = _inner(r,s)
    goal = δ*(4eps(T))^2
    for _ in 1:max(4precision(T), 2length(first(b)))
        Az = A(z)
        curvature = _inner(z,Az)
        curvature > 0 || throw(DomainError(curvature,"the velocity operator lost positivity"))
        α = δ/curvature
        foreach((u,v) -> (@. u += α*v), x,z)
        foreach((u,v) -> (@. u -= α*v), r,Az)
        s = P(r)
        old, δ = δ, _inner(r,s)
        δ <= goal && return map(a -> a .* scale,x)
        foreach((u,v) -> (@. u = v + (δ/old)*u), z,s)
    end
    throw(ErrorException("the elliptic velocity solve did not converge"))
end

function _input_velocity(p::_SpectralWave{D}, u) where {D}
    v = D == 1 ? (u,) : u isa Real && iszero(u) ? (u,u) : u
    v isa Tuple && length(v) == D || throw(ArgumentError("give the velocity as $D component fields"))
    return map(a -> _sample(p,a,"velocity"), v)
end
coefficients(p::_SpectralWave{2}, η, u, v) = coefficients(p,η,(u,v))
function coefficients(p::_SpectralWave, η, u)
    both_ways(p) || throw(ArgumentError("give only the scalar field"))
    a = _sample(p,η,"elevation")
    m = _quadrature(p)
    _depth(p,m,a)
    return _initial_pair(p,m,a,_input_velocity(p,u))
end
function coefficients(p::_SpectralWave, η)
    both_ways(p) && throw(ArgumentError("give elevation and velocity"))
    return _initial_scalar(p,_sample(p,η,"wave"))
end

function check_state(p::_SpectralWave{D,T}, w) where {D,T}
    names = !both_ways(p) ? (:η,) : D == 1 ? (:η,:q) : (:η,:q,:qperp)
    w isa NamedTuple && keys(w) == names || throw(ArgumentError("use coefficients to construct a state with fields $names"))
    for a in w
        a isa AbstractVector{Complex{T}} && axes(a) == axes(p.k) &&
            all(isfinite,a) && isreal(a[1]) || throw(ArgumentError("invalid half spectrum or complex mean"))
    end
    _check_modes(p,w)
    return nothing
end
_check_modes(p,w) = nothing
surface_elevation(p::_SpectralWave,w) = (check_state(p,w); _nodes(p,w.η))
surface_elevation(p::_SpectralWave,w,x) = (check_state(p,w); _gauge(p,w.η,x))
surface_elevation(p::_SpectralWave{2},w,x,y) = surface_elevation(p,w,(x,y))
function velocity(p::_SpectralWave,w,x=nothing)
    check_state(p,w)
    v = _velocity_modes(p,_quadrature(p),w)
    return _components(p,map(a -> isnothing(x) ? _nodes(p,a) : _gauge(p,a,x),v))
end
velocity(p::_SpectralWave{2},w,x,y) = velocity(p,w,(x,y))

excess_volume(p::_SpectralWave,w) = (check_state(p,w); prod(p.domain.lengths)*real(w.η[1]))
volume(p::_SpectralWave,w) = excess_volume(p,w) + prod(p.domain.lengths)*(p.domain.depth-real(p.bed[1]))
function _integral(p,w,key)
    check_state(p,w)
    z = _invariants(p,_quadrature(p),w)
    hasproperty(z,key) || throw(ArgumentError("this model has no $key invariant"))
    return (p.domain.density*prod(p.domain.lengths)) .* getproperty(z,key)
end
energy(p::_SpectralWave,w) = _integral(p,w,:energy)
momentum(p::_SpectralWave,w) = _integral(p,w,:momentum)
function conserved_quantities(p::_SpectralWave,w)
    V = volume(p,w)
    z = _invariants(p,_quadrature(p),w)
    scale = p.domain.density*prod(p.domain.lengths)
    Γ = _circulation(p,w)
    return (; volume=V, Γ..., map(a -> scale .* a,z)...)
end

_circulation(p::_SpectralWave,w) = (;)
_circulation(p::_SpectralWave{1},w) = both_ways(p) ? (;circulation=only(p.domain.lengths)*real(w.q[1])) : (;)

function reverse_flow!(w,p::_SpectralWave)
    check_state(p,w)
    closed(p) && _reversible(p) || throw(ArgumentError("this flow cannot be reversed by changing velocity"))
    for a in Base.tail(values(w))
        a .*= -1
    end
    return w
end
_reversible(p::_SpectralWave) = both_ways(p)
_preserves_impulse(p::_SpectralWave) = conservative(p) && all(iszero,p.bed)
function capabilities(p::_SpectralWave{D}) where {D}
    return SolverCapabilities(horizontal_dimension=D, domain_type=PeriodicBoxDomain,
        arbitrary_precision=true, variable_bed=any(!iszero,p.bed), surface_tension=!iszero(p.τ),
        time_reversible=closed(p) && _reversible(p), conserves_energy=closed(p) && conservative(p),
        conserves_momentum=closed(p) && _preserves_impulse(p), well_balanced=p.name !== :ForcedKdV)
end

function frequency(p::_SpectralWave{D,T}, k) where {D,T}
    return _omega(p,_wave_components(Val(D),T,k)...)
end
frequency(p::_SpectralWave{2},kx,ky) = frequency(p,(kx,ky))
function _omega(p::_SpectralWave,kx,ky)
    k = hypot(kx,ky)
    A,C = _linear_flux(p,k)
    return k*sqrt(A*C)
end
function linear_part(p::_SpectralWave)
    s = _linear_flux.(Ref(p),p.k)
    loss = .-p.damping
    return PairLinear(loss, -im .* p.k .* first.(s), -im .* p.k .* last.(s), loss)
end
function _linear_rate(L::PairLinear,w)
    a = L.a .* w.η .+ L.b .* w.q
    b = L.c .* w.η .+ L.d .* w.q
    return haskey(w,:qperp) ? (; η=a,q=b,qperp=zero(w.qperp)) : (; η=a,q=b)
end
_linear_rate(L::DiagonalLinear,w) = NamedTuple{keys(w)}(map((r,a) -> r .* a,L.rates,values(w)))

# Subtract exactly the same symbol that the integrating factor advances.
# The zero-frequency transverse mode has no restoring force.
function _remainder(p,m,L,w)
    f = _rhs(p,m,w)
    l = _linear_rate(L,w)
    return map((a,b,u) -> a .- b .- p.damping .* u, f,l,w)
end
function _error_model(p)
    d,c = p.domain.depth,sqrt(p.domain.gravity*p.domain.depth)
    return x -> iszero(x) ? zero(x) : frequency(p,x/d)/(c*x/d*exact_speed(p,x))-1
end
_error_model(p::_SpectralWave,w) = _error_model(p)
_weak(p::_SpectralWave) = false
function _initial_report(p::_SpectralWave{D,T}, m,w,regime_check) where {D,T}
    η = _values(m,w.η)
    p.name !== :CamassaHolm && _depth(p,m,w.η)
    v = 2 .* abs2.(w.η[2:end])
    sqrt(sum(v)) <= eps(T)*p.domain.depth && fill!(v,zero(T))
    report = check_regime(_error_model(p,w),p.k[2:end],v,p.domain.depth; regime_check)
    height = maximum(abs,η)/p.domain.depth
    speak(p,regime_check,false,_weak(p) && height > T(3)/5) do
        "The relative amplitude $height exceeds 0.6 in $(p.name). Use GeneralizedSGN for large long waves."
    end
    _additional_guard(p,m,w,regime_check)
    return (; equations=p, report...)
end
_additional_guard(p,m,w,mode) = nothing
_pressure(p,w) = both_ways(p) ? WhiteNoise(0,p.k .* p.noise) : WhiteNoise(p.k .* p.noise)
function problem(p::_SpectralWave,w; regime_check=:strict,restart=nothing,method=nothing)
    check_state(p,w)
    m = _quadrature(p)
    model = isnothing(restart) ? _initial_report(p,m,w,regime_check) : resumed_model(p,restart,regime_check)
    L = linear_part(p)
    E = conservative(p) ? a -> _invariants(p,m,a).energy : nothing
    if method isa Union{Yoshida6,StormerVerlet}
        return _symmetric_problem(p,m,L,E,model)
    end
    function remainder!(r,u,t)
        foreach(copyto!,r,_remainder(p,m,L,u))
        return nothing
    end
    noise = all(iszero,p.noise) ? nothing : _pressure(p,w)
    return SemilinearProblem(remainder!, L; energy=E, model, noise)
end
# Reject Bool before the stepper converts values to its working precision.
function _wave_time(time,options)
    for key in (:step,:first_step,:max_step,:start_time,:rtol,:atol,:max_steps,:stop_after)
        get(options,key,nothing) isa Bool && throw(ArgumentError("give a numeric $key"))
    end
    time isa EvolutionRestart && return false
    time isa Union{Real,Tuple{Real,Real}} && all(x -> _physical_number(x) && isfinite(x),time isa Tuple ? time : (time,)) ||
        throw(ArgumentError("give a finite duration, time interval or restart"))
    return time isa Real ? time < 0 : last(time) < first(time)
end

# Like the classical Serre scale, omit the constant modes. A current or
# mean level should not hide a ripple, and rest still needs a positive floor.
function tolerance(p::_SpectralWave{D,T},w,rtol) where {D,T}
    d = p.domain.depth
    speed = sqrt(p.domain.gravity*d)
    scales = ntuple(i -> i == 1 && p.name !== :CamassaHolm ? d : speed,length(w))
    relative = maximum(map(values(w),scales) do a,scale
        maximum(abs,view(a,2:length(a)))/scale
    end)
    return max(eps(T),T(rtol)*relative/100) .* scales
end

function TimeStepper(p::_SpectralWave,w; regime_check=:strict,method=LawsonDP54(),kwargs...)
    _wave_time(0,kwargs)
    return TimeStepper(problem(p,w; regime_check,method),w; method=something(method,LawsonDP54()),kwargs...)
end
function evolve!(w,p::_SpectralWave,time; regime_check=starting_check(time),method=nothing,kwargs...)
    backwards = _wave_time(time,kwargs)
    if time isa EvolutionRestart
        return evolve!(w,problem(p,w;regime_check,restart=time,method=time.method),time;method,kwargs...)
    end
    backwards && !closed(p) &&
        throw(ArgumentError("damping and noise require forward time"))
    get(kwargs,:step,nothing) === nothing && any(!iszero,p.noise) &&
        throw(ArgumentError("noise needs a fixed step"))
    equation = problem(p,w; regime_check,method)
    chosen = get(kwargs,:step,nothing) === get(kwargs,:atol,nothing) === nothing ?
        (; atol=tolerance(p,w,something(get(kwargs,:rtol,nothing),1e-6))) : (;)
    return evolve!(w,equation,time;method=something(method,LawsonDP54()),kwargs...,chosen...)
end

struct _GreenLaw{T}
    β1::T
    β2::T
    adaptive::Bool
    full::Bool
end
const _GreenWave{D,T} = _SpectralWave{D,T,_GreenLaw{T}}

"""
    adaptive_beta(kd)
    adaptive_beta(p, wave)
    adaptive_beta(; phase_speed, depth, gravity=9.81)

Match the gravity-wave phase speed at dimensionless wavenumber `kd`.
The spectral call selects the strongest nonconstant mode of the elevation.
Alternatively, supply a measured linear phase speed in m/s and depth in
metres. Inverting the gravity dispersion requires `0 < c ⩽ √(gd)`.
The matching condition of [Dutykh et al. (2015)](@cite:Dutykh2014c), Section 3.2,
uses `α = 1 + 3β/2` in the notation of [Clamond et al. (2017)](@cite:Clamond2015c).
The long-wave limit is evaluated without subtracting nearly equal numbers.

```jldoctest
julia> using DispersiveWaterWaves

julia> adaptive_beta(0.0) ≈ 2/15
true

julia> adaptive_beta(; phase_speed=sqrt(tanh(1)), depth=1, gravity=1) ≈ adaptive_beta(1)
true
```
"""
function adaptive_beta(kd::Real)
    kd isa Bool && throw(ArgumentError("give a numeric kd"))
    x = float(kd)
    isfinite(x) && x >= 0 || throw(ArgumentError("give a finite kd ⩾ 0"))
    if x <= 1
        tail = zero(x)
        for j in 8+precision(typeof(x))÷8:-1:3
            tail = x^2/(2j+1+tail)
        end
        return 2/(3*(5+tail))
    end
    r = tanh_ratio(x)
    return 2*(r/(3*(1-r)) - inv(x)^2)
end
function adaptive_beta(;phase_speed,depth,gravity=9.81)
    all(x -> _physical_number(x) && isfinite(x) && x > 0,(phase_speed,depth,gravity)) ||
        throw(ArgumentError("give a finite positive phase speed, depth and gravity"))
    c,d,g = float.(promote(phase_speed,depth,gravity))
    c0 = sqrt(g*d)
    c <= c0 || throw(ArgumentError("give the linear phase speed at or below √(gd)"))
    c == c0 && return adaptive_beta(zero(c))
    target = (c/c0)^2
    lo,hi = zero(c),inv(target)
    isfinite(hi) || throw(ArgumentError("the phase speed is too small to resolve"))
    for _ in 1:2precision(typeof(c))
        x = lo+(hi-lo)/2
        y = tanh_ratio(x)
        (x == lo || x == hi || y == target) && return adaptive_beta(x)
        if y > target
            lo = x
        else
            hi = x
        end
    end
    return adaptive_beta((lo+hi)/2)
end
function adaptive_beta(p::_GreenWave,w)
    j = argmax(i -> abs2(w.η[i]),2:length(w.η))
    k = iszero(w.η[j]) ? zero(eltype(p.k)) : p.k[j]
    return adaptive_beta(k*p.domain.depth)
end

"""
    GeneralizedSGN(box; β1=0, β2=0, adaptive_beta=false, topography=nothing,
                   surface_tension=0, damping=0, noise=0)

Propagate a fully nonlinear wave in one or two horizontal dimensions.
The kinetic strain has coefficient `γ = 1/3 + β1/2` and the slope energy
is `g β2 H² |∇η|²/4` per unit density. Equal parameters give the family of
[Clamond et al. (2017)](@cite:Clamond2015c), Eqs. (29) and (71).
The choice `β1 = β2 − 2/3` cancels gravity dispersion as in
[Clamond and Dutykh (2018)](@cite:Clamond2018), Eqs. (6) and (18).
The energy law concerns smooth solutions [Pu et al. (2018)](@cite:Pu2018).
An upward bed displacement `b` in metres gives `H = d − b + η`.
Using the surface slope keeps the lake at rest [Clamond et al. (2019)](@cite:Clamond2019),
Eq. (2.11). This extends that balanced regularisation to the two parameters.

Give the two components of mean velocity as a tuple. The fields `q` and
`qperp` hold longitudinal and transverse components of the conjugate
velocity, with Cartesian means. A conjugate-gradient solve recovers
the current [Hestenes and Stiefel (1952)](@cite:Hestenes1952).
Adaptive matching recomputes both parameters at each evaluation and
therefore has no fixed energy invariant.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = GeneralizedSGN(PeriodicBoxDomain(20.0, 33; depth=1, gravity=1); β1=2//15, β2=2//15);

julia> frequency(p, 1) ≈ sqrt(16/21)
true
```
"""
function GeneralizedSGN(box::PeriodicBoxDomain{D,T}; β1=0, β2=0, adaptive_beta=false,
                        topography=nothing, surface_tension=0, damping=0, noise=0) where {D,T}
    a,b = _finite_wave(T,β1,"β1"),_finite_wave(T,β2,"β2")
    a >= -T(2)/3 && b >= 0 || throw(ArgumentError("use β1 ⩾ −2/3 and β2 ⩾ 0"))
    adaptive_beta isa Bool || throw(ArgumentError("set adaptive_beta to true or false"))
    adaptive_beta && !(iszero(a) && iszero(b) && iszero(surface_tension)) &&
        throw(ArgumentError("adaptive matching selects both parameters for pure gravity waves"))
    return _spectral_wave(:GeneralizedSGN,box,_GreenLaw(a,b,adaptive_beta,false),
                          surface_tension,damping,noise;topography)
end

"""
    SerreGreenNaghdi(box2d; β=0, kwargs...)

Use the isotropic divergence strain from [Clamond et al. (2017)](@cite:Clamond2015c),
Appendix C. The parameter enters both energies as in one dimension.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain((10.,10.),(9,9); depth=1));

julia> frequency(p, (3,4)) ≈ frequency(p, 5)
true
```
"""
SerreGreenNaghdi(box::PeriodicBoxDomain{2}; β=0,kwargs...) =
    GeneralizedSGN(box;β1=β,β2=β,kwargs...)

"""
    WhithamGreenNaghdi(box2d; surface_tension=0, damping=0, noise=0)

Apply the multiplier of [Duchêne et al. (2018)](@cite:Duchene2017),
Eq. (1.1), to the divergence using the magnitude of the horizontal
wavevector. This isotropic extension recovers the full linear dispersion.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = WhithamGreenNaghdi(PeriodicBoxDomain((10.,10.),(9,9); depth=1, gravity=1));

julia> frequency(p, (3,4)) ≈ sqrt(5tanh(5))
true
```
"""
function WhithamGreenNaghdi(box::PeriodicBoxDomain{2,T};surface_tension=0,damping=0,noise=0) where {T}
    return _spectral_wave(:WhithamGreenNaghdi,box,_GreenLaw(zero(T),zero(T),false,true),
                          surface_tension,damping,noise)
end
conservative(p::_GreenWave) = !p.law.adaptive
function _error_model(p::_GreenWave,w)
    p.law.adaptive || return _error_model(p)
    a = adaptive_beta(p,w)/2
    return x -> sqrt((1+a*x^2)/((1+(a+one(x)/3)*x^2)*tanh_ratio(x)))-1
end
function _green_parameters(p,η)
    a = p.law
    β1 = a.adaptive ? adaptive_beta(p,(;η)) : a.β1
    β2 = a.adaptive ? β1 : a.β2
    γ = one(β1)/3 + β1/2
    F = a.full ? sqrt.(full_factor.(p.k .* p.domain.depth)) : ones(eltype(p.k),length(p.k))
    return γ, β2, F
end
function _omega(p::_GreenWave,kx,ky)
    k = hypot(kx,ky)
    d,g = p.domain.depth,p.domain.gravity
    p.law.full && return k*exact_speed(p,k*d)*sqrt(g*d)
    a = p.law.adaptive ? adaptive_beta(k*d)/2 : p.law.β1/2
    b = p.law.adaptive ? a : p.law.β2/2
    return _rational_frequency(k,d,g,b+p.τ,one(a)/3+a)
end
function _linear_flux(p::_GreenWave,k)
    g,d = p.domain.gravity,p.domain.depth
    x = k*d
    a = p.law
    b1 = a.adaptive ? adaptive_beta(x) : a.β1
    b2 = a.adaptive ? b1 : a.β2
    F² = a.full ? full_factor(x) : one(x)
    return d/(1+(one(x)/3+b1/2)*F²*x^2), g*(1+(b2/2+p.τ)*x^2)
end

# Weak form of H q = H u - γ F ∇(H³ F div u). The transverse
# eigenvalue of the constant-depth operator is d, even at high k.
function _green_operator(p,m,H,γ,F,u)
    strain = _values(m,F .* _div(p,u))
    stress = _grad(p,F .* _modes(m,γ .* H.^3 .* strain))
    return map(-,_weight(m,H,u),stress)
end
function _green_inverse(p,γ,F,r)
    d = p.domain.depth
    wave = _pack(p,nothing,r)
    parallel = wave.q ./ (d .* (1 .+ γ .* (d .* p.k .* F).^2))
    return _cartesian(p,merge(wave,(;q=parallel,qperp=length(r)==1 ? nothing : wave.qperp ./ d)))
end
function _initial_pair(p::_GreenWave,m,η,u)
    H = _depth(p,m,η)
    γ,_,F = _green_parameters(p,η)
    rhs = _green_operator(p,m,H,γ,F,u)
    q = _wave_cg(a -> _weight(m,H,a), a -> _weight(m,inv.(H),a),rhs)
    return _pack(p,η,q)
end
function _velocity_modes(p::_GreenWave,m,w)
    γ,_,F = _green_parameters(p,w.η)
    H = _depth(p,m,w.η)
    rhs = _weight(m,H,_cartesian(p,w))
    return _wave_cg(a -> _green_operator(p,m,H,γ,F,a), a -> _green_inverse(p,γ,F,a),rhs)
end

function _rhs(p::_GreenWave{D},m,w) where {D}
    g,d = p.domain.gravity,p.domain.depth
    γ,β,F = _green_parameters(p,w.η)
    H = _depth(p,m,w.η)
    q,u = _cartesian(p,w),_velocity_modes(p,m,w)
    v = _lift(m,u)
    strain = _values(m,F .* _div(p,u))
    B = _dotfield(v,_lift(m,q)) .- _dotfield(v,v)./2 .- (3γ/2) .* (H .* strain).^2
    ζ = _lift(m,_grad(p,w.η))
    slope² = _dotfield(ζ,ζ)
    B .+= (g*β/2) .* H .* slope²
    stiffness = (g*β/2) .* H.^2 .+ (g*d^2*p.τ) ./ sqrt.(1 .+ slope²)
    pressure = g .* w.η .+ _modes(m,B) .- _div(p,map(z -> _modes(m,stiffness .* z),ζ))
    dq = map(-,_grad(p,pressure))
    if D == 2
        # The vorticity force is skew in the H-weighted inner product.
        # Solving the mass matrix here keeps that cancellation after projection.
        kx,ky = p.grid.axes
        curl = _values(m,im .* (kx .* q[2] .- ky .* q[1]))
        force = _project(m,(H .* curl .* v[2], .-H .* curl .* v[1]))
        rotation = _wave_cg(a -> _weight(m,H,a),a -> _weight(m,inv.(H),a),force)
        dq = map(+,dq,rotation)
    end
    return _pack(p,-_div(p,_weight(m,H,u)),dq)
end

function _green_energy(p,m,w)
    γ,β,F = _green_parameters(p,w.η)
    d,g = p.domain.depth,p.domain.gravity
    H,u = _depth(p,m,w.η),_velocity_modes(p,m,w)
    v = _lift(m,u)
    strain = _values(m,F .* _div(p,u))
    T = _average(H .* _dotfield(v,v) .+ γ .* H.^3 .* strain.^2)/2
    z = _lift(m,_grad(p,w.η))
    s = _dotfield(z,z)
    V = g*(mean_product(w.η,w.η)/2 + _average(β/4 .* H.^2 .* s .+ p.τ*d^2 .* s ./ (1 .+ sqrt.(1 .+ s))))
    return T,V
end
kinetic_energy(p::_GreenWave,w) = prod(p.domain.lengths)*p.domain.density*first(_green_energy(p,_quadrature(p),w))
potential_energy(p::_GreenWave,w) = prod(p.domain.lengths)*p.domain.density*last(_green_energy(p,_quadrature(p),w))
function _invariants(p::_GreenWave,m,w)
    a = conservative(p) ? (; energy=sum(_green_energy(p,m,w))) : (;)
    all(iszero,p.bed) || return a
    I = map(q -> p.domain.depth*real(q[1])+mean_product(w.η,q),_cartesian(p,w))
    return (; a..., momentum=_components(p,I))
end

function _phase_values(slope,s)
    u = sort!(unique(vec(fine.(s))))
    y = profile(slope,u)
    return map(x -> eltype(s)(y[searchsortedfirst(u,x)]),s)
end

# A periodic line with normal n closes only when each projected side
# is an integer multiple of the normal period.
function _line_coordinate(p::_SpectralWave{D,T},center,angle) where {D,T}
    θ = _finite_wave(T,angle,"angle")
    D == 1 && !iszero(θ) && throw(ArgumentError("an angle needs two horizontal dimensions"))
    e = D == 1 ? (one(T),) : (cos(θ),sin(θ))
    L = p.domain.lengths
    ℓ = abs(L[1]*e[1])
    if D == 2
        t = abs(L[2]*e[2])
        if min(ℓ,t) <= 32eps(T)*max(ℓ,t)
            ℓ = max(ℓ,t)
        else
            r = rationalize(Int,ℓ/t;tol=64eps(T)*max(one(T),ℓ/t))
            numerator(r) <= (p.domain.sizes[1]-1)÷2 && denominator(r) <= (p.domain.sizes[2]-1)÷2 ||
                throw(ArgumentError("choose an angle whose line closes on this periodic box"))
            ℓ /= numerator(r)
        end
    end
    center isa Tuple && !(center isa NTuple{D,Real} && all(y -> _physical_number(y) && isfinite(T(y)),center)) &&
        throw(ArgumentError("give a finite centre with $D coordinates"))
    c = isnothing(center) ? ℓ/2 : center isa Tuple ? sum(e .* T.(center)) : _finite_wave(T,center,"center")
    shift(x) = abs(x-c-ℓ*round((x-c)/ℓ))
    X = surface_nodes(p)
    s = D == 1 ? shift.(X) : [shift(e[1]*x+e[2]*y) for x in X[1], y in X[2]]
    return s,e,c
end

"""
    solitary_wave(p, a; center=nothing, angle=0)

Start a smooth gravity solitary wave on a flat bed. The normal makes
`angle` radians with the x axis. Give the crest position as a distance
along the normal or a pair of coordinates. The first integral extends
[Clamond et al. (2017)](@cite:Clamond2015c), Eq. (47), to independent
kinetic and potential coefficients. See also [Clamond et al. (2024)](@cite:Clamond2024),
Section 4.5, for the classical profile.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = GeneralizedSGN(PeriodicBoxDomain(60., 129; depth=1, gravity=1));

julia> w, c = solitary_wave(p, 0.2);

julia> c ≈ sqrt(1.2)
true
```
"""
function solitary_wave(p::_GreenWave{D,T}, a; center=nothing,angle=0) where {D,T}
    all(iszero,p.bed) && !p.law.adaptive && iszero(p.τ) && !p.law.full ||
        throw(ArgumentError("the gravity profile needs constant parameters and a flat bed"))
    a = _finite_wave(T,a,"amplitude")
    d,g = p.domain.depth,p.domain.gravity
    γ = one(T)/3+p.law.β1/2
    B(H) = γ*d^2*(d+a) - p.law.β2*H^3/2
    a > 0 && B(d+a) > 0 || throw(ArgumentError("no smooth elevation solitary wave at this amplitude"))
    s,e,offset = _line_coordinate(p,center,angle)
    # A crest on a node passes a point test even if the core is narrower
    # than one projected mesh interval.
    spacing = maximum(abs.(e) .* p.domain.lengths ./ p.domain.sizes)
    spacing*sqrt(a/B(d+a))/2 <= 1 || throw(ArgumentError("refine the grid to resolve the solitary core"))
    φ = if iszero(p.law.β2)
        s .* (sqrt(a/B(d))/2)
    else
        _phase_values(t -> sqrt(a/B(d+a*sech(t)^2))/2,s)
    end
    η = a .* sech.(φ).^2
    minimum(η) < a/1000 || throw(ArgumentError("lengthen the box to resolve the solitary tails"))
    c = sqrt(g*(d+a))
    w = coefficients(p,η,_components(p,map(b -> b*c .* η ./ (d .+ η),e)))
    crest = _components(p,map(t -> t*offset,e))
    abs(surface_elevation(p,w,crest)-a) < a/10 ||
        throw(ArgumentError("refine the grid to recover the requested solitary crest"))
    return w,c
end
