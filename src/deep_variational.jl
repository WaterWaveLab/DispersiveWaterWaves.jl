# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export GeneralizedKleinGordon, DeepSerreGreenNaghdi, ArbitraryDepthVariational

using WaveTimeSteppers: MultiSymplecticProblem

abstract type _CarrierWaves{D,T} <: AbstractDispersiveProblem{D,T} end

# Keep exactly one member of each conjugate pair, omitting the Nyquist planes.
# Independent modes also give the right count of independent pressure kicks.
for name in (:GeneralizedKleinGordon, :DeepSerreGreenNaghdi, :ArbitraryDepthVariational)
    @eval struct $name{D,T<:AbstractFloat} <: _CarrierWaves{D,T}
        domain::PeriodicBoxDomain{D,T}
        κ::T
        σ::T
        modes::Vector{NTuple{D,Int}}
        wavevectors::NTuple{D,Vector{T}}
        k::Vector{T}
        damping::Vector{T}
        noise::Vector{T}
        regime_check::Symbol
    end
end

function _carrier(P, box::PeriodicBoxDomain{D,T}, κ, σ, damping, noise, check) where {D,T}
    P === ArbitraryDepthVariational || isinf(box.depth) ||
        throw(ArgumentError("use depth=Inf here, or choose ArbitraryDepthVariational for finite water"))
    _physical_number(κ) && isfinite(T(κ)) && T(κ) > 0 || throw(ArgumentError("give a finite carrier κ > 0 in rad/m"))
    _physical_number(σ) && isfinite(T(σ)) && σ >= 0 || throw(ArgumentError("give finite surface tension ⩾ 0 in N/m"))
    check in (:strict, :warn, :off) || throw(ArgumentError("choose :strict, :warn or :off for regime_check"))
    minimum(box.sizes) >= 3 || throw(ArgumentError("give at least three samples per direction"))
    cut = map(n -> (n-1) ÷ 2, box.sizes)
    modes = [(j,) for j in 0:cut[1]]
    if D == 2
        modes = [(i,j) for j in vcat(0:cut[2], -cut[2]:-1) for i in (j < 0 ? 1 : 0):cut[1]]
    end
    K = ntuple(a -> [T(2)*T(π)*m[a]/box.lengths[a] for m in modes], D)
    k = D == 1 ? only(K) : hypot.(K...)
    return P{D,T}(box, κ, σ, modes, K, k, rates(damping, k, "damping"), rates(noise, k, "noise"), check)
end

"""
    GeneralizedKleinGordon(box; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict)

Follow deep waves near the carrier κ in radians per metre with the quartic
Hamiltonian of [Dutykh, Chhay and Clamond (2015)](@cite:Dutykh2015), Eq. (3.1).
Give `coefficients(p, η, q)` the elevation in metres and surface potential in
m²/s, as constants, nodal arrays or functions of one or two coordinates.
The returned vectors store the mean and one coefficient per conjugate pair.
The root mean square relative distance from the carrier warns above 1/4 and
stops above 1/2 in strict mode. These are operational bandwidth limits.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = GeneralizedKleinGordon(PeriodicBoxDomain(2π, 17); κ=1);

julia> frequency(p, 1) ≈ 1 && energy(p, coefficients(p, sin, 0)) ≈ π/2
true
```
"""
GeneralizedKleinGordon(box::PeriodicBoxDomain; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict) =
    _carrier(GeneralizedKleinGordon, box, κ, surface_tension, damping, noise, regime_check)

"""
    DeepSerreGreenNaghdi(box; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict)

Propagate incompressible exponential profiles on a line or plane with
[Dutykh, Clamond and Chhay (2017)](@cite:Dutykh2017), Eqs. (4.3) to (4.7).
The second argument after elevation in `coefficients` is the scalar
`q = (φ + v/κ)/2` in m²/s. Its doubled gradient is the vector in (4.7).
Fourier transformation takes ∇⊗∇ to −k⊗k. Thus the inverse symbol is
I − (k⊗k)/(κ² + |k|²), with longitudinal eigenvalue κ²/(κ² + |k|²).
This corrects the sign inside the inverse in the unnumbered displays
following Eq. (4.7) on p. 37 and preceding Eq. (5.43) on p. 103 of
[Clamond, Dutykh and Mitsotakis (2024)](@cite:Clamond2024).
The nonlinear velocity recovery uses preconditioned conjugate gradients
[Hestenes and Stiefel (1952)](@cite:Hestenes1952). The bandwidth limits are
those of [`GeneralizedKleinGordon`](@ref).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = DeepSerreGreenNaghdi(PeriodicBoxDomain((2π, 2π), (9, 9)); κ=1);

julia> u, v = velocity(p, coefficients(p, 0, (x,y) -> sin(x)));

julia> u[1] ≈ 1 && maximum(abs, v) < 1e-12
true
```
"""
DeepSerreGreenNaghdi(box::PeriodicBoxDomain; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict) =
    _carrier(DeepSerreGreenNaghdi, box, κ, surface_tension, damping, noise, regime_check)

"""
    ArbitraryDepthVariational(box; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict)

Use the cosh and sinh profiles of [Clamond and Dutykh (2012)](@cite:Clamond2009),
Eq. (5.1), [Clamond and Dutykh (2016)](@cite:Clamond2016), Eq. (7.39), and
[Clamond, Dutykh and Mitsotakis (2024)](@cite:Clamond2024), Chapter 6.
Here incompressibility and the surface condition fix the vertical velocity.
The variable q in `coefficients(p, η, q)` is conjugate to η, so its gradient
equals the derivative of kinetic energy per density with respect to discharge.
The carrier check applies when κd ⩾ 1. Water depth may be infinite.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = ArbitraryDepthVariational(PeriodicBoxDomain(2π, 17; depth=500); κ=1);

julia> frequency(p, 1) ≈ 1
true
```
"""
ArbitraryDepthVariational(box::PeriodicBoxDomain; κ, surface_tension=0, damping=0, noise=0, regime_check=:strict) =
    _carrier(ArbitraryDepthVariational, box, κ, surface_tension, damping, noise, regime_check)

# Wavenumbers and the retained modes are determined by the domain.
_carrier_settings(p) = (typeof(p),p.domain,p.κ,p.σ,p.damping,p.noise,p.regime_check)
Base.:(==)(p::_CarrierWaves,q::_CarrierWaves) = _carrier_settings(p) == _carrier_settings(q)
Base.isequal(p::_CarrierWaves,q::_CarrierWaves) = isequal(_carrier_settings(p),_carrier_settings(q))
Base.hash(p::_CarrierWaves,h::UInt) = hash(_carrier_settings(p),h)
function Base.show(io::IO,p::_CarrierWaves)
    print(io,nameof(typeof(p))," on ",join(p.domain.sizes," × ")," periodic nodes, depth ",
          p.domain.depth,", κ = ",p.κ)
end
domain(p::_CarrierWaves) = p.domain
bathymetry(p::_CarrierWaves, args...) = p.domain.depth
capabilities(p::_CarrierWaves{D}) where {D} = SolverCapabilities(horizontal_dimension=D,
    domain_type=PeriodicBoxDomain, arbitrary_precision=true, surface_tension=true,
    time_reversible=closed(p), conserves_energy=closed(p), conserves_momentum=closed(p), well_balanced=true)

_l2axes(b::PeriodicBoxDomain) = map((l,n) -> [l*j/n for j in 0:n-1], b.lengths, b.sizes)
_l2single(x) = length(x) == 1 ? only(x) : x
surface_nodes(p::_CarrierWaves) = _l2single(_l2axes(domain(p)))
surface_nodes(p::_CarrierWaves, w) = surface_nodes(p), surface_elevation(p,w)

function _l2field(::Type{T}, x, f, args...) where {T}
    n = map(length, x)
    f isa Bool && throw(ArgumentError("give numeric nodal values"))
    if f isa AbstractArray
        size(f) == n || throw(DimensionMismatch("give a field of size $n"))
        any(v -> v isa Bool,f) && throw(ArgumentError("give numeric nodal values"))
        a = T.(f)
    elseif f isa Real
        a = fill(T(f), n)
    else
        a = [_finite_wave(T,f(z...,args...),"nodal value") for z in Iterators.product(x...)]
    end
    all(isfinite, a) || throw(ArgumentError("all nodal values must be finite"))
    return a
end

function _carrier_grid(p::_CarrierWaves{D,T}, padded=true) where {D,T}
    # A fourth-degree product has zero mean aliasing on more than 4K points.
    sizes = padded ? map(n -> enough_points(T, 4*((n-1)÷2)+1), p.domain.sizes) : p.domain.sizes
    room = zeros(Complex{T}, sizes)
    applicable(plan_fft!, room, 1:D) || throw(ArgumentError("load GenericFFT for $T"))
    function indices(sign)
        return [CartesianIndex(ntuple(j -> 1 + mod(sign*m[j],sizes[j]), D)) for m in p.modes]
    end
    return (; sizes, pos=indices(1), neg=indices(-1), forward=plan_fft!(room), backward=plan_bfft!(room))
end

function _carrier_hat(G, x)
    a = G.forward * complex.(x)
    a[1] = real(a[1])
    return a[G.pos] ./ length(x)
end
function _carrier_real(G, a)
    z = zeros(eltype(a), G.sizes)
    z[G.pos] .= a
    z[G.neg] .= conj.(a)
    return real.(G.backward * z)
end
function coefficients(p::_CarrierWaves{D,T}, η, q=0) where {D,T}
    x, G = _l2axes(domain(p)), _carrier_grid(p,false)
    function make(f)
        values = _l2field(T,x,f)
        # An exactly uniform offset has no spectral width, even when its
        # transform would leave a few roundoff-sized nonzero modes.
        allequal(values) || return _carrier_hat(G,values)
        modes = zeros(Complex{T},length(p.k))
        modes[1] = first(values)
        return modes
    end
    w = (; η=make(η), q=make(q))
    isfinite(p.domain.depth) && minimum(_carrier_real(_carrier_grid(p),w.η)) <= -p.domain.depth &&
        throw(DomainError(p.domain.depth,"keep the whole column wet"))
    return w
end

function check_state(p::_CarrierWaves{D,T}, w) where {D,T}
    w isa NamedTuple && keys(w) == (:η,:q) &&
        all(a -> a isa AbstractVector{Complex{T}} && axes(a) == axes(p.k) &&
            all(isfinite,a) && isreal(a[1]), w) ||
        throw(ArgumentError("use coefficients(p, η, q) with finite Fourier modes and real means"))
end
surface_elevation(p::_CarrierWaves,w) = (check_state(p,w); _carrier_real(_carrier_grid(p,false),w.η))

# Integrate the squared profiles exactly. For column discharge Q and surface
# vertical speed v = r Q⋅∇η − div Q the kinetic density is (a |Q|² + b v²)/2.
# The prime denotes differentiation in H. Avoid cancellation in sinh(2x) − 2x.
function _profile(κ::T, H) where {T}
    H > 0 || throw(DomainError(H,"the variational equations require a wet column"))
    x = κ*H
    if isinf(x) || 2x > -log(eps(T)) + 2log1p(-log(eps(T)))
        return (; r=κ, a=κ/2, b=inv(2κ), dr=zero(T), da=zero(T), db=zero(T))
    end
    if x < one(T)/2
        c = tanh_ratio(x)
        r = inv(H*c)
        s = inv(cosh(x)*c)^2
        dr = -s/H^2
        db = s*full_factor(x)/3
        term = one(T)/3
        total = term
        for j in 4:2:precision(T)+6
            term *= (2x)^2/(j*(j+1))
            total += term
            term <= eps(T)*total && break
        end
        b = H * s * total
    else
        e = exp(-2x)
        s = 4e/(1-e)^2
        r = κ/tanh(x)
        dr = -κ^2*s
        b = (inv(tanh(x))-x*s)/(2κ)
        db = s*(x/tanh(x)-1)
    end
    return (; r, a=r-κ^2*b, b, dr, da=dr*H*r, db)
end

# Work with square roots until the last multiplication. In particular
# the mass itself can underflow for a resolvable long-wave frequency.
_root_mass(p::GeneralizedKleinGordon,k) = hypot(p.κ,k)/(sqrt(one(k)*2)*sqrt(p.κ))
function _root_mass(p::_CarrierWaves,k)
    if isinf(p.domain.depth)
        # Divide k by √κ first when the ratio k/κ would underflow.
        root = sqrt(p.κ)
        scale = k < p.κ ? k/root : root
        ratio = min(k,p.κ)/max(k,p.κ)
        return scale*(sqrt(one(k)*2)/hypot(one(k),ratio))
    end
    f = _profile(p.κ,p.domain.depth)
    return k/hypot(sqrt(f.a),sqrt(f.b)*k)
end
_carrier_mass(p,k) = _root_mass(p,k)^2
_carrier_stiffness(p,k) = p.domain.gravity + p.σ/p.domain.density*k*k
frequency(p::_CarrierWaves{2},kx,ky) = frequency(p,(kx,ky))
function frequency(p::_CarrierWaves{D,T}, k) where {D,T}
    z = _wave_number(Val(D),T,k)
    return _root_mass(p,z)*hypot(sqrt(p.domain.gravity),sqrt(p.σ/p.domain.density)*z)
end

# Apply (I + kkᵀ/κ²)⁻¹ mode by mode. Resolve the two orthogonal
# projections to avoid subtracting close vectors.
function _deep_inverse(k::Tuple, κ, y::Tuple)
    den = κ^2 + sum(abs2,k)
    length(k) == 1 && return (κ^2*y[1]/den,)
    cross = k[1]*y[2] - k[2]*y[1]
    return ((κ^2*y[1]-k[2]*cross)/den, (κ^2*y[2]+k[1]*cross)/den)
end
function _rest_inverse(p::_CarrierWaves{D}, y) where {D}
    (; a,b) = _profile(p.κ,p.domain.depth)
    κ = sqrt(a/b)
    z = map(similar,y)
    for j in eachindex(p.k)
        v = _deep_inverse(map(k -> k[j], p.wavevectors), κ, map(q -> q[j], y))
        for i in 1:D
            z[i][j] = v[i]/a
        end
    end
    return z
end

_l2dot(x,y) = reduce(+,map((a,b) -> a .* b,x,y))
_mode_dot(x,y) = sum(map((a,b) -> real(2dot(a,b)-conj(a[1])*b[1]),x,y))
_carrier_grad(p,a) = map(k -> im .* k .* a,p.wavevectors)
_carrier_div(p,X) = im .* _l2dot(p.wavevectors,X)

# Solve the positive velocity Hessian A = a I + B* b B, with B Q = v.
# Both multiplication and its adjoint use the same padded quadrature.
function _discharge(p::_CarrierWaves{D,T},G,gradq,gradη,f) where {D,T}
    B(Q) = f.r .* _l2dot(map(q -> _carrier_real(G,q),Q),gradη) .- _carrier_real(G,_carrier_div(p,Q))
    function apply(Q)
        bv = f.b .* B(Q)
        grad = _carrier_grad(p,_carrier_hat(G,bv))
        return map(Q,gradη,grad) do q,s,d
            _carrier_hat(G, f.a .* _carrier_real(G,q) .+ f.r .* s .* bv) .+ d
        end
    end
    Q = map(zero,gradq)
    R = gradq
    rr = _mode_dot(R,R)
    iszero(rr) && return Q, B(Q)
    stop = (64eps(T))^2*rr
    P = _rest_inverse(p,R)
    rz = _mode_dot(R,P)
    for _ in 1:max(40,4D*length(p.k))
        AP = apply(P)
        α = rz/_mode_dot(P,AP)
        Q = map((q,z) -> q .+ α .* z,Q,P)
        R = map((r,z) -> r .- α .* z,R,AP)
        _mode_dot(R,R) <= stop && return Q, B(Q)
        Z = _rest_inverse(p,R)
        next = _mode_dot(R,Z)
        P = map((z,v) -> z .+ (next/rz) .* v,Z,P)
        rz = next
    end
    throw(ErrorException("velocity recovery did not converge, check depth and spatial resolution"))
end

function _carrier_motion(p::GeneralizedKleinGordon,G,w,η,s)
    κ = p.κ
    φ = _carrier_real(G,w.q)
    u = map((a,b) -> _carrier_real(G,a) .- κ .* φ .* b, _carrier_grad(p,w.q),s)
    K = (_l2dot(u,u) .+ (κ .* φ).^2) ./ (4κ)
    divu = _carrier_div(p,map(a -> _carrier_hat(G,a),u))
    ηt = (κ .* w.q .- divu ./ κ .- _carrier_hat(G,_l2dot(u,s))) ./ 2
    qt = -_carrier_div(p,map(a -> _carrier_hat(G,φ .* a),u)) ./ 2
    return (; K,u,ηt,qt)
end

# The constrained kinetic energy is a quadratic form in Q. Legendre
# transformation gives Aq_discharge = ∇q and η_t = −div Q. At fixed q the
# derivative in η is minus the derivative of the original form at fixed Q.
# In infinite depth Q = u/κ and 2∇q = u + v∇η + ∇v/κ, exactly (4.6)-(4.7).
function _carrier_motion(p::_CarrierWaves,G,w,η,s)
    profiles = _profile.(p.κ, p.domain.depth .+ η)
    f = map(k -> getproperty.(profiles,k), keys(first(profiles)))
    cols = NamedTuple{keys(first(profiles))}(f)
    Q,v = _discharge(p,G,_carrier_grad(p,w.q),s,cols)
    Z = map(a -> _carrier_real(G,a),Q)
    u = map(a -> cols.r .* a,Z)
    K = (cols.a .* _l2dot(Z,Z) .+ cols.b .* v.^2) ./ 2
    localrate = (cols.da .* _l2dot(Z,Z) .+ cols.db .* v.^2) ./ 2 .+
        cols.b .* v .* cols.dr .* _l2dot(Z,s)
    qt = _carrier_hat(G,localrate) .- _carrier_div(p,map(a -> _carrier_hat(G,cols.b .* v .* a),u))
    return (; K,u,ηt=-_carrier_div(p,Q),qt)
end

function _carrier_fields(p,G,w)
    η = _carrier_real(G,w.η)
    s = map(a -> _carrier_real(G,a), _carrier_grad(p,w.η))
    m = _carrier_motion(p,G,w,η,s)
    V = p.domain.gravity/2 .* η.^2
    qt = m.qt .- p.domain.gravity .* w.η
    if !iszero(p.σ)
        r² = _l2dot(s,s)
        r = sqrt.(1 .+ r²)
        σ = p.σ/p.domain.density
        V .+= σ .* r² ./ (1 .+ r)
        qt .+= σ .* _carrier_div(p,map(a -> _carrier_hat(G,a ./ r),s))
    end
    return (; m.K,V,m.u,m.ηt,qt)
end
function _carrier_eval(p,w)
    check_state(p,w)
    G = _carrier_grid(p)
    return _carrier_fields(p,G,w)
end
function velocity(p::_CarrierWaves,w)
    u = _carrier_eval(p,w).u
    G, g = _carrier_grid(p), _carrier_grid(p,false)
    return _l2single(map(a -> _carrier_real(g,_carrier_hat(G,a)),u))
end
_carrier_integral(p,f) = p.domain.density*prod(p.domain.lengths)*(sum(f)/length(f))
kinetic_energy(p::_CarrierWaves,w) = _carrier_integral(p,_carrier_eval(p,w).K)
potential_energy(p::_CarrierWaves,w) = _carrier_integral(p,_carrier_eval(p,w).V)
function energy(p::_CarrierWaves,w)
    m = _carrier_eval(p,w)
    return _carrier_integral(p,m.K .+ m.V)
end
excess_volume(p::_CarrierWaves,w) = (check_state(p,w); prod(p.domain.lengths)*real(w.η[1]))
volume(p::_CarrierWaves,w) = prod(p.domain.lengths)*p.domain.depth + excess_volume(p,w)
function momentum(p::_CarrierWaves,w)
    check_state(p,w)
    scale = 2p.domain.density*prod(p.domain.lengths)
    return _l2single(map(a -> scale*real(dot(w.η,a)),_carrier_grad(p,w.q)))
end
conserved_quantities(p::_CarrierWaves,w) = (; energy=energy(p,w), momentum=momentum(p,w))

function _bandwidth(p::_CarrierWaves{D,T},w,check) where {D,T}
    check in (:strict,:warn,:off) || throw(ArgumentError("choose :strict, :warn or :off"))
    weight = abs2.(w.η) .+ p.κ/p.domain.gravity .* abs2.(w.q)
    weight[1] = 0
    total = sum(weight)
    width = iszero(total) ? zero(T) : sqrt(sum(weight .* (p.k ./ p.κ .- 1).^2)/total)
    if p.κ*p.domain.depth >= 1 && width > T(1)/4 && check !== :off
        k = p.k[argmax(weight .* (p.k ./ p.κ .- 1).^2)]
        exact = sqrt(k*_carrier_stiffness(p,k)*tanh(k*p.domain.depth))
        err = abs(frequency(p,k)/exact - 1)
        speak(p,check,true,width > T(1)/2) do
            "The relative bandwidth Δk/κ = $width exceeds $(width > T(1)/2 ? "1/2" : "1/4"). " *
            "The phase speed error at k = $k is $(percent(err)) per cent. Adjust κ or use a full-Euler solver."
        end
    end
    return (; equations=p, regime_check=check, bandwidth=width)
end

function problem(p::_CarrierWaves,w; regime_check=p.regime_check,restart=nothing)
    check_state(p,w)
    model = isnothing(restart) ? _bandwidth(p,w,regime_check) : resumed_model(p,restart,regime_check)
    G = _carrier_grid(p)
    A = _carrier_mass.(Ref(p),p.k)
    C = _carrier_stiffness.(Ref(p),p.k)
    function nonlinear!(r,x,t)
        m = _carrier_fields(p,G,x)
        r.η .= m.ηt .- A .* x.q
        r.q .= m.qt .+ C .* x.η
        return nothing
    end
    noise = all(iszero,p.noise) ? nothing : WhiteNoise(0,p.noise)
    return SemilinearProblem(nonlinear!,PairLinear(-p.damping,A,-C,-p.damping);
        model, noise, energy=closed(p) ? x -> energy(p,x) : nothing)
end
function TimeStepper(p::_CarrierWaves,w;regime_check=p.regime_check,kwargs...)
    _wave_time(0,kwargs)
    return TimeStepper(problem(p,w;regime_check),w;kwargs...)
end
function evolve!(w,p::_CarrierWaves,time;
                 regime_check=time isa EvolutionRestart ? starting_check(time) : p.regime_check,kwargs...)
    _wave_time(time,kwargs) && !closed(p) && throw(ArgumentError("run damped or forced waves forward"))
    restart = time isa EvolutionRestart ? time : nothing
    return evolve!(w,problem(p,w;regime_check,restart),time;kwargs...)
end
function reverse_flow!(w,p::_CarrierWaves)
    check_state(p,w)
    closed(p) || throw(ArgumentError("remove noise and damping before reversing the motion"))
    w.q .*= -1
    return w
end

function _box_pair!(A,i,j,c)
    A[i,j] = c
    A[j,i] = -c
end

function _box_fields(p::SerreGreenNaghdi{T}) where {T}
    p.name === :SerreGreenNaghdi && iszero(p.β) && iszero(p.τ) ||
        throw(ArgumentError("the eight fields require classical gravity waves with β = 0"))
    M,K = zeros(T,8,8), zeros(T,8,8)
    _box_pair!(M,1,2,1)
    _box_pair!(M,1,5,one(T)/3)
    _box_pair!(K,1,7,one(T)/3)
    _box_pair!(K,2,6,-1)
    function grad!(r,z)
        h,φ,u,v,P,Q,R,s = z
        r[1] = v^2/6 - u^2/2 - s*u*v/3 - p.domain.gravity*h
        r[2] = zero(T)
        r[3] = Q-h*u+s*(P-h*v)/3
        r[4] = (h*v-P+s*(Q-h*u))/3
        r[5] = (s*u-v)/3
        r[6] = u+s*v/3
        r[7] = -s/3
        r[8] = (P*u+Q*v-R-h*u*v)/3
        return r
    end
    return M,K,grad!
end

function _box_fields(p::Union{DeepSerreGreenNaghdi{1,T},GeneralizedKleinGordon{1,T}}) where {T}
    iszero(p.σ) || throw(ArgumentError("the six fields require zero surface tension"))
    M,K = zeros(T,6,6), zeros(T,6,6)
    κ,g = p.κ,p.domain.gravity
    deep = p isa DeepSerreGreenNaghdi
    _box_pair!(M,1,2,deep ? -κ : 2κ)
    deep && _box_pair!(M,2,6,1)
    _box_pair!(K,1,3,deep ? -1 : 1)
    _box_pair!(K,2,4,deep ? 1 : -1)
    function grad!(r,z)
        φ,η,u,γ,s,v = z
        if deep
            r .= (zero(T), -2g*κ*η, u+s*v, -s, u*v-γ, s*u-v)
        else
            # Keep v as an independent field in κφv − v²/2. Eliminating it
            # gives the term (κφ)²/2 in the five-field reduction of (3.7).
            r .= (κ*(v-u*s), 2g*κ*η, -u-κ*φ*s, s, γ-κ*φ*u, κ*φ-v)
        end
        return r
    end
    return M,K,grad!
end

"""
    multisymplectic_problem(p; dx=..., kwargs...)

Set up one periodic line of gravity waves for the Preissmann box. Supply
one column per node, with rows (h, φ, u, v, P, Q, R, s) for classical Serre
[Chhay, Dutykh and Clamond (2016)](@cite:Chhay2016), Eqs. (2.2) to (2.4).
The deep rows are (φ, η, u, γ, s, v) with slope s and γ = uv for deep Serre
[Dutykh, Clamond and Chhay (2017)](@cite:Dutykh2017), Eq. (4.8).
For the generalised Klein–Gordon equations, keep v = κφ as an auxiliary
unknown in the one-dimensional reduction of Eq. (3.7) of
[Dutykh, Chhay and Clamond (2015)](@cite:Dutykh2015).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers

julia> p = DeepSerreGreenNaghdi(PeriodicBoxDomain(8.0, 7); κ=1);

julia> b = multisymplectic_problem(p); z = zeros(6,7);

julia> step!(z, TimeStepper(b,z; method=PreissmannBox()), 0.01); iszero(z)
true
```
"""
function multisymplectic_problem(p::Union{SerreGreenNaghdi,DeepSerreGreenNaghdi,GeneralizedKleinGordon};
                                 dx=first(p.domain.lengths)/first(p.domain.sizes), kwargs...)
    length(p.domain.sizes) == 1 || throw(ArgumentError("PreissmannBox advances a single horizontal dimension"))
    closed(p) || throw(ArgumentError("set both damping and noise to zero for this conservative formulation"))
    return MultiSymplecticProblem(_box_fields(p)...; dx, model=p, vectorized=false, kwargs...)
end
