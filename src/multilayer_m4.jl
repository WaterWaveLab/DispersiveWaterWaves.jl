# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export MultilayerNonhydrostatic, PressurizedLid, RollerBreaking, EddyViscosityBreaking, breaking_onset

struct MultilayerNonhydrostatic{D,T<:AbstractFloat,M} <: _BedProblem{D,T}
    mesh::M
    layers::Int
    nonhydrostatic::Bool
    reference::Array{T,D}
end

"""
    MultilayerNonhydrostatic(domain; layers=2, bathymetry=nothing, nonhydrostatic=true)

Follow material layers from bed to surface using the vertical box
discretisation of [Popinet (2020)](@cite:Popinet2020), Sections 3.5.2 and
3.6.2. No fluid crosses a layer interface. Each column stores log thickness
relative to the initial still-water layer and horizontal discharges, with
layer index last. Give a common velocity to `coefficients(p, η, u)` or a
velocity per layer through `velocities`. The frequency assumes equal layers
at rest and continuous horizontal derivatives.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = MultilayerNonhydrostatic(PeriodicBoxDomain(2π, 17; depth=1); layers=1);

julia> frequency(p,1) ≈ sqrt(4/5)
true
```
"""
function MultilayerNonhydrostatic(dom::_BedDomain{D,T};layers=2,bathymetry=nothing,nonhydrostatic=true,
                                  discretization=nothing,kwargs...) where {D,T}
    layers isa Integer && !(layers isa Bool) && layers>0 || throw(ArgumentError("give a positive integer layer count"))
    nonhydrostatic isa Bool || throw(ArgumentError("nonhydrostatic must be Boolean"))
    m = _bed_mesh(dom,bathymetry,discretization;kwargs...)
    r = _bed_sample(m,m.bathymetry,zero(T)) ./ layers
    return MultilayerNonhydrostatic{D,T,typeof(m)}(m,layers,nonhydrostatic,r)
end

frequency(p::MultilayerNonhydrostatic{2},kx,ky) = frequency(p,(kx,ky))
function frequency(p::MultilayerNonhydrostatic{D,T},k) where {D,T}
    K = _wave_number(Val(D),T,k)
    d,g = _flat_depth(p),domain(p).gravity
    p.nonhydrostatic || return K*sqrt(g*d)
    # Transfer the vertical impedance from an impermeable bed to a free
    # surface. One layer gives (27). The fractional linear update remains
    # real even when the layer is thicker than two inverse wavenumbers.
    x = K*d/p.layers
    a = x<=2 ? x/(1+x^2/4) : 4/(x+4/x)
    r = zero(T)
    for _ in 1:p.layers
        r = (r+a)/(1+a*r)
    end
    return sqrt(g)*sqrt(K)*sqrt(r)
end

_layer_slice(a,i) = selectdim(a,ndims(a),i)
_layer_stack(v) = cat(v...;dims=ndims(first(v))+1)
_layer_vector(v) = ntuple(j -> _layer_stack([a[j] for a in v]),length(first(v)))
function coefficients(p::MultilayerNonhydrostatic{D,T},η,u=0;velocities=nothing,t=0) where {D,T}
    B = _bed_data(p,t)
    a = _l2field(T,p.mesh.x,η)
    H = _water_height(B.d,a)
    n = p.layers
    given = isnothing(velocities) ? fill(u,n) : velocities
    length(given)==n || throw(DimensionMismatch("give one velocity per layer"))
    h = H ./ n
    # Form the relative change before adding a small elevation to depth.
    # A moving bottom also changes the thickness relative to time zero.
    d0 = _bed_sample(p.mesh,bathymetry(p),zero(T))
    δ = log1p.(((B.d .- d0) .+ a) ./ d0)
    q = [_bed_scale(h,_bed_vector(p,v)) for v in given]
    return _bed_state(_layer_stack(fill(δ,n)),_layer_vector(q))
end
_bed_shape(p::MultilayerNonhydrostatic) = (size(p.reference)...,p.layers)
function _layer_thickness(p,w)
    check_state(p,w)
    h = [p.reference .* exp.(_layer_slice(w.η,i)) for i in 1:p.layers]
    all(a -> all(isfinite,a) && minimum(a)>0,h) || throw(DomainError("layer thickness outside the representable range"))
    return h
end
function surface_elevation(p::MultilayerNonhydrostatic,w;t=0)
    check_state(p,w)
    d = _bed_sample(p.mesh,bathymetry(p),t)
    initial = _bed_sample(p.mesh,bathymetry(p),zero(t))
    return initial .- d .+ p.reference .* sum(i -> expm1.(_layer_slice(w.η,i)),1:p.layers)
end
function velocity(p::MultilayerNonhydrostatic,w)
    h = _layer_stack(_layer_thickness(p,w))
    return _l2single(map(q -> q ./ h,_bed_q(p,w)))
end
volume(p::MultilayerNonhydrostatic,w) = p.mesh.measure*sum(sum,_layer_thickness(p,w))
function momentum(p::MultilayerNonhydrostatic,w)
    check_state(p,w)
    return _l2single(map(q -> domain(p).density*p.mesh.measure*sum(q),_bed_q(p,w)))
end

# The lower triangular matrix R integrates layer increments to midpoints.
# The transpose accumulates pressure jumps downwards from zero at the top.
function _layer_sum(a,descending=false)
    result = similar(a)
    acc = zero(first(a))
    for i in (descending ? reverse(eachindex(a)) : eachindex(a))
        result[i] = acc .+ a[i] ./ 2
        acc .+= a[i]
    end
    return result
end

function _layer_motion(p,w,t)
    B = _bed_data(p,t)
    h = _layer_thickness(p,w)
    q = [map(a -> _layer_slice(a,i),_bed_q(p,w)) for i in 1:p.layers]
    u = [_bed_scale(inv.(h[i]),q[i]) for i in 1:p.layers]
    ht = [-_bed_div(p,Q) for Q in q]
    z = [a .- B.d for a in _layer_sum(h)]
    zt = [a .- B.dt for a in _layer_sum(ht)]
    b = map(x -> _bed_grad(p,x),z)
    v = [zt[i] .+ _l2dot(u[i],b[i]) for i in 1:p.layers]
    return (; B,h,q,u,ht,b,zt,v)
end

# Differentiate the midpoint kinematics v = z_t + u⋅∇z. For a discharge
# rate A the velocity rate contains W A = −R div A + (A/h)⋅∇z.
# A pressure jump δ = φ_lower − φ_upper acts through −h W*δ in horizontal
# momentum and δ/h in vertical momentum. This eliminates the interface
# velocities in the Keller box, retaining both slope terms in the projection.
function _layer_pressure(p,m,free)
    (; B,h,q,u,ht,b,zt,v) = m
    I = eachindex(h)
    function W(A)
        rates = _layer_sum([-_bed_div(p,a) for a in A])
        return [rates[i] .+ _l2dot(A[i],b[i]) ./ h[i] for i in I]
    end
    function force(jump)
        mid = _layer_sum(jump,true)
        return [_bed_add(_bed_scale(h[i],_bed_grad(p,mid[i])),_bed_scale(jump[i],b[i])) for i in I]
    end
    rhs = W(free)
    for i in I
        # The conservative vertical transport has no flux through the lid
        # of a material layer. Its horizontal flux is q times v.
        adv = (_bed_div(p,_bed_scale(v[i],q[i])) .+ ht[i] .* v[i]) ./ h[i]
        rhs[i] .+= adv .- B.dtt .+ _bed_adv(p,u[i],zt[i]) .-
                   (ht[i] ./ h[i]) .* _l2dot(u[i],b[i])
    end
    # Scaling by √h makes the local vertical part the identity.
    root = map(a -> sqrt.(a),h)
    system = function (x)
        r = W(force([root[i] .* x[i] for i in I]))
        return [x[i] .+ root[i] .* r[i] for i in I]
    end
    scaled = _bed_cg(system,[root[i] .* rhs[i] for i in I])
    jump = [root[i] .* scaled[i] for i in I]
    return (; jump,force=force(jump))
end
function _layer_rates(p,w,t)
    m = _layer_motion(p,w,t)
    (; h,u,q,ht) = m
    s = _bed_grad(p,surface_elevation(p,w;t))
    g = domain(p).gravity
    free = [map((a,b) -> -_bed_div(p,_bed_scale(a,q[i])) .- g .* h[i] .* b,u[i],s)
            for i in eachindex(h)]
    P = p.nonhydrostatic ? _layer_pressure(p,m,free) : (; jump=map(zero,h),force=map(a -> map(zero,a),free))
    qt = map(_bed_sub,free,P.force)
    return (; rate=_bed_state(_layer_stack(map((a,b) -> a ./ b,ht,h)),_layer_vector(qt)), P.jump)
end
_bed_rhs(p::MultilayerNonhydrostatic,w,t) = _layer_rates(p,w,t).rate

"""
    nonhydrostatic_pressure(p::MultilayerNonhydrostatic, w; t=0)

Return the pressure correction per density at the bed and at each layer
midpoint, together with its vertical integral. The top pressure is zero
in the vertical discretisation of [Popinet (2020)](@cite:Popinet2020),
Section 3.5.2. The last array index counts layers upwards.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = MultilayerNonhydrostatic(PeriodicBoxDomain(2π, 17; depth=1));

julia> P = nonhydrostatic_pressure(p, coefficients(p,0,0)); size(P.layers)
(17, 2)
```
"""
function nonhydrostatic_pressure(p::MultilayerNonhydrostatic,w;t=0)
    jump = _layer_rates(p,w,t).jump
    mid = _layer_sum(jump,true)
    return (; bottom=sum(jump), layers=_layer_stack(mid), integrated=sum(map((a,b) -> a .* b,mid,_layer_thickness(p,w))))
end
function energy(p::MultilayerNonhydrostatic,w;t=0)
    (; h,u,v,B) = _layer_motion(p,w,t)
    E = domain(p).gravity .* (surface_elevation(p,w;t).^2 .- B.d.^2)
    for i in eachindex(h)
        E .+= h[i] .* _l2dot(u[i],u[i])
        p.nonhydrostatic && (E .+= h[i] .* v[i].^2)
    end
    return domain(p).density*p.mesh.measure*sum(E)/2
end

struct PressurizedLid{D,T<:AbstractFloat,M,F} <: _BedProblem{D,T}
    mesh::M
    lid::F
    density_ratio::T
    draft::Array{T,D}
    dispersive::Bool
end

"""
    PressurizedLid(domain; lid, bathymetry=nothing, density_ratio=0.5, dispersive=false)

Prescribe a floating section with nonnegative full thickness `lid(x...)`
in metres. Its local equilibrium draft equals thickness times the relative
density. Zero thickness denotes open water. The pressure under this fixed
hull enforces the discharge constraint of [Bosi et al. (2019)](@cite:Bosi2019),
Eqs. (7) to (9). Use `dispersive=true` for an exterior Boussinesq correction
based on Eq. (11). The hull is held at its equilibrium position.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = PressurizedLid(PeriodicBoxDomain(8.0, 17; depth=1); lid=x->x<2 ? 0.4 : 0.0);

julia> minimum(surface_elevation(p,coefficients(p,0,0))) ≈ -0.2
true
```
"""
function PressurizedLid(dom::_BedDomain{D,T};lid,bathymetry=nothing,density_ratio=1//2,dispersive=false,
                        discretization=nothing,kwargs...) where {D,T}
    dispersive isa Bool || throw(ArgumentError("choose a Boolean dispersive option"))
    _physical_number(density_ratio) && 0<T(density_ratio)<=1 || throw(ArgumentError("use a density ratio in (0,1]"))
    m = _bed_mesh(dom,bathymetry,discretization;kwargs...)
    thickness = _l2field(T,m.x,lid)
    minimum(thickness)>=0 || throw(ArgumentError("give nonnegative hull thickness and zero in open water"))
    draft = T(density_ratio) .* thickness
    _water_height(_bed_sample(m,m.bathymetry,zero(T)),-draft)
    return PressurizedLid{D,T,typeof(m),typeof(lid)}(m,lid,density_ratio,draft,dispersive)
end

# A path linear in H and total head P integrates H dP by the arithmetic
# mean of H at a jump, as in Eqs. (32) to (35). Use a face gradient
# and its negative transpose for the interior pressure projection.
function _lid_grad(p::PressurizedLid{D,T},f) where {D,T}
    ntuple(D) do j
        x = p.mesh.x[j]
        y = (circshift(f,ntuple(i -> i==j ? -1 : 0,D)) .- f) ./ (x[2]-x[1])
        domain(p) isa PeriodicBoxDomain || fill!(selectdim(y,j,size(y,j)),zero(T))
        y
    end
end
function _lid_div(p::PressurizedLid{D,T},q) where {D,T}
    sum(1:D) do j
        x = p.mesh.x[j]
        v = copy(q[j])
        domain(p) isa PeriodicBoxDomain || fill!(selectdim(v,j,size(v,j)),zero(T))
        (v .- circshift(v,ntuple(i -> i==j ? 1 : 0,D))) ./ (x[2]-x[1])
    end
end
function _lid_face(p::PressurizedLid{D},H) where {D}
    ntuple(j -> (H .+ circshift(H,ntuple(i -> i==j ? -1 : 0,D))) ./ 2,D)
end

function _lid_project(p,H,a,source)
    mask = p.draft .> 0
    any(mask) || return a,zero(H)
    face = _lid_face(p,H)
    pressure_force(π) = map((h,s) -> h .* s,face,_lid_grad(p,π))
    op(x) = (ifelse.(mask,-_lid_div(p,pressure_force(only(x))),only(x)),)
    rhs = ifelse.(mask,source .- _lid_div(p,a),zero(eltype(H)))
    if all(mask)
        abs(sum(rhs)) <= 128eps(eltype(H))*max(one(eltype(H)),sum(abs,rhs)) ||
            throw(ArgumentError("a sealed column cannot accommodate a net bed displacement"))
        rhs .-= sum(rhs)/length(rhs)
    end
    π = only(_bed_cg(op,(rhs,)))
    return _bed_sub(a,pressure_force(π)),π
end

function coefficients(p::PressurizedLid{D,T},η=0,u=0;t=0) where {D,T}
    B = _bed_data(p,t)
    level = ifelse.(p.draft .> 0, -p.draft, _l2field(T,p.mesh.x,η))
    H = _water_height(B.d,level)
    a = map((h,v) -> h .* v,_lid_face(p,H),_bed_vector(p,u))
    q,_ = _lid_project(p,H,a,-B.dt)
    return _bed_state(level,q)
end
surface_elevation(p::PressurizedLid,w) = (check_state(p,w); copy(w.η))
function velocity(p::PressurizedLid,w;t=0)
    check_state(p,w)
    H = _water_height(_bed_data(p,t).d,w.η)
    return _l2single(map((a,h) -> a ./ h,_bed_q(p,w),_lid_face(p,H)))
end
function volume(p::PressurizedLid,w;t=0)
    check_state(p,w)
    return p.mesh.measure*sum(_water_height(_bed_data(p,t).d,w.η))
end

function _lid_rate(p,w,t)
    B = _bed_data(p,t)
    H = _water_height(B.d,w.η)
    q = _bed_q(p,w)
    g = domain(p).gravity
    s = _lid_grad(p,g .* (w.η .+ p.draft))
    face = _lid_face(p,H)
    a = map(q,face,s) do qi,h,y
        -_lid_div(p,_bed_scale(qi ./ h,q)) .- h .* y
    end
    if p.dispersive
        exterior = ifelse.(iszero.(p.draft),B.d.^2 ./ 3,zero(eltype(H)))
        op(v) = _bed_sub(v,_lid_grad(p,exterior .* _lid_div(p,v)))
        a = _bed_cg(op,a)
    end
    qt,π = _lid_project(p,H,a,-B.dtt)
    ηt = ifelse.(p.draft .> 0,zero(eltype(H)),-B.dt .- _lid_div(p,q))
    return (; rate=_bed_state(ηt,qt),pressure=g .* p.draft .+ π)
end
_bed_rhs(p::PressurizedLid,w,t) = _lid_rate(p,w,t).rate

"""
    nonhydrostatic_pressure(p::PressurizedLid, w; t=0)

Return surface pressure per density, upward force and body weight.
The last two have units of force per unit width on a transect and force
on a plane. The balance follows Proposition 2 of
[Bosi et al. (2019)](@cite:Bosi2019).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = PressurizedLid(PeriodicBoxDomain(10.0, 11; depth=2); lid=x->x<4 ? 1 : 0);

julia> a = nonhydrostatic_pressure(p,coefficients(p)); a.force ≈ a.weight
true
```
"""
function nonhydrostatic_pressure(p::PressurizedLid,w;t=0)
    check_state(p,w)
    Π = _lid_rate(p,w,t).pressure
    scale = domain(p).density*p.mesh.measure
    return (; surface=Π,force=scale*sum(Π),weight=scale*domain(p).gravity*sum(p.draft))
end

struct RollerBreaking{T} <: AbstractBreakingModel
    slope_onset::T
    froude_onset::T
    friction::T
end
"""
    RollerBreaking(; slope_onset=0.35, froude_onset=1.2, friction=0.1)

Flag steep or supercritical fronts and apply the compressive enstrophy
source and stress of [Kazakova and Richard (2019)](@cite:Kazakova2019),
Eqs. (5.1) and (5.12). Here friction sets the inverse turbulent Reynolds
number. The two local triggers are adjustable proxies for breaking.
Supply virtual enstrophy and a threshold to use the history of a front.

```jldoctest
julia> using DispersiveWaterWaves

julia> bm = RollerBreaking(); bm.froude_onset
1.2
```
"""
function RollerBreaking(;slope_onset=0.35,froude_onset=1.2,friction=0.1)
    all(_physical_number,(slope_onset,froude_onset,friction)) || throw(ArgumentError("give numeric roller parameters"))
    x = promote(float(slope_onset),float(froude_onset),float(friction))
    all(isfinite,x) && x[1]>0 && x[2]>0 && x[3]>=0 || throw(ArgumentError("give positive thresholds and nonnegative friction"))
    return RollerBreaking(x...)
end

struct EddyViscosityBreaking{T} <: AbstractBreakingModel
    slope_onset::T
    viscosity_coeff::T
    duration_factor::T
end
"""
    EddyViscosityBreaking(; slope_onset=0.35, viscosity_coeff=0.2, duration_factor=5.0)

Combine the slope criterion of [Kazolea and Ricchiuto (2024)](@cite:Kazolea2024)
with the time-dependent viscosity of [Kennedy et al. (2000)](@cite:Kennedy2000),
Eqs. (9) to (13). The coefficient multiplies the square of the mixing
length in units of depth. The duration factor measures time in √(H/g).

```jldoctest
julia> using DispersiveWaterWaves

julia> EddyViscosityBreaking() isa AbstractBreakingModel
true
```
"""
function EddyViscosityBreaking(;slope_onset=0.35,viscosity_coeff=0.2,duration_factor=5.0)
    all(_physical_number,(slope_onset,viscosity_coeff,duration_factor)) || throw(ArgumentError("give numeric viscosity parameters"))
    x = promote(float(slope_onset),float(viscosity_coeff),float(duration_factor))
    all(isfinite,x) && x[1]>0 && x[2]>=0 && x[3]>0 || throw(ArgumentError("give positive onset and duration and nonnegative viscosity"))
    return EddyViscosityBreaking(x...)
end

function _front_gradient(a,dx,j)
    g = similar(a)
    for i in CartesianIndices(a)
        L = CartesianIndex(Base.setindex(Tuple(i),max(1,i[j]-1),j))
        R = CartesianIndex(Base.setindex(Tuple(i),min(size(a,j),i[j]+1),j))
        g[i] = (a[R]-a[L])/((R[j]-L[j])*dx)
    end
    return g
end

"""
    breaking_onset(bm, η, H, u, dx, g; age=0, enstrophy=nothing, threshold=Inf, decay=1)

Return a Boolean indicator, dissipative momentum flux, viscosity and
enstrophy source. On a plane give a pair of velocity fields and a pair
of spacings. Add the divergence of the returned flux to momentum.
The eddy closure uses the rising-front rate from continuity and the
local slope criterion of [Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a).
Pass the elapsed time since onset in seconds as age. For the roller,
transport H times the enstrophy with the returned source following
[Kazakova and Richard (2019)](@cite:Kazakova2019). Without that field
the squared compressive strain supplies an instantaneous estimate.

```jldoctest
julia> using DispersiveWaterWaves

julia> b = breaking_onset(RollerBreaking(), zeros(5), ones(5), [0.,2,2,0,0], 1, 1);

julia> any(b.indicator) && minimum(b.flux) < 0
true
```
"""
function breaking_onset(bm::Union{RollerBreaking,EddyViscosityBreaking},η,H,u,dx,g;
                        age=0,enstrophy=nothing,threshold=Inf,decay=1)
    D = ndims(η)
    U = u isa Tuple ? u : (u,)
    Δ = dx isa Tuple ? dx : ntuple(_ -> dx,D)
    D in (1,2) && length(U)==length(Δ)==D && minimum(size(η))>=2 &&
        all(a -> axes(a)==axes(η),(H,U...)) || throw(DimensionMismatch("match the water fields and directions"))
    all(a -> all(isfinite,a),(η,H,U...)) && minimum(H)>0 && all(a -> _physical_number(a) && isfinite(a) && a>0,(Δ...,g)) ||
        throw(ArgumentError("give finite waves, positive depths, spacing and gravity"))
    T = float(promote_type(eltype(η),eltype(H),map(eltype,U)...))
    grad(f) = ntuple(i -> _front_gradient(T.(f),T(Δ[i]),i),D)
    e = grad(η)
    slope = sqrt.(_l2dot(e,e))
    c = sqrt.(T(g) .* H)
    Dq = map(v -> grad(H .* v),U)
    rate = -sum(Dq[i][i] for i in 1:D)
    if bm isa RollerBreaking
        strain = sum(grad(U[i])[i] for i in 1:D)
        φ = isnothing(enstrophy) ? min.(strain,zero(T)).^2 : T.(enstrophy)
        all(isfinite,φ) && minimum(φ)>=0 && all(_physical_number,(decay,threshold)) && decay>=0 && threshold>=0 || throw(ArgumentError("give nonnegative enstrophy, threshold and decay"))
        Fr = sqrt.(_l2dot(U,U)) ./ c
        flag = (slope .>= T(bm.slope_onset)) .| (Fr .>= T(bm.froude_onset)) .| (φ .>= threshold)
        ν = T(bm.friction) .* H.^2 .* sqrt.(φ) .* (strain .< 0)
        source = 8 .* ν ./ H .* strain.^2 .- T(decay) .* H .* φ .* sqrt.(φ)
        ν .*= flag
        stress = 4 .* H .* ν .* strain
        flux = D==1 ? stress : ((stress,zero(stress)),(zero(stress),stress))
    else
        all(t -> _physical_number(t) && isfinite(t),age) && minimum(age)>=0 || throw(ArgumentError("give a nonnegative elapsed time"))
        progress = min.(one(T),T.(age) .* c ./ (T(bm.duration_factor) .* H))
        limit = (T(13)/20 .- progress ./ 2) .* c
        steep = slope .>= T(bm.slope_onset)
        flag = steep .| (rate .>= limit)
        activation = clamp.(rate ./ limit .- 1,zero(T),one(T))
        ν = T(bm.viscosity_coeff) .* H .* max.(activation .* rate,steep .* c .* slope)
        tensor = ntuple(i -> ntuple(j -> ν .* (Dq[i][j] .+ Dq[j][i]) ./ 2,D),D)
        flux = D==1 ? tensor[1][1] : tensor
        source = zero(ν)
    end
    return (; indicator=flag,flux,viscosity=ν,enstrophy_source=source)
end
