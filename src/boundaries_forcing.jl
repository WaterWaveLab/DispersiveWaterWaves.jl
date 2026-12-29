# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export PeriodicBC, ReflectiveWallBC, SpongeLayer, DispersionPML, TransparentBoundary
export ActiveWavemaker, FaradayForcing, EHDForcing, TopographyForcing
export apply_boundary!, apply_sponge!, apply_pml!, wavemaker_boundary
export effective_gravity, electric_dispersion_shift

"""
    PeriodicBC()

Identify the ends as in [Le Roux et al. (2020)](@cite:LeRoux2020), Section 3.

```jldoctest
julia> using DispersiveWaterWaves

julia> PeriodicBC() isa AbstractBoundaryCondition
true
```
"""
struct PeriodicBC <: AbstractBoundaryCondition end

"""
    ReflectiveWallBC()

Set normal velocity to zero, as in [Samii and Dawson (2018)](@cite:Samii2018).

```jldoctest
julia> using DispersiveWaterWaves

julia> ReflectiveWallBC() isa AbstractBoundaryCondition
true
```
"""
struct ReflectiveWallBC <: AbstractBoundaryCondition end

_bc_finite(x) = x isa Real && !(x isa Bool) && isfinite(x)
_bc_count(x) = x isa Integer && !(x isa Bool) && 0 < x <= typemax(Int)
_bc_promote(xs...) = promote(map(float,xs)...)
function _bc_positive(xs...)
    all(x -> _bc_finite(x) && x > 0,xs) || throw(ArgumentError("expected finite positive parameters"))
end
function _bc_nonnegative(xs...)
    all(x -> _bc_finite(x) && x >= 0,xs) || throw(ArgumentError("expected finite nonnegative parameters"))
end

"""
    SpongeLayer(; left_width=0, right_width=0, strength=1, exponent=2, target_η=0, target_u=0)

Relax towards a prescribed state at a rate in inverse seconds. Widths
use the units of the grid. The default profile is quadratic as in
[Cohen and Imperiale (2012)](@cite:Cohen2012), equation (5.2).

```jldoctest
julia> using DispersiveWaterWaves

julia> SpongeLayer(right_width=2).exponent
2
```
"""
struct SpongeLayer{T} <: AbstractBoundaryCondition
    left_width::T
    right_width::T
    strength::T
    exponent::Int
    target_η::T
    target_u::T
end
function SpongeLayer(; left_width=0,right_width=0,strength=1,exponent=2,target_η=0,target_u=0)
    _bc_nonnegative(left_width,right_width,strength)
    _bc_count(exponent) && all(_bc_finite,(target_η,target_u)) ||
        throw(ArgumentError("give a positive integer exponent and finite targets"))
    l,r,s,a,b = _bc_promote(left_width,right_width,strength,target_η,target_u)
    return SpongeLayer(l,r,s,Int(exponent),a,b)
end

function _layer_rate(x,l,r,σ,p)
    lo,hi = extrema(x)
    l+r <= hi-lo || throw(ArgumentError("absorbing widths exceed the interval"))
    a = iszero(l) ? zero.(x) : max.(0,1 .- (x .- lo)./l)
    b = iszero(r) ? zero.(x) : max.(0,1 .- (hi .- x)./r)
    return float(eltype(x)).(σ .* (a+b).^p)
end
_layer_rate(x,b::SpongeLayer) = _layer_rate(x,b.left_width,b.right_width,b.strength,b.exponent)

"""
    apply_sponge!(η,u,x,layer,dt)

Integrate just the relaxation term exactly over `dt ⩾ 0`, using the
damping profile of [Cohen and Imperiale (2012)](@cite:Cohen2012).

```jldoctest
julia> using DispersiveWaterWaves

julia> η = ones(3); apply_sponge!(η,zeros(3),[0.,1.,2.],SpongeLayer(right_width=1),1);

julia> η ≈ [1,1,exp(-1)]
true
```
"""
function apply_sponge!(η,u,x,b::SpongeLayer,dt)
    _bc_nonnegative(dt)
    decay = exp.(-dt .* _layer_rate(x,b))
    @. η = b.target_η + (η-b.target_η)*decay
    @. u = b.target_u + (u-b.target_u)*decay
    return (; η,u)
end

"""
    DispersionPML(; width, strength, phase_shift=0, α_cfs=0, group_sign_guard=true)

Use two quadratic layers of the given width and peak damping rate.
The one-dimensional characteristic stretch of
[Cohen and Imperiale (2012)](@cite:Cohen2012), equation (4.11), is
`1 + σ/(s+α)` with a complex frequency shift. The time solver keeps
a pair of real memory fields per variable. A nonzero phase shift in
radians per second detunes that pair. A backward branch uses additional
passive damping. Exact matching applies to linear shallow water at zero
shift. Dispersive extensions require a reflection test for each band.

```jldoctest
julia> using DispersiveWaterWaves

julia> DispersionPML(width=1,strength=2).group_sign_guard
true
```
"""
struct DispersionPML{T} <: AbstractBoundaryCondition
    width::T
    strength::T
    phase_shift::T
    α_cfs::T
    group_sign_guard::Bool
end
function DispersionPML(;width,strength,phase_shift=0,α_cfs=0,group_sign_guard=true)
    _bc_positive(width,strength)
    _bc_nonnegative(α_cfs)
    _bc_finite(phase_shift) || throw(ArgumentError("give a finite phase shift"))
    return DispersionPML(_bc_promote(width,strength,phase_shift,α_cfs)...,group_sign_guard)
end
_layer_rate(x,b::DispersionPML) = _layer_rate(x,b.width,b.width,b.strength,2)

# For the sum of field energy and σα times memory energy the loss is
# σ[(y-αa)² + α²b²]. Rotation of the memory pair adds no energy.
function _pml_rate!(dy,da,db,y,a,b,σ,layer,backward)
    α, φ = layer.α_cfs,layer.phase_shift
    @. da = y-α*a-φ*b
    @. db = φ*a-α*b
    @. dy -= σ*(y-α*a)
    backward && layer.group_sign_guard && (dy .-= σ .* y)
end

"""
    apply_pml!(η,u,x,layer,dt; c_p=1,c_g=1,frequency=1)

Advance a monochromatic amplitude using the real attenuation of the
shifted layer. With opposite phase and group velocities the guard adds
a full positive damping rate. For broadband packets use the auxiliary
equations in the solver. See [Kazakova (2018)](@cite:Kazakova2018),
Section 4.3, for the characteristic construction.

```jldoctest
julia> using DispersiveWaterWaves

julia> b = DispersionPML(width=1,strength=1); a = ones(3);

julia> apply_pml!(a,zeros(3),[0.,1.,2.],b,1;c_g=-1).η[1] ≈ exp(-2)
true
```
"""
function apply_pml!(η,u,x,b::DispersionPML,dt;c_p=1,c_g=1,frequency=1)
    _bc_nonnegative(dt)
    all(_bc_finite,(c_p,c_g,frequency)) || throw(ArgumentError("give finite speeds and frequency"))
    response(w) = iszero(b.α_cfs) ? one(w) : w^2/(b.α_cfs^2+w^2)
    gain = (response(frequency+b.phase_shift)+response(frequency-b.phase_shift))/2
    gain += b.group_sign_guard && c_p*c_g < 0
    decay = exp.((-dt*gain) .* _layer_rate(x,b))
    η .*= decay
    u .*= decay
    return (; η,u)
end

"""
    TransparentBoundary(; side=:both, depth, gravity=9.81, dispersion=:bbm, poles=6)

Truncate a still exterior using the outgoing Laplace root. For SGN the
impedance is proportional to `√(1+d²s²/(3gd))`, as derived by
[Kazakova (2018)](@cite:Kazakova2018), equation (3.5). For scalar BBM
the analogous square root comes from `a s λ² − c λ − s = 0`.
Each quadrature node contributes a conjugate pole pair. The result is a
rational approximation for initially quiet exteriors. Increasing `poles`
widens the accurate frequency band. Use `:left` or `:right` to leave
the other end reflecting.

```jldoctest
julia> using DispersiveWaterWaves

julia> TransparentBoundary(depth=1).poles
6
```
"""
struct TransparentBoundary{T} <: AbstractBoundaryCondition
    side::Symbol
    depth::T
    gravity::T
    dispersion::Symbol
    poles::Int
end
function TransparentBoundary(;side=:both,depth,gravity=9.81,dispersion=:bbm,poles=6)
    _bc_positive(depth,gravity)
    side in (:left,:right,:both) && dispersion in (:bbm,:sgn,:wave,:boussinesq) &&
        _bc_count(poles) || throw(ArgumentError("invalid side, dispersion or pole count"))
    return TransparentBoundary(side,_bc_promote(depth,gravity)...,dispersion,Int(poles))
end

# The integral of z cos²θ/(1+z sin²θ) over a quadrant, divided by
# π/2, equals sqrt(1+z)-1. Midpoint quadrature gives positive residues.
# Each oscillator y satisfies b y'' + y = f. Its initial state is zero.
function _radiation!(dr,r,bc,j,f,scale)
    T = eltype(r)
    value = f
    for k in 1:bc.poles
        θ = T(2k-1)/(4bc.poles)
        t = sinpi(θ)^2
        i = 2*((j-1)*bc.poles+k)-1
        dr[i] = r[i+1]
        dr[i+1] = (f-r[i])/(scale*t)
        value += (1-t)*(f-r[i])/(bc.poles*t)
    end
    return value
end
_on_side(s,j) = s === :both || s === (j == 1 ? :left : :right)

"""
    ActiveWavemaker(; side=:left, elevation, velocity=nothing, depth, gravity=9.81,
                      absorb_reflected=true)

Prescribe the incoming characteristic of linear shallow water. Give
elevation and optional velocity as functions of time. The outgoing
characteristic carries reflected waves back through the paddle, following
[Higuera et al. (2013)](@cite:Higuera2013), Section 3.2.1.

```jldoctest
julia> using DispersiveWaterWaves

julia> ActiveWavemaker(elevation=sin,depth=1).side
:left
```
"""
struct ActiveWavemaker{T,F,V} <: AbstractBoundaryCondition
    side::Symbol
    elevation::F
    velocity::V
    depth::T
    gravity::T
    absorb_reflected::Bool
end
function ActiveWavemaker(;side=:left,elevation,velocity=nothing,depth,gravity=9.81,absorb_reflected=true)
    _bc_positive(depth,gravity)
    side in (:left,:right) || throw(ArgumentError("put the wavemaker at one end"))
    return ActiveWavemaker(side,elevation,velocity,_bc_promote(depth,gravity)...,absorb_reflected)
end

"""
    wavemaker_boundary(b,t,η=0,u=0)

Combine incident and measured data at a paddle with the characteristic
variables of [Petcu and Temam (2013)](@cite:Petcu2013), linearized about rest.

```jldoctest
julia> using DispersiveWaterWaves

julia> b = ActiveWavemaker(elevation=t->1.0,depth=1,gravity=1);

julia> wavemaker_boundary(b,0,0.25,-0.25)
(η = 1.25, u = 0.75)
```
"""
function wavemaker_boundary(b::ActiveWavemaker,t,η=0,u=0)
    all(_bc_finite,(t,η,u)) || throw(ArgumentError("give finite time, elevation and velocity"))
    Z = (b.side == :left ? 1 : -1)*sqrt(b.gravity/b.depth)
    a = b.elevation(t)
    _bc_finite(a) || throw(ArgumentError("the paddle elevation must be finite"))
    v = isnothing(b.velocity) ? Z*a : b.velocity(t)
    _bc_finite(v) || throw(ArgumentError("the paddle velocity must be finite"))
    outgoing = b.absorb_reflected ? u-Z*η : v-Z*a
    incoming = v+Z*a
    state = (; η=(incoming-outgoing)/(2Z),u=(incoming+outgoing)/2)
    all(_bc_finite,state) || throw(ArgumentError("nonfinite paddle characteristics"))
    return state
end

"""
    FaradayForcing(; amplitude, frequency, phase=0)

Modulate gravity by the relative amplitude at angular frequency in radians
per second, as in [Chen and Viñals (1997)](@cite:Chen1997), equation (1).

```jldoctest
julia> using DispersiveWaterWaves

julia> FaradayForcing(amplitude=0.1,frequency=2).phase
0.0
```
"""
struct FaradayForcing{T} <: AbstractForcing
    amplitude::T
    frequency::T
    phase::T
end
function FaradayForcing(;amplitude,frequency,phase=0)
    _bc_nonnegative(frequency)
    all(_bc_finite,(amplitude,phase)) || throw(ArgumentError("give finite forcing parameters"))
    return FaradayForcing(_bc_promote(amplitude,frequency,phase)...)
end

"""
    effective_gravity(f,g,t)

Return the instantaneous downward acceleration with the sign convention
of [Chen and Viñals (1997)](@cite:Chen1997).

```jldoctest
julia> using DispersiveWaterWaves

julia> effective_gravity(FaradayForcing(amplitude=0.2,frequency=2),10,0)
12.0
```
"""
function effective_gravity(f::FaradayForcing,g,t)
    _bc_positive(g)
    _bc_finite(t) || throw(ArgumentError("give a finite time"))
    value = g*(1+f.amplitude*cos(f.frequency*t+f.phase))
    _bc_finite(value) || throw(ArgumentError("nonfinite effective gravity"))
    return value
end

"""
    EHDForcing(; field_strength, permittivity=1, depth, gravity=9.81, density=1000)

Place a uniform normal field above a conducting liquid. The dielectric
extends upwards to infinity. Use SI units for field, permittivity,
depth, gravity and mass density. The solver uses a symmetric eigenproblem
in Float32 or Float64 for the electric pressure. The linear Maxwell stress follows
[Doak et al. (2022)](@cite:Doak2022), equations (2.11) and (2.12).
The Galerkin solvers add this pressure to `:wave`, `:sv`, `:sgn`,
`:isgn`, `:rsv` and `:boussinesq`. Other models raise an `ArgumentError`.

```jldoctest
julia> using DispersiveWaterWaves

julia> EHDForcing(field_strength=1,depth=1).density
1000.0
```
"""
struct EHDForcing{T} <: AbstractForcing
    field_strength::T
    permittivity::T
    depth::T
    gravity::T
    density::T
end
function EHDForcing(;field_strength,permittivity=1,depth,gravity=9.81,density=1000)
    _bc_positive(permittivity,depth,gravity,density)
    _bc_finite(field_strength) || throw(ArgumentError("give a finite field"))
    return EHDForcing(_bc_promote(field_strength,permittivity,depth,gravity,density)...)
end
_electric(f) = f.permittivity*f.field_strength^2/f.density

"""
    electric_dispersion_shift(f,k)

Return the change in squared angular frequency, in inverse seconds
squared. Multiply the deep-water electric term in
[Doak et al. (2022)](@cite:Doak2022), equation (2.12), by the liquid
finite-depth factor `tanh(|k|d)`. The dielectric is still unbounded.
This reference uses the full finite-depth liquid response. Each Galerkin
model applies the Maxwell pressure through its own transport and mass
operators, so its frequency shift can differ from this reference.

```jldoctest
julia> using DispersiveWaterWaves

julia> electric_dispersion_shift(EHDForcing(field_strength=2,depth=1,density=1),1) ≈ -4tanh(1)
true
```
"""
function electric_dispersion_shift(f::EHDForcing,k::Real)
    _bc_finite(k) || throw(ArgumentError("give a finite real wavenumber"))
    value = -_electric(f)*float(k)^2*tanh(abs(k)*f.depth)
    _bc_finite(value) || throw(ArgumentError("nonfinite electric dispersion shift"))
    return value
end

"""
    TopographyForcing(; bed, bed_velocity=nothing)

Specify positive still depth `d(x,t)` and its time derivative. Omit
`bed_velocity` for a stationary bed. The mass equation includes `−d_t`
as in [Clamond et al. (2019)](@cite:Clamond2019), equation (2.12).
The Galerkin solvers check positive depth at every sampling time. With
this forcing or `FaradayForcing` each state carries its own time, set
by `coefficients(s,η,u; t=0)`. The functions `volume`, `energy`,
`velocity` and `conserved_quantities` use that time by default. Pass
`t` as a keyword to evaluate a state at a specified time in seconds.

```jldoctest
julia> using DispersiveWaterWaves

julia> TopographyForcing(bed=x->1+x).bed(2)
3
```
"""
struct TopographyForcing{F,V} <: AbstractForcing
    bed::F
    bed_velocity::V
end
function TopographyForcing(;bed,bed_velocity=nothing)
    bed isa Real && _bc_positive(bed)
    bed isa AbstractArray && !all(x -> _bc_finite(x) && x > 0,bed) &&
        throw(ArgumentError("give finite positive still depths"))
    bed_velocity isa Real && !_bc_finite(bed_velocity) &&
        throw(ArgumentError("give a finite bed velocity"))
    return TopographyForcing(bed,bed_velocity)
end

function _gal_boundary(d,bc,k,h,g)
    b = isnothing(bc) ? (d.periodic ? PeriodicBC() : ReflectiveWallBC()) :
        bc == :wall ? ReflectiveWallBC() : bc == :periodic ? PeriodicBC() : bc
    b isa AbstractBoundaryCondition || throw(ArgumentError("give a boundary condition"))
    d.periodic == (b isa PeriodicBC) || throw(ArgumentError("mesh and boundary condition disagree"))
    b isa ReflectiveWallBC && _gal_scalar(k) && throw(ArgumentError("a one-way model cannot reflect at a wall"))
    if b isa Union{TransparentBoundary,ActiveWavemaker}
        b.depth ≈ h && b.gravity ≈ g || throw(ArgumentError("match depth and gravity at the boundary"))
        if b isa TransparentBoundary
            k == b.dispersion || throw(ArgumentError("match the outgoing dispersion to the model"))
        else
            _gal_scalar(k) && throw(ArgumentError("use a bidirectional model for a paddle"))
        end
    end
    if !(b isa Union{PeriodicBC,ReflectiveWallBC})
        length(d.n_elements)==1 || throw(ArgumentError("absorbing boundaries operate on intervals"))
        b isa Union{SpongeLayer,DispersionPML} && _layer_rate(spatial_nodes(d),b)
    end
    return b
end

# The Maxwell pressure divided by density is −εE² |∂x| η/ρ.
# Diagonalize the symmetric stiffness in the mass inner product once.
function _gal_electric(d,fs)
    j = findfirst(f -> f isa EHDForcing,fs)
    isnothing(j) && return nothing
    T = eltype(d.M)
    T in (Float32,Float64) || throw(ArgumentError("the electric pressure needs a BLAS real eigensolver"))
    K = _gal_stiff(d,1)
    λ,U = eigen(Symmetric(Matrix(K)),Symmetric(Matrix(d.M)))
    λ[abs.(λ) .< 10eps(T)*maximum(abs,λ)] .= 0
    return -T(_electric(fs[j]))*(U*Diagonal(sqrt.(max.(0,λ)))*U'*d.M)
end
# Carry time with each nonautonomous state. A copy or a saved snapshot
# retains its own observation time even when the solver is reused.
function _gal_memory(s,w,t)
    b = s.options.bc
    T = eltype(w.η)
    if b isa TransparentBoundary
        w = (;w...,radiation=zeros(T,4b.poles))
    elseif b isa DispersionPML
        w = (;w...,layer=zeros(T,length(w.η),2,length(w)))
    end
    if any(f -> f isa Union{TopographyForcing,FaradayForcing},s.options.fs)
        _bc_finite(t) || throw(ArgumentError("give a finite time"))
        return (;w...,clock=T[t])
    end
    return w
end

function _gal_bbm_boundary!(rhs,r,w,s,c,μ)
    b = s.options.bc
    b isa TransparentBoundary || return
    fill!(r.radiation,0)
    for (j,i) in enumerate((1,length(rhs)))
        n = j == 1 ? -1 : 1
        f = w.η[i]
        z = _on_side(b.side,j) ? _radiation!(r.radiation,w.radiation,b,j,f,4μ/c^2) : zero(f)
        rhs[i] += (c/2)*(n*f-z)
    end
end
function _gal_water_boundary!(mass,rhs,r,w,s,axis,g)
    o = s.options
    b = o.bc
    b isa TransparentBoundary || return
    fill!(r.radiation,0)
    c = sqrt(g*o.h)
    μ = b.dispersion == :wave ? zero(c) :
        (b.dispersion == :sgn ? o.γ : o.form[4])*o.h^2
    for (j,i) in enumerate((1,length(rhs)))
        n = j == 1 ? -1 : 1
        if _on_side(b.side,j)
            z = iszero(μ) ? w.q[i] : _radiation!(r.radiation,w.radiation,b,j,w.q[i],μ/c^2)
            rhs[i] += n*g*w.η[i]-c*z
        else
            mass[i] += n*o.h*w.q[i]
        end
    end
end

function _gal_apply!(r,s,w,t)
    d,o = s.disc,s.options
    b = o.bc
    if b isa ReflectiveWallBC
        # For a nonlinear potential gradient the velocity solve enforces
        # the wall. Constraining the gradient as well would do work.
        _gal_serre(o.k) && !o.linearized && return r
        for (i,y) in enumerate(_gal_vectors(r))
            y[_gal_wall_indices(d,i)] .= 0
        end
    elseif b isa ActiveWavemaker
        j = b.side == :left ? 1 : length(w.η)
        n = j == 1 ? -1 : 1
        Z = sqrt(b.gravity/b.depth)
        u = vec(velocity(s,w;t))
        target = wavemaker_boundary(b,t,w.η[j],u[j])
        gap = b.absorb_reflected ? (target.u-n*Z*target.η) - (u[j]-n*Z*w.η[j]) :
            2*(target.u-u[j])
        lift = zero(w.η)
        lift[j] = sqrt(b.gravity*b.depth)*gap/2
        a = _gal_mass(d,lift)
        if o.k == :sv && d isa DiscontinuousGalerkin
            H = first(_gal_bed(s,t))+w.η
            r.q .+= (H .- (n/Z).*u).*a
        else
            r.q .+= a
        end
        r.η .-= (n/Z).*a
        r.q[j == 1 ? end : 1] = 0
    elseif b isa SpongeLayer
        σ = _layer_rate(spatial_nodes(d),b)
        r.η .-= σ .* (w.η .- b.target_η)
        if hasproperty(w,:q)
            target = o.k == :sv && d isa DiscontinuousGalerkin ?
                (first(_gal_bed(s,t))+w.η).*b.target_u : b.target_u
            r.q .-= σ .* (w.q .- target)
        end
    elseif b isa DispersionPML
        σ = _layer_rate(spatial_nodes(d),b)
        # Guard the whole layer when the resolved band contains a
        # backward component. The upper wavenumber uses nodal spacing.
        kd = π*d.order*o.h/(2*only(d.ops.axes1).J)
        backward = (o.k == :bbm && kd^2 > 6) || (o.k == :kdv && kd^2 > 2)
        for j in axes(w.layer,3)
            @views _pml_rate!(r[j],r.layer[:,1,j],r.layer[:,2,j],w[j],w.layer[:,1,j],
                              w.layer[:,2,j],σ,b,backward)
        end
    end
    if b isa Union{SpongeLayer,DispersionPML} && hasproperty(w,:q)
        r.q[1] = r.q[end] = 0
    elseif b isa TransparentBoundary && b.side != :both && hasproperty(w,:q)
        r.q[b.side == :left ? end : 1] = 0
    end
    return r
end

"""
    apply_boundary!(η,u,x,bc,dt; t=0, kwargs...)

Advance a layer or assign physical boundary data on an interval.
For a dispersive radiation boundary use the solver, which integrates
the memory with the field at every stage. The characteristic convention
is that of [Petcu and Temam (2013)](@cite:Petcu2013).

```jldoctest
julia> using DispersiveWaterWaves

julia> apply_boundary!(zeros(3),ones(3),[0,1,2],ReflectiveWallBC(),0).u == [0,1,0]
true
```
"""
function apply_boundary!(η,u,x,b::AbstractBoundaryCondition,dt; t=0,kwargs...)
    b isa SpongeLayer && return apply_sponge!(η,u,x,b,dt)
    b isa DispersionPML && return apply_pml!(η,u,x,b,dt;kwargs...)
    if b isa ReflectiveWallBC
        u[1] = u[end] = 0
    elseif b isa ActiveWavemaker
        j = b.side == :left ? 1 : length(x)
        η[j],u[j] = wavemaker_boundary(b,t,η[j],u[j])
    elseif !(b isa PeriodicBC)
        throw(ArgumentError("use a Galerkin solver with the boundary memory state"))
    end
    return (;η,u)
end
