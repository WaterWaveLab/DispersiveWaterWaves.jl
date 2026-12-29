# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export compare_bloch_dispersion

# The angular phase is per cell (per element for CG and DG). The
# convention exp(i k x - i ω t) makes a negative imaginary part decay.
_bloch_tag(d::Symbol) = d
_bloch_tag(::Val{K}) where K = K
_bloch_tag(::FourierSpectral) = :fourier
_bloch_tag(::ContinuousGalerkin) = :cg
_bloch_tag(::DiscontinuousGalerkin) = :dg
function _bloch_tag(d::AbstractDiscretization)
    name = nameof(typeof(d))
    name === :CompactFD && return :compact_fd
    name === :SBPSATFD && return :sbp_fd
    name === :FiniteVolume && return :fv
    name === :ChebyshevUltraspherical && return :chebyshev
    throw(ArgumentError("unknown spatial family $name"))
end
_bloch_get(d,key,default) = hasproperty(d,key) ? getproperty(d,key) : default

function _bloch_continuum(k,x,r)
    z = (r*x)^2
    k in (:wave,:advection) && return x
    k === :kdv && return x*(1-z/6)
    k === :bbm && return x/(1+z/6)
    k === :sgn && return x/hypot(1,r*(x/sqrt(3)))
    k === :isgn && return x*sqrt((1+5/(1+2z/5))/6)
    throw(ArgumentError("unknown wave model $k"))
end

# Differentiate the continuum curves analytically. The SGN slope can
# be many orders of magnitude smaller than either neighbouring frequency.
function _bloch_group(k,x,r)
    k in (:wave,:advection) && return 1.0
    z = (r*x)^2
    k === :kdv && return 1-z/2
    k === :bbm && return (2/(1+z/6)-1)/(1+z/6)
    k === :sgn && return inv(hypot(1,r*(x/sqrt(3))))^3
    a,b = 1+z/15,1+2z/5
    return sqrt((1+5/b)/6)*(1+1/b-1/a)
end

# The first and second stencils are independent. Even on a periodic
# grid their symbols need not satisfy χ = ξ².
function _bloch_fd(family,p,θ)
    if family === :compact_fd
        p in (4,6) || throw(ArgumentError("compact order must be 4 or 6"))
        α,a,b = _pade_coefficients(p,1)
        ξ = (a*sin(θ)+b*sin(2θ)/2)/(1+2α*cos(θ))
        α,a,b = _pade_coefficients(p,2)
        χ = (4a*sin(θ/2)^2+b*sin(θ)^2)/(1+2α*cos(θ))
    elseif family === :sbp_fd
        p in (2,4,6) || throw(ArgumentError("SBP order must be 2, 4 or 6"))
        c = _sbp_data(p)
        ξ = sum(2c.first[j]*sin(j*θ) for j in eachindex(c.first))
        χ = sum(4c.second[j]*sin(j*θ/2)^2 for j in eachindex(c.second))
    else
        throw(ArgumentError("unknown discretization $family"))
    end
    return (abs(θ) == Float64(π) ? 0.0 : ξ),χ
end

function _bloch_scalar(family,p,θ,rec,k,r)
    family === :fourier && return complex(_bloch_continuum(k,θ,r)),complex(θ)
    family === :fv && return _fv_bloch(k,θ,r,rec)
    ξ,χ = _bloch_fd(family,p,θ)
    speed = if k === :kdv
        ξ*(1-r^2*χ/6)
    elseif k === :bbm
        ξ/(1+r^2*χ/6)
    elseif k in (:sgn,:isgn)
        # The SGN mass uses the compact second derivative or, on SBP
        # grids, the composition div grad. Both pressure laws use div grad.
        δ = k === :sgn ? 0.0 : 1/15
        kinetic = family === :compact_fd ? χ : ξ^2
        ξ*sqrt((1+δ*(r*ξ)^2)/(1+(1/3+δ)*r^2*kinetic))
    else
        ξ
    end
    return complex(speed),complex(ξ)
end

function _bloch_element(family,p,θ,variant,mass,tau,flux,k,r)
    T = typeof(θ)
    x,_,D,V,w = _element_rule(p,T,mass == :lumped)
    M = V'*Diagonal(w/2)*V
    Q = M*(2D)
    z = cis(θ)
    m = p+1
    if family === :cg
        R = Matrix{Complex{T}}(I,m,p)
        R[end,1] = z
        K = 4D'*M*D
        B = R'*M*R
        A = R'*Q*R
        A = (A-A')/2
        if k in (:sgn,:isgn) && p > 1
            b,a = _gal_recovery(p,T)
            # Apply the same periodic moment correction as the solver.
            coef = sum(a[i]*z^(i-1-p÷2) for i in eachindex(a))
            S = zeros(Complex{T},p,p)
            S[:,1] = (R'*b)*coef
            A += S-S'
        end
        stiffness = R'*K*R
        return B,A,stiffness,stiffness,(B\A)^3,x[1:p]
    end
    variant in (:ldg,:dgsem,:hdg) || throw(ArgumentError("unknown DG variant"))
    # Upwind lifting at the left face, then its negative adjoint.
    L = complex.(Q)
    L[1,1] += 1
    L[1,end] -= conj(z)
    R = -L'
    C = (L+R)/2
    F = flux == :left ? L : flux == :right ? R : flux == :central ? C :
        throw(ArgumentError("unknown numerical trace"))
    surface = L'*(M\L)
    if variant == :hdg
        # Eliminate the one independent trace per Bloch cell. The
        # trace vector is (1,z) times the left amplitude.
        E = Matrix{T}(I,m,m)[[1,m],:]
        U = M\(E'*Diagonal([-1,1]))
        basis = (; E,G=V*(2D-U*E),L=V*U,V,weights=w/2)
        # Scale the trace penalty with the actual elliptic coefficient
        # before eliminating the face. Condensation is nonlinear in tau.
        μ = r^2*(k == :bbm ? 1//6 : k == :isgn ? 2//5 : 1//3)
        blocks = _hdg_blocks(basis,ones(T,length(w)),one(T),iszero(μ) ? tau : tau/μ)
        t = [1,z]
        b = blocks.C*t
        K = blocks.A - M - b*b'/dot(t,blocks.F*t)
    else
        K = surface
    end
    return M,F,K,surface,(M\R)*(M\C)*(M\L),x
end

# On a short SGN wave a slope of order (rθ)⁻³ can be smaller than
# roundoff in the two frequencies being differenced. Refine just the
# selected eigenvalue of Q' A⁻¹ Q u = ω² M u at each end of that
# difference, carrying the guard digits through the subtraction.
function _bloch_sgn_refine(data,θ,r,ω)
    (;family,p,variant,mass,tau,flux) = data
    M,Q,K,_,_,x = _bloch_element(family,p,big(θ),variant,mass,tau,flux,:sgn,big(r))
    B = Q'*((M+(big(r)^2/3)*K)\Q)
    λ = big(ω)^2
    v = cis.(big(θ) .* (x .+ 1)./2)
    for _ in 1:6
        shift = lu(B-λ*M;check=false)
        issuccess(shift) || break
        v = shift\(M*v)
        v ./= norm(v)
        value = real(dot(v,B*v)/dot(v,M*v))
        resolved = abs(value-λ) <= sqrt(eps(BigFloat))*abs(λ)
        λ = value
        resolved && break
    end
    return copysign(sqrt(max(zero(λ),λ)),θ)
end

function _bloch_spectrum(data,k,θ,r)
    (;family,p,variant,mass,tau,flux,rec) = data
    if family ∉ (:cg,:dg)
        ω,ξ = _bloch_scalar(family,p,θ,rec,k,r)
        return ComplexF64[ω],1,ξ
    end
    M,Q,K,surface,A3,x = _bloch_element(family,p,θ,variant,mass,tau,flux,k,r)
    D = M\Q
    v = cis.(θ .* (x .+ 1)./2)
    if k in (:sgn,:isgn)
        # Below roundoff in θ² the acoustic stiffness is lost in the
        # assembled matrix. Use its long-wave limit, with rθ retained,
        # and solve the optical problem in the mass-orthogonal complement.
        # This also removes the singular constant mode at very large r.
        longwave = abs(θ) <= sqrt(eps(Float64))
        if longwave
            acoustic = complex(_bloch_continuum(k,θ,r))
            length(v) == 1 && return ComplexF64[acoustic],1,missing
            Z = LinearAlgebra.nullspace((M*v)')
            M,Q,K,surface = map(X -> Z'*X*Z,(M,Q,K,surface))
        end
        δ = k === :sgn ? 0.0 : 1/15
        γ = 1/3+δ
        # With kinetic form A and potential form B, the squared
        # frequency operator is M⁻¹ Q' A⁻¹ Q M⁻¹ B. The order matters
        # on a multibranch grid. Factor in the B metric to resolve
        # stationary modes without taking a square root of roundoff.
        A = cholesky(LinearAlgebra.Hermitian(M+(γ*r^2)*K)).U
        B = cholesky(LinearAlgebra.Hermitian(M+(δ*r^2)*surface)).U
        P = A'\(Q*(M\B'))
        modes = LinearAlgebra.svd(P)
        U = B\modes.V
        ω = complex.(copysign.(modes.S,θ))
        if longwave
            return [ω;acoustic],length(ω)+1,missing
        end
    elseif k === :wave && flux === :central
        # Central transport is skew in the mass metric. Solving the
        # Hermitian pencil keeps the undamped frequencies exactly real.
        P = D
        λ,U = eigen(LinearAlgebra.Hermitian(-im*Q),LinearAlgebra.Hermitian(complex.(M)))
        ω = complex.(λ)
    else
        P = k == :kdv ? D+(r^2/6)*A3 : k == :bbm ? (M+(r^2/6)*K)\Q : D
        λ,U = eigen(P)
        ω = -im .* λ
    end
    # Select by the mass overlap with the resolved plane wave. Sorting
    # by frequency alone exchanges branches near optical crossings.
    overlap = [abs(dot(v,M*u))/sqrt(real(dot(u,M*u))) for u in eachcol(U)]
    j = argmax(overlap)
    if iszero(θ) || abs(θ) == Float64(π)
        # A central transport matrix may vanish in its entirety at
        # an endpoint. Its natural scale is then the unit cell speed.
        scale = k in (:wave,:advection) ? max(1,norm(P)) : norm(P)
        ω[abs.(ω) .<= 128eps(Float64)*scale] .= 0
    end
    ξ = k in (:wave,:advection) ? ω[j] : missing
    return ω,j,ξ
end

"""
    bloch_dispersion(disc, model_kind, θ; kd_grid=1, order=nothing, variant=:dgsem,
                     reconstruction=:muscl, flux=nothing, courant=1)

Compare frequencies in units of `√(gd)/Δx` for phase `θ=kΔx` and
`kd_grid=d/Δx`. An element counts as one cell. Use `:advection`, `:wave`,
`:kdv`, `:bbm`, `:sgn` or `:isgn`. Supply a mesh or its symbol. The
spectral result is exact on the represented band. Compact differences
follow [Lele (1992)](@cite:Lele1992), equations (2.1.6) and (2.1.7).
The finite-volume result freezes the smooth slopes and optimal weights
of [Kurganov and Levy (2000)](@cite:Kurganov2000a), Section 2.1.
The SGN result uses the wet, flat-bed elliptic path at rest. The jump
term damps both conserved variables. The scalar KdV and BBM curves
use the frozen transport wavenumber. The aliases `:sv` and `:improved_sgn`
select `:wave` and `:isgn` respectively.
A bounded Chebyshev grid has no translation symbol and reports only
points per wavelength at mean and maximum spacing.

Element eigenproblems follow [Le Roux et al. (2020)](@cite:LeRoux2020),
Sections 3.2 and 4.2. The default DG trace is central for the wave
models. Scalar advection uses an upwind trace on LDG and HDG. See
[Ainsworth (2004)](@cite:Ainsworth2004), Section 2.4. The returned
`branches` include damping with the sign
`−imag(ω)`. The amplification is the exact semidiscrete one over a
Courant interval. The group speed uses the analytic continuum
derivative and a local discrete slope. The slope is undefined at a
branch crossing. At phases whose squares are below machine precision
the SGN element calculation uses the long-wave limit for the acoustic
branch. The spectrum uses double precision. For nearly flat SGN
element branches, extra precision resolves the frequency difference.

```jldoctest
julia> using DispersiveWaterWaves

julia> b = bloch_dispersion(:cg,:advection,0.2; order=3);

julia> length(b.branches) == 3 && abs(b.phase_ratio-1) < 1e-5
true
```
"""
function bloch_dispersion(d::Union{Symbol,Val,AbstractDiscretization},model_kind,θ::Real;
                          kd_grid=1,order=nothing,variant=nothing,reconstruction=nothing,
                          flux=nothing,courant=1)
    family = _bloch_tag(d)
    family === :sbp && (family = :sbp_fd)
    k = model_kind in (:sv,:saint_venant) ? :wave :
        model_kind === :improved_sgn ? :isgn : model_kind
    any(x -> x isa Bool,(order,variant,reconstruction,flux)) &&
        throw(ArgumentError("Bloch options cannot be Boolean"))
    all(_bc_finite,(θ,kd_grid,courant)) ||
        throw(ArgumentError("give finite real phase, depth ratio and Courant interval"))
    if family === :fv && k in (:sgn,:isgn) && _bloch_get(d,:dispersive_path,:elliptic) != :elliptic
        throw(ArgumentError("the finite-volume SGN symbol requires the elliptic path"))
    end
    t = Float64(θ)
    r = Float64(kd_grid)
    abs(t) <= π+8eps(Float64) && isfinite(r) && r >= 0 && courant >= 0 ||
        throw(ArgumentError("check phase, depth ratio and Courant interval"))
    exact = _bloch_continuum(k,t,r)
    p = something(order,_bloch_get(d,:order,family == :compact_fd ? 4 : 2))
    _bc_count(p) || throw(ArgumentError("give a positive integer order"))
    variant = something(variant,_bloch_get(d,:variant,:dgsem))
    rec = something(reconstruction,_bloch_get(d,:reconstruction,:muscl))
    flux = something(flux,k === :advection && variant != :dgsem ? :left : :central)
    mass = _bloch_get(d,:mass,family == :dg && variant == :dgsem ? :lumped : :consistent)
    tau = Float64(_bloch_get(d,:tau,1.0))
    ppw = 2π/abs(t)
    if family == :chebyshev
        n = _bloch_get(d,:N,order)
        n === nothing || n > 1 || throw(ArgumentError("at least two nodes are needed"))
        gap = isnothing(n) ? π/2 : (n-1)*maximum(diff(-cospi.((0:n-1)./(n-1))))/2
        return (;family,θ=t,exact,discrete=missing,phase_ratio=missing,group_ratio=missing,
                damping=missing,ppw,min_ppw=ppw/gap,branches=ComplexF64[])
    end
    data = (;family,p,variant,mass,tau,flux,rec)
    ω,j,ξ = _bloch_spectrum(data,k,t,r)
    physical = ω[j]
    cg0 = _bloch_group(k,t,r)
    tol = 128eps(Float64)*maximum(abs,ω)
    crossing = count(v -> abs(v-physical) <= tol,ω) > 1
    cg = if family === :fourier || abs(t) <= sqrt(eps(Float64))
        cg0
    elseif crossing
        NaN
    elseif family === :sbp_fd && k === :sgn
        c = _sbp_data(p).first
        sum(2j*c[j]*cos(j*t) for j in eachindex(c))*_bloch_group(k,real(ξ),r)
    else
        h = cbrt(eps(Float64))*min(1,max(abs(t),inv(max(1,r))))
        function slope(x)
            v,_,_ = _bloch_spectrum(data,k,x,r)
            value = real(v[argmin(abs.(v .- physical))])
            if family in (:cg,:dg) && k === :sgn && abs(cg0*h) < sqrt(eps(Float64))*abs(value)
                return _bloch_sgn_refine(data,x,r,value)
            end
            return value
        end
        Float64((slope(t+h)-slope(t-h))/((t+h)-(t-h)))
    end
    phase = iszero(t) ? 1. : iszero(exact) ? NaN : real(physical)/exact
    group = iszero(cg0) ? NaN : cg/cg0
    # Only snap endpoint modes. A long wave can be arbitrarily slow
    # relative to an optical mode while still propagating.
    atπ = abs(t) == Float64(π)
    stationary = findall(iszero,ω)
    stagnant = (iszero(t) && length(stationary)>1) ? :zero :
        atπ && !isempty(stationary) ? :pi : :none
    return (; family, θ=t, exact, discrete=real(physical), ω_exact=exact, ω_h=physical,
            order=p,variant=family == :dg ? variant : nothing,reconstruction=family == :fv ? rec : nothing,
            modified_wavenumber=ξ,phase_ratio=phase,group_ratio=group,
            phase_speed_ratio=phase,group_speed_ratio=group,group_speed=cg,
            damping=-imag(physical),phase_error=real(physical)-exact,
            amplification=exp(-im*courant*physical),ppw,branches=ω,physical_index=j,
            optical=ω[eachindex(ω) .!= j],stationary,stagnant)
end

"""
    compare_bloch_dispersion(discretizations, model_kind, θs; kwargs...)

Return one row per mesh and phase. The element phase follows
[Le Roux et al. (2020)](@cite:LeRoux2020).

```jldoctest
julia> using DispersiveWaterWaves

julia> length(compare_bloch_dispersion((:fourier,:dg),:bbm,[0.1,0.2]))
4
```
"""
function compare_bloch_dispersion(discretizations,k,θs;kwargs...)
    return [bloch_dispersion(d,k,θ;kwargs...) for d in discretizations for θ in θs]
end
