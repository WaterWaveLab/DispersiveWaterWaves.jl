# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export DiscontinuousGalerkin, DiscontinuousGalerkinSolver

"""
    DiscontinuousGalerkin(n_elements; order=2, variant=:dgsem, bounds=(0.,1.),
                          periodic=true, subcell_limiter=true, tau=nothing, T=Float64)

Keep both traces at every interior face. Choose `:ldg` for alternating
elliptic traces, `:dgsem` for diagonal Lobatto mass, or `:hdg` for a
one-dimensional hybrid solve with positive stabilization `tau`. The
first two accept rectangles. The default first derivative uses the
central trace. Choose `flux=:left` or `:right` for a one-sided trace.
The nodal formulation follows [Engsig-Karup et al. (2007)](@cite:Engsig-Karup2007).
The scalar hybridization adapts [Samii and Dawson (2018)](@cite:Samii2018),
Section 3.4, to the depth-weighted velocity equation.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = DiscontinuousGalerkin(4; order=2, variant=:hdg);

julia> u = similar(spatial_nodes(d));

julia> elliptic_solve!(u,d,2,1/3,6) ≈ fill(3.0,12)
true
```
"""
struct DiscontinuousGalerkin{N,T,O} <: _Galerkin{N,T}
    n_elements::NTuple{N,Int}
    order::Int
    bounds::NTuple{N,Tuple{T,T}}
    periodic::Bool
    mass::Symbol
    M::SparseMatrixCSC{T,Int}
    ops::O
    variant::Symbol
    subcell_limiter::Bool
    tau::T
end

function DiscontinuousGalerkin(n; order=2, variant=:dgsem, bounds=(0.0,1.0), periodic=true,
                               subcell_limiter=true, tau=nothing, T=_gal_float(bounds))
    variant in (:ldg,:dgsem,:hdg) || throw(ArgumentError("choose :ldg, :dgsem or :hdg"))
    variant == :hdg && !(n isa Integer) && throw(ArgumentError("HDG uses an interval"))
    τ = isnothing(tau) ? one(T) : T(tau)
    isfinite(τ) && τ > 0 || throw(ArgumentError("give positive finite stabilization"))
    mass = variant == :dgsem ? :lumped : :consistent
    data = _element_mesh(n,order,bounds,periodic,T,mass,false)
    return DiscontinuousGalerkin(data...,variant,subcell_limiter,τ)
end

# The weak volume derivative uses the physical endpoint data. Replace
# each inflow value with its neighbour and form the adjoint partner.
function _dg_traces(nodes,B,W,M,G,Q,ids,J,periodic,wall,V,v)
    T = eltype(nodes)
    n = size(ids,2)
    left = copy(Q)
    for e in (periodic ? 1 : 2):n
        i, j = ids[1,e], ids[end,mod1(e-1,n)]
        left[i,i] += one(T)
        left[i,j] -= one(T)
    end
    right = wall - left'
    Q = (left+right)/2
    mass = J*(V'*Diagonal(v)*V)
    invM = kron(sparse(I,n,n),sparse(inv(Symmetric(mass))))
    return (; nodes, B, W, M, Q, G=B*invM*left, ids, J, left, right, mass, invM)
end
function _gal_Q(d::DiscontinuousGalerkin{N},i,flux) where {N}
    flux === :central && return d.ops.Q[i]
    flux in (:left,:right) || throw(ArgumentError("choose :central, :left or :right"))
    return _gal_tensor(ntuple(j -> begin
        a = d.ops.axes1[j]
        i == j ? getproperty(a,flux) : a.M
    end,N))
end
function _gal_mass(d::DiscontinuousGalerkin,b)
    d.mass == :lumped && return b ./ diag(d.M)
    return _gal_tensor(map(a -> a.invM,d.ops.axes1))*b
end
_gal_gradients(d::DiscontinuousGalerkin) = d.ops.G

# Write the weak local gradient as G u + L û, including the outward
# normals in L. The quadratic form of the full problem then has the
# three blocks A, C, F. The natural condition sets the numerical flux
# to zero at an exterior face, leaving that trace in the system.
function _hdg_basis(d)
    a = only(d.ops.axes1)
    _, _, D, V, v = d.ops.rule
    m = d.order+1
    E = zeros(eltype(d.M),2,m)
    E[1,1] = E[2,end] = 1
    L = a.mass \ (E'*Diagonal([-1,1]))
    G = D/a.J - L*E
    return (; E, G=V*G, L=V*L, V, weights=v*a.J)
end
function _hdg_blocks(basis,Hq,γ,τ)
    (; E,G,L,V,weights) = basis
    K = Diagonal(weights .* γ .* Hq.^3)
    A = V'*Diagonal(weights .* Hq)*V + G'*K*G + τ*E'*E
    C = G'*K*L - τ*E'
    F = L'*K*L + τ*I
    return (; A, C, F)
end

function _hdg_solve(d,Hq,γ,b,wall)
    n = only(d.n_elements)
    nt = n + !d.periodic
    ids = only(d.ops.axes1).ids
    basis = _hdg_basis(d)
    nq = length(basis.weights)
    T = eltype(b)
    S, f = spzeros(T,nt,nt), zeros(T,nt)
    cells = map(1:n) do e
        j = ids[:,e]
        k = [e,mod1(e+1,nt)]
        l = (e-1)*nq+1:e*nq
        (; A,C,F) = _hdg_blocks(basis,Hq[l],γ,d.tau)
        a = cholesky(Symmetric(A))
        v, U = a\b[j], -(a\C)
        R = F+C'*U
        for i in 1:2
            f[k[i]] -= dot(C[:,i],v)
            for h in 1:2
                S[k[i],k[h]] += R[i,h]
            end
        end
        (; j,k,l,v,U)
    end
    active = isnothing(wall) ? (1:nt) : (2:nt-1)
    trace = zeros(T,nt)
    isempty(active) || (trace[active] = _gal_solve(S[active,active],f[active]))
    u, q = similar(b), similar(Hq)
    penalty = zero(T)
    for (; j,k,l,v,U) in cells
        u[j] = v + U*trace[k]
        q[l] = basis.G*u[j] + basis.L*trace[k]
        penalty += d.tau*sum(abs2,basis.E*u[j]-trace[k])
    end
    return (; u, gradients=(q,), trace, penalty)
end
function _gal_elliptic(d::DiscontinuousGalerkin,Hq,γ,b,wall=nothing)
    if d.variant == :hdg && !iszero(γ)
        return _hdg_solve(d,Hq,γ,b,wall)
    end
    u = _gal_dirichlet(d,_gal_matrix(d,Hq,γ),b,wall)
    return (; u, gradients=map(G -> G*u,d.ops.G))
end

# A bound on the polynomial at the quadrature nodes, with its original
# average. A negative mean has no conservative repair.
function _dg_positive!(H,d::DiscontinuousGalerkin)
    w = d.ops.rule[2]
    ids = _gal_tensor_indices(d)
    weights = _gal_tensor(ntuple(_ -> w,length(d.n_elements)))
    for j in ids
        h = view(H,j)
        m = minimum(h)
        m >= 0 && continue
        avg = dot(weights,h)/sum(weights)
        avg >= 0 || throw(DomainError(avg,"negative element mean, reduce the step"))
        θ = avg/(avg-m)
        @. h = max(zero(avg),avg + θ*(h-avg))
    end
    return H
end
_gal_tensor_indices(d::DiscontinuousGalerkin{1}) = eachcol(only(d.ops.axes1).ids)
function _gal_tensor_indices(d::DiscontinuousGalerkin{2})
    x,y = d.ops.axes1
    return (vec([i+(j-1)*d.ops.shape[1] for i in a, j in b])
            for a in eachcol(x.ids), b in eachcol(y.ids))
end

# Eliminate the trace for a prescribed interior velocity. This is the
# inverse map to _hdg_solve and uses the same stabilization energy.
function _hdg_action(d,Hq,γ,u,wall=false)
    basis = _hdg_basis(d)
    n = only(d.n_elements)
    nt = n + !d.periodic
    nq = length(basis.weights)
    S,f = spzeros(eltype(u),nt,nt),zeros(eltype(u),nt)
    cells = map(1:n) do e
        j = only(d.ops.axes1).ids[:,e]
        k = [e,mod1(e+1,nt)]
        (; A,C,F) = _hdg_blocks(basis,Hq[(e-1)*nq+1:e*nq],γ,d.tau)
        for i in 1:2
            f[k[i]] -= dot(C[:,i],u[j])
            for h in 1:2
                S[k[i],k[h]] += F[i,h]
            end
        end
        (; j,k,A,C)
    end
    active = wall ? (2:nt-1) : (1:nt)
    trace = zeros(eltype(u),nt)
    isempty(active) || (trace[active] = _gal_solve(S[active,active],f[active]))
    b = similar(u)
    for (; j,k,A,C) in cells
        b[j] = A*u[j]+C*trace[k]
    end
    return b
end
function _gal_q(d::DiscontinuousGalerkin{1},Hq,γ,u,wall)
    b = d.variant == :hdg ? _hdg_action(d,Hq,γ,only(u),wall) : _gal_matrix(d,Hq,γ)*only(u)
    return (_gal_solve(_gal_weight(d,Hq),b),)
end

function _gal_third(d::DiscontinuousGalerkin,a)
    v = _gal_derivative(d,a,1,:left)
    return _gal_derivative(d,_gal_derivative(d,v),1,:right)
end

"""
    DiscontinuousGalerkinSolver(disc; model=:sgn, method=SSPRK33(), kwargs...)
    DiscontinuousGalerkinSolver(model, disc; kwargs...)

Use the same physical input as `ContinuousGalerkinSolver`. For `:sv`
the second state field is discharge. The smooth scheme uses the split
of [Ranocha and Ricchiuto (2025)](@cite:Ranocha2025a). Near dry or
steep fronts switch to conservative subcells and respect the subcell
Courant limit `step * max(|u|+√(gH)) ⩽ min(weight)/2`. The initial
positivity scaling follows [Xing et al. (2010)](@cite:Xing2010), equation
(3.9). The periodic `:svard_kalisch` option uses the split of
[Lampert and Ranocha (2025)](@cite:Lampert2025a), equations (34a,b).
For `:bbm` the quadratic split follows [Ranocha et al. (2021)](@cite:Ranocha2021).

```jldoctest
julia> using DispersiveWaterWaves

julia> s = DiscontinuousGalerkinSolver(DiscontinuousGalerkin(4);model=:sv);

julia> w = coefficients(s,0.0,0.0);

julia> evolve!(w,s,0.01;step=0.001).accepted
10
```
"""
struct DiscontinuousGalerkinSolver{N,T,D<:DiscontinuousGalerkin{N,T},O} <: _GalerkinSolver{N,T}
    disc::D
    options::O
end
DiscontinuousGalerkinSolver(d::DiscontinuousGalerkin;method=WaveTimeSteppers.SSPRK33(),kwargs...) =
    DiscontinuousGalerkinSolver(d,_gal_options(d;method,kwargs...))
DiscontinuousGalerkinSolver(d::DiscontinuousGalerkin,p::Union{Symbol,AbstractDispersiveProblem};kwargs...) =
    DiscontinuousGalerkinSolver(d;model=p,kwargs...)
DiscontinuousGalerkinSolver(p::Union{Symbol,AbstractDispersiveProblem},d::DiscontinuousGalerkin;kwargs...) =
    DiscontinuousGalerkinSolver(d;model=p,kwargs...)

function _gal_limit!(d::DiscontinuousGalerkin,a,h)
    d.subcell_limiter || throw(DomainError(minimum(a+h),"negative water depth"))
    a .= _dg_positive!(h+a,d) .- h
end

function _dg_front!(r,d::DiscontinuousGalerkin,w,h,g,s)
    H = h+w.η
    _dg_transport!(r,d,w,h,g,H)
    # The evolved variable is discharge. Apply the pressure gradient to
    # the full column after blending the two hydrodynamic fluxes.
    P = s.options.electric
    isnothing(P) || (r.q .-= H .* _gal_derivative(d,P*w.η))
    return true
end
function _dg_transport!(r,d,w,h,g,H)
    u = _gal_wet_velocity(w.q,H)
    m = w.q
    # In smooth water write the two-point flux contractions as matrix
    # products. This split preserves the lake at rest on a varying bed.
    D(x) = _gal_derivative(d,x)
    r.η .= -D(m)
    r.q .= -(D(m.*u)+m.*D(u)+u.*D(m))/2 - g.*H.*D(w.η)
    d.subcell_limiter || return true
    # In a steep region couple neighbouring nodal volumes by a shared
    # local Lax-Friedrichs flux. A common blend on all faces prevents
    # a mass leak at the join between subcells and high-order elements.
    scale = maximum(H)
    iszero(scale) && return true
    jump = maximum(abs,diff(w.η);init=zero(scale))
    d.periodic && (jump = max(jump,abs(first(w.η)-last(w.η))))
    θ = minimum(H) < scale/10 ? one(scale) : clamp(10jump/scale-1,0,1)
    iszero(θ) && return true
    W = vec(sum(d.M;dims=2))
    minimum(H) >= -32eps(eltype(H))*scale || throw(DomainError(minimum(H),"reduce the subcell time step"))
    n = length(H)
    r.η .*= 1-θ
    r.q .*= 1-θ
    for i in 1:(d.periodic ? n : n-1)
        j = mod1(i+1,n)
        z = min(h[i],h[j])
        a,b = max(0,z+w.η[i]),max(0,z+w.η[j])
        speed = max(abs(u[i])+sqrt(g*a),abs(u[j])+sqrt(g*b))
        F = θ*(a*u[i]+b*u[j]-speed*(b-a))/2
        G = θ*(a*u[i]^2+b*u[j]^2+g*(a^2+b^2)/2-speed*(b*u[j]-a*u[i]))/2
        r.η[i] -= F/W[i]
        r.η[j] += F/W[j]
        r.q[i] -= (G + θ*g*(H[i]^2-a^2)/2)/W[i]
        r.q[j] += (G + θ*g*(H[j]^2-b^2)/2)/W[j]
    end
    if !d.periodic
        r.q[1] += θ*g*H[1]^2/(2W[1])
        r.q[end] -= θ*g*H[end]^2/(2W[end])
    end
    return true
end
