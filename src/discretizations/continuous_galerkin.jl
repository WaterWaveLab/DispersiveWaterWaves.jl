# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export ContinuousGalerkin, ContinuousGalerkinSolver, gll_nodes_weights

import SparseArrays, LinearAlgebra
import WaterWaveBase: CoastalGridDomain
import SparseArrays: sparse, spdiagm, spzeros, SparseMatrixCSC
import LinearAlgebra: I, Diagonal, Symmetric, cholesky, eigen, diag
import WaveTimeSteppers

function _legendre_pair(p, x)
    a, b = one(x), x
    for j in 2:p
        a, b = b, ((2j-1)*x*b - (j-1)*a)/j
    end
    return a, b
end

"""
    gll_nodes_weights(order, T=Float64)

Return `(; nodes, weights, D_ref)` on the interval `[−1,1]` for polynomial
degree `p = order ⩾ 1`. The quadrature integrates through degree `2p−1`.
The rows of `D_ref` differentiate nodal values, following
[Shen et al. (2011)](@cite:Shen2011), equations (3.180) and (3.203).

```jldoctest
julia> using DispersiveWaterWaves

julia> x, w, D = gll_nodes_weights(3, BigFloat);

julia> sum(w .* x.^4) ≈ big(2)/5 && D * x.^3 ≈ 3x.^2
true
```
"""
function gll_nodes_weights(p::Integer, ::Type{T}=Float64) where {T<:AbstractFloat}
    p > 0 && !(p isa Bool) || throw(ArgumentError("give a positive polynomial degree"))
    x = zeros(T, p+1)
    x[1], x[end] = -one(T), one(T)
    for j in 1:(p-1)÷2
        r = cospi(T(j)/p)
        for k in 1:64
            a, b = _legendre_pair(p, r)
            dr = (r*b - a)/((p+1)*b)
            r -= dr
            abs(dr) <= 4eps(T) && break
            k == 64 && error("the Lobatto root did not converge")
        end
        x[j+1], x[end-j] = -r, r
    end
    all(diff(x) .> 0) || throw(ArgumentError("increase precision to separate the nodes"))
    P = [last(_legendre_pair(p, r)) for r in x]
    w = @. T(2)/(p*(p+1)*P^2)
    D = [i == j ? zero(T) : P[i]/(P[j]*(x[i]-x[j])) for i in eachindex(x), j in eachindex(x)]
    D[1,1] = -T(p)*(p+1)/4
    D[end,end] = -D[1,1]
    return (; nodes=x, weights=w, D_ref=D)
end

# Interpolate the element polynomial at a second quadrature rule. A product
# H³ u' v' can have degree 5p in the transverse variable of a rectangle.
function _element_rule(p, T, lumped)
    x, w, D = gll_nodes_weights(p, T)
    if lumped
        return x, w, D, Matrix{T}(I, p+1, p+1), w
    end
    y, v, _ = gll_nodes_weights(cld(5p+1, 2), T)
    V = [prod(k -> j == k ? one(T) : (r-x[k])/(x[j]-x[k]), eachindex(x))
         for r in y, j in eachindex(x)]
    return x, w, D, V, v
end

abstract type _Galerkin{N,T} <: AbstractDiscretization end

"""
    ContinuousGalerkin(n_elements; order=2, bounds=(0.0,1.0), periodic=true,
                       mass=:consistent, T=Float64)

Join neighbouring elements at their endpoints as in the finite element
experiments of [Clamond et al. (2017)](@cite:Clamond2015c), Section 5.2.
Choose `mass=:lumped` for diagonal Lobatto quadrature or `:consistent`
for polynomial integration. The assembled sparse mass is `d.M`. A pair
of element counts makes a rectangle. Supply one interval per axis or a
common interval. The first index varies fastest. Each coordinate in two
dimensions is a matrix with the shape of the field.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ContinuousGalerkin((3,4); order=2, bounds=((0,1),(0,2)));

julia> size(first(spatial_nodes(d))), sum(d.M) ≈ 2
((6, 8), true)
```
"""
struct ContinuousGalerkin{N,T,O} <: _Galerkin{N,T}
    n_elements::NTuple{N,Int}
    order::Int
    bounds::NTuple{N,Tuple{T,T}}
    periodic::Bool
    mass::Symbol
    M::SparseMatrixCSC{T,Int}
    ops::O
end

_gal_float(bounds) = float(promote_type(map(typeof, collect(Base.Iterators.flatten(
    first(bounds) isa Real ? (bounds,) : bounds)))...))
_gal_tensor(a) = reduce(kron, reverse(a))
_gal_diag(w) = spdiagm(0 => w)
_gal_sym(A) = sparse(Symmetric(A))

# Assemble one axis. Q is the weak first derivative. G maps unknowns to
# gradients at quadrature points, which need not be interpolation points.
function _element_axis(n, bounds, periodic, p, rule, continuous)
    x, w, D, V, v = rule
    T = eltype(x)
    m = p+1
    a, b = bounds
    J = (b-a)/(2n)
    stride = continuous ? p : m
    count = n*stride + (continuous && !periodic)
    ids = [mod1((e-1)*stride+i, count) for i in 1:m, e in 1:n]
    nodes = zeros(T, count)
    for e in 1:n, i in 1:m
        nodes[ids[i,e]] = a + J*(2*e-1+x[i])
    end
    nodes[1] = a
    (!continuous || !periodic) && (nodes[end] = b)
    R = sparse(1:length(ids), vec(ids), ones(T,length(ids)), length(ids), count)
    E = sparse(I, n, n)
    B = kron(E,sparse(V))*R
    W = repeat(J*v,n)
    M = _gal_sym(B'*_gal_diag(W)*B)
    G = kron(E,sparse(V*D/J))*R
    Q = B'*_gal_diag(W)*G
    # Enforce the SBP identity algebraically, also for overintegration.
    wall = spzeros(T,count,count)
    if !periodic
        wall[1,1], wall[end,end] = -one(T), one(T)
    end
    if continuous
        Q = (Q-Q'+wall)/2
        return (; nodes, B, W, M, G, Q, ids, J)
    end
    return _dg_traces(nodes, B, W, M, G, Q, ids, J, periodic, wall, V, v)
end

function _element_mesh(n, order, bounds, periodic, T, mass, continuous)
    ns = n isa Integer ? (n,) : n
    ns isa Tuple && length(ns) in (1,2) &&
        all(k -> k isa Integer && !(k isa Bool) && k > 0, ns) ||
        throw(ArgumentError("give one or two positive element counts"))
    order isa Integer && order > 0 && !(order isa Bool) || throw(ArgumentError("invalid degree"))
    mass in (:consistent, :lumped) || throw(ArgumentError("choose :consistent or :lumped mass"))
    periodic isa Bool && T isa DataType && isconcretetype(T) && T <: AbstractFloat || throw(ArgumentError("check periodic and T"))
    N = length(ns)
    boxes = first(bounds) isa Real ? ntuple(_ -> bounds,N) : bounds
    length(boxes) == N && all(b -> length(b)==2 && all(isfinite,b) && isfinite(T(b[2])-T(b[1])) && T(b[1]) < T(b[2]), boxes) ||
        throw(ArgumentError("give increasing finite bounds for each axis"))
    boxes = ntuple(i -> (T(boxes[i][1]),T(boxes[i][2])),N)
    rule = _element_rule(order,T,mass == :lumped)
    axes1 = map((k,b) -> _element_axis(k,b,periodic,order,rule,continuous),ns,boxes)
    shape = map(a -> length(a.nodes),axes1)
    tensor(f) = _gal_tensor(map(f,axes1))
    directional(f,g) = ntuple(i -> _gal_tensor(ntuple(j -> i == j ? f(axes1[j]) : g(axes1[j]),N)),N)
    B = tensor(a -> a.B)
    W = tensor(a -> a.W)
    M = tensor(a -> a.M)
    Q = directional(a -> a.Q,a -> a.M)
    G = directional(a -> a.G,a -> a.B)
    points = ntuple(i -> [axes1[i].nodes[k[i]] for k in CartesianIndices(shape)], N)
    ops = (; axes1, shape, points, B, W, Q, G, rule)
    return Int.(ns), Int(order), boxes, periodic, mass, M, ops
end

function ContinuousGalerkin(n; order=2, bounds=(0.0,1.0), periodic=true, mass=:consistent,
                            lumped=nothing, T=_gal_float(bounds))
    lumped === nothing || (mass = lumped ? :lumped : :consistent)
    return ContinuousGalerkin(_element_mesh(n,order,bounds,periodic,T,mass,true)...)
end

function spatial_nodes(d::_Galerkin{N}, dom=nothing) where {N}
    if !isnothing(dom)
        bounds = dom isa PeriodicBoxDomain ? map(l -> (zero(l),l),dom.lengths) : dom.bounds
        length(bounds) >= N || throw(DimensionMismatch("mesh and domain dimensions differ"))
        for j in 1:N
            all(isapprox.(bounds[j],d.bounds[j])) || throw(ArgumentError("match the mesh bounds to the domain"))
        end
    end
    return N == 1 ? copy(only(d.ops.points)) : map(copy,d.ops.points)
end

function _gal_field(d::_Galerkin{N,T}, f; physical=false) where {N,T}
    values = f isa Real ? fill(f,size(d.M,1)) :
        f isa AbstractArray ? vec(f) : vec(f.(d.ops.points...))
    physical && !all(_bc_finite,values) && throw(ArgumentError("give finite real bed data"))
    a = T.(values)
    length(a) == size(d.M,1) || throw(DimensionMismatch("supply one value per spatial node"))
    all(isfinite,a) || throw(ArgumentError("nodal values must be finite"))
    return a
end

# Symmetric elimination without pivoting for the real types for which
# SuiteSparse has no native factor. Store only the filled lower triangle.
# The entries below a finished pivot are the multipliers of the unit
# triangular factor. Updating in increasing order keeps sums reproducible.
function _gal_sparse_solve(A::SparseMatrixCSC{T},b) where T
    n = size(A,1)
    cols = [Dict{Int,T}() for _ in 1:n]
    rows = SparseArrays.rowvals(A)
    values = SparseArrays.nonzeros(A)
    for j in 1:n, k in SparseArrays.nzrange(A,j)
        i = rows[k]
        i >= j && !iszero(values[k]) && (cols[j][i] = values[k])
    end
    x = copy(b)
    for j in 1:n
        col = cols[j]
        δ = get(col,j,zero(T))
        δ > 0 || throw(LinearAlgebra.PosDefException(j))
        idx = sort!(collect(keys(col)))
        for m in 2:length(idx)
            i = idx[m]
            factor = col[i]/δ
            for q in m:length(idx)
                k = idx[q]
                cols[i][k] = get(cols[i],k,zero(T))-factor*col[k]
            end
            col[i] = factor
            for k in axes(x,2)
                x[i,k] -= factor*x[j,k]
            end
        end
        for k in axes(x,2)
            x[j,k] /= δ
        end
    end
    for j in n:-1:1
        for i in sort!(collect(keys(cols[j])))
            i == j && continue
            for k in axes(x,2)
                x[j,k] -= cols[j][i]*x[i,k]
            end
        end
    end
    return x
end

function _gal_solve(A, b)
    T = eltype(A)
    if A isa SparseMatrixCSC && SparseArrays.nnz(A) == size(A,1) && LinearAlgebra.isdiag(A)
        return b ./ diag(A)
    end
    T !== Float64 && A isa SparseMatrixCSC && return _gal_sparse_solve(A,b)
    F = cholesky(Symmetric(A))
    return F \ b
end
_gal_mass(d, b) = _gal_solve(d.M,b)
_gal_Q(d::ContinuousGalerkin,i,flux) = flux == :central ? d.ops.Q[i] :
    throw(ArgumentError("a continuous trace is single valued"))
_gal_derivative(d,u,i=1,flux=:central) = _gal_mass(d,_gal_Q(d,i,flux)*u)

function differentiate!(out, d::_Galerkin{N}, u; order=1, dim=1, axis=dim,
                        flux=:central) where {N}
    order isa Integer && order >= 0 && axis in 1:N || throw(ArgumentError("invalid derivative order or axis"))
    a = _gal_field(d,u)
    length(out) == length(a) || throw(DimensionMismatch("wrong derivative output length"))
    for j in 1:order
        a = _gal_derivative(d,a,axis,flux)
    end
    copyto!(vec(out),a)
    return out
end

function _gal_coefficients(d::_Galerkin{N,T}, H, γ) where {N,T}
    h = _gal_field(d,H)
    Hq = d.ops.B*h
    all(>(0),h) && all(>(0),Hq) || throw(DomainError(minimum(Hq),"the water must be strictly wet"))
    γ isa Real && isfinite(T(γ)) && γ >= 0 || throw(ArgumentError("give finite γ ⩾ 0"))
    return Hq, T(γ)
end
_gal_weight(d,w) = _gal_sym(d.ops.B'*_gal_diag(d.ops.W .* w)*d.ops.B)
_gal_gradients(d::ContinuousGalerkin) = d.ops.G
function _gal_stiff(d,w)
    K = _gal_diag(d.ops.W .* w)
    return _gal_sym(sum(G -> G'*K*G, _gal_gradients(d)))
end
function _gal_matrix(d,Hq,γ)
    B = _gal_weight(d,Hq)
    return iszero(γ) ? B : B + _gal_stiff(d,γ .* Hq.^3)
end
_gal_operator(d,H,γ) = _gal_matrix(d,_gal_coefficients(d,H,γ)...)

function _gal_wall_indices(d,axis)
    shape = d.ops.shape
    return findall(k -> any(i -> (axis == 0 || i == axis) && (k[i] == 1 || k[i] == shape[i]),
                           1:length(shape)), vec(collect(CartesianIndices(shape))))
end

function _gal_dirichlet(d,A,b,wall)
    wall === nothing && return _gal_solve(A,b)
    d.periodic && throw(ArgumentError("a periodic mesh has no wall"))
    free = setdiff(1:length(b),_gal_wall_indices(d,wall))
    u = zeros(eltype(b),length(b))
    isempty(free) || (u[free] = _gal_solve(A[free,free],b[free]))
    return u
end
function _gal_elliptic(d,Hq,γ,b,wall=nothing)
    u = _gal_dirichlet(d,_gal_matrix(d,Hq,γ),b,wall)
    return (; u, gradients=map(G -> G*u,_gal_gradients(d)))
end

function elliptic_solve!(out, d::_Galerkin, H, γ, rhs; bc=d.periodic ? :periodic : :neumann)
    bc in (d.periodic ? (:periodic,) : (:neumann,:dirichlet,:wall)) ||
        throw(ArgumentError("choose boundary data compatible with the mesh"))
    length(out) == size(d.M,1) || throw(DimensionMismatch("wrong solution length"))
    Hq, κ = _gal_coefficients(d,H,γ)
    b = d.M*_gal_field(d,rhs)
    r = _gal_elliptic(d,Hq,κ,b,bc in (:dirichlet,:wall) ? 0 : nothing)
    copyto!(vec(out),r.u)
    return out
end

abstract type _GalerkinSolver{N,T} <: AbstractDispersiveProblem{N,T} end

"""
    ContinuousGalerkinSolver(disc; model=:sgn, depth=1, gravity=9.81, bc=nothing,
                              forcing=nothing, method=LawsonDP54(), linearized=false)
    ContinuousGalerkinSolver(model, disc; kwargs...)

Follow waves in nodal variables. Start with `coefficients(s,η,u)` and
read `velocity(s,w)` after `evolve!`. The last argument is a pair of
components in two dimensions and is omitted for right-going `:kdv` or
`:bbm` waves. On rectangles the one-way equations propagate along the first
coordinate with no transverse coupling. They use the quadratic equations of
[Korteweg and de Vries (1895)](@cite:Korteweg1895) and
[Benjamin et al. (1972)](@cite:Benjamin1972a). Select `:boussinesq` for
[Bona et al. (2002)](@cite:Bona2002), `:sgn` or `:isgn` for
[Clamond et al. (2017)](@cite:Clamond2015c), or `:rsv` for
[Clamond et al. (2019)](@cite:Clamond2019). The last three evolve the
velocity potential gradient, with the irrotational extension in two
dimensions. Use `:wave` for linear shallow water. Times are in seconds
with lengths in metres. Fixed-step methods need `step`. Walls require a
bidirectional model. Relaxation needs an unforced conservative system.
Dispersive velocity solves require positive depth at the interpolation
and quadrature nodes. Choose the DG Saint-Venant solver for dry fronts.
Combine different forcings in a tuple, with at most one of each type.
With moving topography or modulated gravity the state retains the time
for diagnostics. Supply `t` as a keyword to override it.

```jldoctest
julia> using DispersiveWaterWaves

julia> s = ContinuousGalerkinSolver(ContinuousGalerkin(4); model=:bbm);

julia> w = coefficients(s,x->0.01sinpi(2x));

julia> evolve!(w,s,0.01;step=0.005).accepted
2
```
"""
struct ContinuousGalerkinSolver{N,T,D<:ContinuousGalerkin{N,T},O} <: _GalerkinSolver{N,T}
    disc::D
    options::O
end
ContinuousGalerkinSolver(d::ContinuousGalerkin; kwargs...) =
    ContinuousGalerkinSolver(d,_gal_options(d; kwargs...))
ContinuousGalerkinSolver(d::ContinuousGalerkin,p::Union{Symbol,AbstractDispersiveProblem};kwargs...) =
    ContinuousGalerkinSolver(d;model=p,kwargs...)
ContinuousGalerkinSolver(p::Union{Symbol,AbstractDispersiveProblem},d::ContinuousGalerkin;kwargs...) =
    ContinuousGalerkinSolver(d;model=p,kwargs...)

function _gal_kind(p)
    k = p isa Symbol ? p : hasproperty(p,:name) ? p.name : nameof(typeof(p))
    k === :KortewegDeVries && return :kdv
    k === :BenjaminBonaMahony && return :bbm
    k === :Boussinesq && return :boussinesq
    k === :SerreGreenNaghdi && return iszero(p.β) ? :sgn : :isgn
    k === :RegularisedSaintVenant && return :rsv
    k === :SvardKalisch && return :svard_kalisch
    k in (:sv,:saint_venant) && return :sv
    k === :improved_sgn && return :isgn
    k in (:kdv,:bbm,:boussinesq,:sgn,:isgn,:rsv,:wave,:svard_kalisch) && return k
    throw(ArgumentError("unsupported Galerkin model $k"))
end
_gal_scalar(k) = k in (:kdv,:bbm)
_gal_serre(k) = k in (:sgn,:isgn,:rsv)

function _gal_options(d::_Galerkin{N,T}; model=:sgn, depth=nothing, gravity=nothing,
                      β=nothing, ε=nothing, form=nothing, α_sk=0, β_sk=1//3, γ_sk=0,
                      bc=nothing, forcing=nothing, method=LawsonDP54(), linearized=false) where {N,T}
    k = _gal_kind(model)
    box = model isa Symbol ? nothing : domain(model)
    if model isa LongWaves
        N == 1 || throw(DimensionMismatch("the specified model needs an interval"))
        closed(model) && iszero(model.τ) || throw(ArgumentError("use a gravity model without spectral damping or noise"))
        model isa OneWay && model.nonlinearity != :quadratic && throw(ArgumentError("choose quadratic nonlinearity"))
        only(box.lengths) ≈ only(d.bounds)[2]-only(d.bounds)[1] ||
            throw(ArgumentError("match the domain length and mesh"))
    end
    any(x -> x isa Bool,(depth,gravity,β,ε,α_sk,β_sk,γ_sk)) &&
        throw(ArgumentError("physical parameters cannot be Boolean"))
    h = T(something(depth,isnothing(box) ? 1 : box.depth))
    g = T(something(gravity,isnothing(box) ? 981//100 : box.gravity))
    _bc_positive(h,g)
    β = T(something(β,model isa SerreGreenNaghdi ? model.β : k == :isgn ? 2//15 : 0))
    ε = T(something(ε,model isa SerreGreenNaghdi ? model.γ : 1//2))
    _bc_nonnegative(β,β_sk)
    _bc_positive(ε)
    γ = k == :rsv ? ε : one(T)/3 + β/2
    δ = k == :rsv ? ε : β/2
    form = something(form,model isa TwoWay ? model.form : :peregrine)
    f = form isa Symbol ? get(BOUSSINESQ,form,nothing) : form
    f isa NTuple{4,Real} && all(isfinite,f) && min(f[2],f[4]) >= 0 ||
        throw(ArgumentError("invalid Boussinesq coefficients"))
    if k == :svard_kalisch && hasproperty(model,:law)
        c = sqrt(g*h)
        α_sk,β_sk,γ_sk = model.law.a/(c*h^2),model.law.b/h^3,model.law.c/(c*h^3)
    end
    sk = T.((α_sk,β_sk,γ_sk))
    all(isfinite,sk) || throw(ArgumentError("invalid dispersive coefficients"))
    fs = isnothing(forcing) ? () : forcing isa Tuple ? forcing : (forcing,)
    all(a -> a isa Union{TopographyForcing,FaradayForcing,EHDForcing},fs) ||
        throw(ArgumentError("unrecognised forcing"))
    for kind in (TopographyForcing,FaradayForcing,EHDForcing)
        count(a -> a isa kind,fs) <= 1 || throw(ArgumentError("duplicate $kind"))
    end
    if any(a -> a isa EHDForcing,fs) && (_gal_scalar(k) || k == :svard_kalisch)
        throw(ArgumentError("EHDForcing supports :wave, :sv, :sgn, :isgn, :rsv and :boussinesq"))
    end
    edge = _gal_boundary(d,bc,k,h,g)
    if edge isa TransparentBoundary
        k == :sgn && !linearized && throw(ArgumentError("use linearized=true for an SGN radiation boundary"))
        k == :boussinesq && (!linearized || f != T.(BOUSSINESQ.peregrine)) && throw(ArgumentError("use linearized Peregrine dispersion"))
    end
    N == 2 && (k == :svard_kalisch || k == :sv) && throw(ArgumentError("use an interval for this model"))
    k == :svard_kalisch && !d.periodic && throw(ArgumentError("the split form requires periodic data"))
    if isnothing(box)
        box = d.periodic && all(b -> iszero(first(b)),d.bounds) && all(>=(2),d.ops.shape) ?
            PeriodicBoxDomain(map(last,d.bounds),d.ops.shape;depth=h,gravity=g) :
            CoastalGridDomain(d.bounds;gravity=g,density=one(T))
    end
    electric = _gal_electric(d,fs)
    return (; k,h,g,γ,δ,form=T.(f),sk,Q=_gal_transport(d,k),bc=edge,fs,method,box,electric,
            linearized=linearized || k == :wave)
end

discretization(s::_GalerkinSolver) = s.disc
domain(s::_GalerkinSolver) = s.options.box
function capabilities(s::_GalerkinSolver{N}) where N
    o = s.options
    return SolverCapabilities(horizontal_dimension=N,domain_type=typeof(domain(s)),
        variable_bed=!_gal_scalar(o.k),moving_bed=!_gal_scalar(o.k),
        arbitrary_precision=isnothing(o.electric),well_balanced=!_gal_scalar(o.k))
end
function Base.show(io::IO,s::_GalerkinSolver)
    d = s.disc
    print(io,nameof(typeof(s)),"(:",s.options.k,", ",join(d.n_elements,"×"),
          " elements, order ",d.order,", ",nameof(typeof(s.options.bc)),")")
end
boundary_conditions(s::_GalerkinSolver) = s.options.bc
forcing(s::_GalerkinSolver) = s.options.fs
surface_nodes(s::_GalerkinSolver) = spatial_nodes(s.disc)
surface_elevation(s::_GalerkinSolver,w) = reshape(copy(w.η),s.disc.ops.shape)
_gal_vectors(w) = hasproperty(w,:r) ? (w.q,w.r) : (w.q,)
_gal_wall(s) = s.options.bc isa ReflectiveWallBC

_gal_time(w) = hasproperty(w,:clock) ? only(w.clock) : zero(eltype(w.η))
function _gal_bed(s,t)
    _bc_finite(t) || throw(ArgumentError("give a finite time"))
    d, o = s.disc,s.options
    for f in o.fs
        if f isa TopographyForcing
            sample(a) = applicable(a,first.(d.ops.points)...,t) ?
                _gal_field(d,(x...) -> a(x...,t);physical=true) : _gal_field(d,a;physical=true)
            h = sample(f.bed)
            all(>(0),h) || throw(DomainError(minimum(h),"still depth must be positive at time $t"))
            return h, isnothing(f.bed_velocity) ? zero(h) : sample(f.bed_velocity)
        end
    end
    return fill(o.h,size(d.M,1)),zeros(eltype(d.M),size(d.M,1))
end
bathymetry(s::_GalerkinSolver; t=0) = reshape(first(_gal_bed(s,t)),s.disc.ops.shape)
_gal_wet_velocity(q,H) = map((m,h) -> h > eps(typeof(h)) ? m/h : zero(h),q,H)
function _gal_gravity(s,t)
    g = s.options.g
    for f in s.options.fs
        f isa FaradayForcing && (g = oftype(g,effective_gravity(f,g,t)))
    end
    return g
end

# The kinetic energy depends on div u, not the componentwise Laplacian
# in two dimensions. At a wall constrain just the normal component.
function _gal_kinetic(d,Hq,γ)
    B = _gal_weight(d,Hq)
    G = hcat(_gal_gradients(d)...)
    A = kron(sparse(I,2,2),B) + _gal_sym(G'*_gal_diag(γ .* d.ops.W .* Hq.^3)*G)
    return A,B,G
end
function _gal_u(s::_GalerkinSolver{1},Hq,q)
    o,d = s.options,s.disc
    E = _gal_elliptic(d,Hq,o.γ,_gal_weight(d,Hq)*only(q),_gal_wall(s) ? 1 : nothing)
    return (E.u,),only(E.gradients)
end
function _gal_u(s::_GalerkinSolver{2},Hq,q)
    d = s.disc
    A,B,G = _gal_kinetic(d,Hq,s.options.γ)
    b = vcat(B*q[1],B*q[2])
    n = size(B,1)
    if _gal_wall(s)
        free = setdiff(1:2n,_gal_wall_indices(d,1),n .+ _gal_wall_indices(d,2))
        u = zero(b)
        u[free] = _gal_solve(A[free,free],b[free])
    else
        u = _gal_solve(A,b)
    end
    return (u[1:n],u[n+1:end]),G*u
end
function _gal_q(d::_Galerkin{1},Hq,γ,u,wall)
    B = _gal_weight(d,Hq)
    return (_gal_solve(B,_gal_matrix(d,Hq,γ)*only(u)),)
end
function _gal_q(d::_Galerkin{2},Hq,γ,u,wall)
    A,B,_ = _gal_kinetic(d,Hq,γ)
    p = A*vcat(u...)
    n = length(u[1])
    return (_gal_solve(B,p[1:n]),_gal_solve(B,p[n+1:end]))
end

function coefficients(s::_GalerkinSolver{N},η,u=nothing; t=0) where {N}
    d,o = s.disc,s.options
    a = _gal_field(d,η)
    if _gal_scalar(o.k)
        isnothing(u) || throw(ArgumentError("give elevation alone for a one-way equation"))
        return _gal_memory(s,(;η=a),t)
    end
    isnothing(u) && throw(ArgumentError("supply both elevation and velocity"))
    v = N == 1 ? (_gal_field(d,u),) : map(f -> _gal_field(d,f),u)
    length(v) == N || throw(DimensionMismatch("supply one velocity component per axis"))
    if _gal_wall(s)
        for i in 1:N
            v[i][_gal_wall_indices(d,i)] .= 0
        end
    end
    h = first(_gal_bed(s,t))
    if _gal_serre(o.k) && !o.linearized
        Hq,_ = _gal_coefficients(d,h+a,o.γ)
        v = _gal_q(d,Hq,o.γ,v,_gal_wall(s))
    elseif o.k == :sv && minimum(h+a) < 0
        _gal_limit!(d,a,h)
    end
    o.k == :sv && d isa DiscontinuousGalerkin && (v = ((h+a).*only(v),))
    state = N == 1 ? (;η=a,q=v[1]) : (;η=a,q=v[1],r=v[2])
    return _gal_memory(s,state,t)
end

function velocity(s::_GalerkinSolver{N},w; t=_gal_time(w)) where {N}
    d,o = s.disc,s.options
    _gal_scalar(o.k) && throw(ArgumentError("the one-way nodal state holds only elevation"))
    v = _gal_vectors(w)
    if o.k == :sv && d isa DiscontinuousGalerkin
        v = (_gal_wet_velocity(w.q,first(_gal_bed(s,t))+w.η),)
    end
    if _gal_serre(o.k) && !o.linearized
        Hq,_ = _gal_coefficients(d,first(_gal_bed(s,t))+w.η,o.γ)
        v = first(_gal_u(s,Hq,v))
    end
    fields = map(u -> reshape(copy(u),d.ops.shape),v)
    return N == 1 ? only(fields) : fields
end

# Differentiate ½(Bq)' A⁻¹(Bq) at fixed q. Differentiation of A⁻¹
# contributes the negative kinetic terms, including the divergence term.
function _gal_serre_rate!(r,s,w,h,g)
    d,o = s.disc,s.options
    (; B,W) = d.ops
    Q = o.Q
    H,_ = _gal_coefficients(d,h+w.η,o.γ)
    q = _gal_vectors(w)
    u,div = _gal_u(s,H,q)
    fields = map(v -> B*v,u)
    a = B*w.η
    φ = @. g*a - (3o.γ/2)*H^2*div^2
    for i in eachindex(q)
        v = fields[i]
        φ .+= v .* (B*q[i] .- v/2)
    end
    P = B'*(W .* φ)
    if !iszero(o.δ)
        for G in _gal_gradients(d)
            slope = G*w.η
            P .+= (g*o.δ) .* (B'*(W .* H .* slope.^2) + G'*(W .* H.^2 .* slope))
        end
    end
    potential = _gal_mass(d,P)
    isnothing(o.electric) || (potential .+= o.electric*w.η)
    fill!(r.η,0)
    for (i,z) in enumerate(_gal_vectors(r))
        flux = _gal_mass(d,B'*(W .* H .* fields[i]))
        # The weak divergence enforces zero normal transport at a
        # wall. At open ends retain the physical boundary flux.
        divergence = _gal_wall(s) ? Q[i]'*flux : -(Q[i]*flux)
        r.η .+= _gal_mass(d,divergence)
        z .= -_gal_mass(d,Q[i]*potential)
    end
end

function _gal_oneway!(r,s,w,g)
    d,o = s.disc,s.options
    a,c,μ = w.η,sqrt(g*o.h),o.h^2/6
    Q = first(d.ops.Q)
    b = Q*a
    if !o.linearized
        # Symmetric two-point flux for the quadratic term. The two
        # contractions cancel under the discrete inner product.
        b .+= (Q*(a.^2) + a .* b)/(2o.h)
    end
    if o.k == :bbm
        rhs = -c*b
        _gal_bbm_boundary!(rhs,r,w,s,c,μ)
        r.η .= _gal_elliptic(d,one.(d.ops.W),μ,rhs).u
    else
        r.η .= -c .* (_gal_mass(d,b) + μ*_gal_third(d,a))
    end
end
_gal_third(d,a) = _gal_derivative(d,_gal_derivative(d,_gal_derivative(d,a)))

function _gal_boussinesq!(r,s,w,h,g)
    d,o = s.disc,s.options
    a,b,c,e = o.form
    if o.k == :rsv && allequal(h) && first(h) == o.h
        # At constant depth the two equal regularizations cancel.
        a,b,c,e = 0,0,0,0
    elseif _gal_serre(o.k)
        a,b,c,e = 0,0,-o.δ,o.γ
    elseif o.k in (:wave,:sv)
        a,b,c,e = 0,0,0,0
    end
    η = w.η
    v = _gal_vectors(w)
    μ = o.h^2
    K = (iszero(a) && iszero(c)) ? nothing : _gal_stiff(d,one(eltype(η)))
    pressure = g*η
    iszero(c) || (pressure .-= (g*c*μ).*_gal_mass(d,K*η))
    isnothing(o.electric) || (pressure .+= o.electric*η)
    o.linearized || (pressure .+= sum(x -> x.^2,v)/2)
    mass = zero(η)
    for (i,z) in enumerate(_gal_vectors(r))
        flux = h .* v[i]
        o.linearized || (flux .+= η .* v[i])
        iszero(a) || (flux .-= (a*μ*o.h).*_gal_mass(d,K*v[i]))
        mass .-= o.Q[i]*flux
        rhs = -(o.Q[i]*pressure)
        _gal_water_boundary!(mass,rhs,r,w,s,i,g)
        z .= iszero(e) ? _gal_mass(d,rhs) :
            _gal_elliptic(d,one.(d.ops.W),e*μ,rhs,_gal_wall(s) ? i : nothing).u
    end
    r.η .= iszero(b) ? _gal_mass(d,mass) : _gal_elliptic(d,one.(d.ops.W),b*μ,mass).u
end

function _gal_sk!(r,s,w,h,g)
    # Equations (34a,b) of Lampert and Ranocha in primitive variables.
    d,o = s.disc,s.options
    a,b,c = o.sk
    D(x) = _gal_derivative(d,x)
    v,η = w.q,w.η
    H = h+η
    α = @. a*sqrt(g*h)*h^2
    β = @. b*h^3
    γ = @. c*sqrt(g*h)*h^3
    y = α .* D(D(η))
    r.η .= D(y-H.*v)
    dv = D(v)
    f = -(D(H.*v.^2)+H.*v.*dv-v.*D(H.*v))/2 - g.*H.*D(η)
    f .+= (D(v.*y)-v.*D(y)+y.*dv+D(D(γ.*dv))+D(γ.*D(dv)))/2
    if iszero(b)
        r.q .= f ./ H
    else
        Q = only(d.ops.Q)
        D1 = _gal_mass(d,Matrix(Q))
        A = _gal_weight(d,d.ops.B*H) + _gal_sym(D1'*_gal_weight(d,d.ops.B*β)*D1)
        r.q .= _gal_solve(A,d.M*f)
    end
end

function _gal_rhs!(r,s,w,t)
    o = s.options
    k = o.k
    h,dh = _gal_bed(s,t)
    g = _gal_gravity(s,t)
    if _gal_scalar(k)
        _gal_oneway!(r,s,w,g)
    elseif k == :svard_kalisch
        _gal_sk!(r,s,w,h,g)
    elseif k == :sv && _dg_front!(r,s.disc,w,h,g,s)
        nothing
    elseif _gal_serre(k) && !o.linearized
        _gal_serre_rate!(r,s,w,h,g)
    else
        _gal_boussinesq!(r,s,w,h,g)
    end
    r.η .-= dh
    _gal_apply!(r,s,w,t)
    hasproperty(r,:clock) && (r.clock[1] = one(eltype(w.η)))
    return r
end
_dg_front!(r,d::ContinuousGalerkin,w,h,g,s) = false
_gal_limit!(d::ContinuousGalerkin,a,h) = throw(DomainError(minimum(a+h),"negative initial water depth"))

function energy(s::_GalerkinSolver,w; t=_gal_time(w))
    d,o = s.disc,s.options
    (; B,W) = d.ops
    a = w.η
    if _gal_scalar(o.k)
        b = d.M*a
        if o.k == :bbm && d isa DiscontinuousGalerkin && d.variant == :hdg
            b = _hdg_action(d,one.(W),o.h^2/6,a)
        elseif o.k == :bbm
            κ = o.h^2/6
            b += κ*(_gal_stiff(d,1)*a)
        end
        return dot(a,b)/2
    end
    h = first(_gal_bed(s,t))
    g = _gal_gravity(s,t)
    H = o.linearized ? h : h+a
    v = _gal_vectors(w)
    E = g*dot(a,d.M*a)
    isnothing(o.electric) || (E += dot(a,d.M*(o.electric*a)))
    if _gal_serre(o.k) && !o.linearized
        Hq = B*H
        u,_ = _gal_u(s,Hq,v)
        E += sum(i -> dot(B*v[i],W .* Hq .* (B*u[i])),eachindex(v))
        E += g*o.δ*sum(G -> dot(W,(Hq .* (G*a)).^2),_gal_gradients(d))
    else
        o.k == :sv && d isa DiscontinuousGalerkin && (v = (_gal_wet_velocity(w.q,H),))
        E += sum(x -> dot(W,(B*H) .* (B*x).^2),v)
        if _gal_serre(o.k)
            K = _gal_stiff(d,1)
            E += o.γ*o.h^3*sum(x -> dot(x,K*x),v) + g*o.δ*o.h^2*dot(a,K*a)
        elseif o.k == :svard_kalisch
            E += dot(W .* (B*(o.sk[2] .* h.^3)),(B*_gal_derivative(d,w.q)).^2)
        elseif o.k == :boussinesq
            A,_,C,_ = o.form
            K = _gal_stiff(d,1)
            E -= A*o.h^3*sum(x -> dot(x,K*x),v) + g*C*o.h^2*dot(a,K*a)
        end
    end
    return E/2
end
excess_volume(s::_GalerkinSolver,w) = sum(s.disc.M*w.η)
volume(s::_GalerkinSolver,w; t=_gal_time(w)) = sum(s.disc.M*(first(_gal_bed(s,t))+w.η))
conserved_quantities(s::_GalerkinSolver,w; t=_gal_time(w)) = (; volume=volume(s,w;t),energy=energy(s,w;t))

# Freeze the linear gravity-wave part in the implicit stages. Keep the
# depth corrections, open-boundary terms and forcing explicit. Building
# blocks here also avoids a dense Jacobian of the nonlinear rate.
function _gal_implicit(s)
    d,o = s.disc,s.options
    n = size(d.M,1)
    m = _gal_scalar(o.k) ? 1 : 1+length(d.n_elements)
    T = eltype(d.M)
    M = d.M
    K = _gal_stiff(d,1)
    L = zeros(T,m*n,m*n)
    if m == 1
        μ = o.h^2/6
        D = _gal_mass(d,Matrix(first(d.ops.Q)))
        c = sqrt(o.g*o.h)
        L .= o.k == :kdv ? -c*(D + μ*D^3) :
             _gal_solve(M+μ*K, -c*Matrix(first(d.ops.Q)))
    else
        a,b,c,e = o.k == :boussinesq ? o.form :
            _gal_serre(o.k) ? (0,0,-o.δ,o.γ) : (0,0,0,0)
        μ = o.h^2
        for (i,Q) in enumerate(o.Q)
            j = i*n+1:(i+1)*n
            D = _gal_mass(d,Matrix(K))
            L[1:n,j] = _gal_solve(M+(b*μ)*K,-o.h*(Q*(I-(a*μ)*D)))
            L[j,1:n] = _gal_solve(M+(e*μ)*K,-o.g*(Q*(I-(c*μ)*D)))
        end
    end
    function unpack!(y,v)
        for i in 1:m
            copyto!(y[i],1,v,(i-1)*n+1,n)
        end
        return y
    end
    pack(x) = vcat(ntuple(i -> x[i],m)...)
    function apply!(y,x)
        foreach(v -> fill!(v,0),y)
        unpack!(y,L*pack(x))
    end
    cache = Ref{Any}(nothing)
    function solve!(y,x,α)
        if isnothing(cache[]) || cache[][1] != α
            cache[] = (α,lu(I-α*L))
        end
        foreach(copyto!,y,x)
        unpack!(y,cache[][2]\pack(x))
    end
    return WaveTimeSteppers.OperatorLinear(apply!,solve!)
end

function _gal_problem(s,w,method)
    o = s.options
    if method isa WaveTimeSteppers.Relaxation
        o.k == :boussinesq && o.form[2] != o.form[4] &&
            throw(ArgumentError("choose equal time regularizations for Boussinesq relaxation"))
        isempty(o.fs) && s.disc.periodic || throw(ArgumentError("relaxation requires an unforced periodic system"))
    end
    energy_of = x -> energy(s,x)
    base = method isa WaveTimeSteppers.Relaxation ? method.method : method
    if base isa WaveTimeSteppers.IMEXMethod
        L = _gal_implicit(s)
        tmp = map(similar,w)
        function explicit!(r,x,t)
            _gal_rhs!(r,s,x,t)
            WaveTimeSteppers.apply_linear!(tmp,L,x)
            foreach((a,b) -> (a .-= b),r,tmp)
            return r
        end
        return SemilinearProblem(explicit!,L;energy=energy_of)
    end
    return SemilinearProblem((r,x,t) -> _gal_rhs!(r,s,x,t);energy=energy_of)
end

function TimeStepper(s::_GalerkinSolver,w;method=s.options.method,start_time=_gal_time(w),kwargs...)
    stepper = TimeStepper(_gal_problem(s,w,method),w;method,start_time,kwargs...)
    hasproperty(w,:clock) && (w.clock[1] = start_time)
    return stepper
end
function evolve!(w,s::_GalerkinSolver,t::Union{Real,Tuple{Real,Real}};method=s.options.method,kwargs...)
    problem = _gal_problem(s,w,method)
    hasproperty(w,:clock) || return evolve!(w,problem,t;method,kwargs...)
    t isa Tuple && haskey(kwargs,:start_time) &&
        throw(ArgumentError("specify the start time only once"))
    start = t isa Tuple ? first(t) : get(kwargs,:start_time,_gal_time(w))
    _bc_finite(start) || throw(ArgumentError("give a finite start time"))
    w.clock[1] = start
    result = t isa Tuple ? evolve!(w,problem,t;method,kwargs...) :
        evolve!(w,problem,t;method,start_time=start,kwargs...)
    w.clock[1] = result.time
    return result
end

# Recover the moment of the first polynomial missing from the element.
# For a monomial of degree p+1 the interpolation remainder on [-1,1]
# is its leading coefficient times l = ∏(x-xᵢ). The column b integrates
# the derivative of l against the test functions. The row a estimates
# the coefficient by a difference of order p+1 on the vertices.
# Subtracting the transpose preserves skew symmetry. Its action on a
# smooth field is higher order since b annihilates degrees below p.
function _gal_recovery(p,T)
    x,_,D,V,w = _element_rule(p,T,false)
    b = V'*(w .* ((p+1)*(V*x).^p - V*(D*x.^(p+1))))
    a = [T((-1)^(p+1-j)*binomial(p+1,j)) for j in 0:p+1]
    for j in 1:p+1
        a ./= 2j
    end
    return b,a
end
function _gal_recover_axis(axis,p)
    T = eltype(axis.Q)
    b,a = _gal_recovery(p,T)
    n = size(axis.ids,2)
    m = size(axis.Q,1)
    S = spzeros(T,m,m)
    for e in 1:n, j in eachindex(a), i in eachindex(b)
        k = mod1(e+j-1-p÷2,n)
        S[axis.ids[i,e],axis.ids[1,k]] += b[i]*a[j]
    end
    return axis.Q+(S-S')
end
function _gal_transport(d::_Galerkin{N},k) where {N}
    if d isa ContinuousGalerkin && d.periodic && d.order > 1 && _gal_serre(k)
        return ntuple(i -> _gal_tensor(ntuple(j -> i==j ?
            _gal_recover_axis(d.ops.axes1[j],d.order) : d.ops.axes1[j].M,N)),N)
    end
    return d.ops.Q
end
