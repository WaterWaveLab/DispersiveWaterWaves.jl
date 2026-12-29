# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export CompactFD, CompactFDSolver, SBPSATFD, SBPSATSolver, sbp_operators

# Store the two one-dimensional operators once per direction. No tensor
# matrix is needed when applying a derivative along a row or a column.
"""
    CompactFD(N; order=4, periodic=true, bounds=(0,1), T=nothing)

Construct the fourth- or sixth-order compact differences of
[Lele (1992)](@cite:Lele1992), equations (2.1) and (2.2).
Periodic grids omit the right endpoint. Each bounded line includes both
ends and uses closures of the requested order. For a rectangle supply two
counts and either one common interval or a pair of intervals. Use `dim=2`
in `differentiate!` to differentiate in the second direction.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = CompactFD(17; periodic=false, order=6); x = spatial_nodes(d);

julia> differentiate!(similar(x), d, x.^3) ≈ 3x.^2
true
```
"""
struct CompactFD{D,T<:AbstractFloat,L} <: AbstractDiscretization
    order::Int
    periodic::Bool
    bounds::NTuple{D,Tuple{T,T}}
    nodes::NTuple{D,Vector{T}}
    lines::L
    function CompactFD(order,periodic,bounds,nodes::Tuple{Vector{T},Vararg{Vector{T}}},lines) where {T}
        new{length(nodes),T,typeof(lines)}(order,periodic,bounds,nodes,lines)
    end
end

"""
    SBPSATFD(N; order=2, periodic=true, bounds=(0,1), T=nothing)

Construct diagonal-norm differences on a line or tensor rectangle.
The interior accuracy is two, four or six. On closed intervals the endpoint
accuracy is half the interior order, as in [Gustafsson et al. (2013)](@cite:Gustafsson2013),
Section 11.4 and Appendix D. The derivative `order` in `differentiate!`
selects a first or second derivative independently of this accuracy.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = SBPSATFD((16,20); order=4, T=Float32);

julia> length.(spatial_nodes(d))
(16, 20)
```
"""
struct SBPSATFD{D,T<:AbstractFloat,L} <: AbstractDiscretization
    order::Int
    periodic::Bool
    bounds::NTuple{D,Tuple{T,T}}
    nodes::NTuple{D,Vector{T}}
    lines::L
    function SBPSATFD(order,periodic,bounds,nodes::Tuple{Vector{T},Vararg{Vector{T}}},lines) where {T}
        new{length(nodes),T,typeof(lines)}(order,periodic,bounds,nodes,lines)
    end
end

const _NodalFD = Union{CompactFD,SBPSATFD}
spatial_nodes(d::_NodalFD, dom=nothing) = length(d.nodes) == 1 ? copy(only(d.nodes)) : map(copy,d.nodes)

function _fd_grid(make_line, N, order, periodic, bounds, T, least)
    periodic isa Bool || throw(ArgumentError("give periodic as true or false"))
    N isa Union{Integer,Tuple{Integer,Integer}} || throw(ArgumentError("give one or two node counts"))
    ns = N isa Integer ? (N,) : N
    ranges = bounds isa Tuple{Real,Real} ? map(_ -> bounds,ns) : bounds
    ranges isa Tuple && length(ranges) == length(ns) && all(b -> b isa Tuple{Real,Real},ranges) ||
        throw(ArgumentError("give a pair of endpoints for each coordinate"))
    F = _grid_type(T,Iterators.flatten(ranges)...)
    boxes = map(b -> _grid_interval(F,b),ranges)
    counts = map(n -> _grid_count(n,least),ns)
    steps = map((b,n) -> (b[2]-b[1])/(n-!periodic), boxes, counts)
    nodes = map(boxes,counts,steps) do b,n,h
        x = F[b[1]+j*h for j in 0:n-1]
        periodic || (x[end] = b[2])
        all(>(zero(F)),diff(x)) && (!periodic || last(x) < b[2]) ||
            throw(ArgumentError("increase precision to resolve the grid"))
        x
    end
    lines = map((n,h) -> make_line(n,h,order,periodic),counts,steps)
    return boxes,nodes,lines
end

function CompactFD(N; order=4, periodic=true, bounds=(0,1), T=nothing)
    order isa Integer && order in (4,6) || throw(ArgumentError("choose compact accuracy 4 or 6"))
    least = periodic === true ? order-1 : order+2
    return CompactFD(Int(order),periodic,_fd_grid(_compact_line,N,Int(order),periodic,bounds,T,least)...)
end

function SBPSATFD(N; order=2, periodic=true, bounds=(0,1), T=nothing)
    order isa Integer && order in (2,4,6) || throw(ArgumentError("choose SBP accuracy 2, 4 or 6"))
    least = periodic === true ? order+1 : max(3,2order)
    return SBPSATFD(Int(order),periodic,_fd_grid(_sbp_line,N,Int(order),periodic,bounds,T,least)...)
end

function _compact_line(n,h,accuracy,periodic)
    return ntuple(r -> _pade_pair(n,h,accuracy,periodic,r),2)
end

# At a boundary match moments through degree accuracy+r-1. The fourth
# order first derivative uses the shorter implicit formula (4.1.4).
# For the other rows extend the one-sided Taylor construction in Section 4
# to full order. Solve the small integer moment systems before rounding.
function _end_stencil(accuracy,r,offset)
    if accuracy == 4 && r == 1
        return 3, [-17//6,3//2,3//2,-1//6]
    end
    m = accuracy+r
    V = Rational{Int}[(j-offset)^k for k in 0:m-1, j in 0:m-1]
    b = zeros(Rational{Int},m)
    b[1+r] = factorial(r)
    return 0, V\b
end

function _pade_coefficients(accuracy,r)
    if r == 1
        accuracy == 4 ? (1//4,3//2,0) : (1//3,14//9,1//9)
    else
        accuracy == 4 ? (1//10,6//5,0) : (2//11,12//11,3//11)
    end
end

function _pade_pair(n,h::T,accuracy,periodic,r) where {T}
    α,a,b = _pade_coefficients(accuracy,r)
    α = T(α)
    side = fill(α,n-1)
    L = Tridiagonal(copy(side),ones(T,n),side)
    rows,cols,vals = Int[],Int[],T[]
    function entry(i,j,value)
        push!(rows,i); push!(cols,j); push!(vals,T(value)/h^r)
    end
    radius = accuracy == 4 ? 1 : 2
    for i in 1:n
        offset = min(i-1,n-i)
        if !periodic && offset < radius
            coupling, stencil = _end_stencil(accuracy,r,offset)
            i > 1 && (L.dl[i-1] = T(coupling))
            i < n && (L.du[i] = T(coupling))
            for (k,v) in enumerate(stencil)
                i <= radius ? entry(i,k,v) : entry(i,n+1-k,(-1)^r*v)
            end
        else
            for k in 1:radius
                c = (k == 1 ? a : b) / (r == 1 ? 2k : k^2)
                entry(i,mod1(i+k,n),c)
                entry(i,mod1(i-k,n),(-1)^r*c)
                r == 2 && entry(i,i,-2c)
            end
        end
    end
    A = sparse(L)
    if periodic
        A[1,n] = A[n,1] = α
        # A = L + α vvᵀ with v = e₁ + eₙ. Only one ordinary tridiagonal
        # substitution and a vector correction remain per periodic line.
        L.d[1] -= α
        L.d[n] -= α
    end
    factor = lu(L)
    correction = if periodic
        z = zeros(T,n)
        z[1] = z[n] = α
        ldiv!(factor,z)
        z ./ (1+z[1]+z[n])
    end
    return (; A,B=sparse(rows,cols,vals,n,n),factor,correction)
end

function _compact_apply!(dst,pair,src)
    y = pair.B*src
    ldiv!(pair.factor,y)
    if !isnothing(pair.correction)
        c = y[1]+y[end]
        y .-= c .* pair.correction
    end
    return copyto!(dst,y)
end

# Upper triangles of P D₁ and h P D₂ with the endpoint flux removed.
# These are Appendix D, pp. 489 to 491, after multiplying the printed
# rows by the norm. The other triangle follows from the SBP identity.
function _sbp_data(p)
    if p == 2
        return (weights=(1//2,), q=(), k=(), first=(1//2,), second=(1//1,),
                trace=(-3//2,2//1,-1//2))
    elseif p == 4
        return (weights=(17,59,43,49).//48,
                q=(59,-8,-3,59,0,59).//96, k=(59,-4,-1,59,0,59).//48,
                first=(2//3,-1//12), second=(4//3,-1//12),
                trace=(-11//6,3//1,-3//2,1//3))
    end
    return (weights=(13649,60065,27110,53590,39385,43801).//43200,
            q=(312027,60886,-199866,101178,-15025,
               -3110,606870,-365055,73322,-223100,412870,-131994,
               124410,50854,342523).//518400,
            k=(759279,-209564,137206,-84636,21035,
               1346030,-745380,432755,-98564,2258300,-939380,182454,
               1601070,-219596,820271).//518400,
            first=(3//4,-3//20,1//60), second=(3//2,-3//20,1//90),
            trace=(-25//12,4//1,-3//1,4//3,-1//4))
end

# Off-diagonal stiffness entries grow as 1/h. Independent divisions by
# the two norm weights can leave a skew part of order eps/h. Round each
# pair to a common representable flux before storing the two derivatives.
function _paired_flux(a::T,b,c) where {T}
    u,v = c/a,c/b
    err = abs(a*u-b*v)
    iszero(err) && return u,v
    for k in 0:64, sign in (-1,1)
        z = c + sign*k*(eps(T)/2)*c
        x,y = z/a,z/b
        x += (z-a*x)/a
        y += (z-b*y)/b
        e = abs(a*x-b*y)
        if e < err
            u,v,err = x,y,e
            iszero(err) && break
        end
    end
    return u,v
end

function _sbp_line(n,h::T,p,periodic) where {T}
    data = _sbp_data(p)
    m = periodic ? 0 : length(data.weights)
    weights = fill(h,n)
    rows,cols,q,k = Int[],Int[],T[],T[]
    function edge(i,j,qij,kij)
        push!(rows,i); push!(cols,j)
        push!(q,T(qij)); push!(k,T(kij)/h)
    end
    t = 0
    for i in 1:m
        weights[i] = weights[n+1-i] = h*T(data.weights[i])
        for j in i+1:m
            t += 1
            edge(i,j,data.q[t],data.k[t])
            edge(n+1-j,n+1-i,data.q[t],data.k[t])
        end
    end
    for r in 1:p÷2, i in 1:(periodic ? n : n-r)
        j = mod1(i+r,n)
        (j <= m || i > n-m) && continue
        edge(i,j,data.first[r],data.second[r])
    end
    Q = sparse(rows,cols,q,n,n)
    K = sparse(rows,cols,k,n,n)
    Q = Q - transpose(Q)
    K = K + transpose(K)
    K -= spdiagm(K*ones(T,n))
    flux = spzeros(T,n,n)
    if !periodic
        Q[1,1],Q[n,n] = -one(T)/2,one(T)/2
        for (j,v) in enumerate(data.trace)
            flux[1,j] = flux[n,n+1-j] = -T(v)/h
        end
    end
    P = Diagonal(weights)
    D1 = dropzeros!(inv(P)*Q)
    D2 = dropzeros!(inv(P)*K)
    if !periodic
        for t in eachindex(k)
            i,j = rows[t],cols[t]
            weights[i] == weights[j] && continue
            D2[i,j],D2[j,i] = _paired_flux(weights[i],weights[j],k[t])
        end
        dropzeros!(D2)
    end
    strong = periodic ? D2 : D2 + inv(P)*flux
    return (; P,D1,D2,strong,h)
end

function _tensor_lift(A,dim,ns)
    length(ns) == 1 && return A
    B = spdiagm(ones(eltype(A),ns[3-dim]))
    return dim == 1 ? kron(B,A) : kron(A,B)
end

"""
    sbp_operators(disc)

Return `(; P,D1,D2)` with diagonal quadrature, first derivative and
the second derivative with homogeneous Neumann flux. The matrix `P*D2`
is symmetric negative semidefinite. For the strong second derivative,
`differentiate!` restores the signed boundary flux of
[Gustafsson et al. (2013)](@cite:Gustafsson2013), equation (11.4.20).
On rectangles each derivative is a pair of operators acting on `vec(u)`,
and `P` is the product norm.

```jldoctest
julia> using DispersiveWaterWaves, LinearAlgebra

julia> P, D, D2 = sbp_operators(SBPSATFD(16; order=4));

julia> iszero(P*D + D'*P) && maximum(abs, D2*ones(16)) < 1e-11
true
```
"""
function sbp_operators(d::SBPSATFD{1})
    l = only(d.lines)
    return (; P=l.P,D1=l.D1,D2=l.D2)
end

function sbp_operators(d::SBPSATFD{2})
    x,y = d.lines
    ns = length.(d.nodes)
    return (; P=Diagonal(kron(y.P.diag,x.P.diag)),
            D1=ntuple(i -> _tensor_lift(d.lines[i].D1,i,ns),2),
            D2=ntuple(i -> _tensor_lift(d.lines[i].D2,i,ns),2))
end

"""
    differentiate!(du, disc::Union{CompactFD,SBPSATFD}, u; order=1, dim=1)

Apply a first or second derivative along a grid axis, allowing `du === u`.
The compact scheme solves the tridiagonal equations of
[Lele (1992)](@cite:Lele1992). The SBP scheme returns the strong
derivative before any boundary penalty. Use `sbp_operators` for the
homogeneous Neumann second derivative.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = CompactFD((12,16); periodic=false); x,y = spatial_nodes(d);

julia> v = x*(y.^2)';

julia> differentiate!(v,d,v;dim=2) ≈ 2x*y'
true
```
"""
function differentiate!(du,d::_NodalFD,u; order=1,dim=1)
    order isa Integer && !(order isa Bool) && order in (1,2) ||
        throw(ArgumentError("choose derivative order 1 or 2"))
    dim isa Integer && !(dim isa Bool) && dim in eachindex(d.nodes) ||
        throw(ArgumentError("choose a coordinate of this grid"))
    size(du) == size(u) == length.(d.nodes) || throw(DimensionMismatch("give arrays of the grid shape"))
    L = d.lines[dim]
    src = Base.mightalias(du,u) ? copy(u) : u
    apply!(v,w) = d isa CompactFD ? _compact_apply!(v,L[order],w) :
                                    mul!(v,order == 1 ? L.D1 : L.strong,w)
    if ndims(u) == 1
        apply!(du,src)
    else
        for i in axes(u,3-dim)
            apply!(selectdim(du,3-dim,i),selectdim(src,3-dim,i))
        end
    end
    return du
end

function _fd_samples(d, H, name)
    length(d.nodes) == 1 && return _nodal_samples(only(d.nodes),H,name)
    x,y = d.nodes
    T = eltype(x)
    v = if H isa Real
        fill(T(H),length(x),length(y))
    elseif H isa AbstractMatrix
        size(H) == (length(x),length(y)) || throw(DimensionMismatch("give $name on the entire rectangle"))
        T.(H)
    elseif applicable(H,first(x),first(y))
        T[H(a,b) for a in x, b in y]
    else
        throw(ArgumentError("give $name as a scalar, matrix or function of two coordinates"))
    end
    all(isfinite,v) || throw(ArgumentError("give finite values for $name"))
    return v
end

function _fd_faces(ns)
    faces = zeros(Int,ns)
    for i in eachindex(ns)
        selectdim(faces,i,1) .= i
        selectdim(faces,i,ns[i]) .= i
    end
    return vec(faces)
end

# Keep both Padé denominators. Auxiliary unknowns are the first and
# second derivatives in each direction. Eliminating them symbolically
# would turn a local stencil into a dense differentiation matrix.
function _fd_elliptic(d::CompactFD{D,T},h,γ,b,bc) where {D,T}
    ns, n = size(h),length(h)
    H = vec(h)
    faces = d.periodic ? zeros(Int,n) : _fd_faces(ns)
    mask = T.(faces .== 0)
    b .*= mask
    top = [spdiagm(mask.*H .+ (bc === :dirichlet ? 1 .- mask : zero(mask)))]
    blocks = typeof(first(top))[]
    Z = spzeros(T,n,n)
    for i in 1:D
        slope = vec(differentiate!(similar(h),d,h; dim=i))
        push!(top,spdiagm(-3γ .* mask .* H.^2 .* slope .+
                          (bc === :neumann ? T.(faces .== i) : zero(mask))))
        push!(top,spdiagm(-γ .* mask .* H.^3))
        for j in 1:2
            op = d.lines[i][j]
            row = fill(Z,2D+1)
            row[1] = -_tensor_lift(op.B,i,ns)
            row[2i+j-1] = _tensor_lift(op.A,i,ns)
            push!(blocks,hcat(row...))
        end
    end
    A = dropzeros!(vcat(hcat(top...),blocks...))
    return A,[b; zeros(T,2D*n)]
end

function _fd_elliptic(d::SBPSATFD,h,γ,b,bc)
    ns, n, T = size(h), length(h), eltype(h)
    P,D1,D2 = sbp_operators(d)
    A = spdiagm(P.diag .* vec(h))
    if all(==(first(h)),h)
        for D in (ndims(h) == 1 ? (D2,) : D2)
            A -= (γ*first(h)^3)*(P*D)
        end
    else
        K = spdiagm(γ .* P.diag .* vec(h).^3)
        for D in (ndims(h) == 1 ? (D1,) : D1)
            A += D'*K*D
        end
    end
    b .*= P.diag
    if bc === :dirichlet
        mask = T.(_fd_faces(ns) .== 0)
        R = spdiagm(mask)
        A = R*A*R + spdiagm(1 .- mask)
        b .*= mask
    end
    return dropzeros!(A), b
end

# SuiteSparse provides the double precision factorisation. For other
# scalar types, interleave all fields at each node and eliminate with
# partial pivoting. Only active nonzeros and the upper factor are kept.
# This also keeps the periodic corner entries out of a dense band.
_fd_linear(A,f::Vector{Float64},n) = A\f

function _fd_linear(A,f::Vector{T},n) where {T}
    m = length(f)
    rows = [Dict{Int,T}() for _ in 1:m]
    active = [Set{Int}() for _ in 1:m]
    ir,jc,vals = findnz(A)
    for k in eachindex(vals)
        i,j = ir[k],jc[k]
        rows[i][j] = vals[k]
        push!(active[j],i)
    end
    # The first and second derivative rows scale as 1/h and 1/h².
    # Equilibrate before comparing pivots with the physical balance.
    for (i,row) in enumerate(rows)
        scale = maximum(abs,values(row))
        f[i] /= scale
        for k in keys(row)
            row[k] /= scale
        end
    end
    order = vec(permutedims(reshape(1:m,n,:)))
    pivots = zeros(Int,m)
    for j in order
        candidates = active[j]
        isempty(candidates) && throw(ArgumentError("singular finite difference system"))
        pivot = first(candidates)
        for i in candidates
            a,b = abs(rows[i][j]),abs(rows[pivot][j])
            (a > b || (a == b && i < pivot)) && (pivot = i)
        end
        pivots[j] = pivot
        row = rows[pivot]
        scale = pop!(row,j)
        delete!(candidates,pivot)
        f[pivot] /= scale
        for k in keys(row)
            delete!(active[k],pivot)
            row[k] /= scale
        end
        for i in candidates
            a = pop!(rows[i],j)
            f[i] -= a*f[pivot]
            for (k,b) in row
                v = get(rows[i],k,zero(T)) - a*b
                if iszero(v)
                    delete!(rows[i],k)
                    delete!(active[k],i)
                else
                    rows[i][k] = v
                    push!(active[k],i)
                end
            end
        end
        empty!(candidates)
    end
    x = similar(f)
    for j in Iterators.reverse(order)
        i = pivots[j]
        y = f[i]
        for (k,v) in rows[i]
            y -= v*x[k]
        end
        x[j] = y
    end
    return x
end

"""
    elliptic_solve!(u, disc::Union{CompactFD,SBPSATFD}, H, γ, rhs; bc)

Solve `H u − div(γ H³ grad u) = rhs` for nonnegative constant `γ` and
positive depth. Supply scalar, sampled or functional data. The default
is periodic on a periodic grid and homogeneous Neumann otherwise. Use
`:dirichlet` for zero values. At zero dispersion the solve is pointwise.
The compact system retains the auxiliary derivatives of
[Lele (1992)](@cite:Lele1992). The variable-depth SBP stiffness uses
the weighted derivative product of [Ranocha and Ricchiuto (2025)](@cite:Ranocha2025a),
equation (77).

```jldoctest
julia> using DispersiveWaterWaves

julia> d = SBPSATFD(17;order=4); x = spatial_nodes(d);

julia> elliptic_solve!(similar(x),d,2,1//3,4) ≈ fill(2.0,17)
true
```
"""
function elliptic_solve!(u,d::_NodalFD,H,γ,rhs; bc=d.periodic ? :periodic : :neumann)
    bc = _cheb_bc(bc)
    d.periodic == (bc === :periodic) || throw(ArgumentError("the grid and the boundary conditions disagree"))
    size(u) == length.(d.nodes) || throw(DimensionMismatch("give an output of the grid shape"))
    h = _fd_samples(d,H,"depth")
    b = vec(_fd_samples(d,rhs,"load"))
    T = eltype(h)
    _check_depth(h,γ)
    isfinite(T(γ)) || throw(ArgumentError("dispersion is too large"))
    if iszero(γ)
        copyto!(vec(u),b ./ vec(h))
    else
        # Remove the constant mode before taking differences. This
        # preserves a uniform velocity even over variable depth.
        offset = bc === :dirichlet ? zero(T) : first(b)/first(h)
        b .-= offset .* vec(h)
        A,f = _fd_elliptic(d,h,T(γ),b,bc)
        solution = _fd_linear(A,f,length(h))
        vec(u) .= view(solution,1:length(u)) .+ offset
    end
    return u
end

function _nodal_ops(d::Union{CompactFD{1,T},SBPSATFD{1,T}},bc) where {T}
    sbp = d isa SBPSATFD
    bc = something(bc,d.periodic ? :periodic : :wall)
    bc in (:wall,:dirichlet,:periodic,:characteristic) && (bc === :periodic) == d.periodic ||
        throw(ArgumentError("choose a boundary condition consistent with the grid"))
    n = length(only(d.nodes))
    if sbp
        l = only(d.lines)
        return (; D=Matrix(l.D1),D2=Matrix(l.strong),weights=copy(l.P.diag),bc,sbp,compact=false)
    end
    bc === :characteristic && throw(ArgumentError("use the SBP solver for characteristic data"))
    D = _nodal_derivative(d,T,n,1)
    D2 = _nodal_derivative(d,T,n,2)
    a,b = only(d.bounds)
    weights = fill((b-a)/(n-!d.periodic),n)
    if !d.periodic
        weights[1] /= 2
        weights[end] /= 2
    end
    return (; D,D2,weights,bc,sbp,compact=true)
end

"""
    CompactFDSolver(model, disc; bc=nothing, bathymetry=nothing, method=IMEXARS343())

Evolve one-dimensional waves with the compact derivatives of
[Lele (1992)](@cite:Lele1992). Use the model and state conventions of
`ChebyshevDispersiveSolver`. The keyword `bathymetry` gives positive still
depth. The classical Serre equations include bottom slopes following
[Ranocha and Ricchiuto (2025)](@cite:Ranocha2025a), Section 9.
For improved and regularised models the flat-bed dispersive terms use
local depth. For one-way models the coefficients are locally frozen.
These extensions assume a slowly varying bed.

```jldoctest
julia> using DispersiveWaterWaves

julia> s = CompactFDSolver(:bbm, CompactFD(24; bounds=(0,12)));

julia> w = coefficients(s, x -> sinpi(x/6)/100);

julia> evolve!(w,s,0.01; step=0.005);

julia> maximum(abs,w.η) < 0.011
true
```
"""
CompactFDSolver(p,d::CompactFD;kwargs...) = _nodal_solver(p,d;kwargs...)
CompactFDSolver(d::CompactFD;model=:sgn,kwargs...) = CompactFDSolver(model,d;kwargs...)

"""
    SBPSATSolver(model, disc; bc=nothing, bathymetry=nothing, inflow=(0,0),
                 method=IMEXARS343(), α_sk=0, β_sk=1//3, γ_sk=0)

Evolve one-dimensional waves using `coefficients` and `evolve!` as for
`ChebyshevDispersiveSolver`. Use `:wall` for zero velocity and surface
slope, `:dirichlet` for homogeneous data, or `:characteristic` to prescribe
incoming data in velocity units at the left and right ends as values or
functions of time. For the Serre, regularised and Svärd–Kalisch models,
the incoming combination is `H u/d ± F/√(gd)`. Here `F` is the variational
derivative of energy per unit density with respect to elevation, with the
second state component fixed. Its linear long-wave limit gives the
Boussinesq boundary prescription `u ± √(g/d) η`. The penalties follow
[Gustafsson et al. (2013)](@cite:Gustafsson2013), Section 11.4.

On periodic grids, the scalar split of [Ranocha et al. (2021)](@cite:Ranocha2021)
conserves a quadratic integral at constant depth. The model
`:svard_kalisch` uses the dimensionless parameters of
[Svärd and Kalisch (2025)](@cite:Svard2025a) and the split form of
[Lampert and Ranocha (2025)](@cite:Lampert2025a), equation (34).
The Serre and regularised models pair the two energy gradients under the
skew derivative. Use midpoint for a quadratic integral or relaxation
for the nonlinear energy. Roundoff and solve tolerances limit the accuracy.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers

julia> s = SBPSATSolver(:kdv, SBPSATFD(32; order=4, bounds=(0,16)));

julia> w = coefficients(s, x -> cospi(x/8)/10); e = energy(s,w);

julia> evolve!(w,s,0.02; step=0.01, method=ImplicitMidpoint());

julia> abs(energy(s,w)/e-1) < 1e-12
true
```
"""
SBPSATSolver(p,d::SBPSATFD;kwargs...) = _nodal_solver(p,d;kwargs...)
SBPSATSolver(d::SBPSATFD;model=:sgn,kwargs...) = SBPSATSolver(model,d;kwargs...)
