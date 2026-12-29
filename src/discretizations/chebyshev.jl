# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import FFTW
import LinearAlgebra: Diagonal, I, Tridiagonal, ldiv!
import SparseArrays: sparse, spdiagm, spzeros, dropzeros!, findnz
import WaveTimeSteppers as WTS

export ChebyshevUltraspherical, chebyshev_coefficients, chebyshev_values
export ultraspherical_diff, ultraspherical_convert, ultraspherical_multiply
export ultraspherical_elliptic_matrix, clenshaw_curtis_weights, ChebyshevDispersiveSolver

function _grid_count(n, least)
    n isa Integer && !(n isa Bool) && least <= n <= typemax(Int) ÷ 4 ||
        throw(ArgumentError("give at least $least nodes as an integer"))
    return Int(n)
end

function _grid_interval(T, bounds)
    bounds isa Tuple{Real,Real} || throw(ArgumentError("give the two endpoints as a pair"))
    a, b = T.(bounds)
    isfinite(b-a) && b > a || throw(ArgumentError("give finite, increasing endpoints"))
    return a, b
end

function _grid_type(T, values...)
    F = isnothing(T) ? float(promote_type(typeof.(values)...)) : T
    F isa DataType && isconcretetype(F) && F <: AbstractFloat ||
        throw(ArgumentError("choose a real floating-point type"))
    return F
end

"""
    ChebyshevUltraspherical(N; bounds=(-1,1), mapping=:bounded, scale=1, T=nothing)

Place `N` points from left to right on an interval or a rationally mapped
line. The bounded grid includes both endpoints. The maps `:semi_infinite`
and `:infinite` use interior roots and the positive length `scale`, as in
[Boyd (2001)](@cite:Boyd2001), equations (17.38) and (17.61).
The coordinates are in the length units of the supplied bounds or scale.

```jldoctest
julia> using DispersiveWaterWaves

julia> spatial_nodes(ChebyshevUltraspherical(3; bounds=(0,4)))
3-element Vector{Float64}:
 0.0
 2.0
 4.0
```
"""
struct ChebyshevUltraspherical{T<:AbstractFloat} <: AbstractDiscretization
    N::Int
    bounds::Tuple{T,T}
    mapping::Symbol
    scale::T
    x::Vector{T}
    metric::Vector{T}
end

function ChebyshevUltraspherical(N; bounds=(-1,1), mapping=:bounded, scale=1, T=nothing)
    n = _grid_count(N, 3)
    mapping in (:bounded, :semi_infinite, :infinite) ||
        throw(ArgumentError("choose :bounded, :semi_infinite or :infinite"))
    bounds isa Tuple{Real,Real} && scale isa Real || throw(ArgumentError("give real bounds and scale"))
    F = _grid_type(T, bounds..., scale)
    a, b = _grid_interval(F, bounds)
    L = F(scale)
    isfinite(L) && L > 0 || throw(ArgumentError("give a finite positive map length"))
    x, metric = Vector{F}(undef,n), Vector{F}(undef,n)
    for i in 1:n
        if mapping === :bounded
            t = F(i-1)/(n-1)
            x[i] = a + (b-a) * ((1 - cospi(t))/2)
            metric[i] = 2/(b-a)
        else
            t = F(2i-1)/(2n)
            if mapping === :semi_infinite
                x[i] = L * (sinpi(t/2)/cospi(t/2))^2
                metric[i] = 2cospi(t/2)^4 / L
            else
                x[i] = -L * cospi(t)/sinpi(t)
                metric[i] = sinpi(t)^3 / L
            end
        end
    end
    mapping === :bounded && (x[end] = b)
    all(isfinite,x) && all(>(zero(F)),diff(x)) && all(y -> isfinite(y) && y > 0,metric) ||
        throw(ArgumentError("the grid or its metric cannot be resolved at this precision"))
    return ChebyshevUltraspherical(n, (a,b), mapping, L, x, metric)
end

"""
    spatial_nodes(disc::ChebyshevUltraspherical, dom=nothing)

Return a copy of the physical coordinates. The grid fixes the endpoints
or map length independently of the model domain. The interior grids
of [Boyd (2001)](@cite:Boyd2001) never return infinite coordinates.

```jldoctest
julia> using DispersiveWaterWaves

julia> x = spatial_nodes(ChebyshevUltraspherical(32; mapping=:semi_infinite));

julia> all(isfinite,x) && minimum(x) > 0
true
```
"""
spatial_nodes(d::ChebyshevUltraspherical, dom=nothing) = copy(d.x)

function _line_data(d, v)
    v isa AbstractVector && length(v) == d.N ||
        throw(DimensionMismatch("give one sample at each of the $(d.N) nodes"))
    return v
end

# Use unprimed sums, including full constant and highest coefficients.
# Reversing the samples puts the positive cosine endpoint first.
function _cosine_transform(v::Vector{T}, lobatto, forward) where {T<:Union{Float32,Float64}}
    n = length(v)
    if forward
        c = FFTW.r2r(reverse(v), lobatto ? FFTW.REDFT00 : FFTW.REDFT10)
        c ./= n - lobatto
        c[1] /= 2
        lobatto && (c[end] /= 2)
        return c
    end
    c = v ./ 2
    c[1] = first(v)
    lobatto && (c[end] = last(v))
    return reverse!(FFTW.r2r(c, lobatto ? FFTW.REDFT00 : FFTW.REDFT01))
end

function _cosine_transform(v::Vector{T}, lobatto, forward) where {T}
    n = length(v)
    m = n - lobatto
    result = zeros(T,n)
    # Reduce the integer angles before division, also for extended precision.
    table = [cospi(T(j)/(2m)) for j in 0:4m-1]
    for i in 1:n
        t = 2(n-i) + !lobatto
        for k in 0:n-1
            a = table[1+mod(k*t,4m)]
            if forward
                result[k+1] += a * (lobatto && (i == 1 || i == n) ? v[i]/2 : v[i])
            else
                result[i] += a * v[k+1]
            end
        end
    end
    if forward
        result .*= T(2)/m
        result[1] /= 2
        lobatto && (result[end] /= 2)
    end
    return result
end

"""
    chebyshev_coefficients(disc, values)

Interpolate samples in ascending physical order. The first entry is the
constant coefficient, with no additional half weight at evaluation.
See [Boyd (2001)](@cite:Boyd2001), equations (4.48) to (4.53).

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(9); x = spatial_nodes(d);

julia> chebyshev_coefficients(d, x.^2) ≈ [0.5, 0, 0.5, zeros(6)...]
true
```
"""
function chebyshev_coefficients(d::ChebyshevUltraspherical{T}, v) where {T}
    return _cosine_transform(Vector{T}(_line_data(d,v)), d.mapping === :bounded, true)
end

"""
    chebyshev_values(disc, coefficients)

Evaluate the interpolant on the grid of [Boyd (2001)](@cite:Boyd2001),
including its rational maps. The degree starts at zero.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(8; mapping=:infinite);

julia> chebyshev_values(d, [1; zeros(7)]) ≈ ones(8)
true
```
"""
function chebyshev_values(d::ChebyshevUltraspherical{T}, c) where {T}
    return _cosine_transform(Vector{T}(_line_data(d,c)), d.mapping === :bounded, false)
end

"""
    differentiate!(du, disc::ChebyshevUltraspherical, u; order=1)

Differentiate the nodal field in physical coordinates. Each derivative
raises the basis parameter and inverts the conversion of
[Olver and Townsend (2013)](@cite:Olver2013), equation (2.8).
Each mapped derivative includes its own chain-rule factor.
The output may alias the input.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(10); x = spatial_nodes(d);

julia> differentiate!(similar(x),d,x.^4;order=2) ≈ 12x.^2
true
```
"""
function differentiate!(du, d::ChebyshevUltraspherical, u; order=1)
    k = _grid_count(order,1)
    _line_data(d,du)
    c = chebyshev_coefficients(d,_line_data(d,u))
    for r in 1:k
        # Apply D₁ and invert S₀ by back substitution before mapping.
        b = zero(c)
        for j in d.N-1:-1:1
            b[j] = 2j*c[j+1] + (j+2 <= d.N ? b[j+2] : zero(eltype(c)))
        end
        b[1] /= 2
        if d.mapping === :bounded
            c = b .* first(d.metric)
        else
            v = d.metric .* chebyshev_values(d,b)
            r == k && return copyto!(du,v)
            c = chebyshev_coefficients(d,v)
        end
    end
    return copyto!(du,chebyshev_values(d,c))
end

"""
    clenshaw_curtis_weights(disc)

Integrate the interpolant in physical length units by integrating each
Chebyshev polynomial, following [Boyd (2001)](@cite:Boyd2001), Section 19.8.
For a root grid the formula integrates the samples multiplied by the map
Jacobian. The integrand must decay sufficiently fast on unbounded intervals.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(9); w = clenshaw_curtis_weights(d);

julia> sum(w .* spatial_nodes(d).^4) ≈ 2/5
true
```
"""
function clenshaw_curtis_weights(d::ChebyshevUltraspherical{T}) where {T}
    n, lobatto = d.N, d.mapping === :bounded
    moments = T[iseven(k) ? T(2)/(1-k^2) : zero(T) for k in 0:n-1]
    moments[1] /= 2
    lobatto && (moments[end] /= 2)
    w = chebyshev_values(d,moments) .* (T(2)/(n-lobatto))
    if lobatto
        w[1] /= 2
        w[end] /= 2
    end
    return w ./ d.metric
end

"""
    ultraspherical_diff(N, order=1; T=Float64)

Map Chebyshev coefficients to the derivative in the ultraspherical basis
of the indicated positive integer order on the reference interval.
See [Olver and Townsend (2013)](@cite:Olver2013), pages 473 and 474.

```jldoctest
julia> using DispersiveWaterWaves

julia> ultraspherical_diff(6,2)[1,3] == 4
true
```
"""
function ultraspherical_diff(N, order=1; T=Float64)
    n, r = _grid_count(N,1), _grid_count(order,1)
    _grid_type(T)
    r >= n && return spzeros(T,n,n)
    factor = one(T)
    for j in 1:r-1
        factor *= 2j
    end
    return spdiagm(n,n,r => T[factor*k for k in r:n-1])
end

"""
    ultraspherical_convert(N, λ=0; T=Float64)

Raise the basis parameter from `λ` to `λ+1`. The value zero denotes
Chebyshev polynomials. See [Olver and Townsend (2013)](@cite:Olver2013),
equations (2.8) and (3.3).

```jldoctest
julia> using DispersiveWaterWaves

julia> ultraspherical_convert(3) * [0,0,1] == [-0.5,0,0.5]
true
```
"""
function ultraspherical_convert(N, λ=0; T=Float64)
    n, l = _grid_count(N,1), _grid_count(λ,0)
    _grid_type(T)
    a = T[k == 0 ? one(T) : l == 0 ? one(T)/2 : T(l)/(l+k) for k in 0:n-1]
    return n < 3 ? spdiagm(a) : spdiagm(0 => a, 2 => -a[3:end])
end

"""
    ultraspherical_multiply(coeffs, λ=0; N=length(coeffs))

Form the leading `N` rows and columns of multiplication by a polynomial.
Both the multiplier and the operand use the same basis `C^(λ)`, with
Chebyshev polynomials at zero. Extra modes retain products that return
to the retained degrees, as in [Olver and Townsend (2013)](@cite:Olver2013),
Sections 2.2 and 3.1.

```jldoctest
julia> using DispersiveWaterWaves

julia> ultraspherical_multiply([0.,1.]; N=3) * [0,1,0] == [0.5,0,0.5]
true
```
"""
function ultraspherical_multiply(coeffs::AbstractVector{<:Real}, λ=0; N=length(coeffs))
    n, l = _grid_count(N,1), _grid_count(λ,0)
    isempty(coeffs) && throw(ArgumentError("give at least a constant coefficient"))
    T = float(eltype(coeffs))
    lastnz = findlast(!iszero,coeffs)
    isnothing(lastnz) && return spzeros(T,n,n)
    if l == 0
        # Tⱼ Tₖ = (Tⱼ₊ₖ + T|ⱼ₋ₖ|)/2, including either index zero.
        rows, cols, vals = Int[], Int[], T[]
        for j in 0:lastnz-1
            iszero(coeffs[j+1]) && continue
            for k in 0:n-1, i in (j+k,abs(j-k))
                i < n || continue
                push!(rows,i+1); push!(cols,k+1); push!(vals,T(coeffs[j+1])/2)
            end
        end
        return sparse(rows,cols,vals,n,n)
    end
    # Apply the three-term recurrence to multiplication by the coordinate.
    m = n + lastnz - 1
    X = spdiagm(-1 => T[T(k+1)/(2(k+l)) for k in 0:m-2],
                 1 => T[T(k+2l-1)/(2(k+l)) for k in 1:m-1])
    A = spdiagm(ones(T,m))
    M = T(coeffs[1])*A
    if lastnz > 1
        B = 2l*X
        M += T(coeffs[2])*B
        for k in 1:lastnz-2
            A, B = B, (2(k+l)*(X*B) - (k+2l-1)*A) * (one(T)/(k+1))
            M += T(coeffs[k+2])*B
        end
    end
    return dropzeros!(M[1:n,1:n])
end

function _nodal_samples(x, y, name)
    T = eltype(x)
    v = if y isa Real
        fill(T(y), size(x))
    elseif y isa AbstractArray
        size(y) == size(x) || throw(DimensionMismatch("give $name on the entire grid"))
        T.(y)
    elseif applicable(y, first(x))
        T.(y.(x))
    else
        throw(ArgumentError("give $name as a real number, samples or a function of position"))
    end
    all(isfinite,v) || throw(ArgumentError("give finite values for $name"))
    return v
end

function _check_depth(h, γ)
    all(z -> isfinite(z) && z > 0,h) || throw(DomainError(minimum(h),"the water must cover the bed"))
    γ isa Real && isfinite(γ) && γ >= 0 || throw(ArgumentError("give a finite nonnegative dispersion coefficient"))
end

function _cheb_bc(bc)
    bc in (:dirichlet,:neumann,:wall,:periodic) ||
        throw(ArgumentError("choose :dirichlet, :neumann, :wall or :periodic"))
    return bc === :wall ? :neumann : bc
end

# Use the coefficient norm of Section 4.1 on both sides. A derivative
# trace grows as k². After right scaling its entries decay as 1/k.
function _ultra_scaling(T,n,bc)
    p = bc === :dirichlet ? 0 : 2
    left = T[T(k)^p for k in 2:n-1]
    right = T[inv(2*max(1,T(k))^(p+1)) for k in 0:n-1]
    return left,right
end

function _ultra_system(d::ChebyshevUltraspherical{T}, h, γ, bc) where {T}
    n, m = d.N, first(d.metric)
    c = chebyshev_coefficients(d,h)
    tol = 8eps(T)*maximum(abs,c)
    resize!(c,something(findlast(z -> abs(z) > tol,c),1))
    # Form H³ without folding any product modes back into the band.
    r = 3length(c)-2
    M = ultraspherical_multiply(c; N=r)
    cube = M * (M * [c; zeros(T,r-length(c))])
    a1 = ultraspherical_convert(r; T)*cube
    a2 = ultraspherical_convert(r,1; T)*a1
    da = ultraspherical_diff(r; T)*cube
    # Two conversions can bring degrees n and n+1 back into the retained rows.
    z = n+2
    S0, S1 = ultraspherical_convert(z; T), ultraspherical_convert(z,1; T)
    D1, D2 = ultraspherical_diff(z; T), ultraspherical_diff(z,2; T)
    op = S1*S0*ultraspherical_multiply(c; N=z) - (γ*m^2) *
         (ultraspherical_multiply(a2,2; N=z)*D2 + S1*ultraspherical_multiply(da,1; N=z)*D1)
    k = 0:n-1
    signs = T[iseven(j) ? 1 : -1 for j in k]
    slope = m .* T.(k).^2
    B = if bc === :dirichlet
        [signs'; ones(T,1,n)]
    elseif bc === :periodic
        [(signs .- 1)'; ((signs .+ 1).*slope)']
    else
        [(-signs.*slope)'; slope']
    end
    left,right = _ultra_scaling(T,n,bc)
    A = [sparse(B); spdiagm(left)*op[1:n-2,1:n]] * spdiagm(right)
    return dropzeros!(A), left, right
end

"""
    ultraspherical_elliptic_matrix(disc, H, γ; bc=:neumann)

Assemble the preconditioned coefficient matrix for `H u − (γ H³ uₓ)ₓ`
on a bounded interval. The first two rows enforce zero normal derivatives,
zero values (`:dirichlet`), or matching values and slopes (`:periodic`).
The remaining rows are in `C^(2)`. For positive `γ` and smooth positive
depth, the diagonal scaling uses the weighted norm for derivative traces
of [Olver and Townsend (2013)](@cite:Olver2013), Section 4.1.
Use `elliptic_solve!` for the matching load and recovery of nodal values.

```jldoctest
julia> using DispersiveWaterWaves, SparseArrays

julia> d = ChebyshevUltraspherical(32);

julia> issparse(ultraspherical_elliptic_matrix(d, 1, 1/3))
true
```
"""
function ultraspherical_elliptic_matrix(d::ChebyshevUltraspherical{T}, H, γ; bc=:neumann) where {T}
    d.mapping === :bounded || throw(ArgumentError("the two trace rows require a finite interval"))
    h = _nodal_samples(d.x,H,"depth")
    _check_depth(h,γ)
    isfinite(T(γ)) && T(γ) > 0 || throw(ArgumentError("the second-order matrix requires positive dispersion"))
    return first(_ultra_system(d,h,T(γ),_cheb_bc(bc)))
end

# Factor the transpose with the dense trace columns last. B stores only
# the possible fill of the interior band. Each plane rotation visits at
# most one bandwidth and two trace entries. For fixed coefficient degree
# the solve takes linear time and storage, including in extended precision.
function _bordered_solve(A, f::Vector{T}) where {T}
    n = length(f)
    rows,cols,vals = findnz(A[3:end,:])
    lower = maximum(cols .- rows; init=0)
    width = lower + maximum(rows .- cols; init=0)
    B = zeros(T,1+width+lower,n-2)
    traces = Matrix(transpose(A[1:2,:]))
    for k in eachindex(vals)
        i, j = cols[k], rows[k]
        B[1+width+i-j,j] = vals[k]
    end
    rotations = Tuple{Int,T,T}[]
    function rotate!(M, i, j, c, s)
        x, y = M[i-1,j], M[i,j]
        M[i-1,j], M[i,j] = c*x+s*y, c*y-s*x
    end
    for j in 1:n-1
        for i in (j == n-1 ? n : min(n,j+lower)):-1:j+1
            M, a, b = j == n-1 ? (traces,i,1) : (B,1+width+i-j,j)
            x, y = M[a-1,b], M[a,b]
            iszero(y) && continue
            r = hypot(x,y)
            c,s = x/r,y/r
            push!(rotations,(i,c,s))
            for k in j:min(n-2,j+width)
                rotate!(B,1+width+i-k,k,c,s)
            end
            rotate!(traces,i,1,c,s)
            rotate!(traces,i,2,c,s)
        end
    end
    # Forward substitution in Rᵀ, then apply Q in reverse rotation order.
    v = [f[3:end]; f[1:2]]
    for j in 1:n
        M, a, b = j > n-2 ? (traces,0,j-n+2) : (B,1+width-j,j)
        for i in (j > n-2 ? 1 : max(1,j-width)):j-1
            v[j] -= M[a+i,b]*v[i]
        end
        iszero(M[a+j,b]) && throw(ArgumentError("singular elliptic boundary system"))
        v[j] /= M[a+j,b]
    end
    for (i,c,s) in Iterators.reverse(rotations)
        x,y = v[i-1],v[i]
        v[i-1],v[i] = c*x-s*y, s*x+c*y
    end
    return v
end

function _nodal_derivative(d, T, n, order)
    A = Matrix{T}(I,n,n)
    for col in eachcol(A)
        differentiate!(col,d,col; order)
    end
    return A
end

"""
    elliptic_solve!(u, disc::ChebyshevUltraspherical, H, γ, rhs; bc=:neumann)

Recover nodal values for a positive depth and nonnegative dispersion.
On a bounded interval the almost banded system of
[Olver and Townsend (2013)](@cite:Olver2013) uses linear work at fixed
coefficient bandwidth after transformation. Mapped grids use dense
collocation with a trace only at the finite end of a half line.
Zero dispersion gives pointwise division, without a boundary constraint.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(13); x = spatial_nodes(d);

julia> elliptic_solve!(similar(x),d,1,1,3 .- x.^2;bc=:dirichlet) ≈ 1 .- x.^2
true
```
"""
function elliptic_solve!(u, d::ChebyshevUltraspherical{T}, H, γ, rhs; bc=:neumann) where {T}
    _line_data(d,u)
    b = _nodal_samples(d.x,rhs,"load")
    h = _nodal_samples(d.x,H,"depth")
    _check_depth(h,γ)
    bc = _cheb_bc(bc)
    isfinite(T(γ)) || throw(ArgumentError("dispersion is too large"))
    iszero(γ) && return copyto!(u,b ./ h)
    n = d.N
    if d.mapping !== :bounded
        # No artificial boundary at infinity. On the half line replace
        # the nearest collocation equation by the trace at ξ = -1.
        bc === :periodic && throw(ArgumentError("a rational line is not periodic"))
        D = _nodal_derivative(d,T,n,1)
        A = Diagonal(h) - T(γ)*D*Diagonal(h.^3)*D
        if d.mapping === :semi_infinite
            signs = T[iseven(j) ? 1 : -1 for j in 0:n-1]
            trace = bc === :dirichlet ? signs : -signs .* T.(0:n-1).^2
            for j in 1:n
                e = zeros(T,n)
                e[j] = one(T)
                A[1,j] = dot(trace,chebyshev_coefficients(d,e))
            end
            b[1] = zero(T)
        end
        return copyto!(u,A\b)
    end
    A, left, right = _ultra_system(d,h,T(γ),bc)
    g = ultraspherical_convert(n,1; T)*ultraspherical_convert(n; T)*chebyshev_coefficients(d,b)
    v = _bordered_solve(A,[zero(T); zero(T); left .* g[1:n-2]])
    return copyto!(u,chebyshev_values(d,right .* v))
end

# One-dimensional nodal problems share their physical variables, boundary
# traces and time integrators. Only the spatial operators depend on the grid.
struct _NodalProblem{T<:AbstractFloat,M,D,O} <: AbstractDispersiveProblem{1,T}
    model::M
    disc::D
    rest::Vector{T}
    op::O
end

"""
    discretization(solver)

Recover the grid used by a nodal solver, including the mapping length
for the rational grids of [Boyd (2001)](@cite:Boyd2001).

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(12;mapping=:infinite,scale=5);

julia> discretization(ChebyshevDispersiveSolver(:kdv,d)) === d
true
```
"""
discretization(s::_NodalProblem) = s.disc
domain(s::_NodalProblem) = s.op.box
function capabilities(s::_NodalProblem)
    return SolverCapabilities(horizontal_dimension=1,domain_type=typeof(domain(s)),
        variable_bed=true,arbitrary_precision=true,surface_tension=hasproperty(s.model,:τ),
        well_balanced=!s.op.scalar)
end
function Base.show(io::IO,s::_NodalProblem)
    family = s.op.sbp ? "SBPSATSolver" : s.op.compact ? "CompactFDSolver" : "ChebyshevDispersiveSolver"
    print(io,family,"(:",s.op.kind,", ",length(s.rest)," nodes")
    hasproperty(s.disc,:order) && print(io,", order ",s.disc.order)
    print(io,", :",s.op.bc,")")
end
"""
    boundary_conditions(solver)

Read the boundary treatment of a nodal solver. The symbol `:wall`
denotes zero normal velocity, as in [Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019),
Section 2.1.4. The solver also imposes zero surface slope at a level wall.

```jldoctest
julia> using DispersiveWaterWaves

julia> boundary_conditions(ChebyshevDispersiveSolver(:sgn,ChebyshevUltraspherical(9)))
:wall
```
"""
boundary_conditions(s::_NodalProblem) = s.op.bc
surface_nodes(s::_NodalProblem) = spatial_nodes(s.disc)
surface_nodes(s::_NodalProblem,w) = surface_nodes(s), surface_elevation(s,w)
surface_elevation(s::_NodalProblem,w) = copy(w.η)
bathymetry(s::_NodalProblem) = copy(s.rest)
excess_volume(s::_NodalProblem,w) = dot(s.op.weights,w.η)
volume(s::_NodalProblem,w) = dot(s.op.weights,s.rest + w.η)

function _nodal_ops(d::ChebyshevUltraspherical{T},bc) where {T}
    mapped = d.mapping !== :bounded
    bc === nothing && (bc = mapped ? :open : :wall)
    (mapped ? bc === :open : bc in (:wall,:dirichlet,:periodic)) ||
        throw(ArgumentError("use :open on a mapped line, or :wall, :dirichlet or :periodic on a bounded interval"))
    D = _nodal_derivative(d,T,d.N,1)
    return (; D,D2=D*D,weights=clenshaw_curtis_weights(d),bc,sbp=false,compact=false)
end

# Project onto the nullspace of the trace in the quadrature norm.
# The adjoint projection on the paired flux keeps the SBP cancellation.
function _trace_projector(C,w)
    lift = Diagonal(inv.(w))*C'
    return I - lift*((C*lift)\C)
end

function _nodal_traces(ops,scalar,kdv,sign_dispersion)
    (; D,D2,weights,bc) = ops
    n,T = length(weights),eltype(weights)
    E = Matrix{T}(I,n,n)[[1,n],:]
    if bc === :wall
        scalar && throw(ArgumentError("choose a two-way model for reflection or :dirichlet for a one-way wave"))
        return _trace_projector(D[[1,n],:],weights), Diagonal([zero(T);ones(T,n-2);zero(T)])
    elseif bc === :dirichlet
        C = kdv && !iszero(sign_dispersion) ? [E; D[sign_dispersion > 0 ? n : 1,:]'] : E
        return _trace_projector(C,weights), Diagonal([zero(T);ones(T,n-2);zero(T)])
    elseif bc === :periodic && !ops.sbp && !ops.compact
        n >= 6 || throw(ArgumentError("periodic matching requires at least six nodes"))
        jump = E[2,:]' - E[1,:]'
        R = _trace_projector([jump; jump*D; jump*D2],weights)
        return R,R
    end
    return I,I
end

function _nodal_kind(p)
    p === :improved_sgn && return :isgn
    p isa Symbol && return p
    name = hasproperty(p,:name) ? p.name : nameof(typeof(p))
    name === :KortewegDeVries && return :kdv
    name === :BenjaminBonaMahony && return :bbm
    name === :Boussinesq && return :boussinesq
    name === :SerreGreenNaghdi && return :sgn
    name === :RegularisedSaintVenant && return :rsv
    name === :SvardKalisch && return :svard_kalisch
    throw(ArgumentError("choose KdV, BBM, Boussinesq, SGN, regularised Saint-Venant or Svärd–Kalisch"))
end

function _nodal_solver(p,d; bc=nothing,bathymetry=nothing,depth=1,gravity=1,density=1,
                       β=nothing,ε=nothing,form=:peregrine,α_sk=0,β_sk=1//3,γ_sk=0,
                       inflow=(0,0),method=WTS.IMEXARS343())
    x = spatial_nodes(d)
    x isa AbstractVector || throw(ArgumentError("these evolution equations have one horizontal coordinate"))
    n,T = length(x),eltype(x)
    bc isa AbstractBoundaryCondition && (bc = get(Dict(:ReflectiveWallBC=>:wall,:PeriodicBC=>:periodic),
                                                      nameof(typeof(bc)),bc))
    ops = _nodal_ops(d,bc)
    kind = _nodal_kind(p)
    a,b = d isa ChebyshevUltraspherical ? extrema(x) : only(d.bounds)
    if p isa Symbol
        box = PeriodicBoxDomain(b-a,n; depth=T(depth),gravity=T(gravity),density=T(density))
        p = if kind === :kdv
            KortewegDeVries(box)
        elseif kind === :bbm
            BenjaminBonaMahony(box)
        elseif kind === :boussinesq
            Boussinesq(box,form)
        elseif kind in (:sgn,:isgn,:csgn)
            SerreGreenNaghdi(box; β=something(β,kind === :isgn ? 2//15 : 0))
        elseif kind === :rsv
            RegularisedSaintVenant(box; ε=something(ε,1//2))
        elseif kind === :svard_kalisch
            (; name=:SvardKalisch,domain=box,α_sk,β_sk,γ_sk)
        else
            throw(ArgumentError("unknown nodal water-wave model"))
        end
        kind = _nodal_kind(p)
    else
        box = domain(p)
        length(box.sizes) == 1 || throw(ArgumentError("give a one-dimensional wave model"))
        only(box.sizes) == n && only(box.lengths) ≈ b-a ||
            throw(ArgumentError("the model must match the mesh length $(b-a) and node count $n"))
    end
    for key in (:damping,:noise)
        hasproperty(p,key) && !all(iszero,getproperty(p,key)) &&
            throw(ArgumentError("the nodal solvers require zero damping and noise"))
    end
    scalar = kind in (:kdv,:bbm)
    scalar && ops.bc === :characteristic && throw(ArgumentError("choose a two-way model for characteristic data"))
    scalar && p.nonlinearity !== :quadratic &&
        throw(ArgumentError("the split flux requires quadratic nonlinearity"))
    τ = hasproperty(p,:τ) ? T(p.τ) : zero(T)
    rest = _nodal_samples(x,something(bathymetry,box.depth),"still water depth")
    _check_depth(rest,0)
    g = T(box.gravity)
    isfinite(g) && g > 0 || throw(ArgumentError("give positive finite gravity"))
    R,U = _nodal_traces(ops,scalar,kind === :kdv,1-3τ)
    sk = if kind === :svard_kalisch
        ops.sbp || throw(ArgumentError("use the SBP solver for Svärd–Kalisch"))
        α,b,c = if hasproperty(p,:law)
            # The spectral model stores dimensional parameters evaluated
            # at its reference depth. Undo that scaling before sampling.
            d₀ = T(box.depth)
            c₀ = sqrt(g*d₀)
            T.((p.law.a/(c₀*d₀^2),p.law.b/d₀^3,p.law.c/(c₀*d₀^3)))
        else
            T.((p.α_sk,p.β_sk,p.γ_sk))
        end
        all(isfinite,(α,b,c)) && b >= 0 || throw(ArgumentError("give finite coefficients and nonnegative β_sk"))
        α < 0 && !all(==(first(rest)),rest) && throw(ArgumentError("negative α_sk requires constant depth"))
        ops.bc !== :periodic && !(iszero(α) && iszero(c)) &&
            throw(ArgumentError("nonzero α_sk or γ_sk requires periodic boundaries"))
        speed = sqrt.(g .* rest)
        (; a=sqrt.(abs(α).*speed).*rest,sign=sign(α),b=b.*rest.^3,c=c.*speed.*rest.^3)
    end
    inflow isa Tuple && length(inflow) == 2 &&
        all(z -> z isa Real ? isfinite(z) : applicable(z,zero(T)),inflow) ||
        throw(ArgumentError("supply left and right incoming characteristics as two values or functions of time"))
    # The bottom elevation is minus the still-water depth. Only classical
    # SGN has the bottom-slope kinetic terms of the full variable-bed model.
    slope = kind === :sgn && iszero(p.β) && !all(==(first(rest)),rest) ? -(ops.D*rest) : zero(rest)
    # At an open end keep the advective boundary flux in D. Use its
    # negative weighted adjoint for the divergence in a dispersive
    # stiffness, so that the latter has zero natural boundary flux.
    divD = if ops.bc === :characteristic
        P = Diagonal(ops.weights)
        -inv(P)*ops.D'*P
    else
        ops.D
    end
    return _NodalProblem(p,d,rest,(;ops...,divD,R,U,box,g,τ,kind,scalar,sk,slope,inflow,method))
end

"""
    ChebyshevDispersiveSolver(model, disc; bc=nothing, bathymetry=nothing, method=IMEXARS343())

Combine the nodes of [Boyd (2001)](@cite:Boyd2001) with a long-wave model.
Use `:wall` for two-way reflection, `:dirichlet` for zero boundary data,
`:periodic` for matching traces or `:open` on a rational line. The grid sets
the coordinates and the model supplies gravity, density and still depth.
A supplied model must match the mesh length and number of nodes. The
solver reads the boundary type from the grid and the `bc` keyword.
The optional bathymetry specifies positive still-water depth.

Use `coefficients(s, η)` for the quadratic waves of
[Korteweg and de Vries (1895)](@cite:Korteweg1895) and
[Benjamin et al. (1972)](@cite:Benjamin1972a). For the systems of
[Bona et al. (2002)](@cite:Bona2002), [Clamond et al. (2017)](@cite:Clamond2015c)
and [Clamond and Dutykh (2018)](@cite:Clamond2018), supply `coefficients(s, η, u)`.
The state stores real nodal samples of `η` and, for two-way waves, the
model variable `q`. Read the velocity with `velocity(s,w)`. A fixed step
advances in the time units of the model.

```jldoctest
julia> using DispersiveWaterWaves

julia> d = ChebyshevUltraspherical(17; bounds=(0,10));

julia> s = ChebyshevDispersiveSolver(:boussinesq, d; bc=:wall);

julia> w = coefficients(s, x -> cospi(x/5)/100, 0);

julia> evolve!(w,s,0.01; step=0.005);

julia> all(iszero,velocity(s,w)[[1,end]])
true
```
"""
ChebyshevDispersiveSolver(p,d::ChebyshevUltraspherical; kwargs...) = _nodal_solver(p,d; kwargs...)
ChebyshevDispersiveSolver(d::ChebyshevUltraspherical; model=:sgn,kwargs...) =
    ChebyshevDispersiveSolver(model,d;kwargs...)

# The static bottom contributes (bₓ u)² and −H bₓ u uₓ in the kinetic
# energy per unit mass. Their variation is the commutator below.
function _sgn_matrix(s,h)
    (; D,divD,slope) = s.op
    γ = eltype(h)(s.model.γ)
    J = Diagonal(h.^2 .* slope)
    return Diagonal(h .* (1 .+ slope.^2)) - γ*divD*Diagonal(h.^3)*D + (divD*J-J*D)/2
end

function _nodal_constrained(M,R,b)
    R === I && return M\b
    return R*((R*M*R + (I-R))\(R*b))
end

function _sgn_velocity(s,h,q)
    (; U,bc) = s.op
    if s.op.sbp || !iszero(s.op.slope) || bc === :characteristic
        return _nodal_constrained(_sgn_matrix(s,h),U,h.*q)
    end
    boundary = bc in (:wall,:dirichlet) ? :dirichlet : bc === :periodic ? :periodic : :neumann
    return elliptic_solve!(similar(q),s.disc,h,s.model.γ,h.*q;bc=boundary)
end

function coefficients(s::_NodalProblem,η,u=nothing)
    (; R,U,D,D2,kind,scalar,compact) = s.op
    x = surface_nodes(s)
    a = R*_nodal_samples(x,η,"elevation")
    h = s.rest+a
    _check_depth(h,0)
    scalar == isnothing(u) || throw(ArgumentError(scalar ? "supply elevation alone" : "supply elevation and velocity"))
    scalar && return (; η=a)
    v = U*_nodal_samples(x,u,"velocity")
    q = if kind in (:sgn,:rsv)
        γ = eltype(a)(s.model.γ)
        if !iszero(s.op.slope) || s.op.bc === :characteristic
            (_sgn_matrix(s,h)*v) ./ h
        elseif compact
            v - γ .* (h.^2 .* (D2*v) + 3h .* (D*h) .* (D*v))
        else
            v - γ .* (D*(h.^3 .* (D*v))) ./ h
        end
    else
        v
    end
    return (; η=a,q=U*q)
end

function velocity(s::_NodalProblem,w)
    h = s.rest+w.η
    _check_depth(h,0)
    s.op.scalar && throw(ArgumentError("one-way states store only elevation"))
    return s.op.kind in (:sgn,:rsv) ? _sgn_velocity(s,h,w.q) : copy(w.q)
end

function _nodal_energy(s,w)
    (; D,D2,g,kind,scalar,τ,sk,slope,weights) = s.op
    a,h = w.η,s.rest+w.η
    T = eltype(a)
    if scalar
        b = kind === :bbm ? (1-3τ)/6 : zero(T)
        return dot(weights, a .* (a - b .* s.rest.^2 .* (D2*a)))/2
    end
    u = velocity(s,w)
    e = g .* a.^2 + h .* u.^2
    if kind in (:sgn,:rsv)
        ux,ax = D*u,D*a
        e .+= T(s.model.γ) .* h.^3 .* ux.^2 + h .* (slope .* u).^2 -
              h.^2 .* slope .* u .* ux + (T(s.model.β)*g/2) .* (h .* ax).^2
        iszero(τ) || (e .+= 2g*τ .* s.rest.^2 .* ax.^2 ./ (1 .+ sqrt.(1 .+ ax.^2)))
    elseif kind === :svard_kalisch
        e .+= sk.b .* (D*u).^2
    elseif kind === :boussinesq
        α,_,c,_ = T.(s.model.form)
        e .-= α .* s.rest.^3 .* (D*u).^2 + (c-τ)*g .* s.rest.^2 .* (D*a).^2
    end
    return dot(weights,e)/2
end

energy(s::_NodalProblem{T},w) where {T} = T(s.op.box.density)*_nodal_energy(s,w)
conserved_quantities(s::_NodalProblem,w) = (; volume=volume(s,w),energy=energy(s,w))

# Freeze the time-derivative operators once. For BBM-BBM over a variable
# bottom the two products are in different orders (Lampert and Ranocha,
# equation 25). For a flat bed these reduce to the familiar Helmholtz pair.
function _nodal_masses(s)
    (; D,divD,D2,kind,R,U,τ,sbp) = s.op
    T = eltype(s.rest)
    B = Diagonal(s.rest.^2)
    factor(A,P) = lu(P === I ? A : P*A*P + (I-P))
    if kind === :bbm
        return factor(I-((1-3τ)/6)*B*D2,R), nothing
    elseif kind === :boussinesq
        _,b,_,e = T.(s.model.form)
        variable = !all(==(first(s.rest)),s.rest)
        N = variable || sbp ? divD*B*D : B*D2
        V = variable || sbp ? divD*D*B : B*D2
        return iszero(b) ? nothing : factor(I-b*N,R), iszero(e) ? nothing : factor(I-e*V,U)
    end
    return nothing,nothing
end

_apply_mass(M,P,b) = isnothing(M) ? P*b : P*(M\(P*b))

# Write the nonlinear water-wave terms once, for the full rate as well
# as its constant linearisation. Keeping the latter implicit resolves the
# fast modes on a Lobatto mesh without an explicit advection step there.
function _nodal_scalar(s,a,mass; linear=false)
    (; D,D2,R,kind,τ,g) = s.op
    r = s.rest
    speed = sqrt.(g .* r)
    f = D*a
    if !linear
        # The two cubic scalar products cancel under summation by parts.
        f = f + (a .* f + D*(a.^2)) ./ (2r)
    end
    if kind === :kdv
        f = f + ((1-3τ)/6) .* r.^2 .* (D*(D2*a))
    end
    return _apply_mass(mass,R,-speed .* f)
end

function _nodal_boussinesq(s,a,u,masses)
    (; D,D2,R,U,τ,g) = s.op
    α,_,c,_ = eltype(a).(s.model.form)
    r = s.rest
    f = (r+a).*u + α .* r.^3 .* (D2*u)
    v = g .* a + (c-τ)*g .* r.^2 .* (D2*a) + u.^2 ./ 2
    return _apply_mass(masses[1],R,-D*f), _apply_mass(masses[2],U,-D*v)
end

# In the variables (η,q) the two energy gradients per unit density
# are F and H u. With A u = H q, differentiating ½⟨H q,u⟩ at fixed q
# gives q u − ½ δ⟨u,A u⟩/δH. For a periodic SBP pair the rate is thus
# −⟨F,D(Hu)⟩ − ⟨Hu,DF⟩ = 0, without any discrete product rule.
function _nodal_serre(s,a,q)
    (; D,divD,R,U,g,τ,slope) = s.op
    h = s.rest+a
    u = _sgn_velocity(s,h,q)
    ux,ax = D*u,D*a
    γ,β = eltype(a).((s.model.γ,s.model.β))
    F = q.*u + g.*a - (u.^2 + 3γ .* (h.*ux).^2 + (slope.*u).^2)./2 + h.*slope.*u.*ux
    if !iszero(β)
        F .+= (g*β/2) .* (h.*ax.^2 - divD*(h.^2 .* ax))
    end
    if !iszero(τ)
        F .-= g*τ .* (divD*(s.rest.^2 .* ax ./ sqrt.(1 .+ ax.^2)))
    end
    return -R*(D*(U*(h.*u))), -U*(D*(R*F)), u, F
end

# Equation (34) in primitive variables. With f = H u − y, the two
# transport terms ⟨u,D(f u)⟩ and ⟨f u,Du⟩ cancel. The third cancels
# the kinetic contribution of H_t. The two γ terms are a skew pair.
function _nodal_sk(s,a,u)
    (; D,D2,R,U,g,sk) = s.op
    h = s.rest+a
    y = sk.sign .* sk.a .* (D*(sk.a .* (D*a)))
    f = U*(h.*u - y)
    da = -R*(D*f)
    v = -(D*(f.*u) + f.*(D*u) + u.*da)./2 - g .* h .* (D*(R*a))
    v .+= (D2*(sk.c.*(D*u)) + D*(sk.c.*(D2*u)))./2
    M = Diagonal(h) - s.op.divD*Diagonal(sk.b)*D
    return da,_nodal_constrained(M,U,v)
end

# A homogeneous trace C z = 0 has penalty
# −σ P⁻¹ Cᵀ(C P⁻¹ Cᵀ)⁻¹ C z. It damps trace errors and vanishes
# on the projected solution. At an open end let f = H u and let F be
# the energy derivative in η. For Serre or Svärd–Kalisch the flux is
# ±F f. With Z = √(g/d), penalising f ± F/Z changes that flux to
# −(Z f² + F²/Z)/2 at zero inflow. Division by d gives the familiar
# incoming characteristic u ± √(g/d) η in the linear long-wave limit.
function _nodal_sat!(da,dq,s,w,u,head,t,masses)
    (; bc,weights,g,R,U,inflow) = s.op
    if bc === :characteristic
        δa,δq = zero(da),zero(dq)
        for (j,i,sign) in ((1,1,1),(2,length(da),-1))
            c = sqrt(g*s.rest[i])
            data = inflow[j]
            target = data isa Real ? data : data(t)
            defect = if s.op.kind === :boussinesq
                u[i]+sign*c/s.rest[i]*w.η[i]-target
            else
                F = isnothing(head) ? g*w.η[i]+u[i]^2/2 : head[i]
                (1+w.η[i]/s.rest[i])*u[i] + sign*F/c - target
            end
            δq[i] = -c*defect/(2weights[i])
            δa[i] = -sign*s.rest[i]*defect/(2weights[i])
        end
        # Apply each penalty to the balance before inverting its mass.
        # For Serre the stored variable is already the momentum per unit
        # depth, whereas for Svärd–Kalisch it is the velocity itself.
        if s.op.kind === :svard_kalisch
            h = s.rest+w.η
            M = Diagonal(h) - s.op.divD*Diagonal(s.op.sk.b)*s.op.D
            δq = M\(h.*δq)
        end
        da .+= _apply_mass(masses[1],R,δa)
        dq .+= _apply_mass(masses[2],U,δq)
    elseif bc in (:wall,:dirichlet)
        σ = sqrt(g*maximum(s.rest))/minimum(weights)
        da .-= σ .* (w.η - R*w.η)
        isnothing(dq) || (dq .-= σ .* (w.q - U*w.q))
    end
    return nothing
end

function _nodal_rate!(out,s,w,t,masses)
    _check_depth(s.rest+w.η,0)
    (; scalar,kind,sbp) = s.op
    u = scalar ? nothing : w.q
    head = nothing
    if scalar
        out.η .= _nodal_scalar(s,w.η,first(masses))
    else
        if kind === :boussinesq
            a,q = _nodal_boussinesq(s,w.η,w.q,masses)
        elseif kind === :svard_kalisch
            a,q = _nodal_sk(s,w.η,w.q)
        else
            a,q,u,head = _nodal_serre(s,w.η,w.q)
        end
        out.η .= a
        out.q .= q
    end
    sbp && _nodal_sat!(out.η,scalar ? nothing : out.q,s,w,u,head,t,masses)
    return out
end

function _nodal_linear(s,masses)
    (; D,D2,R,U,g,τ,kind,scalar,sk) = s.op
    r,T = s.rest,eltype(s.rest)
    n = length(r)
    E = Matrix{T}(I,n,n)
    if scalar
        return hcat((_nodal_scalar(s,col,first(masses);linear=true) for col in eachcol(E))...)
    end
    B,Z = Diagonal(r),zeros(T,n,n)
    if kind === :boussinesq
        α,_,c,_ = T.(s.model.form)
        A12 = _apply_mass(masses[1],R,-D*(B+α*B^3*D2))
        A21 = _apply_mass(masses[2],U,-g*D*(I+(c-τ)*B^2*D2))
        return [Z A12; A21 Z]
    elseif kind === :svard_kalisch
        J = Diagonal(sk.a)
        C = Diagonal(sk.c)
        M = B - s.op.divD*Diagonal(sk.b)*D
        A11 = sk.sign*R*D*J*D*J*D
        A12 = -R*D*B
        A21 = _nodal_constrained(M,U,-g*B*D*R)
        A22 = _nodal_constrained(M,U,(D2*C*D+D*C*D2)/2)
        return [A11 A12; A21 A22]
    end
    γ,β = T.((s.model.γ,s.model.β))
    M = s.op.compact ? B - γ*B^3*D2 : _sgn_matrix(s,r)
    H = _nodal_constrained(M,U,Matrix(B))
    A12 = -R*D*B*H
    A21 = -g*U*D*R*(I-(β/2+τ)*s.op.divD*B^2*D)
    return [Z A12; A21 Z]
end

_nodal_pack(w) = hasproperty(w,:q) ? [w.η; w.q] : w.η
function _nodal_unpack!(w,x)
    n = length(w.η)
    copyto!(w.η,1,x,1,n)
    hasproperty(w,:q) && copyto!(w.q,1,x,n+1,n)
    return w
end

function _nodal_operator(A)
    last_shift = Ref(eltype(A)(NaN))
    factor = Ref{Any}()
    act!(v,w) = _nodal_unpack!(v,A*_nodal_pack(w))
    function solve!(out,rhs,α)
        if α != last_shift[]
            factor[] = lu(I-α*A)
            last_shift[] = α
        end
        return _nodal_unpack!(out,factor[]\_nodal_pack(rhs))
    end
    return WTS.OperatorLinear(act!,solve!)
end

function problem(s::_NodalProblem{T},w; method=s.op.method) where {T}
    keys(w) == (s.op.scalar ? (:η,) : (:η,:q)) ||
        throw(ArgumentError("use coefficients with this nodal solver to form the state"))
    all(v -> v isa AbstractVector{T} && length(v) == length(s.rest),w) ||
        throw(DimensionMismatch("use real nodal samples in the precision of this grid"))
    _check_depth(s.rest+w.η,0)
    masses = _nodal_masses(s)
    full!(out,u,t) = _nodal_rate!(out,s,u,t,masses)
    energy_at(u) = energy(s,u)
    relaxed = method isa WTS.Relaxation
    base = relaxed ? method.method : method
    if relaxed
        s.op.sbp && s.op.bc in (:periodic,:wall) && s.op.kind !== :boussinesq &&
            (!s.op.scalar || all(==(first(s.rest)),s.rest)) ||
            throw(ArgumentError("use relaxation with a conservative SBP problem and closed boundaries"))
    end
    if !(base isa Union{WTS.IMEXMethod,WTS.ImplicitMidpoint})
        # A general nodal differentiation matrix has no diagonal rotation.
        # Lawson pairs therefore see the full rate with the zero linear part.
        return SemilinearProblem(full!; energy=energy_at,model=s)
    end
    A = _nodal_linear(s,masses)
    L = s.op.scalar && !relaxed ? WTS.MatrixLinear(A) : _nodal_operator(A)
    function remainder!(out,u,t)
        full!(out,u,t)
        v = A*_nodal_pack(u)
        n = length(u.η)
        out.η .-= view(v,1:n)
        s.op.scalar || (out.q .-= view(v,n+1:2n))
        return out
    end
    return SemilinearProblem(remainder!,L;energy=energy_at,model=s)
end

function TimeStepper(s::_NodalProblem,w;method=s.op.method,kwargs...)
    return TimeStepper(problem(s,w;method),w;method,kwargs...)
end

function evolve!(w,s::_NodalProblem,t::Union{Real,Tuple{Real,Real}};method=s.op.method,kwargs...)
    return evolve!(w,problem(s,w;method),t;method,kwargs...)
end
