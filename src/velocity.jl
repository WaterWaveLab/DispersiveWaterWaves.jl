# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Room for the products of one model. Each kind holds p, half, forward and backward.
abstract type Workspace{T} end

# The state holds N wavenumbers besides the mean. Products are formed on M > 5N points, where the sum over the
# points is the exact integral of a product of up to five such fields. The truncated equations then keep
# the integrals that the full ones keep.
struct Motion{T,F,B} <: Workspace{T}
    p::SerreGreenNaghdi{T}
    H::Vector{T}                                # on the M points the depth, γH³, q, the velocity and its slope
    c::Vector{T}
    q::Vector{T}
    u::Vector{T}
    v::Vector{T}
    work::Vector{T}
    ring::Ring{T}
    û::Vector{Complex{T}}                       # by wavenumbers the velocity, a right side and room to work
    b::Vector{Complex{T}}
    z::Vector{Complex{T}}
    search::NTuple{4,Vector{Complex{T}}}
    half::Vector{Complex{T}}
    forward::F
    backward::B
end

function Motion(p::SerreGreenNaghdi{T}) where {T}
    modes = length(p.k)
    M = enough_points(T, 5modes - 4)
    points() = zeros(T, M)
    waves(n=modes) = zeros(Complex{T}, n)
    half = waves(M ÷ 2 + 1)
    return Motion(p, points(), points(), points(), points(), points(), points(), Ring{T}(M),
                  waves(), waves(), waves(), ntuple(_ -> waves(), 4), half, real_transforms(T, M)...)
end
Base.deepcopy_internal(m::Motion, dict::IdDict) = Motion(Base.deepcopy_internal(m.p, dict))

# From the coefficients of a field to its values on the M points, and back.
function to_points!(x, m::Workspace, a)
    fill!(m.half, 0)
    copyto!(m.half, 1, a, 1, length(a))
    return mul!(x, m.backward, m.half)
end
function to_waves!(a, m::Workspace, x)
    mul!(m.half, m.forward, x)
    @inbounds for j in eachindex(a)
        a[j] = m.half[j] / length(x)
    end
    return a
end
slope!(b, k, a) = (@. b = im * k * a)
mean_product(a, b) = 2real(dot(a, b)) - real(a[1]) * real(b[1])

# Keep the literal powers inside scalar calls. Broadcasting the exponent
# itself allocates two references per power on Julia 1.10 with bounds checks.
_square(x) = x^2
_cube(x) = x^3

function set_depth!(m::Motion, η)
    γ = m.p.γ
    to_points!(m.H, m, η)
    m.H .+= m.p.domain.depth
    all(>(0), m.H) || return false
    @. m.c = γ * _cube(m.H)
    m.p.κ === m.p.k && factor!(m.ring, m.H, m.c, only(m.p.domain.lengths) / length(m.H))
    return true
end

# The velocity u solves ∫ (H u v + γH³ u_x v_x) dx = ∫ H q v dx for every v among the sums of these waves.
function find_velocity!(m::Motion, η, q)
    set_depth!(m, η) || return false
    weigh!(m.b, m, q)
    copyto!(m.q, m.v)
    conjugate_gradients!(m.û, m.b, m, resist!, soften!, m.search) || return false
    to_points!(m.u, m, m.û)
    to_points!(m.v, m, slope!(m.z, m.p.κ, m.û))
    return true
end

# In the other direction q solves the same equation for a given u.
find_variable!(q, m::Motion, u) = conjugate_gradients!(q, resist!(m.b, m, u), m, weigh!, lighten!, m.search)

# These operators act on such a sum and return the part of the image that is one again.
function weigh!(b, m::Motion, a)
    to_points!(m.v, m, a)
    @. m.work = m.H * m.v
    return to_waves!(b, m, m.work)
end
function lighten!(b, m::Motion, a)
    to_points!(m.work, m, a)
    m.work ./= m.H
    return to_waves!(b, m, m.work)
end
function resist!(b, m::Motion, a)
    to_points!(m.work, m, a)
    m.work .*= m.H
    to_waves!(b, m, m.work)
    to_points!(m.work, m, slope!(m.z, m.p.κ, a))
    m.work .*= m.c
    to_waves!(m.z, m, m.work)
    @. b -= im * m.p.κ * m.z
    return b
end
soften!(b, m::Motion, a) = m.p.κ === m.p.k ? by_differences!(b, m, a) : by_waves!(b, m, a)
function by_differences!(b, m::Motion, a)
    to_points!(m.work, m, a)
    solve!(m.work, m.ring)
    return to_waves!(b, m, m.work)
end

# The operator of still water, H by H/d on both sides, stands between its values at the least and the greatest depth.
function by_waves!(b, m::Motion, a)
    d, γ = m.p.domain.depth, m.p.γ
    to_points!(m.work, m, a)
    m.work ./= m.H
    to_waves!(m.z, m, m.work)
    @. m.z *= d / (1 + γ * _square(m.p.κ * d))
    to_points!(m.work, m, m.z)
    m.work ./= m.H
    return to_waves!(b, m, m.work)
end

# Solve A x = b for a symmetric positive A, starting from zero so that the answer depends on b alone.
# The operator P is close to the inverse of A. A power of two takes b near one, so that no square underflows.
function conjugate_gradients!(x::Vector{Complex{T}}, b, m::Workspace, A!, P!, (r, s, d, image)) where {T}
    fill!(x, 0)
    largest = maximum(z -> max(abs(real(z)), abs(imag(z))), b)
    iszero(largest) && return true
    isfinite(largest) || return false
    unit = T(2)^exponent(largest)
    @. r = b / unit
    copyto!(d, P!(s, m, r))
    ρ = mean_product(r, s)
    goal = ρ * (eps(T) / 4)^2
    for _ in 1:4precision(T)
        ρ <= goal && (x .*= unit; return true)
        A!(image, m, d)
        curvature = mean_product(d, image)
        curvature > 0 || return false                           # A is not positive
        α = ρ / curvature
        @. x += α * d
        @. r -= α * image
        P!(s, m, r)
        former, ρ = ρ, mean_product(r, s)
        @. d = s + (ρ / former) * d
    end
    return false
end
