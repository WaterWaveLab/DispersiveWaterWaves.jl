# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Steady waves without a formula. In the frame of the wave its fluxes less c times its fields are constant, zero for a
# solitary wave. With the crest at x = 0 the coefficients are real, and Newton's method finds them with the speed c. The
# wave is followed upwards from a low one, on a period and with a number of coefficients of its own, both enlarged until
# nothing is cut. Lengths are in units of the depth here, and speeds in units of √(gd).
struct Steady{T,P,W,L,R}
    p::P
    workspace::W
    linear::L
    w::R                                        # room for a state and its fluxes
    r::R
    alone::Bool                                 # with still water far away, otherwise a train
    a::T                                        # the elevation of the crest, or its height above the trough
end
function Steady(p::LongWaves{T}, alone, a) where {T}
    field() = zeros(Complex{T}, length(p.k))
    w = both_ways(p) ? (; η=field(), q=field()) : (; η=field())
    return Steady(p, workspace(p), linear_flux(p), w, map(similar, w), alone, T(a))
end

# The same equations without losses on a period ℓ with coefficients up to N.
function like(p::LongWaves, ℓ::S, N) where {S}
    box = PeriodicBoxDomain(ℓ, 2N + 1; depth=one(S), gravity=one(S))
    (; k, damping, noise) = setting(box, 0, 0, 0)
    return rebuilt(p, box, k, damping, noise)
end
rebuilt(p::OneWay, box::PeriodicBoxDomain{1,S}, k, damping, noise) where {S} =
    OneWay{S}(p.name, box, p.nonlinearity, p.τ, k, damping, noise)
rebuilt(p::TwoWay{T,Symbol}, box::PeriodicBoxDomain{1,S}, k, damping, noise) where {T,S} =
    TwoWay{S,Symbol}(p.name, box, p.form, p.τ, k, damping, noise)
rebuilt(p::TwoWay{T,NTuple{4,T}}, box::PeriodicBoxDomain{1,S}, k, damping, noise) where {T,S} =
    TwoWay{S,NTuple{4,S}}(p.name, box, p.form, p.τ, k, damping, noise)
rebuilt(p::SerreGreenNaghdi, box::PeriodicBoxDomain{1,S}, k, damping, noise) where {S} =
    SerreGreenNaghdi{S}(p.name, box, p.β, p.γ, p.τ, k, p.κ === p.k ? k : strain(k, one(S)), damping, noise)

# What is left of the equations for the unknowns y, the coefficients of the fields one after the other and the speed.
function (s::Steady{T})(y) where {T}
    n, c = length(s.p.k), y[end]
    foreach((x, j) -> copyto!(x, 1, y, (j - 1) * n + 1, n), values(s.w), 1:length(s.w))
    whole_flux!(s.r, s.workspace, s.w, s.linear)
    e = similar(y)
    foreach((x, r, j) -> (@views @. e[(j-1)*n+1:j*n] = real(r) - c * real(x)), values(s.w), values(s.r), 1:length(s.w))
    crest, trough = ends(view(y, 1:n))
    e[end] = crest - s.a
    if !s.alone                                                 # the mean level is still water, and no water passes on average
        e[end] -= trough
        e[1] = y[1]
        both_ways(s.p) && (e[n+1] = real(s.r.η[1]))
    end
    return e
end
# The values of a sum of cosines at x = 0 and at half its period.
ends(η) = (2sum(η) - η[1], 2sum(j -> isodd(j) ? η[j] : -η[j], eachindex(η)) - η[1])

# Newton's method with a matrix of divided differences in double precision, or nothing when it fails. The matrix is kept
# as long as a step gains a digit, and a finer arithmetic gains the digits of the matrix with every step.
function newton(s::Steady{T}, y) where {T}
    double = T === Float64 ? s : Steady(like(s.p, Float64(only(s.p.domain.lengths)), length(s.p.k) - 1), s.alone, s.a)
    residual = s(y)
    factors, fresh = nothing, false
    for _ in 1:50
        size = norm(residual)
        isfinite(size) || return nothing
        size <= 4eps(T) && return y
        if factors === nothing
            factors, fresh = lu(slopes(double, Float64.(y)); check=false), true
            issuccess(factors) || return nothing
        end
        unit = T(2)^exponent(size)
        trial = y .- unit .* (factors \ Float64.(residual ./ unit))
        after = s(trial)
        gained = norm(after) < size / 10
        # At the rounding errors no step gains anything more.
        !gained && size < 1000eps(T) && return norm(after) < size ? trial : y
        !gained && fresh && !(norm(after) < size) && return nothing
        gained || (factors = nothing)
        (norm(after) < size || fresh) && ((y, residual) = (trial, after))
        fresh = false
    end
    return nothing
end
function slopes(s, y)
    J, h = zeros(length(y), length(y)), cbrt(eps())
    for j in eachindex(y)
        z = y[j]
        y[j] = z + h
        up = s(y)
        y[j] = z - h
        J[:, j] = (up .- s(y)) ./ 2h
        y[j] = z
    end
    return J
end

# The coefficients of the fields in one column each, and back.
columns(s, y) = reshape(view(y, 1:length(y)-1), length(s.p.k), :)

# The wave with enough coefficients for all but the part `cut` of it and a period on which its tails fall to ten times
# that, or nothing when the crest is too sharp for two thousand unknowns. A train keeps its period.
function fitted(s::Steady{T}, y, cut) where {T}
    η = view(y, 1:length(s.p.k))
    ℓ, N = only(s.p.domain.lengths), length(η) - 1
    last = something(findlast(x -> abs(x) > cut * abs(s.a), η), 1)
    more, far = last > N - 2 ? 3N ÷ 2 : last < N ÷ 3 ? max(16, 2last) : N, ℓ
    # An unresolved crest disturbs the tails as well, so that they are judged second.
    if s.alone && last <= N - 2
        reach = findlast(x -> abs(at(s.p, η, x)) > 10cut * abs(s.a), range(zero(ℓ), ℓ / 2; length=101))
        far = reach == 101 ? 3ℓ / 2 : reach < 50 ? ℓ * reach / 80 : ℓ
        far == ℓ || (more = ceil(Int, 5last * far / 4ℓ) + 8)
    end
    most = MOST ÷ length(s.w)
    more = N < most ? min(more, most) : more
    more > most && return nothing
    far == ℓ && more == N && return s, y, true
    next = Steady(like(s.p, far, more), s.alone, s.a)
    z = zeros(T, length(s.w) * (more + 1) + 1)
    z[end] = y[end]
    for (a, b) in zip(eachcol(columns(s, y)), eachcol(columns(next, z)))
        far == ℓ ? copyto!(b, 1, a, 1, min(more, N) + 1) :
            copyto!(b, real.(spectrum(next.p, x -> (r = min(x, far - x); r < ℓ / 2 ? at(s.p, a, r) : zero(r)), "wave")))
    end
    return next, z, false
end

# From one height to another by steps, each from the last wave scaled up. The height reached is that of the answer.
function climb(s, y, a)
    rise = abs(s.a) / 2
    while s.a != a
        h = abs(a - s.a) <= rise ? a : s.a + copysign(rise, a)
        z = y .* (h / s.a)
        z[end] = 1 + (y[end] - 1) * h / s.a
        next, z = settled(Steady(s.p, s.workspace, s.linear, s.w, s.r, s.alone, h), z, ROUGH)
        if z === nothing
            rise /= 4
            rise < abs(s.a) / 500 && return s, y
        else
            s, y, rise = next, z, min(2rise, abs(h))
        end
    end
    return s, y
end
const ROUGH, MOST = 1e-7, 2000
# Solve and enlarge in turn until the wave fits, or nothing.
function settled(s, y, cut)
    for _ in 1:15
        y = newton(s, y)
        found = y === nothing ? nothing : fitted(s, y, cut)
        found === nothing && return s, nothing
        s, y, done = found
        done && return s, y
    end
    return s, nothing
end

# A low wave of either kind, from the balance of Korteweg and de Vries or from the free waves.
function low_solitary_wave(p, a, m)
    h = min(abs(a), 0.15)
    κ(h) = sqrt(3h / 4abs(m))
    while abs(speed(p, κ(h)) - (1 - m * κ(h)^2 / 6)) > abs(m) * κ(h)^2 / 30
        h /= 2
    end
    q = like(p, 24 / κ(h), 64)
    η = real.(spectrum(q, x -> copysign(h, a) * sech(κ(h) * min(x, 24 / κ(h) - x))^2, "wave"))
    c = 1 + copysign(h, a) / 2
    return Steady(q, true, copysign(h, a)), both_ways(p) ? [η; c .* η; c] : [η; c]
end
function low_train(p, a, ℓ)
    x = 2π / ℓ
    h = min(a, 0.02 * min(1, x^2))
    s = Steady(like(p, ℓ, 24), false, h)
    c = speed(p, x)
    y = zeros(length(s.w) * 25 + 1)
    y[2], y[end] = h / 4, c
    both_ways(p) && (y[27] = c * y[2] / first(s.linear)[2])
    return s, y
end

# The steady wave of the height a, all in units of the depth, to the last digits of its numbers, at most thirty, or as far
# as two thousand unknowns allow. A height below a in the answer means that the smooth waves end there.
function steady_wave(p::LongWaves{T}, a, ℓ, m) where {T}
    S = promote_type(T, Float64)
    s, y = isnothing(ℓ) ? low_solitary_wave(p, Float64(a), Float64(m)) : low_train(p, Float64(a), Float64(ℓ))
    s, y = settled(s, y, ROUGH)
    y === nothing && return s, y
    s, y = climb(s, y, Float64(a))
    s.a == Float64(a) || return s, y
    s, y = sharpened(s, y, ROUGH, 100eps())
    S === Float64 && return s, y
    t = Steady(like(p, S(something(ℓ, only(s.p.domain.lengths))), length(s.p.k) - 1), s.alone, S(a))
    z = newton(t, S.(y))
    return z === nothing ? (t, S.(y)) : sharpened(t, z, 100eps(), max(100eps(S), S(1e-30)))
end
function sharpened(s, y, cut, goal)
    while cut > goal
        cut = max(goal, cut / 1000)
        t, z = settled(s, y, cut)
        z === nothing && break
        s, y = t, z
    end
    return s, y
end
