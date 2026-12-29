# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Room for the products of the equations of low waves, on enough points for the exact mean of a product of all factors
# that occur in the energy.
struct Products{T,P<:LongWaves{T},N,F,B} <: Workspace{T}
    p::P
    H::Vector{T}
    v::Vector{T}
    factors::NTuple{N,Vector{T}}
    half::Vector{Complex{T}}
    forward::F
    backward::B
end
function Products(p::LongWaves{T}) where {T}
    M = enough_points(T, products(p) * (length(p.k) - 1) + 1)
    return Products(p, zeros(T, M), zeros(T, M), multipliers(p), zeros(Complex{T}, M ÷ 2 + 1), real_transforms(T, M)...)
end
workspace(p::LongWaves) = Products(p)
workspace(p::SerreGreenNaghdi) = Motion(p)
Base.deepcopy_internal(m::Products, dict::IdDict) = Products(Base.deepcopy_internal(m.p, dict))

function set_depth!(m::Products, η)
    to_points!(m.H, m, η)
    m.H .+= m.p.domain.depth
    return all(>(0), m.H)
end

# The mean over the box of a (f a) for a multiplier f of the wavenumbers.
weighted_square(a, f) = 2sum(j -> f[j] * abs2(a[j]), eachindex(a, f)) - f[1] * abs2(a[1])

# The flux of water of a model at the instant of a state, which gives the depth-averaged velocity.
function discharge(p, w)
    check_state(p, w)
    m, a = workspace(p), host(w)
    set_depth!(m, a.η) || throw(dry(m))
    r = whole_flux!(map(similar, a), m, a, linear_flux(p))
    return m, r.η
end
function whole_flux!(r, m, w, linear)
    flux!(r, m, w) || return map(x -> fill!(x, NaN), r)
    fields = length(w) == 1 ? values(w) : reverse(values(w))
    foreach((x, L, a) -> (@. x += L * a), values(r), linear, fields)
    return r
end

function velocity(p::LongWaves, w)
    Q = last(discharge(p, w))
    return on_nodes(p, Q) ./ (p.domain.depth .+ on_nodes(p, host(w).η))
end
function velocity(p::LongWaves, w, x)
    Q, η = last(discharge(p, w)), host(w).η
    return map(x -> at(p, Q, x) / (p.domain.depth + at(p, η, x)), x)
end
function flow(p::LongWaves, w)
    m, Q = discharge(p, w)
    to_points!(m.v, m, Q)
    set_depth!(m, host(w).η)
    m.v ./= m.H
    return to_waves!(Q, m, m.v)
end

function integrals(p, w)
    check_state(p, w)
    conservative(p) || throw(ArgumentError(
        "these equations keep neither a momentum nor an energy, only the volume and the circulation"))
    return map(x -> p.domain.density * length_of(p) * x, kept(workspace(p), host(w)))
end
momentum(p::LongWaves, w) = integrals(p, w).momentum
energy(p::LongWaves, w) = integrals(p, w).energy
hamiltonian(m::Products, w) = kept(m, w).energy
