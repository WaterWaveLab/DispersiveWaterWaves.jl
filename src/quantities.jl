# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The values of a field on the nodes of the grid.
function on_nodes(p::LongWaves{T}, a) where {T}
    n = only(p.domain.sizes)
    half = zeros(Complex{T}, n ÷ 2 + 1)
    copyto!(half, 1, a, 1, length(a))
    return mul!(zeros(T, n), last(real_transforms(T, n)), half)
end

# The value of a field at any place, by the sum of its waves.
function at(p::LongWaves, a, x)
    z, sum = cis(p.k[2] * x), zero(eltype(a))
    for c in Iterators.reverse(a)
        sum = muladd(sum, z, c)
    end
    return 2real(sum) - real(a[1])
end

"""
    surface_elevation(p, w)
    surface_elevation(p, w, x)

Return the elevation `η` of the surface above the still water on the nodes, or
at the places `x`, a number or a list, in metres when the box is given in
metres. A crest may stand between two nodes, where trigonometric Fourier
interpolation ([Shen et al. (2011)](@cite:Shen2011), pp. 25 to 36) evaluates
the same band-limited sum at any gauge location. Close places find its height,
and one place gives the record of a gauge.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(60.0, 256; depth=1, gravity=9.81));

julia> w, c = solitary_wave(p, 0.5; center=30.1);

julia> round(maximum(surface_elevation(p, w)); digits=4)
0.4988

julia> round.(surface_elevation(p, w, [30, 30.1]); digits=4)
2-element Vector{Float64}:
 0.4988
 0.5
```
"""
surface_elevation(p::LongWaves, w) = (check_state(p, w); on_nodes(p, host(w).η))
surface_elevation(p::LongWaves, w, x) = (check_state(p, w); a = host(w).η; map(x -> at(p, a, x), x))

"""
    velocity(p, w)
    velocity(p, w, x)

Return the horizontal velocity `u` (depth-averaged on shallow-water and
Serre–Green–Naghdi models, surface or representative velocity where noted) on
the nodes or at the places `x`, in m/s. In shallow-water and Serre–Green–Naghdi
models it is the flux of water through a vertical section over
the depth `H`, so that `η_t + (H u)_x = 0`. In the fully nonlinear models of
[Serre (1953)](@cite:Serre1953a), [Clamond et al. (2017)](@cite:Clamond2015c),
[Duchêne et al. (2017)](@cite:Duchene2017) and
[Clamond and Dutykh (2018)](@cite:Clamond2018), recovering `u` from `q` solves
the symmetric positive definite dispersive elliptic operator by preconditioned
conjugate gradients ([Hestenes and Stiefel (1952)](@cite:Hestenes1952), p. 411;
[Trefethen and Bau (1997)](@cite:Trefethen1997), p. 299, Theorem 38.5).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 65; depth=1, gravity=9.81));

julia> u = x -> 0.3sinpi(x / 10);

julia> velocity(p, coefficients(p, 0.1, u)) ≈ u.(surface_nodes(p))
true
```
"""
velocity(p::SerreGreenNaghdi, w) = on_nodes(p, moving(p, w).û)
velocity(p::SerreGreenNaghdi, w, x) = (a = moving(p, w).û; map(x -> at(p, a, x), x))

"""
    between_walls(p, w)

Return a new state combining `w` with its reflection to place walls at zero and half the period.
The combined wave has elevation `η(x) + η(−x)` and the velocity `u(x) − u(−x)`. The equations keep
this symmetry, so that no water ever passes `x = 0` or `x = L/2`. Random gusts
would break it, and `noise` must be zero. Start the wave between the walls and
read the answer there. The first node lies at one wall. With an even number `n`
of points the node `n ÷ 2 + 1` lies at the other.

A solitary wave half as high as the depth reaches the wall and climbs to more
than twice its height, approaching the asymptotic three-term run-up of
[Su and Mirie (1980)](@cite:Su1980), p. 519, Eq. (59b), and benchmarked
against the full-Euler reflection calculations of
[Cooker et al. (1997)](@cite:Cooker1997), p. 152, Table 2:

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(80.0, 512; depth=1, gravity=9.81));

julia> w = between_walls(p, solitary_wave(p, 0.5; center=25)[1]);

julia> evolve!(w, p, 4.08);

julia> round(surface_elevation(p, w)[257]; digits=2)
1.15
```
"""
function between_walls(p::LongWaves, w)
    both_ways(p) || throw(ArgumentError("a wall sends waves back, take equations for waves that run both ways"))
    all(iszero, p.noise) || throw(ArgumentError("a random pressure drives water through the walls, set noise to zero"))
    û = flow(p, w)
    return state(p, complex.(2 .* real.(host(w).η)), û .- conj.(û))
end
# The coefficients of the depth-averaged velocity.
flow(p::SerreGreenNaghdi, w) = moving(p, w).û

# The motion at the instant of a state, with the depth and the velocity on the M points.
function moving(p::SerreGreenNaghdi, w)
    check_state(p, w)
    motion, a = Motion(p), host(w)
    find_velocity!(motion, a.η, a.q) || throw(dry(motion))
    return motion
end
dry(motion) = ArgumentError("the depth d + η reaches $(minimum(motion.H)), keep the elevation above −d = $(-motion.p.domain.depth)")

length_of(p) = only(p.domain.lengths)
excess_volume(p::LongWaves, w) = (check_state(p, w); length_of(p) * real(host(w).η[1]))
volume(p::LongWaves, w) = length_of(p) * p.domain.depth + excess_volume(p, w)
function circulation(p::LongWaves, w)
    check_state(p, w)
    return length_of(p) * real(host(w).q[1])
end
# The integral of H u equals the one of H q.
function momentum(p::SerreGreenNaghdi, w)
    check_state(p, w)
    a = host(w)
    return p.domain.density * length_of(p) * (p.domain.depth * real(a.q[1]) + mean_product(a.η, a.q))
end

kinetic_energy(p::SerreGreenNaghdi, w) = p.domain.density * length_of(p) * kinetic(moving(p, w))
potential_energy(p::SerreGreenNaghdi, w) = p.domain.density * length_of(p) * potential(moving(p, w), host(w).η)
function energy(p::SerreGreenNaghdi, w)
    motion = moving(p, w)
    return p.domain.density * length_of(p) * (kinetic(motion) + potential(motion, host(w).η))
end

# Both per unit length and density, from a motion that holds the depth and the velocity.
kinetic(m::Motion) = sum(j -> m.H[j] * m.u[j]^2 + m.c[j] * m.v[j]^2, eachindex(m.H)) / 2length(m.H)
function potential(m::Motion, η)
    p = m.p
    g, d, n = p.domain.gravity, p.domain.depth, length(m.H)
    level = g / 2 * mean_product(η, η)
    p.β > 0 || p.τ > 0 || return level
    to_points!(m.work, m, slope!(m.z, p.k, η))
    p.β > 0 && (level += p.β * g / 4 * sum(j -> (m.H[j] * m.work[j])^2, eachindex(m.H)) / n)
    p.τ > 0 && (level += p.τ * g * d^2 * sum(s -> s^2 / (1 + sqrt(1 + s^2)), m.work) / n)
    return level
end
function hamiltonian(m::Motion{T}, w) where {T}
    find_velocity!(m, w.η, w.q) || return T(NaN)
    return kinetic(m) + potential(m, w.η)
end

"""
    conserved_quantities(p, w)

Return the domain integrals that the closed equations preserve without damping
or forcing (per metre of crest in one dimension, over the periodic rectangle in
two dimensions): `volume`, `momentum`, `circulation`, and `energy` where each
invariant exists for model `p`.

In the equations with every power of the elevation
([Serre (1953)](@cite:Serre1953a); [Clamond et al. (2017)](@cite:Clamond2015c);
[Duchêne et al. (2017)](@cite:Duchene2017); [Clamond and Dutykh (2018)](@cite:Clamond2018))
the momentum is `ρ∫ H u dx` and the energy

```text
ρ ∫ (H u²/2 + (1/6 + β/4) H³ u_x² + g η²/2 + β g H² η_x²/4) dx.
```

The equations of low waves keep a momentum and an energy of their own
([Bona et al. (2002)](@cite:Bona2002); [Dinvay et al. (2019)](@cite:Dinvay2018);
infinitely many higher invariants exist for KdV,
[Miura et al. (1968)](@cite:Miura1968), p. 1205), whose leading terms are those
of the water. Dealiased Fourier Galerkin projection preserves these invariants
exactly in continuous time ([Gottlieb and Orszag (1977)](@cite:Gottlieb1977),
p. 17). Systems without such integrals give the volume and the circulation
alone. Waves that run one way have no circulation of their own. The manual
lists all of them.

The density `ρ` is the one of the box, one by default.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 65; depth=1, gravity=10));

julia> conserved_quantities(p, coefficients(p, x -> 0.1cospi(x / 10), 0)).energy ≈ 0.5
true
```
"""
function conserved_quantities(p::LongWaves, w)
    v = (; volume=volume(p, w))
    Γ = both_ways(p) ? (; circulation=circulation(p, w)) : (;)
    return conservative(p) ? (; v..., momentum=momentum(p, w), Γ..., energy=energy(p, w)) : (; v..., Γ...)
end
