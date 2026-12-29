# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The truncated equations keep volume, circulation, momentum and energy exactly, whatever the state.

using GenericFFT, DoubleFloats
using LinearAlgebra: dot

pairing(a, b) = 2real(dot(a, b)) - real(a[1]) * real(b[1])       # the mean over the box of a product
moved(w, s, v) = map((a, b) -> a .+ s .* b, w, v)

@testset "Instantaneous balances for β = $β" for β in (0, 2/15)
    T = Double64
    p = SerreGreenNaghdi(PeriodicBoxDomain(T(12), 25; depth=T(1), gravity=T(981)/100, density=2); β=T(β))
    w = (; η=Complex{T}.(rough(p, T(6)/10, 1)), q=Complex{T}.(rough(p, T(2), 2)))
    r = rate(p, w)
    along(f, v) = (h = T(1)/10^10; (f(moved(w, h, v)) - f(moved(w, -h, v))) / 2h)
    @test iszero(r.η[1]) && iszero(r.q[1])
    @test abs(along(v -> momentum(p, v), r)) < 1e-18
    @test abs(along(v -> energy(p, v), r)) < 1e-18
    # The rates are the derivatives of the energy, η_t = −∂ₓ δℋ/δq and q_t = −∂ₓ δℋ/δη, so any change of the
    # state changes the energy by the mean product with them.
    δ = (; η=Complex{T}.(rough(p, T(1), 3)), q=Complex{T}.(rough(p, T(1), 4)))
    δ.η[1] = δ.q[1] = 0
    primitive(a) = [zero(a[1]); im .* a[2:end] ./ p.k[2:end]]
    work = 2 * 12 * (pairing(primitive(r.η), δ.q) + pairing(primitive(r.q), δ.η))
    @test along(v -> energy(p, v), δ) ≈ work rtol = 1e-15
end

@testset "Known integrals" begin
    # Water at rest under a cosine, then a uniform current over a flat surface.
    p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 33; depth=2, gravity=9.81, density=1000); β=2/15)
    k = 2π / 20
    q = conserved_quantities(p, coefficients(p, x -> 0.3cos(k * x), 0))
    @test q.volume ≈ 40 && iszero(q.momentum) && iszero(q.circulation)
    level, bend = 9.81 / 2 * 0.3^2 / 2, 2/15 * 9.81 / 4 * (0.3k)^2 * (4 / 2 + 0.3^2 / 8)
    @test q.energy ≈ 1000 * 20 * (level + bend)
    @test potential_energy(p, coefficients(p, x -> 0.3cos(k * x), 0)) ≈ q.energy
    q = conserved_quantities(p, coefficients(p, 0.5, 1.5))
    @test q.volume ≈ 50 && q.momentum ≈ 1000 * 50 * 1.5 && q.circulation ≈ 30
    @test q.energy ≈ 1000 * 20 * (2.5 * 1.5^2 / 2 + 9.81 * 0.5^2 / 2)
    @test kinetic_energy(p, coefficients(p, 0.5, 1.5)) ≈ 1000 * 50 * 1.5^2 / 2
end

@testset "Balances of a run for β = $β" for β in (0, 2/15)
    p = water(12.0, 65; β)
    w = (; η=rough(p, 0.4, 5), q=rough(p, 0.5, 6))
    first = conserved_quantities(p, w)
    drift = map((1e-6, 1e-8)) do rtol
        v = deepcopy(w)
        evolve!(v, p, 20.0; rtol)
        last = conserved_quantities(p, v)
        @test last.volume == first.volume && last.circulation == first.circulation
        max(abs(last.momentum - first.momentum), abs(last.energy - first.energy))
    end
    println("Drift of momentum and energy at 1e-6 and 1e-8 for β = ", β, ": ", drift)
    @test drift[1] < 1e-4 && drift[2] < drift[1] / 20
end
