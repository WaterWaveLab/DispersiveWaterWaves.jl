# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# What each equation keeps and what it does not see, whatever the state.

using GenericFFT, DoubleFloats

pairing(a, b) = 2real(sum(conj.(a) .* b)) - real(a[1]) * real(b[1])      # the mean over the box of a product
noisy(p, size, seed) = both(p) ? (; η=rough(p, size, seed), q=rough(p, size, seed + 1)) : (; η=rough(p, size, seed))
double(w) = map(a -> Complex{Double64}.(a), w)
moved(w, s, v) = map((a, b) -> a .+ s .* b, w, v)

@testset "$(sprint(show, make(box(9, 9))))" for make in LADDER
    # The exact rates of change of the kept integrals along the motion, from a rough and high sea.
    p = make(box(12, 21; T=Double64, g=Double64(981)/100, ρ=2))
    w = double(noisy(p, 0.4, 1))
    r = rate(p, w)
    @test iszero(r.η[1]) && (!both(p) || iszero(r.q[1]))
    along(f, v) = (h = Double64(1)/10^10; (f(moved(w, h, v)) - f(moved(w, -h, v))) / 2h)
    kept = conserved_quantities(p, w)
    @test kept.volume ≈ 12 + 12real(w.η[1])
    @test haskey(kept, :circulation) == both(p)
    @test haskey(kept, :energy) == haskey(kept, :momentum) == capabilities(p).conserves_energy
    if capabilities(p).conserves_energy
        # A sum over points that holds a root sees the grid a little. The momentum then changes by as much as the last
        # waves of the grid weigh, while the Hamiltonian of the equations stays exact.
        rooted = p isa DispersiveWaterWaves.OneWay && p.nonlinearity === :full
        c₀, ρ = sqrt(p.domain.gravity * p.domain.depth), p.domain.density
        square(v) = 2c₀ / 3 * (momentum(p, v) - ρ * c₀ * excess_volume(p, v))
        @test abs(along(v -> energy(p, v) - rooted * square(v), r)) < 1e-17
        @test abs(along(v -> momentum(p, v), r)) < (rooted || !iszero(p.τ) ? 1e-3 : 1e-17)
    else
        @test_throws "neither a momentum nor an energy" energy(p, w)
    end

    # The same wave elsewhere, seen in a mirror and in other units.
    p = make(box(12, 33))
    w = noisy(p, 0.15, 3)
    run(p, w, t) = (v = deepcopy(w); evolve!(v, p, t; rtol=1e-10, regime_check=:off); v)
    after = run(p, w, 2)
    difference(v, w) = maximum(map((a, b) -> maximum(abs, a .- b), values(v), values(w)))
    shifted(w, s) = map(a -> a .* cis.(-p.k .* s), w)
    @test difference(run(p, shifted(w, 0.123), 2), shifted(after, 0.123)) < 1e-8
    @test difference(run(p, after, -2), w) < 1e-8
    if both(p)
        mirrored(w) = (; η=conj.(w.η), q=.-conj.(w.q))
        @test difference(run(p, mirrored(w), 2), mirrored(after)) < 1e-9
        @test difference(reverse_flow!(run(p, reverse_flow!(deepcopy(after), p), 2), p), w) < 1e-8
    end
    P = make(box(1200, 33; d=100, g=9.81, ρ=3))
    s = sqrt(9.81 * 100)
    units(w) = map((a, u) -> a .* u, w, both(p) ? (; η=100, q=s) : (; η=100))
    @test difference(run(P, units(w), 200 / s), units(after)) < 1e-6
    capabilities(p).conserves_energy && @test energy(P, units(w)) ≈ 3s^2 * 100^2 * energy(p, w)

    # The velocity is the flux of water over the depth, and a state is found again from its elevation and velocity.
    w = coefficients(make(box(12, 65)), x -> 0.1 + 0.05cospi(x / 6), (both(p) ? (x -> 0.04sinpi(x / 3),) : ())...)
    p = make(box(12, 65))
    rates = rate(p, w)
    flux = coefficients(KortewegDeVries(box(12, 65)), (1 .+ surface_elevation(p, w)) .* velocity(p, w)).η
    @test maximum(abs, rates.η .+ im .* p.k .* flux) < 1e-11
    both(p) && @test velocity(p, w) ≈ 0.04sinpi.(surface_nodes(p) ./ 3) atol = 1e-11
end

@testset "Small waves of $(sprint(show, make(box(9, 9))))" for make in LADDER
    p = make(box(7, 17))
    k = p.k[3]
    ω = frequency(p, k)
    w = both(p) ? coefficients(p, x -> 1e-9cos(k * x), 0) : coefficients(p, x -> 1e-9cos(k * x))
    evolve!(w, p, 3; regime_check=:off)
    @test w.η[3] ≈ 5e-10 * (both(p) ? cos(3ω) : cis(-3ω)) atol = 1e-15
end

@testset "Speeds of small waves" begin
    b, x = box(9, 9), 1.3
    K, τ = tanh(x) / x, 0.2
    for p in (Whitham(b; surface_tension=τ), WhithamGreenNaghdi(b), (WhithamBoussinesq(b, f; surface_tension=τ) for f in (:dinvay, :hur_pandey, :aceves_sanchez))...)
        @test frequency(p, x) ≈ x * sqrt(K * (1 + p.τ * x^2))
    end
    @test frequency(KortewegDeVries(b; surface_tension=τ), x) ≈ x * (1 - 0.4x^2 / 6)
    @test frequency(KortewegDeVries(b), 3) ≈ -1.5
    @test frequency(BenjaminBonaMahony(b; surface_tension=τ), x) ≈ x / (1 + 0.4x^2 / 6)
    @test frequency(Boussinesq(b, (0, 0.1, -0.2, 0.3)), x) ≈ x * sqrt((1 + 0.2x^2) / (1 + 0.1x^2) / (1 + 0.3x^2))
    @test frequency(SerreGreenNaghdi(b; β=2/15, surface_tension=τ), x) ≈ x * sqrt((1 + (1/15 + τ) * x^2) / (1 + 2x^2 / 5))
    # Each expansion agrees with the full equations as far as it claims, also with surface tension.
    exact(k, τ) = sqrt(k * (1 + τ * k^2) * tanh(k))
    for τ in (0, 1//5, 1//2), (make, order) in ((KortewegDeVries, 4), (BenjaminBonaMahony, 4), (Kawahara, 6), (Boussinesq, 4), (SerreGreenNaghdi, 4))
        make === BenjaminBonaMahony && τ > 1//3 && continue
        p = make(PeriodicBoxDomain(big(9), 9; depth=1); surface_tension=τ)
        error(k) = abs(frequency(p, k) / exact(k, τ) - 1)
        h = big(1) / 1000
        @test abs(log2(error(2h) / error(h)) - order) < 1e-3
    end
end

@testset "Long waves of $(sprint(show, make(box(9, 9))))" for make in
        (b -> KortewegDeVries(b; nonlinearity=:full), b -> Whitham(b; nonlinearity=:full), Boussinesq, WhithamBoussinesq, WhithamGreenNaghdi, RegularisedSaintVenant)
    # A wave a million depths long is a simple wave of the shallow water equations, η(x, t) = f(x − V t) with
    # V = 3√(1 + η) − 2 and the velocity 2√(1 + η) − 2.
    L = 1e6
    f(x) = 0.2sinpi(2x / L)
    p = make(box(L, 129))
    w = both(p) ? coefficients(p, f, x -> 2sqrt(1 + f(x)) - 2) : coefficients(p, f)
    t = L / 8
    evolve!(w, p, t; rtol=1e-9)
    for x₀ in (0.1L, 0.35L, 0.8L)
        η = f(x₀)
        x = x₀ + (3sqrt(1 + η) - 2) * t
        @test surface_elevation(p, w, x) ≈ η atol = 1e-7
        @test velocity(p, w, x) ≈ 2sqrt(1 + η) - 2 atol = 1e-7
    end
end
