# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Damping" begin
    # Low waves decay as they would alone, each at its own rate. Speed and rate are read from the coefficients.
    p = water(20.0, 33; damping=k -> 0.05k, β=2/15)
    w = coefficients(p, x -> 1e-9cospi(x / 10) + 1e-9cospi(3x / 10), 0)
    start = deepcopy(w)
    evolve!(w, p, 7.0; rtol=1e-9)
    for j in (2, 4)
        k = p.k[j]
        @test w.η[j] ≈ start.η[j] * exp(-0.05k * 7) * cos(frequency(p, k) * 7) rtol = 1e-6
    end
    # High waves lose energy and momentum, but neither water nor circulation.
    p = water(12.0, 65; damping=0.1)
    w = (; η=rough(p, 0.3, 21), q=rough(p, 0.4, 22))
    q = [conserved_quantities(p, w)]
    evolve!(w, p, 5.0; observe=(w, t) -> push!(q, conserved_quantities(p, w)))
    @test issorted([x.energy for x in q]; rev=true) && q[end].energy < 0.8q[1].energy
    @test q[end].volume == q[1].volume && q[end].circulation == q[1].circulation
    @test !capabilities(p).conserves_energy && !capabilities(p).time_reversible
end

@testset "Noise" begin
    # After a short step from rest each coefficient of q has the variance (k σ)² h, and the mean stays.
    n, h = 8193, 1e-4
    p = water(400.0, n; noise=0.02)
    w = coefficients(p, 0, 0)
    evolve!(w, p, h; step=h, rng=Xoshiro(3))
    ratio = abs2.(w.q[2:end]) ./ ((0.02 .* p.k[2:end]) .^ 2 .* h)
    @test abs(sum(ratio) / length(ratio) - 1) < 5 / sqrt(length(ratio))
    @test abs(sum(w.q[2:end] ./ abs.(w.q[2:end])) / length(ratio)) < 5 / sqrt(length(ratio))
    @test iszero(w.q[1]) && iszero(w.η[1])
    @test_throws "equal steps" evolve!(w, p, 1.0)
    # The same generator gives the same sea, also across a pause.
    p = water(20.0, 65; noise=k -> 0.05exp(-k^2), damping=0.05)
    a, b = (coefficients(p, x -> 0.1cospi(x / 10), 0) for _ in 1:2)
    evolve!(a, p, 2.0; step=1/32, rng=Xoshiro(7))
    pause = evolve!(b, p, 2.0; step=1/32, rng=Xoshiro(7), stop_after=20).restart
    evolve!(b, p, pause)
    @test a == b
end

@testset "How damping and noise are given" begin
    @test water(10.0, 9; damping=[1, 2, 3, 4]) == water(10.0, 9; damping=k -> k * 10 / 2π)
    @test_throws DimensionMismatch water(10.0, 9; damping=[1, 2, 3])
    @test_throws "nonnegative" water(10.0, 9; noise=-1)
    @test_throws "a function of the wavenumber" water(10.0, 9; noise="strong")
    @test_throws "set damping and noise to zero" reverse_flow!(coefficients(water(10.0, 9), 0, 0), water(10.0, 9; damping=1))
    @test_throws "drives water through the walls" between_walls(water(10.0, 9; noise=1), coefficients(water(10.0, 9), 0.1, 0))
    for time in (-1.0, (1.0, 0.0))
        @test_throws "cannot be followed backwards" evolve!(coefficients(water(10.0, 9), 0.1, 0), water(10.0, 9; damping=1), time)
    end
    @test_throws "without damping and noise" evolve!(coefficients(water(10.0, 9), 0.1, 0), water(10.0, 9; damping=1), 1;
                                                     method=Relaxation(LawsonDP54()))
end
