# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

@testset "The variance of the starting sea" begin
    p = water(2π, 65)
    # Mode 1 is safe, mode 4 is not. The mean and the current do not take part.
    function sea(r)
        w = coefficients(p, 1, 0.5)
        w.η[2], w.η[5] = 3/64, im*r/64
        return w
    end
    solve(r) = evolve!(sea(r), p, 1/128; step=1/128)
    @test passed(check_range(solve, [0, 1], [1.00001, 2]))
    @test solve(1).restart.model.stop_share == 0.1
    w = sea(2)
    old = deepcopy(w)
    @test_throws RegimeValidityError TimeStepper(p, w)
    @test_throws RegimeValidityError evolve!(w, p, (1, 2))
    @test_throws ArgumentError evolve!(w, p, 1; regime_check=:skip)
    @test w == old
    @test_throws ArgumentError evolve!(map(a -> hcat(a, a), w), p, 1)

    # A pause keeps the choice and the initial shares, without another warning.
    start = @test_logs (:warn, r"kd = 4") evolve!(w, p, 1/32; step=1/128, stop_after=2, regime_check=:warn)
    model = start.restart.model
    @test model.regime_check === :warn && model.stop_share == model.warn_share == 4/13
    @test_throws ArgumentError evolve!(w, p, start.restart; regime_check=:off)
    rest = @test_logs evolve!(w, p, start.restart)
    @test rest.restart.model == model
    whole = @test_logs evolve!(old, p, 1/32; step=1/128, regime_check=:off)
    @test whole.restart.model.regime_check === :off && whole.restart.model.stop_share == 4/13
    @test w == old
    @test_throws RegimeValidityError evolve!(w, p, 1/128; step=1/128)
end

@testset "The speed of the chosen equations" begin
    function train(β, j; options...)
        p = water(2π, 65; β)
        w = coefficients(p, x -> cos(j*x)/100, 0)
        return TimeStepper(p, w; options...).problem.model
    end
    band = @test_logs (:warn, r"2.5 per cent") train(0, 2)
    @test band.regime_check === :strict && band.warn_share ≈ 1 && band.stop_share < 1e-28
    @test_logs train(2/15, 2)
    @test_throws RegimeValidityError train(1, 2)
    @test_throws RegimeValidityError train(0, 4)
    @test_logs (:warn, r"2.5 per cent") train(2/15, 4)
    @test_throws RegimeValidityError train(2/15, 6)
    @test train(1, 2; regime_check=:off).stop_share ≈ 1

    for β in (0, 2/15)
        p = water(80.0, 1025; β)
        for w in (first(solitary_wave(p, 0.5)), first(cnoidal_wave(p, 0.3; waves=4)))
            @test TimeStepper(p, w).problem.model.stop_share < 0.1
        end
    end
end

@testset "Many weak waves together, and a flat start" begin
    rng = Xoshiro(18)
    p = water(2π, 4097)
    w = coefficients(p, fill(0.1, 4097), 0)
    @test all(iszero, w.η[2:end])
    w.η[end] = eps()/4
    @test_logs TimeStepper(p, w)
    w.η[2] = 1/64
    w.η[5:104] .= cis.(2π .* rand(rng, 100)) ./ (64 * 29)
    @test_throws RegimeValidityError TimeStepper(p, w)
    w.η[5:104] ./= 2
    @test_logs TimeStepper(p, w)

    p = water(2π, 65; noise=k -> k == 8 ? 0.01 : 0)
    w = coefficients(p, 0, 0)
    a = evolve!(w, p, 1/32; step=1/128, stop_after=1, rng=Xoshiro(3))
    @test a.restart.model.warn_share == a.restart.model.stop_share == 0
    @test_throws RegimeValidityError evolve!(w, p, 1/128; step=1/128)
    @test evolve!(w, p, a.restart).time == 1/32
end

@testset "A wind wave and a long wave in the same depth, $T" for T in (Float32, Float64, BigFloat)
    function start(L)
        p = SerreGreenNaghdi(PeriodicBoxDomain(T(L), 33; depth=T(4000), gravity=T(9.81)))
        w = coefficients(p, x -> cospi(2x/L), 0)
        return TimeStepper(p, w)
    end
    @test passed(check_range(start, [200000], [100]))
end
