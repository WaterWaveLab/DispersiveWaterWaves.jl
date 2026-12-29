# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

# The comparisons that every solver of this family passes, with a train of high waves that moves without change.
@testset "Common tests for β = $β" for β in (0, 2//15)
    make(T) = (p = SerreGreenNaghdi(PeriodicBoxDomain(T(8), 65; depth=1, gravity=1); β=T(β)); (p, cnoidal_wave(p, T(1) / 5)[1]))
    function exact(T, t)
        p = first(make(T))
        w, c = cnoidal_wave(p, T(1) / 5)
        return surface_elevation(p, map(a -> a .* cis.(-p.k .* (c * T(t))), w))
    end
    observe(p, w) = surface_elevation(p, w)
    function rest(t)
        p = first(make(Float64))
        w = coefficients(p, 0.1, 0)
        iszero(t) || evolve!(w, p, t)
        return observe(p, w)
    end
    # In a time so short the steps and the grid add less than the rounding of double precision.
    report = check_solver(make; times=(1//65536, 1//32768), exact, atol=T -> T(1) / 10^11, observe,
                          extra=(; well_balanced=check_solution((0, 1, 9), rest, t -> fill(0.1, 65); atol=1e-15)))
    println(report)
    for r in report
        r.name == :precision && haskey(r.data, :errors) && println("Precision ", Float64.(r.data.errors))
    end
    @test passed(report)
    long = check_solution((1, 5, 25), t -> ((p, w) = make(Float64); evolve!(w, p, t); observe(p, w)), t -> exact(Float64, t); atol=1e-6)
    println(long)
    @test passed(long)
end

@testset "A low wave on a strong current or a raised level" begin
    p = water(20.0, 65; β=2/15)
    low() = coefficients(p, x -> 1e-6cospi(x / 5), 0)
    a = low()
    evolve!(a, p, 10.0)
    b = low()
    b.q[1] = 2                                                  # a current of two depths per second
    evolve!(b, p, 10.0)
    b.q .*= cis.(p.k .* 20)
    b.η .*= cis.(p.k .* 20)
    @test maximum(abs, a.η .- b.η) < 1e-11
    # Calm water needs no tolerance from the user, and stays calm.
    for u in (0, 0.7)
        calm = coefficients(p, 0.2, u)
        @test evolve!(calm, p, 100.0).evaluations < 5000
        @test surface_elevation(p, calm) ≈ fill(0.2, 65)
        @test velocity(p, calm) ≈ fill(u, 65) atol = 1e-13
    end
end

@testset "A velocity too small for its square" begin
    for (T, size) in ((Float32, 1f-23), (Float64, 1e-165))
        p = SerreGreenNaghdi(PeriodicBoxDomain(T(20), 65; depth=1, gravity=1); β=T(2) / 15)
        w = coefficients(p, x -> T(0.1) * cospi(x / 10), x -> size * sinpi(x / 10))
        @test velocity(p, w) ./ size ≈ sinpi.(surface_nodes(p) ./ 10)
    end
end

@testset "Pauses" begin
    p = water(12.0, 65; β=2/15)
    a = (; η=rough(p, 0.3, 31), q=rough(p, 0.4, 32))
    b = deepcopy(a)
    whole = evolve!(a, p, (1.0, 4.0); saveat=[2, 3])
    pause = evolve!(b, p, (1.0, 4.0); saveat=[2, 3], stop_after=5)
    c = deepcopy(b)
    rest = evolve!(b, water(12.0, 65; β=2/15), pause.restart)
    @test a == b && [pause.samples; rest.samples] == whole.samples && rest.time == 4
    for other in (water(12.0, 65), water(12.0, 65; β=2/15, g=2.0), water(12.0, 65; β=2/15, damping=0.1), water(13.0, 65; β=2/15))
        @test p != other
        @test_throws "began with another equation" evolve!(deepcopy(c), other, pause.restart)
    end
end

@testset "The calls as the help prints them" begin
    p = water(20.0, 65; β=2/15)
    common = (; regime_check=:strict, method=nothing, saveat=nothing, observe=nothing, stop_after=nothing, max_steps=10^9, rng=Random.default_rng())
    adaptive = (; rtol=1e-6, atol=nothing, first_step=nothing, max_step=nothing, controller=nothing, common...)
    for (short, printed) in (((;), adaptive), ((; step=1/16), (; step=1/16, common...)))
        a, b = (coefficients(p, x -> 0.1cospi(x / 10), 0) for _ in 1:2)
        c = deepcopy(b)
        evolve!(a, p, 2.0; short...)
        evolve!(b, p, 2.0; start_time=0, printed...)
        pause = evolve!(c, p, (0.0, 2.0); merge(printed, (; stop_after=3))...).restart
        run = evolve!(c, p, pause; until=pause.final.t, common...)
        @test a == b == c && run.stepper.method == TimeStepper(p, c; method=nothing).method == LawsonDP54()
    end
end

@testset "Mistakes of a user" begin
    p = water(10.0, 9)
    w = coefficients(p, 0.1, 0)
    @test_throws "9 values" coefficients(water(10.0, 11), zeros(9), 0)
    @test_throws "made by coefficients" evolve!((; η=w.η), p, 1)
    @test_throws "made by coefficients" evolve!(w, water(10.0, 11), 1)
    @test_throws "infinite or undefined" surface_elevation(p, (; η=w.η, q=fill(NaN + 0im, 5)))
    @test_throws "make it real" conserved_quantities(p, (; η=w.η, q=fill(1.0im, 5)))
    dry = (; η=ComplexF64[-1.1, 0, 0, 0, 0], q=w.q)
    @test_throws "the depth d + η reaches -0.1" evolve!(dry, p, 1)
    @test_throws "the depth d + η reaches -0.1" velocity(p, dry)
    @test_throws "a duration, a pair of times or a restart" evolve!(w, p, 1:2)
    # Two currents leave the middle of the box, and the water between them runs out.
    p = water(10.0, 128)
    for steps in ((;), (; step=0.05))
        w = coefficients(p, x -> 0.95cospi(x / 5), x -> -1.6sinpi(x / 5))
        @test_throws "the bed falls dry near x = " evolve!(w, p, 10.0; steps...)
    end
end
