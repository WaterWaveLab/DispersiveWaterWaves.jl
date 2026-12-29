# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Where an equation must not be trusted, what it refuses, and its damping and noise.

@testset "High waves in the equations of one direction" begin
    sea(p, a) = coefficients(p, x -> a * cospi(x / 100))
    long = box(200, 65)
    quiet(p, a) = TimeStepper(p, sea(p, a)).problem.model
    @test_logs quiet(KortewegDeVries(long), 0.2)
    m = @test_logs (:warn, r"because of its height. At the elevation -0.3") quiet(KortewegDeVries(long), 0.3)
    @test 0.1 < m.warn_share < 1 && m.stop_share < 0.1
    @test_throws "because of its height" quiet(KortewegDeVries(long), 0.45)
    @test_logs quiet(KortewegDeVries(long; nonlinearity=:cubic), 0.3)
    @test_logs quiet(KortewegDeVries(long; nonlinearity=:full), 0.6)
    @test_logs evolve!(sea(KortewegDeVries(long), 0.6), KortewegDeVries(long), 0.1; regime_check=:off)
    # The two causes share one pair of numbers, the larger share of each.
    p = KortewegDeVries(box(2π, 65))
    @test_throws "kd = 2" evolve!(coefficients(p, x -> 0.01cos(2x)), p, 1)
end

@testset "A system whose short waves grow" begin
    b = box(20, 129)
    p = WhithamBoussinesq(b, :aceves_sanchez)
    w = coefficients(p, x -> 0.1 + 0.05cospi(x / 5), 0)
    evolve!(w, p, 1)
    low = (; η=coefficients(KortewegDeVries(b), x -> 0.1cospi(x / 5)).η, q=zero(w.q))
    @test_throws "grow, the faster the shorter" evolve!(deepcopy(low), p, 1)
    @test_logs (:warn, r"grow") evolve!(deepcopy(low), p, 0.1; regime_check=:warn)
    @test_logs evolve!(deepcopy(low), p, 0.1; regime_check=:off)
    # No state has such a velocity when the grid holds a wave that neither runs nor stands.
    @test_throws "no velocity variable" coefficients(p, x -> 0.3cospi(x / 5), x -> 0.1sinpi(x / 5))
    @test_throws "grow in still water" Boussinesq(b, (1/6, 0, 0, 1/6))
end

@testset "What is refused" begin
    b = box(20, 65)
    p = Whitham(b)
    w = coefficients(p, x -> 0.1cospi(x / 10))
    @test_throws "write coefficients(p, η)" coefficients(p, 0.1, 0)
    @test_throws "write coefficients(p, η, u)" coefficients(Boussinesq(b), 0.1)
    @test_throws "run one way only" reverse_flow!(w, p)
    @test_throws "waves that run both ways" between_walls(p, w)
    @test_throws "a state (; η) of 33" surface_elevation(p, coefficients(Boussinesq(b), 0.1, 0))
    @test_throws "a state (; η, q) of 33" velocity(Boussinesq(b), w)
    @test_throws ":quadratic, :cubic or :full" Whitham(b; nonlinearity=:quartic)
    @test_throws "name one of :peregrine" Boussinesq(b, :unknown)
    @test_throws "four finite numbers" Boussinesq(b, (0, 0, 1//3))
    @test_throws "b ⩾ 0 and d′ ⩾ 0" Boussinesq(b, (0, 0, 0.5, -1/6))
    @test_throws "name one of :dinvay" WhithamBoussinesq(b, :unknown)
    @test_throws "ε > 0" RegularisedSaintVenant(b; ε=0)
    @test_throws "surface tension ⩾ 0" Whitham(b; surface_tension=-1)
    @test_throws "keep the elevation above" velocity(p, coefficients(p, -1.2))
    @test_throws "finite depth" Whitham(PeriodicBoxDomain(10.0, 9))
end

@testset "Damping and noise in $(sprint(show, make(box(9, 9))))" for make in (Whitham, Boussinesq, WhithamGreenNaghdi)
    ways = make === Whitham ? 1 : 2
    start(p) = ways == 1 ? coefficients(p, x -> 1e-9cospi(x / 5)) : coefficients(p, x -> 1e-9cospi(x / 5), 0)
    p = make(box(20, 33); damping=k -> 0.05k)
    w = start(p)
    evolve!(w, p, 7; rtol=1e-9)
    k = p.k[3]
    ω = frequency(p, k)
    @test w.η[3] ≈ 5e-10 * exp(-0.35k) * (ways == 1 ? cis(-7ω) : cos(7ω)) rtol = 1e-6
    @test_throws "cannot be followed backwards" evolve!(w, p, -1)
    # A pressure on still water gives each direction half of its push.
    n, h = 8193, 1e-4
    p = make(box(4000, n); noise=0.02)
    w = ways == 1 ? coefficients(p, 0) : coefficients(p, 0, 0)
    evolve!(w, p, h; step=h, rng=Xoshiro(3))
    push = 0.02 .* p.k[2:end] .* (ways == 1 ? frequency.(Ref(p), p.k[2:end]) ./ p.k[2:end] ./ 2 : make === Boussinesq ? 1 ./ (1 .+ p.k[2:end] .^ 2 ./ 3) : 1)
    ratio = abs2.(last(w)[2:end]) ./ (push .^ 2 .* h)
    @test abs(sum(ratio) / length(ratio) - 1) < 5 / sqrt(length(ratio))
end
