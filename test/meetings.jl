# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Solitary waves that meet, against another method. Neither the height at the meeting nor the state afterwards has a formula.

# The highest point of a function near x, by Newton's method for its slope.
function summit(value, slope, curvature, x)
    for _ in 1:20
        x -= slope(x) / curvature(x)
    end
    return value(x), x
end

@testset "Two waves of height $(s["height"]) for β = $(s["beta"])" for s in ANSWERS["meeting"]
    p, a, t₁ = water(128.0, s["height"] > 0.3 ? 1025 : 513; β=s["beta"]), s["height"], s["time"]
    one, other = solitary_wave(p, a; center=44)[1], reverse_flow!(solitary_wave(p, a; center=84)[1], p)
    w = between_walls(p, one)
    sum_of_both = coefficients(p, surface_elevation(p, one) + surface_elevation(p, other), velocity(p, one) + velocity(p, other))
    @test apart(p, w, sum_of_both) < 1e-14 && velocity(p, w) ≈ velocity(p, sum_of_both)
    # The surface halfway is symmetric in space. Its rate of change there gives the instant of the highest crest.
    evolve!(w, p, t₁; rtol=1e-9)
    @test at(p, w.η, 64) ≈ s["peak"] atol = 1e-9
    @test abs(at(p, rate(p, w).η, 64)) < 1e-8
    evolve!(w, p, (t₁, 52.0); rtol=1e-9)
    crest, place = summit(x -> at(p, w.η, x), x -> at(p, w.η, x, 1), x -> at(p, w.η, x, 2), 64 + s["place"])
    @test crest ≈ s["crest"] atol = 1e-9
    @test place - 64 ≈ s["place"] atol = 1e-8
    u = DispersiveWaterWaves.moving(p, w).û                     # no water has passed the walls at 0 and 64
    @test abs(at(p, u, 0)) < 1e-13 && abs(at(p, u, 64)) < 1e-13
end

@testset "A high wave overtakes a low one for β = $(s["beta"])" for s in ANSWERS["overtaking"]
    p = water(160.0, 1281; β=s["beta"])
    high, low = solitary_wave(p, 0.5; center=100)[1], solitary_wave(p, 0.1; center=115)[1]
    w = coefficients(p, surface_elevation(p, high) + surface_elevation(p, low), velocity(p, high) + velocity(p, low))
    evolve!(w, p, 120.0; rtol=1e-9)
    @test [at(p, w.η, x) for x in s["x"]] ≈ s["eta"] atol = 1e-8
    u = DispersiveWaterWaves.moving(p, w).û
    @test [at(p, u, x) for x in s["x"]] ≈ s["u"] atol = 1e-8
end

@testset "Two waves of Korteweg and de Vries pass with a known shift" begin
    # From the formula for two solitary waves, the fast one gains ln((κ₁ + κ₂)/(κ₁ − κ₂))/κ₁, the slow one loses as much
    # over κ₂, and both keep their heights. Here κ₁ = 2κ₂.
    p = KortewegDeVries(box(160, 641))
    w = (; η=solitary_wave(p, 0.5; center=40)[1].η + solitary_wave(p, 0.125; center=80)[1].η)
    evolve!(w, p, 440.0; rtol=1e-10, regime_check=:off)
    κ, free = sqrt(3/8), (40 + 1.25 * 440 - 480, 80 + 1.0625 * 440 - 480)
    for (height, there) in ((0.5, free[1] + log(3) / κ), (0.125, free[2] - 2log(3) / κ))
        crest, place = summit(x -> at(p, w.η, x), x -> at(p, w.η, x, 1), x -> at(p, w.η, x, 2), there)
        @test crest ≈ height atol = 1e-8
        @test place ≈ there atol = 1e-6
    end
end
