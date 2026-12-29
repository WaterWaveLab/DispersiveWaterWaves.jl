# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The exact waves against values found without the library, against the equations and in their limits.

decay(a, β) = sqrt(6a / (2 + (2 + 3β) * a))                    # far from the crest the elevation falls like exp(−decay |x|)

@testset "Solitary wave of height $(s["height"])" for s in ANSWERS["solitary"]
    a = s["height"]
    p = water(68 / decay(a, s["beta"]), 1025; β=s["beta"])
    w, c = solitary_wave(p, a; center=0)
    q = conserved_quantities(p, w)
    @test c ≈ s["speed"]
    @test maximum(abs, 1 .+ [at(p, w.η, x) for x in X] .- s["H"]) < 1e-9
    @test abs(excess_volume(p, w) - s["volume"]) < 1e-9
    @test abs(q.momentum - s["momentum"]) < 1e-9
    @test abs(q.circulation - s["circulation"]) < 1e-9
    @test abs(q.energy - s["energy"]) < 1e-9
end

@testset "Train of period $(round(s["length"]; digits=3))" for s in ANSWERS["periodic"]
    p = water(3s["length"], 129; β=s["beta"])
    w, c = cnoidal_wave(p, s["height"]; waves=3)
    q = conserved_quantities(p, w)
    @test c ≈ s["speed"]
    @test at(p, w.η, 0) ≈ s["crest"] - 1
    @test abs(excess_volume(p, w)) < 1e-14 && abs(q.momentum) < 1e-14
    @test q.circulation ≈ 3s["circulation"]
    @test q.energy ≈ 3s["energy"]
    haskey(s, "H") && @test maximum(abs, 1 .+ [at(p, w.η, x) for x in X] .- s["H"]) < 1e-13
end

# A steady wave obeys w_t = −c w_x, here with the whole right side of the equations.
unsteadiness(p, (w, c)) = maximum(zip(rate(p, w), w)) do (r, a)
    maximum(abs, @. r + c * im * p.k * a) / maximum(abs, @. c * p.k * a)
end
highest(ℓ, β) = β == 0 ? 2.0 : DispersiveWaterWaves.steady_train(100.0, ℓ, float(β), 1/3 + β/2)[3]
@testset "Steadiness for β = $β" for β in (0, 0.05, 2/15, 1, 5)
    for (part, most) in ((0.1, 1e-9), (0.5, 1e-9), (0.8, 1e-5))
        a = part * highest(1e3, β)
        p = water(68 / decay(a, β), 1025; β)
        @test unsteadiness(p, solitary_wave(p, a)) < most
        p = water(16.0, 1025; β)
        @test unsteadiness(p, cnoidal_wave(p, part * highest(8.0, β); waves=2, crest=1)) < max(most, 1e-7)
    end
end

@testset "Limits" begin
    p = water(9.0, 65; β=2/15)
    w, c = cnoidal_wave(p, 1e-6; waves=3, crest=0.5)            # a sine wave of small height
    @test c ≈ frequency(p, 2π / 3) / (2π / 3) rtol = 1e-9
    @test surface_elevation(p, w) ≈ 5e-7cospi.(2 .* (surface_nodes(p) .- 0.5) ./ 3) rtol = 1e-5
    # A long train is a row of solitary waves over the depth of its troughs, which moves towards the crests.
    for β in (0, 2/15)
        p = water(80.0, 513; β)
        w, c = cnoidal_wave(p, 0.4)
        h = 1 + at(p, w.η, 40.0)
        @test c / h ≈ sqrt(h + 0.4)
        q = water(80.0 / h, 513; β)
        lone, _ = solitary_wave(q, 0.4 / h; center=0)
        @test 1 .+ surface_elevation(p, w) ≈ h .* (1 .+ surface_elevation(q, lone))
    end
    # The box is as long as wanted, and holds as many crests as asked for.
    @test cnoidal_wave(water(1e4, 8192), 0.5)[2] ≈ sqrt(1.5) rtol = 1e-3
    for β in (0, 2/15), waves in (1, 2)
        p = water(512.0, 2048; β)
        w, _ = cnoidal_wave(p, 0.5; waves)
        η = surface_elevation(p, w)
        @test count(j -> η[j] > 0.2 && η[mod1(j - 1, 2048)] < η[j] > η[mod1(j + 1, 2048)], 1:2048) == waves
        @test abs(excess_volume(p, w)) < 1e-10 && abs(momentum(p, w)) < 1e-10
    end
    # Every height of the classical train exists, also where three thirds of it are a little less than the whole.
    @test cnoidal_wave(water(60.0, 65; d=3.0), 0.9)[2] > 0
end

@testset "Between the nodes" begin
    p = water(60.0, 257)
    w, c = solitary_wave(p, 0.5; center=30.1)
    x = [0.0, 29.95, 30.1, 31.234, 60.0, 90.1]
    η = @. 0.5sech(sqrt(1.5 / 6) * (mod(x, 60) - 30.1))^2
    @test surface_elevation(p, w, x) ≈ η atol = 1e-9
    @test velocity(p, w, x) ≈ c .* η ./ (1 .+ η) atol = 1e-9
    @test surface_elevation(p, w, 30.1) ≈ 0.5 && velocity(p, w, 30.1) ≈ c / 3
    @test surface_elevation(p, w, surface_nodes(p)) ≈ surface_elevation(p, w) atol = 1e-14
    @test velocity(p, w, surface_nodes(p)) ≈ velocity(p, w) atol = 1e-14
end

@testset "Two waves together" begin
    p = water(160.0, 641; β=2/15)
    a, b = solitary_wave(p, 0.5; center=100)[1], solitary_wave(p, 0.1; center=115)[1]
    w = coefficients(p, surface_elevation(p, a) + surface_elevation(p, b), velocity(p, a) + velocity(p, b))
    @test velocity(p, w) ≈ velocity(p, a) + velocity(p, b)
    @test !isapprox(velocity(p, map(+, a, b)), velocity(p, w); atol=1e-5)
end

@testset "What does not exist is refused" begin
    p = water(40.0, 129; β=2/15)
    @test_throws "end at the height 1.449" solitary_wave(p, 1.45)
    @test_throws "positive height" solitary_wave(p, -0.1)
    @test_throws "cuts the tails" solitary_wave(water(10.0, 129), 0.2)
    @test_throws "end near the height 1.36" cnoidal_wave(p, 1.5)
    @test_throws "positive height" cnoidal_wave(p, 0)
    @test_throws "whole number of waves" cnoidal_wave(p, 0.1; waves=0)
    @test_throws "use more than 130 points" cnoidal_wave(p, 0.1; waves=65)
    # Points too far apart are found wherever the crest stands, on a node, halfway or elsewhere.
    for n in (4, 8, 16, 26), center in (0, 40, 40 + 40 / n, 40 + 20 / n)
        @test_throws "miss the shape of this wave" solitary_wave(water(80.0, n), 0.5; center)
        @test_throws "miss the shape of this wave" cnoidal_wave(water(160.0, 2n), 0.5; waves=2, crest=center)
    end
    @test_throws "positive height" solitary_wave(SerreGreenNaghdi(PeriodicBoxDomain(60f0, 128; depth=1)), 1e-50)
    @test_throws "positive height" cnoidal_wave(SerreGreenNaghdi(PeriodicBoxDomain(60f0, 128; depth=1)), 1e-50)
    @test_throws "finite position" solitary_wave(p, 0.2; center=NaN)
    @test_throws "finite position" cnoidal_wave(p, 0.2; crest=Inf)
    @test_throws "finite depth" SerreGreenNaghdi(PeriodicBoxDomain(10.0, 9))
    @test_throws "β ⩾ 0" water(10.0, 9; β=-0.1)
    @test_throws "keep the elevation above" coefficients(p, -1.5, 0)
end
