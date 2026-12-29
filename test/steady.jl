# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Steady waves of every equation, found by Newton's method or by a formula.

using GenericFFT, DoubleFloats

# A steady wave obeys w_t = −c w_x, here with the whole right side of the equations.
unsteadiness(p, (w, c)) = maximum(map(values(rate(p, w)), values(w)) do r, a
    maximum(abs, @. r + c * im * p.k * a) / maximum(abs, @. c * p.k * a)
end)

@testset "$(sprint(show, make(box(9, 9))))" for make in LADDER
    p = make(box(120, 1025))
    if DispersiveWaterWaves.title(p) in ("Kawahara equation", "regularised Saint-Venant equations, ε = 0.5")
        @test_throws ArgumentError solitary_wave(p, 0.2)
    else
        w, c = solitary_wave(p, 0.2; center=31.3)
        @test unsteadiness(p, (w, c)) < 1e-8
        @test surface_elevation(p, w, 31.3) ≈ 0.2 && 1.08 < c < 1.1000001
    end
    DispersiveWaterWaves.title(p) == "regularised Saint-Venant equations, ε = 0.5" && continue
    p = make(box(12, 129))
    w, c = cnoidal_wave(p, 0.15; waves=2, crest=1)
    η = surface_elevation(p, w, [1, 4])
    @test unsteadiness(p, (w, c)) < 1e-10
    @test η[1] - η[2] ≈ 0.15 && abs(excess_volume(p, w)) < 1e-14
    DispersiveWaterWaves.both_ways(p) && @test abs(sum((1 .+ surface_elevation(p, w)) .* velocity(p, w))) < 1e-11
    # The lowest trains move like small waves.
    k = 2π / 6
    @test cnoidal_wave(p, 1e-5; waves=2)[2] ≈ frequency(p, k) / k rtol = 1e-8
end

@testset "Two ways to one wave" begin
    # Newton's method against the integrals of the Serre equations.
    for β in (0, 2/15)
        p = water(60.0, 513; β)
        for a in (0.1, 0.5)
            (v, V), (w, c) = solitary_wave(p, a; center=20), DispersiveWaterWaves.found_wave(p, a, 20.0, nothing)
            @test c ≈ V rtol = 1e-13
            @test apart(p, v, w) < 1e-12
        end
        p = water(24.0, 257; β)
        (v, V), (w, c) = cnoidal_wave(p, 0.4; waves=3), DispersiveWaterWaves.found_wave(p, 0.4, 0.0, 3)
        @test c ≈ V rtol = 1e-13
        @test apart(p, v, w) < 1e-12
    end
    # Against the formulas for the equations of one direction.
    for make in (KortewegDeVries, BenjaminBonaMahony), τ in (0, 0.2)
        p = make(box(80, 513); surface_tension=τ)
        (v, V), (w, c) = solitary_wave(p, 0.3), DispersiveWaterWaves.found_wave(p, 0.3, 40.0, nothing)
        @test V ≈ 1.15
        @test c ≈ V rtol = 1e-12
        @test apart(p, v, w) < 1e-12
    end
end

@testset "Formulas in fine arithmetic" begin
    T = Double64
    for make in (KortewegDeVries, BenjaminBonaMahony)
        p = make(box(100, 1025; T))
        @test unsteadiness(p, solitary_wave(p, T(1) / 2)) < 1e-23
    end
    for make in (Whitham, WhithamBoussinesq)
        p = make(box(6, 129; T))
        w, c = cnoidal_wave(p, T(1) / 10)
        @test c isa T
        @test unsteadiness(p, (w, c)) < 1e-28
        single = make(box(6, 65; T=Float32))
        v, C = cnoidal_wave(single, 0.1f0)
        @test C isa Float32 && C ≈ Float32(c) && eltype(v.η) == ComplexF32
    end
end

@testset "A depth in which surface tension wins" begin
    # For σ/(ρgd²) > 1/3 the solitary wave is a trough that runs slower than long waves.
    p = KortewegDeVries(box(80, 513); surface_tension=0.5)
    w, c = solitary_wave(p, -0.2)
    @test c ≈ 0.9
    @test unsteadiness(p, (w, c)) < 1e-11
    @test_throws "negative height" solitary_wave(p, 0.2)
    p = SerreGreenNaghdi(box(80, 1025); surface_tension=0.5)
    w, c = solitary_wave(p, -0.2)
    @test c ≈ sqrt(0.8)
    @test unsteadiness(p, (w, c)) < 1e-9
    @test_throws "needs σ/(ρgd²) < 1/3" BenjaminBonaMahony(box(80, 65); surface_tension=0.4)
end

@testset "A fifth-order trough with a formula" begin
    # The wave a sech⁴(κx) of the Kawahara equation exists while the third and fifth derivatives have opposite signs.
    for (T, bound) in ((Float64, 1e-9), (Double64, 1e-25)), τ in (T(35) / 100, T(38) / 100)
        m, h = 1 - 3τ, T(19) / 360 - τ / 12 - τ^2 / 8
        κ, a = sqrt(-m / 312h), -35m^2 / (3042h)
        p = Kawahara(box(T(30) / κ, 1025; T); surface_tension=τ)
        w, c = solitary_wave(p, a; center=15 / κ)
        @test c ≈ 1 - m^2 / (169h) rtol = bound
        @test surface_elevation(p, w) ≈ a .* sech.(κ .* (surface_nodes(p) .- 15 / κ)) .^ 4 rtol = bound
    end
end

@testset "A Boussinesq wave with a formula" begin
    # The theorem of Chen (1998), Appl. Math. Lett. 11(5), p. 46, gives one solitary wave for these four numbers. Its
    # height is d/2, and q stays in proportion to the elevation.
    for (T, bound) in ((Float64, 1e-12), (Double64, 1e-25))
        p = Boussinesq(box(120, 1025; T), (0, 7//30, -2//15, 7//30))
        w, c = solitary_wave(p, T(1) / 2; center=60)
        @test c ≈ sqrt(T(32) / 21) rtol = bound
        @test surface_elevation(p, w) ≈ (@. sech(sqrt(T(15) / 56) * ($(surface_nodes(p)) - 60))^2 / 2) rtol = bound
        @test w.q ≈ sqrt(T(6) / 7) .* w.η rtol = bound
    end
end

@testset "Waves that do not exist" begin
    @test_throws "kd = 1.92 runs as fast as its crest" solitary_wave(Kawahara(box(80, 257)), 0.2)
    @test_throws "have no solitary wave" solitary_wave(RegularisedSaintVenant(box(80, 257)), 0.2)
    @test_throws "have no smooth train" cnoidal_wave(RegularisedSaintVenant(box(80, 257)), 0.2)
    @test_throws "no smooth wave of the height 0.9 depths" solitary_wave(Whitham(box(80, 1025)), 0.9)
    @test_throws "cuts the tails" solitary_wave(Whitham(box(8, 65)), 0.2)
    @test_throws "miss the shape" solitary_wave(Whitham(box(80, 32)), 0.4)
    @test_throws "miss the shape" cnoidal_wave(WhithamBoussinesq(box(40, 9)), 0.4)
end
