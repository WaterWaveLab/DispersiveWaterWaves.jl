# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

# The same sixteen steps in every arithmetic, against 256 bits.
function sixteen(T)
    p = SerreGreenNaghdi(PeriodicBoxDomain(T(12), 33; depth=1, gravity=1); β=T(2) / 15)
    w = coefficients(p, x -> T(3) / 10 * cospi(x / 6) + T(1) / 10 * sinpi(x / 2), x -> T(1) / 5 * cospi(x / 3))
    @test all(a -> eltype(a) == Complex{T}, w)
    evolve!(w, p, T(1) / 2; step=T(1) / 32)
    @test conserved_quantities(p, w).energy isa T
    return w
end
const FINE = sixteen(BigFloat)
@testset "$T" for T in (Float32, Float64, Double64)
    w = sixteen(T)
    e = maximum(maximum(abs, Complex{BigFloat}.(a) .- b) for (a, b) in zip(w, FINE))
    println(T, " differs from 256 bits by ", Float64(e / eps(T)), " units of rounding")
    @test e < 64eps(T)
end

@testset "Exact waves in every arithmetic" begin
    sample(T) = SerreGreenNaghdi(PeriodicBoxDomain(T(60), 65; depth=1, gravity=1); β=T(2) / 15)
    double = sample(Float64)
    single, train = solitary_wave(double, 0.5), cnoidal_wave(double, 0.5; waves=4)
    for T in (Float32, Double64, BigFloat)
        p, rtol = sample(T), 100max(eps(T), eps())
        for ((w, c), (v, V)) in zip((solitary_wave(p, T(1) / 2), cnoidal_wave(p, T(1) / 2; waves=4)), (single, train))
            @test eltype(w.η) == Complex{T} && c isa T
            @test c ≈ V rtol = rtol
            @test surface_elevation(p, w) ≈ surface_elevation(double, v) rtol = rtol
        end
    end
    # The classical solitary wave has a formula.
    p = SerreGreenNaghdi(PeriodicBoxDomain(big(60), 33; depth=1, gravity=1))
    x, κ = surface_nodes(p) .- 30, sqrt(big(3) / 2 / (4 * big(3) / 2))
    @test surface_elevation(p, solitary_wave(p, big(1) / 2)[1]) ≈ sech.(κ .* x) .^ 2 ./ 2 rtol = 1e-28
end

function allocations(T, method)
    p = SerreGreenNaghdi(PeriodicBoxDomain(T(12), 65; depth=1, gravity=1); β=2/15)
    w = coefficients(p, x -> T(3) / 10 * cospi(x / 6), 0)
    return third_step(w, TimeStepper(p, w; method), T(1) / 64)
end
@testset "No memory is taken in a step" begin
    for T in (Float32, Float64), method in (LawsonDP54(), ETDRK43())
        @test iszero(allocations(T, method))
    end
end
