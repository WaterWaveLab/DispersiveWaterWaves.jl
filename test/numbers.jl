# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The equations of the ladder in every arithmetic, on arrays of another kind and after a pause.

using JLArrays, GenericFFT

@testset "Every arithmetic for $(sprint(show, make(box(9, 9))))" for make in (b -> Whitham(b; nonlinearity=:full), WhithamBoussinesq, b -> SerreGreenNaghdi(b; β=2//15, surface_tension=1//10))
    function eight(T)
        p = make(box(12, 33; T))
        args = DispersiveWaterWaves.both_ways(p) ? (x -> T(1) / 5 * cospi(x / 3),) : ()
        w = coefficients(p, x -> T(1) / 5 * cospi(x / 6) + T(1) / 20 * sinpi(x / 2), args...)
        evolve!(w, p, T(1) / 4; step=T(1) / 32)
        return p, w
    end
    fine = last(eight(BigFloat))
    for T in (Float32, Float64)
        p, w = eight(T)
        @test maximum(map((a, b) -> maximum(abs, a .- b), values(w), values(fine))) < 64eps(T)
        @test iszero(third_step(w, TimeStepper(p, w), T(1) / 64))
    end
    # Arrays that live elsewhere give the same numbers.
    p, w = eight(Float64)
    v = map(JLArray, w)
    @test surface_elevation(p, v) == surface_elevation(p, w) && velocity(p, v) == velocity(p, w)
    @test conserved_quantities(p, v) == conserved_quantities(p, w)
    evolve!(w, p, 1; step=1/32)
    evolve!(v, p, 1; step=1/32)
    @test maximum(map((a, b) -> maximum(abs, a .- Array(b)), values(w), values(v))) < 1e-14
    # A pause changes nothing, and another equation does not take over.
    a, b = deepcopy(w), deepcopy(w)
    evolve!(a, p, 2.0)
    pause = evolve!(b, p, 2.0; stop_after=3).restart
    @test_throws "began with another equation" evolve!(deepcopy(b), make(box(12, 33; g=2)), pause)
    evolve!(b, p, pause)
    @test a == b
end
