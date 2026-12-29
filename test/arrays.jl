# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using JLArrays

JLArrays.allowscalar(false)
@testset "$T" for T in (Float32, Float64)
    p = SerreGreenNaghdi(PeriodicBoxDomain(T(12), 33; depth=1, gravity=1); β=2/15, damping=0.1)
    a = coefficients(p, x -> 0.2cospi(x / 6), x -> 0.1sinpi(x / 3))
    b = map(JLArray, a)
    @test surface_elevation(p, b) == surface_elevation(p, a) && velocity(p, b) == velocity(p, a)
    @test conserved_quantities(p, b) == conserved_quantities(p, a)
    evolve!(a, p, 1; step=1/32)
    run = evolve!(b, p, 1; step=1/32, saveat=[0.5])
    @test only(run.samples).η isa JLArray
    @test maximum(maximum(abs, Array(y) .- x) for (x, y) in zip(a, b)) < 64eps(T)
end
