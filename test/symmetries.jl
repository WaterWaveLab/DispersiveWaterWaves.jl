# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# What the equations do not see: the place, the direction, a uniform current and the units.

@testset "For β = $β" for β in (0, 2/15)
    L, n, t = 12.0, 65, 6.0
    p = water(L, n; β)
    w = (; η=rough(p, 0.3, 11), q=rough(p, 0.4, 12))
    run(p, w, t) = (v = deepcopy(w); evolve!(v, p, t; rtol=1e-10); v)
    after = run(p, w, t)
    difference(v, w) = maximum(maximum(abs, a .- b) for (a, b) in zip(v, w))
    shifted(w, s) = map(a -> a .* cis.(-p.k .* s), w)            # by any distance, not only between nodes
    @test difference(run(p, shifted(w, 0.123), t), shifted(after, 0.123)) < 1e-9
    mirrored(w) = (; η=conj.(w.η), q=.-conj.(w.q))
    @test difference(run(p, mirrored(w), t), mirrored(after)) < 1e-9
    carried(w, V) = (q = copy(w.q); q[1] += V; (; η=copy(w.η), q))
    @test difference(run(p, carried(w, 0.7), t), carried(shifted(after, 0.7t), 0.7)) < 1e-8
    back = run(p, reverse_flow!(deepcopy(after), p), t)
    @test difference(reverse_flow!(back, p), w) < 1e-8
    # A laboratory tank, an ocean and centimetres with grams.
    for (length, g) in ((1e-2, 9.81), (4e3, 9.81), (1e2, 981.0))
        speed = sqrt(g * length)
        P = SerreGreenNaghdi(PeriodicBoxDomain(L * length, n; depth=length, gravity=g, density=3); β)
        W = (; η=w.η .* length, q=w.q .* speed)
        later = run(P, W, t * length / speed)
        @test difference((; η=later.η ./ length, q=later.q ./ speed), after) < 1e-8
        @test energy(P, W) ≈ 3 * speed^2 * length^2 * energy(p, w)
        @test momentum(P, W) ≈ 3 * speed * length^2 * momentum(p, w)
    end
end
