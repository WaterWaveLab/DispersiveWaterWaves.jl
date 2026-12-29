# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "A periodic difference solve" begin
    D = DispersiveWaterWaves
    for T in (Float32, Float64, BigFloat), n in (6, 17)
        h = T(1)/n
        H = [1+cospi(2j*h)/2 for j in 1:n]
        c = H.^3 ./ 3
        v = [sinpi(4j*h) for j in 1:n]
        flux(j) = (c[j]+c[mod1(j+1,n)])*(v[mod1(j+1,n)]-v[j])/(2h^2)
        f = [H[j]*v[j]-flux(j)+flux(mod1(j-1,n)) for j in 1:n]
        ring = D.factor!(D.Ring{T}(n), H, c, h)
        @test all(x -> 0 <= x < 1, ring.ratio[1:end-1])
        @test all(x -> 0 <= x < 1, ring.column[1:end-1])
        @test 0 < ring.last[] < 1/H[end]
        @test maximum(abs, D.solve!(f, ring) - v) <= 12n^2*eps(T)
    end
end

@testset "Two directions of the velocity solve" begin
    D = DispersiveWaterWaves
    p = water(2π, 65)
    w = coefficients(p, x -> cos(x)/2, sin)
    @test w.q[2:4] ≈ -im .* [17,5,1] ./ 24 atol=500eps()
    @test maximum(abs, velocity(p,w) - sin.(surface_nodes(p))) < 1e-13
    @test D.mean_product(w.η, w.η) ≈ 1/8
    m = D.Motion(p)
    @test length(m.H) == 162
    @test D.set_depth!(m, w.η)
    # An arbitrary retained mass vector tests the quadratic form bounds.
    for i in 1:4
        x = rough(p, 1., i)
        r = D.weigh!(similar(x), m, x)
        y = D.lighten!(similar(r), m, r)
        a, b = extrema(m.H)
        @test 1-100eps() <= D.mean_product(r,y)/D.mean_product(r,x) <= (a+b)^2/(4a*b)+100eps()
    end
    @test surface_elevation(p,w,0.23) ≈ cos(0.23)/2
    @test velocity(p,w,0.23) ≈ sin(0.23)
end

@testset "A weak wave over a raised mean" begin
    p = water(20.,65; β=2/15, g=9.81)
    w = coefficients(p, x -> 0.5+0.001cospi(x/10), 0.2)
    a, b = DispersiveWaterWaves.tolerance(p,w,1e-6)
    @test a ≈ 5e-12
    @test b ≈ a*sqrt(9.81)
    p = water(60.,64)
    x = 30+30/64
    w, _ = solitary_wave(p,0.5; center=x)
    miss = 0.5-maximum(surface_elevation(p,w))
    @test 0 < miss < (60/64)^2/32
    @test abs(surface_elevation(p,w,x)-0.5) < miss/100
end
