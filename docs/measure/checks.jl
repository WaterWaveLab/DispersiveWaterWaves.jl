# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Checks
using ..Main: water, record, solitary_wave, cnoidal_wave, coefficients, surface_elevation, velocity, evolve!, reverse_flow!
import DispersiveWaterWaves as D

# Count applications of W in the actual search, once with and once without division by H.
function passes(m, u, precondition!)
    n = Ref(0)
    apply!(b, m, v) = (n[] += 1; D.weigh!(b, m, v))
    D.resist!(m.b, m, D.spectrum(m.p, u, "u"))
    D.conjugate_gradients!(similar(m.b), m.b, m, apply!, precondition!, m.search) || error("mass solve failed")
    return n[]
end

record("inverse", "height,depth ratio,bound,factor,with division,without,velocity error") do row
    p = water(60., 257; β=2/15)
    for a in (0.1, 0.5, 1.2)
        w, _ = solitary_wave(p, a)
        η, u = surface_elevation(p, w), velocity(p, w)
        m = D.Motion(p)
        D.set_depth!(m, w.η)
        l, h = BigFloat.(extrema(m.H))
        bound = (h+l)^2 / (4h*l)
        factor = (sqrt(bound)-1) / (sqrt(bound)+1)
        err = maximum(abs, velocity(p, coefficients(p, η, u)) - u)
        row(a, Float64(h/l), Float64(bound), Float64(factor),
            passes(m, u, D.lighten!), passes(m, u, (b,m,v) -> copyto!(b,v)), err)
    end
end

# Recompute the two residuals in the original angle, over a full period.
function integrals(h, loggap, a, β, γ, n)
    gap = exp(loggap)
    product = (h+a)*h*(h-gap)
    length = excess = zero(h)
    for j in 0:n-1
        rise = a*cospi(BigFloat(j)/n)^2
        H = h+rise
        weight = sqrt((γ*product-β*H^3/2)/(gap+rise))
        length += weight
        excess += (H-1)*weight
    end
    return (2 * BigFloat(π)/n).*[length, excess] .- [16, 0]
end

record("quadrature", "height,speed,change in integrals,surface residual,q residual") do row
    p = water(16., 257; β=2/15)
    β, γ = p.β, p.γ
    for a in (0.1, 0.4, 0.8)
        w, c = cnoidal_wave(p, a; crest=8.)
        h, loggap, reached = D.steady_train(a, 16., β, γ)
        @assert reached == a
        args = BigFloat.((h, loggap, a, β, γ))
        ref = integrals(args..., 8192)
        @assert maximum(abs, ref - integrals(args..., 4096)) < big"1e-24"
        err = maximum(abs, D.misfit(h, loggap, a, 16., β, γ) - ref)
        P, r = D.problem(p, w; regime_check=:off), map(similar, w)
        P.nonlinear!(r, w, 0)
        L = P.linear
        row(a, c, Float64(err), maximum(abs, r.η + L.b .* w.q + im*c .* p.k .* w.η),
            maximum(abs, r.q + L.c .* w.η + im*c .* p.k .* w.q))
    end
end

# A corner at the crest cancels the factor sin(θ) on changing to x = cos(θ).
function corner(n)
    function residual(y)
        h, a = y
        z = h+a
        gap = h-z^2/(6h)
        period = excess = zero(h)
        for j in 0:n
            x = BigFloat(j)/n
            H = h+a*x^2
            weight = sqrt(a*(z^2+z*H+H^2)/(15*(gap+a*x^2)))
            term = weight * (j == 0 || j == n ? 1 : isodd(j) ? 4 : 2)
            period += term
            excess += term*(H-1)
        end
        return (4 .* [period,excess]) ./ (3n) .- [8,0]
    end
    y = D.find_zero(residual, BigFloat[4//5, 57//50])
    @assert maximum(abs, residual(y)) < big"1e-40"
    return y[2]
end


record("tests", "quantity,value") do row
    limit = corner(1024)
    @assert abs(limit-corner(512)) < big"1e-9"
    row("trainLimit", Float64(limit))
    p = water(60., 257; β=2/15)
    w, _ = solitary_wave(p, 0.8)
    m = D.Motion(p)
    D.set_depth!(m, w.η)
    M = length(m.H)
    f = [sinpi(2j/M)+0.3cospi(6j/M) for j in 1:M]
    v = BigFloat.(D.solve!(copy(f), m.ring))
    H, c = BigFloat.(m.H), BigFloat.(m.c)
    link(i,j) = (c[i]+c[j]) * M^2/7200
    jump(i,j) = link(i,j)*(v[i]-v[j])
    err = maximum(j -> abs(H[j]*v[j]+jump(j,mod1(j-1,M))+jump(j,mod1(j+1,M))-f[j]), 1:M)
    row("mesh", M)
    row("ringError", Float64(err))
    p = water(20., 65; β=2/15, g=9.81)
    w = coefficients(p, x -> 0.5+0.001cospi(x/10), 0.2)
    a, b = D.tolerance(p, w, 1e-6)
    row("levelScale", a)
    row("flowScale", b)
    p = water(60., 64)
    x = 30+30/64
    w, _ = solitary_wave(p, 0.5; center=x)
    row("miss", 0.5-maximum(surface_elevation(p, w)))
    row("bound", (60/64)^2/32)
    row("gauge", surface_elevation(p, w, x))
    p = water(60., 257; β=2/15, g=9.81)
    start, _ = solitary_wave(p, 0.5; center=20.)
    w = map(copy, start)
    for _ in 1:2
        evolve!(w, p, 5.; rtol=1e-10)
        reverse_flow!(w, p)
    end
    row("returnLevel", maximum(abs, surface_elevation(p, w)-surface_elevation(p, start)))
    row("returnFlow", maximum(abs, velocity(p, w)-velocity(p, start)))
    for k in 2:3
        x = BigFloat(k)
        row("slow$k", Float64(100*(1-sqrt(x/tanh(x)/(1+x^2/3)))))
    end
end
end
