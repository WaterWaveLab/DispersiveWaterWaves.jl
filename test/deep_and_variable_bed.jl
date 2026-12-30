# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module DeepAndVariableBedTests

using Test, DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers
using DoubleFloats: Double64
using LinearAlgebra: norm, dot
using GenericFFT

const D = DispersiveWaterWaves
const realtypes = (Float32,Float64,Double64,BigFloat)

# Differentiate the box equations in two independent directions. The
# complex step is exact for these quadratic pointwise gradients up to the
# rounding of the real arithmetic. No difference of two large jumps enters.
function box_variations(p,Z0,Z1,dt)
    d,n = size(Z0)
    A,B = zeros(d*n,d*n),zeros(d*n,d*n)
    residual = 0.0
    for i in 1:n
        j = mod1(i+1,n)
        z = (Z0[:,i]+Z0[:,j]+Z1[:,i]+Z1[:,j])/4
        grad = similar(z)
        p.gradS!(grad,z)
        defect = p.M*(Z1[:,i]+Z1[:,j]-Z0[:,i]-Z0[:,j])/(2dt) +
                 p.K*(Z1[:,j]+Z0[:,j]-Z1[:,i]-Z0[:,i])/(2p.dx) - grad
        residual = max(residual,maximum(abs,defect))
        H = zeros(d,d)
        for k in 1:d
            y = complex.(z)
            y[k] += 1e-24im
            out = similar(y)
            p.gradS!(out,y)
            H[:,k] = imag.(out) ./ 1e-24
        end
        @test H ≈ transpose(H) atol=5e-15
        rows = (i-1)*d+1:i*d
        for (l,sign) in ((i,-1),(j,1))
            cols = (l-1)*d+1:l*d
            A[rows,cols] = p.M/(2dt)+sign*p.K/(2p.dx)-H/4
            B[rows,cols] = p.M/(2dt)-sign*p.K/(2p.dx)+H/4
        end
    end
    U,V = zeros(d,n),zeros(d,n)
    U[1,:] = sinpi.(2 .* (1:n) ./ n)
    V[2,:] = cospi.(4 .* (1:n) ./ n)
    tangent(X) = reshape(A \ (B*vec(X)),d,n)
    return residual,U,tangent(U),V,tangent(V)
end

function canonical_rate(p,w)
    P = D.problem(p,w;regime_check=:off)
    r = map(similar,w)
    P.nonlinear!(r,w,0)
    r.η .+= P.linear.b .* w.q
    r.q .+= P.linear.c .* w.η
    return r
end
shift(w,r,h) = map((a,b) -> a .+ h .* b,w,r)

function carrier_checks(P,b)
    p = P(b;κ=1)
    η(x...) = 0.04cos(x[1])+0.025sin(x[end])
    φ(x...) = 0.05sin(x[1])+0.015cos(x[end])
    w = coefficients(p,η,φ)
    @test frequency(p,1) ≈ sqrt(b.gravity)
    @test (frequency(p,1+1e-5)-frequency(p,1-1e-5))/2e-5 ≈ sqrt(b.gravity)/2 rtol=1e-9
    @test size(surface_elevation(p,w)) == b.sizes
    @test iszero(D.problem(p,coefficients(p,0.123)).model.bandwidth)
    length(b.sizes)==2 && @test frequency(p,0.6,0.8) ≈ frequency(p,1)
    E,M = energy(p,w),momentum(p,w)
    @test E ≈ kinetic_energy(p,w)+potential_energy(p,w)
    @test E > 0
    @test !iszero(first(M isa Tuple ? M : (M,)))
    r = canonical_rate(p,w)
    variation = coefficients(p,φ,η)
    pairing(x,y) = real(2dot(x,y)-conj(first(x))*first(y))
    expected = prod(b.lengths)*b.density*(pairing(r.η,variation.q)-pairing(r.q,variation.η))
    slope = (energy(p,shift(w,variation,1e-5))-energy(p,shift(w,variation,-1e-5)))/2e-5
    @test slope ≈ expected atol=1e-10
    @test norm(r.η)>1e-3
    initial = copy(w.η)
    evolve!(w,p,0.12;step=0.01)
    @test norm(initial-w.η)>1e-4
    @test energy(p,w) ≈ E rtol=5e-12
    @test collect(momentum(p,w) isa Tuple ? momentum(p,w) : (momentum(p,w),)) ≈
        collect(M isa Tuple ? M : (M,)) rtol=5e-12
    @test capabilities(p).time_reversible
    reverse_flow!(w,p)
    evolve!(w,p,0.12;step=0.01)
    @test w.η ≈ initial atol=1e-13
    wide = coefficients(p,(x...) -> cos(3x[1]),0)
    @test_throws RegimeValidityError D.problem(p,wide)
    @test_logs (:warn,r"Δk/κ") D.problem(p,wide;regime_check=:warn)
    @test D.problem(p,wide;regime_check=:off).model.bandwidth ≈ 2
end

@testset "Carrier waves, wet columns and material layers" begin
    @testset "Dispersion, energy gradients and translations" begin
        for b in (PeriodicBoxDomain(2π,17; gravity=2,density=3),
                  PeriodicBoxDomain((2π,2π),(9,11); gravity=2,density=3))
            for P in (GeneralizedKleinGordon,DeepSerreGreenNaghdi)
                carrier_checks(P,b)
            end
        end
        p = GeneralizedKleinGordon(PeriodicBoxDomain(2π,17);κ=1)
        a,q = 0.13,0.31
        w = coefficients(p,x->a*cos(x),x->q*sin(x))
        # The cubic cross term integrates to zero for this travelling pair.
        @test energy(p,w) ≈ 2π*(a^2/4 + q^2/4 + 3a^2*q^2/32)
        for k in ((0.,0.),(1.,0.),(3.,-4.),(1e3,0.))
            y = (0.2,-0.8)
            z = D._deep_inverse(k,1.,y)
            @test dot(y,z)>0
            @test collect(z .+ k .* dot(k,z)) ≈ collect(y)
        end
        @test D._deep_inverse((1.,),1.,(1.,)) == (0.5,)
        @test D._deep_inverse((1.,0.),1.,(0.,1.)) == (0.,1.)
        @testset "Finite and infinite depth" begin
            for shape in (17,(9,9)),d in (1.,500.,1000.,Inf)
                L = shape isa Int ? 2π : (2π,2π)
                b = PeriodicBoxDomain(L,shape;depth=d)
                p = ArbitraryDepthVariational(b;κ=1)
                w = coefficients(p,(x...) -> 0.02cos(first(x)),(x...) -> 0.01sin(last(x)))
                @test frequency(p,1) ≈ sqrt(tanh(d))
                @test isfinite(energy(p,w))
                r = canonical_rate(p,w)
                @test all(a -> all(isfinite,a),r)
                if d>=500
                    m = DeepSerreGreenNaghdi(PeriodicBoxDomain(L,shape);κ=1)
                    @test energy(m,w) ≈ energy(p,w)
                    @test all(map(isapprox,canonical_rate(m,w),r))
                end
            end
            b = PeriodicBoxDomain(2π,33;depth=1.5)
            s = SerreGreenNaghdi(b)
            errors = [abs(frequency(ArbitraryDepthVariational(b;κ),0.7)-frequency(s,0.7)) for κ in (0.1,0.01,0.001,1e-7)]
            @test all(diff(errors).<0)
            @test last(errors)<1e-14
            p = ArbitraryDepthVariational(b;κ=1e-7)
            w = coefficients(p,0,x -> 0.04sin(x))
            @test velocity(p,w) ≈ 0.04 .* cos.(surface_nodes(p)) ./ (1+1.5^2/3)
            @test_logs D.problem(p,w)
            @test_throws DomainError coefficients(p,-2,0)
            # At finite amplitude the classical Serre variable is the
            # derivative of the potential conjugate to the elevation.
            w = coefficients(p,x->0.07cos(x),x->0.04sin(x))
            sw = (; w.η,q=im .* s.k .* w.q)
            @test velocity(p,w) ≈ velocity(s,sw) atol=1e-12
            @test energy(p,w) ≈ energy(s,sw) atol=1e-13
            @test momentum(p,w) ≈ momentum(s,sw) atol=1e-13
            a,c = canonical_rate(p,w),canonical_rate(s,sw)
            @test a.η ≈ c.η atol=1e-13
            @test im .* s.k .* a.q ≈ c.q atol=1e-13
        end
    end

    @testset "Local conservation of the box two-form" begin
        b = PeriodicBoxDomain(2π,7)
        for p in (SerreGreenNaghdi(PeriodicBoxDomain(2π,7;depth=1)),
                  DeepSerreGreenNaghdi(b;κ=1),GeneralizedKleinGordon(b;κ=1))
            a = multisymplectic_problem(p)
            d = p isa SerreGreenNaghdi ? 8 : 6
            @test size(a.M)==size(a.K)==(d,d)
            @test a.M == -transpose(a.M) && a.K == -transpose(a.K)
            Z = zeros(d,7)
            Z[1,:] .= p isa SerreGreenNaghdi ? 1 : 0
            Z[2,:] .= 0.02 .* cos.(surface_nodes(p))
            Y = copy(Z)
            h = 0.05
            step!(Y,TimeStepper(a,Y;method=PreissmannBox(tol=1e-13)),h)
            @test norm(Y-Z)>1e-4
            residual,U,U1,V,V1 = box_variations(a,Z,Y,h)
            @test residual<1e-13
            @test norm(U-U1)>0.01 && norm(V-V1)>0.01
            @test maximum(abs,multisymplectic_residual(a,Z,Y,U,U1,V,V1,h)) < 1e-13
            @test maximum(abs,multisymplectic_residual(a,Z,Y,U,U1,V,V,h)) > 1e-4
        end
    end
end

function moving_balance(P)
    b = PeriodicBoxDomain(2π,41;depth=1.2,gravity=2.3,density=3)
    d(x,t) = 1.2+0.15cos(x)+0.06sin(2x+t)
    dt(x,t) = 0.06cos(2x+t)
    dtt(x,t) = -0.06sin(2x+t)
    p = P(b;bathymetry=d,bed_rate=dt,bed_acceleration=dtt)
    t = 0.31
    w = coefficients(p,x->0.02cos(x),x->0.06sin(x);t)
    r = D._bed_rhs(p,w,t)
    h = 1e-5
    work = D._bed_work(p,w;t)
    total = b.density*p.mesh.measure*sum(work.work)
    E(s) = energy(p,shift(w,r,s);t=t+s)
    @test abs(total)>1e-5
    @test (E(h)-E(-h))/(2h) ≈ total atol=5e-9
    if P === ModifiedShallowWater
        function local_energy(s)
            z = shift(w,r,s)
            D._column_energy(p,D._column(p,z,t+s),z)
        end
        E_t = (local_energy(h).-local_energy(-h))./(2h)
        @test maximum(abs,E_t .+ D._bed_div(p,work.flux) .- work.work)<1e-9
    end
    m = volume(p,w;t)
    evolve!(w,p,(t,t+0.02);step=0.005)
    @test volume(p,w;t=t+0.02) ≈ m atol=5e-13
end

@testset "Stationary and moving bottom" begin
    b = PeriodicBoxDomain(2π,41; depth=1)
    @testset "Steep bed and the two head conventions" begin
        p = ModifiedShallowWater(b;bathymetry=x->1+0.28sin(4x))
        for branch in (:subcritical,:supercritical), datum in (:surface,:depth)
            head = datum===:surface ? 0.2 : 1.2
            f = msv_steady_flow(p,0.2,head;branch,datum)
            @test maximum(abs,f.slope)>1
            @test f.slope ≈ 1.12 .*cos.(4 .*f.x) atol=1e-13
            @test f.u .* f.H ≈ fill(0.2,41)
            z = datum===:surface ? f.η : f.H
            @test maximum(abs,z .+ (f.u.^2 .+ f.v.^2)./2 .- head)<2e-14
            @test all(((f.u.^2 .+ f.v.^2) .< f.H) .== (branch===:subcritical))
            w = coefficients(p,f.η,f.u)
            @test velocity(p,w) ≈ f.u
            if datum===:surface
                r = D._bed_rhs(p,w,0)
                @test maximum(abs,r.η)<1e-13
                @test maximum(abs,r.q)<1e-12
            end
        end
        @test_throws DomainError msv_steady_flow(p,3,0.1)
        @test_throws ArgumentError msv_steady_flow(p,0.2,1;branch=:unknown)
        moving_balance(ModifiedShallowWater)
        moving_balance(ModifiedBoussinesq)
    end
    @testset "Scalar pressure and quadratic reconstruction" begin
        p = FNWDBaseModel(b)
        w = coefficients(p,0,sin)
        for z in (-1.,-0.5,0.)
            u,v = subsurface_velocity(p,w,π/2,z)
            @test u ≈ 1-1/6+(z+1)^2/2 atol=2e-13
            @test abs(v)<1e-13
        end
        @test last(subsurface_velocity(p,w,0,-0.2)) ≈ -0.8
        @test_throws DomainError subsurface_velocity(p,w,0,0.1)
        s = SerreGreenNaghdi(b)
        sw = coefficients(s,0,sin)
        @test collect(subsurface_velocity(s,sw,0.3,-0.5)) ≈ [sin(0.3)*(1-1/6+1/8),-0.5cos(0.3)]
        @test length(subsurface_velocity(s,sw,[(0.,-1.),(1.,0.)]))==2
        @test well_posedness_monitor(p,w).minimum ≈ 0.5
        # With zero velocity except for sin x, the flat right side is
        # 2 cos² x, so the pressure is −1/3 − cos(2x)/7.
        P = nonhydrostatic_pressure(p,w)
        @test P.integrated ≈ -1/3 .- cos.(2 .*surface_nodes(p))./7 atol=1e-12
        @test P.bottom ≈ 1.5 .* P.integrated
        d(x) = 1+0.1cos(x)
        p = FNWDBaseModel(b;bathymetry=d)
        w = coefficients(p,0,0)
        a = well_posedness_monitor(p,w)
        @test a.well_posed && a.minimum>0
        @test a.coefficient[1] ≈ 0.5/1.1^3-0.1/(4*1.1^2) atol=1e-12
        @test iszero(nonhydrostatic_pressure(p,w).integrated)
        steep = FNWDBaseModel(b;bathymetry=x->1+0.3cos(4x))
        @test !well_posedness_monitor(steep,w).well_posed
        @test_throws DomainError nonhydrostatic_pressure(steep,w)
        m = FNWDBaseModel(b;bathymetry=d,pressure_solver=false)
        w = coefficients(p,x->0.04sin(x),x->0.02cos(x))
        @test nonhydrostatic_pressure(p,w).integrated ≈ nonhydrostatic_pressure(m,w).integrated atol=1e-11
        @test all(map((a,b) -> isapprox(a,b;atol=1e-11),D._bed_rhs(p,w,0),D._bed_rhs(m,w,0)))
        for c in (:sgn,:mei_lemehaute,:nwogu,:aleshkov,:peregrine)
            p = FNWDBaseModel(b;bathymetry=d,closure=c)
            w = coefficients(p,x->0.01cos(x),x->0.01sin(x))
            r = D._bed_rhs(p,w,0)
            @test abs(sum(r.η))<1e-13
            @test norm(r.q)>1e-5
            @test all(isfinite,nonhydrostatic_pressure(p,w).bottom)
            # Check (1.41) by differentiating the conserved discharge, including U.
            m0 = 1e-5
            integrand = z -> first(D._dispersive_column(p,D._column(p,z,0)).discharge)
            change = (integrand(shift(w,r,m0)).-integrand(shift(w,r,-m0)))./(2m0)
            C = D._column(p,w,0)
            P = nonhydrostatic_pressure(p,w)
            flux = 2 .* only(C.u) .* integrand(w) .- C.H .* only(C.u).^2 .+ C.H.^2 ./ 2 .- P.integrated
            expected = -D._bed_div(p,(flux,)) .+ (C.H.-P.bottom) .* only(C.b)
            @test change ≈ expected atol=2e-9
        end
        p = FNWDBaseModel(PeriodicBoxDomain((2π,2π),(9,9);depth=1))
        w = coefficients(p,0,((x,y)->sin(x),(x,y)->2sin(y)))
        @test collect(subsurface_velocity(p,w,(0.,0.),-0.5)) ≈ [0.,0.,-1.5]
        @test all(isfinite,nonhydrostatic_pressure(p,w).bottom)
    end
    @testset "Intermediate solitary profile and fast relaxation" begin
        b = PeriodicBoxDomain(80.,401;depth=1)
        p = ModifiedBoussinesq(b)
        for a in (0.1,0.3,9/16)
            w,c = solitary_wave(p,a;center=0)
            @test maximum(w.η) ≈ a
            @test c ≈ sqrt(1+a)
            @test velocity(p,w) ≈ c .* w.η ./ (1 .+ w.η)
            for i in (2,4,10,24)
                q = sqrt(a-w.η[i])
                γ = sqrt(a/(a+1))
                β = sqrt(3a)/c
                @test ((c-q)/(c+q))^γ ≈ (sqrt(a)-q)/(sqrt(a)+q)*exp(β*surface_nodes(p)[i]) atol=1e-12
            end
            if a==0.3
                r = D._bed_rhs(p,w,0)
                @test r.η ≈ -c .* only(D._bed_grad(p,w.η)) atol=1e-11
                @test maximum(abs,r.q .+ c .* only(D._bed_grad(p,w.q)))<2e-7
            end
        end
        @test_throws ArgumentError solitary_wave(p,0.57)
        for variant in (:consistent_peregrine,:wnbm,:pelinovsky_zheleznyak)
            c = ModifiedBoussinesq(PeriodicBoxDomain(2π,17;depth=1);variant)
            w = coefficients(c,x->0.01cos(x),0)
            @test all(isfinite,nonhydrostatic_pressure(c,w).integrated)
            evolve!(w,c,0.01;step=0.005)
            @test norm(w.q)>0
        end
        for variant in (:favrie,:escalante)
            errors = [abs(frequency(HyperbolicSGN(b;λ,variant),1)-frequency(SerreGreenNaghdi(b),1))
                      for λ in (10,100,1000,10000)]
            @test all(diff(errors).<0)
            @test last(errors)<first(errors)/900
            m = HyperbolicSGN(PeriodicBoxDomain(2π,17;depth=1);variant)
            w = coefficients(m,x->0.01cos(x),0)
            evolve!(w,m,0.03;step=0.001)
            @test norm(w.q)>0 && norm(w.ζ)>0
        end
    end
    @testset "Equidistribution and grid speed" begin
        x = collect(range(0.,1.;length=65))
        g = AdaptiveMovingGrid(x;α=2)
        η = @. exp(-120*(x-0.4)^2)
        d = 1 .+ 0.1 .* (x .> 0.75)
        r = adapt_grid!(g,η,d;dt=0.2)
        @test all(diff(r.x).>0)
        @test extrema(r.x)==extrema(x)
        @test r.velocity ≈ (r.x.-x)./0.2
        @test minimum(diff(r.x))<0.5/64
        integral = [sum(clamp(z-x[i],0,x[i+1]-x[i])*
                    (1+2*(abs(η[i+1]-η[i])+abs(d[i+1]-d[i]))/(x[i+1]-x[i])) for i in 1:64) for z in r.x]
        @test maximum(diff(integral))-minimum(diff(integral))<2e-14
        @test all(diff(adapt_grid!(g,η,d;dt=0.1,β=2).x).>0)
        @test_throws ArgumentError AdaptiveMovingGrid([0.,1.,1.])
    end
end

@testset "Material layers, pressure and breaking" begin
    b = PeriodicBoxDomain(2π,17;depth=1)
    @testset "Vertical box dispersion and lake at rest" begin
        k = 2.
        errors = Float64[]
        for n in (1,2,4,8,16)
            p = MultilayerNonhydrostatic(b;layers=n)
            ω = frequency(p,k)
            push!(errors,abs(ω-sqrt(k*tanh(k))))
            @test iszero(frequency(p,0))
            @test frequency(p,-k) == ω
            n==1 && @test ω ≈ k/sqrt(1+k^2/4)
            # Compare the pressure solve itself with the dispersion law.
            # A standing cosine starts with zero velocity and acceleration
            # of elevation equal to minus frequency squared times elevation.
            w = coefficients(p,x->1e-6cos(k*x),0)
            r = D._bed_rhs(p,w,0)
            acc = -D._bed_div(p,(vec(sum(r.q;dims=2)),))
            @test acc ≈ -ω^2 .* surface_elevation(p,w) rtol=4e-6
            P = nonhydrostatic_pressure(p,w)
            @test size(P.layers)==(17,n)
            @test P.integrated ≈ vec(sum(P.layers .* D._layer_stack(D._layer_thickness(p,w));dims=2))
            @test !iszero(P.bottom)
        end
        @test all(diff(errors).<0)
        # The vertical transfer gives tanh(2L atanh(kd/(2L))) for kd < 2L.
        # Check the leading second-order error, including its coefficient.
        leading = k^4/(24sqrt(k*tanh(k))*cosh(k)^2)
        @test 16^2 * last(errors) ≈ leading rtol=0.01
        for n in (1,3), nonhydrostatic in (false,true)
            p = MultilayerNonhydrostatic(b;layers=n,nonhydrostatic,bathymetry=x->1+0.2cos(2x))
            w = coefficients(p,0,0)
            @test all(iszero,D._bed_rhs(p,w,0))
            @test iszero(nonhydrostatic_pressure(p,w).layers)
            evolve!(w,p,0.02;step=0.005)
            @test iszero(surface_elevation(p,w)) && iszero(velocity(p,w))
            @test volume(p,w) ≈ 2π
        end
        m = MultilayerNonhydrostatic(b;layers=1,nonhydrostatic=false)
        s = SaintVenant(b)
        η(x) = 0.02cos(x)
        u(x) = 0.03sin(x)
        w,v = coefficients(m,η,u),coefficients(s,η,u)
        evolve!(w,m,0.02;step=0.002)
        evolve!(v,s,0.02;step=0.002,regime_check=:off)
        @test surface_elevation(m,w) ≈ surface_elevation(s,v) atol=1e-13
        @test vec(velocity(m,w)) ≈ velocity(s,v) atol=1e-13
        m = MultilayerNonhydrostatic(b;layers=3)
        w = coefficients(m,η;velocities=(u,0,x->-u(x)))
        E,V = energy(m,w),volume(m,w)
        @test velocity(m,w)[:,3] ≈ -velocity(m,w)[:,1]
        evolve!(w,m,0.03;step=0.003)
        @test volume(m,w) ≈ V atol=2e-13
        @test all(h -> minimum(h)>0,D._layer_thickness(m,w))
        @test energy(m,w) ≈ E rtol=1e-10
    end
    @testset "Supported weight and constrained discharge" begin
        hull(x) = abs(x-π)<1.1 ? 0.5+0.2cos(2x) : 0.
        for dispersive in (false,true)
            p = PressurizedLid(b;lid=hull,bathymetry=x->1+0.1sin(x),dispersive,density_ratio=0.6)
            w = coefficients(p)
            a = nonhydrostatic_pressure(p,w)
            @test a.weight ≈ 0.6*b.density*b.gravity*(2π/17)*sum(hull,surface_nodes(p))
            @test a.force ≈ a.weight
            @test iszero(w.η .+ a.surface ./ b.gravity)
            @test all(iszero,D._bed_rhs(p,w,0))
            initial = deepcopy(w)
            evolve!(w,p,0.02;step=0.002)
            @test w == initial
            wave = coefficients(p,x->0.02sin(x),x->0.03cos(x))
            mask = p.draft .> 0
            @test maximum(abs,D._lid_div(p,D._bed_q(p,wave))[mask])<1e-13
            r = D._bed_rhs(p,wave,0)
            @test maximum(abs,D._lid_div(p,D._bed_q(p,r))[mask])<1e-13
            @test !iszero(r.η) && iszero(r.η[mask])
            @test abs(sum(r.η))<1e-13
        end
    end
    @testset "Onset, dissipative stress and ageing" begin
        η,H = zeros(5),ones(5)
        u = [2.,2.,1.,0.,0.]
        for bm in (RollerBreaking(),EddyViscosityBreaking())
            calm = breaking_onset(bm,η,H,η,1,1)
            @test !any(calm.indicator) && iszero(calm.flux)
            r = breaking_onset(bm,η,H,u,1,1)
            @test any(r.indicator) && !all(r.indicator)
            @test minimum(r.flux)<0 && maximum(r.flux)<=0
            @test minimum(r.viscosity)>=0
            @test any(breaking_onset(bm,[0.,0.,1.,0.,0.],H,η,1,1).indicator)
            a = repeat(η,1,4)
            v = (repeat(u,1,4),a)
            t = breaking_onset(bm,a,ones(5,4),v,(1.,1.),1)
            @test t.indicator[:,1]==r.indicator
            @test t.flux[1][1][:,1] ≈ r.flux
            @test t.flux[1][2]==t.flux[2][1]
        end
        r = breaking_onset(RollerBreaking(),η,H,η,1,1;enstrophy=H,threshold=0.5)
        @test all(r.indicator) && all(r.enstrophy_source .< 0)
        bm = EddyViscosityBreaking()
        @test !any(breaking_onset(bm,η,H,0.4u,1,1).indicator)
        @test any(breaking_onset(bm,η,H,0.4u,1,1;age=5).indicator)
    end
end

function precision_checks(T)
    L = 2T(π)
    b = PeriodicBoxDomain(L,9;depth=T(1),gravity=T(1),density=T(1))
    deep = PeriodicBoxDomain(L,9;depth=T(Inf),gravity=T(1),density=T(1))
    tol = 1000eps(T)
    for p in (GeneralizedKleinGordon(deep;κ=1),DeepSerreGreenNaghdi(deep;κ=1),
              ArbitraryDepthVariational(b;κ=1))
        w = coefficients(p,x->cos(x)/100,x->sin(x)/100)
        @test eltype(w.q) == Complex{T}
        @test energy(p,w) isa T
        @test frequency(p,1) ≈ sqrt(tanh(domain(p).depth)) rtol=tol
        r = canonical_rate(p,w)
        @test all(a -> all(isfinite,a),r)
        @test norm(r.η)>T(1)/1000
    end
    p = FNWDBaseModel(b)
    w = coefficients(p,0,sin)
    P = nonhydrostatic_pressure(p,w)
    @test eltype(P.bottom)==T
    @test P.integrated ≈ -one(T)/3 .- cos.(2 .* surface_nodes(p))./7 atol=tol
    @test first(subsurface_velocity(p,w,T(π)/2,0)) ≈ 4one(T)/3 atol=tol
    @test well_posedness_monitor(p,w).minimum == one(T)/2
    s = ModifiedBoussinesq(b)
    a,c = solitary_wave(s,T(1)/4;center=0)
    @test eltype(a.η)==T && c isa T
    @test maximum(a.η) ≈ T(1)/4 atol=tol
    f = msv_steady_flow(ModifiedShallowWater(b),T(1)/2,T(1)/8)
    @test eltype(f.u)==T && maximum(abs,f.H .- 1)<tol
    m = MultilayerNonhydrostatic(b;layers=2)
    @test frequency(m,1) isa T
    w = coefficients(m,x->cos(x)/100)
    @test eltype(nonhydrostatic_pressure(m,w).bottom)==T
    @test all(a -> all(isfinite,a),D._bed_rhs(m,w,0))
end

@testset "Domains, precision and guards" begin
    @testset "Cartesian coast and closed basin" begin
        for b in (CoastalGridDomain(((0,4),)),BoundedBasinDomain(((0,4),(-2,1));depth=1))
            p = SaintVenant(b;sizes=9,bathymetry=x->1+x/20)
            @test length(surface_nodes(p))==9
            @test all(iszero,D._bed_rhs(p,coefficients(p,0),0))
            w = coefficients(p,x->0.01cos(x))
            V = volume(p,w)
            evolve!(w,p,0.01;step=0.001)
            @test volume(p,w) ≈ V atol=1e-13
            @test norm(w.q)>1e-6
        end
        coast = CoastalGridDomain(((0,4),(0,3)))
        tank = BoundedBasinDomain(((0,4),(0,3),(-2,1));depth=1)
        for p in (ModifiedShallowWater(coast;sizes=(7,5)),FNWDBaseModel(tank;sizes=(7,5)),
                  ModifiedBoussinesq(coast;sizes=(7,5)),HyperbolicSGN(tank;sizes=(7,5)),
                  MultilayerNonhydrostatic(coast;sizes=(7,5),layers=2),
                  PressurizedLid(tank;sizes=(7,5),lid=(x,y)->x<2 && y<1 ? 0.4 : 0.))
            w = coefficients(p,0,(0,0))
            @test size(surface_elevation(p,w))==(7,5)
            @test all(iszero,D._bed_rhs(p,w,0))
            w = coefficients(p,(x,y)->0.01cos(x)*sin(y),(0,0))
            r = D._bed_rhs(p,w,0)
            @test norm(r.q)>1e-5 && norm(r.r)>1e-5
            @test all(a -> all(isfinite,a),r)
            @test capabilities(p).horizontal_dimension==2
        end
        p = SaintVenant(PeriodicBoxDomain((2π,2π),(7,9);depth=1);
                       bathymetry=(x,y,t)->1+0.1t*sin(x+y))
        w = coefficients(p,0,(0,0))
        r = D._bed_rhs(p,w,0)
        @test r.η ≈ [-0.1sin(x+y) for x in first(surface_nodes(p)), y in last(surface_nodes(p))] atol=2e-11
        @test iszero(r.q) && iszero(r.r)
        b = PeriodicBoxDomain((2π,2π),(8,10);depth=1)
        m = ModifiedBoussinesq(b)
        @test frequency(m,3,4) == frequency(m,5)
        @test frequency(MultilayerNonhydrostatic(b),3,4) == frequency(MultilayerNonhydrostatic(b),5)
        w = coefficients(m,0,((x,y)->sin(x),(x,y)->cos(y)))
        u,v,z = subsurface_velocity(m,w,(0.7,0.2),-0.5)
        @test [u,v] ≈ (1-1/6+1/8).*[sin(0.7),cos(0.2)]
        @test z ≈ -0.5*(cos(0.7)-sin(0.2))
    end
    @testset "Scalar arithmetic" begin
        for T in realtypes
            @testset "$T" begin
                precision_checks(T)
            end
        end
    end
    @testset "Invalid input and dissipative options" begin
        b = PeriodicBoxDomain(2π,17;depth=1)
        deep = PeriodicBoxDomain(2π,17;depth=Inf)
        for P in (GeneralizedKleinGordon,DeepSerreGreenNaghdi)
            @test_throws ArgumentError P(b;κ=1)
            @test_throws ArgumentError P(deep;κ=0)
            @test_throws ArgumentError P(deep;κ=Inf)
            @test_throws ArgumentError P(deep;κ=1,regime_check=:force)
            @test_throws ArgumentError P(deep;κ=1,surface_tension=-1)
            @test_throws ArgumentError P(deep;κ=1,damping=-1)
            p = P(deep;κ=1,surface_tension=0.2,damping=0.1)
            @test frequency(p,1) ≈ sqrt(1.2)
            w = coefficients(p,x->0.01cos(x),0)
            E = energy(p,w)
            evolve!(w,p,0.01;step=0.002)
            @test energy(p,w)<E
            @test_throws ArgumentError reverse_flow!(w,p)
            @test_throws ArgumentError multisymplectic_problem(p)
            @test !isnothing(D.problem(P(deep;κ=1,noise=0.01),w).noise)
        end
        p = ArbitraryDepthVariational(b;κ=1)
        @test_throws RegimeValidityError D.problem(p,coefficients(p,x->0.05cos(3x)))
        @test_throws ArgumentError multisymplectic_problem(GeneralizedKleinGordon(
            PeriodicBoxDomain((2π,2π),(9,9));κ=1))
        shallow = SaintVenant(b)
        v = coefficients(shallow,x->0.01sin(2x))
        @test_throws RegimeValidityError D.problem(shallow,v)
        @test_logs (:warn,r"peak has kd") D.problem(shallow,v;regime_check=:warn)
        @test D.problem(shallow,v;regime_check=:off).model.peak_kd ≈ 2
        two = FNWDBaseModel(PeriodicBoxDomain((2π,2π),(9,9);depth=1))
        @test_throws RegimeValidityError D.problem(two,coefficients(two,(x,y)->0.01cos(3x-3y)))
        @test_throws ArgumentError SaintVenant(deep)
        @test_throws ArgumentError SaintVenant(b;friction=-1)
        @test_throws ArgumentError SaintVenant(CoastalGridDomain(((0,1),);coordinates=:spherical))
        @test_throws DomainError coefficients(SaintVenant(b),-1)
        @test_throws ArgumentError FNWDBaseModel(b;closure=:invalid)
        @test_throws ArgumentError FNWDBaseModel(b;β=1.1)
        @test_throws ArgumentError ModifiedBoussinesq(b;variant=:unknown)
        @test_throws ArgumentError HyperbolicSGN(b;λ=0)
        @test_throws ArgumentError HyperbolicSGN(b;variant=:unknown)
        @test_throws ArgumentError MultilayerNonhydrostatic(b;layers=0)
        @test_throws DimensionMismatch coefficients(MultilayerNonhydrostatic(b),0;velocities=(0,))
        @test_throws DomainError coefficients(MultilayerNonhydrostatic(b),-2)
        @test_throws ArgumentError PressurizedLid(b;lid=0.5,density_ratio=1.1)
        @test_throws DomainError PressurizedLid(b;lid=2)
        @test_throws ArgumentError RollerBreaking(friction=-1)
        @test_throws ArgumentError EddyViscosityBreaking(duration_factor=0)
        @test_throws ArgumentError breaking_onset(RollerBreaking(),zeros(4),zeros(4),zeros(4),1,1)
        @test isempty(Test.detect_ambiguities(D;recursive=true))
    end
end

# A checkpoint keeps the initial bandwidth or peak, even after nonlinear
# evolution changes it. A new instance of the same equation is valid too.
function check_resume(p,same,changed,initial)
    for check in (:off,:strict)
        w = deepcopy(initial)
        z = deepcopy(initial)
        evolve!(z,p,0.25;step=1/64,regime_check=check)
        r = evolve!(w,p,0.25;step=1/64,regime_check=check,stop_after=4).restart
        @test_throws ArgumentError evolve!(deepcopy(w),changed,r)
        other = check === :off ? :strict : :off
        @test_throws ArgumentError evolve!(deepcopy(w),p,r;regime_check=other)
        for eq in (p,same)
            v = deepcopy(w)
            evolve!(v,eq,r)
            @test all(reinterpret(UInt8,a) == reinterpret(UInt8,b) for (a,b) in zip(v,z))
        end
    end
end

@testset "Checkpoint identity and time direction" begin
    for build in (GeneralizedKleinGordon,DeepSerreGreenNaghdi,ArbitraryDepthVariational)
        b = PeriodicBoxDomain(2π,9;depth=build === ArbitraryDepthVariational ? 1. : Inf,gravity=1)
        p = build(b;κ=1)
        w = coefficients(p,x -> 0.01cos(x),x -> 0.01sin(x))
        check_resume(p,build(b;κ=1),build(b;κ=2),w)
        damped = build(b;κ=1,damping=1)
        for time in (-1.,(1.,0.))
            @test_throws ArgumentError evolve!(w,damped,time;step=0.01)
        end
        @test_throws ArgumentError evolve!(w,p,0.01;step=true)
    end
    b = PeriodicBoxDomain(8π,9;depth=1,gravity=1)
    for (build,changed) in ((FNWDBaseModel,FNWDBaseModel(b;closure=:nwogu)),
                            (ModifiedShallowWater,ModifiedShallowWater(b;friction=0.1)),
                            (MultilayerNonhydrostatic,MultilayerNonhydrostatic(b;nonhydrostatic=false)))
        p = build(b)
        w = coefficients(p,0,x -> 0.01sin(x/4))
        check_resume(p,build(b),changed,w)
        @test_throws ArgumentError evolve!(w,p,0.01;step=false)
    end
end

@testset "Steady slopes and roots at different origins and scales" begin
    for X in (0.,1e6)
        l,r = X-π,X+π
        dom = CoastalGridDomain(((l,r),);gravity=1.)
        bed(y) = l <= y <= r ? 1+0.1sin(y-X) : error("outside the basin")
        p = ModifiedShallowWater(dom;bathymetry=bed)
        f = msv_steady_flow(p,0.3,0.045;x=[l,X,r])
        @test f.slope ≈ [-0.1,0.1,-0.1] atol=1e-9
        @test f.η[2]+1.01*f.u[2]^2/2 ≈ 0.045 atol=1e-13
        explicit = msv_steady_flow(p,0.3,0.045;x=[X],slope=y -> 0.1cos(y-X))
        @test only(explicit.H) ≈ f.H[2] atol=1e-13
    end
    for L in (2π*1e-6,2π*1e-9)
        p = ModifiedShallowWater(PeriodicBoxDomain(L,17;depth=1);bathymetry=x -> 1+L/(2π)*sin(2π*x/L))
        grid = msv_steady_flow(p,0.3,0.045)
        sample = msv_steady_flow(p,0.3,0.045;x=grid.x[[1,4]])
        @test sample.slope == grid.slope[[1,4]]
        @test sample.H == grid.H[[1,4]]
        @test first(sample.slope) ≈ 1 atol=1e-6
        mixed = msv_steady_flow(p,0.3,0.045;x=[-L/4,0.,L])
        @test mixed.slope[2] == mixed.slope[3] == grid.slope[1]
    end
    for H in (1f-16,1f14,1e-110,1e110)
        p = ModifiedShallowWater(PeriodicBoxDomain(oftype(H,10),9;depth=H,gravity=one(H)))
        f = msv_steady_flow(p,H*sqrt(H)/2,H/8)
        @test all(h -> h/H ≈ one(H),f.H)
        @test all(u -> u/sqrt(H) ≈ one(H)/2,f.u)
    end
end

@testset "Velocity and internal modes on compatible meshes" begin
    b = PeriodicBoxDomain(2π,17;depth=1,gravity=1)
    @test discretization(FNWDBaseModel(b)) isa FourierSpectral
    fd = CompactFD(17;bounds=(0.,2π))
    for disc in (FourierSpectral(),fd)
        p = FNWDBaseModel(b;closure=:peregrine,discretization=disc)
        for η in (0,x -> 0.01sin(x))
            w = coefficients(p,η,x -> 0.001sin(7x))
            @test_throws RegimeValidityError evolve!(w,p,1e-5;step=1e-5,regime_check=:strict)
        end
    end
    p = HyperbolicSGN(b)
    w = coefficients(p,0,0)
    w.ζ .= sin.(7 .* surface_nodes(p))
    @test_throws RegimeValidityError D.problem(p,w;regime_check=:strict)
    for disc in (:oops,CompactFD(17),CompactFD(9;bounds=(0.,2π)),SBPSATFD(17;periodic=false),
                 ChebyshevUltraspherical(17),CompactFD((17,17);bounds=((0.,2π),(0.,2π))))
        @test_throws ArgumentError FNWDBaseModel(b;discretization=disc)
    end
end

@testset "Small elevations, finite frequencies and state readers" begin
    for a in (1f-6,1f-9,1e-20)
        p = MultilayerNonhydrostatic(PeriodicBoxDomain(oftype(a,2π),17;depth=one(a));layers=3)
        for η in (fill(a,17),a .* cos.(surface_nodes(p)))
            @test surface_elevation(p,coefficients(p,η,0)) ≈ η rtol=8eps(typeof(a))
        end
    end
    b = PeriodicBoxDomain(2π,17;gravity=1,depth=1)
    sea = PeriodicBoxDomain(2π,17;gravity=1,depth=Inf)
    k = 1e-180
    @test frequency(HyperbolicSGN(b;λ=1e180),1) ≈ sqrt(3/4)
    @test frequency(GeneralizedKleinGordon(sea;κ=1e180),1) ≈ sqrt(5e179)
    @test frequency(DeepSerreGreenNaghdi(sea;κ=1),k)/k ≈ sqrt(2)
    @test frequency(DeepSerreGreenNaghdi(sea;κ=1e180),k)/1e-270 ≈ sqrt(2)
    for p in (FNWDBaseModel(b),MultilayerNonhydrostatic(b))
        @test frequency(p,k)/k ≈ 1
    end
    for p in (FNWDBaseModel(b),ModifiedShallowWater(b),MultilayerNonhydrostatic(b),
              HyperbolicSGN(b),DeepSerreGreenNaghdi(sea;κ=1))
        @test length(repr(p)) < 140 && !occursin('\n',repr(p))
        for bad in ((1,2,3),NaN,Inf,true)
            @test_throws ArgumentError frequency(p,bad)
        end
        w = coefficients(p,0,0)
        w.q[2] = NaN
        @test_throws ArgumentError velocity(p,w)
        @test_throws ArgumentError surface_elevation(p,w)
    end
    @test_throws ArgumentError FNWDBaseModel(b;β=false)
    @test_throws ArgumentError HyperbolicSGN(b;λ=true)
    @test_throws ArgumentError ModifiedShallowWater(b;friction=true)
    @test_throws ArgumentError GeneralizedKleinGordon(sea;κ=true)
    @test_throws ArgumentError DeepSerreGreenNaghdi(sea;κ=1,surface_tension=false)
end

@testset "Shared breaking rules and closure fields" begin
    for name in (:AbstractBreakingModel,:AbstractBreakingCriterion,:BarthelemyBannerCriterion,
                 :DAlessandroCriterion,:KazoleaRicchiutoCriterion,:breaking_model,
                 :breaking_criterion,:breaking_onset,:zone_froude)
        @test name in names(D)
        @test getfield(D,name) === getfield(WaterWaveBase,name)
    end
    p = SerreGreenNaghdi(PeriodicBoxDomain(20.,32;depth=1))
    @test isnothing(breaking_model(p)) && isnothing(breaking_criterion(p))
    @test RollerBreaking{Float32}(0.35,1.2,0.1) == RollerBreaking(0.35f0,1.2f0,0.1f0)
    @test EddyViscosityBreaking(0.35,0.2,5.) == EddyViscosityBreaking()
    kr = KazoleaRicchiutoCriterion(;slope_onset=0.42,froude_onset=0.8,duration_factor=3)
    @test RollerBreaking(;criterion=kr).froude_onset == 0.8
    @test EddyViscosityBreaking(;criterion=kr).duration_factor == 3
    @test_throws ArgumentError RollerBreaking(;criterion=kr,slope_onset=0.35)
    @test_throws ArgumentError RollerBreaking(;criterion=kr,froude_onset=1.2)
    @test_throws ArgumentError EddyViscosityBreaking(;criterion=kr,duration_factor=5)
    @test_throws ArgumentError EddyViscosityBreaking(;criterion=:slope)
    @test_throws ArgumentError RollerBreaking(;criterion=kr,friction=-1)
    @test_throws ArgumentError EddyViscosityBreaking(;criterion=kr,viscosity_coeff=Inf)
    for T in (Float32,Float64)
        η,H,u = zeros(T,5),ones(T,5),T[2,2,1,0,0]
        a = repeat(η,1,3)
        v = repeat(u,1,3)
        for c in (KazoleaRicchiutoCriterion(T),DAlessandroCriterion(T),BarthelemyBannerCriterion(T)),
            make in (RollerBreaking,EddyViscosityBreaking)
            bm = make(;criterion=c)
            @test bm isa make{T,typeof(c)} && breaking_criterion(bm) === c
            r = breaking_onset(bm,η,H,u,1,1)
            @test r.breaking === r.indicator && r.breaking == r.detection.breaking
            @test any(r.breaking) && !all(r.breaking)
            @test eltype(r.viscosity) == eltype(r.flux) == T
            @test iszero(r.viscosity[.!r.breaking]) && all(>=(0),r.viscosity)
            @test maximum(r.viscosity)>0
            plane = breaking_onset(bm,a,ones(T,5,3),(v,a),(1,1),1)
            @test plane.breaking == repeat(r.breaking,1,3)
            @test plane.viscosity[:,2] ≈ r.viscosity
            @test plane.flux[1][1][:,2] ≈ r.flux
            @test iszero(plane.flux[1][2])
            @test_throws DimensionMismatch breaking_onset(bm,a,H,(v,a),1,1)
            @test_throws ArgumentError breaking_onset(bm,η,H,u,0,1)
            @test_throws ArgumentError breaking_onset(bm,η,H,u,1,-1)
        end
        # A rising face activates the ramp without any slope or fast flow.
        eddy = EddyViscosityBreaking()
        b = breaking_onset(eddy,η,H,u,1,1)
        rate = T[0,0.5,1,0.5,0]
        @test b.viscosity == T(0.2) .* clamp.(rate ./ T(0.65) .- 1,0,1) .* rate
        ramp = T[1.3,0.65,0,0,0]
        crossing = breaking_onset(eddy,η,H,ramp,1,1)
        @test crossing.detection.rate_threshold[1] === T(0.65)
        @test crossing.breaking[1] && iszero(crossing.viscosity[1])
        supplied = EddyViscosityBreaking(;criterion=KazoleaRicchiutoCriterion())
        exact = breaking_onset(supplied,η,H,ramp,1,1)
        @test exact.detection.rate_threshold[1] === 0.65
        @test exact.breaking[1] == (T(0.65) >= 0.65)
        fast = breaking_onset(eddy,η,H,T(0.85).*u,1,1)
        @test fast.viscosity[3] === T(0.2)*((T(0.85)/T(0.65)-1)*T(0.85))
        @test !any(breaking_onset(RollerBreaking(),η,H,T(0.4).*u,1,1).breaking)
        @test any(breaking_onset(RollerBreaking(),η,H,T(0.4).*u,1,1;age=5).breaking)
        @test_throws DimensionMismatch breaking_onset(eddy,η,H,u,1,1;age=zeros(3))
        @test_throws ArgumentError breaking_onset(eddy,η,H,u,1,1;age=-1)
        @test_throws DimensionMismatch breaking_onset(RollerBreaking(),η,H,u,1,1;enstrophy=a)
        r = breaking_onset(RollerBreaking(),η,H,η,1,1;enstrophy=H,threshold=1)
        @test all(r.breaking) && !any(r.detection.breaking)
        zero_limit = EddyViscosityBreaking(;criterion=KazoleaRicchiutoCriterion(T;rate_final=0))
        @test iszero(breaking_onset(zero_limit,η,H,η,1,1;age=5).viscosity)
        front = EddyViscosityBreaking(;criterion=DAlessandroCriterion(T))
        r = breaking_onset(front,η,H,u,1,1;u_ref=T(0.5),depth=H)
        @test r.detection.equivalent_slope == r.detection.bci
        @test r.viscosity[3] ≈ T(0.2)
        @test_throws DimensionMismatch breaking_onset(front,η,H,u,1,1;u_ref=a)
        @test_throws ArgumentError breaking_onset(front,η,H,u,1,1;depth=0)
        crest = EddyViscosityBreaking(;criterion=BarthelemyBannerCriterion(T))
        still = breaking_onset(crest,a,ones(T,5,3),(a,a),1,1)
        @test !any(still.breaking) && iszero(still.detection.index)
        @test !any(breaking_onset(crest,η,H,-u,1,1).breaking)
        @test breaking_onset(crest,η,H,-u,1,1;projection=:norm).detection.index == u
        r = breaking_onset(crest,a,ones(T,5,3),(a,v),1,1;crest_speed=(1,0))
        @test !any(r.breaking)
        r = breaking_onset(crest,a,ones(T,5,3),(a,v),1,1;crest_speed=(1,0),
                           projection=:norm,pressure=1,energy_density=2)
        @test r.detection.index == T(1.5).*v
        @test r.viscosity[1] ≈ T(0.2)*r.detection.margin[1]
        @test_throws ArgumentError breaking_onset(crest,η,H,u,1,1;crest_speed=0)
        @test_throws ArgumentError breaking_onset(crest,η,H,u,1,1;pressure=1)
        @test_throws ArgumentError breaking_onset(crest,η,H,u,1,1;projection=:other)
    end
end
end
