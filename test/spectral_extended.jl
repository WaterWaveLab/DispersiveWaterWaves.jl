# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module SpectralExtendedTests

using Test, GenericFFT, DoubleFloats, WaterWaveBase, WaveTimeSteppers
import DispersiveWaterWaves
const W = DispersiveWaterWaves
for (name,file) in ((:GeneralizedSGN,"gsgn_2d"),(:CubicWhitham,"whitham_community"),(:Gardner,"community_models"))
    isdefined(W,name) || Base.include(W,joinpath(@__DIR__,"..","src",file*".jl"))
end
using DispersiveWaterWaves
const forms = (:dinvay,:right_left,:aceves_sanchez,:hur_pandey,:matsuno)
line(L=40.0,n=33) = PeriodicBoxDomain(L,n;depth=1,gravity=1,density=1)
square(L=40.0,n=13) = PeriodicBoxDomain((L,L),(n,n);depth=1,gravity=1,density=1)
rate(p,w) = W._rhs(p,W._quadrature(p),w)
distance(u,v) = maximum(maximum(abs,a .- b) for (a,b) in zip(u,v))

function precision_case(T)
    b = square(T(16),7)
    bed(x,y) = sinpi(x/8)*cospi(y/8)/5
    f(x,y) = cospi((x+y)/8)/25
    u(x,y) = sinpi(x/8)/17
    v(x,y) = cospi(x/8)/31
    p = GeneralizedSGN(b;β1=2//15,β2=2//15,topography=bed)
    @test p isa W.AbstractDispersiveProblem{2,T}
    @test W.discretization(p) isa W.FourierSpectral
    @test all(iszero,rate(p,coefficients(p,0,0)))
    X,Y = surface_nodes(p)
    @test bathymetry(p) ≈ [1-bed(x,y) for x in X,y in Y] rtol=40eps(T)
    w = coefficients(p,f,u,v)
    @test all(a -> eltype(a) == Complex{T},w)
    @test surface_elevation(p,w) ≈ [f(x,y) for x in X,y in Y] rtol=40eps(T)
    a,bv = velocity(p,w)
    @test a ≈ [u(x,y) for x in X,y in Y] rtol=100eps(T)
    @test bv ≈ [v(x,y) for x in X,y in Y] rtol=100eps(T)
    @test surface_elevation(p,w,1,2) ≈ f(T(1),T(2)) atol=40eps(T)
    @test last(velocity(p,w,1,2)) ≈ v(T(1),T(2)) atol=40eps(T)
    z = conserved_quantities(p,w)
    @test z.energy isa T
    @test !hasproperty(z,:momentum)
    @test z.energy ≈ kinetic_energy(p,w)+potential_energy(p,w) rtol=10eps(T)
    evolve!(w,p,T(1)/32;step=T(1)/128)
    @test volume(p,w) == z.volume
    @test energy(p,w) ≈ z.energy rtol=max(64eps(T),T(1e-16))
    @test frequency(WhithamGreenNaghdi(b),T(3),T(4)) ≈ sqrt(5tanh(T(5))) rtol=16eps(T)
    return w
end

@testset "Fourier models on periodic domains" begin
    @testset "Generic transforms, rotational flow and the lake at rest" begin
        reference = precision_case(BigFloat)
        for T in (Float32,Float64,Double64)
            v = precision_case(T)
            @test distance(reference,map(a -> Complex{BigFloat}.(a),v)) < 50eps(T)
        end
    end

    @testset "Linear symbols and the two Serre parameters" begin
        b,B = line(),square()
        for k in (0.0,1e-6,0.4,1.0,3.0,12.0)
            @test frequency(GeneralizedSGN(b),k) ≈ k/sqrt(1+k^2/3)
            @test frequency(GeneralizedSGN(b;β1=2//15,β2=2//15),k) ≈ k*sqrt((15+k^2)/(15+6k^2))
            @test frequency(GeneralizedSGN(B;β1=-7//15,β2=1//5),k) ≈ k
            @test frequency(GeneralizedSGN(B;β1=1//5,β2=1//4),k) ≈ k*sqrt((1+k^2/8)/(1+13k^2/30))
            @test frequency(SerreGreenNaghdi(B;β=1//8),k) ≈ frequency(SerreGreenNaghdi(b;β=1//8),k)
            @test frequency(Boussinesq(B),k) ≈ frequency(Boussinesq(b),k)
            β = adaptive_beta(k)
            @test 0 < β <= 2/15
            c = iszero(k) ? 1.0 : sqrt(tanh(k)/k)
            @test adaptive_beta(;phase_speed=c,depth=1,gravity=1) ≈ β atol=2e-14
            @test frequency(GeneralizedSGN(b;β1=β,β2=β),k) ≈ sqrt(k*tanh(k))
        end
        p = GeneralizedSGN(b;adaptive_beta=true)
        w = coefficients(p,x -> 0.01cospi(x/2)+0.04cospi(x/5),0)
        @test adaptive_beta(p,w) ≈ adaptive_beta(π/5)
        @test !hasproperty(conserved_quantities(p,w),:energy)
        @test velocity(p,w) == zeros(33)
        for model in (CubicWhitham,SqrtWhitham,WhithamOstrovsky,WhithamKP,WhithamGreenNaghdi)
            two = model in (WhithamKP,WhithamGreenNaghdi)
            dom = PeriodicBoxDomain(two ? (40.,40.) : 40.,two ? (13,13) : 33;depth=1.5,gravity=9.81,density=1025)
            p = model(dom;surface_tension=0.075)
            for k in (0.001,0.5,10.)
                @test frequency(p,k) ≈ sqrt((9.81k+0.075k^3/1025)*tanh(1.5k))
            end
        end
        for f in forms, B in (b,square())
            p = BidirectionalWhitham(B,f;surface_tension=0.1)
            @test frequency(p,5) ≈ sqrt((5+0.1*5^3)*tanh(5))
            length(B.sizes) == 2 && @test frequency(p,3,4) ≈ frequency(p,5)
        end
        for Ω in (-2.,0.,3.)
            ω = frequency(CubicWhitham(b;vorticity=Ω,surface_tension=0.2),1.2)
            @test ω^2+Ω*tanh(1.2)*ω ≈ (1.2+0.2*1.2^3)*tanh(1.2)
        end
        @test frequency(FractionalKdV(b;α=2),0.8) ≈ frequency(KortewegDeVries(b),0.8)
        @test frequency(FractionalKdV(b;α=1),0.8) ≈ 0.8*(1-0.8/6)
        @test frequency(FornbergWhitham(b),2) ≈ 2/5
        @test frequency(ExtendedKdVWhitham(b),2) ≈ 2/sqrt(1+4/3)
        @test frequency(MadsenSorensen(b),2) ≈ 2sqrt(19/39)
        @test imag(frequency(KaupBoussinesq(b),2)) ≈ 2/sqrt(3)
        @test frequency(CamassaHolm(b;κ=0.3),2) ≈ 1.2/5
        @test frequency(TwoComponentCamassaHolm(b;vorticity=1),2) ≈ (sqrt(21)-1)/5
        @test frequency(KadomtsevPetviashvili(B),1,2) ≈ 5/6+2
        @test frequency(KadomtsevPetviashvili(B;kind=:KPI),1,2) ≈ 5/6-2
    end

    @testset "Vertical approximation and full Euler dispersion" begin
        b = line()
        for n in 1:3
            p = IsobeKakinuma(line(big"40.0");order=n)
            e(x) = abs(frequency(p,x)^2/(x*tanh(x))-1)
            order = log2(e(big"0.1")/e(big"0.05"))
            @test abs(order-(4n+2)) < 0.02
            @test e(big"0.1") < big"0.1"^(2n+2)
        end
        p = MadsenBinghamLiu(b)
        @test maximum(abs(frequency(p,x)/sqrt(x*tanh(x))-1) for x in 0.1:0.1:10) < 1.4e-5
        @test abs(frequency(p,10)-sqrt(10tanh(10))) < abs(frequency(MadsenBinghamLiu(b;order=1),10)-sqrt(10tanh(10)))
        for p in (SvardKalisch(b),IsobeKakinuma(b),WeiKirby(b),MadsenSorensen(b),MadsenBinghamLiu(b),
                  KaupBoussinesq(b),TwoComponentCamassaHolm(b;vorticity=0.3))
            # Independently differentiate the full nonlinear equations at rest.
            z = coefficients(p,0,0)
            j = 4
            L = W.linear_part(p)
            for (i,col) in enumerate(((L.a,L.c),(L.b,L.d)))
                w = map(copy,z)
                w[i][j] = 1e-7
                D = map((a,b) -> (a[j]-b[j])/2e-7,rate(p,w),rate(p,map(-,w)))
                @test D.η ≈ col[1][j] atol=1e-11
                @test D.q ≈ col[2][j] atol=1e-11
            end
        end
    end

    @testset "Travelling waves" begin
        b = line(120.,801)
        for (p,a,speed) in ((Gardner(b;cubic=-3),0.4999,1+0.4999/2-0.4999^2/2),
                            (CamassaHolm(b;κ=0.15),0.25,0.55),
                            (TwoComponentCamassaHolm(b;vorticity=0.3),0.33,2.66/(0.3+sqrt(4.09))),
                            (GeneralizedSGN(b),0.27,sqrt(1.27)),
                            (GeneralizedSGN(b;β1=2//15,β2=2//15),0.27,sqrt(1.27)),
                            (GeneralizedSGN(b;β1=0.1,β2=0.18),0.27,sqrt(1.27)))
            w,c = solitary_wave(p,a;center=0)
            @test c ≈ speed
            @test surface_elevation(p,w,0) ≈ a atol=2e-13
            @test distance(rate(p,w),map(v -> .-im*c .* p.k .* v,w)) < 1e-11
            if p.name == :Gardner
                @test surface_elevation(p,w,5) > 0.99a
                evolve!(w,p,1.;step=0.02)
                @test surface_elevation(p,w,c) ≈ a atol=1e-10
            end
        end
        p = CamassaHolm(b)
        w,c = solitary_wave(p,0.5;center=0)
        @test c == 0.5
        @test velocity(p,w)[2] ≈ 0.5exp(-120/801)
        @test velocity(p,w)[1] ≈ c
        B = square(80.,129)
        for (p,θ,tol) in ((GeneralizedSGN(B),0.,3e-8),(GeneralizedSGN(B),π/4,1e-10),
                          (KadomtsevPetviashvili(B),π/4,3e-7))
            w,c = solitary_wave(p,0.27;angle=θ)
            k = cos(θ) .* p.grid.axes[1] .+ sin(θ) .* p.grid.axes[2]
            @test distance(rate(p,w),map(v -> .-im*c .* k .* v,w)) < tol
            @test c ≈ (p.name == :GeneralizedSGN ? sqrt(1.27) : (1+0.27/2+1/2)/sqrt(2))
        end
        # The algebraic tail of a lump crosses the periodic boundary.
        # Compare its projected samples separately from the whole-plane identity.
        p = KadomtsevPetviashvili(B;kind=:KPI)
        w,c = solitary_wave(p,0.7;center=(0.,0.))
        r = 3*0.7/8
        @test c ≈ 1+r/2
        X,Y = surface_nodes(p)
        X,Y = map(x -> mod.(x .+ 40,80) .- 40,(X,Y))
        η = [0.7*(1-r*x^2+r^2*y^2)/(1+r*x^2+r^2*y^2)^2 for x in X,y in Y]
        expected = η .- sum(η;dims=1)./length(X) .+ sum(η)/length(η)
        @test surface_elevation(p,w) ≈ expected atol=1e-12
        @test distance(rate(p,w),map(v -> .-im*c .* p.grid.axes[1] .* v,w)) < 3e-5
        # Rational Taylor coefficients of the numerator divided by the
        # squared quadratic denominator give the derivatives through order four.
        function jet(a,b,t,s,u)
            den = (t^2,2t*s,s^2+2t*u,2s*u,u^2)
            z = zeros(typeof(a),5)
            for i in 1:5
                n = i == 1 ? a : i == 2 ? b*s : i == 3 ? b*u : zero(a)
                z[i] = (n-sum((den[j]*z[i-j+1] for j in 2:i);init=zero(a)))/den[1]
            end
            return z
        end
        for (x,y) in ((0,0),(1,2),(3,7))
            A = big(7)//10
            k = 3A/8
            t = 1+k*x^2+k^2*y^2
            z = A*(t-2k*x^2)
            f = jet(z,-A,t,2k*x,k)
            h = jet(z,A,t,2k^2*y,k^2)
            @test -k*f[3]+3*(f[2]^2+2f[1]*f[3])/2+4f[5]-h[3] == 0
        end
    end

    @testset "Standing profiles in the frame of the obstacle" begin
        b = line(40.,81)
        k = π/20
        η(x) = 0.04cos(k*x)
        for F in (1.,1.4)
            bed(x) = (2(F-1)+k^2/3)*η(x)-3η(x)^2/2
            p = ForcedKdV(b;Froude=F,topography=bed)
            w = coefficients(p,η)
            @test maximum(abs,rate(p,w).η) < 1e-15
            evolve!(w,p,4.;step=0.05)
            @test maximum(abs,surface_elevation(p,w)-η.(surface_nodes(p))) < 3e-14
            obstacle(x) = 0.005exp(-20sinpi(x/40)^2)
            p = ForcedKdV(b;Froude=F,topography=obstacle)
            w = coefficients(p,0)
            @test rate(p,w).η ≈ im/2 .* p.k .* p.bed
            evolve!(w,p,1.;step=0.05)
            @test maximum(abs,w.η) > 1e-5
            @test iszero(first(w.η))
        end
    end

    @testset "Gravity, rotation and mean compatibility" begin
        b = line()
        for p in (CubicWhitham(b;vorticity=0.4),SqrtWhitham(b),FornbergWhitham(b),
                  ExtendedKdVWhitham(b),FractionalKdV(b;α=0.75,nonlinearity=:cubic),
                  Ostrovsky(b;coriolis=0.5),WhithamOstrovsky(b;coriolis=0.5,cubic=-0.2),
                  Gardner(b),CamassaHolm(b;κ=0.1))
            w = coefficients(p,x -> 0.02cospi(x/20)+0.01sinpi(x/10))
            initial = map(copy,w)
            z = conserved_quantities(p,w)
            @test W.linear_part(p) isa DiagonalLinear
            @test iszero(first(rate(p,w).η))
            evolve!(w,p,2.;step=0.05,regime_check=:off)
            @test first(w.η) == first(initial.η)
            @test distance(w,initial) > 1e-4
            if haskey(z,:energy)
                @test energy(p,w) ≈ z.energy atol=1e-13
                @test momentum(p,w) ≈ z.momentum atol=1e-13
            end
            evolve!(w,p,-2.;step=0.05,regime_check=:off)
            @test distance(w,initial) < 1e-13
        end
        for p in (WhithamKP(square()),KadomtsevPetviashvili(square()))
            w = coefficients(p,(x,y) -> 0.02cospi((x+y)/20))
            E = energy(p,w)
            evolve!(w,p,2.;step=0.05)
            @test energy(p,w) ≈ E atol=1e-12
            @test all(iszero,w.η[iszero.(p.grid.axes[1]) .& .!iszero.(p.k)])
            @test_throws ArgumentError coefficients(p,(x,y) -> sinpi(y/20))
        end
        for p in (Ostrovsky(b;coriolis=1),WhithamOstrovsky(b;coriolis=1))
            @test_throws ArgumentError coefficients(p,0.1)
            @test iszero(frequency(p,0))
        end
    end

    @testset "Five bidirectional Hamiltonians and symmetric time stepping" begin
        for b in (line(40.,21),square(40.,9)), form in forms
            p = BidirectionalWhitham(b,form)
            w = length(b.sizes) == 1 ?
                coefficients(p,x -> 0.05sinpi(x/20),x -> 0.03cospi(x/10)) :
                coefficients(p,(x,y) -> 0.05sinpi((x+y)/20),0)
            @test W.linear_part(p) isa PairLinear
            @test capabilities(p).time_reversible
            z = conserved_quantities(p,w)
            @test haskey(z,:momentum)
            for method in (StormerVerlet(),Yoshida6())
                v = map(copy,w)
                evolve!(v,p,1.;method,step=0.05)
                @test distance(w,v) > 1e-4
                @test volume(p,v) == z.volume
                @test energy(p,v) ≈ z.energy rtol=(method isa Yoshida6 ? 1e-11 : 1e-6)
                @test all(abs.(momentum(p,v) .- z.momentum) .< 1e-11)
                reverse_flow!(v,p)
                evolve!(v,p,1.;method,step=0.05)
                @test distance(reverse_flow!(v,p),w) < 1e-13
            end
        end
        # In right and left coordinates, test the mixed terms independently.
        b = line()
        p = BidirectionalWhitham(b,:right_left)
        x = surface_nodes(p)
        R = 0.04cospi.(x/20)
        S = 0.03sinpi.(x/10)
        r,s = coefficients(Gardner(b),R).η,coefficients(Gardner(b),S).η
        w = (;η=r+s,q=r-s)
        F = rate(p,w)
        multiplier = .-im .* [sqrt(k*tanh(k)) for k in p.k]
        nr = coefficients(Gardner(b),(3R+S).*(R-S)/4).η
        ns = coefficients(Gardner(b),(3S+R).*(R-S)/4).η
        @test (F.η+F.q)/2 ≈ multiplier .* (r+nr)
        @test (F.η-F.q)/2 ≈ multiplier .* (-s+ns)
        u = BidirectionalWhitham(b,:right_left;coupled=false)
        F = rate(u,w)
        @test (F.η+F.q)/2 ≈ multiplier .* (r+coefficients(Gardner(b),3R.^2/4).η)
        @test (F.η-F.q)/2 ≈ .-multiplier .* (s+coefficients(Gardner(b),3S.^2/4).η)
        @test frequency(p,2) ≈ frequency(BidirectionalWhitham(b),2)
        @test distance(rate(p,w),rate(BidirectionalWhitham(b),w)) > 1e-6
    end

    @testset "Long closed runs, discharge inversion and reversal" begin
        b = line(40.,17)
        f(x) = 0.04cospi(x/20)+0.015sinpi(x/10)
        u(x) = 0.03sinpi(x/20)+0.01cospi(x/10)+0.01
        for p in (GeneralizedSGN(b;β1=0.1,β2=0.08),GeneralizedSGN(b;topography=x -> 0.1cospi(x/20)),
                  KaupBoussinesq(b),SvardKalisch(b),TwoComponentCamassaHolm(b;vorticity=0.35),
                  IsobeKakinuma(b;order=1),IsobeKakinuma(b;order=2),IsobeKakinuma(b;order=3),
                  MadsenSorensen(b),WeiKirby(b),MadsenBinghamLiu(b),MadsenBinghamLiu(b;order=1),
                  BidirectionalWhitham(b),
                  BidirectionalWhitham(b,:right_left;coupled=false))
            w = coefficients(p,f,u)
            @test velocity(p,w) ≈ u.(surface_nodes(p)) atol=1e-12
            if p.name !== :SvardKalisch
                X = surface_nodes(p)
                H = bathymetry(p) .+ f.(X)
                Q = coefficients(Gardner(b),H .* u.(X)).η
                @test rate(p,w).η ≈ .-im .* p.k .* Q atol=1e-12
            end
            initial = map(copy,w)
            z = conserved_quantities(p,w)
            # Several hundred steps cover a full traversal of the box.
            duration = hasproperty(z,:energy) ? 40. : 2.
            evolve!(w,p,duration;step=0.1)
            @test distance(initial,w) > 1e-4
            @test volume(p,w) == z.volume
            if haskey(z,:energy)
                @test energy(p,w) ≈ z.energy rtol=1e-9
            end
            if haskey(z,:momentum)
                @test momentum(p,w) ≈ z.momentum atol=1e-10
            end
            if capabilities(p).time_reversible
                reverse_flow!(w,p)
                evolve!(w,p,duration;step=0.1)
                @test distance(reverse_flow!(w,p),initial) < 1e-10
            else
                @test_throws ArgumentError reverse_flow!(w,p)
            end
        end
        # Check a genuinely two-dimensional, rotational current.
        B = square(40.,9)
        p = GeneralizedSGN(B;β1=0.2,β2=0.1)
        w = coefficients(p,(x,y) -> 0.03cospi((x+y)/20),
                         (x,y) -> 0.02sinpi(y/20),(x,y) -> 0.04cospi(x/20))
        z = conserved_quantities(p,w)
        evolve!(w,p,10.;step=0.05)
        @test energy(p,w) ≈ z.energy rtol=1e-11
        @test all(abs.(momentum(p,w) .- z.momentum) .< 1e-11)
        p = GeneralizedSGN(b;β1=-7//15,β2=1//5,topography=x -> 0.2cospi(x/20))
        w = coefficients(p,0,0)
        @test all(iszero,rate(p,w))
        evolve!(w,p,10.;step=0.25)
        @test all(iszero,w)
        @test volume(p,w) ≈ 40
    end

    @testset "Damping, pressure forcing, regime and input guards" begin
        b,B = line(),square()
        @test visco_potential_damping(0,1,1e-6) == 0
        @test visco_potential_damping(2,Inf,1e-6) == 8e-6
        @test visco_potential_damping(2,1000,1e-6) == 8e-6
        @test visco_potential_damping(1,1,1e-6;g=1) ≈ 2e-6+sqrt(1e-6*sqrt(tanh(1))/2)/sinh(2)
        @test_throws ArgumentError visco_potential_damping(1,1,-1)
        @test_throws ArgumentError visco_potential_damping(1,0,1)
        @test_throws ArgumentError GeneralizedSGN(b;β1=-1)
        @test_throws ArgumentError GeneralizedSGN(b;β2=-0.1)
        @test_throws ArgumentError GeneralizedSGN(b;β2=0.1,adaptive_beta=true)
        @test_throws ArgumentError GeneralizedSGN(b;topography=x -> 1.2)
        @test_throws ArgumentError GeneralizedSGN(B;topography=x -> 0)
        @test_throws ArgumentError GeneralizedSGN(b;surface_tension=-1)
        @test_throws ArgumentError GeneralizedSGN(b;noise=Inf)
        @test_throws ArgumentError GeneralizedSGN(b;damping=-0.1)
        @test_throws ArgumentError FractionalKdV(b;α=0)
        @test_throws ArgumentError FractionalKdV(b;α=2.1)
        @test_throws ArgumentError FractionalKdV(b;nonlinearity=:bad)
        @test_throws ArgumentError BidirectionalWhitham(b,:bad)
        @test_throws ArgumentError BidirectionalWhitham(b,:dinvay;coupled=false)
        @test_throws ArgumentError MadsenSorensen(b;B=-0.1)
        @test_throws ArgumentError WeiKirby(b;z_alpha=0.1)
        @test_throws ArgumentError SvardKalisch(b;β_sk=-0.1)
        @test_throws ArgumentError IsobeKakinuma(b;order=0)
        @test_throws ArgumentError MadsenBinghamLiu(b;order=3)
        @test_throws ArgumentError KadomtsevPetviashvili(B;kind=:bad)
        @test_throws ArgumentError solitary_wave(Gardner(b;cubic=-3),0.6)
        @test_throws ArgumentError solitary_wave(GeneralizedSGN(B),0.2;angle=0.37)
        @test_throws ArgumentError coefficients(GeneralizedSGN(B),0,1)
        @test_throws DomainError coefficients(GeneralizedSGN(b),-1,0)
        @test_throws DomainError coefficients(SqrtWhitham(b),-1)
        @test_throws DimensionMismatch coefficients(CubicWhitham(b),zeros(12))
        @test_throws ArgumentError adaptive_beta(-1.)
        @test_throws ArgumentError adaptive_beta(;phase_speed=2,depth=1,gravity=1)
        p = GeneralizedSGN(line(10.,65))
        w = coefficients(p,x -> 0.1cospi(2x),0)
        @test_throws RegimeValidityError W.problem(p,w)
        @test W.problem(p,w;regime_check=:off).model.regime_check == :off
        p = BidirectionalWhitham(b)
        @test_throws RegimeValidityError W.problem(p,coefficients(p,0.7,0))
        p = WhithamOstrovsky(b;coriolis=1)
        w = coefficients(p,0)
        w.η[1] = 1
        @test_throws ArgumentError W.problem(p,w)
        p = CubicWhitham(b;damping=0.1)
        w = coefficients(p,x -> 0.01cospi(x/20))
        @test_throws ArgumentError reverse_flow!(w,p)
        @test_throws ArgumentError evolve!(w,p,-1.)
        z = sum(abs2,w.η)
        evolve!(w,p,1.;step=0.05)
        @test sum(abs2,w.η) ≈ exp(-0.2)*z rtol=1e-10
        for p in (BidirectionalWhitham(B;noise=0.01),WhithamOstrovsky(b;noise=0.01,coriolis=1))
            w = W.both_ways(p) ? coefficients(p,0,0) : coefficients(p,0)
            @test_throws ArgumentError evolve!(w,p,1.)
            evolve!(w,p,0.1;step=0.05)
            @test any(!iszero,w)
            @test iszero(w.η[1])
        end
        @test isempty(Test.detect_ambiguities(W;recursive=true))
    end

    @testset "Reduction of the planar equations to established one-dimensional solvers" begin
        b,B = line(40.,25),square(40.,25)
        f(x) = 0.05cospi(x/20)+0.01sinpi(x/10)
        u(x) = 0.025sinpi(x/20)
        for (p,q) in ((SerreGreenNaghdi(b),GeneralizedSGN(B)),
                      (SerreGreenNaghdi(b;β=2//15),SerreGreenNaghdi(B;β=2//15)),
                      (WhithamGreenNaghdi(b),WhithamGreenNaghdi(B)),
                      (Boussinesq(b),Boussinesq(B)),
                      ((WhithamBoussinesq(b,s),BidirectionalWhitham(B,s)) for s in
                          (:dinvay,:aceves_sanchez,:hur_pandey))...)
            v = coefficients(p,f,u)
            w = coefficients(q,(x,y) -> f(x),(x,y) -> u(x),0)
            @test surface_elevation(q,w,[0.,5.],[0.,5.]) ≈ [f(x) for x in (0.,5.),y in (0.,5.)]
            @test first(velocity(q,w))[:,1] ≈ velocity(p,v) atol=2e-12
            evolve!(v,p,0.1;step=0.05)
            evolve!(w,q,0.1;step=0.05)
            @test surface_elevation(q,w) ≈ repeat(surface_elevation(p,v),1,25) atol=2e-11
            @test maximum(abs,last(velocity(q,w))) < 1e-14
        end
    end

    @testset "Nonlinear rates and discharge in $T" for T in (Float32,Float64,Double64,BigFloat)
        b = PeriodicBoxDomain(T(32),9;depth=T(2),gravity=T(3),density=1)
        f(x) = cospi(x/16)/20
        u(x) = sinpi(x/16)/42
        for p in (KaupBoussinesq(b),MadsenSorensen(b),WeiKirby(b),SvardKalisch(b),
                  IsobeKakinuma(b;order=2),MadsenBinghamLiu(b),TwoComponentCamassaHolm(b),
                  GeneralizedSGN(b;β1=2//15,β2=2//15),BidirectionalWhitham(b,:matsuno),
                  CubicWhitham(b),WhithamOstrovsky(b;coriolis=0.1),ExtendedKdVWhitham(b))
            w = W.both_ways(p) ? coefficients(p,f,u) : coefficients(p,f)
            r = rate(p,w)
            @test all(a -> eltype(a) === Complex{T} && all(isfinite,a),r)
            @test frequency(p,T(0.3)) isa T
            if W.both_ways(p)
                @test maximum(abs,velocity(p,w).-u.(surface_nodes(p))) < 100eps(T)
            end
        end
    end

    @testset "Products near the spectral cutoff" begin
        # The high frequencies of the nonlinear products must not fold
        # back into the retained band on either an odd or an even grid.
        for n in (12,13)
            b = square(20.,n)
            j = (n-1)÷2
            f(x,y) = 0.015cospi(j*(x+y)/10)+0.02sinpi((x-2y)/10)
            v(x,y) = 0.025cospi(j*x/10)*sinpi(y/10)
            for p in (GeneralizedSGN(b;β1=0.14,β2=0.19),BidirectionalWhitham(b,:matsuno))
                w = coefficients(p,f,v,0)
                reference = W._rhs(p,W._quadrature(p,10),w)
                @test distance(rate(p,w),reference) < 1e-13
            end
        end
    end

    @testset "Restart with independently reconstructed parameters" begin
        b = line(40.,17)
        for (build,method) in ((GeneralizedSGN,LawsonDP54()),(BidirectionalWhitham,Yoshida6()),
                               (IsobeKakinuma,ETDRK43()))
            p = build(b)
            w = coefficients(p,x -> 0.03cospi(x/20),0)
            v = map(copy,w)
            evolve!(w,p,1.;method,step=0.05)
            restart = evolve!(v,p,1.;method,step=0.05,stop_after=3).restart
            @test p == deepcopy(p)
            @test hash(build(b)) == hash(p)
            @test_throws ArgumentError evolve!(deepcopy(v),build(b;damping=0.1),restart)
            evolve!(v,build(b),restart)
            @test distance(w,v) < 1e-14
        end
        p = GeneralizedSGN(b)
        w = coefficients(p,x -> 0.03cospi(x/20),0)
        E = energy(p,w)
        evolve!(w,p,1.;step=0.1,method=Relaxation(LawsonRK4()))
        @test energy(p,w) ≈ E rtol=1e-12
    end
end

@testset "Adaptive rest, spectral inputs and resolved crests" begin
    b = line(2π,17)
    for p in (GeneralizedSGN(b), BidirectionalWhitham(b)), level in (0.,0.1)
        w = coefficients(p,level,0)
        initial = deepcopy(w)
        evolve!(w,p,0.01)
        @test distance(initial,w) < 16eps()
        @test_throws ArgumentError evolve!(w,p,0.01;step=true)
        @test_throws ArgumentError evolve!(w,p,(false,0.01))
    end
    for p in (SerreGreenNaghdi(b),GeneralizedSGN(b),CubicWhitham(b),Gardner(b),MadsenSorensen(b))
        for k in ((1,2,3),(1,0),NaN,Inf,true)
            @test_throws ArgumentError frequency(p,k)
        end
        @test frequency(p,(1,)) == frequency(p,1)
    end
    @test_throws ArgumentError frequency(GeneralizedSGN(square()),(1,Inf))
    @test_throws ArgumentError GeneralizedSGN(b;β1=true)
    @test_throws ArgumentError GeneralizedSGN(b;β2=false)
    @test_throws ArgumentError GeneralizedSGN(b;surface_tension=true)
    @test_throws ArgumentError GeneralizedSGN(b;noise=true)
    @test_throws ArgumentError CubicWhitham(b;vorticity=false)
    @test_throws ArgumentError FractionalKdV(b;α=true)
    @test_throws ArgumentError Boussinesq(square(),(0,true,0,1))
    @test_throws ArgumentError CamassaHolm(b;κ=true)
    @test_throws ArgumentError visco_potential_damping(1,Inf,false)
    L = 1e-180
    @test frequency(GeneralizedSGN(line(L,9)),2π/L) ≈ sqrt(3)
    @test_throws DomainError frequency(KaupBoussinesq(b),1e180)
    for span in (96.,512.), center in (0.,span/2)
        p = GeneralizedSGN(line(span,17))
        @test_throws ArgumentError solitary_wave(p,0.2;center)
    end
    p = GeneralizedSGN(line(96.,129))
    w,_ = solitary_wave(p,0.2;center=48.)
    @test surface_elevation(p,w,48.) ≈ 0.2 rtol=1e-5
    @test_throws ArgumentError solitary_wave(SerreGreenNaghdi(line(96.,17)),1e-20)
end
end
