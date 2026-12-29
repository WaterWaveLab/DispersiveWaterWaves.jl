# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module GalerkinChecks

using DispersiveWaterWaves, WaveTimeSteppers, WaterWaveBase, Test
using LinearAlgebra, SparseArrays, DoubleFloats
const DW = DispersiveWaterWaves

mesh(k,n,p;kwargs...) = k == :cg ? ContinuousGalerkin(n;order=p,kwargs...) :
    DiscontinuousGalerkin(n;order=p,variant=k,kwargs...)
solver(d,model;kwargs...) = d isa ContinuousGalerkin ?
    ContinuousGalerkinSolver(d;model,kwargs...) : DiscontinuousGalerkinSolver(d;model,kwargs...)

# Measure inside every element, including the periodic seam. Construct
# the interpolation independently by fitting monomials and sample at
# interior points distinct from the Lobatto nodes.
function field_error(d,u,f)
    p = d.order
    x = d.ops.rule[1]
    y = collect(range(-0.95,0.95;length=20))
    V = [z^j for z in y,j in 0:p]/[z^j for z in x,j in 0:p]
    points = map(d.bounds,d.n_elements) do (l,r),n
        [l + (e-1 + (z+1)/2)*(r-l)/n for z in y,e in 1:n]
    end
    indices = map(a -> a.ids,d.ops.axes1)
    err = 0.0
    if length(indices) == 1
        for e in axes(indices[1],2)
            err += sum(abs2,V*u[indices[1][:,e]] - f.(points[1][:,e]))
        end
    else
        A = reshape(u,d.ops.shape)
        for j in axes(indices[2],2),i in axes(indices[1],2)
            C = A[indices[1][:,i],indices[2][:,j]]
            exact = f.(points[1][:,i],points[2][:,j]')
            err += sum(abs2,V*C*V'-exact)
        end
    end
    return sqrt(err/prod(length,points))
end

function elliptic_error(k,n,p,dim)
    d = mesh(k,dim == 1 ? n : (n,n),p)
    f = dim == 1 ? (x -> cospi(2x)) : ((x,y) -> cospi(2x)*cospi(2y))
    rhs = (1+dim*4π^2/3) .* f.(d.ops.points...)
    u = similar(rhs)
    elliptic_solve!(u,d,1,1/3,rhs)
    return field_error(d,u,f)
end

function moving_error(k,n,p,dim)
    d = ContinuousGalerkin(dim==1 ? n : (n,2);order=p,bounds=(0.,2π))
    s = solver(d,k;gravity=1,linearized=true)
    c = k == :bbm ? 6/7 : k == :sgn ? sqrt(3/4) : 1.
    t = 0.1
    a = sin.(d.ops.points[1])
    w = coefficients(s,a,k == :bbm ? nothing : dim == 1 ? c*a : (c*a,0))
    evolve!(w,s,t;step=0.01)
    f = (x,args...) -> sin(x-c*t)
    e = field_error(d,w.η,f)
    if k != :bbm
        e = hypot(e,field_error(d,w.q,(x,args...) -> c*f(x)))
    end
    return e
end

@testset "Galerkin elements, dispersion and boundaries" begin
    @testset "Lobatto quadrature and tensor derivatives" begin
        for T in (Float32,Float64,Double64,BigFloat), p in 1:6
            x,w,D = gll_nodes_weights(p,T)
            @test eltype(x) == eltype(w) == eltype(D) == T
            @test x == -reverse(x) && w == reverse(w)
            @test all(w .> 0)
            for j in 0:2p-1
                @test abs(dot(w,x.^j)-(iseven(j) ? T(2)/(j+1) : zero(T))) < 60eps(T)
            end
            for j in 1:p
                @test norm(D*x.^j - j*x.^(j-1),Inf) < 150eps(T)
            end
            E = zeros(T,p+1,p+1)
            E[1,1],E[end,end] = -1,1
            @test norm(Diagonal(w)*D + D'*Diagonal(w) - E,Inf) < 100eps(T)
        end
        for T in (Float32,Float64,Double64,BigFloat), k in (:cg,:dgsem,:ldg,:hdg)
            d = mesh(k,3,2;periodic=false,T)
            x = spatial_nodes(d)
            @test eltype(d.M) == eltype(x) == T
            @test issparse(d.M) && issymmetric(d.M)
            u = similar(x)
            differentiate!(u,d,x.^2)
            @test norm(u-2x,Inf) < 120eps(T)
            elliptic_solve!(u,d,1 .+ x,T(1)/3,1 .+ x)
            @test maximum(abs,u .- 1) < 3000eps(T)
            if k != :hdg
                a = mesh(k,(2,2),2;periodic=false,T)
                x,y = spatial_nodes(a,nothing)
                @test size(x) == size(y) == a.ops.shape
                v = similar(y)
                differentiate!(v,a,x.*y.^2;dim=2)
                @test maximum(abs,v - 2x.*y) < 200eps(T)
                elliptic_solve!(v,a,1,T(1)/10,2)
                @test maximum(abs,v .- 2) < 3000eps(T)
            end
        end
    end

    @testset "Elliptic form and refinement" begin
        for mass in (:consistent,:lumped)
            d = ContinuousGalerkin(6;mass,order=3)
            h = 2 .+ sinpi.(2spatial_nodes(d))
            A = DW._gal_operator(d,h,1/3)
            @test issparse(A) && issymmetric(A) && isposdef(A)
            @test isdiag(d.M) == (mass == :lumped)
            @test A*ones(length(h)) ≈ d.M*h
            @test norm(Matrix(d.ops.Q[1]+d.ops.Q[1]')) < 1e-13
        end
        for k in (:cg,:ldg,:dgsem,:hdg), p in 1:4, dim in 1:(k == :hdg ? 1 : 2)
            @testset "$k degree $p in $dim dimensions" begin
                n = dim == 1 ? 12 : 6
                a,b = (elliptic_error(k,j,p,dim) for j in (n,2n))
                @test log2(a/b) > p+0.72
                @test b < (3/n)^p
            end
        end
        for p in 1:4
            d = mesh(:hdg,16,p)
            x = spatial_nodes(d)
            b = d.M*((1+4π^2/3)*cospi.(2x))
            r = DW._hdg_solve(d,one.(d.ops.W),1/3,b,nothing)
            @test length(r.trace) == 16
            @test DW._hdg_action(d,one.(d.ops.W),1/3,r.u) ≈ b
            @test dot(r.u,b) ≈ dot(r.u,d.M*r.u)+dot(d.ops.W,only(r.gradients).^2)/3+r.penalty
            c = mesh(:cg,16,p)
            v = similar(spatial_nodes(c))
            elliptic_solve!(v,c,1,1/3,(1+4π^2/3)*cospi.(2spatial_nodes(c)))
            discrepancy = maximum(abs,r.u-v[vec(c.ops.axes1[1].ids)])
            d2,c2 = mesh(:hdg,32,p),mesh(:cg,32,p)
            u2,v2 = map((d2,c2)) do a
                y = spatial_nodes(a)
                elliptic_solve!(similar(y),a,1,1/3,(1+4π^2/3)*cospi.(2y))
            end
            fine = maximum(abs,u2-v2[vec(c2.ops.axes1[1].ids)])
            @test log2(discrepancy/fine) > p+0.75
        end
    end

    @testset "Small waves at a common physical time" begin
        for dim in 1:2, k in (:bbm,:sgn,:rsv),p in 1:4
            @testset "$k degree $p in $dim dimensions" begin
                a,b = (moving_error(k,n,p,dim) for n in (12,24))
                @test log2(a/b) > p+0.75
                @test b < (3/24)^p
            end
        end
    end

    @testset "Nonlinear invariants, reconstruction and time steppers" begin
        for k in (:cg,:dgsem,:ldg,:hdg)
            d = mesh(k,5,3;bounds=(0,2π))
            x = spatial_nodes(d)
            box = PeriodicBoxDomain(2π,21;depth=1,gravity=1)
            a = @. 0.04sin(x)+0.01cos(2x)
            v = @. 0.05cos(x)+0.02sin(3x)
            for p in (SerreGreenNaghdi(box),SerreGreenNaghdi(box;β=2//15),
                      RegularisedSaintVenant(box),BenjaminBonaMahony(box),KortewegDeVries(box))
                s = solver(d,p)
                w = p isa DW.OneWay ? coefficients(s,a) : coefficients(s,a,v)
                if hasproperty(w,:q)
                    @test velocity(s,w) ≈ v
                end
                rate = map(similar,w)
                DW._gal_rhs!(rate,s,w,0.)
                @test abs(sum(d.M*rate.η)) < 1e-12
                # Directional differentiation of the actual discrete
                # energy does not reuse the formula for its gradient.
                E(t) = energy(s,map((a,b)->a+t*b,w,rate))
                @test abs(E(1e-5)-E(-1e-5)) < 2e-13
                evolve!(w,s,1e-4;step=5e-5)
                @test all(x -> all(isfinite,x),w)
            end
            for form in (:peregrine,:bbm,:bona_smith)
                s = solver(d,Boussinesq(box,form))
                w = coefficients(s,a,v)
                m = volume(s,w)
                evolve!(w,s,0.001;step=0.0005)
                @test volume(s,w) ≈ m
                @test norm(w.η-a) > 1e-6
            end
            if k in (:cg,:dgsem)
                for method in (LawsonDP54(),SSPRK33(),ImplicitMidpoint(),IMEXARS343(),Relaxation(SSPRK33()))
                    s = solver(d,:isgn;method,gravity=1)
                    w = coefficients(s,a,v)
                    E,m = energy(s,w),volume(s,w)
                    evolve!(w,s,0.01;step=0.001)
                    @test volume(s,w) ≈ m
                    @test abs(energy(s,w)-E) < (method isa Relaxation ? 1e-14 : 2e-8)
                    @test norm(w.η-a) > 1e-4
                end
            end
        end
        d = DiscontinuousGalerkin(8;order=3,subcell_limiter=false,bounds=(0,2π))
        for k in (:sv,:svard_kalisch,:bbm,:sgn)
            s = solver(d,k;gravity=1,α_sk=0.001,β_sk=0.3,γ_sk=0.05)
            x = spatial_nodes(d)
            a = 0.04sin.(x)+0.003cos.(2x)
            v = 0.03cos.(x)+0.02sin.(3x)
            a[1:4:end] .+= 0.001
            w = k == :bbm ? coefficients(s,a) : coefficients(s,a,v)
            rate = map(similar,w)
            DW._gal_rhs!(rate,s,w,0.)
            E(t) = energy(s,map((a,b)->a+t*b,w,rate))
            @test abs(E(1e-5)-E(-1e-5)) < 5e-13
            @test abs(sum(d.M*rate.η)) < 1e-13
        end
        for k in (:cg,:ldg,:dgsem,:hdg)
            d = mesh(k,5,3;bounds=(0,π),periodic=false)
            s = solver(d,:isgn;gravity=1)
            x = spatial_nodes(d)
            v = sin.(x)/20
            w = coefficients(s,cos.(x)/40,v)
            @test velocity(s,w) ≈ v
            rate = map(similar,w)
            DW._gal_rhs!(rate,s,w,0.)
            @test abs(sum(d.M*rate.η)) < 1e-12
            Ewall(t) = energy(s,map((a,b)->a+t*b,w,rate))
            @test abs(Ewall(1e-5)-Ewall(-1e-5)) < 2e-13
        end
        for k in (:cg,:dgsem)
            d = mesh(k,(3,2),2)
            s = solver(d,:sgn;gravity=1)
            x,y = spatial_nodes(d)
            a,v = sinpi.(2x)/100,cospi.(2y)/100
            w = coefficients(s,a,(v,a))
            @test first(velocity(s,w)) ≈ v
            @test last(velocity(s,w)) ≈ a
            r = map(similar,w)
            DW._gal_rhs!(r,s,w,0.)
            @test abs(sum(d.M*r.η)) < 1e-13
            @test norm(r.η)>0
        end
    end

    @testset "Nonlinear travelling profiles against a Fourier reference" begin
        # Compare reconstructed fields throughout the cells. The second
        # computation uses a plane wave on an actual tensor mesh.
        for model in (SerreGreenNaghdi,RegularisedSaintVenant,BenjaminBonaMahony)
            P = model(PeriodicBoxDomain(2π,65;gravity=1,depth=1))
            scalar = model === BenjaminBonaMahony
            f(x,args...) = 0.04sin(x)+0.01cos(2x)
            u(x,args...) = 0.02cos(x)-0.01sin(2x)
            a = scalar ? coefficients(P,f) : coefficients(P,f,u)
            evolve!(a,P,0.05;step=0.002,regime_check=:off)
            vref = scalar ? nothing : DW.flow(P,a)
            for dim in 1:2,p in 1:4
                errors = map((16,32)) do n
                    d = ContinuousGalerkin(dim == 1 ? n : (n,2); order=p,bounds=(0.,2π))
                    s = solver(d,DW._gal_kind(P);gravity=1)
                    w = coefficients(s,f,scalar ? nothing : dim == 1 ? u : (u,0))
                    evolve!(w,s,0.05;step=0.005)
                    e = field_error(d,w.η,(x,args...) -> DW.at(P,a.η,x))
                    if !scalar
                        v = dim == 1 ? velocity(s,w) : first(velocity(s,w))
                        e = hypot(e,field_error(d,v,(x,args...) -> DW.at(P,vref,x)))
                    end
                    e
                end
                @test log2(errors[1]/errors[2]) > p+0.75
            end
        end
    end

    @testset "Wet and dry subcells" begin
        for k in (:dgsem,:ldg,:hdg)
            d = mesh(k,24,2;periodic=false)
            s = solver(d,:sv;gravity=1)
            w = coefficients(s,x -> x<0.5 ? 0. : -1.,0.)
            m = volume(s,w)
            evolve!(w,s,0.02;step=0.0003)
            @test minimum(1 .+ w.η) >= 0
            @test maximum(1 .+ w.η) <= 1+1e-12
            @test abs(volume(s,w)-m) < 5e-14
            @test maximum(w.q)>0.1
            @test any((1 .+ w.η[spatial_nodes(d) .> 0.5]) .> 0)
            h = repeat([-0.1,0.6,1.],24)
            mean = sum(d.M*h)
            DW._dg_positive!(h,d)
            @test minimum(h) >= 0
            @test sum(d.M*h) ≈ mean
            @test_throws DomainError DW._dg_positive!(-ones(length(h)),d)
        end
    end

    @testset "Bloch frequencies, optical modes and damping" begin
        for k in (:advection,:wave,:kdv,:bbm,:sgn,:isgn), θ in (0.,0.2,1.)
            b = bloch_dispersion(FourierSpectral(),k,θ;kd_grid=2)
            @test b.discrete == b.exact
            @test b.phase_ratio == 1 && b.group_ratio ≈ 1
            @test iszero(b.damping)
            for d in (:cg,:dg,:compact_fd,:sbp_fd,:fv)
                a = bloch_dispersion(d,k,0.025;order=d==:compact_fd ? 6 : 2)
                @test abs(a.phase_ratio-1)<0.0002
            end
        end
        θ = 0.7
        @test bloch_dispersion(:compact_fd,:advection,θ;order=4).discrete ≈
              (3/2)*sin(θ)/(1+cos(θ)/2)
        @test bloch_dispersion(Val(:compact_fd),:wave,θ;order=6).discrete ≈
              (14sin(θ)/9+sin(2θ)/18)/(1+2cos(θ)/3)
        for (p,c) in ((2,[1]),(4,[4/3,-1/6]),(6,[3/2,-3/10,1/30]))
            @test bloch_dispersion(:sbp_fd,:wave,θ;order=p).discrete ≈ dot(c,sin.(θ .* eachindex(c)))
        end
        for rec in (:muscl,:uno,:cweno)
            b = bloch_dispersion(:fv,:advection,θ;reconstruction=rec)
            s,c = sincos(θ)
            @test b.discrete ≈ (rec == :cweno ? s*(4-c)/3 : s*(3-c)/2)
            @test b.damping ≈ (1-c)^2/(rec == :cweno ? 3 : 2)
            @test abs(b.amplification) ≈ exp(-b.damping)
        end
        for k in (:cg,:ldg,:dgsem,:hdg),p in 1:4
            d = mesh(k,4,p)
            b = bloch_dispersion(d,:advection,0.8)
            c = bloch_dispersion(d,:advection,0.4)
            @test length(b.optical) == (k == :cg ? p-1 : p)
            @test minimum(-imag.(b.branches)) > -1e-12
            expected = k == :cg ? 4cld(p,2) : k == :dgsem ? 2p : 2p+2
            @test log2(abs((b.phase_ratio-1)/(c.phase_ratio-1))) > expected-0.4
            if k != :cg
                for t in (0.,π)
                    a = bloch_dispersion(d,:advection,t;flux=:central)
                    @test a.stagnant == (isodd(p) ? (t==0 ? :zero : :none) : (t==0 ? :none : :pi))
                end
            end
            for m in (:bbm,:sgn,:isgn,:kdv)
                a = bloch_dispersion(d,m,0.04)
                @test abs(a.phase_ratio-1) < 0.003
            end
        end
        # Apply the assembled time generator twice to each Bloch basis
        # vector. Test the default transport trace as well as the mass.
        for k in (:cg,:ldg,:dgsem,:hdg), (model,n,θ) in
                ((:sgn,7,2π/7),(:isgn,7,2π/7),(:wave,8,π/4),(:wave,8,π/2))
            d = mesh(k,n,2;bounds=(0,n))
            s = solver(d,model;gravity=1,linearized=true)
            m = size(d.M,1)÷n
            function acceleration(v)
                w = coefficients(s,v,0)
                rate = map(similar,w)
                DW._gal_rhs!(rate,s,w,0.)
                DW._gal_rhs!(w,s,rate,0.)
                return -w.η[1:m]
            end
            cols = map(1:m) do j
                v = kron(cis.(θ .* (0:n-1)),(1:m).==j)
                acceleration(real.(v)) + im*acceleration(imag.(v))
            end
            λ = eigvals(hcat(cols...))
            freq = bloch_dispersion(d,model,θ).branches
            @test maximum(abs,imag.(λ)) < 1e-11
            @test all(isreal,freq)
            @test sort(real.(λ)) ≈ sort(real.(freq).^2) atol=5e-12
        end
        for family in (:cg,:dg), θ in (1e-15,-1e-15,1e-11)
            a = bloch_dispersion(family,:sgn,θ)
            @test a.phase_ratio ≈ 1
            @test a.group_ratio ≈ 1
            @test !(a.physical_index in a.stationary)
        end
        for θ in (0.,1e-11,0.1)
            a = bloch_dispersion(:fourier,:sgn,θ;kd_grid=1e12)
            @test a.group_speed ≈ (1+(1e12*θ)^2/3)^(-1.5)
            @test a.group_ratio ≈ 1
        end
        # Independent 70-digit differentiation of the degree-two
        # element pencils at θ = 0.1, using a phase increment of 10⁻¹¹.
        # The continuum slope is about 5.2×10⁻³³. The CG branch retains
        # a nonzero slope relative to its saturation frequency.
        for (family,ratio) in ((:dg,0.9999999308037),(:cg,2.76992916237856e15))
            b = bloch_dispersion(family,:sgn,0.1;kd_grid=1e12,order=2)
            @test b.group_ratio ≈ ratio rtol=1e-8
        end
        @test isfinite(bloch_dispersion(:fourier,:isgn,0.3;kd_grid=1e180).discrete)
        for kw in ((;order=true),(;kd_grid=true),(;courant=true))
            @test_throws ArgumentError bloch_dispersion(:fourier,:wave,0.;kw...)
        end
        tab = compare_bloch_dispersion((:fourier,:dg,:chebyshev),:wave,(0.2,0.3))
        @test length(tab)==6 && tab[1].family==:fourier && tab[3].family==:dg
        @test ismissing(tab[end].discrete) && tab[end].min_ppw ≈ 4/0.3
        for (name,sym) in ((:ChebyshevUltraspherical,:chebyshev),(:CompactFD,:compact_fd),
                           (:SBPSATFD,:sbp_fd),(:FiniteVolume,:fv))
            isdefined(DW,name) || continue
            d = getfield(DW,name)(24)
            @test bloch_dispersion(d,:wave,θ).family == sym
        end
    end

    @testset "Propagation to the wall and back" begin
        for k in (:cg,:dgsem)
            d = k == :cg ? ContinuousGalerkin(80;order=3,bounds=(0,20),periodic=false,mass=:lumped) :
                DiscontinuousGalerkin(80;order=3,bounds=(0,20),periodic=false)
            x = spatial_nodes(d)
            a = exp.(-((x.-8)./0.8).^2)
            for b in (SpongeLayer(right_width=5,strength=3),DispersionPML(width=5,strength=3),
                      TransparentBoundary(depth=1,gravity=1,dispersion=:wave),ReflectiveWallBC())
                s = solver(d,:wave;bc=b,gravity=1)
                w = coefficients(s,a,a)
                E = energy(s,w)
                evolve!(w,s,17.;step=0.018)
                if b isa ReflectiveWallBC
                    @test maximum(abs,w.η) > 0.95
                    @test w.q[1] == w.q[end] == 0
                else
                    @test maximum(abs,w.η) < 0.01
                    @test sqrt(energy(s,w)/E) < 0.01
                end
            end
            pulse(t) = exp(-((t-2)/0.5)^2)
            b = ActiveWavemaker(elevation=pulse,depth=1,gravity=1)
            s = solver(d,:wave;bc=b,gravity=1)
            v = exp.(-((x.-3)./0.6).^2)
            w = coefficients(s,v,-v)
            evolve!(w,s,6.;step=0.012)
            @test maximum(abs,w.η-pulse.(6 .- x)) < 0.018
            @test maximum(abs,w.q-w.η)<0.01
            @test wavemaker_boundary(b,2,0.25,-0.25) == (;η=1.25,u=0.75)
        end
        b = DispersionPML(width=1,strength=4,α_cfs=0.3,phase_shift=0.7)
        η = ones(21)
        u = -copy(η)
        for j in 1:32
            old = η[1]
            apply_pml!(η,u,0.:0.1:2.,b,0.1;c_p=2,c_g=-1)
            @test 0<η[1]<old
        end
        @test isone(η[11]) && η == -u
        # The carrier has kd = 5. Its envelope travels to the left.
        carrier = bloch_dispersion(:fourier,:bbm,1.;kd_grid=5)
        @test carrier.group_speed < 0 < carrier.discrete
        for k in (:cg,:dgsem)
            d = mesh(k,40,2;bounds=(0.,12.),periodic=false)
            layer = DispersionPML(width=2,strength=4,α_cfs=0.3,phase_shift=0.7)
            s = solver(d,:bbm;gravity=1,bc=layer,linearized=true)
            w = coefficients(s,x -> sin(5x)*exp(-(x-2)^2))
            r = map(similar,w)
            DW._gal_rhs!(r,s,w,0.)
            @test norm(r.layer)>0
            initial = previous = energy(s,w)
            for j in 1:6
                evolve!(w,s,5.;step=0.05)
                current = energy(s,w)
                @test 0 < current < previous
                previous = current
            end
            @test previous/initial < 0.04
        end
    end

    @testset "Dispersive exterior against a longer periodic interval" begin
        for k in (:cg,:dgsem)
            b = TransparentBoundary(depth=1,gravity=1,poles=6)
            short = solver(mesh(k,60,2;bounds=(0,15),periodic=false),:bbm;bc=b,gravity=1,linearized=true)
            long = solver(mesh(k,160,2;bounds=(0,40)),:bbm;gravity=1,linearized=true)
            a(x) = exp(-((x-8)/2)^2)*cos(1.3*(x-8))
            w,v = coefficients(short,a),coefficients(long,a)
            evolve!(w,short,20.;step=0.025)
            evolve!(v,long,20.;step=0.025)
            @test maximum(abs,w.η-v.η[eachindex(w.η)]) < 0.001
            @test norm(w.radiation)>0.01
        end
    end

    @testset "Parametric resonance, Maxwell stress and moving beds" begin
        d = ContinuousGalerkin(16;order=3,bounds=(0.,2π),mass=:lumped)
        x = spatial_nodes(d)
        function gain(ω)
            f = FaradayForcing(amplitude=0.12,frequency=ω)
            @test effective_gravity(f,1,π/ω) ≈ 0.88
            s = solver(d,:wave;gravity=1,forcing=f)
            w = coefficients(s,cos,0)
            E = energy(s,w)
            evolve!(w,s,10π;step=0.04)
            return energy(s,w)/E
        end
        @test gain(2) > 2.5
        @test 0.7 < gain(1.6) < 1.4
        f = EHDForcing(field_strength=2,permittivity=0.05,density=2,depth=1,gravity=1)
        @test electric_dispersion_shift(f,2) ≈ -0.4tanh(2)
        @test electric_dispersion_shift(f,-2) == electric_dispersion_shift(f,2)
        @test iszero(electric_dispersion_shift(f,0))
        s = solver(d,:wave;gravity=1,forcing=f)
        @test norm(s.options.electric*sin.(x)+0.1sin.(x),Inf)<0.001
        w = coefficients(s,sin,0)
        r = map(similar,w)
        DW._gal_rhs!(r,s,w,0.)
        @test norm(r.q+0.9cos.(x),Inf)<0.01
        for k in (:cg,:dgsem)
            a = mesh(k,8,2)
            bed = TopographyForcing(bed=(x,t)->1+0.2sinpi(2x)+0.01t,bed_velocity=(x,t)->0.01)
            s = solver(a,:rsv;gravity=1,forcing=bed)
            w = coefficients(s,0.,0.)
            r = map(similar,w)
            DW._gal_rhs!(r,s,w,0.)
            @test r.η ≈ fill(-0.01,length(r.η))
            @test norm(r.q) < 1e-12
            s = solver(a,:rsv;gravity=1,forcing=TopographyForcing(bed=x->1+0.2sinpi(2x)))
            evolve!(w,s,0.001;step=0.0005)
            @test iszero(w.η) && iszero(w.q)
        end
    end

    @testset "Instantaneous depth, gravity and independent states" begin
        bed = TopographyForcing(bed=(x,t)->1-0.1t,bed_velocity=(x,t)->-0.1)
        drive = FaradayForcing(amplitude=0.2,frequency=2π)
        for family in (:cg,:dgsem)
            d = mesh(family,5,2;bounds=(0.,2.))
            for model in (:wave,:sv,:sgn)
                p = solver(d,model;gravity=1,forcing=bed)
                w = coefficients(p,0,0)
                reference = deepcopy(w)
                evolve!(w,p,0.5;step=0.005)
                @test w.η ≈ fill(0.05,length(w.η))
                @test volume(p,w) ≈ 2
                @test volume(p,w;t=0) ≈ 2.1
                @test volume(p,reference) ≈ 2
                @test conserved_quantities(p,w).volume ≈ 2
                @test conserved_quantities(p,w;t=0).volume ≈ 2.1
                @test energy(p,w) ≈ 0.05^2
            end
            s = solver(d,:wave;gravity=1,forcing=(bed,drive))
            c = capabilities(s)
            @test c.domain_type == typeof(domain(s)) && c.horizontal_dimension == 1
            @test c.variable_bed && c.moving_bed && c.arbitrary_precision
            @test length(repr(s)) < 120 && occursin("GalerkinSolver",repr(s))
            w = coefficients(s,0,0.2;t=0.25)
            @test volume(s,w) ≈ 1.95
            step!(w,TimeStepper(s,w),0.25)
            @test volume(s,w) ≈ 1.95
            @test energy(s,w) ≈ 0.8*0.025^2 + 0.95*0.2^2
            @test energy(s,w;t=0) ≈ 1.2*0.025^2 + 0.2^2
            @test conserved_quantities(s,w;t=0.25).energy ≈ 0.025^2 + 0.975*0.2^2
            @test volume(s,coefficients(s,0,0)) ≈ 2
            @test volume(s,w) ≈ 1.95
            evolve!(w,s,0.1;step=0.01)
            @test volume(s,w) ≈ 1.95
            @test energy(s,w) ≈ effective_gravity(drive,1,0.6)*0.035^2 + 0.94*0.2^2
            @test_throws DomainError volume(s,w;t=11)
            @test_throws DomainError coefficients(solver(d,:wave;forcing=TopographyForcing(bed=x->-1)),0,0)
        end
    end
    @testset "Electric pressure in each Galerkin equation" begin
        field = EHDForcing(field_strength=1,permittivity=0.1,depth=1,density=1,gravity=1)
        for family in (:cg,:dgsem)
            d = mesh(family,8,3;bounds=(0.,2π))
            K = DW._gal_stiff(d,1)
            for k in (:wave,:sv,:sgn,:isgn,:rsv,:boussinesq)
                off = solver(d,k;gravity=1,linearized=true)
                on = solver(d,k;gravity=1,linearized=true,forcing=field)
                w = coefficients(on,x->0.01sin(x),0)
                a,b = map(similar,w),map(similar,w)
                DW._gal_rhs!(a,off,w,0.)
                DW._gal_rhs!(b,on,w,0.)
                # The negative Maxwell square root has square 0.01 M⁻¹K.
                # Compare the change in the rate before the mass solve.
                P = on.options.electric
                @test dot(w.η,d.M*(P*w.η)) < 0
                @test d.M*(P*(P*w.η)) ≈ 0.01*(K*w.η) atol=1e-13
                μ = k === :isgn ? 2/5 : k in (:sgn,:boussinesq) ? 1/3 : 0.
                force = -(only(on.options.Q)*(P*w.η))
                expected = (d.M+μ*K)\force
                # DG Saint-Venant advances discharge, so its pressure
                # gradient is multiplied by the whole depth.
                family === :dgsem && k === :sv && (expected .*= 1 .+ w.η)
                @test norm(expected) > 1e-4
                @test b.q-a.q ≈ expected atol=1e-13
                @test b.η == a.η
            end
            for k in (:bbm,:kdv,:svard_kalisch)
                @test_throws ArgumentError solver(d,k;forcing=field)
            end
            for f in (field,TopographyForcing(bed=x->1),FaradayForcing(amplitude=0.2,frequency=1))
                @test_throws ArgumentError solver(d,:wave;forcing=(f,f))
            end
        end
    end
    @testset "Boundary input types and finite observations" begin
        for b in (SpongeLayer(right_width=2),DispersionPML(width=2,strength=1))
            y = apply_boundary!(ones(5),zeros(5),0:4,b,1.)
            @test y.η[4:5] ≈ exp.([-0.25,-1])
        end
        f = FaradayForcing(amplitude=0.1,frequency=1)
        e = EHDForcing(field_strength=1,depth=1)
        for x in (NaN,Inf,true)
            @test_throws ArgumentError electric_dispersion_shift(e,x)
            @test_throws ArgumentError effective_gravity(f,x,0)
            @test_throws ArgumentError effective_gravity(f,1,x)
            @test_throws ArgumentError wavemaker_boundary(ActiveWavemaker(depth=1,elevation=t->x),0)
            @test_throws ArgumentError wavemaker_boundary(ActiveWavemaker(depth=1,elevation=sin,velocity=t->x),0)
        end
        @test_throws ArgumentError TopographyForcing(bed=-1)
        @test_throws ArgumentError TopographyForcing(bed=true)
        @test_throws ArgumentError TransparentBoundary(depth=1,poles=true)
        @test_throws ArgumentError SpongeLayer(right_width=true)
        @test_throws ArgumentError SpongeLayer(strength=true)
        @test_throws ArgumentError SpongeLayer(exponent=true)
        @test_throws ArgumentError DispersionPML(width=1,strength=true)
        @test_throws ArgumentError ActiveWavemaker(depth=1,elevation=sin,gravity=true)
        @test_throws ArgumentError FaradayForcing(amplitude=true,frequency=2)
        @test_throws ArgumentError EHDForcing(depth=1,field_strength=true)
        @test_throws ArgumentError bloch_dispersion(:dg,:wave,true)
    end

    @testset "Guards and dispatch" begin
        @test_throws ArgumentError gll_nodes_weights(0)
        @test_throws ArgumentError ContinuousGalerkin((1,0))
        @test_throws ArgumentError ContinuousGalerkin(4;bounds=(1.,0.))
        @test_throws ArgumentError DiscontinuousGalerkin((3,3);variant=:hdg)
        @test_throws ArgumentError DiscontinuousGalerkin(3;tau=0)
        @test_throws ArgumentError DiscontinuousGalerkin(3;variant=:unknown)
        @test_throws ArgumentError DispersionPML(width=0,strength=1)
        @test_throws ArgumentError TransparentBoundary(depth=1,poles=0)
        @test_throws ArgumentError SpongeLayer(exponent=-1)
        @test_throws ArgumentError ActiveWavemaker(depth=-1,elevation=sin)
        @test_throws ArgumentError FaradayForcing(amplitude=0.2,frequency=-1)
        @test_throws ArgumentError EHDForcing(depth=1,field_strength=1,density=0)
        @test_throws ArgumentError bloch_dispersion(:other,:advection,0.1)
        @test_throws ArgumentError bloch_dispersion(:dg,:other,0.1)
        @test_throws ArgumentError bloch_dispersion(:compact_fd,:wave,0.1;order=5)
        @test_throws ArgumentError bloch_dispersion(:dg,:wave,4.)
        d = ContinuousGalerkin(4)
        @test_throws ArgumentError solver(d,:sgn;bc=ReflectiveWallBC())
        @test_throws ArgumentError solver(ContinuousGalerkin(4;periodic=false),:kdv)
        @test_throws DomainError elliptic_solve!(zeros(8),d,0,1,1)
        @test_throws ArgumentError elliptic_solve!(zeros(8),d,1,-1,1)
        @test_throws DimensionMismatch differentiate!(zeros(7),d,ones(8))
        @test isempty(Test.detect_ambiguities(DW;recursive=true))
    end
end
end
