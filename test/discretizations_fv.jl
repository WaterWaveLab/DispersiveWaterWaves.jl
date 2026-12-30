# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers
using DoubleFloats: Double64
using LinearAlgebra: dot, eigvals

# The inputs are cell means. The exact smooth simple wave follows from
# u = 2(c−1), c = √H, with the right characteristic speed 3c−2.
# Integrate its depth and discharge separately on each cell.
function fv_simple_error(n,rec)
    f = FiniteVolume(n; bounds=(0.,2.),reconstruction=rec,limiter=:mc,bc=:periodic)
    p = FiniteVolumeSolver(f;gravity=1)
    function exact(x,t)
        c = 1.
        for _ in 1:30
            c = 1+0.05sinpi(x-(3c-2)*t)
        end
        c^2,2(c-1)*c^2
    end
    meanfield(x,t,j) = (exact(x-1/n,t)[j]+4exact(x,t)[j]+exact(x+1/n,t)[j])/6
    x = surface_nodes(p)
    H,Q = meanfield.(x,0.,1), meanfield.(x,0.,2)
    s = fv_state(p,H.-1,Q./H)
    evolve!(s,p,0.25)
    sum(abs,s.H.-meanfield.(x,0.25,1))/n
end

# Rotate the wave by π/4 to test the tangential average of the flux.
function fv_oblique_error(n)
    f = FiniteVolume((n,n); bounds=(0.,2.),reconstruction=:cweno,bc=:periodic)
    p = FiniteVolumeSolver(f;gravity=1)
    function exact(z,t)
        c = 1.
        for _ in 1:24
            c = 1+0.075sinpi(z-sqrt(2)*(3c-2)*t)
        end
        c^2,sqrt(2)*(c-1)*c^2
    end
    # Tensor product of the three-point quadrature for a diagonal wave.
    function means(t,component)
        values = [exact(i/n,t)[component] for i in 0:2n-1]
        avg(k) = sum(w*values[mod(2k+l-3,2n)+1] for (l,w) in enumerate((1,8,18,8,1)))/36
        [avg(i+j-1) for i in 1:n, j in 1:n]
    end
    H,Q = means(0.,1),means(0.,2)
    s = fv_state(p,H.-1,(Q./H,Q./H))
    evolve!(s,p,0.15)
    sum(abs,s.H.-means(0.15,1))/n^2
end

# Integrate the Serre profile of Khakimzyanov et al. (2020),
# Khakimzyanov2019, p. 58, Eq. (2.38), exactly over each cell.
function fv_serre_error(n,rec,path; λ=100)
    f = FiniteVolume(n;bounds=(-20.,20.),bc=:periodic,reconstruction=rec,
                     limiter=:mc,dispersive_path=path)
    p = FiniteVolumeSolver(f;model=:sgn,gravity=1,λ)
    c,k,dx = sqrt(1.3),sqrt(0.9)/(2sqrt(1.3)),40/n
    meanη(x,t) = 0.3/(k*dx)*(tanh(k*(x+dx/2-c*t))-tanh(k*(x-dx/2-c*t)))
    x = surface_nodes(p)
    η = meanη.(x,0)
    s = fv_state(p,η,c.*η./(1 .+ η))
    evolve!(s,p,0.5)
    ref = meanη.(x,0.5)
    e = sum(abs,surface_elevation(p,s).-ref)*dx
    v = sum(abs,velocity(p,s).-c.*ref./(1 .+ ref))*dx
    (; e,v,H=s.H)
end

# Stoker (1992), Stoker1958b, Section 10.8, Eqs. (10.8.1) to (10.8.7).
# The dry limit is the Ritter fan in Delestre et al. (2013), Delestre2013b,
# p. 289. The dam is at zero and the upstream depth and gravity are one.
function fv_dam_reference(h)
    lo,hi = h,1.
    for _ in 1:60
        y = (lo+hi)/2
        if (y-h)^2*(y+h) > 8h*y*(1-sqrt(y))^2
            hi = y
        else
            lo = y
        end
    end
    mid = h==0 ? 0. : hi
    c = sqrt(mid)
    front = h==0 ? 2. : 2mid*(1-c)/(mid-h)
    return z -> z <= -1 ? (1.,0.) : z < 2-3c ? (((2-z)/3)^2,2(1+z)/3) :
                z < front ? (mid,2(1-c)) : (h,0.)
end

# The steady head in Dutykh and Clamond (2016), Dutykh2013, Eq. (2.13),
# is gη + (1+dₓ²)u²/2. With H = d + η and Hu = F, g = d₀ = 1,
# the coefficient of −H² in the cubic is d(x) + F²/2. Taking 1 + F²/2
# as in Eq. (2.24) or Clamond2024, Eq. (4.87), leaves residual −dₓ.
function fv_steady_depth(d,slope,F,plus)
    A,B = d+F^2/2,F^2*(1+slope^2)/2
    θ = acos(1-27B/(2A^3))/3
    A/3*(1+2cos(θ-(plus ? 0 : 2pi/3)))
end

# Differentiate the complete wet-cell rate in the sine and cosine
# directions. The second component is the stored momentum of the solver.
function fv_linear_frequencies(p,θ)
    D = DispersiveWaterWaves
    state = fv_state(p,0,0)
    u = D._fv_data(state)
    du = map(similar,u)
    n = length(u.H)
    v = cis.(θ .* (0:n-1))
    function rate(a,b)
        u.H .= 1 .+ a
        u.q .= b
        D._fv_rhs!(du,u,p,state.widths,state.x,0.,1e-5,nothing)
        return [dot(v,du.H),dot(v,du.q)]/n
    end
    function column(a,b)
        h = 1e-7
        diff(z) = (rate(h*a*z,h*b*z)-rate(-h*a*z,-h*b*z))/(2h)
        return diff(real(v))+im*diff(imag(v))
    end
    return eigvals(im*hcat(column(1,0),column(0,1)))
end

@testset "Finite volumes" begin
    @testset "Wet periodic Bloch frequencies and damping" begin
        for flux in (:rusanov,:hll,:hllc), k in (:sv,:sgn,:isgn)
            d = FiniteVolume(16;bounds=(0.,16.),bc=:periodic,reconstruction=:cweno,flux)
            model = k == :sv ? :saint_venant : :sgn
            p = FiniteVolumeSolver(d;gravity=1,model,β=k == :isgn ? 2/15 : 0)
            for θ in (π/4,π/2,3π/4)
                λ = fv_linear_frequencies(p,θ)
                b = bloch_dispersion(d,k,θ)
                @test λ[argmax(real.(λ))] ≈ b.ω_h atol=1e-7
                @test λ[argmin(real.(λ))] ≈ -conj(b.ω_h) atol=1e-7
            end
        end
        # Freeze the centred slope for the two nonlinear limiters.
        # Measure the elliptic response separately from the face flux.
        for reconstruction in (:muscl,:uno,:cweno)
            d = FiniteVolume(16;bounds=(0.,16.),bc=:periodic,reconstruction)
            p = FiniteVolumeSolver(d;model=:sgn,gravity=1)
            @test capabilities(p).moving_bed && capabilities(p).variable_bed
            @test startswith(repr(p),"FiniteVolumeSolver") && length(repr(p)) < 120
            for θ in (π/4,π/2,3π/4)
                s = fv_state(p,0,0)
                s.q .= cos.(θ .* (0:15))
                gain = dot(s.q,velocity(p,s))/dot(s.q,s.q)
                a = bloch_dispersion(d,:advection,θ)
                b = bloch_dispersion(d,:sgn,θ)
                @test b.discrete ≈ a.discrete*sqrt(gain)
                @test b.damping == a.damping
            end
        end
        for path in (:pressure,:relaxation)
            d = FiniteVolume(16;dispersive_path=path)
            @test_throws ArgumentError bloch_dispersion(d,:sgn,π/2)
        end
    end
    @testset "Still water over a hump, a step and an island" begin
        for T in (Float64,BigFloat), n in ((12,),(9,8))
            tol = T === Float64 ? 1e-14 : big"1e-30"
            level = T(1)/8
            for bed in (:hump,:step,:island)
                d = map(CartesianIndices(n)) do I
                    r² = sum(k -> ((T(2I[k]-1)/n[k])-1)^2,eachindex(n))
                    bed === :hump ? 1-exp(-4r²)/2 :
                    bed === :step ? (I[1] <= n[1]÷2 ? T(2) : T(1)/10) :
                    1-2exp(-6r²)
                end
                for rec in (:muscl,:uno,:cweno), flux in (:rusanov,:hll,:hllc)
                    f = FiniteVolume(n;bounds=(zero(T),one(T)),reconstruction=rec,flux)
                    p = FiniteVolumeSolver(f;depth=d,gravity=1)
                    s = fv_state(p,level,0)
                    h0 = copy(s.H)
                    evolve!(s,p,T(1)/12)
                    @test maximum(abs,s.H.-h0) < tol
                    @test maximum(abs,s.q) < tol
                    @test maximum(abs,s.r) < tol
                    @test minimum(s.H) >= 0
                    @test maximum(abs,surface_elevation(p,s).-max.(level,.-d)) < tol
                end
            end
        end
    end

    @testset "Closed and periodic domains, deterministic contact transport" begin
        for n in ((32,),(20,16)), bc in (:periodic,:wall), flux in (:rusanov,:hll,:hllc)
            f = FiniteVolume(n;bc,flux,reconstruction=:cweno)
            p = FiniteVolumeSolver(f;gravity=1)
            η = [0.05prod(k -> cospi((2I[k]-1)/n[k]),eachindex(n)) for I in CartesianIndices(n)]
            s = fv_state(p,η,0)
            copy_s = deepcopy(s)
            V = conserved_quantities(p,s).volume
            evolve!(s,p,0.08)
            evolve!(copy_s,p,0.08)
            @test abs(conserved_quantities(p,s).volume-V) < 64eps()
            @test s.H == copy_s.H && s.q == copy_s.q && s.r == copy_s.r
            @test maximum(abs,s.q) > 0.001
            @test length(n)==1 || maximum(abs,s.r)>0.001
        end
        for flux in (:hllc,:hll)
            p = FiniteVolumeSolver(FiniteVolume((24,8);bc=:periodic,flux);gravity=1)
            s = fv_state(p,0,(x,y) -> (0.,x<0.5 ? -1. : 1.))
            v = copy(s.r)
            evolve!(s,p,0.1)
            @test maximum(abs,s.q) < 1e-14
            @test flux === :hllc ? maximum(abs,s.r.-v)<1e-14 : maximum(abs,s.r.-v)>0.1
        end
    end

    @testset "Smooth waves and the three Serre formulations" begin
        for rec in (:muscl,:uno,:cweno)
            order = rec === :cweno ? 3 : 2
            eu = [fv_simple_error(n,rec) for n in (80,160,320)]
            @test all(abs.(log2.(eu[1:2]./eu[2:3]).-order) .< 0.22)
            for path in (:elliptic,:pressure)
                results = [fv_serre_error(n,rec,path) for n in (160,320,640)]
                errors = [r.e for r in results]
                @test abs(log2(errors[1]/errors[3])/2-order)<0.3
                @test abs(log2(errors[2]/errors[3])-order)<0.35
                @test results[3].v < results[2].v < results[1].v
            end
        end
        diagonal = fv_oblique_error.((16,32,64))
        @test abs(log2(diagonal[1]/diagonal[2])-3)<0.15
        @test abs(log2(diagonal[2]/diagonal[3])-3)<0.15
        previous = fill(Inf,3)
        for n in (100,200,400)
            a,b,c = map(path -> fv_serre_error(n,:cweno,path;λ=(n/10)^2),
                        (:elliptic,:pressure,:relaxation))
            differences = [sum(abs,x.H.-y.H)*40/n for (x,y) in ((a,b),(a,c),(b,c))]
            @test all(differences .< previous)
            @test c.e < 0.04*(100/n)^1.5
            @test c.v < 0.025*(100/n)
            previous = differences
        end
        @test maximum(previous)<0.003
    end

    @testset "Dry and wet dam breaks, Thacker oscillation and beach" begin
        for rec in (:muscl,:uno,:cweno), h in (0.,0.2)
            prev_error = Inf
            exact = fv_dam_reference(h)
            for n in (100,200,400)
                p = FiniteVolumeSolver(FiniteVolume(n;bounds=(-2.,2.),reconstruction=rec);
                                       gravity=1,depth=0)
                x = surface_nodes(p)
                s = fv_state(p,x -> x<0 ? 1. : h,0)
                for _ in 1:4
                    evolve!(s,p,0.125)
                    @test minimum(s.H)>=0
                end
                ref = exact.(x./s.t)
                err = sum(abs,s.H.-first.(ref))*4/n
                @test err < 0.75prev_error
                @test err < 0.026*(100/n)^0.75
                @test sum(abs,s.q.-first.(ref).*last.(ref))*4/n < 0.05*(100/n)^0.6
                @test maximum(abs,velocity(p,s)) < 2.1
                @test abs(conserved_quantities(p,s).mass-2*(1+h))<1e-13
                prev_error = err
            end
        end
        # Thacker (1981), Thacker1981, p. 503, Eqs. (33) and (34).
        # The bowl has half-width one, depth one half and angular frequency one.
        for rec in (:muscl,:uno,:cweno), n in (100,200,400)
            p = FiniteVolumeSolver(FiniteVolume(n;bounds=(-2.,2.),reconstruction=rec);
                                   gravity=1,depth=x -> (1-x*x)/2)
            x = surface_nodes(p)
            s = fv_state(p,x -> 0.4x-0.08,0)
            M = sum(s.H)
            for _ in 1:4
                evolve!(s,p,π/8)
                @test minimum(s.H)>=0
            end
            H = max.(0.,(1 .- x.^2)./2)
            @test sum(abs,s.H.-H)*4/n < 0.019*(100/n)^1.4
            @test sum(abs,s.q.+0.4 .* H)*4/n < 0.03*(100/n)
            @test abs(sum(s.H)/M-1)<1e-13
        end
        p = FiniteVolumeSolver(FiniteVolume(120;bounds=(-1.,1.));depth=x -> -x,gravity=1)
        s = fv_state(p,x -> 0.15exp(-60(x+0.15)^2),0.3)
        wet = count(>(0.001),s.H)
        evolve!(s,p,0.15)
        @test minimum(s.H)>=0 && count(>(0.001),s.H)>wet
    end

    @testset "Both steep-bed branches and the moving-bed work" begin
        d(x) = 1+0.08cospi(2x)
        slope(x) = -0.16π*sinpi(2x)
        F = 0.3
        for plus in (false,true), n in (64,128,256)
            p = FiniteVolumeSolver(FiniteVolume(n;bc=:periodic,reconstruction=:uno);
                                   model=:msv,depth=d,gravity=1)
            x = surface_nodes(p)
            H = fv_steady_depth.(d.(x),slope.(x),F,plus)
            head(h) = h .- d.(x) .+ (1 .+ slope.(x).^2).*(F./h).^2 ./ 2
            @test maximum(abs,head(H).-F^2/2)<2e-14
            literal = fv_steady_depth.(1.,slope.(x),F,plus)
            @test maximum(abs,head(literal).-F^2/2)>0.07
            s = fv_state(p,H.-d.(x),F./H)
            E = energy(p,s)
            evolve!(s,p,0.08)
            @test sum(abs,s.H.-H)/n < 2e-5*(64/n)^1.95
            @test sum(abs,velocity(p,s).-F./H)/n < 1.5e-4*(64/n)^1.95
            @test abs(energy(p,s)-E)<4e-10*(64/n)^4
        end
        # A rigidly accelerating piston gives v = −d_t. The physical
        # work in Eq. (2.19) integrates to H(Δv²/2 − g Δd).
        for model in (:msv,:saint_venant), n in (12,(9,8))
            bottom(z...) = 1+last(z)^2/4
            rate(z...) = last(z)/2
            p = FiniteVolumeSolver(FiniteVolume(n);model,gravity=2,depth=bottom,
                                   bed_rate=rate,bed_acceleration=0.5)
            s = fv_state(p,0,0)
            E = energy(p,s)
            evolve!(s,p,0.25)
            @test maximum(abs,s.H.-1)<1e-14
            @test maximum(abs,surface_elevation(p,s).+s.t^2/4)<1e-14
            work = -s.t^2/2 + (model === :msv ? s.t^2/8 : 0)
            @test abs(energy(p,s)-E-work)<2e-14
        end
    end

    @testset "Regularisation, pressure sign test and breaking" begin
        p = FiniteVolumeSolver(FiniteVolume(200;bc=:outflow,bounds=(-10.,10.));
                               model=:rsv,gravity=1)
        s = fv_state(p,x -> 0.1*(1-tanh(x)),0)
        evolve!(s,p,0.5)
        @test sum(abs,diff(s.H))<0.200001
        @test maximum(diff(s.H))<1e-8
        @test maximum(s.q)>0.025
        for n in (24,(12,9))
            f = FiniteVolume(n;bc=:periodic,dispersive_path=:pressure)
            p = FiniteVolumeSolver(f;model=:sgn,gravity=1,depth=2)
            s = fv_state(p,0,0)
            @test well_posedness_monitor(p,s).minimum ≈ 1/16
            p = FiniteVolumeSolver(f;model=:sgn,gravity=1,depth=(x,a...) -> 1+0.2cospi(2x))
            s = fv_state(p,0,0)
            @test !well_posedness_monitor(p,s).well_posed
            @test_throws DomainError evolve!(s,p,0.01)
            @test s.t == 0
        end
        # A plane bed has positive coefficient 2/(H³(4+dₓ²)) at rest,
        # including the wall where the Robin term enters the matrix.
        p = FiniteVolumeSolver(FiniteVolume(64;dispersive_path=:pressure);
                               model=:sgn,gravity=1,depth=x -> 1+x/4)
        s = fv_state(p,0,0)
        ref = 2 ./ (s.H.^3 .* (4+1/16))
        @test maximum(abs,well_posedness_monitor(p,s).coefficient.-ref)<2e-5
        evolve!(s,p,0.01)
        @test maximum(abs,s.q)<1e-13
        for path in (:elliptic,:pressure,:relaxation)
            energies = Float64[]
            for breaking in (false,true)
                f = FiniteVolume(80;bc=:periodic,dispersive_path=path)
                p = FiniteVolumeSolver(f;model=:sgn,gravity=1,breaking,
                    eddy_viscosity=0.04,slope_threshold=0.001)
                s = fv_state(p,x -> 0.04sinpi(2x),x -> 0.1sinpi(4x))
                E = energy(p,s)
                evolve!(s,p,0.03)
                @test abs(volume(p,s)-1)<1e-13
                push!(energies,energy(p,s)-E)
            end
            @test energies[2]<energies[1]<0
        end
        for path in (:elliptic,:pressure,:relaxation), n in (32,(18,12))
            f = FiniteVolume(n;bc=:periodic,dispersive_path=path)
            p = FiniteVolumeSolver(f;model=:sgn,gravity=1)
            s = fv_state(p,(x,z...) -> 0.025cospi(2x),0)
            ref = copy(s.H)
            evolve!(s,p,0.02)
            @test maximum(abs,s.H.-ref)>1e-6 && minimum(s.H)>0.96
            @test abs(volume(p,s)-1)<1e-13
            @test maximum(abs,s.r)<1e-12
        end
        # The regularised choice makes the two gradient coefficients equal.
        f = FiniteVolume(48;bc=:periodic)
        bed = x -> 1+0.1cospi(2x)
        opts = (; gravity=1,depth=bed)
        a = FiniteVolumeSolver(f;model=:rsv,ε=1//2,opts...)
        b = FiniteVolumeSolver(f;model=:sgn,β1=1//3,β2=1,opts...)
        c = FiniteVolumeSolver(f;model=:sgn,β1=2//15,β2=2//15,opts...)
        states = map((a,b,c)) do p
            s = fv_state(p,x -> 0.01cospi(2x),0)
            evolve!(s,p,0.02)
        end
        @test states[1].H ≈ states[2].H
        @test maximum(abs,states[1].H.-states[3].H)>1e-6
        rest = fv_state(a,0,0)
        evolve!(rest,a,0.05)
        @test maximum(abs,rest.q)<1e-11
    end

    @testset "Moving grid and conservative overlap" begin
        p = FiniteVolumeSolver(FiniteVolume(64);moving_grid=true,adaptivity=4,gravity=1)
        s = fv_state(p,x -> 0.1exp(-100(x-0.5)^2),0)
        x = copy(only(s.x))
        η = surface_elevation(p,s)
        # Compute the monitor integral independently from the old means.
        M = [1+128abs(η[min(i+1,64)]-η[max(i-1,1)]) for i in 1:64]
        mass = volume(p,s)
        DispersiveWaterWaves._fv_redistribute!(p,s)
        edges = [0.;cumsum(only(s.widths))]
        integrals = [sum(M[j]*max(0,min(edges[i+1],j/64)-max(edges[i],(j-1)/64))
                         for j in 1:64) for i in 1:64]
        @test maximum(integrals)-minimum(integrals)<1e-14
        @test abs(volume(p,s)-mass)<1e-14
        @test minimum(only(s.widths))<0.01
        evolve!(s,p,0.03)
        @test issorted(only(s.x)) && minimum(only(s.widths))>0
        @test maximum(abs,only(s.x).-x)>0.01
        @test abs(volume(p,s)-mass)<1e-13
        @test minimum(s.H)>0
    end

    @testset "Spatial contracts, cell centres and elliptic inversion" begin
        f = FiniteVolume(32)
        coast = CoastalGridDomain(((-1.,1.),))
        tank = BoundedBasinDomain(((-1.,1.),(-2.,2.));depth=2)
        box = PeriodicBoxDomain(2.,32;depth=2)
        @test spatial_nodes(f,coast) == spatial_nodes(f,tank)
        @test first(spatial_nodes(f,box)) == 1/32
        @test last(spatial_nodes(f,coast)) == 31/32
        @test discretization(FiniteVolumeSolver(box,f)).bc == ((:periodic,:periodic),)
        @test fv_state(FiniteVolumeSolver(f,tank),0,0).H == fill(2.,32)
        rect = FiniteVolume((12,8))
        B = ((-1f0,1f0),(0f0,1f0))
        @test spatial_nodes(rect,CoastalGridDomain(B)) ==
              spatial_nodes(rect,BoundedBasinDomain((B...,(-1f0,1f0));depth=1))
        x,y = spatial_nodes(rect)
        v = [a^2+3b for a in x,b in y]
        @test maximum(abs,differentiate!(similar(v),rect,v;axis=2).-3)<1e-12
        @test maximum(abs,differentiate!(v,rect,v;order=2).-2)<1e-11
        for n in (32,(16,12)), bc in (:periodic,:wall)
            f = FiniteVolume(n;bc)
            H = fill(2.,f.sizes)
            # The eigenvectors of the cell-centred Neumann difference are cosines.
            k = bc===:periodic ? 2π : π
            ref = [prod(j -> cos(k*(I[j]-0.5)/f.sizes[j]),eachindex(f.sizes))
                   for I in CartesianIndices(H)]
            μ = sum(j -> 4f.sizes[j]^2*sin(k/(2f.sizes[j]))^2,eachindex(f.sizes))
            rhs = (2+8μ/3).*ref
            @test maximum(abs,elliptic_solve!(similar(H),f,H,1/3,rhs).-ref)<1e-11
            H[1] = 0
            @test elliptic_solve!(similar(H),f,H,0.2,H)[1] == 0
            mesh = FiniteVolume(n;bc,reconstruction=:cweno)
            p = FiniteVolumeSolver(mesh;gravity=1,model=:sgn)
            @test capabilities(p).well_balanced
            η = [0.1sinpi(2I[1]/32) for I in CartesianIndices(H)]
            u = [0.2cospi(sum(k -> (2I[k]-1)/f.sizes[k],eachindex(f.sizes)))
                 for I in CartesianIndices(H)]
            s = fv_state(p,η,n isa Integer ? u : (u,u))
            v = velocity(p,s)
            @test n isa Integer ? maximum(abs,v.-u)<1e-12 :
                all(a -> maximum(abs,a.-u)<1e-12,v)
        end
    end

    @testset "Precision, time integrators and boundaries" begin
        for T in (Float32,Float64,Double64,BigFloat), n in (12,(8,6))
            f = FiniteVolume(n;bounds=(zero(T),one(T)),bc=:periodic,reconstruction=:cweno)
            p = FiniteVolumeSolver(f;gravity=1)
            s = fv_state(p,(x,z...) -> cospi(2x)/T(10),0)
            @test eltype(s.H) === T && cfl_step(p,s) isa T
            evolve!(s,p,1//100)
            @test eltype(surface_elevation(p,s)) === T && s.t isa T
            @test abs(conserved_quantities(p,s).volume-1)<128eps(T)
            @test maximum(abs,s.q)>0
            H = ones(T,f.sizes)
            @test maximum(abs,elliptic_solve!(similar(H),f,H,T(1)/3,H).-1)<1000eps(T)
        end
        for method in (SSPRK22(),SSPRK33(),SSPRK43(),SSPRK104(),LawsonDP54(),IMEXARS343())
            p = FiniteVolumeSolver(FiniteVolume(20;bc=:periodic);gravity=1,quadratic=0.5,method)
            s = fv_state(p,0,1)
            evolve!(s,p,0.2)
            @test maximum(abs,velocity(p,s).-10/11)<2e-6
            @test abs(volume(p,s)-1)<1e-14
        end
        p = FiniteVolumeSolver(FiniteVolume(16;bc=:periodic);gravity=1,method=IMEXARS343())
        s = fv_state(p,0,1)
        evolve!(s,p,0.2)
        @test maximum(abs,s.q.-1)<1e-14
        p = FiniteVolumeSolver(FiniteVolume(16;bc=:periodic,limiter=:vanleer);
                               gravity=1,manning=0.25)
        s = fv_state(p,0,1)
        evolve!(s,p,0.2)
        @test maximum(abs,velocity(p,s).-80/81)<1e-6
        p = FiniteVolumeSolver(FiniteVolume(24;bc=(:inflow,:outflow));
                               inflow=(x,t) -> (0.1,0.2),gravity=1)
        s = fv_state(p,0,0)
        evolve!(s,p,0.05)
        @test volume(p,s)>1 && s.H[1]>1
    end

    @testset "Input guards and method consistency" begin
        @test_throws ArgumentError FiniteVolume(0)
        @test_throws ArgumentError FiniteVolume((6,7,8))
        @test_throws ArgumentError FiniteVolume(8;bounds=(1,0))
        @test_throws ArgumentError FiniteVolume(8;wet_dry=1)
        @test_throws ArgumentError FiniteVolume(8;dry_tol=0)
        @test_throws ArgumentError FiniteVolume(8;limiter=:bad)
        @test_throws ArgumentError FiniteVolume(8;reconstruction=:bad)
        @test_throws ArgumentError FiniteVolume(8;flux=:bad)
        @test_throws ArgumentError FiniteVolume(8;dispersive_path=:bad)
        @test_throws ArgumentError FiniteVolume(8;bc=(:periodic,:wall))
        @test_throws ArgumentError FiniteVolumeSolver(FiniteVolume(8;bc=:inflow))
        @test_throws ArgumentError FiniteVolumeSolver(FiniteVolume((8,8));moving_grid=true)
        f = FiniteVolume(8)
        @test_throws ArgumentError FiniteVolumeSolver(f;model=:unknown)
        @test_throws ArgumentError FiniteVolumeSolver(f;depth=Inf)
        @test_throws ArgumentError FiniteVolumeSolver(f;gravity=-1)
        @test_throws ArgumentError FiniteVolumeSolver(f;λ=0)
        @test_throws ArgumentError FiniteVolumeSolver(f;model=:sgn,β1=-1)
        @test_throws ArgumentError FiniteVolumeSolver(f;model=:sgn,β2=1,dispersive_path=:pressure)
        @test_throws ArgumentError FiniteVolumeSolver(f;method=:ssprk)
        @test_throws ArgumentError FiniteVolumeSolver(f,CoastalGridDomain(((0.,1.),);coordinates=:spherical))
        @test_throws DimensionMismatch spatial_nodes(f,PeriodicBoxDomain((1.,1.),(8,8)))
        @test_throws DimensionMismatch differentiate!(zeros(8),f,zeros(7))
        @test_throws ArgumentError differentiate!(zeros(8),f,zeros(8);order=3)
        @test_throws ArgumentError elliptic_solve!(zeros(8),f,ones(8),-1,ones(8))
        @test_throws ArgumentError fv_state(FiniteVolumeSolver(FiniteVolume(8;wet_dry=false)),-1,0)
        p = FiniteVolumeSolver(f)
        @test_throws DimensionMismatch fv_state(p,zeros(9),0)
        @test_throws ArgumentError fv_state(p,NaN,0)
        w = fv_state(p,0,0)
        @test_throws ArgumentError cfl_step(p,w;cfl=0)
        @test_throws ArgumentError evolve!(w,p,-1)
        @test_throws ArgumentError evolve!(w,p,1;step=0)
        @test isempty(Test.detect_ambiguities(DispersiveWaterWaves))
    end
end

@testset "Finite-volume breaking, dry cells and momentum diffusion" begin
    f = FiniteVolume(16;bc=:periodic)
    for option in (false,nothing)
        p = FiniteVolumeSolver(f;breaking=option)
        @test !p.breaking && isnothing(breaking_model(p)) && isnothing(breaking_criterion(p))
        @test iszero(breaking_onset(p,fv_state(p,0,0)).viscosity)
    end
    @test_throws ArgumentError FiniteVolumeSolver(f;breaking=:roller)
    old = FiniteVolumeSolver(f;breaking=true,slope_threshold=1,froude_threshold=1,gravity=1)
    @test breaking_model(old) isa AbstractBreakingModel
    @test breaking_criterion(old) isa KazoleaRicchiutoCriterion
    @test occursin("breaking=true",sprint(show,old))
    # A pure discharge gradient must leave the old two-test switch off.
    s = fv_state(old,0,x -> 0.2sinpi(4x))
    @test !any(breaking_onset(old,s).breaking)
    fresh = FiniteVolumeSolver(f;breaking=breaking_model(old),gravity=1)
    @test any(breaking_onset(fresh,s).breaking)
    everywhere = FiniteVolumeSolver(f;breaking=true,slope_threshold=0,eddy_viscosity=0.02)
    @test all(==(0.02),breaking_onset(everywhere,s).viscosity)
    rules = (KazoleaRicchiutoCriterion(),DAlessandroCriterion(),BarthelemyBannerCriterion())
    for c in rules, make in (EddyViscosityBreaking,RollerBreaking)
        bm = make(;criterion=c)
        p = FiniteVolumeSolver(f;gravity=1,breaking=bm)
        @test p.breaking && breaking_model(p) === bm && breaking_criterion(p) === c
        @test occursin(string(nameof(make)),sprint(show,p))
        s = fv_state(p,0,x -> 1.3sinpi(2x))
        info = breaking_onset(p,s)
        @test info.breaking === info.indicator && any(info.breaking)
        @test maximum(info.viscosity)>0 && iszero(info.viscosity[.!info.breaking])
        @test cfl_step(p,s) <= 0.45/(2maximum(info.viscosity)*16^2)
        @test cfl_step(p,s) < cfl_step(FiniteVolumeSolver(f;gravity=1),s)
        start = volume(p,s)
        evolve!(s,p,0.002)
        @test abs(volume(p,s)-start)<1e-13 && minimum(s.H)>0
        @test abs(momentum(p,s))<1e-13
        mesh = FiniteVolume((8,6);bounds=(0f0,1f0),dry_tol=0.01f0)
        tank = FiniteVolumeSolver(mesh;breaking=bm,gravity=1)
        wet = fv_state(tank,(x,y) -> x<0.5 ? -1 : 0,(0,2))
        z = breaking_onset(tank,wet)
        @test eltype(z.viscosity)==Float32
        @test !any(z.breaking[wet.H .<= mesh.dry_tol])
        @test all(isfinite,z.viscosity) && iszero(z.viscosity[wet.H .<= mesh.dry_tol])
    end
end

# Observe the same incident pulse on a sloping bed every 50 milliseconds.
function fv_shoal(model,bm)
    f = FiniteVolume(160;bounds=(0.,10.),limiter=:mc)
    bed(x) = 0.27-0.13tanh((x-5)/1.3)
    pulse(x) = 0.16exp(-((x-2)/0.72)^2)
    p = FiniteVolumeSolver(f;model,depth=bed,gravity=9.81,breaking=bm,method=SSPRK22())
    s = fv_state(p,pulse,x -> 5pulse(x))
    v0,e0 = volume(p,s),energy(p,s)
    first_step,first_mask = 0,falses(length(s.H))
    fr = 1.
    error = 0.
    for j in 1:55
        evolve!(s,p,0.05)
        error = max(error,abs(volume(p,s)-v0))
        mask = breaking_onset(p,s).breaking
        any(mask) || continue
        if iszero(first_step)
            first_step,first_mask = j,mask
        end
        i = findfirst(mask)
        stop = something(findnext(!,mask,i),length(mask)+1)
        lo,hi = extrema(@view s.H[i:stop-1])
        number = zone_froude(hi,lo)
        @test number^2 ≈ hi*(hi+lo)/(2lo^2)
        fr = max(fr,number)
    end
    @test error < 1e-13 && minimum(s.H)>0
    (;first_step,first_mask,fr,loss=e0-energy(p,s))
end

@testset "Onset, zone depth ratio and loss on the same shoal" begin
    rules = (KazoleaRicchiutoCriterion(),DAlessandroCriterion(),BarthelemyBannerCriterion(;threshold=0.48))
    for model in (:sgn,:saint_venant)
        control = fv_shoal(model,false)
        eddy = map(c -> fv_shoal(model,EddyViscosityBreaking(;criterion=c)),rules)
        roller = fv_shoal(model,RollerBreaking(;criterion=first(rules)))
        @test control.first_step == 0
        @test allunique(map(r -> r.first_step,eddy))
        @test allunique(map(r -> r.first_mask,eddy))
        @test all(r -> r.first_step>0 && r.fr>1 && r.loss>control.loss>0,(eddy...,roller))
        @test roller.first_step == first(eddy).first_step
        @test !isapprox(roller.loss,first(eddy).loss;rtol=1e-4)
    end
end
