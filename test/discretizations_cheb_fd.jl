# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module ChebyshevAndDifferenceTests

using Test, LinearAlgebra, SparseArrays, DoubleFloats
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers
const DWW = DispersiveWaterWaves
const precisions = (Float32, Float64, Double64, BigFloat)

# A prescribed physical field determines the load independently of the
# differentiation and multiplication matrices used in the solvers.
function cheb_solution(T,n,bc)
    d = ChebyshevUltraspherical(n; T)
    x = spatial_nodes(d,nothing)
    h = @. 1+x^2/8
    y = bc === :dirichlet ? sinpi.(x) : cospi.(x)
    dy = T(π)*(bc === :dirichlet ? cospi.(x) : -sinpi.(x))
    b = @. h*y+(h^3*T(π)^2*y-3h^2*x/4*dy)/3
    A = ultraspherical_elliptic_matrix(d,h,one(T)/3; bc)
    v = elliptic_solve!(similar(x),d,h,one(T)/3,b; bc)
    @test eltype(A) === T
    @test issparse(A)
    @test nnz(A) < 16n
    @test maximum(abs,v-y) < 150eps(T)
    return A
end

function transforms(T)
    for mapping in (:bounded,:semi_infinite,:infinite)
        d = ChebyshevUltraspherical(17; T,mapping,scale=2)
        x = spatial_nodes(d)
        @test eltype(x) === T
        @test issorted(x) && all(isfinite,x)
        z = if mapping === :bounded
            @test (x[1],x[end]) == (-1,1)
            x
        elseif mapping === :semi_infinite
            @test first(x) > 0
            (x .- 2)./(x .+ 2)
        else
            @test x ≈ -reverse(x)
            x ./ sqrt.(4 .+ x.^2)
        end
        v = @. 4z^3-3z
        c = chebyshev_coefficients(d,v)
        @test eltype(c) === T
        @test maximum(abs,c - T[zeros(3);1;zeros(13)]) < 80eps(T)
        @test maximum(abs,chebyshev_values(d,c) - v) < 80eps(T)
        @test maximum(abs,differentiate!(copy(v),d,v) - (12z.^2 .- 3).*d.metric) < 6000eps(T)
        w = clenshaw_curtis_weights(d)
        @test eltype(w) === T && minimum(w) > 0
        @test abs(dot(w,d.metric)-2) < 40eps(T)
    end
    d = ChebyshevUltraspherical(19;bounds=(-2,3),T)
    x = spatial_nodes(d)
    v = x.^4
    @test differentiate!(v,d,v;order=2) === v
    # Endpoint amplification of data errors in the second derivative
    # scales as degree⁴ times the square of the affine metric.
    @test maximum(abs,v-12x.^2) < eps(T)*maximum(abs,x)^4*18^4*(T(2)/5)^2
    @test abs(dot(clenshaw_curtis_weights(d),x.^4)-55) < 1000eps(T)
    c = T[0,0,1,0,0]
    @test ultraspherical_convert(5;T)*c == T[-1//2,0,1//2,0,0]
    @test ultraspherical_convert(5,1;T)*c ≈ T[-1//3,0,1//3,0,0]
    @test ultraspherical_diff(5;T)*c == T[0,2,0,0,0]
    @test ultraspherical_diff(5,2;T)*c == T[4,0,0,0,0]
    @test ultraspherical_diff(5,3;T)[1,4] == 24
    @test ultraspherical_multiply(c)*c == T[1//2,0,0,0,1//2]
    @test ultraspherical_multiply(c,1)*c ≈ T[1,0,1,0,1]
    @test ultraspherical_multiply(T[0,1],2;N=3)*T[0,1,0] ≈ T[8//3,0,4//3]
    @test issparse(ultraspherical_multiply(c,2))
    # Test an exact polynomial solution at high precision, with no
    # analytic truncation error to hide a conversion to machine arithmetic.
    d = ChebyshevUltraspherical(17;T)
    x = spatial_nodes(d)
    y = @. (1-x^2)^2
    b = @. 2y - 2*(12x^2-4)
    @test maximum(abs,elliptic_solve!(similar(x),d,2,1//4,b)-y) < 500eps(T)
end

profile(x) = 0.2sech(sqrt(0.6)*x/2)^2
profile_x(x) = -sqrt(0.6)*tanh(sqrt(0.6)*x/2)*profile(x)

function rational_grid(mapping,n)
    d = ChebyshevUltraspherical(n;mapping,scale=8)
    x = spatial_nodes(d)
    u = profile.(x)
    metric = mapping === :infinite ? 64 ./ (64 .+ x.^2).^(3/2) : 16 ./ (8 .+ x).^2
    @test metric ≈ d.metric
    @test sum(u.*clenshaw_curtis_weights(d)) ≈ (mapping === :infinite ? 0.8 : 0.4)/sqrt(0.6) rtol=2e-3
    if n == 96
        b = @. u - 0.2u*(1-7.5u)
        @test maximum(abs,elliptic_solve!(similar(u),d,1,1//3,b)-u) < 5e-12
    end
    return maximum(abs,differentiate!(similar(x),d,u) - profile_x.(x))
end

function sbp_identities(T,p,periodic)
    n = 33
    d = SBPSATFD(n;order=p,periodic,T)
    x = spatial_nodes(d)
    P,D,D2 = sbp_operators(d)
    @test P isa Diagonal{T} && minimum(diag(P)) > 0
    @test issparse(D) && issparse(D2) && eltype(D) === eltype(D2) === T
    @test abs(sum(diag(P))-1) < 10eps(T)
    E = spzeros(T,n,n)
    if !periodic
        E[1,1],E[n,n] = -one(T),one(T)
    end
    @test maximum(abs,P*D + D'*P-E) < 10eps(T)
    @test maximum(abs,P*D2-D2'*P) < 10eps(T)
    @test maximum(abs,D*ones(T,n)) < 10eps(T)*n
    @test maximum(abs,D2*ones(T,n)) < 10eps(T)*n^2
    # Remove the constant null vector by fixing the last sample. A
    # positive definite principal block plus the zero row sums suffices.
    @test isposdef(Symmetric(-Matrix(P*D2)[1:end-1,1:end-1]))
    if !periodic
        for k in 1:p÷2
            @test maximum(abs,D*(x.^k) - k*x.^(k-1)) < 15n*eps(T)
            y = differentiate!(similar(x),d,x.^(k+1);order=2)
            @test maximum(abs,y - k*(k+1)*x.^(k-1)) < 40n^2*eps(T)
        end
        # The strong second derivative restores the boundary derivative.
        y = differentiate!(similar(x),d,x.^2;order=2)
        @test maximum(abs,P*(y-D2*(x.^2)) - T[zeros(n-1);2]) < 20n*eps(T)
    end
end

function grid_precision(T)
    for periodic in (true,false), p in (4,6)
        d = CompactFD(17;order=p,periodic,T)
        x = spatial_nodes(d)
        @test eltype(x) === T
        @test x[end] == (periodic ? T(16)/17 : one(T))
        if periodic
            @test maximum(abs,differentiate!(similar(x),d,ones(T,17))) < 50eps(T)
        else
            @test maximum(abs,differentiate!(similar(x),d,x.^4)-4x.^3) < 2500eps(T)
            @test maximum(abs,differentiate!(similar(x),d,x.^4;order=2)-12x.^2) < 100000eps(T)
            y = @. 1+x^2*(1-x)^2
            b = @. y-(2-12x+12x^2)/20
            @test maximum(abs,elliptic_solve!(similar(x),d,1,1//20,b)-y) < 300eps(T)
        end
        for grid in (d,SBPSATFD(17;T,periodic,order=p))
            z = elliptic_solve!(similar(x),grid,1,1//20,ones(T,17))
            @test eltype(z) === T && maximum(abs,z .- 1) < 4000eps(T)
        end
    end
    for make in (CompactFD,SBPSATFD)
        d = make((9,10);order=4,T,periodic=false)
        x,y = spatial_nodes(d)
        field = x.^2 * (y.^2)'
        @test maximum(abs,differentiate!(similar(field),d,field;dim=2)-(2 .* x.^2)*y') < 500eps(T)
        h = @. one(T)+field/10
        u = elliptic_solve!(similar(h),d,h,1//10,h)
        @test eltype(u) === T && maximum(abs,u .- 1) < 100eps(T)
    end
end

# A phase shift keeps the leading error nonzero at both ends. Check
# each axis independently and compare against the exact derivative.
function derivative_errors(make,p,periodic,m,tensor)
    n = m+!periodic
    d = make(tensor ? (n,n) : n;order=p,periodic,bounds=(0,2π))
    x = tensor ? first(spatial_nodes(d)) : spatial_nodes(d)
    a = 2x .+ π/4
    v = tensor ? sin.(a)*sin.(a)' : sin.(a)
    err = Float64[]
    for dim in 1:ndims(v), r in 1:2
        y = r == 1 ? 2cos.(a) : -4sin.(a)
        exact = tensor ? (dim == 1 ? y*sin.(a)' : sin.(a)*y') : y
        out = copy(v)
        @test differentiate!(out,d,out;order=r,dim) === out
        push!(err,maximum(abs,out-exact))
    end
    return err
end

function elliptic_error(make,p,periodic,m)
    d = make(m+!periodic;order=p,periodic,bounds=(0,2π))
    x = spatial_nodes(d)
    h = @. 1+cos(x)/10
    y = cos.(2x)
    b = @. h*y+(4h^3*y-3h^2*sin(x)*sin(2x)/5)/3
    return maximum(abs,elliptic_solve!(similar(y),d,h,1/3,b)-y)
end

function tensor_checks()
    for make in (CompactFD,SBPSATFD), periodic in (false,true)
        d = make((21,25);order=6,periodic,bounds=((0,2π),(0,4π)))
        x,y = spatial_nodes(d)
        u = cos.(x)*cos.(y./2)'
        v = elliptic_solve!(similar(u),d,1,1/3,(1+5/12).*u)
        @test maximum(abs,v-u) < (periodic ? 2e-6 : 2e-3)
        if make === SBPSATFD
            P,D,D2 = sbp_operators(d)
            @test size(P) == (length(v),length(v))
            @test D[1]*vec(u) ≈ vec(differentiate!(similar(u),d,u))
            @test D[2]*vec(u) ≈ vec(differentiate!(similar(u),d,u;dim=2))
            @test all(M -> maximum(abs,P*M-M'*P) < 10eps(),D2)
        end
    end
end

function wall_wave(make,d)
    # A standing BBM-BBM mode exchanges the two travelling components
    # at the walls. Its linear half-period is (1+k²/6)π/k at unit depth.
    k = π/5
    half = π/k*(1+k^2/6)
    box = PeriodicBoxDomain(10.0,length(spatial_nodes(d));depth=1)
    s = make(Boussinesq(box,:bbm),d;bc=:wall)
    w = coefficients(s,x -> 1e-6*cos(k*x),0)
    a = copy(w.η)
    evolve!(w,s,half;step=half/200,method=IMEXARS343())
    @test maximum(abs,w.η+a) < 3e-11
    @test maximum(abs,w.q) < 8e-11
    @test w.η ≈ reverse(w.η)
    @test maximum(abs,w.q+reverse(w.q)) < 1e-16
    @test maximum(abs,w.q[[1,end]]) < 1e-18
    @test maximum(abs,differentiate!(similar(a),d,w.η)[[1,end]]) < 1e-16
    @test discretization(s) === d
    @test boundary_conditions(s) === :wall
end

# Check the energy derivative before any time correction. For SGN the
# inverse velocity operator is differentiated implicitly at fixed q.
function energy_rate(s,w,r)
    P,D,D2 = sbp_operators(discretization(s))
    a = w.η
    h = a + bathymetry(s)
    if s.op.scalar
        A = s.op.kind === :kdv ? I : I-D2/6
        return dot(A*a,P*r.η)
    end
    u = velocity(s,w)
    if s.op.kind === :svard_kalisch
        return dot(a + u.^2/2,P*r.η) + dot(h.*u,P*r.q) +
               dot(s.op.sk.b .* (D*u),P*(D*r.q))
    end
    γ,β = s.model.γ,s.model.β
    bx = s.op.slope
    v = D*u
    dh = r.η
    # Differentiate A(H) u = H q to evaluate the physical energy rate
    # in (H,u) independently of the Hamiltonian flux in (H,q).
    divD = -inv(P)*D'*P
    A = Diagonal(h .* (1 .+ bx.^2)) - γ*divD*Diagonal(h.^3)*D +
        (divD*Diagonal(h.^2 .* bx)-Diagonal(h.^2 .* bx)*D)/2
    dAu = dh.*(1 .+ bx.^2).*u - 3γ .* (divD*(h.^2 .* dh .* v)) +
          divD*(h.*dh.*bx.*u) - h.*dh.*bx.*v
    du = A\(h.*r.q + dh.*w.q - dAu)
    de = a.*dh + h.*u.*du + dh.*u.^2/2 +
         γ .* (3h.^2 .* dh .* v.^2/2 + h.^3 .* v .* (D*du)) +
         β/2 .* (h.*dh.*(D*a).^2 + h.^2 .* (D*a) .* (D*dh)) +
         bx.^2 .* (h.*u.*du + dh.*u.^2/2) -
         bx .* (h.*dh.*u.*v + h.^2 .* (du.*v + u.*(D*du))/2)
    return sum(P*de)
end

function energy_case(model,variable)
    d = SBPSATFD(32;order=6,bounds=(0,2π))
    scalar = model in (:kdv,:bbm)
    bed = variable ? (x -> 1+sin(x)/8) : 1
    s = SBPSATSolver(model,d;bathymetry=bed,α_sk=1//100,β_sk=1//3,γ_sk=1//20)
    w = coefficients(s,x -> 0.12sin(x)+0.04cos(3x+0.2),
                     scalar ? nothing : (x -> 0.09cos(x+0.3)-0.03sin(2x)))
    η0,e0 = copy(w.η),energy(s,w)
    r = map(similar,w)
    DWW.problem(s,w;method=LawsonDP54()).nonlinear!(r,w,0.0)
    @test norm(r.η) > 0.05
    @test abs(sum(r.η)) < 5e-14
    @test abs(energy_rate(s,w,r)) < 80eps()*e0
    method = scalar ? ImplicitMidpoint() : Relaxation(IMEXARS343())
    stepper = TimeStepper(s,w;method)
    for _ in 1:12
        step!(w,stepper,0.003)
        @test abs(energy(s,w)-e0) < 16eps()*e0
    end
    @test current_time(stepper) > 0.035
    @test maximum(abs,w.η-η0) > 1e-4
end

function solver_checks(make,d)
    x = spatial_nodes(d)
    for model in (:boussinesq,:sgn,:isgn,:rsv)
        s = make(model,d;bc=:wall)
        w = coefficients(s,x -> 0.02cospi(x/5),x -> 0.01sinpi(x/5))
        a = copy(w.η)
        @test surface_nodes(s) == x
        @test velocity(s,w) ≈ 0.01sinpi.(x/5) atol=3e-7
        evolve!(w,s,0.01;step=0.005)
        @test maximum(abs,w.η-a) > 1e-5
        @test maximum(abs,velocity(s,w)[[1,end]]) < 1e-12
        @test all(isfinite,w.q)
    end
end

function time_tests()
    d = ChebyshevUltraspherical(96;mapping=:infinite,scale=8)
    s = ChebyshevDispersiveSolver(:kdv,d)
    w = coefficients(s,profile)
    @test DWW.problem(s,w).linear isa MatrixLinear
    evolve!(w,s,0.25;step=0.005,method=IMEXARS443())
    @test maximum(abs,w.η-profile.(surface_nodes(s).-0.275)) < 5e-11
    wall_wave(ChebyshevDispersiveSolver,ChebyshevUltraspherical(33;bounds=(0,10)))
    wall_wave(SBPSATSolver,SBPSATFD(65;bounds=(0,10),periodic=false,order=6))
    solver_checks(ChebyshevDispersiveSolver,ChebyshevUltraspherical(21;bounds=(0,10)))
    solver_checks(CompactFDSolver,CompactFD(33;bounds=(0,10),periodic=false,order=6))
    for model in (:kdv,:bbm,:svard_kalisch,:sgn,:isgn,:rsv)
        energy_case(model,false)
    end
    for model in (:sgn,:svard_kalisch)
        energy_case(model,true)
    end
    # Compare different time methods on the same small, nonlinear wave.
    d = CompactFD(32;bounds=(0,2π),order=6)
    s = CompactFDSolver(BenjaminBonaMahony(PeriodicBoxDomain(2π,32;depth=1)),d)
    a = coefficients(s,x -> 0.1cos(x))
    evolve!(a,s,0.02;method=LawsonDP54(),step=0.001)
    for method in (IMEXARS343(),IMEXARS443(),IMEXSBDF(3),ImplicitMidpoint())
        w = coefficients(s,x -> 0.1cos(x))
        evolve!(w,s,0.02;step=0.001,method)
        @test maximum(abs,a.η-w.η) < 2e-9
    end
    for model in (:sgn,:isgn,:rsv,:boussinesq,:kdv,:bbm)
        v = CompactFDSolver(model,d;bathymetry=x -> 1+cos(x)/10)
        w = coefficients(v,x -> sin(x)/100,v.op.scalar ? nothing : 0)
        r = map(similar,w)
        DWW.problem(v,w;method=LawsonDP54()).nonlinear!(r,w,0.0)
        @test all(z -> all(isfinite,z),r)
        @test maximum(abs,v.op.scalar ? r.η : r.q) > 0.001
    end
end

function boundaries()
    d = SBPSATFD(25;periodic=false,order=4,bounds=(0,10))
    for bc in (:wall,:dirichlet,:characteristic)
        s = SBPSATSolver(:svard_kalisch,d;bc,inflow=(t -> t/10,0))
        w = coefficients(s,0,0)
        q = DWW.problem(s,w;method=LawsonDP54())
        r = map(similar,w)
        q.nonlinear!(r,w,0.0)
        @test iszero(r.q) && iszero(r.η)
        if bc === :characteristic
            q.nonlinear!(r,w,1.0)
            # Only the left incoming balance gets data. Recover it
            # from the velocity rate using the weak dispersive mass.
            P,D,_ = sbp_operators(d)
            load = r.q + P\(D'*(P*(D*r.q)))/3
            @test first(load) > 0 && first(load) ≈ first(r.η)
            @test maximum(abs,load[2:end]) < 50eps() && iszero(r.η[2:end])
        else
            w.q[1] = 0.01
            q.nonlinear!(r,w,1.0)
            @test first(r.q) < 0
        end
        @test DWW.problem(s,w).linear isa OperatorLinear
    end
    # For the same initial wave measure the loss through two unforced
    # open boundaries and the energy retained by two reflecting walls.
    d = SBPSATFD(33;bounds=(0,10),periodic=false,order=4)
    for m in (:sgn,:isgn,:rsv,:svard_kalisch), bc in (:characteristic,:wall)
        s = SBPSATSolver(m,d;bc)
        w = coefficients(s,x -> 0.01cospi(x/5),x -> 0.012sinpi(x/5))
        @test velocity(s,w) ≈ 0.012sinpi.(surface_nodes(s)./5)
        e = energy(s,w)
        if bc === :characteristic
            # In unit depth and gravity the two boundary losses add
            # up to half the sum of the squares of the conjugate fluxes.
            u,h = velocity(s,w),1 .+ w.η
            P,D,_ = sbp_operators(d)
            F = if m === :svard_kalisch
                w.η + u.^2/2
            else
                γ,β = s.model.γ,s.model.β
                ax = D*w.η
                w.η + w.q.*u - (u.^2 + 3γ .* (h.*(D*u)).^2)/2 +
                    β/2 .* (h.*ax.^2 + P\(D'*(P*(h.^2 .* ax))))
            end
            loss = sum(i -> ((h[i]*u[i])^2+F[i]^2)/2,(1,length(u)))
            rate = map(similar,w)
            DWW.problem(s,w;method=LawsonDP54()).nonlinear!(rate,w,0.0)
            @test energy_rate(s,w,rate) ≈ -loss rtol=1e-12
        end
        method = bc === :wall ? Relaxation(IMEXARS343()) : IMEXARS343()
        evolve!(w,s,0.05;step=0.005,method)
        if bc === :wall
            @test abs(energy(s,w)/e-1) < 16eps()
        else
            @test 0 < energy(s,w) < e
        end
    end
end

function guards()
    @test_throws ArgumentError ChebyshevUltraspherical(2)
    @test_throws ArgumentError ChebyshevUltraspherical(8;mapping=:half)
    @test_throws ArgumentError ChebyshevUltraspherical(8;scale=0)
    @test_throws ArgumentError ChebyshevUltraspherical(8;bounds=(1,1))
    @test_throws ArgumentError ultraspherical_diff(2,0)
    @test_throws ArgumentError ultraspherical_convert(4,-1)
    @test_throws ArgumentError ultraspherical_multiply(Float64[])
    @test_throws ArgumentError SBPSATFD(11;order=6,periodic=false)
    @test_throws ArgumentError CompactFD(7;order=6,periodic=false)
    @test_throws ArgumentError CompactFD(20;order=2)
    @test_throws ArgumentError SBPSATFD(20;order=8)
    @test_throws ArgumentError SBPSATFD(20;T=Int)
    @test_throws ArgumentError CompactFD((12,12);bounds=((0,1),(1,0)))
    @test_throws ArgumentError CompactFD(10;periodic=0)
    for d in (ChebyshevUltraspherical(17),CompactFD(17),SBPSATFD(17))
        u = ones(17)
        @test_throws DimensionMismatch differentiate!(u,d,zeros(18))
        @test_throws DimensionMismatch elliptic_solve!(u,d,u,1,zeros(16))
        @test_throws DomainError elliptic_solve!(u,d,0,1,u)
        @test_throws ArgumentError elliptic_solve!(u,d,u,-1,u)
        @test_throws ArgumentError elliptic_solve!(u,d,u,1,u;bc=:absent)
        @test elliptic_solve!(u,d,2,0,u) == fill(0.5,17)
    end
    @test_throws ArgumentError SBPSATSolver(:kdv,SBPSATFD(20;periodic=false);bc=:wall)
    @test_throws ArgumentError SBPSATSolver(:bbm,SBPSATFD(20);bc=:dirichlet)
    @test_throws ArgumentError SBPSATSolver(:svard_kalisch,SBPSATFD(20);β_sk=-1)
    @test_throws ArgumentError SBPSATSolver(:svard_kalisch,SBPSATFD(20;periodic=false);γ_sk=1)
    @test_throws ArgumentError CompactFDSolver(:unknown,CompactFD(20))
    @test_throws DomainError coefficients(CompactFDSolver(:sgn,CompactFD(20)),-1,0)
    @test_throws ArgumentError differentiate!(zeros(8),CompactFD(8),zeros(8);dim=2)
    @test_throws ArgumentError differentiate!(zeros(8),SBPSATFD(8),zeros(8);order=0)
    @test isempty(Test.detect_ambiguities(DWW))
    @test isempty(Test.detect_unbound_args(DWW))
end

@testset verbose=true "Chebyshev, compact and SBP spatial discretizations" begin
    @testset "Transforms, mapped lines and coefficient matrices" begin
        for T in precisions
            transforms(T)
        end
        errors = map((8,12,16,20)) do n
            d = ChebyshevUltraspherical(n)
            x = spatial_nodes(d)
            maximum(abs,differentiate!(similar(x),d,exp.(4x)) - 4exp.(4x))
        end
        @test all(diff(log10.(collect(errors))) .< -2)
        @test last(errors) < 2e-10
        for mapping in (:infinite,:semi_infinite)
            e = map(n -> rational_grid(mapping,n),(24,48,96))
            @test e[2] < 1e-4*e[1]
            @test e[3] < 1e-12
        end
        for bc in (:neumann,:dirichlet,:periodic)
            κ = map(n -> cond(Matrix(cheb_solution(Float64,n,bc))),(32,64,128,256))
            @test maximum(κ) < 8
            @test maximum(κ)/minimum(κ) < 1.05
        end
    end
    @testset "Diagonal norms and generic arithmetic" begin
        for T in precisions
            grid_precision(T)
            for p in (2,4,6), periodic in (true,false)
                sbp_identities(T,p,periodic)
            end
        end
    end
    @testset "Derivative and elliptic convergence" begin
        for make in (CompactFD,SBPSATFD), periodic in (true,false)
            for p in (make === CompactFD ? (4,6) : (2,4,6))
                expected = make === SBPSATFD && !periodic ? p/2 : p
                for tensor in (true,false)
                    coarse,fine = map(m -> derivative_errors(make,p,periodic,m,tensor),(96,192))
                    @test all(abs.(log2.(coarse./fine) .- expected) .< 0.25)
                end
                coarse,fine = map(m -> elliptic_error(make,p,periodic,m),(96,192))
                @test log2(coarse/fine) > (make === SBPSATFD && !periodic ? p/2+0.5 : p-0.1)
                @test fine < (p == 2 ? 0.003 : 3e-5)
            end
        end
        tensor_checks()
    end
    @testset "Propagation, reflection and energy" begin
        time_tests()
        boundaries()
    end
    @testset "Periodic symbols from the assembled time generator" begin
        n = 16
        for (grid,build,orders) in ((SBPSATFD,SBPSATSolver,(2,4,6)),
                                    (CompactFD,CompactFDSolver,(4,6))), order in orders
            d = grid(n;order,bounds=(0.,Float64(n)))
            for k in (:advection,:kdv,:bbm,:sgn,:improved_sgn,:sv,:wave)
                # The zero-dispersion Boussinesq system is the linear
                # shallow-water system. Its derivative transports a scalar.
                model = k in (:advection,:sv,:wave) ? :boussinesq : k
                s = build(model,d;gravity=1,depth=1,form=(0,0,0,0))
                A = DWW._nodal_linear(s,DWW._nodal_masses(s))
                for θ in (π/4,π/2,3π/4)
                    v = cis.(θ .* (0:n-1))
                    ω = if k === :advection
                        -im*dot(v,s.op.D*v)/n
                    elseif s.op.scalar
                        im*dot(v,A*v)/n
                    else
                        sqrt(-dot(v,A[1:n,n+1:end]*A[n+1:end,1:n]*v)/n)
                    end
                    @test bloch_dispersion(d,k,θ).ω_h ≈ ω atol=3e-14
                end
            end
        end
    end
    @testset "Nodal geometry and solver summaries" begin
        for (grid,build) in ((ChebyshevUltraspherical,ChebyshevDispersiveSolver),
                             (CompactFD,CompactFDSolver),(SBPSATFD,SBPSATSolver))
            d = grid(9;bounds=(0.,4.))
            model(L,n) = SerreGreenNaghdi(PeriodicBoxDomain(L,n;depth=1))
            @test_throws ArgumentError build(model(4.,17),d)
            @test_throws ArgumentError build(model(2π,9),d)
            s = build(model(4.,9),d)
            c = capabilities(s)
            @test c.domain_type == typeof(domain(s)) && c.horizontal_dimension == 1
            @test c.variable_bed && !c.moving_bed && c.arbitrary_precision
            @test startswith(repr(s),string(nameof(build))) && length(repr(s)) < 120
        end
    end
    @testset "Input checks and method ambiguities" begin
        guards()
    end
end

end
