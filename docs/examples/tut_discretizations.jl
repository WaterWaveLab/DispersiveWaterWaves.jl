# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers

function flume_speeds(angles)
    speeds(f, p) = compare_bloch_dispersion(f, :sgn, angles; order=p,
                                            kd_grid=1, reconstruction=:cweno)
    rows = vcat(speeds((:fourier, :compact_fd), 6), speeds((:sbp_fd, :fv), 4),
                speeds((:cg, :dg), 3))
    @assert all(r -> r.family != :fv || r.damping > 0, rows)
    reshape([r.phase_ratio for r in rows], length(angles), 6)
end
flume_angles = π .* (1:240) ./ 240
flume_ratios = flume_speeds(flume_angles)
println("Cells  Fourier   Compact   SBP       CWENO     CG        DG")
for j in (60, 120)
    gap = abs.(flume_ratios[j, :] .- 1)
    @assert gap[1] == 0 < gap[6] < gap[5] < gap[2] < gap[3] / 10
    @assert gap[3] < gap[4]
    print(rpad(round(Int, 2π / flume_angles[j]), 7))
    for k in 1:5
        print(rpad(round(gap[k]; sigdigits=3), 10))
    end
    println(round(gap[6]; sigdigits=3))
end
##
function flume_condition(n)
    grid = ChebyshevUltraspherical(n)
    h = 1 .+ spatial_nodes(grid).^2 / 8
    A = Matrix(ultraspherical_elliptic_matrix(grid, h, 1/3; bc=:neumann))
    function stretch(B)
        v = ones(n)
        for _ in 1:60
            v = B' * (B * v)
            v /= sqrt(sum(abs2, v))
        end
        sqrt(sum(abs2, B * v))
    end
    stretch(A) * stretch(inv(A))
end
flume_κ = flume_condition.([32, 64])
@assert all(k -> 7.1 < k < 7.3, flume_κ)
println("Reference condition numbers ", round.(flume_κ; digits=2))

function flume_advance!(w, p, steps, dt, method=LawsonDP54())
    integrator = TimeStepper(p, w; method)
    for _ in 1:steps
        step!(w, integrator, dt)
    end
end
flume_pulse(x) = 1e-4 * cospi((x - 15) / 20)^24
flume_grid = ChebyshevUltraspherical(65; bounds=(0, 20))
flume_wall = ChebyshevDispersiveSolver(:boussinesq, flume_grid;
                                      form=:bbm, bc=:wall)
flume_state = coefficients(flume_wall, flume_pulse, flume_pulse)
flume_advance!(flume_state, flume_wall, 180, 0.05)
flume_j = argmax(flume_state.η)
flume_xw = surface_nodes(flume_wall)[flume_j]
flume_u = velocity(flume_wall, flume_state)
@assert flume_u[flume_j] < 0 && flume_u[1] == flume_u[end] == 0
function flume_ring(x, t)
    sum(-12:12) do m
        k = m * π / 10
        1e-4 * binomial(24, m + 12) / 2^24 * cos(k*(x-15) - k*t/(1+k^2/6))
    end
end
@assert maximum(x -> abs(flume_ring(x, 0.) - flume_pulse(x)), 0:20) < 1e-18
flume_xp = argmax(x -> flume_ring(x, 9.), 0:0.01:19.99)
@assert flume_xp < 5 && flume_xw > 15
println("Wall and ring crests ", round.([flume_xw, flume_xp]; digits=2))

flume_fd = SBPSATFD(33; bounds=(0, 20), periodic=false, order=4)
flume_sbp = SBPSATSolver(:svard_kalisch, flume_fd; bc=:wall)
flume_w = coefficients(flume_sbp, x -> 0.01cospi(x/5), x -> 0.012sinpi(x/5))
flume_E = WaterWaveBase.energy(flume_sbp, flume_w)
flume_advance!(flume_w, flume_sbp, 10, 0.005, Relaxation(LawsonDP54()))
@assert abs(WaterWaveBase.energy(flume_sbp, flume_w) / flume_E - 1) < 4e-15
println("Relative energy drift below 4e-15.")
##
function shore_solver(n, bounds, rec, flux, bed)
    grid = FiniteVolume(n; bounds, reconstruction=rec, flux, bc=:wall)
    FiniteVolumeSolver(grid; gravity=1, depth=bed.(spatial_nodes(grid)))
end
shore_bed(x) = x < -0.5 ? 1.0 : min(0.5, abs(x - 0.75) - 0.25)
shore_lake = shore_solver(100, (-1., 1.5), :cweno, :hllc, shore_bed)
shore_rest = fv_state(shore_lake, 0, 0)
shore_h = copy(shore_rest.H)
@assert count(iszero, shore_h) == 20
function shore_kick(h, j)
    l, r = h[j-1], h[j+1]
    0.2 * (h[j] * (r - l) / 2 - (r^2 - l^2) / 4) / h[j]
end
shore_false = shore_kick(shore_h, 20)
@assert abs(shore_false) > 0.01
evolve!(shore_rest, shore_lake, 0.1; method=SSPRK33())
@assert maximum(abs, shore_rest.H - shore_h) < 1e-14
@assert maximum(abs, shore_rest.q) < 1e-14
@assert abs(shore_rest.q[20] / shore_rest.H[20]) < 1e-14
println("False velocity ", shore_false, ". Balanced errors below 1e-14.")
##
function shore_release(rec, flux, slope)
    bed(x) = -slope * max(x, 0)
    p = shore_solver(240, (-0.6, 1.2), rec, flux, bed)
    x = surface_nodes(p)
    s = fv_state(p, z -> z < 0 ? 1.0 : 0.0, 0)
    dx = x[2] - x[1]
    m = dx * sum(s.H)
    evolve!(s, p, 0.5; method=SSPRK33())
    @assert minimum(s.H) >= 0 && any(iszero, s.H)
    @assert m ≈ 0.6 && abs(dx * sum(s.H) - m) < 1e-13
    x, s.H
end
shore_x, shore_m = shore_release(:muscl, :hll, 0.)
_, shore_c = shore_release(:cweno, :hllc, 0.)
shore_exact = clamp.((2 .- shore_x / 0.5) / 3, 0, 1).^2
shore_dx = shore_x[2] - shore_x[1]
shore_tip(h, tol) = shore_x[findlast(>(tol), h)] + shore_dx / 2
for (rec, h) in ((:muscl, shore_m), (:cweno, shore_c))
    i = findlast(<(0), shore_x)
    dam = (h[i] + h[i+1]) / 2
    speed = shore_tip(h, 1e-9) / 0.5
    @assert abs(dam - 4/9) < 0.005 && abs(speed - 2) < 0.03
    @assert shore_dx * sum(abs, h - shore_exact) < 0.006
    println(rec, " depth ", round(dam; digits=4),
            ", front speed ", round(speed; digits=3),
            ", reach at 1e-6 ", round(shore_tip(h, 1e-6); digits=4))
end
_, shore_ramp = shore_release(:cweno, :hllc, 0.2)
shore_reach = shore_tip(shore_ramp, 1e-9)
@assert 0 < shore_reach < 1
println("Reach up the slope ", round(shore_reach; digits=3))
##
function flume_error(kind, n)
    opts = (order=3, bounds=(0., 2π))
    wave = (model=:bbm, linearized=true, gravity=1)
    p = if kind == :cg
        ContinuousGalerkinSolver(ContinuousGalerkin(n; opts...); wave...)
    else
        grid = DiscontinuousGalerkin(n; variant=kind, opts...)
        DiscontinuousGalerkinSolver(grid; wave...)
    end
    x = surface_nodes(p)
    w = coefficients(p, sin.(x))
    flume_advance!(w, p, 10, 0.01)
    maximum(abs, w.η - sin.(x .- 0.1 * 6/7))
end
for kind in (:cg, :dgsem, :hdg)
    errors = [flume_error(kind, n) for n in (8, 16, 32)]
    @assert errors[1] > 10 * errors[2] > 100 * errors[3] > 0
    println(kind, " on 8, 16, 32 elements ", round.(errors; sigdigits=3))
end
