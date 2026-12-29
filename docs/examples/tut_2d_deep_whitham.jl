# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
tank6 = PeriodicBoxDomain(2π, 17; depth=1, gravity=1)
ocean6 = PeriodicBoxDomain(2π, 17; depth=Inf, gravity=1)
models6 = (SerreGreenNaghdi(tank6; β=2/15),
           IsobeKakinuma(tank6; order=2), MadsenBinghamLiu(tank6; order=2),
           MultilayerNonhydrostatic(tank6; layers=4),
           ArbitraryDepthVariational(tank6; κ=6),
           DeepSerreGreenNaghdi(ocean6; κ=6))
speed6(k) = [frequency(p, k) / sqrt(k*tanh(k)) - 1 for p in models6]
bands6 = 0.2:0.01:8
errors6 = speed6.(bands6)
limit6 = maximum(v -> abs(v[4]), errors6)
@assert speed6(3)[1] < 0.05 < speed6(4)[1] && limit6 < 0.0018
@assert abs(speed6(6)[5]) < 1e-14 && speed6(8)[6] < -0.02
deep6 = last(models6)
@assert frequency(deep6, 6) ≈ sqrt(6)
@assert all(k -> frequency(deep6, k)^2 ≈ 12k^2/(36+k^2), bands6)
wave6 = coefficients(deep6, 0, x -> sin(6x))
@assert first(velocity(deep6, wave6)) ≈ 6
println("Signed phase-speed errors (%)")
row6(v) = println(join(lpad.(string.(v), 11)))
row6(("kd", "Serre", "IK", "MBL", "Layers", "ADV", "Deep"))
for k in (0.5, 3.0, 4.0, 6.0, 8.0)
    row6((k, round.(100 .* speed6(k); sigdigits=4)...))
end
println("Four-layer maximum (%) ", round(100limit6; digits=4))
##
function oblique6()
    box = PeriodicBoxDomain((64., 256.), (81, 81); depth=1, gravity=1)
    p = KadomtsevPetviashvili(box; kind=:KPII)
    θ = atan(1/4)
    w, c = solitary_wave(p, 1/8; angle=θ, center=0)
    @assert c ≈ 35/(8sqrt(17))
    ref, _ = solitary_wave(p, 1/8; angle=θ, center=c)
    x, y = surface_nodes(p)
    mode = [cis(-2π*(a+b/4)/64) for a in x, b in y]
    phase(s) = sum(mode .* surface_elevation(p, s))
    start, v, e = phase(w), volume(p, w), WaterWaveBase.energy(p, w)
    evolve!(w, p, 1.; step=0.025)
    travel = -angle(phase(w)/start) * 64cos(θ)/(2π)
    miss = maximum(abs, surface_elevation(p, w) - surface_elevation(p, ref))
    @assert volume(p, w) == v
    @assert abs(WaterWaveBase.energy(p, w)/e - 1) < 32eps()
    @assert abs(travel - c) < 1e-9 && miss < 3e-9
    println("Volume unchanged. Relative energy drift below 32 eps().")
    println("Normal travel (m) ", round(travel; digits=8),
            "   Profile error (m) ", round(miss; sigdigits=3))
end
oblique6()
##
shoal6(x) = 1 - 0.5max(0, 1 - (x/2.5)^2)^2
bump6 = ModifiedShallowWater(tank6; bathymetry=shoal6)
section6 = range(-3., 3.; length=length(bands6))
flow6(h, datum) = msv_steady_flow(bump6, 2, h; datum, x=section6,
                                  branch=:supercritical)
true6, printed6 = flow6(2, :surface), flow6(3, :depth)
head6(f) = f.η .+ (f.u.^2 .+ f.v.^2)./2
loss6(f) = maximum(abs, head6(f) .- 2)
@assert maximum(abs, true6.u .* true6.H .- 2) < 1e-14
@assert maximum(true6.η) ≈ (sqrt(17)-1)/4 && maximum(printed6.η) ≈ 0.5
@assert loss6(true6) < 1e-14 && loss6(printed6) ≈ 0.5
# The smaller positive root for Saint-Venant omits the slope term.
depth6(A) = A/3 * (1 + 2cos((acos(1 - 27/A^3) - 2π)/3))
sv6 = depth6.(2 .+ true6.d) .- true6.d
@assert maximum(sv6) ≈ maximum(true6.η)
@assert 0.079 < maximum(true6.η - sv6) < 0.080
println("Largest MSV rise over Saint-Venant (m) ",
        round(maximum(true6.η - sv6); digits=6))
@assert maximum(abs, sv6 .+ 2 ./ (sv6 .+ true6.d).^2 .- 2) < 1e-14
for f in (true6, printed6)
    println("Crest (m) ", round(maximum(f.η); digits=6),
            "   Head error (m) ", round(loss6(f); digits=12))
end
##
function probe6()
    box = PeriodicBoxDomain(2π, 257; depth=1, gravity=1)
    p = FNWDBaseModel(box; bathymetry=x -> 1 + 0.1cos(x))
    w = coefficients(p, 0, x -> 0.1sin(x))
    mild = well_posedness_monitor(p, w)
    @assert mild.well_posed && mild.minimum > 0
    u, v = subsurface_velocity(p, w, 0., -0.55)
    P = nonhydrostatic_pressure(p, w)
    @assert abs(u) < 1e-12 && v ≈ -0.055
    @assert P.bottom[1] ≈ 1.5 * P.integrated[1]/1.1 < 0
    println("Vertical speed (m/s) ", round(v; digits=3))
    println("Bottom and integrated corrections ",
            round.((P.bottom[1], P.integrated[1]); digits=8))
    q = FNWDBaseModel(box; bathymetry=x -> 1 + 0.3cos(4x))
    z = coefficients(q, 0, x -> 0.1sin(x))
    steep = well_posedness_monitor(q, z)
    @assert !steep.well_posed && steep.minimum < 0
    mins = (mild.minimum, steep.minimum)
    println("Monitor minima (1/m³) ", round.(mins; digits=6))
    if !steep.well_posed
        println("Stop before integration. Check the bed curvature.")
        rejected = try
            nonhydrostatic_pressure(q, z)
            false
        catch err
            err isa DomainError || rethrow()
            true
        end
        @assert rejected
    end
end
probe6()
##
function echo6(strength)
    x = 0.:0.25:8.
    pulse(t) = t < 2 ? 0.04sinpi(t/2)^2 : 0.
    paddle = ActiveWavemaker(elevation=pulse, depth=1, gravity=1)
    beach = SpongeLayer(right_width=2, strength=strength)
    r, l = zeros(length(x)), zeros(length(x))
    incident, reflected = zeros(72), zeros(72)
    for j in 1:72
        r[2:end] = r[1:end-1]
        l[1:end-1] = l[2:end]
        l[end] = r[end]
        face = wavemaker_boundary(paddle, j/4, l[1], -l[1])
        r[1] = (face.η + face.u)/2
        apply_sponge!(r, l, x, beach, 0.25)
        incident[j], reflected[j] = r[9], l[9]
    end
    @assert argmax(incident)/4 == 3 && argmax(reflected)/4 == 15
    @assert maximum(incident) ≈ 0.04 && iszero(r) && iszero(l)
    return maximum(reflected)/maximum(incident)
end
wall6, wet6 = echo6(0), echo6(1.5)
exposure6 = 0.25 * (1 + 2sum((j/8)^2 for j in 1:7))
@assert wall6 == 1 && wet6 ≈ exp(-1.5exposure6)
guard6 = DispersionPML(width=1, strength=1)
plain6 = DispersionPML(width=1, strength=1, group_sign_guard=false)
edge6(cg, b=guard6) = apply_pml!(ones(5), zeros(5), 0.:4., b, 1;
                                  c_p=0.25, c_g=cg).η[end]
@assert edge6(-0.125, plain6) ≈ edge6(0.125)
@assert edge6(0.125) ≈ exp(-1) && edge6(-0.125) ≈ exp(-2)
drive6 = FaradayForcing(amplitude=0.2, frequency=π)
g6(t) = effective_gravity(drive6, 1, t)
@assert g6(0) ≈ 1.2 && g6(1) ≈ 0.8
println("Echo ratios ", round.((wall6, wet6); digits=6))
println("Layer gains ", round.(edge6.((0.125, -0.125)); digits=6))
println("Gravity (m/s²) ", (g6(0), g6(1)))
