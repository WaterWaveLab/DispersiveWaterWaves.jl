# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# These are the worked examples in the tutorial chapter, with additional observation times.
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers

const frames = joinpath(@__DIR__, "..", "data", "frames")
mkpath(frames)
function table(f, key, columns)
    open(joinpath(frames, key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((values...) -> println(io, join(values, ',')))
    end
end

function example(name, parts)
    path = joinpath(@__DIR__, "..", "examples", "tut_" * name * ".jl")
    blocks = split(read(path, String), r"(?m)^##\s*$")
    @assert length(blocks) == 5
    include_string(Main, join(blocks[1:parts], "\n"), path)
end

# Use the same 1601 gauge readings as the tutorial. Retain the instant of
# maximum run-up in both the reflection sequence and the printed triptych.
function reflection()
    p = SerreGreenNaghdi(channel)
    wave, c = solitary_wave(p, incoming; center=20still)
    w = between_walls(p, wave)
    times = range(0, 40still/c; length=1601)
    run = evolve!(w, p, last(times); saveat=times)
    gauge = [surface_elevation(p, s, 40still) for s in run.samples]
    @assert maximum(gauge) ≈ first_answer < wall_top
    @assert .066 < wall_top - maximum(gauge) < .067
    table("wall_gauge", "time_s,level_m,wall_top_m") do row
        for (t,η) in zip(times,gauge)
            row(t,η,wall_top)
        end
    end
    crest = argmax(gauge)
    keep = [round.(Int, range(1, crest; length=26)); round.(Int, range(crest, 1601; length=26))[2:end]]
    table("harbour", "time_s,x_m,elevation_m,depth_m,wall_top_m") do row
        x = 0:0.25:40still
        for j in keep
            η = surface_elevation(p, run.samples[j], x)
            @assert last(η) ≈ gauge[j]
            for i in eachindex(x)
                row(times[j], x[i], η[i], still, wall_top)
            end
        end
    end
    @info "Highest sampled wall elevation" time=times[crest] height=gauge[crest]
end

# Sample every run at the same physical positions, including the coarsest
# run. Each column is its own Fourier interpolant, with no phase adjustment.
function meeting_tracks()
    x = surface_nodes(loose.p)
    times = 0:0.25:minute
    grids = (65,129,257,513)
    tracks = map(grids) do n
        p = improved(PeriodicBoxDomain(basin, n; depth=2, gravity=9.81))
        a, _ = solitary_wave(p, tall; center=35)
        b, _ = solitary_wave(p, low; center=85)
        reverse_flow!(b, p)
        pair(f) = f(p,a) .+ f(p,b)
        w = coefficients(p, pair(surface_elevation), pair(velocity))
        if n == 257
            @assert maximum(abs, surface_elevation(p,w) - surface_elevation(p,loose.start)) < 1e-12
            table("initial_pair", "x_m,elevation_m,velocity_m_s") do row
                foreach(row, x, surface_elevation(p,w), velocity(p,w))
            end
        end
        run = evolve!(w, p, minute; rtol=1e-6, saveat=times)
        [surface_elevation(p,s,x) for s in run.samples]
    end
    gaps = [maximum(abs, last(tracks[i])-last(tracks[i+1])) for i in 1:3]
    @assert gaps[1] > gaps[2] > allowed > 50gaps[3]
    @info "Final changes on the 257 common sites in metres" gaps
    table("meetings", "time_s,x_m,eta65_m,eta129_m,eta257_m,eta513_m") do row
        for (j,t) in enumerate(times), i in eachindex(x)
            row(t, x[i], (a[j][i] for a in tracks)...)
        end
    end
end

# The short trough fails the KdV check. Compare linear speeds there, but
# evolve only the four admissible alternatives from the fourth experiment.
function trough()
    models = (Whitham(trough_box), Boussinesq(trough_box,:nwogu),
              SerreGreenNaghdi(trough_box; β=2/15), WhithamGreenNaghdi(trough_box))
    curves = (p_kdv, BenjaminBonaMahony(trough_box), SerreGreenNaghdi(trough_box),
              models[3], models[1])
    table("phase_speeds", "kd,kdv,bbm,sgn,isgn,whitham") do row
        for kd in range(0, kd_wave; length=201)
            k = kd / basin_d
            row(kd, (iszero(k) ? 1.0 : frequency(p,k)/(k*c_long) for p in curves)...)
        end
    end
    times = range(0,trough_T; length=49)
    x = surface_nodes(p_kdv)
    tracks = map(enumerate(models)) do (j,p)
        w = j == 1 ? coefficients(p,trough_shape) : coefficients(p,trough_shape,trough_vel)
        run = evolve!(w,p,trough_T; saveat=times)
        [surface_elevation(p,s) for s in run.samples]
    end
    ref = last(tracks[4])
    gaps = [sqrt(sum(abs2,last(a)-ref)/sum(abs2,ref)) for a in tracks]
    @assert maximum(gaps[2:3]) < .1
    @info "Trough errors relative to Whitham–Green–Naghdi" gaps
    table("trough", "time_s,x_m,whitham_m,nwogu_m,isgn_m,wgn_m") do row
        for (j,t) in enumerate(times), i in eachindex(x)
            89 <= x[i] <= 121 && row(t,x[i],(a[j][i] for a in tracks)...)
        end
    end
end

function bore()
    p = SerreGreenNaghdi(PeriodicBoxDomain(canal_L,513; depth=canal_d,gravity=9.81))
    w = coefficients(p,bore_profile,bore_flow)
    table("canal", "x_m,elevation_m,current_m_s,bank_m") do row
        for (x,η,u) in zip(surface_nodes(p), surface_elevation(p,w), velocity(p,w))
            row(x,η,u,bank_h)
        end
    end
    times = range(0,bore_T;length=51)
    x = gauge_line[1:8:end]
    runs = map((p,RegularisedSaintVenant(PeriodicBoxDomain(canal_L,513; depth=canal_d,gravity=9.81)))) do eq
        initial = coefficients(eq,bore_profile,bore_flow)
        run = evolve!(initial,eq,bore_T;saveat=times)
        [surface_elevation(eq,s,x) for s in run.samples]
    end
    peaks = maximum.(last.(runs))
    @assert .641 < peaks[1] < .643 && peaks[2] < bank_h
    @assert abs(maximum(last(runs[2])) - rsv_peak) < .001
    @info "Front crests in metres" peaks
    table("undulations", "time_s,x_m,sgn_m,rsv_m") do row
        for (j,t) in enumerate(times), i in eachindex(x)
            row(t,x[i],runs[1][j][i],runs[2][j][i])
        end
    end
end

function oblique()
    box = PeriodicBoxDomain((64.,256.),(81,81);depth=1,gravity=1)
    p = KadomtsevPetviashvili(box;kind=:KPII)
    θ = atan(1/4)
    w, c = solitary_wave(p,1/8;angle=θ,center=0)
    x,y = surface_nodes(p)
    @assert c ≈ 35/(8sqrt(17))
    v0 = volume(p,w)
    e0 = WaterWaveBase.energy(p,w)
    s = TimeStepper(p,w;method=LawsonDP54())
    worst = 0.
    table("oblique", "time_s,x_m,y_m,elevation_m") do row
        for j in 0:48
            if j > 0
                for _ in 1:20
                    step!(w,s,.025)
                end
            end
            t = j/2
            η = surface_elevation(p,w)
            ref, _ = solitary_wave(p,1/8; angle=θ,center=c*t)
            worst = max(worst,maximum(abs,η-surface_elevation(p,ref)))
            @assert volume(p,w) == v0 && abs(WaterWaveBase.energy(p,w)/e0-1) < 1e-11
            for b in eachindex(y), a in eachindex(x)
                row(t,x[a],y[b],η[a,b])
            end
        end
    end
    @info "Largest KP-II discrepancy from the travelling profile in metres" worst
    @assert worst < 1e-7
end

example("wall",2)
reflection()
example("digits",2)
meeting_tracks()
example("equation",2)
trough()
example("front",2)
bore()
oblique()
include("grids.jl")
example("discretizations",2)
compare_grids()

# Reuse every field in the five-part calculation. The sample index is
# identical for the water levels, first flags and energy histories.
function shoaling()
    runs = (surf_free,surf_k,surf_d,surf_b,surf_roll)
    x = surf_free.x
    @assert all(r -> r.x == x && length(r.frames)==51,runs)
    @assert map(r -> first(r.hit),runs[2:end]) == (1.7,2.15,1.5,1.7)
    @assert length(x)==240 && all(j -> runs[j].loss > surf_free.loss, 2:5)
    @assert all(r -> r.loss == last(r.frames).loss && r.η == last(r.frames).η,runs)
    table("breaking_surf","time_s,x_m,depth_m,control_m,eddy_m,roller_m,eddy_m2_s,roller_m2_s") do row
        for (a,b,c) in zip(surf_free.frames,surf_k.frames,surf_roll.frames)
            @assert a.t == b.t == c.t
            for i in eachindex(x)
                row(a.t,x[i],surf_bed(x[i]),a.η[i],b.η[i],c.η[i],b.ν[i],c.ν[i])
            end
        end
    end
    table("breaking_criteria","time_s,case,first_s,first_m,crest_m,loss_percent") do row
        for (case,r) in enumerate(runs)
            t,x0 = isnothing(r.hit) ? (NaN,NaN) : r.hit
            for f in r.frames
                row(f.t,case,t,x0,maximum(f.η),f.loss)
            end
        end
    end
end

example("breaking",5)
shoaling()
