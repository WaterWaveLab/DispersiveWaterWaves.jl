# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers
surf_g = 9.81
surf_slope = KazoleaRicchiutoCriterion()
surf_rise = DAlessandroCriterion()
surf_crest = BarthelemyBannerCriterion(threshold=0.44)
surf_c = sqrt(surf_g * 0.25)
surf_guess = (breaking_onset(surf_slope, 0.38, 0.90, 0.25, surf_g),
              breaking_onset(surf_rise, 0.90, 0.25, 0, surf_g),
              breaking_onset(surf_crest, 0.72, surf_c))
@assert map(r -> r.breaking, surf_guess) == (true, false, true)
@assert zone_froude(0.30, 0.20) ≈ sqrt(1.875)
println("Rise limit ", round(surf_guess[2].bci; digits=3), " m/s, crest ",
        round(surf_guess[3].index; digits=3), ", zone ",
        round(zone_froude(0.30, 0.20); digits=3))
##
surf_bed(x) = 0.27 - 0.13tanh((x - 5) / 1.3)
surf_pulse(x) = 0.16exp(-((x - 2) / 0.72)^2)
surf_times = 0:0.05:2.5
function surf_run(bm, n=240)
    mesh = FiniteVolume(n; bounds=(0., 10.), limiter=:mc)
    p = FiniteVolumeSolver(mesh; model=:sgn, depth=surf_bed, gravity=surf_g,
                           breaking=bm, method=SSPRK22())
    @assert breaking_model(p) === (bm === false ? nothing : bm)
    rule = bm === false ? nothing : breaking_criterion(bm)
    @assert breaking_criterion(p) === rule
    s = fv_state(p, surf_pulse, x -> 5surf_pulse(x))
    x, v = surface_nodes(p), volume(p, s)
    rest = WaterWaveBase.energy(p, fv_state(p, 0, 0))
    initial = WaterWaveBase.energy(p, s) - rest
    frames = map(surf_times) do t
        t > 0 && evolve!(s, p, step(surf_times))
        @assert minimum(s.H) > 0 && abs(volume(p, s) - v) < 1e-13
        b = breaking_onset(p, s)
        mask = b.breaking .& (x .> 4)
        i = findfirst(mask)
        loss = 100 * (1 - (WaterWaveBase.energy(p, s) - rest) / initial)
        (; t, i, mask, loss, η=surface_elevation(p, s), ν=b.viscosity)
    end
    j = findfirst(f -> !isnothing(f.i), frames)
    hit = isnothing(j) ? nothing : (frames[j].t, x[frames[j].i])
    (; x, frames, hit, loss=last(frames).loss, η=last(frames).η)
end
surf_free = surf_run(false)
surf_grade(r) = maximum(abs, diff(r.η)) * length(r.x) / 10
@assert surf_grade(surf_free) > 0.75 && 0 < surf_free.loss < 1.1
println("Final slope ", round(surf_grade(surf_free); digits=2),
        ", energy lost ", round(surf_free.loss; digits=2), " %")
##
surf_rules = (surf_slope, surf_rise, surf_crest)
surf_eddy = map(surf_rules) do rule
    bm = EddyViscosityBreaking(criterion=rule)
    @assert breaking_criterion(bm) === rule
    surf_run(bm)
end
surf_show(label, r) = println(label, " at ", r.hit[1], " s and ",
    round(r.hit[2]; digits=2), " m, loss ", round(r.loss; digits=2), " %")
foreach(surf_show, ("Slope or rise", "Rise alone", "Crest proxy"), surf_eddy)
surf_k, surf_d, surf_b = surf_eddy
@assert surf_b.hit[1] < surf_k.hit[1] < surf_d.hit[1]
@assert surf_b.loss > surf_k.loss > surf_d.loss > surf_free.loss
surf_patch = findall(last(surf_b.frames).mask)
@assert length(surf_patch) > 1 && all(==(1), diff(surf_patch))
surf_water = surf_b.η[surf_patch] + surf_bed.(surf_b.x[surf_patch])
surf_zone = zone_froude(maximum(surf_water), minimum(surf_water))
@assert surf_zone > 1
println("Final proxy zone Froude number ", round(surf_zone; digits=2))
##
surf_roll = surf_run(RollerBreaking(criterion=surf_slope))
surf_mix(r) = maximum(f -> maximum(f.ν), r.frames)
@assert surf_roll.hit == surf_k.hit
@assert surf_mix(surf_roll) < surf_mix(surf_k)
@assert surf_free.loss < surf_roll.loss < surf_k.loss
@assert surf_grade(surf_k) < surf_grade(surf_roll) < surf_grade(surf_free)
surf_show("Roller", surf_roll)
for (label, r) in zip(("Control", "Roller", "Eddy"), (surf_free,
                       surf_roll, surf_k))
    println(label, " crest ", round(maximum(r.η); digits=3),
            " m, peak viscosity ", round(surf_mix(r); digits=3), " m²/s")
end
##
surf_miss = surf_run(EddyViscosityBreaking(
    criterion=BarthelemyBannerCriterion()))
@assert isnothing(surf_miss.hit) && surf_miss.η == surf_free.η
surf_grids = (surf_run(EddyViscosityBreaking(), 120), surf_k,
              surf_run(EddyViscosityBreaking(), 480))
foreach(r -> surf_show("Cells $(length(r.x))", r), surf_grids)
for readout in (r -> r.hit[2], r -> r.loss)
    a, b, c = map(readout, surf_grids)
    @assert abs(c - b) < abs(b - a)
end
@assert abs(surf_k.hit[2] - last(surf_grids).hit[2]) < 0.02
@assert abs(surf_k.loss - last(surf_grids).loss) < 0.8
surf_fine = surf_run(false, 480)
@assert 0 < surf_fine.loss < surf_free.loss
println("Fine control loss ", round(surf_fine.loss; digits=2), " %")
