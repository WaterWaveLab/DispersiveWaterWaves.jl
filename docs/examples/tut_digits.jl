# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
basin, minute = 120.0, 60.0                     # metres and seconds
tall, low, allowed = 1.0, 0.7, 0.0003           # metres
closing = sqrt(9.81 * (2 + tall)) + sqrt(9.81 * (2 + low))
first_meeting, between = 50 / closing, basin / closing
meetings = 1 + floor(Int, (minute - first_meeting) / between)
@assert meetings == 5
println("The waves meet $meetings times in a minute.")
##
improved(box) = SerreGreenNaghdi(box; β=2/15)
function forward(n, rtol, equation=improved)
    p = equation(PeriodicBoxDomain(basin, n; depth=2, gravity=9.81))
    right, _ = solitary_wave(p, tall; center=35)
    left, _ = solitary_wave(p, low; center=85)
    reverse_flow!(left, p)
    sum_of(f) = f(p, right) + f(p, left)
    start = coefficients(p, sum_of(surface_elevation), sum_of(velocity))
    w = deepcopy(start)
    evolve!(w, p, minute; rtol)
    return (; p, start, w, rtol)
end
loose = forward(257, 1e-3)
energy(w) = conserved_quantities(loose.p, w).energy
change = abs(energy(loose.w) / energy(loose.start) - 1)
@assert change < 1e-4
println("The energy changes by ", round(100change; digits=3), " per cent.")
##
function way_back(r)
    w = reverse_flow!(deepcopy(r.w), r.p)
    evolve!(w, r.p, minute; r.rtol)
    gap = surface_elevation(r.p, w) - surface_elevation(r.p, r.start)
    return maximum(abs, gap)
end
tight = forward(257, 1e-6)
missed = way_back(loose), way_back(tight)
@assert missed[1] > allowed > 1000missed[2]
println("With rtol=1e-3 the way back misses the start by ",
        round(1000missed[1]; digits=2), " mm,")
println("with rtol=1e-6 by ", round(1e6missed[2]; digits=1), " μm.")
##
places = surface_nodes(tight.p)
surface(r) = surface_elevation(r.p, r.w, places)
apart(r, s) = maximum(abs, surface(r) - surface(s))
coarse = forward(65, 1e-6)
missed_coarse, off = way_back(coarse), apart(coarse, tight)
@assert 1000missed_coarse < allowed < off / 10
println("The way back misses the start by ",
        round(1e6missed_coarse; digits=2), " μm,")
println("yet the surface is ", round(1000off; digits=1), " mm off.")
##
shortest(r) = maximum(abs, r.w.η[end-4:end]) / maximum(abs, r.w.η[2:end])
grids = (coarse, forward(129, 1e-6), tight, forward(513, 1e-6))
moves = [apart(grids[j], grids[j+1]) for j in 1:3]
@assert moves[2] > allowed > 50moves[3]
println("Each doubling moves the surface by ",
        join(round.(1000moves; sigdigits=2), ", "), " mm.")
println("The shortest waves over the largest: ",
        join(round.(shortest.(grids); sigdigits=1), ", "))
second = forward(257, 1e-6, WhithamGreenNaghdi)
@assert apart(second, tight) > 500allowed
println("A second equation moves it by ",
        round(Int, 100apart(second, tight)), " cm.")
