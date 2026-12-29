# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(60.0, 257; depth=1, gravity=9.81)
p = SerreGreenNaghdi(box; β=2/15)
w, c = solitary_wave(p, 0.5; center=20)
evolve!(w, p, 20 / c)
there, _ = solitary_wave(p, 0.5; center=40)
difference = surface_elevation(p, w) - surface_elevation(p, there)
@assert maximum(abs, difference) < 1e-6
println(round(c; digits=3))
