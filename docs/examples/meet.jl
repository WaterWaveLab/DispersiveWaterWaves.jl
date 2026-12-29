# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
p = SerreGreenNaghdi(PeriodicBoxDomain(200.0, 800; depth=1, gravity=9.81))
a, b = 0.2, 0.1
right, c = solitary_wave(p, a; center=70)
left, _ = solitary_wave(p, b; center=130)
reverse_flow!(left, p)
η = surface_elevation(p, right) + surface_elevation(p, left)
u = velocity(p, right) + velocity(p, left)
w = coefficients(p, η, u)
run = evolve!(w, p, 14.0; saveat=0:0.02:14)
highest = maximum(s -> maximum(surface_elevation(p, s)), run.samples)
law = a + b + a * b / 2 + 6a * b * (a + b) / 16
println(round.((highest, law); digits=3))
