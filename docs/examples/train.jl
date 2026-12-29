# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(24.0, 129; depth=1, gravity=9.81)
p = SerreGreenNaghdi(box; β=2/15)
w, c = cnoidal_wave(p, 0.4; waves=2)
η = surface_elevation(p, w)
k = 2π / 12
low = frequency(p, k) / k
println(round.((c, low, maximum(η), minimum(η)); digits=3))
