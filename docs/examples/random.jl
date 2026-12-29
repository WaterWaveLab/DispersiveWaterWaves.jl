# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase, Random
box = PeriodicBoxDomain(60.0, 129; depth=1, gravity=9.81)
gust(k) = 0.5 < k < 1.5 ? 0.02 : 0.0
p = SerreGreenNaghdi(box; β=2/15, damping=0.05, noise=gust)
w = coefficients(p, 0, 0)
times = 100:0.5:400
run = evolve!(w, p, 400.0; step=1/32, saveat=times, rng=Xoshiro(1))
mean_square(s) = sum(abs2, surface_elevation(p, s)) / 129
println(round(sqrt(sum(mean_square, run.samples) / length(times)); digits=3))
