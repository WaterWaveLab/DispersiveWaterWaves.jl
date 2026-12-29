# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(80.0, 512; depth=1, gravity=9.81)
p = SerreGreenNaghdi(box)
wave, speed = solitary_wave(p, 0.5; center=25)
w = between_walls(p, wave)
run = evolve!(w, p, 8.0; saveat=0:0.01:8)
climb = [surface_elevation(p, s)[257] for s in run.samples]
highest, j = findmax(climb)
println(round.((speed, highest, run.sample_times[j]); digits=3))
