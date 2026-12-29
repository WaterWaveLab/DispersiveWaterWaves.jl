# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(120.0, 512; depth=1, gravity=9.81)
p = SerreGreenNaghdi(box)
w = coefficients(p, x -> 0.6exp(-((x - 60) / 3)^2), 0)
before = conserved_quantities(p, w)
evolve!(w, p, 12.0)
after = conserved_quantities(p, w)
@assert after.volume == before.volume
@assert isapprox(after.energy, before.energy; rtol=1e-6)
println(round(maximum(surface_elevation(p, w)); digits=3))
