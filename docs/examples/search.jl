# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
p = SerreGreenNaghdi(PeriodicBoxDomain(2π, 65; depth=1))
w = coefficients(p, x -> cos(x) / 2, 0)
w.q[2:4] .= -im .* [17, 5, 1] ./ 24
error_u = maximum(abs, velocity(p, w) - sin.(surface_nodes(p)))
println(error_u < 1e-13)
