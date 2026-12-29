# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(60.0, 257; depth=1, gravity=9.81)
k = 2π / 4                                 # a wave four depths long
full = sqrt(9.81 * k * tanh(k))
relative_error(β) = frequency(SerreGreenNaghdi(box; β), k) / full - 1
println(round.(100 .* (relative_error(0), relative_error(2/15)); digits=2))
