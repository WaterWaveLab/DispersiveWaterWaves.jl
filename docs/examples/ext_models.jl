# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase

box = PeriodicBoxDomain(2π, 17; depth=1, gravity=1)
serre = GeneralizedSGN(box; β1=2/15, β2=2/15)
coast = MadsenSorensen(box)
layer = IsobeKakinuma(box; order=1)
c = frequency(serre, 1)
@assert c^2 ≈ 16/21
@assert frequency(coast, 1) ≈ frequency(layer, 1) ≈ c
println("Three models at kd = 1 give c = ", round(c; digits=7), " m/s")

plane = PeriodicBoxDomain((10π, 10π), (17, 17); depth=1, gravity=1)
tuned = GeneralizedSGN(plane; β1=adaptive_beta(1), β2=adaptive_beta(1))
speed = frequency(tuned, 0.6, 0.8)
@assert speed ≈ sqrt(tanh(1))
@assert speed ≈ frequency(WhithamGreenNaghdi(plane), 1, 0)
println("The tuned speed is ", round(speed; digits=7), " m/s")
