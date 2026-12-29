# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
using WaveTimeSteppers: TimeStepper, step!
p = SerreGreenNaghdi(PeriodicBoxDomain(40.0, 65; depth=1))
w = coefficients(p, x -> 0.01cos(2π*x/40), 0)
s = TimeStepper(p, w; regime_check=:strict)
for j in 1:10
    step!(w, s, 0.01)
end
println(s.problem.model.stop_share < 1e-20)
