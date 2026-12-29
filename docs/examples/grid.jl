# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
function largest_error(n)
    p = SerreGreenNaghdi(PeriodicBoxDomain(48.0, n; depth=1); β=2/15)
    w, c = solitary_wave(p, 0.5; center=12)
    evolve!(w, p, 24 / c; rtol=1e-9)
    there, _ = solitary_wave(p, 0.5; center=36)
    maximum(abs, surface_elevation(p, w) - surface_elevation(p, there))
end
println([round(largest_error(n); sigdigits=2) for n in (65, 129, 257)])
