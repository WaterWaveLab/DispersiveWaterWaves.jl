# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase

sea = PeriodicBoxDomain(2π, 17; depth=Inf, gravity=1)
kg = GeneralizedKleinGordon(sea; κ=1)
sgn = DeepSerreGreenNaghdi(sea; κ=1)
@assert frequency(kg, 1) ≈ frequency(sgn, 1) ≈ 1
ratio = frequency(kg, 2) / frequency(sgn, 2)
@assert ratio ≈ 5/4
println("At twice the carrier the frequency ratio is ", round(ratio; digits=3))

box = PeriodicBoxDomain(2π, 17; depth=1, gravity=1)
bed = ModifiedShallowWater(box; bathymetry=x -> 1 + 0.1sin(x))
for branch in (:subcritical, :supercritical)
    f = msv_steady_flow(bed, 0.5, 0.125; branch)
    head = f.η .+ (f.u.^2 .+ f.v.^2) ./ 2
    @assert maximum(abs, head .- 0.125) < 1e-12
    @assert maximum(abs, f.H .* f.u .- 0.5) < 1e-12
    println("The ", branch, " depth at x = 0 is ",
            round(f.H[1]; digits=6), " m")
end
