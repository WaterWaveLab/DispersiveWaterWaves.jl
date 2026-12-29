# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves
meshes = (:fourier, :chebyshev, :compact_fd, :sbp_fd, :fv, :cg, :dg)
θ = π/4
waves = compare_bloch_dispersion(meshes, :advection, [θ])
four, cheb, compact, sbp, fv, cg, dg = waves
@assert four.phase_ratio ≈ 1 && ismissing(cheb.phase_ratio)
@assert cheb.min_ppw ≈ 16/π
@assert compact.phase_ratio ≈ 3sin(θ)/(θ*(2 + cos(θ)))
@assert sbp.group_ratio ≈ cos(θ) && fv.damping ≈ (1 - cos(θ))^2/2
@assert length(cg.branches) == 2 && length(dg.branches) == 3
fine = bloch_dispersion(:compact_fd, :advection, θ/2)
@assert 1 - compact.group_ratio > 0.01 > 1 - fine.group_ratio > 0
println("Group speed ratio at 8 intervals per wavelength")
for w in waves
    local ratio = ismissing(w.group_ratio) ? "no symbol" :
                  round(w.group_ratio; digits=6)
    println(rpad(string(w.family), 13), ratio)
end
println("Compact (16) ", round(fine.group_ratio; digits=6))
