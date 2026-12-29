# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
basin_d, basin_L = 2.0, 200.0                      # metres
c_long = sqrt(9.81 * basin_d)
trough_a, trough_lam = 0.1 * basin_d, sqrt(2) * basin_d
trough_T = 5 * sqrt(basin_d / 9.81)                # about 2.26 s
ursell_tr = (trough_a / basin_d) / (basin_d / trough_lam)^2
kd_wave = 2π * basin_d / trough_lam
kdv_ratio = 1 - kd_wave^2 / 6
@assert ursell_tr < 0.5 && kdv_ratio < 0
println("Ursell number ", round(ursell_tr; digits=2),
        ", KdV speed at kd=", round(kd_wave; digits=1), " is ",
        round(kdv_ratio; digits=2), " times c0.")
##
trough_f = (2 / trough_lam) * log(1 + sqrt(2))
trough_C = trough_a * tanh(trough_f * basin_L / 2) / (trough_f * basin_L / 2)
trough_shape(x) = -(trough_a / cosh(trough_f * (x - basin_L / 2))^2 - trough_C)
function rightgoing_vel(box, shape)
    pw = Whitham(box)
    w = coefficients(pw, shape)
    ck = [iszero(k) ? sqrt(box.gravity * box.depth) :
          frequency(pw, k) / k for k in pw.k]
    return surface_elevation(pw, (; η = w.η .* (ck ./ box.depth)))
end
trough_box = PeriodicBoxDomain(basin_L, 1025; depth=basin_d, gravity=9.81)
trough_vel = rightgoing_vel(trough_box, trough_shape)
p_kdv = KortewegDeVries(trough_box)
caught_regime = try
    evolve!(coefficients(p_kdv, trough_shape), p_kdv, trough_T)
    false
catch err
    err isa RegimeValidityError || rethrow()
    println("Stopped: ", first(split(sprint(showerror, err), ". ")), ".")
    true
end
@assert caught_regime
##
function solve_trough(eq; two_way=true, check=:strict)
    w0 = two_way ? coefficients(eq, trough_shape, trough_vel) :
                   coefficients(eq, trough_shape)
    evolve!(w0, eq, trough_T; regime_check=check)
    return surface_elevation(eq, w0)
end
η_kdv_off = solve_trough(p_kdv; two_way=false, check=:off)
x_basin = surface_nodes(p_kdv)
behind_idx = x_basin .< (basin_L / 2 - 5 * basin_d)
spurious_back = maximum(abs, η_kdv_off[behind_idx])
@assert spurious_back > 0.1 * trough_a
println("KdV with check off: spurious wave behind start is ",
        round(100spurious_back; digits=1), " cm, crest ",
        round(Int, 100maximum(η_kdv_off)), " cm.")
##
η_wh = solve_trough(Whitham(trough_box); two_way=false)
η_nw = solve_trough(Boussinesq(trough_box, :nwogu))
η_sgn = solve_trough(SerreGreenNaghdi(trough_box; β=2/15))
η_wgn = solve_trough(WhithamGreenNaghdi(trough_box))
rel_rms(u, v) = sqrt(sum(abs2, u .- v) / sum(abs2, v))
gaps_vs_wgn = [round(Int, 100rel_rms(η, η_wgn))
               for η in (η_kdv_off, η_wh, η_nw, η_sgn)]
@assert gaps_vs_wgn[1] > 60 && maximum(gaps_vs_wgn[3:4]) < 10
println("RMS gap against WGN (KdV, Whitham, Nwogu, Serre): ",
        gaps_vs_wgn, " per cent.")
println("WGN behind start: ",
        round(100maximum(abs, η_wgn[behind_idx]); digits=1),
        " cm, crest ", round(Int, 100maximum(η_wgn)), " cm.")
##
hump_a, hump_lam = 0.4 * basin_d, sqrt(12.5) * basin_d
hump_T = 20 * sqrt(basin_d / 9.81)                 # about 9.03 s
hump_f = (2 / hump_lam) * log(1 + sqrt(2))
hump_C = hump_a * tanh(hump_f * basin_L / 2) / (hump_f * basin_L / 2)
hump_shape(x) = hump_a / cosh(hump_f * (x - basin_L / 2))^2 - hump_C
hump_vel = rightgoing_vel(trough_box, hump_shape)
p_wh_h = Whitham(trough_box)
w_wh_h = coefficients(p_wh_h, hump_shape)
r_wh_h = evolve!(w_wh_h, p_wh_h, hump_T; regime_check=:off)
p_sgn_h = SerreGreenNaghdi(trough_box; β=2/15)
w_sgn_h = coefficients(p_sgn_h, hump_shape, hump_vel)
evolve!(w_sgn_h, p_sgn_h, hump_T)
peak_wh = maximum(surface_elevation(p_wh_h, w_wh_h))
peak_sgn = maximum(surface_elevation(p_sgn_h, w_sgn_h))
@assert r_wh_h.restart.model.warn_share > 0.4 && peak_wh > 1.5peak_sgn
println("High hump (0.8 m): Whitham warns on ",
        round(Int, 100r_wh_h.restart.model.warn_share),
        " per cent and spikes to ", round(peak_wh; digits=1), " m;")
println("Serre (β=2/15) passes silently with a smooth crest of ",
        round(peak_sgn; digits=2), " m.")
