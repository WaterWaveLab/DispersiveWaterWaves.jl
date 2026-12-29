# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
canal_d, canal_L, step_h, bank_h = 2.0, 400.0, 0.4, 0.55    # metres
bore_T = 20.0                                               # seconds
depth_ratio = (canal_d + step_h) / canal_d
bore_speed = sqrt(9.81 * (canal_d + step_h) * (2canal_d + step_h) / 2canal_d)
function el_crest(ratio)
    lo, hi = 0.01, 1.0
    for _ in 1:60
        mid = (lo + hi) / 2
        val = ratio * (1 + mid)^(-1/4) -
              (3 / (4 - sqrt(1 + mid)))^(21/10) *
              (2 / (1 + sqrt(1 + mid)))^(2/5)
        lo, hi = val > 0 ? (mid, hi) : (lo, mid)
    end
    return lo * canal_d
end
el_height = el_crest(depth_ratio)
@assert step_h < bank_h < el_height
println("Step ", step_h, " m, bank ", bank_h, " m, undular limit ",
        round(el_height; digits=2), " m, bore speed ",
        round(bore_speed; digits=2), " m/s.")
##
bore_profile(x) = (step_h / 2) *
    (tanh((x - 0.2canal_L) / (8canal_d)) - tanh((x - 0.5canal_L) / (2canal_d)))
bore_flow(x) = 2 * (sqrt(9.81 * (canal_d + bore_profile(x))) -
                    sqrt(9.81 * canal_d))
gauge_line = range(0.45canal_L, 0.95canal_L; length=8001)
gauge_dx = step(gauge_line)
function bore_metrics(make_eq, n, T)
    eq = make_eq(PeriodicBoxDomain(canal_L, n; depth=canal_d, gravity=9.81))
    w0 = coefficients(eq, bore_profile, bore_flow)
    evolve!(w0, eq, T)
    ηf = surface_elevation(eq, w0, gauge_line)
    pk = maximum(ηf)
    sl = -minimum(diff(ηf)) / gauge_dx
    idx = findlast(>=(step_h / 2), ηf)
    frac = (ηf[idx] - step_h / 2) / (ηf[idx] - ηf[idx + 1])
    xp = gauge_line[idx] + frac * gauge_dx
    tl = maximum(abs, w0.η[end-4:end]) / maximum(abs, w0.η[2:end])
    return pk, sl, xp, tl
end
rsv_peak, rsv_slope, rsv_pos, rsv_tail =
    bore_metrics(RegularisedSaintVenant, 513, bore_T)
@assert rsv_peak < bank_h && abs(rsv_pos - (200 + bore_speed * bore_T)) < 1.0
println("Regularised Saint-Venant: peak ", round(rsv_peak; digits=2),
        " m, front at ", round(rsv_pos; digits=1), " m (hand ",
        round(200 + bore_speed * bore_T; digits=1), " m).")
##
sgn_peak, sgn_slope, sgn_pos, sgn_tail =
    bore_metrics(SerreGreenNaghdi, 513, bore_T)
@assert sgn_peak > bank_h > rsv_peak
println("Serre-Green-Naghdi: peak ", round(sgn_peak; digits=2),
        " m (above the ", bank_h, " m bank), slope ",
        round(sgn_slope; digits=2), ".")
##
grid_counts = (257, 513, 1025)
rsv_grid = [bore_metrics(RegularisedSaintVenant, n, bore_T)
            for n in grid_counts]
rsv_slopes = [round(m[2]; digits=2) for m in rsv_grid]
rsv_places = [round(m[3]; digits=1) for m in rsv_grid]
@assert rsv_slopes[3] > 1.5 * rsv_slopes[1]
@assert maximum(rsv_places) - minimum(rsv_places) < 0.5
println("RSV slopes on (257, 513, 1025) points: ", rsv_slopes)
println("RSV front places (m): ", rsv_places)
##
sgn_grid = [bore_metrics(SerreGreenNaghdi, n, bore_T) for n in grid_counts]
sgn_peaks = [round(m[1]; digits=3) for m in sgn_grid]
sgn_slopes = [round(m[2]; digits=3) for m in sgn_grid]
sgn_later, _, _, _ = bore_metrics(SerreGreenNaghdi, 513, 1.5bore_T)
@assert maximum(sgn_peaks) - minimum(sgn_peaks) < 0.002
@assert sgn_later > sgn_peak
println("SGN peaks on (257, 513, 1025) points (m): ", sgn_peaks)
println("SGN slopes: ", sgn_slopes, "; peak at 30 s is ",
        round(sgn_later; digits=2), " m.")
