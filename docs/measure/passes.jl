# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Passes of the search for the velocity with the approximate inverse and without it, in the equations of Serre and in those
# with the exact speed of small waves.
module Passes
using ..Main: record, solitary_wave, PeriodicBoxDomain, SerreGreenNaghdi, WhithamGreenNaghdi
import DispersiveWaterWaves as D

function count_passes(p, w; plain=false)
    m = D.Motion(p)
    D.set_depth!(m, w.η)
    D.weigh!(m.b, m, w.q)
    passes = Ref(0)
    counted!(b, m, a) = (passes[] += 1; D.resist!(b, m, a))
    found = D.conjugate_gradients!(m.û, m.b, m, counted!, plain ? (b, m, a) -> copyto!(b, a) : D.soften!, m.search)
    found || (plain && passes[] == 4precision(Float64)) || error("the search with the approximate inverse failed")
    return passes[]
end
for (key, heights, make) in (("passes", (0.1, 0.5, 1.2), box -> SerreGreenNaghdi(box; β=2/15)), ("passes_wgn", (0.1, 0.5), WhithamGreenNaghdi))
    record(key, "points,height,passes,passes without the approximate inverse") do row
        for a in heights, n in (65, 129, 257, 513, 1025, 2049, 4097)
            p = make(PeriodicBoxDomain(60.0, n; depth=1))
            w = solitary_wave(p, a; center=0)[1]
            row(n, a, count_passes(p, w), count_passes(p, w; plain=true))
        end
    end
end
end
