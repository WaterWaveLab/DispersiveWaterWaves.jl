# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Three checks of the run of the tutorial, for many tolerances and many grids. Beside them stand two errors of the surface,
# the one that the time steps leave on the same points and the whole one, found from runs with rtol = 1e-11.
module TutorialDigits
using ..Main: record
include("../examples/tut_digits.jl")

runs = [(257, r) for r in (3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 1e-7, 1e-8)]
append!(runs, [(n, 1e-6) for n in (65, 81, 97, 129, 161, 193, 385, 513)])
exact = Dict(n => Threads.@spawn(forward(n, 1e-11)) for n in unique(first.(runs)))
rows = map(runs) do (n, r)
    Threads.@spawn begin
        now, same, best = forward(n, r), fetch(exact[n]), fetch(exact[513])
        level(w) = conserved_quantities(now.p, w).energy
        (n, r, abs(level(now.w) / level(now.start) - 1), way_back(now), apart(now, same), apart(now, best), shortest(now))
    end
end
record("tut_digits", "points,rtol,energy,way back,surface by the steps,surface,shortest waves") do row
    foreach(r -> row(fetch(r)...), rows)
end
end
