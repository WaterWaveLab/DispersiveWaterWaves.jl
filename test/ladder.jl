# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Every equation against the numbers of an independent program, in motion and for its steady waves.

function named(row, box)
    make = getproperty(DispersiveWaterWaves, Symbol(row["model"]))
    options = Dict{Symbol,Any}(:surface_tension => get(row, "surface_tension", 0))
    haskey(row, "nonlinearity") && (options[:nonlinearity] = Symbol(row["nonlinearity"]))
    haskey(row, "beta") && (options[:β] = row["beta"])
    return haskey(row, "form") ? make(box, Symbol(row["form"]); options...) : make(box; options...)
end
title(row) = join((row[key] for key in ("model", "form", "nonlinearity", "surface_tension", "beta", "length", "height", "shift") if haskey(row, key)), ", ")

@testset "Motion, $(title(row))" for row in ANSWERS["run"]
    p = named(row, box(20, 385))
    shift, θ = get(row, "shift", 0), 2π / 20
    η₀(x) = shift + 0.2exp(8(cos(θ * x) - 1)) + 0.05cos(2θ * x + 1)
    q₀(x) = 0.1sin(θ * x) + 0.05exp(6(cos(θ * (x - 7)) - 1))
    w = (; η=coefficients(KortewegDeVries(box(20, 385)), η₀).η, q=coefficients(KortewegDeVries(box(20, 385)), q₀).η)
    both(p) || (w = (; w.η))
    # The integrals that the other program followed.
    kept, all = conserved_quantities(p, w), row["kept"]
    @test excess_volume(p, w) ≈ all[1] rtol = 1e-12
    both(p) && @test kept.circulation ≈ all[2] rtol = 1e-12
    if haskey(kept, :energy)
        square = both(p) ? 0 : all[2]
        first = p isa SerreGreenNaghdi ? 0 : both(p) ? all[2] : all[1] + 1.5all[2] - all[3]
        @test kept.momentum ≈ all[3] + first rtol = 1e-12
        @test kept.energy ≈ all[end] + square rtol = 1e-12
    end
    evolve!(w, p, row["time"]; rtol=1e-12, method=LawsonVerner(8), regime_check=:off)
    x = 0:2.5:17.5
    @test maximum(abs, surface_elevation(p, w, x) .- row["eta"]) < 1e-12
    both(p) && @test maximum(abs, at.(Ref(p), Ref(w.q), x) .- row["q"]) < 1e-11
end

@testset "Steady wave, $(title(row))" for row in ANSWERS["steady"]
    p = named(row, haskey(row, "length") ? box(row["length"], 257) : box(100, 4097))
    w, c = haskey(row, "length") ? cnoidal_wave(p, row["height"]) : solitary_wave(p, row["height"]; center=50)
    crest = haskey(row, "length") ? 0 : 50
    @test c ≈ row["speed"] rtol = 1e-14
    @test maximum(abs, surface_elevation(p, w, crest .+ [0, 0.5, 1, 2, 4]) .- row["eta"]) < 1e-12
end

# The highest elevation at the wall in the middle of the box, from a parabola through three times around it.
function highest(p, a)
    wall = only(p.domain.lengths) / 2
    one, c = solitary_wave(p, a; center=wall / 2)
    w = between_walls(p, one)
    advance!(t) = (evolve!(w, p, t; rtol=1e-9, regime_check=:off); at(p, w.η, wall))
    left, middle, right = -Inf, -Inf, advance!(wall / 2c)
    while right > middle
        left, middle, right = middle, right, advance!(0.05)
    end
    return middle + (right - left)^2 / (8 * (2middle - left - right))
end
# Bona and Chen, Physica D 116 (1998), p. 218, table 5, let equal waves of these heights meet and print four digits.
@testset "Published meetings of waves $a high" for (a, printed) in ((0.1975, 0.4128), (0.3875, 0.8382), (0.5669, 1.2601))
    @test highest(Boussinesq(box(100, 1025), :bbm), a) ≈ printed atol = 1e-4
end
