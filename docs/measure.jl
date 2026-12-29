# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Repeat the measurements of the manual: measure.jl NAME...
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers, Random
mkpath(joinpath(@__DIR__, "data"))
function record(f, key, header)
    open(joinpath(@__DIR__, "data", key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        f((args...) -> println(io, join(args, ',')))
    end
end

water(L, n; β=0, damping=0, noise=0, d=1.0, g=1.0) =
    SerreGreenNaghdi(PeriodicBoxDomain(L, n; depth=d, gravity=g); β, damping, noise)
# The sum of several waves, from their elevations and velocities.
together(p, waves...) = coefficients(p, sum(w -> surface_elevation(p, w), waves), sum(w -> velocity(p, w), waves))
# A field and its derivatives at any place, from the coefficients.
at(p, a, x, order=0) = real(a[1]) * (order == 0) + 2sum(real((im * p.k[j])^order * a[j] * cis(p.k[j] * x)) for j in 2:length(a))
# The crest next to x, its place and its height, and the rate of the elevation in the state w.
function crest(p, w, x)
    for _ in 1:30
        x -= at(p, w.η, x, 1) / at(p, w.η, x, 2)
    end
    return x, at(p, w.η, x)
end
function rate(p, w)
    P, r = DispersiveWaterWaves.problem(p, w), map(similar, w)
    P.nonlinear!(r, w, 0)
    return @. r.η + P.linear.a * w.η + P.linear.b * w.q
end
# The exact waves travel without change.
moved(p, w, s) = map(a -> a .* cis.(-p.k .* s), w)
apart(p, v, w) = maximum(abs, surface_elevation(p, v) .- surface_elevation(p, w))

# The equations in the order of the book, for one direction, with products of two fields and with every power of η.
const EQUATIONS = ("KdV" => KortewegDeVries, "KdV, full" => box -> KortewegDeVries(box; nonlinearity=:full),
    "BBM" => BenjaminBonaMahony, "Kawahara" => Kawahara,
    "Whitham" => Whitham, "Whitham, full" => box -> Whitham(box; nonlinearity=:full),
    "Peregrine" => Boussinesq, "BBM–BBM" => box -> Boussinesq(box, :bbm), "Bona–Smith" => box -> Boussinesq(box, :bona_smith),
    "Nwogu" => box -> Boussinesq(box, :nwogu), "Beji–Nadaoka" => box -> Boussinesq(box, :beji_nadaoka),
    "Dinvay" => WhithamBoussinesq, "Hur–Pandey" => box -> WhithamBoussinesq(box, :hur_pandey),
    "Serre, β = 0" => SerreGreenNaghdi, "Serre, β = 2/15" => box -> SerreGreenNaghdi(box; β=2/15),
    "Whitham–Green–Naghdi" => WhithamGreenNaghdi)
one_way(p) = p isa DispersiveWaterWaves.OneWay
# The highest elevation at a wall in the middle of the box. Go on until the water falls there, then use the secant method
# for a vanishing rate.
function climb(make, a; n=1025, from=14 / sqrt(a), rtol=1e-9)
    p = make(PeriodicBoxDomain(4from, n; depth=1))
    one_way(p) && return NaN
    wave, c = try solitary_wave(p, a; center=from) catch; return NaN end
    w, wall = between_walls(p, wave), 2from
    advance!(h) = (evolve!(w, p, h; rtol, regime_check=:off); at(p, rate(p, w), wall))
    slope, step = advance!(from / c), 0.1
    while slope > 0
        former, slope = slope, advance!(step)
        slope > 0 || (step *= -slope / (slope - former))
    end
    for _ in 1:20
        former, slope = slope, advance!(step)
        abs(slope) < 1e-10 && return at(p, w.η, wall)
        step *= -slope / (slope - former)
    end
    error("no highest crest was found for a = $a")
end

const PARTS = ("wall", "shapes", "limits", "overtaking", "meeting", "profiles", "bore", "grid", "passes", "drift", "checks", "methods",
               "humps", "ladder", "front", "tut_wall", "tut_digits")
for part in (isempty(ARGS) ? PARTS : ARGS)
    part in PARTS || error("choose among $(join(PARTS, ", "))")
    include("measure/$part.jl")
end
