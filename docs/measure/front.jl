# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# One front with dispersion and without. The first breaks into crests. The second becomes steeper until no grid can follow
# it, and three grids show how long each of them does.
module Front
using ..Main: record, coefficients, evolve!, surface_elevation, PeriodicBoxDomain, SerreGreenNaghdi, RegularisedSaintVenant

const HEIGHT, PLACE = 0.2, 50.0
front(x) = HEIGHT / 2 * (tanh((x - 22) / 6) - tanh((x - PLACE) / 2))
flow(x) = 2 * (sqrt(1 + front(x)) - 1)
speed = sqrt((1 + HEIGHT) * (2 + HEIGHT) / 2)                # of a bore of this height

function follow(p, times, kept, x)
    w, t, slopes, shapes = coefficients(p, front, flow), 0.0, Float64[], Vector{Float64}[]
    for T in times
        T > t && evolve!(w, p, (t, T); rtol=1e-7, regime_check=:off)
        t = Float64(T)
        η = surface_elevation(p, w, range(PLACE, 95; length=9001))
        push!(slopes, minimum(diff(η)) / 0.005)
        t in kept && push!(shapes, surface_elevation(p, w, PLACE .+ speed * t .+ x))
    end
    return slopes, shapes
end
x, times = -12:0.05:12, 0:20
steep(n) = RegularisedSaintVenant(PeriodicBoxDomain(100.0, n; depth=1))
jobs = ((steep(4097), times, (0, 8, 16)), (steep(2049), times, ()), (steep(1025), times, ()),
        (SerreGreenNaghdi(PeriodicBoxDomain(200.0, 1025; depth=1); β=2/15), (0, 20, 60), (0, 20, 60)))
found = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for j in eachindex(jobs)
    found[j] = follow(jobs[j]..., x)
end
record("front", "time,steepest slope of a front without dispersion on 1025 points,on 2049,on 4097") do row
    foreach(i -> row(times[i], found[3][1][i], found[2][1][i], found[1][1][i]), eachindex(times))
end
record("front_profiles", "position in the frame of the bore,without dispersion at times 0 8 16,with dispersion at 0 20 60") do row
    foreach(i -> row(x[i], getindex.(found[1][2], i)..., getindex.(found[4][2], i)...), eachindex(x))
end
end
