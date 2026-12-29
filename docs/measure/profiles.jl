# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module Profiles
using ..Main: record
include("../examples/meet.jl")

record("profiles", "time then the elevation at x = 80 80.25 ... 120 m") do row
    for t in (5.0, 9.0, 13.0)
        j = findfirst(==(t), run.sample_times)
        row(t, surface_elevation(p, run.samples[j])[321:481]...)
    end
end
end
