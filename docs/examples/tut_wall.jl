# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DispersiveWaterWaves, WaterWaveBase
still, incoming, wall_top = 4.0, 1.6, 3.65                 # metres
doubled = 2incoming
@assert doubled < wall_top
println("Twice the wave is $doubled m, the wall $wall_top m.")
##
channel = PeriodicBoxDomain(80still, 513; depth=still, gravity=9.81)
function level_at_wall(p, a)
    wave, c = solitary_wave(p, a; center=20still)
    w = between_walls(p, wave)
    T = 40still / c
    run = evolve!(w, p, T; saveat=range(0, T; length=1601))
    maximum(s -> surface_elevation(p, s, 40still), run.samples)
end
first_answer = level_at_wall(SerreGreenNaghdi(channel), incoming)
@assert first_answer < wall_top
println("Serre: ", round(first_answer; digits=2), " m")
##
others = (SerreGreenNaghdi(channel; β=2/15),
          WhithamGreenNaghdi(channel),
          Boussinesq(channel, :peregrine),
          WhithamBoussinesq(channel, :dinvay))
answers = [first_answer; [level_at_wall(p, incoming) for p in others]]
water = 0.9237still                    # the full equations, published
@assert maximum(answers) < wall_top < water
println("Five answers: ", round.(answers; digits=2))
println("The water: ", round(water; digits=2), " m")
##
three_terms(a, d) = 2a + a^2 / 2d + 3a^3 / 4d^2
published = [0.1 0.2055; 0.2 0.4241; 0.3 0.6602; 0.4 0.9237; 0.5 1.2384]
worst = maximum(abs(three_terms(α, 1) / h - 1)
                for (α, h) in eachrow(published))
@assert worst < 0.017
println("Three terms: ", round(three_terms(incoming, still); digits=2), " m")
println("Largest error up to half a depth: ", round(100worst; digits=1),
        " per cent")
##
higher = 0.6still
missed = 1.6677still - three_terms(higher, still)
@assert missed > 0.4
println("A wave of $higher m climbs ", round(1.6677still; digits=2),
        " m, ", round(missed; digits=2), " m above the three terms.")
