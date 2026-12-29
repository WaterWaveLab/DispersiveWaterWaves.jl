# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The climb at a wall in the five equations of the tutorial.
module TutorialWall
using ..Main: EQUATIONS, record, climb

five = [name => make for (name, make) in EQUATIONS
        if name in ("Serre, β = 0", "Serre, β = 2/15", "Whitham–Green–Naghdi", "Peregrine", "Dinvay")]
heights = 0.05:0.05:0.6
answers = zeros(length(heights), length(five))
Threads.@threads :greedy for j in CartesianIndices(answers)
    answers[j] = climb(last(five[j[2]]), heights[j[1]])
end
record("tut_wall", "height," * join(('"' * name * '"' for (name, _) in five), ',')) do row
    foreach((a, v) -> row(a, v...), heights, eachrow(answers))
end
end
