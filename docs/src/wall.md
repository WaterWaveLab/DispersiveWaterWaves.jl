<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Climb at a wall

Put vertical walls at both ends of a channel and read the highest water. A short formula gives the climb of a low solitary wave, and the library gives the whole motion.

## New to Julia?

Type `\beta` then Tab for β. A dot applies a function to each entry, as in `round.(...)`. Give named options after a semicolon. A symbol such as `:strict` means the word itself. The exclamation mark in `evolve!` warns that it changes the wave.

## Make the walls

The box repeats after its length `L`. The call [`between_walls`](@ref) adds the mirror image of a wave, so that no water passes `x = 0` and `x = L/2`. The channel is the half of the box between them. With an even number `n` of points the node `n ÷ 2 + 1` stands at the wall `x = L/2`. The [first example](index.md) uses this for the classical equations of [Serre1953a](@cite). For the improved equations of [Clamond2015c](@cite) write `SerreGreenNaghdi(box; β=2/15)` there.

Reflection keeps cosines and reverses sines. Add the reflected elevation and subtract the reflected velocity. The Fourier coefficients become `2 real(η̂)` and `2i imag(û)`. The solver then computes q with this new depth. See [mirror](@manual).

Start the crest at least six decay lengths `ℓ = d√((d + 3γa)/(3a))` from the wall, with `γ = 1/3 + β/2`. See [far](@manual). This is about six depths for a wave of half the depth and leaves an error of two parts in a million in the climb. Ten decay lengths leave less than one in a thousand million. Stop before the wave comes back from the other wall. For another shape make a state with [`coefficients`](@ref), giving functions or values on the nodes of the box with the other half at rest, and give it to `between_walls`. Random gusts would drive water through such a wall and are refused.

## Use the formula for low waves

For a solitary wave of height `a` over the depth `d` let `α = a/d`. The highest elevation is

```text
η_max/d = 2α + α²/2 + (3/4 − 15β/8) α³ + …
```

With `β = 0` the three terms agree with those of the full equations, [Su1980](@cite), p. 519, equation 59b. Every equation for waves in both directions shares the first two terms and has a third number of its own. A theorem gives it from four coefficients of the equation, see [climb-theorem](@manual).

[climb_orders](@table)

The last three columns are measured. Each is what the climb adds to `2α + α²/2`, divided by `α³`.

[Climb of low waves at a wall, less 2α + α²/2 and divided by α³. The circles are runs, the squares on the axis the numbers of the theorem.](@drawing:climb)

The next table compares high waves.

[climbs](@table)

All numbers are elevations over the depth. The second column is taken from [Cooker1997](@cite), p. 152, Table 2; laboratory measurements in the same range are reported by [Maxworthy1976](@cite), p. 181, and [Chan1970a](@cite), p. 88. Between 0.3 and 0.5 of the depth the three terms are closer to it than the solutions of either set of long-wave equations. For higher waves consult the full equations. High waves send a thin jet up the wall, which these equations cannot follow.

[On the left the climb over the height of the wave. On the right the part that remains after the first two terms, over the cube of the height.](@drawing:runup)

Seven diamonds through 0.525 of the depth come from our conformal Euler calculation in the canonical formulation of [Dyachenko1996a](@cite). The four at 0.55, 0.60, 0.65 and 0.70 come from [Cooker1997](@cite). The dotted curve on the left gives the classical three terms. The dashed lines on the right include the fourth term for each model.
