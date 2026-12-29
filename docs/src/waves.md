<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Solitary waves and trains

Start from a wave of permanent form and know where it should be later. Solitary waves and periodic trains of any allowed height come with their speed.

## A single wave

The call [`solitary_wave`](@ref) returns the state and the speed. In the equations of [Serre1953a](@cite), pp. 861 to 864, the speed is `c = √(g(d + a))`. The program lets the wave run 20 m and compares it with the exact one.

[exact](@example)

The wave runs towards larger `x`. After [`reverse_flow!`](@ref) it runs the other way. The box must hold both tails. For `β = 0` the elevation is the Rayleigh profile `a sech²(κ(x − ct))` with `κ² = 3a/(4d²(d + a))` ([Carter2011](@cite), p. 261, Eq. (9)). For `β > 0` the profile follows from the first integral of [Clamond2015c](@cite), pp. 250 to 251, and the crest is a little narrower.

## A train

The call [`cnoidal_wave`](@ref) fills the box with equal waves. Give the height from trough to crest and the number of waves.

[train](@example)

The result lists the speed, the speed of a very low wave of the same length, the crest and the trough, reproducing the classical periodic trains of [Serre1953a](@cite), pp. 861 to 864 (see also [El2006](@cite), p. 4, and [Carter2011](@cite), pp. 260 to 261). The mean level is that of the still water and no water is carried on average. With a crest at zero an even number of points puts one at the trough of a single wave.

## Solitary waves of the other equations

The equation of [Korteweg1895](@cite), p. 429, Eq. (17), and that of [Benjamin1972a](@cite) have a solitary wave of the form `a sech²(κx)` with the speed `√(gd)(1 + a/2d)`. In all other models (such as the cusped-limit branch of [Whitham1967a](@cite) proved in [Ehrnstrom2023](@cite), p. 126, or the `sech⁴` depression wave of [Kawahara1972](@cite) reviewed in [Kichenassamy1992](@cite), p. 1145) the library finds the wave with Newton's method, up to the height at which its crest becomes too sharp. The calls stay the same.

Three cases have no such wave, and the library says so. In the equation of [`Kawahara`](@ref) without surface tension a free ripple runs as fast as the crest and drains it. The [`RegularisedSaintVenant`](@ref) equations ([Clamond2018](@cite)) carry all small waves at one speed and have no smooth solitary wave, only cusped ones ([Pu2018](@cite), p. 1361). In a thin layer with `τ > 1/3` the solitary waves are troughs, as predicted by [Korteweg1895](@cite), p. 429, and observed on mercury by [Falcon2002](@cite), so that the height `a` must be negative. See [other-steady](@manual).

## The highest waves

For `β = 0` there are solitary waves of every height. For `β = 2/15` they end at [highest](@number) depths with a corner of [corner](@number)°, correcting the limiting crest angle printed in [Clamond2015c](@cite), p. 252. In real water the highest solitary wave has `a = 0.83 d` ([Williams1981](@cite), pp. 140 and 157). Higher waves of these equations test a program and describe no water. See [highest-waves](@manual).

[Exact waves for β = 2/15. Each label gives the height over the depth. The dotted line marks the highest Euler solitary wave. The tallest profiles approach the limiting waves of the model.](@drawing:family)

## How is the train found?

In depth units write `a = H₁ − H₂`, `δ = H₂ − H₃`, `D(H) = γH₁H₂H₃ − βH³/2`. Use `Z = cot²θ = δ sinh² y/(a+δ)`, `H = H₂ + aZ/(1+Z)`. Integrate `2√(D(H)/((1+Z)(a+δ)))` over the real line for the wavelength. Weight it by `H−1` as well and require this second integral to vanish.

Start at `H₂ = 1` with gap `k²/(3(1+γk²))`. Raise the height from zero. The first increment is the smaller of the gap and target. Double it on success and quarter it on failure down to a thousandth of the attained height. Solve for the trough and log gap by Newton iteration. For spacing ε at one use forward differences of size √ε and require both corrections below `ε^(3/4)` within 30 iterations.

Use a trapezoidal sum with spacing `9/(−ln ε)`, half weight at zero and symmetry, whose geometric accuracy on analytic strips follows from [Trefethen2014](@cite), p. 400, Theorem 5.1. Compute `Z = exp(ln δ + 2y)(1−exp(−2y))²/(4(a+δ))` through the first point with `Z ⩾ ε⁻²`. Near a corner convergence can slow. For the angle use `LawsonVerner(8)` ([Lawson1967](@cite); [Verner1978](@cite), p. 788, Table 7) with both tolerances `max(8ε, 10⁻³⁰)`. A crest or midpoint error of a tenth of the height or more rules out the grid.

[quadrature](@table)

The train has length 16 with `g = d = 1`, `β = 2/15` and 257 points. Compare the integrals against the original angle at 256 bits and the two travelling wave equations against zero. See [train-search](@manual).

For `kd = iy` the squared Euler speed in hydrostatic units becomes `tan(y)/y`. Its first positive pole is at π/2. The denominator `1 − γy²` vanishes there for `β = 8/π² − 2/3`. For `β = 2/15` the separate limiting height of a train of length 8d follows from `D(H₁) = 0`. It is [trainLimit](@number) depths. The smooth branch calculation reached [reached](@number). See [highest-waves](@manual).
