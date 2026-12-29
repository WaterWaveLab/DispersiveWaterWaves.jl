<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Compare with the full equations

See which equation follows which wave, measured beside the full equations of an ideal fluid. A fine grid solves an equation well, but it cannot make the equation right.

## The short answer

Begin with `SerreGreenNaghdi(box; β=2/15)` ([Clamond2015c](@cite)). In sixteen test waves it was first or second thirteen times. For troughs and for low waves of many lengths take `WhithamGreenNaghdi(box)` ([Duchene2017](@cite)). For low waves and many runs `Boussinesq(box, :nwogu)` ([Nwogu1993](@cite)) is almost thirty times cheaper. If the waves run one way only, take `Whitham(box)` ([Whitham1967a](@cite)) for low short humps and for troughs and `BenjaminBonaMahony(box)` ([Benjamin1972a](@cite)) for long humps. For the climb at a wall use the [three terms](wall.md) ([Su1980](@cite), p. 519, Eq. (59b)).

When you do not know, run two equations of different kinds. Their distance shows about what both neglect. It does not bound the error, as the [tutorial on a wall](tutorial-wall.md) shows. See [choice](@manual).

## Sixteen waves that change their form

Ten humps and six troughs start with the current of a wave to the right, `ψ_x = √(g/d) η`, including the six humps of [Moldabayev2015](@cite), p. 103, Table 1. Fourteen of the sixteen equations follow them. The form `:aceves_sanchez` is missing, since short waves grow in it over a hollow ([Dinvay2018](@cite), p. 249), and so is `RegularisedSaintVenant` ([Clamond2018](@cite)), which serves for fronts without crests. The heights go from 0.1 to 0.4 of the depth and their lengths at half the height from 1 to 10 depths. The error is the root mean square of the difference from the full equations at the end over that of the elevation.

[Error at the end of the run in per cent. A cross marks a run that became too sharp for the grid. The smallest error of each column is bold.](@drawing:humps)

The number of [Ursell1953](@cite), pp. 685 to 687, is `aλ²/d³`. Up to 1 the speed of short waves matters most, from about 5 on the steepening. Two programs written apart solved the full water-wave equations in physical variables ([Zakharov1968](@cite); [Craig1993](@cite)) and in conformal coordinates ([Dyachenko1996a](@cite)), and agree. The starting waves and all errors are in the tables [Errors of every equation](@data:humps) and [The full solutions](@data:full_humps).

[Two waves after 20 units of time. On the left a trough that began 0.2 depths deep, on the right a hump that began 0.4 depths high.](@drawing:failures)

## Waves of permanent form

[Errors in per cent for small waves, solitary waves, the climb at a wall and trains of half the greatest height. A dash marks what an equation does not have.](@drawing:steady)

The speed of a solitary wave is nearly right everywhere. The width is not, and at a wall every equation gives too little from two tenths of the depth on when compared with the full-Euler runs of [Cooker1997](@cite), p. 152, Table 2.

For the equations of [Serre1953a](@cite) and [Clamond2015c](@cite) more is known.

[Shape for half the depth on the left, differences from the full equations on the right. Dashed lines have β = 0, solid ones β = 2/15.](@drawing:limits)

[limits](@table)

All differences are in per cent for waves of the height `a`. The speed applies to both choices of β. At half a depth the classical width at half height and the momentum exceed the full values by [widthOld](@number) and [momentumOld](@number) per cent. For `β = 2/15` the excesses are [widthNew](@number) and [momentumNew](@number) per cent. Take `β = 0` for the motion at a wall and for a comparison with the classical literature.

[trains](@table)

Read the classical equations first and the improved ones second. For each length the first two columns give the largest absolute speed errors up to 50 and 70 per cent of the limiting height. The third gives the largest crest error through 90 per cent. All errors are percentages.

## What does it cost?

[cost](@table)

One hump runs for 60 units of time on 1000 points with `rtol=1e-6`. The times are multiples of those of the first row. The equations of the last three rows solve for the velocity at each evaluation.

## Will the short waves travel at the right speed?

In water 4000 m deep a wave 200 km long passes the check. A wave 100 m long would travel 89 per cent too slowly in the classical equations of Serre. A finer grid cannot correct that error.

Before the first step, [`evolve!`](@ref) compares the [speed of each small wave](equations.md) in your equation with its speed in the full equations. Each positive wavenumber counts in proportion to the square of its elevation coefficient. The mean and the velocity do not count. A flat start passes, even under noise.

The variance weights are `2|η̂ⱼ|²`. The surface counts as flat when the root sum of these weights is at most `eps(T)d`. At `β = 0` a single wave with `kd = 2` runs [slow2](@number) per cent too slowly. At three the deficit is [slow3](@number) per cent.

Both `evolve!` and `TimeStepper(p, w; …)` take the option `regime_check`. With `regime_check=:strict` the solver warns if more than a tenth of the variance has a speed error above 2.5 per cent. It stops with `RegimeValidityError` if more than a tenth has an error above 10 per cent. For a study beyond that limit use `regime_check=:warn` to continue with a warning or `:off` for silence.

Two checks look at the height. An equation for one direction with the option `:quadratic` or `:cubic` gives high water a speed that differs from that of the shallow water equations, and the same two limits apply. In some systems for low waves short ripples grow where the surface lies below still water. The run then stops and names the shortest wave that stays.

Read `regime_check`, `warn_share` and `stop_share` in `result.restart.model`. A restart keeps the three values. A new duration checks the sea again. For many short steps make one `s = TimeStepper(p, w)` with WaveTimeSteppers and read `s.problem.model`. The checks cover only the starting waves, and they judge speeds, not climbs. See [initial-sea](@manual).

Each call to `step!` changes w. These ten steps take it to time 0.1. The last line asks whether the share above the stopping limit was zero at the start, up to rounding.

[steps](@example)

## What the flat-bed periodic ladder leaves out

The sixteen-wave benchmark above compares the one-dimensional flat-bed periodic models alone, which assume smooth non-breaking surfaces, constant depth, a single horizontal axis, uniform depth-averaged velocity, and strictly positive depth. Solitary waves of the full equations end at `a = 0.83 d`, [Williams1981](@cite), p. 157. To go beyond those limits within this library, use [two-dimensional and extended models](extended-models.md), [deep water, uneven beds, multilayer shear, and breaking closures](deep-variable-bed.md), and [non-periodic bounded and dry-bed spatial discretisations](discretizations.md).

## Before you publish a number

Double the points and divide `rtol` by a hundred. Look at the [short waves and the energy](accuracy.md). Make the box longer. Then change the equation. If the last change moves the number more than you can accept, the water needs the full equations.
