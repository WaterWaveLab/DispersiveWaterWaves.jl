<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a run stops or looks wrong

Find the cause of an error message or of a surface that looks wrong, and the change that cures it.

## The small waves run at a wrong speed

The run stops with a `RegimeValidityError` because more than a tenth of your sea consists of waves too short, or too high, for the equation. Take an equation that keeps their speed, see [which equation follows which wave](trust.md). With `regime_check=:warn` the run goes on, and the answer describes the equation and not the water.

## The surface lies below still water and waves grow

In some systems for low waves short ripples grow in a trough, the faster the shorter they are, as discussed for the system `:aceves_sanchez` in [Dinvay2018](@cite), p. 249. More points make it worse. Take `WhithamBoussinesq(box, :dinvay)` ([Dinvay2018](@cite), p. 253) or an equation with every power of the elevation.

## The waves of this equation run one way only

The equations of [Korteweg1895](@cite), [Benjamin1972a](@cite), [Kawahara1972](@cite) and [Whitham1967a](@cite) know no wave to the left. Walls, reversals and waves from rest need an equation for both directions.

## This equation has no solitary wave

The message names the free wave that runs as fast as the crest and drains it (as in [Kawahara1972](@cite) when `τ < 1/3`), the absence of smooth solitary waves in [Clamond2018](@cite) ([Pu2018](@cite), p. 1361), or the highest wave that was found (such as the cusped limit of [Whitham1967a](@cite) proved in [Ehrnstrom2023](@cite), p. 126). Lower the wave or take another equation, see [waves](waves.md).

## The box cuts the tails of this wave

A solitary wave needs still water on both sides. Make the box longer, or ask for a [`cnoidal_wave`](@ref).

## The points miss the shape of this wave

An exact wave is compared with its sum of waves between the points. The library refuses it when they differ by a tenth of the height. Use more points. A distance of a fifth of the depth suits waves up to half the depth, see [accuracy](accuracy.md).

## The solitary waves end at a height

For `β > 0` in the improved equations of [Clamond2015c](@cite), pp. 250 to 252, the height is limited by `(1 + a/d)² < 1 + 2/(3β)`. A lower `β` allows higher waves, and `β = 0` ([Serre1953a](@cite)) allows all. In real water none exists above `0.83 d` ([Williams1981](@cite), p. 157).

## The bed falls dry

Hardly any water is left at the place named, and the equations end where the depth is zero. Lower the wave. If the trough is far from the bed at the start, look for short waves that grow, and use more points. The depth is checked on the dealiased points of the solver ([Gottlieb1977](@cite), pp. 117 to 118), two and a half times as close as yours. A dry spot between them can be missed.

## Noise needs equal steps

The estimate of the error has no meaning for a random force. Give a positive `step` to [`evolve!`](@ref). Halve it to see its effect on averages.

## Noise drives water through the walls

A wall is the mirror line of two equal waves, and random gusts are not equal on both sides. Set `noise` to zero between walls.

## A damped wave cannot be followed backwards

The lost energy would have to grow again, and the smallest error with it. Run forward, or set `damping` to zero.

## Ripples appear

Look at the [short waves of the state](accuracy.md). If they are not small, use more points. If they are, repeat the run with more points and a smaller `rtol`. Ripples that stay belong to the equations. A shape that is no exact wave sheds them.

## A wave comes from nowhere

The box repeats. What leaves at one end enters at the other, and between walls the wave returns from the far wall. Make the box longer or stop earlier.

## The two sums differ

The state of two waves is not the sum of their states, since `q` depends on the whole depth. Add elevations and velocities, see [meetings](meetings.md).
