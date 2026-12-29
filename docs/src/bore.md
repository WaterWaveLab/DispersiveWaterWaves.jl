<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# A front breaks up

Follow a front of deeper water that turns into a train of waves. The first crest rises to about twice the height of the front and grows for a long time.

## Start a front

[bore](@example)

The result is the highest elevation at the times 25, 50 and 100. Gravity is one here, so that lengths are in depths and times in `√(d/g)`. The crest may stand between two points, so the program asks for the elevation at the ends of ten thousand intervals. The velocity `2(√(gH) − √(gd))` is that of a hydrostatic wave that runs to the right only. The box is periodic, and the raised water must end somewhere. Give that end a gentle slope, then it sends hardly any waves into the front.

[On the left a front at three times, with distances measured from the initial front. On the right the first crest over the value of a published formula.](@drawing:bore)

## Compare the first crest

[bore](@table)

The first column is the depth behind the front over the depth before it. The formula is that of [El2006](@cite), pp. 9 to 10, equation 54, for `β = 0`. It is good to a few per cent. The computed crest passes it for all but the lowest front, as [Pitt2018](@cite), p. 75, saw for water released by a dam. See [bore-section](@manual).

## Why this velocity?

With `c = √(gH)` the hydrostatic mass and velocity equations give the Riemann invariants `(∂t + (u ± c)∂x)(u ± 2c) = 0`, as in [Whitham1974](@cite), p. 456, Eqs. (13.79) and (13.80). Keep `u − 2c` equal to its still water value `−2√(gd)`. Then `u + c = 3√(gH) − 2√(gd)` at the rear slope. See [bore-section](@manual).

## A front without crests

If the crests do not matter, take [`RegularisedSaintVenant`](@ref) ([Clamond2018](@cite), p. 240). Its small waves all have the speed `√(gd)` and leave the front in one piece.

[One front of the height `0.2 d`, seen while moving along with it. On the left dispersion breaks it into crests, in the middle it stays in one piece and becomes steeper. On the right its steepest slope on three grids.](@drawing:front)

A bore loses energy at every moment. These equations keep the energy of a smooth flow, and so the front never comes to rest: weakly singular shock profiles carry the energy loss ([Pu2018](@cite), pp. 1361 to 1363), and finite-time slope blow-up from smooth initial data was proved in [Liu2019](@cite), pp. 4366 to 4367, Theorem 5.2. Its slope grows until the points can no longer follow, near the time 16 on the finest grid of the drawing. Refine the grid, take the height of the water behind the front and its place, and do not use its slope. No smooth steady front exists, see [no-front](@manual).

## Choose the box

The train grows longer with time. Its first crest of height `a` runs with nearly `√(g(d + a))`, and waves that pass the end of the box return at its beginning. The gentle slope behind runs with up to `3√(gH) − 2√(gd)` and gains on the front. Leave a level between them for the whole run. Points a quarter of the depth apart resolve a front of height `0.2 d`. Check the [short waves](accuracy.md) at the end of the run.
