<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on a bore and its crests

Decide whether a rising front of water stays flat or breaks into crests that overtop a canal bank, and see what grid spacing does to a non-dispersive bore.

A stream 0.40 m higher than the still water ahead enters a 2.0 m deep canal. The canal bank stands 0.55 m above still water. Will the bore stay below the bank, or will crests run over the top?

Allow ten minutes. [Install the library](index.md) and start a fresh session with `julia --project=@longwaves`. Paste the five parts in order into this one session. They use DispersiveWaterWaves and WaterWaveBase alone. Lengths are in metres and times in seconds. Passing another model to `bore_metrics` carries the comparison to `SerreGreenNaghdi(dom; β=2/15)` or `WhithamGreenNaghdi(dom)`.

## Bet by hand

Behind the front the depth is `H₀ = 2.4 m`, a ratio of 1.20 over the still depth `d = 2.0 m`. Hydrostatic shock balance predicts a bore moving at `√(g H₀(H₀ + d)/(2d)) = 5.09 m/s`, advancing about 102 m in 20 s, with the water behind it flat at 0.40 m, fifteen centimetres below the 0.55 m bank.

Yet laboratory measurements by Favre, reported in [Peregrine1966](@cite), p. 321, show that a step smaller than 0.28 depths forms an undular bore with unbroken waves rather than a turbulent roller. For the Serre equations the modulation formula of [El2006](@cite), p. 10, Eq. (54), gives a leading crest of 0.80 m, twice the step and well above the bank.

[tut_front-1](@example)

Predict the highest water level after 20 s. Will it stay near 0.40 m above still water or pass the bank at 0.55 m?

## Follow the front without dispersion

Start a smooth step at `x = 200 m` inside a 400 m periodic channel, with a gentle rear transition at `80 m` and the simple-wave current `2(√(gH) − √(gd))`, see [a front breaks up](bore.md). Run [`RegularisedSaintVenant`](@ref) for 20 s on 513 points (`0.78 m` apart), where every small wave travels at `√(gd)` with zero dispersion, see [Clamond2018](@cite), p. 240, Eqs. (18) to (25). Evaluate [`surface_elevation`](@ref) on 8001 places to read the peak, the steepest slope, and the half-height position of the front.

[The initial plateau rises 40 cm above still water between a gentle slope at 80 m and a steep front at 200 m. The current carries the front to the right. The dashed line marks the bank.](@drawing:canal_inflow)

[tut_front-2](@example)

The water rises to 0.40 m, stays fifteen centimetres below the 0.55 m bank, and puts the front at 301.5 m, within 30 cm of the hand travel distance 301.8 m. No crests appear. Would you trust the bank and stop here?

## Ask a dispersive equation

Keep the exact same starting front, channel, grid and duration, and switch the one argument from `RegularisedSaintVenant` to [`SerreGreenNaghdi`](@ref).

[tut_front-3](@example)

[The leading Serre–Green–Naghdi crest (SGN) rises above the bank while the regularised Saint-Venant front (RSV) stays below it. Both runs use 513 points. The bank is a reference level and neither run models overflow.](@animation:bore_crests)

Now the front breaks into a train of crests. By 20 s the leading crest already reaches 0.64 m, nine centimetres above the 0.55 m bank, and it is still rising towards the 0.80 m limit. Why did the two equations disagree by 24 cm on the same front? Because a modest bore below 0.28 depths sheds excess energy into dispersive waves rather than turbulent dissipation. Having no dispersion, `RegularisedSaintVenant` leaves the water in one flat step; it tracks the mean depth behind the front and the speed of the bore, never the highest water of an undular bore.

[The leading Serre–Green–Naghdi crest exceeds the bank at 20 s. Read the right panel from right to left as the grid gets finer. The maximum front slope stays near 0.103 in Serre–Green–Naghdi and increases from 0.17 to 0.34 in regularised Saint-Venant.](@drawing:tut_front)

## Widen and narrow the spacing

Even if you only want the shape or steepness of the front from `RegularisedSaintVenant`, test what happens when you change the grid spacing. Run the same 20 s bore on 257, 513 and 1025 points (`1.56 m`, `0.78 m` and `0.39 m` apart).

[tut_front-4](@example)

Across all three grids the front stands at the exact same place, 301.5 m, and the water behind it stays near 0.40 m. Yet the steepest slope refuses to settle: widening the points from 0.39 m to 1.56 m flattens the slope from 0.34 down to 0.19, while narrowing the spacing makes the front steeper every time.

There is a mathematical reason: these equations admit no smooth travelling front between two different depths, see [no-front](@manual). The true travelling bore has a vertical tangent at one point where energy is dissipated, see [Pu2018](@cite), pp. 1361 to 1363, and smooth fronts reach a vertical slope in finite time, see [Liu2019](@cite), pp. 4366 to 4367, Theorem 5.2. A smooth Fourier solver steepens the front only as far as the grid allows, leaving grid-scale ripples behind it and making the slope a property of the spacing rather than the water. See [regularised-section](@manual).

## Compare grid refinement with dispersion

Run the exact same three grids in `SerreGreenNaghdi`, and also follow the bore to 30 s to watch the leading crest continue growing.

[tut_front-5](@example)

With dispersion, all three grids agree to the millimetre on the leading crest (`0.642 m`) and to three digits on the steepest slope (`0.103`), because dispersion sets a physical width for every crest independent of the grid spacing. At 30 s the leading crest has climbed to 0.70 m, still approaching the 0.80 m modulation height of [first-crest](@manual) (and at much longer times can slightly pass it, see [Pitt2018](@cite), p. 75).

## Choose for your own bore

Measure the step ratio `Δh/d` first. Below about 0.28, a real bore is undular, see [Peregrine1966](@cite), p. 321: use `SerreGreenNaghdi` (or `SerreGreenNaghdi(box; β=2/15)`) to predict the highest water, leave enough room behind the rear slope so the periodic ends do not interfere, and check the [short waves](accuracy.md). Use `RegularisedSaintVenant` when you want the mean depth behind a bore and the speed of its front without crests, never to read the highest water of an undular bore or the slope of the front; stop trusting the profile once the short-wave tail climbs, see [a front breaks up](bore.md) and [which equation suits which wave](trust.md).
