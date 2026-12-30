<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on choosing an equation

Decide which equation suits your wave and see why silencing the library's speed check leads to an unusable surface.

A short trough, 0.2 m deep and 2.8 m wide at half its depth, starts moving to the right over 2.0 m of still water in a 200 m channel. You want the surface after 2.3 s. Its depth is only a tenth of the water depth, so the wave looks low. May you run it in the equation of Korteweg and de Vries?

Allow ten minutes. [Install the library](index.md) and start a fresh session with `julia --project=@longwaves`. Paste the five parts in order into this one session. They use DispersiveWaterWaves and WaterWaveBase alone. Lengths are in metres and times in seconds. Changing the equation passed to `solve_trough` carries the middle comparison to any periodic model in the library.

## Bet by hand

Two dimensionless numbers govern a long wave of height `a` and length `λ` over depth `d`, see [Ursell1953](@cite), pp. 685 to 687: the height ratio `a/d` and the length ratio `d/λ`. Their balance is the Ursell number `Ur = (a/d)/(d/λ)² = aλ²/d³`. For this trough `a/d = 0.1` looks small, yet `λ/d = √2 ≈ 1.4` is short, so `(d/λ)² = 0.5` is not small at all and `Ur = 0.2`.

[tut_equation-1](@example)

Compare the small-wave speeds in the Benjamin–Bona–Mahony equation (BBM) of [Benjamin1972a](@cite), Eq. (1.2), the Serre–Green–Naghdi equations (SGN) of [Serre1953a](@cite) and the improved equations of [Clamond2015c](@cite).

[The Whitham curve gives the exact linear phase speed in both panels. Only the Korteweg–de Vries curve (KdV) changes sign. The right panel expands the vertical scale to show how the correction changes the Serre speed.](@drawing:trough_speeds)

In the equation of Korteweg and de Vries, a small wave of wavenumber `k` travels at `c₀(1 − (kd)²/6)`, see [equations](equations.md). At `kd = 4.4` that formula gives `−2.29 c₀`: short components run backwards at more than twice the long-wave speed. Write down your guess before running the next part: will the small amplitude save the computation, or will the backward components spoil it?

## Meet the guardrail

Build the trough as in [Moldabayev2015](@cite), p. 103, Table 1, with [`coefficients`](@ref) on 1025 points, and pair it for two-way runs with the linear right-going mode velocity `û(k) = (C(k)/d) η̂(k)` using the exact phase speed `C(k)` from [`frequency`](@ref). Call [`evolve!`](@ref) with [`KortewegDeVries`](@ref). Before the first step, the solver compares the linear speed of every mode in the starting surface against the full equations of an ideal fluid.

[tut_equation-2](@example)

The library refuses to run and throws `RegimeValidityError`. More than a quarter of the trough's surface variance lies at wavenumbers where the equation's wave speed misses the full water-wave speed by over 10 per cent, and the message already suggests a better model. See [initial-sea](@manual).

## Try the wrong cure

A tempting shortcut is to silence the error with `regime_check=:off`. The equation runs in a fraction of a second, stays smooth, and conserves volume and energy. Look at the surface behind the starting place, to the left of `90 m`, where a right-going trough should leave the water nearly calm.

[tut_equation-3](@example)

Silencing the check produces a spurious train of waves 3.4 cm high running backwards to the left, seventeen per cent of the starting trough depth, while the real crest behind the trough shrinks to 7 cm instead of 10 cm. Against the matching right-going full-Euler solution, the root-mean-square error is 76 per cent. Doubling the grid or tightening `rtol` cannot repair a single digit of that error: the computer has merely solved the wrong equation accurately.

[A short trough on the left and a high hump on the right beside the matching right-going full-Euler equations. On the trough Korteweg–de Vries sends a spurious train backwards while Whitham–Green–Naghdi follows the water; on the high hump Whitham rises into a breaking spike while Serre with β = 2/15 stays on the water.](@drawing:tut_equation)

The [profile table](@data:tut_equation) gives the plotted elevations divided by the still depth. The third column holds the full Euler profiles. The last column gives Whitham–Green–Naghdi for the trough and improved Serre for the hump.

## Move up the ladder

Keep the default `regime_check=:strict` with no override, and pass four stronger equations to `solve_trough`: [`Whitham`](@ref) for one direction with the exact speed of small waves, [`Boussinesq`](@ref) with `:nwogu` for low waves running both ways, [`SerreGreenNaghdi`](@ref) with `β=2/15`, and [`WhithamGreenNaghdi`](@ref) with every power of the elevation and the exact small-wave speed.

[tut_equation-4](@example)

[The upper row follows the short trough in the Whitham–Green–Naghdi equations. The lower row subtracts that surface from each of the three other predictions. Positive differences mark places where the other model gives a higher surface.](@animation:trough_motion)

All four pass the speed check without a warning. The backward wave drops to the 0.3 cm background level and the crest rises to 10 cm. Against the matching right-going full-Euler reference, the error falls from 76 per cent in `KortewegDeVries` to 10.2 per cent in `Whitham`, 7.8 per cent in `SerreGreenNaghdi` with `β=2/15`, 5.3 per cent in `Boussinesq(box, :nwogu)`, and 4.2 per cent in `WhithamGreenNaghdi`. Even without the full equations on disk, running two models from different rungs shows the gap immediately: `KortewegDeVries` disagrees with `WhithamGreenNaghdi` by 75 per cent, while the improved Serre equations stay within 7 per cent.

## Flip the wave

Since `Whitham` passed the speed check silently and beat `KortewegDeVries` by more than seven to one on the short trough, does it win on every wave? Test a high, wider hump (`a/d = 0.4`, `λ/d ≈ 3.5`, `Ur = 5`, wave `H+` in [Errors of every equation](@data:humps)), evolved for about 9 s (`20 √(d/g)`).

[tut_equation-5](@example)

Here the tables turn completely. The `Whitham` equation keeps the exact linear speed, yet its quadratic nonlinearity triggers the height warning on 48 per cent of the variance; running it anyway sharpens the crest into a breaking spike 1.6 m tall, nearly double the 0.84 m full-Euler height (82 per cent error), in line with finite-time wave breaking in the Whitham equation, see [Hur2017](@cite), p. 412, Theorem 1.1. Meanwhile `SerreGreenNaghdi` with `β=2/15` passes silently and holds a smooth 0.82 m crest, within 5.3 per cent of the matching full-Euler solution.

## Choose for your own wave

Compute `a/d`, `λ/d` and `Ur = aλ²/d³` before picking an equation, and treat a `RegimeValidityError` as a signal to change the model rather than to pass `regime_check=:off`. Across all sixteen test waves in [choice](@manual) and [fig-humps](@manual), start with `SerreGreenNaghdi(box; β=2/15)` as the default workhorse, switch to `WhithamGreenNaghdi(box)` for short troughs or broadband low waves, and use `Boussinesq(box, :nwogu)` when you need many fast runs of low waves (`a/d ⩽ 0.2`). When in doubt, run two models from different families and compare their surfaces, see [which equation suits which wave](trust.md) and [before-publishing](@manual).
