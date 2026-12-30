<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which spatial discretisation fits my basin?

A crest leaves a gauge at 15 in a flume of length 20. After it hits the right wall, which gauge should see it next, the one at 17 or the one at 3? On a beach you face a different question. Can you trust a moving shoreline if the same grid puts a still lake in motion?

Allow ten minutes. [Install the library](index.md) and start Julia with `julia --project=@longwaves --threads=1 -O0 -g0`. Paste the five parts in order in one session with DispersiveWaterWaves, WaterWaveBase and WaveTimeSteppers. Use the reference depth as the unit of length and the time a long wave takes to cross that depth as the unit of time. Gravity and the reference depth then both equal one. See [tutorial-discretizations](@manual).

## Bet on four cells per wavelength

Aim for less than one per cent error in crest speed. Over a journey of 100 cells, a one per cent speed error puts a crest one cell out of place. A wave advances in phase by `θ = k Δx` radians per cell, so `θ = π/4` and `π/2` mean eight and four cells per wavelength. Which grids would you trust at four cells?

The [Bloch comparison](discretizations.md) takes the linear waves of [Serre1953a](@cite), with still depth `d` equal to the cell width `Δx`. Each row gives the absolute error `|cₕ/c − 1|` before time stepping. A cell spans one interval for differences or one element for Galerkin methods. Four cubic elements store twelve independent values per field with continuous traces (CG) and sixteen with separate traces (DG). Equal cell widths thus cost different amounts of storage.

[tut_discretizations-1](@example)

Fourier differentiation is exact on this band. At four cells the sixth-order compact formula of [Lele1992](@cite) misses by 0.854 per cent, while both cubic Galerkin methods stay orders of magnitude closer. The fourth-order summation-by-parts stencil (SBP) misses by 9.20 per cent and finite volumes with smooth CWENO weights miss by 14.2 per cent. At eight cells SBP passes the one-per-cent mark at 0.980 per cent while CWENO stands at 1.15 per cent. These are two wavelengths on the same grid. To refine a fixed wave, change `kd_grid` as well as `θ`.

The smooth CWENO reconstruction of [Kurganov2000a](@cite) couples upwinded interface fluxes with the discrete elliptic Serre–Green–Naghdi operator, adding both numerical damping and extra phase lag relative to centred SBP. Near a front the weights change. For elements, `compare_bloch_dispersion` selects the mode closest to the sampled wave. The selected branch can switch, as the left inset shows. See [LeRoux2020](@cite) and [Ainsworth2004](@cite).

[The left inset enlarges the speed ratios near one for Fourier and both cubic methods. The right panel compares the dam release at time 0.5 with the exact profile of Ritter. Both numerical depths stay nonnegative but fall short in the thin layer near the tip.](@drawing:tut_discretizations)

The [phase ratios and water depths](@data:tut_discretizations) give the two panels side by side. The first seven columns use `theta` in radians. The last four use the cell centre `x`.

## Put the wall back

Launch a small rightward pulse in the coupled BBM system of [Bona2002](@cite), equation (1.13). Use `ChebyshevUltraspherical` with zero wall velocity at both ends. For a periodic comparison, expand the same pulse into its 25 Fourier modes and advance each at the linear speed `1/(1 + k²/6)`. The binomial coefficients come from expanding the 24th power of the cosine. The flume solver projects the initial data onto its wall conditions.

First check the scaling of [Olver2013](@cite) on the reference interval `[−1, 1]`. The test estimates the condition number in the Euclidean norm for Neumann data, `H = 1 + x²/8` and `γ = 1/3`. The last few lines try a uniform wall grid for the model of [Svard2025a](@cite) with the split of [Lampert2025a](@cite). The time step uses [Lawson1967](@cite) and [Dormand1980](@cite), with energy relaxation in the SBP test as in [Ranocha2021](@cite).

[tut_discretizations-2](@example)

[At time nine the reflected BBM pulse has its highest sample near 17. Joining the ends puts the crest of the linear comparison near 3. Both profiles use the same sampling points.](@drawing:wall_or_ring)

The reference condition numbers are 7.17 and 7.23 for 32 and 64 modes. The bound depends on the depth and end conditions. At time 9 the flume crest is at the node 17.07, moving left. The periodic crest has reappeared at 2.74, moving right. Only the wall returns the pulse to the gauge at 17. The separate SBP check keeps relative energy drift below `4 × 10⁻¹⁵` over ten relaxed steps. Energy alone cannot tell you which end the crest reached.

Keep the pulse and both walls. Now solve the classical Serre equations on six grids. The Fourier run uses 97 points on the doubled interval. The Chebyshev ultraspherical method and compact finite differences (FD) each use 49 points. Finite volumes (FV) use 48 cells and each Galerkin method uses 16 cubic elements. All six use the three stages of [Shu1988a](@cite) with a maximum step of 0.025.

[The peak readings range from 1.79 to 1.91 times the initial pulse height. The grey lines mark zero for each row and lie 2.7 pulse heights apart. Steps show cell averages and symbols mark selected samples.](@animation:six_grids)

## Try to move a still lake

With the bed at `−d`, the wet surface stays at `η = 0` and the water depth is `H = max(d, 0)`. The depth drops from 1 to 0.5 at the step, and twenty cells on the island are dry. Just upstream, take centred differences of the pressure `H²/2` and bed elevation separately. Try one step with `Δt/Δx = 0.2`. Do the forces cancel?

[tut_discretizations-3](@example)

One such update gives a false velocity of `−0.0125`. The hydrostatic reconstruction of [Audusse2004](@cite) cuts both columns at the higher bed. The pressure and bed force then balance. The largest depth and discharge errors stay below `10⁻¹⁴`. Near dryness the solver regularises velocity as in [Kurganov2007](@cite) and limits outflow to the water available as in [Bollermann2013](@cite).

## Release the water onto dry ground

Remove a dam at `x = 0`. A unit depth of water at rest fills the left side. Start with a flat, dry bed on the right. The dry case of Ritter is given in [Delestre2013b](@cite), page 289. Water already on the right leads to the different problem of [Stoker1958b](@cite), section 10.8.

The invariant in [Whitham1974](@cite), pages 457 to 458, equations (13.82) to (13.84), gives `H = clamp((2 − x/t)/3, 0, 1)²`. Expect depth `4/9` at the dam and front speed `2√(gH₀) = 2`. Pair linear MUSCL with HLL and quadratic CWENO of [Levy2000](@cite) with HLLC. The contact correction in HLLC affects transverse momentum, so the fluxes agree in one dimension. See [Toro2024](@cite) for the fluxes and [Shu1988a](@cite) for the three stages of `SSPRK33`.

[tut_discretizations-4](@example)

At time 0.5 the two cells straddling the dam give mean depths 0.4489 and 0.4486. Both runs have `H ⩾ 0` and mass errors below `10⁻¹³`. In both cases the sum of absolute depth errors times the cell width is below 0.006.

The right edge of the last cell deeper than `10⁻⁹` gives mean front speeds 1.995 and 1.98. Raise the cutoff to `10⁻⁶` and both reaches shrink to 0.9525, against the exact tip at 1. A good front speed can hide a depth error near the tip. At `x = 0.82875` the exact depth is 0.0130 to three significant figures. The two computed values are only 0.00153 and 0.00121.

Now raise the bed by one unit in five to the right of the dam. The CWENO front reaches 0.795 horizontally at the lower cutoff. The flat-bed formula no longer applies. Refine the cells and vary the cutoff before using a predicted inundation distance.

## Choose for your own basin

Carry `sin(x)` around a periodic interval of length `2π` with the linearised equation of [Benjamin1972a](@cite). The speed is `6/7`. Compare the largest nodal error at time 0.1 for continuous elements, discontinuous spectral elements (`:dgsem`) and the hybrid method (`:hdg`). For dispersive waves, see the continuous formulation of [Mitsotakis2017c](@cite) and the hybrid traces of [Samii2018](@cite).

[tut_discretizations-5](@example)

Each doubling cuts all three errors by more than ten. At 32 elements CG gives `9.83 × 10⁻⁹`, DGSEM `3.56 × 10⁻⁷` and HDG `1.02 × 10⁻⁷`. This measures a smooth wave. A positivity limiter such as that of [Xing2010](@cite) addresses a separate problem.

Choose `FourierSpectral` for smooth periodic seas. For a smooth walled flume use `ChebyshevUltraspherical`, or `SBPSATFD` when you need uniform spacing. Choose `ContinuousGalerkin` or `DiscontinuousGalerkin` for high-order dispersive waves on a bounded interval or over a varying, submerged bed. Use `FiniteVolume` for wetting and drying, steps and breaking bores. Check still water first.
