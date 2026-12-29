<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose points and time steps

Make the error of the computation smaller than you need and see that it is. Two choices matter, the number of points and the tolerance of the time steps.

## Points

[grid](@example)

The largest error of the surface falls from four parts in ten thousand of the depth to one in ten thousand million when the points move from 0.74 to 0.19 depths apart. High waves with `β = 2/15` have sharp crests and need the most.

[Largest error on the points after a solitary wave has travelled over 10√(d/a) depths, divided by its height. It ends at the rounding errors.](@drawing:grid)

Without an exact wave look at the shortest waves of the result.

```text
maximum(abs, w.η[end-4:end]) / maximum(abs, w.η[2:end])
```

The five heights over depth were 0.1, 0.3, 0.5, 0.8 and 1.2. For smooth periodic profiles Fourier spectral errors decay faster than any power of the mode count ([Shen2011](@cite), pp. 34 to 36, Theorems 2.1 to 2.3). For relative errors above 10⁻¹² the classical error was between 0.1 and 1.11 times this ratio. The improved one reached 3.4 times the ratio through 0.8 and nearly 13 times at 1.2. These are empirical comparisons. When it is not small, use more points. See [points](@manual).

A crest rarely stands on a point. The highest value on the grid is then too low, by up to `|η_xx| Δx²/8`. The sum of waves is as good between the points as on them, so ask for closer places.

```text
maximum(surface_elevation(p, w, range(0, 60; length=10_001)))
```

The samples of a run are also only as close as `saveat` makes them.

For `z = exp(2πix/L)` evaluate `2 Re(Σ η̂ⱼ zʲ) − η̂₀` by multiplying and adding from the highest index down. Use the same rule for velocity. For a classical solitary wave of height 0.5 on a period of 60 the crest lies halfway between adjacent nodes. The 64 nodes miss it by [miss](@number), against [bound](@number) from curvature. At the crest the interpolant gives [gauge](@number).

## Check the velocity

Take depth `H = 1 + cos(x)/2` and velocity `sin(x)`. The classical equation gives `12q = 17 sin(x) + 5 sin(2x) + sin(3x)`. In `w.q[2:4]` set modes 1, 2 and 3 after the mean. A sine contributes `−i/2` at its positive frequency, hence the denominator 24. Compare the velocity with the sine.

[search](@example)

## Why are there two velocity searches?

For `N = floor((n−1)/2)` pad to at least `rN+1` points, where `r` factors stand in the longest product, eliminating aliasing errors and keeping Galerkin conservation ([Gottlieb1977](@cite), pp. 17 and 117 to 118). Low waves with products of two fields need `r = 3`, the option `:cubic` needs four and the equations of Serre five. A multiple of the grid size would give a false mean. Use the smallest suitable product of powers of 2, 3 and 5 in single or double precision via FFTW ([Frigo2005](@cite)), otherwise a power of two with conjugates filled in.

The equations with every power of the elevation search for the velocity using preconditioned conjugate gradients ([Hestenes1952](@cite), p. 411, Eqs. (3:1); convergence bound in [Trefethen1997](@cite), p. 299, Theorem 38.5). With Π retaining the modes through N, write `Wv = Π(Hv)` and `Av = Π(Hv − γ(H³vₓ)ₓ)`. Solve `Au = Wq` to read the velocity and `Wq = Au` to set it. The mean product is `2 Re Σ conj(v̂ⱼ) ŵⱼ − v̂₀ ŵ₀` over nonnegative modes. For either solve scale the right side by a power of two so its largest real or imaginary component lies in modulus between one and two. Restore the scale on return. Stop if the residual norm measured with the approximate inverse falls to `eps(T)/4` of its starting value. The cap is four times the precision in bits.

For A use periodic second-order finite differences as a spectral preconditioner (see [velocity-search](@manual)). Put `h = L/M`, `lⱼ = γ(Hⱼ³ + Hⱼ₊₁³)/(2h²)`. The row is `Hⱼvⱼ + lⱼ(vⱼ−vⱼ₊₁) + lⱼ₋₁(vⱼ−vⱼ₋₁)`. Eliminate the first M−1 variables by a tridiagonal solve and substitute in the last row. The denominator is at least the last depth. See [ring](@manual) for the elimination and a residual of [ringError](@number).

For W divide the residual by H on the fine grid and project back. With depth ratio R the eigenvalues then lie from one to `(R+1)²/(4R)` by the inequality of [Kantorovich1948](@cite), pp. 142 to 143, Lemma. See [mass-bound](@manual).

[inverse](@table)

For solitary waves on 257 points at `β = 2/15` compare the bound and its convergence factor, passes with and without division and maximum error on recovering the velocity.

## Time steps

Put `Cq = d/(1+γ(kd)²)` and `Cη = g(1+β(kd)²/2)`. In the pair (η,q) the free part has diagonal entries −ν and off-diagonal entries `−ik Cq` and `−ik Cη`. Subtract `Cq q̂` from the mass flux and `Cη η̂` from the second flux. In that remainder replace `H² Hₓₓ` by `(H−d)(H+d) Hₓₓ` and omit gη. The pair advances the transformed force in the frame of the free waves.

For a new adaptive run `rtol` defaults to one millionth. Put `ω₀ = √(g/d)` and A equal to the maximum of `|η̂|` and `|q̂|/ω₀` over positive modes. The default absolute tolerances are `a = max(rtol A/100, eps(T)d)` and `ω₀ a`. See [steps](@manual).

[drift](@table)

The table belongs to two waves half a metre high that meet over one metre of water within 10 s, with `β = 2/15`. Its last columns are the relative change of the energy and the largest error of the surface in depths. Both have about the same size here. For equal steps give `step` instead. Keep samples with `saveat`, a range or a list of times.

## Which method?

The methods were compared on ten waves of the equations of Serre. At an error of one millionth `LawsonDP54()` (combining the integrating factor of [Lawson1967](@cite), p. 374, Eq. (3.3), with the embedded pair of [Dormand1980](@cite), p. 23, Table 2) took the fewest calls or tied to the nearest call on eight of ten waves. For the long sea `LawsonVerner(8)` ([Verner1978](@cite), p. 788, Table 7) used [longCalls](@number) calls. For the damped sea `GeneralizedLawson(LawsonDP54(), 1)` ([Krogstad2005](@cite), p. 81, Eqs. (58) and (59)) used [dampedCalls](@number). At one part in a thousand million try `method=LawsonVerner(8)` after `using WaveTimeSteppers`. Damping excludes the backward stages, marked by a dash.

[methods](@table)

The first four counts target a final error of 10⁻⁶ of the largest initial elevation in modulus (for the flat-bed periodic solvers; adaptive error control scales against each model’s stored state fields). The fourth count appears only for a cheaper alternative to Lawson. The last two target 10⁻⁹. Unsplit applies the same pair as Lawson to the entire right hand side without the exponential. The counts use logarithmic interpolation. See [method-choice](@manual).
