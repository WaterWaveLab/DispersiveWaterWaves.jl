<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Beyond one-dimensional shallow periodic waves

Would you trust a model that gets the crest height right but puts the wave in the wrong place? Test a short wave group, an oblique crest, a current over a submerged bump and a pulse in an open flume. Each time, predict one measurement before you run the calculation.

Allow ten minutes. [Install the library](index.md) and start `julia --project=@longwaves --threads=1 -O0 -g0`. Paste the five parts in order in one session. Use metres and seconds throughout. Set gravity to `1 m/s²` and the reference depth to `1 m`. See [tutorial-2d-deep-whitham](@manual) for the calculations.

## Bet on a range of wavelengths

Suppose you can tolerate a five per cent error in phase speed. For wavenumber `k = 2π/λ` and depth `d`, the exact gravity-wave frequency is `ω = √(g k tanh(kd))`. Long waves travel at nearly `√(gd)`. In deep water the speed approaches `√(g/k)`. At `kd = 8` that is only 35 per cent of the long-wave speed. How far can the improved Serre equations follow this drop?

Use the correction of [Clamond2015c](@cite), equations (53) and (54). Compare the vertical expansion of [Duchene2021](@cite) in `IsobeKakinuma`, the mid-depth approximation of [Fuhrman2009](@cite) in `MadsenBinghamLiu` and four layers in `MultilayerNonhydrostatic` after [Popinet2020](@cite). Hold the carrier at `κ = 6 rad/m` in both `ArbitraryDepthVariational` (ADV) with the profiles of [Clamond2009](@cite) and `DeepSerreGreenNaghdi` with `depth=Inf`.

[tut_2d_deep_whitham-1](@example)

Read each entry as a signed percentage of the exact finite-depth speed. The Serre error grows from 2.404 per cent at `kd = 3` to 5.729 at 4 and 25.86 at 8. The largest absolute four-layer error is 0.1762 per cent on the sampled band. At `kd = 8` the errors of IK and MBL are 2.666 and `−5.682 × 10⁻⁵` per cent.

The deep model misses by 40.15 per cent at `kd = 0.5`, yet matches the exact deep-water frequency `√(gκ)` at its carrier. The remaining 0.0006144 per cent there measures the effect of finite depth. At `kd = 8` it runs 2.02 per cent slow. Choose it for a narrow group near the carrier and check the edges of the band.

The Fourier inverse after equation (4.7) in [Dutykh2017](@cite) and on page 103 of [Clamond2024](@cite) needs a sign correction. The Sherman–Morrison formula gives `D̂ = I − (k ⊗ k)/(κ² + |k|²)`. Along the wavevector it halves the doubled gradient at the carrier, so `q = sin(6x)` must give `u(0) = 6 m/s`. The printed sign would give a pole. See [deep-variational](@manual).

## Follow the crest across the tank

For a long wave with weak transverse variation choose `KadomtsevPetviashvili`. Tilt the line wave of [Klein2007](@cite), equation (2.6) in the preprint, to `tan θ = 1/4` in KP-II. A box of 64 by 256 m makes `x + y/4` advance by one period across either side. For a height `a = 1/8 m` predict the speed normal to the crest as `√(gd) cos θ (1 + a/(2d) + tan²θ/2) = 35/(8√17) m/s`.

[Read the initial crest from left to right across the full periodic box. For every 4 m of transverse distance the crest lies 1 m farther back along the tank. Opposite edges join.](@drawing:crest_angle)

[tut_2d_deep_whitham-2](@example)

[Extending the KP-II run to 24 s shows the crest crossing a 64 m square. At the middle of each panel, where y = 192 m, the crest advances from x = 16 m to 42.25 m. The shorter distance along the normal is 25.47 m.](@animation:oblique_travel)

The phase of the first oblique Fourier mode gives 1.06109336 m of normal travel in one second. The largest difference from the translated profile is `2.33 × 10⁻⁹ m`. Volume is unchanged and relative energy drift stays below 32 machine epsilons. Conservation alone would miss a phase error. See [community-models](@manual).

## Check the head over a bump

Take the supercritical current in Table 1 of [Dutykh2013](@cite). A bump 0.5 m high and 2.5 m in half-length leaves 0.5 m of still water over its summit. The upstream velocity is 2 m/s, so the Froude number is two and the discharge per unit width is `Q = 2 m²/s`. Measure elevation `η` upwards and bed depth `d` downwards. In `ModifiedShallowWater` (MSV) the wet depth is `H = d + η` and the vertical velocity is `v = −u dₓ`.

Keep the head `E = η + (u² + v²)/(2g) = 2 m`. The cubic in equation (2.24) of that paper and equation (4.87) of [Clamond2024](@cite) replaces `d(x)/d₀` by one. To reproduce it with `datum=:depth`, give the upstream depth head `E + d₀ = 3 m`. For the classical equations of [SV1871](@cite), drop the vertical velocity but retain the local depth.

[tut_2d_deep_whitham-3](@example)

The summit is horizontal. Both physical balances give `η = (√17 − 1)/4 = 0.780776 m` to six decimals, yet MSV rises up to 0.079428 m above Saint-Venant on the flanks. The printed crest of 0.50 m gives `H = 1 m` and `u = 2 m/s`, hence a head of 2.50 m. With the slopes returned by `msv_steady_flow`, the surface-head error stays below `10⁻¹⁴ m`. See [variable-bed-multilayer](@manual).

[The left panel shows the magnitude of the relative phase-speed error against finite-depth gravity waves. Values below one millionth of a per cent sit on the bottom line. On the right the two surface-head profiles agree at the summit and separate on the slopes. The printed cubic misses the crest by 28 cm.](@drawing:tut_2d_deep_whitham)

[Download the measurements](@data:tut_2d_deep_whitham). The first seven columns give `kd` and six signed fractional errors in script order. The last four give position and the three elevations in metres on a separate grid.

## Decide whether to solve for pressure

Start `FNWDBaseModel` with a level surface and depth-mean velocity `0.1 sin(x) m/s`. At `x = 0` over `d = 1 + 0.1 cos(x)`, the water spreads horizontally. Halfway up the column, expect a downward velocity of `0.55 × 0.1 = 0.055 m/s`. Use the reconstruction and pressure test of [Khakimzyanov2019](@cite), equations (1.54) and (2.16).

[tut_2d_deep_whitham-4](@example)

The velocity at `x = 0` and `z = −0.55 m` is `(0, −0.055) m/s` to three decimals. Subtract the bottom correction `−0.00835452 m²/s²` from `gH` and the integrated correction `−0.00612665 m³/s²` from `gH²/2`. Both pressures per unit density exceed their hydrostatic values.

Changing only the bed to `d = 1 + 0.3 cos(4x)` takes the monitor minimum from `0.354996` to `−0.482476 m⁻³`. Stop before integration. The pressure solve raises `DomainError` because a sufficient condition fails. A negative minimum alone cannot establish instability. Check the measured curvature and its resolution before considering the velocity formulation with `pressure_solver=false`.

## Measure what comes back

Send a 4 cm pulse down an 8 m flume. The active paddle of [Higuera2013](@cite) motivates the boundary treatment. The linear characteristics of [Petcu2013](@cite) let `ActiveWavemaker` prescribe the incoming pulse and pass the returning wave out. At unit speed the two travelling amplitudes move one 0.25 m cell per step. A gauge 2 m from the paddle sees the peak at 3 s. Predict the echo time after reflection at the far wall.

[tut_2d_deep_whitham-5](@example)

The peak returns at 15 s. A bare wall returns the full amplitude. A quadratic `SpongeLayer` in the last 2 m damps both amplitudes equally and reduces the ratio to 0.133237. The flume empties through the paddle.

Test a perfectly matched layer (PML) separately at one frequency. For the coordinate stretch see [Cohen2012](@cite). Supply phase and group velocities to `apply_pml!`. With `c_p = 0.25 m/s` and `c_g = −0.125 m/s`, phase and energy travel in opposite directions. The guard in `DispersionPML` detects `c_p c_g < 0` and adds damping to counter backward-wave growth. At zero frequency shifts the edge amplitude after one second falls from 0.367879 to 0.135335. This test gives no reflection bound for a packet. In a separate check, `FaradayForcing` after [Chen1997](@cite) changes `effective_gravity` from 1.2 to 0.8 m/s² in one second. See [boundaries-forcing](@manual).

**Choose for your run.** Check the full wavenumber band before choosing a deep-water carrier or vertical layers. For an oblique wave measure phase along the normal. On an uneven bed check the head and pressure condition. In an open flume measure the echo and check the signs of both speeds before trusting the layer.
