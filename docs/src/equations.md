<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Equations and symbols

See the three forms that the sixteen equations take, in which units, and the speed that each of them gives to small waves.

## Three forms

The bed is `z = −d`, the surface `z = η(x, t)` and the whole depth `H = d + η`. A long low wave has the speed `c₀ = √(gd)`. A subscript `x` or `t` is a derivative.

*One direction.* The elevation is the only unknown.

```text
η_t + (C η + M f(η))_x = 0,               f(η) = 3c₀ η²/(4d) for low waves
```

Here `C` gives each wave the speed of a small wave of its length, covering the models of [Korteweg1895](@cite), [Benjamin1972a](@cite), [Kawahara1972](@cite) (with surface-tension coefficients from [Dinvay2017](@cite), p. 1126, Eq. (1.4)) and [Whitham1967a](@cite). The factor `M` is one except in the equation of [Benjamin1972a](@cite). With `nonlinearity=:full` the speed `c₀ + f′(η)` is that of the shallow water equations ([Whitham1974](@cite), p. 456).

*Products of two fields.* A second unknown `q` is the velocity at some level, or the slope of the surface potential, unifying the four-parameter Boussinesq family of [Bona2002](@cite) and the bidirectional Whitham systems of [Dinvay2018](@cite).

```text
η_t + (A q + B(η q))_x = 0
q_t + (C η + D(q²/2))_x = 0
```

*Every power of the elevation.* Here `u` is the horizontal velocity averaged over the depth.

```text
H q = H u − γ F(H³ F u_x)_x
η_t + (H u)_x = 0
q_t + (q u + g η − u²/2 − (3γ/2) H² (F u_x)² − (β/2) g (H² H_xx + H H_x²))_x = 0
```

The equations of Serre, Green and Naghdi have `F = 1` and `γ = 1/3 + β/2`. For `β = 0` they are those of [Serre1953a](@cite), p. 860, [Su1969](@cite), p. 536, and [Green1976](@cite), p. 244, and with `β > 0` those of [Clamond2015c](@cite), pp. 249 to 250; choosing `γ = ε` and `β = 2ε` gives the regularised Saint-Venant system of [Clamond2018](@cite), p. 240, while the full-dispersion operator `F` yields the Whitham–Green–Naghdi system of [Duchene2017](@cite), pp. 1059 to 1060. They follow from Hamilton's principle for columns of water that move with one horizontal velocity, see [principle](@manual). The manual derives every other equation from these or from the full water-wave equations ([Zakharov1968](@cite); [Craig1993](@cite); [Lannes2013](@cite)), see [ladder](@manual). The [models](models.md) name the source of each.

[waves](@notation)

## The speed of small waves

Write `x = kd` for the wavenumber times the depth and `τ = σ/(ρgd²)` for the surface tension `σ`. A small wave travels at the speed `c₀` times the entry of this table.

| Equation | Speed over `c₀` |
|:---|:---|
| The full equations | `√((1 + τx²) tanh(x)/x)` |
| `KortewegDeVries` | `1 − (1 − 3τ)x²/6` |
| `BenjaminBonaMahony` | `1/(1 + (1 − 3τ)x²/6)` |
| `Kawahara` | `1 − (1 − 3τ)x²/6 + (19/360 − τ/12 − τ²/8)x⁴` |
| `Whitham`, `WhithamBoussinesq`, `WhithamGreenNaghdi` | as in the full equations |
| `Boussinesq(box, (a, b, c, d′))` | `√((1 − ax²)(1 − (c − τ)x²)/((1 + bx²)(1 + d′x²)))` |
| `SerreGreenNaghdi(box; β)` | `√((1 + βx²/2 + τx²)/(1 + γx²))` |
| `RegularisedSaintVenant(box; ε)` | `√((1 + εx² + τx²)/(1 + εx²))` |

The program makes four of them, starts a solitary wave 0.3 m high over one metre of water in each, and prints its speed. The last column is the error of the speed of a small wave with `kd = 3`.

[ladder](@example)

[The speed of small waves in the equations of the library, divided by that of the full equations.](@drawing:ladder)

## Choose β

For the equations of Serre and `x > 1` the solver evaluates the ratio as `(x⁻² + β/2)/(x⁻² + γ)` to avoid squaring a large number. For `β = 2/15` the speed agrees with the full one through `(kd)⁴`. The program compares the speeds for a wave four depths long and prints the errors in per cent for `β = 0` and `β = 2/15`.

[speed](@example)

[The speed of small waves and its error. The hydrostatic speed is √(gd).](@drawing:speed)

The error stays below one per cent up to the value [kd_classical](@number) of `kd` for `β = 0` and up to [kd_improved](@number) for `β = 2/15`. A negative `β` is refused, since some waves would grow in still water. See [trust](trust.md) for the choice in higher waves.

## Surface tension

Give any equation `surface_tension=σ` in N/m and its box the density in kg/m³. It matters where `τ(kd)²` is not small against one, which means waves of a few centimetres. In a layer so thin that `τ > 1/3` long waves run slower than somewhat shorter ones, and the solitary waves are troughs, as predicted by [Korteweg1895](@cite), p. 429, and observed on a thin layer of mercury by [Falcon2002](@cite). See [tension](@manual).
