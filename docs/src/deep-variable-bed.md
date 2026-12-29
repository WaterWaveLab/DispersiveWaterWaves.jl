<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# How far below the surface does the motion reach?

A short wave in deep water hardly feels the bed. A current over a shoal can feel even the local slope. The first calculation changes the wavelength in deep water. The second finds two currents over the same bed with the same discharge and head.

[deep_bed](@example)

## Choose a carrier for a narrow wave group

Set `depth=Inf` and supply the carrier `κ` in radians per metre. The model `GeneralizedKleinGordon` of [Dutykh2015](@cite) prescribes an exponential potential. The model `DeepSerreGreenNaghdi` of [Dutykh2017](@cite) prescribes an incompressible velocity profile. For gravity waves with wave number `k` the angular frequencies in radians per second satisfy

```text
gKG       ω² = g(κ² + k²)/(2κ)
dSGN      ω² = 2gκk²/(κ² + k²)
```

At `k = κ` both give `ω² = gκ` and the same group velocity. At `k = 2κ` the ratio of frequencies is 1.25. This comparison probes the error away from the carrier. For `κd ⩾ 1` the default check warns above a relative bandwidth of one quarter and stops above one half.

Give `coefficients(p, η, q)` the elevation in metres and a scalar in square metres per second. For gKG the scalar is the surface potential. For dSGN it is `(φ + v/κ)/2`, where `v` is the vertical velocity at the surface. The inverse used to recover velocity has longitudinal factor `κ²/(κ² + k²)`. A minus sign in the denominator would make it singular at the carrier. See [deep-variational](@manual) for the proof and the correction to [Dutykh2017](@cite) and [Clamond2024](@cite).

At finite depth `ArbitraryDepthVariational` uses the hyperbolic profiles of [Clamond2009](@cite) and [Clamond2016](@cite). For a periodic line of pure gravity waves, `multisymplectic_problem(p)` prepares classical Serre, gKG or dSGN for `PreissmannBox()`. Give one column per node with eight fields for the system of [Chhay2016](@cite) or six for either deep system. The manual gives their order in [deep-variational](@manual).

## Fix a discharge and a head

Give `bathymetry` as depth `d` in metres measured downwards. The bed lies at `z = −d` and the water depth is `H = d + η`. For an upward displacement `b` from a reference depth `d₀` use `d = d₀ − b`. This reverses the sign of the displacement used by `topography`.

The hydrostatic equations `SaintVenant` of [SV1871](@cite) accelerate the flow down the surface slope. The model `ModifiedShallowWater` of [Dutykh2013](@cite) also accounts for the vertical motion of a column following the bed. On a fixed bed the steady invariants are

```text
Q = Hu
E = η + (1 + dₓ²)u²/(2g)
H + A/H² = E + d,    A = (1 + dₓ²)Q²/(2g)
```

Use `msv_steady_flow(p, Q, E; branch=:subcritical)` for the larger wet depth and `:supercritical` for the smaller. Give `Q` in square metres per second and `E` in metres. The two depths in the example occur at the zero crossing of the sinusoidal bed displacement, where its slope has magnitude 0.1. At every node the example checks the discharge and the head.

For nonzero discharge the roots merge at `H = ∛(2A)`. If `E + d` falls below three halves of this critical depth the flow is choked and the call raises `DomainError`. Using the total depth in place of the elevation in the head loses the local bed height. See [variable-bed-multilayer](@manual) for the corrected cubic, characteristic vectors and the check on the bump in [Dutykh2013](@cite) and [Clamond2024](@cite).

## Recover velocities and pressures

Choose `FNWDBaseModel` for fully nonlinear weakly dispersive waves. The default `closure=:sgn` uses the depth average. For a point between bed and surface, `subsurface_velocity(p, w, x, z)` returns the horizontal components followed by the vertical velocity in metres per second. The reconstruction follows [Khakimzyanov2019](@cite), equation (1.54).

Subtract `integrated` and `bottom` from `gH²/2` and `gH` respectively when using `nonhydrostatic_pressure(p, w)`. The values are per unit density. The call `well_posedness_monitor(p, w)` tests the sufficient condition in equation (2.16) of [Khakimzyanov2019](@cite). A negative minimum leaves the question open. For the mean closure, `pressure_solver=false` selects the velocity formulation.

The alternatives in `ModifiedBoussinesq` are `:consistent_peregrine` for the intermediate pressure, `:wnbm` for weak nonlinearity and `:pelinovsky_zheleznyak` for the full mean pressure over a moving bed. To replace the elliptic solve by explicit evolution choose `HyperbolicSGN` with `:favrie` of [Favrie2017](@cite) or `:escalante` of [Escalante2019a](@cite) as the `variant`. The first has a repeated material speed `u`. Resolve the fast branch even when tracking only the slow wave.

## Follow a steep front or a covered channel

Create `grid = AdaptiveMovingGrid(x)` on a line. The call `adapt_grid!(grid, η, d)` keeps the ends fixed and concentrates nodes where the bed or surface is steep. Transfer the fields to the new nodes. The grid construction follows [Khakimzyanov2019](@cite).

Use `MultilayerNonhydrostatic` for the material layers of [Popinet2020](@cite). The last index runs from bed to surface. Use `PressurizedLid` for a hull held at equilibrium as in the pressure formulation of [Bosi2019](@cite). Give its full thickness in metres as `lid` and set it to zero over open water. The draft is the thickness times `density_ratio`.

For a breaking front call `breaking_onset(bm, η, H, u, dx, g)`. Choose `RollerBreaking()` for compressive stress and enstrophy as in [Kazakova2019](@cite), or `EddyViscosityBreaking()` for the slope and rate tests of [Kazolea2018a](@cite) and [Kazolea2024](@cite) with viscosity based on [Kennedy2000](@cite). Supply `age` in seconds since onset. Add the divergence of the returned `flux` to momentum. The `indicator` records the chosen trigger. See [variable-bed-multilayer](@manual) for the thresholds and the enstrophy source.
