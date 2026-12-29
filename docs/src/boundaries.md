<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Send a wave into a tank and let it leave

A paddle must let a returning wave pass while it sends the next wave in. A layer at the far end must absorb the outgoing packet. Check the two ends separately before measuring reflection. The gauge test below measures how much of the packet returns.

## Check the incoming and outgoing waves

[open_boundaries](@example)

The first pair gives elevation in metres and velocity in metres per second. At the left paddle the incident wave has elevation 0.10 and velocity 0.20. A returning wave adds 0.02 to the elevation and subtracts 0.04 from the velocity. The call `wavemaker_boundary` keeps the outgoing characteristic from the water and sets the incoming one from the paddle.

For depth `d` and gravity `g`, take `Z = √(g/d)` on the left and its negative on the right. The linearised characteristics of [Petcu2013](@cite) give the active absorption rule used here after [Higuera2013](@cite).

```text
incoming   u + Zη = incident velocity + Z × incident elevation
outgoing   u − Zη = interior velocity − Z × interior elevation
```

Give `ActiveWavemaker` an elevation function of time in seconds. The default incident velocity is `Z` times that elevation. Use a two-way model and match the depth and gravity of the tank.

## Choose the far end

The operation `apply_boundary!` accepts elevation, velocity, coordinates, a boundary and a time step. A mesh with `PeriodicBC()` already joins the ends. The operation leaves its samples alone. A wall with `ReflectiveWallBC()` sets normal velocity to zero at each end.

For a simple absorbing beach choose `SpongeLayer` with left and right widths in metres and peak strength in inverse seconds. The call `apply_sponge!` draws each field towards its target. The example starts at unit amplitude. After one second the right edge retains `exp(−1)`.

A crest can travel against the packet that carries its energy. When `c_p × c_g < 0`, the guard in `DispersionPML` adds a full damping rate. The second edge amplitude is then `exp(−2)` at zero shifts. Give `apply_pml!` the phase and group speeds for a single frequency. For a packet the Galerkin solver evolves the layer memory. For the coordinate stretch see [Cohen2012](@cite). The manual gives the characteristic construction of Kazakova (2018) in [boundaries-forcing](@manual).

For a quiet exterior use `TransparentBoundary` as the `bc` of a Galerkin solver on a nonperiodic interval. Match `dispersion` to the model. For the waves of [Serre1953a](@cite) set `dispersion=:sgn` and use `linearized=true` in the solver. The boundary needs the solver state to remember earlier waves, so a call to `apply_boundary!` alone raises an error. Increase `poles` and check the reflection again.

## Measure what comes back

Place a gauge before the layer. Repeat the run with the same mesh spacing and time step in a longer tank. Subtract the two gauge records during the first return from the short tank, before any return from the farther end. Divide the largest absolute difference by the incident peak amplitude. This estimates the reflected amplitude fraction. Check the packet speed first with [bloch-analysis](@manual).

## Drive the water

Galerkin solvers take one boundary condition object in `bc` (such as `ReflectiveWallBC`, `SpongeLayer`, `DispersionPML`, `TransparentBoundary`, or `ActiveWavemaker`) and either a single forcing or a tuple of distinct forcings in `forcing`. The call `effective_gravity` for `FaradayForcing` gives `g(1 + ε cos(Ωt + φ))` after [Chen1997](@cite). Give a relative amplitude, angular frequency in radians per second and phase in radians. The example starts at 5 m/s².

The call `electric_dispersion_shift` for `EHDForcing` gives the full-depth physical reference change in squared angular frequency in s⁻². For a vertical field over conducting water the result is `−(permittivity × field_strength² / density) k² tanh(|k|d)` in SI units. The deep limit is the electric term of [Doak2022](@cite). Inside a discretised long-wave solver (`:wave`, `:sv`, or `:sgn`) the electric pressure enters that model’s shallow-water or dispersive operator rather than the full hyperbolic tangent, so the numerical shift follows that model’s own dispersion law. Check the sign of the total squared frequency.

For a moving bed give `TopographyForcing` the positive still depth `bed` and its time derivative `bed_velocity`. A rising bed reduces the depth. The surface equation therefore gains `−dₜ` by mass conservation as in [Clamond2019](@cite).
