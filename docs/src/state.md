<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Give a shape of your own

Turn any elevation and velocity into a state, advance it and read the surface, the velocity and the four integrals that stay constant.

## From functions to a state

Give [`coefficients`](@ref) the elevation `η` and the velocity `u` averaged over the depth. Each may be a function of `x`, a number or a vector of values on [`surface_nodes`](@ref).

[own](@example)

A heap of water starts from rest and runs apart in both directions. The volume stays the same, and the energy to one part in a million.

## What the state holds

The state is a named tuple `(; η, q)`, or `(; η)` in an equation for one direction, of Fourier spectral coefficients ([Gottlieb1977](@cite); [Shen2011](@cite), Chapter 2) computed with FFTW ([Frigo2005](@cite)) for the wavenumbers `0, 2π/L, 4π/L, …`. They are the first `(n + 1) ÷ 2` numbers of `fft(field)/n`, and the very first is the mean. The variable `q` takes the place of the velocity in the equations, see [the equations](equations.md). Read the surface with [`surface_elevation`](@ref) and the velocity with [`velocity`](@ref), on the nodes or at any place. The call `surface_elevation(p, w, 12.3)` is what a gauge at `x = 12.3` shows.

[`conserved_quantities`](@ref) returns the volume `∫ H dx` of all the water, the momentum, the circulation and the energy per metre of crest, matching the exact invariants of [Serre1953a](@cite) and [Clamond2015c](@cite) in the fully nonlinear models. Momentum and energy contain the density of the box, which is one by default.

## How can we test a return?

For waves in both directions without damping and noise, [`reverse_flow!`](@ref) changes the sign of q. At fixed elevation this reverses the velocity too. Run, reverse, run for the same duration and reverse again. For the solitary wave in [integrals](@manual) the largest nodal changes were [returnLevel](@number) m and [returnFlow](@number) m/s. Check the distance travelled as well. In an equation for one direction give [`evolve!`](@ref) a negative duration instead.

## A state for one direction

In the equations [`KortewegDeVries`](@ref) ([Korteweg1895](@cite)), [`BenjaminBonaMahony`](@ref) ([Benjamin1972a](@cite)), [`Kawahara`](@ref) ([Kawahara1972](@cite)) and [`Whitham`](@ref) ([Whitham1967a](@cite)) the elevation alone decides the motion. Write `w = coefficients(p, η)`. The call `velocity(p, w)` then returns the velocity that carries this wave, from the conservation of water. An elevation that moves both ways, such as a heap that starts from rest, needs one of the other equations.

## Units, precision and arrays

Lengths and times have the units of `depth` and `gravity`. With `depth=1, gravity=9.81` they are metres and seconds. With `depth=1` alone gravity is one, lengths are in depths and times in `√(d/g)`.

Scale both u and q by `√(gd)`. Substitution leaves common factors `√(gd)` in the mass equation, `d√(gd)` in the velocity relation and g in the q equation. Divide them out to use `g = d = 1` without damping or noise.

The widest number type among the numbers of the box sets the precision. For single precision write each decimal with `f0`, as in `PeriodicBoxDomain(80f0, 512; depth=1, gravity=9.81f0)`. For `BigFloat` or `Double64` load GenericFFT first. States may live on another array type. They travel to the host and back at each evaluation, so that a graphics card gains nothing here.
