<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Damping and a random wind

Let waves lose energy at a rate you choose, drive them with random gusts, and compare the mean surface with the formula for small waves.

## A sea driven by gusts

[random](@example)

The call `Xoshiro(1)` starts a random number generator with seed one. The result is the root mean square elevation in metres, averaged over 300 s. The formula below gives 0.0514 m.

Give `damping`, a rate per second for every field, and `noise`, the strength `s` of a random pressure divided by the density in m²/(s√s). Each may be a number, a function of the wavenumber `k > 0` or a vector. The mean level is neither damped nor driven. Noise needs equal steps, `step = h`. Pass a generator `rng` to repeat a run on the same Julia version. A damped wave can be followed forward only.

The negative pressure gradient multiplies a mode by `−ik`. The quarter turn `−i` leaves a circular complex Gaussian increment unchanged in law, so the noise amplitude in the equation for q is `ks`. An equation for one direction has no q. There the gusts push the elevation with the strength `ks|C|/(2g(1 + τ(kd)²))`, the part of the force that goes into waves to the right. The negative modes are the conjugates of the positive ones.

## The formula

By Itô's calculus for linear damped modes forced by white noise (see [Gardiner2004](@cite), pp. 96 to 98 and 106 to 107), a small damped wave of wavenumber `k` and frequency `ω`, given by [`frequency`](@ref), settles to the mean square coefficient

```text
both directions:  ⟨|η̂_k|²⟩ = s² ω⁴ / (4ν G² (ν² + ω²)),   G = g(1 + β(kd)²/2 + τ(kd)²)
one direction:    ⟨|η̂_k|²⟩ = s² ω² / (8ν g² (1 + τ(kd)²)²)
```

Here `ν > 0` is the damping rate and `s` the noise at this wavenumber. Take the `β` of the equations of [Serre1953a](@cite) and [Clamond2015c](@cite), `2ε` in the regularised equations of [Clamond2018](@cite) and zero in all others. With weak damping one direction gets half of the variance of two. The mean square elevation is twice the sum over all `k > 0` when the mean level is zero and every wave is damped. Without damping the gusts feed the waves for ever. The proofs are in [losses](@manual) for the equations of Serre and in [gusts](@manual) for all others.

Higher waves exchange energy, and the formula no longer holds. Then halve the step and lengthen the average until your number stays. The state differs from run to run, its averages should not.
