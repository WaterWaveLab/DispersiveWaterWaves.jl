<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on the height of a wall

Decide whether a wave runs over a harbour wall. Five equations will tell you that it does not, and all five are wrong.

A solitary wave 1.6 m high comes over 4 m of still water and meets a vertical wall. The top of the wall stands 3.65 m above still water. Is it high enough?

Allow ten minutes. [Install the library](index.md) and start a fresh session with `julia --project=@longwaves`. Paste the five parts in order into this one session. They use DispersiveWaterWaves and WaterWaveBase alone. Lengths are in metres and times in seconds.

## Bet by hand

Very low waves pass through one another unchanged. A wall acts like the mirror image of the wave, which comes from the other side at the same moment. At the wall the two heights add.

[tut_wall-1](@example)

[The wave starts 80 m from the wall. The drawing shows the physical half of the 320 m periodic box with the vertical scale enlarged. The other half holds the reflected image.](@drawing:harbour_section)

By this rule 45 cm of the wall stay dry. But a wave of 40 per cent of the depth is not very low. Write down how high you expect the water, and go on.

## Compute the climb

[`solitary_wave`](@ref) returns a wave of permanent form and its speed. The crest starts 80 m from the left end. [`between_walls`](@ref) adds the mirror image and so puts a wall in the middle of the box, at 160 m. The run gives the wave time to reach the wall and to come back. The last line of the function reads the level at the wall at 1601 moments.

[tut_wall-2](@example)

[The Serre wave climbs the wall, reaches its highest level at 11.06 s and returns to the left. The dashed line gives the height to test for overtopping.](@animation:wall_return)

The water climbs 38 cm higher than the bet and stays 7 cm below the top. Would you stop here?

[The wall gauge in the Serre calculation gives 1601 readings. Even the highest reading falls 6.7 cm short of the wall top. Can the choice of equation change the answer?](@drawing:wall_gauge)

## Ask for a second opinion

A careful person asks other equations. Alongside the classical system of [Serre1953a](@cite), take its dispersion-improved form ([Clamond2015c](@cite)), the full-dispersion system of [Duchene2017](@cite), the Boussinesq system of [Peregrine1966](@cite) for low waves and the Whitham–Boussinesq system of [Dinvay2018](@cite). Before each run [`evolve!`](@ref) checks that the equation gives the small waves in your sea a sound speed. It would stop with a `RegimeValidityError`. It stays silent.

[tut_wall-3](@example)

All five say that the wall holds. It does not. In the full equations of an ideal fluid this wave climbs 0.9237 depths, see [Cooker1997](@cite), p. 152, table 2. The water runs over the top.

What was the mistake? We took agreement for a proof. All five equations drop terms of the same order, and at a wall all of them lose height. The answers lie 18 cm apart, and the truth lies outside. The check was silent because it judges speeds and not climbs.

[The band shows the climb predicted by five models divided by twice the incident height. The diamonds give full Euler calculations. At a height of 0.4 depths the Euler climb exceeds the wall top.](@drawing:tut_wall)

## Find the missing part

For low waves the climb is a series in the height `a` of the wave over the depth `d`,

```text
η_max = 2a + a²/(2d) + c₃ a³/d² + …
```

All equations of the library and the water itself share the first two terms. The third tells them apart. The full equations of an ideal fluid have `c₃ = 3/4` ([Su1980](@cite), p. 519, Eq. (59b)), and so have the first and the third of our five equations. The others have 1/2, −1/2 and −1/2. See [climb-theorem](@manual) for the proof and the numbers of every equation. For a wave of 40 per cent the terms after the third matter too, and there even the best two fall short.

Take the three terms of the water and test them on the published climbs.

[tut_wall-4](@example)

Up to half a depth the formula stays within 1.6 per cent of the water. For our wave this makes 6 cm either way. The wall needs at least 3.77 m, and more if splashes count.

## Go past the edge

Let the wave be 2.4 m high, six tenths of the depth. Guess first whether three terms still do.

[tut_wall-5](@example)

They miss half a metre. The water rises at the wall as a thin sheet, which no equation for long waves describes. Above half a depth take the full equations or an experiment.

## Use your own wave

Measure the height of the incoming wave alone, before the reflected one returns, and count it from still water. Take the depth in front of the wall. The bed must be nearly flat over several wavelengths. Use one unit for all lengths. A solitary wave of the full equations ends at 0.83 depths ([Williams1981](@cite), p. 157), and waves on a beach break much earlier. For a wave of another shape make a state with [`coefficients`](@ref) and give it to `between_walls`, see [your own shape](state.md). Then double the points and tighten `rtol`. The climb should stay. Air, spray and the give of the wall are not in the equations.

Next, ask [which equation suits which wave](trust.md).
