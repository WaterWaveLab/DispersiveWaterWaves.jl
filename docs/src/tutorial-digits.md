<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on the digits you can trust

Decide how many digits of a computed surface are right when no formula can tell. A sensible check will promise you a tenth of a micrometre, and the surface is 11 mm off.

Two solitary waves, 1 m and 0.7 m high, run towards each other over 2 m of still water. The channel is 120 m long and closes on itself, so they meet again and again. You need the surface after one minute to 0.3 mm. How will you know that you have it?

Allow ten minutes. [Install the library](index.md) and start a fresh session with `julia --project=@longwaves`. Paste the five parts in order into this one session. They use DispersiveWaterWaves and WaterWaveBase alone. Lengths are in metres and times in seconds.

## Count the meetings by hand

In the classical equations of [Serre1953a](@cite), pp. 861 to 864, a solitary wave of height `a` over the depth `d` runs at `√(g(d + a))`, here at 5.4 m/s and 5.1 m/s. The crests start 50 m apart and close in at 10.6 m/s. From one meeting to the next they share the whole length of the channel.

[tut_digits-1](@example)

[Both crests rise above still water. The depth-averaged velocity points right under the taller crest at 35 m and left under the smaller one at 85 m.](@drawing:opposing_crests)

Each meeting holds both crests back a little and leaves small waves behind them, see [Su1980](@cite), p. 509. No formula gives the surface after five meetings.

## Check the energy

Put 257 points along the channel, one every 47 cm. [`solitary_wave`](@ref) makes the two waves, [`reverse_flow!`](@ref) turns the second one round, and [`coefficients`](@ref) takes the sum of both. The option `rtol` of [`evolve!`](@ref) says how careful the steps in time are. Begin with a loose `1e-3`.

[tut_digits-2](@example)

[Follow each ridge upwards in time, continuing at the opposite edge of the channel. The ridges cross five times. This separate run uses the improved Serre equations with 513 points and a relative tolerance of one part in a million.](@drawing:five_meetings)

The exact motion keeps the energy, see [integrals](@manual). The run changes it by 0.008 per cent, and you allow 0.03 per cent of the height. Would you stop here?

## Run the film backwards

Without friction and gusts the equations run backwards as well as forwards. Turn the velocity round with `reverse_flow!` and go on for one more minute. The two crests should then stand where they started. This check needs no formula either.

[tut_digits-3](@example)

The loose run misses the start by twice what you allow. Its surface after one minute was indeed [digits_loose](@number) mm off, measured against the same 257 points with `rtol=1e-11`. The energy is one number for the whole channel, and it hardly feels a crest in a slightly wrong place. With `rtol=1e-6`, which is also the default, the way back is right to a tenth of a micrometre. Would you stop now?

## Save some points

A quarter of the points would make the run cheaper. Let the new check decide. Take 65 points, one every 1.85 m, and keep the careful steps.

[tut_digits-4](@example)

The check is content, and the surface is wrong by 11 mm. How can that be? So few points leave out the short waves that make a crest sharp. The waves that remain obey projected Galerkin equations of their own, which keep an energy ([Gottlieb1977](@cite), p. 17; see [general-constants](@manual)) and run backwards just as well. The way back tests the steps in time. It knows nothing of waves that were never there.

[On the left the steps in time become more careful, on the right the number of points grows. The way back follows the error of the surface on the left and misses it on the right. The shortest waves see it.](@drawing:tut_digits)

## Double the points

So change the points as well, and double them until the surface stays.

[tut_digits-5](@example)

[The upper profile follows the fifth meeting on 513 points. The lower curves show maximum differences from this run on a logarithmic scale. Each profile is evaluated at the same 257 positions. Only the 257-point grid finishes below the dotted line marking 0.3 mm.](@animation:grid_return)

The first two doublings move the surface by more than you allow. The third moves it eighty times less, so 257 points are enough. The shortest waves tell the same story from a single run. They compare the last five coefficients of the elevation with the largest one. For a smooth periodic wave, Fourier coefficients decay faster than any power of the wavenumber ([Shen2011](@cite), pp. 34 to 36, Theorems 2.1 to 2.3; see [tutorial-digits](@manual) for the geometric decay theorem). On 65 points a share of 0.005 was the warning.

Now you have your 0.3 mm, but of what? The last line repeats the run in the Whitham–Green–Naghdi equations of [Duchene2017](@cite), and the surface moves by 22 cm. More points will not close this gap. Your digits belong to the equation and not to the water. By [limits](@table) the speed of a solitary wave half as high as the depth is 0.7 per cent too large here. On a way of 325 m this puts the crest more than 2 m from its place.

## Check your own run

Make `rtol` smaller until the way back misses the start by much less than you allow. With friction or gusts there is no way back. Then compare with a run whose `rtol` is a hundred times smaller. Next double the points until the surface stays, and see that the share of the shortest waves is small at the end. Report the last change of your number beside the number. At the end ask how much of it belongs to the water, see [which equation suits which wave](trust.md).
