<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Two waves meet

Let two solitary waves run against each other or let one overtake the other. Read how high the water rises and how much later each wave arrives.

## Add two waves

Add the elevations and the velocities of the waves, and let [`coefficients`](@ref) find the rest of the state. The variable `q` depends on the whole depth, so that the states themselves must not be added.

[meet](@example)

[The higher wave moves from left to right. The crests meet at about nine seconds and part again.](@drawing:profiles)

The first number is the highest elevation when waves of the heights 0.2 m and 0.1 m meet over 1 m of water. The second is the value of the law

```text
η_max = a + b + ab/2 + (6 − 15β) ab(a + b)/16 + …     (heights over the depth)
```

which is a formal expansion for low waves of [Serre1953a](@cite) and [Clamond2015c](@cite), see [unequal](@manual); for `β = 0` its three terms match the full-Euler head-on collision expansion of [Su1980](@cite), p. 519, Eq. (59a). For any other equation put `c₃/2` in place of the fraction, with its third number `c₃` from the [page on walls](wall.md). After the meeting the crest of `a` is late by about `√(b/3)` depths, and the crest of `b` by about `√(a/3)`. This holds in all equations, see [climb-theorem](@manual).

[meeting](@table)

Heights and lags are in depths. The lag is read when the small waves behind each crest have stayed back. The columns "by the law" include the next terms of the lag.

For the crest of height a the distance lost is `Δₐ ≈ √(b/3)(1 + 3a/4 + (1−3β)b/4)`. Exchange a and b for the other crest. At heights 0.2 and 0.1 with `β = 0` divide the measured lags by √1.2 and √1.1 for delays [lateHigh](@number) and [lateLow](@number) in units of `√(d/g)`.

## One wave overtakes another

[overtake](@example)

The program prints the highest elevation at the start, after 100 and after 200 units of time. The first level is 0.499 because the crest lies between two points. The finer calculation below continues until 260.

[A wave of height 0.5 catches one of height 0.1 and passes it. Each line on the left is the surface at one time in a moving frame. The right panel magnifies the wake at time 208.](@drawing:overtaking)

The high wave is thrown forward by almost two depths and the low one back by three and a half, with the crest modulation during overtaking resembling the periodic interactions of [Zabusky1971](@cite), p. 820. Both keep their heights within three parts in a thousand. Take a box long enough for the whole meeting, here 200 depths, since waves of nearly equal speeds stay together for a long time.

## Does the wake add another delay?

At the outgoing edge the difference from the translated solitary wave is proportional to `−r(1−r²)(5−9r²)` with `r = tanh z`. In the leading linearised equation it is a differential operator applied to a freely dispersing wave. All its fixed derivatives decay near the crest. This explains the second term in the formal lag. See [lag-proof](@manual) for the calculation and [third-term](@manual) for the corrections to the third-order depth, velocity and phase shifts printed in [Mirie1982](@cite), pp. 476 to 478, and repeated in [Mitsotakis2017c](@cite), Section 4.2, Eq. (17).
