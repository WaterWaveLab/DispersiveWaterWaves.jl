// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
== Beyond one-dimensional shallow periodic waves <tutorial-2d-deep-whitham>

Would you trust a model that gets the crest height right but puts the wave in the wrong place? First measure how fast a short wave travels. Then turn a long crest across the tank, drive a current over a bump and let a pulse return to the paddle. In each case predict one measurement before computing it. Run the five parts in order, with distances in metres, times in seconds, $g=1$ m/s² and a reference depth of one metre.

*Bet on a range of wavelengths.* Suppose you can tolerate a five per cent error in phase speed. For wavenumber $k=2π\/λ$ the exact gravity-wave speed satisfies
$ c^2 = ω^2/k^2 = g d tanh(k d)/(k d). $
Long waves travel at nearly $sqrt(g d)$. At $k d=8$ the speed is already close to the deep-water value $sqrt(g\/k)$, only 35 per cent of the long-wave speed. How far can the improved Serre equations follow the drop?

Use the correction of #cite(<Clamond2015c>,supplement:[Eqs. (53) and (54)]). Compare the vertical expansion of #cite(<Duchene2021>,supplement:[Eq. (1.8)]) in `IsobeKakinuma`, the mid-depth approximation of #cite(<Fuhrman2009>,supplement:[§2]) in `MadsenBinghamLiu` and four layers in `MultilayerNonhydrostatic` after #cite(<Popinet2020>,supplement:[§3.5.2]). Fix $κ=6$ rad/m for both `ArbitraryDepthVariational` (ADV), with the profiles of #cite(<Clamond2009>,supplement:[Eq. (5.1)]), and `DeepSerreGreenNaghdi` at infinite depth.

#drawing("tut_2d_deep_whitham",placement:none,width:100%,caption:[The left panel shows the magnitude of the relative phase-speed error against finite-depth gravity waves. Values below one millionth of a per cent sit on the bottom line. On the right the two surface-head profiles agree at the summit and separate on the slopes. The printed cubic misses the crest by 28 cm.]) <fig-tut_2d_deep_whitham>

#example("tut_2d_deep_whitham-1")

The table gives $100(ω_"model" \/ω - 1)$ against the finite-depth reference. The Serre error grows from 2.404 per cent at $k d=3$ to 5.729 at 4 and 25.86 at 8. At the last point the errors of IK and MBL are 2.666 and $-5.682 times 10^(-5)$ per cent. Four layers keep the absolute error below 0.18 per cent over the sampled band (@fig-tut_2d_deep_whitham, left).

The deep model misses by 40.15 per cent at $k d=0.5$. At the carrier it reproduces the exact deep-water frequency $sqrt(g κ)$, leaving only a 0.0006144 per cent difference from the finite-depth reference. At $k d=8$ it runs 2.02 per cent slow. Check both edges of a group’s band.

The printed sign after equation (4.7) of #cite(<Dutykh2017>) and on page 103 of #cite(<Clamond2024>) would give a pole at the carrier. Fourier transformation sends $∇⊗∇$ to $-bold(k)⊗bold(k)$. Multiplication verifies the Sherman–Morrison inverse and gives the longitudinal factor in the deep dispersion law,
$ hat(D) = (I + (bold(k)⊗bold(k))/κ^2)^(-1)
  = I - (bold(k)⊗bold(k))/(κ^2+k^2), quad
  ω_"deep"^2 = (2g κ k^2)/(κ^2+k^2). $
Here $k=abs(bold(k))$. At $k=κ$ the inverse halves $2∇q$ on a level surface. The last test gives the solver $q=sin(6x)$ and checks the recovered velocity $u(0)=6$ m/s.

*Follow the crest across the tank.* Choose KP-II for a long wave with weak transverse variation. Tilt the line wave of #cite(<Klein2007>,supplement:[Eq. (2.6) in the preprint]) to $tan θ=1\/4$. In a box of 64 by 256 m the coordinate $x+y\/4$ advances by one period across either side. Substitution of a profile travelling in $x+y tan θ$ adds $sqrt(g d) tan^2 θ\/2$ to the speed along a line of fixed $y$. Projecting onto the normal gives, for $a=1\/8$ m,
$ c_n = sqrt(g d) cos θ (1 + a/(2d) + (tan^2 θ)/2) = 35/(8sqrt(17)) "m/s". $

#drawing("crest_angle", placement:none, width:98%, caption:[Read the initial crest from left to right across the full periodic box. For every 4 m of transverse distance the crest lies 1 m farther back along the tank. Opposite edges join.]) <fig-crest_angle>

#example("tut_2d_deep_whitham-2")

#animation("oblique_travel", placement:none, width:98%, caption:[Extending the KP-II run to 24 s shows the crest crossing a 64 m square. At the middle of each panel, where y = 192 m, the crest advances from x = 16 m to 42.25 m. The shorter distance along the normal is 25.47 m. (Animated on the online tutorial page.)]) <fig-oblique_travel>

The first oblique Fourier mode has wavenumber $2π\/(64 cos θ)$. Its phase change gives 1.06109336 m of normal travel in one second. The largest difference from the translated profile is $2.33 times 10^(-9)$ m. Volume is unchanged and the relative energy drift stays below 32 machine epsilons. A displaced crest could pass both conservation tests.

*Check the head over a bump.* Take the supercritical current in #cite(<Dutykh2013>,supplement:[Table 1]). The upstream velocity of 2 m/s gives a Froude number of two and a discharge $Q=2$ m²/s per unit width. The bed depth $d=1-0.5 max(0,1-(x\/2.5)^2)^2$ is positive downwards. Measure elevation $η$ upwards. For the modified shallow water equations (MSV) write
$ H=d+η, quad u=Q/H, quad v=-u d_x, quad E=η+(u^2+v^2)/(2g). $
Keeping the upstream head $E=2$ m and multiplying by $H^2$ gives
$ H^3 - (E+d) H^2 + Q^2/(2g) (1+d_x^2)=0. $
The printed equation (2.24) in that paper and equation (4.87) in #cite(<Clamond2024>) replace $d(x)\/d_0$ by one after scaling. To reproduce the printed cubic, pass $E+d_0=3$ m with `datum=:depth`. For the classical equations of #cite(<SV1871>,supplement:[Eq. (20) on p. 153]) omit the vertical kinetic energy and retain the local depth.

#example("tut_2d_deep_whitham-3")

At the summit (@fig-tut_2d_deep_whitham, right) $d=1\/2$ and $d_x=0$. Both balances give
$ (H-2)(H^2-H/2-1)=0. $
The smaller positive root gives $η=(sqrt(17)-1)\/4$, or 0.780776 m. On the flanks MSV rises up to 0.079428 m above Saint-Venant. The printed crest of 0.50 m gives $H=1$ m and $u=2$ m/s, hence a head of 2.50 m. With the sampled slopes the MSV head error stays below $10^(-14)$ m.

*Decide whether to solve for pressure.* Start `FNWDBaseModel` with a level surface and depth-mean velocity $u=0.1 sin x$ m/s. At $x=0$ over $d=1+0.1 cos x$, the water spreads horizontally. Halfway up the column the vertical velocity should be $-0.55 u_x=-0.055$ m/s. Use the reconstruction and pressure test of #cite(<Khakimzyanov2019>,supplement:[Eqs. (1.54) and (2.16)]). For $η=0$ everywhere and $d_x=0$ at the probe, the coefficient reduces to
$ 1/(2d^3) + d_(x x)/(4d^2). $
The second term tells us why a change of curvature can defeat the test even in a wet column.

#example("tut_2d_deep_whitham-4")

The velocity at $z=-0.55$ m is $(0,-0.055)$ m/s to three decimals. The pressures per unit density exceed their hydrostatic values. Subtract $-0.00835452$ m²/s² from $g H$ at the bed and $-0.00612665$ m³/s² from $g H^2\/2$ for the column.

Changing only the bed to $d=1+0.3 cos(4x)$ takes the minimum from $0.354996$ to $-0.482476$ m⁻³. The pressure solve raises `DomainError`. Failure of this sufficient test leaves stability open. Check the bed curvature and grid before trying `pressure_solver=false`.

*Measure what comes back.* Drive a 4 cm pulse into an 8 m flume. The active absorption of #cite(<Higuera2013>,supplement:[Eq. (11)]) motivates the paddle. With unit depth and gravity the linear characteristics of #cite(<Petcu2013>,supplement:[Eq. (2.5)]) give travelling elevations $r=(η+u)\/2$ and $l=(η-u)\/2$ in these units. The paddle sets $r$ and lets $l$ leave. Each travels one 0.25 m cell per step. A gauge 2 m from the paddle sees the peak at 3 s. When will it return from the far wall?

#example("tut_2d_deep_whitham-5")

The bare wall returns the full peak at 15 s. The paddle lets it out. A quadratic sponge in the last 2 m damps both amplitudes equally. Counting the wall once and the seven inner rates twice gives
$ exp(-1.5 times 0.25 (1 + 2 sum_(j=1)^7 (j\/8)^2)) = exp(-2.015625) approx 0.133237. $
Test a perfectly matched layer separately at one frequency. For the stretch see #cite(<Cohen2012>,supplement:[Eqs. (4.11) and (5.2)]). Supply $c_p=0.25$ m/s and $c_g=±0.125$ m/s. When $c_p c_g<0$ phase and energy travel in opposite directions. To counter backward-wave growth, `DispersionPML` doubles the rate at zero shift. The edge amplitude after one second falls from 0.367879 to 0.135335. This gives no echo bound for a packet. In a separate check, `FaradayForcing` after #cite(<Chen1997>,supplement:[Eq. (1)]) gives $g_"eff" (t)=1+0.2 cos(π t)$, changing gravity from 1.2 to 0.8 m/s² in one second.

*Choose for your run.* Test the full band before choosing a carrier or vertical layers. Track an oblique crest along its normal. On a slope check head and pressure. In a flume measure the echo and compare the signs of both speeds.
