// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= The equations one by one <models>

Look up an equation here once you know its name. @choice helps to choose one. Each entry says what the equation assumes, where it serves and what it keeps, with its first sources. Integrals run over one period. Errors for a hump and a trough refer to the test waves of @beside-full.

The first four entries let waves run one way on a flat periodic line. The next two follow low waves in both directions, the four after them keep every power of the elevation, and the eleventh adds losses and wind to any flat-bed periodic model. The remaining nine entries cover two-dimensional and two-parameter Serre–Green–Naghdi systems, the extended Whitham hierarchy, community shallow-water models, deep-water and arbitrary-depth variational systems, steep and uneven beds, hyperbolic relaxation, and multilayer non-hydrostatic and wave-breaking closures.

#model("kdv")

#model("bbm")

#model("kawahara")

#model("whitham")

*Where are the proofs?* @one-way-section derives the four equations and @one-theorem their constant integrals. The solitary waves are checked in @other-steady.

#model("boussinesq")

#model("whitham-boussinesq")

*Where are the proofs?* @two-way-section derives the first family and @every-speed the second, with the waves that grow over a hollow. For the constant integrals see @one-theorem.

#model("serre")

*Where are the proofs?* @principle derives the equations, @constants proves the four integrals for a finite sum of waves and @solitary the solitary wave. The speed of small waves is 10 per cent too low at $k d=2.59$. For high waves see @limits-table, and for the wall @climbs.

#model("improved-serre")

*Where are the proofs?* @small-waves finds $β=2\/15$ and @highest-waves the greatest height with the angle of its crest, #number("corner")°. The speed of small waves is 10 per cent too high at $k d=4.98$. The new term changes the motion of a high wave as well, and there it does not always help. At a wall it lowers the coefficient of $(a\/d)^3$ in @climb-law from $3\/4$ to $1\/2$, while the full equations have $3\/4$.

#model("whitham-green-naghdi")

*Where are the proofs?* @every-power derives the equations and @wgn-variation with @general-constants proves the four integrals.

#model("regularised-saint-venant")

*Where are the proofs?* @regularised-section shows why no smooth front and no smooth solitary wave exists.

#model("driven-long-waves")

*Where are the proofs?* @losses gives the units of the noise and proves the mean square for the equations of Serre in @sea, @gusts for all others. Every flux enters with the factor $k$, and nothing acts on the mean of either field, so the volume and the integral of $q$ stay constant under any wind.

#model("generalized-sgn")

#model("whitham-extended")

#model("community-shallow")

*Where are the proofs?* @gsgn-2d, @whitham-hierarchy and @community-models derive the two-parameter and two-dimensional Serre–Green–Naghdi systems, the full Whitham hierarchy and the community shallow-water models, together with the verified literature corrections.

#model("deep-variational")

#model("saint-venant-msv")

#model("fnwd-boussinesq")

#model("hyperbolic-sgn")

#model("multilayer-m4")

#model("breaking")

The three onset rules and both viscosities are derived in @breaking-rules.

*Where are the proofs?* @deep-variational proves the positive-definite deep-water inverse operator and multi-symplectic structure, while @variable-bed-multilayer derives the uneven-bed steady-flow correction, the elliptic well-posedness monitor, the hyperbolic relaxation limit and the multilayer non-hydrostatic dispersion relation.
