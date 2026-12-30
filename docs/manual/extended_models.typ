// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Beyond the flat one-dimensional channel <extended-models>
#show heading.where(level:2): set text(hyphenate:false,tracking:-0.025em)

Send a low sinusoid of wavelength $2π$ metres through water one metre deep. Set gravity to one metre per second squared. The improved Serre equations of #cite(<Clamond2015c>) with equal parameters $2\/15$, those of #cite(<Madsen1992>) with $B=1\/15$ and the first Isobe–Kakinuma approximation (IK-1) of #cite(<Duchene2021>) all give $sqrt(16\/21)$ metres per second. In fact these three models share an entire speed curve. Their descriptions of the flow beneath a crest differ.

Write $k$ for the length of the wave vector, $s=k d$ for its product with the depth and $c_0=sqrt(g d)$ for the long-wave speed. The full gravity law uses $R(s)=tanh(s)\/s$ with $R(0)=1$. The second row of @extended-speeds belongs to all three models.

#figure(kind:table,placement:none,{
  set par(justify:false)
  table(columns:(1fr,auto,auto),align:(left,center,right),
    table.header([*Gravity waves*],[*Squared speed relative to $g d$*],[*Speed at $s=1$*]),
    [Classical Serre],[$1\/(1+s^2\/3)$],[$0.8660254$],
    [Improved Serre, Madsen–Sørensen, IK-1],[$(1+s^2\/15)\/(1+2s^2\/5)$],[$0.8728716$],
    [Full water waves],[$R(s)$],[$0.8726936$],
    [Regularised Saint-Venant],[$1$],[$1.0000000$])
},caption:[The last column gives $c\/c_0$. At the opening wavelength the three models bring the speed within 0.021 per cent of the full value. The regularised current carries every wavelength at the same speed.]) <extended-speeds>

For a first comparison run the example in @community-models. To describe a reflected train, compare the products in @whitham-hierarchy. For a group in deep water, @deep-variational shows why doubling the wave number separates two models that agree at the carrier. For a current over a shoal go directly to @variable-bed-multilayer. There a single model gives two different steady depths at the same discharge and head.

== Two-parameter and two-dimensional Serre–Green–Naghdi systems <gsgn-2d>

Let $η$ measure elevation above still water, $d$ the reference depth and $b$ a fixed upward displacement of the bed. The wet depth is $H=d-b+η>0$. Write $u$ for the depth average of horizontal velocity, a vector in the plane. The argument `topography` of `GeneralizedSGN` gives $b$ in metres. We first omit surface tension, forcing and losses. The integral laws below concern smooth periodic solutions and energies per unit density.

*Two costs of deformation.* In the equations of #cite(<Serre1953a>) and #cite(<Green1976>) vertical motion contributes to kinetic energy. In the improved equations surface slope also contributes to potential energy. Let $θ=∇⋅u$ and $γ=1\/3+β_1\/2$. Separating the two costs gives
$ T=1/2 H abs(u)^2+γ/2 H^3 θ^2, quad
  V=g/2 η^2+(g β_2)/4 H^2 abs(∇η)^2. $
The slope belongs to $η$, so that a lake at rest remains at rest over a bump, as in #cite(<Clamond2019>). This extension with `topography` omits the vertical velocity at a sloping bed. For that effect see @variable-bed-multilayer.

Vary $u$ at fixed $H$ and integrate the divergence by parts. The coefficient of the variation is $H q$. The continuity equation and the equation for the conjugate velocity are
$ H q = H u - γ ∇(H^3 θ), quad H_t = -∇⋅(H u), $
$ q_t = -∇ B + (∂_x q_2-∂_y q_1)(u_2,-u_1), $
$ B = u⋅q - 1/2 abs(u)^2 - (3 γ)/2 H^2 θ^2 + g η
      + (g β_2)/2 (H abs(∇η)^2-∇⋅(H^2 ∇η)). $
The curl term transports the circulation of $q$. In components its $i$th entry is $sum_j u_j (∂_i q_j-∂_j q_i)$, which vanishes on a line. Thus the material change of $q$ plus $(∇u)^T q$ is the gradient of $u⋅q-B$. Its integral round any material loop vanishes. Since the kinetic integral is quadratic, it equals $∫(H q⋅u-T)$ at the stationary velocity. Differentiating this expression plus $∫V$ with respect to $q$ and $H$ gives $H u$ and $B$. Integration by parts cancels the gradient terms in the energy rate. The curl force does no work. For loss of smoothness in the regularised equations see #cite(<Pu2018>).

*Turn the wave.* At rest over a flat bed the longitudinal velocity $U$ of a plane wave of angular frequency $ω$ satisfies
$ ω η = k d U, quad ω(1+γ s^2)U = k g(1+β_2 s^2\/2)η. $
Elimination gives the same result at every angle. The transverse velocity has zero linear frequency. With $c=ω\/k$ we find
$ c^2/(g d) = (1+β_2 s^2\/2)/(1+(1\/3+β_1\/2)s^2). $ <extended-speed>

For $β_1=β_2=β$ the quotient expands as $1-s^2\/3+γ s^4\/3+O(s^6)$. The fourth-order coefficient in $R$ is $2\/15$, so $γ=2\/5$ and $β=2\/15$. The choice $β_2=2\/3+β_1$ cancels the denominator exactly, giving the dispersionless regularisation of #cite(<Clamond2018>). The constructor requires $β_1 gt.eq.slant -2\/3$ and $β_2 gt.eq.slant 0$.

To fit just one wavelength solve @extended-speed for the common parameter, following the matching principle of #cite(<Dutykh2014c>). The call `adaptive_beta(s)` returns
$ β(s)=2(R(s)/(3(1-R(s)))-1/s^2), quad β(0)=2/15. $
The alternative `adaptive_beta(; phase_speed, depth, gravity)` inverts $R$ for $0<c lt.eq.slant c_0$. The inversion is unique since $s< sinh(s) cosh(s)$ for $s>0$. For a fixed fit pass the result twice as `β1` and `β2`. With `adaptive_beta=true` leave both at zero and omit capillarity. The solver fits the strongest nonconstant elevation mode anew at each evaluation. The energy then depends on the changing parameter.

On a rectangle give `coefficients` two velocity components as a tuple. The fields `q` and `qperp` store the longitudinal and transverse parts, with Cartesian means. The call `SerreGreenNaghdi(box; β)` ties the parameters. In `WhithamGreenNaghdi` the divergence and its adjoint each acquire the multiplier $sqrt(3(1\/R-1)\/s^2)$, equal to one at zero. The denominator for classical Serre becomes $1\/R$, as in #cite(<Duchene2017>). The four coefficients of `Boussinesq` act on the radial wave number in the plane. We give their fluxes below.

#remark[
  *Which power of the coefficient?* On p. 24 of #cite(<Clamond2024>), equation (4.36) weights vertical kinetic energy by $δ=β^2=(2λ+1)^(-1)$. The authors retain this square in (4.38) and print $β$ in its place in (4.39) to (4.42). Use $δ$ throughout. Indeed put $H=h$, $γ=δ$ and $β_2=0$ above. The momentum flux in (4.39) has dispersive part $δ h^2 tilde(γ)$ in the book's notation. The flux for $q$ in (4.40), up to a constant, is
  $ u^2/2+g h-(3 δ)/2 h^2 u_x^2-δ u/h (h^3 u_x)_x. $
  The factor three comes from differentiating $h^3$ with respect to $h$. The printed $-h^2 u_x^2\/2$ holds only for $δ=1\/3$. Multiplying the equation for $q$ by $h$ and using continuity gives the flux $h u q+g h^2\/2-2δ h^3 u_x^2$ in (4.41). Thus its expanded last term also needs $-3δ h^2 h_x u u_x$. The kinetic density in (4.42) is $T$ above. The book's $β$ differs from the common parameter of @extended-speed.
]

== The Whitham and nonlocal hierarchy <whitham-hierarchy>

*One wave train.* A Fourier multiplier lets each harmonic travel at a prescribed speed. The products of harmonics then determine how a crest steepens. Write $ζ=η\/d$, $τ=σ\/(ρ g d^2)$ for surface tension $σ$ and density $ρ$, and $S=1+τ s^2$. On a line write the equation as
$ ζ_t + c_0 ∂_x (C ζ + f) = 0. $ <extended-one-way>
Here $C$ acts on each Fourier mode and $f$ is a flux. The usual choices are $C=sqrt(R S)$ and $f=3 ζ^2\/4$, following #cite(<Whitham1974>) and #cite(<Dinvay2017>). Every flux conserves the mean. For a local $f(ζ)$, multiplication by $ζ$ also proves conservation of $∫ζ^2$ since $C$ is real and even.

A trough close to the bed tests the polynomial approximation. The model `SqrtWhitham` keeps $f'=3(sqrt(1+ζ)-1)$ as in #cite(<Carter2018>) and needs $ζ> -1$. The first two powers are $3ζ\/2-3ζ^2\/8$. They give `CubicWhitham` at zero shear, as in #cite(<Carter2023a>). For the current $Ω z$ put $v=Ω d\/c_0$ and $r=sqrt(4+v^2)$. With this sign convention the long-wave law of #cite(<Kharif2017>) and the linear law of #cite(<Hur2015>) give
$ C=sqrt(R S+(v R\/2)^2)-v R/2, quad
  f'=(3+v^2)/r ζ-(6+v^2)/(2 r^3) ζ^2. $
The keyword `vorticity` takes $Ω$ in inverse seconds.

For `FornbergWhitham` take $C=1\/(1+s^2)$ and keep the quadratic flux, a scaling of equations (27) and (29) of #cite(<Fornberg1978>). The model `FractionalKdV` of #cite(<Klein2022>) uses $C=1-s^α\/6$ for $0<α lt.eq.slant 2$ with the quadratic flux or $f=ζ^3\/3$ for `:cubic`. The choice `ExtendedKdVWhitham` keeps the derivative products of #cite(<Martin2026>) with
$ C=sqrt(S/(1+s^2\/3)), quad
  f=3/4 ζ^2-1/8 ζ^3+5/12 d^2 ζ ζ_(x x)+13/48 d^2 ζ_x^2. $
The last two terms prevent the preceding argument for the square integral.

For `WhithamOstrovsky` add $f_c^2\/(2c_0 k_x)$ to the signed frequency $c_0 k_x sqrt(R S)$, where `coriolis` gives $f_c$ in inverse seconds. The optional `cubic` adds its value times $ζ^3\/3$ to the flux. A rotating train must have zero mean, as the inverse derivative requires. See #cite(<Flamarion2026>). On a rectangle `WhithamKP` uses the signed frequency $op("sgn")(k_x)c_0 k sqrt(R S)$ and the original longitudinal quadratic flux, following #cite(<Lannes2013>,supplement:[Eq. (7.73)]). The average along $x$ must be independent of $y$.

*Two wave trains.* To follow a reflection, give `BidirectionalWhitham` the mean velocity. The code finds the field $q$ for which the first flux is the discharge $H u$. On a line or in the plane the two equations read
$ η_t=-∇⋅(A q+B(η q)), quad
  q_t=-∇(C η+D(abs(q)^2\/2)). $ <extended-pair>
The letters denote multipliers, now with units included. For `Boussinesq(box, (a,b,c,e))` the planar extension of #cite(<Bona2002>) uses
$ B=1/(1+b s^2), quad D=1/(1+e s^2), quad
  A=d(1-a s^2)B, quad C=g(S-c s^2)D. $
The linear law is $ω^2=k^2 A C$. A negative restoring factor is inadmissible. In @extended-pairs each row gives $A C=g d R S$. Thus a measurement of the speed of an infinitesimal wave cannot select a row.

#figure(kind:table,placement:none,{
  set par(justify:false)
  table(columns:(auto,auto,auto,auto,1fr),align:(left,center,center,center,left),
    table.header([*Form*],[$A\/d$],[$B=D$],[$C\/(g S)$],[*What changes*]),
    [`:dinvay`],[$1$],[$R$],[$R$],[Filter the products by $R$.],
    [`:right_left`],[$sqrt(R)$],[$sqrt(R)$],[$sqrt(R)$],[Filter by $sqrt(R)$.],
    [`:aceves_sanchez`],[$R$],[$1$],[$1$],[Filter the linear discharge.],
    [`:hur_pandey`],[$1$],[$1$],[$R$],[Filter the restoring force.],
    [`:matsuno`],[$R$],[$1$],[$1$],[Retain vertical motion too.])
},caption:[The five forms of `BidirectionalWhitham` have the same linear dispersion. The last row needs two additional products, given below.]) <extended-pairs>

For the first two rows see #cite(<Dinvay2018>,supplement:[Section 3]). For gravity on a line set $η=r+l$ and $q=sqrt(g\/d)(r-l)$ in the second row. Setting `coupled=false` drops the mixed energy of the right and left waves, yielding two independent equations. The third and fourth rows follow #cite(<Moldabayev2015>) and #cite(<Claassen2018>). In the last row put $W=d R ∇⋅q$, add $∇(d R(η W))$ to the discharge and subtract $W^2\/2$ inside the gradient, as in equations (3.12) and (3.13) of #cite(<Dinvay2018>).

There is a useful check on these signs. For the coupled rows take $W=0$ outside the last row. The energy is
$ 1/2 ∫ (η (C\/B) η + q⋅(A\/B) q + η(abs(q)^2-W^2)) dif x. $
Varying $-η W^2\/2$ in $q$ gives $+∇(d R(η W))$ after integration by parts. Applying $-B$ times divergence and gradient to the two derivatives in reverse order gives @extended-pair with these extra terms. The two contributions to the energy rate cancel.

*Four checks on printed formulas.* A factor at zero frequency, a travelling coordinate, the order of a derivative and the count of unknowns each decide a different question.

#remark[
  The kernel in equation (13.130) of #cite(<Whitham1974>,supplement:[p. 478]) already has speed $c_0=sqrt(g h_0)$ at zero frequency. The local coefficient in (13.131) also tends to $c_0$. Subtract this extra copy. The required coefficient of $η_x$ is $3 sqrt(g(h_0+η))-3 sqrt(g h_0)$, exactly $c_0 f'$ for `SqrtWhitham`.
]

#remark[
  In equation (3.2) of #cite(<Kichenassamy1992>,supplement:[p. 1145]) the sign of $p t$ is reversed. Their equation (2.14) contains $u_t+p u_x$, so the moving coordinate starts with $x-p t$. Indeed the tail of $op("sech")^4(a(x-c t))$ has exponent $4a$. Inserting it in the linear terms gives $c=p+16 μ a^2+256 α a^4$. With $a^2=-μ\/(52α)$ the argument is $a(x-p t+36 μ^2 t\/(169α))$.
]

#remark[
  The velocity expansion of #cite(<Marchant1990>,supplement:[p. 266, equations (2.6)–(2.7)]) requires $β η_(x x)\/3$ in equations (2.6) and (2.7). Their printed third derivative belongs in the evolution equation. Indeed the second line of (2.5), to first order in dispersion for a low wave, reads $η_t+f_(x x)-β η_(x x x)\/6=0$. Substituting $f_x=η+β η_(x x)\/3$ gives the required $+β η_(x x x)\/6$ in (2.8).
]

#remark[
  The vector in #cite(<Flamarion2025a>,supplement:[p. 3, equations (9), (13)–(14)]) skips $u_1$ in (9). The residual in (13) counts from zero and (14) mixes the two origins. Take even $N$ and $x_j=-L+2L j\/N$ for $0 lt.eq.slant j<N$. Use all $N$ samples $u_0,…,u_(N-1)$ and the speed as unknowns. Take the $N$ Fourier residuals $G_0,…,G_(N-1)$ and append $G_N=u_(N\/2)-A$ to fix the crest at zero. This gives the required $N+1$ equations. In Julia the crest occupies entry `N ÷ 2 + 1`.
]

== Community shallow-water and coastal models <community-models>

*What can the first wave tell us?* Return to the experiment at the start. Compare the equal-parameter Serre equations with a discharge equation and a trial potential quadratic in height. Turn the wave so that its wave vector has components 0.6 and 0.8 radians per metre. The length remains one. Compare the fitted speed at this angle with the full dispersion law along the first axis.

#example("ext_models")

Here $k=1$ radian per metre, so $ω$ and $ω\/k$ have the same numerical value. The first three models agree with each other at every wavelength. The tuned model agrees with the full value at the chosen wavelength. Neither comparison measures how much water a finite crest carries.

*One direction in shallow water.* Put $D=(1-3τ)\/6$. The model `Gardner` of #cite(<Kamchatnov2012>) takes $C=1-D s^2$ and $f=3ζ^2\/4+b ζ^3\/3$ in @extended-one-way. Here `cubic` gives $b$, by default $-3\/8$. For a solitary crest of height $d A$ write $δ=A\/2+b A^2\/6$ and $ξ=x-c_0(1+δ)t$. Two integrations with vanishing tails give
$ D d^2 ζ_ξ^2=ζ^2(δ-ζ\/2-b ζ^2\/6). $
The polynomial vanishes at $A$. Its derivative there also vanishes at $A=-3\/(2b)$, explaining the broad plateau approached for $b<0$, $D>0$. For `Ostrovsky` put $b=0$ and add the rotation term of #cite(<Grimshaw2016>). The frequency becomes $c_0 k_x (1-D s^2)+f_c^2\/(2c_0 k_x)$ on the zero-mean space.

For waves made by a small, long obstacle in a near-resonant current of speed $F c_0$ use `ForcedKdV`. In the frame of the obstacle, $b(x)$ now denotes bed elevation above the flat reference bed. The balance of #cite(<Grimshaw2007a>) reads
$ ζ_t+c_0 ∂_x ((F-1)ζ-3ζ^2\/4-D d^2 ζ_(x x)-b(x)\/(2d))=0. $
For a steady finite current over a slope use @variable-bed-multilayer instead. The forcing in $η_t$ is $c_0 b_x\/2$. The mean is fixed even at resonance $F=1$. The unforced linear speed in this frame is $c_0(F-1+D s^2)$.

Allow a weak transverse variation. The two signs in `KadomtsevPetviashvili`, in the convention of #cite(<Chehab2016>), give
$ ζ_t + c_0 (ζ_x+3/2 ζ ζ_x+d^2/6 ζ_(x x x)+ε/2 ∂_x^(-1) ζ_(y y))=0, $
$ ω=c_0 (k_x (1-d^2 k_x^2\/6)+ε k_y^2\/(2k_x)). $
Choose $ε=-1$ for KP-I (`:KPI`) or $+1$ for KP-II (`:KPII`). As for `WhithamKP`, remove modes with $k_x=0$, $k_y≠0$. The inverse derivative is skew on the remaining nonzero longitudinal modes, so the square integral is constant. The lump of KP-I and oblique line of KP-II follow #cite(<Klein2007>). A periodic box cuts the algebraic tails of the lump.

*What is the transported momentum?* The single field in `CamassaHolm` is a velocity $u$ in metres per second. Put $m=u-d^2 u_(x x)$. The equations of #cite(<Camassa1993>) and their linear speed are
$ m_t+u m_x+2 u_x m+2κ u_x=0, quad c=2κ\/(1+s^2). $
The integral of $u m\/2$ is conserved by multiplication by $u$. At $κ=0$ the peaked profile $a exp(-abs(x-a t)\/d)$ travels with its crest velocity. The two-component system `TwoComponentCamassaHolm` follows #cite(<Dutykh2019>). Replace $2κ u_x$ by $g H H_x\/d-Ω d u_x$ and add $H_t+(H u)_x=0$. Then
$ (1+s^2)c^2+Ω d c-g d=0, quad
  E=1/2 ∫(d u m+g η^2) dif x. $
Multiplication by $d u$ and $g η$ cancels the pressure work. The shear term integrates to zero.

The bottom velocity $v$ in `KaupBoussinesq` gives a warning about short waves. In the convention of #cite(<Cheviakov2024>,supplement:[Section 3.9]) we have
$ η_t=-(H v+d^3 v_(x x)\/3)_x, quad v_t=-(g η+v^2\/2)_x. $
The energy density $(g η^2+H v^2-d^3 v_x^2\/3)\/2$ has a negative derivative term. Its variational derivatives give the two fluxes. The integral of $H v$ is constant, yet $c^2=g d(1-s^2\/3)$ becomes negative at $s>sqrt(3)$. An active mode there grows exponentially. Strict checking rejects it.

*Discharge or velocity at a chosen depth?* For `MadsenSorensen` take $Q=H u$ and $B=1\/15$ by default. The flat-bed equations of #cite(<Madsen1992>) with linear capillarity are
$ η_t&=-Q_x, \
  (1-(B+1\/3)d^2 ∂_x^2)Q_t
    &=-∂_x (Q^2\/H+g η^2\/2+g d(η-(B+τ)d^2 η_(x x))). $
Thus $∫Q$ is conserved. The squared speed relative to $g d$ is $(1+(B+τ)s^2)\/(1+(B+1\/3)s^2)$. At zero tension the default gives exactly the second row of @extended-speeds.

The velocity $v$ of `WeiKirby` lives at height $l=d(1+z_α)$ above the bed, with `z_alpha=-0.531` by default. Keep $H>l$. Put $J=l^2\/2-H^2\/6$, $K=(l^2-H^2)\/2$ and $P=g η-(σ\/ρ)η_(x x)$. The flat-bed reduction of #cite(<Wei1995>,supplement:[Eqs. (2.13) to (2.16)]) is
$ η_t&=-∂_x (H(v+J v_(x x))), \
  v_t+∂_x (K v_(x t))&=-∂_x (P+v^2\/2+K v v_(x x)+H^2 v_x^2\/2). $
Both means are fixed. With $a=((l\/d)^2-1)\/2$ we get $c^2\/(g d)=S(1-(a+1\/3)s^2)\/(1-a s^2)$. The public input velocity for both models is the depth average.

*An energy bound.* The system `SvardKalisch` of #cite(<Svard2025a>) in the form of #cite(<Lampert2025a>) uses the three inputs `α_sk`, `β_sk` and `γ_sk` multiplied respectively by $c_0 d^2$, $d^3$ and $c_0 d^3$ to give $a,b,e$. It reads
$ Q=H u-a η_(x x), quad H_t=-Q_x, quad
  H u_t-b u_(x x t)=-Q u_x-g H η_x+e u_(x x x). $
The two speeds solve $(c-a k^2)((d+b k^2)c-e k^2)=g d^2$. Multiplication by $u$ combines the transport terms into the derivative of $∫ H u^2\/2$. The remaining odd spatial derivatives integrate to zero in the energy balance. Thus $∫(H u^2+b u_x^2+g η^2)\/2$ is constant and controls the velocity gradient for $b>0$.

*How many vertical modes?* The Hamiltonian hierarchy IK-N in `IsobeKakinuma` uses `order=N` with $N gt.eq.slant 1$. Following #cite(<Duchene2021>), let $ψ$ be the potential on the surface and put $X=(z+d)\/d$, $h=H\/d$. The trial potential
$ φ=ψ+d sum_(j=1)^N a_j (X^(2j)-h^(2j)) $
satisfies the bed condition and the prescribed trace. Choose the fields $a_j$ to minimise the integral of $(φ_x^2+φ_z^2)\/2$ over one period of the fluid. Add $(g η^2+(σ\/ρ)η_x^2)\/2$ to the resulting column energy. The stationarity conditions remove the derivatives of $a_j$ in its first variation. With $Q=∫_(-d)^η φ_x dif z$, surface velocities $(U,W)=(φ_x,φ_z)$ and $q=ψ_x$, Hamilton's equations become
$ η_t=-Q_x, quad q_t=-∂_x (P+(U^2+W^2)\/2-W η_t). $
The energy and $∫H q$ are conserved. For $s>0$ evaluate the linear speed by starting at $r_(2 N+1)=0$ and stepping backwards,
$ r_j=s^2/(2j+1+r_(j+1)), quad R_N (s)=1/(1+r_1), quad c^2=g d S R_N (s). $
*Why the first mode suffices for our comparison.* At rest a Fourier mode of unit surface potential has a vertical profile $p(X)$ with $p(1)=1$. Dividing the kinetic integral by its value for the constant profile gives
$ J(p)=∫_0^1 (p^2+(p')^2\/s^2) dif X. $
At the minimum, variation along $p-1$ gives $J(p)=∫_0^1 p dif X$. This is just the multiplier of $d ψ_x$ in $Q$, hence $R_N$. For $N=1$ set $p=1+a(X^2-1)$. Direct integration gives
$ J(p)=1-4a\/3+(8\/15+4\/(3s^2))a^2. $
Its minimum is $1-(4\/9)\/(8\/15+4\/(3s^2))=(1+s^2\/15)\/(1+2s^2\/5)$. This proves the coincidence in the example.

The unrestricted minimiser $p_*=cosh(s X)\/cosh(s)$ satisfies $(p_*)''=s^2 p_*$ and $(p_*)'(0)=0$, so $J(p_*)=R$. Truncate the numerator after $X^(2N)$ and divide by its truncated value at one. The profile and its derivative differ from the exact ones by $O(s^(2N+2))$ uniformly for small $s$. Stationarity cancels the cross term in $J$, leaving the square of the error with weight $1\/s^2$ on its derivative. Thus $0 lt.eq.slant R_N-R=O(s^(4N+2))$.

*Expand halfway down.* The model `MadsenBinghamLiu` uses the operators of #cite(<Engsig-Karup2007>,supplement:[Eqs. (57) to (67)]) and #cite(<Fuhrman2009>). Put $λ=d\/2$ and $y=z+λ$. At fixed $y$ form the even and odd operators
$ A_y &= 1-(y^2\/2-a)∂_x^2+(y^4\/24-a y^2\/2+b)∂_x^4, \
  B_y &= y ∂_x-(y^3\/6-a y)∂_x^3+(y^5\/120-a y^3\/6+b y)∂_x^5. $
For `order=1` use $a=λ^2\/10$ and omit the last term of each line. For `order=2` use $a=λ^2\/18$, $b=λ^4\/504$. From two expansion fields $u_*,w_*$ form $U=A_y u_*+B_y w_*$ and $W=A_y w_*-B_y u_*$. Set $W=0$ at $y=-λ$. Evaluate at $y=λ+η$ after differentiation and prescribe $q=U+η_x W$. The surface equations are
$ η_t=W-η_x U, quad q_t=-∂_x (P+(q^2-(1+η_x^2)W^2)\/2). $
The periodic solver fixes the mean elevation. For a positive wave number the ratio of the odd to even symbols at $λ$ is $i r$, where $r=(s\/2) R_N (s\/2)$ for order $N$. Eliminating $w_*$ at the bed gives $W\/U=-2i r\/(1+r^2)$ at the still surface. Hence $ω^2=g k S⋅2r\/(1+r^2)$.

*How fast will a small wave fade?* The call `visco_potential_damping(k, d, ν)` returns an amplitude decay rate in inverse seconds. The local surface terms of #cite(<DutykhDias2007>) give $2ν k^2$ for kinematic viscosity $ν$. For finite depth, the large-time harmonic approximation to the bed memory of #cite(<Dutykh2008a>) adds
$ k sqrt(ν ω\/2)\/sinh(2 k d), quad ω=sqrt(g k S tanh(k d)). $
The bottom term vanishes at infinite depth. A constant decay rate cannot reproduce the initial transient of a memory integral.

== Deep-water, arbitrary-depth, and multi-symplectic formulations <deep-variational>

Choose a carrier wave number $κ>0$ in radians per metre. A deep wave of this length decays by a factor $exp(-1)$ in a distance $1\/κ$ below the surface. Suppose all waves in a group have this vertical scale. Two ways to impose the constraint agree in speed and group velocity at the carrier, yet predict different frequencies an octave higher.

*Fix the potential.* On an infinite-depth box `GeneralizedKleinGordon` (gKG) uses a surface potential $q$ in square metres per second. The exponential potential $q exp(κ(z-η))$ gives surface velocities $u=∇q-κ q ∇η$ and $v=κ q$. Integration in depth gives the kinetic density $(abs(u)^2+v^2)\/(4κ)$ of #cite(<Dutykh2015>,supplement:[Eq. (3.1)]). Put
$ V=g η^2\/2+(σ\/ρ)(sqrt(1+abs(∇η)^2)-1), quad
  P=g η-(σ\/ρ)∇⋅(∇η\/sqrt(1+abs(∇η)^2)). $
The first variations of the total energy give
$ 2η_t=κ q-κ^(-1)∇⋅u-u⋅∇η, quad
  2q_t=-2P-∇⋅(q u). $

*Fix the discharge.* The incompressible exponential velocity of `DeepSerreGreenNaghdi` (dSGN) has discharge $Q=u\/κ$. The bed lies at infinite depth. The surface vertical velocity and potential of #cite(<Dutykh2017>,supplement:[Eqs. (4.3) to (4.7)]) satisfy
$ η_t=-∇⋅Q, quad v=u⋅∇η-∇⋅Q, quad ∇φ=u+v∇η. $
Here the stored scalar is $q=(φ+v\/κ)\/2$. Thus $2∇q$ is the vector in equation (4.7), and $2q_t=-2P-κ^(-1)∇⋅(v u)$ up to a spatial constant. Substituting for $v$ isolates the term linear in $u$,
$ (I-κ^(-2)∇⊗∇)u=2∇q-v∇η-κ^(-1)∇(u⋅∇η). $

#proposition[
  For every real wave vector $bold(k)$ of length $k$ the inverse operator $cal(D)$ on the left has the Sherman–Morrison formula
  $ hat(cal(D))=(I+κ^(-2) bold(k)⊗bold(k))^(-1)
    =I-(bold(k)⊗bold(k))/(κ^2+k^2). $ <deep-inverse>
]
#proof[
  On $exp(i bold(k)⋅x)$ each gradient contributes $i bold(k)$, so the two gradients give $-T$ with $T=bold(k)⊗bold(k)$. For every vector $a$, $T a=bold(k)(bold(k)⋅a)$, whence $T^2=k^2 T$. The transformed operator is $I+T\/κ^2$. Multiply it on either side by $I-T\/(κ^2+k^2)$. The constant term is $I$ and the coefficient of $T$ is
  $ 1/κ^2-1/(κ^2+k^2)-k^2/(κ^2(κ^2+k^2))=0. $
  The denominator is strictly positive. At zero the inverse is the identity. Otherwise it leaves transverse vectors unchanged and multiplies longitudinal vectors by $κ^2\/(κ^2+k^2)$.
]

#remark[
  The unnumbered Fourier display between (4.7) and (4.8) in #cite(<Dutykh2017>,supplement:[p. 37 in the journal issue, p. 23 in the archived copy]) and the one between (5.42) and (5.43) in #cite(<Clamond2024>,supplement:[p. 103]) print a minus sign inside the inverse. The physical operator has that sign, but its Fourier symbol has a plus. The printed symbol would be singular precisely at the carrier. The longitudinal factor in @deep-inverse is then one half.
]

*Bring the bed back.* At finite depth `ArbitraryDepthVariational` uses the profiles of #cite(<Clamond2009>,supplement:[Eq. (5.1)]) and #cite(<Clamond2016>,supplement:[Eq. (7.39)]). With $Y=z+d$ the horizontal velocity is $κ Q cosh(κ Y)\/sinh(κ H)$ and the vertical velocity is $v sinh(κ Y)\/sinh(κ H)$. Define
$ r=κ coth(κ H), quad v=r Q⋅∇η-∇⋅Q, quad
  b=(coth(κ H)-κ H\/sinh^2(κ H))/(2κ), quad a=r-κ^2 b. $
These profiles integrate to discharge $Q$, have zero divergence and no normal flow at the bed. Integration of their squared speeds gives $T=(a abs(Q)^2+b v^2)\/2$. At fixed $η$ vary $∫(T-Q⋅∇q)$ in $Q$ and integrate by parts. The resulting equations are
$ ∇q&=a Q+b v r ∇η+∇(b v), quad η_t=-∇⋅Q, \
  q_t&=-P+1/2 (a' abs(Q)^2+b' v^2)+b v r' Q⋅∇η-∇⋅(b v r Q), $
where primes denote depth derivatives. The last equation follows by varying $η$ at the stationary $Q$. Positivity of both squared-profile integrals gives unique recovery of $Q$. The deep limit $r=κ$, $a=κ\/2$, $b=1\/(2κ)$ recovers dSGN.

*Test the carrier.* Write $G=g+σ k^2\/ρ$. Linearisation of the last system gives $ω^2=G k^2\/(a(d)+b(d)k^2)$. At $k=κ$ the denominator is $r(d)$, giving $G κ tanh(κ d)$. In deep water the two predictions are
$ ω_"gKG"^2=G (κ^2+k^2)/(2κ), quad ω_"dSGN"^2=G (2κ k^2)/(κ^2+k^2). $
After division by $G$ both expressions have value $κ$ and derivative one at $k=κ$. At $k=2κ$ the frequency ratio is $5\/4$. This is a test of the limits of the approximation. For $κ d gt.eq.slant 1$ the solver warns above a relative spectral width of one quarter and in strict mode stops above one half.

*Keep time and space on equal terms.* In one horizontal dimension `multisymplectic_problem(p)` supplies the skew matrices in $M z_t+K z_x=∇_z S(z)$ for `PreissmannBox()`. For two variations $a,b$ the symmetry of the Hessian gives $∂_t (a⋅M b)+∂_x (a⋅K b)=0$ by subtraction. Give one column per node. Classical Serre uses $(H,φ,u,v,P,Q,R,s)$ as in #cite(<Chhay2016>,supplement:[Eqs. (2.2) to (2.4)]). The two deep systems use $(φ,η,u,γ,s,v)$ with $s=η_x$ and $γ=u v$. For dSGN see equation (4.8) of #cite(<Dutykh2017>). For gKG keep $v=κ φ$ as an auxiliary variable in the line reduction of equation (3.7) of #cite(<Dutykh2015>). These forms require pure gravity, zero damping and no noise.

== Uneven beds, multilayer flows, floating lids, and wave breaking <variable-bed-multilayer>

*Which height enters the head?* In the following constructors `bathymetry` gives the still-water depth $d(x,t)$, positive downwards. Thus $H=d+η$. The same raised bed that takes `topography=b` above takes `bathymetry` equal to the reference depth minus $b$ here. The hydrostatic equations `SaintVenant` of #cite(<SV1871>) conserve water and accelerate the current down the free-surface slope. With no drag they read
$ H_t+∇⋅(H u)=0, quad (H u)_t+∇⋅(H u⊗u)=-g H ∇η. $
A still lake has constant $η$ even when $H$ varies.

The rigid columns of `ModifiedShallowWater` (MSV) also follow the vertical motion of the bed, following #cite(<Clamond2014>), #cite(<Guinot2014>) and #cite(<Dutykh2013>,supplement:[Eqs. (3.1) and (3.2)]). On a line their vertical velocity is $v=-d_t-u d_x$. The second conserved variable is $U=u-v d_x$. Its flux contains $g η$,
$ H_t+(H u)_x=0, quad U_t+∂_x (g η+(u^2+v^2)\/2+v d_t)=0. $ <msv-fluxes>

#proposition[
  Consider a steady, frictionless current over a fixed bed. Suppose the upstream surface is at zero over a horizontal bed of depth $d_0$ and the upstream speed is $u_0>0$. Put $Z=H\/d_0$, $F=u_0\/sqrt(g d_0)$ and $m=1+d_x^2$. The wet branches satisfy
  $ Z^3-(d(x)/d_0+F^2/2) Z^2+F^2/2 m=0. $ <msv-steady-cubic>
]
#proof[
  Integrating @msv-fluxes in $x$ fixes the discharge $Q=H u=d_0 u_0$ and head $E=η+m u^2\/(2g)=u_0^2\/(2g)$. Substitute $η=H-d(x)$ and $u=Q\/H$. Multiplication by $H^2$ gives
  $ H^3-(E+d(x))H^2+A=0, quad A=m Q^2\/(2g). $
  Division by $d_0^3$ gives @msv-steady-cubic. Conversely a positive root fixes $u=Q\/H$ and $v=-u d_x$, so both fluxes have the specified values. Any smooth choice of that root solves the steady equations.

  For $A>0$ the function $H+A\/H^2$ tends to infinity at both ends of the positive half-line. Its derivative $1-2A\/H^3$ changes sign once at $H_c=(2A)^(1\/3)$. The minimum is $3 H_c\/2$. Thus for $L=E+d(x)>0$ there are two wet roots if $27A<4L^3$, a double root at equality and no wet root above this threshold. On the larger root $m u^2<g H$ and on the smaller one $m u^2>g H$. For zero discharge the only wet root is $H=L$ when $L>0$.
]

#figure(placement:none,block(width:145mm,height:55mm,{
  set text(size:9pt)
  let X(h) = (15+108*(h - 0.3))*1mm
  let Y(l) = (5+64*(1.5 - l))*1mm
  let xy(h) = (X(h),Y(h + 0.12625/(h*h)))
  let segment(a,b,pen) = place(top+left,line(start:a,end:b,stroke:pen))
  let mark(x,y,body) = place(top+left,dx:x,dy:y,body)
  let base = 0.5pt + navy
  segment((15mm,4mm),(15mm,Y(0.9)),base)
  segment((15mm,Y(0.9)),(135mm,Y(0.9)),base)
  for h in (0.4,0.6,0.8,1.0,1.2,1.4) {
    segment((X(h),Y(0.9)),(X(h),Y(0.9)+1mm),base)
    mark(X(h)-2mm,Y(0.9)+2mm,str(h))
  }
  for l in (0.9,1.125,1.5) {
    segment((14mm,Y(l)),(15mm,Y(l)),base)
    mark(2.8mm,Y(l)-1.5mm,box(width:10mm,align(right,str(l))))
  }
  mark(15mm,0mm,[Required head plus local depth (m)])
  mark(61mm,50mm,[Wet depth $H$ (m)])
  segment((15mm,Y(1.125)),(135mm,Y(1.125)),(paint:sea,thickness:1pt,dash:"dashed"))
  for j in range(105) {
    let h = 0.34 + j/100
    segment(xy(h),xy(h+0.01),1.2pt+navy)
  }
  for h in (0.424548,0.998326) {
    segment((X(h),Y(1.125)),(X(h),Y(0.9)),(paint:navy,thickness:0.6pt,dash:"dotted"))
    mark(X(h)-1mm,Y(1.125)-1mm,circle(radius:1mm,fill:navy))
  }
  mark(35mm,22mm,[Supercritical])
  mark(80mm,22mm,[Subcritical])
}),caption:[The solid curve gives $H+A\/H^2$ at $x=0$ on the bed $d=1+0.1 sin x$, where $d=1$ and $d_x=0.1$. Here $Q=0.5$, $E=0.125$ and $g=1$ in SI units. The dashed line gives the available $E+d=1.125$ m. At the two dots the discharge is the same. Lower the line to the minimum and the two currents merge.]) <msv-branches>

#remark[
  The coefficient of $-Z^2$ in equation (2.24) of #cite(<Dutykh2013>,supplement:[pp. 9771–9773]) and equation (4.87) of #cite(<Clamond2024>,supplement:[pp. 59–60]) contains $1$ where @msv-steady-cubic has $d(x)\/d_0$, and the corresponding remarks numbered 5 and 4.10 also drop the local depth. The corrected classical limit sets $m=1$ while retaining $d(x)\/d_0$. A horizontal tangent at the top of a bump does not restore the upstream depth.

  For a different bed, consider the profiles in their respective figures 2 and 4.16. Their data give $d_0=g=1$, $F=2$ and $d=1\/2$ at the summit in the stated units. The plotted $η=1\/2$ there gives $H=1$ and head $5\/2$ instead of $2$. The correct polynomial factors as $(Z-2)(Z^2-Z\/2-1)$. Its smaller positive root is $(1+sqrt(17))\/4$, so the local supercritical elevation is $(sqrt(17)-1)\/4$ metres. The current can indeed cross both flanks. With $t=(x\/2.5)^2$ between zero and one on the bump in their units, $L=2.5+t-t^2\/2$ and $m=1+0.64 t(1-t)^2$. Thus $4L^3 gt.eq.slant 62.5+37.5t$ while $27A lt.eq.slant 54+34.56t$.
]

*How fast does a disturbance travel?* In Section 3.1 of #cite(<Dutykh2013>) the speeds are correct. The eigenvectors printed on p. 9773 omit a slope factor in the variables $(H,U)$. The following calculation also works with a moving bed.

#proposition[
  Freeze $d$, $d_t$ and $d_x$ when differentiating the flux. Put $c=sqrt(g H\/m)$ and $w=sqrt(g H)sqrt(m)$. Right and left eigenvector matrices in order $u-c,u+c$ are
  $ R=mat(-H,H; w,w), quad
    L=1/2 mat(-1\/H,1\/w; 1\/H,1\/w). $ <msv-eigenvectors>
]
#proof[
  Eliminate $v$ to get $u=(U-d_t d_x)\/m$. The kinetic part of the second flux is $(m u^2-d_t^2)\/2$. Its derivative in $U$ is $u$ and that of the first flux is $H\/m$. Thus
  $ J=mat(u,H\/m;g,u), quad det(J-λ I)=(u-λ)^2-g H\/m. $
  Since $w\/m=c$ and $c w=g H$, multiplication gives $J(±H,w)^T=(u±c)(±H,w)^T$. The displayed rows of $L$ have unit pairing with the matching columns of $R$ and zero pairing with the other ones. Hence $L R=I$ and $L J=op("diag")(u-c,u+c)L$. The factor $sqrt(1+d_x^2)$ enters $R$ directly and $L$ reciprocally. Dropping it breaks the first row of the eigenvalue equation on any nonzero slope.
]

Return to the sinusoidal bed of @msv-branches. The two surfaces in @msv-section test the slope correction. At $x=0$ the hydrostatic choice $m=1$ gives the depths $1$ and $(1+sqrt(33))\/16$ metres. Accounting for vertical motion reduces the larger depth by about 1.7 mm and increases the smaller by about 3.0 mm. At the highest and lowest points the bed is horizontal and the two models agree.

#figure(placement:none,block(width:145mm,height:62mm,{
  set text(size:9pt)
  let pen = 0.45pt + navy
  let X(j) = (15+115*j/120)*1mm
  let Y(z) = (15 - 32*z)*1mm
  let segment(a,b,stroke) = place(top+left,line(start:a,end:b,stroke:stroke))
  let mark(x,y,body) = place(top+left,dx:x,dy:y,body)
  let profiles(j) = {
    let t = 3deg*j
    let d = 1 + 0.1*calc.sin(t)
    let l = 0.125 + d
    let a = 0.125*(1 + calc.pow(0.1*calc.cos(t),2))
    let angle = 2*calc.asin(calc.sqrt(27*a/(4*l*l*l)))/3
    let deep = l*(1+2*calc.cos(angle))/3
    let shallow = l*(1 - calc.cos(angle)+calc.sqrt(3)*calc.sin(angle))/3
    (deep - d, shallow - d, -d)
  }
  let chart = range(121).map(profiles)
  let strokes = (1.2pt+navy,1.15pt+sea,0.8pt+navy)
  segment((15mm,Y(0.17)),(15mm,Y(-1.2)),pen)
  segment((15mm,Y(-1.2)),(130mm,Y(-1.2)),pen)
  for z in (0,-0.5,-1) {
    segment((14mm,Y(z)),(15mm,Y(z)),pen)
    mark(2mm,Y(z)-1.6mm,box(width:11mm,align(right,str(z).replace("-","−"))))
  }
  for (j,tick) in ((0,$0$),(30,$π\/2$),(60,$π$),(90,$3π\/2$),(120,$2π$)) {
    segment((X(j),Y(-1.2)),(X(j),Y(-1.2)+1mm),pen)
    mark(X(j)-6mm,Y(-1.2)+2mm,box(width:12mm,align(center,tick)))
  }
  for i in range(3) {
    for j in range(120) {
      if i != 1 or calc.rem(j,4) != 3 {
        segment((X(j),Y(chart.at(j).at(i))),(X(j+1),Y(chart.at(j+1).at(i))),strokes.at(i))
      }
    }
    if i != 2 {
      mark(X(0)-0.9mm,Y(chart.at(0).at(i))-0.9mm,circle(radius:0.9mm,fill:navy))
    }
  }
  mark(1mm,1mm,[$z$ (m)])
  segment((24mm,3mm),(33mm,3mm),strokes.at(0))
  mark(35mm,1.4mm,[Subcritical surface])
  segment((80mm,3mm),(89mm,3mm),(paint:sea,thickness:1.15pt,dash:"dashed"))
  mark(91mm,1.4mm,[Supercritical surface])
  mark(132mm,45mm,[Bed])
  mark(137mm,54.5mm,[$x$ (m)])
}),caption:[Two steady surfaces over one period of the bed $z=-1-0.1 sin x$, computed from @msv-steady-cubic in metres with $Q=0.5$ m²/s, $E=0.125$ m and $g=1$ m/s². The dots at $x=0$ mark the elevations corresponding to the depths in @msv-branches. Each surface describes a separate current.]) <msv-section>

*Try both branches.* The example checks two predictions. The first is the octave ratio of @deep-variational. The second uses `msv_steady_flow` with discharge 0.5 square metres per second and head 0.125 metres above the reference surface. It checks both fluxes at every node of the sinusoidal bed.

#example("deep_bed")

The two depths at $x=0$ are the abscissae in @msv-branches. Raising the bed amplitude from 0.1 to 0.2 metres chokes this current. At the summit $L=0.925$ m falls below $3(0.25)^(1\/3)\/2$ m. A `DomainError` signals the missing root. The comparison option `datum=:depth` holds $H+m u^2\/(2g)$ constant and reproduces the depth convention in the printed cubics.

*Where is the velocity measured?* For a fully nonlinear, weakly dispersive column `FNWDBaseModel` takes a representative horizontal velocity. Choose `:sgn` for the mean, `:mei_lemehaute` for the bed velocity, `:aleshkov` for the gradient of the bed potential, `:peregrine` for the surface or `:nwogu` for a fraction `β` of the depth below the surface. Other than for the mean, continuity uses a corrected discharge and the acceleration includes the time derivative of that correction.

Use $u$ for the resulting depth average, $D=∂_t+u⋅∇$, $θ=∇⋅u$ and $Y=z+d$. In a weakly dispersive column with small horizontal vorticity, `subsurface_velocity(p, w, x, z)` reconstructs the profile of #cite(<Khakimzyanov2019>,supplement:[Eq. (1.54)]),
$ u(Y)&=u+(H\/2-Y)(∇(D d)+θ ∇d)+(H^2\/6-Y^2\/2)∇θ, \
  v(Y)&=-D d-Y θ, quad 0 lt.eq.slant Y lt.eq.slant H. $
Both horizontal corrections integrate to zero. The vertical velocity at $Y=0$ follows the moving bed. The last entry of the returned tuple is vertical.

The call `nonhydrostatic_pressure` returns the amounts $Π$ and $p_b$ to subtract from $g H^2\/2$ and $g H$ per unit density. The fields `integrated` and `bottom` have units of cubic metres and square metres respectively, each per second squared. For the depth average,
$ H D u=-g H ∇η+∇Π-p_b ∇d, quad
  Π=H^2 (A\/3+B\/2), quad p_b=H(A\/2+B), $
where $A=H(D θ-θ^2)$ and $B=D^2 d$. With $Υ=4+abs(∇d)^2$, the sufficient sign test of #cite(<Khakimzyanov2019>,supplement:[Eq. (2.16)]) for the scalar pressure solve is
$ 2(Υ-3)/(Υ H^3)+∇⋅((∇d)/(H^2 Υ)) gt.eq.slant 0. $
On a flat bed it gives $1\/(2 H^3)$. The call `well_posedness_monitor(p, w)` returns `coefficient`, `minimum`, `well_posed` and `Y` for $Υ$. A negative minimum invalidates this sufficient test. It cannot establish instability. With `pressure_solver=false` one may solve for the acceleration instead.

The variants of `ModifiedBoussinesq` share $H_t=-∇⋅(H u)$ and the flat linear speed $c_0\/sqrt(1+s^2\/3)$. They differ in the pressure. Write $Π=L r(A\/3+B\/2)$ and $p_b=L(A\/2+B)$. The choice `:consistent_peregrine` sets $L=H$, $r=d$, $A=D(d θ)$ and $B=D^2 d$ as in Appendix B of #cite(<Khakimzyanov2019>). The weakly nonlinear `:wnbm` sets $L=r=d$, $A=d ∂_t θ$ and $B=d_(t t)+2u⋅∇d_t+u_t⋅∇d$. The moving-bed form `:pelinovsky_zheleznyak` recovers $L=r=H$ and the full mean pressures above by equation (A.16) of the same book.

*Exchange a pressure solve for a fast wave.* The model `HyperbolicSGN` enlarges the system by two fields. With `variant=:favrie` the equations of #cite(<Favrie2017>,supplement:[Eq. (21) and Appendix B]) add pressure $-λ ξ(ξ\/H-1)\/3$ to the hydrostatic momentum flux and evolve
$ D ξ=w, quad H D w=-λ(ξ\/H-1). $
The last two rows of the homogeneous system in $(H,u,ξ,w)$ are material derivatives. Thus its characteristic polynomial in speed $a$ is
$ (a-u)^2 ((a-u)^2-g H-λ ξ^2\/(3H^2)). $
The material speed $u$ is repeated. For `:escalante` use the pressure evolution of #cite(<Escalante2019a>,supplement:[Eq. (4)]) with coefficient $3\/2$ and squared artificial speed $λ$. On a flat bed the linear values $X=ω^2$ solve
$ X^2-(g d k^2+f(k^2\/3+1\/d^2))X+g d k^2 f\/d^2=0, $
with $f=λ$ and $3λ$ respectively. The call `frequency` returns the smaller branch. Dividing by $f$ shows its convergence to the classical Serre law as $λ$ grows. Time stepping must still resolve the fast branch.

For a steepening front `AdaptiveMovingGrid(x)` holds a line with fixed endpoints. The call `adapt_grid!(grid, η, d)` redistributes points to give equal integrals of $1+α(abs(η_x)+abs(d_x))$ by default, following the equidistribution principle in equation (2.42) of #cite(<Khakimzyanov2019>). The call moves the nodes. Transfer the wave fields to the new nodes before differentiating again.

*Resolve the column or constrain the surface.* In `MultilayerNonhydrostatic` the material layers of #cite(<Popinet2020>,supplement:[Sections 3.5.2 and 3.6.2]) satisfy $∂_t h_j+∇⋅(h_j u_j)=0$. The layer index runs last, from bed to surface. Midpoint vertical momentum and incompressibility couple neighbouring interface pressures. For $n$ equal layers at rest, put $x=s\/n$ and $a=x\/(1+x^2\/4)$. Transferring the bed condition to the surface gives
$ r_0=0, quad r_(j+1)=(r_j+a)\/(1+a r_j), quad ω^2=g k r_n. $
One layer gives $c^2\/(g d)=1\/(1+s^2\/4)$. For fixed $s$ and large $n$ the addition law gives $r_n=tanh(n op("atanh")(a))$, tending to $tanh(s)$. Turning off `nonhydrostatic` restores the hydrostatic speed.

The model `PressurizedLid` holds a floating section at equilibrium. Give its full thickness in metres as `lid`, zero on open water. The draft is thickness times `density_ratio`. Under the hull $η$ equals minus the draft, so $∇⋅Q=-d_t$. Pressure enforces that constraint as in #cite(<Bosi2019>,supplement:[Eqs. (7) to (9)]). The option `dispersive=true` adds an exterior correction. This calculation holds the hull fixed throughout the passage of the wave.

== Where should dissipation start? <breaking-rules>

A single-valued surface cannot roll over. A criterion marks cells where the description may fail, and a closure decides how much momentum to mix. In @tutorial-breaking the same onset leaves two different crest heights. Query `breaking_model(p)` for the closure and `breaking_criterion(p)` for its rule. Both return `nothing` on a problem with no closure. The types and the queries come from WaterWaveBase.

For `breaking_onset(bm, η, H, u, dx, g)` give elevation $η$ and positive total depth $H$ in metres, velocity $u$ in m/s, spacing in metres and gravity $g$ in m/s². On a plane give velocity components and spacings in pairs. Centre the differences inside and use one-sided differences at the ends. For a stationary bed continuity gives the signed rise rate $R$. The other local inputs are the slope magnitude $S$, the long-wave speed $c$ and the cell Froude number $F$,
$ R=-∇⋅(H u), quad S=abs(∇η), quad c=sqrt(g H), quad F=abs(u)\/c. $

*Slope or rise.* The rule `KazoleaRicchiutoCriterion` adapts #cite(<Kazolea2018a>,supplement:[pp. 20–21]) and #cite(<Kazolea2024>,supplement:[section 2.4]). It flags $S gt.eq.slant S_0$, $R gt.eq.slant L$ or $F gt.eq.slant F_0$ for finite $F_0$. A rapid fall alone does not pass this signed rate test. The default slope is 0.35. The local speed test is off by default for eddy mixing and starts at 1.2 for the default roller. For age $a gt.eq.slant 0$ in seconds the ramp adapted from #cite(<Kennedy2000>,supplement:[pp. 40–41, (9)–(13)]) uses total depth here,
$ τ=min(1,a/(D sqrt(H\/g))), quad L=c ((1-τ) γ_0+τ γ_1), quad
  (γ_0,γ_1,D)=(0.65,0.15,5). $
After identifying one connected patch use its extremes to compute `zone_froude(H_max, H_min)`. The value $sqrt(r(r+1)\/2)$ for $r=H_max\/H_min$ describes the patch and equals one for a single cell. It need not equal $F$.

*Rise relative to the flow.* The call `DAlessandroCriterion()` uses the strict test of #cite(<DAlessandro2008>,supplement:[pp. 1177–1178, (14)–(15)]),
$ R>B, quad B=(c-u_"ref")/1.47. $
Supply `u_ref` in m/s for the reference level used by the model. The default is zero. A still-water `depth` $d$ gives the equivalent slope $B\/sqrt(g d)$.

*Flux at a crest.* Following #cite(<Barthelemy2018>,supplement:[pp. 473–476, (5.6)–(5.9)]), `BarthelemyBannerCriterion` compares a flux speed with the velocity $C$ of a tracked crest. Supply `crest_speed` as a signed speed or a nonzero horizontal pair. Give both excess pressure $p$ and positive energy density $E$ in Pa below the surface. At the surface omit both and take the factor $1+p\/E$ to be one. The default projection gives
$ I=(1+p\/E) (u⋅C)/(C⋅C), quad I>I_0, quad I_0=0.855. $
Choose `projection=:norm` for $abs(1+p\/E) abs(u)\/abs(C)$. Without a tracked crest use $u\/c$ on a line, signed towards increasing $x$, or $abs(u)\/c$ on a plane, before applying the pressure factor. Calm water gives zero. Crest speed can vary substantially (#cite(<Banner2014>)). The range 0.85 to 0.86 concerns deep and intermediate water. A depth average and a long-wave speed on a shoal require separate calibration.

*From the flag to the stress.* The field `detection` contains the criterion alone. The final mask `breaking` is also available as `indicator`. For `EddyViscosityBreaking` the viscosity $ν$ in m²/s vanishes off the mask. On it multiply $H$ and `viscosity_coeff` (default 0.2) by the following speed. Write $A(z)=min(1,max(0,z))$.
$ Q_"slope" &= max(A(R\/L-1) R, χ c S), \
  Q_"rise" &= max(A((R-B)\/B) max(R,0), c S), \
  Q_"crest" &= max((I-I_0)c, c S). $
Here $χ$ is one for a slope or Froude crossing and zero otherwise. For $L=0$ the first term becomes $max(R,0)$. For $B lt.eq.slant 0$ set the second activation factor to one. The last two speeds are local mixing choices for these rules. Without an explicit criterion the eddy rule uses the precision of the water fields. A supplied rule keeps its own precision in promotion. The eddy flux is $ν$ times the symmetric part of $∇(H u)$.

The roller adapts the compressive stress and virtual enstrophy of #cite(<Kazakova2019>,supplement:[pp. 568–570 and 578]). Write $q=∇⋅u$. Supply nonnegative enstrophy $φ$ in s⁻² or use $min(q,0)^2$. The additional flag $φ gt.eq.slant φ_0$ is off for the default infinite threshold. With friction $f=0.1$ by default set $ν_* = f H^2 sqrt(φ)$ in compression and zero otherwise. The returned `enstrophy_source` for transporting $H φ$ uses the virtual viscosity before masking,
$ 8 ν_* q^2\/H - λ H φ sqrt(φ), quad λ="decay". $
The roller sets $ν=ν_*$ on the final mask and zero elsewhere. Its isotropic stress has diagonal $4 H ν q$. Add the divergence of the returned `flux` to momentum. This call alone does not advance the water. The finite-volume solver uses these viscosities in a face flux as described in @finite-volume.
