// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Water that also moves up and down <equations>

A wave can steepen when its high part catches up with lower water ahead. The water must also rise and fall. Its vertical inertia lets waves of different lengths travel at different speeds. A solitary crest balances these two effects.

== The full equations <full-water>

Take an inviscid, incompressible fluid without vorticity. Leave surface tension to @tension. The velocity is the gradient of a potential $Φ(x,z,t)$. Given the surface potential $ψ(x,t)$, find the flow from
$ Φ_(x x)+Φ_(z z)=0 quad (-d<z<η),quad Φ_z|_(z=-d)=0,quad Φ|_(z=η)=ψ. $
Write $cal(G)(η)ψ=(Φ_z-η_x Φ_x)|_(z=η)$ for the flux through the sloping surface per unit horizontal length. A particle stays on the surface and the pressure there is constant. In that order the conditions read
$ η_t=cal(G)(η)ψ, quad ψ_t+g η+1/2 ψ_x^2=(cal(G)(η)ψ+η_x ψ_x)^2/(2(1+η_x^2)). $ <euler>
These are the _full equations_ used for comparison, in one horizontal direction, in the canonical surface formulation of #cite(<Zakharov1968>,supplement:[p. 190]) and #cite(<Craig1993>,supplement:[p. 75, Eqs. (2.5a)–(2.5b)]). See also #cite(<Lannes2013>,supplement:[p. 5, Eq. (1.3)]) and the #link("https://waterwavelab.org/docs/WaterWaveBase/models.html")[models of WaterWaveBase]. The price of following the surface is solving for the flow beneath it at every instant.

== The motion of a column <column-section>

The bed lies at $z=-d$, the still water at $z=0$ and the surface at $z=η(x,t)$, so that the depth is $H=d+η$. The water is incompressible and has the constant density $ρ$. For a long wave give a whole column the horizontal velocity $u(x,t)$ (@fig-column). Denote its vertical velocity by $w$, distinct from the Julia state `w`. @symbol-table gathers the main symbols and their units.

#drawing("column",placement:none,width:80%,caption:[The assumption behind the equations. The horizontal velocity is the same over the whole depth. The vertical one then grows linearly from the bed, where it vanishes, to the surface.]) <fig-column>

Incompressibility, $u_x+w_z=0$, gives $w_z=-u_x$ at every height. No water passes the bed, so that $w=0$ at $z=-d$ and
$ w=-(z+d)u_x. $ <vertical>
The kinetic energy of the column, per unit of density and of area, and its potential energy above still water are
$ 1/2 integral_(-d)^η (u^2+(z+d)^2 u_x^2) dif z=1/2 H u^2+1/6 H^3 u_x^2,quad
  g integral_0^η z dif z=1/2 g η^2. $ <column-energy>
The term with $H^3$ accounts for the vertical motion.

== The equations from Hamilton's principle <principle>

A motion makes the time integral of kinetic less potential energy stationary among all motions that conserve the water. Choose a number $β⩾0$, put $γ=1\/3+β\/2$ and add the conservation of water with a multiplier $χ(x,t)$. The density of the action is
$ ℒ=1/2 H u^2+γ/2 H^3 u_x^2-1/2 g η^2-β/4 g H^2 H_x^2+χ(H_t+(H u)_x). $ <action>
At $β=0$ the energies are those of @column-energy. The two terms with $β$ add up to
$ β/4 (H^3 u_x^2-g H^2 H_x^2)≈β/4 d(η_t^2-g d thin η_x^2), $ <null-term>
where we used $η_t≈-d u_x$ for a low wave. This is the action of the wave equation $η_(t t)=g d thin η_(x x)$, which long low waves obey. Such a term has no effect on them at the leading order. What it changes is the speed of short waves and the motion of high ones, where the equations are not exact anyway, and $β$ can be chosen to make them better.

Vary $χ$, $u$ and $H$ one after the other, with variations that vanish near the ends of the period and at the first and the last instant. Integrate by parts so that no derivative falls on a variation. A period may begin anywhere, so that the equations hold at every $x$. They contain only derivatives of $χ$. The function $χ$ itself may grow by a constant over each period, as it does in a current.

*Water and velocity.* Varying $χ$ gives @continuity. Varying $u$ gives $H u δ u+γ H^3 u_x (δ u)_x-H χ_x δ u$. Integration by parts yields @variable with $q=χ_x$.

*Depth.* With $δ η=δ H$ the terms with $H$ vary by
$ (1/2 u^2+(3γ)/2 H^2 u_x^2-g η-β/2 g H H_x^2-u χ_x)δ H-β/2 g H^2 H_x (δ H)_x+χ thin (δ H)_t. $
The last two terms become $+β g(H^2 H_x)_x δ H\/2$ and $-χ_t δ H$. Since $(H^2 H_x)_x-H H_x^2=H^2 H_(x x)+H H_x^2$, the factor of $δ H$ vanishes when
$ χ_t+u χ_x+g η-1/2 u^2-(3γ)/2 H^2 u_x^2-β/2 g(H^2 H_(x x)+H H_x^2)=0. $ <bernoulli>
Differentiation in $x$ gives @second.

*How close is $q$ to $ψ_x$?* Write $f_0=Φ(x,-d,t)$. The bed condition and Laplace equation give $Φ≈f_0-(z+d)^2 f_(0,x x)\/2$ through two horizontal derivatives. Averaging $Φ_x$ gives $u≈f_(0,x)-H^2 f_(0,x x x)\/6$. Differentiating the surface value and eliminating the bed velocity to the same order gives
$ ψ_x≈u-H H_x u_x-H^2 u_(x x)\/3. $
Expanding the derivative in @variable gives
$ q=u-γ(3H H_x u_x+H^2 u_(x x)). $
The two coefficients thus agree through the first dispersive correction precisely when $3γ=1$, that is, when $β=0$. The integral of $q$ is called the circulation by analogy.

*The two numbers are free.* The calculation uses $β$ and $γ$ as they stand in @action and never the relation between them. This relation gives long low waves their right speed. @regularised-section makes another choice.

*History.* For the classical equations see #cite(<Serre1953a>,supplement:[p. 860, Eq. (22)]), #cite(<Su1969>,supplement:[p. 536, Eqs. (3), (4) and (8)]) and #cite(<Green1976>,supplement:[p. 244, Eqs. (4.27)–(4.31)]). The family is due to #cite(<Clamond2015c>,supplement:[pp. 249–250, Eqs. (29)–(41)]).

== Surface tension <tension>

A surface pulls along itself like a stretched skin. With the surface tension $σ$, in N/m, a piece of the length $sqrt(1+η_x^2) thin dif x$ holds the energy $σ sqrt(1+η_x^2) thin dif x$ per metre of crest. Take the excess over a flat surface, divided by the density, from the action @action. This adds
$ -σ/ρ (sqrt(1+η_x^2)-1),quad "with the variation"quad -σ/ρ (η_x (δ η)_x)/sqrt(1+η_x^2). $ <pull>
An integration by parts turns the variation into $(σ\/ρ)(η_x\/sqrt(1+η_x^2))_x δ η$.
The factor of $δ H$ in the last step above gains this term. The flux in @second therefore becomes
$ E=q u+g η-1/2 u^2-(3γ)/2 H^2 u_x^2-β/2 g(H^2 H_(x x)+H H_x^2)-σ/ρ (η_x/sqrt(1+η_x^2))_x. $ <whole-flux>
The fraction is the sine of the slope angle, and its derivative is the curvature. Under a crest, where the curvature is negative, the pressure rises. The full equations @euler gain the same curvature term with the opposite sign on the right of the equation for $ψ$.

The Bond number $τ=σ\/(ρ g d^2)$ compares surface tension with gravity. Water at 20 °C has $σ=0.073$ N/m and $ρ=998$ kg/m³. Then $τ=7.5×10^(-6)$ in one metre of water, $τ=0.075$ in one centimetre and $τ=1\/3$ at 4.7 mm. In deeper water the term matters only for the shortest ripples, whereas in thin layers with $τ>1\/3$ solitary waves become depressions, as observed on mercury by #cite(<Falcon2002>).

== One velocity for each state <one-velocity>

The state holds $η$ and $q$. Does it determine $u$? Multiply @variable by a function $v$ of period $L$ and integrate by parts. The equation becomes
$ a_H (u,v)=integral_0^L H q v dif x quad "for every" v,quad a_H (u,v)=integral_0^L (H u v+γ H^3 u_x v_x) dif x. $ <weak>

#proposition[Let $H$ be smooth and periodic with $H⩾H_min>0$ and let $q$ be smooth and periodic. Then @weak has exactly one solution $u$, and $u$ is smooth.] <unique-velocity>
#proof[The form $a_H$ is symmetric, and
$ a_H (u,u)⩾H_min integral_0^L u^2 dif x+γ H_min^3 integral_0^L u_x^2 dif x. $ <coercive>
On the space of periodic functions with square integrable first derivative it is therefore bounded, since $H$ is bounded above, and coercive. The right side of @weak is a bounded linear functional of $v$. The theorem of Lax and Milgram gives one solution $u$ in this space. By @weak the weak derivative of $γ H^3 u_x$ is $H(u-q)$, which is square integrable. Hence $H^3 u_x$ is continuous with a square integrable derivative, and division by the smooth positive $H^3$ gives the same for $u_x$. Differentiating the equation repeatedly gives every further derivative.]

The same bound proves uniqueness for finite sums. The solver checks the depth on the finer grid of $M$ points used for products (@truncated) and stops if it finds a dry point.

*How long does the solution exist?* Inverting for $u$ is only one step. For classical Serre on the line, #cite(<Israwi2011>,supplement:[p. 86, Definition 1, and p. 89, Theorem 1]) proves local existence and uniqueness for initial elevation in the Sobolev space $H^ι (RR)$ and velocity in $H^(ι+1) (RR)$, $ι>3\/2$, with depth bounded away from zero. Here $H^ι$ denotes a Sobolev space, with no connection to the depth $H$. Its norm measures the square integral of the Fourier transform weighted in amplitude by $(1+k^2)^(ι\/2)$. In the shallow water scaling of that theorem the lifespan is at least a constant divided by the amplitude parameter. This result does not cover every $β$ or guarantee a smooth solution for all time.

== Small waves choose β <small-waves>

Linearise about still water, $η=hat(η) e^(i k(x-c t))$ and likewise $u$ and $q$. From @variable, $hat(q)=(1+γ(k d)^2)hat(u)$. From @continuity and @second, $c hat(η)=d hat(u)$ and $c hat(q)=g(1+β(k d)^2\/2)hat(η)$. Hence
$ c^2/(g d)=(1+β(k d)^2\/2)/(1+(1\/3+β\/2)(k d)^2). $ <small-speed>
The waves of the full equations have $c^2\/(g d)=tanh(k d)\/(k d)$. In powers of $k d$ the two are
$ "here" quad &1-(k d)^2/3+(1/9+β/6)(k d)^4-(1/27+β/9+β^2/12)(k d)^6+…,\
  "full" quad &1-(k d)^2/3+2/15 (k d)^4-17/315 (k d)^6+…. $ <two-series>
The second terms agree for every $β$. The third ones agree for $β=2\/15$, which leaves a difference of $(k d)^6\/1575$. @fig-speed compares the speeds.

#drawing("speed",placement:none,width:99%,caption:[The speed of small waves and its error. The hydrostatic speed is $sqrt(g d)$. The classical equations stay within one per cent up to $k d=#number("kd_classical")$, the improved ones up to $k d=#number("kd_improved")$, a wave less than three depths long.]) <fig-speed>

#example("speed")

At a wave four depths long the classical equations are 3.06 per cent too slow and the improved ones 0.19 per cent too fast. The call #name("frequency") gives $ω=abs(k)c$ for any wavenumber, whether it fits the box or not. Put $x=abs(k)d$. For $x>1$ divide the numerator and denominator of @small-speed by $x^2$ and square the reciprocal. This avoids forming a large square. In both cases multiply the square root of the ratio by $x sqrt(g\/d)$ to get $ω$.

*With surface tension* the linear flux of $q$ gains $-(σ\/ρ)η_(x x)$. The numerator of @small-speed becomes $1+(β\/2+τ)(k d)^2$, while the full equations have $c^2\/(g d)=(1+τ(k d)^2)tanh(k d)\/(k d)$. In powers of $k d$ the two are
$ "here" quad &1-(1/3-τ)(k d)^2+γ(1/3-τ)(k d)^4-…,\
  "full" quad &1-(1/3-τ)(k d)^2+(2/15-τ/3)(k d)^4-…. $ <two-tension-series>
The second terms still agree for every $β$. The third ones agree for $γ=(2-5τ)\/(5-15τ)$, that is, for
$ β=2/(15(1-3τ)),quad 0⩽τ<1/3. $ <best-beta>
In one centimetre of water this gives $β=0.172$ in place of $0.133$.

*Negative values.* For $-2\/3<β<0$ the numerator of @small-speed changes its sign at $(k d)^2=-2\/β$ and the denominator does not. Shorter waves would then grow in still water, the faster the shorter they are. Below $-2\/3$ the denominator itself vanishes, at $(k d)^2=-1\/γ$. The library refuses every negative $β$.

*Stiffness.* For $β=0$ the frequency $ω=abs(k)c$ stays below $sqrt(3g\/d)$ for every positive wavenumber. For $β>0$ it grows like $k sqrt(g d β\/(2γ))$. The default time stepper follows free waves exactly (@steps). Interactions and a strong current that carries short waves along can still limit the step.

== Four integrals that stay constant <integrals>

Without losses and wind a smooth periodic solution keeps four integrals. One of them is
$ ℋ(η,q)=1/2 integral_0^L (H u^2+γ H^3 u_x^2+g η^2+β/2 g H^2 H_x^2) dif x, $ <energy>
the energy per unit of density. We keep time continuous.

For the space $V$ of smooth periodic functions take the projection $Π$ to be the identity. On $n$ points put $N=floor((n-1)\/2)$. Let $V$ contain the Fourier sums with wavenumbers up to $k_N=2π N\/L$ in modulus. Here $Π$ discards higher modes. In either space $V$ constants, derivatives and translates stay in $V$. Products can leave it. The projection is symmetric under integration and commutes with translations and differentiation.

Take $η,q,u$ and the test functions $v$ in @weak from $V$. Project the fluxes,
$ η_t=-(Π Q)_x,quad q_t=-(Π E)_x,quad Q=H u. $ <projected>

#lemma[For variations $δ η$ and $δ q$ in $V$ the energy varies by
$ δ ℋ=integral_0^L (E δ η+Q δ q) dif x. $ <gradient>] <variation>
#proof[The kinetic part is $T=a_H (u,u)\/2$. The variation of @weak at a fixed $v$ is
$ integral_0^L (u v+3γ H^2 u_x v_x)δ H dif x+a_H (δ u,v)=integral_0^L (q v thin δ H+H v thin δ q) dif x. $
Take $v=u$ and solve for $a_H (δ u,u)$. Then
$ δ T &=1/2 integral_0^L (u^2+3γ H^2 u_x^2)δ H dif x+a_H (δ u,u)\
  &=integral_0^L (q u-1/2 u^2-(3γ)/2 H^2 u_x^2)δ H dif x+integral_0^L H u thin δ q dif x. $
The potential part varies by
$ &integral_0^L (g η δ H+β/2 g H H_x^2 δ H+β/2 g H^2 H_x (δ H)_x) dif x\
  &quad=integral_0^L (g η-β/2 g(H^2 H_(x x)+H H_x^2))δ H dif x, $
after an integration by parts of the last term. The sum is @gradient, since $δ H=δ η$.]

#theorem[As long as the depth stays positive, every smooth solution of @projected keeps the integrals
$ integral_0^L η dif x,quad integral_0^L q dif x,quad integral_0^L H u dif x=integral_0^L H q dif x,quad ℋ. $] <constants>
#proof[The rates of $η$ and $q$ are derivatives of periodic functions, so that their integrals over a period vanish. This gives the first two. For the energy use @gradient with the rates themselves, which lie in $V$, and the symmetry of $Π$,
$ (dif ℋ)/(dif t) &=integral_0^L (E η_t+Q q_t) dif x=-integral_0^L ((Π E)(Π Q)_x+(Π Q)(Π E)_x) dif x\
  &=-integral_0^L ((Π E)(Π Q))_x dif x=0. $
#block(breakable:false)[The momentum follows from translations. Moving a state by a distance $b_0$ along $x$ does not change $ℋ$. The derivative in $b_0$ is therefore zero. By @gradient it is, at $b_0=0$,
$ integral_0^L (E η_x+Q q_x) dif x=0. $
On the other hand $integral H q dif x=d integral q dif x+integral η q dif x$, where the first term is constant, and
$ dif/(dif t) integral_0^L η q dif x=-integral_0^L ((Π Q)_x q+η(Π E)_x) dif x=integral_0^L (Q q_x+E η_x) dif x=0, $
since $q_x$ and $η_x$ lie in $V$. The test function $v=1$ in @weak shows that $integral H u dif x=integral H q dif x$.]]

*With surface tension* add the integral of $(σ\/ρ)(sqrt(1+η_x^2)-1)$ to the energy $ℋ$. By @pull its variation is the integral of the new part of $E$ times $δ η$, so that @variation holds for the whole flux @whole-flux. The proof of the theorem uses nothing else than this lemma and the translations, and the four integrals stay constant.

The call #name("conserved_quantities") gives volume including the still water, circulation, momentum and energy. The last two include the density, one by default.

#example("own")

A heap of water without any velocity breaks up into waves that run both ways. After twelve seconds the volume is the same to the last digit and the energy to one part in a million.

*Time reversal.* Change the signs of $t,u,q$ together. The equations still hold. At fixed depth @variable is linear in $u$. Thus #name("reverse_flow!") need only negate $q$. The operation requires zero damping and noise. Take $d=1$ m, $g=9.81$ m/s², $β=2\/15$ and a solitary wave 0.5 m high at 20 m on 257 points over 60 m. Twice run for 5 s at `rtol=1e-10` and reverse. The largest return errors at the nodes are #number("returnLevel") m and #number("returnFlow") m/s. This tests the return. Use @points to test the distance travelled.

== Losses and a random wind <losses>

The library can damp the waves and force them at random. With damping rates $ν_k$ and noise amplitudes $s_k$ for the wavenumbers $k>0$, each Fourier coefficient of the two fields obeys
$ dif hat(η)_k=(-i k hat(Q)_k-ν_k hat(η)_k)dif t,quad
  dif hat(q)_k=(-i k hat(E)_k-ν_k hat(q)_k)dif t+k s_k dif W_k, $ <noisy>
where $W_k$ are independent complex Brownian motions with $chevron.l abs(W_k (t))^2 chevron.r=t$. The mean level and the mean of $q$ are left alone. Angle brackets denote the mean over realisations. The noise is that of a random pressure on the surface, divided by the density, and $s_k$ has the unit m²/(s√s). The pressure gradient gives $-i k$. Absorb $-i$ into $W_k$. A right angle preserves its law since the components are independent centred Gaussians of equal variance. Negative modes use conjugate increments.

#proposition[In the linear equations about still water, a wave with $ν_k>0$ settles to
$ chevron.l abs(hat(η)_k)^2 chevron.r=(s_k^2 ω^4)/(4ν_k C_η^2 (ν_k^2+ω^2)),quad C_η=g(1+(β/2+τ)(k d)^2), $ <settled>
where $ω=k c$ is the frequency from @small-speed. When every wave is damped and the mean level is zero, the mean square elevation is twice the sum over $k>0$.] <sea>
#proof[Write $ν$, $s$ and $W$ without the index. In the linear equations $hat(Q)_k=C_q hat(q)_k$ with $C_q=d\/(1+γ(k d)^2)$ and $hat(E)_k=C_η hat(η)_k$, and $ω^2=C_q C_η k^2$. Put $X=sqrt(C_q) thin hat(q)_k$ and $Y=sqrt(C_η) thin hat(η)_k$. Then
$ dif X=(-i ω Y-ν X)dif t+sqrt(C_q) thin k s dif W,quad dif Y=(-i ω X-ν Y)dif t. $
Let $I_X=chevron.l abs(X)^2 chevron.r$, $I_Y=chevron.l abs(Y)^2 chevron.r$, $J="Im"chevron.l X overline(Y) chevron.r$ and $f=C_q k^2 s^2$. The independent noise increment has zero mean and mean square modulus $dif t$. Cross terms with the old state vanish on averaging. Its square contributes $f dif t$ to $I_X$. This is Itô’s product rule (compare #cite(<Gardiner2004>,supplement:[pp. 96–98 and 106–107])), giving
$ dot(I)_X=-2ω J-2ν I_X+f,quad dot(I)_Y=2ω J-2ν I_Y,quad dot(J)=ω(I_X-I_Y)-2ν J. $
The eigenvalues $-2ν$ and $-2ν±2i ω$ have negative real parts. At equilibrium $J=ν I_Y\/ω$ and $I_X-I_Y=2ν^2 I_Y\/ω^2$. Adding the first two equations gives $2ν(I_X+I_Y)=f$, hence $I_Y=ω^2 f\/(4ν(ω^2+ν^2))$. Use $C_q k^2=ω^2\/C_η$ and $I_Y=C_η chevron.l abs(hat(η)_k)^2 chevron.r$ to get @settled. The two signs of $k$ contribute equally by reality and Parseval's identity.]

The proof uses of the equations only the two positive numbers $C_q$ and $C_η$. @gusts takes it to every other equation of the library.

#example("random")

The generator `Xoshiro(1)` uses seed one. The last 300 s give 0.051 m in Julia 1.13.5 and 0.052 m in 1.10.14, against 0.0514 m from linear theory. Use a fixed step and repeat the seed on the same Julia version.

== Symbols and units <symbols>

#figure(kind:table,placement:none,notation(),caption:[Units for `depth=1, gravity=9.81`. The unit 1 marks a pure number. With `depth=1` alone use $d$, $sqrt(d\/g)$ and $sqrt(g d)$ for length, time and velocity.]) <symbol-table>
