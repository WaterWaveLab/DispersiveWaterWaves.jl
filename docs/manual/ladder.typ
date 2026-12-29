// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= A ladder of equations <ladder>

The equations of @equations keep every power of the elevation. A low wave does not need them all, and a short wave needs more than they give. Let us climb down by dropping terms, and then give each short wave its right speed. @ladder-table shows where the equations of the library stand.

#figure(kind:table,placement:none,{
  set par(justify:false)
  table(columns:(auto,1.15fr,1fr,1.15fr),align:left,
    table.header([],[*Through $(k d)^2$*],[*One term further*],[*For every $k$*]),
    [*One direction*],[Korteweg–de Vries, Benjamin–Bona–Mahony],[Kawahara],[Whitham],
    [*Products of two*],[Peregrine, BBM–BBM, Bona–Smith],[Nwogu, Beji–Nadaoka],[Dinvay, Hur–Pandey, Aceves-Sánchez],
    [*Every power of $η$*],[Serre, $β=0$],[Serre, $β=2\/15$],[Whitham–Green–Naghdi])
},caption:[Each row keeps more products of the fields than the one above. The columns tell how far the speed of small waves agrees with that of the full equations. For Nwogu's system the third term agrees nearly, since its number serves a whole range of lengths. The regularised equations of @regularised-section stand beside the ladder. All their small waves have one speed.]) <ladder-table>

One call changes the equation, and all others stay the same. The program sends a solitary wave 0.3 m high through four of them. Then it asks how wrong the speed of a small wave with $k d=3$ is.

#example("ladder")

The full equations give 3.563 m/s for this solitary wave. All four come within about one per cent, while the short wave tells them apart. In the first equation it even runs backwards.

== Two small numbers <two-numbers>

Let $a$ be the height of a long low wave and $λ$ its length. High water runs faster than low water by a part of the order $a\/d$, which steepens the front of the wave. Long waves run faster than short ones by a part of the order $(d\/λ)^2$, which spreads it. The ratio of the two effects is the number of #cite(<Ursell1953>,supplement:[pp. 685–687]),
$ "Ur"=(a\/d)/(d\/λ)^2=(a λ^2)/d^3. $ <ursell>
A wave with a small number spreads before it steepens. One with a large number steepens first. A solitary wave holds the two in balance. With its width at half height for $λ$, a low one has $"Ur"≈4.1$ by @classical-solitary, whatever its height.

*Problem 1. Which effect does a tsunami feel first?* A wave one metre high and 200 km long crosses 10 000 km of an ocean 4 km deep. How far does its crest get ahead because of its height, and how far does it fall behind because of its length?

*Answer.* The crest of a long wave has the speed $sqrt(g d)(1+3a\/(2d))$ by @simple-force below. It gains $3\/8000$ of the way, 3.75 km. A sine wave with $k d=2π⋅4\/200=0.126$ is slower than $sqrt(g d)$ by the part $(k d)^2\/6$, which makes 26 km. Both are small beside 200 km, and the second is seven times the first. An equation without products but with the right speed of small waves would do. The number of Ursell is 0.6.

== Products of two are enough for low waves <two-way-section>

Let $η\/d$ and $(k d)^2$ be small and of the same order. Keep the leading terms of each equation and those smaller by one order, and drop the rest.

*A velocity at one level.* Let $q$ be the velocity at the height $ζ d$ above the bed, $0⩽ζ⩽1$. With $f_0$ from @principle and $f=f_(0,x)$ the Laplace equation and the bed condition give the velocity $f-(z+d)^2 f_(x x)\/2$ at the height $z$. To the order we keep, this velocity at our level, its mean over the depth and the derivative of $ψ$ are
$ q=f-ζ^2/2 d^2 f_(x x),quad u=f-1/6 d^2 f_(x x),quad ψ_x=f-1/2 d^2 f_(x x). $
Eliminate $f$. In the small terms $f$ may be replaced by $q$, so that
$ u=q+1/2(ζ^2-1/3)d^2 q_(x x),quad ψ_x=q-1/2(1-ζ^2)d^2 q_(x x). $ <levels>
Put $u$ into the conservation of water @continuity and $ψ_x$ into the derivative of the second equation of @euler. The right side of that equation is about $η_t^2\/2$. Beside $g η$ it is smaller by two orders and drops out. With the surface tension of @tension we find
$ η_t+d q_x+(η q)_x+1/2(ζ^2-1/3)d^3 q_(x x x)&=0,\
  q_t+g η_x+q q_x-1/2(1-ζ^2)d^2 q_(x x t)-τ g d^2 η_(x x x)&=0. $ <one-level>

*Trading derivatives.* The leading terms alone say that $η_t≈-d q_x$ and $q_t≈-g η_x$. In a small term one of them may stand for the other,
$ d q_(x x x)≈-η_(x x t),quad q_(x x t)≈-g η_(x x x). $ <trade>
Split each of the two numbers in @one-level and trade one part,
$ 1/2(ζ^2-1/3)=a+b,quad 1/2(1-ζ^2)=c+d'. $ <four-numbers>
This gives the family of #cite(<Bona2002>,supplement:[pp. 285–286]),
$ η_t+d q_x+(η q)_x+a d^3 q_(x x x)-b d^2 η_(x x t)&=0,\
  q_t+g η_x+q q_x+(c-τ)g d^2 η_(x x x)-d' d^2 q_(x x t)&=0. $ <boussinesq-family>
Whatever the level and the trade, $a+b+c+d'=1\/3$.

#figure(kind:table,placement:none,{set par(justify:false);table(columns:(auto,auto,auto,auto,auto,auto,1fr),align:(left,center,center,center,center,center,left),
  table.header([*Name*],[$a$],[$b$],[$c$],[$d'$],[$ζ$],[*Source*]),
  [`:peregrine`],[0],[0],[0],[1/3],[0.577],[#cite(<Peregrine1966>,supplement:[p. 322, Eqs. (1) and (2)])],
  [`:bbm`],[0],[1/6],[0],[1/6],[0.816],[#cite(<Bona1998>,supplement:[p. 192, Eqs. (3) and (4)])],
  [`:bona_smith`],[0],[1/3],[$-1\/3$],[1/3],[1],[#cite(<Bona1976>,supplement:[p. 167])],
  [`:nwogu`],[$-0.0567$],[0],[0],[0.39],[0.469],[#cite(<Nwogu1993>,supplement:[p. 622, Eqs. (25a) and (25b)])],
  [`:beji_nadaoka`],[0],[0],[$-1\/15$],[2/5],[0.577],[#cite(<Beji1996>,supplement:[p. 694, Eqs. (6) and (7)])])},
  caption:[The systems that `Boussinesq(box, name)` knows, with the level of the velocity. By @levels the velocity at $ζ=1\/sqrt(3)$ is the mean over the depth. Any other four numbers may be given in place of a name.]) <named-systems>

*Small waves.* Put $η=hat(η)e^(i k(x-C_m t))$ and $q=hat(q)e^(i k(x-C_m t))$ into the linear terms. The two equations read
$ C_m (1+b(k d)^2)hat(η)=d(1-a(k d)^2)hat(q),quad C_m (1+d'(k d)^2)hat(q)=g(1-(c-τ)(k d)^2)hat(η), $
and their product is
$ C_m^2/(g d)=((1-a(k d)^2)(1-(c-τ)(k d)^2))/((1+b(k d)^2)(1+d'(k d)^2))=1-(1/3-τ)(k d)^2+…. $ <two-way-speed>
Every member of the family thus agrees with @two-tension-series in the second term. Beyond it the numbers decide. For $τ=0$ the system `:beji_nadaoka` has the speed @small-speed of the equations with $β=2\/15$, right in the third term as well, and `:peregrine` and `:bona_smith` have that of $β=0$. The level in #cite(<Nwogu1993>,supplement:[p. 625]) was chosen for the smallest mean error of the speed on waves longer than twice the depth. The library requires $b,d'⩾0$ and refuses numbers for which $C_m^2$ becomes negative on the grid.

== Waves that run one way <one-way-section>

A wave that runs one way into still water needs one equation only. We find it from its two extremes.

*Long waves of any height.* Without dispersion each level of such a wave runs at the speed $3sqrt(g H)-2sqrt(g d)$ and carries water at the velocity $u=2(sqrt(g H)-sqrt(g d))$, as @bore-section shows. Write $c_0=sqrt(g d)$. The flux of water is
$ H u=c_0 η+f(η),quad f(η)=c_0 d(2(H/d)^(3\/2)-(3H)/d+1)=c_0 (3/(4d) η^2-1/(8d^2) η^3+…). $ <simple-force>
Indeed $c_0+f'(η)=3sqrt(g H)-2sqrt(g d)$. The option `nonlinearity` takes one term of the series, `:quadratic`, two of them, `:cubic`, or the whole function, `:full`.

*Small waves of any length.* In the full equations each sine wave runs at the speed
$ C(k)=sqrt((g/k+(σ k)/ρ)tanh k d). $ <exact-speed>
Let $C$ also denote the operator that multiplies the wave of the wavenumber $k$ by this number. By the conservation of water the flux of a small wave is $C η$.

*Both.* For a low wave the two corrections to $c_0 η$ are small, and we neglect their product. Their sum gives
$ η_t+(C η+f(η))_x=0. $ <whitham-equation>
With $f=3c_0 η^2\/(4d)$ this is the equation of #cite(<Whitham1967a>,supplement:[pp. 22–23, Eqs. (67) and (68)]). When the waves are long as well, the first terms of
$ C(k)/c_0=1-μ_1 (k d)^2+μ_2 (k d)^4-…,quad μ_1=(1-3τ)/6,quad μ_2=19/360-τ/12-τ^2/8 $ <speed-series>
suffice, and derivatives take the place of the operator,
$ η_t+c_0 (η+3/(4d) η^2+μ_1 d^2 η_(x x)+μ_2 d^4 η_(x x x x))_x=0. $ <kawahara-equation>
Without $μ_2$ this is the equation first printed in #cite(<Boussinesq1877>,supplement:[p. 360, Eq. (283 bis)]) and derived with surface tension in #cite(<Korteweg1895>,supplement:[p. 428, Eq. (12)]), and with it that of #cite(<Kawahara1972>,supplement:[p. 260, Eq. (1)]), with the coefficients of #cite(<Dinvay2017>,supplement:[p. 1126, Eq. (1.4)]). The fifth derivative matters near $τ=1\/3$, where $μ_1$ vanishes. Far from there it does harm. By @fig-ladder the shorter waves of Kawahara's equation run faster and faster, and one of them keeps pace with the crest of any hump and takes its energy away.

*No wave runs backwards* when a derivative is traded as in @trade. For a wave that runs to the right $c_0 η_(x x x)≈-η_(x x t)$, giving the regularised model used for an undular bore in #cite(<Peregrine1966>,supplement:[p. 322, Eq. (3)]) and analysed in #cite(<Benjamin1972a>,supplement:[pp. 47–48]),
$ η_t+c_0 (η+3/(4d) η^2)_x-μ_1 d^2 η_(x x t)=0,quad C_m=c_0/(1+μ_1 (k d)^2). $ <bbm-equation>
Here every speed is positive, provided that $τ<1\/3$. The speed of Korteweg and de Vries is negative for $k d>sqrt(6)$ when $τ=0$.

#drawing("ladder",placement:none,width:99%,caption:[The speed of small waves in the equations that keep a few terms of it. BBM stands for Benjamin, Bona and Mahony. Peregrine's and the Bona–Smith system share the curve of $β=0$, and the system of Beji and Nadaoka that of $β=2\/15$.]) <fig-ladder>

The speeds are one per cent wrong at $k d=#number("kd_kdv")$ for Korteweg and de Vries, #number("kd_bbm") for Benjamin, Bona and Mahony, #number("kd_kawahara") for Kawahara, #number("kd_classical") for $β=0$, #number("kd_improved") for $β=2\/15$ and #number("kd_nwogu") for Nwogu.

*Do the two kinds of equations agree?* They do, to the order that both keep.

#proposition[Let $η$ solve the equation of Korteweg and de Vries. Then $η$ and
$ u=c_0 (η/d-η^2/(4d^2)+μ_1 d thin η_(x x)) $ <carried-velocity>
solve the equations of Peregrine with surface tension up to terms that these neglect.] <one-against-two>
#proof[Take $d=g=1$, and hence $c_0=1$. Write $≈$ when we drop products of three fields, products of two fields with two more derivatives and single fields with four more. The equation says that $η_t≈-η_x-3η η_x\/2-μ_1 η_(x x x)$, and $η_t≈-η_x$ in small terms. In the first equation of Peregrine
$ u_x+(η u)_x≈η_x-1/2 η η_x+μ_1 η_(x x x)+2η η_x=η_x+3/2 η η_x+μ_1 η_(x x x)≈-η_t. $
For the second, the derivative of @carried-velocity in time is
$ u_t≈η_t+1/2 η η_x-μ_1 η_(x x x)≈-η_x-η η_x-2μ_1 η_(x x x). $
With $u u_x≈η η_x$ and $u_(x x t)≈-η_(x x x)$ we get
$ u_t+η_x+u u_x-1/3 u_(x x t)-τ η_(x x x)≈(1/3-τ-2μ_1)η_(x x x)=0, $
since $μ_1=(1-3τ)\/6$.]

*Which velocity does the library return?* A state of these equations holds $η$ alone. The conservation of water gives the velocity, as the flux in @whitham-equation divided by $H$. In the units of the proof this is $(η+3η^2\/4+μ_1 η_(x x))\/(1+η)≈η-η^2\/4+μ_1 η_(x x)$, the velocity @carried-velocity.

== Every small wave at its own speed <every-speed>

Whitham's idea serves waves in both directions as well. Over a flat bed a small wave $ψ=hat(ψ)e^(i k x)$ of the full equations has the potential $ψ cosh(k(z+d))\/cosh(k d)$. Its flux through the surface is the linear Dirichlet–Neumann operator of #cite(<Craig1993>,supplement:[p. 75, Eq. (2.7)]),
$ cal(G)(0)ψ=k tanh(k d)ψ=-d(K ψ_x)_x,quad K(k)=tanh(k d)/(k d), $ <k-factor>
so that $K ψ_x$ is its velocity averaged over the depth. Take the products from long waves, where $K=1$. One may advance $q=K ψ_x$ or $q=ψ_x$, and smooth the products by $K$ or leave them alone. Without surface tension the three systems of the library are

#figure(kind:table,placement:none,table(columns:(auto,1fr,1fr),align:left,
  table.header([*Name*],[*Elevation*],[*Velocity*]),
  [`:dinvay`],[$η_t+d q_x+K(η q)_x=0$],[$q_t+g K η_x+K(q q_x)=0$],
  [`:hur_pandey`],[$η_t+d q_x+(η q)_x=0$],[$q_t+g K η_x+q q_x=0$],
  [`:aceves_sanchez`],[$η_t+d K q_x+(η q)_x=0$],[$q_t+g η_x+q q_x=0$]),
  caption:[The systems of `WhithamBoussinesq(box, name)`. Surface tension replaces $g$ by $g+σ k^2\/ρ$ in the linear terms. See #cite(<Dinvay2018>,supplement:[p. 249, Eqs. (1.3)–(1.6), and p. 253, Eqs. (3.16) and (3.17)]).]) <whitham-systems>

In all three $C_m^2=g d K(1+τ(k d)^2)=C(k)^2$. The products make them behave differently.

*Which waves grow over a hollow?* Let a long wave put the constant elevation $η_0$ and the constant velocity $q_0$ under a short one. We ask whether the short wave keeps its height.

#proposition[Let $d+η_0>0$. In the forms `:dinvay` and `:hur_pandey`, and in the systems @boussinesq-family with $b=d'⩾0$, $a⩽0$ and $c⩽τ$, no short wave grows over the constant state. In the form `:aceves_sanchez` with $η_0<0$ every wave with $K(k)< -η_0\/d$ grows, at a rate that tends to infinity with $k$.] <growth>
#proof[Let $S$, $P$ and $R$ multiply the wave of the wavenumber $k$ by the real numbers of @kept-table. The linear equations for a short wave of the speed $C_m$ over the constant state are then
$ (C_m-S q_0)hat(η)=S(P+η_0)hat(q),quad (C_m-S q_0)hat(q)=S R hat(η), $
and hence $(C_m-S q_0)^2=S^2 (P+η_0)R$. Here $R>0$ in every case. For `:hur_pandey` $P=d$, for `:dinvay` $P=d\/K⩾d$, and for the systems with four numbers $P=d(1-a(k d)^2)⩾d$. The right side is positive, both speeds are real, and the wave keeps its height. For `:aceves_sanchez` we have $S=1$, $P=d K$ and $R=g(1+τ(k d)^2)$. When $d K< -η_0$ one of the two speeds has the positive imaginary part $sqrt((-η_0-d K)R)$, and the wave grows at the rate $k sqrt((-η_0-d K)R)$. Since $K$ tends to zero as $k$ grows, this rate has no bound.]

A finer grid holds shorter waves, so that the answer of the last form gets worse as the grid gets finer. The solver looks for this at the start and refuses to run. As recalled in #cite(<Dinvay2018>,supplement:[p. 249]), the form is well posed when the elevation is positive everywhere at the start.

== Every power and every speed <every-power>

The two halves can be joined. Long waves of any height want the equations of @equations with $β=0$, and small waves of any length the speed $C(k)$. Let $F$ be an operator that multiplies the wave of the wavenumber $k$ by a number $F(k)$. Put $F u_x$ in place of $u_x$ in the action @action,
$ ℒ=1/2 H u^2+1/6 H^3 (F u_x)^2-1/2 g η^2+χ(H_t+(H u)_x), $
and vary as before. The integral of $H^3 (F u_x)(F(δ u)_x)$ is that of $-(F(H^3 F u_x))_x δ u$, since $F$ may pass from one factor of an integral to the other and commutes with the derivative. With $q=χ_x$ we find
$ η_t+(H u)_x&=0,quad H q=H u-1/3 (F(H^3 F u_x))_x,\
  q_t+(q u+g η-1/2 u^2-1/2 H^2 (F u_x)^2)_x&=0. $ <wgn-equations>
A small wave has $hat(q)=(1+(k d)^2 F^2\/3)hat(u)$, so that $C_m^2=g d\/(1+(k d)^2 F^2\/3)$. This is the exact $g d K$ when
$ F(k)^2=3/x^2 (x coth x-1)=sum_(n=1)^∞ 6/(x^2+n^2 π^2),quad x=k d. $ <strain-factor>
The series is that of $coth$. It shows that $F$ falls from one to zero as $k$ grows, because $sum 1\/n^2=π^2\/6$. For long waves $F^2=1-x^2\/15+…$, and the equations of Serre return. Dispersion-improving factors of this kind were introduced for two layers of water in #cite(<Duchene2016>), and the single-layer equations are written in #cite(<Duchene2017>,supplement:[p. 1059, Eq. (1.1), and p. 1060]). Surface tension enters as in @tension and multiplies $C_m^2$ by $1+τ(k d)^2$, as in the full equations.

== A front without crests <regularised-section>

What happens when no small wave has a speed of its own? The two numbers in @action are free. Take $γ=ε$ and $β=2ε$ with some $ε>0$. The calculation behind @small-speed then gives $c^2=g d(1+ε(k d)^2)\/(1+ε(k d)^2)=g d$ for every $k$, as in the shallow water equations. The terms with $ε$ still oppose a steep slope. These are the regularised equations of #cite(<Clamond2018>,supplement:[p. 240, Eqs. (18)–(25)]).

#drawing("front",placement:none,width:99%,caption:[A front of the height $0.2d$, seen from a frame that travels with a bore of this height. With $β=2\/15$ it breaks into crests. With $ε=1\/2$ it stays one front and becomes steeper. The last panel shows its steepest slope on three grids over 100 depths.]) <fig-front>

In @fig-front no crest forms, and the front keeps up with the bore. Yet it never comes to rest in the moving frame. There is a reason.

#proposition[Let $γ>0$ and $β⩾0$. A smooth depth $H(x-c t)>0$ that tends to $H_0$ far behind and to $d$ far ahead, with all derivatives tending to zero, solves the equations of motion only if $H_0=d$.] <no-front>
#proof[The conservation of water gives $H(c-u)=m$ with a constant $m$. If $m=0$, then $q=u=c$ everywhere, and the other equation says that $H-β(H^2 H''+H H'^2)\/2$ is constant. Its values far away are $H_0$ and $d$, which are thus equal. Let $m≠0$. The proof of @steady turns the other equation into
$ G H''+1/2 G_H H'^2=B-g H-m^2/(2H^2),quad G=(γ m^2)/H-β/2 g H^2, $
and a multiplication by $2H'$ and one integration into
$ G H'^2=p(H),quad p(H)=2B H-g H^2+m^2/H+B_1. $
Far away the left sides vanish. Hence $p$ and $p'=2(B-g H-m^2\/(2H^2))$ vanish at $H_0$ and at $d$. If the two depths were different, the polynomial $H p(H)$ of the third degree would have two double zeros.]

*Where does the energy go?* A bore loses energy at every moment, and a smooth solution keeps it. The contradiction is resolved in #cite(<Pu2018>,supplement:[pp. 1361–1363]): for every bore these equations have a travelling front with a vertical tangent at one point, and there it loses energy as the bore does. Finite-time formation of a vertical slope from smooth waves of arbitrarily small energy is proved in #cite(<Liu2019>,supplement:[pp. 4366–4367, Theorem 5.2]). The library follows the smooth motion alone. In our run the slope grew until the grid gave up. The three grids part near time 16, and beyond it the answer belongs to the grid. The last coefficients of the state show when to stop (@points).

*Is there a solitary wave?* The formula in #cite(<Clamond2018>,supplement:[p. 241, Eq. (30)]) takes the square root of a number that is negative near the crest. In @profile we have $m^2=g d^2 (d+a)$, so that $D(H)=ε(d^2 (d+a)-H^3)$ changes its sign between $d$ and $d+a$, and no smooth wave can pass that depth. As #cite(<Pu2018>,supplement:[p. 1361]) show, the solitary waves of these equations have a cusp.

== One theorem for every equation <one-theorem>

@constants gave four integrals for one family. Must we repeat the proof for each equation of the ladder? All of them that keep an energy have the same form. Let $S$ multiply the wave of the wavenumber $k$ by a positive number $S(k)$. Let $ℋ$ be an energy whose variation is
$ δ ℋ=integral_0^L (E δ η+Q δ q) dif x, $ <general-variation>
and which does not change when both fields move along $x$ by the same distance. The equations are
$ η_t=-S(Π Q)_x,quad q_t=-S(Π E)_x. $ <general-equations>
An equation for one direction has one field, $δ ℋ=integral E δ η dif x$ and $η_t=-S(Π E)_x$. The space $V$ and the projection $Π$ are those of @integrals.

#theorem[Every smooth solution of @general-equations keeps
$ integral_0^L η dif x,quad integral_0^L q dif x,quad integral_0^L η S^(-1)q dif x,quad ℋ. $
Every smooth solution of $η_t=-S(Π E)_x$ keeps $integral η dif x$, $integral η S^(-1)η dif x$ and $ℋ$.] <general-constants>
#proof[Every rate is the derivative of a periodic function, which gives the first two integrals. For the others note that $S$ and $S^(-1)$ commute with the derivative and may pass from one factor of an integral to the other, by the identity of Parseval.

_Energy._ Write $macron(E)=Π E$ and $macron(Q)=Π Q$. The rates lie in $V$, so that $E$ and $Q$ may be replaced by their projections,
$ (dif ℋ)/(dif t)=integral_0^L (macron(E)η_t+macron(Q)q_t) dif x=-integral_0^L (macron(E)S macron(Q)_x+macron(Q)S macron(E)_x) dif x. $
Integrate the first term by parts. It becomes $-integral macron(E)_x S macron(Q) dif x=-integral macron(Q)S macron(E)_x dif x$ and cancels the second. For one field the rate is $-integral macron(E)S macron(E)_x dif x$. The same step shows that it equals its own negative.

_The third integral._ Moving the fields by a distance $b_0$ does not change $ℋ$. The derivative at $b_0=0$ gives
$ integral_0^L (E η_x+Q q_x) dif x=0. $ <moved-state>
On the other hand
$ dif/(dif t) integral_0^L η S^(-1)q dif x=-integral_0^L (macron(Q)_x q+η macron(E)_x) dif x=integral_0^L (macron(Q)q_x+macron(E)η_x) dif x. $
The derivatives $q_x$ and $η_x$ lie in $V$, so that the bars may be dropped, and @moved-state gives zero. For one field
$ dif/(dif t) 1/2 integral_0^L η S^(-1)η dif x=-integral_0^L η macron(E)_x dif x=integral_0^L η_x E dif x=0.  $]

It remains to name the energy of each equation. For low waves in both directions it is
$ ℋ=1/2 integral_0^L (q P q+η R η+η q^2) dif x,quad E=R η+1/2 q^2,quad Q=P q+η q, $ <low-energy>
with two more operators $P$ and $R$, and small waves have the speed $C_m=S sqrt(P R)$. For one direction it is
$ ℋ=integral_0^L (1/2 η R η+Φ(η)) dif x,quad E=R η+f(η),quad Φ'=f,quad Φ(0)=0, $ <one-way-energy>
and $C_m=S R$.

#figure(kind:table,placement:none,{set par(justify:false);table(columns:(1.9fr,1fr,1fr,1.3fr),align:(left,center,center,center),
  table.header([*Equation*],[$S$],[$P\/d$],[$R$]),
  [Korteweg–de Vries, Kawahara, Whitham],[1],[],[$C_m$],
  [Benjamin–Bona–Mahony],[$1\/(1+μ_1 x^2)$],[],[$c_0$],
  [Boussinesq with $b=d'$],[$1\/(1+b x^2)$],[$1-a x^2$],[$g(1+(τ-c)x^2)$],
  [`:dinvay`],[$K$],[$1\/K$],[$g(1+τ x^2)$],
  [`:hur_pandey`],[1],[1],[$g K(1+τ x^2)$],
  [`:aceves_sanchez`],[1],[$K$],[$g(1+τ x^2)$])},
  caption:[The operators of @low-energy and @one-way-energy, with $x=k d$. In the first row $C_m$ is the speed that the equation gives to small waves.]) <kept-table>

A multiplication by $x^2$ stands for $-d^2 ∂_x^2$. For the Boussinesq systems the energy is thus
$ ℋ=1/2 integral_0^L (d q^2-a d^3 q_x^2+g η^2+(τ-c)g d^2 η_x^2+η q^2) dif x, $
and the third integral is $integral (η q+b d^2 η_x q_x) dif x$. When $b≠d'$, as in the systems of Peregrine, Nwogu, and Beji and Nadaoka, the equations do not have the form @general-equations. The program then returns the volume and the integral of $q$ alone.

*Every power.* The equations @wgn-equations have $S=1$. Their energy is
$ ℋ=1/2 integral_0^L (H u^2+1/3 H^3 (F u_x)^2+g η^2+(2σ)/ρ (sqrt(1+η_x^2)-1)) dif x. $ <wgn-energy>
#lemma[Its variation is @general-variation with $Q=H u$ and $E=q u+g η-u^2\/2-H^2 (F u_x)^2\/2-(σ\/ρ)(η_x\/sqrt(1+η_x^2))_x$.] <wgn-variation>
#proof[Multiply the first equation of @wgn-equations by $v$ in $V$ and integrate by parts,
$ a_F (u,v)=integral_0^L H q v dif x,quad a_F (u,v)=integral_0^L (H u v+1/3 H^3 (F u_x)(F v_x)) dif x. $
The kinetic part of $ℋ$ is $ℋ_1=a_F (u,u)\/2$. Vary $H$ and $q$ at a fixed $v$,
$ integral_0^L (u v+H^2 (F u_x)(F v_x))δ H dif x+a_F (δ u,v)=integral_0^L (q v thin δ H+H v thin δ q) dif x. $
Take $v=u$ and solve for $a_F (δ u,u)$. Then
$ δ ℋ_1 &=1/2 integral_0^L (u^2+H^2 (F u_x)^2)δ H dif x+a_F (δ u,u)\
  &=integral_0^L (q u-1/2 u^2-1/2 H^2 (F u_x)^2)δ H dif x+integral_0^L H u thin δ q dif x. $
The gravity part varies by $integral g η δ H dif x$, and @pull gives the variation of the last part.]

The test function $v=1$ shows that the integrals of $H u$ and $H q$ are equal. The volume, the integral of $q$, the momentum and the energy therefore stay constant for this member of the ladder too.

*Does the computer keep them?* The solver projects a product of up to five fields without any error (@truncated). All integrals above are then exact for the finite sums, up to rounding and the error of the time steps. Two terms are no such products, the function $f$ of `nonlinearity=:full` and the root in the surface tension. Their integrals become sums over the points of the grid. The energy with this sum is still exact, since the variation of the sum is what the solver projects. A grid breaks the freedom to move, so that the third integral changes by the small part of $f$ that the points cannot see.

*Momentum and energy of low waves.* For waves in both directions the program returns $ρ integral (d q+η S^(-1)q) dif x$ and $ρ ℋ$. For one direction it returns
$ ρ c_0 integral_0^L (η+3/(4d) η S^(-1)η) dif x,quad ρ g integral_0^L (1/2 η S^(-1)η+1/(2c_0) η R η+1/c_0 Φ(η)) dif x. $ <one-way-kept>
Each is a sum of constant integrals. The leading terms are those of the momentum $integral H u dif x$ and of the energy of the water, half of which is energy of motion in a low wave that runs one way. The terms with derivatives belong to each equation. With the velocity @carried-velocity the energy of the water is $ρ g integral (η^2+η^3\/(4d)) dif x$ up to smaller terms when $τ=0$. The equation of Korteweg and de Vries keeps $ρ g integral (η^2+η^3\/(4d)-d^2 η_x^2\/12) dif x$ alongside infinitely many higher conservation laws (#cite(<Miura1968>,supplement:[p. 1205])), and no constant integral of it does without the last term.

== The same wind for every equation <gusts>

Suppose we want to compare two equations in the same random wind. How strongly must the gusts of @noisy push each of them? Ask first what a pressure at rest does. In the water a pressure $P_a cos k x$ presses the surface down until weight and tension balance it, by $P_a cos k x\/(ρ G_k)$ with $G_k=g(1+τ(k d)^2)$. Every equation should answer in the same way.

Let $hat(Q)_k=C_q hat(q)_k$ and $hat(E)_k=C_η hat(η)_k$ be the linear fluxes of an equation for both directions. A gust that enters beside $hat(E)_k$ with the factor $C_η\/G_k$ meets this wish, since at rest the two must cancel. In place of @noisy the program therefore solves
$ dif hat(q)_k=(-i k hat(E)_k-ν_k hat(q)_k)dif t+C_η/G_k k s_k dif W_k. $ <general-noise>
The equations of Serre and those with $F$ are different. There the pressure enters the action @action, the factor is one, and $G_k=C_η$. With $β>0$ the surface is thus a little stiffer against short gusts than water is.

#proposition[In the linear equations about still water a wave with $ν_k>0$ and $ω=k sqrt(C_q C_η)$ settles to
$ chevron.l abs(hat(η)_k)^2 chevron.r=(s_k^2 ω^4)/(4ν_k G_k^2 (ν_k^2+ω^2)). $ <every-settled>
Of such a gust the part $ω s_k\/(2G_k)$ drives the waves to the right. An equation for one direction that receives this part settles to
$ chevron.l abs(hat(η)_k)^2 chevron.r=(s_k^2 ω^2)/(8ν_k G_k^2). $ <one-way-settled>] <every-sea>
#proof[For the first formula put $s_k C_η\/G_k$ in place of $s_k$ in @settled. For the second leave out the index and take $hat(r)=(hat(η)+sqrt(C_q\/C_η) hat(q))\/2$. The two linear equations give
$ dif hat(r)=-(i ω+ν)hat(r) dif t+1/2 sqrt(C_q/C_η) C_η/G k s dif W=-(i ω+ν)hat(r) dif t+(ω s)/(2G) dif W, $
because $k sqrt(C_q C_η)=ω$. The factor $e^(-i ω t)$ belongs to a wave that runs to the right, and the difference in place of the sum gives the one that runs to the left. For one direction the equation of $hat(η)$ is that of $hat(r)$. Itô's product rule gives $dot(I)=-2ν I+ω^2 s^2\/(4G^2)$ for $I=chevron.l abs(hat(η))^2 chevron.r$. This settles to the last formula.]

When the damping is weak, $ν_k$ much smaller than $ω$, one direction holds half the variance of both. The other half runs the other way.
