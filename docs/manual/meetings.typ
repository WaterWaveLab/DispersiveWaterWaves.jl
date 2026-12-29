// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= When waves meet <meetings>

Two solitary waves that run against each other pass and lose a little time. A fast wave that overtakes a slow one can share a crest with it for much longer. A front of water breaks up into many crests. Let us follow all three motions.

== Two waves of different heights <unequal>

Add the elevations and the velocities, then find $q$ from the combined depth. Here a crest 0.2 m high moves to the right and one 0.1 m high to the left.

#example("meet")

#drawing("profiles",placement:none,width:96%,caption:[The waves of the program on one metre of water. Follow the taller crest from left to right. The crests merge near 9 s and reappear in reverse order.]) <fig-profiles>

@fig-profiles follows the two crests. The first number of the program is the highest elevation on the sampled grid. The second comes from the following law. Measure lengths in depths and times in units of $sqrt(d\/g)$, so that $d=g=1$. For small incident heights $a,b$ in a fixed ratio the formal expansion gives
$ η_max=a+b+(a b)/2+(6-15β)/16 a b(a+b)+…. $ <meeting-law>
Equal heights recover the cubic in @climb-law. For $β=0$ even unequal heights give the coefficients of the full equations in #cite(<Su1980>,supplement:[p. 519, Eq. (59a)]). @climb-theorem explains why, for every equation at once.

*Problem 4. Where do the free paths cross?* In the program the two crests start 60 m apart. Predict the crossing time without interaction. Would a wall halfway between them reproduce the meeting?

*Answer.* The closing speed is $sqrt(9.81)(sqrt(1.2)+sqrt(1.1))$ m/s. The free paths cross at about 8.93 s, a little to the right of the midpoint. The unequal incident waves lack the symmetry needed for a wall.

== One wave overtakes another <overtaking>

The two waves now run the same way. The program prints the highest sampled level at times 0, 100 and 200. The first level is 0.499 because the crest lies between two points. Watch the high crest shrink and recover.

#example("overtake")

#drawing("overtaking",placement:none,width:99%,caption:[A crest of height $0.5d$ catches one of height $0.1d$. In the left panel time runs upwards. Each trace starts at its own time. The right panel magnifies the wake. Both use the mean speed as a moving frame, 1601 points and $β=0$.]) <fig-overtaking>

#figure(kind:table,placement:none,numbers-table("overtaking",compact:true),caption:[Heights in depths before and at time 260. The shift is the distance ahead of a crest travelling alone.]) <overtaking-table>

The high wave comes out ahead and the low one behind (@fig-overtaking and @overtaking-table). The change of height during overtaking resembles that in the computed periodic train of #cite(<Zabusky1971>,supplement:[p. 820]). The heights here recover to within one part in three hundred. Behind them the trough reaches $-0.00069d$. Repeating the profile on 801 points changed it by less than $2 times 10^(-11)d$ over the interval shown.

== A front breaks up <bore-section>

Let the water behind a front have a depth $H_0>d$. In this computation a train of oscillations develops near the steep front. Such a train is called an _undular bore_. The program prints the highest elevation at the times 25, 50 and 100 for a front of height $0.2d$.

#example("bore")

*Why give the water this velocity?* Drop dispersion in @variable and @second. This gives $q=u$, $u_t+u u_x+g H_x=0$ and @continuity. Put $c=sqrt(g H)$. Then $c_t+u c_x=-c u_x\/2$ and $g H_x=2c c_x$. Adding and subtracting gives the Riemann invariants of #cite(<Whitham1974>,supplement:[p. 456, Eqs. (13.79)–(13.80)]),
$ (∂_t+(u±c)∂_x)(u±2c)=0. $
For a rightward simple wave keep $u-2c$ at its value $-2sqrt(g d)$ in still water. Thus $u=2(sqrt(g H)-sqrt(g d))$ and the other speed is $u+c$. This explains the initial condition before dispersion forms the crests.

The box is periodic, so that the raised water must end somewhere. A gentle slope at its rear end sends hardly any waves into the front. The upper end of this slope runs with the speed $3sqrt(g H_0)-2sqrt(g d)$, faster than the first crest, so that the level between them must be long enough for the whole run. The program samples ten thousand intervals, since the crest may stand between two points. @fig-bore shows how a front breaks into crests and how the first of them grows.

#drawing("bore",placement:none,width:99%,caption:[On the left a front of height $0.2d$ at three times. Positions are measured from the initial front. On the right the first crest above still water, divided by the value of @first-crest.]) <fig-bore>

*How high does the first crest become?* Treating the train as a wave whose height and length change slowly, #cite(<El2006>,supplement:[pp. 9–10, Eq. (54)]) assume a certain form of its two ends and find, for $β=0$, the height $a=α d$ of the first crest from
$ H_0/d (1+α)^(-1\/4)-(3/(4-sqrt(1+α)))^(21\/10) (2/(1+sqrt(1+α)))^(2\/5)=0. $ <first-crest>

#figure(kind:table,placement:none,numbers-table("bore"),caption:[Height of the first crest above still water in depths, for $β=0$. The first column is $H_0\/d$, and times are in units of $sqrt(d\/g)$. The longer run uses 6751 points over 2700 depths.]) <bore-table>

At the last few readings the first crest is still rising. At $t=1000$ it stands 0.6, 2.5 and 4.5 per cent above the formula for $H_0=1.2d$, $1.3d$ and $1.4d$, respectively. A similar excess was observed for water released by a dam in #cite(<Pitt2018>,supplement:[p. 75, figure 18]). The formula is the result of a formal theory. Use it as an estimate, and the computation for a number.

*Problem 5. How much room does the front need?* For $H_0=1.2d$, take the height at time 1000 in @bore-table as a guide. If the leading wave travelled like a solitary wave of that height, how much ground would the upper edge of the rear slope gain in 1000 time units?

*Answer.* In units of $sqrt(g d)$ the edge speed is $3sqrt(1.2)-2≈1.286$ and the estimate for the crest is $sqrt(1+0.4045)≈1.185$. The difference gives about 101 depths. This estimate assumes constant speeds. Allow for a slower crest as the train forms and repeat with a longer level stretch. The calculation in the table starts with a thousand depths between the centres of the two slopes.

== Why do the equations disagree at a wall? <climb-theorem>

Send the same low wave against the same wall in two equations of @ladder. The climbs begin with the same two terms and part in the third. One theorem gives this term for every equation that carries waves both ways, and for the water itself. Take $d=g=1$ and no surface tension. Up to smaller terms each of these systems has the form
$ η_t+(q+m_1 q_(x x)+m_2 q_(x x x x)+η q+f_1 η q_(x x)+f_2 η_x q_x+f_3 η_(x x) q)_x&=0,\
  q_t+(η+(1/3-m_1)η_(x x)+n_2 η_(x x x x)+1/2 q^2+g_1 q q_(x x)+g_2 q_x^2+g_3 η η_(x x)+g_4 η_x^2)_x&=0. $ <general-system>
The two numbers in front of $q_(x x)$ and $η_(x x)$ add up to $1\/3$, since all of them give the speed $1-(k d)^2\/6+…$ to small waves.

#theorem[Let two solitary waves of small heights $a$ and $b$ in a fixed ratio run against each other. The formal expansion in the heights gives
$ η_max=a+b+(a b)/2+c_3/2 a b(a+b)+…,quad c_3=1/2 (1-3m_1-3(g_1+g_2)+3(g_3+g_4)). $ <general-climb>
At a wall $η_max=2a+a^2\/2+c_3 a^3+…$.] <universal-climb>

The numbers $m_2$, $n_2$ and $f_1,f_2,f_3$ do not matter. Only the flux of $q$ and one number of the flux of water decide.

#figure(kind:table,placement:none,table(columns:(1.75fr,1fr,1.2fr,1fr,1fr),align:(left,center,center,center,center),
  table.header([*Equations*],[$m_1$],[$g_1, thin g_2$],[$g_3, thin g_4$],[$c_3$]),
  [Full equations],[1/3],[$0, -1\/2$],[0, 0],[3/4],
  [Serre with $β$],[$γ$],[$0, -3γ\/2$],[$-β, -β\/2$],[$3\/4-15β\/8$],
  [Whitham–Green–Naghdi],[1/3],[$0, -1\/2$],[0, 0],[3/4],
  [`:hur_pandey`],[0],[0, 0],[0, 0],[1/2],
  [`:aceves_sanchez`],[1/3],[0, 0],[0, 0],[0],
  [`:bbm`],[1/6],[1/6, 1/6],[0, 0],[$-1\/4$],
  [`:peregrine`],[0],[1/3, 1/3],[0, 0],[$-1\/2$],
  [`:dinvay`],[0],[1/3, 1/3],[0, 0],[$-1\/2$],
  [`:nwogu`],[$-17\/300$],[39/100, 39/100],[0, 0],[$-117\/200$],
  [`:beji_nadaoka`],[0],[2/5, 2/5],[0, 0],[$-7\/10$],
  [`:bona_smith`],[1/3],[1/3, 1/3],[0, 0],[$-1$]),
  caption:[The third number of the climb. For the full equations #cite(<Su1980>,supplement:[p. 519, Eq. (59b)]) found $3\/4$ by a longer way.]) <third-numbers>

*Where do the numbers come from?* In a system with products the operators in front of $η q$ and $q^2\/2$ begin with $1+d_1 ∂_x^2$. The derivative of $q^2\/2$ gives $g_1=g_2=d_1$. For the family @boussinesq-family $m_1$ is the sum of its first two numbers and $d_1$ is $d'$. For the equations of Serre solve @variable for $u$ by steps,
$ u=q+γ q_(x x)+γ(2η q_(x x)+3η_x q_x)+…. $
Then $H u=q+γ q_(x x)+η q+…$. In the flux $E$ we have $q u-u^2\/2=(q^2-(u-q)^2)\/2$, whose second square is smaller than the terms we keep. This leaves $g_1=0$, $g_2=-3γ\/2$, and the term with $β$ adds $-β\/2$ to the number in front of $η_(x x)$, $g_3=-β$ and $g_4=-β\/2$. In the equations @wgn-equations the factor $F=1+…$ changes smaller terms alone.

For the full equations put $q=ψ_x$ in @euler. The square on the right is $η_t^2\/2≈q_x^2\/2$, which gives $g_2=-1\/2$, and the flux through the surface at rest, $K ψ_x$ in @k-factor, gives $m_1=1\/3$.

*What do the systems with products miss?* This square. It is the energy of the vertical motion, and at a wall the water moves up and down only. The square adds $3\/4$ to $c_3$. Low waves in the open have little use for it, so that @one-level could drop it.

#drawing("climb",placement:none,width:88%,caption:[Climb of low waves at a wall, less $2α+α^2\/2$ and divided by $α^3$, with $α=a\/d$. The circles are runs of the library. The squares on the axis are the numbers $c_3$ of @third-numbers.]) <fig-climb>

#proof[We give both waves their shape, find what the meeting adds, and read the sum at the crest. Heights are of the order $ε$, and a derivative counts as $sqrt(ε)$.

_One wave._ Let the wave to the right be $η=A(X)$, $q=A+A_2$ with $X=x-c_a t$, a symmetric crest $A(0)=a$ and $A_2$ of second order. Integrate @general-system once, with still water far away. Through second order the two equations read
$ (1-c_a)A+A_2+m_1 A''+A^2=0,quad (1-c_a)A-A_2+(1/3-m_1)A''+1/2 A^2=0. $
Their sum is $2(1-c_a)A+A''\/3+3A^2\/2=0$. Multiply it by $A'$ and integrate. At the crest $A'=0$, which gives $c_a=1+a\/2$, and
$ A''=3a A-9/2 A^2,quad A'^2=3A^2 (a-A). $ <crest-balance>
The first equation then gives
$ A_2=1/2 a A-A^2-m_1 A''=r A''-1/4 A^2,quad r=1/6-m_1. $
At the crest $A'=A'''=0$ and $A''=-3a^2\/2$. With $A_0 (X)=integral_X^∞ A dif X$ the second formula in @crest-balance gives $A_0 (0)=integral_0^a dif A\/sqrt(3(a-A))=2sqrt(a\/3)$.

The wave to the left is $η=B(Y)$, $q=-(B+B_2)$ with $Y=x+c_b t$. The change of $x$ and $q$ into $-x$ and $-q$ leaves @general-system as it is, so that $B$ has the same properties with $b$ for $a$. Put $B_0 (Y)=integral_(-∞)^Y B dif Y$.

_Two waves._ Write $η=A+B+I$ and $q=A+A_2-B-B_2+J$ as functions of $X$ and $Y$. The derivative in $x$ is $∂=∂_X+∂_Y$ and that in $t$ is $-c_a ∂_X+c_b ∂_Y$. Subtract from @general-system the equations of the two waves alone. The sum and the difference of the rest concern $S_±=I±J$,
$ (1-c_a)∂_X S_+ +(1+c_b)∂_Y S_+ &=-∂(m_1 ∂^2 J+(1/3-m_1)∂^2 I+N_1+N_2),\
  (1+c_a)∂_X S_- +(1-c_b)∂_Y S_- &=∂(m_1 ∂^2 J-(1/3-m_1)∂^2 I+N_1-N_2), $ <sum-and-difference>
where $N_1$ and $N_2$ collect the products in the two fluxes that contain both waves or $I$ and $J$. Long before the meeting $Y$ tends to $-∞$ near the first wave and $X$ to $∞$ near the second. The corrections must vanish there.

_Second order._ From $η q$ comes $-A B+B A=0$ and from $q^2\/2$ comes $-A B$. Hence $2∂_Y S_+=∂(A B)$ and $2∂_X S_-=∂(A B)$, with the solutions
$ S_+=1/2 ∂(A B_0)=1/2 (A B+A' B_0),quad S_-=-1/2 ∂(B A_0)=1/2 (A B-B' A_0). $ <first-corrections>

_Third order._ Add a part $P$ to $S_+$. We use $m_1 J+(1\/3-m_1)I=S_+\/6+r S_-$. The products of third order without derivatives are $-A B_2+B A_2+I(A-B)+J(A+B)$ in $N_1$ and $-A B_2-B A_2+J(A-B)$ in $N_2$. Their sum is
$ -2A B_2+(A-B)I+2A J=-2A B_2+3/2 A S_+ -1/2 A S_- -1/2 B(S_+ +S_-). $
Those with derivatives add up to
$ M=(f_1-f_3)(A'' B-A B'')+(g_3-g_1)(A'' B+A B'')+2(g_4-g_2)A' B'. $
The first equation in @sum-and-difference therefore gives
$ 2∂_Y P=&a/2 ∂_X S_+ -b/2 ∂_Y S_+ -∂(1/6 ∂^2 S_+ +3/2 A S_+)\
  &-r ∂^3 S_- +2∂(A B_2)+1/2 ∂(A S_- +B S_+ +B S_-)-∂M, $ <third-part>
with $S_±$ from @first-corrections. Put $X=0$ after differentiating and integrate over $Y$ from $-∞$ to $0$. The left side gives $2P(0,0)$. The right side has five parts.

_First line of_ @third-part. Insert $S_+=∂(A B_0)\/2$. The factor of $B_0$ is $-1\/2$ times the second derivative of $A''\/6+3A^2\/4-a A\/2$, which vanishes by @crest-balance. At $X=0$ there remains
$ -1/2 A'' B'-a/12 B'''-3/4 a^2 B'-(a b)/4 B'=-a/12 B'''-(a b)/4 B', $
and the integral is $-a B''(0)\/12-a b^2\/4=-a b^2\/8$.

_The term with $r$._ By @first-corrections it equals $r ∂^4 (B A_0)\/2$. Since $A'_0=-A$, its value at $X=0$ is $r(B'''' A_0 (0)-4a B'''-4A'' B')\/2$. The integral is $r(6a b^2+6a^2 b)\/2=3r a b(a+b)$.

_The term with $B_2$._ At $X=0$ it is $2a B'_2$, with the integral $2a B_2 (0)=-a b^2\/2-3r a b^2$.

_The term with $W=A S_- +B S_+ +B S_-$._ At the origin $S_+=S_-=a b\/2$ and $W=a^2 b\/2+a b^2$. At $X=0$ we have $∂_X S_-=a B'\/2$ and $∂_X S_+=A'' B_0\/2=-3a^2 B_0\/4$, so that
$ integral_(-∞)^0 ∂_X W dif Y=integral_(-∞)^0 (a^2/2 B'+a/2 B B'-(3a^2)/4 B B_0) dif Y=(a^2 b)/2+(a b^2)/4-(3a^2)/8 B_0 (0)^2=(a b^2)/4, $
because $B_0 (0)^2=4b\/3$. Half the sum of the two is $a^2 b\/4+5a b^2\/8$.

_The term with $M$._ At the origin $M=-3(f_1-f_3)a b(a-b)\/2-3(g_3-g_1)a b(a+b)\/2$. At $X=0$ its derivative in $X$ is $2(g_4-g_2)A'' B'$, with the integral $-3(g_4-g_2)a^2 b$. Both enter with a minus sign.

_The sum._ The terms $a b^2$ without a letter cancel, as $-1\/8-1\/2+5\/8=0$, and those with $r$ leave $3r a^2 b$. We obtain
$ 2P(0,0)=a^2 b(1/4+3r+3(g_4-g_2))+3/2 (g_3-g_1)a b(a+b)+3/2 (f_1-f_3)a b(a-b). $
The reflection exchanges the waves and also $S_+$ and $S_-$. The third part of $S_-$ thus has the value with $a$ and $b$ exchanged. Since $I=(S_+ +S_-)\/2$, the third part of $I$ at the origin is
$ 1/4 a b(a+b)(1/4+3r+3(g_3+g_4-g_1-g_2)). $ <centre-value>

_The highest point._ It lies near the origin. By @first-corrections the terms of $η$ that depend on the place are there, through third order,
$ -3/4 a^2 X^2-3/8 a^2 B_0 (0)X-3/4 b^2 Y^2+3/8 b^2 A_0 (0)Y. $
They are largest at $X=-B_0 (0)\/4$ and $Y=A_0 (0)\/4$, where their sum is $3(a^2 B_0 (0)^2+b^2 A_0 (0)^2)\/64=a b(a+b)\/16$. Add this to @centre-value and insert $r=1\/6-m_1$. The result is $c_3 a b(a+b)\/2$. The second-order term is $I=a b\/2$ at the origin. At a wall the other wave is the mirror image, $b=a$.]

*Against published runs.* Ten pairs of equal waves were collided in the system `:bbm` by #cite(<Bona1998>,supplement:[p. 218, table 5]). Eight of their highest elevations agree with ours within $10^(-4)d$. The other two are misprints, as their own next column shows, 0.6656 for 1.6656 and 0.146 for a number near 1.859. For their lowest wave, $a=0.0995d$, they print $0.2037d$, and so do our three terms with $c_3=-1\/4$.

The expansion is formal. It gives no bound on the difference from the evolving wave, but @fig-climb shows that the runs approach the numbers. A program with exact fractions finds the same $c_3$ from polynomials in $tanh$, with all numbers in @general-system kept as letters (`docs/verify/law.py`).

*A lag that all equations share.* After the meeting $B_0$ has the value $4sqrt(b\/3)$. By @first-corrections the first wave has then gained $A' B_0\/4=sqrt(b\/3) A'$, and this moves it back by $sqrt(b\/3)$. In every equation each crest thus loses the same distance at leading order, and the next term tells the equations apart.

== One more term for the equations of Serre <third-term>

For the equations of Serre we want more, the fourth term of the climb and the second term of the lag. Let us repeat the calculation with polynomials, which a computer can carry further without rounding. Use coordinates which travel with the two unperturbed crests. Put $a=ε p_1^2$, $b=ε p_2^2$, with $p_1,p_2>0$ fixed, and $κ_0=sqrt(3ε)\/2$. For the first wave take $r_1=tanh φ$ with the solitary angle of @cubic-wave at $ξ=x-c_a t$. Recall $2φ'=sqrt(a\/D_a (H))$, with $D_a$ given below. Since $sech^2 φ=1-r_1^2$, the profile and its derivative require only
$ F(r)=1-r^2, quad c_a=sqrt(1+a), quad D_a (H)=γ(1+a)-β H^3\/2,\
  S_a (r)=F(r)/sqrt(3D_a (1+a F(r))),quad r'_1=κ_0 p_1 S_a (r_1). $
Here $D_a$ is @profile with $m=c_a$. The second coordinate $r_2$ uses $b,p_2$ and $-x-c_b t$. Both go from $-1$ to $1$ in their own argument and vanish at their crest. A star exchanges the waves, including their coordinates. It does not mean complex conjugation.

Write $η_a=a F(r_1)$ and $u_a=c_a η_a\/(1+η_a)$. Add corrections to the two free waves,
$ η &=η_a+η_a^*+sum_(j=2)^3 ε^j (P_j+P_j^*),\
  u &=u_a-u_a^*+sum_(j=2)^3 ε^j (P_j-P_j^*). $ <two-heights>

#proposition[There are polynomials $P_2,P_3$ in $r_1,r_2$ vanishing on both incoming edges $r_1=1$ and $r_2=1$ for which the residuals of @continuity and @second are uniformly $O(ε^(9\/2))$ on the square $[-1,1]^2$. In particular
$ P_2=(p_1^2 p_2)/4 F(r_1)(1-r_2)(p_2 (1+r_2)-2p_1 r_1). $ <second-order>] <heights-proposition>

#proof[Set $cal(X)=∂_x\/κ_0$, $cal(T)=-∂_t\/κ_0$ and $cal(Y)_i=p_i S_(a_i) (r_i)∂_(r_i)$ with $a_1=a,a_2=b$. The chain rule gives $cal(X)=cal(Y)_1-cal(Y)_2$, $cal(T)=c_a cal(Y)_1+c_b cal(Y)_2$. Divide the residuals by $κ_0$. They become
$ cal(R)_η=cal(X)(H u)-cal(T) η, quad cal(R)_q=cal(X) E-cal(T) q. $
In @variable and @second replace each pair of spatial derivatives by the corresponding operations with $cal(X)$ times $κ_0^2=3ε\/4$. At order $ε^j$ the new $P_j$ therefore enters only through $H≈1$, $q≈u$, $E≈η$ and $c_a,c_b≈1$. Its contribution to the sum of the residuals is
$ (cal(X)-cal(T))(2P_j)|_(ε=0)=-4p_2 F(r_2)∂_(r_2) P_j. $
The starred terms cancel. Reflection preserves the water equation and reverses the other, so the difference follows by exchanging the waves.

Let $R_j$ be the coefficient of $ε^j$ in the sum before adding $P_j$. The incoming condition gives
$ P_j (r_1,r_2)=integral_1^(r_2) (R_j (r_1,y))/(4p_2 (1-y^2)) dif y. $ <recurrence>
For $j=2,3$ polynomial division has zero remainder. Equivalently, the computed polynomial vanishes at both edges $y=±1$, so both $1-y$ and $1+y$ are factors. The exact checks in `docs/verify/climb.py` verify both divisions, both incoming conditions and both equations through degree three. The square is compact and $H$ and $D_a,D_b$ stay bounded away from zero for small $ε$. Taylor expansion therefore leaves a uniform $O(ε^4)$ in each divided residual, and $κ_0$ restores half a power.]

#proposition[The maximum of @two-heights gives @meeting-law through degree three.] <highest-water>
#proof[Divide $η$ by $ε$. The leading part $p_1^2 F(r_1)+p_2^2 F(r_2)$ has a negative definite Hessian. The correction and its first two derivatives are uniformly $O(ε)$. The maximum stays inside the square, is unique by strict concavity and satisfies $r_i=O(ε)$ by the gradient equation. At the origin @recurrence gives
$ (P_3+P_3^*)(0,0)=(5-15β)p_1^2 p_2^2 (p_1^2+p_2^2)\/16. $
By @second-order the terms of $η$ that depend on position through degree three are
$ -a(r_1^2+sqrt(a b) r_1\/2)-b(r_2^2+sqrt(a b) r_2\/2). $
Completing the squares gives $r_1=r_2=-sqrt(a b)\/4$ to first order. Moving the peak thus adds $a b(a+b)\/16$ to its value at zero. This gives @meeting-law.]

*One more term at the wall.* Set $p_1=p_2=1$, so $ε=a=b$. Symmetry puts the peak on $r_1=r_2$. For $j=4$ divide $R_4$ by $4(1-y)$ to get a polynomial $J_4$. Put $C=J_4 (r_1,-1)$. The primitive of $(J_4-C)\/(1+y)$ vanishing at $y=1$ is a polynomial $U$. Thus
$ P_4=U+C log((1+r_2)\/2). $
At the origin $C=27\/16$, so the two logarithms contribute $-27(log 2)\/8$ to $c_4$. Only a neighbourhood of zero is needed. Evaluating @two-heights at $r_1=r_2=-a\/4$ costs $O(a^5)$ in height because the location error is $O(a^2)$ and the Hessian is $O(a)$. Adding $2a^4 P_4 (0,0)$ there gives @climb-law. The logarithm precludes using this argument uniformly at the outgoing edge.

*Repeat the algebra.* Run `python3 docs/verify/climb.py` with SymPy. The program expands $c_a$, $D_a^(-1\/2)$ and $1\/H$ over the rationals, integrates the two polynomial quotients and substitutes back. For the wall it checks the derivative of the fourth primitive, the incident data and the rational and logarithmic parts of $c_4$ separately. These checks concern a formal expansion. They do not bound the difference from the evolving wave.

*The misprint in Mirie and Su.* For $β=0$ the fields in #cite(<Mirie1982>,supplement:[pp. 476–478]) require three changes at third order. Their equations (1) and (2) conserve water and momentum. Their (6) gives the total depth during the encounter and (7) the depth-averaged velocity. Both use two shifted solitary profiles. Their relations (11) and (12) give the shifts in the rightward and leftward phases, and their formula (17a) gives the highest elevation by setting both profile factors to one. Replace $9\/8$ in (6) by $1$, the last $1\/8$ in (7) by $1\/4$, and $4\/3$ in (11) and (12) by $3\/4$. The coefficient of $a b(a+b)$ in (17a) becomes $3\/8$ in place of $1\/4$. For equal waves the printed cubic $1\/2$, repeated in #cite(<Mitsotakis2017c>,supplement:[section 4.2, Eq. (17)]), becomes $3\/4$.

One can detect the error from conservation of water alone. Set $p_1=p_2=1$, $r_1=0$ and $r_2=1\/2$. Substitution of the printed fields gives $-13\/32$ for the cubic coefficient in $cal(R)_η$. The same script expands the two implicit phase shifts twice. With the changes above it checks both water and momentum through degree three and recovers our fields.

== How late are the crests? <delay>

At the outgoing edge $r_2=-1$, @second-order adds $-ε^2 p_1^3 p_2 r_1 F(r_1)$ to $η_a$. Replacing $x$ by $x+Δ_a$ in the free wave adds $-2a Δ_a κ_0 p_1 r_1 F(r_1)$ to leading order. Equating them gives $Δ_a=sqrt(b\/3)$. The leading lag in distance depends on the height of the _other_ wave.

After the small waves have fallen behind, a longer formal calculation predicts
$ Δ_a=sqrt(b/3) (1+(3a)/4+((1-3β)b)/4+…), $ <lag>
with $a,b$ exchanged for the other crest. The calculation in @lag-proof explains the second term.

#figure(kind:table,placement:none,numbers-table("meeting",compact:true),caption:[Heights and distances in depths on 3201 points, beside @meeting-law and @lag. Read each lag at time $16\/(a_i sqrt(3a_i))$ after the free paths cross, with $a_i$ the incident height of that crest.]) <meeting-table>

*Read one row.* Take $a=0.2$ and $b=0.1$ in the classical equations (@meeting-table). The larger wave loses 0.213 depths and the smaller one 0.297. A gauge downstream sees delays in time. Divide the two lags by $sqrt(1.2)$ and $sqrt(1.1)$ respectively to get about #number("lateHigh") and #number("lateLow") time units. The lag is small enough that the crest positions in a single snapshot can be misleading.

== What becomes of the distortion behind the crest? <lag-proof>

Reading the crest just after the encounter can give the wrong delay. Part of the disturbance moves away. Here we derive @lag within the formal expansion, by following that part on the longer time scale of a low wave.

*Match the two fields.* Set $r=r_1$, $F=1-r^2$ and $Y=p_1 S_a (r)∂_r$. At $r_2=-1$ translate each free field $w=η_a,u_a$ by the two displayed terms of @lag. With $δ=κ_0 Δ_a$ use
$ w(x+Δ_a)=w+δ Y w+δ^2 Y^2 w\/2+O(ε^4),quad
δ=(ε p_2)\/2 (1+3a\/4+(1-3β)b\/4). $
Subtract this expression from @two-heights. At degree two the difference vanishes. At degree three both differences are
$ ε^3 p_1^5 p_2 V, quad V=-r F(5-9r^2). $ <leftover>
The check in `docs/verify/climb.py` performs this subtraction with @recurrence. We must still show that $V$ leaves no persistent translation.

*Follow the outgoing wave.* Use $κ=sqrt(3a)\/2$, $z=κ (x-c_a t)$ and the slow time $T=a κ t\/8$. At leading order $r=tanh z$. Write $η=a f+a^2 h$, $u=a f+a^2 j$. In @variable we get $q=a f+a^2 (j-3γ f_(z z)\/4)$ to this order. Divide @continuity and @second by $κ$. Their coefficients at order $a^2$ are
$ f_T\/8-f_z\/2+(j-h+f^2)_z, \
 f_T\/8-f_z\/2+(h-j+f^2\/2+(3γ\/4-3β\/8) f_(z z))_z. $
Adding eliminates $h,j$. Since $3γ\/4-3β\/8=1\/4$, the result is $f_T=∂_z (4 f-6 f^2-f_(z z))$. The leading profile $F=sech^2 z$ is stationary since $F''=4F-6F^2$. The leading disturbance of this profile therefore satisfies
$ v_T=cal(L)v, quad cal(L)=∂_z (-∂_z^2+4-12F),quad v(z,0)=V. $

*Separate passing waves from a shift.* A translation would leave a multiple of $F'$ near zero. Instead define the operator
$ P=∂_z (∂_z^2-4r ∂_z+4r^2), quad cal(L)_0=-∂_z^3+4∂_z. $
We have $P F=-8V$ and $cal(L)P=P cal(L)_0$. For the first identity the inner expression gives $16F-18F^2$. For the second, apply both sides to $e^(s z)$ and cancel the exponential. With $D_s=F∂_r+s$ and $U=D_s (s^2-4r s+4r^2)$ the equality reduces by expansion to
$ D_s (-D_s^2 U+(4-12F)U)=(4s-s^3)U. $
This polynomial identity for every $s$ checks every derivative coefficient.

Thus $v=-P w\/8$ where $w_T=cal(L)_0 w$ and $w(z,0)=F$. This solves the initial value problem uniquely among rapidly decreasing smooth functions. For a difference $u$ of solutions, integration by parts gives $(integral u^2 dif z)'=-12 integral F' u^2 dif z$, bounded in modulus by a constant times the squared norm. Zero initial difference thus stays zero. The Fourier integral for $w$ has phase $k z+(k^3+4k)T$. On any bounded interval of $z$ its derivative in $k$ is at least $2T$ for large $T$. The transform of $F$ decreases rapidly with all derivatives. Integration by parts in $k$ thus makes $w$ and each fixed spatial derivative tend to zero there. The coefficients of $P$ and their derivatives are bounded, so the same holds for $v$ and its slope. The remainder leaves no permanent shift in this linear problem. The translation in @lag survives. This argument gives no bound on the long-time error of the full water equations.
