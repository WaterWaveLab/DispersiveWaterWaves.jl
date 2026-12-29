# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Check the law of the climb for every equation at once, with exact fractions.

With d = g = 1 the systems are

    η_t + (q + m1 q_xx + m2 q_xxxx + η q + f1 η q_xx + f2 η_x q_x + f3 η_xx q)_x = 0
    q_t + (η + n1 η_xx + n2 η_xxxx + q²/2 + g1 q q_xx + g2 q_x² + g3 η η_xx + g4 η_x²)_x = 0

with n1 = 1/3 - m1. The heights of the two waves are t h² and t l², and r and s are
hyperbolic tangents that vanish at their crests. All other letters stay free.
"""
from sympy import QQ, Rational, expand, factor, solve, symbols
from sympy.polys.rings import ring
from sympy.polys.ring_series import rs_trunc

R, *letters = ring("t,r,s,h,l,m1,m2,n2,f1,f2,f3,g1,g2,g3,g4,p2,q1,q2,k1,c2,e1,e2,w1,w2,w3", QQ)
t, r, s, h, l, m1, m2, n2, f1, f2, f3, g1, g2, g3, g4, *_ = letters
p2, q1, q2, k1, c2, e1, e2, w1, w2, w3 = unknown = letters[15:]
n1 = QQ(1, 3)-m1


def cut(z, order):
    return rs_trunc(z, t, order+1)


def coeff(z, order):
    return R.from_dict({(0, *rest): v for (k, *rest), v in z.items() if k == order})


def swap(z):
    """Exchange the two waves."""
    return R.from_dict({(k, y, x, j, i, *rest): v for (k, x, y, i, j, *rest), v in z.items()})


def primitive(z):
    return R.from_dict({(k, x, y+1, *rest): v/(y+1) for (k, x, y, *rest), v in z.items()})


def put(z, values):
    return z.compose(list(values.items())) if values else z


def residual(e, u, dr, tr, order):
    """The two equations, for the derivatives dr of r in x and tr of r in -t, over sqrt(3t/4)."""
    ds, ts, square = swap(dr), swap(tr), QQ(3, 4)*t

    def X(v):
        return cut(dr*v.diff(r)-ds*v.diff(s), order)

    def T(v):
        return cut(tr*v.diff(r)+ts*v.diff(s), order)

    def of(a, b):
        return cut(a*b, order)

    ex, ux = X(e), X(u)
    exx, uxx = X(ex), X(ux)
    water = u+cut(square*(m1*uxx+f1*of(e, uxx)+f2*of(ex, ux)+f3*of(exx, u)), order)
    water += cut(square**2*m2*X(X(uxx)), order)+of(e, u)
    flow = e+cut(square*(n1*exx+g1*of(u, uxx)+g2*of(ux, ux)+g3*of(e, exx)+g4*of(ex, ex)), order)
    flow += cut(square**2*n2*X(X(exx)), order)+of(u, u)/2
    return X(water)-T(e), X(flow)-T(u)


# One wave of the height a = t h², with the wavenumber h sqrt(3t/4) (1 + k1 a/2).
F, a = 1-r**2, t*h**2
level = a*F+a**2*p2*F*(1-F)+a**3*(e1*F*(1-F)+e2*F**2*(1-F))
speed_of_water = a*F+a**2*(q1*F+q2*F**2)+a**3*(w1*F+w2*F**2+w3*F**3)
dr = h*F*(1+k1*a/2)
tr = cut(dr*(1+a/2+c2*a**2), 2)
found = {}
for order in (2, 3):
    conditions = {}
    for k, z in enumerate(residual(*(put(z, found) for z in (level, speed_of_water, dr, tr)), order)):
        for (_, x, y, i, j, *rest), v in coeff(z, order).items():
            assert y == j == 0 and i == 2*order+1
            conditions.setdefault((k, x), {})[(0, 0, 0, 0, 0, *rest)] = v
    conditions = [R.from_dict(z).as_expr() for z in conditions.values()]
    free = [x.as_expr() for x in unknown if any(z.has(x.as_expr()) for z in conditions)]
    answer, = solve(conditions, free, dict=True)
    new = {R(k): R.from_expr(expand(v)) for k, v in answer.items()}
    found = {k: put(v, new) for k, v in found.items()} | new

# Two waves. Divide by the derivative in s and integrate from the edge s = 1 before the meeting.
e, u, dr, tr = (put(z, found) for z in (level, speed_of_water, dr, tr))
e, u = e+swap(e), u-swap(u)
for order in (2, 3):
    P = primitive(coeff(sum(residual(e, u, dr, tr, order)), order).exquo(4*l*(1-s**2)))
    P -= P.compose(s, R.one)
    assert not P.compose(r, R.one)
    e += t**order*(P+swap(P))
    u += t**order*(P-swap(P))
    assert not any(residual(e, u, dr, tr, order))

# The highest point lies where both derivatives vanish.
centre = [(r, R.zero), (s, R.zero)]
shift = [(x, t*coeff(e.diff(x), 2).compose(centre).exquo(2*y**2)) for x, y in ((r, h), (s, l))]
assert shift == [(r, -t*h*l/4), (s, -t*h*l/4)]
top = cut(e.compose(shift), 3)
assert coeff(top, 1) == h**2+l**2 and coeff(top, 2) == h**2*l**2/2
third = 1-3*m1-3*g1-3*g2+3*g3+3*g4
assert coeff(top, 3) == third*h**2*l**2*(h**2+l**2)/4
print("c3 =", factor(third.as_expr())/2, "for every system.")

M1, G1, G2, G3, G4 = symbols("m1 g1 g2 g3 g4")


def number(m, products=0, squares=(0, 0, 0)):
    values = {M1: m, G1: products, G2: products+squares[0], G3: squares[1], G4: squares[2]}
    return expand(third.as_expr().subs(values)/2)


one, beta = Rational(1), symbols("beta")
gamma = one/3+beta/2
assert number(gamma, 0, (-3*gamma/2, -beta, -beta/2)) == expand(3*one/4-15*beta/8)
for name, m, products, c3 in (
        ("peregrine", 0, one/3, -one/2), ("bbm", one/6, one/6, -one/4), ("bona_smith", one/3, one/3, -1),
        ("nwogu", one/3-39*one/100, 39*one/100, -117*one/200), ("beji_nadaoka", 0, 2*one/5, -7*one/10),
        ("dinvay", 0, one/3, -one/2), ("hur_pandey", 0, 0, one/2), ("aceves_sanchez", one/3, 0, 0)):
    assert number(m, products) == c3, name
print("The table of the manual checked.")
