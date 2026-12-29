# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Check the expansion in the heights t*p**2 and t*l**2 with rational arithmetic.

The letters t, p, l, r, s and B stand for ε, p₁, p₂, r₁, r₂ and β of the manual.
"""
from sympy import QQ, binomial
from sympy.polys.rings import ring
from sympy.polys.ring_series import rs_trunc

R, t, p, l, r, s, B = ring("t,p,l,r,s,beta", QQ)


def coeff(h, n):
    return R.from_dict({(0, *rest): v for (k, *rest), v in h.items() if k == n})


def swap(h):
    return R.from_dict({(k, y, x, j, i, w): v for (k, x, y, i, j, w), v in h.items()})


def primitive(h):
    return R.from_dict({(k, x, y, i, j+1, w): v/(j+1)
                        for (k, x, y, i, j, w), v in h.items()})


def check(equal):
    order = 4 if equal else 3

    def cut(h):
        return rs_trunc(h, t, order+1)

    def series(h, power):
        result = R.one
        for j in range(1, order):
            result += QQ.convert(binomial(power, j))*cut(h**j)
        return result

    m, n = (R.one, R.one) if equal else (p, l)
    F, G = 1-r*r, 1-s*s
    a, b = t*m*m, t*n*n
    gamma, mu = QQ(1, 3)+B/2, 3*t/4
    c = series(a, QQ(1, 2))
    D = 3*gamma*(1+a)-3*B*(1+a*F)**3/2
    dr = m*F*series(D-1, QQ(-1, 2))
    ds = swap(dr)
    tr = cut(c*dr)
    ts = swap(tr)

    def X(v):
        return cut(dr*v.diff(r)-ds*v.diff(s))

    def T(v):
        return cut(tr*v.diff(r)+ts*v.diff(s))

    def residual(e, u):
        H, inv = 1+e, series(e, -1)
        H2, ux = cut(H*H), X(u)
        q = u-cut(gamma*mu*cut(inv*X(cut(cut(H2*H)*ux))))
        flux = e+cut(q*u-u*u/2-mu*cut(3*gamma*H2*cut(ux**2)
                     + B*(H2*X(X(e))+H*cut(X(e)**2)))/2)
        return X(cut(H*u))-T(e), X(flux)-T(q)

    h = a*F
    v = cut(c*h*series(h, -1))
    e, u = h+swap(h), v-swap(v)
    for j in (2, 3):
        mass, flow = residual(e, u)
        P = primitive(coeff(mass+flow, j).exquo(4*n*G))
        P -= P.subs(s, 1)
        assert not P.subs(r, 1)
        if j == 2:
            assert P == m**2*n*F*(1-s)*(n*(1+s)-2*m*r)/4
        e += t**j*(P+swap(P))
        u += t**j*(P-swap(P))
        assert not any(rs_trunc(y, t, j+1) for y in residual(e, u))
    assert e.subs(s, 1) == h and u.subs(s, 1) == v
    z = t*coeff(e.diff(r), 2).subs(r, 0).subs(s, 0).exquo(2*m*m)
    assert z == -t*m*n/4
    top = cut(e.compose({r: z, s: z}))
    cubic = a+b+a*b/2+(6-15*B)*a*b*(a+b)/16
    assert rs_trunc(top, t, 4) == cubic
    if equal:
        # P4 = U + C log((1+s)/2). Check its derivative and incident values.
        rhs = coeff(sum(residual(e, u)), 4).exquo(4*(1-s))
        C = rhs.subs(s, -1)
        U = primitive((rhs-C).exquo(1+s))
        U -= U.subs(s, 1)
        assert (1+s)*U.diff(s)+C == rhs
        assert not U.subs(r, 1) and not C.subs(r, 1)
        assert -2*C.subs(r, 0) == R.one*(-27)/8
        fourth = coeff(top, 4)+2*U.subs(r, 0).subs(s, 0)
        assert fourth == 135*B**2/32-51*B/4-QQ(3, 8)
        print("Equal heights, fourth coefficient =", fourth, "- 27/8 log(2)")
    else:
        print("Both residuals, incoming waves and cubic maximum checked.")
        # Verify the outgoing edge by translating both free fields through degree three.
        shift = t*n/2*(1+3*a/4+(1-3*B)*b/4)
        def translated(w):
            derivative = dr*w.diff(r)
            return cut(w+shift*derivative+shift**2*dr*derivative.diff(r)/2)

        for actual, free in ((e, h), (u, v)):
            assert actual.subs(s, -1)-translated(free) == -t**3*p**5*l*r*F*(5-9*r*r)
        # On exp(z φ), differentiate the polynomial multiplier by (1-r²)∂r + z.
        def derivative(poly):
            return F*poly.diff(r)+l*poly

        U = derivative(l*l-4*r*l+4*r*r)
        assert derivative(-derivative(derivative(U))+(4-12*F)*U) == (4*l-l**3)*U
        assert (F.diff(r)*F).diff(r)*F == 4*F-6*F**2
        V = 4*F-6*F**2-4*r*F*F.diff(r)+4*r*r*F
        assert F*V.diff(r) == 8*r*F*(5-9*r*r)
        print("Both outgoing profiles and the dispersive remainder checked.")
        # In Mirie and Su (1982), F and G use implicitly shifted phases.
        # Two substitutions suffice through degree two in the coordinates.
        def through_two(h):
            return rs_trunc(h, t, 3)

        def fields(phase, level, speed):
            x = r
            for _ in range(2):
                y = swap(x)
                d = through_two(t*p*l*(1-a/2)*(
                    (1-y)*(1-13*a/4-b/4+9*a*(1-x*x))
                    + phase*b*(2-3*y+y**3)/3)/4)
                x = through_two(r+F*(d-r*d**2))
            f = through_two(1-x*x)
            g = swap(f)
            h = cut(a*f+b*g+a*b*f*g*(QQ(1, 2)+11*(a*f+b*g)/8-level*(a+b)))
            w = cut(c*a*f*(1-a*f+a**2*f**2))
            v = cut(w-swap(w)+a*b*f*g*(3*(b*g-a*f)/8+speed*(a-b)))
            return h, v

        for phase, level, speed in [(QQ(4, 3), QQ(9, 8), QQ(1, 8)),
                                    (QQ(3, 4), QQ(1), QQ(1, 4))]:
            h, v = fields(phase, level, speed)
            H, vx = 1+h, X(v)
            acc = cut(-T(vx)+v*X(vx)-vx**2)
            flux = cut(H**2/2+cut(H*v**2)-mu*cut(cut(H**3)*acc)/3)
            mass = (X(cut(H*v))-T(h)).subs(B, 0)
            momentum = (X(flux)-T(cut(H*v))).subs(B, 0)
            if phase == QQ(4, 3):
                W = t**3*p**3*l**3*F*G/12
                assert mass == W*(p*s*(7*r**2-13)+l*r*(7*s**2-13))
                assert momentum == W*(p*s*(1-7*r**2)-l*r*(1-7*s**2))
            else:
                assert not mass and not momentum
                assert h == e.subs(B, 0) and v == u.subs(B, 0)
        print("Printed residuals reproduced and corrected fields checked.")


check(False)
check(True)
