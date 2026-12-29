# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Symbolic verification of the dispersion ladder, energies, steady waves, and published errata."""

import sympy as sp


def check_dispersion_ladder() -> None:
    x, tau, a, b, c, D = sp.symbols("x tau a b c D", positive=True)
    K = sp.series(sp.tanh(x) / x, x, 0, 10).removeO()
    exact_oneway = sp.series(sp.sqrt((1 + tau * x**2) * K), x, 0, 6).removeO()
    c0 = sp.expand(exact_oneway).coeff(x, 0)
    c2 = sp.factor(sp.expand(exact_oneway).coeff(x, 2))
    c4 = sp.expand(exact_oneway).coeff(x, 4)
    assert c0 == 1
    assert sp.simplify(c2 + (1 - 3 * tau) / 6) == 0
    assert sp.simplify(c4 - (sp.Rational(19, 360) - tau / 12 - tau**2 / 8)) == 0

    two_way = sp.series(
        (1 - a * x**2) * (1 - (c - tau) * x**2) / ((1 + b * x**2) * (1 + D * x**2)),
        x,
        0,
        6,
    ).removeO()
    assert sp.simplify(sp.expand(two_way).coeff(x, 2) + (a + b + c + D - tau)) == 0

    # Two-parameter gSGN(beta1, beta2) dispersion relation: c^2/(gd) = (1 + (beta2/2)*x^2) / (1 + (1/3 + beta1/2)*x^2)
    b1, b2 = sp.symbols("beta1 beta2")
    gsgn = sp.series((1 + b2 * x**2 / 2) / (1 + (sp.Rational(1, 3) + b1 / 2) * x**2), x, 0, 8).removeO()
    exact_sq = sp.series(sp.tanh(x) / x, x, 0, 8).removeO()
    diff_gsgn = sp.expand(gsgn - exact_sq)
    sol_b = sp.solve([diff_gsgn.coeff(x, 2), diff_gsgn.coeff(x, 4)], [b1, b2], dict=True)
    assert sol_b == [{b1: sp.Rational(2, 15), b2: sp.Rational(2, 15)}]

    # Classical Serre (b1=0, b2=0) and dispersionless rSV (b2 = 2/3 + b1)
    rsv_c2 = sp.simplify((1 + (sp.Rational(2, 3) + b1) * x**2 / 2) / (1 + (sp.Rational(1, 3) + b1 / 2) * x**2))
    assert rsv_c2 == 1

    # Whitham-Green-Naghdi operator F(x)^2 = 3*(x*coth(x) - 1)/x^2
    F2 = sp.series(3 * (x * sp.coth(x) - 1) / x**2, x, 0, 6).removeO()
    assert sp.expand(F2).coeff(x, 0) == 1
    assert sp.expand(F2).coeff(x, 2) == -sp.Rational(1, 15)


def check_oneway_asymptotics_and_fronts() -> None:
    X, s, tau, g, H0, d = sp.symbols("X s tau g H0 d", positive=True)
    h = sp.Function("h")(X)

    def dx(expr):
        return s * sp.diff(expr, X)

    mm = 1 - 3 * tau
    kap = mm / 6
    eta = s**2 * h
    flux = eta + sp.Rational(3, 4) * eta**2 + mm / 6 * dx(dx(eta))
    etat = -dx(flux)

    def dt(expr):
        res = 0
        for k in range(0, 8):
            dk = sp.diff(h, X, k) if k else h
            co = sp.diff(expr, dk)
            if co != 0:
                res += co * (sp.diff(etat / s**2, X, k) if k else etat / s**2)
        return sp.expand(res)

    q = eta - eta**2 / 4 + kap * dx(dx(eta))
    r1 = sp.expand(etat + dx(q) + dx(eta * q))
    r2 = sp.expand(dt(q) + q * dx(q) + dx(eta) - tau * dx(dx(dx(eta))) - sp.Rational(1, 3) * dt(dx(dx(q))))
    assert min(sp.Poly(r1.doit(), s).monoms())[0] >= 7
    assert min(sp.Poly(r2.doit(), s).monoms())[0] >= 7

    # Rankine-Hugoniot bore head loss and momentum balance
    m2 = g * H0 * d * (H0 + d) / 2
    head_loss = sp.factor(m2 / 2 * (1 / d**2 - 1 / H0**2) - g * (H0 - d))
    assert sp.simplify(head_loss - g * (H0 - d) ** 3 / (4 * H0 * d)) == 0
    c2 = m2 / d**2
    u0 = sp.sqrt(c2) * (H0 - d) / H0
    assert sp.simplify(c2 * (H0 - d) - (H0 * u0**2 + g * (H0**2 - d**2) / 2)) == 0


def check_energies_and_solitary_waves() -> None:
    a, b, c, tau, E2, E3, X2 = sp.symbols("a b c tau E2 E3 X2")
    Q2, QX, Y2, YX, P3 = sp.symbols("Q2 QX Y2 YX P3")
    water_both = sp.Rational(1, 2) * (Q2 - 2 * (a + b) * QX + P3) + QX / 6 + Y2 / 2 + tau * YX / 2
    H_both = sp.Rational(1, 2) * (Q2 - a * QX + Y2 + (tau - c) * YX + P3)
    diff_both = sp.expand(water_both - H_both)
    assert diff_both.subs({a: 0, b: sp.Rational(1, 6), c: 0}) == 0
    assert diff_both.subs({a: 0, b: sp.Rational(1, 3), c: -sp.Rational(1, 3)}) == -QX / 6 - YX / 6

    # Solitary waves of KdV, BBM, and Kawahara sech^4 trough
    S, k, amp, d, m1, m2 = sp.symbols("S kappa a d mu1 mu2")

    def second(poly_s):
        p = sp.Poly(poly_s, S)
        return sp.expand(
            sum(co * (4 * j**2 * k**2 * S**j - 2 * j * (2 * j + 1) * k**2 * S ** (j + 1)) for (j,), co in p.terms())
        )

    cc = 1 + amp / (2 * d)
    for r_fac, k2 in ((1, amp / (8 * m1 * d**3)), (cc, amp / (4 * m1 * d**2 * (2 * d + amp)))):
        err = m1 * d**2 * r_fac * second(amp * S) - ((cc - 1) * amp * S - 3 * (amp * S) ** 2 / (4 * d))
        assert sp.simplify(sp.expand(err).subs(k**2, k2)) == 0

    A_kaw = -70 * m1**2 * d / (169 * m2)
    K2_kaw = -m1 / (52 * m2 * d**2)
    C_kaw = 1 + 18 * A_kaw / (35 * d)
    err_kaw = (
        m2 * d**4 * second(second(A_kaw * S**2))
        + m1 * d**2 * second(A_kaw * S**2)
        + 3 * (A_kaw * S**2) ** 2 / (4 * d)
        - (C_kaw - 1) * A_kaw * S**2
    )
    assert sp.simplify(sp.expand(err_kaw).subs(k**4, K2_kaw**2).subs(k**2, K2_kaw)) == 0


def check_published_errata() -> None:
    # 1. Dutykh2017 p. 23 & Clamond2024 p. 103: Sherman-Morrison inverse of I + (k outer k)/kappa^2
    kx, ky, kap = sp.symbols("kx ky kappa", real=True, positive=True)
    kvec = sp.Matrix([kx, ky])
    D_hat = sp.eye(2) + (kvec * kvec.T) / kap**2
    D_inv = sp.eye(2) - (kvec * kvec.T) / (kap**2 + kx**2 + ky**2)
    assert sp.simplify(D_hat * D_inv - sp.eye(2)) == sp.zeros(2, 2)

    # 2. Kichenassamy1992 Eq. (3.2) sign error in phase speed for u_t + p u_x + mu u_xxx + 2 q u u_x + alpha u_xxxxx = 0
    z, p, q, mu, alpha, c = sp.symbols("z p q mu alpha c")
    A_ko = -105 * mu**2 / (338 * alpha * q)
    k_ko = sp.sqrt(-mu / (52 * alpha))
    u = A_ko * sp.sech(z) ** 4
    res = (-c + p) * sp.diff(u, z) + 2 * q * u * sp.diff(u, z) + mu * k_ko**2 * sp.diff(u, z, 3) + alpha * k_ko**4 * sp.diff(u, z, 5)
    ratio = sp.simplify((res / (A_ko * sp.diff(sp.sech(z) ** 4, z))).rewrite(sp.exp))
    assert sp.simplify(ratio.subs(c, p - 36 * mu**2 / (169 * alpha))) == 0
    assert sp.simplify(ratio.subs(c, -(p + 36 * mu**2 / (169 * alpha))) - 2 * p) == 0

    # 3. Whitham1974 Eq. (13.131) double-counting linear phase speed
    eta, g, h0 = sp.symbols("eta g h0", positive=True)
    printed_nl = 3 * sp.sqrt(g * (h0 + eta)) - 2 * sp.sqrt(g * h0)
    fixed_nl = 3 * sp.sqrt(g * (h0 + eta)) - 3 * sp.sqrt(g * h0)
    assert sp.series(printed_nl, eta, 0, 2).removeO().subs(eta, 0) == sp.sqrt(g * h0)
    assert sp.simplify(sp.series(fixed_nl, eta, 0, 2).removeO() - sp.Rational(3, 2) * sp.sqrt(g / h0) * eta) == 0

    # 4. Dutykh2013 Eq. (2.24) & Clamond2024 Eq. (4.87): steady MSV cubic and flux Jacobian eigenvectors
    h, d_bed, d0, u0, dx, Fr, Z, ub = sp.symbols("h d_bed d0 u0 dx Fr Z ub", positive=True)
    bernoulli = (g * (Z * d0 - d_bed) + sp.Rational(1, 2) * (u0 / Z) ** 2 * (1 + dx**2) - sp.Rational(1, 2) * u0**2)
    cubic = sp.expand((bernoulli / (g * d0) * Z**2).subs(u0**2, Fr**2 * g * d0))
    assert sp.simplify(cubic - (Z**3 - (d_bed / d0 + Fr**2 / 2) * Z**2 + Fr**2 / 2 * (1 + dx**2))) == 0
    A_msv = sp.Matrix([[ub, h / (1 + dx**2)], [g, ub]])
    c_msv = sp.sqrt(g * h / (1 + dx**2))
    R_true = sp.Matrix([[-h, h], [g * h / c_msv, g * h / c_msv]])
    assert sp.simplify(A_msv * R_true - R_true * sp.diag(ub - c_msv, ub + c_msv)) == sp.zeros(2, 2)

    # 5. Marchant1990 p. 266 Eqs. (2.6)-(2.7): beta * eta_xx / 3 vs printed beta * eta_xxx / 3
    x_s, t_s, beta_s = sp.symbols("x_s t_s beta_s", real=True)
    eta_f = sp.Function("eta_f")(x_s, t_s)
    fx_correct = eta_f + beta_s * sp.diff(eta_f, x_s, 2) / 3
    fx_printed = eta_f + beta_s * sp.diff(eta_f, x_s, 3) / 3
    # Linearised Eq. (2.5): eta_t + f_xx - (beta/6) * eta_xxx = 0 -> eta_t + eta_x + (beta/6)*eta_xxx = 0
    lhs_correct = sp.diff(fx_correct, x_s) - beta_s * sp.diff(eta_f, x_s, 3) / 6
    lhs_printed = sp.diff(fx_printed, x_s) - beta_s * sp.diff(eta_f, x_s, 3) / 6
    assert sp.simplify(lhs_correct - (sp.diff(eta_f, x_s) + beta_s * sp.diff(eta_f, x_s, 3) / 6)) == 0
    assert sp.simplify(lhs_printed - (sp.diff(eta_f, x_s) + beta_s * sp.diff(eta_f, x_s, 3) / 6)) != 0


if __name__ == "__main__":
    check_dispersion_ladder()
    check_oneway_asymptotics_and_fronts()
    check_energies_and_solitary_waves()
    check_published_errata()
    print("docs/verify/ladder.py: ALL SYMBOLIC CHECKS PASSED")
