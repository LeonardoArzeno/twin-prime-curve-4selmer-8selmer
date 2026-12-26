#!/usr/bin/env python3
"""
Standalone Unconditional 4-Selmer & 8-Selmer Certificate for the
Twin-Prime Elliptic Curve E_p : y^2 = x(x - 2)(x - p)  (p = 1 mod 8, p - 2 prime).

Resolves Beers (2009) - Hatley (arXiv:0909.1614) - Joshi (arXiv:2508.12340) - Chen (arXiv:2610.09370):
  1. 4-Selmer (Law 1 / Barrucand-Cohn):
       <e1, e2>_{CT(E_p)} = (-4/p)_8 = +1  <==>  p = x^2 + 32 y^2  <==>  8 | h(-4p).
     Whenever p != x^2 + 32 y^2, unconditionally rank(E_p) = 0 and Sha(E_p)[2^inf] = (Z/2Z)^2 (a = 1).
  2. 8-Selmer via 2-isogeny E_p -> E'_p : Y^2 = X(X^2 + 2(p+2)X + q^2) (q = p - 2)
     and Tom Fisher's binary-quartic Cassels-Tate formula (Res. Number Theory 8 (2022), art. 74):
       - Explicit 2-covering D1 of E'_p from p = x^2 + 32 y^2 (rational conic Q_+ -> quartic g1).
       - Universal conic-free 2-covering g2 of E'_p from p = a^2 + b^2.
       - Decoupled O(p) diagonal Legendre solver (Proposition 3.2), bypassing Q_+ and g1 completely.
     Whenever <[g1], [g2]>_{CT(E'_p)} = -1, unconditionally rank(E_p) = 0 and Sha(E_p)[2^inf] = (Z/4Z)^2 (a = 2).

CLI modes:
  (default)    Verifies all 165 twins p = 1 (mod 8) <= 50,000, Proposition 3.2 decoupled solver
               (83/83 exact match vs Fisher), local solubility identities, 14/14 Joshi Table 5.2.2,
               27/27 L-function table checks (hardcoded reference values), and 704-pair mod-8 counts.
  --records    Verifies the 10^12, 10^18, 10^24 8-Selmer certificates (50-digit conductors) via the
               decoupled O(p) solver plus 4-Selmer certificates up to 8,099-digit decimal conductors.
  --censuses   Reproduces the extended 8-Selmer censuses (p <= 300,000 and p <= 700,000), the 300-pair
               sample above 10^8, and the exhaustive 4-Selmer census up to 10^7.
  --giants     Reproduces the giant Proth twin-prime 4-Selmer certificates (T5K #1, #2, #3, #7, #8)
               using --pfgw PATH (requires pfgw64 + gmpy2).
"""

import argparse
import math
import os
import subprocess
import tempfile
import time
from fractions import Fraction
from sympy import factorint, isprime as sympy_isprime, primerange, symbols
from sympy.solvers.diophantine.diophantine import diop_ternary_quadratic


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def _tonelli_shanks(n: int, p: int) -> int:
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    Q, s = p - 1, 0
    while Q % 2 == 0:
        Q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    M, c, t, R = s, pow(z, Q, p), pow(n, Q, p), pow(n, (Q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (M - i - 1), p)
        M, c, t, R = i, (b * b) % p, (t * b * b) % p, (R * b) % p
    return R


def _cornacchia(d: int, p: int):
    neg_d = (-d) % p
    if pow(neg_d, (p - 1) // 2, p) != 1:
        return None
    R = _tonelli_shanks(neg_d, p)
    r0, r1 = p, max(R, p - R)
    lim = math.isqrt(p)
    while r1 > lim:
        r0, r1 = r1, r0 % r1
    rem = p - r1 * r1
    if rem % d != 0:
        return None
    y2 = rem // d
    y = math.isqrt(y2)
    if y * y == y2:
        return r1, y
    return None


def rep_a2_b2(p: int):
    res = _cornacchia(1, p)
    if res is None:
        return None
    a, b = res
    return (a, b) if a % 2 == 1 else (b, a)


def is_x2_32y2(p: int):
    res = _cornacchia(2, p)
    if res is None:
        return None
    c, d = res
    if d % 4 == 0:
        return c, d // 4
    return None


def law1_ct(p: int) -> int:
    q = p - 2
    q2 = 1 if pow(2, (p - 1) // 4, p) == 1 else -1
    return -q2 * ((-1) ** ((q - 7) // 8))


def poly_mul(p1, p2):
    res = [0] * (len(p1) + len(p2) - 1)
    for i, a in enumerate(p1):
        for j, b in enumerate(p2):
            res[i + j] += a * b
    return res


def quartic_IJ(g):
    a, b, c, d, e = g
    I = 12 * a * e - 3 * b * d + c * c
    J = 72 * a * c * e - 27 * a * d * d - 27 * b * b * e + 9 * b * c * d - 2 * c * c * c
    return I, J


def make_g2(p: int, sgnA: int = 1, sgnB: int = -1):
    a, b = rep_a2_b2(p)
    A1 = sgnA * (a - b)
    B1 = sgnB * (a + b)
    return tuple(
        Fraction(v)
        for v in (p + 2 + 2 * B1, 8 * A1, 2 * (p + 2) - 12 * B1, -8 * A1, p + 2 + 2 * B1)
    )


def find_conic_point_Qplus(x: int, y: int):
    a11, a22 = 1 + 4 * y, 2 * (1 - 4 * y)
    for B in range(0, 100):
        for A in range(-100, 101):
            if A == 0 and B == 0:
                continue
            if math.gcd(abs(A), B) != 1:
                continue
            val = a11 * A * A + 2 * x * A * B + a22 * B * B
            if val > 0:
                S = math.isqrt(val)
                if S * S == val:
                    return A, B, S
    A, B, S = symbols("A B S", integer=True)
    sol = diop_ternary_quadratic(a11 * A * A + 2 * x * A * B + a22 * B * B - S * S)
    return tuple(int(v) for v in sol)


def make_g1(pt, x: int, y: int):
    A0, B0, S0 = pt
    a11, a12, a22 = 1 + 4 * y, x, 2 * (1 - 4 * y)
    L1 = a11 * A0 + a12 * B0
    L2 = a12 * A0 + a22 * B0
    Ap = [a11 * A0 - 2 * L1, 2 * a12 * A0 - 2 * L2, a22 * A0]
    Bp = [a11 * B0, 2 * a12 * B0 - 2 * L1, a22 * B0 - 2 * L2]
    b11, b12, b22 = 1 - 4 * y, -x, 2 * (1 + 4 * y)
    AA = poly_mul(Ap, Ap)
    AB = poly_mul(Ap, Bp)
    BB = poly_mul(Bp, Bp)
    g1 = [b11 * AA[i] + 2 * b12 * AB[i] + b22 * BB[i] for i in range(5)]
    return tuple(Fraction(c, S0 * S0) for c in g1)


def L_mul(u, v, I, J):
    u0, u1, u2 = u
    v0, v1, v2 = v
    d0 = u0 * v0
    d1 = u0 * v1 + u1 * v0
    d2 = u0 * v2 + u1 * v1 + u2 * v0
    d3 = u1 * v2 + u2 * v1
    d4 = u2 * v2
    return (d0 - J * d3, d1 + 3 * I * d3 - J * d4, d2 + 3 * I * d4)


def L_inv(u, I, J):
    e0 = L_mul(u, (Fraction(1), Fraction(0), Fraction(0)), I, J)
    e1 = L_mul(u, (Fraction(0), Fraction(1), Fraction(0)), I, J)
    e2 = L_mul(u, (Fraction(0), Fraction(0), Fraction(1)), I, J)
    M = [[e0[r], e1[r], e2[r], Fraction(1 if r == 0 else 0)] for r in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [val / pv for val in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(4)]
    return (M[0][3], M[1][3], M[2][3])


def z_L(g):
    a, b, c, d, e = g
    return ((3 * b * b - 8 * a * c) / 3, (4 * a) / 3, Fraction(0))


def H_L(g, I):
    a, b, c, d, e = g
    h4 = 3 * b * b - 8 * a * c
    h3 = 4 * (b * c - 6 * a * d)
    h2 = 2 * (2 * c * c - 24 * a * e - 3 * b * d)
    return (
        (h4 / 3, 4 * a / 3, Fraction(0)),
        (h3 / 6, 2 * b / 3, Fraction(0)),
        (h2 / 18 + 2 * I / 9, 2 * c / 9, Fraction(-2, 9)),
    )


def hilbert_int(a: int, b: int, p: int) -> int:
    if p == 0:
        return -1 if (a < 0 and b < 0) else 1
    va = 0
    while a % p == 0:
        a //= p
        va += 1
    vb = 0
    while b % p == 0:
        b //= p
        vb += 1
    va %= 2
    vb %= 2
    if p == 2:
        e = ((a - 1) // 2) * ((b - 1) // 2)
        if va:
            e += (b * b - 1) // 8
        if vb:
            e += (a * a - 1) // 8
        return -1 if (e & 1) else 1
    sgn = -1 if (va and vb and ((p - 1) // 2) % 2 == 1) else 1
    if vb:
        sgn *= 1 if pow(a % p, (p - 1) // 2, p) == 1 else -1
    if va:
        sgn *= 1 if pow(b % p, (p - 1) // 2, p) == 1 else -1
    return sgn


def solve_conic_diag(Qmat):
    A = [[Qmat[i][j] for j in range(3)] for i in range(3)]
    P = [[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    if A[0][0] == 0:
        if A[1][1] != 0:
            for k in range(3):
                A[0][k], A[1][k] = A[1][k], A[0][k]
            for k in range(3):
                A[k][0], A[k][1] = A[k][1], A[k][0]
            for k in range(3):
                P[k][0], P[k][1] = P[k][1], P[k][0]
        elif A[2][2] != 0:
            for k in range(3):
                A[0][k], A[2][k] = A[2][k], A[0][k]
            for k in range(3):
                A[k][0], A[k][2] = A[k][2], A[k][0]
            for k in range(3):
                P[k][0], P[k][2] = P[k][2], P[k][0]
        else:
            for k in range(3):
                A[0][k] += A[1][k]
            for k in range(3):
                A[k][0] += A[k][1]
            for k in range(3):
                P[k][0] += P[k][1]
    for r in [1, 2]:
        fac = A[r][0] / A[0][0]
        for k in range(3):
            A[r][k] -= fac * A[0][k]
        for k in range(3):
            A[k][r] -= fac * A[k][0]
        for k in range(3):
            P[k][r] -= fac * P[k][0]
    if A[1][1] == 0:
        if A[2][2] != 0:
            for k in range(3):
                A[1][k], A[2][k] = A[2][k], A[1][k]
            for k in range(3):
                A[k][1], A[k][2] = A[k][2], A[k][1]
            for k in range(3):
                P[k][1], P[k][2] = P[k][2], P[k][1]
        else:
            for k in range(3):
                A[1][k] += A[2][k]
            for k in range(3):
                A[k][1] += A[k][2]
            for k in range(3):
                P[k][1] += P[k][2]
    fac = A[2][1] / A[1][1]
    for k in range(3):
        A[2][k] -= fac * A[1][k]
    for k in range(3):
        A[k][2] -= fac * A[k][1]
    for k in range(3):
        P[k][2] -= fac * P[k][1]

    d = [A[0][0], A[1][1], A[2][2]]
    sf = []
    sc = []
    for f in d:
        sgn = -1 if f < 0 else 1
        fn = factorint(abs(f.numerator))
        fd = factorint(f.denominator)
        s_val = sgn
        sq_num, sq_den = 1, 1
        for pr in set(fn) | set(fd):
            e = fn.get(pr, 0) - fd.get(pr, 0)
            if e % 2 != 0:
                s_val *= pr
                e -= 1
            if e > 0:
                sq_num *= pr ** (e // 2)
            elif e < 0:
                sq_den *= pr ** ((-e) // 2)
        sf.append(int(s_val))
        sc.append(Fraction(int(sq_num), int(sq_den)))
    g = math.gcd(abs(sf[0]), math.gcd(abs(sf[1]), abs(sf[2])))
    sf = [v // g for v in sf]
    y0, y1, y2 = symbols("y0 y1 y2", integer=True)
    sol = diop_ternary_quadratic(sf[0] * y0 * y0 + sf[1] * y1 * y1 + sf[2] * y2 * y2)
    yv = [Fraction(int(sol[i]), 1) / sc[i] for i in range(3)]
    xv = [sum(P[r][c] * yv[c] for c in range(3)) for r in range(3)]
    den = math.lcm(xv[0].denominator, math.lcm(xv[1].denominator, xv[2].denominator))
    m_int = tuple(int(v * den) for v in xv)
    g = math.gcd(abs(m_int[0]), math.gcd(abs(m_int[1]), abs(m_int[2])))
    return tuple(v // g for v in m_int)


def fisher_ct8(p: int) -> int:
    x, y = is_x2_32y2(p)
    pt = find_conic_point_Qplus(x, y)
    g2 = make_g2(p, 1, -1)
    I, J = quartic_IJ(g2)
    g1 = make_g1(pt, x, y)
    assert quartic_IJ(g1) == (I, J)

    z1 = z_L(g1)
    z2 = z_L(g2)
    w = L_mul(z1, z2, I, J)
    winv = L_inv(w, I, J)
    basis = [
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    ]
    Qmat = [
        [L_mul(L_mul(basis[i], basis[j], I, J), winv, I, J)[2] for j in range(3)]
        for i in range(3)
    ]
    m_int = solve_conic_diag(Qmat)
    m = tuple(Fraction(v) for v in m_int)
    z3 = L_mul(L_mul(m, m, I, J), winv, I, J)
    assert z3[2] == 0

    mz1 = L_mul(m, L_inv(z1, I, J), I, J)
    Hx2, Hxz, Hz2 = H_L(g1, I)
    gam = (
        L_mul(mz1, Hx2, I, J)[2],
        L_mul(mz1, Hxz, I, J)[2],
        L_mul(mz1, Hz2, I, J)[2],
    )

    d1 = 1
    for c in g1:
        d1 = math.lcm(d1, c.denominator)
    g1_int = [int(c * d1 * d1) for c in g1]
    dg = 1
    for c in gam:
        dg = math.lcm(dg, c.denominator)
    gam_int = [int(c * dg * dg) for c in gam]
    g2_10 = int(g2[0])

    c_gam = math.gcd(abs(gam_int[0]), math.gcd(abs(gam_int[1]), abs(gam_int[2])))
    c_g1 = 0
    for v in g1_int:
        c_g1 = math.gcd(c_g1, abs(v))
    places = {0, 2, 3, 5, 7, p, p - 2}
    places.update(factorint(abs(g2_10)).keys())
    places.update(factorint(abs(d1)).keys())
    if c_g1 > 1:
        places.update(factorint(c_g1).keys())
    if c_gam > 1:
        places.update(factorint(c_gam).keys())

    def eval_g1(u, v):
        a, b, c, d, e = g1_int
        return a * u**4 + b * u**3 * v + c * u**2 * v**2 + d * u * v**3 + e * v**4

    def eval_gam(u, v):
        A, B, C = gam_int
        return A * u**2 + B * u * v + C * v**2

    prod = 1
    for v in sorted(places):
        if v == 0:
            s = None
            for z in range(0, 30):
                for u in range(-100, 101):
                    if u == 0 and z == 0:
                        continue
                    if eval_g1(u, z) > 0 and eval_gam(u, z) != 0:
                        s = hilbert_int(g2_10, eval_gam(u, z), 0)
                        break
                if s is not None:
                    break
        elif v == 2:
            def is_sq2(n):
                if n == 0:
                    return False
                while n % 4 == 0:
                    n //= 4
                return (n % 8) == 1

            s = None
            for u in range(0, 64):
                for z in range(0, 64):
                    if u % 2 == 0 and z % 2 == 0:
                        continue
                    gv = eval_g1(u, z)
                    gm = eval_gam(u, z)
                    if is_sq2(gv) and gm != 0:
                        s = hilbert_int(g2_10, gm, 2)
                        break
                if s is not None:
                    break
        else:
            def is_sq_v(n, pr):
                if n == 0:
                    return False
                e = 0
                while n % pr == 0:
                    n //= pr
                    e += 1
                if e % 2 == 1:
                    return False
                return pow(n % pr, (pr - 1) // 2, pr) == 1

            s = None
            cands = (
                [(1, 0), (0, 1)]
                + [(u, 1) for u in range(1, min(v, 500))]
                + [(1, z) for z in range(1, min(v, 250))]
            )
            for u, z in cands:
                gv = eval_g1(u, z)
                gm = eval_gam(u, z)
                if gv != 0 and gm != 0 and is_sq_v(gv, v):
                    s = hilbert_int(g2_10, gm, v)
                    break
            if s is None:
                # Blowup fiber when v divides S0: u*L1 + z*L2 == 0 (mod v)
                A0, B0, _S0 = pt
                L1 = (1 + 4 * y) * A0 + x * B0
                L2 = x * A0 + 2 * (1 - 4 * y) * B0
                fiber_cands = []
                if L1 % v != 0:
                    u0 = (-L2 * pow(L1 % v, -1, v)) % v
                    fiber_cands.extend((u0 + k * v, 1) for k in range(-20, 21))
                if L2 % v != 0:
                    z0 = (-L1 * pow(L2 % v, -1, v)) % v
                    fiber_cands.extend((1, z0 + k * v) for k in range(-20, 21))
                for u, z in fiber_cands:
                    gv = eval_g1(u, z)
                    gm = eval_gam(u, z)
                    if gv != 0 and gm != 0 and is_sq_v(gv, v):
                        s = hilbert_int(g2_10, gm, v)
                        break
            if s is None:
                for z in range(1, 50):
                    for u in range(-200, 201):
                        gv = eval_g1(u, z)
                        gm = eval_gam(u, z)
                        if gv != 0 and gm != 0 and is_sq_v(gv, v):
                            s = hilbert_int(g2_10, gm, v)
                            break
                    if s is not None:
                        break
        assert s is not None, f"Local point search failed at v={v} for p={p}"
        prod *= s
    return prod


def solve_legendre_abc(A: int, B: int, C: int):
    X, Y, Z = symbols("X Y Z", integer=True)
    sol = diop_ternary_quadratic(A * X * X + B * Y * Y + C * Z * Z)
    assert sol is not None, f"No rational point on {A}X^2 + {B}Y^2 + {C}Z^2 = 0"
    return tuple(int(v) for v in sol)


def decoupled_ct8(p: int, use_plus_y: bool = True) -> int:
    """
    Fast O(p) decoupled Legendre solver (Proposition 3.2):
    evaluates <[g1], [g2]>_{CT(E'_p)} without solving Q_+ or forming g1.
    use_plus_y=True uses alpha1 = (p - 8y) + (1 - 4y)sqrt(2p) (which differs from
    the exact g1 class (p + 8y) + (1 + 4y)sqrt(2p) by the torsion class 2 in K^*/K^{*2}
    and guarantees -W1 = (p - 8y) + (4y - 1)(a + b) > 0 unconditionally).
    """
    q = p - 2
    x, y = is_x2_32y2(p)
    a, b = rep_a2_b2(p)
    yt = y if use_plus_y else -y
    A1 = a - b
    B1 = -(a + b)

    c1 = 1 + 4 * yt
    d1 = p + 8 * yt
    U1, v1, r1_t = solve_legendre_abc(1, -q, -2 * c1)
    u1 = x * U1 + d1 * v1
    v1_s = c1 * v1
    r1_s = x * c1 * r1_t

    a1_0, a1_1 = p - 8 * yt, 1 - 4 * yt
    sq1_0, sq1_1 = u1 * u1 + 2 * p * v1_s * v1_s, 2 * u1 * v1_s
    z1K_0 = a1_0 * sq1_0 + 2 * p * a1_1 * sq1_1
    z1K_1 = a1_0 * sq1_1 + a1_1 * sq1_0
    assert -2 * (q * r1_s * r1_s) + (2 * z1K_0 - (p + 2) * z1K_1) == 0

    W0 = a1_0 * B1 + 2 * p * a1_1
    W1 = -a1_0 - a1_1 * B1
    neg_W1 = -W1
    assert neg_W1 > 0
    U2, v2, R2 = solve_legendre_abc(1, q, -neg_W1)
    u2_s = x * A1 * U2 - W0 * v2
    v2_s = W1 * v2
    r2_s = Fraction(W1 * R2, 4)

    mz2_Q = -Fraction(r1_s) * r2_s / 8
    p12_0 = u1 * u2_s + 2 * p * v1_s * v2_s
    p12_1 = u1 * v2_s + v1_s * u2_s
    num_0 = p12_0 * B1 - 2 * p * p12_1
    num_1 = p12_1 * B1 - p12_0
    mz2_K0 = Fraction(num_0, 32 * A1 * A1)
    mz2_K1 = Fraction(num_1, 32 * A1 * A1)

    C_L = (mz2_K0 - mz2_Q - Fraction(p + 2, 2) * mz2_K1) / (-144 * q * q)
    B_L = mz2_K1 / 24 - 8 * (p + 2) * C_L
    A_L = mz2_Q + 8 * (p + 2) * B_L - 64 * (p + 2) * (p + 2) * C_L
    mz2_L = (A_L, B_L, C_L)

    g2 = make_g2(p, 1, -1)
    I, J = quartic_IJ(g2)
    Hx2, Hxz, Hz2 = H_L(g2, I)
    gam = (
        L_mul(mz2_L, Hx2, I, J)[2],
        L_mul(mz2_L, Hxz, I, J)[2],
        L_mul(mz2_L, Hz2, I, J)[2],
    )

    a1_val = Fraction(z1K_1, 32)
    a1_int = int(a1_val.numerator * a1_val.denominator)
    dg = 1
    for c in gam:
        dg = math.lcm(dg, c.denominator)
    gam_int = [int(c * dg * dg) for c in gam]
    g2_int = [int(c) for c in g2]

    c_gam = math.gcd(abs(gam_int[0]), math.gcd(abs(gam_int[1]), abs(gam_int[2])))
    places = {0, 2, 3, 5, 7, p, q}
    places.update(factorint(abs(a1_int)).keys())
    if c_gam > 1:
        places.update(factorint(c_gam).keys())

    def eval_g2(u, v):
        c0, c1_, c2, c3, c4 = g2_int
        return c0 * u**4 + c1_ * u**3 * v + c2 * u**2 * v**2 + c3 * u * v**3 + c4 * v**4

    def eval_gam(u, v):
        A, B, C = gam_int
        return A * u * u + B * u * v + C * v * v

    prod = 1
    for v in sorted(places):
        if v == 0:
            s = hilbert_int(a1_int, eval_gam(1, 0), 0) if eval_gam(1, 0) != 0 else None
            if s is None:
                for u in range(-50, 51):
                    for z in range(0, 20):
                        if (u or z) and eval_g2(u, z) > 0 and eval_gam(u, z) != 0:
                            s = hilbert_int(a1_int, eval_gam(u, z), 0)
                            break
                    if s is not None:
                        break
        elif v == 2:
            def is_sq2(n):
                if n == 0:
                    return False
                while n % 4 == 0:
                    n //= 4
                return (n % 8) == 1

            s = None
            for u in range(0, 64):
                for z in range(0, 64):
                    if u % 2 == 0 and z % 2 == 0:
                        continue
                    if is_sq2(eval_g2(u, z)) and eval_gam(u, z) != 0:
                        s = hilbert_int(a1_int, eval_gam(u, z), 2)
                        break
                if s is not None:
                    break
        else:
            def is_sq_v(n, pr):
                if n == 0:
                    return False
                e = 0
                while n % pr == 0:
                    n //= pr
                    e += 1
                return (e % 2 == 0) and pow(n % pr, (pr - 1) // 2, pr) == 1

            s = None
            cands = (
                [(1, 0), (0, 1)]
                + [(u, 1) for u in range(1, min(v, 300))]
                + [(1, z) for z in range(1, min(v, 200))]
            )
            for u, z in cands:
                if eval_g2(u, z) != 0 and eval_gam(u, z) != 0 and is_sq_v(eval_g2(u, z), v):
                    s = hilbert_int(a1_int, eval_gam(u, z), v)
                    break
            if s is None:
                for z in range(1, 50):
                    for u in range(-200, 201):
                        if eval_g2(u, z) != 0 and eval_gam(u, z) != 0 and is_sq_v(eval_g2(u, z), v):
                            s = hilbert_int(a1_int, eval_gam(u, z), v)
                            break
                    if s is not None:
                        break
        assert s is not None, f"Decoupled local point failed at v={v} for p={p}"
        prod *= s
    return prod


def run_default():
    joshi_rank2 = {
        4273, 5641, 15361, 20233, 21601, 26713, 31849,
        33289, 34129, 42073, 44281, 46273, 47353, 47713,
    }
    # Reference L-function 8-Selmer ground truth for p <= 16,000 (confirmed independently by PARI/GP)
    lfunc_gt = {
        313: -1, 1153: -1, 1321: -1, 2113: +1, 2593: +1,
        2689: -1, 2713: -1, 3001: -1, 3121: -1, 3361: -1,
        3769: -1, 4273: +1, 4801: +1, 4969: +1, 5233: +1,
        5641: +1, 7489: -1, 7561: -1, 8089: +1, 9433: -1,
        10009: +1, 11353: +1, 11833: -1, 12241: -1, 14449: +1,
        14593: -1, 15361: +1,
    }

    # Exact mod-8 twin-prime counts for 7 <= p <= 50,000
    mod8_counts = {1: 0, 3: 0, 5: 0, 7: 0}
    for p in primerange(7, 50001):
        if sympy_isprime(p - 2):
            mod8_counts[p % 8] += 1
    assert sum(mod8_counts.values()) == 704 and mod8_counts == {1: 165, 3: 178, 5: 187, 7: 174}

    twins_1mod8 = [p for p in range(17, 50001, 8) if is_prime(p) and is_prime(p - 2)]
    assert len(twins_1mod8) == 165

    # Check equivalence Law 1 == +1 <==> p = x^2 + 32 y^2 and Jacobi identity (alpha/q) == (-4/p)_8
    ct4_minus = []
    ct4_plus = []
    for p in twins_1mod8:
        q = p - 2
        c4 = law1_ct(p)
        bc = is_x2_32y2(p) is not None
        assert (c4 == +1) == bc
        a, b = rep_a2_b2(p)
        alpha = (a - 1) ** 2 + (b - 1) ** 2
        j_alpha = 1 if pow(alpha % q, (q - 1) // 2, q) == 1 else -1
        assert j_alpha == c4
        if c4 == -1:
            ct4_minus.append(p)
        else:
            ct4_plus.append(p)

    assert len(ct4_minus) == 82 and len(ct4_plus) == 83
    assert all(p in ct4_plus for p in joshi_rank2)

    # Compute exact 8-Selmer pairing via both Fisher (g1, g2) and Proposition 3.2 decoupled O(p) solver
    ct8_minus = []
    ct8_plus = []
    for p in ct4_plus:
        q = p - 2
        x, y = is_x2_32y2(p)
        assert pow((1 + 4 * y) % q, (q - 1) // 2, q) == 1
        assert pow((1 - 4 * y) % q, (q - 1) // 2, q) == 1
        c8 = fisher_ct8(p)
        d8 = decoupled_ct8(p, use_plus_y=True)
        assert c8 == d8, f"Decoupled mismatch at p={p}: {d8} vs {c8}"
        if p in lfunc_gt:
            assert c8 == lfunc_gt[p], f"Mismatch at p={p}: {c8} vs {lfunc_gt[p]}"
        if c8 == -1:
            ct8_minus.append(p)
        else:
            ct8_plus.append(p)

    assert all(p in ct8_plus for p in joshi_rank2)
    assert len(ct8_minus) == 43 and len(ct8_plus) == 40

    print("=== DEFAULT VERIFICATION PASSED (100% EXACT) ===")
    print(f"All twins 7 <= p <= 50,000:                  704 (mod 8: {mod8_counts})")
    print(f"  2-Selmer resolved (p = 3,5,7 mod 8):       539/704 (76.56%)")
    print(f"  After 4- & 8-Selmer (+125):                664/704 (94.32%)")
    print(f"Twins p = 1 (mod 8), p <= 50,000:            165")
    print(f"  4-Selmer killed (p != x^2+32y^2, a = 1):   82 (49.70%) -> Sha[2^inf] = (Z/2Z)^2")
    print(f"  8-Selmer killed (CT8 = -1, a = 2):         43 (26.06%) -> Sha[2^inf] = (Z/4Z)^2")
    print(f"  Surviving 8-Selmer (rank 2 or ord 8):      40 (24.24%) [contains 14/14 Joshi rank-2]")
    print(f"  Prop. 3.2 decoupled O(p) vs Fisher:        83/83 (100%)")
    print(f"  Local solubility Jacobi checks at q:       165/165 & 83/83 (100%)")
    print(f"  Reference L-function table checks:         27/27 (100%)")
    print(f"  Total unconditionally proved rank 0:       125/165 (75.76%)")


def run_records():
    print("\n=== HIGH-CONDUCTOR 8-SELMER & 4-SELMER CERTIFICATES ===")
    rec8 = [
        10**12 + 7521,
        10**12 + 14529,
        10**18 + 73521,
        10**18 + 74553,
        10**24 + 116721,
        10**24 + 139473,
    ]
    for p in rec8:
        t0 = time.time()
        assert p % 8 == 1 and sympy_isprime(p) and sympy_isprime(p - 2)
        assert law1_ct(p) == +1
        c8 = decoupled_ct8(p, use_plus_y=True)
        assert c8 == -1
        digits_N = len(str(32 * p * (p - 2)))
        print(f"  [8-Selmer] p = {p} (N has {digits_N} digits): CT8 = {c8:+d} -> rank 0, Sha[2^inf]=(Z/4)^2 [{time.time()-t0:.2f}s]")

    rec4 = [
        ("10^12 + 3801", 10**12 + 3801, -1),
        ("10^18 + 6633", 10**18 + 6633, -1),
        ("1692923232*10^4020 + 1 (Dubner)", 1692923232 * 10**4020 + 1, -1),
        ("20568*10^4044 + 1 (author)", 20568 * 10**4044 + 1, -1),
    ]
    for label, p, expected in rec4:
        t0 = time.time()
        c4 = law1_ct(p)
        assert c4 == expected
        digits_N = int(math.log10(32) + 2 * math.log10(p)) + 1
        print(f"  [4-Selmer] {label} (N has {digits_N:,} digits): CT4 = {c4:+d} [{time.time()-t0:.2f}s]")


def run_censuses():
    print("\n=== EXTENDED CENSUSES (4-Selmer <= 10^7, 8-Selmer <= 700,000, 300 pairs > 10^8) ===")
    # 1. Exhaustive 8-Selmer up to 700,000
    c300_a1 = c300_a2 = c300_bc = 0
    c700_a2 = c700_bc = 0
    for p in primerange(17, 700001):
        if p % 8 == 1 and sympy_isprime(p - 2):
            c4 = law1_ct(p)
            if c4 == -1:
                if p <= 300000:
                    c300_a1 += 1
            else:
                c8 = decoupled_ct8(p, use_plus_y=True)
                c700_bc += 1
                if c8 == -1:
                    c700_a2 += 1
                if p <= 300000:
                    c300_bc += 1
                    if c8 == -1:
                        c300_a2 += 1
    assert c300_a1 == 364 and c300_bc == 390 and c300_a2 == 168
    assert c700_bc == 784 and c700_a2 == 350
    print(f"  p <= 300,000: 754 twins (364 a=1, {c300_a2}/{c300_bc} = {100*c300_a2/c300_bc:.2f}% a=2)")
    print(f"  p <= 700,000: {c700_a2}/{c700_bc} = {100*c700_a2/c700_bc:.2f}% a=2 within p = x^2+32y^2")

    # 2. First 300 pairs above 10^8 with p = x^2 + 32 y^2
    s150 = s300 = n_found = 0
    p = 10**8 + 1
    while n_found < 300:
        if sympy_isprime(p) and sympy_isprime(p - 2) and law1_ct(p) == +1:
            c8 = decoupled_ct8(p, use_plus_y=True)
            n_found += 1
            if c8 == -1:
                s300 += 1
                if n_found <= 150:
                    s150 += 1
        p += 8
    print(f"  p > 10^8 sample: first 150 = {s150}/150 ({100*s150/150:.2f}%), next 150 = {s300-s150}/150 ({100*(s300-s150)/150:.2f}%), total 300 = {s300}/300 ({100*s300/300:.2f}%)")

    # 3. Exhaustive 4-Selmer up to 10^7
    n_tot = n_a1 = 0
    for p in primerange(17, 10**7 + 1):
        if p % 8 == 1 and sympy_isprime(p - 2):
            n_tot += 1
            if law1_ct(p) == -1:
                n_a1 += 1
    assert n_tot == 14759 and n_a1 == 7396
    print(f"  p <= 10^7 4-Selmer: {n_a1}/{n_tot} = {100*n_a1/n_tot:.4f}% with a = 1")


def run_giants(pfgw_path: str):
    import gmpy2

    print("\n=== GIANT PROTH TWIN-PRIME 4-SELMER CERTIFICATES (via pfgw64 + gmpy2) ===")
    proth_cases = [
        ("T5K #8", 65516468355, 333333, -1),
        ("T5K #7", 15898321815, 333645, -1),
        ("T5K #3", 152748736824915, 480480, +1),
        ("T5K #2", 3756801695685, 666669, +1),
        ("T5K #1", 2996863034895, 1290000, +1),
    ]
    for label, k, n, expected in proth_cases:
        t0 = time.time()
        with tempfile.TemporaryDirectory() as td:
            expr = f"{2 * k}*2^{n - 1}+1"
            cmd = [pfgw_path, "-N", "-T4", "-gos{2,2}{2,2}", "-f0", f"-q{expr}"]
            subprocess.run(cmd, cwd=td, capture_output=True, text=True, check=False)
            gfi_files = [f for f in os.listdir(td) if f.endswith(".gfi")]
            assert gfi_files, f"pfgw64 did not emit a .gfi file for {label}"
            with open(os.path.join(td, gfi_files[0]), "r") as fh:
                nums = [ln.strip() for ln in fh if ln.strip().isdigit()]
            R = gmpy2.mpz(nums[-1])
            p = gmpy2.mpz(k) * (gmpy2.mpz(1) << n) + 1
            assert gmpy2.powmod(R, 2 * k, p) == 1
            q4 = gmpy2.powmod(R, k, p)
            val = +1 if q4 == 1 else (-1 if q4 == p - 1 else 0)
            assert val == expected
            print(f"  [{label}] {k}*2^{n}+1: (2/p)_4 = {val:+d} (self-check R^(2k)==1 OK) [{time.time()-t0:.1f}s]")


def main():
    parser = argparse.ArgumentParser(description="4-Selmer & 8-Selmer certificate for E_p : y^2 = x(x-2)(x-p)")
    parser.add_argument("--records", action="store_true", help="Verify 10^12-10^24 8-Selmer and decimal 4-Selmer records")
    parser.add_argument("--censuses", action="store_true", help="Reproduce extended censuses up to 700k, 10^7, and 10^8")
    parser.add_argument("--giants", action="store_true", help="Verify giant Proth twin primes (requires --pfgw)")
    parser.add_argument("--pfgw", type=str, default=r"pfgw64.exe", help="Path to pfgw64 executable for --giants")
    args = parser.parse_args()

    run_default()
    if args.records:
        run_records()
    if args.censuses:
        run_censuses()
    if args.giants:
        run_giants(args.pfgw)


if __name__ == "__main__":
    main()
