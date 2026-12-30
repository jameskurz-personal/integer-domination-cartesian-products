#!/usr/bin/env python3
"""Exact rational Bernstein verifier for the 13/5 partial-cover inequality (Theorem thm:slope).

Certifies ((p - t) * u * P - t * (p * u - t)) * Q - p * (1 - t) * u * P >= 0 on [0, 1]
with p = 13/5, L = 109/200, u = p - (p - 1) * t,
P = sum_{j=0}^7 (2 * p * L * (1 - t))^j / j!,
Q = sum_{j=0}^5 (-L * t)^j / j!.
"""
from fractions import Fraction as Q
from math import comb, factorial

if not __debug__:
    raise RuntimeError("assertions required")


def poly_add(a, b):
    n = max(len(a), len(b))
    return [
        (a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0))
        for i in range(n)
    ]


def poly_sub(a, b):
    return poly_add(a, [-x for x in b])


def poly_mul(a, b):
    res = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_pow(a, k):
    res = [Q(1)]
    for _ in range(k):
        res = poly_mul(res, a)
    return res


def poly_scale(c, a):
    return [c * x for x in a]


def bernstein(coeffs):
    d = len(coeffs) - 1
    out = []
    for i in range(d + 1):
        s = Q(0)
        for k in range(i + 1):
            s += coeffs[k] * Q(comb(i, k), comb(d, k))
        out.append(s)
    return out


def main():
    p = Q(13, 5)
    L = Q(109, 200)
    t = [Q(0), Q(1)]
    one_minus_t = [Q(1), Q(-1)]
    u = [p, -(p - 1)]  # p - (p - 1) * t
    p_minus_t = [p, Q(-1)]

    P = [Q(0)]
    for j in range(8):
        P = poly_add(P, poly_scale(Q(1, factorial(j)) * (2 * p * L) ** j, poly_pow(one_minus_t, j)))

    Q_poly = [Q(0)]
    for j in range(6):
        Q_poly = poly_add(Q_poly, poly_scale(Q(1, factorial(j)) * (-L) ** j, poly_pow(t, j)))

    pu_minus_t = poly_sub(poly_scale(p, u), t)
    term1 = poly_sub(poly_mul(poly_mul(p_minus_t, u), P), poly_mul(t, pu_minus_t))
    expr = poly_sub(poly_mul(term1, Q_poly), poly_scale(p, poly_mul(poly_mul(one_minus_t, u), P)))

    while len(expr) > 1 and expr[-1] == 0:
        expr.pop()

    b = bernstein(expr)
    min_b = min(b)
    assert min_b >= 0, f"negative Bernstein coefficient: {min_b}"
    print(f"ACCEPT slope 13/5: degree {len(expr) - 1}, {len(b)} Bernstein coefficients, min = {min_b} ({float(min_b):.6e})")


if __name__ == "__main__":
    main()
