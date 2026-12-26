"""High-precision diagnostics, independent of the rigorous ball checker."""

import json
from math import comb
import mpmath as m

m.mp.dps = 130
R = m.mpf


def evalpoly(coef, x):
    return m.polyval(list(reversed(coef)), x)


def primitive(coef):
    return [R(0)] + [c / (i + 1) for i, c in enumerate(coef)]


def legendre(j):
    return [
        R(0)
        if (i + j) % 2
        else R((-1) ** ((j - i) // 2) * comb(j, (j - i) // 2) * comb(i + j, j)) / 2**j
        for i in range(j + 1)
    ]


def profile(case):
    t = list(map(R, case["contacts"]))
    w = [R(b) / s for b, s in zip(case["weights"], case["scales"])]
    poly = [R(1) / 2, R(3) / 4] + [R(0)] * (2 * case["J"] - 1)
    for j in range(2, len(poly)):
        p = legendre(j)
        coef = (
            (j + R("0.5"))
            * (j - 1)
            * j
            * (j + 1)
            * (j + 2)
            * sum(v * evalpoly(p, a) for v, a in zip(w, t))
        )
        for i, c in enumerate(p):
            poly[i] += coef * c
    return poly, t, w


def check(case, X, W):
    f, a, b = profile(case)
    dg = [i * f[i] for i in range(1, len(f))]
    assert max(abs(evalpoly(p, x)) for x in a for p in [f, dg]) < R("1e-65")
    p = list(f)
    p[0] -= R(1) / 2
    p[1] -= R(3) / 4
    h = primitive(p)
    h[0] = -evalpoly(h, -1)
    y = primitive(h)
    y[0] = -evalpoly(y, -1)
    assert abs(evalpoly(y, 1)) + abs(evalpoly(h, 1)) < R("1e-90")
    direct = sum(w * (evalpoly(y, x) / (1 - x * x)) ** 2 for x, w in zip(X, W))
    dual = -sum(w * (R(1) / 2 + 3 * x / 4) for x, w in zip(a, b))
    assert abs(direct - dual) < R("1e-90")
    # Check the entire first variation on monomials of degrees 0 through 2J.
    # Remove the degree-zero and degree-one components in the L2 inner product.
    vals = [evalpoly(y, x) / (1 - x * x) ** 2 for x in X]
    for j in range(2, len(f)):
        q = [R(0)] * j + [R(1)]
        q[0] = -R(1) / (j + 1) if j % 2 == 0 else 0
        q[1] = -R(3) / (j + 2) if j % 2 else 0
        d = primitive(q)
        d[0] = -evalpoly(d, -1)
        u = primitive(d)
        u[0] = -evalpoly(u, -1)
        lhs = sum(w * v * evalpoly(u, x) for x, w, v in zip(X, W, vals))
        rhs = sum(w * evalpoly(q, x) for w, x in zip(b, a))
        assert abs(lhs - rhs) < R("1e-89")
    return direct


if __name__ == "__main__":
    X, W = m.gauss_quadrature(44, "legendre")
    energies = [check(t, X, W) for t in json.load(open("cases.json"))]
    free = R(25) / 192 - 3 * m.log(2) / 16
    assert all(v > w for v, w in zip(energies, energies[1:] + [free]))
    print(
        "20 profiles passed contacts, endpoint moments, direct energy and all independent first variations"
    )
    print("Free energy", m.nstr(free, 16))
    print("J=20 two-wave energy", m.nstr(energies[-1], 16))
