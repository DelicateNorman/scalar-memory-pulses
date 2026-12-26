"""Existence and positivity checks. No optimizer is used."""

import json
from pathlib import Path
from flint import arb as R, arb_mat as M, arb_poly as P, acb_poly as C, ctx

ctx.prec = 1400


def system(n, u, scale):
    k = len(scale)
    a = u[:k]
    b = u[k:]
    x = P([0, 1])
    pol = [P([1]), x]
    for l in range(1, 2 * n):
        pol.append(((2 * l + 1) * x * pol[-1] - l * pol[-2]) * (R(1) / (l + 1)))
    pol = pol[2:]

    def basis(w):
        return M([[p(t) / s for p in w] for t, s in zip(a, scale)])

    D = [
        R(2 * i + 1) * (i - 1) * i * (i + 1) * (i + 2) / 2 for i in range(2, 2 * n + 1)
    ]
    B = basis(pol)
    T = basis([p.derivative() for p in pol])
    G = M([[D[j] * row[j] for j in range(len(D))] for row in B.tolist()])
    U = M([[D[j] * row[j] for j in range(len(D))] for row in T.tolist()])
    K = G * B.transpose()
    H = G * T.transpose()
    Q = U * T.transpose()
    rho = P([R(1) / 2, R(3) / 4])
    alpha = M([[v] for v in b])
    f = rho + sum(
        (c * p for c, p in zip((G.transpose() * alpha).entries(), pol)), P([0])
    )
    g = f.derivative()
    h = g.derivative()
    F = [f(t) / s for t, s in zip(a, scale)]
    J = [g(t) / s for t, s in zip(a, scale)]
    L = [h(t) / s for t, s in zip(a, scale)]
    jac = M(
        [
            [H[i, j] * b[j] + (J[i] if i == j else 0) for j in range(k)]
            + [K[i, j] for j in range(k)]
            for i in range(k)
        ]
        + [
            [Q[i, j] * b[j] + (L[i] if i == j else 0) for j in range(k)]
            + [H[j, i] for j in range(k)]
            for i in range(k)
        ]
    )
    return f, M([[v] for v in F + J]), jac, K


def verify(case):
    n = case["J"]
    a = list(map(R, case["contacts"]))
    b = list(map(R, case["weights"]))
    s = list(map(R, case["scales"]))
    k = len(a)
    m = 2 * k
    assert 1 <= k <= n and len(b) == len(s) == k and all(t > 0 for t in s)
    u = [v.mid() for v in a + b]
    r = R("1e-100")
    B = [t + R(0, r) for t in u]
    assert all(B[i] < B[i + 1] for i in range(k - 1)) and all(t > 0 for t in B[k:])
    _, F, J, _ = system(n, u, s)
    f, _, L, _ = system(n, B, s)
    A = J.inv()
    I = M([[int(i == j) for j in range(m)] for i in range(m)])
    err = -A * F + (I - A * L) * M([[R(0, r)] for i in range(m)])
    assert all(abs(t) < r for t in err.entries())
    h = f
    for t in B[:k]:
        h = h // (P([-t, 1]) ** 2)
    d = 2 * (n - k)
    assert h.degree() == d and h[d] > 0
    if d:
        z = C(h).roots(tol=1e-12, maxprec=1200)
        assert len(z) == d
        rad = R("1e-8")
        centers = [u.mid() for u in z]
        for i, t in enumerate(centers):
            assert abs(t.imag) > rad
            assert all(abs(t - u) > 2 * rad for u in centers[:i])
            tay = C(h)(C([t, 1]))
            assert abs(tay[0]) + sum(
                abs(tay[j]) * rad**j for j in range(2, d + 1)
            ) < rad * abs(tay[1])
    E = -sum((R(1) / 2 + 3 * t / 4) * w / c for t, w, c in zip(B[:k], B[k:], s))
    assert E > 0
    return d, E


if __name__ == "__main__":
    data = json.loads(Path("cases.json").read_text())
    print("J    contacts    residual degree   E_two")
    for case in data:
        d, E = verify(case)
        print(f"{case['J']:2d} {len(case['contacts']):10d} {d:15d}   {E.str(13)}")
    assert [case["J"] for case in data] == list(range(1, 21))
    rejected = 0
    for n, key, offset in [
        (3, "contacts", R("1e-27")),
        (6, "weights", R("-1")),
        (7, "weights", R("1e-30")),
        (11, "scales", R(1)),
        (18, "contacts", R("1e-18")),
        (20, "weights", R("1e-45")),
    ]:
        case = json.loads(json.dumps(data[n - 1]))
        case[key][0] = (R(case[key][0]) + offset).str(190, radius=False)
        try:
            verify(case)
        except AssertionError:
            rejected += 1
    assert rejected == 6
    print("Six invalid certificates rejected")
