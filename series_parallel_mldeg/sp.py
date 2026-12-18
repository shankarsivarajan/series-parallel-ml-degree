"""Sections 7.5-7.6: paths, branches, parallel products, and the (x, g, y) calculus of Theorem 7.6.

path_closed    -- Proposition 7.4, the stated coordinates of p_l
branch_law     -- Proposition 7.5, b_X computed stratum by stratum as in its proof (Lemmas 5.1, 5.2, eq. (1))
branch_strata  -- the per-stratum coefficients stated in that proof
xgy_rule       -- Theorem 7.6, (x, g, y) of a network from the recursion
"""
from math import factorial

import sympy as sp

from .cycles import stirling2
from .laws import xgy

V_VEC = sp.Matrix([-6, -5, -8, 6, 6, 6, -16, 5])
W_VEC = sp.Matrix([3, 2, 4, -2, -2, -2, 4, -1])


def path_closed(l):
    if l == 1:
        return sp.Matrix([1, 1, 0, 0, 0, 0, 0, 0])
    P = lambda e: sp.Integer(2) ** e
    return sp.Matrix([(2 * l - 1) * P(l - 1), P(l) - 1, (l - 1) * P(l + 1), -2 * (P(l - 1) - 1), -2 * (P(l - 1) - 1),
                      -(2 * l - 3) * P(l - 1), 4 * (P(l - 2) - 1), 1])


def branch_stratum_law(m):
    """The law contributed by one point of a stratum with m distinct points, before integrating over the stratum:
    returned as (constant part, number of ordered pairs i != j whose odds ratio p_i/p_j moves)."""
    a_U, a_0, a_Z, a_p = m - 1, m - 1, 2 - m, -1        # Lemma 5.1, the sign (-1)^X squared away
    L = {'gen': 0, 'one': 0, 'single': 0, 'zrow': 0, 'zcol': 0, 'diag': 0, 'triple': 0, 'zero': 0}
    L['gen'] += 2 * a_U * a_p * m                         # U x delta_p and delta_p x U: 1_{C*} = gen + one
    L['one'] += 2 * a_U * a_p * m
    L['one'] += m * a_p ** 2                              # delta_p x delta_p
    L['zrow'] += 2 * a_0 ** 2                             # (0,0), (oo,oo)
    L['diag'] += 2 * a_0 ** 2                             # (0,oo), (oo,0)
    L['triple'] += 4 * a_0 * a_Z                          # (0,Z), (oo,Z), (Z,0), (Z,oo)
    L['zero'] += a_Z ** 2                                 # (Z,Z)
    L['zcol'] += 2 * m * a_p * a_Z                        # (p,Z), (Z,p)
    L['single'] += 4 * m * a_0 * a_p                      # (0,p), (oo,p), (p,0), (p,oo)
    return L, m * (m - 1) * a_p ** 2


def branch_strata(m):
    """Coefficients of gamma_m in the contribution of one stratum (after integration over Conf_m(C*)/C*)."""
    const, moving = branch_stratum_law(m)
    gamma = (-1) ** (m - 1) * factorial(m - 1)
    out = {k: v * gamma for k, v in const.items()}
    out['gen'] += moving * (-gamma)                       # each moving pair: -gamma_m 1_{C* - 1}
    return {k: sp.Rational(v, gamma) for k, v in out.items()}


def branch_law(X):
    tot = sp.zeros(8, 1)
    for m in range(1, X + 1):
        gamma = (-1) ** (m - 1) * factorial(m - 1)
        c = branch_strata(m)
        tot += stirling2(X, m) * gamma * sp.Matrix([c[b] for b in
                                                    ['gen', 'one', 'single', 'zrow', 'zcol', 'diag', 'triple', 'zero']])
    return tot


# ------------------------------------------------------------------ Theorem 7.6
STU = sp.Matrix([[3, 1, -4], [4, 2, -4], [1, 1, -1]])     # (s, t, u) = STU (x, g, y)


def stu(t):
    return tuple(STU * sp.Matrix(t))


def from_stu(t):
    return tuple(STU.inv() * sp.Matrix(t))


def ser_rule(a, b):
    s1, t1, u1 = stu(a)
    s2, t2, u2 = stu(b)
    return from_stu((s1 * s2, t1 * t2, u1 * t2 + t1 * u2))


def par_rule(a, b):
    return (a[0] * b[0], a[1] * b[0] + a[0] * b[1], a[2] * b[2])


def edge_xgy():
    return (sp.Integer(0), sp.Integer(1), sp.Integer(0))


def branch_xgy(X):
    e = (-1) ** X
    return (e * -(2 ** X - 1), e * (3 * 2 ** X - 6), -e)


def closing_xgy(t, K):
    x, g, y = t
    return abs(4 * y - 3 * x - (2 ** K - 1) * g)


def theta_formula(ls):
    a = lambda l: (l - 2) * 2 ** (l - 1) + 1
    c = lambda l: (2 * l - 3) * 2 ** (l - 1) + 1
    g = lambda l: (2 * l - 1) * 2 ** (l - 1)
    from math import prod
    pc = prod(c(l) for l in ls)
    pa = prod(a(l) for l in ls)
    s = sum(g(l) * prod(c(m) for j, m in enumerate(ls) if j != i) for i, l in enumerate(ls))
    return 4 * pa - 3 * pc + s


def k2n_formula(Xs):
    Q = [2 ** X - 1 for X in Xs]
    from itertools import combinations
    from math import prod
    e = sum(prod(c) for c in combinations(Q, len(Q) - 1))
    return 3 * (len(Q) - 1) * prod(Q) - 3 * e + 4


def cycle_formula(n, K):
    return (2 * n - 5) * 2 ** (n - 3) * (2 ** K - 2) + 1
