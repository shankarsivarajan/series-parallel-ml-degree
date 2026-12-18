"""Section 6: cycles with a binary vertex.

c4         -- Theorem 6.1, mldeg C(2,J,K,L)
c4_coeffs  -- Corollary 6.2, the coefficients c_ab for fixed K, solved from the values with J, L <= K
onebinary  -- Theorem 6.3, mldeg C(2,L_1,...,L_r,K) by the transfer matrices T^{J,L}
bm         -- the formula of Brysiewicz and Maraj for 2 x L x K tables, in the Stirling form
"""
from functools import lru_cache
from math import comb, factorial

import sympy as sp


@lru_cache(maxsize=None)
def stirling2(n, k):
    if n == k:
        return 1
    if k == 0 or k > n:
        return 0
    return k * stirling2(n - 1, k) + stirling2(n - 1, k - 1)


def c4(J, K, L):
    return sum((-1) ** (J + L + s + t + pi) * stirling2(J, s) * stirling2(L, t) * comb(s, pi) * comb(t, pi)
               * factorial(pi) * factorial(s + t - pi - 1) * ((s - 1) * (t - 1) + 1 - pi) ** K
               for s in range(1, J + 1) for t in range(1, L + 1) for pi in range(min(s, t) + 1))


def c4_coeffs(K):
    """{(a, b): c_ab} with mldeg C(2,J,K,L) = sum c_ab a^J b^L, from the values for 1 <= J, L <= K."""
    M = sp.Matrix([[sp.Integer(a) ** J * sp.Integer(b) ** L for a in range(1, K + 1) for b in range(1, K + 1)]
                   for J in range(1, K + 1) for L in range(1, K + 1)])
    rhs = sp.Matrix([c4(J, K, L) for J in range(1, K + 1) for L in range(1, K + 1)])
    sol = M.LUsolve(rhs)
    keys = [(a, b) for a in range(1, K + 1) for b in range(1, K + 1)]
    return {k: sol[i] for i, k in enumerate(keys)}


# ------------------------------------------------------------------ Theorem 6.3
ZS = [frozenset(z) for z in [(), ('0',), ('i',), ('0', 'i')]]
_x = sp.Symbol('x')


@lru_cache(maxsize=None)
def _egf(a, b, k1, k2, L):
    e = (sp.exp(a * _x) - 1) ** k1 * (sp.exp(b * _x) - 1) ** k2
    return sp.series(e, _x, 0, L + 1).removeO().coeff(_x, L)


def transfer(J, L, st, st2):
    """T^{J,L}_{(s,Z),(s',Z')} as defined before Theorem 6.3."""
    (s, Z), (s2, Z2) = st, st2
    m = s + len(Z)
    tot = 0
    for k in range(0, min(s, s2) + 1):
        g = s2 - k
        pr = 1
        for i in range(s - k):
            pr *= -(s2 + i)
        tot += comb(s, k) * pr * sp.Rational(factorial(L), factorial(g)) * _egf(m - 2, m - 1, k + len(Z & Z2),
                                                                                  g + len(Z2 - Z), L)
    return (-1) ** (J * L) * tot


def ct(Ls):
    """{t: c_t} for C(2, L_1, ..., L_r, K)."""
    vec = {(0, frozenset(('0', 'i'))): 1}
    J = 2
    for L in Ls:
        new = {}
        for st, c in vec.items():
            for s2 in range(L + 1):
                for Z2 in ZS:
                    v = transfer(J, L, st, (s2, Z2))
                    if v:
                        new[(s2, Z2)] = new.get((s2, Z2), 0) + c * v
        vec, J = new, L
    out = {}
    for (s, _), c in vec.items():
        out[s] = out.get(s, 0) + c
    return {t: c for t, c in sorted(out.items()) if c}


def onebinary(Ls, K, cts=None):
    cts = ct(tuple(Ls)) if cts is None else cts
    f = lambda K: sum(c * (-1) ** (t - 1) * factorial(t - 1) * t ** K for t, c in cts.items() if t >= 1)
    assert abs(f(1)) == 1
    return (1 if f(1) == 1 else -1) * f(K)


def bm(L, K):
    """mldeg(2 x L x K) = (-1)^(L-1) sum_m (-1)^(m-1) (m-1)! S(L, m) m^K."""
    return (-1) ** (L - 1) * sum((-1) ** (m - 1) * factorial(m - 1) * stirling2(L, m) * m ** K for m in range(1, L + 1))
