"""Section 7.2: laws of 2 x 2 marginals, and the series and parallel calculus on them.

A law is a Klein-invariant measure c_gen 1_{C* - 1} + c_one delta_1 + sum over zero patterns, stored as a dict over
B = (gen, one, single, zrow, zcol, diag, triple, zero), each zero-pattern coordinate the total over its Klein orbit.

parallel -- Lemma 7.2: Hadamard product, multiplicative convolution on odds ratios and union of zero patterns.
series   -- Lemma 3.3(2) with Lemmas 5.1 and 5.2: the law of A1 diag(1, theta) A2. Integrating over theta turns the
            law of A2 into a measure on its pair of columns; these are pushed through each representative A1, and the
            pair is read off as a type. The generic family A1 = [[1, 1], [1, psi1]] is integrated over psi1.
Exact arithmetic throughout (sympy).
"""
import itertools
from collections import defaultdict

import sympy as sp

B = ['gen', 'one', 'single', 'zrow', 'zcol', 'diag', 'triple', 'zero']
Z, OO = 'Z', 'oo'
PSI1 = sp.Symbol('psi1')


def vec(L):
    return sp.Matrix([sp.nsimplify(L.get(b, 0)) for b in B])


def law(v):
    return {b: v[i] for i, b in enumerate(B) if v[i] != 0}


def xgy(v):
    """(x, g, y) = (c_one - c_gen, c_gen, x + c_single / 4)."""
    x = v[1] - v[0]
    return (x, v[0], x + sp.Rational(1, 4) * v[2])


def korb(zs):
    n = len(zs)
    if n == 1:
        return 'single'
    if n == 2:
        rows = {i for i, _ in zs}
        cols = {j for _, j in zs}
        return 'zrow' if len(rows) == 1 else ('zcol' if len(cols) == 1 else 'diag')
    return 'triple' if n == 3 else 'zero'


ATOMS = defaultdict(list)
for _n in range(1, 5):
    for _zs in itertools.combinations([(0, 0), (0, 1), (1, 0), (1, 1)], _n):
        ATOMS[korb(frozenset(_zs))].append(frozenset(_zs))


# ------------------------------------------------------------------ Lemma 7.2
def parallel(L1, L2):
    g1, o1, g2, o2 = (sp.nsimplify(L.get(k, 0)) for L in (L1, L2) for k in ('gen', 'one'))
    x1, x2 = o1 - g1, o2 - g2
    # 1_{C*-1} * 1_{C*-1} = -2 * 1_{C*-1} - delta_1;  1_{C*-1} * delta_1 = 1_{C*-1};  delta_1 * delta_1 = delta_1
    out = defaultdict(lambda: 0, {'gen': -2 * g1 * g2 + g1 * o2 + o1 * g2, 'one': -g1 * g2 + o1 * o2})
    per = lambda L, z: sp.Rational(1, len(ATOMS[korb(z)])) * sp.nsimplify(L.get(korb(z), 0))
    allz = [frozenset()] + [z for k in ATOMS for z in ATOMS[k]]
    for z1 in allz:
        for z2 in allz:
            if z1 or z2:
                c1 = x1 if not z1 else per(L1, z1)
                c2 = x2 if not z2 else per(L2, z2)
                out[korb(z1 | z2)] += c1 * c2
    return {k: v for k, v in out.items() if v != 0}


# ------------------------------------------------------------------ series connection
def _ptype(w):
    return w if w in (Z, OO, 0) else 'C'


def _image(A, z):
    """The column A (z, 1)^T (or A (1, 0)^T for z = oo) as a point of P^1 or Z."""
    if z == Z:
        return Z
    top, bot = (A[0, 0], A[1, 0]) if z == OO else (A[0, 0] * z + A[0, 1], A[1, 0] * z + A[1, 1])
    top, bot = sp.simplify(top), sp.simplify(bot)
    if top == 0 and bot == 0:
        return Z
    if bot == 0:
        return OO
    return sp.simplify(top / bot)


def _push_uniform(A):
    """Image of 1_{C*} under z -> A(z): (coefficient of U = 1_{C*}, {point: coefficient}) (Lemma 5.1, J = 2)."""
    if A == sp.zeros(2, 2):
        return 0, {}
    if sp.simplify(A.det()) != 0:                       # Mobius: 1_{P^1} - delta_{A(0)} - delta_{A(oo)}
        pts = defaultdict(int)
        pts[0] += 1
        pts[OO] += 1
        pts[_image(A, 0)] -= 1
        pts[_image(A, OO)] -= 1
        return 1, {k: v for k, v in pts.items() if v}
    k = A.nullspace()[0]                                  # rank one: C* -> image point, except the kernel point
    kz = OO if k[1] == 0 else sp.simplify(k[0] / k[1])
    if _ptype(kz) != 'C':
        return 0, {}
    a = _image(A, sp.Rational(1009, 7) if kz != sp.Rational(1009, 7) else 3)
    return 0, {a: -1, Z: 1}


def _atom(w1, w2):
    if _ptype(w1) == 'C' and _ptype(w2) == 'C':
        return ('psi', sp.simplify(w1 / w2))
    zs = set()
    for j, w in ((0, w1), (1, w2)):
        if w == Z:
            zs |= {(0, j), (1, j)}
        elif w == 0:
            zs.add((0, j))
        elif w == OO:
            zs.add((1, j))
    return ('atom', korb(frozenset(zs)))


def _lift(L2):
    """Measure on the pair of columns of diag(1, theta) A2 after integrating theta (Lemma 3.3(2))."""
    out = [('UU', sp.nsimplify(L2.get('gen', 0))), ('Diag', sp.nsimplify(L2.get('one', 0) - L2.get('gen', 0)))]
    for name, c in L2.items():
        if name in ('gen', 'one') or c == 0:
            continue
        for zs in ATOMS[name]:
            col = []
            for j in (0, 1):
                ent = {i for i, jj in zs if jj == j}
                col.append(Z if ent == {0, 1} else (0 if ent == {0} else (OO if ent == {1} else 'C')))
            ca = sp.Rational(1, len(ATOMS[name])) * c
            if col[0] == 'C' and col[1] != 'C':
                out.append(('Ux', col[1], ca))
            elif col[1] == 'C' and col[0] != 'C':
                out.append(('xU', col[0], ca))
            # both columns special: a theta-orbit of one point, chi(C*) = 0
    return out


def _series_rep(A1, L2):
    res = defaultdict(lambda: 0)
    cU, pts = _push_uniform(A1)

    def add(w1, w2, c):
        res[_atom(w1, w2)] += c

    for kind in _lift(L2):
        if kind[0] == 'UU':                               # two independent pushforwards (Lemma 5.2)
            c = kind[1]
            for q, b in pts.items():
                if _ptype(q) == 'C':
                    res['U'] += 2 * c * cU * b
            for p, a in pts.items():
                for q, b in pts.items():
                    add(p, q, c * a * b)
        elif kind[0] == 'Diag':                           # the diagonal: U-part gives psi = 1 over C*, chi 0
            for p, a in pts.items():
                add(p, p, kind[1] * a)
        else:
            _, s, c = kind
            ws = _image(A1, s) if s in (0, OO) else Z
            for p, a in pts.items():
                add(p, ws, c * a) if kind[0] == 'Ux' else add(ws, p, c * a)
            if cU and _ptype(ws) == 'C':
                res['U'] += c * cU
    return res


def _to_basis(res, integrate, weight):
    out = defaultdict(lambda: 0)
    f = -1 if integrate else 1                            # chi(C* - {1}) = -1 for terms constant in psi1
    for k, v in res.items():
        v = sp.simplify(v)
        if v == 0:
            continue
        if k == 'U':
            out['gen'] += f * v * weight
            out['one'] += f * v * weight
        elif k[0] == 'psi':
            val = k[1]
            if integrate and val.has(PSI1):
                assert sp.simplify(val - PSI1) == 0 or sp.simplify(val - 1 / PSI1) == 0, val
                out['gen'] += v * weight                  # psi1^{+-1} sweeps C* - {1}
            elif val == 1:
                out['one'] += f * v * weight
            else:
                raise ValueError(("non-uniform point mass", val))
        else:
            out[k[1]] += f * v * weight
    return out


def series(L1, L2):
    total = defaultdict(lambda: 0)
    if L1.get('gen', 0):
        for k, v in _to_basis(_series_rep(sp.Matrix([[1, 1], [1, PSI1]]), L2), True, L1['gen']).items():
            total[k] += v
    if L1.get('one', 0):
        for k, v in _to_basis(_series_rep(sp.Matrix([[1, 1], [1, 1]]), L2), False, L1['one']).items():
            total[k] += v
    for name, c in L1.items():
        if name in ('gen', 'one') or c == 0:
            continue
        for zs in ATOMS[name]:
            A = sp.Matrix(2, 2, lambda i, j: 0 if (i, j) in zs else 1)
            for k, v in _to_basis(_series_rep(A, L2), False, sp.Rational(1, len(ATOMS[name])) * c).items():
                total[k] += v
    return {k: sp.simplify(v) for k, v in total.items() if sp.simplify(v) != 0}


EDGE = {'gen': 1, 'one': 1}


def closing(L, K):
    """Lemma 7.1: mldeg(N + v_K) = |4y - 3x - (2^K - 1) g|."""
    x, g, y = xgy(vec(L))
    return abs(4 * y - 3 * x - (2 ** K - 1) * g)
