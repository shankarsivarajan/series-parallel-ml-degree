"""Command line: maximum likelihood degrees of cycles and series-parallel graphs, and the verification of the tables.

    python -m series_parallel_mldeg cycle L1,...,Lr K   mldeg C(2,L_1,...,L_r,K) (Theorem 6.3; Theorem 6.1 for r = 2)
    python -m series_parallel_mldeg theta l1,...,lN     the binary theta graph (Corollary 7.8(2))
    python -m series_parallel_mldeg k2n X1,...,XN       K_2,N with binary hubs (Corollary 7.8(3))
    python -m series_parallel_mldeg verify [T ...]      recompute the tables by the methods of the proofs (default: all)
    python -m series_parallel_mldeg check [T ...]       independent checks (default: all)
    python -m series_parallel_mldeg list                the targets of verify and check
"""
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp

DATA = Path(__file__).resolve().parent.parent / "data"


def tables():
    return json.loads((DATA / "tables.json").read_text())


def frac(s):
    return sp.Rational(Fraction(s))


class Report:
    def __init__(self):
        self.results = []

    def check(self, label, ok, detail=""):
        self.results.append(bool(ok))
        print(f"  {'ok  ' if ok else 'FAIL'}  {label}" + ("" if ok or not detail else f"\n        {detail}"),
              flush=True)

    @staticmethod
    def log(msg):
        print(f"        {msg}", flush=True)


# ------------------------------------------------------------------ verify
def v_c4(c, log, o):
    from .cycles import c4, c4_coeffs
    T = tables()
    for key, row in T["table1"].items():
        if key.startswith("_"):
            continue
        J, L = map(int, key.split(","))
        got = [c4(J, K, L) for K in range(1, 6)]
        c(f"Table 1, (J,L) = ({J},{L}): Theorem 6.1 for K = 1..5", got == row, f"got {got}")
    c("Section 6.1: C(2,2,K,2) = 6 * 2^K - 11 (K = 1..10), 13 at K = 2",
      all(c4(2, K, 2) == 6 * 2 ** K - 11 for K in range(1, 11)) and c4(2, 2, 2) == 13)
    c("Section 6.1: C(2,2,3,4) = C(2,2,4,3) = 1117", c4(2, 3, 4) == c4(2, 4, 3) == 1117)
    for K in ("2", "3"):
        got = c4_coeffs(int(K))
        want = {tuple(map(int, k.split(","))): v for k, v in T["cor62"][K].items()}
        full = {k: want.get(k, 0) for k in got}
        ok = got == full and all(got[(a, b)] == got[(b, a)] for a, b in got)
        c(f"Corollary 6.2, K = {K}: the coefficients c_ab solved from J, L <= K, symmetric", ok,
          f"got {dict((k, v) for k, v in got.items() if v)}")
        ok = all(sum(v * a ** J * b ** L for (a, b), v in got.items()) == c4(J, int(K), L)
                 for J in range(1, 8) for L in range(1, 8))
        c(f"Corollary 6.2, K = {K}: the expansion reproduces Theorem 6.1 for 1 <= J, L <= 7", ok)


def v_onebinary(c, log, o):
    from .cycles import bm, c4, ct, onebinary, stirling2
    T = tables()
    for key, row in T["table2"].items():
        if key.startswith("_"):
            continue
        Ls = tuple(map(int, key.split(",")))
        cts = ct(Ls)
        got = [onebinary(Ls, K, cts) for K in (2, 3)]
        c(f"Table 2, (L1,L2,L3) = {Ls}: Theorem 6.3 for K = 2, 3", got == row, f"got {got}")
    c("Section 6.2: for r = 1 the transfer gives c_t = S(L_1, t), and Theorem 6.3 is the 2 x L x K formula "
      "(L = 2..6, K = 1..6)",
      all(ct((L,)) == {t: stirling2(L, t) for t in range(1, L + 1)} for L in range(2, 7))
      and all(onebinary((L,), K) == bm(L, K) for L in range(2, 7) for K in range(1, 7)))
    c("Section 6.2: for r = 2 Theorem 6.3 agrees with Theorem 6.1 (J, L = 1..4, K = 1..5)",
      all(onebinary((J, K), L) == c4(J, K, L) for J in range(1, 5) for K in range(1, 5) for L in range(1, 6)))


def v_te(c, log, o):
    from .laws import B, EDGE, series, vec
    T = tables()["table3"]
    for b in B:
        got = list(vec(series({b: 1}, EDGE)))
        c(f"Lemma 7.3, Table 3, row {b}: series with an edge by Lemmas 5.1, 5.2 and 3.3", got == T[b], f"got {got}")


def v_paths(c, log, o):
    from .laws import EDGE, law, series, vec, xgy
    from .sp import path_closed
    T3 = tables()["table3"]
    from .laws import B
    Te = sp.Matrix([T3[b] for b in B]).T                    # column b = image of e_b

    L = vec(EDGE)
    ok = L == path_closed(1)
    for l in range(2, 13):
        L = Te * L
        ok &= L == path_closed(l)
    c("Proposition 7.4: p_{l+1} = T_e p_l reproduces the stated coordinates for l = 1..12", ok)
    Ls = vec(EDGE)
    ok = True
    for l in range(2, 6):
        Ls = vec(series(law(Ls), EDGE))
        ok &= Ls == path_closed(l)
    c("Proposition 7.4: the same from the series calculus directly, l = 2..5", ok)
    ok = all(tuple(xgy(path_closed(l))) == (-(2 * l - 3) * 2 ** (l - 1) - 1, (2 * l - 1) * 2 ** (l - 1),
                                            -(l - 2) * 2 ** (l - 1) - 1) for l in range(1, 15))
    c("Proposition 7.4: (x, g, y)(p_l) as stated, l = 1..14", ok)
    ok = all(path_closed(l + 3) == 4 * path_closed(l) - 8 * path_closed(l + 1) + 5 * path_closed(l + 2)
             for l in range(2, 15))
    c("Proposition 7.4: p_{l+3} = 4 p_l - 8 p_{l+1} + 5 p_{l+2} for l = 2..14", ok)
    V = sp.Matrix.hstack(*[path_closed(l) for l in range(1, 5)])
    c("Section 7.5: p_1..p_4 are linearly independent, and p_5 = 4 p_2 - 8 p_3 + 5 p_4",
      V.rank() == 4 and path_closed(5) == 4 * path_closed(2) - 8 * path_closed(3) + 5 * path_closed(4))


def v_branch(c, log, o):
    from .sp import V_VEC, W_VEC, branch_law, branch_strata, path_closed
    from .laws import xgy
    T = tables()["branch"]
    c("Proposition 7.5: v and w as stated", list(V_VEC) == T["v"] and list(W_VEC) == T["w"])
    ok = True
    for m in range(1, 9):
        s = branch_strata(m)
        want = {'gen': -3 * m * (m - 1), 'one': -2 * m * (m - 1) + m, 'single': -4 * m * (m - 1),
                'zrow': 2 * (m - 1) ** 2, 'diag': 2 * (m - 1) ** 2, 'zcol': -2 * m * (2 - m),
                'triple': 4 * (m - 1) * (2 - m), 'zero': (2 - m) ** 2}
        ok &= s == want
    c("Proposition 7.5, proof: the per-stratum coefficients, from Lemmas 5.1, 5.2, m = 1..8", ok)
    ok = all(branch_law(X) == (-1) ** X * V_VEC + (-2) ** X * W_VEC for X in range(2, 13))
    c("Proposition 7.5: b_X = (-1)^X v + (-2)^X w, summing the strata with S(X, m), X = 2..12", ok)
    V = sp.Matrix.hstack(*[path_closed(l) for l in range(1, 5)])
    c("Proposition 7.5: v and w in the basis p_1..p_4",
      V * sp.Matrix([frac(a) for a in T["v_in_p"]]) == V_VEC and V * sp.Matrix([frac(a) for a in T["w_in_p"]]) == W_VEC)
    ok = all(tuple(xgy(branch_law(X))) == ((-1) ** X * -(2 ** X - 1), (-1) ** X * (3 * 2 ** X - 6), -(-1) ** X)
             for X in range(2, 13))
    c("Proposition 7.5: (x, g, y)(b_X) as stated, X = 2..12", ok)
    c("Proposition 7.5: b_2 = p_2 (the branch with a binary middle is the path with two edges)",
      branch_law(2) == path_closed(2))


def v_parallel(c, log, o):
    from .laws import law, parallel, vec, xgy
    from .sp import path_closed
    T = tables()["table4"]
    V = sp.Matrix.hstack(*[path_closed(l) for l in range(1, 5)])
    for key, row in T.items():
        if key.startswith("_"):
            continue
        a, b = map(int, key.split(","))
        w = vec(parallel(law(path_closed(a)), law(path_closed(b))))
        want = V * sp.Matrix([frac(x) for x in row])
        c(f"Table 4: p_{a} || p_{b} by Lemma 7.2", w == want, f"got {list(w)}")
    ok = all(vec(parallel(law(path_closed(1)), law(path_closed(l)))) == xgy(path_closed(l))[0] * path_closed(1)
             for l in range(2, 8))
    c("Table 4: p_1 || p_l = x(p_l) p_1 for l = 2..7", ok)
    ok = True
    for a in range(1, 6):
        for b in range(1, 6):
            if a == b == 1:
                continue
            u, v = xgy(path_closed(a)), xgy(path_closed(b))
            w = xgy(vec(parallel(law(path_closed(a)), law(path_closed(b)))))
            ok &= tuple(w) == (u[0] * v[0], u[1] * v[0] + u[0] * v[1], u[2] * v[2])
    c("Lemma 7.2: (x, g, y) of p_a || p_b is (x1 x2, g1 x2 + x1 g2, y1 y2), a, b = 1..5", ok)


def v_calculus(c, log, o):
    from .laws import xgy
    from .sp import (closing_xgy, cycle_formula, from_stu, k2n_formula, par_rule, path_closed, ser_rule, stu,
                     theta_formula, branch_xgy)
    T = tables()["examples"]
    c("Theorem 7.6: (s, t, u)(p_l) = (1, 2^l, l 2^(l-1)), l = 1..14",
      all(stu(xgy(path_closed(l))) == (1, 2 ** l, l * 2 ** (l - 1)) for l in range(1, 15)))
    c("Theorem 7.6: the series rule holds on p_a . p_b = p_(a+b), a, b = 1..8",
      all(ser_rule(xgy(path_closed(a)), xgy(path_closed(b))) == xgy(path_closed(a + b))
          for a in range(1, 9) for b in range(1, 9)))
    K = sp.Symbol('K')
    x, g, y = sp.symbols('x g y')
    s, t, u = stu((x, g, y))
    c("Theorem 7.6: 4y - 3x - (2^K - 1) g = -(s - (2^(K-1) - 1)(t - 4u)), so the absolute values agree",
      sp.simplify(4 * y - 3 * x - (2 ** K - 1) * g + (s - (2 ** (K - 1) - 1) * (t - 4 * u))) == 0)
    ok = all(closing_xgy(xgy(path_closed(n - 2)), K) == cycle_formula(n, K) for n in range(3, 12) for K in range(1, 7))
    c("Corollary 7.8(1): C(2,...,2,K) = (2n-5) 2^(n-3) (2^K - 2) + 1, n = 3..11, K = 1..6", ok)
    ok = True
    for ls in [(2, 2), (1, 2), (2, 3), (1, 3, 4), (2, 2, 2), (3, 4, 5), (1, 2, 2, 3), (2, 3, 4, 5, 6)]:
        r = xgy(path_closed(ls[0]))
        for l in ls[1:]:
            r = par_rule(r, xgy(path_closed(l)))
        ok &= closing_xgy(r, 1) == theta_formula(ls)
    c("Corollary 7.8(2): theta graphs, eight examples, from the parallel rule", ok)
    ok = True
    for Xs in [(1, 1), (2, 2), (2, 3), (1, 4), (2, 2, 2), (3, 1, 2), (2, 2, 2, 2), (4, 3, 2, 1, 2)]:
        b = lambda X: (sp.Integer(1), sp.Integer(0), sp.Integer(1)) if X == 1 else branch_xgy(X)
        r = b(Xs[0])
        for X in Xs[1:]:
            r = par_rule(r, b(X))
        ok &= closing_xgy(r, 1) == k2n_formula(Xs)
    c("Corollary 7.8(3): K_2,N with binary hubs, eight examples, from the parallel rule", ok)
    c("Section 7.6: binary K_2,N for N = 2..5 is 13, 85, 409, 1705 = (2N-3) 3^N + 4",
      [k2n_formula((2,) * N) for N in range(2, 6)] == T["k2n_binary"] == [(2 * N - 3) * 3 ** N + 4 for N in range(2, 6)])
    c("Section 7.6: theta(2,2,2) = K_2,3 has 85", theta_formula((2, 2, 2)) == T["theta222"])


VERIFY = {
    "c4": ("Theorem 6.1, Table 1, Corollary 6.2: the four-cycle", "seconds", v_c4),
    "onebinary": ("Theorem 6.3, Table 2: cycles with one binary vertex, by the transfer matrices", "10 seconds",
                  v_onebinary),
    "te": ("Lemma 7.3, Table 3: series with an edge, from Lemmas 5.1, 5.2", "seconds", v_te),
    "paths": ("Proposition 7.4: the path laws, their (x, g, y), the recurrence", "seconds", v_paths),
    "branch": ("Proposition 7.5: the branch laws, stratum by stratum", "seconds", v_branch),
    "parallel": ("Lemma 7.2, Table 4: parallel products of paths", "seconds", v_parallel),
    "calculus": ("Theorem 7.6, Corollary 7.8: the (x, g, y) and (s, t, u) rules and the closed formulas", "seconds",
                 v_calculus),
}


# ------------------------------------------------------------------ independent checks
def random_network(rng, depth):
    """(law, (x, g, y) by Theorem 7.6, has a direct edge u-w, description)."""
    from .laws import EDGE, law
    from .sp import branch_law, branch_xgy, edge_xgy
    r = rng.random()
    if depth == 0 or r < 0.25:
        if rng.random() < 0.5:
            return EDGE, edge_xgy(), True, "e"
        X = rng.randint(2, 4)
        return law(branch_law(X)), branch_xgy(X), False, f"b{X}"
    from .laws import parallel, series
    from .sp import par_rule, ser_rule
    a = random_network(rng, depth - 1)
    b = random_network(rng, depth - 1)
    if r < 0.6 and not (a[2] and b[2]):
        return parallel(a[0], b[0]), par_rule(a[1], b[1]), a[2] or b[2], f"({a[3]} || {b[3]})"
    return series(a[0], b[0]), ser_rule(a[1], b[1]), False, f"({a[3]} . {b[3]})"


def c_networks(c, log, o):
    from .laws import vec, xgy
    rng = random.Random(1)
    bad = []
    n = 0
    while n < 40:
        L, t, _, desc = random_network(rng, 3)
        if desc in ("e",):
            continue
        n += 1
        if tuple(xgy(vec(L))) != tuple(t):
            bad.append(desc)
        if n <= 3:
            log(f"e.g. {desc}")
    c("Theorem 7.6 against the full eight-coordinate calculus (series by Lemmas 5.1, 5.2 for arbitrary laws, "
      "parallel by Lemma 7.2), 40 random networks of N", not bad, f"differ: {bad[:3]}")


def c_cycles(c, log, o):
    from .cycles import c4, onebinary
    from .laws import EDGE, closing, law, series, vec
    from .sp import cycle_formula
    c("Corollary 7.8(1) against Theorem 6.3: C(2,...,2,K), n = 3..7, K = 1..5",
      all(onebinary((2,) * (n - 2), K) == cycle_formula(n, K) for n in range(3, 8) for K in range(1, 6)))
    L = EDGE
    ok = True
    for l in range(2, 6):
        L = series(L, EDGE)
        ok &= all(closing(L, K) == cycle_formula(l + 2, K) for K in range(1, 6))
    c("Lemma 7.1 on paths built by the series calculus against Corollary 7.8(1), n = 4..7", ok)
    c("Symmetry C(2,2,K,L) = C(2,2,L,K), not visible in Theorem 6.1, K, L = 1..6",
      all(c4(2, K, L) == c4(2, L, K) for K in range(1, 7) for L in range(1, 7)))
    import itertools
    ok = True
    for seq in itertools.product((2, 3), repeat=5):
        if 2 not in seq:
            continue
        images = [w for r in range(5) for w in (seq[r:] + seq[:r], tuple(reversed(seq[r:] + seq[:r]))) if w[0] == 2]
        ok &= len({onebinary(w[1:4], w[4]) for w in images}) == 1
    c("Theorem 6.3 is invariant under the dihedral symmetries of five-cycles with sizes in {2, 3}", ok)
    c("Corollary 7.8(3) at (X_1, X_2) = (2, K) against Theorem 6.1: K_2,2 with binary hubs and middles (2, K) is C(2,2,2,K)",
      all(c4(2, 2, K) == (3 * 3 * (2 ** K - 1) - 3 * (3 + 2 ** K - 1) + 4) for K in range(1, 8)))


CHECK = {
    "networks": ("Theorem 7.6 against the full law calculus on random series-parallel networks", "seconds",
                 c_networks),
    "cycles": ("Corollary 7.8 against Theorems 6.1 and 6.3, and symmetries not visible in the formulas", "seconds",
               c_cycles),
}


def run(kind, names, opts):
    table = VERIFY if kind == "verify" else CHECK
    names = names or list(table)
    unknown = [n for n in names if n not in table]
    if unknown:
        sys.exit(f"unknown {kind} target(s) {', '.join(unknown)}; see `python -m series_parallel_mldeg list`")
    rep = Report()
    t0 = time.time()
    for name in names:
        what, _, fn = table[name]
        print(f"{kind} {name}: {what}", flush=True)
        t = time.time()
        fn(rep.check, rep.log, opts)
        print(f"        ({time.time() - t:.0f} s)", flush=True)
    n, ok = len(rep.results), sum(rep.results)
    print(f"{ok}/{n} {'checks' if kind == 'check' else 'statements'} passed ({time.time() - t0:.0f} s)")
    return ok == n


def show_list():
    for kind, table in (("verify", VERIFY), ("check", CHECK)):
        print(f"python -m series_parallel_mldeg {kind} TARGET")
        for name, (what, tm, _) in table.items():
            print(f"  {name:10s} {tm:>10s}   {what}")
        print()


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(__doc__)
        return
    cmd, rest = argv[0], argv[1:]
    ints = lambda s: tuple(int(a) for a in s.split(","))
    if cmd == "cycle" and len(rest) == 2:
        from .cycles import c4, onebinary
        Ls, K = ints(rest[0]), int(rest[1])
        v = onebinary(Ls, K)
        print(f"mldeg C(2,{','.join(map(str, Ls))},{K}) = {v}   (Theorem 6.3)")
        if len(Ls) == 2:
            assert v == c4(Ls[0], Ls[1], K)
    elif cmd == "theta" and rest:
        from .sp import theta_formula
        ls = ints(rest[0])
        if len(ls) < 2 or ls.count(1) > 1:
            sys.exit("need N >= 2 paths, at most one of length 1")
        print(f"mldeg theta({','.join(map(str, ls))}) = {theta_formula(ls)}   (Corollary 7.8(2))")
    elif cmd == "k2n" and rest:
        from .sp import k2n_formula
        Xs = ints(rest[0])
        print(f"mldeg K_2,{len(Xs)}(2,2; {','.join(map(str, Xs))}) = {k2n_formula(Xs)}   (Corollary 7.8(3))")
    elif cmd == "list":
        show_list()
    elif cmd in ("verify", "check"):
        sys.exit(0 if run(cmd, rest, {}) else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
