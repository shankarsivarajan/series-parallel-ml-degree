# Series-Parallel ML Degree

Companion code for:

> Shankar Sivarajan, *Maximum likelihood degrees of discrete graphical models on cycles and series-parallel graphs*, [hexagon:2612.04035](https://hexagonmath.org/2612.04035) (2026).

This repository contains a command-line tool for the paper's formulas. It also recomputes every table and closed formula in the paper using exact arithmetic and the methods of the proofs, and runs independent consistency checks.

The paper slices a graph at a vertex $v$ of degree two (Theorem 3.2) and integrates the beta invariant of the marginal on the two neighbors of $v$:

$$
\mathrm{mldeg}(G) = \pm \sum_s W(s)\, s^{X_v}.
$$

It obtains:
- the four-cycle $C(2,J,K,L)$ (Theorem 6.1);
- cycles with a binary vertex, through transfer matrices (Theorem 6.3);
- series-parallel networks with binary terminals, through a three-number calculus $(x,g,y)$ (Theorem 7.6).

The proofs use two small explicit tables (Tables 3 and 4), which can be checked by hand; this code verifies them by machine.

## Installation

Requires Python 3.10 or later. To install the package and its only dependency, `sympy`, run:

```bash
pip install -e .
```

## Computing degrees

```console
$ series-parallel-mldeg cycle 3,3,3 3
mldeg C(2,3,3,3,3) = 84025   (Theorem 6.3)

$ series-parallel-mldeg theta 2,2,2
mldeg theta(2,2,2) = 85   (Corollary 7.8(2))

$ series-parallel-mldeg k2n 2,2,2,2,2
mldeg K_2,5(2,2; 2,2,2,2,2) = 1705   (Corollary 7.8(3))
```

- `series-parallel-mldeg cycle L1,...,Lr K` gives $\mathrm{mldeg}\,C(2,L_1,\dots,L_r,K)$, the cycle with a binary vertex adjacent to the vertex of size $K$ (Theorem 6.3; for $r=2$ also Theorem 6.1).
- `series-parallel-mldeg theta l1,...,lN` gives the binary theta graph with paths of $l_i$ edges, at most one of them with $l_i=1$ (Corollary 7.8(2)).
- `series-parallel-mldeg k2n X1,...,XN` gives $K_{2,N}$ ($N\ge 1$) with binary hubs and remaining vertices of sizes $X_i\ge1$ (Corollary 7.8(3)).

## Formulas

**Theorem 6.1** (the four-cycle):

$$
\mathrm{mldeg}\,C(2,J,K,L)=\sum_{s,t,\pi}(-1)^{J+L+s+t+\pi}{J \brace s}{L \brace t}\binom s\pi\binom t\pi\pi!\,(s+t-\pi-1)!\,\bigl((s-1)(t-1)+1-\pi\bigr)^{K}.
$$

**Corollary 7.8** (series-parallel graphs):

$$
\begin{aligned}
\mathrm{mldeg}\,C(2,\dots,2,K)&=(2n-5)\,2^{n-3}(2^K-2)+1 &&\text{($n$-cycle)},\\
\mathrm{mldeg}\,\theta(l_1,\dots,l_N)&=4\prod_ia_i-3\prod_ic_i+\sum_ig_i\prod_{j\ne i}c_j &&\text{(binary theta graph)},\\
\mathrm{mldeg}\,K_{2,N}&=3(N-1)\prod_iQ_i-3e_{N-1}(Q)+4,\quad Q_i=2^{X_i}-1 &&\text{(binary hubs)},
\end{aligned}
$$

with $a_l=(l-2)2^{l-1}+1$, $c_l=(2l-3)2^{l-1}+1$, $g_l=(2l-1)2^{l-1}$ (and $N\ge 1$, $e_0(Q)=1$ for $K_{2,N}$).

## Verifying the tables

```bash
series-parallel-mldeg verify            # run all verification targets (about 15 seconds)
series-parallel-mldeg verify te         # run a single target
series-parallel-mldeg list              # list all verify and check targets
```

`verify` recomputes each table and formula and compares it with [`data/tables.json`](data/tables.json), which holds the numbers printed in the paper. Each statement is reported as `ok` or `FAIL`, and the run ends with a count (`n/n statements passed`).

| Target      | Statements covered | Method |
| ----------- | ------------------ | ------ |
| `c4`        | Theorem 6.1, Table 1, Corollary 6.2 | The sum of Theorem 6.1; the rational coefficients $c_{ab}$ solved from the values with $J,L\le K$ |
| `onebinary` | Theorem 6.3, Table 2, and its comparisons with [BM] ($r=1$) and Theorem 6.1 ($r=2$) | The transfer matrices $T^{J,L}$ |
| `te`        | Lemma 7.3, Table 3 | Series connection with an edge, computed from the pushforward and ratio rules of Lemmas 5.1 and 5.2 |
| `paths`     | Proposition 7.4 | Iterating Table 3, and the series calculus directly |
| `branch`    | Proposition 7.5 | The strata of the proof, one value of $m$ at a time, summed with Stirling numbers |
| `parallel`  | Lemma 7.2, Table 4 | Union of zero patterns and convolution of odds ratios |
| `calculus`  | Theorem 7.6, Corollary 7.8, Section 7.6 | The $(s,t,u)$ series rule on paths, the closing formula, and the closed formulas on examples |

## Independent checks

```bash
series-parallel-mldeg check
```

| Target     | Contents |
| ---------- | -------- |
| `networks` | Theorem 7.6 compared with the full eight-coordinate calculus on 40 random networks of $\mathcal N$. Here series connection of arbitrary laws uses Lemmas 5.1 and 5.2, and parallel connection uses Lemma 7.2, without passing through the subspace $V$ |
| `cycles`   | Corollary 7.8(1) against Theorem 6.3; Lemma 7.1 on paths built by the series calculus; the symmetry $C(2,2,K,L)=C(2,2,L,K)$, which is not visible in Theorem 6.1; dihedral invariance of Theorem 6.3 on five-cycles; Corollary 7.8(3) against Theorem 6.1 |

## Repository layout

| File | Contents |
| --- | --- |
| [`data/tables.json`](data/tables.json) | Tables 1–4, the coefficients of Corollary 6.2, the vectors $\mathbf v,\mathbf w$ of Proposition 7.5, and the values printed in Section 7.6 |
| [`series_parallel_mldeg/cycles.py`](series_parallel_mldeg/cycles.py) | Section 6: Theorems 6.1 and 6.3, Corollary 6.2 |
| [`series_parallel_mldeg/laws.py`](series_parallel_mldeg/laws.py) | Section 7.2: laws of $2\times2$ marginals, parallel connection (Lemma 7.2), series connection (Lemmas 3.3, 5.1, 5.2), and the closing formula (Lemma 7.1) |
| [`series_parallel_mldeg/sp.py`](series_parallel_mldeg/sp.py) | Sections 7.5–7.6: paths, branches, the $(x,g,y)$ and $(s,t,u)$ rules, and Corollary 7.8 |

All computations are exact (integers, rationals, and `sympy`).

## Related

- The same slicing method, applied at vertices of higher degree ($K_{2,N}$ with a binary hub, $K_{2,3}$ with hubs of sizes $3$ and $d$, and $K_4$), is in *Maximum likelihood degrees of discrete graphical models: slicing at vertices of higher degree*, with companion repository `discrete-graphical-ml-degree`.
- No-three-way interaction models are treated in [hexagon:2611.00734](https://hexagonmath.org/2611.00734), with companion repository `ntwi-ml-degree`.
