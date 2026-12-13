"""Reproduce the rooted orbit analysis starting only from designs_r2.txt.

Usage: python3 -B extremal.py PATH/TO/designs_r2.txt
Use the 14 signed matrices of Ali Uyar, commit as specified in README.md.
This does not recompute their completeness or the maximal determinant bound.
"""

import hashlib
import sys
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path

from signed import normalize
from width import analyze, cells, compose, inverse, parity


def load(path):
    raw = Path(path).read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "2dfa4724ecf2aaa9b90141de3a2c02668a7e07ec19b36393302bd37ef43ad289"
    )
    rows = [
        [1 if a == "+" else -1 for a in r]
        for r in raw.decode().splitlines()
        if len(r) == 23 and set(r) <= {"+", "-"}
    ]
    assert len(rows) == 14 * 23
    return [normalize(rows[k : k + 23]) for k in range(0, len(rows), 23)]


def isomorphisms(A, B):
    # Individualization and shared refinement. Initially mark each side.
    n = len(A)

    def graph(M):
        return [tuple(n + j for j, v in enumerate(row) if v) for row in M] + [
            tuple(i for i, v in enumerate(col) if v) for col in zip(*M)
        ]

    X = graph(A)
    Y = graph(B)

    def visit(x, y):
        while True:
            table = {}

            def refine(c, G, table=table):
                def name(key):
                    return table.setdefault(key, len(table))

                return [name((c[i], tuple(sorted(c[j] for j in ns)))) for i, ns in enumerate(G)]

            a, b = refine(x, X), refine(y, Y)
            pop = Counter(a)
            if pop != Counter(b):
                return
            stable = len(pop) == len(set(x))
            x, y = a, b
            if stable:
                break
        if len(pop) == 2 * n:
            p = tuple(b.index(t) for t in a)
            assert all(tuple(sorted(p[j] for j in X[i])) == Y[p[i]] for i in range(2 * n))
            yield p
            return
        _, c = min((v, u) for u, v in pop.items() if v > 1)
        a[a.index(c)] = len(pop)
        for j, s in enumerate(b):
            if s == c:
                w = b[:]
                w[j] = len(pop)
                yield from visit(a, w)

    init = [0] * n + [1] * n
    yield from visit(init, init)


def groups(A):
    n = len(A)
    K = set(isomorphisms(A, A))
    D = {tuple((i + n) % (2 * n) for i in p) for p in isomorphisms(A, list(zip(*A)))}
    assert not D or len(K) == len(D)
    assert all(compose(x, y) in K | D for x in K | D for y in K | D)
    assert all(A[i][j] == A[d[n + j]][d[i] - n] for d in D for i in range(n) for j in range(n))
    return K, D


def conjugate(k, d):
    return compose(compose(k, d), inverse(k))


def orbits(K, items, action):
    rest = set(items)
    while rest:
        x = min(rest)
        orbit = {action(k, x) for k in K}
        assert x in orbit and orbit <= rest
        rest -= orbit
        yield orbit


def square(x):
    return compose(x, x)


def linear(K, D, c):
    # Binary signs encoded as bits, including the column side.
    h = len(c) // 2

    def chi(g):
        return tuple(int(parity(tuple(g[i] for i in a)) < 0) for a in c)

    for g in K:
        for L in c:
            assert {g[k] for k in L} == set(L)
    d = min(D)
    for a, b in zip(c[:h], c[h:]):
        assert {d[k] for k in a} == set(b)
    M = {chi(g) for g in K}
    L = {tuple(x ^ y for x, y in zip(a, a[h:] + a[:h])) for a in M}
    ker = len(K) // len(M)
    possible = chi(square(d)) in L
    T = len(M) // len(L) ** 2 if possible else 0
    return ker, len(M), len(L), possible, T


def sylow(K, D):
    # Here the elements of order dividing two in K already form the whole Sylow subgroup.
    identity = tuple(range(len(min(K))))
    U = {g for g in K if square(g) == identity}
    assert len(U) == len(K) & -len(K)
    assert all(compose(g, h) in U for g in U for h in U)
    d = min(g for g in D if square(g) in U)
    norm = {compose(h, conjugate(d, h)) for h in U}
    possible = square(d) in norm
    T = len(U) // len(norm) ** 2 if possible else 0
    assert T <= 2 or U == K
    return len(U), len(norm), possible, T


def delta2(A, R, C):
    # Only (2,2,t) colors are needed for the four negative certificates.
    def B(i, j):
        return [[A[a][b] for b in C[j]] for a in R[i]]

    def cross(M, N):
        return [[sum(x * y for x, y in zip(a, b)) for b in N] for a in M]

    def det2(M):
        return M[0][0] * M[1][1] - M[1][0] * M[0][1]

    for i, j in combinations([i for i, a in enumerate(R) if len(a) == 2], 2):
        for k, a in enumerate(R):
            if k in (i, j) or len(a) < 2:
                continue
            f = [
                det2(B(i, j)),
                det2(B(j, i)),
                det2(cross(B(i, k), B(j, k))),
                det2(cross(list(zip(*B(k, i))), list(zip(*B(k, j))))),
            ]
            if prod(f) < 0:
                yield (i, j, k), f


def run(path):
    designs = load(path)
    stats = Counter()
    types = Counter()
    signed = Counter()
    ordinary = 0
    for tag, X in enumerate(designs, 1):
        H = [[(1 - v) // 2 for v in row] for row in X]
        K, D = groups(H)
        if D:
            identity = tuple(range(46))
            p = list(orbits(K, [g for g in D if square(g) == identity], conjugate))
            U, L, s, T = sylow(K, D)
            assert T == len(p)
            R, C = cells(H)
            info = linear(K, D, R + [[23 + j for j in c] for c in C])
            signed[len(K), U, L, info[0], T] += 1

        def act(g, x):
            a, b = g[x[0]], g[23 + x[1]]
            return min(a, b), max(a, b) - 23

        roots = {(i, j) for i in range(23) for j in range(23)}
        for orbit in orbits(K, roots, act):
            ordinary += 1
            i, j = min(orbit)
            D0 = {g for g in D if act(g, (i, j)) == (i, j)}
            if not D0:
                continue
            K0 = {g for g in K if act(g, (i, j)) == (i, j)}
            A = [
                [
                    (1 - X[i][j] * X[i][column] * X[k][j] * X[k][column]) // 2
                    for column in range(23)
                    if column != j
                ]
                for k in range(23)
                if k != i
            ]
            B, E = groups(A)
            assert len(B) == len(K0) == len(E) == len(D0)
            identity = tuple(range(44))
            pol = {g for g in E if square(g) == identity}
            P = len(pol)
            T = len(list(orbits(B, pol, conjugate)))
            R, C = cells(A)
            w = max(map(len, R))
            ker, m, image_size, s, t = linear(B, E, R + [[22 + j for j in c] for c in C])
            assert ker % 2 and t == T == sylow(B, E)[-1]
            if w <= 3:
                assert analyze(A)[3:5] == (P, T)
            neg = list(delta2(A, R, C))
            assert bool(neg) == (T == 0)
            if neg:
                assert all(prod(f) == -16 for _, f in neg)
                assert all(square(square(g)) == identity for g in E)
                print("negative", tag, i, j, neg)
            stats[w, len(B), ker, m, image_size, s, P, T] += 1
            types[T] += 1
    print("binary w, |K|, |ker|, |M|, |LM|, consistent, P, T => frequency")
    for a, b in sorted(stats.items()):
        print(a, b)
    print("signed |K|, |U|, |norm|, |signature kernel|, normalized T => frequency")
    for a, b in sorted(signed.items()):
        print(a, b)
    total = sum(t * k for t, k in types.items())
    print(
        "ordinary",
        ordinary,
        "transposable",
        sum(types.values()),
        "T distribution",
        sorted(types.items()),
        "sum",
        total,
    )
    assert ordinary == 1258 and types == {0: 4, 1: 40, 2: 42, 4: 4} and total == 140
    assert sum(signed.values()) == 6 and sum(a[-1] * b for a, b in signed.items()) == 12
    print("EXTREMAL PASS")


if __name__ == "__main__":
    assert __debug__
    run(sys.argv[1])
