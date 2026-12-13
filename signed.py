"""Odd sign matrices with pairwise row/column product normalization.
A symmetric representative under signed equivalence exists iff the original
positive one-in-three instance is satisfiable. All cells except the anchor
have four points. See the paper for the determinant and degree formulas.
"""

from itertools import combinations
from math import prod

from construction import f4, ring, transpose, xor


def normalize(m):
    n = len(m)
    assert n % 2
    row = list(map(prod, m))
    col = list(map(prod, zip(*m)))
    s = prod(row)
    return [[s * row[i] * col[j] * v for j, v in enumerate(r)] for i, r in enumerate(m)]


class Signed:
    def __init__(self, n, cs):
        self.n = n
        self.clauses = list(cs)
        assert n > 0 and all(
            len(c) == 3 and len(set(c)) == 3 and all(0 <= i < n for i in c) for c in self.clauses
        )
        rules = {}
        keys = []
        self.guards = {}

        def add(k):
            assert k not in keys
            keys.append(k)

        def link(k, other, fn, flip=0):
            assert (
                k in keys and other in keys and (k, other) not in rules and (other, k) not in rules
            )
            M = [[int(fn(i, j)) for j in range(4)] for i in range(4)]
            assert len(set(map(sum, M))) == len(set(map(sum, zip(*M)))) == 1
            rules[k, other] = M
            rules[other, k] = [[a ^ flip for a in r] for r in transpose(M)]
            if k == other:
                assert rules[k, other] == M

        def identity(k):
            link(k, k, lambda i, j: i == j)

        def axis(k, other, f, g, flip=0):
            link(k, other, lambda i, j: f(i) == g(j), flip)

        def parity(u):
            return u % 2

        for i in range(n):
            key = ("X", i)
            add(key)
            identity(key)
        assert set(range(n)) == {i for c in self.clauses for i in c}

        def high(u):
            return u // 2

        for i in range(n - 1):
            axis(("X", i), ("X", i + 1), high, high)
        for h, c in enumerate(self.clauses):
            Q = ("Q", h)
            add(Q)
            identity(Q)
            for r, i in enumerate(c):
                axis(Q, ("X", i), lambda u, r=r: f4(u, r), parity, int(r == 2))
            for s, (i, j) in enumerate(combinations(c, 2)):
                V = ("V", h, s)
                E = ("E", h, s)
                for k in (V, E):
                    add(k)
                    identity(k)
                link(V, E, lambda i, j: (i - j) % 4 in (0, 1))
                axis(V, ("X", i), parity, parity)
                axis(E, ("X", j), parity, parity)

        def degree(k):
            return sum(sum(m[0]) for (a, b), m in rules.items() if a == k)

        for k in keys[:]:
            if degree(k) % 4 == 1:
                u = ("guard", len(self.guards))
                v = ("guard", len(self.guards) + 1)
                for z in (u, v):
                    self.guards[z] = k
                    add(z)
                    identity(z)
                    link(k, z, lambda i, j: i == j)
                link(u, v, lambda i, j: i == j)
        assert all(degree(k) % 4 == 3 for k in keys)
        t = max(2, (max(map(degree, keys)) + 1) // 4)
        self.t = t
        for j in range(t):
            u = ("high", j)
            v = ("low", j)
            for k in (u, v):
                add(k)
                link(k, k, lambda a, b: a != b)
            link(u, v, lambda a, b: True)
            for other in range(j):
                link(u, ("high", other), lambda a, b: True)
        d = {k: degree(k) for k in keys}
        self.deg = d
        assert all(
            d[k] == 4 * t + 3 if k[0] == "high" else (d[k] % 4 == 3 and d[k] <= 4 * t - 1)
            for k in keys
        )
        self.keys = sorted(keys, key=lambda k: d[k])
        self.ids = {k: 4 * i for i, k in enumerate(self.keys)}
        N = 4 * len(keys)
        self.N = N
        # D = [A P 0; P^T 0 1; 0 1^T 0], Y = J-2D.
        D = [[0] * (2 * N + 1) for _ in range(2 * N + 1)]
        for (k, other), M in rules.items():
            for i, r in enumerate(M):
                a = self.ids[k] + i
                b = self.ids[other]
                D[a][b : b + 4] = r
        for i in range(N):
            for j in range(4 * (i // 4)):
                D[i][N + j] = D[N + j][i] = 1
            D[i][N + i] = D[N + i][i] = 1
            D[-1][N + i] = D[N + i][-1] = 1
        w = list(map(sum, D))
        assert w == list(map(sum, zip(*D)))
        assert w.count(N) == 1 and w[-1] == N and len(set(w)) == 2 * len(keys) + 1
        assert all(w[k] % 4 == 0 and w[k + N] % 4 == 2 for k in range(N))
        self.D = D
        self.Y = [[1 - 2 * v for v in r] for r in D]
        assert normalize(self.Y) == self.Y

    def dual(self, x, extra=0, centers=None):
        assert extra in (0, 1)
        if centers is None:
            centers = (0,) * (3 * len(self.clauses))
        p = {("X", i): xor(4, z + 2 * extra) for i, z in enumerate(x)}
        for h, c in enumerate(self.clauses):
            a, b, d = [x[i] for i in c]
            assert a ^ b ^ d == 1
            p["Q", h] = xor(4, a + 2 * b)
            for s, (i, j) in enumerate(combinations(c, 2)):
                p["V", h, s], p["E", h, s] = ring(x[i] + 2 * centers[3 * h + s], x[i] ^ x[j])
        for z, k in self.guards.items():
            p[z] = p[k]
        for j in range(self.t):
            p["low", j] = p["high", j] = xor(4, 0)
        half = [self.ids[k] + u for k in self.keys for u in p[k]]
        return tuple(half + [i + self.N for i in half] + [2 * self.N])
