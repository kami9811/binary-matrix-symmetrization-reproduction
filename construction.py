"""Binary row-permutation symmetrization. Pure Python core and exact witnesses.

Records are (name, size). Clause variables are zero-based and pairwise distinct.
The construction is a polynomial reduction, not the decision algorithm.
"""

from collections import Counter
from itertools import combinations, product


def xor(p, a):
    return [j ^ a for j in range(p)]


def bit(a, i):
    return (a >> i) & 1


def f4(a, r):
    return (bit(a, 0), bit(a, 1), bit(a, 0) ^ bit(a, 1))[r]


def rotation(i, k, b):
    return (k + (-1 if b else 1) * i) % 4


def ring(k, b):
    return ([rotation(i, k, b) for i in range(4)], [rotation(i, k - b, b) for i in range(4)])


def mul(x, y):
    return tuple(x[t] for t in y)


def invol(p):
    return all(p[p[i]] == i for i in range(len(p)))


def transpose(A):
    return list(map(list, zip(*A)))


def permutes(A, p, q, dual=False):
    n = len(A)
    if sorted(p) != list(range(n)) or sorted(q) != list(range(n)):
        return False
    if dual:
        return all(A[i][j] == A[q[j]][p[i]] for i in range(n) for j in range(n))
    return all(A[i][j] == A[p[i]][q[j]] for i in range(n) for j in range(n))


def symmetric(A, p):
    return sorted(p) == list(range(len(A))) and all(
        A[i][p[j]] == A[j][p[i]] for i in range(len(A)) for j in range(i)
    )


def solve_formula(n, clauses, mode="one"):
    for bits in product(range(2), repeat=n):
        target = 0 if mode == "zero" else 1
        if all(
            (sum(bits[i] for i in e) if mode == "one" else sum(bits[i] for i in e) % 2) == target
            for e in clauses
        ):
            yield bits


def clauses_to_blocks(n, clauses):
    assert n > 0 and all(
        len(e) == 3 and len(set(e)) == 3 and all(0 <= i < n for i in e) for e in clauses
    )
    assert set(range(n)) == {i for c in clauses for i in c}
    groups = {}
    rules = {}

    def add(key, size=4):
        assert key not in groups
        groups[key] = size

    def link(a, b, fun, twist=0):
        assert (a, b) not in rules and (b, a) not in rules
        M = [[int(fun(i, j)) for j in range(groups[b])] for i in range(groups[a])]
        assert len(set(map(sum, M))) == len(set(map(sum, zip(*M)))) == 1
        rules[a, b] = M
        rules[b, a] = [[u ^ twist for u in row] for row in transpose(M)]
        if a == b:
            assert rules[b, a] == M
        if twist:
            assert 2 * sum(M[0]) == groups[b] and 2 * sum(row[0] for row in M) == groups[a]

    def match_identity(a, b):
        link(a, b, lambda i, j: i == j)

    for i in range(n):
        add(("X", i), 2)
        match_identity(("X", i), ("X", i))
    for h, c in enumerate(clauses):
        Q = ("Q", h)
        add(Q)
        for r, i in enumerate(c):
            link(Q, ("X", i), lambda u, v, r=r: f4(u, r) == v, twist=int(r == 2))
        for s, (i, j) in enumerate(combinations(c, 2)):
            V, E, F = [(z, h, s) for z in "VEF"]
            for key in (V, E, F):
                add(key)
            match_identity(V, V)
            match_identity(V, F)
            link(V, E, lambda u, v: (u - v) % 4 in (0, 1))
            link(V, ("X", i), lambda u, v: u % 2 == v)
            link(E, ("X", j), lambda u, v: u % 2 == v)

    def degree(k):
        return sum(sum(m[0]) for (a, b), m in rules.items() if a == k)

    d = {k: degree(k) for k in groups}
    assert all(x % 2 == 1 for x in d.values())
    return sorted(groups, key=lambda k: d[k]), groups, rules, d


class Instance:
    def __init__(self, n, clauses):
        self.n = n
        self.clauses = [tuple(e) for e in clauses]
        order, sizes, rules, degs = clauses_to_blocks(n, self.clauses)
        N = sum(sizes.values())
        self.N = N
        assert N == 2 * n + 40 * len(clauses)
        self.order = order
        self.sizes = sizes
        self.degs = degs
        ids = {}
        p = 0
        for key in order:
            ids[key] = list(range(p, p + sizes[key]))
            p += sizes[key]
        self.ids = ids
        A = [[0] * N for _ in range(N)]
        for (a, b), M in rules.items():
            for r, i in enumerate(ids[a]):
                for s, j in enumerate(ids[b]):
                    A[i][j] = M[r][s]
        assert (
            list(map(sum, A)) == list(map(sum, zip(*A))) == [degs[k] for k in order for _ in ids[k]]
        )
        self.A = A
        P = [[0] * N for _ in range(N)]
        for k in order:
            for i in ids[k]:
                P[i][i] = 1
                for j in range(ids[k][0]):
                    P[i][j] = 1
        self.P = P
        B = [r + s for r, s in zip(A, P)] + [r + [0] * N for r in transpose(P)]
        self.B = B
        degrees = list(map(sum, B))
        assert len(set(degrees)) == 2 * len(order) and degrees == list(map(sum, zip(*B)))
        assert max(Counter(degrees).values()) <= 4
        for k in order:
            assert {degrees[i] for i in ids[k]} == {degs[k] + ids[k][0] + 1}
            assert {degrees[i + N] for i in ids[k]} == {N - ids[k][-1]}

    def permutations(self, assignment, centers=None, side=False):
        """side=False constructs a duality, a polarity when exactly one is true per clause.
        side=True constructs an ordinary bipartition-preserving automorphism."""
        assert len(assignment) == self.n and set(assignment) <= {0, 1}
        if centers is None:
            centers = (0,) * (3 * len(self.clauses))
        assert len(centers) == 3 * len(self.clauses) and set(centers) <= {0, 1}
        p = {("X", i): xor(2, t) for i, t in enumerate(assignment)}
        for h, c in enumerate(self.clauses):
            x, y, z = [assignment[i] for i in c]
            assert x ^ y ^ z == int(not side)
            p["Q", h] = xor(4, x + 2 * y)
            for s, (i, j) in enumerate(combinations(c, 2)):
                a = assignment[i]
                b = a ^ assignment[j]
                v, e = ring(a + 2 * centers[3 * h + s], b)
                p["V", h, s] = v
                p["E", h, s] = e
                p["F", h, s] = v
        half = [self.ids[k][j] for k in self.order for j in p[k]]
        return tuple(half + [self.N + j for j in half])


def independent_set_formula(n, edges):
    edges = list(edges)
    return n + len(edges), [(i, j, n + k) for k, (i, j) in enumerate(edges)]


def color_formula(n, edges):
    """Exactly-one encoding of proper three-colorings, including the slack bits."""
    edges = list(edges)
    return 3 * n + 3 * len(edges), [(3 * i, 3 * i + 1, 3 * i + 2) for i in range(n)] + [
        (3 * i + c, 3 * j + c, 3 * n + 3 * h + c)
        for h, (i, j) in enumerate(edges)
        for c in range(3)
    ]
