"""Independent brute-force oracles for all binary matrices of orders 1 to 5.

Rows are sorted to avoid repeating the same test under independent row
permutations. Counts of tested matrices include all original row labelings.
"""

from collections import Counter
from itertools import combinations_with_replacement, permutations
from math import factorial, prod

from width import analyze, cells


def brute(n):
    indices = range(n)
    F = factorial(n)
    perms = list(permutations(indices))
    bits = range(1 << n)
    expand = [tuple((a >> j) & 1 for j in indices) for a in bits]
    acts = [tuple(sum(expand[a][b] << j for j, b in enumerate(p)) for a in bits) for p in perms]
    P = Counter()
    T = Counter()
    # Every labeled symmetric matrix Y and every row permutation u produce
    # uY, with a designated matching. Each such pair is counted exactly once.
    # Sorting uY by rows forgets their order. For any fixed sorted A multiply
    # the number of Y with these rows by the number of duplicate-row permutations.
    pairs = list(combinations_with_replacement(indices, 2))
    for mask in range(1 << len(pairs)):
        Y = [0] * n
        for t, (i, j) in enumerate(pairs):
            if (mask >> t) & 1:
                Y[i] |= 1 << j
                Y[j] |= 1 << i
        P[tuple(sorted(Y))] += 1
        Y = tuple(Y)
        images = {tuple(g[Y[k]] for k in p) for g, p in zip(acts, perms)}
        if Y == min(images):
            T.update({tuple(sorted(Z)) for Z in images})
    total = tested = 0
    out = Counter()
    for rows in combinations_with_replacement(bits, n):
        dup = prod(factorial(k) for k in Counter(rows).values())
        factor = F // dup
        total += factor
        A = [expand[u] for u in rows]
        R, C = cells(A)
        if max(map(len, R + C)) > 3:
            continue
        tested += factor
        w, d, signs, p, t, x = analyze(A)
        tr = tuple(sorted(sum(A[i][j] << i for i in indices) for j in indices))
        trans = any(tuple(sorted(g[u] for u in rows)) == tr for g in acts)
        assert d == trans and p == P[rows] * dup and t == T[rows], (
            rows,
            d,
            trans,
            p,
            t,
            P[rows],
            dup,
            T[rows],
        )
        if d:
            assert signs == bool(p)
        out[d, bool(p)] += factor
    assert total == 1 << (n * n)
    print(
        "order",
        n,
        "all",
        total,
        "tested at width <= 3",
        tested,
        "(dual,polar)",
        sorted(out.items()),
        flush=True,
    )
    return tested


def triangle(twist):
    # Three pairs on a triangle, plus a singleton adjacent to the second pair.
    A = [[0] * 7 for _ in range(7)]
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        for a in range(2):
            A[2 * i + a][2 * j + a] = 1
            A[2 * j + a][2 * i + (a ^ twist)] = 1
    for i in (2, 3):
        A[i][6] = A[6][i] = 1
    for i in (4, 5):
        for j in (4, 5):
            A[i][j] = 1
    return A


def run():
    total = sum(map(brute, range(1, 6)))
    print("tested", total)
    for twist in (0, 1):
        A = triangle(twist)
        w, d, sgn, p, t, x = analyze(A)
        P = sum(
            all(A[i][u[j]] == A[j][u[i]] for i in range(7) for j in range(i))
            for u in permutations(range(7))
        )
        assert d and w == 2 and sgn == bool(1 - twist) and p == P
        print("triangle", twist, "width", w, "dual", d, "positive", sgn, "P", p, "T", t)
    print("SMALL PASS")


if __name__ == "__main__":
    assert __debug__
    run()
