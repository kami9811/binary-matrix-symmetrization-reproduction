"""Three-step walk tests and character coverage on the order-22 sample."""

import sys
from collections import Counter
from itertools import product

from extremal import cells, groups, linear, load, orbits, parity, square


def det(A):
    a = [list(row) for row in A]
    sign = d = 1
    for i in range(len(a) - 1):
        t = next((k for k in range(i, len(a)) if a[k][i]), None)
        if t is None:
            return 0
        if t != i:
            a[i], a[t] = a[t], a[i]
            sign = -sign
        for j in range(i + 1, len(a)):
            for k in range(i + 1, len(a)):
                a[j][k], r = divmod(a[i][i] * a[j][k] - a[j][i] * a[i][k], d)
                assert r == 0
        d = a[i][i]
    return sign * a[-1][-1]


def matrix(U, V):
    return [[sum(a * b for a, b in zip(r, c)) for c in zip(*V)] for r in U]


def coverage(A, K, D):
    R, C = cells(A)
    h = len(R)

    def B(i, j):
        return [[A[a][b] for b in C[j]] for a in R[i]]

    def sgn(g):
        return tuple(
            int(parity(tuple(g[i] for i in a)) < 0)
            for a in R + [[len(A) + j for j in c] for c in C]
        )

    M = {sgn(g) for g in K}
    L = {tuple(x ^ y for x, y in zip(a, a[h:] + a[:h])) for a in M}
    fixed = {a for a in M if a[:h] == a[h:]}
    eta = sgn(square(min(D)))
    assert eta in fixed and L <= fixed

    def short(i):
        z = det(B(i, i))
        if z:
            return (i, i), z, z
        for j, k in product(range(h), repeat=2):
            if min(len(R[j]), len(R[k])) < len(R[i]):
                continue
            u = det(matrix(matrix(B(i, j), list(zip(*B(k, j)))), B(k, i)))
            if not u:
                continue
            v = det(matrix(matrix(B(i, k), list(zip(*B(j, k)))), B(j, i)))
            return (i, j, k, i), u, v

    visible = []
    loops = []
    squares = []
    for i in range(h):
        if all(not x[i] for x in fixed):
            continue
        w = short(i)
        if w:
            _, u, v = w
            assert u == (-1) ** eta[i] * v and all(not x[i] for x in L)
            visible.append(i)
            if len(w[0]) == 2:
                loops.append(i)
        reach = {i: 0}
        todo = [i]
        for u in todo:
            for j in range(h):
                if len(R[j]) != len(R[i]) or not det(B(u, j)):
                    continue
                if j in reach:
                    if reach[j] == reach[u] and i not in squares:
                        squares.append(i)
                else:
                    reach[j] = 1 - reach[u]
                    todo.append(j)

    def residual(observed):
        invisible = {a for a in fixed if all(not a[i] for i in observed)}
        assert L <= invisible
        return len(invisible) // len(L), any(eta[i] for i in observed)

    return residual(loops), residual(squares), residual(visible)


def run(path):
    tally = Counter()
    for X in load(path):
        H = [[(1 - v) // 2 for v in row] for row in X]
        K, D = groups(H)

        def act(g, x):
            a, b = g[x[0]], g[23 + x[1]]
            return min(a, b), max(a, b) - 23

        for orbit in orbits(K, product(range(23), repeat=2), act):
            i, j = min(orbit)
            if not any(act(g, (i, j)) == (i, j) for g in D):
                continue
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
            R, C = cells(A)
            kernel, _, _, _, T = linear(B, E, R + [[22 + j for j in c] for c in C])
            assert kernel % 2
            loop, sq, full = coverage(A, B, E)
            assert full == (1, T == 0)
            tally[max(map(len, R)), T, loop, sq, full] += 1
    print(
        "width,T,(residual size,negative) for loops, all square cycles, all short walks -> frequency"
    )
    for k, v in sorted(tally.items()):
        print(k, v)
    assert sum(tally.values()) == 90
    print("WALKS PASS")


if __name__ == "__main__":
    assert __debug__
    run(sys.argv[1])
