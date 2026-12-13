"""Direct SAT check on matrix entries alone. No gadget metadata in the encoder."""

import random
from collections import Counter
from itertools import combinations, product

from flint import fmpz_mat
from pysat.solvers import Minisat22


def enumerate_sym(A, limit=None, fixed=()):
    n = len(A)
    row = [sum(r) for r in A]
    col = [sum(c) for c in zip(*A)]
    if Counter(row) != Counter(col):
        return
    choices = [[j for j in range(n) if col[j] == row[i]] for i in range(n)]
    candidates = [(i, j) for i in range(n) for j in choices[i]]
    y = {v: k + 1 for k, v in enumerate(candidates)}
    with Minisat22() as s:
        for i in fixed:
            s.add_clause([y[i, i]])
        for i in range(n):
            for group in (
                [y[i, j] for j in choices[i]],
                [y[k, i] for k in range(n) if row[k] == col[i]],
            ):
                s.add_clause(group)
                for a, b in combinations(group, 2):
                    s.add_clause([-a, -b])
        for i, k in combinations(range(n), 2):
            for j in choices[i]:
                for column in choices[k]:
                    if A[i][column] != A[k][j]:
                        s.add_clause([-y[i, j], -y[k, column]])
        found = 0
        while s.solve():
            pos = [z for z in s.get_model() if z > 0]
            p = tuple(j for i, j in sorted(candidates[z - 1] for z in pos))
            assert sorted(p) == list(range(n))
            assert all(A[i][p[k]] == A[k][p[i]] for i, k in combinations(range(n), 2))
            yield p
            found += 1
            if limit and found >= limit:
                return
            s.add_clause([-z for z in pos])


def instances():
    return [
        (3, [(0, 1, 2)]),
        (4, [(0, 1, 2), (1, 2, 3)]),
        (4, list(combinations(range(4), 3))),
        (5, [(2, 0, 4), (1, 4, 3), (0, 2, 3)]),
        (6, [(0, 1, 2), (3, 5, 4), (0, 3, 1)]),
    ]


def run():
    from construction import (
        Instance,
        color_formula,
        independent_set_formula,
        invol,
        mul,
        permutes,
        solve_formula,
    )
    from signed import Signed, normalize

    rand = random.Random(12801)
    cases = instances() + [
        independent_set_formula(4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        color_formula(3, [(0, 1), (1, 2), (0, 2)]),
        color_formula(4, list(combinations(range(4), 2))),
    ]
    for c, (n, cs) in enumerate(cases):
        m = len(cs)
        if c == 7:
            yes = False  # complete graph K4
        else:
            yes = bool(next(solve_formula(n, cs), None))
        for signed in (False, True):
            if signed:
                t = Signed(n, cs)
                u = t.dual((1,) * n)
                A = t.Y
                expected = 2 ** (2 * t.N) * 9 ** (t.N // 4)
            else:
                t = Instance(n, cs)
                u = t.permutations((1,) * n)
                A = t.B
                expected = 1
            a = len(A)
            assert permutes(A, u, u, True) and not invol(u) and invol(mul(u, u))
            row_order = rand.sample(range(a), a)
            J = rand.sample(range(a), a)
            H = [[A[i][j] for j in J] for i in row_order]
            if signed:
                r = [rand.choice([-1, 1]) for _ in row_order]
                s = [rand.choice([-1, 1]) for _ in row_order]
                T = [[v * r[i] * s[j] for j, v in enumerate(row)] for i, row in enumerate(H)]
                assert normalize(T) == H
                H = [[(1 - v) // 2 for v in row] for row in H]
            assert max(Counter(map(sum, H)).values()) == 4
            det = "symbolic only"
            if a <= 800:
                actual = int(fmpz_mat(A).det())
                assert actual == expected
                det = "exact"
            ok = next(enumerate_sym(H, 1), None) is not None
            assert yes == ok
            print(
                "case",
                c,
                "sign" if signed else "binary",
                "order",
                a,
                "det",
                det,
                "polarity",
                ok,
                flush=True,
            )
            if m <= 2 and not signed:
                pol = {
                    t.permutations(x, z)
                    for x in solve_formula(n, cs)
                    for z in product(range(2), repeat=3 * m)
                }
                sat = set(enumerate_sym(A))
                assert sat == pol
                print("full permutation sets equal", len(pol), flush=True)
    print("SAT PASS")


if __name__ == "__main__":
    assert __debug__
    run()
