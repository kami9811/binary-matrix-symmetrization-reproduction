"""Independent checks of normalization, signed counts, and padding factors."""

import sys
from itertools import permutations, product

from check_counts import automorphism_count, simultaneous
from check_sat import enumerate_sym, instances
from construction import independent_set_formula, invol, solve_formula
from signed import Signed, normalize


def signed_small():
    n = 3
    acts = [(p, f) for p in permutations(range(n)) for f in product([-1, 1], repeat=n)]

    def apply(A, u, v):
        p, f = u
        q, g = v
        return tuple(tuple(A[i][j] * f[a] * g[b] for b, j in enumerate(q)) for a, i in enumerate(p))

    def symmetric(A):
        return all(A[i][j] == A[j][i] for i in range(n) for j in range(i))

    identity = (tuple(range(n)), (1,) * n)
    for entries in product([-1, 1], repeat=n * n):
        A = [entries[i : i + n] for i in range(0, n * n, n)]
        Y = normalize(A)
        D = [[(1 - v) // 2 for v in r] for r in Y]
        P = list(enumerate_sym(D))
        sym = [S for u in acts if symmetric(S := apply(A, identity, u))]
        assert len(sym) == 2 * len(P)
        signed_classes = {min(apply(S, u, u) for u in acts) for S in sym}
        ordinary = [apply(Y, identity, (p, (1,) * n)) for p in P]
        perms = [u for u in acts if u[1] == (1,) * n]
        normal_classes = {min(apply(S, u, u) for u in perms) for S in ordinary}
        assert len(signed_classes) == 2 * len(normal_classes)
    print("signed order 3, all 512 inputs, two count identities PASS", flush=True)


def check_padding(path):
    # Factor the padding before enumeration. Check its independence directly
    # in the matrix, including the matching to every bottom copy.
    cases = instances()[:2] + [independent_set_formula(3, [(0, 1), (1, 2)])]
    S4 = list(permutations(range(4)))
    inv = [p for p in S4 if invol(p)]
    assert len(inv) == 10 and len({sum(i == x for i, x in enumerate(p)) for p in inv}) == 3
    for n, cs in cases:
        t = Signed(n, cs)
        A = t.D
        N = t.N
        tag = [k for k in t.keys if k[0] in ("high", "low")]
        assert len(tag) == 2 * t.t
        fixed = []
        for k in tag:
            a = t.ids[k]
            top = list(range(a, a + 4))
            bottom = [i + N for i in top]
            fixed += top + bottom
            rest = set(range(len(A))) - set(top + bottom)
            for X, Y, diag, off in [
                (top, top, 0, 1),
                (top, bottom, 1, 0),
                (bottom, top, 1, 0),
                (bottom, bottom, 0, 0),
            ]:
                assert all(A[i][j] == (diag if i % N == j % N else off) for i in X for j in Y)
                assert all(
                    len({A[i][j] for i in X}) == len({A[j][i] for i in X}) == 1 for j in rest
                )
            assert {i for i, row in enumerate(A) if sum(row) == sum(A[a])} == set(top)
            assert {i for i, row in enumerate(A) if sum(row) == sum(A[a + N])} == set(bottom)
        pols = list(enumerate_sym(A, fixed=fixed))
        m = len(cs)
        ys = list(solve_formula(n, cs))
        hsize = len(list(solve_formula(n, cs, "zero")))
        expected = {
            t.dual(x, f, z) for x in ys for f in range(2) for z in product(range(2), repeat=3 * m)
        }
        assert set(pols) == expected and len(pols) == 2 * len(ys) * 2 ** (3 * m)
        K = automorphism_count(A, fixed=fixed)
        assert K == 2 * hsize * 2 ** (3 * m)
        reps = simultaneous(A, pols, path)
        assert len(reps) * hsize == len(pols) and set(reps.values()) == {hsize}
        print(
            "order",
            len(A),
            "padding factors",
            len(tag),
            "restricted K,P,T",
            K,
            len(pols),
            len(reps),
            "normalized P,T after factoring",
            len(pols) * 10 ** len(tag),
            len(reps) * 3 ** len(tag),
            flush=True,
        )


if __name__ == "__main__":
    assert __debug__
    signed_small()
    check_padding(sys.argv[1] if len(sys.argv) > 1 else "labelg")
    print("SIGNS PASS")
