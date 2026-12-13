"""Check actual group orders, P and T by SAT and nauty, without using cell labels."""

import subprocess
import sys
from collections import Counter
from itertools import combinations

import numpy as np
from pysat.solvers import Minisat22

from check_sat import enumerate_sym, instances
from construction import Instance, independent_set_formula, solve_formula


def automorphism_count(A, fixed=()):
    # SAT on two copies of the same uncolored binary matrix.
    n = len(A)
    d = list(map(sum, A)) + list(map(sum, zip(*A)))
    choices = [
        [j for j in range(len(d)) if i // n == j // n and d[i] == d[j]] for i in range(2 * n)
    ]
    y = {(i, j): k + 1 for k, (i, j) in enumerate((i, j) for i in range(2 * n) for j in choices[i])}
    with Minisat22() as s:
        for i in fixed:
            s.add_clause([y[i, i]])
            s.add_clause([y[i + n, i + n]])
        for i in range(2 * n):
            for group in ([y[i, j] for j in choices[i]], [y[j, i] for j in choices[i]]):
                s.add_clause(group)
                for a, b in combinations(group, 2):
                    s.add_clause([-a, -b])
        for i in range(n):
            for j in range(n, 2 * n):
                for k in choices[i]:
                    for column in choices[j]:
                        if A[i][j - n] != A[k][column - n]:
                            s.add_clause([-y[i, k], -y[j, column]])
        count = 0
        while s.solve():
            count += 1
            s.add_clause([-z for z in s.get_model() if z > 0])
        return count


def simultaneous(A, ps, labelg):
    # Symmetric binary matrices as graphs, diagonal on a marked extra vertex.
    n = len(A)
    size = n + 1
    assert 63 <= size <= 258047
    H = np.array(A, dtype=np.uint8)
    M = np.zeros((size, size), dtype=np.uint8)
    j, i = np.tril_indices(size, -1)
    head = bytes([126, 63 + (size >> 12), 63 + ((size >> 6) & 63), 63 + (size & 63)])
    result = Counter()
    for a in range(0, len(ps), 128):
        data = []
        for p in ps[a : a + 128]:
            S = H[:, p]
            assert np.array_equal(S, S.T)
            M[:n, :n] = S
            M[:n, n] = S.diagonal()
            bits = M[i, j]
            padded = np.pad(bits, (0, (-len(bits)) % 6))
            body = 63 + padded.reshape(-1, 6) @ np.array([32, 16, 8, 4, 2, 1], dtype=np.uint8)
            data.append(head + body.tobytes() + b"\n")
        proc = subprocess.run(
            [labelg, "-q", "-g", "-f" + "a" * n + "b"],
            input=b"".join(data),
            check=True,
            stdout=subprocess.PIPE,
        )
        canon = proc.stdout.splitlines()
        assert len(canon) == len(data) and all(len(o) == len(data[0]) - 1 for o in canon)
        result.update(canon)
    return result


def run(path):
    from flint import fmpz_mat

    samples = instances()[:2] + [
        instances()[3],
        independent_set_formula(3, [(0, 1), (1, 2), (0, 2)]),
    ]
    for n, cs in samples:
        t = Instance(n, cs)
        A = t.B
        m = len(cs)
        ys = list(solve_formula(n, cs))
        hsize = len(list(solve_formula(n, cs, "zero")))
        # Make the last input symmetric with the known slack solution.
        if (n, cs) == samples[-1]:
            p = t.permutations((0, 0, 0, 1, 1, 1))
            A = [[row[i] for i in p] for row in A]
            assert A == list(map(list, zip(*A))) and fmpz_mat(A).det() == 1
            assert len(ys) == 4
        ps = list(enumerate_sym(A))
        assert len(ps) == len(set(ps)) == len(ys) * 2 ** (3 * m)
        K = automorphism_count(A)
        assert K == hsize * 2 ** (3 * m)
        reps = simultaneous(A, ps, path)
        assert len(reps) * hsize == len(ps) and set(reps.values()) == {hsize}
        print(
            "order",
            len(A),
            "solutions",
            len(ys),
            "kernel",
            hsize,
            "K",
            K,
            "P",
            len(ps),
            "T",
            len(reps),
            "orbit size",
            hsize,
            flush=True,
        )
    print("COUNTS PASS")


if __name__ == "__main__":
    assert __debug__
    run(sys.argv[1] if len(sys.argv) > 1 else "labelg")
