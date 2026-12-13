"""Sharp order for a missed obstruction at width <= 4. Standard library only."""

from collections import Counter
from itertools import permutations, product

from construction import permutes, symmetric
from walks import det
from width import cells

example = """111000010010
110100100001
011110001000
101101000100
000111111001
001011110110
100011111001
010011110110
000101010010
001010100001
010010100100
100001011000"""


def square_blocks():
    # All 4 by 4 biregular binary blocks invariant under simultaneous pair flips.
    # The entries of rows zero and two determine rows one and three.
    diag = []
    off = []
    for bits in product(range(2), repeat=8):
        A = tuple(tuple(bits[i // 2 * 4 + (j ^ (i % 2))] for j in range(4)) for i in range(4))
        if len(set(map(sum, A)) | set(map(sum, zip(*A)))) != 1:
            continue
        off.append(A)
        if all(A[i][j] == A[j ^ 1][i] for i, j in product(range(4), repeat=2)):
            diag.append(A)
    assert len(diag) == 8 and len(off) == 36
    return diag, off


def two_active():
    diag, off = square_blocks()
    maps = list(permutations(range(4)))
    good = {A: [p for p in maps if symmetric(A, p)] for A in diag}
    flip = {p: (p[0] // 2 if p[0] // 2 == p[1] // 2 else None) for p in maps}
    # Cases with a two-cell link on both sides also cover no links and
    # just one link. We explicitly check all four patterns nonetheless.
    hit = Counter()
    for X in off:
        # If A[0,1]=X then A[1,0][s,t]=X[t^1,s].
        pairs = {
            (p, q)
            for p, q in product(maps, repeat=2)
            if all(X[i][q[j]] == X[p[i] ^ 1][j] for i, j in product(range(4), repeat=2))
        }
        for U, V in product(diag, repeat=2):
            possible = {(flip[p], flip[q]) for p in good[U] for q in good[V] if (p, q) in pairs}
            for a, b in product(range(2), repeat=2):
                assert any(
                    (not a or f == s) and (not b or g == s) for f, g in possible for s in (0, 1)
                ), (U, V, X, a, b)
                hit[a, b] += 1
    assert set(hit.values()) == {2304}
    print(
        "two active cells, diagonal types",
        len(diag),
        "cross types",
        len(off),
        "tag patterns",
        sorted(hit.items()),
    )


def high():
    A = [tuple(map(int, row)) for row in example.splitlines()]
    R, C = cells(A)
    assert R == C and sorted(map(len, R)) == [4, 4, 4]
    assert sorted(Counter(map(sum, A)).values()) == [4, 4, 4]
    identity = tuple(range(12))
    t = tuple(i ^ 1 for i in identity)
    assert permutes(A, identity, t, dual=True)
    assert det(A) == -1
    checked = solutions = 0
    for a, b, c in product(
        permutations(range(4)), permutations(range(4, 8)), permutations(range(8, 12))
    ):
        checked += 1
        solutions += symmetric(A, a + b + c)
    assert checked == 24**3 and solutions == 0
    print(
        "order 12, weights",
        sorted(set(map(sum, A))),
        "det",
        det(A),
        "maps tested",
        checked,
        "polarities",
        solutions,
    )


if __name__ == "__main__":
    assert __debug__
    two_active()
    high()
    print("MINIMAL PASS")
