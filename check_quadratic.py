"""Check the final quadratic step, including examples obtained from actual matrices.

This is a test of interpolation and character sums. The small matrices already
come with the full 2-group parametrization, so no general Sylow engine is used.
"""

from itertools import combinations, product
from random import Random

from check_sat import instances
from construction import Instance, mul, solve_formula


def monomial_masks(n):
    return (
        [0]
        + [1 << i for i in range(n)]
        + [(1 << i) | (1 << j) for i, j in combinations(range(n), 2)]
    )


def interpolate(n, f):
    coefficients = {}
    for x in monomial_masks(n):
        y = f(x)
        for z, c in coefficients.items():
            if z & x == z:
                y ^= c
        if y:
            coefficients[x] = y
    return coefficients


def value(polynomial, x):
    y = 0
    for z, c in polynomial.items():
        if z & x == z:
            y ^= c
    return y


def sign_sum(n, terms):
    """The key zero is the constant, and each other key is a monomial bit mask."""
    while True:
        pivot = next((z for z in terms if z.bit_count() == 2), None)
        if pivot is None:
            return 0 if terms - {0} else (-1 if 0 in terms else 1) * (1 << n)
        x = pivot & -pivot
        y = pivot ^ x
        terms.remove(pivot)
        F = [z ^ x for z in terms if z & x]
        H = [z ^ y for z in terms if z & y]
        terms = {z for z in terms if not (z & pivot)}
        for a, b in product(F, H):
            terms.symmetric_difference_update({a | b})
        # Two eliminated variables give a factor 2, so decrease the
        # effective exponent by one, leaving one dummy free variable.
        n -= 1


def zeros(n, coeff):
    # Reduce the number of components by taking a basis of scalar equations.
    rows = {}
    for j in range(max(coeff.values(), default=0).bit_length()):
        terms = {z for z, c in coeff.items() if c >> j & 1}
        while terms:
            lead = max(terms)
            if lead not in rows:
                rows[lead] = terms
                break
            terms ^= rows[lead]
    masks = [set()]
    for eq in rows.values():
        masks += [s ^ eq for s in masks]
    number, rem = divmod(sum(sign_sum(n, z) for z in masks), len(masks))
    assert rem == 0
    return number, len(rows)


def checks():
    rnd = Random(774002)
    for n in range(10):
        for _ in range(50):
            m = rnd.randrange(8)
            coeff = {z: rnd.randrange(1 << m) for z in monomial_masks(n)}

            def f(x, coeff=coeff):
                return value(coeff, x)

            p = interpolate(n, f)
            assert p == {z: c for z, c in coeff.items() if c}
            assert zeros(n, p)[0] == sum(not f(x) for x in range(1 << n))
    print("500 random quadratic systems, 0 to 9 variables PASS")
    for n, cs in instances():
        A = Instance(n, cs)
        base = (1,) * n
        H = list(solve_formula(n, cs, "zero"))
        span = [(0,) * n]
        for h in H:
            if h not in span:
                span += [tuple(a ^ b for a, b in zip(u, h)) for u in span]
        assert set(span) == set(H)
        k = len(span).bit_length() - 1
        assert len(span) == 1 << k

        def obstruction(y, span=span, base=base, A=A):
            x = tuple(a ^ b for a, b in zip(base, span[y]))
            d = A.permutations(x)
            dd = mul(d, d)
            # Every move of the square is a half-turn in a private square cell.
            assert all(a == i or abs(a - i) == 2 for i, a in enumerate(dd))
            return sum((i != a) << i for i, a in enumerate(dd))

        poly = interpolate(k, obstruction)
        assert all(value(poly, y) == obstruction(y) for y in range(1 << k))
        s, r = zeros(k, poly)
        assert s == len(list(solve_formula(n, cs)))
        print(
            "order",
            len(A.B),
            "free bits",
            k,
            "independent output equations",
            r,
            "exact-one solutions",
            s,
        )
    print("QUADRATIC PASS")


if __name__ == "__main__":
    assert __debug__
    checks()
