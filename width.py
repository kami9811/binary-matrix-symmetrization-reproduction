"""Direct decision and exact counting at stable multiplicity at most three."""

from itertools import permutations, product


def cells(A):
    n = len(A)
    assert n and all(len(r) == n and set(r) <= {0, 1} for r in A)
    nb = [
        [j + (n if i < n else 0) for j, v in enumerate(row) if v]
        for i, row in enumerate(list(A) + list(zip(*A)))
    ]
    x = [0] * (2 * n)
    while True:
        codes = [(x[i], tuple(sorted(x[j] for j in a))) for i, a in enumerate(nb)]
        ix = {v: i for i, v in enumerate(sorted(set(codes)))}
        y = [ix[u] for u in codes]
        if x == y:
            break
        x = y

    def group(z):
        t = [[] for _ in ix]
        for i, v in enumerate(z):
            t[v].append(i)
        return t

    return group(x[:n]), group(x[n:])


def components(graph):
    remaining = set(graph)
    while remaining:
        todo = [min(remaining)]
        remaining.remove(todo[0])
        for a in todo:
            for b in graph[a]:
                if b in remaining:
                    remaining.remove(b)
                    todo.append(b)
        yield todo


def positive(graph, weight):
    for C in components(graph):
        sign = {C[0]: 1}
        for a in C:
            for b in graph[a]:
                t = sign[a] * weight[a, b]
                if sign.setdefault(b, t) != t:
                    return False
    return True


def parity(x):
    return (-1) ** sum(u > v for i, u in enumerate(x) for v in x[i + 1 :])


def block_sign(M):
    s = len(M)
    d = sum(M[0])
    minority = 1 if d == 1 else 0
    assert s in (2, 3) and d in (1, s - 1)
    x = tuple(r.index(minority) for r in M)
    return parity(x) * (-1 if minority == 0 and s % 2 == 0 else 1)


def compose(u, v):
    return tuple(u[i] for i in v)


def inverse(u):
    return tuple(u.index(i) for i in range(len(u)))


def propagate(graph, domains, allowed):
    """Yield all solutions of reversible partial-bijection constraints."""
    pieces = []
    for comp in components(graph):
        local = []
        for root_map in domains[comp[0]]:
            assignment = {comp[0]: root_map}
            ok = True
            for a in comp:
                for b in graph[a]:
                    y = allowed[a, b].get(assignment[a])
                    if y is None or assignment.setdefault(b, y) != y:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                local.append(assignment)
        if not local:
            return
        pieces.append(local)
    for t in product(*pieces):
        yield {k: v for item in t for k, v in item.items()}


def analyze(A):
    """Return (width, transposable, positive_cycles, P, T, witness p).
    positive_cycles is None if transposability fails. Raise on width > 3."""
    R, C = cells(A)
    w = max(map(len, R + C))
    if w > 3:
        raise ValueError("stable width above 3")
    fail = w, False, None, 0, 0, None
    t = list(map(len, R))
    indices = range(len(t))
    if t != list(map(len, C)):
        return fail
    M = {
        (i, j): tuple(tuple(A[a][b] for b in C[j]) for a in R[i]) for i in indices for j in indices
    }
    H = {i: set() for i in indices}
    weight = {}
    for (i, j), m in M.items():
        if sum(map(sum, m)) != sum(map(sum, M[j, i])):
            return fail
        if 0 < sum(m[0]) < t[j]:
            H[i].add(j)
            weight[i, j] = block_sign(m) * block_sign(M[j, i])
    test = positive(H, weight)
    choices = [list(permutations(range(k))) for k in t]

    def maps(L, kind):
        # node (i,0) is a row cell and (j,1) a column cell.
        polar = kind == "P"
        graph = {(i, h): set() for i in L for h in range(1 if polar else 2)}
        allowed = {}
        for i in L:
            for j in H[i]:
                a = (i, 0)
                b = (j, int(not polar))
                graph[a].add(b)
                graph[b].add(a)
                U, V = M[i, j], M[j, i]

                def compatible(x, y, U=U, V=V, i=i, j=j):
                    if kind == "P":
                        return all(
                            U[r][y[s]] == V[s][x[r]] for r in range(t[i]) for s in range(t[j])
                        )
                    if kind == "D":
                        return all(
                            U[r][s] == V[y[s]][x[r]] for r in range(t[i]) for s in range(t[j])
                        )
                    return all(U[r][s] == U[x[r]][y[s]] for r in range(t[i]) for s in range(t[j]))

                pairs = [(x, y) for x in choices[i] for y in choices[j] if compatible(x, y)]
                u = dict(pairs)
                v = {y: x for x, y in pairs}
                assert len(u) == len(v) == len(pairs)
                assert allowed.setdefault((a, b), u) == u and allowed.setdefault((b, a), v) == v
        return list(propagate(graph, {a: choices[a[0]] for a in graph}, allowed))

    ph = th = 1
    example = [None] * len(A)
    for L in components(H):
        D = maps(L, "D")
        if not D:
            return fail
        K = maps(L, "K")
        assert len(D) == len(K) <= 36
        P = {tuple(u[i, 0] for i in L) for u in maps(L, "P")}
        if P:
            for i, x in zip(L, min(P)):
                for a, j in zip(R[i], x):
                    example[a] = C[i][j]
        ph *= len(P)
        count = 0
        while P:
            p = min(P)
            orbit = {
                tuple(compose(g[i, 1], compose(x, inverse(g[i, 0]))) for i, x in zip(L, p))
                for g in K
            }
            assert p in orbit and orbit <= P
            P -= orbit
            count += 1
        th *= count
    assert bool(ph) == bool(th) == test
    if ph:
        assert sorted(example) == list(range(len(A)))
        assert all(A[i][example[j]] == A[j][example[i]] for i in range(len(A)) for j in range(i))
    return w, True, test, ph, th, (tuple(example) if ph else None)
