"""Network paths. Exact arithmetic. Python 3.10+. No floating point or dependencies.
solve(n,E,x,v,c,free) uses lower bounds zero except for free arc indices.
E is a list of ordered (tail,head) pairs. x,v are vertices with the same
balances; v must maximize c. Result is a list of sparse edge changes.
Only exact integers and fractions are intended. Tests must enable asserts.
"""
Z = (0, 0)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(a, s):
    return a[0]*s, a[1]*s


def span(n, E, fixed, order):
    label = list(range(n))
    T = set()
    for e in list(sorted(fixed))+list(order):
        i, j = E[e]
        a, b = label[i], label[j]
        if a == b:
            assert e not in fixed or e in T
        else:
            label = [a if y == b else y for y in label]
            T.add(e)
    assert len(T) == n-1
    return T


def rooted(n, E, tree, root):
    # s gives sign of motion child -> parent.
    adj = [[] for _ in range(n)]
    for e in tree:
        i, j = E[e]
        adj[i].append((j, e, -1))
        adj[j].append((i, e, 1))
    parent = {root: None}
    seq = [root]
    for i in seq:
        for j, e, s in adj[i]:
            if j not in parent:
                parent[j] = i, e, s
                seq.append(j)
    assert len(parent) == n
    return seq, parent


def prune(n, E, v, free):
    free = set(free)
    H = [[] for _ in range(n)]
    for e, (i, j) in enumerate(E):
        H[i].append((j, e))
        if v[e] or e in free:
            H[j].append((i, e))
    for e, (i, j) in enumerate(E):
        if v[e] or e in free:
            continue
        visited = {i}
        todo = [i]
        for u in todo:
            for w, f in H[u]:
                if f != e and w not in visited:
                    visited.add(w)
                    todo.append(w)
        if j not in visited:
            free.add(e)
            H[j].append((i, e))
    return free


def prepare(n, E, x, v, c, free):
    I = set(range(len(E)))
    free = prune(n, E, v, free)
    X = free | {e for e in I if x[e]}
    V = free | {e for e in I if v[e]}
    assert X | V == I and len(I) <= 2*(n-1)
    R = [(i, j, c[e]) for e, (i, j) in enumerate(E)]
    R.extend((E[e][1], E[e][0], -c[e]) for e in V)
    pi = [0]+[None]*(n-1)
    for _ in range(n-1):
        for i, j, a in R:
            if pi[i] is not None and (pi[j] is None or pi[i]+a > pi[j]):
                pi[j] = pi[i]+a
    assert all(t is not None for t in pi)
    reduced = [c[e]+pi[i]-pi[j] for e, (i, j) in enumerate(E)]
    assert max(reduced) <= 0 and all(reduced[e] == 0 for e in V)
    A = span(n, E, V, sorted(e for e in I-V if not reduced[e]))
    order = sorted(I-free, key=lambda e: (e in V, e in A, x[e]+v[e], e))
    W = [0]*len(E)
    for k, e in enumerate(order):
        W[e] = 1 << k
    T = span(n, E, X, (e for e in reversed(order) if e not in X))

    def lift(z, tree):
        # Shift to nonnegative flows. Derivatives have balances B W.
        b = [0]*n
        for (i, j), w in zip(E, W):
            b[i] += w
            b[j] -= w
        seq, par = rooted(n, E, tree, 0)
        slope = [0]*len(E)
        for i in reversed(seq[1:]):
            j, e, s = par[i]
            slope[e] = b[i]*s
            b[j] += b[i]
        ans = list(zip(z, slope))
        assert all(ans[e] > Z if e in tree else ans[e] == Z for e in I-free)
        return ans
    g = [(r, -int(e not in A)) for e, r in enumerate(reduced)]
    return free, W, T, A, lift(x, T), lift(v, A), g


def route(n, E, free, T, A, z, goal, g, oracle=None):
    if T == A:
        assert z == goal
        return []
    seq, par = rooted(n, E, A, 0)
    sizes = [1]*n
    for i in reversed(seq[1:]):
        sizes[par[i][0]] += sizes[i]
    delta = min(mul(g[e], -1) for e in T-A)
    assert delta > Z
    w = {}
    for i in seq[1:]:
        j, e, s = par[i]
        side = sizes[i] if s == -1 else n-sizes[i]
        w[e] = mul(delta, 1 << (side-1))
    # Heights are scaled by 2^n to avoid fractions for integral inputs.
    g = [mul(a, 1 << n) for a in g]
    root, p, moves, seen = 0, None, [], set()
    while T != A:
        seq, par = rooted(n, E, T, root)
        G = [Z]*n
        for i in seq[1:]:
            j, e, s = par[i]
            G[i] = add(G[j], mul(g[e], s))
        if p is None:
            lo = min(G)
            p = [sub(lo, a) for a in G]
        best = None
        for e in A-T:
            i, j = E[e]
            if sub(G[j], G[i]) >= w[e]:
                item = add(G[i], add(max(Z, p[j]), w[e])), e
                if best is None or item < best:
                    best = item
        assert best is not None
        key, e = best
        p1 = [max(h, sub(key, a)) for h, a in zip(p, G)]
        if oracle:
            oracle(n, E, free, T, A, root, z, g, w, p, p1, e)
        p = p1
        assert e not in seen
        seen.add(e)
        u, j = E[e]
        assert p[u] == add(max(Z, p[j]), w[e]) and p[j] < w[e]
        assert all(p[E[a][1]] <= Z for a in T-A)
        _, parent = rooted(n, E, T, u)
        C = [(e, 1)]
        while j != u:
            j, a, s = parent[j]
            C.append((a, s))
        for a, s in C:
            i, j = E[a]
            signed = mul(add(g[a], sub(p[i], p[j])), s)
            assert signed >= Z and (a != e or signed > Z)
        step, drop = min((z[a], a) for a, s in C if s == -1 and a not in free)
        assert step > Z
        for a, s in C:
            z[a] = add(z[a], mul(step, s))
            assert a in free or (z[a] == Z if a == drop else z[a] > Z)
        T.remove(drop)
        T.add(e)
        root = E[drop][1]
        if step[0]:
            moves.append({a: step[0]*s for a, s in C})
    assert len(seen) <= n-1-len(free) and z == goal
    return moves


def solve(n, E, x, v, c, free=(), oracle=None):
    assert len(E) == len(x) == len(v) == len(c)
    free = set(free)
    active = [e for e in range(len(E)) if e in free or x[e] or v[e]]
    adj = [[] for _ in range(n)]
    for e in active:
        i, j = E[e]
        adj[i].append((e, j))
        adj[j].append((e, i))
    found, ans = set(), []
    for r in range(n):
        if not adj[r] or r in found:
            continue
        seq = [r]
        found.add(r)
        edges = set()
        for i in seq:
            for e, j in adj[i]:
                edges.add(e)
                if j not in found:
                    seq.append(j)
                    found.add(j)
        if all(x[e] == v[e] for e in edges):
            continue
        labels = sorted(edges)
        a = {i: k for k, i in enumerate(seq)}
        H = [(a[E[e][0]], a[E[e][1]]) for e in labels]
        X, V, C = ([arr[e] for e in labels] for arr in (x, v, c))
        F = {k for k, e in enumerate(labels) if e in free}
        F, W, T, A, y, t, g = prepare(len(a), H, X, V, C, F)
        if oracle and hasattr(oracle, 'init'):
            oracle.init(len(a), H, X, V, F, W, T, A, y, t, g)
        for step in route(len(a), H, F, T, A, y, t, g, oracle):
            ans.append({labels[e]: b for e, b in step.items()})
    return ans


def bounded(n, E, x, v, c, low, high):
    """Sparse monotone path with arbitrary bounds. None denotes no bound.
    Compress chains in coordinates relative to x, then split interval bounds.
    Requires feasible vertices x,v with equal balances and v optimal.
    """
    m = len(E)
    assert all(len(a) == m for a in (x, v, c, low, high))
    adj = [[] for _ in range(n)]
    live = [False]*m
    for e, (i, j) in enumerate(E):
        assert low[e] is None or low[e] <= min(x[e], v[e])
        assert high[e] is None or max(x[e], v[e]) <= high[e]
        if x[e] == v[e] and x[e] in (low[e], high[e]):
            continue
        adj[i].append((e, j, 1))
        adj[j].append((e, i, -1))
        live[e] = True
    deg = list(map(len, adj))
    leaves = [i for i in range(n) if deg[i] == 1]
    for i in leaves:
        for e, j, s in adj[i]:
            if live[e]:
                assert x[e] == v[e]
                live[e] = False
                deg[i] -= 1
                deg[j] -= 1
                if deg[j] == 1:
                    leaves.append(j)
    chains = []
    for i in [k for k in range(n) if deg[k] >= 3] + [k for k in range(n) if deg[k] == 2]:
        for e, j, s in adj[i]:
            if not live[e]:
                continue
            path = []
            while True:
                path.append((e, s))
                live[e] = False
                if j == i or deg[j] != 2:
                    break
                e, j, s = next(t for t in adj[j] if live[t[0]])
            chains.append((i, j, path))
    assert not any(live)
    nodes = {}
    H, X, V, C, F, restore, out = [], [], [], [], set(), {}, []

    def arc(u, w, first, last, cost):
        H.append((u, w))
        X.append(first)
        V.append(last)
        C.append(cost)

    for i, j, path in chains:
        left, right = [], []
        gain = 0
        e, s = path[0]
        end = s*(v[e]-x[e])
        for e, s in path:
            assert end == s*(v[e]-x[e])
            gain += s*c[e]
            if low[e] is not None:
                (left if s == 1 else right).append(s*(low[e]-x[e]))
            if high[e] is not None:
                (right if s == 1 else left).append(s*(high[e]-x[e]))
        lo, hi = max(left, default=None), min(right, default=None)
        if i == j:
            if end:
                assert gain*end >= 0 and end in (lo, hi) and 0 in (lo, hi)
                out.append({e: s*end for e, s in path})
            continue
        u = nodes.setdefault(i, len(nodes))
        w = nodes.setdefault(j, len(nodes))
        restore[len(H)] = (path, -1 if lo is None and hi is not None else 1)
        if lo is None and hi is None:
            F.add(len(H))
            arc(u, w, 0, end, gain)
        elif lo is None:
            arc(w, u, hi, hi-end, -gain)
        elif hi is None:
            arc(u, w, -lo, end-lo, gain)
        else:
            sink = nodes.setdefault(('aux', len(H)), len(nodes))
            arc(u, sink, -lo, end-lo, gain)
            arc(w, sink, hi, hi-end, 0)
    for change in solve(len(nodes), H, X, V, C, F):
        expanded = {}
        for a, y in change.items():
            if a in restore:
                path, sign = restore[a]
                for e, s in path:
                    expanded[e] = y*s*sign
        assert expanded
        out.append(expanded)
    return out

