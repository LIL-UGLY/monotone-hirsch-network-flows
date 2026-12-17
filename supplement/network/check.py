"""Exact cross-check. Deliberately slow validators do not enter the solver cost."""
from solver import solve, Z, add, sub, mul
from random import Random
from collections import Counter
from fractions import Fraction
rng = Random(201217)

zero = (0, 0)


def forest(n, E, arcs):
    parent = list(range(n))
    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i
    for e in arcs:
        i, j = map(root, E[e])
        if i == j:
            return False
        parent[i] = j
    return True


def balance(n, E, x):
    b = [0]*n
    for (i, j), z in zip(E, x, strict=True):
        b[i] += z
        b[j] -= z
    return b


def paths(n, E, T, r):
    adj = [[] for _ in range(n)]
    for e in T:
        i, j = E[e]
        adj[i].append((j, e, 1))
        adj[j].append((i, e, -1))
    ans = {r: []}
    queue = [r]
    for i in queue:
        for j, e, s in adj[i]:
            if j not in ans:
                queue.append(j)
                ans[j] = ans[i]+[(e, s)]
    assert len(ans) == n
    return ans


def independent(n, E, H):
    U = set()
    for e in H:
        if forest(n, E, U | {e}):
            U.add(e)
    return U

def facets(n, E, free, x, v):
    # Exhaustive directed cuts, no use of the solver's residual reachability.
    # Restrict to F. Remove an inequality if an outgoing cut with nonnegative
    # supply has it as sole outgoing arc and only constrained incoming arcs.
    H = free | {e for e in range(len(E)) if x[e] or v[e]}
    b = balance(n, E, x)
    J = H-free
    tests = {}
    for mask in range(1, (1 << n)-1):
        if sum(y for i, y in enumerate(b) if mask >> i & 1) < 0:
            continue
        out, inc = [], set()
        for e in H:
            i, j = E[e]
            d = (mask >> i & 1) - (mask >> j & 1)
            if d == 1:
                out.append(e)
            elif d == -1:
                inc.add(e)
        if len(out) == 1:
            tests.setdefault(out[0], []).append(inc)
    for e in sorted(J, reverse=True):
        if any(B <= J for B in tests.get(e, [])):
            J.remove(e)
    return len(J), len(H)-len(independent(n, E, H))


class Events:
    def __init__(self, stats):
        self.stats = stats
        self.bound = 0

    def init(self, n, E, x, v, free, W, T, A, y, t, g):
        f, d = facets(n, E, free, x, v)
        self.bound += f-d
        self.stats['components'] += 1
        self.stats['hidden'] += len(E)-len(free)-f
        for tree, z in [(T, y), (A, t)]:
            assert balance(n, E, [b for a, b in z]) == balance(n, E, W)
            assert all(z[e] > Z if e in tree else z[e] == Z
                       for e in range(len(E)) if e not in free)
        assert balance(n, E, x) == balance(n, E, v)

    def __call__(self, n, E, free, T, A, root, z, g, w, p, new, chord):
        # Reconstruct the event-by-event dynamics, with all ties, from scratch.
        self.stats['pivots'] += 1
        self.stats['zero_jump'] += p == new
        tree = paths(n, E, T, root)
        for _ in range(2*n+3):
            a = [add(g[e], sub(p[i], p[j])) for e, (i, j) in enumerate(E)]
            assert all(mul(a[e], -s) >= Z for path in tree.values() for e, s in path)
            S = {i for i in tree if all(a[e] == Z for e, s in tree[i])}
            times = [mul(p[i], -1) for i in S if p[i] < Z]
            for i in set(tree)-S:
                e, s = tree[i][-1]
                if set(E[e]) & S:
                    times.append(mul(a[e], -s))
            enter = []
            for e in A-T:
                i, j = E[e]
                if i not in S or p[i] < Z:
                    continue
                t = sub(add(w[e], max(Z, p[j])), p[i])
                if t == Z:
                    enter.append(e)
                elif j not in S or p[j] < Z:
                    times.append(t)
                    self.stats['internal_low_head'] += j in S
            if enter:
                assert p == new and min(enter) == chord
                self.stats['ties_at_entry'] += len(enter) > 1
                return
            r = min(times)
            assert r > Z
            p = [add(y, r) if i in S else y for i, y in enumerate(p)]
            self.stats['increments'] += 1
        raise AssertionError('too many price events')


def check(n, E, free, x, v, c, stats):
    rule = Events(stats)
    path = solve(n, E, x, v, c, free, rule)
    f, d = facets(n, E, free, x, v)
    assert len(path) <= rule.bound <= f-d
    stats['instances'] += 1
    stats['saturate'] += len(path) == f-d > 0
    stats['active_free'] += bool(free)
    stats['edges'] += len(path)
    y = list(x)
    for D in path:
        H = free | {e for e in range(len(E)) if y[e]} | set(D)
        assert len(H) == 1+len(independent(n, E, H))
        for e, step in D.items():
            y[e] += step
        assert balance(n, E, x) == balance(n, E, y)
        assert all(z >= 0 or e in free for e, z in enumerate(y))
        assert forest(n, E, free | {e for e in range(len(E)) if y[e]})
        gain = sum(c[e]*step for e, step in D.items())
        assert gain >= 0
        stats['flat'] += gain == 0
    assert y == v
    return path


def test(n, E, x, v, free, stats, mode):
    pi = [rng.randint(-8, 8) for _ in range(n)]
    c = [pi[i]-pi[j]-(0 if v[e] or e in free or mode == 0 else
                     rng.randint(0 if mode == 1 else 1, 40))
         for e, (i, j) in enumerate(E)]
    if mode == 1:
        c = [Fraction(t, 7) for t in c]
        x, v = ([Fraction(t, 11) for t in y] for y in (x,v))
    check(n, E, free, x, v, c, stats)


def graphs(count):
    stats = Counter()
    for rep in range(count):
        n = rng.randrange(3, 9)
        # A directed cycle guarantees a nonzero recession direction.
        E = [(i, (i+1) % n) for i in range(n)]
        E += [tuple(rng.sample(range(n), 2)) for _ in range(rng.randrange(1, 6))]
        rng.shuffle(E)
        T = independent(n, E, range(len(E)))
        free = set(rng.sample(sorted(T), rng.randrange(n-1)))
        x = [rng.randint(-3, 3) if e in free else rng.randint(0, 5) if e in T else 0
             for e in range(len(E))]
        v = list(x)
        for _ in range(9):
            e = rng.choice(sorted(set(range(len(E)))-T))
            i, j = E[e]
            cycle = [(e, 1)] + paths(n, E, T, j)[i]
            blockers = [(v[k], k) for k, s in cycle if s < 0 and k not in free]
            if not blockers:
                continue
            a, drop = min(blockers)
            for k, s in cycle:
                v[k] += s*a
            T = T-{drop} | {e}
        stats['distinct'] += x != v
        test(n, E, x, v, free, stats, rep % 3)
    return stats


def tables(count):
    stats = Counter()
    for rep in range(count):
        r, s = rng.choice([(2, 2), (2, 5), (3, 3), (3, 4), (4, 4)])
        E = [(i, j+r) for i in range(r) for j in range(s)]
        rng.shuffle(E)
        R, C = [s]*r, [r]*s
        if rep % 2:
            for _ in range(6):
                R[rng.randrange(r)] += 1
                C[rng.randrange(s)] += 1
        def vertex():
            rows, cols = R.copy(), C.copy()
            d = {}
            for i, j in rng.sample(E, len(E)):
                t = min(rows[i], cols[j-r])
                rows[i] -= t
                cols[j-r] -= t
                d[i, j] = t
            return [d[e] for e in E]
        x, v = vertex(), vertex()
        stats['distinct'] += x != v
        test(r+s, E, x, v, set(), stats, rep % 3)
    return stats



if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    for name, run in [('networks', graphs), ('tables', tables)]:
        print(name, dict(sorted(run(1200).items())), flush=True)
    # Two serial equal coordinates both equal g+h, both nonfacets.
    E = [(0,2),(0,4),(1,2),(1,4),(2,3),(3,4)]
    x, v = [1,0,0,1,1,1], [0,1,1,0,1,1]
    assert facets(5, E, set(), x, v) == (4, 2)
    stats = Counter()
    for _ in range(64):
        order = rng.sample(range(len(E)), len(E))
        c = [0,1,1,0,0,0]
        moves = check(5, [E[e] for e in order], set(),
                      *[[a[e] for e in order] for a in (x,v,c)], stats)
        assert len(moves) == 2
    print('serial', dict(sorted(stats.items())))
    # Disconnected product, unused arcs, missing bounds, and a zero-length run.
    edges = E+[(a+5,b+5) for a,b in E]+[(0,6),(9,2)]
    for y in [x+x,v+x,v+v]:
        check(10, edges, set(), x+x+[0,0], y+[0,0], [0 if t else -1 for t in y]+[-1,-1], Counter())
    print('products PASS')

