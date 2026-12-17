"""Independent bounded-arc tests on the original graph, with direct facet counts."""
from solver import bounded
from check import balance, independent, paths, forest
from collections import Counter
from random import Random

rnd = Random(112975)


def counts(n, E, x, v, l, h):
    # Keep the physical arcs. A tested lower (upper) bound is redundant
    # if a cut implies it using the other endpoint bounds.
    J = {(e, s) for e in range(len(E)) for s in (1, -1)
         if (l if s == 1 else h)[e] is not None}
    H = {e for e in range(len(E)) if x[e] != v[e] or x[e] not in (l[e], h[e])}
    J = {(e, s) for e, s in J if e in H}
    for e, s in sorted(J):
        # f_e with sign s equals a cut supply minus the other signed flows.
        # Maximize each of the other signed flows by its box bound.
        for mask in range(1, (1 << n)-1):
            def sign(k):
                i, j = E[k]
                return (mask >> i & 1)-(mask >> j & 1)
            if sign(e) != s:
                continue
            minimum = s*x[e]
            for f in H-{e}:
                t = sign(f)
                if not t:
                    continue
                if (f, -t) not in J:
                    break
                minimum += t*(x[f]-(h if t == 1 else l)[f])
            else:
                if minimum >= s*(l if s == 1 else h)[e]:
                    J.remove((e,s))
                    break
    return len(J), len(H)-len(independent(n, E, H))


def verify(n, E, x, v, c, l, h, st):
    moves = bounded(n,E,x,v,c,l,h)
    f, d = counts(n,E,x,v,l,h)
    assert len(moves) <= min(f-d,5*d)
    st['cases'] += 1
    st['distinct'] += x != v
    st['steps'] += len(moves)
    st['tight'] += len(moves) == f-d > 0
    y = list(x)
    for D in moves:
        H = {e for e in range(len(E)) if y[e] not in (l[e], h[e])} | set(D)
        assert len(H) == 1+len(independent(n,E,H))
        for e, t in D.items():
            y[e] += t
        assert all((l[e] is None or l[e] <= z) and (h[e] is None or z <= h[e])
                   for e,z in enumerate(y))
        assert balance(n,E,x) == balance(n,E,y)
        assert forest(n,E,{e for e,z in enumerate(y) if z not in (l[e],h[e])})
        assert sum(t*c[e] for e,t in D.items()) >= 0
    assert y == v


if __name__ == '__main__':
    assert __debug__
    st = Counter()
    for _ in range(1500):
        n = rnd.randint(2,7)
        E = [(rnd.randrange(i), i) for i in range(1,n)]
        E += [tuple(rnd.sample(range(n),2)) for _ in range(rnd.randint(1,7))]
        m = len(E)
        I, T = set(range(m)), set(range(n-1))
        l = [rnd.randint(-5,1) for e in I]
        h = [t+rnd.randint(1,9) for t in l]
        x = [(rnd.randint(l[e], h[e]) if e in T else rnd.choice((l[e],h[e]))) for e in range(m)]
        v = x[:]
        for __ in range(12):
            e = rnd.choice(sorted(I-T))
            s = 1 if v[e] == l[e] else -1
            i,j = E[e][::s]
            cyc = [(e,s)] + paths(n,E,T,j)[i]
            a, drop = min((h[k]-v[k] if t == 1 else v[k]-l[k], k) for k,t in cyc)
            for k,t in cyc:
                v[k] += t*a
            T = (T | {e}) - {drop}
        for e in I:
            if min(x[e],v[e]) > l[e] and rnd.randrange(2):
                l[e] = None
            if max(x[e],v[e]) < h[e] and rnd.randrange(2):
                h[e] = None
        c = [rnd.randrange(4)*((v[e]==h[e])-(v[e]==l[e])) for e in range(m)]
        verify(n,E,x,v,c,l,h,st)
    print('box',dict(st))
    # Pure cycle, self-loop, fixed bridge, all directions, long chain.
    verify(4,[(0,1),(2,1),(2,0),(2,3),(3,3)], [0,3,0,1,-2], [3,0,3,1,4],
           [1,0,1,0,1],[0,0,0,1,-2],[3,3,3,1,4],Counter())
    n = 10001
    E = [(i,(i+1)%n) for i in range(n)]
    assert bounded(n,E,[0]*n,[2]*n,[1]*n,[0]*n,[2]*n)==[dict.fromkeys(range(n),2)]
    print('loops, bridge, and 10001-arc cycle PASS')

