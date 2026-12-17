"""Small integral endpoint checks for the block corollary. No third-party packages."""
from collections import Counter, defaultdict
from itertools import product, permutations
from solver import solve

def rank(n,edges):
    parent=list(range(n))
    a=0
    for i,j in edges:
        s,t=parent[i],parent[j]
        if s!=t:
            a+=1
            parent=[t if k==s else k for k in parent]
    return a

def split(n,A):
    # Enumerate cycles by removing each edge and finding simple return paths.
    eq=[{e} for e in A]
    for e in A:
        def walk(u,path,seen):
            if u==e[1]:
                merged=set(path+[e])
                for a in eq[:]:
                    if a & merged:
                        eq.remove(a)
                        merged.update(a)
                eq.append(merged)
                return
            for f in A:
                if f!=e and u in f:
                    v=sum(f)-u
                    if v not in seen:
                        walk(v,path+[f],seen|{v})
        walk(e[0],[],{e[0]})
    return [sorted(b) for b in eq if len(b)>1]

def check(r,n,W,stats):
    # In each column choose a composition. Forest supports identify exactly
    # the vertices, since all basic solutions are integral by leaf elimination.
    edges=[(i,r+j) for j in range(n) for i in range(r)]
    choices=[t for t in product(range(W+1),repeat=r) if sum(t)==W]
    tables=defaultdict(list)
    for cols in product(choices,repeat=n):
        x=dict(zip(edges,sum(cols,())))
        active=[e for e in edges if x[e]]
        rows=tuple(map(sum,zip(*cols)))
        if min(rows)>0 and rank(r+n,active)==len(active):
            tables[rows].append(x)
    for tableset in tables.values():
        for x,v in permutations(tableset,2):
            A=[e for e in edges if v[e] or x[e]]
            d=len(A)-rank(r+n,A)
            pieces=split(r+n,A)
            assert d==sum(len(B)-rank(r+n,B) for B in pieces)
            assert sum(len({i for i,j in B})-1 for B in pieces)<=r-1
            vertices=[z for z in tableset if all(z[e]==0 for e in edges if e not in A)]
            # Facets are the maximal nonempty proper vertex sets of coordinate zeros.
            zeros={frozenset(k for k,z in enumerate(vertices) if z[e]==0) for e in A}
            f=sum(bool(s) and not any(s<t for t in zeros) for s in zeros)
            L=0
            correction=0
            for B in pieces:
                p,q=len({i for i,j in B}),len({j for i,j in B})
                X=[x[e] for e in B]
                V=[v[e] for e in B]
                C=[int(v[e]>0) for e in B]
                moves=solve(r+n,B,X,V,C)
                for step in moves:
                    Y=[t+step.get(i,0) for i,t in enumerate(X)]
                    gain=sum(C[i]*a for i,a in step.items())
                    assert min(Y)>=0 and gain>=0
                    stats['flat']+=int(gain==0)
                    for u in range(r+n):
                        assert sum(a for i,a in step.items() if u in B[i])==0
                    support=[e for e,a,b in zip(B,X,Y) if a or b]
                    assert len(support)-rank(r+n,support)==1
                    active=[e for e,a in zip(B,Y) if a]
                    assert rank(r+n,active)==len(active)
                    X=Y
                assert X==V
                L+=len(moves)
                correction+=2*(p-1)-(len(B)-2*q)
            b=sum(len(B) for B in pieces)-f
            assert b>=0 and L<=f-d==d+correction-b
            stats.update(pairs=1,steps=L,multiblock=int(len(pieces)>1),
                         sufficient=int(correction-b<=r-1),redundant=int(b>0))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    stats=Counter()
    for triple in ((2,3,2),(3,3,2),(3,4,2)):
        check(*triple,stats)
    assert stats['multiblock'] and stats['redundant']
    print(sorted(stats.items()))
