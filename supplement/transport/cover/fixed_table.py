"""Fixed-objective check of the generalized Birkhoff construction. Python 3."""
from hashlib import sha256
from itertools import combinations
from collections import Counter
T=Counter()

def instance(n,E):
    r=n+1; N=4*r-1
    slots=[[n+3*i+j for j in range(3)] for i in range(r)]
    # Center is row n. Store flows per column with explicit cells.
    base=[[0]*r for _ in range(N)]
    for i in range(n):
        base[i][i]=r-1;base[i][n]=1
    for i in range(r):
        for j in slots[i]:base[j][i]=r
    pi=list(range(N));at={}
    for a,b in E:
        i=slots[a].pop();j=slots[b].pop()
        at[a,b]=i;at[b,a]=j
        pi[i]=j;pi[j]=i
    assert all(pi[pi[i]]==i for i in range(N))
    def perm(w):return [w[j] for j in pi]
    x=perm(base) # variable start, fixed target and fixed objective
    def score(w):return sum(w[j][i] for j in range(N) for i in range(r) if base[j][i])
    def support(w):
        assert all(min(col)>=0 and sum(col)==r for col in w)
        assert all(sum(row)==N for row in zip(*w))
        edges={(i,j) for j,col in enumerate(w) for i,z in enumerate(col) if z}
        assert len(edges)==r+N-1
        parent=list(range(r+N))
        def root(i):
            while i!=parent[i]:i=parent[i]
            return i
        for i,j in edges:
            a,b=root(i),root(j+r)
            assert a!=b
            parent[a]=b
        return edges
    sx,sv=support(x),support(base)
    assert len(sv-sx)==2*len(E)
    def route(cover):
        groups={}
        for a,b in E:
            if a not in cover:a,b=b,a
            assert a in cover
            groups.setdefault(a,[]).append(b)
        # Switch the ordered pair via the column starting at leaf a.
        w=[row.copy() for row in x]; sup=sx;cost=score(w)
        L=0;lost=set()
        def move(z,*edges):
            nonlocal sup,cost,L
            for a,b in edges:
                j=at[b,a]
                w[j][a]-=z;w[j][b]+=z
                w[a][a]+=z;w[a][n]-=z
                w[b][b]-=z;w[b][n]+=z
            curr=support(w)
            assert len(curr-sup)==len(sup-curr)==1
            assert score(w)>cost
            lost.update(j for i,j in (sv & sx)-curr)
            cost=score(w);sup=curr;L+=1
        for a,adj in groups.items():
            move(1,(a,adj[0]))
            for t,b in enumerate(adj):
                move(r-1,(a,b),(b,a))
                if t+1<len(adj):move(1,(b,a),(a,adj[t+1]))
                else:move(1,(b,a))
        assert w==base and lost==set(groups)
        assert L==2*len(E)+len(groups)
        T['paths']+=1;T['pivots']+=L
        return L
    optimum=next(set(S) for k in range(n+1) for S in combinations(range(n),k)
                 if all(i in S or j in S for i,j in E))
    M=set()
    for i,j in E:
        if i not in M and j not in M:M.update((i,j))
    a=route(optimum);b=route(M)
    assert a==2*len(E)+len(optimum) and a<=7*len(optimum)
    assert 3*b<=4*a and a<=b
    T['graphs']+=1
    if a and 3*b==4*a:T['ratio_eq']+=1

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('SHA256',sha256(open(__file__,'rb').read()).hexdigest())
    for n in range(2,6):
        U=list(combinations(range(n),2))
        for mask in range(1<<len(U)):
            E=[p for j,p in enumerate(U) if mask>>j&1]
            if all(sum(i in t for t in E)<=3 for i in range(n)):
                instance(n,E)
    print(sorted(T.items()))
    print('PASS')
