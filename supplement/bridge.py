"""Check the approximation proof independently of the perturbation layer.
Run with Python 3.12, from this folder, with assertions enabled.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
import random, sys
sys.path.insert(0, str(Path(__file__).resolve().parent / "network"))
from solver import route
if not __debug__:
    raise RuntimeError("Enable Python assertions")
stats=Counter()

def tree(r,n,x):
    s={e for e,t in enumerate(x) if t}
    assert min(x)>=0 and len(s)==r+n-1
    label=list(range(r+n))
    for e in s:
        u,w=label[e//n],label[r+e%n]
        assert u!=w
        label=[u if z==w else z for z in label]
    return s

def margins(r,n,x):
    return tuple(sum(x[i*n:(i+1)*n]) for i in range(r))+tuple(sum(x[j::n]) for j in range(n))

def path(r,n,x,v,c):
    """Unlifted algorithm on a nondegenerate table, target unique."""
    X,A=tree(r,n,x),tree(r,n,v)
    assert margins(r,n,x)==margins(r,n,v)
    keep=sorted(X|A)
    E=[(i//n,r+i%n) for i in keep]
    T={i for i,e in enumerate(keep) if e in X}
    B={i for i,e in enumerate(keep) if e in A}
    price={0:0}
    while len(price)<r+n:
        old=len(price)
        for k in B:
            u,w=E[k]
            if u in price:price[w]=price[u]+c[keep[k]]
            if w in price:price[u]=price[w]-c[keep[k]]
        assert len(price)>old
    g=[(c[e]+price[u]-price[w],0) for e,(u,w) in zip(keep,E)]
    assert all(t[0]==0 if k in B else t[0]<0 for k,t in enumerate(g))
    def flow(y):return [(y[e],0) for e in keep]
    moves=route(r+n,E,set(),T,B,flow(x),flow(v),g)
    z=list(x)
    prev=X
    for move in moves:
        for j,a in move.items():z[keep[j]]+=a
        nxt=tree(r,n,z)
        assert len(nxt-prev)==1 and len(prev-nxt)==1
        assert margins(r,n,z)==margins(r,n,x)
        assert sum(c[keep[j]]*a for j,a in move.items())>0
        prev=nxt
    D=len(A-X)
    assert tuple(z)==tuple(v) and D<=len(moves)<=min(5*D,r+n-1)
    stats.update(paths=1, pivots=len(moves),extra=len(moves)-D)
    return len(moves)

def vertices(r,n):
    # Every transportation tree admits successive elimination of a leaf.
    # Enumerate all choices of the leaf cell through its forced minimum.
    found=set()
    def visit(rows,cols,z):
        if sum(rows)==0:
            found.add(tuple(z))
            return
        for i,a in enumerate(rows):
            for j,b in enumerate(cols):
                t=min(a,b)
                if not t:continue
                e=i*n+j
                z[e]=t
                rows[i]-=t; cols[j]-=t
                visit(rows,cols,z)
                z[e]=0
                rows[i]+=t; cols[j]+=t
    visit([n]*r,[r]*n,[0]*(r*n))
    return sorted(found)

def bfs(r,n):
    assert gcd(r,n)==1
    V=vertices(r,n)
    S=[tree(r,n,x) for x in V]
    adj=[[j for j,T in enumerate(S) if len(T-A)==1] for A in S]
    assert all(len(t)==(r-1)*(n-1) for t in adj)
    for j,v in enumerate(V):
        c=[int(t>0) for t in v]
        score=[sum(t*b for t,b in zip(z,c)) for z in V]
        dist=[]
        for rule in range(3):
            d={j:0}
            q=deque([j])
            while q:
                w=q.popleft()
                for u in adj[w]:
                    if u in d:continue
                    if rule==1 and score[u]>score[w]:continue
                    if rule==2 and score[u]>=score[w]:continue
                    d[u]=d[w]+1; q.append(u)
            assert len(d)==len(V)
            dist.append(d)
        for i,x in enumerate(V):
            if i==j:continue
            L=path(r,n,x,v,c)
            assert len(S[j]-S[i])<=dist[0][i]<=dist[1][i]<=dist[2][i]<=L<=5*dist[0][i]
            stats.update(bfs=1)
    print('complete graph',r,n,len(V),sum(map(len,adj))//2,flush=True)

def hard(p,edges):
    r=p+1; n=4*r-1
    v=[0]*(r*n)
    for i in range(1,r):
        v[i-1]=1; v[i*n+i-1]=r-1
    cursor=[p+3*i for i in range(r)]
    for i,j in enumerate(cursor):
        for a in range(3):v[i*n+j+a]=r
    x=v[:]
    for i,j in edges:
        a,b=cursor[i],cursor[j]
        cursor[i]+=1;cursor[j]+=1
        x[i*n+a],x[j*n+b],x[i*n+b],x[j*n+a]=0,0,r,r
    L=path(r,n,x,v,[int(t>0) for t in v])
    J=next(set(S) for k in range(p+1) for S in combinations(range(1,r),k)
           if all(i in S or j in S for i,j in edges))
    opt=2*len(edges)+len(J)
    assert opt<=L<=5*opt
    stats.update(reduction=1,suboptimal=int(L>opt))

def rational():
    rng=random.Random(72519)
    for r,n in [(2,5),(3,7),(4,9),(5,8)]:
        def make():
            rows=list(range(r));cols=list(range(n))
            rng.shuffle(rows); rng.shuffle(cols)
            a=[n]*r; b=[r]*n
            z=[0]*(r*n)
            while rows:
                i,j=rows[-1],cols[-1]
                y=min(a[i],b[j]);a[i]-=y;b[j]-=y
                z[i*n+j]=Fraction(y,103)
                if not a[i]:rows.pop()
                if not b[j]:cols.pop()
            return z
        for j in range(48):
            x,v=make(),make()
            c=[Fraction(i//n+1,7)+Fraction(i%n+1,13)-
               (0 if t else Fraction(1,2**rng.randint(1,140))) for i,t in enumerate(v)]
            path(r,n,x,v,c);stats['rational']+=1
if __name__=='__main__':
    bfs(2,3);bfs(3,4)
    for p in range(2,6):
        pairs=list(combinations(range(1,p+1),2))
        for mask in range(1<<len(pairs)):
            edges=[e for j,e in enumerate(pairs) if mask>>j&1]
            if max(Counter(i for e in edges for i in e).values(),default=0)<=3:hard(p,edges)
    rational()
    print(sorted(stats.items()))
