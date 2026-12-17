"""Independent table-level checks of distance = 2m + minimum vertex cover.
Only the Python standard library. All entries integer. r = 1 + number of leaves.
"""
from collections import Counter,deque
from itertools import combinations
from random import Random

def cover(r,G):
    for k in range(r):
        for c in combinations(range(1,r),k):
            if all(i in c or j in c for i,j in G):return set(c)

def instance(r,G):
    n=4*r-1
    x=[0]*(n*r);nextslot=[r-1+3*i for i in range(r)]
    for j in range(r-1):
        x[j*r]=1;x[j*r+j+1]=r-1
    for u,t in enumerate(nextslot):
        for j in range(t,t+3):x[r*j+u]=r
    v=x[:];cy={}
    for a,b in sorted(G):
        for i,j in [(a,b),(b,a)]:
            c=nextslot[i];nextslot[i]+=1
            assert c<r-1+3*(i+1)
            cy[i,j]=c
            v[r*c+i]=0;v[r*c+j]=r
    return tuple(x),tuple(v),cy

def support(r,y):
    n=4*r-1; lab=list(range(r+n))
    assert min(y)>=0 and all(sum(y[i::r])==n for i in range(r))
    assert all(sum(y[r*j:r*j+r])==r for j in range(n))
    P={i for i,t in enumerate(y) if t}
    assert len(P)==r+n-1
    for i in P:
        a,b=lab[i%r],lab[r+i//r]
        assert a!=b
        lab=[a if z==b else z for z in lab]
    return P

def path(r,G,C,st):
    x,v,cy=instance(r,G);y=list(x)
    groups={i:[] for i in C}
    for a,b in G:
        if a not in C:a,b=b,a
        groups[a].append(b)
    target=support(r,v)
    w=support(r,x)
    length=0;lost=set()
    def move(q,terms):
        nonlocal w,length
        old=sum(y[t] for t in target)
        for i,j in terms:
            c=cy[i,j];y[r*c+i]-=q;y[r*c+j]+=q
            y[r*(i-1)]-=q;y[r*(i-1)+i]+=q
            y[r*(j-1)]+=q;y[r*(j-1)+j]-=q
        z=support(r,y)
        assert len(z-w)==len(w-z)==1
        assert sum(y[t] for t in target)>old
        for t in w-z:
            if t//r<r-1:lost.add(t//r+1)
        length+=1;w=z
    for i,L in groups.items():
        if not L:continue
        move(1,[(i,L[0])])
        for k,j in enumerate(L):
            move(r-1,[(i,j),(j,i)])
            move(1,[(j,i)]+([(i,L[k+1])] if k+1<len(L) else []))
    assert tuple(y)==v and lost==C and length==2*len(G)+len(C)
    st.update(cases=1,steps=length)
    return length

def neighbors(r,y):
    # All entries outside the current tree are considered, including unused slots.
    n=4*r-1;adj=[[] for _ in range(n+r)]
    for e,t in enumerate(y):
        if t:
            a,b=e%r,e//r+r
            adj[a].append((b,e));adj[b].append((a,e))
    for u in range(r):
        parent={u:None};queue=[u]
        for a in queue:
            for b,e in adj[a]:
                if b not in parent:parent[b]=(a,e);queue.append(b)
        for j in range(n):
            f=j*r+u
            if y[f]:continue
            z=j+r;P=[f]
            while z!=u:
                z,e=parent[z];P.append(e)
            h=min(y[e] for e in P[1::2])
            w=list(y)
            for p,e in enumerate(P):w[e]+=h*(-1 if p%2 else 1)
            assert sum(w[e]==0 for e in P)==1
            yield tuple(w)

def check_shorter(r,G,L):
    # Exhaust every route of length < L, pruned solely by missing target cells.
    x,v,_=instance(r,G);goal=[j for j,z in enumerate(v) if z]
    seen={x};Q=deque([(x,0)]);arcs=0;external=0
    while Q:
        y,h=Q.popleft()
        assert y!=v
        if h+sum(not y[t] for t in goal)>=L:continue
        for z in neighbors(r,y):
            arcs+=1
            if z not in seen:
                seen.add(z);Q.append((z,h+1))
                external+=any(c and not a and not b for a,b,c in zip(x,v,z))
    print('complete table no shorter',r,G,'L',L,'states',len(seen),'directed pivots',arcs,'off-face seen',external,flush=True)

def run():
    for r in range(3,7):
        st=Counter();pairs=list(combinations(range(1,r),2))
        for t in range(1<<len(pairs)):
            G=[e for j,e in enumerate(pairs) if t>>j&1]
            if any(a>3 for a in Counter(v for e in G for v in e).values()):continue
            L=path(r,G,cover(r,G),st)
            if r<=4 and G:check_shorter(r,G,L)
        print('all subcubic',r,dict(st),flush=True)
    rng=Random(20261217);st=Counter()
    for r in range(7,15):
        for _ in range(12):
            pairs=list(combinations(range(1,r),2));rng.shuffle(pairs)
            G=[];deg=Counter()
            for u,v in pairs:
                if max(deg[u],deg[v])<3 and rng.random()<0.55:
                    G.append((u,v));deg[u]+=1;deg[v]+=1
            path(r,G,cover(r,G),st)
    print('sampled',dict(st),flush=True)

if __name__=='__main__':
    assert __debug__
    run()
