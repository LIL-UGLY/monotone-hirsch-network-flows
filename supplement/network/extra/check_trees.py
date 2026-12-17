"""Independent all-bases test: original and expanded polyhedra, including rays."""
from tree_pivots import initialize,jump,route,Counter,ZERO
from itertools import combinations
from random import Random
from fractions import Fraction as F


def divergence(n,E,x):
    a=[0]*n
    for (u,v),w in zip(E,x):a[u]+=w;a[v]-=w
    return a


def sparse_rank(n,E,H):
    labels=list(range(n));d=0
    for e in H:
        i,j=E[e];a,b=labels[i],labels[j]
        if a==b:d+=1
        else:labels=[a if t==b else t for t in labels]
    return d


def solve(n,E,T,b,default):
    # Tree reconstruction by leaf removal. Never uses the engine's tree search.
    adj=[set() for _ in range(n)]
    z=list(default)
    for e in T:
        i,j=E[e];adj[i].add(e);adj[j].add(e);z[e]=0
    bal=[u-v for u,v in zip(b,divergence(n,E,z))]
    Q=[i for i,S in enumerate(adj) if len(S)==1];count=0
    for i in Q:
        if not adj[i]:continue
        e=adj[i].pop();count+=1
        u,v=E[e];j=u+v-i
        z[e]=bal[i] if i==u else -bal[i]
        adj[j].remove(e);bal[j]+=bal[i];bal[i]=0
        if len(adj[j])==1:Q.append(j)
    if count<n-1:return None
    assert not any(bal)
    return z


def face(n,E,free,y,e):
    # Positive support somewhere on y_e=0 from the residual tangent cone.
    H={j for j,w in enumerate(y) if w or j in free}
    reach=[1<<i for i in range(n)]
    for j,(u,v) in enumerate(E):
        if e!=j:
            reach[u]|=1<<v
            if j in H:reach[v]|=1<<u
    for k in range(n):
        for i in range(n):
            if reach[i]>>k&1:reach[i]|=reach[k]
    H.update(j for j,(u,v) in enumerate(E) if j!=e and reach[v]>>u&1)
    return frozenset(H)


def check(data,s,shift=False):
    n,E,x,v,c,F0=data
    m=len(E);idx=set(range(m));d=m-n+1
    b=divergence(n,E,x)
    assert divergence(n,E,v)==b
    init=initialize(n,E,x,v,c,F0,s,shift)
    F1,T,A,W,X,V,red=init
    faces={};tight=set();lifted=0;verts=set()
    for base in combinations(idx-F0,n-1-len(F0)):
        S=set(base)|F0
        y=solve(n,E,S,b,[0]*m)
        if y is None or any(y[i]<0 for i in idx-F0):continue
        verts.add(tuple(y))
        for e in idx-F0:
            if not y[e] and e not in faces:faces[e]=face(n,E,F0,y,e)
        if not F1<=S:continue
        beta=solve(n,E,S,[0]*n,[-w for w in W])
        vals=[(a,w+t) for a,w,t in zip(y,W,beta)]
        if any(vals[j]<ZERO for j in S-F1):continue
        assert all(vals[j]>ZERO for j in S-F1)
        if S==T:assert vals==X
        if S==A:assert vals==V
        lifted+=1;tight|=idx-S
    assert tuple(x) in verts and tuple(v) in verts and lifted
    facets=Counter(H for H in faces.values() if sparse_rank(n,E,H)==d-1)
    f=len(facets)
    # Stronger equality: exactly one surviving realizable lower bound per original facet.
    assert all(i in faces and faces[i] in facets for i in tight)
    assert {faces[j] for j in tight}==set(facets) and len(tight)==f
    assert all(j in A for j in idx-tight)
    assert all(j in tight for j in idx-F1 if not v[j])
    out=jump(n,E,init,s)
    assert len(out)<=f-d
    y=list(x)
    H={i for i,w in enumerate(y) if i in F0 or w}
    for (h,eps),P in out:
        assert h>=0 and sum(c[j]*t for j,t in P)>=0
        if not h:
            s['collapsed']+=1;continue
        assert h==min(y[j] for j,t in P if t<0 and j not in F0)
        for j,t in P:y[j]+=t*h
        K={i for i,w in enumerate(y) if i in F0 or w}
        assert all(y[i]>=0 for i in idx-F0) and divergence(n,E,y)==b
        assert sparse_rank(n,E,K)==0 and sparse_rank(n,E,H|K)==1
        H=K
    assert y==v
    s['cases']+=1;s['expanded']+=lifted;s['original']+=len(verts);s['facet_count']+=f
    s['degenerate']+=int(min(sum(bool(a) or i in F0 for i,a in enumerate(z)) for z in (x,v))<n-1)
    s['duplicates']+=int(any(k>1 for k in facets.values()))
    s['nonfacet_zero']+=int(any(H not in facets for H in faces.values()))
    s['duplicate_nonfacet']+=int(any(k>1 and H not in facets for H,k in Counter(faces.values()).items()))
    s['v_positive_unused']+=int(any(v[i] and i not in tight for i in idx-F0))
    s['free_input']+=int(bool(F0))
    s['sharp_lift']+=int(len(out)==f-d)


def gen(n,seed):
    rng=Random(seed)
    b=[rng.randint(-3,3) for i in range(n-1)]
    b.append(-sum(b))
    if not any(b):b[0]=1;b[1]=-1
    E=[];x=[];v=[];free=set()
    def flow(turn):
        I=list(range(n));rng.shuffle(I)
        rhs=b.copy()
        for k in reversed(range(1,n)):
            a=I[k];u=I[rng.randrange(k)];w=rhs[a];rhs[u]+=w
            edge=(a,u) if w>=0 else (u,a)
            if turn and edge in E and rng.random()<0.8:
                i=E.index(edge);v[i]=abs(w)
                if (w==0 or x[i]==0 or rng.random()<0.3):free.add(i)
            elif w:
                E.append(edge);x.append(0 if turn else abs(w));v.append(abs(w) if turn else 0)
            elif not turn and rng.random()<0.25:
                E.append(edge);x.append(0);v.append(0);free.add(len(E)-1)
    flow(0);flow(1)
    # Omit fixed zero free steps not contained in both forests by rejecting nonvertices.
    if any(sparse_rank(n,E,{i for i,w in enumerate(y) if i in free or w}) for y in (x,v)):return
    if len(E)-sparse_rank(n,E,range(len(E)))<n-1:return
    if x==v:return
    for i in free:
        if rng.randrange(2):
            x[i]*=-1;v[i]*=-1;E[i]=E[i][::-1]
    if seed%11==0:x,v=([F(u,7) for u in x],[F(u,7) for u in v])
    p=[rng.randint(-30,30)*2**80 for _ in b]
    c=[p[a]-p[j]-(0 if i in free or v[i] or seed%5==0 else F(rng.randint(0,20),2**rng.randrange(20)))
       for i,(a,j) in enumerate(E)]
    return n,E,x,v,c,free


def padding():
    E=[];x=[];v=[];c=[];free=set();n=0
    for k in range(100):
        data=gen(6,271400+k)
        if not data:continue
        N,B,X,V,C,F0=data
        free.update(len(E)+i for i in F0)
        E.extend((n+i,n+j) for i,j in B);x.extend(X);v.extend(V);c.extend(C);n+=N
    m=len(E)
    for i in range(100000):
        E.append((i%n,(i+1)%n));x.append(0);v.append(0);c.append(-2**110)
    st=Counter();P=route(n+1,E,x,v,c,free,st)
    y=x.copy()
    for h,mods in P:
        assert h>0 and all(e<m for e,s in mods) and sum(c[e]*s for e,s in mods)>=0
        for e,s in mods:y[e]+=h*s
    assert y==v
    print('PASS padded',n+1,m,len(E),len(P),st,flush=True)


def targeted():
    data=5,[(3,0),(4,0),(1,2),(0,1),(3,2),(4,2)],[0,0,0,0,2,1],[2,1,3,3,0,0],[0,0,0,0,-1,-1],set()
    s=Counter();check(data,s)
    assert s['duplicate_nonfacet'] and not s['new_free']
    print('PASS duplicate',dict(sorted(s.items())))
    s=Counter()
    E=[(0,6),(1,7),(4,2),(5,3),(0,2),(1,2),(1,3),(4,6),(4,7),(5,7)]
    for penalties in ((6,7,1,4),(1,7,6,4),(3,3,3,3),(0,1,0,1)):
        data=8,E,[1,4,2,3]+[0]*6,[0]*4+[1,1,3,1,1,3],[-k for k in penalties]+[0]*6,set()
        check(data,s,True)
    assert s['dual_move']==3 and s['a_added']==4
    print('PASS price shifts',dict(sorted(s.items())))


if __name__=='__main__':
    assert __debug__
    targeted()
    for n in range(2,8):
        s=Counter()
        for k in range(500 if n<7 else 160):
            seed=1140000+1000*n+k
            data=gen(n,seed)
            if data:check(data,s)
        print('PASS',n,dict(sorted(s.items())),flush=True)
    padding()
