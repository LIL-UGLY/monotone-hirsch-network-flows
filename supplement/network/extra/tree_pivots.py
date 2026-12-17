"""Independent check of endpoint initialization and the potential update.
Balances use outflow minus inflow. Maximize c. Exact int/Fraction.
An original free variable is specified by its edge index in the free set.
"""
from collections import Counter
from linear_four import ZERO,plus,sub


def forest(n,E,T,root=0):
    adj=[[] for _ in range(n)]
    for e in T:
        i,j=E[e]
        adj[i].append((j,e,-1));adj[j].append((i,e,1))
    order=[root];par={root:None}
    for i in order:
        for j,e,s in adj[i]:
            if j not in par:par[j]=(i,e,s);order.append(j)
    return order,par


def reachable(n,R,a):
    adj=[[] for _ in range(n)]
    for i,j in R:adj[i].append(j)
    seen={a};q=[a]
    for i in q:
        for j in adj[i]:
            if j not in seen:seen.add(j);q.append(j)
    return seen


def residual(E,v,F,omit=None):
    for e,(i,j) in enumerate(E):
        if e==omit:continue
        yield i,j,e,1
        if e in F or v[e]>0:yield j,i,e,-1


def dual(n,E,v,c,F,st,shift=False):
    R=list(residual(E,v,F))
    if shift:
        p=[0]*n
        for _ in range(n-1):
            for i,j,e,s in R:
                p[i]=max(p[i],p[j]+s*c[e])
    else:
        dist=[None]*n
        dist[0]=0
        for _ in range(n-1):
            for i,j,e,s in R:
                if dist[i] is not None:
                    alt=dist[i]+s*c[e]
                    if dist[j] is None or dist[j]<alt:dist[j]=alt
        assert all(a is not None for a in dist)
        p=[-u for u in dist]
    assert all(p[i]>=p[j]+s*c[e] for i,j,e,s in R)
    A={i for i,a in enumerate(v) if a or i in F}
    while len(A)<n-1:
        S=set(forest(n,E,A)[0])
        choices=((p[i]-p[j]-s*c[e],e,1 if i in S else -1)
                 for i,j,e,s in R if (i in S)!=(j in S))
        gap,e,sign=min(choices)
        assert gap>=0 and e not in A
        if not shift:assert gap==0
        A.add(e)
        for i in S:p[i]-=sign*gap
        st['dual_move']+=int(gap>0)
    assert len(forest(n,E,A)[0])==n
    red=[c[e]-p[i]+p[j] for e,(i,j) in enumerate(E)]
    assert all(a<=0 and (e not in A or a==0) for e,a in enumerate(red))
    return A,red


def offsets(n,E,T,W):
    order,par=forest(n,E,T)
    assert len(order)==n and len(T)==n-1
    b=[0]*n;offset=[-w for w in W]
    for e,(u,v) in enumerate(E):
        if e not in T:
            b[u]+=W[e];b[v]-=W[e]
    for j in reversed(order[1:]):
        i,e,s=par[j]
        offset[e]=s*b[j];b[i]+=b[j]
    assert b[0]==0
    return offset


def initialize(n,E,x,v,c,free,st,shift=False):
    # Single connected component of the minimal common face.
    m=len(E)
    F=set(free)
    assert all(e in F or (x[e]>=0 and v[e]>=0 and x[e]+v[e]>0) for e in range(m))
    assert m<=2*(n-1)-len(F)
    T={i for i,a in enumerate(x) if a or i in F}
    for e,(a,b) in enumerate(E):
        if v[e] or e in F:continue
        R=[(i,j) for i,j,_,_ in residual(E,v,F,e)]
        if b not in reachable(n,R,a):
            F.add(e);st['new_free']+=1
    assert F<=T
    A,red=dual(n,E,v,c,F,st,shift)
    prio=sorted((i for i in range(m) if i not in F),
                key=lambda i:(int(v[i]>0),x[i]+v[i] if v[i]>0 else int(i in A),i),reverse=True)
    W=[0]*m
    for i,e in enumerate(prio):W[e]=1<<(len(prio)-i-1)
    for e in prio:
        if e not in T:
            u,w=E[e]
            if w not in set(forest(n,E,T,u)[0]):T.add(e)
    def lifted(y,B):
        beta=offsets(n,E,B,W)
        f=[(a,b+w) for a,b,w in zip(y,beta,W)]
        assert all(e in F or (a>ZERO if e in B else a==ZERO) for e,a in enumerate(f))
        return f
    X=lifted(x,T);V=lifted(v,A)
    st['t_added']+=sum(not x[e] and e not in F for e in T)
    st['a_added']+=sum(not v[e] and e not in F for e in A)
    return F,T,A,W,X,V,red


O=(0,0,0)


def add(a,b,s=1):return a[0]+s*b[0],a[1]+s*b[1],a[2]+s*b[2]


def jump(n,E,init,st):
    F,T,A,W,X,V,red=init
    T=set(T);f=list(X)
    order,par=forest(n,E,A)
    size=[1]*n;w={}
    for i in reversed(order[1:]):
        j,e,s=par[i]
        size[j]+=size[i]
        w[e]=(0,0,1<<((size[i] if s<0 else n-size[i])-1))
    g=[(a,-int(e not in A),0) for e,a in enumerate(red)]
    p=None;root=0;out=[];used=set()
    while T!=A:
        order,par=forest(n,E,T,root)
        assert len(order)==n
        G=[O]*n
        for i in order[1:]:
            j,e,s=par[i];G[i]=add(G[j],g[e],s)
        if p is None:p=[add(min(G),a,-1) for a in G]
        candidates=[]
        for e in A-T:
            i,j=E[e]
            if add(G[j],G[i],-1)>=w[e]:
                candidates.append((add(add(G[i],max(p[j],O)),w[e]),e))
        lam,e=min(candidates)
        assert e not in used and lam>=p[root]
        used.add(e)
        p=[max(a,add(lam,b,-1)) for a,b in zip(p,G)]
        u,v=E[e]
        assert p[u]==add(max(p[v],O),w[e]) and p[v]<w[e]
        assert all(p[E[i][1]]<=O for i in T-A)
        _,par=forest(n,E,T,u)
        P=[(e,1)]
        while v!=u:
            v,j,s=par[v]
            P.append((j,s))
        neg=[(f[j],j) for j,s in P if s<0 and j not in F]
        h,leave=min(neg)
        assert h>ZERO and sum(a==h for a,j in neg)==1
        assert (sum(red[j]*s for j,s in P),sum(-s for j,s in P if j not in A))>ZERO
        T.add(e);T.remove(leave);root=E[leave][1]
        for j,s in P:
            f[j]=plus(f[j],h,s)
            assert j in F or (f[j]>ZERO if j in T else f[j]==ZERO)
        out.append((h,P))
        assert len(out)<=n-1-len(F)
    assert f==V
    st['pivots']+=len(out)
    return out


def route(N,E,x,v,c,free=frozenset(),stats=None):
    if stats is None:stats=Counter()
    keep=[j for j in range(len(E)) if j in free or x[j] or v[j]]
    assert len(keep)<=2*(N-1)
    adj=[[] for _ in range(N)]
    for j in keep:
        a,b=E[j]
        adj[a].append((b,j));adj[b].append((a,j))
    seen=set();out=[]
    for r in range(N):
        if r in seen or not adj[r]:continue
        order=[r];idx={r:0};J=[]
        for i in order:
            seen.add(i)
            for j,e in adj[i]:
                if E[e][0]==i:J.append(e)
                if j not in idx:idx[j]=len(order);order.append(j)
        H=[(idx[E[e][0]],idx[E[e][1]]) for e in J]
        F={k for k,e in enumerate(J) if e in free}
        init=initialize(len(order),H,*[[y[e] for e in J] for y in (x,v,c)],F,stats)
        for (h,slope),P in jump(len(order),H,init,stats):
            if h:out.append((h,[(J[j],s) for j,s in P]))
            else:stats['collapsed']+=1
    return out
