"""Single scan per pivot. Standard network, lower zero or free. Exact scalars.
Call after reading the input and choosing a nondegenerate standard lift.
g is already reduced at the target tree. Non-tree values are strictly negative.
"""
from collections import Counter

def path_data(N,E,T,root):
    adj=[[] for _ in range(N)]
    for e in T:
        u,v=E[e]; adj[v].append((u,e,1));adj[u].append((v,e,-1))
    order=[root];par={root:None}
    for u in order:
        for v,e,s in adj[u]:
            if v not in par:par[v]=(u,e,s);order.append(v)
    assert len(order)==N and len(T)==N-1
    return order,par

def weights(N,E,A,depth):
    order,par=path_data(N,E,A,0)
    size=[1]*N
    down=[0]*N
    top=[[(0,-1),(0,-2)] for _ in range(N)]
    for u in order[:0:-1]:
        v,e,s=par[u]
        size[v]+=size[u]
        down[v]=max(down[v],1+down[u])
        top[v]=sorted(top[v]+[(1+down[u],u)],reverse=True)[:2]
    above=[0]*N;w={}
    for u in order[1:]:
        v,e,s=par[u]
        other=top[v][int(top[v][0][1]==u)][0]
        above[u]=max(above[v],other)+1
        k=(down[u]+1 if s==-1 else above[u]) if depth else (size[u] if s==-1 else N-size[u])
        w[e]=1<<(k-1)
    return w

def solve(N,E,x,y,g,deep=False,zero=True,free=frozenset(),root=0,stats=None):
    # Reading and preprocessing. Use sparse data structures after this point.
    assert __debug__
    T={i for i,f in enumerate(x) if f or i in free}
    A={i for i,f in enumerate(y) if f or i in free}
    assert T&A>=free and all(g[i]==0 if i in A else g[i]<0 for i in range(len(E)))
    if T==A:
        assert x==y
        return []
    delta=min(-g[i] for i in T-A)
    H=1<<N
    w={e:delta*k for e,k in weights(N,E,A,deep).items()}
    f=x[:]
    p=None;log=[]
    while T!=A:
        order,par=path_data(N,E,T,root)
        G=[0]*N
        for i in order[1:]:
            j,e,s=par[i]
            G[i]=G[j]+H*s*g[e]
        if p is None:
            p=[min(G)-a for a in G] if zero else [0]*N
            if not zero:assert all(s*g[e]>=0 for i in order[1:] for j,e,s in [par[i]])
        event=None
        for e in A-T:
            i,j=E[e]
            if G[j]-G[i]>=w[e]:
                t=G[i]+max(0,p[j])+w[e]
                event=min(event,(t,e)) if event else (t,e)
        assert event
        t,e=event
        assert t>=p[root]
        p=[max(a,t-b) for a,b in zip(p,G)]
        S={i for i in range(N) if p[i]+G[i]==t}
        i,j=E[e]
        assert i in S and p[i]==max(p[j],0)+w[e] and p[j]<w[e]
        if stats is not None:
            stats['internal negative']+=int(j in S and p[j]<0)
            stats['zero jump']+=int(t==p[root] and len(log)>0 and prev==t)
        for k in T:
            a,b=E[k]
            if k not in A:assert p[b]<=0
        for k in A:
            a,b=E[k];assert max(0,p[a])<=max(0,p[b])+w[k]
        assert max(p)<delta*H
        _,back=path_data(N,E,T,i)
        C=[(e,1)]
        while j!=i:
            j,k,s=back[j];C.append((k,s))
        assert sum(s*g[k] for k,s in C)>0
        for k,s in C:
            a,b=E[k];assert s*(g[k]*H+p[a]-p[b])>=0
        length,hit=min((f[k],k) for k,s in C if s==-1 and k not in free)
        assert length>0
        for k,s in C:
            f[k]+=s*length
            assert k in free or (f[k]==0 if k==hit else f[k]>0)
        T.remove(hit);T.add(e);root=E[hit][1]
        prev=p[root];log.append((e,hit,length))
        assert len(log)<=N-1-len(free)
    assert f==y and len({i for i,j,d in log})==len(log)
    return log

