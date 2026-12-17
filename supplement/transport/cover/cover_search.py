"""Enumerate all entry-budget geodesics inside the two-item face."""
from itertools import combinations
from collections import Counter
from functools import lru_cache

def search(p,G):
    r=p+1;m=len(G);n=2*m
    k=next(s for s in range(p+1) if any(all(a in J or b in J for a,b in G) for J in combinations(range(p),s)))
    A=[(a,b) for i,j in G for a,b in ((i,j),(j,i))]+[(i,p) for i in range(p)]
    start=(0,)*n+(1,)*p; goal=(r,)*n+(1,)*p
    def routes(x,left):
        if x==goal:return Counter({(False,1):1})
        if not left:return Counter()
        g=[[] for _ in range(r)]
        for i,(a,b) in enumerate(A):
            if 0<x[i]<r:g[a].append((b,i,1));g[b].append((a,i,-1))
        ans=Counter()
        for e,(a,b) in enumerate(A):
            if x[e]!=0:continue
            q=[a];par={a:None}
            for u in q:
                for v,i,d in g[u]:
                    if v not in par:par[v]=(u,i,-d);q.append(v)
            assert len(q)==r
            cyc=[(e,1)]
            while b!=a:
                b,i,d=par[b];cyc.append((i,d))
            step=min(r-x[i] if d>0 else x[i] for i,d in cyc)
            y=list(x)
            for i,d in cyc:y[i]+=step*d
            if any(y[i]==0 and x[i]>0 for i in range(n)):continue
            if sum(t==0 for t in y)>left-1:continue
            s=sum(d for i,d in cyc if i<n)
            neg=any(d<0 for i,d in cyc if i<n)
            for (flag,sl),z in rec(tuple(y),left-1).items():
                key=(neg or flag,min(s,sl))
                ans[key]+=z
                witness.setdefault((x,left,key),(tuple(y),(flag,sl)))
        return ans
    rec=lru_cache(None)(routes);witness={}
    result=rec(start,n+k)
    assert result
    key=min(result,key=lambda t:t[1])
    z=[start]
    for left in range(n+k,0,-1):
        y,key=witness[z[-1],left,key]
        z.append(y)
    assert z[-1]==goal
    prev=None
    for x in z:
        b=[0]*r; supp=set()
        for j,(a,h) in enumerate(A):
            for i,t in ((a,r-x[j]),(h,x[j])):
                if t:supp.add((i,j));b[i]+=t
        assert len(supp)==n+p+r-1
        assert b==[r*sum(i in e for e in G)+r-1 for i in range(p)]+[r-1]
        if prev is not None:assert len(supp-prev)==len(prev-supp)==1
        prev=supp
    return result,z
if __name__=='__main__':
    for p in [3,4]:
        G=list(combinations(range(p),2))
        c,z=search(p,G)
        print('K',p,G,c,'total',sum(c.values()))
        for x in z:print(*x,'value minus constant',sum(x[:2*len(G)]))
