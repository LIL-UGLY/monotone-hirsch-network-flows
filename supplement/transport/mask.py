"""Exact checks for temporary orientations. Python 3, standard library."""
from collections import Counter
from random import Random

def reach(a, adj, skip=-1):
    q=[a]; par={a:None}
    for u in q:
        for v,i,s in adj[u]:
            if i!=skip and v not in par:
                par[v]=(u,i,s);q.append(v)
    return par

def graph(n,ev,ids):
    g=[[] for _ in range(n)]
    for i in ids:
        a,b=ev[i];g[a].append((b,i,1));g[b].append((a,i,-1))
    return g

def parts(h,S):
    for a in sorted(S):
        for b,e,s in h[a]:
            if b not in S:
                yield a,b,e,s,set(reach(b,h,e))

def choices(h,S,ev,w,v):
    for a,b,e,s,X in parts(h,S):
        c=w[e]-v[e] if s==1 else v[e]
        amount=sum(w[i] for i in range(len(h)-1,len(w))
                   if ev[i][0] not in S|X and ev[i][1] in X)
        if amount<=c: yield a,b,e,s,X

def certify(n,ev,w,v,exhaust=False):
    h=graph(n,ev,range(n-1))
    def test():
        for i in range(n):
            S={i}
            while len(S)<n:
                opt=next(choices(h,S,ev,w,v),None)
                if not opt:return False
                S.add(opt[1])
        return True
    ans=test()
    if exhaust:
        ok=True
        for mask in range(1,2**n-1):
            S={i for i in range(n) if mask>>i&1}
            if sum(a in S and b in S for a,b in ev[:n-1])==len(S)-1:
                if not any(choices(h,S,ev,w,v)):ok=False;break
        assert ans==ok
    return ans

def nullity(n,ev,ids):
    d=list(range(n));loss=0
    def root(i):
        while d[i]!=i:i=d[i]
        return i
    for i in ids:
        a,b=map(root,ev[i])
        if a==b:loss+=1
        else:d[a]=b
    return loss

def route(n,ev,w,x,v,rng,c,initial_root=None,samples=None):
    # Store each scaled coordinate relative to its original lower bound.
    k=n-1; m=len(ev); H=range(k); E=range(k,m); M=1<<(n+1)
    h=graph(n,ev,H)
    lo=[-(1<<i) if i<k else 0 for i in range(m)]
    hi=[w[i]*M-lo[i] for i in range(m)]
    y=[a*M for a in x];root=rng.randrange(n) if initial_root is None else initial_root
    lock={};hit={i for i in H if x[i] in (0,w[i])};steps=0
    def bal(z):
        d=[0]*n
        for (a,b),t in zip(ev,z):d[a]+=t;d[b]-=t
        return d
    assert bal(x)==bal(v)
    if hit:
        g0=graph(n,ev,[i for i in range(m) if 0<x[i]<w[i]])
        p0=reach(root,g0)
        assert len(p0)==n
        for i in hit:y[i]=lo[i] if x[i]==0 else hi[i]
        d=[a-b*M for a,b in zip(bal(y),bal(x))]
        for u in reversed(list(p0)[1:]):
            a,i,s=p0[u]
            y[i]+=s*d[u];d[a]+=d[u]
        assert bal(y)==[a*M for a in bal(x)]
    def incoming(X):
        return sum(hi[i]-y[i] for i in E if ev[i][0] not in X and ev[i][1] in X)
    def release():
        for e,(s,X) in list(lock.items()):
            dist=y[e]-lo[e] if s==1 else hi[e]-y[e]
            if incoming(X)<dist:
                del lock[e];c['unlock']+=1
                if incoming(X)>0:c['early']+=1
    def projection():
        z=[(a+M//2)//M for a in y]
        assert all(0<=a<=b for a,b in zip(z,w)) and bal(z)==bal(x)
        assert not nullity(n,ev,[i for i in range(m) if 0<z[i]<w[i]])
        return z
    mixed=0
    for e in H:
        if e in hit:continue
        X=set(reach(ev[e][0],h,e))
        mixed+=len({a in X for a,b in ev[k:] if (a in X)!=(b in X)})==2
    z=x
    while any(y[i]<hi[i] for i in E):
        T=[i for i in range(m) if lo[i]<y[i]<hi[i]]
        g=graph(n,ev,T);p=reach(root,g)
        assert len(T)==k and len(p)==n and lock.keys()<=set(T)
        for i in T:
            if i in E or i in lock:
                s=lock[i][0] if i in lock else 1
                a,b=ev[i][::s]
                assert p[a]==(b,i,-s)
        S=set(reach(root,graph(n,ev,[i for i in T if i<k and i not in lock])))
        options=[i for i in E if ev[i][0] in S and y[i]<hi[i]]
        if options:
            e=rng.choice(options);s=1;a,b=ev[e];assert y[e]==0
        else:
            a,b,e,s,X=rng.choice(list(choices(h,S,ev,w,v)))
            assert y[e]==(lo[e] if s==1 else hi[e])
            assert incoming(set(range(n))-X)<hi[e]-lo[e]
            assert e in hit and e not in lock
            lock[e]=(s,X)
            c['maxlock']=max(c['maxlock'],len(lock))
            c['lock']+=1
        par=reach(a,g);cycle=[(e,s)]
        while b!=a:
            b,i,sign=par[b];cycle.append((i,-sign))
        assert any(i>=k for i,s in cycle)
        assert all(s==1 for i,s in cycle if i in E)
        assert all(s==lock[i][0] for i,s in cycle if i in lock)
        L=sorted((hi[i]-y[i] if s==1 else y[i]-lo[i],i,s) for i,s in cycle)
        dt,i,s=L[0];assert 0<dt<L[1][0]
        root=ev[i][::s][0]
        if i<k:
            assert i not in hit and i not in lock
            hit.add(i)
        for j,d in cycle:y[j]+=dt*d
        release()
        z2=projection()
        if samples is not None and sum(0<a<b for a,b in zip(z2,w))==k and any(0<z2[i]<w[i] for i in E):
            keep=[i for i in range(m) if i<k or z2[i]!=w[i]]
            samples.append((n,*[[a[i] for i in keep] for a in (ev,w,z2,v)],root))
        assert all(z2[j]>=z[j] for j in E)
        if z!=z2:
            assert nullity(n,ev,[j for j in range(m) if 0<z[j]+z2[j]<2*w[j]])==1
            c['edges']+=1
        else:c['collapsed']+=1
        z=z2;steps+=1
        assert steps<=m-k+mixed
    assert z==v and not lock and all(a*M==b for a,b in zip(v,y))
    c['eq']+=int(steps==m-k+mixed);c['pivots']+=steps;c['runs']+=1

def case(n,rng,mode):
    H=[(rng.randrange(i) if mode!=0 else 0,i) for i in range(1,n)]
    adjacent={tuple(sorted(ab)) for ab in H}
    # Independent widths on non-neighbor arcs, balance by transfers along H.
    E=[];U=[];inbound=0
    for a in range(n):
        for b in range(a+1,n):
            if (a,b) not in adjacent:
                val=rng.randint(1,4)
                E.extend([(a,b),(b,a)]);U.extend([val,val])
                inbound+=val
    ev=H+E;w=[0]*(n-1)+U
    h=graph(n,ev,range(n-1))
    x=[];v=[]
    for e,(a,b) in enumerate(H):
        X=set(reach(b,h,e));Y=set(range(n))-X
        def cap(B,u):
            return max(1,sum(t for (l,j),t in zip(E,U)
                             if l not in B and l!=u and j in B and (min(l,j),max(l,j)) not in adjacent))
        l,r=cap(Y,b),cap(X,a)
        x0=rng.randrange(1,l+r);x.append(x0);v.append(l);w[e]=l+r
        wide=3*(l+r)+rng.randrange(1,10)
        E.extend([(a,b),(b,a)]);U.extend([wide,wide+l-x0])
    return H+E,w[:n-1]+U,x+[0]*len(E),v+U

if __name__=='__main__':
    rng=Random(110527);c=Counter()
    for n in range(3,10):
        for i in range(30):
            ev,w,x,v=case(n,rng,i%2)
            assert certify(n,ev,w,v,True)
            c['good']+=1
            alt=w[:]
            for j in range(n-1,len(alt)):alt[j]*=rng.randint(1,5)
            c['bad']+=int(not certify(n,ev,alt,v,True))
            for rep in range(3):route(n,ev,w,x,v,rng,c)
    print(dict(c))
