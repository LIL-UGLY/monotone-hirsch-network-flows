"""Independent finite check for E5655394. Python -B prune.py
Integer balances; vertices and all cycle rays are enumerated before the proof algorithm.
"""
from random import Random
from collections import Counter
from fractions import Fraction
from itertools import combinations
from jump import solve,path_data
from pathlib import Path
import sys
from solver import solve as original
stats=Counter()
def rank(rows):
    B={}
    for row in rows:
        a=list(map(Fraction,row))
        for j in range(len(a)):
            h=a[j]
            if not h:continue
            if j in B:a=[z-h*w for z,w in zip(a,B[j])]
            else:
                B[j]=[z/h for z in a];break
    return len(B)
def bal(n,E,x):
    b=[0]*n
    for (i,j),z in zip(E,x):b[i]+=z;b[j]-=z
    return b

def trial(n,E,b,free,rng,example=False):
    m=len(E);I=set(range(m));D=m-n+1
    trees=[]
    for inds in combinations(sorted(I-free),n-1-len(free)):
        T=set(inds)|free
        if rank([[int(i==a)-int(i==c) for a,c in (E[e] for e in T)] for i in range(n)])==n-1:
            trees.append(T)
    if not trees:return
    def flows(B,T,lo):
        order,P=path_data(n,E,T,0);out=lo[:]
        rhs=[z-w for z,w in zip(B,bal(n,E,out))]
        for i in order[:0:-1]:
            j,e,s=P[i];out[e]+=s*rhs[i];rhs[j]+=rhs[i]
        assert rhs[0]==0
        return tuple(out)
    def pts(B,lo,F):
        res=set()
        for T in trees:
            if not F<=T:continue
            y=flows(B,T,lo)
            if all(y[e]>=lo[e] for e in I-F):res.add(y)
        return res
    V=sorted(pts(b,[0]*m,free))
    pairs=[(x,v) for x in V for v in V if x!=v and all(x[i] or v[i] for i in I-free)]
    if not pairs:return
    if example:
        x=(1,0,0,1,1,1);v=(0,1,1,0,1,1);assert (x,v) in pairs
    else:x,v=rng.choice(pairs)
    # Every simple signed cycle is a fundamental direction of some tree;
    # rays also arise by taking every nonbasic feasible release. For the
    # independent test enumerate supports of elementary cycles, even with free arcs.
    rays=set()
    for i in I-free:
        u,vv=E[i]
        def rec(j,S,d):
            if j==u:rays.add(tuple(d.get(q,0) for q in range(m)));return
            for e,(a,c) in enumerate(E):
                if e in d:continue
                if a==j and c not in S:rec(c,S|{c},{**d,e:1})
                if e in free and c==j and a not in S:rec(a,S|{a},{**d,e:-1})
        rec(vv,{vv},{i:1})
    def dim(points,R):
        return rank([tuple(t-q for t,q in zip(y,points[0])) for y in points[1:]]+list(R)) if points else -1
    assert dim(V,rays)==D
    facets={}
    for i in I-free:
        L=tuple(z for z in V if not z[i]);R=tuple(sorted(z for z in rays if not z[i]))
        if dim(L,R)==D-1:facets.setdefault((L,R),set()).add(i)
    count=len(facets)
    F=set(free)
    def residual():
        for e,(i,j) in enumerate(E):
            yield i,j,e,1
            if v[e] or e in F:yield j,i,e,-1
    ids=list(I-F);rng.shuffle(ids)
    for e in ids:
        if v[e]:continue
        S={E[e][0]}
        for _ in range(n):
            for i,j,h,s in residual():
                if e!=h and i in S:S.add(j)
        if E[e][1] not in S:F.add(e)
    assert pts(b,[0]*m,F)==set(V)
    assert all(sum(v[e]==0 for e in S-F)==1 for S in facets.values() if not v[next(iter(S))])
    assert all(v[e] or any(e in S for S in facets.values()) for e in I-F)
    price=[rng.randint(-5,5) for _ in range(n)]
    c=[price[j]-price[i]-(0 if v[e] or e in F else rng.randrange(3)) for e,(i,j) in enumerate(E)]
    pi=[None]*n;pi[rng.randrange(n)]=0
    for _ in range(n-1):
        for i,j,e,s in residual():
            if pi[i]!=None and (pi[j]==None or pi[j]<pi[i]+s*c[e]):pi[j]=pi[i]+s*c[e]
    red=[c[e]+pi[i]-pi[j] for e,(i,j) in enumerate(E)]
    assert max(red)<=0
    def complete(start,seq):
        T=set(start);labels=list(range(n))
        for e in list(T)+list(seq):
            i,j=E[e];a,b=labels[i],labels[j]
            if a!=b:T.add(e);labels=[a if z==b else z for z in labels]
        assert len(T)==n-1
        return T
    A=complete(F|{i for i in I if v[i]},[i for i in I if not red[i]])
    assert all(red[i]==0 for i in A)
    ids=list(I-F);rng.shuffle(ids)
    ids.sort(key=lambda i:(2,x[i]+v[i]) if v[i] else (int(i in A),0),reverse=True)
    T=complete(F|{i for i in I if x[i]},ids)
    W=[0]*m
    for j,i in enumerate(reversed(ids)):W[i]=1<<j
    den=4*(1<<m)
    lo=[-s for s in W];B=[s*den for s in b]
    P=pts(B,lo,F)
    xx=flows(B,T,lo);yy=flows(B,A,lo)
    assert xx in P and yy in P
    assert all(sum(z[e]>lo[e] for e in I-F)+len(F)==n-1 for z in P)
    reached={i for i in I-F if any(z[i]==lo[i] for z in P)}
    reps={min(S-F,key=lambda i:W[i]) for S in facets.values()}
    assert reached<=reps and len(reps)==count
    assert all(sum(c[i]*(z[i]-yy[i]) for i in I)<=0 for z in P)
    g=[0 if e in A else (m+1)*red[e]-1 for e in range(m)]
    out=solve(n,E,[z+s for z,s in zip(xx,W)],[z+s for z,s in zip(yy,W)],g,free=F)
    assert len(out)<=count-D
    cur=list(x)
    moves=original(n,E,x,v,c,free)
    assert len(moves)<=count-D
    for move in moves:
        before=cur[:]
        for i,s in move.items():cur[i]+=s
        assert tuple(cur) in V and cur!=before
        assert sum(c[i]*s for i,s in move.items())>=0
        support=free|{i for i in I if before[i] or cur[i]}
        co=rank([[int(i==a)-int(i==d) for a,d in (E[e] for e in support)] for i in range(n)])
        assert len(support)-co==1
    assert tuple(cur)==v
    stats['A_steps']+=len(moves)
    assert all(abs(z-q*den)<den//2 for X,Z in [(x,xx),(v,yy)] for q,z in zip(X,Z))
    if example:print('square',V,'facet arcs',reps,'ever tight',reached)
    stats.update(cases=1,unbounded=bool(rays),initial_free=bool(free),pruned=len(F-free),hidden=len(ids)-count,
                 v_degenerate=sum(v[i]!=0 for i in I-free)+len(free)<n-1,steps=len(out),
                 nonfacet_hidden=len((I-F)-set().union(*facets.values())),dup=any(len(S)>1 for S in facets.values()))
if __name__=='__main__':
    trial(5,[(0,2),(0,4),(1,2),(1,4),(2,3),(3,4)],[1,1,0,0,-2],set(),Random(3),True)
    for seed in range(2500):
        rng=Random(seed);n=rng.randint(3,6)
        E=[(i,rng.randrange(i)) for i in range(1,n)]
        for _ in range(rng.randint(1,n-1)):E.append(tuple(rng.sample(range(n),2)))
        F={i for i in range(n-1) if rng.randrange(7)==0}
        b=bal(n,E,[rng.randint(-1 if e in F else 0,3) for e in range(len(E))])
        try:trial(n,E,b,F,rng)
        except Exception:print('seed',seed,E,b,F);raise
    print(dict(stats),'PASS')

