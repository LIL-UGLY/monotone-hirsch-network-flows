"""Prescribed monotone path as a list of sparse table updates.
Four rows, at most one column of union degree 3 or 4, or any three-row table.
Integers or Fraction. Columns are tuples. Select rows=3 for three rows.
"""
from collections import Counter,deque
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
import gzip

PAIRS=list(combinations(range(4),2))
BASE=PAIRS+[(i,4) for i in range(4)]
ZERO=(0,0)


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def plus(x,y,s=1):
    return x[0]+s*y[0],x[1]+s*y[1]


def path(E,T,a,b):
    todo=[(a,[],{a})]
    while todo:
        u,p,seen=todo.pop()
        if u==b:return p
        for i in T:
            v,w=E[i]
            if v==u and w not in seen:todo.append((w,p+[(i,1)],seen|{w}))
            if w==u and v not in seen:todo.append((v,p+[(i,-1)],seen|{v}))
    return None


def lift(E,U,z,C,W,stats,N=5):
    """An oriented pair has at most one representative on each bound side."""
    must=[]
    rep={}
    offsets=[]
    rhs=[0]*N
    for i,((a,b),v,u,w) in enumerate(zip(E,z,U,W)):
        sign=int(v==u)-int(v==0)
        if not sign:
            must.append(i)
        else:
            key=(a,b,sign)
            if key not in rep or (C is not None and sign*(C[i]-C[rep[key]])<0):
                rep[key]=i
        offsets.append(sign*w)
        rhs[a]-=sign*w
        rhs[b]+=sign*w
    stats['truncated']+=len(E)-len(must)-len(rep)
    assert len(must)<=N-1
    for R in combinations(rep.values(),N-1-len(must)):
        stats['guesses']+=1
        T=set(R)|set(must)
        parent={0:None}
        order=[0]
        pot=[0]*N
        for a in order:
            for i in T:
                u,v=E[i]
                if a not in (u,v):continue
                b=u+v-a
                if b in parent:continue
                s=1 if u==a else -1
                parent[b]=(a,i,s)
                if C is not None:pot[b]=pot[a]-s*C[i]
                order.append(b)
        if len(order)<N:continue
        h=rhs.copy()
        correction={}
        for b in reversed(order[1:]):
            a,i,s=parent[b]
            correction[i]=-s*h[b]
            h[a]+=h[b]
        assert h[0]==0
        if any(not correction[i] or (correction[i]>0)==(offsets[i]>0) for i in R):continue
        if C is not None and any(s*(C[i]-pot[a]+pot[b])<0
                                  for (a,b,s),i in rep.items()):
            stats['rejected']+=1
            continue
        result=[(v,off+correction.get(i,0)+w)
                for i,(v,off,w) in enumerate(zip(z,offsets,W))]
        assert {i for i,q in enumerate(result) if ZERO<q<(U[i],2*W[i])}==T
        return result,T
    raise ValueError('endpoint lift failed: check vertex and optimality assumptions')


@lru_cache(None)
def read_table():
    data={}
    with gzip.open(Path(__file__).with_name('one_star.tbl.gz'),'rt') as f:
        for line in f:
            a,t,p,h=line.split()
            data.setdefault(int(a),{})[int(t),int(p)]=h
    return data


def canonical(E,A):
    data=read_table()
    for r in permutations(range(4)):
        p=r+(4,)
        lab=[BASE.index(tuple(sorted((p[i],p[j])))) for i,j in BASE]
        key=sum(1<<lab[BASE.index(E[i])] for i in A)
        if key in data:
            return data[key],lab,[1 if p[i]<p[j] else -1 for i,j in BASE]
    raise AssertionError('target type missing')


@lru_cache(None)
def three_data():
    import json
    data={}
    with gzip.open(Path(__file__).with_name('three_heights.jsonl.gz'),'rt') as f:
        for line in f:
            s,a,_,values=json.loads(line)
            if a&7==0:
                data[s,a]={(t,d,e,f):h for t,d,e,f,_,_,_,h in values}
    return data


def three_energy(base,A,E,T,Y,queue,stars):
    # Virtual two-arm restoration only in the constant-size table lookup.
    pair=list(combinations(range(3),2))
    current=stars
    target=[]
    for i in A:
        a,b=E[i]
        if b>=3:target.append((a,b,i,0))
        else:
            target.extend([(a,3+current,i,1),(b,3+current,i,-1)])
            current+=1
    assert 1<=current<=4
    data=three_data()
    for r in permutations(range(3)):
        for col in permutations(range(current)):
            def label(a,b):return 3+3*col[b-3]+r[a]
            key=sum(1<<label(a,b) for a,b,i,u in target)
            if (current,key) in data:
                H=data[current,key]
                def height():
                    t=0
                    for a,b,i,u in target:
                        if i in T or (u==1 and Y[i]!=ZERO) or (u==-1 and Y[i]==ZERO):
                            t|=1<<label(a,b)
                    D=[0]*3
                    for (e,s),q in queue.items():
                        if not q:continue
                        a,b=base[e]
                        if b<3:
                            j=pair.index(tuple(sorted((r[a],r[b]))))
                            D[j]=s if r[a]>r[b] else -s
                        else:j=label(a,b)
                        if q[0] in T:t|=1<<j
                    return H[t,*D]
                return height
    raise AssertionError('three-row target type missing')


def sparse(x,v,c,stats=None,rows=4):
    if not __debug__:raise RuntimeError('enable assertions')
    if stats is None:stats=Counter()
    x,v,c=[tuple(map(tuple,z)) for z in (x,v,c)]
    assert rows in (3,4)
    assert len(x)==len(v)==len(c) and all(len(col)==rows for col in x+v+c)
    assert all(q>=0 for col in x+v for q in col)
    assert list(map(sum,x))==list(map(sum,v)) and list(map(sum,zip(*x)))==list(map(sum,zip(*v)))
    if x==v:return []
    E=[];U=[];X=[];V=[];C=[];ref=[]
    def add(e,u,f,g,w,index):
        E.append(e);U.append(u);X.append(f);V.append(g);C.append(w);ref.append(index)
    stars=0
    for j,(src,dst,cost) in enumerate(zip(x,v,c)):
        S=[i for i in range(rows) if src[i] or dst[i]]
        if len(S)==2:
            a,b=S
            add((a,b),sum(src),src[a],dst[a],cost[a]-cost[b],(j,a,b))
        if len(S)>2:
            stars+=1
            for a in S:add((a,rows+stars-1),sum(src)+1,src[a],dst[a],cost[a],(j,a,None))
    if stars>(1 if rows==4 else 4):raise ValueError('too many high-degree columns')
    pairs=list(combinations(range(rows),2))
    N=5 if rows==4 else rows+stars
    base=pairs+[(i,j) for j in range(rows,N) for i in range(rows)]
    used=set(E)
    repeated=sum(n>1 for e,n in Counter(E).items() if e in pairs)
    for j in range(1,N):
        if path(list(used),range(len(used)),0,j) is None:
            add((0,j),2,1,1,0,None)
            used.add((0,j))
    d=len(E)-N+1
    W=[];w=1
    for _ in E:W.append(w);w+=w
    Y,T=lift(E,U,X,None,W,stats,N)
    Z,A=lift(E,U,V,C,W,stats,N)
    cap=[(u,2*w) for u,w in zip(U,W)]
    expose=[int(q==u)-int(q==ZERO) for q,u in zip(Z,cap)]
    queue={(j,s):deque() for j in range(len(base)) for s in (-1,1)}
    key=[None]*len(E)
    pending=0
    for i,(e,y,z) in enumerate(zip(E,Y,Z)):
        if i in A or y==z:continue
        key[i]=(base.index(e),expose[i])
        Q=queue[key[i]]
        if i in T:Q.appendleft(i)
        else:Q.append(i)
        pending+=1
    assert pending<=d
    out=[]
    def improving(p):
        return tuple(sum(cost[i]*s for i,s in p) for cost in (C,expose))>(0,0)
    def step(p,trial=False):
        nonlocal pending
        stats['trials' if trial else 'lifted']+=1
        dist=min(sub(cap[i],Y[i]) if s>0 else Y[i] for i,s in p)
        assert dist>ZERO and improving(p)
        before=T.copy()
        saved=[(i,Y[i]) for i,s in p]
        done=[]
        for i,s in p:
            if i not in A:assert queue[key[i]][0]==i
            Y[i]=plus(Y[i],dist,s)
            if ZERO<Y[i]<cap[i]:T.add(i)
            else:T.discard(i)
            if i not in A and Y[i]==Z[i]:
                assert queue[key[i]][0]==i
                queue[key[i]].popleft()
                done.append(i)
                pending-=1
        assert len(T)==N-1 and len(done)<=1
        if trial:
            h=energy()
            T.clear();T.update(before)
            for i,val in saved:Y[i]=val
            for i in done:
                queue[key[i]].appendleft(i)
                pending+=1
            return h
        if not dist[0]:
            stats['collapsed']+=1
            return
        change=[]
        for i,s in p:
            assert ref[i] is not None
            j,a,b=ref[i]
            change.append((j,a,s))
            if b is not None:change.append((j,b,-s))
        out.append((dist[0],tuple(change)))
    for j,(a,b) in enumerate(pairs):
        L,R=queue[j,1],queue[j,-1]
        while L and R:
            i,k=L[0],R[0]
            if i in T or k in T:
                step([(i,1),(k,-1)])
            else:
                ext=path(E,T,b,a)
                p=[(i,1)]+ext
                if not improving(p):p=[(k,-1)]+[(l,-s) for l,s in ext]
                step(p)
    if rows==4:H,lab,sg=canonical(E,A)
    else:three=three_energy(base,A,E,T,Y,queue,stars)
    def energy():
        if not pending:return 0
        if rows==3:return pending+three()
        t=p0=0
        code=364
        for i in A:
            e=BASE.index(E[i])
            j=lab[e]+(10 if e<6 else 0)
            if i in T:t|=1<<j
            elif e<6 and (Y[i]>Z[i])==(sg[e]>0):p0|=1<<j
        for (e,s),q in queue.items():
            if not q:continue
            if q[0] in T:t|=1<<lab[e]
            if e<6:code-=s*sg[e]*3**lab[e]
        return pending+int(H[t,p0][code])
    while pending:
        old=energy()
        for i in list(A)+[q[0] for q in queue.values() if q]:
            if i in T:continue
            a,b=E[i]
            sign=1 if Y[i]==ZERO else -1
            p=[(i,sign)]+[(k,s*sign) for k,s in path(E,T,b,a)]
            if improving(p) and step(p,True)<old:
                step(p)
                break
        else:raise AssertionError('missing certified pivot')
    assert Y==Z
    assert len(out)<=d+repeated+(min(3,max(0,d-1)) if rows==4 else 2)
    return out


def tables(x,steps):
    y=list(map(list,x))
    yield tuple(map(tuple,y))
    for amount,change in steps:
        for j,i,s in change:y[j][i]+=amount*s
        yield tuple(map(tuple,y))
