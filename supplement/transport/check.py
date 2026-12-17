"""Transfer paths with exact integer arithmetic. Labels 0..r-1. No third party modules."""
from random import Random
from collections import Counter
from itertools import permutations

def adj(n, edges, which):
    a = [[] for _ in range(n)]
    for k in which:
        i,j = edges[k]
        a[i].append((j,k,1))
        a[j].append((i,k,-1))
    return a

def paths(a,s):
    p = {s:[]}
    q = [s]
    for i in q:
        for j,k,d in a[i]:
            if j not in p:
                p[j] = p[i]+[(k,d)]
                q.append(j)
    return p

def branches(n,H,S):
    a = adj(n,H,range(n-1))
    labels = {i:-1 for i in S}
    boundary = {}
    for u in S:
        for v,k,d in a[u]:
            if v in S:
                continue
            q=[v]
            boundary[v]=(k,d)
            labels[v]=v
            for i in q:
                for j,_,_ in a[i]:
                    if j not in labels:
                        labels[j]=v
                        q.append(j)
    assert len(labels)==n
    return labels,boundary

def priorities(H,E):
    n=len(H)+1
    keys=[[] for _ in E]
    a=adj(n,H,range(n-1))
    idx=paths(a,0)
    assert len(idx)==n
    options={}
    for u in range(n):
        lab,ports=branches(n,H,{u})
        out={v:set() for v in ports}
        for i,j in E:
            if -1 not in (lab[i],lab[j]) and lab[i]!=lab[j]:
                out[lab[i]].add(lab[j])
        reach={v:out[v]|{v} for v in ports}
        for w in ports:
            for v in ports:
                if w in reach[v]:
                    reach[v] |= reach[w]
        for v in ports:
            block={b for b in reach[v] if v in reach[b]}
            if len(block)==1:
                continue
            succ=out[v]&block
            exits=[(i,lab[j]) for i,j in E if lab[i]==v and lab[j]!=v]
            if len({i for i,j in exits})>1:
                if len({j for i,j in exits})!=1:
                    raise ValueError('multiple tails and targets')
            def forces(y,z):
                # Must a return path from z to v visit y?
                seen={z}
                todo=[z]
                for p in todo:
                    for w in out[p]-seen-{y}:
                        seen.add(w)
                        todo.append(w)
                return v not in seen
            seq=sorted(succ,key=lambda z:sum(forces(y,z) for y in succ-{z}))
            if not all(forces(y,z) for k,y in enumerate(seq) for z in seq[k+1:]):
                raise ValueError('incomparable successors')
            options[u,v]=seq
    for k,(i,j) in enumerate(E):
        q=[i]
        for h,d in paths(a,i)[j]:
            q.append(H[h][1 if d>0 else 0])
        for t,u in enumerate(q):
            nxt=q[t+1] if t+1<len(q) else -1
            seq=options.get((u,q[t-1]),[]) if t else []
            keys[k].append((seq.index(nxt) if nxt in seq else n,nxt))
    return keys

def tree_data(H,E,U):
    # Coordinates on H are changes from x.
    n=len(H)+1
    a=adj(n,H,range(n-1))
    change=[0]*(n-1)
    signs=[set() for _ in H]
    for (i,j),w in zip(E,U):
        for k,d in paths(a,j)[i]:
            signs[k].add(d)
            change[k]+=d*w
    return change,sum(len(s)==2 for s in signs)

def dim(n,A,L,R,z,w):
    # Dimension of the common face via cycle rank of nonfixed columns.
    p=list(range(n))
    def find(i):
        while p[i]!=i:
            i=p[i]
        return i
    ans=0
    for k,(i,j) in enumerate(A):
        if z[k]==w[k] and z[k] in (L[k],R[k]):
            continue
        i,j=find(i),find(j)
        if i==j:
            ans+=1
        else:
            p[i]=j
    return ans

def route(H,E,U,lo,hi,rng,root=None,start=None):
    h=len(H)
    n=h+1
    A=H+E
    D=len(E)
    L=lo+[0]*D
    R=hi+U
    keys=priorities(H,E)
    y,q=tree_data(H,E,U)
    assert len(U)==D and all(t>0 for t in U)
    assert all(l<min(0,t)<=max(0,t)<b for l,t,b in zip(lo,y,hi))
    # A signed sum of distinct shifts has magnitude less than scale/2.
    scale=1<<(n+1)
    l=[scale*v-(1<<i if i<h else 0) for i,v in enumerate(L)]
    b=[scale*v+(1<<i if i<h else 0) for i,v in enumerate(R)]
    f=[0]*len(A)
    T=set(range(h))
    if root is None:
        root=rng.randrange(n)
    if start is not None:
        # Initial ordinary coordinate supplied strictly inside its box.
        # All test starts use a single exchange across a mixed cut.
        oi,amt=start
        z=[0]*len(A)
        z[h+oi]=amt
        i,j=E[oi]
        assert root==j and 0<amt<U[oi]
        assert all((keys[oi],oi)<=(keys[k],k) for k,(s,_) in enumerate(E) if s==i)
        P=paths(adj(n,H,T),j)[i]
        for k,d in P:
            z[k]=amt*d
        hit,=[k for k,d in P if z[k] in (L[k],R[k])]
        assert {s for u,v in E for k,s in paths(adj(n,H,T),v)[u] if k==hit}=={-1,1}
        q-=1
        f[h+oi]=amt*scale+(1<<hit)
        for k,d in P:
            f[k]=f[h+oi]*d
        T.remove(hit)
        T.add(h+oi)
        assert all(l[k]<f[k]<b[k] for k in T)
    W=[[(z+scale//2)//scale for z in f]]
    hits=set()
    releases=0
    while f[h:]!=b[h:]:
        assert len(W)<=D+q
        a=adj(n,A,T)
        S=set(paths(adj(n,H,T.intersection(range(h))),root))
        root_paths=paths(a,root)
        assert len(root_paths)==n
        assert all(k<h or d<0 for P in root_paths.values() for k,d in P)
        opts=[k for k,(i,j) in enumerate(E) if i in S and f[h+k]<b[h+k]]
        if opts:
            tail=E[rng.choice(opts)][0]
            k=h+min((keys[t],t) for t in opts if E[t][0]==tail)[1]
            d=1
            assert f[k]==0
        else:
            lab,ports=branches(n,H,S)
            arcs={(lab[i],lab[j]) for k,(i,j) in enumerate(E)
                  if f[h+k]<b[h+k] and lab[i]!=lab[j]}
            src=sorted({i for i,j in arcs}-{j for i,j in arcs})
            assert src and -1 not in src
            k,d=ports[rng.choice(src)]
            assert (f[k]==l[k] if d==1 else f[k]==b[k])
            releases+=1
        u,v=A[k] if d>0 else A[k][::-1]
        assert k not in T and u in S
        cycle=[(k,d)]+paths(a,v)[u]
        assert any(i>=h for i,s in cycle)
        assert all(i<h or s==1 for i,s in cycle)
        steps=[(b[i]-f[i] if s>0 else f[i]-l[i]) for i,s in cycle]
        step=min(steps)
        assert step>0 and steps.count(step)==1
        block,sign=cycle[steps.index(step)]
        if block<h:
            assert block not in hits
            hits.add(block)
        root=A[block][0 if sign>0 else 1]
        for i,s in cycle:
            f[i]+=step*s
        T.add(k)
        T.remove(block)
        assert T=={i for i,z in enumerate(f) if l[i]<z<b[i]}
        w=[(z+scale//2)//scale for z in f]
        z=W[-1]
        delta=[0]*n
        for i,(s,t) in enumerate(A):
            delta[s]+=w[i]
            delta[t]-=w[i]
            assert L[i]<=w[i]<=R[i]
        assert not any(delta) and all(t<=u for t,u in zip(z[h:],w[h:]))
        assert dim(n,A,L,R,w,w)==0
        assert dim(n,A,L,R,z,w)==int(z!=w)
        W.append(w)
    assert W[-1]==y+U and len(hits)<=q and len(W)==D+1+len(hits)
    assert releases==len(hits)+int(start is not None)
    collapsed=sum(w==z for z,w in zip(W,W[1:]))
    return len(W)-1-collapsed,collapsed,releases,q

def run():
    rng=Random(17351)
    counts={}
    def test(name,H,E,U=None,slack=None,sharp=False):
        if U is None:
            U=[rng.randint(1,7) for e in E]
        y,q=tree_data(H,E,U)
        if slack is None:
            slack=[rng.randint(1,4) for k in H]
        lo=[min(t,0)-a for t,a in zip(y,slack)]
        hi=[max(t,0)+a for t,a in zip(y,slack)]
        length,collapsed,rel,q=route(H,E,U,lo,hi,rng)
        assert length<=len(E)+q
        if sharp:
            assert length==len(E)+len(H)
        counts.setdefault(name,Counter()).update(cases=1,edges=length,
             collapsed=collapsed,releases=rel,tight=int(length==len(E)+q))
    for r in range(2,17):
        star=[(0,i) for i in range(1,r)]
        ring=[(i,(i+1)%r) for i in range(r)]
        test('sharp',star,ring,[3**(r-1)]*r,[3**i for i in range(r-1)],True)
        for _ in range(5):
            test('dense',star,[(i,j) for i,j in permutations(range(r),2)
                               if i==0 or j==0 or i<j])
            if r>=3:
                test('star-cycles',star,star+[(j,i) for i,j in star]+
                     [(i,i%(r-1)+1) for i in range(1,r)]*2)
        if r>=4:
            for _ in range(10):
                H=[(i,i+1) for i in range(r-1)]
                E=H+[(j,i) for i,j in H]+[(i,i+2) for i in range(0,r-2,2)]
                E.extend([(i+2,i) for i in range(0,r-2,2)])
                test('path-cycles',H,E)
        for _ in range(35):
            H=[(i,rng.randrange(i)) for i in range(1,r)]
            a=adj(r,H,range(r-1))
            order=rng.sample(range(r-1),r-1)
            E=[]
            for i,j in permutations(range(r),2):
                P=[order[k] for k,d in paths(a,i)[j]]
                if P==sorted(P):
                    E.extend([(i,j)]*rng.randrange(3))
            test('random',H,E)
    for r in range(4,16):
        star=[(0,i) for i in range(1,r)]
        ring=[(i,i%(r-1)+1) for i in range(1,r)]
        shortcuts=[(1,i) for i in range(3,r)]
        for _ in range(12):
            test('shortcuts',star,star+ring+shortcuts+[(j,i) for i,j in star])
            # Long branches and a remote exit on every arm.
            H=star+[(i,i+r-1) for i in range(1,r)]
            E=[(i+r-1,j+r-1) for i,j in ring+shortcuts]
            test('remote',H,E+[(i+r-1,0) for i in range(1,r)])
            test('multi-tail',H,ring+[(i+r-1,j) for i,j in ring])
        H=[(i,i+1) for i in range(r-1)]
        E=[(0,r-1),(r-1,0)]
        # The local 2-cycles between branches are supported by remote tails.
        for i in range(r-1):
            U=[r+1,r+1]
            lo=[-r]*len(H)
            lo[i]=-1
            length,c,rel,q=route(H,E,U,lo,[2]*len(H),rng,r-1,(0,1))
            assert length<=len(E)+q and q==r-2
            counts.setdefault('different-start',Counter()).update(cases=1,edges=length,
                 collapsed=c,releases=rel,tight=int(length==len(E)+q))
    # All directed graphs on three leaves, retaining only the theorem class.
    H=[(0,i) for i in range(1,4)]
    A=list(permutations(range(1,4),2))
    excluded=0
    for mask in range(64):
        E=H+[(j,i) for i,j in H]+[e for i,e in enumerate(A) if mask>>i&1]
        try:
            priorities(H,E)
        except ValueError:
            excluded+=1
            continue
        for w in (1,2,4):
            test('small',H,E,[w]*len(E),[1]*3)
    assert excluded>0
    for name,c in counts.items():
        print(name,dict(c))
    print('excluded leaf graphs',excluded)
    print('total',dict(sum(counts.values(),Counter())))
if __name__=='__main__':
    run()

