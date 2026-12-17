"""Replay the paired construction including physical prefix cuts."""
from check import adj,paths,dim,tree_data
from random import Random
from itertools import combinations
from collections import Counter

def run(grouped=False):
    gen=Random(19)
    totals=Counter()
    for r in range(2,14):
        for rep in range(24):
            H=[(i,gen.randrange(i)) for i in range(1,r)]
            h=r-1
            lo=[-gen.randint(1,7) for i in H]
            hi=[gen.randint(1,7) for i in H]
            E=[]
            U=[]
            pairs=[]
            for i,j in combinations(range(r),2):
                if rep%3 and gen.randrange(3)==0:
                    continue
                width=gen.randint(1,18)
                for u,v in ((i,j),(j,i)):
                    cuts=[0]+sorted(gen.sample(range(1,width),gen.randrange(min(width,4))))+[width]
                    group=[]
                    for s,t in zip(cuts,cuts[1:]):
                        group.append(h+len(E))
                        E.append((u,v))
                        U.append(t-s)
                    if (i,j)==(u,v):
                        first=group
                pairs.append((i,j,width,first,group))
            A=H+E
            L=lo+[0]*len(E)
            R=hi+U
            vals=[0]*len(A)
            a=adj(r,H,range(h))
            compensators=[paths(a,j)[i] for i,j in E]
            steps=0
            def move(length,*groups):
                nonlocal steps
                while length:
                    ind=[next(k for k in g if vals[k]<R[k]) for g in groups]
                    delta=min([length]+[R[k]-vals[k] for k in ind])
                    assert delta>0
                    z=vals[:]
                    for k in ind:
                        vals[k]+=delta
                        for b,d in compensators[k-h]:
                            vals[b]+=delta*d
                    assert all(l<=f<=b for l,f,b in zip(L,vals,R))
                    assert dim(r,A,L,R,vals,vals)==0 and dim(r,A,L,R,z,vals)==1
                    balance=[0]*r
                    for w,(i,j) in zip(vals,A):
                        balance[i]+=w
                        balance[j]-=w
                    assert not any(balance)
                    steps+=1
                    length-=delta
            def split(tree,items):
                if not items:
                    return
                k,b=min((min(-lo[e],hi[e]),e) for e in tree)
                left=set(paths(adj(r,H,tree-{b}),H[b][0]))
                rest=[[],[]]
                long=[]
                for i,j,w,f,g in items:
                    if (i in left)==(j in left):
                        rest[int(i in left)].append((i,j,w,f,g))
                        continue
                    if (i in left)!=(-lo[b]==k):
                        f,g=g,f
                    if w<=k:
                        move(w,f)
                        move(w,g)
                    else:
                        long.append((w,f,g))
                if long:
                    move(k,long[0][1])
                    for pos,(w,f,g) in enumerate(long):
                        assert vals[b] in (lo[b],hi[b])
                        move(w-k,f,g)
                        if pos+1<len(long):
                            move(k,g,long[pos+1][1])
                            totals['handoffs']+=1
                        else:
                            move(k,g)
                assert not any(vals[:h])
                for side in (0,1):
                    split({t for t in tree-{b} if (H[t][0] in left)==side},rest[side])
            if grouped:
                # Select a smallest compatible set by enumeration on these small trees.
                jobs=[]
                for i,j,w,f,g in pairs:
                    path=compensators[f[0]-h]
                    k=min(min(-lo[e],hi[e]) for e,d in path)
                    if w<=k:
                        move(w,f)
                        move(w,g)
                        continue
                    options={e:d for e,d in path if min(-lo[e],hi[e])==k}
                    totals['multiple']+=int(len(options)>1)
                    jobs.append((w,f,g,options))
                chosen=next(c for n in range(h+1) for c in combinations(range(h),n)
                            if all(any(e in opt for e in c) for _,_,_,opt in jobs))
                batches={e:[] for e in chosen}
                for w,f,g,opt in jobs:
                    b=next(e for e in reversed(chosen) if e in opt)
                    if (opt[b]<0)!=(-lo[b]<=hi[b]):
                        f,g=g,f
                    batches[b].append((w,f,g))
                for b,group in batches.items():
                    assert group
                    k=min(-lo[b],hi[b])
                    move(k,group[0][1])
                    for pos,(w,f,g) in enumerate(group):
                        assert vals[b] in (lo[b],hi[b])
                        move(w-k,f,g)
                        if pos+1<len(group):
                            move(k,g,group[pos+1][1])
                            totals['handoffs']+=1
                        else:
                            move(k,g)
                    assert not any(vals[:h])
                assert steps<=len(E)+len(chosen)
                totals.update(groups=len(chosen),tight_groups=int(steps==len(E)+len(chosen)))
            else:
                split(set(range(h)),pairs)
            _,q=tree_data(H,E,U)
            assert vals[h:]==U and steps<=len(E)+q
            totals.update(cases=1,edges=steps,tight=int(steps==len(E)+q),
                          physical=len(E),prefixes=len(E)-2*len(pairs))
    print('paired',dict(totals))
if __name__=='__main__':
    run()

