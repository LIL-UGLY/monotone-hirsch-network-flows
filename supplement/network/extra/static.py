"""Static pruning of zero lower bounds in the contracted tangent graph at v.
Exact cross-check against the faces of the cycle cone, no LP or project imports.
"""
from collections import Counter
from itertools import permutations

def cycles(n,arcs):
    out=[[] for _ in range(n)]
    for j,(u,v) in enumerate(arcs):out[u].append((v,1<<j))
    def visit(src,u,seen,C):
        for v,b in out[u]:
            if v==src:yield C|b
            elif v>src and v not in seen:yield from visit(src,v,seen|{v},C|b)
    for i in range(n):yield from visit(i,i,{i},0)

def test(n,arcs,st):
    cs=list(cycles(n,arcs))
    count=0
    for subset in range(1,1<<len(arcs)):
        E=[i for i in range(len(arcs)) if subset>>i&1]
        C=[c for c in cs if (c&subset)==c]
        where={i:frozenset(j for j,c in enumerate(C) if c>>i&1) for i in E}
        if not all(where.values()):continue
        count+=1
        reps={i for i in E if not any(where[j]<where[i] or (where[j]==where[i] and j>i) for j in E)}
        st['repeated_nonfacet_graphs']+=int(any(where[i]==where[j] and i!=j and
            any(where[k]<where[i] for k in E) for i in E for j in E))
        for mode in range(2):
            x={i:sum(1 if mode==0 else 1<<j for j in where[i]) for i in E}
            order=sorted(E,key=lambda i:(-x[i],i))
            def bypass(e,F):
                src,dst=arcs[e]
                reached={src}
                for _ in range(n-1):
                    for j in E:
                        if j!=e:
                            u,v=arcs[j]
                            if u in reached:reached.add(v)
                            if j in F and v in reached:reached.add(u)
                if dst in reached:return True
                assert [i for i in E if arcs[i][0] in reached and arcs[i][1] not in reached]==[e]
                incoming=[i for i in E if arcs[i][1] in reached and arcs[i][0] not in reached]
                assert incoming and not F.intersection(incoming)
                assert sum(x[i] for i in incoming)==x[e]
                return False
            sequential=set()
            for t,e in enumerate(order):
                static=set(order[:t])
                ties={i for i in static if x[i]==x[e]}
                for F in (static,ties,sequential):
                    assert bypass(e,F)==(e in reps)
                if e not in reps:sequential.add(e)
            st.update(runs=1,bounds=len(E),retained=len(reps),dropped=len(E)-len(reps))
    print('nodes',n,'ambient arcs',len(arcs),'positive-support graphs',count,flush=True)

if __name__=='__main__':
    assert __debug__
    st=Counter()
    for n in (2,3,4):test(n,list(permutations(range(n),2)),st)
    test(3,list(permutations(range(3),2))+[(0,1),(1,2),(2,0),(0,0),(2,2)],st)
    # The middle two coordinates are equal sums of two branch flows.
    test(5,[(0,1),(1,2),(2,3),(3,0),(2,4),(4,0)],st)
    assert st['repeated_nonfacet_graphs']
    print(dict(st))
    print('PASS')
