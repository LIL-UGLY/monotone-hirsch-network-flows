"""Exact prefix search. Leaf arrays use slots 1..n; zero is the star centre."""
from collections import deque,Counter

def cases(k=2,bridge=7):
    g=8 if bridge else 1
    E=[];W=[0];d=[0]
    for h in range(k):
        a=3*h+1;b=a+1;c=b+1
        E.extend([(b,c,21*g),(c,b,42*g),(a,b,21*g),(b,a,21*g)])
        W.extend(g*x for x in [21,49,42]);d.extend(g*x for x in [15,8,36])
    if bridge:
        E.extend([(1,4,bridge),(4,1,bridge)])
    return E,W,d

def leaf(E,d,z):
    y=d.copy()
    for (a,b,_),q in zip(E,z):y[a]-=q;y[b]+=q
    return y

def forms(E,W,d):
    R=[(b,a,u) for a,b,u in E]
    c=leaf(E,d,[u for a,b,u in E])
    assert all(0<c[i]<W[i] for i in range(1,len(W)))
    return [(E,d),(R,[w-x for w,x in zip(W,d)]),(R,c),(E,[w-x for w,x in zip(W,c)])]

def directed_cycle(E,z):
    # In these inputs the underlying simple graph is a forest.
    alive={(a,b) for (a,b,u),x in zip(E,z) if x<u}
    return any((b,a) in alive for a,b in alive)

def outgoing(E,W,d,z):
    n=len(W);y=leaf(E,d,z)
    assert all(0<=w<=u for w,u in zip(y,W))
    tag=[0 if 0<u<w else i for i,(u,w) in enumerate(zip(y,W))]
    nxt={}
    for i,(a,b,u) in enumerate(E):
        if 0<z[i]<u:
            assert tag[a] not in nxt
            nxt[tag[a]]=i
    roots=set(tag)-nxt.keys()
    assert len(roots)==1
    root=next(iter(roots))
    for a in nxt:
        seen=set()
        while a!=root:
            assert a not in seen
            seen.add(a);a=tag[E[nxt[a]][1]]
    ans=[]
    for i,(a,b,u) in enumerate(E):
        if z[i] or tag[a]!=root:continue
        P=[i];h=tag[b]
        while h!=root:
            P.append(nxt[h]);h=tag[E[nxt[h]][1]]
        limits=[E[j][2]-z[j] for j in P]
        for j,k in zip(P,P[1:]+P[:1]):
            v=E[j][1];w=E[k][0]
            if v!=w:
                assert tag[v]==tag[w]==0
                limits.extend((W[v]-y[v],y[w]))
        delta=min(limits)
        assert delta>0 and limits.count(delta)==1
        q=list(z)
        for j in P:q[j]+=delta
        ans.append((i,tuple(q)))
    return ans,0 in nxt

def enumerate_all(E,W,d):
    start=(0,)*len(E)
    Q=deque([start]);ids={start:0};cnt=Counter()
    while Q:
        z=Q.popleft()
        ans,locked=outgoing(E,W,d,z)
        dag=not directed_cycle(E,z)
        if dag:
            cnt['goals']+=1
            cnt['free']+=int(not locked)
        elif not ans:cnt['dead']+=1
        cnt['edges']+=len(ans)
        for i,q in ans:
            if q not in ids:ids[q]=len(ids);Q.append(q)
    stat=(len(ids),cnt['edges'],cnt['goals'],cnt['free'],cnt['dead'])
    return stat
