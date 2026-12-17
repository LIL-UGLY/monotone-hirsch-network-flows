from mask import *
rng=Random(663138)
c=Counter()
for rep in range(3000):
    n=rng.randint(4,10);k=n-1
    H=[(rng.randrange(i),i) for i in range(1,n)]
    h=graph(n,H,range(k))
    E=[tuple(rng.sample(range(n),2)) for _ in range(rng.randint(k,4*k))]
    U=[rng.randint(1,20) for _ in E]
    w=[];x=[];v=[]
    for e,(a,b) in enumerate(H):
        X=set(reach(b,h,e));delta=sum(t*((l in X)-(j in X)) for (l,j),t in zip(E,U))
        v0=max(0,delta)+rng.randint(1,12)
        w0=max(0,-delta)+rng.randint(1,12)+v0
        w.append(w0);x.append(v0-delta);v.append(v0)
    ev=H+E
    if not certify(n,ev,w+U,v+U):continue
    prev=c['maxlock']
    route(n,ev,w+U,x+[0]*len(E),v+U,rng,c)
    if prev<c['maxlock'] and c['maxlock']>1:print('depth',c['maxlock'],rep,n,ev,w+U,x,v)
print(dict(c))
