"""Independent full transportation graph enumeration, integer pivots only."""
from itertools import permutations
from hashlib import sha256

def run(r,H,full,small=False):
    M=3**(r-1)
    cols=H+list(permutations(range(r),2))
    n=len(cols)
    x=[]; v=[]; obj=[]; outside=[]
    for j,(a,b) in enumerate(cols):
        for i in range(r):
            if i not in (a,b):outside.append(j*r+i)
            if small:
                assert H==[(t,t+1) for t in range(r-1)]
                if j<r-1:
                    size=r-b
                    shift=r*b*size
                    val=2*r**3
                    v.append({a:val-size,b:val+size}.get(i,0))
                    x.append(v[-1]+shift*((i==a)-(i==b)))
                else:
                    w=r*(1+int(b<a)+10*r*r*int(abs(a-b)==1))
                    x.append(w if i==a else 0)
                    v.append(w if i==b else 0)
            elif j<r-1:
                x.append(3**j if i in (a,b) else 0)
                v.append(x[-1])
            else:
                x.append(M if i==a else 0)
                v.append(M if i==b else 0)
            obj.append(-(r+1) if i not in (a,b) else int(j>=r-1 and i==b))
    assert all(sum(x[i::r])==sum(v[i::r]) for i in range(r))
    x,v=tuple(x),tuple(v)
    allowed=set(range(r*n))-(set() if full else set(outside))
    def score(w):
        return sum(a*b for a,b in zip(w,obj))
    def onface(w):
        return not any(w[i] for i in outside)
    def adjacent(w):
        tree=[[] for i in range(r+n)]
        count=0
        for k,t in enumerate(w):
            if t:
                assert k in allowed and t>0
                j,i=divmod(k,r)
                tree[i].append((j+r,k));tree[j+r].append((i,k))
                count+=1
        assert count==n+r-1
        for i in range(r):
            queue=[i];paths={i:()}
            for u in queue:
                for b,k in tree[u]:
                    if b not in paths:
                        paths[b]=paths[u]+(k,)
                        queue.append(b)
            assert len(paths)==n+r
            for j in range(n):
                k=j*r+i
                if w[k] or k not in allowed:continue
                cycle=paths[j+r]
                neg=cycle[::2];pos=cycle[1::2]+(k,)
                amt=min(w[e] for e in neg)
                assert sum(w[e]==amt for e in neg)==1
                nxt=list(w)
                for e in neg:nxt[e]-=amt
                for e in pos:nxt[e]+=amt
                yield tuple(nxt)
    graph={};queue=[x];seen={x}
    for w in queue:
        nb=set(adjacent(w))
        assert len(nb)==len(allowed)-r-n+1
        graph[w]=nb
        for t in nb:
            if t not in seen:
                queue.append(t);seen.add(t)
    assert v in seen
    scores={w:score(w) for w in queue}
    assert all(w==v or scores[w]<scores[v] for w in queue)
    for w in graph:
        for t in graph[w]:
            assert w in graph[t]
            if onface(w) and not onface(t):assert scores[t]<scores[w]
    def dist(mode):
        d={x:0};visit=[x]
        for w in visit:
            for t in graph[w]:
                if t in d:continue
                if mode==1 and scores[t]<scores[w]:continue
                if mode==2 and scores[t]<=scores[w]:continue
                visit.append(t);d[t]=d[w]+1
        return d[v]
    lengths=[dist(i) for i in range(3)]
    expected=r*r-1
    assert lengths==[expected]*3
    print('small',small,'rows',r,'full',full,'vertices',len(graph),'edges',sum(map(len,graph.values()))//2,
          'undirected/nondecreasing/strict',lengths)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('SHA256',sha256(open(__file__,'rb').read()).hexdigest())
    for r in (2,3):
        for full in (False,True):
            for small in (False,True):run(r,[(i,i+1) for i in range(r-1)],full,small)
    print('PASS')

