"""Exhaust all support-face vertices by fundamental cycles for small tight examples."""
from itertools import permutations
from collections import deque
from check import adj,paths

def distances(H):
    r=len(H)+1
    h=r-1
    m=3**h
    E=list(permutations(range(r),2))
    A=H+E
    L=[-3**i for i in range(h)]+[0]*len(E)
    U=[3**i for i in range(h)]+[m]*len(E)
    start=(0,)*len(A)
    goal=(0,)*h+(m,)*len(E)
    graph={}
    todo=[start]
    seen={start}
    for z in todo:
        T={e for e in range(len(A)) if L[e]<z[e]<U[e]}
        assert len(T)==h
        a=adj(r,A,T)
        assert len(paths(a,0))==r
        graph[z]=[]
        for e,(i,j) in enumerate(A):
            if e in T:
                continue
            s=1 if z[e]==L[e] else -1
            if s<0:
                i,j=j,i
            C=[(e,s)]+paths(a,j)[i]
            cap=[U[k]-z[k] if d>0 else z[k]-L[k] for k,d in C]
            t=min(cap)
            assert t>0 and cap.count(t)==1
            w=list(z)
            for k,d in C:
                w[k]+=d*t
            w=tuple(w)
            graph[z].append(w)
            if w not in seen:
                seen.add(w)
                todo.append(w)
    def bfs(mode):
        q=deque([start])
        dist={start:0}
        while q:
            z=q.popleft()
            if z==goal:
                return dist[z]
            for w in graph[z]:
                if w in dist:
                    continue
                delta=sum(w[h:])-sum(z[h:])
                if mode==1 and delta<0 or mode==2 and delta<=0:
                    continue
                dist[w]=dist[z]+1
                q.append(w)
    ds=[bfs(k) for k in range(3)]
    assert ds==[len(E)+h]*3
    print('dense equality',H,len(graph),'vertices; distances',ds)

if __name__=='__main__':
    distances([(0,1)])
    for i in range(3):
        distances([(i,j) for j in range(3) if j!=i])

