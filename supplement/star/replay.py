"""Check the star examples in contracted coordinates."""
from collections import Counter
from six_traps import cases, forms, enumerate_all

def rank(edges):
    ids={v:v for e in edges for v in e}
    result=0
    for i,j in edges:
        x,y=ids[i],ids[j]
        if x==y:result+=1
        else:ids={k:x if v==y else v for k,v in ids.items()}
    return result

def walk(n,d,W,E,U,steps):
    cols=E+[(i,0) for i in range(1,n+1)]
    bounds=U+W
    z=[0]*len(E)
    def point():
        y=[0]+d
        for (i,j),t in zip(E,z):
            y[i]-=t
            y[j]+=t
        assert sum(y)==sum(d)
        a=z+y[1:]
        assert all(0<=t<=w for t,w in zip(a,bounds))
        assert rank([e for e,t,w in zip(cols,a,bounds) if 0<t<w])==0
        return a
    seq=[point()]
    for moving,step in steps:
        assert step>0 and moving
        for k in moving:z[k]+=step
        nxt=point()
        assert rank([e for e,x,y,w in zip(cols,seq[-1],nxt,bounds) if 0<x+y<2*w])==1
        seq.append(nxt)
    assert z==U
    return seq

def pair():
    for a,t in [(10,10),(55,17)]:
        seq=walk(2,[a,a],[72,72],[(1,2),(2,1)],[72,72],
                 [([0],t),([0,1],72-t),([1],t)])
        assert seq[2][:2]==[72,72-t] and seq[-1][2:]==[a,a]
        assert seq[1][2:]==seq[2][2:]==[a-t,a+t]
        print('Pair',seq)

E=[(2,3),(3,2),(1,2),(2,1),(5,6),(6,5),(4,5),(5,4),(1,4),(4,1)]
U=[168,336,168,168]*2+[7,7]
d=[120,64,288]*2
W=[168,392,336]*2
steps=[([9],7),([0],48),([0,1],120),([2],127),([2,3],41),
       ([4],48),([4,5],120),([6],113),([6,7],55),([7],113),
       ([3,8],7),([3],120),([1],216),([5],216)]
def trace():
    seq=walk(6,d,W,E,U,steps)
    assert seq[-1][10:]==[120,232,120]*2
    for i,point in enumerate(seq):
        print(i,*point)
        if i<9:
            assert all(y==x for w,x,y in zip(W,point[10:],seq[i+1][10:]) if x in (0,w))
    z=seq[9][:10]
    assert seq[9][10:]==[0,143,336,0,129,336]
    assert [e for e,t,w in zip(E,z,U) if 0<t<w]==[(3,2),(2,1),(6,5),(5,4)]
    rem=[e for e,t,w in zip(E,z,U) if t<w]
    assert len(rem)==5 and all([3,2,1,6,5,4].index(i)<[3,2,1,6,5,4].index(j) for i,j in rem)
    assert max(Counter(i for (i,j),x,w in zip(E,z,U) if 0<x<w).values())==1
def dense(n):
    r=n+1
    k=2*(n-2)+1
    w,g=(8*k+8)*r,(2*k+1)*r
    initial=[0]+[g+1]*(n//2)+[w-g+1]*(n//2)
    cap=[0]+[w]*n
    arcs=[(i,i+1 if i%2 else i-1,w+r*(i%2)) for i in range(1,r)]
    arcs.extend((i,j,r if i<j else 2*r) for i in range(1,r) for j in range(1,r)
                if (i-1)//2!=(j-1)//2)
    for orient,(A,start) in enumerate(forms(arcs,cap,initial)):
        G=[(i,j) for i,j,u in A]
        widths=[u for i,j,u in A]
        D=len(G)
        yes=start.copy()
        plan=[]
        for e in range(n,D):
            i,j=G[e]
            yes[i]-=widths[e]
            yes[j]+=widths[e]
            assert 0<yes[i]<w and 0<yes[j]<w
            plan.append(([e],widths[e]))
        finish=[]
        for e in sorted(range(0,n,2),key=lambda j:-sum(yes[x] for x in G[j])):
            i,j=G[e]
            t=min(yes[i],w-yes[j])
            plan.extend([([e],t),([e,e+1],widths[e]-t)])
            finish.append(([e+1],widths[e+1]-widths[e]+t))
        seq=walk(n,start[1:],cap[1:],G,widths,plan+finish)
        exits=[sum(0<p[e]<widths[e] and 0<p[D+i-1]<w for e,(i,j) in enumerate(G))
               for p in seq[:len(plan)+1]]
        assert max(exits)==exits[-1]==n//4
        assert len(seq)-1==D+n//2 and D==n*(n-1)
        assert all(0<x<w for x in seq[-1][D:])
        print('Dense',n,orient,D,max(exits),len(seq)-1,D+n)

def exhaustive():
    A,V,b=cases()
    assert A==[(i,j,w) for (i,j),w in zip(E,U)] and V[1:]==W and b[1:]==d
    for i,(edges,x) in enumerate(forms(A,V,b)):
        stat=enumerate_all(edges,V,x)
        assert stat==(1716,2728,0,0,581)
        print('Chain',i,stat)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O")
    pair()
    trace()
    print('Verified 6 pair steps and 14 chain steps.')
    for n in (8,12,16):dense(n)
    exhaustive()
