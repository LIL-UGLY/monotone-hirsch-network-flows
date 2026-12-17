"""Check the branch-width certificate against exhaustive connected subsets."""
from check import adj, paths, branches
from random import Random
from itertools import permutations

def contraction(H,E,U,c):
    # c[(a,b)] = terminal share at b on tree edge ab.
    n=len(H)+1
    a=adj(n,H,range(n-1))
    parent=[None]*n
    seq=[0]
    for v in seq:
        for w,_,_ in a[v]:
            if w!=parent[v]:
                parent[w]=v
                seq.append(w)
    def sums(row):
        z=row[:]
        for w in reversed(seq[1:]):
            z[parent[w]]+=z[w]
        return z
    mat=[[0]*n for _ in range(n)]
    for (i,j),w in zip(E,U):
        mat[i][j]+=w
    sides=H+[(j,i) for i,j in H]
    def side_sum(z,i,j):
        return z[j] if parent[j]==i else z[0]-z[i]
    f=[]
    for row in mat:
        z=sums(row)
        f.append([side_sum(z,i,j) for i,j in sides])
    # All incoming weight from the opposite side, computed via cut paths:
    # mark which rows belong to each subtree using subtree sums of unit vectors.
    base=[0]*len(sides)
    for v in range(n):
        unit=[0]*n
        unit[v]=1
        z=sums(unit)
        for k,(i,j) in enumerate(sides):
            if not side_sum(z,i,j):
                base[k]+=f[v][k]
    group=list(range(n))
    for _ in range(n-1):
        nxt={}
        for k,(i,j) in enumerate(sides):
            p,q=group[i],group[j]
            if p!=q and base[k]-f[p][k]<=c[i,j]:
                nxt[p]=q
        for p in group:
            if p not in nxt:
                return {i for i in range(n) if group[i]==p}
        p=next(p for p in nxt if nxt[nxt[p]]==p)
        q=nxt[p]
        group=[p if g==q else g for g in group]
        f[p]=[i+j for i,j in zip(f[p],f[q])]
    return None

def good(H,E,U,c,S):
    n=len(H)+1
    lab,ports=branches(n,H,S)
    incoming={v:0 for v in ports}
    for (i,j),w in zip(E,U):
        if i not in S and j not in S and lab[i]!=lab[j]:
            incoming[lab[j]]+=w
    for v,(k,d) in ports.items():
        u=H[k][0 if d==1 else 1]
        if incoming[v]<=c[u,v]:
            return True
    return False

def run():
    rng=Random(3223)
    ok=bad=checked=0
    for n in range(2,11):
        for rep in range(90):
            H=[(i,0 if rep%4==0 else rng.randrange(i)) for i in range(1,n)]
            E=[e for e in permutations(range(n),2) if rng.randrange(4)!=0]
            U=[rng.randint(1,6) for e in E]
            c={e:rng.randint(1,rep%35+1) for i,j in H for e in [(i,j),(j,i)]}
            wit=contraction(H,E,U,c)
            valid=True
            for mask in range(1,2**n-1):
                S={i for i in range(n) if mask>>i&1}
                if sum(i in S and j in S for i,j in H)!=len(S)-1:
                    continue
                checked+=1
                if not good(H,E,U,c,S):
                    valid=False
            assert valid==(wit is None)
            if valid:
                ok+=1
            else:
                bad+=1
                assert not good(H,E,U,c,wit)
    print('width test: accepted',ok,'rejected',bad,'connected sets checked',checked)
if __name__=='__main__':
    run()

