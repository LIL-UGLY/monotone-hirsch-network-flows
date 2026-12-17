from mask import *
from random import Random
class Choose:
    def __init__(self):
        self.sequence=[4,5,6,10,9,8,7,11,0,1,2]
    def randrange(self,n):return 0
    def choice(self,opts):
        if not self.sequence:return opts[0]
        i=self.sequence.pop(0)
        for j in opts:
            if (j if isinstance(j,int) else j[2])==i:return j
        raise ValueError(i,opts)
ev=[(0,1),(1,2),(2,3),(0,4),(0,1),(1,2),(2,3),(0,4),(1,0),(2,1),(3,2),(4,0),(4,1),(4,2),(3,0)]
w=[100]*4+[30]*4+[21,21,40,40,5,5,20]
v=[11,16,40,30]+w[4:]
x=[10]*4+[0]*11
assert certify(5,ev,w,v,True)
c=Counter()
route(5,ev,w,x,v,Choose(),c)
print(dict(c))
assert c['maxlock']>=3
