"""Young's seminormal representation, acting on column vectors."""
import numpy as np
from combinatorics import tableaux, moves, specht

class Specht:
    def __init__(self,lam,p=101):
        self.p=p
        self.lam=lam
        t=tableaux(lam)
        self.f=len(t)
        assert self.f==specht(lam)
        ids={a:i for i,a in enumerate(t)}
        self.gens=[]
        for i in range(sum(lam)-1):
            delta=[a[i+1][1]-a[i+1][0]-a[i][1]+a[i][0] for a in t]
            d=np.array([pow(x,-1,self.p) for x in delta],dtype=np.int32).reshape(-1,1)
            swap=np.array([ids.get(a[:i]+(a[i+1],a[i])+a[i+2:],self.f) for a in t])
            other=((1-d)%self.p).copy()
            other[swap==self.f]=0
            swap[swap==self.f]=np.flatnonzero(swap==self.f)
            self.gens.append((d,swap,other))
        test=np.arange(self.f,dtype=np.int64 if self.p>32000 else np.int32).reshape(-1,1)%self.p
        for i in range(len(self.gens)):
            assert np.array_equal(self.step(i,self.step(i,test)),test)
            if i:
                assert np.array_equal(self.step(i,self.step(i-1,self.step(i,test))),
                                      self.step(i-1,self.step(i,self.step(i-1,test))))
    def step(self,i,M):
        d,swap,c=self.gens[i]
        return (d*M+c*M[swap])%self.p
    def apply(self,g,M):
        for i in moves(g):M=self.step(i,M)
        return M
