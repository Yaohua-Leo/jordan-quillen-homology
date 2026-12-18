"""Mixed plane with an even x and an odd theta. Rational balanced rows,
inverse series, and an independent cyclic-character bound on the
positive endpoint spaces in Theorems 161.144 and 161.147.
"""
from math import prod
from functools import cache
from collections import Counter
from itertools import product
from pathlib import Path
from flint import fmpq as Q
from fourth_fold import Quotient,combine,elementary
from characters import parts,lr,shape
from euler_comparison import fill
import csv,sys
if not __debug__:raise SystemExit('Use without -O.')
targets=((8,5),(7,6),(5,8))

class Mixed(Quotient):
    def sign(self,a,b):
        return -1 if self.deg[a][1]*self.deg[b][1]%2 else 1
    def cup(self,a,b):
        if a==b and self.sign(a,b)<0:return {}
        if a<=b:return self.mul[a,b]
        e=self.sign(a,b)
        return {i:e*z for i,z in self.mul[b,a].items()}
    def parity(self,q,order):
        return prod(self.sign(q[a],q[b]) for i,a in enumerate(order) for b in order[i+1:] if a>b)
    def final(self,key,i,j):
        if i==j and self.sign(i,j)<0:return 0,0
        if i<=j:return key[i,j],1
        return key[j,i],self.sign(i,j)
    def polar(self,m,key):
        def q4(q):
            for order in [(0,1,2,3),(0,2,1,3),(1,2,0,3)]:
                a,b,c,d=[q[j] for j in order]
                s=self.parity(q,order)
                for u,x in self.cup(a,b).items():
                    for v,y in self.cup(c,d).items():
                        i,z=self.final(key,u,v)
                        if z:yield i,s*x*y*z
        def jordan(q,j):
            i,l,k=[v for v in range(4) if v!=j]
            for order in [(i,l,j,k),(i,k,j,l),(l,k,j,i)]:
                a,b,d,c=[q[w] for w in order]
                s=self.parity(q,order)
                for u,x in self.cup(a,b).items():
                    for v,y in self.cup(u,d).items():
                        h,z=self.final(key,v,c)
                        if z:yield h,s*x*y*z
        for q in self.groups(m,4):
            yield combine(q4(q))
            for j in range(4):yield combine(jordan(q,j))
    def step(self,m,verbose=False):
        self.ids[m]=[]
        if sum(m)==1:
            self.new(m,'xy'[m.index(1)])
            return
        basis=[(a,b) for a,b in self.groups(m,2) if a!=b or self.sign(a,b)==1]
        if not basis:return
        lookup={t:i for i,t in enumerate(basis)}
        rows=[v for v in self.polar(m,lookup) if v]
        free,W=elementary(rows,len(basis))
        ids={i:self.new(m,basis[i]) for i in free}
        for i,t in enumerate(basis):self.mul[t]={ids[j]:z for j,z in W[i].items()}
    def balanced(self,m):
        basis=[(a,b) for a,b in self.groups(m,2) if a!=b or self.sign(a,b)<0]
        lookup={t:i for i,t in enumerate(basis)}
        def cyclic(q,u,v,w):
            z=self.parity(q,(u,v,w))
            for h,t in self.cup(q[u],q[v]).items():
                j=q[w]
                if h==j and self.sign(h,j)==1:continue
                if h<=j:yield lookup[h,j],z*t
                else:yield lookup[j,h],-self.sign(h,j)*z*t
        rows=[]
        for q in self.groups(m,3):
            c=list(cyclic(q,0,1,2))
            for j in [(1,2,0),(2,0,1)]:
                r=combine(c+[(t,-a) for t,a in cyclic(q,*j)])
                if r:rows.append(r)
        free,_=elementary(rows,len(basis))
        if m[:2] in [(5,4),(4,5),(7,5)]:
            pair=(len(basis),len(basis)-len(free))
            print('Balanced',m[:2],pair)
            assert pair=={(5,4):(79,75),(4,5):(80,75),(7,5):(291,287)}[m[:2]]
        return len(free)
def series():
    R=Mixed([m+(0,) for m in targets])
    for m in R.weights:R.step(m)
    r=Counter({w[:2]:R.balanced(w) for w in R.weights if sum(w)>=3})
    r=+r
    print('Balanced coefficients',dict(sorted(r.items(),key=lambda t:(sum(t[0]),t[0]))))
    g=Counter({key:1 for key in ((1,0),(0,1),(2,0),(1,1))})
    h=Counter({(0,0):1})
    kinds=sorted(set(g)|set(r))
    for i,j,_ in R.weights:
        h[i,j]=sum((g[a,b]-r[a,b])*h[i-a,j-b] for a,b in kinds)
        assert h[i,j]>0
    d=Counter({(2*i,2*j):(-1)**j*v for (i,j),v in h.items()})
    t=d.copy()
    for i,j,_ in R.weights:
        t[i,j]+=sum((g[a,b]+r[a,b])*d[i-a,j-b] for a,b in kinds)
    t[0,0]=1
    print('H rectangle',[[h[i,j] for j in range(6)] for i in range(8)])
    for w in targets:
        print('Upper target',w,h[w],t[w],(h[w]+t[w])//2)
    assert [(h[w],t[w]) for w in targets]==[(8887,87),(11728,-94),(7883,75)]
    return h,t

@cache
def cyclic(n):
    if n in (2,3):return {(n,):1}
    if n==4:return {shape(4):1,shape(22):1}
    if n<15:return fill(n,True)
    f=Path(__file__).with_name('mixed15.csv')
    return {tuple(map(int,row['partition'].split('-'))):int(row['H0_upper']) for row in csv.DictReader(f.open())}

def action(a,b,endpoint):
    m=a+b
    H=[t for t in parts(m) if lr(t,(a,) if a else (),(1,)*b)]
    V=cyclic(m+2)
    co={t:sum(lr(t,u,endpoint) for u in H) for t in parts(m+2)}
    # Absent small shapes are zero by the explicit initial characters.
    if m>=3:assert all(t in V for t,v in co.items() if v),(a,b)
    return sum(z*V.get(t,0) for t,z in co.items())
def main():
    h,t=series()
    for (a,b),z in h.items():
        if a+b==13:continue
        u,v=action(a,b,(2,)),action(a,b,(1,1))
        if (a,b) in ((7,5),(8,4),(6,6)):
            print('Exact endpoint dimensions',a,b,u,v)
        if (a,b)==(7,5):assert (u,v)==(2531,2485)
        assert u+v==z and u-v==t[a,b],((a,b),(z,t[a,b]),(u,v))
    if '--early' in sys.argv:return
    for w in targets:
        a,b=w
        dim=action(a,b,(2,))
        print('Positive endpoint upper',w,dim)
        assert 2*dim==h[w]+t[w]
    print('All positive endpoint multiplicity tests passed.')
if __name__=='__main__':main()
