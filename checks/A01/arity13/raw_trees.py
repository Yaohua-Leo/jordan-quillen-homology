"""Unlabelled tree orbits, label transport and rational Young operators.
There are no external numerical inputs in this module."""
from itertools import product
from functools import cache
import numpy as np
from combinatorics import parts,tableaux,rooted,moves

def exact(x,d):
    y=x//d
    assert np.array_equal(y*d,x),('nonexact division',str(d)[:40])
    return y

class IntegerSpecht:
    """Column vectors in Young's rational seminormal form, with a common denominator cleared."""
    def __init__(self,lam):
        self.lam=lam
        self.n=sum(lam)
        self.tabs=tableaux(lam)
        self.f=len(self.tabs)
        ids={t:j for j,t in enumerate(self.tabs)}
        self.generators=[]
        for i in range(self.n-1):
            negative=[]
            a=[];b=[];d=[]
            for j,t in enumerate(self.tabs):
                delta=t[i+1][1]-t[i+1][0]-t[i][1]+t[i][0]
                if delta==-1:negative.append(j)
                if abs(delta)==1:continue
                h=ids[t[:i]+(t[i+1],t[i])+t[i+2:]]
                if h<j:continue
                a.append(j);b.append(h);d.append(delta)
            self.generators.append((np.array(negative,dtype=np.int32),
                    np.array(a,dtype=np.int32),np.array(b,dtype=np.int32),
                    np.asarray(d,dtype=object)[:,None]))
    def step(self,X,i):
        z,u,v,d=self.generators[i]
        A=X[u];B=X[v]
        q=exact(A-B,d)
        Y=X.copy()
        Y[u]=B+q
        Y[v]=A+q
        Y[z]=-X[z]
        return Y
    def act(self,X,g,off=0):
        for j in moves(tuple(g)):X=self.step(X,off+j)
        return X


@cache
def width(t):
    return 1 if isinstance(t,(str,int)) else width(t[0])+width(t[1])
@cache
def key(t):
    return width(t),str(t)
def number(t,seq):
    if t=='s':return next(seq)
    return (number(t[0],seq),number(t[1],seq))
def label(ts):
    g=iter(range(sum(map(width,ts))))
    return tuple(number(t,g) for t in ts)
def canonical(t):
    if isinstance(t,int):return 's',(t,)
    a,b=map(canonical,t)
    if str(a[0])>str(b[0]):a,b=b,a
    return (a[0],b[0]),a[1]+b[1]
def central(trees,n,signed):
    # Start at the vertex carrying the three given branches. A move
    # across an internal edge negates a balanced form and preserves a
    # usual cyclic Jordan operation. At a bisection remember orientation.
    assert sum(map(width,trees))==n
    c=1
    while True:
        a,b,h=sorted(trees,key=width)
        if 2*width(h)<n:
            z=sorted(map(canonical,(a,b,h)),key=lambda x:key(x[0]))
            break
        if 2*width(h)==n:
            left=canonical((a,b))
            right=canonical(h)
            z=[left,right]
            if key(left[0])>key(right[0]):
                z.reverse()
                if signed:c=-c
            break
        if signed:c=-c
        trees=(h[0],h[1],(a,b))
    return tuple(t for t,v in z),sum((v for t,v in z),()),c

def patterns(n,r):
    for s in parts(n):
        if len(s)!=r or (r==3 and s[0]*2>=n):continue
        for t in product(*(rooted(k,0) for k in s[::-1])):
            if all(key(a)<=key(b) for a,b in zip(t,t[1:])):yield t
def centers(n):
    yield from patterns(n,3)
    L=rooted(n//2,0)
    for i,t in enumerate(L):
        for u in L[i:]:yield (t,u)

def internal(t,off):
    if t=='s':return
    a,b=t
    if a==b:yield off,width(a)
    yield from internal(a,off)
    yield from internal(b,off+width(a))
def autos(ts,signed):
    pos=0
    for j,t in enumerate(ts):
        r=width(t)
        for k,q in internal(t,pos):yield k,q,1
        if j and ts[j-1]==t:yield pos-r,r,(-1 if signed and len(ts)==2 else 1)
        pos+=r
