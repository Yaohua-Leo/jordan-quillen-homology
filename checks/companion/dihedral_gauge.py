"""A small-height normalization for a trivalent cochain on [644].
This does not assume a solution exists. It changes solutions only by
coboundary-kernel columns: a reversible cyclic component, then a four-space.
"""
import numpy as np
from pathlib import Path
import sys
from spine_projection import ce,info,shape,p,D
from signed_centroid import act
from functools import cache

N=14
full=tuple(range(N))
def trans(a,b):
    return tuple(a if i==b else b if i==a else i for i in full)
def rot(k):
    return tuple((i+k)%N for i in full)
def reflection(j):
    # Reflection of seven successive positions, retaining the others.
    return tuple((6+2*j-i)%N if (i-j)%N<7 else i for i in full)
def product(x,y):
    return tuple(x[j] for j in y)
word=(1,3,1,2,3,0,1,0,1,3,2)
g=full
for i in word:g=product(g,reflection(i))
assert g==trans(0,2)

def project(V,X):
    Y=(X+act(V,X,full[::-1]))%p
    W=Y.copy()
    for _ in range(1,N):
        Y=act(V,Y,rot(1))
        W+=Y
    return W%p*pow(28,-1,p)%p

def trace_gauge(V,Y):
    # On a dihedral vector z, averaging both seven-letter reversals
    # sends z to (1+R_0)z/2. Recover z using the four-letter alternator.
    u=(Y+act(V,Y,reflection(0)))%p
    u=(u+act(V,u,reflection(7)))%p*pow(2,-1,p)%p
    # h = (1 + (0 2)) z, by telescoping signed transpositions.
    h=np.zeros_like(u)
    w={j:act(V,u,rot(j)) for j in set(word)}
    for j in reversed(word):
        h=(w[j]-act(V,h,reflection(j)))%p
    hs=[act(V,h,rot(2*j)) for j in range(3)]
    x=np.zeros_like(u)
    for m in range(2,5):
        a=x.copy()
        b=x
        for j in reversed(range(m-1)):
            b=(hs[j]-act(V,b,trans(2*j,2*j+2)))%p
            a+=b
        x=a%p*pow(m,-1,p)%p
    return project(V,x)

def special(A,Z,s):
    off=0
    for r in s:
        if r>1:Z=A.arm(off,r)[0]@Z%p
        off+=r
    return Z[A.ids(s)]

def extend(A,s,x):
    Z=np.zeros((A.f,x.shape[1]),D)
    Z[A.ids(s)]=x
    return Z

def coordinates(x):
    return np.vstack([x[s] for s in sorted(x)])

def invertible_keys(X):
    R,I=ce.rref(X)
    J=ce.rref(X[:,I].T)[1]
    return I,J

def inverse(M):
    return np.asarray(ce.matrix(M).inv().tolist(),D)

def apply(x,M):
    return {s:(Z@M)%p for s,Z in x.items()}

def normalize(A,t,s):
    # First use fixed coordinates on the two-dimensional old space.
    L=coordinates(s)
    _,J=invertible_keys(L)
    K=inverse(L[J])
    old=apply(s,K)
    # Gauge away the full cyclic shadow and leave four kernel directions.
    Y=extend(A,(7,7),t[7,7])
    Z=trace_gauge(A.V,Y)
    assert np.array_equal(Z,trace_gauge(A.V,extend(A,(7,7),special(A,Z,(7,7)))))
    cur={u:(x-special(A,Z,u))%p for u,x in t.items()}
    U=coordinates(cur)
    I,J1=invertible_keys(U[:,2:])
    assert len(I)==4,(I,J1)
    G=U[J1,2:][:,I]
    D0=-inverse(G)@U[J1,:2]%p
    B={u:((X[:,:2]+X[:,2:][:,I]@D0)%p)@K%p for u,X in cur.items()}
    info('Normalization',J,J1,'remaining nonzeros',np.count_nonzero(coordinates(B)))
    return B,old

def read(path):
    with np.load(path) as data:
        return tuple({shape(x[1:]):np.array(data[x],dtype=D) for x in data.files if x[0]==tag}
                     for tag in 'ts')
def write(folder,A,t,s):
    B,S=normalize(A,t,s)
    path=folder/f'norm{p}.npz'
    np.savez(path,**{tag+''.join(map(str,u)):v for tag,data in zip('ts',[B,S]) for u,v in data.items()})
    return B,S
if __name__=='__main__':
    A=ce.Space(shape(644))
    folder=Path(sys.argv[1])
    write(folder,A,*read(folder/f'sol{p}.npz'))
