"""A short independent test of the Kashuba--Mathieu character prediction.
No operad matrices, supplementary files, or packages. Pure Python integers.
Here m=(a,b,c) is content in three generators with c at most one.
"""
from itertools import product
from collections import Counter
from math import comb,factorial,prod
if not __debug__:raise SystemExit('Do not suppress assertions')

def mult(m):
    return factorial(sum(m))//prod(factorial(i) for i in m)

def genuine(m):
    assert m[2]<=1
    fixed=mult(tuple(i//2 for i in m)) if sum(i%2 for i in m)<=1 else 0
    return (mult(m)+fixed)//2

def coeff(n,r):
    if n<0:return comb(r-n-1,r)
    return (-1)**r*comb(n,r)

def predict(limit=(6,6,1),nmax=13):
    zero=(0,0,0)
    A,B={},{}
    values={zero:Counter({0:1})}
    for m in sorted(product(*(range(z+1) for z in limit)),key=lambda x:(sum(x),x)):
        if m==zero or sum(m)>nmax:continue
        c=values.get(m,Counter())
        a=A[m]=c[1]-c[2]+int(sum(m)==1)
        b=B[m]=c[0]-c[1]
        for t,h in [(-1,a),(0,a+b),(1,a)]:
            if h==0:continue
            change={}
            for v,u in list(values.items()):
                w=tuple(x+y for x,y in zip(v,m))
                r=1
                while sum(w)<=nmax and all(y<=x for x,y in zip(limit,w)):
                    z=coeff(h,r)
                    if not z and h>=0:break
                    new=change.setdefault(w,Counter())
                    for i,y in u.items():new[i+t*r]+=z*y
                    r+=1
                    w=tuple(x+y for x,y in zip(w,m))
            for v,q in change.items():values.setdefault(v,Counter()).update(q)
        u=values[m]
        assert u[0]-u[1]==0 and u[1]-u[2]==-int(sum(m)==1)
    return A,B

def highest(A,weight):
    from itertools import permutations
    out=0
    for perm in permutations(range(3)):
        m=tuple(x-i+perm[i] for i,x in enumerate(weight))
        if min(m)<0:continue
        sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        out+=sign*A[m]
    return out

def rectangle():
    """Eliminate the trivial coefficient character and use the linear marker.
    Work in Z[x,y]/(x^7,y^7). U has only reciprocal nonzero-weight factors.
    """
    D=range(7)
    U=Counter({(0,0,0):1})
    for i,j in sorted(product(D,repeat=2),key=lambda u:(sum(u),u)):
        if i+j==0:continue
        exponent=U[i,j,1]-U[i,j,2]+U[i-1,j,0]-U[i-1,j,1]+U[i,j-1,0]-U[i,j-1,1]
        assert exponent==genuine((i,j,0))
        for e in (-1,1):
            pairs=list(U.items())
            for (a,b,h),v in pairs:
                r=1
                while a+r*i<7 and b+r*j<7:
                    U[a+r*i,b+r*j,h+r*e]+=v*coeff(exponent,r)
                    r+=1
    def C(i,j,l):
        return U[i,j,l]-U[i,j,l+1]
    def R(i,j):
        return (C(i,j,0)-C(i-1,j,0)-C(i,j-1,0)-C(i-2,j,0)-
                2*C(i-1,j-1,0)-C(i,j-2,0)+C(i,j,2))
    print('Rows of (1-w-w^2) C0 + C2 on the 7 by 7 rectangle:')
    for i in D:print(' '.join(map(str,[R(i,j) for j in D])))
    for i,j in product(D,repeat=2):
        assert C(i,j,1)+C(i-1,j,0)+C(i,j-1,0)==0
        a=sum(R(i-r,j-s)*genuine((r,s,1)) for r in range(i+1) for s in range(j+1))
        assert a-C(i,j,0)==int(i==j==6)
    print('At (6,6): C0, C2, R*H:',C(6,6,0),C(6,6,2),a)
    print('C0 coefficients')
    for i in D:print(' '.join(map(str,[C(i,j,0) for j in D])))

if __name__=='__main__':
    rectangle()
    A,B=predict((13,13,1),13)
    actual={m:genuine(m) for m in A}
    mismatch=[(m,actual[m],v) for m,v in A.items() if v!=actual[m]]
    print('Actual vs predicted with one linear letter through total degree 13:',mismatch)
    print('Difference in [6,6,1] multiplicities:',highest(actual,(6,6,1)),highest(A,(6,6,1)))
    print('Residual product formula at (6,6,1):')
    for m in [(6,6,1),(7,5,1),(7,6,0),(8,5,0)]:print(m,actual[m],A[m])
    assert mismatch==[((6,6,1),actual[6,6,1],actual[6,6,1]-1)]
    assert highest(actual,(6,6,1))==651 and highest(A,(6,6,1))==650
