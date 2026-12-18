"""Independent checks of the principal scalar formulas, the cotangent
block ranks and the extra degree-three generator. All ranks are rational.
"""
import sympy as sy
from flint import fmpq_mat
from math import comb
from polynomial import gauss,matrix_column
from itertools import product
if not __debug__:raise SystemExit('Use without -O.')
x,t,u=sy.symbols("x t u")
def coefficients(f):
    F=D=0
    for (n,),z in sy.Poly(f,x).terms():
        F+=z*sum(comb(n,2*j)*t**(n-2*j)*u**j for j in range(n//2+1))
        D+=z*sum(comb(n,2*j+1)*t**(n-2*j-1)*u**j for j in range((n+1)//2))
    return sy.expand(F),sy.expand(D)
def size(*gens):
    G=sy.groebner(gens,t,u,order='grevlex',domain=sy.QQ)
    lm=[tuple(g.LM(order=G.order).exponents) for g in G.polys]
    a=min(x0 for x0,y0 in lm if not y0)
    b=min(y0 for x0,y0 in lm if not x0)
    return sum(not any(i<=c and j<=d for i,j in lm) for c,d in product(range(a),range(b)))
def scalar(f):
    F,D=coefficients(f)
    U,V=coefficients(f*x)
    assert sy.expand(U-t*F-u*D)==0 and sy.expand(V-t*D-F)==0
    R,S=coefficients(sy.diff(f,x))
    A=2*R+D
    C=4*u*S
    m=sy.degree(f,x)
    h=sy.degree(sy.gcd(f,sy.diff(f,x)),x)
    z=sum(sy.degree(g,x)*min(n-1,2) for g,n in sy.sqf_list(f,x)[1])
    assert size(F,U)==m*(m+1)//2
    assert size(F,U,A,C)==h*(h-1)//2+z
    assert size(F,U,*(sy.diff(a,b) for a in (F,U) for b in (t,u)))==h*(h-1)//2
    # In particular the degree-two and degree-three periodic coefficient
    # rows are exact on the regular module.
    assert size(F,U,u)+size(F,U,D)==size(F,U)
def blocks(maximum=10):
    count=0
    for m in range(2,maximum+1):
        for p,q in product(range(1,m+1),repeat=2):
            n=p*q
            basis=list(product(range(p),range(q)))
            index={v:j for j,v in enumerate(basis)}
            def op(poly):
                X=fmpq_mat(n,n)
                for j,(a,b) in enumerate(basis):
                    for (u,v),c in poly.items():
                        i=index.get((a+u,b+v))
                        if i is not None:X[i,j]+=c
                return X
            C=op({(1,0):1,(0,1):-1})
            A=op({(j,m-1-j):1 for j in range(m)})
            U=C*C
            assert not any((C*A).entries()) and not any((A*C).entries())
            r=max(0,p+q-m)
            s=min(p,q)
            eq=int(p==q)
            assert [A.rank(),C.rank(),U.rank()]==[r,n-s,n-2*s+eq]
            # Use the actual dual map on the second homology.
            G=U.transpose()
            R,d=G.rref()
            piv=[next(i for i in range(n) if R[j,i]) for j in range(d)]
            free=sorted(set(range(n))-set(piv))
            K=fmpq_mat(n,len(free))
            for j,h in enumerate(free):
                K[h,j]=1
                for k,i in enumerate(piv):K[i,j]=-R[k,h]
            assert not any((G*K).entries())
            image=(C.transpose()*K).tolist()
            joined=fmpq_mat([a+b for a,b in zip(A.transpose().tolist(),image)])
            h2=2*s-eq-r
            coker=s-joined.rank()
            kernel=h2-(joined.rank()-r)
            assert coker==int(p==q and p<m)
            assert kernel==s-eq+coker
            count+=1
    print('Rational ordered block tests:',count)
def comps(n,r):
    if n<0:return
    if r==1:yield (n,);return
    for j in range(n+1):
        for a in comps(n-j,r-1):yield (j,)+a
def alt(t):
    a,b,c=t
    if a==c:return t,0
    if a<c:return t,1
    return (c,b,a),-1
def yy_test(m,w):
    n=w-2*m
    Y={t for t in comps(n,3) if t[0]<t[2]}
    rows={}
    # One y and one z, followed by graded reversal. The projection is
    # antisymmetrization of (b-c)^2 times the ordinary three-gap word.
    for i,j,k in comps(n-2,3):
        entries=[]
        for d,z in enumerate([1,-2,1]):
            t,b=alt((i,j+2-d,k+d))
            entries.append((t,z*b))
        gauss(matrix_column(entries),rows)
    assert len(Y)-len(rows)==int(n>=1)
    # The actual boundary d(y times the cycle) and its outer x-products
    # already contribute all diagonal multiples of f. For an upper
    # bound on boundaries allow every reversal-odd associative triple.
    base=len(rows)
    if n>=m+1:
        z={}
        for i in range(m+1):
            if i not in (0,m):continue
            t,b=alt((i,0,1+m-i))
            z[t]=z.get(t,0)+b
        for h in range(n-m-1):
            z=matrix_column((v,c*s) for (i,j,k),c in z.items()
                 for v,s in (alt((i+1,j,k)),alt((i,j,k+1))))
        gauss({t:c for t,c in z.items() if c},rows)
        assert len(rows)==base+1
    for a,b,c,d in comps(n-m,4):
        if (a,b,c,d)>=(d,c,b,a):continue
        data=[]
        # For a triple minus its reversal the three terms are already
        # the required antisymmetrizations.
        for v,z in [((a+b+m,c,d),1),((a,b+c+m,d),-1),((a,b,c+d+m),1)]:
            t,i=alt(v)
            data.append((t,i*z))
        gauss(matrix_column(data),rows)
    assert len(Y)-len(rows)==int(2*m+1<=w<=3*m)
if __name__=='__main__':
    tests=[x**m for m in range(1,17)]+[x*(x-1)**3,x**2*(x-2)**2*(x+1)**3,
       x*(x*x+1)**2,x**4*(x*x+2)**3,x*(x-3)*(x-1)**2*(x-2)**4,x**2*(x-1)*(x-3)]
    for f in tests:scalar(f)
    print('Scalar Groebner tests:',len(tests))
    blocks()
    checked=0
    for m in range(1,11):
        for w in range(2*m,4*m+5):
            yy_test(m,w)
            checked+=1
    print('Two-y quotient tests:',checked)
