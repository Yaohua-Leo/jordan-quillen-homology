"""Independent check on the cochains returned by bridge_layer.py.
No source file is modified. Explicitly test the resulting functions against
the cochain equations one basis input at a time."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import bridge_layer as B
from support import quotient
from fractions import Fraction as Q
from itertools import product,combinations
from math import comb
import flint

def coeff(v):return v[2] if v else Q(0)
def check_rho():
    for i,j in B.pairs(2):
        got=sum(c*coeff(B.rho(h)) for h,c in B.bracket(i,j).items())
        want=4*coeff(B.P(B.theta(i),B.theta(j),B.G))
        assert got==want,(i,j,got,want)
    assert B.clebsch(2,4,4,0,1)[0]==Q(1,3)
    assert quotient(6,6)==1

solve0=B.solve
def checked(n,D,RHS=None):
    result=solve0(n,D,RHS)
    for i,j in B.pairs(n):
        for component,sign in product(range(2),[1,-1]):
            v=result(i,j)
            lhs=0
            if v:
                top,idx,z=v
                lhs=(idx[component] if sign==1 else top[component]-idx[component])*z
            rhs=sum(z*coeff(result(ii,j)) for ii,z in B.change(i,component,sign).items())
            rhs+=sum(z*coeff(result(i,jj)) for jj,z in B.change(j,component,sign).items())
            assert lhs==rhs,(i,j,lhs,rhs)
    for i,j,k in B.triples(n):
        lhs=sum(z*coeff(result(h,k)) for h,z in B.bracket(i,j).items())
        lhs-=sum(z*coeff(result(h,j)) for h,z in B.bracket(i,k).items())
        lhs+=sum(z*coeff(result(h,i)) for h,z in B.bracket(j,k).items())
        rhs=RHS(i,j,k) if RHS else 0
        assert lhs==rhs,(i,j,k,lhs,rhs)
    print('Direct basis test',n,D,len(B.pairs(n)),len(B.triples(n)))
    return result

def check_rank():
    rows=[]
    for u,w,z,t in product(B.vectors(B.U),B.vectors(B.U),B.vectors(B.A),B.vectors(B.O)):
        d1=B.entries(u,w,z,t)
        d2=B.entries(w,u,z,t)
        eq=[coeff(x)-coeff(y) for x,y in zip(d1,d2)]
        eq.extend(-coeff(B.P(B.P(B.br(u,w),z,(1,h)),t,B.U)) for h in (2,4,6))
        if any(eq):rows.append(eq)
    for i,s in enumerate(B.L+(B.M,)):
        if s[1]!=4:continue
        for u,a,t in product(B.vectors(B.U),B.vectors(s),B.vectors(B.O)):
            if u[1][1] or a[1][1]:continue
            eq=[0]*13
            for j,r in enumerate(B.T):eq[2*i+j]=coeff(B.P(a,B.P(u,t,r),B.U))
            if any(eq):rows.append(eq)
    for w,z,t in product(B.vectors(B.U),B.vectors(B.A),B.vectors((1,4))):
        if w[1][1] or t[1][1]:continue
        eq=[0]*13
        for i,l in enumerate(B.L):eq[2*i+1]=coeff(B.P(B.P(w,z,l),t,B.U))
        if any(eq):rows.append(eq)
    def fq(x):
        return flint.fmpq(x.numerator,x.denominator)
    def rank(a):return flint.fmpq_mat([[fq(x) for x in b] for b in a]).rank()
    assert rank(rows)==10
    for v in (B.DD,B.EE,B.JJ):
        a=[eq[10:]+[sum(x*y for x,y in zip(v,eq))] for eq in rows]
        assert rank(a)==3
    print('All output weights',len(rows),'nonzero equations, rank 10, basis verified')
if __name__=='__main__':
    check_rho()
    check_rank()
    B.solve=checked
    B.check()
