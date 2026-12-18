"""Verify all straight arm ranks over Q and F_101, and compute the early
Beck Euler series. Use R2(j)|S_(j-1) <= (Jord/(x^4))(j-1), from the
marked balanced edge, for the minimal-resolution dimension squeeze.
"""
from functools import cache
from itertools import product,permutations
from collections import Counter
from flint import fmpq, fmpq_mat
import centroid as ce
from centroid_characters import parts,specht,shape,P
from characters import corners,lr
from branch_bounds import genuine
from ten_flags import tableaux,rooted,moves
if not __debug__:raise SystemExit("Use without -O")

@cache
def marked(n):
    """Unordered trees with just one four-input symmetric node."""
    if n<4:return ()
    out=set()
    for t in parts(n):
        if len(t)==4:
            for children in product(*(rooted(a,0) for a in t)):
                out.add(tuple(sorted(children,key=str)))
    for i in range(4,n):
        for a,b in product(marked(i),rooted(n-i,0)):
            out.add(tuple(sorted((a,b),key=str)))
    return tuple(sorted(out,key=str))

def width(t):
    return 1 if isinstance(t,str) else sum(map(width,t))

def expansion(lam):
    """The group-algebra matrix of each word sum as a product of block
    permutations. The columns use axial distance r and coefficient 1+1/r."""
    tabs=tableaux(lam)
    size=len(tabs)
    index={t:j for j,t in enumerate(tabs)}
    I=fmpq_mat(size,size)
    for i in range(size):I[i,i]=1
    gens=[]
    for i in range(sum(lam)-1):
        M=fmpq_mat(size,size)
        for j,t in enumerate(tabs):
            r=t[i+1][1]-t[i+1][0]-t[i][1]+t[i][0]
            M[j,j]=fmpq(1,r)
            if abs(r)>1:
                k=index[t[:i]+(t[i+1],t[i])+t[i+2:]]
                M[k,j]=fmpq(1)+M[j,j]
        assert M*M==I
        if gens:assert M*gens[-1]*M==gens[-1]*M*gens[-1]
        for y in gens[:-1]:assert M*y==y*M
        gens.append(M)
    @cache
    def perm(g):
        M=I
        for i in moves(g):M=gens[i]*M
        return M
    @cache
    def value(t,start):
        if isinstance(t,str):return I
        A=I
        pos=start
        blocks=[]
        for child in t:
            A=A*value(child,pos)
            blocks.append(tuple(range(pos,pos+width(child))))
            pos+=width(child)
        # Each product order is obtained by right multiplication after
        # expanding the child operations on consecutive alphabets.
        B=fmpq_mat(size,size)
        for b in permutations(blocks):
            g=tuple(range(start))+sum(b,())+tuple(range(pos,sum(lam)))
            B+=perm(g)
        return A*B
    def matrix(trees):
        return fmpq_mat([v for t in trees for v in value(t,0).tolist()]) if trees else fmpq_mat(0,size)
    T=matrix(rooted(sum(lam),0))
    U=matrix(marked(sum(lam)))
    m=T.rank()
    if U.nrows():assert fmpq_mat(T.tolist()+U.tolist()).rank()==m
    R,_=ce.skew_compress(tabs)
    if sum(lam)<=7:
        assert len(R)==m==P[sum(lam)].get(int(''.join(map(str,lam))),0)
    else:
        from branch_bounds import SJ
        assert m==SJ[sum(lam)].get(lam,0)==len(R)
    # Compare the rational row space itself after base change.
    def mod(q):
        return int(q.numerator)*pow(int(q.denominator),-1,ce.p)%ce.p
    table=[[mod(v) for v in z] for z in T.tolist()]
    inc=ce.matrix(table)
    assert inc.rank()==m
    if m:assert ce.matrix(table+R.tolist()).rank()==m
    return m,U.rank()

def dim(data):
    return sum(specht(v)*d for v,d in data.items())

def restrict(data):
    out=Counter()
    for lam,a in data.items():
        for v in corners(lam):out[v]+=a
    return out

def inv_beck(end=8):
    B=[{():1}]
    E=[{():1},{(1,):1},{(2,):2,(1,1):1}]
    for n in range(3,end+1):
        J=restrict(genuine(n+2))
        assert len(J)==len(parts(n+1))
        E.append(restrict(J))
    assert [dim(a) for a in E]==[1,1,3,11,55,330,2345,19089,175203,1785840,19996515,243719685][:end+1]
    for n in range(1,end+1):
        X={}
        for lam in parts(n):
            c=-sum(a*b*lr(lam,mu,nu) for j in range(1,n+1)
                   for mu,a in E[j].items() for nu,b in B[n-j].items() if a*b)
            if c:X[lam]=c
        B.append(X)
        print('Inverse coefficient',n,dim(X),X)
    return B

def check():
    Q={}
    for n in range(1,8):
        J={};U={}
        for lam in parts(n):
            J[lam],U[lam]=expansion(lam)
        Q[n]=Counter({v:t-U[v] for v,t in J.items() if t>U[v]})
        print('Arity',n,'patterns',len(rooted(n,0)),len(marked(n)),
              'Jordan, ideal and quotient',dim(J),dim(U),dim(Q[n]),
              'quartic ideal character',{v:a for v,a in U.items() if a})
        assert len(marked(n))==[0,0,0,0,1,2,5,12][n]
        assert dim(U)==[0,0,0,0,1,10,99,980][n]
    B=inv_beck()
    assert [dim(x) for x in B[3:]]==[1,3,10,45,231,1351]
    assert {t:a for t,a in B[8].items() if a<0}=={(4,4):-1}
    # In each weight, the positive part reaches the upper bound on R2.
    for n in range(3,9):
        R2=Counter({t:r for t,r in B[n].items() if r>0})
        assert restrict(R2)==Q[n-1]
    assert B[6]=={shape(j):1 for j in [411,33,321,222,2211]}
    print('Arm bases and all low-degree bounds agree. First forced third Tor: [4,4].')
if __name__=='__main__':check()
