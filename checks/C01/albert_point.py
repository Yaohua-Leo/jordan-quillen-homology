"""Exact Albert calculations over the Gaussian rationals, standard library only.

The tests implement the 27-dimensional algebra from the seven oriented
octonion triples.  All scalar operations are exact.  No external tables,
polynomial algebra software or files are used.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


def check(test, label):
    if not test:
        raise AssertionError(label)


@dataclass(frozen=True)
class Gaussian:
    re: Q = Q(0)
    im: Q = Q(0)

    @staticmethod
    def cast(x):
        return x if isinstance(x,Gaussian) else Gaussian(Q(x))

    def __add__(self, other):
        y = self.cast(other)
        return Gaussian(self.re+y.re,self.im+y.im)

    __radd__ = __add__

    def __neg__(self):
        return Gaussian(-self.re,-self.im)

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __mul__(self, other):
        y = self.cast(other)
        return Gaussian(self.re*y.re-self.im*y.im,self.re*y.im+self.im*y.re)

    __rmul__ = __mul__

    def __bool__(self):
        return bool(self.re or self.im)


I = Gaussian(Q(0),Q(1))
ONE = Gaussian(Q(1))
ZERO = Gaussian()
HALF = Q(1,2)
N = range(27)
triple_list = [(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
octets = {}
for i in range(8):
    octets[i,0] = octets[0,i] = (i,1)
    if i:
        octets[i,i] = (0,-1)
for a,b,c in triple_list:
    for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
        octets[x,y] = z,1
        octets[y,x] = z,-1
check(len(octets)==64,"octonion units")

# For each basis vector store the nonzero entries of the Hermitian matrix.
# Entries are (row, column, octonion basis index, sign).
units = [[(j,j,0,1)] for j in range(3)]
for i,j in ((0,1),(0,2),(1,2)):
    for h in range(8):
        units.append([(i,j,h,1),(j,i,h,(-1 if h else 1))])
labels = {(i,j,h):n for n,unit in enumerate(units) for i,j,h,s in unit if i<=j}
norm = [1]*3+[2]*24


def twice(i,j):
    values = Counter()
    for l,r in ((i,j),(j,i)):
        for row,u,a,s in units[l]:
            for v,col,b,t in units[r]:
                if u==v:
                    h,c = octets[a,b]
                    values[row,col,h] += s*t*c
    out = {}
    for (x,y,h), val in values.items():
        if not val:
            continue
        check(values[y,x,h] == val*(1 if h==0 else -1),"Hermitian transpose")
        if x<=y:
            out[labels[x,y,h]] = val
    return out


C = {(i,j):twice(i,j) for i in N for j in N}


def axioms():
    # Full integral Jordan polarization on basis vectors. The uniform
    # factor 2 in each multiplication is harmless for these identities.
    for a,b,c in product(N, repeat=3):
        check(C[a,b].get(c,0)*norm[c] == C[b,c].get(a,0)*norm[a],"invariance")
    count = 0
    for a,b,c in combinations_with_replacement(N,3):
        for t in N:
            p = Counter()
            for i,j,k in ((a,b,c),(b,c,a),(c,a,b)):
                for r,m in C[i,j].items():
                    for w,v in C[k,t].items():
                        for s,h in C[r,w].items():
                            p[s] += m*v*h
                    for w,v in C[r,t].items():
                        for s,h in C[k,w].items():
                            p[s] -= m*v*h
            check(not any(p.values()),("Jordan identity",a,b,c,t))
            count += 1
    print("Invariant form and",count,"polarized operator columns verified over Z.")


def lin(*terms):
    col = {}
    for c,term in terms:
        for k,x in term.items():
            col[k] = col.get(k,ZERO)+c*x
    return {k:x for k,x in col.items() if x}


def vector(*pairs):
    return {i:Gaussian.cast(a) for i,a in pairs if a}


U = [vector((i,1)) for i in N]


def mul(a,b):
    out = {}
    for i,s in a.items():
        for j,t in b.items():
            factor = HALF*s*t
            for r,m in C[i,j].items():
                out[r] = out.get(r,ZERO)+factor*m
    return {r:c for r,c in out.items() if c}


def form(a,b):
    return sum((norm[i]*w*b.get(i,ZERO) for i,w in a.items()),ZERO)


def quad(a,b):
    return lin((2,mul(a,mul(a,b))),(-1,mul(mul(a,a),b)))


def comm(a,b,c):
    return lin((1,mul(a,mul(b,c))),(-1,mul(b,mul(a,c))))


x = vector((0,1),(1,-1))
y = vector((0,-1),(1,1),(3,1),(17,-2*I),(18,-2),(21,-2),(22,2*I))
z = vector((5,1),(11,1),(12,I),(23,I),(24,1))


def evaluate():
    z2 = mul(z,z)
    z3 = mul(z2,z)
    check(z2 == vector((0,1),(1,1),(17,I),(18,1),(21,-1),(22,I)), "Z^2")
    check(z3==z and not lin((1,mul(x,y)),(1,z2)), "f=0 and Z^3=Z")
    h = vector((11,1),(12,I),(15,I),(16,1),(19,-1),(20,-I),(23,I),(24,1))
    p,q,r = quad(y,quad(x,z)),quad(x,quad(y,z)),comm(y,x,z3)
    check(quad(x,z)==vector((5,-1)),"U_X Z")
    check(p == lin((2,U[5]),(2,h)), "U_Y U_X Z")
    check(q==vector((5,2),(9,8*I),(10,8)), "U_X U_Y Z")
    check(r==lin((-HALF,h)),"[L_Y,L_X] Z^3")
    g = lin((1,p),(-1,q),(4,r))
    check(g==vector((9,-8*I),(10,-8)), "g nonzero")
    check(not mul(g,g), "g square-zero at the point")
    v = vector((9,1),(10,I))
    check(form(g,U[10]) == -16*ONE,"rank-three pairing")
    check(not mul(v,v) and form(g,v) == -32*I, "rank-four pairing")
    print("X*Y + Z^2 = 0, g = -8i u9 - 8 u10, pairings -16 and -32i.")


def subalgebra():
    def four(i):
        return [vector((i+j,1),(i+j+1,I if j==0 else -I)) for j in (0,2,4,6)]
    A,B = four(11),four(19)
    w = vector((9,1),(10,-I))
    basis = [U[0],U[1],U[3],U[5]] + A+B+[w]

    def contained(v):
        for b in basis:
            i = min(b)
            check(b[i] == ONE,"basis pivot")
            v = lin((1,v),(-v.get(i,ZERO),b))
        return not v
    check(all(contained(a) for a in [x,y,z]),"point in subalgebra")
    for a,b in product(basis,repeat=2):
        check(contained(mul(a,b)), "closure")
    for j in range(4):
        check(mul(x,A[j]) == lin((HALF,A[j])), "first eigenvalue")
        check(mul(x,B[j]) == lin((-HALF,B[j])), "second eigenvalue")
        check(mul(U[3],A[j]) == lin((HALF,B[j])), "U3 first action")
        check(mul(U[3],B[j]) == lin((HALF,A[j])), "U3 second action")
        for k in range(4):
            check(not mul(A[j],A[k]) and not mul(B[j],B[k]),"isotropic blocks")
            val = (1 if j>=2 else -1) if k+j==3 else 0
            check(mul(A[j],B[k]) == lin((val,w)), "cross pairing")
        k = j^1
        check(mul(U[5],A[j]) == lin((((-1)**(j+1))*HALF,B[k])), "U5 first")
        check(mul(U[5],B[j]) == lin((((-1)**j)*HALF,A[k])), "U5 second")
    check(all(not mul(w,t) for t in basis[2:]),"annihilation by w")
    check(mul(z,B[3]) == lin((-HALF,A[2]),(-1,w)), "last direction")
    # Compute the derivative rank independently of the displayed generators.
    piv = {}
    for v,b in product((x,y,z),basis):
        row = mul(v,b)
        while row:
            i = min(row)
            if i not in piv:
                piv[i] = row
                break
            other = piv[i]
            row = lin((other[i],row),(-row[i],other))
    check(len(piv)==13,"surjectivity on S")
    print("13-dimensional subalgebra closed and restricted derivative onto.")


def nilpotent_certificate():
    data = [
        ((1,20),(5,13),1, {(1,5,6):1,(1,13,14):-1,(13,20,5):-1}, -16),
        ((1,23),(5,18),-1, {(1,5,6):1,(1,18,17):1,(18,23,5):-1},16),
        ((0,13),(1,14),-1, {(1,13,14):-1},0),
        ((0,18),(1,17),-1, {(1,18,17):-1},0),
        ((13,26),(16,20),-1, {(13,20,5):-1,(16,26,6):-1},0),
        ((16,23),(18,26),-1, {(16,26,6):1,(18,23,5):1},32),
    ]
    total, value = Counter(), ZERO
    for a,b,s,expected,column in data:
        cols = Counter()
        for p,q,t in ((a,b,1),(b,a,-1)):
            for i,j in product((0,1),repeat=2):
                for k,v in C[p[1-i],q[1-j]].items():
                    cols[p[i],q[j],k] += t*v
        entries = {key:v for key,v in cols.items() if key[0]<key[1] and v}
        check(entries==expected,("certificate row",a,b,entries))
        for key,h in cols.items():
            total[key] += s*h
        ad,bd = mul(U[a[0]],U[a[1]]),mul(U[b[0]],U[b[1]])
        val = 64*form(comm(ad,bd,U[3]),U[4])
        check(val==column*ONE,("eighths of functional",val))
        value += s*val
    check(not any(total.values()),"nonzero ideal coefficient")
    check(value==-64*ONE,"expected -8 before scaling by 8")
    print("Six-term functional kills every ideal column and takes value -8.")


def two_relations():
    # Weight (2,2,1). These are coefficient extractions, not evaluations.
    data = [
        ((5,11),(2,22),3,-1), ((0,5),(2,6),3,-1),
        ((3,11),(2,20),3,1), ((0,3),(2,4),3,1),
        ((5,23),(7,22),3,-1), ((3,23),(7,20),3,1),
        ((3,3),(19,19),4,-1), ((3,11),(2,12),0,-1),
        ((3,3),(12,19),0,1),
        ((3,20),(2,19),0,-1), ((11,20),(2,2),0,2),
        ((3,23),(7,19),4,-1), ((23,23),(7,7),4,-2),
        ((5,5),(21,21),4,-1), ((5,11),(2,14),0,1),
        ((5,5),(14,21),0,1), ((5,20),(2,21),0,1),
        ((5,23),(7,21),4,1)
    ]
    sums = [ZERO,ZERO]
    total = Counter()
    for idx,(p,q,t,s) in enumerate(data):
        for i,j in product(set(p),set(q)):
            for k,w in C[i,j].items():
                total["ab",k,sum(p)-i,sum(q)-j,t] += s*w
        for j in set(q):
            for k,w in C[j,t].items():
                total["bc",k,p,sum(q)-j] += s*w
        a,b = mul(U[p[0]],U[p[1]]),mul(U[q[0]],U[q[1]])
        sums[idx//9] += s*len(set(p))*len(set(q))*form(comm(a,b,U[t]),U[4])
    check(not any(total.values()),"nonzero test on the two product ideals")
    check(sums==[Q(7,2)*ONE,Q(1,2)*ONE],"two-relation values")
    print("Eighteen-term functional kills both product ideals and gives 7/2 + 1/2 = 4.")


def word_expansion():
    # Free associative operations with no reductions other than collecting
    # equal words. Compare the expansions of f, g and the three pairings.
    a,b,c,d = ({s:ONE} for s in "abcd")
    def prod(*terms):
        out = {"":ONE}
        for t in terms:
            ans = {}
            for i,z0 in out.items():
                for j,z1 in t.items():
                    ans[i+j] = ans.get(i+j,ZERO)+z0*z1
            out = {k:v for k,v in ans.items() if v}
        return out
    def dot(u,v):
        return lin((HALF,prod(u,v)),(HALF,prod(v,u)))
    def bracket(u,v):
        return lin((1,prod(u,v)),(-1,prod(v,u)))
    def left(u,v,w):
        return lin((1,dot(u,dot(v,w))),(-1,dot(v,dot(u,w))))
    def Uop(u,v):
        return lin((2,dot(u,dot(u,v))),(-1,dot(dot(u,u),v)))
    def cyclic(poly):
        out = {}
        for w,coef in poly.items():
            j = min(w[t:]+w[:t] for t in range(len(w)))
            out[j] = out.get(j,ZERO)+coef
        return {k:v for k,v in out.items() if v}
    f = lin((1,dot(a,b)),(1,dot(c,c)))
    z3 = dot(c,dot(c,c))
    g0 = lin((1,Uop(b,Uop(a,c))),(-1,Uop(a,Uop(b,c))))
    g = lin((1,g0),(4,left(b,a,z3)))
    ab = bracket(a,b)
    check(g==lin((1,prod(f,c,ab)),(-1,prod(ab,c,f))), "ideal identity")
    h = lin((1,prod(c,ab,d)),(-1,prod(d,ab,c)))
    val2 = prod(g0,d)
    val3 = prod(g,d)
    val4 = lin((1,val3),(4,prod(left(b,a,c),d,d,d)))
    for r,val in [(dot(a,b),val2),(f,val3),(lin((1,f),(1,dot(d,d))),val4)]:
        check(cyclic(val)==cyclic(prod(r,h)), "paired expansion")
    sh = prod(left(dot(a,a),dot(b,b),c),d)
    sh_factor = lin((HALF,bracket(b,lin((1,prod(a,bracket(c,d))),
                                        (1,prod(bracket(c,d),a))))))
    check(cyclic(sh)==cyclic(prod(dot(a,b),sh_factor)), "rank two commutator")
    def wedge(p):
        return sum((v*((-1)**sum(i>j for k,i in enumerate(w) for j in w[k+1:]))
                    for w,v in p.items()),ZERO)
    check(wedge(h)==4*ONE and wedge(sh_factor)==-4*ONE,"exterior coefficients")
    print("Associative ideal identity, three cyclic expansions and both signs verified.")


if __name__ == "__main__":
    axioms()
    evaluate()
    subalgebra()
    nilpotent_certificate()
    two_relations()
    word_expansion()
    print("PASS")
