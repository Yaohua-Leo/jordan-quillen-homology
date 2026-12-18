"""Independent Albert evaluations for the [644] zero-chain lower bound.
Basis 0..2 is diagonal, followed by 1,e1,...,e7 on 12,13,23.
All products below are XY+YX. The cyclic pairing is the scalar part of tr(XY).
The four integer triples are specified in input_triples().
"""
import itertools as it
import numpy as np
from math import gcd
from cycles import sign
from combinatorics import determinant,shape,chi

P=1009
oriented=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
orig=(5,0,6,4,8,2,1,7)
variations=[('((..)(.(.(..))))','243015'),('(.((..)(.(..))))','435201'),
            ('(.(.(.(.(..)))))','031524'),('(.(.(.(.(..)))))','243015')]

def oct_table():
    data={}
    for a in range(8):
        data[0,a]=data[a,0]=(a,1)
        if a:data[a,a]=(0,-1)
    for a,b,c in oriented:
        for i,j,k in ((a,b,c),(b,c,a),(c,a,b)):
            data[i,j]=k,1
            data[j,i]=k,-1
    assert len(data)==64
    return data

def constants():
    octets=oct_table()
    letters=[{(i,i):(0,1)} for i in range(3)]
    for a,b in ((0,1),(0,2),(1,2)):
        for o in range(8):
            letters.append({(a,b):(o,1),(b,a):(o,(-1 if o else 1))})
    coords={(*k,v[0]):i for i,letter in enumerate(letters) for k,v in letter.items() if k[0]<=k[1]}
    table=np.zeros((27,27,27),dtype=np.int64)
    for i,li in enumerate(letters):
        for j,lj in enumerate(letters):
            for x,y in ((li,lj),(lj,li)):
                for (a,b),(u,f) in x.items():
                    for (c,d),(v,h) in y.items():
                        if b!=c or a>d:continue
                        w,z=octets[u,v]
                        if a==d and w:continue
                        table[i,j,coords[a,d,w]]+=f*h*z
    return table

C=constants()
U,V,O=np.nonzero(C)
val=C[U,V,O]
norm=np.array([1]*3+[2]*24)
if not __debug__:raise SystemExit("Run without -O")

def mul(a,b):
    """Vectorized integral Jordan product over F_1009."""
    a,b=np.broadcast_arrays(a,b)
    return np.stack([(a[...,U[O==j]]*b[...,V[O==j]]*val[O==j]).sum(axis=-1)
                     for j in range(27)],axis=-1)%P

def pairing(a,b):
    return (a*b*norm).sum(axis=-1)%P

def check_identities():
    # All labelled basis choices in the fully polarized identity,
    # using the commutator relation [L_ab,L_c]+...=0.
    assert np.array_equal(C,C.transpose(1,0,2))
    tri=C*norm
    assert np.array_equal(tri,tri.transpose(1,2,0))
    L=np.transpose(C,(0,2,1))
    for a,b,c in it.combinations_with_replacement(range(27),3):
        mat=np.zeros((27,27),dtype=np.int64)
        for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
            B=np.einsum('a,aij->ij',C[x,y],L)
            mat+=B@L[z]-L[z]@B
        assert not mat.any(),(a,b,c)
    print("Jordan identity and trace invariance verified on the basis over Z.")

def parse(pattern,labels):
    it0=iter(pattern)
    it1=iter(labels)
    def f():
        c=next(it0)
        if c=='.':return next(it1)
        assert c=='('
        a,b=f(),f()
        assert next(it0)==')'
        return (a,b)
    tree=f()
    assert next(it0,None) is None and next(it1,None) is None
    return tree

def eval_tree(t,values):
    if isinstance(t,int):return values[t]
    return mul(eval_tree(t[0],values),eval_tree(t[1],values))

def input_triples():
    # Each integer encodes 27 base-three digits, least significant
    # coordinate first. Subtract one from each digit.
    codes=[[118358325313,3052608695130,991332698823],
           [2412350259567,3827924341471,925986126730],
           [2760241410602,2973499757193,5769114594564],
           [4314770282781,5459296830145,7399844225742]]
    return np.asarray([[[a//3**i%3-1 for i in range(27)] for a in row]
                       for row in codes],dtype=np.int64)

def derivative(batch,T):
    out=np.zeros_like(batch)
    for labels in it.permutations(range(3)):
        args=[batch,*[batch[i:i+1] for i in labels],batch[:1],batch[:1]]
        out+=sign(labels)*eval_tree(T,args)
    return out%P

def primary():
    batch=input_triples().transpose(1,0,2)
    g=parse('(((..)(..))(.(.(..))))',orig)
    active=list(it.product(it.permutations(range(3)),repeat=3))
    mask=np.array([sign(a)*sign(b)*sign(c) for a,b,c in active])
    slots=np.array([a+b+c for a,b,c in active]).T
    data=batch[slots]
    origin=eval_tree(g,data)
    def deriv(gg,variation):
        if isinstance(gg,int):return data[gg],variation[gg]
        a,u=deriv(gg[0],variation)
        b,v=deriv(gg[1],variation)
        return mul(a,b),(mul(a,v)+mul(u,b))%P
    rows=[]
    for tree,seq in variations:
        variations0=derivative(batch,parse(tree,tuple(map(int,seq))))[slots]
        _,du=deriv(g,variations0)
        row=mask@(pairing(du,data[3])+pairing(origin,variations0[3]))%P
        rows.append(row.tolist())
    print("Albert matrix at the specified triples mod 1009:",rows)
    print("Determinant",determinant(rows)%P)
    assert determinant(rows)%P==755
    for a in (333,6611,644):
        lam=shape(a)
        m=sum(lam)
        s=sum(chi(lam,(m//gcd(m,j),)*gcd(m,j)) for j in range(m))
        if m%2:s+=m*chi(lam,(2,)*(m//2)+(1,))
        else:s+=m//2*(chi(lam,(2,)*(m//2))+chi(lam,(2,)*(m//2-1)+(1,1)))
        assert s==2*m*({333:0,6611:224,644:363}[a])
        print("Dihedral multiplicity",a,s//(2*m))

if __name__=='__main__':
    check_identities()
    primary()
