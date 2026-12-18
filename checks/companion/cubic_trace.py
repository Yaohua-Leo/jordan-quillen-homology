"""Integer exterior expansion of (161.63)--(161.64)."""
from itertools import product
from collections import Counter
from fractions import Fraction
from local_cycles import sign
from characters import determinant
if not __debug__:raise SystemExit('Run without -O')

def U(a,t):
    return [(t+a.upper(),1),(a.upper()+t,-1)]

def Lx(z):
    return [(t,c) for w,c in z for t in ('x'+w,w+'x')]

def words():
    for (a,i),(b,j),(c,k) in product(Lx(U('x','z')),Lx(U('y','y')),U('z','y')):
        yield a+b+c,i*j*k
        yield b+a+c,-i*j*k

def contract(w):
    cut=w.index("X")
    w=w[cut:]+w[:cut]
    axes=[]
    old=[]
    for t in w:
        if t.isupper():axes.append(t.lower())
        else:old.append((len(axes)-1,t))
    assert len(axes)==3 and len(old)==5
    S=0
    for assignment in product(range(3),repeat=5):
        line=next((j for j in range(3) if assignment.count(j)==1),None)
        if sorted(Counter(assignment).values())!=[1,2,2]:continue
        # Singleton axis maps to (a u) wedge (u^2). Contract with the
        # squared covector of its colour supplied by the other axes.
        if {axes[line],old[assignment.index(line)][1]}!={'x','y'}:continue
        c=-sign(assignment)
        for (j,t),q in zip(old,assignment):
            if q==(j+2)%3:c=-c
        for j in range(3):
            if j==line:continue
            triple=[v for (_,v),q in zip(old,assignment) if q==j]+[axes[j]]
            if len(set(triple))!=3:c=0
            else:c*=sign(triple)
        S+=c
    # Independent check via exterior minors in fixed row order.
    minors=0
    for j in (axes.index('x'),axes.index('y')):
        cols=[]
        c=-1
        for h,x in enumerate(axes):
            if h==j:
                cols.append((h,'y' if x=='x' else 'x'))
            else:
                tail=sorted(set('xyz')-{x})
                c*=sign(tail+[x])
                cols.extend((h,t) for t in tail)
        M=[[int(t==u)*(-1 if h==(a+2)%3 else 1) for a,t in old] for h,u in cols]
        minors+=c*determinant(M)
    assert S==minors
    return ''.join(axes),S

if __name__=='__main__':
    counts=Counter()
    orders=Counter()
    for w,c in words():
        tag,a=contract(w)
        counts[c*a]+=1
        orders[tag]+=c*a
    ans=Fraction(sum(orders.values()),4**3*2**3*2**5)
    print(counts,orders,ans)
    assert counts=={0:56,-8:8} and orders=={'xyz':-32,'xzy':-32} and ans==Fraction(-1,256)
