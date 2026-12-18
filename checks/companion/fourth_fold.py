"""Rational fourth-power downsets and fold-idempotent traces at twelve flags.
Independent of the signed centroid. All ordinary products are over Q.
"""
from flint import fmpq as Q,fmpq_mat
from functools import cache
from itertools import combinations_with_replacement,product
from collections import defaultdict,Counter
from math import gcd,lcm
from time import monotonic
import sys
if not __debug__:raise SystemExit('Use without -O.')
targets=[(5,5,1),(6,4,1),(7,3,1),(8,2,1),(6,5,0),(7,4,0),(8,3,0),(6,3,2),(5,4,2)]
expected=[(16,10),(10,8),(3,2),(0,0),(1,1),(0,0),(0,0),(35,27),(68,42)]
def pair(a,b):
    return (a,b) if a<=b else (b,a)
def subtract(m,h):
    return (m[0]-h[0],m[1]-h[1],m[2]-h[2])

def combine(terms):
    row=defaultdict(int)
    for k,v in terms:row[k]+=v
    return {j:v for j,v in row.items() if v}

def elementary(rows,n):
    # Sparse entries are rational. First eliminate relations with short
    # supports. Later columns correspond to products of more balanced
    # factors. Keep the simplest left multiplications as basis elements.
    P={}
    for r in sorted(rows,key=len):
        row=r.copy()
        while row:
            i=max(row)
            z=row.pop(i)
            if i not in P:
                P[i]={j:-Q(v)/z for j,v in row.items()}
                break
            for j,w in P[i].items():
                t=row.get(j,0)+z*w
                if t:row[j]=t
                else:row.pop(j,None)
    free=[j for j in range(n) if j not in P]
    W=[]
    for j in range(n):
        if j not in P:W.append({j:Q(1)})
        else:W.append(combine((b,t*z) for k,t in P[j].items() for b,z in W[k].items()))
    # This tests all identities on the rational quotient and hence checks
    # the reverse dimension bound independently of the order of pivots.
    for row in rows:
        assert not combine((b,t*z) for k,t in row.items() for b,z in W[k].items())
    return free,W

def downset(caps):
    return sorted(set(a for m in caps for a in product(*(range(1+j) for j in m)) if sum(a)),
                  key=lambda u:(sum(u),u))
class Quotient:
    def __init__(self,caps):
        self.weights=downset(caps)
        self.ids={}
        self.words=[]
        self.deg=[]
        self.mul={}
        self.total=0
        self.work=0
        self.times=monotonic()
    def new(self,m,t):
        i=len(self.deg)
        self.ids[m].append(i)
        self.deg.append(m)
        self.words.append(t)
        return i
    def groups(self,m,r,start=0):
        if r==1:
            if m in self.ids:
                for j in self.ids[m]:
                    if j>=start:yield (j,)
            return
        for h,A in self.ids.items():
            if sum(h)>sum(m)-r+1:break
            if not A or A[-1]<start:continue
            e=subtract(m,h)
            if min(e)<0:continue
            for i in A:
                if i>=start:
                    for t in self.groups(e,r-1,i):yield (i,)+t
    def cup(self,a,b):
        return self.mul[pair(a,b)]
    def polar(self,m,key):
        def q4(a,b,c,d):
            for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
                for j,t in self.cup(x,y).items():
                    for k,u in self.cup(z,d).items():
                        yield key[pair(j,k)],t*u
        def jordan(a,b,c,d):
            for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
                for j,t in self.cup(x,y).items():
                    for k,u in self.cup(j,d).items():
                        yield key[pair(k,z)],t*u
        for q in self.groups(m,4):
            self.total+=1
            yield combine(q4(*q))
            for j,v in enumerate(q):
                if j and v==q[j-1]:continue
                self.total+=1
                yield combine(jordan(*(q[:j]+q[j+1:]),v))
    def step(self,m,verbose=False):
        self.ids[m]=[]
        if sum(m)==1:
            self.new(m,'xyz'[m.index(1)])
            return
        basis=list(self.groups(m,2))
        lookup={t:i for i,t in enumerate(basis)}
        rows=[v for v in self.polar(m,lookup) if v]
        self.work+=len(rows)
        if verbose:print('Begin',m,'columns',len(basis),'rows',len(rows),flush=True)
        F,W=elementary(rows,len(basis))
        fresh={i:self.new(m,basis[i]) for i in F}
        for i,v in enumerate(basis):
            self.mul[v]={fresh[j]:c for j,c in W[i].items()}
        if sum(m)>=10 or verbose:
            print(m,'raw',len(basis),'rows',len(rows),'final',len(F),
                  'elapsed',round(monotonic()-self.times,2),flush=True)
    def build(self,verbose=False):
        for m in self.weights:self.step(m,verbose)
        print('Dimensions',len(self.deg),'equations',self.total,'nonzero',self.work)
        print('Common denominator',lcm(*(int(v.q) for z in self.mul.values() for v in z.values())))
    def moves(self,i,context=()):
        t=self.words[i]
        if isinstance(t,str):
            if t=='z':yield context
            return
        a,b=t
        yield from self.moves(a,context+(b,))
        yield from self.moves(b,context+(a,))
    def pf(self,m):
        B=self.ids[m]
        if not B:return 0,0
        z=self.ids[(0,0,1)][0]
        S=[]
        for t in B:
            v={t:Q(1)}
            for path in self.moves(t):
                q={z:Q((-1)**(1+len(path)))}
                for a in path:
                    q=combine((k,w*x) for j,w in q.items() for k,x in self.cup(a,j).items())
                v=combine((*v.items(),*q.items()))
            assert set(v)<=set(B)
            S.append([v.get(k,0) for k in B])
        M=fmpq_mat(S)
        a=1+m[2]
        assert M*M==a*M
        t=sum(M[j,j] for j in range(len(S)))
        assert a*M.rank()==t
        return len(B),int(t)
def main():
    acc=[]
    for group in (targets[:7],targets[7:]):
        A=Quotient(group)
        A.build('--verbose' in sys.argv)
        for m in group:
            u=A.pf(m)
            print('Fold',m,u,flush=True)
            acc.append(u)
            assert u==expected[targets.index(m)]
    d={m:t//(1+m[2]) for m,(_,t) in zip(targets,acc)}
    print('All fold traces agree over Q.')
    assert d[5,4,2]-d[5,5,1]-d[6,3,2]+d[6,5,0]+d[7,3,1]-d[7,4,0]==2
    assert d[6,3,2]-d[6,4,1]-d[7,3,1]==4
    assert d[5,5,1]-d[6,5,0]-d[6,4,1]+d[7,3,1]==1
    assert acc[0][0]-acc[4][0]-acc[1][0]-1==4
if __name__=='__main__':main()
