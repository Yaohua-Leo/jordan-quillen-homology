"""Compare rooted Jordan characters against the Kashuba--Mathieu Euler prediction.
The prediction is computed in power sums, independently of all Jordan ranks.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial
import csv
from branch_bounds import genuine,SJ,root
from centroid_characters import chi,parts,corners,specht
def predicted(nmax=13):
    # F=exp(-sum_r psi_r((1+t+t^-1)*A+B)/r).
    # nth log-derivative coefficient H[n]; for n>=2 first insert
    # lower-degree data only. The two missing virtual characters
    # are then forced by the external L(2) and L(0) multiplicities.
    T=[defaultdict(int) for _ in range(nmax+1)]
    L=[defaultdict(int) for _ in range(nmax+1)]
    T[0][(),0]=1
    data={}
    for n in range(1,nmax+1):
        z=T[n]
        for i in range(1,n+1):
            for (a,x),u in L[i].items():
                for (b,y),v in T[n-i].items():
                    if u and v:z[tuple(sorted(a+b,reverse=True)),x+y]+=Q(u*v,n)
        A,B={},{}
        for rho in parts(n):
            A[rho]=z[rho,1]-z[rho,2]+int(n==1)
            B[rho]=z[rho,0]-z[rho,1]
        for r in range(1,nmax//n+1):
            for rho in parts(n):
                w=tuple(r*x for x in rho)
                for i in (0,r,-r):
                    d=-n*(A[rho]+(B[rho] if i==0 else 0))
                    if not d:continue
                    L[n*r][w,i]+=d
                    if r==1:z[rho,i]+=Q(d,n)
        for rho in parts(n):
            assert z[rho,0]-z[rho,1]==0 and z[rho,1]-z[rho,2]==-int(n==1)
        G={t:sum(a*chi(t,r) for r,a in A.items()) for t in parts(n)}
        assert all(x.denominator==1 for x in G.values())
        data[n]={t:int(x) for t,x in G.items()}
    return data

def rooted(cyclic,n):
    return {t:sum(cyclic[v] for v in parts(n+1) if t in corners(v)) for t in parts(n)}

def fill(n,exceptional=False):
    m=genuine(n)
    if exceptional and n==14:
        base=0
        for name in root.glob("flags*.csv"):
            for row in csv.DictReader(name.open()):
                if row["flags"]!=str(n) or row["H1_upper"]=='0':continue
                t=tuple(map(int,row["partition"].split('-')))
                assert t in [(6,6,1,1),(6,4,4)] and int(row["H1_upper"])==1
                m[t]=int(row["H0_mod_p"])
                base+=1
        assert base==2
    return m

def display(nmax=12,save=False):
    pred=predicted(13)
    rows=[]
    for n in range(4,nmax+1):
        z=fill(n+1,True)
        assert len(z)==len(parts(n+1)),n
        J=rooted(z,n)
        dx={u:r-pred[n][u] for u,r in J.items() if r!=pred[n][u]}
        dims=sum(specht(u)*v for u,v in J.items())
        assert dims==sum(specht(t)*u for t,u in z.items())
        diff=sum(specht(u)*v for u,v in dx.items())
        if n in SJ:assert all(J[u]>=SJ[n].get(u,0) for u in J)
        print("n",n,"genuine",dims,"predicted",dims-diff,"discrepancy",dx)
        for u,v in J.items():
            s=SJ[n].get(u,0) if n in SJ else (v if n<8 else None)
            rows.append((n,'-'.join(map(str,u)),specht(u),v,pred[n][u],v-pred[n][u],
                         s,v-s if s is not None else None))
    if save:
        with (root/'rooted-characters.csv').open('w',newline='') as f:
            tab=csv.writer(f)
            tab.writerow(['arity','partition','Specht_dimension','Jordan','KM_prediction',
                          'Jordan_minus_KM','special_if_known','exceptional_if_known'])
            tab.writerows(rows)
    if nmax<13:print('Predicted n=13',sum(specht(t)*u for t,u in pred[13].items()))

if __name__=='__main__':
    import sys
    display(13 if '--complete' in sys.argv else 12,'--save' in sys.argv)
