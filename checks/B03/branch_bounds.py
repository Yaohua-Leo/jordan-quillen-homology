"""Rooted-to-cyclic bounds, using published special Jordan multiplicities
from arXiv:2609.08314, Appendix C, and the independent centroid calculations.
"""
from collections import defaultdict
from math import gcd
from pathlib import Path
import json,csv
from characters import parts,corners,shape,specht,horizontal
from centroid_characters import chi
root=Path(__file__).parent
data=json.loads((root/'special-appC.json').read_text())['data']
SJ={int(k):{tuple(map(int,z.split('-'))):m for z,m in v.items()} for k,v in data.items()}
assert [sum(specht(v)*z for v,z in SJ[j].items()) for j in range(8,13)]==[19047,174015,1761695,19565150,236416818]
def dihedral(lam):
    n=sum(lam)
    r=sum(chi(lam,(n//gcd(n,j),)*gcd(n,j)) for j in range(n))
    if n%2:r+=n*chi(lam,(2,)*(n//2)+(1,))
    else:r+=n//2*(chi(lam,(2,)*(n//2))+chi(lam,(2,)*(n//2-1)+(1,1)))
    assert r%(2*n)==0
    return r//(2*n)
def rooted(lam):
    n=sum(lam)
    return (specht(lam)+chi(lam,(2,)*(n//2)+(1,)*(n%2)))//2
def genuine(n):
    v={}
    for file in sorted(root.glob('flags*.csv')):
        with file.open(newline='') as f:
            for row in csv.DictReader(f):
                if int(row['flags'])!=n:continue
                if row["H1_upper"]!='0':continue
                a=tuple(map(int,row['partition'].split('-')))
                val=int(row["H0_mod_p"])
                assert v.get(a,val)==val
                v[a]=val
    return v
def gaps(n,report=True):
    J=genuine(n)
    lo={a:max(0,dihedral(a)-J[a]) if a in J else 0 for a in parts(n)}
    hi={a:dihedral(a) for a in parts(n)}
    iterations=0
    while True:
        it=0
        for v in parts(n-1):
            goal=rooted(v)-SJ[n-1].get(v,0)
            links=[l for l in parts(n) if v in corners(l)]
            for a in links:
                others=[b for b in links if b!=a]
                l=max(lo[a],goal-sum(hi[b] for b in others))
                h=min(hi[a],goal-sum(lo[b] for b in others))
                assert l<=h,(v,a,l,h)
                it+=int(l!=lo[a] or h!=hi[a])
                lo[a],hi[a]=l,h
        iterations+=1
        if it==0:break
    if report:
        print("Flags",n,"unresolved",sum(lo[t]!=hi[t] for t in lo),"passes",iterations,
              "degree-zero exact counts",len(J))
        for l in (shape(54111),shape(53211)):
            if l in lo:print(l,lo[l],hi[l])
    return lo,hi

if __name__=="__main__":
    for n in range(9,14):
        lo,hi=gaps(n)
        j=genuine(n)
        if len(j)==len(parts(n)):
            print("Rooted genuine dimension",sum(j[t]*specht(t) for t in j))
        if n in (9,10,11,12):
            print("Exceptional bounds",[(k,j[k]-dihedral(k)+lo[k],j[k]-dihedral(k)+hi[k]) for k in lo if j[k]-dihedral(k)+hi[k]>0])
