"""Integral descent of the two-flag formula on local attaching cycles.
For four old labels only the orientation of the internal edge matters.
For five old labels each middle-leaf sum J_i is a relation in the
oriented trivalent quotient used in the nonvanishing argument.
"""
from cycles import qsplit,sextic,order,node,checks
from collections import Counter,defaultdict
from itertools import combinations
if not __debug__:raise SystemExit('Use without -O.')

def center(arms,n):
    z=1
    while True:
        a,b,c=sorted(arms,key=lambda t:len(order(t)))
        r=len(order(c))
        if n>2*r:
            assert n==5
            u=tuple(sorted((tuple(sorted(order(b))),tuple(sorted(order(c))))))
            return z,(a,u)
        if n==2*r:
            assert n==4
            x,y=tuple(sorted(order(node(a,b)))),tuple(sorted(order(c)))
            return (z if x<y else -z),tuple(sorted([x,y]))
        z=-z
        arms=(*c,node(a,b))

def test(cycle,n):
    checks(cycle)
    nonempty=0
    for a,b in combinations(range(n+2),2):
        coeff=Counter()
        for (i,rest),z in cycle.items():
            v=(i,*rest)
            if a not in v or b not in v:continue
            if i not in (a,b):continue
            s,t=center([u for u in v if u not in (a,b)],n)
            coeff[t]+=s*z*(1 if i==a else -1)
        nonempty+=int(bool(coeff))
        if n==4:assert not any(coeff.values())
        else:
            mid=defaultdict(list)
            for (u,k),s in coeff.items():
                if s:mid[u].append(s)
            for u,row in mid.items():
                assert len(row)==3 and len(set(row))==1,(a,b,u,row)
            direct={u:row[0] for u,row in mid.items()}
            if (a,b)==(0,1):assert direct=={2:4}
            if (a,b)==(0,3):assert direct=={2:2,1:-2}
            if (a,b)==(3,4):assert not direct
    print(n+2,'flags, mark choices tested', (n+2)*(n+1)//2,'nonempty before reduction',nonempty)
if __name__=='__main__':
    test(qsplit((0,1,2),(3,4,5)),4)
    test(sextic(),5)
