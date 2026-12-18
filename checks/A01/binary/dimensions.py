"""Exact weight counts, two-letter prediction, and numerical implications.
No dependencies. The matrix rank lower bounds are inputs here. Run replay.py
to reconstruct the matrices and prove those bounds.
"""
from collections import Counter
from functools import cache
from math import gcd,comb
if not __debug__:raise SystemExit('Keep assertions enabled.')

@cache
def words(a,b):
    n=a+b
    def fixed(f):
        return sum(comb(f,i)*comb((n-f)//2,(a-i)//2)
                   for i in range(min(a,f)+1) if (a-i)%2==0)
    d=comb(n,a);pal=fixed(n%2)
    neck=sum(comb(gcd(n,i),a*gcd(n,i)//n)
             for i in range(n) if a*gcd(n,i)%n==0)//n
    ref=pal if n%2 else (pal+fixed(2))//2
    return (d+pal)//2,(d-pal-neck+ref)//2

def dims():
    t=Counter({(0,0,0,0):1})
    def vector():
        def f(j,k,u):return t[19,k,u,j]
        return tuple(f(j,10,1)-f(j,11,1)-f(j,10,2)+f(j,11,2)
                     for j in range(1,13))
    out={}
    for n in range(1,20):
        for k in range(n+1):
            a,b=words(k,n-k)
            for u,r in [(-1,a),(0,a+b),(1,a)]:
                if not r:continue
                for (w,d,v,j),m in list(t.items()):
                    for i in range(1,min(r,(19-w)//n)+1):
                        t[w+n*i,d+k*i,v+u*i,j+i]+=m*comb(r,i)
        out[n]=vector()
        if n==14:
            def adjust(j):
                if j<2:return 0
                # Multiply the degree-four term of the old CE chains
                # by 36 copies of each of the new degree-15 types.
                s=0
                for x,dx in [(10,1),(11,-1)]:
                    for y,dy in [(1,1),(2,-1)]:
                        s+=sum(36*dx*dy*t[4,x-(15+i)//2,y-v,j-1]
                               for h in [1,3] for i in range(-h,h+1,2) for v in [-1,0,1])
                return s
            out['Q']=tuple(c+adjust(j) for j,c in enumerate(out[14],1))
    return out
def prediction():
    # Add one multidegree at a time to the simultaneous KM equations.
    a={};b={};f=Counter({(0,0,0):1})
    def coeff(h,k):
        return (-1)**k*comb(h,k) if h>=0 else comb(k-h-1,k)
    for n in range(1,20):
        for i in range(n+1):
            j=n-i
            a[i,j]=f[i,j,1]-f[i,j,2]+int(n==1)
            b[i,j]=f[i,j,0]-f[i,j,1]
            for exponent,v in [(a[i,j],1),(a[i,j]+b[i,j],0),(a[i,j],-1)]:
                if not exponent:continue
                for (x,y,t),c in list(f.items()):
                    if not c:continue
                    for k in range(1,(19-x-y)//n+1):
                        q=coeff(exponent,k)
                        if q:f[x+k*i,y+k*j,t+v*k]+=q*c
            assert f[i,j,0]==f[i,j,1] and f[i,j,1]-f[i,j,2]==-int(n==1)
    diff={w:(words(*w)[0],r) for w,r in a.items() if words(*w)[0]!=r}
    assert diff=={(9,10):(46252,46253),(10,9):(46252,46253)}
    assert (sum(words(i,19-i)[0] for i in range(20)),sum(a[i,19-i] for i in range(20)))==(262656,262658)
    assert words(10,9)[0]-words(11,8)[0]==8398 and a[10,9]-a[11,8]==8399
    print('Actual/predicted differences',diff)
def check():
    prediction()
    d=dims()
    for n in [11,14,'Q',19]:print(n,d[n])
    assert sum((-1)**j*c for j,c in enumerate(d[19],1))==1
    r={12:33,11:1595,10:21729,9:135589+22,8:467347+3439,
       7:981532+4196,6:1247816+6752,5:889778+13080,13:0}
    for j in range(5,13):
        assert r[j]+r[j+1]==d[11][j-1]
        print('degree',j,'rank bounds',r[j],r[j+1],'sum',d[11][j-1])
    # The large-factor filtration and the small CE checks imply
    # vanishing in degrees at least five also in Q.
    q5=sum((-1)**(j-5)*d['Q'][j-1] for j in range(5,13))
    assert q5==1025691
    print('Rank d5 on Q',q5)
    upper=d['Q'][3]-q5-(428686+12984)
    assert upper==1
    print('The cited minor bounds give the upper bound',upper)
    print('The full Euler coefficient and the vanishing results give the lower bound 1.')
if __name__=='__main__':check()
