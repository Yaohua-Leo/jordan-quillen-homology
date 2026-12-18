"""Ranks of the six corrected quadratic variations on reversible words."""
from collections import Counter
from itertools import product

if not __debug__:raise SystemExit("Keep assertions enabled.")
p=101
def representatives(n):
    for t in product('xy',repeat=n):
        u=''.join(t)
        if u<=u[::-1]:yield u

def variation(w,a,b):
    """Twice (d + 3 L_div d), on the distinct orientation sum of w.
    Here d sends a to the Jordan product of the two letters of b.
    """
    z=Counter()
    for u in set((w,w[::-1])):
        for i,c in enumerate(u):
            if c==a:
                for m in (b,b[::-1]):z[u[:i]+m+u[i+1:]]+=1
        for j in range(2):
            if b[j]==a:
                x=b[1-j]
                z[x+u]+=3
                z[u+x]+=3
    assert all(z[q]==z[q[::-1]] for q in z)
    return {q:c for q,c in z.items() if q<=q[::-1]}
def rank(n):
    piv={}
    for w,a,b in product(representatives(n-1),'xy',('xx','xy','yy')):
        d=variation(w,a,b)
        while d:
            j=max(d);v=d[j]
            if j not in piv:
                piv[j]={q:c*pow(v,-1,p)%p for q,c in d.items() if c%p}
                break
            for k,c in piv[j].items():
                x=(d.get(k,0)-v*c)%p
                if x:d[k]=x
                else:d.pop(k,None)
    m=sum(1 for _ in representatives(n))
    assert len(piv)==m==(2**n+2**((n+1)//2))//2
    return m
if __name__=='__main__':
    for n in range(2,8):print('Word length',n,'row rank',rank(n))
