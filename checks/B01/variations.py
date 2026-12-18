"""Exact checks for the prefix operators and the growth calculation in Paper 01.
No third-party packages. Finite tests of the bound are cross-checks, not a
substitute for the proof for arbitrary weights.
"""
from fractions import Fraction as Q
from math import comb, prod, factorial
from itertools import combinations
from collections import defaultdict

if not __debug__:
    raise SystemExit('Use Python without -O.')


def poly(terms):
    result = defaultdict(Q)
    for word, coefficient in terms:
        result[word] += coefficient
    return {w: c for w, c in result.items() if c}


def add(*pairs):
    return poly((w, c*n) for n, f in pairs for w, c in f.items())


def homogenize(word, coeff=1):
    return {word: Q(coeff)}


def multiply(a, b):
    return poly((u+v, c*d) for u, c in a.items() for v, d in b.items())


def comm(a, b):
    return add((1, multiply(a, b)), (-1, multiply(b, a)))


def action(a, p):
    # Derivation part of a pair (d, f) with operator d + rho(f).
    return poly((w[:i]+v+w[i+1:], c*e)
                for w, c in p.items() for i, ch in enumerate(w)
                for v, e in a[int(ch=='y')].items())


def bracket(a, b):
    first = tuple(add((1, action(a, b[i])), (-1, action(b, a[i]))) for i in range(3))
    return first[:2] + (add((1, first[2]), (1, comm(a[2], b[2]))),)


def combine(a, b, n=-1):
    return tuple(add((1, u), (n, v)) for u, v in zip(a, b))


def rho(f, n=1):
    return ({}, {}, add((n, f)))


def verify_operators():
    x, y, xx, yy, xy, yx = map(homogenize, ['x','y','xx','yy','xy','yx'])
    mixed = add((Q(1,2), xy), (Q(1,2), yx))
    c = comm(x, y)
    bx = (xx, {}, homogenize('x', 3))
    by = ({}, yy, homogenize('y', 3))
    sx = ({}, mixed, homogenize('x', Q(3,2)))
    shear = ({}, xx, {})
    sx2 = ({}, {'xxy': Q(1,2), 'yxx': Q(1,2)}, homogenize('xx',Q(3,2)))
    assert bracket(shear,by) == tuple(add((2,f)) for f in sx2)
    assert bracket(bx,by) == rho(c,9)
    assert bracket(sx,rho(c)) == rho(add((2,multiply(x,c)),(-1,multiply(c,x))))
    assert combine(bracket(sx,bracket(sx,by)),bracket(sx2,by)) == rho(comm(x,c),6)
    delta = combine(bx,sx,-2)
    assert delta[2] == {} and action(delta,c)=={} and delta[0]==xx
    for j in range(1,33):
        word = multiply(homogenize('x'*j),c)
        assert bracket(delta,rho(word))==rho(multiply(x,word),j)
    print('Quadratic operator identities hold in the free word algebra.')
    print('Prefix recurrence checked directly for j = 1 through 32.')


def weyl(lam,r):
    a = tuple(lam)+(0,)*(r-len(lam))
    f = prod(Q(a[i]-a[j]+j-i,j-i) for i,j in combinations(range(r),2))
    assert f.denominator==1
    return f.numerator


def verify_growth():
    cases=0
    for r in range(3,10):
        start=[]
        for d in range(55):
            profiles=[(h, len(range(h+(h%2),d-h+1,2))) for h in range(d//2+1)]
            assert profiles[0][1]==1+d//2
            tensor=sum(comb(d-2*j+r-1,r-1)*comb(2*j+r-1,r-1)
                       for j in range(d//2+1))
            assert 2*tensor==comb(d+2*r-1,2*r-1)+(0 if d%2 else comb(d//2+r-1,r-1))
            a=b=0
            for h,m in profiles:
                old=weyl((d-h,h),r)
                marked=weyl((d-h+6,h+6,1),r)
                assert marked >= (r-2)*old
                a+=m*old
                b+=m*marked
            assert a==tensor and b>0
            if d<4: start.append(b)
            cases+=1
        print('rank',r,'first four Schur lower bounds',start,
              'asymptotic coefficient',Q(r-2,2*factorial(2*r-1)))
    assert cases==385
    print(cases,'rank and weight checks passed.')


if __name__=='__main__':
    verify_operators()
    verify_growth()
