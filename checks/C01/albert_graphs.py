"""Albert invariant tensors in degree five and exact graph ranks in degree six.

Run with Python 3.10+. Uses only the local scripts and the standard library.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, product
import csv
import verify_traces as vt
from albert_point import C, norm
from matrix_sizes import rank_pair


def vector_add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def reflect(x,a):
    u = 2*dot(x,a)
    d = dot(a,a)
    vt.check(u%d==0,"integral reflection")
    return sub(x,tuple(v*(u//d) for v in a))


def f4():
    # Root lattice coordinates times two. Long roots are twice (±e_i±e_j).
    simple = [(0,2,-2,0),(0,0,2,-2),(0,0,0,2),(1,-1,-1,-1)]
    omega = [(2,2,0,0),(4,2,2,0),(3,1,1,1),(2,0,0,0)]
    rho = (11,5,3,1)
    zero = (0,0,0,0)
    short = list(product((-1,1),repeat=4))
    short.extend(tuple(2*s*int(i==j) for i in range(4)) for j in range(4) for s in (-1,1))
    long = [tuple(2*(s*int(i==a)+t*int(i==b)) for i in range(4))
            for a,b in combinations(range(4),2) for s,t in product((-1,1),repeat=2)]
    positive = [r for r in short+long if dot(r,rho)>0]
    vt.check(len(positive)==24,"positive roots")
    def dimension(w):
        ans = Fraction(1)
        for a in positive:
            ans *= Fraction(dot(a,vector_add(w,rho)),dot(a,rho))
        return ans
    vt.check([dimension(a) for a in omega]==[52,1274,273,26],"fundamental dimensions")
    types = [zero,omega[3],omega[0],omega[2],vector_add(omega[3],omega[3])]
    def multiply(w):
        d = Counter()
        for mu in short+[zero,zero]:
            x = vector_add(vector_add(w,mu),rho)
            if any(dot(a,x)==0 for a in positive):
                continue
            s = 1
            while any(dot(a,x)<0 for a in simple):
                x = reflect(x,next(a for a in simple if dot(a,x)<0))
                s *= -1
            d[sub(x,rho)] += s
        vt.check(26*dimension(w)==sum(d[h]*dimension(h) for h in d),"tensor dimension")
        return d
    products = [multiply(w) for w in types]
    table = [[prod[h] for h in types] for prod in products]
    expected = [[0,1,0,0,0],[1,1,1,1,1],[0,1,0,1,0],[0,1,1,1,1],[0,1,0,1,1]]
    vt.check(table==expected,"F4 coefficient table")
    vt.check(sum(map(sum,table))==15,"fifth invariant dimension")
    third = Counter()
    for prod in products:
        third.update(prod)
    vt.check(sum(m*m for m in third.values())==70,"sixth traceless invariant dimension")
    print("F4 tensor decompositions and invariant dimensions through degree six verified.")


@lru_cache(None)
def forests(labels):
    if not labels:
        return ((),)
    f = []
    for m in range(len(labels)):
        for sublist in combinations(labels[1:],m):
            block = labels[:1]+sublist
            other = tuple(i for i in labels if i not in block)
            blocks = [(t,block[-1]) for t in vt.trees(block[:-1])] if m else [block]
            for t in blocks:
                f.extend((t,)+b for b in forests(other))
    return tuple(f)


def substitute(tree,labels):
    if isinstance(tree,int):
        return labels[tree]
    return tuple(substitute(t,labels) for t in tree)


def sampler():
    with (vt.HERE/"albert-tuples.csv").open(encoding="utf-8") as f:
        pts = [tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    vt.check(len(pts)==len(set(pts))==271,"six-letter samples")
    @lru_cache(None)
    def value(tree):
        if isinstance(tree,int):
            return [{args[tree]:1} for args in pts]
        left,right = map(value,tree)
        return [vt.lin(*[(m*n,C[i,j]) for i,m in a.items() for j,n in b.items()
                         if C[i,j]]) for a,b in zip(left,right)]
    @lru_cache(None)
    def trace(tree):
        if len(tree)==1:
            values = [sum(x for j,x in a.items() if j<3) for a in value(tree[0])]
        else:
            left,right = map(value,tree)
            values = [sum(m*norm[i]*b.get(i,0) for i,m in a.items())
                      for a,b in zip(left,right)]
        return {i:v for i,v in enumerate(values) if v}
    def evaluate(forest):
        ans = None
        for tree in forest:
            vals = trace(tree)
            if ans is None:
                ans = vals
            else:
                ans = {i:m*vals[i] for i,m in ans.items() if i in vals}
        return ans
    return evaluate


def evaluations():
    evaluate = sampler()
    T = tuple(range(6))
    ranks = tuple(vt.rank(evaluate(f) for f in forests(T[:i])) for i in range(1,5))
    vt.check(ranks==(1,2,5,16),("invariant forms on fewer slots",ranks))
    vt.check(vt.rank(evaluate(f) for f in forests(T))==271, "six-slot invariant basis")
    free = [evaluate(((tree,5),)) for tree in vt.trees(T[:-1])]
    vt.check(vt.rank(free)==55,"six-slot Jordan trace rank")
    fs = forests(T[:-1])
    vt.check(len(fs)==76, "five-slot products")
    result = {}
    for e in combinations(T,2):
        labels = (e,)+tuple(i for i in T if i not in e)
        result[e] = [evaluate(substitute(forest,labels)) for forest in fs]
        vt.check(vt.rank(result[e])==61,("five-slot invariant lower bound",e))
    print("The 76 trace products span a 61-dimensional space in each slot.")
    return result,free


def run(write):
    f4()
    columns,free = evaluations()
    cases = list(csv.DictReader((vt.HERE/"graphs.csv").read_text(encoding="utf-8").splitlines()))
    output = [["edges_0_based","ideal_rank","augmented_rank","detected","pairing_dimension"]]
    for i,line in enumerate(cases):
        edges = [tuple(map(int,e)) for e in line["edges_0_based"].split()]
        r,s = rank_pair((col for e in edges for col in columns[e]),free)
        desired = 55-int(line["rank_jordan"])
        vt.check(s-r==desired,(i,edges,r,s,desired))
        output.append([line["edges_0_based"],r,s,s-r,desired])
        if (i+1)%25==0:
            print("verified",i+1,"graphs",flush=True)
    vt.check(len(output)==157,"number of graphs")
    vt.save("albert-graphs.csv",output,write)
    print("All 156 weight-six pairing spaces detected. PASS")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write albert-graphs.csv")
    run(parser.parse_args().write)
