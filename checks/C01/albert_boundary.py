"""A signed boundary certificate at the complement of a seven-cycle.

Rows are evaluation coordinates of six-slot F4-invariant multilinear forms
in the two marked-edge orbits. See albert_graphs.py for their injectivity.
The signs use a linear exterior ordering for two marked letters.
"""
from collections import Counter
import csv
from fractions import Fraction
from itertools import combinations
from math import lcm
import verify_traces as vt
import seven_letters as sev
from classify_seven import S, TO_CIRCLE
from albert_graphs import sampler, forests, substitute
from matrix_sizes import rank_pair


# Work in circle coordinates throughout, independently of the label ordering
# in the coefficient table for the subdivided K_3,3.
H = tuple(e for e in combinations(S,2) if 2 <= e[1]-e[0] <= 5)
MARK = 9


def represent(edge):
    i,j = edge
    if (j-i)%7 > 3:
        i,j = j,i
    d = (j-i)%7
    vt.check(d in (2,3),("edge",edge))
    # Move the first endpoint to 0 and list the marked slot last.
    rest = tuple(k for k in S if k not in (0,d))
    forward = {v:rest.index((v-i)%7) for v in S if v not in edge}
    backward = {v:rest.index((d-(v-i))%7) for v in S if v not in edge}
    forward[MARK] = backward[MARK] = 5
    return d,forward,backward


def signed_test():
    evaluate = sampler()
    def project(e,f):
        d,forward,backward = represent(e)
        a,b = evaluate(substitute(f,forward)),evaluate(substitute(f,backward))
        return {(d,j):v for j,v in vt.lin((1,a),(-1,b)).items()}
    return project


def boundary_columns(proj):
    # Select one representative of each cyclic orbit of two-edge matchings.
    for e,f in combinations(H,2):
        if set(e)&set(f):
            continue
        least = min(tuple(sorted(tuple(sorted((i-u)%7 for i in pair)) for pair in (e,f)))
                    for u in S)
        if (e,f)!=least:
            continue
        tail = tuple(i for i in S if i not in e+f)
        for forest in forests(tuple(range(5))):
            keep_e = proj(e,substitute(forest,(MARK,f)+tail))
            keep_f = proj(f,substitute(forest,(e,MARK)+tail))
            yield vt.lin((1,keep_f),(-1,keep_e))


def triangle_columns(proj):
    # r = sum [L_{e_ij},L_k] x_a on the single triangle 024.
    # Pair with x_b and multiply by a trace product on the final two slots.
    tri = 0,2,4
    for a,b in combinations([i for i in S if i not in tri],2):
        last = tuple(i for i in S if i not in tri+(a,b))
        for f in forests(last):
            col = {}
            for e in combinations(tri,2):
                k, = set(tri)-set(e)
                x = proj(e,((MARK,(b,(k,a))),)+f)
                y = proj(e,((MARK,(a,(k,b))),)+f)
                col = vt.lin((1,col),(1,x),(-1,y))
            yield col


def jordan_lift():
    # Invert the associative expansion of a paired tree on its image. The
    # sixth, distinguished slot is the one odd mark. There is no odd crossing.
    pivot = {}
    for t in vt.trees(tuple(range(5))):
        v = Counter(vt.bracelet((MARK,)+w) for w in vt.expansion(t))
        c = {t:Fraction(1)}
        while v:
            u = min(v)
            if u not in pivot:
                z = Fraction(1,v[u])
                pivot[u] = vt.lin((z,v)),vt.lin((z,c))
                break
            w,b = pivot[u]
            c = vt.lin((1,c),(-v[u],b))
            v = vt.lin((1,v),(-v[u],w))
    vt.check(len(pivot)==55,"free pairing lift")
    def lift(v):
        c = {}
        while v:
            u = min(v)
            vt.check(u in pivot,"non-Jordan term in the proposed trace")
            w,b = pivot[u]
            c = vt.lin((1,c),(v[u],b))
            v = vt.lin((1,v),(-v[u],w))
        return c
    return lift


def class_column(proj):
    # Open both marks of the two-chain, with opposite exterior signs.
    rows = {e:Counter() for e in H}
    for (e,f),z in zip(sev.MATCHINGS,sev.witness()):
        if not z:
            continue
        for h,t,c in sev.expand_marked(e,f,tuple(range(5))):
            # Here t is in local order [surviving mark, sorted original labels].
            w = tuple(MARK if not j else j-1 for j in t)
            edge = tuple(sorted(TO_CIRCLE[q] for q in h))
            rows[edge][vt.bracelet(w)] += c*z
    lift = jordan_lift()
    out = {}
    for edge in H:
        if not rows[edge]:
            continue
        original = next(h for h in sev.EDGES if tuple(sorted(TO_CIRCLE[i] for i in h))==edge)
        actual = tuple(TO_CIRCLE[j] for j in S if j not in original)
        for t,c in lift({k:v for k,v in rows[edge].items() if v}).items():
            col = proj(edge,((MARK,substitute(t,actual)),))
            out = vt.lin((1,out),(c,col))
    den = lcm(*(x.denominator for x in out.values()))
    vt.check(den==1,"integrality of the normalized double of the class")
    return {k:int(v) for k,v in out.items() if v}


def run():
    proj = signed_test()
    first,second = list(boundary_columns(proj)),list(triangle_columns(proj))
    z = class_column(proj)
    vt.check((len(first),len(second))==(532,12), "test sizes")
    a,b = rank_pair(first,[z])
    c,d = rank_pair(first+second,[z])
    print("Koszul columns and augmentation:",a,b)
    print("All boundary columns and augmentation:",c,d)
    vt.check((a,b,c,d)==(173,174,177,177),"signed class membership")
    with (vt.HERE/"albert-boundary.csv").open(encoding="utf-8") as file:
        weights = [(int(row["column"]),int(row["coefficient"]))
                   for row in csv.DictReader(file)]
    vt.check(len(weights)==len(set(i for i,h in weights))==173,"certificate size")
    vt.check(weights[0]==(-1,-8) and all(0<=i<544 for i,h in weights[1:]),
             "certificate indices")
    cols = first+second
    result = vt.lin(*((h, z if i==-1 else cols[i]) for i,h in weights))
    vt.check(not result,"integer relation on boundary columns")
    print("All 542 rows of the integer boundary certificate agree.")
    print("PASS")


if __name__=="__main__":
    run()
