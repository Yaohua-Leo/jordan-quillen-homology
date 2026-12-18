"""Small examples from the papers. Standard library only, no file writes."""
from collections import Counter
from math import factorial, prod, comb
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHECKS = ROOT / "checks"
if not __debug__:
    raise SystemExit("Leave assertions enabled.")


def read(path):
    with (CHECKS/path).open(encoding="utf-8-sig", newline="") as s:
        return list(csv.DictReader(s))


def hook_dimensions(shape, rank):
    """Dimension of the Specht module, followed by the Schur functor at rank r."""
    boxes = [(i, j) for i, length in enumerate(shape) for j in range(length)]
    hooks = prod(shape[i]-j+sum(n>j for n in shape[i+1:]) for i,j in boxes)
    assert factorial(len(boxes)) % hooks == 0
    numerator = prod(rank+j-i for i,j in boxes)
    assert numerator % hooks == 0
    return factorial(len(boxes)) // hooks, numerator // hooks


def arity_thirteen():
    # View the two multiplicity tables independently of the geometric proof.
    shapes = [(6,6,1), (6,5,1,1), (6,4,3), (5,4,4)]
    values = [hook_dimensions(lam, 3) for lam in shapes]
    assert values == [(1287,21), (5720,0), (6435,15), (2574,3)]
    assert all(hook_dimensions(lam, 2)[1] == 0 for lam in shapes)
    assert [sum(v) for v in zip(*values)] == [16016,39]
    branched = []
    for parent in [(6,6,1,1), (6,4,4)]:
        for i,n in enumerate(parent):
            if n > (parent+(0,))[i+1]:
                child = parent[:i]+(n-1,)+parent[i+1:]
                branched.append(tuple(k for k in child if k))
    assert Counter(branched) == Counter(shapes)
    print("A01 §§1,7   Multilinear 16016. Two generators 0, three generators 39.")


def binary():
    # Reversal-fixed words are determined by the first ceil(n/2) letters.
    n = 19
    reversible = (2**n+2**((n+1)//2))//2
    specht,schur = hook_dimensions((10,9),2)
    assert reversible == 262656 and specht == comb(19,9)-comb(19,8) == 16796
    # The predicted dimension is an input here. checks/A01/bridge.py derives it.
    assert reversible - 262658 == -schur == -2
    assert hook_dimensions((10,10),2)==(16796,1)
    print("A01 §§9–11   Reversible words 262656. Actual minus predicted -2.")


def quotient():
    # Use the first-factor partitions in Theorem 16.2. Each has external type L(4).
    first = [(1,1),(3,),(3,1),(3,2),(3,3),(6,6)]
    shapes = [tuple(10-i for i in reversed(lam+(0,)*(2-len(lam)))) for lam in first]
    assert shapes == [(9,9),(10,7),(9,7),(8,7),(7,7),(4,4)]
    m = sum(hook_dimensions(lam,2)[1]*5 for lam in first)
    dims = (1,6,m,m,6,1)
    assert m == 60 and sum(dims) == 134
    support = {sum(s) for s in first}
    assert all(19-i not in support for i in support)
    assert {i for i in support if 18-i in support} == {6,12}
    print("A01 §16      Six allowed splits. Quotient dimensions",dims,"sum",sum(dims))


def two_ledgers():
    # These are arithmetic and correspondence checks on stored ranks.
    def merge(path, key, columns):
        result = {}
        for row in read(path):
            k = (int(row[key]), row["partition"])
            assert k not in result
            result[k] = tuple(int(row[c]) for c in columns)
        return result
    main = merge("A01/arity13/data/cyclic.csv","flags",
                 ("specht_dimension","cyclic_Jordan","first_homology","rank_one","rank_two","one_vertices"))
    old = merge("companion/cyclic-characters.csv","flags",
                ("Specht_dimension","Jordan_cyclic","low_relation_H1","first_rank","second_rank","middle_width"))
    assert main==old and len(main)==496
    assert all(w-a-b==h for _,_,h,a,b,w in main.values())
    assert {k for k,v in main.items() if v[2]}=={(14,"6-6-1-1"),(14,"6-4-4")}
    both=("Jordan","KM_prediction","Jordan_minus_KM")
    rooted=merge("A01/arity13/data/rooted.csv","arity",both)
    old=merge("companion/rooted-characters.csv","arity",both)
    assert len(old)==366 and old=={k:v for k,v in rooted.items() if k[0]>=4}
    print("A01 and S09  496 cyclic and 366 common rooted records agree.")


def associative_words():
    # C01, Theorem 11.1. Use 2*f to work with integer coefficients throughout.
    # This checks only the associative expansion. The Albert part is in albert_point.py.
    f2 = {"xy":1, "yx":1, "zz":2}
    comm = {"xy":1, "yx":-1}
    product = Counter()
    for p,a in f2.items():
        for q,b in comm.items():
            product[p+"z"+q] += a*b
            product[q+"z"+p] -= b*a
    g = Counter({"yxzxy":1,"xyzyx":-1})
    for q,b in comm.items():
        g["zzz"+q] += b
        g[q+"zzz"] -= b
    assert product==Counter({w:2*c for w,c in g.items()})
    print("C01 §11      Associative expansion verified on noncommuting words.")


if __name__ == "__main__":
    arity_thirteen()
    binary()
    quotient()
    two_ledgers()
    associative_words()
    print("These checks cover selected identities and stored data, not the general proofs.")
