"""Upper bounds for two Specht multiplicities of the balanced quotient.

The sibling arity13 directory supplies the ordinary branch maps.
No signed-kernel basis or precomputed ranks are read.  The optional
--all flag includes three additional blocks of the same calculation.
"""
from collections import defaultdict
from pathlib import Path
import os
import sys

if not __debug__:
    raise SystemExit("Keep Python assertions enabled.")
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "JORDAN_BLAS"):
    os.environ[name] = "2"

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "arity13"))

import scipy.sparse as sp
import centroid as ce
from combinatorics import centroid, jordan, multiplicity, pleth, shape

def signed_term(space, bases, sizes, middle, a, b):
    """One trivalent resolution. Transport its origin from the middle."""
    branches = (middle, a, b)
    arms = ce.recenter(branches, sizes)
    source, _, tree = ce.decorate(arms, sizes)
    if len(arms) == 2:
        # The first half contains the middle vertex before sorting.
        sign = 1 if tree[0] == arms[0] else -1
    else:
        # A step is required exactly when a paired branch exceeds six.
        sign = -1 if max(ce.weight(t, sizes) for t in branches) > 6 else 1
    value = bases[source]
    layout = source
    for j, split in ce.decompose(sizes, tree):
        value = ce.mod(space.transfer(layout, j, split) @ value)
        if split is None:
            layout = ce.slot_perm(layout, j)
        else:
            layout = layout[:j] + split + layout[j + 1:]
    assert layout == sizes
    return source, (sign, value)

def check(tag, expected):
    lam = shape(tag)
    space = ce.Space(lam)
    assert sum(lam) == 12 and ce.p == 101
    bases = {}
    for s in space.shapes(0):
        H = space.sym(s, sign=(0, 1) if len(s) == 2 else None)
        bases[s] = ce.basisproj(H)[0]
    vertex = sum(F.shape[1] for s, F in bases.items() if len(s) == 3)
    edge = bases[6, 6].shape[1]
    assert vertex == multiplicity(lam, centroid(12)[0])
    assert edge == multiplicity(lam, pleth(11, jordan(6)))

    rows = []
    for s in space.shapes(1):
        for i, size in enumerate(s):
            if i != s.index(size):
                continue
            # One J_i for each distinct middle size; no subtraction.
            groups = defaultdict(list)
            for a, b in ce.pairings(tuple(j for j in range(5) if i != j)):
                label, term = signed_term(space, bases, s, i, a, b)
                groups[label].append(term)
            rows.append(sp.hstack([
                ce.sparse_sum(groups[t]) if t in groups else
                sp.csr_matrix((len(space.ids(s)), F.shape[1]), dtype=ce.D)
                for t, F in bases.items()]))
    A = sp.vstack(rows, format="csr")
    assert A.shape[1] == vertex + edge
    rank = ce.matrix(A.toarray()).rank()
    result = vertex, edge, A.shape[0], rank, vertex + edge - rank
    print(tag, *result, flush=True)
    assert result == expected

if __name__ == "__main__":
    print("shape vertex edge equations rank upper_bound")
    check(651, (344, 149, 5518, 493, 0))
    check(543, (526, 268, 7782, 792, 2))
    if "--all" in sys.argv:
        check(66, (58, 16, 817, 73, 1))
        check(633, (417, 215, 6466, 628, 4))
        check(5511, (345, 165, 5110, 506, 4))
