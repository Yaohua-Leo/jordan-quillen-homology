# Calculations for Paper 01

Python 3.10 or later is sufficient. The four programs use the standard library. Run from this directory with assertions enabled. The matching text files are the recorded outputs.

```text
python -B fourth_power.py
python -B sign_corner.py
python -B four_points.py
python -B variations.py
```

| Paper | Program | Result and use |
| --- | --- | --- |
| Lemma 3.1 | [fourth_power.py](fourth_power.py) | Reduces eleven polarized identities and six overlaps over the rationals. No word of length twelve avoids all leading words. This gives the required upper bound without assuming confluence. |
| Lemma 3.2 | [sign_corner.py](sign_corner.py) | Checks the seven-coordinate functional on all 133 normalized triples of bidegree (3,2). Its evaluations on the derivative and on right multiplication both equal −1. |
| Lemma 6.2 | [four_points.py](four_points.py) | Reconstructs 66 coordinates, 312 balance tests, 1,248 idempotent checks and 324 positive commutator checks. The 264 nonzero balance rows have rational rank 65. The 24 polynomial coefficients give the negative Vandermonde. |
| Lemma 5.1 and Proposition 8.1 | [variations.py](variations.py) | Expands the required derivation and multiplication commutators over the rationals. Checks the prefix recurrence at exponents 1 through 32, and the dimension inequalities and generating-function coefficient at 385 pairs of ranks and weights. |

The finite growth checks cover ranks 3 through 9 and offsets 0 through 54. The uniform proof is in Section 8. The starting character in equation (1.2) comes from [the earlier companion](../../supplements/Jordan-Homology-Obstructions.pdf). The corner calculation for the Beck algebra comes from [Paper 06](../../papers/B/06-Scalar-Representations.pdf).
