# Q4 · The matrix kernel for a pencil of quadrics

[Question](../../OPEN-PROBLEMS.md#q4) · [Prompt](../../prompts/Q4.md) · [C01, Theorem 9.1, p. 25](../../papers/C/Jordan-Derived-Traces.pdf) · [Definitions and proof](../../papers/C/Jordan-Derived-Traces.tex#L2079-L2149)

Let $W=k^4$ in weight one, in characteristic zero, and take the relation space

$$
R=\langle x_1x_4+x_2x_3,\ 2x_2x_4+x_3^2\rangle.
$$

This example lies outside the principal and monomial cases. In the rescaled basis below, the matrix of a pencil member with coefficients $s,t$ has anti-diagonal $s$ and next anti-diagonal $t$. Its determinant is $s^4$. If $s=0$ and $t\ne0$, its rank is three. Every monomial quadric has rank at most two, so no change of variables makes this pencil monomial.

Run `python -B checks/Q4/pencil.py` from the repository root using Python 3.10 or later. The script uses the standard library and exact rational column reduction. It reads no numerical tables.

1. Identify $R$ with its symmetrized word image. After multiplying the first quadric by two, the two basis vectors have words `14+41+23+32` and `24+42+33`.
2. Use one orbit sum $t+t^{\rm rev}$ per reversal orbit in degree four, including twice each palindrome. These 136 sums give 272 domain columns, one copy per relation.
3. Send $r\otimes(t+t^{\rm rev})$ to the circular word class $[r(t+t^{\rm rev})]$. The 430 rows are six-letter orders modulo rotations and reversal. Passing from the reversal-fixed subspace to reversal coinvariants is an isomorphism in characteristic zero.
4. For $p_R$ keep two additional rows, one per relation. Repeated letters give zero. Otherwise both orientations give the same permutation sign in $\bigwedge^4W$.

The two ranks are

$$
\operatorname{rank} f_R=\operatorname{rank}(f_R,p_R)=234.
$$

Their difference is $\dim p_R(\ker f_R)$ by projecting the image of $(f_R,p_R)$ onto its first coordinate. Also $b_R=0$ since $\bigwedge^5 W=0$. Hence C01 identifies the weight-six matrix-trace kernel in size four with $R\otimes\bigwedge^4W$, of dimension two.

**Remaining question.** Construct the two Jordan pairing representatives by the lift in [C01](../../papers/C/Jordan-Derived-Traces.tex#L2145-L2148) and test their Albert traces in the scheme coordinate ring. This script gives no conclusion about those traces or about arbitrary relation spaces.
