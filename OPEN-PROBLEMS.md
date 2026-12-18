# Open problems · 开放问题

These five questions mark limits of the results in this collection. They do not assert priority or rule out progress elsewhere. Check the current literature and the linked discussion before claiming a solution. Unless a question specifies otherwise, work over a field of characteristic zero.

| Task | Objective | Local prompt | Discussion |
| --- | --- | --- | --- |
| [Q1](#q1) | Find the least weight in rank three and its Schur character. | [English / 中文](prompts/Q1.md) | [#1](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/1) |
| [Q2](#q2) | Prove the converse for two central steps or give a counterexample. | [English / 中文](prompts/Q2.md) | [#2](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/2) |
| [Q3](#q3) | Separate new generators from higher-weight substitutions. | [English / 中文](prompts/Q3.md) | [#3](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/3) |
| [Q4](#q4) | Test the size-four matrix target together with the Albert algebra. | [English / 中文](prompts/Q4.md) | [#4](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/4) |
| [Q5](#q5) | Find the least target dimension for a specified degree-one class. | [English / 中文](prompts/Q5.md) | [#5](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/5) |

Each problem admits partial results. State the exact range proved and give reproducible checks for any finite calculation. A rank modulo a prime gives a lower bound for the rational rank when the map and its lattices are justified. A nonzero residual dimension modulo a prime alone does not prove nonvanishing over the rationals.

## Q1

**The first adjoint fourth homology on three generators** · [Copy a prompt](prompts/Q1.md) · [Issue #1](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/1)

For $V=k^3$ let $J(V)$ be free and nonunital, $\mathfrak g(V)=\operatorname{TAG}(J(V))$, and $W=L(2)$ the external adjoint module. Determine the minimum

$$
m_3=\min\{m\mid\operatorname{Hom}_{\mathfrak{sl}_2}(W,H_4^{\mathrm{CE}}(\mathfrak g(V);k)_m)\ne0\}.
$$

Give the first $\mathrm{GL}_3$ character as well if possible. Here $m$ counts occurrences of the generators. Theorem 1.5 of A01 gives $m_3\le19$ by a split inclusion of a plane. Any earlier constituent visible on $V$ has **exactly three rows**. The weight-14 result for invariant fourth homology concerns a different external type.

**First calculation.** Start in weight four. Examine the bracket on two weight-one Lie factors and how its kernel constrains a four-cycle. For later weights isolate a three-row type and compute $d_5,d_4$ on its adjoint multiplicity. Explain any replacement of the full cyclic symbol quotient or any truncation of the Lie algebra. The supplied two-row computations do not cover this case.

**Evidence.** Show that the two ranks sum to the degree-four width for vanishing. To establish nonvanishing one option is a rational cycle paired nontrivially with a cocycle. A verified interval of vanishing would narrow the search even if the minimum remains undecided.

[A01 PDF](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf)

[A01 · Theorem 1.5, p. 3](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L270-L290) · [A01 · TAG bracket](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L529-L548) · [A01 · The plane calculation, pp. 31–33](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L2598-L2649) · [A01 · Open question, p. 68](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L5626-L5630)

[Labelled CE example](checks/A01/arity13/low_ce.py) · [Two-row records](checks/A01/plane/ranks.csv) · [Verification levels](checks/A01/README.md)

## Q2

**Lifting through two central extensions** · [Copy a prompt](prompts/Q2.md) · [Issue #2](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/2)

Consider an ordinary free Lie presentation $\mathfrak l=\operatorname{Lie}(U)\twoheadrightarrow\mathfrak g$ with $U$ finite-dimensional in weight one and homogeneous kernel $\mathfrak n\subseteq[\mathfrak l,\mathfrak l]$. Define $\mathfrak n^{(0)}=\mathfrak n$, $\mathfrak n^{(r+1)}=[\mathfrak l,\mathfrak n^{(r)}]$ and $\mathfrak g^{[r]}=\mathfrak l/\mathfrak n^{(r)}$.

Let $A=U_{\rm Lie}(\mathfrak g)$, $I$ its augmentation ideal and $N=\mathfrak n/[\mathfrak n,\mathfrak n]$. The right action on $N^{\rm r}$ is $m\cdot x=[m,x]$. Filter $N^{\rm r}\otimes_A N$ by the images $F^p$ of $(N^{\rm r}I^p)\otimes_A N$. Write $\mathcal P$ for the map from fourth Lie homology given by the two connecting homomorphisms of A01.

**Question.** Is the following equality always true in this graded setting?

$$
\mathcal P^{-1}(F^4)=\operatorname{im}\!\left[H_4^{\rm CE}(\mathfrak g^{[2]};k)\longrightarrow H_4^{\rm CE}(\mathfrak g;k)\right].
$$

A01 proves the inclusion from right to left and the corresponding equality for a single central step with $F^2$. The weight-19 class of depth three fails the $F^4$ hypothesis. The issue is whether a first lift can be chosen to admit a second lift.

**First calculation.** Work in one weight of a small homogeneous presentation. Compute the two subspaces in the same basis, imposing all relations in the balanced tensor product. A counterexample must certify membership in $F^4$ and exclude *all* second lifts, for instance via a class killed by cohomological pullback.

[A01 PDF](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf)

[A01 · The relation modules](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L2819-L2872) · [A01 · Four-word map](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L3064-L3091) · [A01 · Filtration](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L4416-L4431) · [A01 · Theorem 19.1, p. 55](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L4527-L4569) · [A01 · Question, p. 68](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L5632-L5636)

[Third-layer calculation](checks/A01/outer/depth_exact.py) · [Scope of that check](checks/A01/README.md)

## Q3

**Finite generation under Jordan substitutions** · [Copy a prompt](prompts/Q3.md) · [Issue #3](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/3)

Let $P=\mathrm{Jord}$ be the reduced Jordan operad. Its right module $a_3$ is the multilinear external adjoint third homology functor of the free Jordan algebra. Write

$$
Q(n)=a_3(n)\big/\langle\text{input substitutions of nonunary operations into lower arities}\rangle .
$$

Is $Q(n)$ zero for all sufficiently large $n$? Each arity is finite-dimensional and a nonunary substitution increases arity, so this is equivalent to finite generation under substitution and relabelling. For $n\ge7$, A01 identifies $Q(n)$ with the third homology in arity $n$ of the normalized operadic bar $B(\mathbf 1,P,\mathbf 1)$.

B01 gives nonzero terms in every weight starting at 13 on at least three generators. The higher classes used in its growth bound already arise by substitutions. The problem concerns the quotient by **all** input substitutions. Primitivity for the CE coproduct is a separate condition.

**First calculation.** Compute a multiplicity in $Q(14)$. Take all relabelled binary insertions into the known arity-13 group and determine their joint image, including any overlap. The bar description gives a second route. A finite computation can locate the next generators. A global answer needs a uniform upper bound or nonvanishing at unbounded arities.

[B01 PDF](papers/B/01-Generators-and-Growth.pdf) · [A01 PDF](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf)

[B01 · Theorems 1.1–1.2, p. 1](papers/B/01-Generators-and-Growth.tex#L123-L153) · [B01 · Marked cyclicity, p. 5](papers/B/01-Generators-and-Growth.tex#L459-L475) · [B01 · Scope of the growth bounds, p. 13](papers/B/01-Generators-and-Growth.tex#L1123-L1137) · [A01 · Proposition 2.1, p. 7](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L559-L595) · [A01 · Identities among relations](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L951-L1002)

[Growth checks](checks/B01/variations.py) · [Initial arity data](checks/A01/arity13/data/rooted.csv) · [What the checks establish](checks/B01/README.md)

## Q4

**Fixed trace targets for arbitrary quadrics** · [Copy a prompt](prompts/Q4.md) · [Issue #4](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/4)

Over an algebraically closed field of characteristic zero, let $W$ be finite-dimensional in weight one, $R\subseteq\operatorname{Sym}^2W$, and $J_R$ the free nonunital Jordan algebra on $W$ modulo the ideal generated by $R$. Do the traces to $M_4(k)^+$ and the split Albert algebra jointly detect every degree-zero, weight-six pairing class of $J_R$?

C01 proves joint detection for a single quadric and detection by the Albert target alone for quadratic monomial ideals. Its weight-six formula identifies the matrix kernel with

$$
K_R=\ker b_R\big/p_R(\ker f_R).
$$

It suffices to test the Albert trace on this quotient. The coordinate ring of the full representation scheme matters. Vanishing on points alone can miss nilpotent functions.

**First calculation.** Try the pencil spanned by $x_1x_4+x_2x_3$ and $2x_2x_4+x_3^2$ on four generators. Its nonzero members have rank four or three, so no change of basis can give a monomial basis. The matrix kernel has dimension two. Construct its pairing representatives and decide whether the Albert trace separates them. A counterexample for the displayed pair would leave the larger fixed-collection problem open.

**Reproducible starting point.** Run `python -B checks/Q4/pencil.py` with the Python standard library. The ranks of $f_R$ and $(f_R,p_R)$ over $\mathbb Q$ are both 234. Since $\bigwedge^5W=0$, the [calculation](checks/Q4/README.md) gives $K_R=R\otimes\bigwedge^4W$. The [script](checks/Q4/pencil.py) leaves Albert detection open.

[C01 PDF](papers/C/Jordan-Derived-Traces.pdf)

[C01 · Trace definition](papers/C/Jordan-Derived-Traces.tex#L400-L439) · [C01 · Theorem 9.1, p. 25](papers/C/Jordan-Derived-Traces.tex#L2079-L2149) · [C01 · Corollary 11.3, p. 31](papers/C/Jordan-Derived-Traces.tex#L2606-L2615) · [C01 · Theorem 12.5, p. 36](papers/C/Jordan-Derived-Traces.tex#L3035-L3059) · [C01 · Scope, p. 52](papers/C/Jordan-Derived-Traces.tex#L4348-L4355)

[Principal and graph calculations](checks/C01/verify_traces.py) · [Albert invariant evaluations](checks/C01/albert_graphs.py) · [Reference data](checks/C01/albert-graphs.csv)

## Q5

**The smallest target detecting the seven-letter class** · [Copy a prompt](prompts/Q5.md) · [Issue #5](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/5)

Work over an algebraically closed field of characteristic zero. In the original labels of C01 put $C=(0,3,4,5,6,1,2)$ and let $H$ be the complement of that seven-cycle. The algebra $J_H$ is free and nonunital on $x_0,\dots,x_6$ modulo the products $x_ix_j$ on the edges of $H$. Let $\xi_H$ be the image of the specified degree-one pairing class of the subdivided graph in C01, Section 13. It uses each label once.

Minimize $\dim B$ over finite-dimensional ordinary Jordan algebras $B$, with no unit required, carrying a nondegenerate invariant symmetric form $\beta$ such that

$$
T_{B,\beta}(\xi_H)\ne 0\qquad\text{in } \mathrm{HR}^{\rm Jord}_1(J_H;B).
$$

C01 rules out every semisimple target. With $D=J_H/(J_H)_{\ge7}$ it constructs a detector $D\ltimes D^*$ of dimension $2\dim D$.

**First calculation.** Try a smaller quotient of $D$ followed by its dual regular extension. Prove that the particular trace survives all relevant boundaries. Alternatively, exclude a class of small nonsemisimple targets by identities in the five unmarked factors. To prove a minimum, pair an explicit detector with a lower bound covering every smaller dimension.

[C01 PDF](papers/C/Jordan-Derived-Traces.pdf)

[C01 · Pairing trace](papers/C/Jordan-Derived-Traces.tex#L400-L439) · [C01 · Theorem 5.4, p. 16](papers/C/Jordan-Derived-Traces.tex#L1258-L1293) · [C01 · Graph and labels](papers/C/Jordan-Derived-Traces.tex#L3163-L3171) · [C01 · Cycle recipe](papers/C/Jordan-Derived-Traces.tex#L3364-L3390) · [C01 · Theorem 16.1, p. 48](papers/C/Jordan-Derived-Traces.tex#L4014-L4033) · [C01 · Question, p. 52](papers/C/Jordan-Derived-Traces.tex#L4355-L4360)

[Seven-letter cycle](checks/C01/seven-letter-cycle.csv) · [Class calculation](checks/C01/seven_letters.py) · [Albert boundary test](checks/C01/albert_boundary.py)

## Sharing a result

Use the [contribution guide](CONTRIBUTING.md) and [template](contributions/TEMPLATE.md) to prepare a local result under `contributions/Qn/<slug>/`, replacing `Qn` with the question ID. Public submission is optional and requires the contributor’s explicit choice. [All prompts](prompts/README.md) keep local preparation and publication separate.
