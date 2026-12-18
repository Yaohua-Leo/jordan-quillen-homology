# Jordan algebras and Quillen homology

[中文首页](README.md) · [Six-page reading guide](reader/Reading-guide.pdf) · [Nine papers and sources](papers/README.md) · [Download the 221-page collection](https://raw.githubusercontent.com/Yaohua-Leo/jordan-quillen-homology/main/reader/Jordan-homology-2026-12-18.pdf) · [Download the indexed 931-page manuscript](https://raw.githubusercontent.com/Yaohua-Leo/jordan-quillen-homology/main/monograph/Jordan-Quillen-Indexed.pdf)

A free Jordan algebra has vanishing higher Quillen homology. Its Tits–Allison–Gao Lie algebra nevertheless has higher ordinary Lie homology of the external types retained in the comparison. Where do these classes first appear? Which products detect them? Which lift through central extensions?

Start with the [comparison table in A01, p. 68](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=68). For an elementary introduction, try the [square-zero example in N02](notes/Jordan-DRep-Notes.pdf#page=18). These are research drafts over characteristic zero.

## Two different first occurrences

Let $J(V)$ be the free nonunital Jordan algebra and $\mathfrak g=\operatorname{TAG}(J(V))$. Write $A_j(V)$ for the multiplicity of the external adjoint $W=L(2)$ in $H_j^{\mathrm{CE}}(\mathfrak g;k)$ and $a_j(n)$ for its multilinear part in arity $n$.

**The first adjoint third group** occurs in arity 13. The four summands

$$
a_3(13)=[6,6,1]\oplus[6,5,1,1]\oplus[6,4,3]\oplus[5,4,4]
$$

have total dimension 16,016. Exactly $[5,4,4]$ is primitive. On three generators this accounts for three of the 39 adjoint copies. All four shapes disappear on a plane.

**On two generators** the first projected obstruction occurs in weight 19, in degree four. Its multiplicity space $(\det V)^9\otimes V$ has dimension two. This accounts for the discrepancy $262656-262658=-2$ of [Dotsenko and Hentzel](https://arxiv.org/abs/2507.00437). The first weight of the adjoint fourth group in higher rank remains open here.

The middle cut vanishes. A product of degrees one and three detects the class in the full Yoneda algebra. The third factor has external type $L(4)$ and disappears under projection. For the ordinary Lie envelope $A=U(\mathfrak g)$, use the weightwise dual in

$$
A^!_{\rm dg}=\mathbf R\operatorname{Hom}_A(k,k)\simeq(BA)^\vee\simeq C^\bullet_{\rm CE}(\mathfrak g;k).
$$

[The formula index](papers/PROOFS.md#a01) gives the homology, Tor and Ext identifications. [Equation (12.14)](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L3023-L3037) exhibits the effect of multiplying before projection.

## Where to read next

| Question | Reading route |
| --- | --- |
| The first obstruction, binary discrepancy and its products | [A01](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf), Theorems 1.1–1.10 and §§19–22 |
| Generator rank, growth and nilpotence | [B01](papers/B/01-Generators-and-Growth.pdf) and [B03](papers/B/03-Nilpotence-and-Two-Types.pdf), Theorems 1.1–1.2 |
| Left properness, PBW and minimal models | [B02](papers/B/02-Left-Properness-and-PBW.pdf) and [B04](papers/B/04-Minimal-Jordan-Operations.pdf) |
| Excision, scalar representations and descent | [B05](papers/B/05-Units-and-Excision.pdf), [B06](papers/B/06-Scalar-Representations.pdf) and [B07](papers/B/07-Ordinary-Descent.pdf) |
| A pointwise counterexample and exceptional targets | [C01](papers/C/Jordan-Derived-Traces.pdf), §§11, 13–16 and [exact checks](checks/C01/README.md) |

The [long manuscript](monograph/README.md) preserves its December 9 numbering. Use its [section directory](monograph/CONTENTS.md), [1,123 indexed statements](monograph/Statement-Index.csv) and [reading notes](monograph/README.md#reading-notes-and-updates). The [two teaching notes](notes/README.md) and [nine supplements](supplements/README.md) are available separately. The collection retains the individual page and theorem numbers of the nine current papers.

## Research with your own agent

Each prompt gives a starting case, precise sources and an evidence standard. Copy an English or Chinese block, work locally and review the result before deciding whether to share it.

| Prompt | First step | Discussion |
| --- | --- | --- |
| [Q1 · First weight on three generators](prompts/Q1.md) | Test three-row components below weight 19. | [#1](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/1) |
| [Q2 · Two successive central extensions](prompts/Q2.md) | Test sufficiency of the fourth filtration step. | [#2](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/2) |
| [Q3 · Generation by substitutions](prompts/Q3.md) | Compute a right-indecomposable multiplicity in arity 14. | [#3](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/3) |
| [Q4 · Matrix and Albert traces](prompts/Q4.md) | Test the two-dimensional kernel in the [worked pencil](checks/Q4/README.md). | [#4](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/4) |
| [Q5 · A minimal detecting target](prompts/Q5.md) | Bound the smallest nonsemisimple target for a seven-letter class. | [#5](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/5) |

[Precise questions](OPEN-PROBLEMS.md) · [All prompts](prompts/README.md) · [Contributing](CONTRIBUTING.md) · [Result template](contributions/TEMPLATE.md) · [Open pull requests](https://github.com/Yaohua-Leo/jordan-quillen-homology/pulls)

## Verification and status

Run from the repository root with Python 3.10 or newer. These commands use the standard library.

~~~sh
python -B -X utf8 tools/verify.py
python -B -X utf8 tools/examples.py
python -B -X utf8 tools/monograph.py 161.173
~~~

See [reproduction instructions](REPRODUCE.md) and the [verification packages](checks/README.md) for the distinction between checking records, verifying certificates and rebuilding large matrices. The [proof index](papers/PROOFS.md) links to 63 results, 21 formulas and 16 sections of the teaching notes.

This edition was assembled on 18 December 2026. The work used AI-assisted mathematical reasoning, drafting, calculation and review. The drafts have not undergone journal peer review or full formal verification. Cite the individual paper title, version, theorem number and Git commit. Please report errors in [Issues](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues).
