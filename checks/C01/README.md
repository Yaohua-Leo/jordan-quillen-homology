# Derived traces of Jordan algebras and a counterexample in the Albert algebra

Research manuscript and reproducibility files, 15 December 2026. The PDF and the single LaTeX source contain the same article. No authorship or publication status has been assigned.

## Reading guide

| Question | Where to look |
| --- | --- |
| How do pairings, Jordan differentials and cyclic symbols fit together? | Theorem 3.2, Corollary 3.3 and Proposition 3.4 |
| When is the matrix size large enough? | Theorem 4.2 and Proposition 4.7 |
| Which classes are lost on passage to the derived special envelope? | Theorem 5.1 and Sections 7–9 |
| Can one target detect every class? | Theorem 5.4 for a source-dependent target and Theorem 16.1 for the obstruction to semisimple targets |
| What does the scalar trace see? | Theorems 5.3, 6.1 and 6.2 |
| How is the three-variable counterexample checked? | The Albert basis in Section 10 and Theorem 11.1. Corollary 11.2 allows both polynomials to vary |
| Where do the graph examples occur? | Sections 12–16. The seven-letter classification uses the component with each label once, modulo the Quillen transgression |

The pointwise condition in Problem (I)′ of Anquela, Cortés and Shestakov is used in Section 11. The identity condition (II)′ and the embedding question (III) are distinct. The manuscript does not claim an answer to either of them. No bibliographic priority or peer review is asserted.

## Rebuild the article

From [the paper directory](../../papers/C/Jordan-Derived-Traces.tex), run XeLaTeX until the references and contents stabilize. A typical clean build takes three passes.

```powershell
xelatex -halt-on-error -interaction=nonstopmode Jordan-Derived-Traces.tex
xelatex -halt-on-error -interaction=nonstopmode Jordan-Derived-Traces.tex
xelatex -halt-on-error -interaction=nonstopmode Jordan-Derived-Traces.tex
```

The bibliography and TikZ drawing are embedded. No external manuscript, network request, bibliography processor or shell escape is needed.

## Replay the arithmetic

From the directory containing the Python files, use Python 3.10 or newer. All scripts use the standard library.

```powershell
python -B run_all.py
```

The default mode only reads the supplied files. For the Albert counterexample alone run `python -B albert_point.py`. This verifies the seven triples defining the octonions, the polarized Jordan identity, trace invariance, the scheme-theoretic functionals, the two polynomial expansions and the formal lifting calculation's finite-dimensional linear algebra. It uses exact Gaussian rational arithmetic.

| File | Role |
| --- | --- |
| `verify_traces.py` | Rooted and marked tree ranks, the low-degree trace, matching homology, principal quadrics and all 156 six-vertex graphs |
| `matrix_sizes.py` | Finite matrix trace relations at sizes two and three |
| `albert_graphs.py` | Weyl character calculations, invariant tensor sampling and detection on all six-vertex graph types |
| `seven_letters.py` | Direct comparison of rooted and cyclic marked differentials, with the explicit class on the subdivided graph |
| `classify_seven.py` | Twenty-five graph comparisons, the 13,230 tests of the separating functional, the eight graph types and the one-edge specialization |
| `albert_boundary.py` | The two boundary spans and the 542-coordinate integer certificate for the complement of the seven-cycle |

The three fixed input files are `albert-tuples.csv`, `top-functional.csv` and `albert-boundary.csv`. Their sufficiency is checked by ranks or direct identities. The other CSVs are recomputed in memory and compared with the supplied tables. Only the table generators have a `--write` option. They overwrite their own output tables if that option is passed.

### Conventions

Graph labels start at zero. For example, `06` means the unordered pair of vertices 0 and 6. Treat label strings as text when importing CSVs. The empty edge field is the edgeless graph. In the top functional, `9` is a marked slot and the circle order is (0, 3, 4, 5, 6, 1, 2). In the boundary certificate column -1 denotes twice the projected cycle. All other columns use the enumeration in `albert_boundary.py`.

The finite calculations support Proposition 12.4, Theorem 12.5, Lemma 12.6, Theorem 15.1 and Theorems 16.1–16.2. They also check examples in other sections. The free arity-eight character input in Proposition 7.1 comes from the references cited there. The scripts check exact finite statements. They do not constitute a proof-assistant formalization of the general theorems.
