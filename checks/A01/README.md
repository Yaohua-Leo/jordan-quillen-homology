# Lie homology and Yoneda products for free Jordan algebras

This directory contains the verification supplement to [A01](../../papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf). The [standalone TeX source](../../papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex) is in the same folder as the paper. Build with XeLaTeX three times, or until the references stabilize. The source uses an internal bibliography and has no dependencies on private input files.

## Reading guide

| Question | Location |
| --- | --- |
| Where are the Koszul duality formulas? | Page 3, equations (1.6)–(1.9). The linked formula index is on page 6. |
| How are the chain, Tor and Ext models related? | Section 12.3, equations (12.4)–(12.13), including the degree-two endpoint. |
| Why must the Yoneda product precede projection? | Equation (12.14) and the weight-nineteen test in Sections 13–15. |
| What is the first adjoint third homology in arbitrary rank? | Theorems 1.1–1.2 and Sections 2–8 |
| Which arity-thirteen constituents are primitive? | Section 21, including the marked relation edge and the two-flag tests |
| What accounts for the discrepancy of two found by Dotsenko and Hentzel? | Sections 9–11 and Theorem 1.5 |
| How does the comparison fibre lead to the two Tor models? | Sections 2 and 12 |
| Does the marked four-class survive, and which products detect it? | Sections 13–15, especially Proposition 15.2 and Corollary 15.4 |
| How many weight splittings detect the invariant parent? | Section 16 and Theorem 1.8 |
| What cancels in weight 18? | Sections 14 and 17 |
| How much of each relation module is needed? | Section 18 and Appendix E |
| Which classes lift to central extensions? | Sections 19–20, especially Theorem 19.1 and Proposition 20.2 |
| Where is the comparison of product lengths, relation depths and central lifts? | Section 22 |
| How do the finite matrices, word certificates and lifting arguments work? | Appendices A–E |

The colour action is the change of the two Jordan generators. The other action is the external Lie algebra sl₂. The labels 20, 19, 18 and 17 count input letters. The homological degrees in the first three of these weights are 5, 4 and 3 along the marked chain of classes. The fourth class in weight 18 is a separate class. A tensor rank of 60 means rank after contraction against the dual of second homology.

The arity-thirteen adjoint third group has exactly one primitive Schur constituent, the shape (5,4,4). The first-arity calculation concerns two specified homological degrees. The complete low-weight comparison in Theorem 1.5 is for a plane. Partitions with more rows can survive in higher rank. The unpublished note with bibliography key `K` in the TeX source introduced the comparison fibre and relation tests. The paper specifies the chain used here by polarization and gives a criterion for any other proposed marked chain. No identification of a separate unpublished coefficient list is required.

## Running the checks

Use a 64-bit little-endian machine. Keep Python and C++ assertions enabled. The reference environment was Windows, CPython 3.14.3, NumPy 2.4.2, SciPy 1.17.1, python-flint 0.9.0, threadpoolctl 3.6.0, Clang 23.1.1 and TeX Live 2025. The C++20 compiler must support signed 128-bit integers. The Python dependencies are pinned in `binary/requirements.txt`. The scripts neither download data nor require an online service.

From the directory containing this file, select the runs needed.

```text
python -B verify.py --characters-only
python -B verify.py
python -B verify.py --direct --construction
python -B verify.py --binary
python -B verify.py --outer
python -B verify.py --plane
python -B verify.py --trees
python -B verify.py --all
```

* **Characters only** checks SHA-256, dimensions, the two binary Euler calculations, all 720 rank records and the syntax and index ranges of the listed minors. It needs only the Python standard library. The rank bounds are inputs at this level.
* **Default** adds the cyclic witnesses, the small Lie calculations, the top differentials for the two distinguished binary types, the initial marking, the integer certificates in weights 17 and 18, and the small coefficient calculations. It checks the weight-12 times weight-8 pairing by two routes and the secondary test in weight 18. The default tests the extra (5,5,1,1) pairing and the signed upper bounds. It does not rerun the rational zero test, the large rank bounds, the full initial marking equations, or the full outer contractions.
* **Direct** adds the two unmixed cyclic differentials on each of 183 blocks through eleven flags and the full pair of rational extensions for the (5,4,3) projection. **Construction** rebuilds the sparse rational section used in the search for the two integral cocycles and verifies its size and denominator bounds.
* **Binary** rebuilds the selected weight-19 and weight-20 complexes. This includes independent CPU checks of eight stored minors and the full chain and covector boundary equations for the marking.
* **Outer** reconstructs the ranks, double marking and adjacent contraction in weights 17 and 18, the four additional middle profiles of the invariant parent, and the full secondary cocycle test on 481,819 columns.
* **Plane** rebuilds the bounds on all two-row shapes in weights 8 through 19. **Trees** reconstructs all 496 cyclic blocks. **All** includes every preceding calculation. The options other than `--characters-only` can be combined.

The long reconstructions can require many hours. Run large jobs one at a time on a 64 GB host. Allow several gigabytes for intermediate files on the working drive. The programs use fresh temporary directories. The large bounds are reconstructed from the mathematical bases, without downloading or retaining the original dense differential matrices.

## Individual calculations

| Files | Purpose |
| --- | --- |
| `arity13/README.md`, `arity13/data/` | Cyclic tree algorithm, characters, minors, exceptional cycles and pairings. The local inventory covers this subsystem. |
| `products13/positive.py`, `products13/balanced_upper.py`, `products13/zero.py` | The additional integral pairing, two signed multiplicity bounds and two exact extensions on all fourteen-flag trees. |
| `bridge.py`, `binary/dimensions.py` | Binary word counts, predicted coefficients, direct Euler product, logarithmic recurrence and marking identities. |
| `binary/replay.py`, `binary/determinant.py`, `binary/marking.py` | The two distinguished highest-weight complexes and their actual marking map. Each accepts `--full`. |
| `binary/minors.json.gz`, `binary/minors20.json.gz`, `binary/marking.npz` | Ordered pivot indices, checksums and the mod-101 pair for the first marking. |
| `plane/ranks.py`, `plane/ranks.csv`, `plane/pivots.json.gz` | All 90 shapes and eight differential lengths. Each row uses source degree and colour highest weight. |
| `plane/sign_corner.py`, `plane/fold.py` | The marked substitution argument and the six variation ranks in Appendix C. |
| `outer/exact.py`, `outer/ambient_pairs.py`, `outer/verify17.py`, `outer/verify_product.py` | Integer word checks of the independent cocycles and cycles, the eight weight-17 classes and a cup-product primitive. |
| `outer/check.py --full`, `outer/pair.py` | Finite quotient ranks, the two successive contractions and a separate contraction from the fourth class of weight 18. |
| `outer/cupcheck.py`, `outer/cuts20.py` | The other five weight profiles of the invariant parent. Four use an augmented differential test. `outer/check.py --full --products` reuses the same freshly built bracket tables for these four cases. |
| `outer/bridge_layer.py`, `outer/layercheck.py` | Rational computations for vanishing through the second layer of the relation tensor. |
| `outer/depth_exact.py`, `outer/depth_coupled.py` | A 29-dimensional coefficient module, a ten-term cycle and conversion to the coupled basis. |
| `outer/depth18.py --full` | First-layer test for the separate fourth class in weight 18. |
| `outer/gauge.py`, `outer/bounds.py` | Reconstruct and bound the rational section. The search that found the supplied cocycles need not be repeated for their validation. |

For a targeted run of the differential in degree six, shape (11,8) in weight 19, use the following command.

```text
python -B plane/ranks.py --rebuild --weights 19 --colours 3 --degrees 6 --strict
```

The colour is the first part minus the second part. The optional `--strict` requires exactly the recorded pivot order and residue, in addition to rebuilding the rank bound. The ordinary reconstruction accepts any minor of the required order. All pivot indices are zero-based. In a row with no additional pivots, the order-zero determinant is one. The sum of local pivots and additional pivots is a lower bound until consecutive rank bounds and the chain dimension prove equality. The full chain widths in the article can differ from the quotient widths in the CSV.

For the integer checks in isolation, run the following inside `outer`.

```text
python -B exact.py
python -B ambient_pairs.py raw18.npz
python -B verify_product.py
python -B verify17.py
```

The signed integer arrays use the word encodings of Sections 14 and 17. The mod-101 arrays of the first and second markings have a different purpose. Their characteristic-zero interpretation requires the rank and lifting arguments in the paper.

## Optional acceleration

The default paths use the CPU. Set `CXX` if the compiler has a name other than `clang++`. On 64-bit Windows with Clang, the following commands build the optional local panel routine. They write a new library into the current directory.

```powershell
clang++ -std=c++17 -O3 -march=native -static -shared binary/panel.cpp -o panel.dll
$env:JQ_ACCEL = (Resolve-Path -LiteralPath './panel.dll').Path
$env:OPENBLAS_NUM_THREADS = '3'
python -B binary/eliminate.py
```

For NVIDIA acceleration, set `JQ_CUDA` to the directory containing compatible NVRTC, its builtins and cuBLAS libraries. The supplied kernels target compute capability 8.0 or newer. The mathematical argument uses exact residue operations. Accelerator timings and hardware are not inputs to any proof. On a memory-constrained host, `JQ_PANEL_WIDTH=2048` reduces the working storage of `binary/reduce.py`, including its plane mode. The separate script `outer/cuts20.py` accepts `--width`.

See `Verification.txt` for the checks performed on this release. The top-level `SHA256SUMS` covers the verification supplement. The article files may be rebuilt or edited independently.
