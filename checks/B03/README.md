# Calculations for Paper 03

The commands below use only this directory. The driver resolves all paths relative to its own file. Run from a writable unpacked copy, with assertions enabled. [requirements.txt](requirements.txt) gives the Python package versions used for these calculations.

```text
python -B verify.py --witnesses
python -B verify.py
python -B verify.py --full
```

The first command checks the integral syzygies and all four lists of pairings for the determinant. The second adds the small labelled complexes, shape elimination, low operator relations, branch bases, skew-tableau checks and rank arithmetic. The last command additionally rebuilds the class-six quadratic row and the four class-five matrices in a fresh temporary directory. The large matrices need substantial memory. The reference machine had 64 GB of RAM. Run the large tests one at a time.

## Exact computations and ranks

| Paper | Programs and data | What is checked |
| --- | --- | --- |
| Theorem 2.2 | [low_adjoints.py](low_adjoints.py) | Builds labelled adjoint CE chains through length five on at most six inputs. Both successive rank sums attain the middle dimensions. |
| Lemma 3.1 | [low_roots.py](low_roots.py) | Rational branch embeddings and integer composites of every low root column. The combined ranks are 10 and 165. |
| Lemma 3.2 | [shape_elimination.py](shape_elimination.py) | Fraction-free rational reduction. At weights fourteen and fifteen all 113 and 121 unlabelled shapes are killed. Four shapes remain in the preliminary test in weight thirteen. |
| Proposition 3.3 | [cutoff.py](cutoff.py), [local_cycles.py](local_cycles.py), [cutoff5.csv](cutoff5.csv) | Rebuilds the rooted low maps. The four multiplicity widths are 2,732, 9,101, 11,055 and 4,157 in paper order. The modulo 101 ranks attain all four widths. |
| Lemma 4.2 | [operator_relations.py](operator_relations.py), [low_arms.py](low_arms.py) | Compares polarized operator relations with the independent action on a marked word. The minimal multiplicity dimensions in weights three through six are 1, 3, 10 and 45. |
| Proposition 4.3 | [true_cut.py](true_cut.py), [cutoff_ledger.py](cutoff_ledger.py) | Builds the quadratic projection in genuine Jordan coordinates. The five cumulative rank lower bounds in paper order are 413, 151, 726, 1,887 and 1,643. |
| Lemma 5.1 | [native661.py](native661.py), [native661-witness.txt](native661-witness.txt) | Verifies three independent integer functionals on 61,596 coordinates against 105,117 quintic columns, 129,635 sextic columns and two lists of 53,919 replacements. |
| Lemma 5.2 | [beck_relations.py](beck_relations.py), [binary-syzygies.json](binary-syzygies.json), [lowerings.py](lowerings.py) | Both first-letter rows vanish integrally. Projection of the three marked cycles gives the required 4, 9 and 15 independent classes after dividing by simple lowerings. |

The files [five.txt](five.txt) and [six.txt](six.txt) record the two large reconstructions. [integral.txt](integral.txt) records both integral witness tests. The remaining small text files record individual runs. Timings are machine dependent. In `binary-syzygies.json` each triple consists of a zero-based relation index, a word representing the sum of both orientations even for a palindrome, and its integer coefficient. In `native661-witness.txt` the four words are the symmetric triple followed by the distinguished word. The last three integers are functional values.

The CSV files beginning with `flags` carry precomputed character inputs through thirteen flags, cross-checked against the [earlier companion](../../supplements/Jordan-Homology-Obstructions.pdf). The reconstruction does not repeat the full first-arity computation of that paper. The auxiliary file `special-appC.json` is a published special-character table used by the shared branch routines. The rank tests here use genuine Jordan modules for the tails. Helper modules for other optional modes can contain checks outside the assertions of this article. The supported entry point is `verify.py`.

## Optional acceleration

The reference reconstruction used the host panel implementation. The Python-only driver can also use FLINT directly without the optional library. On Windows with Clang and a suitable OpenBLAS installation, the following builds the panel library outside the paper directory for the current shell.

```powershell
$panel = Join-Path ([System.IO.Path]::GetTempPath()) ("jordan-panel-" + [guid]::NewGuid().ToString("N") + ".dll")
clang++ -std=c++17 -O3 -march=native -static -shared panel.cpp -o $panel
$env:JQ_ACCEL = $panel
$env:JORDAN_BLAS = '5'
$env:OPENBLAS_NUM_THREADS = '5'
python -B modrank.py
python -B verify.py --full
```

The native kernel uses exact bounded integer-valued floating-point products for modular arithmetic. [panel-test.txt](panel-test.txt) records comparisons with FLINT. The full reconstruction reported here used host computation. Neither an NVIDIA driver nor a compiled library is needed for the small certificate checks.
