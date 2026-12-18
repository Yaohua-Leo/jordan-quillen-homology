# Independent verification package

These calculations concern the manuscript dated 9 December 2026. All inputs used by the verification programs are in this directory. The supplied manuscript and the authors' original computational files are not needed to run the checks. The mathematical interpretation, including the algebraic comparisons used, is in [Independent computations](../../supplements/Independent-Checks.pdf) and [Two distinguished flags](../../supplements/Negative-Spines.pdf).

## Quick start

Open a terminal in this directory. Keep assertions enabled. Each program is launched in a separate interpreter to isolate its modular arithmetic conventions.

```powershell
python -B verify.py --level basic
python -B verify.py
```

The basic level uses the standard library. It checks the published rank tables for internal consistency, reconstructs the predicted characters, and runs the linear-letter, binary character, fourth-power and balanced-form calculations. The default standard level also runs the native integer certificates, low-arm, mixed, matrix-block, Massey, graph and other finite tests. The recorded portable test uses a clean copy of the programs and data without native accelerators.

For more extensive checks run one of the following.

```powershell
python -B verify.py --level certificates
python -B verify.py --level supplementary
```

The certificate level adds reassembly of the two surviving centroid blocks and the direct rational extension test. The supplementary level additionally includes the ten-flag rank checks, rational Albert and exceptional charts, and the missing-word differential calculation. These levels take longer. None of the four levels claims to regenerate all large matrices. That is a separate computation below.

## Environment used

The working environment was 64-bit Windows with CPython 3.14.3, NumPy 2.4.2, SciPy 1.17.1, SymPy 1.14.0, python-flint 0.9.0 and threadpoolctl 3.6.0. The simple checks use Python 3.10 or later syntax. The default and extended levels need the packages listed in [requirements.txt](requirements.txt). Use an environment compatible with those packages. No Python environment, external datasets or compiled binaries are bundled. The full runs used a machine with 64 GB RAM and an NVIDIA graphics card with 16 GB VRAM. Ordinary verification of the small certificates does not need a GPU.

## What is actually checked

| Program or table | Role |
| --- | --- |
| `ledger.py` | Recomputes plethystic widths, branch counts and matching dimensions. Verifies the supplied rank identities, all 496 cyclic block labels and the character comparison. |
| `linear_letter.py`, `euler_comparison.py --complete` | Direct integral rectangular product and symmetric-function Euler prediction by independent recurrences. |
| `cyclic-characters.csv`, `rooted-characters.csv` | Full cyclic character in 5–14 flags and ordinary rooted character in arities 4–13. Empty special columns at 13 indicate no input table. |
| `characters.py` | Dimensions, Littlewood–Richardson matrices, external weight nineteen, printed rank inequalities and the displayed determinant (161.100). Arithmetic on printed matrices is distinguished from construction of their underlying vectors. |
| `balanced.py`, `quartic.py`, `marked.py --verify` | Rational alternating functional, independent relation ranks, rewrite checks and the saved integral detector on 16,245 lower contexts. |
| `module_trees.py`, `monogenic.py` | Appendix C signed trees and differential, Gröbner checks, two-odd-letter quotient and matrix comparisons. |
| `local_cycles.py`, `projection_boundaries.py` | Construct the low attachments and check expansion and the two-flag images with integer arithmetic. |
| `low_arms.py`, `cherry.py`, `massey.py` | Early Beck ranks, fourth-power ideals, first product substitution, moment determinant and integral attachment. |
| `spine_witness.py --boundary` | Rebuild the two first maps and cochains, test sparse modular witnesses and check all second-boundary pairings. This step uses fixed known first ranks for the lifting argument. |
| `rational_spine.py` | Decode the compact recipe and check all uncompressed tree identities over the integers, including every exact division. |
| `fourth_fold.py`, `signed_centroid.py` | Rational multiplication tables and fold traces, independently compared with signed finite-field coordinates. |
| `mark_ranks.py` | Direct ranks on successively larger sets of negative marks and matching rational character upper bounds. The optional panel accelerator is useful here. |
| `ten_flags.py`, `albert.py`, `calibrate.py`, `pieri.py`, `exceptional.py`, `missing_faces.py`, `cubic_trace.py` | Alternative checks on the matching route. Run `missing_faces.py` without options to build its data from scratch. |
| `cutoff.py`, `true_cut.py`, `cutoff_ledger.py` | Class-five root quotient and class-six projected first-operator ranks. The ledger checks widths and arithmetic. Add `--recompute` to the ledger to build the class-six matrices. |
| `beck_relations.py --verify`, `lowerings.py`, `native661.py --verify` | Integral syzygies, projection modulo simple lowerings, and three functionals on 61,596 quartic coordinates. |
| `mixed.py`, `mixed_flags.py` | Rational signed reductions, reversal trace and 17 selected first maps in 15 flags. The mixed test makes no claim to compute every 15-flag type. |
| `polynomial.py`, `tetrahedron.py --all --exchange` | Polynomial input and all 1,118 endpoint profiles modulo relabelling. Omitting `--exchange` distinguishes equal-multiplicity endpoint labels. |

The saved table columns `rank_one` and `rank_two` are computed modular ranks or lower bounds obtained from projections. The rational middle width is `one_stars`. In every saturated block the two ranks are forced to equal the rational ranks by the zero composite. In the two remaining blocks the difference is one. Nonzero cochains and independent bounds on the degree-zero character are required there. The string `H1_upper` records precisely the value before this last argument. Assembly times are machine-specific. The `tested_rows` field counts evaluations of a spanning family and can exceed the character dimension of the true second term.

## Full rank recomputation

Use a fresh directory for numerical outputs. The two centroid drivers resume by skipping partitions already present in the named output CSV. Reusing a distributed file would skip the calculation. The following commands are for PowerShell with a compatible LLVM-MinGW C++17 compiler. Choose an empty working location for `$run`.

```powershell
$run = Join-Path (Get-Location).Path 'new-calculation'
New-Item -ItemType Directory -Path $run -ErrorAction Stop | Out-Null
$env:JORDAN_PRIME = '101'
$env:JORDAN_BLAS = '4'
$env:JQ_CACHE_MB = '1420'
clang++ -std=c++17 -O3 -march=native -static -shared panel.cpp -o "$run/panel.dll"
$env:JQ_ACCEL = Join-Path $run 'panel.dll'
python -B modrank.py
python -B run_centroid.py --start 5 --end 11 --output "$run/small.csv"
python -B run_centroid.py --start 12 --end 13 --quick --output "$run/medium.csv"
```

For the large driver, set `JQ_CUDA` to the local directory containing a compatible CUDA 12 cuBLAS, cuBLASLt, NVRTC and NVRTC-builtins installation. The loader uses the existing NVIDIA driver. For example, when the CUDA Toolkit is installed in the standard environment, use the following.

```powershell
$env:JQ_CUDA = Join-Path $env:CUDA_PATH 'bin'
python -B gpu_rank.py
python -B large_centroid.py --output "$run/large.csv"
python -B compare_ranks.py --complete "$run/small.csv" "$run/medium.csv" "$run/large.csv"
python -B cutoff.py --n 5 --output "$run/class-five.csv"
python -B cutoff_ledger.py --recompute
python -B mark_ranks.py
```

For a targeted fourteen-flag replay, use `python -B large_centroid.py --shapes 6,6,1,1 6,4,4 --output "$run/two.csv"` and then `python -B compare_ranks.py "$run/two.csv"`. The medium and large reconstructions can take hours. The largest fourteen-flag second test on this host had 85,219 rows and 85,091 columns after projection. Run one large process at a time. The first structural check does not need the large driver.

The four additional tasks below are optional regeneration routines. They write data, so use a disposable copy of this directory. The saved witnesses are already present.

```powershell
python -B marked.py --save
python -B beck_relations.py --save
clang++ -std=c++17 -O3 -march=native -static -shared panel64.cpp -o "$run/panel64.dll"
$env:JQ_PANEL64 = Join-Path $run 'panel64.dll'
python -B rebuild_native661.py
$env:JORDAN_PRIME = '101'
python -B spine_witness.py --build --boundary
$env:JORDAN_PRIME = '103'
python -B spine_witness.py --build --boundary
python -B lift_batch.py "$run/lift" 0 15 1
$env:JORDAN_PRIME = '2097143'
python -B collect_lift.py "$run/lift"
python -B rational_spine.py
$env:JORDAN_PRIME = '101'
```

To regenerate the upper bounds on the selected fifteen-flag shapes, use a fresh copy without `mixed15.csv` and run `python -B mixed_flags.py` followed by `python -B mixed.py`. The latter expects the fourteen-flag ledger alongside the scripts.

## Data origins and limits

The Jordan operations through arity seven use the characters of [Dotsenko and Hentzel, Proposition 4.2](https://arxiv.org/abs/2507.00437v1), also checked by rational word spaces. [Mashurov and Sartayev, Appendix C](https://arxiv.org/abs/2609.08314v2) supplies the special multiplicities in `special-appC.json` for a separate matching comparison. The primary centroid rank test uses the low Jordan arms. It does not require those higher special multiplicities. Other printed constants in the scripts are comparison targets or are identified as hypotheses. Tests of a displayed small matrix certify its arithmetic only.

A fixed random seed selects some probes, combinations or input triples. Nonvanishing conclusions use exact identities or nonzero prime-field minors with the stated lifting arguments. Random tests of a composite are additional implementation checks. The mathematical reason it vanishes is the local integral differential identity. No original scripts were retrieved, and this package does not authenticate files named in the manuscript.
