# An arity-thirteen obstruction for free Jordan algebras

This directory accompanies the paper of the same title. All data, mathematical checks and source code for the numerical claims are local. Running the checks requires no network connection. No compiled library or earlier manuscript is an input.

## Running the checks

Use a 64-bit Python installation with NumPy, SciPy, python-flint and threadpoolctl. The file `requirements.txt` lists the versions used with CPython 3.14.3 on Windows. If required, install them in a separate environment with `python -m pip install -r requirements.txt`. Keep Python assertions enabled. Run the commands in this directory.

```text
python verify.py
python direct.py --through 11
python rank_blocks.py --shapes 6-6-1-1 6-4-4
python rank_blocks.py
```

These commands offer different levels of verification. They can be run independently.

* `verify.py` checks the SHA-256 inventory, the small Jordan spaces, local cycles, low CE ranks, the Albert calculation, the integral oriented forms and both full-tree pairings. It reads the 496 minor records, checks their structure and dimensions, and independently regenerates all character sums and the linear-letter comparison. It does **not** reconstruct the large matrices.
* `direct.py --through 11` builds 183 unprojected pairs of maps, checks the full zero composites and obtains both ranks using FLINT. This route omits row mixing, deletion of middle coordinates, panel elimination and the CUDA code.
* The two-partition command reconstructs the two exceptional blocks, comparing matrix digests, pivot lists and determinant residues. The host implementation needs no compiler or GPU.
* The last command reconstructs all 496 pairs of matrices. This is the expensive part of the calculation. Allow several hours with acceleration and considerably longer on a CPU. The largest second matrix alone contains 7,251,369,929 one-byte entries before allocating any workspace. A machine with 64 GB of system RAM was used. Run a single process if memory is limited.

The combined options `python verify.py --exceptional` and `python verify.py --full` add the corresponding reconstruction to the short verification. To check smaller batches, use `--start 5 --end 12`, `--start 13 --end 13` or `--start 14 --end 14` with `rank_blocks.py`. These indices count flags, including the output. Partitions use hyphens between parts. The default replay never writes inside the certificate directory.

## Reading the results

| File | Contents |
| --- | --- |
| `data/summary.csv` | Unweighted sums of multiplicities and ranks by flag count. The final two columns are weighted dimensions on one fewer input. |
| `data/cyclic.csv` | All 496 partitions of 5 through 14 flags. The two final columns give the cyclic Jordan and first homology multiplicities. |
| `data/rooted.csv` | All 372 partitions of 1 through 13 inputs, with the ordinary, predicted and adjoint third multiplicities. |
| `data/minors/NN--PARTITION.json.gz` | The two tested matrix sizes, digests, ordered pivot rows and columns, and determinants over the field of order 101. Empty minors have determinant 1. |
| `data/forms.json.gz` | One integer array per old shape, 66 and 633. Rows follow the 37 twelve-flag trivalent types. Columns follow standard tableaux. |
| `data/cycle-6611.npz`, `data/cycle-644.npz` | The array `x` has shape (321, 5, f), with f equal to 7007 or 9009. Entries are residues modulo 101 stored as unsigned bytes. No object deserialization is used. |

The cyclic residual is 1 on each of (6,6,1,1) and (6,4,4), and zero elsewhere. The recorded first and second minor determinants are (12,37) and (82,61). The two full-tree pairings give 80 and 12 modulo 101. The Albert determinant gives 755 modulo 1009. The sum of the four ordinary Specht dimensions is 16016. On a three-dimensional generating space the multiplicity of the adjoint module is 39.

For a record, `first` is the transpose of the dual first map. In `second` the first pivot columns have been removed and the rows have been mixed as specified in Appendix A. The number of rows before mixing is `tested_rows`. Row and column lists are zero-based, in pivot order. A hash covers the entire tested matrix before elimination, one byte per residue in row-major order. The proof uses only lower bounds from minors, the zero composite and the two separate nonvanishing arguments. A checksum by itself cannot certify a rank.

## Guide to the code

| Files | Role |
| --- | --- |
| `low_ce.py`, `arms.py`, `cycles.py` | Labelled adjoint CE chains through arity six, two computations of small Jordan modules, and the explicit attaching cycles. |
| `combinatorics.py`, `specht.py` | Tableaux, rational characters, plethysms and seminormal operators. |
| `centroid.py`, `blocks.py`, `rank_blocks.py` | Branch quotient coordinates, maps on stars and bisections, streaming assembly and verification of the recorded minors. |
| `eliminate.py`, `panel.cpp`, `cuda_rank.py` | Modular elimination, optional panel routine and optional NVIDIA acceleration. |
| `albert.py` | Dihedral multiplicities, integral Jordan identities, invariant trace form and four exceptional evaluations. |
| `raw_trees.py`, `deletions.py`, `witness.py` | Exact old symmetry and relation tests, local deletions and all unsigned trivalent boundary tests on the supplied functionals. |
| `characters.py`, `linear_letter.py` | Restriction, power-sum recursion, comparison on all shapes, and a separate integer calculation with one linear letter. |

To generate new records outside the distribution use `python rank_blocks.py --write ../new-records --resume`. Omit `--resume` to refuse existing records. Replaying with the default directory compares the reconstructed result with the published JSON, independent of gzip metadata. The command `python characters.py --write` regenerates the three CSV tables from the published records.

## Optional acceleration

The portable implementation is the default. The short checks do not require either accelerator. For a native panel kernel on 64-bit Windows with Clang, the following PowerShell example writes the library outside the verified directory.

```powershell
clang++ -std=c++17 -O3 -march=native -static -shared panel.cpp -o ../panel.dll
$env:JQ_ACCEL = (Resolve-Path -LiteralPath '../panel.dll').Path
python eliminate.py
```

For NVIDIA acceleration set `JQ_CUDA` to the local directory containing the CUDA runtime compiler and cuBLAS libraries. The CUDA implementation targets compute capability 8.0 or later. Its largest run was tested with 16 GB of graphics memory. Use `python cuda_rank.py` for a host/device comparison. The settings `JORDAN_BLAS` and `JQ_CACHE_MB` control CPU threads and the size of the cache of branch transitions in MiB.

The residue matrices contain values from 0 through 100. CUDA products have 32-bit integer accumulators. On the host the modular panels have at most 1024 summands, so that all single-precision intermediate sums stay below 2^24 in magnitude. Wider host matrix products use double precision or bounded integer arithmetic. The SHAKE128 row choices are deterministic. The auxiliary test of the zero composite with sample vectors plays no role in the proof.
