# Reproduction and verification · 复现与核对

[Paper index](papers/README.md) · [Proof index](papers/PROOFS.md) · [Verification packages](checks/README.md) · [Long manuscript](monograph/README.md)

Run from the repository root. Python 3.10 or later is needed for the small tests. Keep Python assertions enabled. Use a writable checkout for compiled tests. The original large calculations used a 64-bit little-endian Windows host with 64 GB of memory and 16 GB of graphics memory. No GPU is needed for the commands in the first two sections.

## 1. Quick checks with the standard library

~~~sh
python -B -X utf8 tools/verify.py
python -B -X utf8 tools/examples.py
python -B -X utf8 tools/proofs.py --check
python -B -X utf8 tools/monograph.py 161.173
python -B -X utf8 checks/A01/verify.py --characters-only
python -B -X utf8 checks/Q4/pencil.py
~~~

- `verify.py` checks [SHA256SUMS](SHA256SUMS), both nested A01 inventories, the paper catalog, the volume manifest, local Markdown destinations and source ranges. These checks detect changes to the distributed files. They do not establish any theorem.
- `examples.py` computes the hook formulas, the two-generator word count and the six possible relation weights. It compares 496 cyclic rows and 366 common rooted rows across two ledgers and expands the associative identity in C01, Theorem 11.1.
- A01's character check computes the Euler characteristics and verifies 720 recorded bounds and 241 sets of additional pivot indices. It uses the rank bounds as inputs.
- The [Q4 calculation](checks/Q4/README.md) uses exact rational elimination. The ranks before and after adding the two exterior coordinates are both 234. It leaves the exceptional-target calculation open.

## 2. Rebuild texts and inspect navigation

Use TeX Live 2025 with XeLaTeX. Each of the nine papers, nine supplements, two teaching notes and the six-page guide compiles independently. The builder disables shell escape and writes only under `build/`. The 931-page manuscript is supplied as an indexed PDF. It has no TeX build in this repository.

~~~sh
python -B tools/build.py A01 B06 C01
python -B tools/build.py --jobs 3
~~~

For pixel comparisons and PDF navigation, install PyMuPDF in a virtual environment. The reference edition uses Python 3.14.3 and PyMuPDF 1.27.2.2.

~~~sh
python -m pip install PyMuPDF==1.27.2.2
python -B tools/build.py --compare --jobs 3
python -B tools/monograph.py --check
python -B tools/volume.py --index
python -B tools/volume.py --check
python -B tools/volume.py --out reader-copy.pdf
~~~

The optional `--compare` flag checks extracted text, outlines and page rasters for independently compiled sources. Fonts, engines and library versions can affect the rendering. The volume builder reads [catalog.psv](tools/catalog.psv) and turns each article's named destinations into page positions in the combined file. The [report](reader/volume.json) includes hashes for every page at 144 dpi. The `--out` command requires a new file name.

The indexed long manuscript has 1,735 bookmarks, 1,123 numbered statement entries and 4,020 named destinations. Its 931 pages were compared to the unindexed version in text, geometry, links and 72 dpi rasters before distribution. Readers with a local copy of that version may run `python -B tools/monograph.py --compare path/to/original.pdf`. Only the indexed copy is distributed.

## 3. Check the computational arguments

The common mathematical dependencies are pinned in [requirements.txt](checks/companion/requirements.txt). A01 also needs a C++20 compiler supporting signed 128-bit arithmetic, such as Clang. Set `CXX` if the executable is not called `clang++`. Use one Python process per script. Avoid `-O`.

~~~sh
python -m pip install -r checks/companion/requirements.txt
python -B checks/A01/verify.py --direct
python -B checks/B01/fourth_power.py
python -B checks/B01/sign_corner.py
python -B checks/B01/four_points.py
python -B checks/B01/variations.py
python -B checks/B03/verify.py
python -B checks/B06/verify.py
python -B checks/C01/run_all.py
python -B checks/companion/verify.py
~~~

These commands were run for this repository layout. A01's direct check includes 183 small cyclic blocks, the rational extensions for the old shape $(5,4,3)$ and integer checks on 4,738,069 four-chain columns. The three finite B packages, C01's seven checks and the companion's 22 standard programs have their own logs or instructions in [checks](checks/README.md).

## 4. Longer reconstruction options

The following entry points build substantially larger matrices or regenerate the original attaching cycle. Read the package instructions first. Run the large jobs separately and reserve several GB of scratch space. The reference calculations behind [A01's record](checks/A01/Verification.txt) were performed in components.

~~~sh
python -B checks/A01/verify.py --binary
python -B checks/A01/verify.py --outer
python -B checks/A01/verify.py --plane
python -B checks/A01/verify.py --trees
python -B checks/B03/verify.py --full
python -B checks/B06/verify.py --rebuild
~~~

The [A01 instructions](checks/A01/README.md) also give targeted commands and the optional CPU panel and GPU settings. Relative commands there start in `checks/A01/`. The [earlier companion](checks/companion/README.md) provides a separate reconstruction path for the cyclic ranks. Its original archive references are mapped in the [computation register](monograph/Computation-Register.csv).

A prime-field rank can give a lower bound on rational rank. Exactness in a given chain degree requires an upper bound as well. A01 uses neighboring rank sums, explicit integral pairings and lifting arguments at the specified primes. A successful check establishes the recorded identities within their stated scope. The package does not formally verify the entire mathematical argument.
