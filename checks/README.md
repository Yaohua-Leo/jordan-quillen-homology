# Verification packages

Each directory has its own entry points and data. The commands below run from the repository root. Keep assertions enabled. Use [REPRODUCE.md](../REPRODUCE.md) for setup, full runs and the distinction between recorded and reconstructed ranks.

| Package | First command | What the command checks |
| --- | --- | --- |
| [A01](A01/README.md) | `python -B checks/A01/verify.py --characters-only` | Directory hashes, Euler characters, dimensions and the structure of the 720 rank records. |
| [B01](B01/README.md) | `python -B checks/B01/four_points.py` | Exact balance equations and the four-point functional. |
| [B03](B03/README.md) | `python -B checks/B03/verify.py --witnesses` | Integral syzygies and the three determinant functionals. |
| [B06](B06/README.md) | `python -B checks/B06/verify.py` | An integer attaching cycle, a moment determinant and the Massey computation. |
| [C01](C01/README.md) | `python -B checks/C01/albert_point.py` | The Albert algebra calculations for the three-variable example. |
| [Long manuscript and supplements](companion/README.md) | `python -B checks/companion/verify.py --level basic` | Two character tables and four small independent programs. |
| [Q4 example](Q4/README.md) | `python -B checks/Q4/pencil.py` | Rational ranks for a two-dimensional space of quadrics. The Albert test is open. |

## Matching the papers

In B01, B03 and B06 the original directory names `01-checks`, `03-checks` and `06-checks` correspond here to `checks/B01`, `checks/B03` and `checks/B06`. In A01, relative paths such as `outer/exact.py` are relative to `checks/A01`. The [A01 record](A01/Verification.txt) distinguishes the original runs from the available shorter tests.

For historical comparisons consult the [long manuscript's register](../monograph/Computation-Register.csv). It identifies which computations were reconstructed, replaced by other arguments or left untested. The [companion package](companion/README.md) and [A01](A01/README.md) have overlapping calculations and independent records. The [small examples](../tools/examples.py) compare their common character data.

B02, B04, B05 and B07 are read directly from their proofs. No proof-assistant formalization is included.
