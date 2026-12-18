# Jordan Quillen homology and derived representations

**Envelopes, TAG–CE comparisons, and obstructions**

Research manuscript of 9 December 2026 · 931 pages · 162 sections · Five appendices

[Read the indexed PDF](Jordan-Quillen-Indexed.pdf) · [Download](https://raw.githubusercontent.com/Yaohua-Leo/jordan-quillen-homology/main/monograph/Jordan-Quillen-Indexed.pdf) · [Section directory](CONTENTS.md) · [Find a statement](Statement-Index.csv) · [Computation register](Computation-Register.csv)

The indexed edition adds 1,735 bookmarks. It preserves the text, page numbering, links and page images of the original. The long manuscript is distributed as a PDF. The [nine current papers](../papers/README.md) have standalone TeX sources, local theorem numbering and their own bibliographies. The papers develop selected arguments from the long manuscript and contain later results.

## Find a proof

| Topic | Long manuscript | Shorter reading route |
| --- | --- | --- |
| Special and Beck envelopes | [§§3–6, pp. 16–26](Jordan-Quillen-Indexed.pdf#page=16) | [N02, §§4–8](../notes/Jordan-DRep-Notes.pdf#page=8) |
| Lie chains, comparison and ordinary descent | [§§19–24, pp. 93–120](Jordan-Quillen-Indexed.pdf#page=93) | [A01, §2](../papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=7) and [B07](../papers/B/07-Ordinary-Descent.pdf) |
| One marked generator | [Proposition 55.1, p. 222](Jordan-Quillen-Indexed.pdf#page=222) and [Proposition 97.1, p. 366](Jordan-Quillen-Indexed.pdf#page=366) | [A01, §§7 and 21](../papers/PROOFS.md#a01) |
| Homological units and localization | [§108, pp. 414–485](Jordan-Quillen-Indexed.pdf#page=414) | [B05](../papers/B/05-Units-and-Excision.pdf) |
| Left properness, PBW and the minimal model | [§§149–152, pp. 605–630](Jordan-Quillen-Indexed.pdf#page=605) | [B02](../papers/B/02-Left-Properness-and-PBW.pdf) and [B04](../papers/B/04-Minimal-Jordan-Operations.pdf) |
| The first adjoint class and its character | [Theorem 159.1, p. 642](Jordan-Quillen-Indexed.pdf#page=642), [Theorem 161.62, p. 713](Jordan-Quillen-Indexed.pdf#page=713) and [Theorem 161.173, p. 809](Jordan-Quillen-Indexed.pdf#page=809) | [A01, Theorems 1.1, 1.2 and 21.1](../papers/PROOFS.md#a01) |
| Scalar characters and Massey products | [§98](Jordan-Quillen-Indexed.pdf#page=368) and [§161.41 onward](Jordan-Quillen-Indexed.pdf#page=758) | [B06](../papers/B/06-Scalar-Representations.pdf) |
| The nilpotence threshold | [Theorems 161.98](Jordan-Quillen-Indexed.pdf#page=743) and [161.226](Jordan-Quillen-Indexed.pdf#page=859) | [B03](../papers/B/03-Nilpotence-and-Two-Types.pdf) |
| Vanishing on two generators and growth in higher rank | [Theorems 161.247](Jordan-Quillen-Indexed.pdf#page=875) and [161.272](Jordan-Quillen-Indexed.pdf#page=896) | [B01](../papers/B/01-Generators-and-Growth.pdf) |
| Earlier research questions | [§162, pp. 902–910](Jordan-Quillen-Indexed.pdf#page=902) | [Updates below](#reading-notes-and-updates) and [current questions](../OPEN-PROBLEMS.md) |

Search the 1,123 numbered statements from the repository root. The command needs only Python's standard library.

~~~sh
python -B tools/monograph.py 161.173
python -B tools/monograph.py "marked current"
~~~

The CSV records printed numbers, statement types, page numbers, captions and headings. Incoming links count references in the text. They can include motivation and examples, so do not use them as proof dependencies.

## Reading notes and updates

These notes keep the quoted pages and theorem numbers stable.

- **Page 44, proof of Theorem 9.7.** Factor $(r^{n+1}-v^{n+1})/(r-v)$ over $\bar k[r,v]$. The linear factors need not lie in $k[r,v]$. A common factor over the base field would survive scalar extension, so coprimality descends.
- **Pages 686 and 909.** The cited statements are [Proposition 161.27](Jordan-Quillen-Indexed.pdf#page=679) and [Corollary 18.10](Jordan-Quillen-Indexed.pdf#page=93), respectively.
- **Page 900, Proposition 161.276.** For infinitely many generators apply the Jacobian argument to each finite subsystem separately. The scalar point may vary with the subsystem.
- **Page 906, old bidegree $(6,6)$.** The marked sector has dimension one. Removing one box from the first adjoint character and restricting the other letters to a plane leaves just $(6,6)$ from $(6,6,1)$. See [A01, Appendix C](../papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=75).
- **Pages 813–821 and 903.** For the two distinguished flags see [S06](../supplements/Negative-Spines.pdf). Its interpretation uses the stated comparisons. The later [A01, §21](../papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=61) gives a path calculation for the primitive summand.

The [register](Computation-Register.csv) lists 94 computations or files named in the long manuscript. It distinguishes independent reconstructions, substitute arguments, partial checks and tests not replayed. See [the companion programs](../checks/companion/README.md) and [reproduction instructions](../REPRODUCE.md) before relying on a numerical result.
