"""Build or check the curated proof guide from the repository root.

Run python -B tools/proofs.py to write papers/PROOFS.md.
Run python -B tools/proofs.py --check for a read-only check.
The source labels provide the anchors. Page numbers are the statement pages
of the distributed PDFs, checked against both the PDFs and LaTeX metadata.
"""
import argparse
import csv
from pathlib import Path
import posixpath
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "papers/PROOFS.md"
CATALOG = ROOT / "tools/catalog.psv"

# A page, a TeX label and a short description of what the reader will find.
SELECTION = {
    "A01": """
2 th:main First adjoint third homology in arity 13 and invariant fourth homology in arity 14
7 prop:bridge From adjoint homology to the third operadic bar group
14 prop:centroid Computing the first two homology groups from the centre of a tree
19 prop:lower Nonzero pairings for the two fourteen-flag constituents
2 th:character First discrepancy in the stable free Jordan character
22 prop:sign Why the Euler discrepancy changes sign
2 th:plane The Dotsenko–Hentzel discrepancy in weight 19 lies in CE degree four
3 th:twenty Marking the weight-20 determinant class gives the weight-19 class
3 th:allbinary Adjoint and invariant homology on two generators through weights 19 and 20
4 th:eighteen Two copies in degree three and one in degree four for (9,9) with external type L(4)
4 th:cuts The outer cuts detect the weight-19 class and the middle cut vanishes
45 cor:anymarked A boundary test for any invariant five-cycle of content (10,9,1)
4 th:frob The rank-60 contraction and its Frobenius quotient
4 th:other The weight-18 fourth class uses external type L(6)
5 th:filtration Exact depth three of the weight-19 relation tensor
55 th:central Lifting fourth homology through every central extension
57 cor:extensions The marked class, the canonical two-step tower and the invariant parent
58 th:depth18 Depth one for the weight-18 fourth class
61 th:primitive13 The (5,4,4) summand is the primitive part in arity 13
66 prop:three-ranks Possible coproduct ranks with three generators
""",
    "B01": """
1 th:support The exact weight and generator thresholds for adjoint third homology
1 th:multi Multiplicities for the family (6 + d, 6, 1)
8 th:binary Vanishing on two generators in every weight
10 th:weyl Identifying the current module as a global Weyl module
13 pr:growth Growth in a fixed generator rank of at least three
""",
    "B02": """
1 th:criterion Equivalence of left properness and the PBW property
4 pr:perm The exterior-square obstruction for right permutative algebras
5 pr:j The symmetric-cube obstruction for Jordan algebras
6 th:push Failure of cotangent base change in a strict pushout
""",
    "B03": """
1 th:main Nilpotence class six and the change from cokernel to kernel
3 th:root Describing the third comparison by a quotient on ordinary inputs
5 pr:five The isomorphism through nilpotence class five
6 pr:one Reduction to Tor below twice the initial weight of the ideal
2 th:geometry A projective family of inequivalent central two-types
""",
    "B04": """
1 th:step A generator forces a successor one or two arities higher
2 pr:root A right-module resolution obtained by separating roots
5 th:flags Multiplicity bounds for the attaching differential
6 pr:central Realizing central operations by linear functionals
7 th:compact Failure of homotopical compactness for the Jordan operad
""",
    "B05": """
1 th:excision Excision of a factor with a unit in homology
1 th:envelope Product decompositions for the special and module envelopes
2 pr:homotope The quadratic operator on derived indecomposables
6 th:loc Localization at a central scalar
7 cor:partial The first possible defect of a partial unit
""",
    "B06": """
1 th:scalar The derived scalar algebra and its zero differential
2 pr:words The invariant tensor-word model of the Beck envelope
3 pr:tor Self-Tor at the augmentation through degree three
6 th:quotient The map to the commutative quotient on scalar representation homology
1 th:nonformal A triple Massey product proving nonformality
""",
    "B07": """
1 th:mono Descent for a Jordan algebra on one generator
3 th:criterion The descent criterion and the low-degree exact sequence
1 th:tensors Split subspaces of the comparison kernel on a zero-product source
9 th:pow Periodic classes for a single power relation
9 pr:reduced Detection without a retract
""",
    "C01": """
11 thm:stable Stable matrix invariants and finite detection
16 thm:cotarget Detection by the dual regular module
22 thm:range The injectivity range and its first possible obstruction
27 thm:albert A nonzero square-zero function on the Albert representation scheme
29 thm:acs A three-variable counterexample to the pointwise lifting problem
32 thm:graph The graph calculation on six labels
38 thm:seven A degree-one class invisible to every matrix size
42 thm:high Detecting that class by the Albert trace
48 thm:semisimple A different class missed by every finite-dimensional semisimple target
""",
    "N01": """
3 sec:jordan Jordan products, quadratic operators and units
5 sec:operads Operads, free objects and resolutions
7 sec:env The two associative envelopes
12 sec:tag Tits–Allison–Gao algebras and Lie chains
14 sec:comp Resolved comparison and ordinary descent
16 sec:schur Schur functors and marked inputs
18 sec:beck Beck syzygies and balanced alternating forms
20 sec:matching Cyclic operads and matching complexes
""",
    "N02": """
4 sec:module The Jordan module equations
8 sec:env Comparing the special and module envelopes
13 sec:fixed Representations in a fixed target
15 sec:mod Two ways to derive a module action
18 sec:line The square-zero line in all three constructions
21 sec:quillen Quillen homology and zero-product targets
25 sec:upper Finishing the first homology calculation
30 sec:ref Formula index and suggested reading
""",
}

# Each equation has its own link, even when several form a single calculation.
FORMULAS = """
3 intro-chains intro-koszul intro-duality intro-obstruction | Chain, dual and obstruction conventions
10,11,11 fibre two-ends DKMfree | Comparison fibre and its free specialization
34 antisym ideal-fib | Antisymmetrization and the derived tensor square
35 shifts barcoal dgkoszul | Dimension shifts, bar coalgebra and the dg Koszul dual
36 product-dual-cut primitives-dual | Yoneda product, coproduct and primitives
36 ideal-tor-expanded tor-two-end | Ideal shift and its degree-two endpoint
36 relation-tor-expanded dual-shifts | Relation-module Tor and the two Ext shifts
36,37 projected-tor-ext KM-ext-test | Projected obstruction and the vanishing criterion
37 projected-product | Multiplication before projection in weight 19
"""

# Heading anchors in the text, where an argument is spread over several sections.
SPECIAL = {
    ("A01", "th:main"): ("Adjoint", "Invariant"),
    ("A01", "th:twenty"): ("Multiplicity", "Marking"),
    ("A01", "th:other"): ("Completion",),
    ("B01", "th:multi"): ("Multiplicities",),
    ("B02", "th:criterion"): ("Completion",),
    ("B05", "th:envelope"): ("Strict products", "Completion"),
}

TOPICS = {
    "A01": "Obstructions and Yoneda products",
    "B01": "Generators and growth",
    "B02": "Left properness and PBW",
    "B03": "Nilpotence and two-types",
    "B04": "Minimal operations",
    "B05": "Units and excision",
    "B06": "Scalar representations",
    "B07": "Ordinary descent",
    "C01": "Derived traces and the Albert algebra",
    "N01": "Background",
    "N02": "Three derived constructions",
}


def require(test, message):
    if not test:
        raise ValueError(message)


class Article:
    def __init__(self, row):
        self.code, self.title = row["code"], row["title"]
        self.pages = int(row["pages"])
        stem = row["stem"]
        self.path = posixpath.relpath(stem, "papers")
        self.lines = (ROOT / (stem + ".tex")).read_text(encoding="utf-8-sig").splitlines()
        with (ROOT / (stem + ".pdf")).open("rb") as stream:
            require(stream.read(5) == b"%PDF-", f"{self.code}: missing PDF header")
        self.positions = {}
        self.numbers = {}
        self.environments = {}
        self.collect()

    def collect(self):
        # The papers share the same theorem counter. N02 wraps headings
        # in \topic and \more. The selected A01 sections label each equation.
        appendix = False
        section = subsection = result = equation = 0
        for line, raw in enumerate(self.lines, 1):
            text = raw.partition("%")[0].strip()
            if text.startswith(r"\appendix"):
                appendix, section = True, 0
            if re.match(r"\\(?:section|topic)\{", text):
                section += 1
                subsection = result = equation = 0
            if re.match(r"\\(?:subsection|more)\{", text):
                subsection += 1
            prefix = chr(64 + section) if appendix else str(section)
            theorem = re.match(r"\\begin\{(theorem|lemma|proposition|corollary|remark|example|definition)\}", text)
            if theorem:
                result += 1
            names = re.findall(r"\\label\{([^}]+)\}", text)
            if self.code == "N02" and re.match(r"\\(?:topic|more)\{", text):
                names.extend(re.findall(r"\{(sec:[^}]+)\}$", text))
            for key in names:
                require(key not in self.positions, f"{self.code}: duplicate label {key}")
                self.positions[key] = line
                if key.startswith("eq:"):
                    equation += 1
                    self.numbers[key] = f"({prefix}.{equation})"
                elif theorem:
                    self.environments[key] = theorem[1]
                    self.numbers[key] = f"{theorem[1].title()} {prefix}.{result}"
                elif key.startswith("sec:"):
                    self.numbers[key] = "§" + prefix + (f".{subsection}" if subsection else "")

    def link(self, n, text):
        require(1 <= n <= len(self.lines), f"{self.code}: out-of-bounds source line {n}")
        return f"[{text} · L{n}]({self.path}.tex#L{n})"

    def page(self, number):
        require(1 <= number <= self.pages, f"{self.code}: invalid page {number}")
        return f"[p. {number}]({self.path}.pdf#page={number})"

    def statement(self, key):
        require(key in self.numbers, f"{self.code}: unknown reference {key}")
        return self.link(self.positions[key], self.numbers[key])

    def find(self, start, fragment):
        candidates = [n for n, s in enumerate(self.lines, 1) if n > start and s.startswith(fragment)]
        require(candidates, f"{self.code}: missing {fragment} after line {start}")
        return candidates[0]

    def proof(self, key):
        start = self.positions[key]
        if (self.code, key) == ("C01", "thm:semisimple"):
            return self.link(self.find(start, "The first assertion about"), "Argument")
        target = "th:six" if (self.code, key) == ("A01", "th:other") else key
        matches = [n for n, s in enumerate(self.lines, 1)
                   if n > start and s.startswith(r"\begin{proof}[") and r"\ref{" + target + "}" in s]
        if not matches:
            end = self.find(start, r"\end{" + self.environments[key] + "}")
            n = self.find(end, r"\begin{proof}")
            require(not any(s.strip() for s in self.lines[end:n-1]),
                    f"{self.code}: check the proof following {key}")
            matches = [n]
        labels = SPECIAL.get((self.code, key), ("Proof",))
        if (self.code, key) == ("C01", "thm:albert"):
            matches = [self.find(start, r"\begin{proof}[" + text) for text in
                       ("Square-zero assertion", "Nonvanishing on the Albert scheme")]
            labels = ("Square-zero", "Nonvanishing")
        require(len(matches) == len(labels), f"{self.code}: ambiguous proof of {key}")
        return " · ".join(self.link(n, title) for title, n in zip(labels, matches))

    def formula_table(self):
        rows = ["### A01 · Koszul duality and products", "",
                "To see why the order of projection and multiplication matters, start at "
                + self.statement("eq:projected-product") + " and follow "
                + self.statement("th:cuts") + " to the "
                + self.proof("th:cuts").replace("[Proof ·", "[proof ·") + ".", "",
                "| Topic | Equations in the source | PDF |", "| --- | --- | --- |"]
        for row in FORMULAS.strip().splitlines():
            anchors, topic = row.split(" | ")
            pages, *keys = anchors.split()
            eqs = " · ".join(self.statement("eq:" + key) for key in keys)
            links = " · ".join(self.page(int(p)) for p in dict.fromkeys(pages.split(",")))
            rows.append(f"| {topic} | {eqs} | {links} |")
        require(self.numbers["eq:projected-product"] == "(12.14)", "Recheck equation (12.14)")
        return rows

    def render(self):
        note = self.code.startswith("N")
        rows = [f"## {self.code}", "", f"**{self.title}** · [PDF]({self.path}.pdf) · "
                f"[TeX]({self.path}.tex)", ""]
        if self.code == "A01":
            rows += self.formula_table() + [""]
        if note:
            rows += ["| Topic | Section | PDF |", "| --- | --- | --- |"]
        elif self.code != "A01":
            rows += ["| Result | Statement | PDF | Proof |", "| --- | --- | --- | --- |"]
        for line in SELECTION[self.code].strip().splitlines():
            page, key, description = line.split(" ", 2)
            if self.code == "A01":
                heading = {"th:main": "The first arity and the Euler discrepancy",
                           "th:plane": "The two-generator counterexample and products",
                           "th:filtration": "Depth, central extensions and primitives"}.get(key)
                if heading:
                    rows += ["", f"### {heading}", "", "| Result | Statement | PDF | Proof |",
                             "| --- | --- | --- | --- |"]
            row = f"| {description} | {self.statement(key)} | {self.page(int(page))} |"
            if not note:
                row += f" {self.proof(key)} |"
            rows.append(row)
        return rows


def generate():
    with CATALOG.open(encoding="utf-8-sig", newline="") as data:
        articles = {r["code"]: Article(r) for r in csv.DictReader(data, delimiter="|")
                    if r["group"] in ("paper", "note")}
    require(articles.keys() == SELECTION.keys(), "Update the selection to match the catalogue")
    rows = ["# Proofs and formulas", "",
            "Each result links to its statement and proof in the TeX source. "
            "The PDF column gives the printed page of the statement. If your viewer opens "
            "at the beginning, use the indicated page number.", ""]
    for group, title in (("A", "Main paper"), ("B", "Related papers"), ("C", "Traces"), ("N", "Teaching notes")):
        links = [f"[{code} · {topic}](#{code.lower()})" for code, topic in TOPICS.items()
                 if code.startswith(group)]
        rows.append(f"- **{title}**  " + " · ".join(links))
    for code in SELECTION:
        rows.extend(["", *articles[code].render()])
    return "\n".join(rows) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check the published index without writing it")
    args = parser.parse_args()
    expected = generate()
    if args.check:
        require(INDEX.read_text(encoding="utf-8") == expected,
                "Proof index is out of date. Run python -B tools/proofs.py")
    else:
        INDEX.write_bytes(expected.encode("utf-8"))
    print(f"{'Checked' if args.check else 'Wrote'} papers/PROOFS.md "
          f"({expected.count('.tex#L')} TeX links, {expected.count('.pdf#page=')} page links).")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as error:
        sys.exit(str(error))
