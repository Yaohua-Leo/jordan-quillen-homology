"""Build standalone manuscripts with XeLaTeX and check a distributed edition."""
import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
DIAGNOSTIC = re.compile(
    r"Overfull \\[hv]box|Missing character:|LaTeX Warning:|"
    r"undefined references|Package hyperref Warning:|multiply defined"
)


def sources():
    with (ROOT/"tools/catalog.psv").open(encoding="utf-8", newline="") as stream:
        entries = {item["code"]: item["stem"] for item in csv.DictReader(stream, delimiter="|")}
    if (ROOT/"reader/Reading-guide.tex").exists():
        entries["guide"] = "reader/Reading-guide"
    return entries


def compare(expected, actual):
    # Metadata and font-subset IDs can differ across runs.
    import fitz
    with fitz.open(expected) as orig, fitz.open(actual) as built:
        if len(orig) != len(built):
            raise ValueError(f"{expected.name}: supplied {len(orig)} pages, rebuilt {len(built)}")
        if orig.get_toc() != built.get_toc():
            raise ValueError(f"{expected.name}: outline mismatch")
        for one, two in zip(orig, built):
            if one.get_text() != two.get_text() or one.get_pixmap().samples != two.get_pixmap().samples:
                raise ValueError(f"{expected.name}: text or rendering differs on page {one.number+1}")


def build(job):
    code, stem = job
    src = ROOT/(stem+".tex")
    dest = ROOT/"build"/code
    dest.mkdir(exist_ok=True, parents=True)
    if not dest.resolve().is_relative_to(ROOT/"build"):
        raise ValueError("Unexpected output path")
    command = ["xelatex", "-no-shell-escape", "-interaction=nonstopmode",
               "-halt-on-error", "-file-line-error", f"-output-directory={dest.as_posix()}", src.name]
    # Start with no previously compiled .aux or .toc inputs.
    for suffix in (".aux", ".toc", ".out"):
        (dest/(src.stem+suffix)).unlink(missing_ok=True)
    previous = None
    for run in range(1, 6):
        with (dest/"console.txt").open("wb") as report:
            result = subprocess.run(command, cwd=src.parent, stdout=report, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"XeLaTeX failed for {code}. See build/{code}/console.txt")
        states = tuple(p.read_bytes() for p in sorted(dest.iterdir()) if p.suffix in {".aux", ".toc", ".out"})
        if states == previous and run >= 3:
            break
        previous = states
    else:
        raise ValueError(f"{code}: references did not stabilize")
    log = (dest/(src.stem+".log")).read_text(encoding="utf-8", errors="replace")
    warnings = [row for row in log.splitlines() if DIAGNOSTIC.search(row)]
    if warnings:
        raise ValueError(f"{code}: " + "\n".join(warnings[:6]))
    built = dest/(src.stem+".pdf")
    if not built.is_file():
        raise RuntimeError(f"{code}: XeLaTeX produced no PDF")
    print(f"{code}  {run} passes  {built.relative_to(ROOT).as_posix()}", flush=True)


def main():
    entries = sources()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("codes", nargs="*", metavar="CODE",
                        help="For example A01 B06 N02. Default: all papers, supplements, notes and the guide.")
    parser.add_argument("--compare", action="store_true",
                        help="Compare text, outline and page pixels on the reference toolchain (needs PyMuPDF).")
    parser.add_argument("--jobs", type=int, default=1, help="Number of separate XeLaTeX jobs.")
    args = parser.parse_args()
    if not shutil.which("xelatex"):
        parser.error("XeLaTeX was not found on PATH")
    if not 1 <= args.jobs <= 8:
        parser.error("Choose from 1 to 8 jobs")
    selected = list(dict.fromkeys(args.codes or entries))
    for code in selected:
        if code not in entries:
            parser.error(f"Unknown code {code}. Choose from {', '.join(entries)}.")
    jobs = [(code, entries[code]) for code in selected]
    # PyMuPDF cannot be used from simultaneous threads.
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(build, jobs))
    if args.compare:
        for code, stem in jobs:
            compare(ROOT/(stem+".pdf"), ROOT/"build"/code/(Path(stem).name+".pdf"))
            print(code, "matched", flush=True)
    print(f"Verified {len(jobs)} standalone builds.")


if __name__ == "__main__":
    main()
