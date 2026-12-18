"""Search the long manuscript or validate its bookmarks, statements and links."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import re
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "monograph"
PDF = DIR / "Jordan-Quillen-Indexed.pdf"


def statements():
    with (DIR/"Statement-Index.csv").open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def links(page):
    """Compare actual destinations and rectangles independently of object numbers."""
    for a in page.get_links():
        yield (a["kind"],tuple(a["from"]),a.get("page"),a.get("nameddest"),
               str(a.get("to")),a.get("zoom"),a.get("uri"))


def contents(toc):
    out = ["# Sections of the long manuscript", "",
           "These are PDF page numbers. Use the outline for subsections and individual statements. "
           "The [statement index](Statement-Index.csv) can also be searched with "
           "`python -B tools/monograph.py 161.173` from the repository root.",
           "", "| Section | Page |", "| --- | ---: |"]
    for level, title, page in toc:
        if level == 1:
            title = title.replace("|", r"\|").replace("*", r"\*").replace("_", r"\_")
            out.append(f"| {title} | [{page}]({PDF.name}#page={page}) |")
    return "\n".join(out) + "\n"


def check(path, write):
    import fitz
    doc = fitz.open(PDF)
    other = fitz.open(path) if path else None
    toc = doc.get_toc()
    named = doc.resolve_names()
    if len(doc)!=931 or len(toc)!=1735 or len(named)!=4020:
        raise ValueError("Edition mismatch")
    if any(p<1 or p>len(doc) for _,_,p in toc) or doc.embfile_count():
        raise ValueError("Bad outline or unexpected embedded files")
    if other and (len(other)!=len(doc) or other.resolve_names()!=named):
        raise ValueError("Incompatible reference or destination list")
    rows = list(statements())
    labels = {(t.split(" — ")[0],p) for _,t,p in toc}
    if len(rows)!=1123 or len(set(r["Number"] for r in rows))!=1123:
        raise ValueError("Unexpected statement count")
    for r in rows:
        if (r["Type"]+" "+r["Number"],int(r["Page"])) not in labels:
            raise ValueError(f'Outline does not match {r["Number"]}')
    kinds=Counter()
    for i,page in enumerate(doc):
        destinations=list(links(page))
        for kind,_,n,target,_,_,uri in destinations:
            if kind in (fitz.LINK_GOTO,fitz.LINK_NAMED) and n is not None and 0<=n<len(doc):
                if target and (target not in named or named[target]["page"]!=n):
                    raise ValueError(f"Inconsistent destination on page {i+1}")
                kinds["internal"]+=1
            elif kind==fitz.LINK_URI and urlsplit(uri).scheme in ("http","https"):
                kinds["external"]+=1
            else:
                raise ValueError(f"Unexpected link on page {i+1}")
        if other:
            p=other[i]
            if p.rect!=page.rect or p.get_text()!=page.get_text() or list(links(p))!=destinations:
                raise ValueError(f"Text, geometry or link difference on page {i+1}")
            if p.get_pixmap().samples!=page.get_pixmap().samples:
                raise ValueError(f"Rendering difference on page {i+1}")
            if (i+1)%100==0:
                print(f"Matched {i+1} pages",flush=True)
    text=contents(toc)
    target=DIR/"CONTENTS.md"
    if write:
        target.write_text(text,encoding="utf-8",newline="\n")
    elif target.read_text(encoding="utf-8")!=text:
        raise ValueError("Section index mismatch")
    print(len(doc),"pages,",len(toc),"bookmarks,",len(rows),"numbered statements,",
          len(named),"named destinations,",dict(kinds))
    if other:
        print("Both PDFs agree in text, geometry, links, named destinations and 72 dpi page rasters.")
        other.close()
    doc.close()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("query",nargs="?",help="Statement number or text in a caption or heading")
    parser.add_argument("--check",action="store_true",help="Validate destinations and statements using PyMuPDF.")
    parser.add_argument("--compare",type=Path,metavar="ORIGINAL",help="Also compare with a local copy of the unindexed edition.")
    parser.add_argument("--write-index",action="store_true",help="Regenerate the Markdown section list after validation.")
    args=parser.parse_args()
    if args.check or args.compare or args.write_index:
        check(args.compare,args.write_index)
    if args.query:
        key=args.query.strip().casefold()
        found=0
        for r in statements():
            fields=("Type","Printed caption","Section","Subsection","Subsubsection")
            if re.fullmatch(r"[0-9a-z]+\.[0-9]+",key):
                match=r["Number"].casefold()==key
            else:
                match=key in " ".join(r[s] for s in fields).casefold()
            if match:
                found+=1
                label=r["Type"]+" "+r["Number"]
                detail=r["Printed caption"] or r["Subsection"] or r["Section"]
                print(f'p. {r["Page"]:>3}  {label}  {detail}')
        if not found:
            raise SystemExit("No matching indexed heading. Use full-text PDF search for body text.")
    elif not (args.check or args.compare or args.write_index):
        parser.print_help()


if __name__=="__main__":
    main()
