"""Build or verify the offline reader for Jordan algebras and Quillen homology.

Requires PyMuPDF 1.27.2.2. Run from any directory. No TeX build is needed.
    python -B tools/volume.py --index
    python -B tools/volume.py --check
    python -B tools/volume.py --out reader-copy.pdf
    python -B tools/volume.py --write
"""

import argparse
import csv
import hashlib
import json
import os
import re
import tempfile
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlsplit

import pymupdf as pdf


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "tools" / "catalog.psv"
READER = ROOT / "reader"
VOLUME = READER / "Jordan-homology-2026-12-18.pdf"
MANIFEST = READER / "volume.json"
TITLE = "Jordan algebras and Quillen homology"
GUIDE = "Guide"
DPI = 144
EPS = 0.15


def require(condition, why):
    if not condition:
        raise ValueError(why)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(row, extension):
    return ROOT / (row["stem"] + extension)


def normalized(s):
    return re.sub("[^a-z0-9]", "", unicodedata.normalize("NFKD", s).lower())


def inputs():
    """The standalone articles appear in catalog order, after the guide."""
    items = [dict(code=GUIDE, stem="reader/Reading-guide", title="Reading guide", pages=0)]
    with CATALOG.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="|")
        require(rows.fieldnames == ["code", "group", "stem", "pages", "title"],
                "Unexpected columns in tools/catalog.psv")
        for row in rows:
            if row["group"] != "paper":
                continue
            code, stem = row["code"], row["stem"]
            require(re.fullmatch(r"[A-Z][0-9]{2}", code), ("Invalid paper code", code))
            require(re.fullmatch(r"papers/[A-Z]/[\w.-]+", stem) and stem[7] == code[0],
                    ("Invalid article path", stem))
            items.append(dict(code=code, stem=stem, title=row["title"], pages=int(row["pages"])))
    require(len(items) == 10 and len({r["code"] for r in items}) == len(items),
            "Expected nine distinct papers and one reading guide")
    cursor = 1
    for row in items:
        path, tex = source(row, ".pdf"), source(row, ".tex")
        with pdf.open(path) as doc:
            require(not doc.needs_pass and not doc.is_repaired, ("Unreadable source", row["stem"]))
            size = len(doc)
            if row["code"] != GUIDE:
                require(size == row["pages"], ("Page count", row["code"], size))
                require(normalized(doc.metadata["title"]) == normalized(row["title"]),
                        ("Catalog title", row["code"], row["title"]))
            require(size > 0, ("Empty source", row["stem"]))
        row.update(start=cursor, end=cursor + size - 1, pages=size,
                   pdf_sha256=checksum(path), tex_sha256=checksum(tex),
                   internal_bibliography=[])
        cursor += size
    return items


def goto(n, xy=None):
    return dict(kind=pdf.LINK_GOTO, page=n, to=pdf.Point(0, 0) if xy is None else xy, zoom=0)


def local_target(doc, names, detail, offset):
    """Resolve each hyperlink in its own document's namespace before combining."""
    kind = detail["kind"]
    if kind == pdf.LINK_NAMED or "nameddest" in detail:
        key = detail["nameddest"]
        dest = names[key]
        n = dest["page"]
        require(n == detail.get("page", n), ("Inconsistent page", key))
        require(0 <= n < len(doc), ("Unresolved destination", key))
        # Named XeTeX locations are PDF coordinates, with the origin at bottom left.
        point = pdf.Point(dest["to"]) * doc[n].transformation_matrix
    else:
        require(kind == pdf.LINK_GOTO, ("Unsupported link type", kind))
        n = detail["page"]
        require(0 <= n < len(doc), ("Page outside input document", n))
        point = pdf.Point(detail.get("to", (0, 0)))
    box = doc[n].rect
    require(0 <= point.x <= box.width and 0 <= point.y <= box.height,
            ("Off-page target", n, point))
    return goto(offset + n, point)


def combined_box(rectangles):
    box = pdf.Rect()
    for r in rectangles:
        box.include_rect(r)
    require(not box.is_empty, "Missing link rectangle")
    return box


def running_title(page, title):
    """Return a nonprinting hotspot without inserting extra text or white space."""
    if page.number == 0:
        spans = [s for b in page.get_text("dict")["blocks"]
                 for line in b.get("lines", ()) for s in line["spans"]
                 if s["size"] > 15 and s["bbox"][1] < 210]
        require(normalized("".join(s["text"] for s in spans)) == normalized(title),
                ("Unrecognized first-page title", title))
        box = combined_box(s["bbox"] for s in spans)
    else:
        words = [w for w in page.get_text("words") if w[1] < 60 and not w[4].isdigit()]
        require(len(words) >= 3, ("Missing running title", title, page.number + 1))
        box = combined_box(w[:4] for w in words)
    return box + (-2, -1, 2, 1)


def companions(doc, names, tex, papers):
    """Match complete bibliography titles. An earlier edition is a separate work."""
    pattern = r"\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}(.*?)(?=\\bibitem|\\end\{thebibliography\})"
    for key, body in re.findall(pattern, tex, re.S):
        match = re.search(r"\\emph\{([^{}]+)\}", body)
        if not match:
            continue
        target = papers.get(normalized(match.group(1)))
        if target is None:
            continue
        dest = names["cite." + key]
        n = dest["page"]
        page = doc[n]
        xy = pdf.Point(dest["to"]) * page.transformation_matrix
        words = [w for w in page.get_text("words") if -2 <= w[1] - xy.y < 13]
        require(words and words[0][4].startswith("["), ("Bibliography label", key, n + 1))
        line = [w for w in words if abs(w[1] - words[0][1]) < 3]
        require(normalized(" ".join(w[4] for w in line[1:]))[:20] ==
                normalized(target["title"])[:20], ("Bibliography title", key, n + 1))
        yield n, combined_box(w[:4] for w in line), target, key


def guide_links(page, papers):
    """Make directory rows, article codes and explicit per-article pages active."""
    words = page.get_text("words")
    entries = []
    for row in papers:
        code = row["code"]
        rects = sorted(page.search_for(code), key=lambda r: (r.y0, r.x0))
        for j, box in enumerate(rects):
            first = page.number == 0 and j == 0
            if first:
                # Table cells in different fonts do not share one text extraction line.
                group = sorted((w for w in words if abs(w[1] - box.y0) < 7), key=lambda w: w[0])
                require(group and group[0][4] == code and group[-1][4] == str(row["pages"]),
                        ("Guide page count or code", code))
                require(normalized(" ".join(w[4] for w in group[1:-1])) == normalized(row["title"]),
                        ("Guide title", code))
                box = combined_box(w[:4] for w in group)
            entries.append((box, row, first))

    for box, row, first in sorted(entries, key=lambda e: (e[0].y0, e[0].x0)):
        yield box, row["start"] - 1, row["code"] if first else None

    # In the guide each paper code governs subsequent local page references
    # until another code appears. The two ends of a range are separate jumps.
    by_code = {r["code"]: r for r in papers}
    pattern = re.compile(r"\b([A-Z]\d{2})\b|\bpp?\.\s*(\d+)(?:\s*(?:[-–]|,)\s*(\d+))?")
    row = None
    for block in page.get_text("rawdict")["blocks"]:
        for line in block.get("lines", ()):
            chars = [c for s in line["spans"] for c in s["chars"]]
            text = "".join(c["c"] for c in chars)
            for m in pattern.finditer(text):
                if m[1]:
                    row = by_code.get(m[1])
                    continue
                require(row is not None, ("Page reference without paper code", page.number + 1, m[0]))
                for group in (2, 3):
                    if not m[group]:
                        continue
                    number = int(m[group])
                    require(1 <= number <= row["pages"], ("Out of range", row["code"], m[0]))
                    start = m.start() if group == 2 else m.start(3)
                    box = combined_box(c["bbox"] for c in chars[start:m.end(group)])
                    yield box, row["start"] + number - 2, None


def plan(items):
    starts = {r["code"]: r["start"] - 1 for r in items[1:]}
    papers = {normalized(r["title"]): r for r in items[1:]}
    toc, links, counts = [], defaultdict(list), Counter()
    directory = set()

    def add(n, box, action, category):
        links[n].append({**action, "from": pdf.Rect(box)})
        counts[category] += 1

    for row in items:
        code, offset = row["code"], row["start"] - 1
        guide = code == GUIDE
        label = row["title"] if guide else code + "   " + row["title"]
        toc.append([1, label, row["start"], goto(offset)])
        with pdf.open(source(row, ".pdf")) as doc:
            names = doc.resolve_names()
            for level, name, printed_page, detail in doc.get_toc(simple=False):
                target = local_target(doc, names, detail, offset)
                require(target["page"] == offset + printed_page - 1, ("Bookmark", code, name))
                toc.append([level + 1, name, target["page"] + 1, target])
            for p in doc:
                n = offset + p.number
                require(not p.rotation and p.rect.tl == pdf.Point(0, 0),
                        ("Unexpected page geometry", code, n + 1))
                require(not p.first_annot and not p.first_widget, ("Non-link annotation", code, n + 1))
                for a in p.get_links():
                    if a["kind"] == pdf.LINK_URI:
                        url = urlsplit(a["uri"])
                        require(url.scheme in ("http", "https") and url.hostname and not url.username
                                and not url.password and url.hostname not in ("localhost", "127.0.0.1"),
                                ("Non-public URL", code, n + 1))
                        add(n, a["from"], dict(kind=pdf.LINK_URI, uri=a["uri"]), "uri")
                    else:
                        add(n, a["from"], local_target(doc, names, a, offset), "internal")
                if guide:
                    for rect, target, key in guide_links(p, items[1:]):
                        add(n, rect, goto(target), "guide")
                        if key:
                            directory.add(key)
                else:
                    add(n, running_title(p, row["title"]), goto(0), "return_to_guide")
            if not guide:
                tex = source(row, ".tex").read_text(encoding="utf-8-sig")
                for n, box, target, key in companions(doc, names, tex, papers):
                    require(code != target["code"], ("Self-reference", code, key))
                    add(offset + n, box, goto(target["start"] - 1), "companion")
                    row["internal_bibliography"].append(dict(bibkey=key, target=target["code"],
                                                               from_page=offset + n + 1))
    require(directory == set(starts), ("Missing code in guide directory", set(starts) - directory))
    return toc, links, dict(counts)


def build(path, items, toc, links):
    with pdf.open() as doc:
        for row in items:
            with pdf.open(source(row, ".pdf")) as src:
                doc.insert_pdf(src, links=False, annots=False, widgets=False)
        doc.set_metadata(dict(title=TITLE, subject="Reading guide and nine research manuscripts",
                              keywords="Jordan algebras, Quillen homology, Lie homology, derived representations",
                              creator="XeLaTeX and PyMuPDF"))
        doc.set_page_labels([dict(startpage=r["start"] - 1, prefix=r["code"] + "-",
                                  style="D", firstpagenum=1) for r in items])
        doc.set_toc(toc, collapse=1)
        doc.xref_set_key(doc.pdf_catalog(), "PageMode", "/UseOutlines")
        for n, pages in sorted(links.items()):
            p = doc[n]
            for action in pages:
                p.insert_link(action)
        doc.save(path, garbage=3, deflate=True, no_new_id=True)


def same_target(a, b):
    if a["kind"] != b["kind"]:
        return False
    if a["kind"] == pdf.LINK_URI:
        return a["uri"] == b["uri"]
    return (a["kind"] == pdf.LINK_GOTO and a["page"] == b["page"]
            and abs(a["to"] - b["to"]) < EPS and abs(a.get("zoom", 0)) < EPS)


def validate(path, items, toc, links, counts):
    hashes = []
    with pdf.open(path) as doc:
        require(not doc.is_repaired and not doc.needs_pass, "Invalid volume")
        require(doc.metadata["title"] == TITLE and len(doc) == items[-1]["end"], "Title or length")
        require(not doc.embfile_count() and not doc.resolve_names(), "Unexpected names or attachments")
        actual = doc.get_toc(simple=False)
        require(len(actual) == len(toc), "Bookmark count")
        for a, b in zip(actual, toc):
            require(a[:3] == b[:3] and same_target(a[3], b[3]), ("Bookmark mismatch", b[:3]))
        fonts = set()
        for row in items:
            with pdf.open(source(row, ".pdf")) as src:
                for page in src:
                    n = row["start"] - 1 + page.number
                    got = doc[n]
                    label = f"{row['code']}-{page.number + 1}"
                    require(got.get_label() == label and got.rect == page.rect, ("Label or size", label))
                    require(not got.first_annot and not got.first_widget, ("Unexpected annotation", label))
                    wanted, observed = links.get(n, ()), got.get_links()
                    require(len(wanted) == len(observed), ("Link count", label))
                    for a, b in zip(observed, wanted):
                        require(max(abs(v - w) for v, w in zip(a["from"], b["from"])) < EPS
                                and same_target(a, b), ("Link mismatch", label, b))
                        require(not a["from"].is_empty and a["from"] in got.rect, ("Link area", label))
                    require(got.get_text() == page.get_text(), ("Page text", label))
                    pix = got.get_pixmap(dpi=DPI, colorspace=pdf.csRGB, alpha=False)
                    original = page.get_pixmap(dpi=DPI, colorspace=pdf.csRGB, alpha=False)
                    require(pix.samples_mv == original.samples_mv, ("Page pixels", label))
                    hashes.append(hashlib.sha256(pix.samples_mv).hexdigest())
                    fonts.update(f[0] for f in got.get_fonts())
        require(all(doc.extract_font(x)[3] for x in fonts), "A font has no embedded program")
        return dict(title=TITLE, file=path.name, engine=pdf.VersionBind, pages=len(doc),
                    bookmarks=len(toc), annotations=sum(counts.values()), embedded_fonts=len(fonts),
                    visual_dpi=DPI, page_rgb_sha256=hashes, link_counts=counts,
                    volume_sha256=checksum(path), catalog=items)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--index", action="store_true", help="Print physical page ranges, starting at 1")
    mode.add_argument("--check", action="store_true", help="Verify the published PDF and JSON against the sources")
    mode.add_argument("--write", action="store_true", help="Rebuild the published PDF and JSON after validation")
    mode.add_argument("--out", type=Path, help="Build and check a separate, new PDF without changing the release")
    args = parser.parse_args()

    items = inputs()
    if args.index:
        for row in items:
            print(f"{row['code']:5}  {row['start']:3}-{row['end']:<3}  {row['pages']:3}  {row['title']}")
        return
    toc, links, counts = plan(items)
    if args.check:
        result = validate(VOLUME, items, toc, links, counts)
        stored = json.loads(MANIFEST.read_text(encoding="utf-8"))
        require(stored == result, "The volume manifest differs. Check source versions and PyMuPDF.")
    else:
        output = args.out.resolve() if args.out else VOLUME
        if args.out:
            require(output.suffix.lower() == ".pdf" and output != VOLUME and not output.exists(),
                    "Choose a new PDF filename for --out. To refresh the release use --write.")
        output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="volume-", dir=output.parent) as work:
            temp = Path(work) / output.name
            build(temp, items, toc, links)
            result = validate(temp, items, toc, links, counts)
            if args.write:
                report = Path(work) / MANIFEST.name
                report.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                                  encoding="utf-8", newline="\n")
                os.replace(temp, output)
                os.replace(report, MANIFEST)
            else:
                os.replace(temp, output)
    print(json.dumps({k: v for k, v in result.items() if k not in ("page_rgb_sha256", "catalog")},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
