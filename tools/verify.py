"""Verify a source distribution offline using Python 3.10+ and the standard library."""
from collections import Counter
import csv
from functools import cache
import hashlib
import json
from pathlib import Path, PurePosixPath
import posixpath
import re
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
REPO = "Yaohua-Leo/jordan-quillen-homology"
RAW = f"https://raw.githubusercontent.com/{REPO}/main/"
BLOB = f"https://github.com/{REPO}/blob/main/"


def require(yes, reason):
    if not yes:
        raise ValueError(reason)


def read(name):
    return (ROOT / name).read_text(encoding="utf-8-sig")


@cache
def digest(name):
    file = ROOT / name
    require(file.resolve().is_relative_to(ROOT) and file.is_file() and not file.is_symlink(), name)
    return hashlib.sha256(file.read_bytes()).hexdigest()


def inventory(name):
    base = PurePosixPath(name).parent
    files = {}
    for line in read(name).splitlines():
        expected, rel = line.split("  ", 1)
        path = base / rel
        require(not path.is_absolute() and ".." not in path.parts and "\\" not in rel
                and ":" not in rel and rel == PurePosixPath(rel).as_posix(), rel)
        rel = path.as_posix()
        require(rel not in files, f"Duplicate entry {rel}")
        require(expected == digest(rel), f"Checksum mismatch {rel}")
        files[rel] = expected
    return files


def catalog(files):
    entries = list(csv.DictReader(read("tools/catalog.psv").splitlines(), delimiter="|"))
    require(Counter(r["group"] for r in entries) == {"paper":9,"note":2,"supplement":9},
            "Unexpected catalog groups")
    require(len({r["code"] for r in entries}) == len({r["stem"] for r in entries}) == len(entries),
            "Duplicate article code or stem")
    limits = {"monograph/Jordan-Quillen-Indexed.pdf":931}
    for r in entries:
        for ext in (".pdf",".tex"):
            require(r["stem"]+ext in files,r["stem"]+ext)
        limits[r["stem"]+".pdf"] = int(r["pages"])
    report = json.loads(read("reader/volume.json"))
    papers = [r for r in entries if r["group"] == "paper"]
    items = report["catalog"]
    require(items[0]["code"] == "Guide" and items[0]["stem"] == "reader/Reading-guide",
            "Missing opening guide")
    compare = lambda r: (r["code"],r["title"],r["stem"],int(r["pages"]))
    require(list(map(compare,papers)) == list(map(compare,items[1:])),"Volume order mismatch")
    page = 1
    for item in items:
        for ext in ("tex","pdf"):
            path = item["stem"]+"."+ext
            require(files[path] == item[ext+"_sha256"],f"Volume input mismatch {path}")
        require(item["start"] == page and item["end"] == page+item["pages"]-1,
                f"Volume page mismatch {item['code']}")
        page = item["end"]+1
    combined = "reader/"+report["file"]
    require(files[combined] == report["volume_sha256"],"Volume checksum mismatch")
    require(report["pages"] == len(report["page_rgb_sha256"]) == page-1 == 221,
            "Inconsistent combined page count")
    require(report["annotations"] == sum(report["link_counts"].values()),"Inconsistent links")
    limits[combined] = report["pages"]
    limits["reader/Reading-guide.pdf"] = items[0]["pages"]
    require({name for name in files if name.endswith(".pdf")} == set(limits),"PDF catalog mismatch")
    print(f"Catalog and reader agree on {len(papers)} papers and {report['pages']} collected pages.")
    return limits


def long_manuscript():
    rows = list(csv.DictReader(read("monograph/Statement-Index.csv").splitlines()))
    require(len(rows) == len({r["Number"] for r in rows}) == 1123,"Numbered statement count")
    require(all(1 <= int(r["Page"]) <= 931 for r in rows),"Invalid statement page")
    register = list(csv.DictReader(read("monograph/Computation-Register.csv").splitlines()))
    require(len(register)==94,"Computation register count")
    print(f"Long manuscript index contains {len(rows)} entries and {len(register)} computation records.")


@cache
def headings(name):
    found = set()
    for h in re.findall(r"^#{1,6}\s+(.+)$",read(name),re.MULTILINE):
        label = re.sub(r"[^\w\s-]", "", h.strip().lower()).replace(" ","-")
        found.add(label)
    return found


@cache
def line_count(name):
    return len(read(name).splitlines())


def links(files, limits):
    count = 0
    for origin in files:
        if not origin.endswith(".md"):
            continue
        for link in re.findall(r"\]\(([^)\s]+)\)",read(origin)):
            parts = urlsplit(link)
            if link.startswith((RAW,BLOB)):
                target = unquote(urlsplit(link.split("/main/",1)[1]).path)
            elif parts.scheme:
                require(parts.scheme in ("http","https") and parts.hostname and not parts.username,link)
                continue
            else:
                target = posixpath.normpath(posixpath.join(posixpath.dirname(origin),unquote(parts.path))) if parts.path else origin
            if target not in files and target+"/README.md" in files:
                target += "/README.md"
            require(target in files,f"{origin} -> {link} is missing or not part of the edition")
            fragment = unquote(parts.fragment)
            if fragment:
                if target.endswith(".pdf"):
                    match = re.fullmatch(r"page=(\d+)",fragment)
                    require(match and 1 <= int(match[1]) <= limits[target],link)
                elif target.endswith(".md"):
                    require(fragment in headings(target),link)
                else:
                    match = re.fullmatch(r"L(\d+)(?:-L(\d+))?",fragment)
                    require(match and 1 <= int(match[1]) <= int(match[2] or match[1]) <= line_count(target),link)
            count += 1
    print(f"Checked {count} file, page, heading and source links in Markdown.")


def main():
    files = inventory("SHA256SUMS")
    files["SHA256SUMS"] = digest("SHA256SUMS")
    for name in ("checks/A01/SHA256SUMS","checks/A01/arity13/SHA256SUMS"):
        layer = inventory(name)
        require(layer.items() <= files.items(), "Nested inventory mismatch: "+name)
    print(f"Hashes for {len(files)-1} files and the two nested A01 inventories agree.")
    limits = catalog(files)
    long_manuscript()
    links(files, limits)
    print("File checks passed. For proof and matrix checks see REPRODUCE.md.")


if __name__=="__main__":
    main()
