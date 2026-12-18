"""Create a local research note from the template, without publishing."""
import argparse
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("question",choices=["Q1","Q2","Q3","Q4","Q5"])
    parser.add_argument("slug",help="Short name using lowercase letters, digits and hyphens.")
    args=parser.parse_args()
    if len(args.slug)>56 or not re.fullmatch("[a-z0-9]+(?:-[a-z0-9]+)*",args.slug):
        parser.error("Use a short lowercase slug such as first-pencil.")
    parent=ROOT/"contributions"
    folder=parent/args.question/args.slug
    if parent.is_symlink() or folder.resolve().parent != parent/args.question:
        parser.error("Unexpected destination.")
    try:
        sha=subprocess.check_output(["git","rev-parse","--verify","HEAD"],cwd=ROOT,
                                    text=True,stderr=subprocess.DEVNULL).strip()
    except (FileNotFoundError,subprocess.CalledProcessError):
        sha="record-the-base-commit"
    text=(parent/"TEMPLATE.md").read_text(encoding="utf-8")
    text=text.replace("{{ID}}",args.question).replace("{{ISSUE}}",args.question[1:]).replace("{{BASE}}",sha)
    try:
        folder.mkdir(parents=True,exist_ok=False)
    except FileExistsError:
        parser.error("Choose a new slug. The selected folder already exists.")
    result=folder/"README.md"
    with result.open("x",encoding="utf-8",newline="\n") as out:
        out.write(text)
    print("Created",result.relative_to(ROOT).as_posix())


if __name__=="__main__":
    main()
