"""Replay the paper's exact checks. Run from any working directory."""
from pathlib import Path
from subprocess import run
import sys


def main():
    here = Path(__file__).resolve().parent
    if sys.version_info < (3,10):
        raise SystemExit("Python 3.10 or newer is required.")
    print("Jordan derived traces. Exact verification with Python",sys.version.split()[0],flush=True)
    checks = ("verify_traces", "albert_point", "matrix_sizes", "albert_graphs",
              "seven_letters", "classify_seven", "albert_boundary")
    for module in checks:
        print(f"\n[{module}.py]",flush=True)
        run([sys.executable, "-B", str(here/(module+".py"))], cwd=here, check=True)
    print("\nAll seven checks passed.")


if __name__=="__main__":
    main()
