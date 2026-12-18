"""Verification entry point for Lie homology and Yoneda products for free Jordan algebras.

Keep assertions on. Without options run the local certificate, word, and
short matrix checks. Larger reconstructions are independently selectable.
"""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

if not __debug__:
    raise SystemExit("Run Python without -O or PYTHONOPTIMIZE.")

HERE = Path(__file__).resolve().parent


def inventory():
    paths = set()
    for line in (HERE/"SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest,name = line.split("  ",1)
        p = (HERE/name).resolve()
        if p in paths or HERE not in p.parents:
            raise ValueError("Invalid inventory entry.")
        if hashlib.sha256(p.read_bytes()).hexdigest()!=digest:
            raise ValueError("Checksum mismatch for "+name)
        paths.add(p)
    print("Verified",len(paths),"source, certificate and documentation hashes.",flush=True)


def run(directory,script,*args):
    print("\nRunning",str(Path(directory)/script),*args,flush=True)
    subprocess.run([sys.executable,"-B","-u",script,*args],
                   cwd=HERE/directory,check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--characters-only",action="store_true",
                   help="Integrity, dimensions and rank records only, standard library.")
    p.add_argument("--direct",action="store_true",help="183 unmixed tree blocks and two exact rational extensions.")
    p.add_argument("--trees",action="store_true",help="Regenerate both maps of all 496 cyclic blocks.")
    p.add_argument("--binary",action="store_true",help="Full distinguished types in weights 19 and 20, and marking.")
    p.add_argument("--plane",action="store_true",help="Rebuild the 720 binary adjoint bounds in weights 8 to 19.")
    p.add_argument("--outer",action="store_true",help="Full weight 17 and 18 ranks, both outer cuts and all parent cuts.")
    p.add_argument("--construction",action="store_true",help="Rebuild the rational section and bound its coefficients.")
    p.add_argument("--all",action="store_true",help="Run all reconstructions, including all trees and binary shapes.")
    opt=p.parse_args()
    if opt.characters_only and any(v for k,v in vars(opt).items() if k!="characters_only"):
        p.error("Select either --characters-only or the desired matrix reconstructions.")
    if opt.all:
        opt.trees=opt.direct=opt.binary=opt.plane=opt.outer=opt.construction=True
    start=time.monotonic()
    inventory()
    run(".","bridge.py")
    run("binary","dimensions.py")
    run("plane","ranks.py")
    if opt.characters_only:
        print("No differential ranks were reconstructed.")
        return
    if sys.byteorder!="little":
        raise SystemExit("Use a little-endian machine for the binary matrices.")
    run("arity13","verify.py")
    run("products13","positive.py")
    run("products13","balanced_upper.py","--all")
    if opt.direct:
        run("arity13","direct.py","--through","11")
        run("products13","zero.py")
    run("plane","sign_corner.py")
    run("plane","fold.py")
    if opt.binary:
        os.environ["CHECK19_MINORS"]="1"
    for name in ["replay.py","determinant.py","marking.py"]:
        run("binary",name,*(["--full"] if opt.binary else []))
    run("outer","exact.py")
    run("outer","ambient_pairs.py","raw18.npz")
    run("outer","verify_product.py")
    run("outer","verify17.py")
    run("outer","bridge_layer.py")
    run("outer","layercheck.py")
    run("outer","cupcheck.py")
    run("outer","depth_exact.py")
    run("outer","depth_coupled.py")
    run("outer","depth18.py",*(["--full"] if opt.outer else []))
    run("outer","check.py",*(["--full","--products"] if opt.outer else []))
    if opt.construction:
        with tempfile.TemporaryDirectory(prefix="gauge-",dir=HERE) as temp:
            table=str(Path(temp)/"section.npz")
            run("outer","gauge.py",table)
            run("outer","bounds.py",table)
    if opt.plane:
        run("plane","ranks.py","--rebuild")
    if opt.trees:
        run("arity13","rank_blocks.py")
    print("\nAll requested checks passed in",round(time.monotonic()-start,1),"seconds.")
    omitted=[flag for flag in ("direct","trees","binary","plane","outer","construction")
             if not getattr(opt,flag)]
    print("Additional optional runs:",", ".join("--"+name for name in omitted) or "none")


if __name__=="__main__":
    main()
