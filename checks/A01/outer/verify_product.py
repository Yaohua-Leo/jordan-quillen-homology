"""Exact verification of the weight-six times weight-twelve cup product.

Run python -B verify_product.py product18.npz. NumPy and a C++20 compiler
are sufficient. The verifier enumerates ordinary words and never constructs
a reduced rank matrix. No numerical rounding or modular lifting is used.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

home = Path(__file__).resolve().parent


def write_rows(folder, data, keys, values, n, slots):
    x, y = data[keys], data[values]
    if x.shape != (n, slots) or x.dtype != np.int32:
        raise ValueError("Invalid word array: " + keys)
    if y.shape != (n,) or y.dtype != np.int64:
        raise ValueError("Invalid coefficient array: " + values)
    name = folder / (keys + ".bin")
    np.column_stack((x, y)).astype('<i8', copy=False).tofile(name)
    return name


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('file', type=Path, nargs='?', default=home/'product18.npz')
    ap.add_argument('--compiler', default=os.environ.get('CXX', 'clang++'))
    args = ap.parse_args()
    if sys.byteorder != 'little':
        raise SystemExit('Use a little-endian machine.')
    with tempfile.TemporaryDirectory(prefix='cup18-') as d:
        folder = Path(d)
        with np.load(args.file, allow_pickle=False) as inputs:
            w6 = write_rows(folder, inputs, 'keys6', 'omega6', 22, 2)
            w12 = write_rows(folder, inputs, 'keys12', 'omega12', 816, 2)
            beta = write_rows(folder, inputs, 'triple', 'primitive', 1306851, 3)
        target = folder / 'check.exe'
        static = ['-static'] if os.name == 'nt' else []
        subprocess.run([args.compiler, '-std=c++20', '-O3', *static,
                        str(home/'verify_product.cpp'), '-o', str(target)],
                       check=True)
        subprocess.run([str(target), str(w6), str(w12), str(beta)], check=True)


if __name__ == '__main__':
    main()
