"""Independent, integral checks of the ordinary-word certificates.

Usage: python -B exact.py raw18.npz
Requires a C++20 compiler (Clang or GCC with signed 128-bit integers)
and NumPy. The executable uses one thread, integer arithmetic and no
precomputed table of Lie brackets, recouplings, ranks or projections.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

HOME = Path(__file__).resolve().parent


def dump_rows(folder, data, tag, key, val, count, dtype):
    words, coeffs = data[key], data[val]
    if words.shape != (count, 3) or words.dtype != np.int32:
        raise ValueError('Incorrect word array ' + key)
    if coeffs.shape != (count, 2) or coeffs.dtype != dtype:
        raise ValueError('Incorrect coefficient array ' + val)
    path = folder / tag
    # A fixed-width record for the compiled checker. Bound checks are
    # performed independently of the NumPy presentation by the reader.
    np.hstack((words, coeffs)).astype('<i8', copy=False).tofile(path)
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('file', type=Path, nargs='?', default=HOME/'raw18.npz')
    ap.add_argument('--compiler', default=os.environ.get('CXX', 'clang++'))
    args = ap.parse_args()
    if sys.byteorder != 'little':
        raise SystemExit('Run on a little-endian machine.')
    with tempfile.TemporaryDirectory(prefix='exterior18-') as temp:
        folder = Path(temp)
        exe = folder/'verify.exe'
        with np.load(args.file, allow_pickle=False) as data:
            forms = dump_rows(folder, data, 'forms.bin', 'triple', 'values',
                              1269971, np.int64)
            cycles = dump_rows(folder, data, 'cycles.bin', 'cycle_keys',
                               'cycles', 6166, np.int32)
        static = ['-static'] if os.name == 'nt' else []
        subprocess.run([args.compiler, '-std=c++20', '-O3', *static,
                        str(HOME/'verify_raw.cpp'), '-o', str(exe)],
                       check=True)
        subprocess.run([str(exe), str(forms), str(cycles)], check=True)


if __name__ == '__main__':
    main()
