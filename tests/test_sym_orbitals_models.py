#!/usr/bin/env python3
"""Model invariance of the orbital transformations of src/subroutines/sym_orbitals.F90 (standard library only).

Usage: python3 tests/test_sym_orbitals_models.py [--exe build/tests/test_sym_orbitals.x] [--workdir DIR]
                                                 [--models hbn,rocksalt,pmmn] [--tol 1e-12] [--ctol 1e-10]

For each model of utils/wtb_symmodels.py (h-BN P-6m2, rocksalt Fm-3m, Pmmn), with and without spin-orbit coupling, the
model is written (tb.dat, basis_set-NP or basis_set-soc) into the work directory (a temporary directory by default),
the space-group operations {W|t} of tests/data/sym_irreps_ref.json (spglib, on the same lattice) into ops.dat, and the
compiled test driver (`test_sym_orbitals.x model DIR TOL`, built from tests/test_sym_orbitals.F90) applies every
operation with so_basis_build, so_atom_blocks and so_apply_ug:
  * dH, dS: H_pi(a)pi(b)(W n + L_b - L_a) = U_a H_ab(n) U_b^+ and the same for S; images missing from the file count
    as zero (eV for H);
  * dHk, dSk, dU: H(Rk) = U_g(k) H(k) U_g(k)^+, S(Rk) likewise and U_g unitary at four k points, with U_g(k) from
    so_apply_ug (the phases exp(-i Rk.L_a) of the nonsymmorphic Pmmn and of the mirrors of the slabs included);
  * dC: the vectors U_g c(k) solve H(Rk) c = E S(Rk) c (residual, --ctol).
dH, dS, dHk, dSk and dU must be below --tol.  This is the end-to-end check that the signs of the real harmonics, of
D^l(R) and of the SU(2) matrices agree with the models.  The model files go to a temporary directory unless --workdir
is given (never into the repository, which lives in Dropbox).
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True          # no __pycache__ next to utils/ in the repository
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'utils'))
import wtb_symmodels as M  # noqa: E402

MODELS = ['hbn', 'rocksalt', 'pmmn']
KEYS = ['dH', 'dS', 'dHk', 'dSk', 'dU', 'dC']


def write_ops(path, ops):
    """ops.dat: the number of operations, then for each W by rows (integers) and t (fractional)"""
    lines = [str(len(ops))]
    for op in ops:
        for row in op['W']:
            lines.append(' '.join(str(int(v)) for v in row))
        lines.append(' '.join(repr(float(v)) for v in op['t']))
    Path(path).write_text('\n'.join(lines) + '\n')


def parse(out):
    """the per-operation lines ' op N det D dH x dS x dHk x dSk x dU x dC x' of the driver"""
    ops = []
    for line in out.splitlines():
        p = line.split()
        if len(p) >= 4 and p[0] == 'op':
            rec = {'op': int(p[1]), 'det': int(p[3])}
            for k in range(4, len(p) - 1, 2):
                rec[p[k]] = float(p[k + 1])
            ops.append(rec)
    return ops


def run_case(exe, work, name, soc, ref, tol, ctol):
    model = M.MODELS[name](soc=soc)
    d = Path(work) / (name + ('-soc' if soc else ''))
    M.write_model(model, d, soc=soc, rmatrix=False)
    entry = ref['models'][name]
    # the operations of the JSON belong to the lattice of the model
    lat_err = max(abs(a - b) for ra, rb in zip(entry['lattice'], model.lattice) for a, b in zip(ra, rb))
    write_ops(d / 'ops.dat', entry['operations'])
    proc = subprocess.run([str(exe), 'model', str(d), repr(tol)], capture_output=True, text=True)
    ops = parse(proc.stdout)
    # a NaN counts as the worst value (max() keeps the first of nan and x, so it would drop a later NaN)
    worst = {k: max((o.get(k, math.inf) for o in ops), key=lambda v: math.inf if math.isnan(v) else v, default=math.inf)
             for k in KEYS}
    ok = (proc.returncode == 0 and lat_err < 1e-12 and len(ops) == len(entry['operations'])
          and all(worst[k] <= tol for k in KEYS[:5]) and worst['dC'] <= ctol)
    label = name + (' --soc' if soc else '')
    print('%s %-14s %-6s %2d operations  dH %.1e  dS %.1e  dHk %.1e  dSk %.1e  dU %.1e  dC %.1e' % (
        'PASS' if ok else 'FAIL', label, entry['international'], len(ops), *[worst[k] for k in KEYS]))
    if not ok:
        if lat_err >= 1e-12:
            print('  the lattice of the JSON differs from the model by %.2e' % lat_err)
        sys.stdout.write(proc.stdout + proc.stderr)
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--exe', default=str(ROOT / 'build' / 'tests' / 'test_sym_orbitals.x'),
                    help='the compiled tests/test_sym_orbitals.F90')
    ap.add_argument('--workdir', help='directory for the model files (default: a temporary directory)')
    ap.add_argument('--models', default=','.join(MODELS), help='comma-separated models of utils/wtb_symmodels.py')
    ap.add_argument('--tol', type=float, default=1e-12, help='largest dH, dS, dHk, dSk, dU')
    ap.add_argument('--ctol', type=float, default=1e-10, help='largest eigenvector residual dC')
    a = ap.parse_args(argv)
    exe = Path(a.exe)
    if not exe.exists():
        print('FAIL: no test driver %s (build tests/test_sym_orbitals.F90 first)' % exe)
        return 1
    ref = json.loads((ROOT / 'tests' / 'data' / 'sym_irreps_ref.json').read_text())
    names = [n for n in a.models.split(',') if n]
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(a.workdir) if a.workdir else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        results = [run_case(exe, work, n, soc, ref, a.tol, a.ctol) for n in names for soc in (False, True)]
    print('sym_orbitals models: %s (%d cases)' % ('PASS' if all(results) else 'FAIL', len(results)))
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
