#!/usr/bin/env python3
"""Z2= T against the parity criterion of Fu and Kane.

Usage: python3 tests/test_z2_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec]

Wilson-Dirac models (two orbitals of opposite parity, a deep third one, spin), 2D and 3D, trivial and topological, strong and weak,
DFT=W and DFT=S. The expected value of each plane is the product of the parities at its four time-reversal invariant momenta;
the models of wtb.x also have terms that break the inversion symmetry without closing the gap, which cannot change it.
Also a model without time-reversal symmetry and one with an exchange field: no invariant may be written.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from test_electronic_app import CELL

PAULI = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
ONE = np.eye(2)


def orbital(a, b):
    m = np.zeros((3, 3))
    m[a, b] = 1.
    return m


def model(mass, hop, dft, zeeman):
    """{R: (H, S)}, the mass term being mass + sum_i hop_i cos(k_i)"""
    tz, tx = orbital(0, 0)-orbital(1, 1), orbital(0, 1)+orbital(1, 0)
    mixed = orbital(0, 2)+orbital(2, 0)+.5*(orbital(1, 2)+orbital(2, 1))
    out = {(0, 0, 0): (np.kron(mass*tz+.15*tx-6.*orbital(2, 2)+.3*mixed, ONE)+zeeman*np.kron(np.eye(3), PAULI[2]), np.eye(6))}
    for i, t in enumerate(hop):
        if t == 0.:
            continue
        h = np.kron(t/2*tz, ONE)-.5j*np.kron(tx, PAULI[i])-.05j*np.kron(orbital(0, 0), PAULI[(i+1) % 3])
        s = np.kron(.02*np.eye(3)+.02*orbital(0, 1), ONE)*(dft == 'S')
        r = tuple(np.eye(3, dtype=int)[i])
        out[r], out[tuple(-x for x in r)] = (h, s), (h.conj().T, s.T)
    return out


def parity(mass, hop, c, half):
    """Z2 of the plane k_c = half/2: parity of the number of its momenta with an inverted mass"""
    return sum(mass+sum(t*(-1)**n for t, n in zip(hop, g)) < 0 for g in product((0, 1), repeat=3)
               if g[c] == half and not (hop[2] == 0. and g[2])) % 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-z2-'))

    def run(index, mass, hop, dft, ranks=1, zeeman=0., exchange=0.):
        path = root/str(index)
        (path/'out').mkdir(parents=True)
        h = model(mass, hop, dft, zeeman)
        lines = ['SOC', '0.0', '0.0']+[' '.join(map(str, a)) for a in CELL]
        lines += ['6', str(len(h)), '# x y z a b h ih s # #'] if dft == 'S' else ['# hr', '6', str(len(h)), '1 '*len(h)]
        for r, (m, s) in h.items():
            x = ' '.join(f'{v:.10f}' for v in np.array(r) @ CELL) if dft == 'S' else '{} {} {}'.format(*r)
            lines += [f'{x} {a+1} {b+1} {m[a, b].real:.10f} {m[a, b].imag:.10f}'+(f' {s[a, b]:.10f}' if dft == 'S' else '')
                      for b in range(6) for a in range(6)]
        (path/'model.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n'+''.join(f'{i+1} X 0 0 0 0 0 {1-2*(i % 2)}\n' for i in range(6)))
        text = f'''DFT= "{dft}"\nPARAMS_FILE= "model.dat"\nPARAMS_FORMAT= "text"\nBASIS_SET= "basis"\nOUTPUT= "./out/"
CALC_DATA= "./out/"\nNTHREADS= {2//ranks}\nZ2= T\nNGX= 8\nNGY= 8\nNGZ= {8 if hop[2] else 1}\nSPIN_EXC= {exchange}\nMAG_Z= 1.0\n'''
        (path/'input.dat').write_text(text)
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        proc = subprocess.run(command, cwd=path, input=text, capture_output=True, text=True, timeout=100)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        file = path/'out/z2.dat'
        text = file.read_text() if file.exists() else ''
        got = {(int(c)-1, int(half)): int(z) for c, half, z in re.findall(r'k(\d)=(\d)/2 *Z2= *(\d)', text)}
        if zeeman or exchange:
            assert not got, (path, got)
            assert 'time-reversal' in text+proc.stdout+proc.stderr, path
            return f'mass {mass:4.1f} hop {hop} {dft}: refused without time-reversal symmetry'
        want = {(c, half): parity(mass, hop, c, half) for c in range(3) for half in (0, 1) if hop[2] or (c, half) == (2, 0)}
        assert got == want, (path, got, want)
        label = f'mass {mass:4.1f} hop {hop} {dft} {ranks} rank(s): '
        if not hop[2]:
            return label+f'Z2 = {got[2, 0]}'
        indices = [int(x) for x in re.findall(r'\d', text.split('indices:')[1])]
        assert indices == [(want[0, 0]+want[0, 1]) % 2]+[want[c, 1] for c in range(3)], (path, indices)
        return label+'{} ; ({} {} {})'.format(*indices)

    two, three = (1., 1., 0.), (1., 1., 1.)
    n = 2 if args.mpiexec else 1
    jobs = [(m, two, d) for m in (-3., -1., 1., 3.) for d in 'WS']
    jobs += [(m, three, d, r) for m, d, r in ((-4., 'W', 1), (-2., 'S', n), (-.3, 'W', n), (2., 'W', 1), (.4, 'S', 1))]
    jobs += [(-.3, (1., 1., .5), 'W'), (-1.2, (1., .4, .5), 'S'), (-1., two, 'W', 1, .2), (-1., two, 'S', 1, 0., .2)]
    with ThreadPoolExecutor(4) as pool:
        for job in [pool.submit(run, i, *j) for i, j in enumerate(jobs)]:
            print(job.result())
    print(f'z2_app: PASS ({len(jobs)} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
