#!/usr/bin/env python3
"""KMESH_GEN= 2DBZ (BERRY_BZ= and OPT_BZ=) on every kind of 2D lattice.

Usage: python3 tests/test_2dbz_app.py /absolute/path/to/wtb.x

For each lattice: the k points are those of the NGX x NGY mesh of RK=, moved to the first Brillouin zone, with all the equivalent
points of the border and no other; the Berry curvature and the optical strengths are those of the KMESH_GEN= MKH run at the
equivalent point, and chern_number.dat is the same. Also the inputs that must stop: the former 2DHEX and 2DRET, no RK=, a cell that is not a layer in the xy plane.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from test_electronic_app import table

LATTICES = {'square': (3., 3., 90.), 'rectangular': (3., 4.7, 90.), 'hexagonal 120': (3.1, 3.1, 120.), 'hexagonal 60': (3.1, 3.1, 60.),
            'centered 75': (3.6, 3.6, 75.), 'oblique 100': (3., 4.2, 100.), 'skewed 35': (3., 5., 35.), 'skewed 150': (3., 8., 150.),
            'skewed 20': (3., 12., 20.)}
FILES = [f'bz_act_{x}.dat' for x in ('x', 'y', 'z', 'sp', 'sm')]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-2dbz-'))

    def wtb(name, cell, **extra):
        path = root/name.replace(' ', '-')
        (path/'out').mkdir(parents=True)
        rng = np.random.default_rng(3)
        lines = ['NP', '0.0', '0.0']+[' '.join(map(str, a)) for a in cell]+['# hr', '3', '5', '1 1 1 1 1']
        for r in ((0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)):
            if min(r) == 0:
                h = .4*(rng.uniform(-1, 1, (3, 3))+1j*rng.uniform(-1, 1, (3, 3)))
                keep = h
                if max(r) == 0:
                    h = np.diag([-2., -1.2, 1.9])+.3*(np.triu(h, 1)+np.triu(h, 1).conj().T)
            else:
                h = keep.conj().T
            lines += [f'{r[0]} {r[1]} {r[2]} {a+1} {b+1} {h[a, b].real:.8f} {h[a, b].imag:.8f}' for b in range(3) for a in range(3)]
        (path/'model.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n'+''.join(f'{i+1} X 0 0 0 0 0 0\n' for i in range(3)))
        config = {'DFT': '"W"', 'PARAMS_FILE': '"model.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis"', 'OUTPUT': '"./out/"',
                  'CALC_DATA': '"./out/"', 'NTHREADS': 2, 'SYSDIM': '"2D"', 'BERRY_BZ': 'T', 'OPT_BZ': 'T', 'NBANDSC': 1,
                  'NBANDSV': 1, **extra}
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'input.dat').write_text(text)
        proc = subprocess.run([str(executable)], cwd=path, input=text, capture_output=True, text=True, timeout=100)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        return path/'out', proc.stdout+proc.stderr

    def cell_of(a, b, angle):
        t = math.radians(angle)
        return np.array([[a, 0, 0], [b*math.cos(t), b*math.sin(t), 0], [0, 0, 15.]])

    def lattice(name, rk):
        cell = cell_of(*LATTICES[name])
        recip = 2*np.pi*np.linalg.inv(cell).T
        n = [int(max(1., rk*np.linalg.norm(b)/(2*np.pi)+.5)) for b in recip[:2]]
        out, log = wtb(f'{name} {rk} bz', cell, KMESH_GEN='"2DBZ"', RK=rk)
        ref, _ = wtb(f'{name} {rk} mkh', cell, NGX=n[0], NGY=n[1], NGZ=1)
        got = table(out/'bz_act_x.dat')[:, :3]
        # the expected points: all the k - G of the smallest length
        g = np.array([i*recip[0]+j*recip[1] for i, j in product(range(-12, 13), repeat=2)])
        want, source = [], []
        for m, (i, j) in enumerate(product(range(n[0]), range(n[1]))):
            image = i/n[0]*recip[0]+j/n[1]*recip[1]-g
            size = (image**2).sum(1)
            image = image[size < size.min()+2.e-5*(recip[0]@recip[0]+recip[1]@recip[1])]
            want += list(image)
            source += [m]*len(image)
        want = np.array(want)
        assert got.shape == want.shape, (name, 'points', len(got), 'expected', len(want))
        distance = np.linalg.norm(got[:, None]-want[None], axis=2)
        match = distance.argmin(1)
        assert distance.min(1).max() < 1.e-4 and len(set(match)) == len(want), (name, distance.min(1).max())
        source = np.array(source)[match]
        worst = 0.
        for file in FILES+['berry_curv_bz.dat']:
            a, b = table(out/file)[:, 3:], table(ref/file)[source, 3:]
            worst = max(worst, abs(a-b).max()/max(abs(b).max(), 1.e-6))
        assert worst < 1.e-3, (name, worst)
        chern = [[x for x in (o/'chern_number.dat').read_text().splitlines()] for o in (out, ref)]
        assert chern[0] == chern[1] and f'mesh: {n[0]} {n[1]} 1' in chern[0][1], (name, chern)
        return f'{name:14s} {n[0]:3d} x{n[1]:3d} mesh, {len(got):4d} points, largest relative difference {worst:.1e}'

    def refused(name, word, cell, **extra):
        out, log = wtb(name, cell, **extra)
        assert word in log and not (out/'berry_curv_bz.dat').exists(), (name, log)
        return f'{name}: stops'

    square = cell_of(3., 3., 90.)
    tilted = square+np.array([[0, 0, 0], [0, 0, 0], [1., 0, 0]])
    with ThreadPoolExecutor(4) as pool:
        jobs = [pool.submit(lattice, name, rk) for name in LATTICES for rk in (36.,)]
        jobs.append(pool.submit(lattice, 'hexagonal 120', 33.))  # 12 x 12: with the K points, three times each
        jobs += [pool.submit(refused, 'former 2DHEX', '2DBZ', square, KMESH_GEN='"2DHEX"', NGX=5, NGY=5),
                 pool.submit(refused, 'former 2DRET', '2DBZ', square, KMESH_GEN='"2DRET"', NGX=5, NGY=5),
                 pool.submit(refused, 'no RK', 'RK=', square, KMESH_GEN='"2DBZ"'),
                 pool.submit(refused, 'tilted cell', 'xy plane', tilted, KMESH_GEN='"2DBZ"', RK=20.)]
        failed = False
        for job in jobs:
            try:
                print(job.result())
            except AssertionError as error:
                failed = True
                print('FAILED', error)
    assert not failed, root
    print(f'2dbz_app: PASS ({len(LATTICES)} lattices); artifacts: {root}')


if __name__ == '__main__':
    main()
