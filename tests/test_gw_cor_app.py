#!/usr/bin/env python3
"""Values of the BSE with the GW correction (GW_COR= T), at TEMP= 0 and at finite temperature, on the mesh and on the q path.

Usage: python3 tests/test_gw_cor_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec]

A generated model of four orbitals (DFT=W, 2+2 bands, numpy needed) with a correction file written by the test, against runs
without GW_COR=:
  * the same correction for every conduction band is the scissor of PARAMS_FILE=: same energies and optical strengths;
  * a different correction for each band is the Hamiltonian H(k) + sum_n d_n |n><n|, whose H(R) on the k mesh is exact: same
    exciton energies, on the mesh and at the q points of the mesh (its dH/dk is another one, so not the strengths).
TEMP= 3000 makes the Fermi factors differ from one, so they must take the corrected energies too.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

import numpy as np

MESH = (5, 3)
RGRID = [(a, b) for a in range(-2, 3) for b in range(-1, 2)]
SCISSOR = .7
BANDS = [-.35, .1, .5, .9]


def model():
    """H(R) real, H(-R) = H(R)^T, on the lattice vectors of the mesh"""
    rng = np.random.default_rng(3)
    h = {r: np.zeros((4, 4)) for r in RGRID}
    h[0, 0] = np.diag([-1.6, -.9, .8, 1.7])
    for r in ((0, 0), (1, 0), (0, 1)):
        t = .12*rng.uniform(-1, 1, (4, 4))
        h[r] = h[r]+t
        h[-r[0], -r[1]] = h[-r[0], -r[1]]+t.T
    return h


def corrected(h, shift):
    """H(R) of H(k) + sum_n shift_n |n><n|"""
    out = {r: np.zeros((4, 4), complex) for r in RGRID}
    for i in range(MESH[0]):
        for j in range(MESH[1]):
            phase = {r: np.exp(2j*np.pi*(i*r[0]/MESH[0]+j*r[1]/MESH[1])) for r in RGRID}
            e, v = np.linalg.eigh(sum(phase[r]*h[r] for r in RGRID))
            assert np.diff(e).min() > .02, 'degenerate bands: the correction per band is not defined'
            hk = (v*(e+shift)) @ v.conj().T
            for r in RGRID:
                out[r] += hk*phase[r].conj()/len(RGRID)
    assert max(abs(m.imag).max() for m in out.values()) < 1.e-12
    return {r: m.real for r, m in out.items()}


def table(path, columns):
    out = [[float(x) for x in line.split()[:columns]] for line in path.read_text().splitlines()
           if line.strip() and not line.lstrip().startswith('#')]
    assert out and np.isfinite(out).all(), path
    return np.array(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-gwcor-'))

    def run(name, h, temp, scissor=0., shift=None, ranks=1):
        path = root/name
        (path/'out').mkdir(parents=True)
        lines = ['NP', str(scissor), '0.', '3 0 0', '0 4 0', '0 0 9', '# hr', '4', str(len(RGRID)), ' '.join('1' for _ in RGRID)]
        lines += [f'{r[0]} {r[1]} 0 {m+1} {n+1} {h[r][m, n]:.10f} 0' for r in RGRID for n in range(4) for m in range(4)]
        (path/'hr.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n'+''.join(f'{i+1} X {.4*i} {.3*i} 0 0 0 0\n' for i in range(4)))
        (path/'kq.dat').write_text(f'2\n3\n0. 0. 0. G\n{2/MESH[0]} 0. 0. X\n')
        if shift is not None:
            (path/'out'/'gw_qp_energy_cor_avg.dat').write_text('#G0W0cor-avg\n'+''.join(f'{x}\n' for x in shift))
        config = {'DFT': '"W"', 'PARAMS_FILE': '"hr.dat"', 'BASIS_SET': '"basis"', 'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"',
                  'NTHREADS': 1, 'NGX': MESH[0], 'NGY': MESH[1], 'NGZ': 1, 'NOCPF': 2, 'NBANDSC': 2, 'NBANDSV': 2,
                  'KPATH_BSE': '"kq.dat"', 'BSE': 'T', 'BSE_BND': 'T', 'BSE_ALGO': '"cheev"', 'COULOMB_POT': 'V2DT',
                  'TEMP': temp, 'TA': '"VE"', 'ST': .2, 'PHAVG': .005, 'GW_COR': 'F' if shift is None else 'T'}
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'input.dat').write_text(text)
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        proc = subprocess.run(command, cwd=path, input=text, capture_output=True, text=True, timeout=120)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        assert proc.returncode == 0, path/'run.log'
        return table(path/'out'/'bse_oscf.dat', 7), table(path/'out'/'bands_bse.dat', 2)

    h = model()
    hgw = corrected(h, BANDS)
    worst, moved = 0., 1.
    for temp in (0., 80., 3000.):
        with ThreadPoolExecutor(4) as pool:
            jobs = {'plain': pool.submit(run, f'plain-{temp}', h, temp),
                    'scissor': pool.submit(run, f'scissor-{temp}', h, temp, scissor=SCISSOR),
                    'uniform': pool.submit(run, f'uniform-{temp}', h, temp, shift=[0., 0., SCISSOR, SCISSOR]),
                    'hgw': pool.submit(run, f'hgw-{temp}', hgw, temp),
                    'bands': pool.submit(run, f'bands-{temp}', h, temp, shift=BANDS)}
            if args.mpiexec:
                jobs['mpi'] = pool.submit(run, f'mpi-{temp}', h, temp, shift=BANDS, ranks=2)
            r = {k: j.result() for k, j in jobs.items()}
        checks = [('uniform', 'scissor', 0, slice(None)), ('uniform', 'scissor', 1, slice(None)),
                  ('bands', 'hgw', 0, 0), ('bands', 'hgw', 1, slice(None))]
        if args.mpiexec:
            checks += [('mpi', 'bands', 0, 0), ('mpi', 'bands', 1, slice(None))]
        for a, b, which, cols in checks:
            assert r[a][which].shape == r[b][which].shape, (temp, a, b)
            error = abs(r[a][which][:, cols]-r[b][which][:, cols]).max()
            print(f'TEMP= {temp:6.0f}  {a:8s} {b:8s} {("mesh", "q path")[which]:7s} {error:.1e}')
            worst = max(worst, error)
        moved = min(moved, abs(r['bands'][0][:, 0]-r['plain'][0][:, 0]).max())
    assert worst < 5.e-5, (worst, root)
    assert moved > .1, 'the correction changes nothing'
    print(f'gw_cor_app: PASS (largest difference {worst:.1e}); artifacts: {root}')


if __name__ == '__main__':
    main()
