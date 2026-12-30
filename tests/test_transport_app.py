#!/usr/bin/env python3
"""Values of BOLTZ= T against an independent calculation in numpy.

Usage: python3 tests/test_transport_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec]

The generated models of test_electronic_app.py (no symmetry, oblique cell; without spin, spin polarized, spin-orbit coupling;
DFT=W and DFT=S; Fermi level, scissor and, with spin, an exchange field). The band velocities of the reference are finite
differences of E(k). Compared: the transport distribution function, the conductivity (S/m), the Seebeck coefficient (V/K), the
electronic thermal conductivity at zero field (W/m/K), the power factor and ZT with KappaL_X/Y/Z=, for lifetimes that depend on
the direction and on the sign of the chemical potential.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from test_electronic_app import CELL, EXCHANGE, MAG, MESH, RECIP, SCISSOR, SHIFT, Model, table

HBAR = 6.582119569e-16  # eV s
KB = 8.617333262e-5     # eV/K
CHARGE = 1.602176634e-19
SIGMA, NE, TEMP = .1, 1501, 450.
MU = np.linspace(-3., 3., 7)
TAU = {'E': np.array([2.e-14, 3.e-14, 5.e-14]), 'H': np.array([1.e-14, 4.e-14, 7.e-15])}
KAPPA_L = np.array([1.5, 4., .7])


def integrate(y, x):
    return ((y[1:]+y[:-1])/2*np.diff(x)[:, None]).sum(0)


def reference(model, exchange):
    """energies, TDF without the lifetime, and the coefficients for each chemical potential"""
    kpts = np.array([np.array(i)/MESH+SHIFT for i in product(*map(range, MESH))]) @ RECIP
    energy, velocity = [], []
    step = 1.e-3
    for k in kpts:
        e = model.solve(k, exchange)[0]
        velocity.append([sum(c*model.solve(k+n*step*axis, exchange)[0] for n, c in ((-2, 1/12), (-1, -2/3), (1, 2/3), (2, -1/12)))
                         / step/HBAR for axis in np.eye(3)])
        energy.append(e+SCISSOR*(e > 0))
    energy, velocity = np.array(energy), np.array(velocity).transpose(0, 2, 1).reshape(-1, 3)
    grid = np.linspace(energy.min(), energy.max(), NE)
    gauss = np.exp(-((grid[:, None]-energy.ravel())/SIGMA)**2/2)/(SIGMA*math.sqrt(2*math.pi))
    tdf = (2. if model.systype == 'NP' else 1.)*gauss @ velocity**2/(abs(np.linalg.det(CELL))*len(kpts))
    out = []
    for mu in MU:
        x = (grid-mu)/(KB*TEMP)
        window = .25/(KB*TEMP)/np.cosh(np.clip(x/2, -300, 300))**2
        moment = [integrate((window*(grid-mu)**n)[:, None]*tdf, grid)*TAU['E' if mu > 0 else 'H'] for n in range(3)]
        sigma = moment[0]*CHARGE*1.e10
        seebeck = -moment[1]/moment[0]/TEMP
        kappa = moment[2]*CHARGE*1.e10/TEMP
        power = seebeck**2*sigma
        out.append([sigma, seebeck, kappa, power, power*TEMP/(kappa+KAPPA_L)])
    return grid, tdf, np.array(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-transport-'))
    names = ['elec_condutivity', 'seebeck', 'electron_thermal_conductivity', 'power_factor', 'ZT']
    worst = {}

    def run(name, sysdim, ranks):
        model = Model(name)
        exchange = model.systype != 'NP'
        path = root/f'{name}-{sysdim}-{ranks}'
        (path/'out').mkdir(parents=True)
        model.write(path)
        config = {'DFT': f'"{model.dft}"', 'PARAMS_FILE': '"model.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis"',
                  'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"', 'NTHREADS': 2//ranks, 'SYSDIM': f'"{sysdim}"',
                  'NGX': MESH[0], 'NGY': MESH[1], 'NGZ': MESH[2], 'SHIFT_1': SHIFT[0], 'SHIFT_2': SHIFT[1], 'SHIFT_3': SHIFT[2],
                  'BOLTZ': 'T', 'BTEMP': TEMP, 'SIGMA_BOLTZ': SIGMA, 'NEBOLTZ': NE, 'NEMU': len(MU), 'MU_I': MU[0], 'MU_F': MU[-1],
                  'SPIN_EXC': EXCHANGE if exchange else 0., 'MAG_X': MAG[0], 'MAG_Y': MAG[1], 'MAG_Z': MAG[2]}
        for i, axis in enumerate('XYZ'):
            config.update({f'ELFT_{axis}': TAU['E'][i], f'HLFT_{axis}': TAU['H'][i], f'KappaL_{axis}': KAPPA_L[i]})
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'input.dat').write_text(text)
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        proc = subprocess.run(command, cwd=path, input=text, capture_output=True, text=True, timeout=120)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        assert proc.returncode == 0, path/'run.log'

        def check(label, got, want, scale):
            assert got.shape == want.shape, (path, label, got.shape, want.shape)
            error = (abs(got-want)/scale).max()
            worst[label] = max(worst.get(label, 0.), error)
        grid, tdf, want = reference(model, exchange)
        got = table(path/'out'/f'TDF_{TEMP:.3f}_K.dat')
        check('energy grid (eV)', got[:, 0], grid, 1.)
        check('TDF', got[:, 1:], tdf, tdf.max(0))
        for i, label in enumerate(names):
            got = table(path/'out'/f'{label}_{TEMP:.3f}_K.dat')
            check('mu (eV)', got[:, 0], MU, 1.)
            ndim = int(sysdim[0]) if label == 'ZT' else 3
            # relative to the largest value of each direction: the coefficients change sign or vanish in between
            check(label, got[:, 1:], want[:, i, :ndim], abs(want[:, i, :ndim]).max(0))

    jobs = [(f'{s}-{d}', dim, 1) for s in ('NP', 'SP', 'SOC') for d, dim in (('W', '3D'), ('S', '2D'))]+[('NP-S', '1D', 1)]
    if args.mpiexec:
        jobs += [('SOC-S', '3D', 2), ('NP-W', '3D', 2)]
    with ThreadPoolExecutor(4) as pool:
        for job in [pool.submit(run, *j) for j in jobs]:
            job.result()
    for label, error in worst.items():
        print(f'{label:30s} largest difference {error:.1e}')
    assert max(worst.values()) < 1.e-4, root
    print(f'transport_app: PASS ({len(jobs)} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
