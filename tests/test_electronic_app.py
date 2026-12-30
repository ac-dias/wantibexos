#!/usr/bin/env python3
"""Values of the bands, the DOS and the effective mass against an independent calculation in numpy.

Usage: python3 tests/test_electronic_app.py /absolute/path/to/wtb.x

Generated models without any symmetry (oblique cell, complex H(R), three orbitals) without spin, spin polarized and with
spin-orbit coupling, orthogonal (DFT=W, with degeneracy factors) and not (DFT=S), with a Fermi level and a scissor:
  * bands.dat, bands_kpath_coord.dat: path, energies, <sigma> and orbital weights (ORB_W=, PROJ_ALGO= lowdin and mulliken);
  * gap files of the path and of the mesh;
  * dos.dat and spin_texture_band_*.dat: mesh, energies, spins, the total, integrated, spin and weighted DOS;
  * em_tensor*.dat: the inverse of the second derivatives of E(k), EF_MASS_ALGO= an and num, in 3D, 2D and 1D;
  * an exchange field (SPIN_EXC=) in the models with spin.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import math
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

CELL = np.array([[3., .2, 0.], [-.9, 3.4, .3], [.1, .4, 4.2]])
RECIP = 2*np.pi*np.linalg.inv(CELL).T
FERMI, SCISSOR, SIGMA, NE = .15, .4, .12, 301
MESH, SHIFT = (4, 3, 2), (.05, .02, .03)
PATH = [[0, 0, 0], [.5, 0, 0], [.5, .1, 0], [.2, .4, .3]]
NPATH = 7
HBAR2_M = 7.61996423  # hbar^2/m_e (eV A^2)
MASS_K = [('C', [.11, -.07, .2]), ('D', [.31, .12, .23])]
EXCHANGE, MAG = .13, np.array([.6, 0., .8])


class Model:
    """H(R) and S(R) on the lattice vectors, in the orbital order of the file"""

    def __init__(self, name):
        self.systype, self.dft = name.split('-')
        rng = np.random.default_rng(7)
        self.rvec = [r for r in product((-1, 0, 1), repeat=3) if sum(map(abs, r)) <= 2]
        self.deg = [1+(sum(map(abs, r)) == 2) for r in self.rvec] if self.dft == 'W' else [1]*len(self.rvec)
        spin = self.systype != 'NP'
        n = 6 if spin else 3
        self.n = n
        # spin (0 up, 1 down) and orbital of each index: SOC of DFT=W is interleaved, the others have up first
        interleaved = self.systype == 'SOC' and self.dft == 'W'
        self.spin = np.arange(n) % 2 if interleaved else np.arange(n)//3
        self.orb = np.arange(n)//2 if interleaved else np.arange(n) % 3
        onsite = np.array([-2.8, -1.7, 2.6])
        self.h, self.s = {}, {}
        for r in self.rvec:
            if r in self.h:
                continue
            size = .35/(1+sum(map(abs, r)))
            m = size*(rng.uniform(-1, 1, (n, n))+1j*rng.uniform(-1, 1, (n, n)))
            o = .05*size*rng.uniform(-1, 1, (3, 3))
            if self.systype == 'SP':
                m = m*(self.spin[:, None] == self.spin[None])
            if r == (0, 0, 0):
                m = (m+m.conj().T)/2+np.diag(onsite[self.orb]+.3*spin*(self.spin-.5))
                o = (o+o.T)/2+np.eye(3)
            back = tuple(-x for x in r)
            self.h[r], self.h[back] = m, m.conj().T
            s = o[np.ix_(self.orb, self.orb)]*(self.spin[:, None] == self.spin[None])
            if self.dft == 'W':
                s = np.eye(n)*(r == (0, 0, 0))
            self.s[r], self.s[back] = s, s.T
        self.h[0, 0, 0] = np.where(np.eye(n) > 0, self.h[0, 0, 0].real, self.h[0, 0, 0])

    def write(self, path):
        head = [self.systype, str(SCISSOR), str(FERMI)]+[' '.join(map(str, a)) for a in CELL]
        if self.dft == 'S':
            lines = head+[str(self.n), str(len(self.rvec)), '# x y z a b h ih s # #']
            for r in self.rvec:
                x = np.array(r) @ CELL
                lines += [' '.join(f'{v:.10f}' for v in x)+f' {a+1} {b+1} {self.h[r][a, b].real:.10f} '
                          f'{self.h[r][a, b].imag:.10f} {self.s[r][a, b]:.10f}' for b in range(self.n) for a in range(self.n)]
        else:
            lines = head
            for block in ([np.where(self.spin == s)[0] for s in (0, 1)] if self.systype == 'SP' else [np.arange(self.n)]):
                lines += ['# hr', str(len(block)), str(len(self.rvec))]
                lines += [' '.join(map(str, self.deg[i:i+15])) for i in range(0, len(self.deg), 15)]
                for r, d in zip(self.rvec, self.deg):
                    lines += [f'{r[0]} {r[1]} {r[2]} {i+1} {j+1} {d*self.h[r][a, b].real:.10f} {d*self.h[r][a, b].imag:.10f}'
                              for j, b in enumerate(block) for i, a in enumerate(block)]
        (path/'model.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n'+''.join(
            f'{i+1} X {.3*self.orb[i]} {.2*self.orb[i]} 0 0 0 {0 if self.systype == "NP" else 1-2*self.spin[i]}\n' for i in range(self.n)))

    def solve(self, k, exchange):
        """energies above the Fermi level (no scissor), eigenvectors in columns, S(k), the matrices of sigma"""
        phase = {r: np.exp(1j*np.dot(np.array(r) @ CELL, k)) for r in self.rvec}
        h = sum(phase[r]*self.h[r] for r in self.rvec)
        s = sum(phase[r]*self.s[r] for r in self.rvec)
        if self.systype == 'NP':
            sigma = [0*s, 0*s, s]
        else:
            pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
            up = np.where(self.spin == 0)[0]
            s0 = s[np.ix_(up, up)]
            sigma = [p[np.ix_(self.spin, self.spin)]*s0[np.ix_(self.orb, self.orb)] for p in pauli]
        if exchange:
            h = h+EXCHANGE*sum(m*p for m, p in zip(MAG, sigma))
        linv = np.linalg.inv(np.linalg.cholesky(s))
        e, v = np.linalg.eigh(linv @ h @ linv.conj().T)
        return e-FERMI, linv.conj().T @ v, s, sigma

    def states(self, k, exchange, lowdin, weight):
        """energies with the scissor, <sigma>, weight of the orbitals, weights of spin up and down, occupied bands"""
        e, c, s, sigma = self.solve(k, exchange)
        nocc = int((e <= 0).sum())
        spin = np.array([np.einsum('in,ij,jn->n', c.conj(), p, c).real for p in sigma]).T
        w, u = np.linalg.eigh(s)
        w = abs((u*np.sqrt(w)) @ u.conj().T @ c)**2 if lowdin else (c.conj()*(s @ c)).real
        updown = [(np.where(self.spin[:, None] == x, c, 0).conj()*(s @ np.where(self.spin[:, None] == x, c, 0))).real.sum(0)
                  for x in (0, 1)]
        return e+SCISSOR*(np.arange(self.n) >= nocc), spin, weight @ w, np.array(updown).T, nocc

    def mass(self, k, band, ndim, exchange):
        """inverse of the Hessian by central differences of fourth order, in double precision"""
        step, coeff = .002, {-2: 1/12, -1: -2/3, 1: 2/3, 2: -1/12}
        energy = {}

        def e(d):
            if d not in energy:
                energy[d] = self.solve(np.array(k)+step*np.array(d), exchange)[0][band]
            return energy[d]
        hess = np.zeros((ndim, ndim))
        for i in range(ndim):
            for j in range(ndim):
                for a, b in product(coeff, coeff):
                    d = [0, 0, 0]
                    d[i] += a
                    d[j] += b
                    hess[i, j] += coeff[a]*coeff[b]*e(tuple(d))/step**2
        return np.linalg.inv(hess/HBAR2_M)


def table(path):
    out = []
    for line in path.read_text().splitlines():
        if line.strip() and not line.lstrip().startswith('#'):
            out.append([float(x) for x in line.split()])
    assert out and np.isfinite(np.array(out)).all(), path
    return np.array(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    # the reader turns the keys into upper case: a case with a small letter is a flag that is silently ignored
    reader = (Path(__file__).resolve().parents[1]/'src/subroutines/module_input_read.F90').read_text()
    keys = re.findall(r'''^\s*case *\(["'](\w+=)["']\)''', reader, re.M)
    assert len(keys) > 100 and all(k == k.upper() for k in keys), [k for k in keys if k != k.upper()]
    root = Path(tempfile.mkdtemp(prefix='wtb-electronic-'))
    worst = {}
    failures = []

    def check(name, label, got, want, atol, rtol=0.):
        got, want = np.asarray(got), np.asarray(want)
        if got.shape != want.shape:
            failures.append((name, label, 'shape', got.shape, want.shape))
            return
        excess = abs(got-want)/(atol+rtol*abs(want))
        worst[label] = max(worst.get(label, 0.), abs(got-want).max())
        if excess.max() > 1.:
            where = np.unravel_index(excess.argmax(), excess.shape)
            failures.append((name, label, 'wtb.x', float(got[where]), 'numpy', float(want[where]), 'at', tuple(map(int, where))))

    def gaps(name, path, tag, kpts, energy, nocc):
        """gap-*.dat and cbm_vbm-*.dat of an insulator"""
        n = nocc[0]
        assert (nocc == n).all(), (name, 'the model is not an insulator')
        vbm, cbm = energy[:, n-1], energy[:, n]
        text = [line.split(':')[1] for line in (path/f'gap-{tag}.dat').read_text().splitlines() if '(eV)' in line]
        check(name, 'gap', [float(x) for x in text], [cbm.min()-vbm.max(), (cbm-vbm).min()], 1.e-5)
        rows = [line.split() for line in (path/f'cbm_vbm-{tag}.dat').read_text().splitlines()[2:]]
        check(name, 'band edges', np.array(rows, float),
              [[*kpts[vbm.argmax()], n, vbm.max()], [*kpts[cbm.argmin()], n+1, cbm.min()]], 1.e-5)

    def run(name, lowdin, exchange, sysdim):
        model = Model(name)
        algo = 'an' if lowdin else 'num'
        label = f'{name}-{algo}-{sysdim}'
        path = root/label
        (path/'out').mkdir(parents=True)
        model.write(path)
        weight = np.linspace(.2, 1.7, model.n)
        (path/'weights').write_text('\n'.join(f'{w:.8f}' for w in weight)+'\n')
        (path/'kpath').write_text(f'{len(PATH)}\n{NPATH}\n'+''.join(' '.join(map(str, k))+' X\n' for k in PATH))
        for coord, k in MASS_K:
            (path/f'mass_{coord}').write_text(f'{model.n}\n{coord}\n'+''.join(
                ' '.join(map(str, k))+f' {b+1} 1\n' for b in range(model.n)))
        for coord, kmass in MASS_K:
            first = coord == 'C'
            config = {'DFT': f'"{model.dft}"', 'PARAMS_FILE': '"model.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis"',
                      'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"', 'NTHREADS': 2, 'SYSDIM': f'"{sysdim}"',
                      'NGX': MESH[0], 'NGY': MESH[1], 'NGZ': MESH[2], 'SHIFT_1': SHIFT[0], 'SHIFT_2': SHIFT[1], 'SHIFT_3': SHIFT[2],
                      'KPATH_FILE': '"kpath"', 'ORB_W': '"weights"', 'PROJ_ALGO': '"lowdin"' if lowdin else '"mulliken"',
                      'BANDS': 'T' if first else 'F', 'DOS': 'T' if first else 'F', 'SPIN_TXT': 'T', 'SIGMA': SIGMA, 'NEDOS': NE,
                      'EM_TENSOR': 'T', 'EF_MASS_ALGO': f'"{algo}"', 'EM_FILE': f'"mass_{coord}"', 'dK': .02,
                      'SPIN_EXC': EXCHANGE if exchange else 0., 'MAG_X': MAG[0], 'MAG_Y': MAG[1], 'MAG_Z': MAG[2]}
            text = ''.join(f'{k}= {v}\n' for k, v in config.items())
            (path/f'input_{coord}.dat').write_text(text)
            proc = subprocess.run([str(executable)], cwd=path, input=text, capture_output=True, text=True, timeout=120)
            (path/f'run_{coord}.log').write_text(proc.stdout+proc.stderr)
            assert proc.returncode == 0, path/f'run_{coord}.log'
            # effective mass: printed with four decimals
            lines = next((path/'out').glob('em_tensor*')).read_text().splitlines()
            ndim = int(sysdim[0])
            k = np.array(kmass) if first else np.array(kmass) @ RECIP
            energy = model.states(k, exchange, lowdin, weight)[0]
            starts = [i for i, line in enumerate(lines) if line.startswith(' kx,ky,kz')]
            assert len(starts) == model.n, (label, len(starts))
            for band, start in enumerate(starts):
                check(label, 'mass: k and energy', np.array(lines[start+1].split(), float), [*k, band+1, energy[band]], 1.1e-4)
                body = [line for line in lines[start+2:start+5+ndim] if line.strip() and 'Mass' not in line][:ndim]
                got = np.array([line.split() for line in body], float)
                want = model.mass(k, band, ndim, exchange)
                check(label, f'1/m ({algo})', np.linalg.inv(got), np.linalg.inv(want), 2.e-3 if lowdin else 5.e-3,
                      2.e-3*max(1., abs(want).max()**.5) if lowdin else 2.e-2)
        out = path/'out'

        # bands: the path has pairs of points, both ends included
        kpts = np.array([np.array(a)+(np.array(b)-np.array(a))*t for a, b in zip(PATH[::2], PATH[1::2])
                         for t in np.linspace(0, 1, NPATH)]) @ RECIP
        ref = [model.states(k, exchange, lowdin, weight) for k in kpts]
        energy, spin, orbital = (np.array([r[i] for r in ref]) for i in range(3))
        shape = (model.n, len(kpts))
        got = table(out/'bands.dat').reshape(*shape, 6)
        coord = table(out/'bands_kpath_coord.dat').reshape(*shape, 5)
        check(label, 'bands: k', coord[0, :, :3], kpts, 2.e-6)
        length = np.linalg.norm([(np.array(b)-np.array(a)) @ RECIP for a, b in zip(PATH[::2], PATH[1::2])], axis=1)
        x = np.concatenate([length[:i].sum()+length[i]*np.linspace(0, 1, NPATH) for i in range(len(length))])/length.sum()
        check(label, 'bands: path', np.array([got[:, :, 0], coord[:, :, 3]]), np.broadcast_to(x, (2, *shape)), 1.e-6)
        check(label, 'bands: energy', got[:, :, 1].T, energy, 1.e-5)
        check(label, 'bands: <sigma>', got[:, :, 2:5].transpose(1, 0, 2), spin, 2.e-5)
        check(label, 'bands: weight', got[:, :, 5].T, orbital, 2.e-5)
        gaps(label, out, 'kpath', kpts, energy, np.array([r[4] for r in ref]))

        # DOS: k = (i/N + shift).b
        kpts = np.array([np.array(i)/MESH+SHIFT for i in product(*map(range, MESH))]) @ RECIP
        ref = [model.states(k, exchange, lowdin, weight) for k in kpts]
        energy, spin, orbital, updown = (np.array([r[i] for r in ref]) for i in range(4))
        texture = np.array([table(out/f'spin_texture_band_{b+1}.dat') for b in range(model.n)]).transpose(1, 0, 2)
        check(label, 'mesh: k', texture[:, 0, :3], kpts, 1.e-4)
        check(label, 'mesh: energy', texture[:, :, 3], energy, 1.e-4)
        check(label, 'mesh: <sigma>', texture[:, :, 4:], spin, 1.e-4)
        gaps(label, out, 'kmesh', kpts, energy, np.array([r[4] for r in ref]))
        grid = np.linspace(energy.min(), energy.max(), NE)
        x = (grid[:, None]-energy.ravel())/SIGMA
        gauss = np.exp(-x**2/2)/(SIGMA*math.sqrt(2*math.pi))/len(kpts)
        step = np.array([[.5*(1+math.erf(v/math.sqrt(2))) for v in row] for row in x]).sum(1)/len(kpts)
        f = 2. if model.systype == 'NP' else 1.
        want = [grid, f*gauss.sum(1), f*step, f*gauss @ orbital.ravel()]
        if model.systype != 'NP':
            want[3:3] = [gauss @ updown[:, :, 0].ravel(), -gauss @ updown[:, :, 1].ravel()]
        check(label, 'dos', table(out/'dos.dat'), np.array(want).T, 3.e-4, 1.e-4)

    jobs = [(f'{s}-{d}', lowdin, exchange and s != 'NP', dim) for s in ('NP', 'SP', 'SOC') for d in 'WS'
            for lowdin, exchange, dim in ((True, False, '3D'), (False, True, '2D'), (True, True, '1D'))]
    with ThreadPoolExecutor(4) as pool:
        for job in [pool.submit(run, *j) for j in jobs]:
            job.result()
    for label, error in worst.items():
        print(f'{label:20s} largest difference {error:.1e}')
    for failure in failures:
        print('FAIL', *failure)
    assert not failures, (len(failures), 'comparisons failed', root)
    print(f'electronic_app: PASS ({2*len(jobs)} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
