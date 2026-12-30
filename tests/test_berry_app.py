#!/usr/bin/env python3
"""Values of BERRY= T and BERRY_BZ= T against an independent calculation in numpy.

Usage: python3 tests/test_berry_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec]

The generated models of test_electronic_app.py (no symmetry, oblique cell; without spin, spin polarized, spin-orbit coupling;
DFT=W with degeneracy factors and DFT=S; Fermi level, scissor and, with spin, an exchange field), with a position matrix
(BSE_CENTER_FILE), on the mesh and on the path. The reference works in the lattice gauge, where one expression holds for the two
kinds of basis, with dH/dk and dS/dk by finite differences:
    <n|di> (E_i-E_n) = c_n^+ [dH - E_i dS - i (E_i-E_n) sum_R e^{ikR} (r(R) - R S(R))] c_i
The position matrix has the layout of seedname_r.dat: like seedname_hr.dat, not divided by the degeneracy of each R.
Also the Chern number of a two-band model (Qi, Wu and Zhang), against the one of the link variables on the same mesh.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from test_electronic_app import CELL, EXCHANGE, MAG, MESH, NPATH, PATH, RECIP, SHIFT, Model, table

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


class BerryModel(Model):
    def __init__(self, name):
        super().__init__(name)
        self.h[0, 0, 0] = self.h[0, 0, 0]-1.2*np.diag(self.orb == 2)  # a smaller gap: larger curvature
        rng = np.random.default_rng(11)
        self.x = {}
        for r in self.rvec:
            if r in self.x:
                continue
            m = .6*(rng.uniform(-1, 1, (3, self.n, self.n))+1j*(self.dft == 'W')*rng.uniform(-1, 1, (3, self.n, self.n)))
            if self.systype == 'SP':
                m = m*(self.spin[:, None] == self.spin[None])
            if r == (0, 0, 0):
                m = (m+m.conj().transpose(0, 2, 1))/2
            self.x[r], self.x[tuple(-v for v in r)] = m, m.conj().transpose(0, 2, 1)
        # <a,0|r|b,R> = conj(<b,0|r|a,-R>) + R S_ab(R)
        self.r = {r: self.x[r]+(np.array(r) @ CELL)[:, None, None]*self.s[r]/2 for r in self.rvec}

    def write(self, path):
        super().write(path)
        lines = ['# position matrix', str(self.n), str(len(self.rvec))]
        for r, d in zip(self.rvec, self.deg):
            lines += [f'{r[0]} {r[1]} {r[2]} {a+1} {b+1} '+' '.join(f'{d*v.real:.8f} {d*v.imag:.8f}' for v in self.r[r][:, a, b])
                      for b in range(self.n) for a in range(self.n)]
        (path/'pos_r.dat').write_text('\n'.join(lines)+'\n')

    def curvature(self, k, exchange):
        """yz, xz, xy"""
        def hs(k):
            e, c, s, _ = self.solve(k, exchange)
            return np.array([s @ c @ np.diag(e) @ c.conj().T @ s, s])
        e, c, _, _ = self.solve(k, exchange)
        step = 1.e-3
        nocc = int((e <= 0).sum())
        gap = e[None, nocc:]-e[:nocc, None]
        lattice = np.array([np.array(r) @ CELL for r in self.rvec])
        phase = np.exp(1j*lattice @ k)
        m = []
        for a in range(3):
            dh, ds = sum(w*hs(k+n*step*np.eye(3)[a]) for n, w in ((-2, 1/12), (-1, -2/3), (1, 2/3), (2, -1/12)))/step
            pos = sum(p*(self.r[r][a]-x[a]*self.s[r]) for p, x, r in zip(phase, lattice, self.rvec))
            dh, ds, pos = ((c.conj().T @ y @ c)[:nocc, nocc:] for y in (dh, ds, pos))
            m.append((dh-e[None, nocc:]*ds)/gap-1j*pos)
        return [-2*(m[a]*m[b].conj()).sum().imag for a, b in ((1, 2), (0, 2), (0, 1))]


def chern_file(path):
    return {s.split()[0]: [float(x) for x in s.split()[1:]] for s in (path/'out/chern_number.dat').read_text().splitlines()
            if not s.startswith('#')}


def qwz(k, mass):
    """2D model with a gap closing at mass = 0 and 2: Chern number +-1 in between, 0 outside"""
    x, y = k @ CELL[0], k @ CELL[1]
    return np.sin(x)*PAULI[0]+np.sin(y)*PAULI[1]+(mass-2+np.cos(x)+np.cos(y))*PAULI[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-berry-'))

    def wtb(path, ranks, **extra):
        config = {'PARAMS_FILE': '"model.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis"', 'OUTPUT': '"./out/"',
                  'CALC_DATA': '"./out/"', 'NTHREADS': 2//ranks, 'BERRY_BZ': 'T', **extra}
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'out').mkdir()
        (path/'input.dat').write_text(text)
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        proc = subprocess.run(command, cwd=path, input=text, capture_output=True, text=True, timeout=100)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        assert proc.returncode == 0 and (path/'out/berry_curv_bz.dat').exists(), path/'run.log'
        return table(path/'out/berry_curv_bz.dat')

    def values(name, ranks):
        model = BerryModel(name)
        exchange = model.systype != 'NP'
        path = root/f'{name}-{ranks}'
        path.mkdir()
        model.write(path)
        (path/'kpath').write_text(f'{len(PATH)}\n{NPATH}\n'+''.join(' '.join(map(str, k))+'\n' for k in PATH))
        got = wtb(path, ranks, DFT=f'"{model.dft}"', SYSDIM='"3D"', BSE_CENTER_FILE='"pos_r.dat"', BERRY='T',
                  KPATH_FILE='"kpath"', NGX=MESH[0], NGY=MESH[1], NGZ=MESH[2], SHIFT_1=SHIFT[0], SHIFT_2=SHIFT[1],
                  SHIFT_3=SHIFT[2], SPIN_EXC=EXCHANGE if exchange else 0., MAG_X=MAG[0], MAG_Y=MAG[1], MAG_Z=MAG[2])
        mesh = np.array([np.array(i)/MESH+SHIFT for i in product(*map(range, MESH))]) @ RECIP
        assert abs(got[:, :3]-mesh).max() < 1.e-4, path
        file = next((path/'out').glob('berry_curv_kpath*'), None) or next(p for p in (path/'out').glob('*berry*') if '_bz' not in p.name)
        line = np.array([[float(x) for x in s.split()] for s in file.read_text().splitlines()[1:]])
        ends = np.array(PATH) @ RECIP
        kpts = np.array([a+(b-a)*t for a, b in zip(ends[::2], ends[1::2]) for t in np.linspace(0, 1, NPATH)])
        out = []
        for label, a, k in (('mesh', got[:, 3:], mesh), ('path', line[:, 1:], kpts)):
            want = np.array([model.curvature(q, exchange) for q in k])
            assert a.shape == want.shape, (path, label, a.shape, want.shape)
            out.append((f'{name} {ranks} rank(s) {label}', abs(a-want).max(), abs(want).max()))
        return out

    def chern(mass):
        path = root/f'chern-{mass}'
        path.mkdir()
        hop = {(0, 0, 0): (mass-2)*PAULI[2]}
        for r, p in (((1, 0, 0), PAULI[0]), ((0, 1, 0), PAULI[1])):
            hop[r] = PAULI[2]/2-.5j*p
            hop[tuple(-x for x in r)] = hop[r].conj().T
        lines = ['NP', '0.0', '0.0']+[' '.join(map(str, a)) for a in CELL]+['# hr', '2', str(len(hop)), '1 '*len(hop)]
        lines += [f'{r[0]} {r[1]} {r[2]} {a+1} {b+1} {h[a, b].real} {h[a, b].imag}' for r, h in hop.items() for b in (0, 1) for a in (0, 1)]
        (path/'model.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n1 X 0 0 0 0 0 0\n2 X 0 0 0 0 0 0\n')
        n = 48
        # the same layer, flat: on the map of the Brillouin zone the number comes from the mesh of the same RK=
        flat = root/f'chern-map-{mass}'
        flat.mkdir()
        (flat/'model.dat').write_text('\n'.join(lines[:3]+['3 0 0', '-.9 3.4 0', '0 0 4']+lines[6:])+'\n')
        (flat/'basis').write_text((path/'basis').read_text())
        wtb(flat, 1, DFT='"W"', SYSDIM='"2D"', KMESH_GEN='"2DBZ"', RK=60.)
        on_map = chern_file(flat)['b1-b2'][0]
        got = wtb(path, 1, DFT='"W"', SYSDIM='"2D"', NGX=n, NGY=n, NGZ=1)
        assert abs(on_map-chern_file(path)['b1-b2'][0]) < 1.e-4, (flat, on_map)
        # the flux through the plane of b1 and b2: Omega . (b1 x b2), with Omega = (yz, -xz, xy)
        number, phase = chern_file(path)['b1-b2']
        flux = (got[:, 3:]*[1, -1, 1]) @ np.cross(RECIP[0], RECIP[1])/n**2
        u = np.array([[np.linalg.eigh(qwz(np.array([i/n, j/n, 0]) @ RECIP, mass))[1][:, 0] for j in range(n)] for i in range(n)])

        def link(a, b):
            return (a.conj()*b).sum(-1)
        u1, u2 = np.roll(u, -1, 0), np.roll(u, -1, 1)
        u12 = np.roll(u1, -1, 1)
        # curvature = curl of i<u|du>: minus the phase of the product of the links
        links = -np.angle(link(u, u1)*link(u1, u12)*link(u12, u2)*link(u2, u)).sum()/(2*np.pi)
        return mass, flux.sum()/(2*np.pi), links, number, phase, len(chern_file(path))

    def chern_3d(axis, ranks):
        """layers of the model with mass 1 stacked along each lattice vector, in a non-orthogonal basis (DFT=S)"""
        path = root/f'chern-3d-{axis}'
        path.mkdir()
        a, b = (axis+1) % 3, (axis+2) % 3
        hop = {(0, 0, 0): (-PAULI[2], np.eye(2))}
        for d, h, o in ((a, PAULI[2]/2-.5j*PAULI[0], .08*np.eye(2)), (b, PAULI[2]/2-.5j*PAULI[1], np.array([[.05, .03], [-.02, .06]])),
                        (axis, .1*PAULI[2], .02*np.eye(2))):
            v = np.eye(3, dtype=int)[d]
            hop[tuple(v)], hop[tuple(-v)] = (h, o), (h.conj().T, o.T)
        lines = ['NP', '0.0', '0.0']+[' '.join(map(str, x)) for x in CELL]+['2', str(len(hop)), '# x y z a b h ih s # #']
        for v, (h, o) in hop.items():
            x = ' '.join(f'{y:.10f}' for y in np.array(v) @ CELL)
            lines += [f'{x} {i+1} {j+1} {h[i, j].real} {h[i, j].imag} {o[i, j]}' for j in (0, 1) for i in (0, 1)]
        (path/'model.dat').write_text('\n'.join(lines)+'\n')
        (path/'basis').write_text('# basis\n1 X 0 0 0 0 0 0\n2 X 0 0 0 0 0 0\n')
        (path/'pos_r.dat').write_text(f'# zero\n2\n{len(hop)}\n'+''.join(
            f'{v[0]} {v[1]} {v[2]} {i} {j} 0 0 0 0 0 0\n' for v in hop for j in (1, 2) for i in (1, 2)))
        wtb(path, ranks, DFT='"S"', SYSDIM='"3D"', NGX=9, NGY=8, NGZ=10, SHIFT_1=.03, BSE_CENTER_FILE='"pos_r.dat"')
        got = chern_file(path)
        want = {f'b{(i+1) % 3+1}-b{(i+2) % 3+1}': float(i == axis) for i in range(3)}
        assert got.keys() == want.keys() and all(abs(got[k][0]-want[k]) < 1.e-4 for k in want), (path, got)
        return got

    jobs = [(f'{s}-{d}', 1) for s in ('NP', 'SP', 'SOC') for d in 'WS']
    if args.mpiexec:
        jobs += [('SOC-S', 2), ('NP-W', 2)]
    failed = False
    with ThreadPoolExecutor(4) as pool:
        cherns = [pool.submit(chern, m) for m in (-.7, 1., 3.)]
        stacks = [pool.submit(chern_3d, i, 2 if args.mpiexec else 1) for i in range(3)]
        for job in [pool.submit(values, *j) for j in jobs]:
            for label, error, size in job.result():
                failed |= error > 2.e-4+2.e-4*size
                print(f'{label:26s} largest difference {error:.1e}, largest curvature {size:.2f} (A^2)')
        for job in cherns:
            mass, got, want, number, phase, planes = job.result()
            failed |= abs(got-want) > 2.e-3 or abs(number-want) > 1.e-4 or planes != 1
            print(f'Chern number, mass {mass:4.1f}: integral of the curvature {got:.4f}, chern_number.dat {number:.4f} (phase {phase:.3f}), '
                  f'links in numpy {want:.4f}')
        for job in stacks:
            print('Chern numbers of the stacked layers:', ', '.join(f'{k} {v[0]:.4f}' for k, v in job.result().items()))
        assert {abs(round(j.result()[2])) for j in cherns} == {0, 1}
    assert not failed, root
    print(f'berry_app: PASS ({len(jobs)+2*len(cherns)+len(stacks)} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
