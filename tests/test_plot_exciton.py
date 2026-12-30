#!/usr/bin/env python3
"""End-to-end checks for plot_exciton.py. Pass wtb.x and optionally --mpiexec PATH."""
import argparse
from dataclasses import replace
from dataclasses import replace
from importlib.util import find_spec
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'utils'))
import plot_exciton as plot
import wannier2wtb as w90
import wtb_exciton as wf
import wtb_symmodels as models
from test_nonorth_optics_app import fixture


def wannier_fixture(path):
    # Two orthonormal functions. Their plotted second orbital has the
    # opposite sign to its Hamiltonian gauge, detectable from <1|x|2>.
    (path/'tb.dat').write_text('''NP
0
0
4 0 0
0 4 0
0 0 4
test
2
1
1
0 0 0 1 1 -1 0
0 0 0 2 1 0.4 0
0 0 0 1 2 0.4 0
0 0 0 2 2 1 0
''')
    (path/'basis_set-NP').write_text('1 X 1.36 1 1 0 0 0\n2 X 1.64 1 1 0 0 0\n')
    (path/'seed.wout').write_text('''a_1 4 0 0
a_2 0 4 0
a_3 0 0 4
Grid size = 4 x 4 x 4
Final State
WF centre and spread 1 (1.36,1,1) 0.2304
WF centre and spread 2 (1.64,1,1) 0.2304
''')
    (path/'seed_r.dat').write_text('''test
2
1
0 0 0 1 1 1.36 0 1 0 1 0
0 0 0 2 1 -0.48 0 0 0 0 0
0 0 0 1 2 -0.48 0 0 0 0 0
0 0 0 2 2 1.64 0 1 0 1 0
''')
    for i, samples in enumerate(([.8, .6], [-.6, .8]), 1):
        field = np.zeros((4, 4, 4))
        field[1:3, 1, 1] = samples
        plot.write_xsf(path/f'seed_{i:05d}.xsf', [np.arange(4)]*3, field)


def check_wannier(path, ex):
    tau = wf.wannier_centres(ex, None)
    close(wf.wannier_centres(ex, path/'seed_r.dat'), tau)
    close(wf.wannier_centres(ex, path/'seed.wout'), tau)
    xyz, weights = wf.site_weights(ex, tau, 1)
    close(weights.sum(), 1.)
    # Compare the FFT to the coherent direct sum at each site, with
    # k+Q on the electron, conjugated k on the pinned hole.
    prob = []
    for r in xyz:
        m = np.argmin(abs((r[0]-tau[:, 0]+2) % 4 - 2))
        phase = np.exp(1j*(ex.k+ex.q) @ (r-tau[m]))
        prob.append(abs(np.sum(ex.a[:, 0, 0]*ex.bands[:, 1, m]*ex.bands[:, 0, 0].conj()*phase))**2)
    close(weights, prob/np.sum(prob), atol=1.e-6)
    groups, ns = wf.wannier_basis(ex, path/'seed')
    hole = wf.hole_bloch(ex, groups, ns, [1., 1., 1.])
    d = wf.electron_coefficients(ex, hole)
    points = [[2., 1., 1.], [6., 1., 1.], [-2., 1., 1.], [1.5, 1., 1.]]
    psi = wf.real_space(ex, groups, d, points)[:, 0, 0]
    v = ex.bands[:, 0] @ [.8, .6]
    c = ex.bands[:, 1] @ [.6, -.8]
    a = ex.a[:, 0, 0]*v.conj()
    ref = [np.mean(a*c*np.exp(1j*(ex.k+ex.q)[:, 0]*r)) for r in [0, 4, -4]]
    ref.append(np.mean(a*(ex.bands[:, 1] @ [.7, -.1])))
    close(psi, ref, atol=2e-7)


def check_orbitals(path, ex):
    # Minimal FDF + numerical radial function. Check all images across a
    # boundary against a direct molecular-orbital sum with sisl.
    import sisl
    (path/'test.fdf').write_text('''NumberOfSpecies 1
NumberOfAtoms 2
%block ChemicalSpeciesLabel
1 1 H
%endblock ChemicalSpeciesLabel
LatticeConstant 1.0 Ang
%block LatticeVectors
1 0 0
0 4 0
0 0 4
%endblock LatticeVectors
AtomicCoordinatesFormat Ang
%block AtomicCoordinatesAndAtomicSpecies
0 0 0 1
0.32 -0.12 0.08 1
%endblock AtomicCoordinatesAndAtomicSpecies
''')
    (path/'H.ion.xml').write_text('''<ion><label>H</label><z>1</z><mass>1</mass>
<paos><orbital n="1" l="0" z="1" population="1" ispol="0">
<radfunc><npts>6</npts><delta>0.5</delta><cutoff>2.5</cutoff>
<data>0 1 0.5 0.7 1 0.4 1.5 0.2 2 0.05 2.5 0</data></radfunc>
</orbital></paos></ion>''')
    groups, ns = wf.siesta_basis(ex, path/'test.fdf')
    orb = sisl.get_sile(str(path/'H.ion.xml')).read_basis().orbitals[0]
    points = np.array([[.15, .1, .25], [-.75, 0, .1], [1.3, -.1, .15]])
    val = wf.hole_bloch(ex, groups, ns, points[0])
    psi = wf.real_space(ex, groups, wf.electron_coefficients(ex, val), points)[:, 0, 0]

    def bloch(k, bands):
        result = np.zeros((len(points), len(k)), complex)
        for i in range(-4, 5):
            for j, centre in enumerate(ex.tau):
                values = orb.psi(points-centre-[i, 0, 0])
                result += values[:, None]*bands[:, j]*np.exp(1j*i*k[:, 0])
        return result

    v = bloch(ex.k, ex.bands[:, 0])[0]
    c = bloch(ex.k+ex.q, ex.bands[:, 1])
    close(psi, np.mean(ex.a[:, 0, 0]*v.conj()*c, axis=1), atol=1.e-7)
    r = np.linspace(1e-5, orb.R, 1500)
    check_orbital_file(path, ex, dict(r=r, f=orb.psi(np.outer(r, [0, 0, 1]))*np.sqrt(4*np.pi)), points, psi)


def check_orbital_file(path, ex, radial, points, psi):
    """--orbitals: *_orb.npz of the basis and of a Loewdin model, and functions on a grid (*_wf.bin)"""
    def field(e, file, hole=points[0]):
        e, groups, ns = wf.orbital_basis(e, path/file)
        return wf.real_space(e, groups, wf.electron_coefficients(e, wf.hole_bloch(e, groups, ns, hole)), points)[:, 0, 0]

    n = len(ex.tau)
    basis = dict(format=1, lat=ex.lat, kind='NP', tau=ex.tau, start=[0, len(radial['r'])], **radial,
                 **{k: np.zeros(n, int) for k in ('l', 'm', 'spin', 'table')})
    np.savez(path/'s_orb.npz', **basis)
    close(field(ex, 's_orb.npz'), psi, atol=1e-5)
    # T(k) of three cells: the coefficients c' of the model are those with c = T(k) c'
    cells = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0]])
    t = np.array([[[1, .2], [.1, 1]], [[.1, .3j], [0, .1]], [[.2, 0], [.1, -.1]]])
    np.savez(path/'w_orb.npz', **basis, T_R=cells, T=t, centres=ex.tau, atoms=ex.tau)
    back = [[np.linalg.solve(np.tensordot(np.exp(1j*(cells @ ex.lat) @ k), t, 1), c) for k, c in zip(ks, ex.bands[:, b])]
            for b, ks in enumerate((ex.k, ex.k+ex.q))]
    close(field(replace(ex, dft='W', bands=np.swapaxes(back, 0, 1)), 'w_orb.npz'), psi, atol=1e-5)
    # grid: at its points the functions are the values of the file, with the period of the supercell
    M, size = np.array([5, 4, 3]), ex.mesh*np.array([5, 4, 3])
    w = np.random.default_rng(3).normal(size=(n, 1, *size, 2)) @ [1, 1j]
    with open(path/'g_wf.bin', 'wb') as f:
        f.write(b'WTBWF001')
        np.array([n, 1, *ex.mesh, *M], '<i4').tofile(f)
        f.write(bytes(32))
        for x in (ex.lat, ex.tau, np.ones(n)):
            np.asarray(x, '<f8').tofile(f)
        w.astype('<c8').tofile(f)
    groups, ns = wf.grid_basis(replace(ex, dft='W'), path/'g_wf.bin')
    for g in groups:
        i = np.rint(g.low*M).astype(int) + [[1, 2, 0], [3, 0, 1], [0, 1, 2]]
        close(g.evaluate(i/M)[:, 0, 0], w[g.orbitals[0], 0][tuple((i % size).T)], atol=1e-5)


def check_spin_and_gauge(ex):
    # Two spin blocks, multiple bands. Independent band phases must cancel.
    rng = np.random.default_rng(12345)
    nk, nc, nv = ex.a.shape
    phi = rng.normal(size=(nk, ex.bands.shape[-1]//2))
    def evaluate(x):
        hole = np.einsum('kvha,ka->kvh', x.bands[:, :nv].reshape(nk, nv, 2, -1), phi)
        return wf.electron_coefficients(x, hole)
    base = evaluate(ex)
    phase = np.exp(1j*rng.uniform(-np.pi, np.pi, (nk, nv+nc)))
    moved = replace(ex, bands=ex.bands*phase[:, :, None],
                    a=ex.a*phase[:, None, :nv]*phase[:, nv:, None].conj())
    close(evaluate(moved), base, atol=1e-12)
    assert base.shape[3:] == (2, ex.bands.shape[-1])
    close(np.sum(wf.reciprocal(ex)), 1., atol=1e-5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    command = [args.executable.resolve()]
    if args.mpiexec:
        command = [args.mpiexec.resolve(), '-n', '2'] + command
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')

    def run(path, **kw):
        (path/'out').mkdir(exist_ok=True)
        params = dict(DFT='S', BASIS_SET='"basis_set-NP"', PARAMS_FILE='"tb.dat"', PARAMS_FORMAT='text',
                      OUTPUT='"./out/"', CALC_DATA='"./out/"', NTHREADS=1, NGX=4, NGY=4, NGZ=1,
                      NOCPF=1, NBANDSV=1, NBANDSC=1, SIGMA=0., CSHIFT=.03, BSE='T', BSE_ALGO='cheev',
                      SPEC='F', SYSDIM='2D', COULOMB_POT='V2DTAVG', EDIEL=4., TEMP=0,
                      BSE_WF_EXPORT='T', EXC_WF_I=2, EXC_WF_F=3)
        params.update(kw)
        text = ''.join(f'{k}= {v}\n' for k, v in params.items())
        proc = subprocess.run(command, cwd=path, input=text, text=True, capture_output=True, env=env, timeout=120)
        assert proc.returncode == 0, proc.stdout[-700:]+proc.stderr[-2500:]
        return path/'out'

    with TemporaryDirectory() as directory:
        base = Path(directory)
        w = base/'wannier'
        w.mkdir()
        wannier_fixture(w)
        opts = dict(DFT='W', BSE_CENTER_FILE='"seed_r.dat"', SHIFT_1=.025)
        out = run(w, **opts)
        ex = wf.read_exciton(out/'exciton.bin')
        assert ex.state == 2 and wf.read_exciton(out/'exciton.bin', 3).state == 3
        with np.testing.assert_raises(ValueError):
            wf.read_exciton(out/'exciton.bin', 1)
        (w/'short.bin').write_bytes((out/'exciton.bin').read_bytes()[:-1])
        with np.testing.assert_raises(ValueError):
            wf.read_exciton(w/'short.bin')
        check_wannier(w, ex)
        for name in ['exc_wf_2.dat', 'exc_den_2.dat']:
            _, energy, q, k, value = plot.text_kspace(out/name, 2, None)
            close(energy, ex.energy, rtol=1e-6)
            close(k, ex.k, atol=5.1e-5)
            close(value, wf.reciprocal(ex), rtol=.0012)
        close(plot.text_kspace(out/'exc_wf_2.dat', 2, (1, 2))[-1], wf.reciprocal(ex, (1, 2)), rtol=.001)
        for mode in [['k', 'out/exc_wf_2.dat', '--transition', '1', '2', '--component', 'phase'],
                     ['sites', 'out/exciton.bin', '--hole-orbital', '1'],
                     ['real', 'out/exciton.bin', '--wannier', 'seed', '--hole', '1', '1', '1',
                      '--size', '4', '3', '2', '--grid', '9', '7', '5']]:
            subprocess.run([sys.executable, plot.__file__, *mode, '-o', mode[0]+'.png'], cwd=w, env=env, check=True)
            assert (w/(mode[0]+'.png')).stat().st_size > 1000
        field = np.load(w/'real.npz')['field']
        close(w90.read_xsf(w/'real.xsf')[-1], field)
        (w/'q.dat').write_text('GRID\n3 1 1\n')
        opts.update(BSE='F', BSE_BND='T', KPATH_BSE='"q.dat"', BSE_KPATH_CHECKPOINT='T')
        for temp in (0, 80):
            run(w, TEMP=temp, **opts)
            ex = wf.read_exciton(out/'exciton_q2.bin')
            close(ex.q, [np.pi/6, 0, 0], atol=2e-6)
            check_wannier(w, ex)
        s = base/'nonorth'
        s.mkdir()
        fixture(s, 0., 0.)
        out = run(s, BSE_WF_EXPORT='F', BSE_WF='T')
        assert not (out/'exciton.bin').exists()
        original = (out/'exc_wf_2.dat').read_bytes()
        run(s)
        assert (out/'exc_wf_2.dat').read_bytes() == original
        for options in [dict(BSE_REAL='T'), dict(TEMP=80)]:
            run(s, **options)
            ex = wf.read_exciton(out/'exciton.bin')
            close(np.abs(ex.a.ravel())**2, np.loadtxt(out/'exc_den_2.dat')[:, 3], rtol=.0006)
        if find_spec('sisl'):
            (s/'q.dat').write_text('GRID\n3 1 1\n')
            run(s, BSE='F', BSE_BND='T', KPATH_BSE='"q.dat"', SHIFT_1=.03)
            check_orbitals(s, wf.read_exciton(out/'exciton_q2.bin'))
        else:
            print('sisl unavailable, skipping numerical ion.xml test')
        h = base/'spin'
        info = models.write_model(models.model_hbn(soc=True), h, soc=True)
        for sym in ['PG', 'ALL']:
            out = run(h, NOCPF=info['nocpf'], NBANDSV=4, NBANDSC=4, BSE_SYM=sym, BASIS_SET='"basis_set-soc"', BSE_CENTER_FILE='"position.dat"')
            ex = wf.read_exciton(out/'exciton.bin')
            check_spin_and_gauge(ex)
            close(wf.reciprocal(ex), np.loadtxt(out/'exc_den_2.dat')[:, 3], rtol=.0006)
    print('plot_exciton: PASS')


if __name__ == '__main__':
    main()
