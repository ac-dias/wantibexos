#!/usr/bin/env python3
"""ff_qpath.py FDF OUTPREFIX QFILE [--ecut 100] [--spacing 0.15] [--first N --last M] [--skip-existing]

Form factors F_mn(R; Q+G) = <m,0| exp(i(Q+G).r) |n,R> of the SIESTA basis for the EXCHANGE term of the finite-Q BSE (BSE_FF with
BSE_BND= T in the wtb-qff build of WanTiBEXOS): one file per exciton momentum Q of the q-path (or q-grid) file QFILE, named
OUTPREFIX.x<8-digit index of the Q>, in the layout of utils/wtb_formfactor.py with ndir = 0: the list of 'exchange' vectors of the
file is Q+G for every reciprocal vector G with hbar^2 |Q+G|^2/2m <= ecut (eV), G = 0 included, Q+G = 0 left out (Q = 0: the file is
the G != 0 set of the Q=0 solver).  OUTPREFIX is the BSE_FF_FILE of the run (the file with the direct q of the mesh made by
siesta2wtb.py --formfactor --mesh N N 1 is OUTPREFIX itself).

QFILE is the KPATH_BSE file of the run: the path format (even number of endpoints, points per segment, endpoints in units of the
reciprocal vectors) or the GRID format, enumerated exactly as wtb.x does (kpathbse / qgridbse).  The index in the file name is the
index of the Q in that list (the loop variable of the q loop of wtb.x).

Needs the *.ion.nc / *.ion.xml files next to the fdf (as siesta2wtb.py --formfactor) and sisl (the packages/pyenv-sisl venv).
"""
import os
import sys
import time

import numpy as np
import sisl

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wtb_formfactor as wff  # noqa: E402


def read_qlist(path):
    """crystal coordinates of the Q of the list, in the order of wtb.x"""
    toks = open(path).read().split('\n')
    first = toks[0].split()
    if first and first[0].upper() == 'GRID':
        n = [int(x) for x in toks[1].split()[:3]]
        shift = [float(x) for x in toks[2].split()[:3]] if len(toks) > 2 and toks[2].strip() else [0.0, 0.0, 0.0]
        out = []
        for i in range(n[0]):
            for j in range(n[1]):
                for k in range(n[2]):
                    out.append(((i + shift[0]) / n[0], (j + shift[1]) / n[1], (k + shift[2]) / n[2]))
        return np.array(out)
    nks = int(first[0])
    npts = int(toks[1].split()[0])
    ks = np.array([[float(x) for x in toks[2 + i].split()[:3]] for i in range(nks)])
    out = []
    for j in range(nks // 2):
        a, b = ks[2 * j], ks[2 * j + 1]
        for i in range(npts):
            out.append(a + (b - a) * i / (npts - 1.0))
    return np.array(out)


def qg_vectors(lat, qfrac, ecut):
    """crystal coordinates of Q+G with hbar^2|Q+G|^2/2m <= ecut (eV), by length; Q+G = 0 left out"""
    B = wff.recip(lat)
    gmax = np.sqrt(ecut / wff.HB2M2)
    n = [int(np.ceil(gmax / np.linalg.norm(b))) + 2 for b in B]
    h = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing='ij')).reshape(3, -1).T
    qg = h + np.asarray(qfrac)[None, :]
    k2 = np.sum((qg @ B) ** 2, axis=1)
    keep = (k2 > 1e-12) & (wff.HB2M2 * k2 <= ecut * (1 + 1e-12))
    qg, k2 = qg[keep], k2[keep]
    return qg[np.lexsort((np.round(qg[:, 2], 9), np.round(qg[:, 1], 9), np.round(qg[:, 0], 9), np.round(k2, 8)))]


def main():
    a = sys.argv[1:]
    fdf, prefix, qfile = a[0], a[1], a[2]

    def opt(name, default, cast):
        return cast(a[a.index(name) + 1]) if name in a else default
    ecut = opt('--ecut', 100.0, float)
    spacing = opt('--spacing', 0.15, float)
    first = opt('--first', 1, int)
    last = opt('--last', None, int)
    skip = '--skip-existing' in a

    geom = sisl.get_sile(fdf).read_geometry()
    tshs = sisl.get_sile(fdf).read_hamiltonian(geometry=geom)
    lat = np.array(tshs.geometry.cell)
    tau, rad = [], []
    for ia, atom in enumerate(tshs.geometry.atoms):
        for orbital in atom.orbitals:
            tau.append(tshs.geometry.xyz[ia])
            rad.append(orbital.R)
    tau, rad = np.array(tau), np.array(rad)
    R = wff.lattice_vectors(lat, tau, rad, periodic=[n > 1 for n in tshs.geometry.nsc])
    grid = wff.Grid.with_spacing(lat, spacing)
    groups = []
    for ia, atom in enumerate(tshs.geometry.atoms):
        A = tshs.geometry.xyz[ia]
        rmax = max(orbital.R for orbital in atom.orbitals)
        lo, shape = grid.box(A, rmax)
        pts = grid.points(lo, shape).reshape(-1, 3) - A
        values = np.array([orbital.psi(pts) for orbital in atom.orbitals], dtype=np.float32)
        groups.append(wff.Group(tshs.geometry.a2o(ia, all=True), A, rmax, lo,
                                values.reshape((len(atom.orbitals),) + tuple(shape))))
    qs = read_qlist(qfile)
    last = len(qs) if last is None else min(last, len(qs))
    print('%d Q in %s; files %s.x%08d .. x%08d; %d orbitals, %d lattice vectors, ecut %.0f eV' % (
        len(qs), qfile, prefix, first, last, len(tau), len(R), ecut), flush=True)
    t0 = time.time()
    for idx in range(first, last + 1):
        name = '%s.x%08d' % (prefix, idx)
        if skip and os.path.exists(name) and os.path.getsize(name) > 0:
            continue
        qc = qg_vectors(lat, qs[idx - 1], ecut)
        tmp = name + '.tmp'
        w = wff.FFWriter(tmp, lat, tau, R, qc, 0, (1, 1, 1), ecut)
        wff.compute(w, grid, groups, R, [(qc, 0)], offsets=[0])
        w.close()
        os.replace(tmp, name)
        print('Q %d (%s): %d vectors, %.1f MB, %.0f s elapsed' % (idx, np.round(qs[idx - 1], 4), len(qc),
                                                               os.path.getsize(name) / 1e6, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
