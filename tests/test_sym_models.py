#!/usr/bin/env python3
"""Regression of the symmetric test models (utils/wtb_symmodels.py) and of their orbital conventions.

Usage: python3 tests/test_sym_models.py [--full]

Standard library only:
  * the real harmonics have the SIESTA signs, p = (-y, z, -x), d = (xy, -yz, 3z^2-r^2, -xz, x^2-y^2), and are
    orthonormal up to l = 3;
  * D^l(R) is orthogonal, D(A) D(B) = D(AB), D(-1) = (-1)^l, and D^1 is the Cartesian rotation in the basis (-y, z, -x);
  * L_x, L_y, L_z of the real harmonics obey [L_x, L_y] = i L_z and L^2 = l(l+1);
  * every model is Hermitian, H_ji(-R) = H_ij(R)^*, and so are S and the spin-orbit models;
  * operations built by hand (the threefold axis and sigma_h of h-BN, with and without spin-orbit coupling, the
    fourfold and threefold axes and the inversion of rocksalt, the glide of Pmmn) leave H, S and the position matrix
    unchanged: H_pi(a)pi(b)(W n + L_b - L_a) = D H_ab(n) D^+, r -> D [R r + (t - L_a) S] D^+.
--full (needs numpy and spglib): every model with its spglib operations through utils/wtb_symmetrize.py --check, and
the space group numbers of the table of the models.
"""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'utils'))
import wtb_symmodels as M  # noqa: E402


def close(a, b, tol, label):
    assert abs(a - b) <= tol, (label, a, b)


def mat_err(a, b):
    return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def rot(axis, angle):
    x, y, z = axis
    n = math.sqrt(x * x + y * y + z * z)
    x, y, z = x / n, y / n, z / n
    c, s = math.cos(angle), math.sin(angle)
    v = 1 - c
    return [[c + x * x * v, x * y * v - z * s, x * z * v + y * s],
            [y * x * v + z * s, c + y * y * v, y * z * v - x * s],
            [z * x * v - y * s, z * y * v + x * s, c + z * z * v]]


def check_conventions():
    expect = {(1, -1): {(0, 1, 0): -1}, (1, 0): {(0, 0, 1): 1}, (1, 1): {(1, 0, 0): -1},
              (2, -2): {(1, 1, 0): 1}, (2, -1): {(0, 1, 1): -1}, (2, 1): {(1, 0, 1): -1},
              (2, 0): {(0, 0, 2): 2, (2, 0, 0): -1, (0, 2, 0): -1}, (2, 2): {(2, 0, 0): 1, (0, 2, 0): -1}}
    for (l, m), shape in expect.items():
        y = M.ylm(l, m)
        assert set(y) == set(shape), (l, m, y)
        ratio = [y[k] / v for k, v in shape.items()]
        assert ratio[0] > 0 and max(ratio) - min(ratio) < 1e-12, ('sign or shape of Y', l, m, y)
    for l in range(4):
        ys = [M.ylm(l, m) for m in range(-l, l + 1)]
        for i, a in enumerate(ys):
            for j, b in enumerate(ys):
                close(M.sphere_inner(a, b), 1.0 if i == j else 0.0, 1e-13, ('orthonormal', l))
    A = M.matmul(rot((0, 0, 1), 0.3), rot((1, 0, 0), 1.1))
    B = M.matmul(rot((1, 2, 3), -0.7), rot((0, 0, 1), 2.0))
    inv = [[-1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for l in range(4):
        da, db, dab = M.dmat(l, A), M.dmat(l, B), M.dmat(l, M.matmul(A, B))
        assert mat_err(M.matmul(da, db), dab) < 1e-13, ('representation', l)
        eye = [[1.0 if i == j else 0.0 for j in range(2 * l + 1)] for i in range(2 * l + 1)]
        assert mat_err(M.matmul(da, M.transpose(da)), eye) < 1e-13, ('orthogonal', l)
        assert mat_err(M.dmat(l, inv), [[(-1) ** l * x for x in r] for r in eye]) < 1e-13, ('parity', l)
    p = [[0, -1, 0], [0, 0, 1], [-1, 0, 0]]
    assert mat_err(M.dmat(1, A), M.matmul(M.matmul(p, A), M.transpose(p))) < 1e-13, 'D^1 in the basis (-y, z, -x)'
    for l in (1, 2, 3):
        L = M.lmat(l)
        n = 2 * l + 1

        def mm(a, b):
            return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        xy, yx = mm(L[0], L[1]), mm(L[1], L[0])
        assert max(abs(xy[i][j] - yx[i][j] - 1j * L[2][i][j]) for i in range(n) for j in range(n)) < 1e-12, ('[Lx,Ly]', l)
        l2 = [mm(L[a], L[a]) for a in range(3)]
        assert max(abs(sum(l2[a][i][j] for a in range(3)) - (l * (l + 1) if i == j else 0)) for i in range(n)
                   for j in range(n)) < 1e-12, ('L^2', l)


def check_hermitian(blocks):
    for r, (h, s) in blocks.items():
        mr = tuple(-x for x in r)
        assert mr in blocks, ('missing image', mr)
        h2, s2 = blocks[mr]
        n = len(h)
        for i in range(n):
            for j in range(n):
                assert abs(h[i][j] - h2[j][i].conjugate()) < 1e-12 and abs(s[i][j] - s2[j][i]) < 1e-12, ('Hermitian', r, i, j)


def su2(R):
    """exp(-i theta n.sigma/2) of a proper rotation"""
    tr = R[0][0] + R[1][1] + R[2][2]
    c = math.sqrt(max(0.0, 1.0 + tr)) / 2
    if c > 1e-6:
        x, y, z = (R[2][1] - R[1][2]) / (4 * c), (R[0][2] - R[2][0]) / (4 * c), (R[1][0] - R[0][1]) / (4 * c)
    else:   # a rotation by pi: n n^T = (R + 1)/2
        d = [math.sqrt(max(0.0, (R[i][i] + 1) / 2)) for i in range(3)]
        k = d.index(max(d))
        n = [(R[k][i] + (1.0 if i == k else 0.0)) / (2 * d[k]) for i in range(3)]
        x, y, z = n
    return [[complex(c, -z), complex(-y, -x)], [complex(y, -x), complex(c, z)]]


def covariance_error(model, R, t, soc=False):
    """largest change of H, S and r under the operation r -> R r + t (Cartesian), over every element of the model and
    of its transform (a missing image counts as zero)"""
    blocks, orbs = model.build(soc=soc)
    rm = model.rmatrix(blocks, orbs, soc=soc)
    lat = model.lattice
    at = M.transpose(lat)                                  # columns a_i
    ati = M.inv3(at)
    n = len(orbs)
    first, shells = {}, {}
    for i, (a, ish, l, m) in enumerate(orbs):
        first.setdefault((a, ish), i)
        if m == -l:
            shells.setdefault(a, []).append((ish, l))
    perm, offs = [], []
    for a, (sp, p) in enumerate(model.atoms):
        q = [sum(R[i][k] * p[k] for k in range(3)) + t[i] for i in range(3)]
        hit = None
        for b, (sp2, p2) in enumerate(model.atoms):
            f = [sum(ati[i][k] * (q[k] - p2[k]) for k in range(3)) for i in range(3)]
            if sp2 == sp and max(abs(v - round(v)) for v in f) < 1e-8:
                hit = (b, [int(round(v)) for v in f])
        assert hit is not None, ('no image of atom', a)
        perm.append(hit[0])
        offs.append(hit[1])
    W = [[int(round(v)) for v in row] for row in M.matmul(M.matmul(ati, R), at)]
    det = M.det3(R)
    spin = su2([[det * x for x in row] for row in R]) if soc else [[1.0]]
    ns = 2 if soc else 1
    # column j of the orbital transformation U: the (row, value) pairs, U[(s', pi(a) shell m'), (s, a shell m)]
    cols = {}
    for a in range(len(model.atoms)):
        for ish, l in shells[a]:
            D = M.dmat(l, R)
            i0, j0 = first[(a, ish)], first[(perm[a], ish)]
            for mp in range(2 * l + 1):
                for mm_ in range(2 * l + 1):
                    for s1 in range(ns):
                        for s2 in range(ns):
                            v = spin[s1][s2] * D[mp][mm_]
                            if v != 0:
                                cols.setdefault(s2 * n + i0 + mm_, []).append((s1 * n + j0 + mp, v))
    atom_of = [orbs[i % n][0] for i in range(ns * n)]
    acc = {}
    for r, (h, s) in blocks.items():
        for i in range(ns * n):
            for j in range(ns * n):
                if h[i][j] == 0 and s[i][j] == 0 and all(rm[r][c][i][j] == 0 for c in range(3)):
                    continue
                a, b = atom_of[i], atom_of[j]
                r2 = tuple(sum(W[c][k] * r[k] for k in range(3)) + offs[b][c] - offs[a][c] for c in range(3))
                la = [sum(lat[k][c] * offs[a][k] for k in range(3)) for c in range(3)]
                vec = [sum(R[c][d] * rm[r][d][i][j] for d in range(3)) + (t[c] - la[c]) * s[i][j] for c in range(3)]
                for ip, u in cols[i]:
                    for jp, w in cols[j]:
                        f = u * w.conjugate()
                        e = acc.setdefault((r2, ip, jp), [0j, 0j, [0j, 0j, 0j]])
                        e[0] += f * h[i][j]
                        e[1] += f * s[i][j]
                        for c in range(3):
                            e[2][c] += f * vec[c]
    keys = set(acc)
    for r, (h, s) in blocks.items():
        keys.update((r, i, j) for i in range(ns * n) for j in range(ns * n))
    worst = [0.0, 0.0, 0.0]
    zero = [0j, 0j, [0j, 0j, 0j]]
    for key in keys:
        r2, ip, jp = key
        hv, sv, rv = acc.get(key, zero)
        if r2 in blocks:
            h2, s2 = blocks[r2]
            ho, so, ro = h2[ip][jp], s2[ip][jp], [rm[r2][c][ip][jp] for c in range(3)]
        else:
            ho, so, ro = 0, 0, [0, 0, 0]
        worst[0] = max(worst[0], abs(hv - ho))
        worst[1] = max(worst[1], abs(sv - so))
        worst[2] = max(worst[2], max(abs(rv[c] - ro[c]) for c in range(3)))
    return worst


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full', action='store_true')
    args = ap.parse_args()
    check_conventions()
    for name, f in M.MODELS.items():
        for soc in (False, True):
            if soc and name not in ('hbn', 'rocksalt', 'pmmn'):
                continue
            blocks, _ = f(soc=soc).build(soc=soc)
            check_hermitian(blocks)
    hbn = M.model_hbn()
    c = hbn.atoms[0][1][2]
    ops = {'hbn C3': (rot((0, 0, 1), 2 * math.pi / 3), [0, 0, 0]),
           'hbn sigma_h': ([[1, 0, 0], [0, 1, 0], [0, 0, -1]], [0, 0, 2 * c]),
           'hbn S3': (M.matmul([[1, 0, 0], [0, 1, 0], [0, 0, -1]], rot((0, 0, 1), 2 * math.pi / 3)), [0, 0, 2 * c]),
           'hbn sigma_v': ([[-1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, 0])}
    worst = 0.0
    for label, (R, t) in ops.items():
        for soc in (False, True):
            e = covariance_error(M.model_hbn(soc=soc), R, t, soc=soc)
            assert max(e) < 1e-12, (label, soc, e)
            worst = max(worst, max(e))
    rs = M.model_rocksalt()
    for label, R in {'C4z': rot((0, 0, 1), math.pi / 2), 'C3[111]': rot((1, 1, 1), 2 * math.pi / 3),
                     'inversion': [[-1, 0, 0], [0, -1, 0], [0, 0, -1]], 'C2[110]': rot((1, 1, 0), math.pi)}.items():
        for soc in (False, True):
            e = covariance_error(M.model_rocksalt(soc=soc), R, [0, 0, 0], soc=soc)
            assert max(e) < 1e-12, ('rocksalt ' + label, soc, e)
            worst = max(worst, max(e))
    pm = M.model_pmmn()
    a, b = pm.lattice[0][0], pm.lattice[1][1]
    z0 = 0.5 * (pm.atoms[0][1][2] + pm.atoms[1][1][2])
    # the glide: a mirror z -> 2 z0 - z with a translation (a/2, b/2): it exchanges the two atoms
    for soc in (False, True):
        e = covariance_error(M.model_pmmn(soc=soc), [[1, 0, 0], [0, 1, 0], [0, 0, -1]], [a / 2, b / 2, 2 * z0], soc=soc)
        assert max(e) < 1e-12, ('pmmn glide', soc, e)
        worst = max(worst, max(e))
    # a broken operation is seen: the cubic cell of the square model has a threefold axis, its H (in-plane hoppings) not
    e = covariance_error(M.model_square(c=3.0), rot((1, 1, 1), 2 * math.pi / 3), [0, 0, 0])
    assert max(e) > 0.1, ('the cubic cell of the square model must not be cubic in H', e)
    print('sym_models: conventions, Hermiticity and hand-built operations pass (largest deviation %.1e)' % worst)
    if args.full:
        import spglib  # noqa: F401
        assert M.main(['check']) == 0
        root = Path(tempfile.mkdtemp(prefix='wtb-symmodels-'))
        for name in M.MODELS:
            for soc in (False, True):
                if soc and name not in ('hbn', 'rocksalt', 'pmmn'):
                    continue
                d = root / (name + ('-soc' if soc else ''))
                M.write_model(M.MODELS[name](soc=soc), d, soc=soc)
                out = subprocess.run([sys.executable, str(ROOT / 'utils' / 'wtb_symmetrize.py'), str(d), '--rmatrix',
                                      'position.dat', '--symprec', '1e-5', '--check'], capture_output=True, text=True)
                assert out.returncode == 0, out.stderr
                line = out.stdout.splitlines()[-1]
                vals = [float(v) for v in line.replace(',', ' ').split() if v[0].isdigit() and 'e' in v]
                if name == 'square-cubic':
                    assert vals[1] > 0.1, line
                else:
                    assert max(vals) < 1e-12, (name, soc, line)
        # Break the geometry slightly. The after residual must describe the idealized model, even before file rounding.
        d = root / 'shifted-hbn'
        shifted = M.model_hbn()
        shifted.atoms[0][1][0] += 5.e-5
        M.write_model(shifted, d)
        subprocess.run([sys.executable, str(ROOT / 'utils' / 'wtb_symmetrize.py'), str(d), '--rmatrix', 'position.dat',
                        '--symprec', '1e-3'], check=True, stdout=subprocess.PIPE, text=True)
        report = json.loads((d / 'sym' / 'symmetrize_report.json').read_text())
        assert report['group']['number'] == 187
        assert max(op['residual'] for op in report['before']) > 1e-5
        assert max(op['residual'] for op in report['after']) < 1e-12
        print('sym_models --full: spglib groups and invariance of every model pass; files in %s' % root)


if __name__ == '__main__':
    main()
