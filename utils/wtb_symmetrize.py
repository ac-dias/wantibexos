#!/usr/bin/env python3
"""Idealize and symmetrize a DFT=S tight-binding model over its space group (numpy and spglib).

Usage:
    python3 utils/wtb_symmetrize.py DIR [--tb tb-NP.dat] [--basis basis_set-NP] [--rmatrix tb-NP_r.dat]
                                        [--ff tb-NP_ff.bin] [--symprec 1e-3] [--tr] [--check] [--outdir DIR/sym] [--report report.json]

DIR holds the tight-binding file (text or binary layout of utils/wtb_tbfile.py), the basis_set-* file (index species
x y z l m spin, as utils/siesta2wtb.py writes it) and, optionally, the position matrix <m,0|r|n,R> in the
Wannier90 seedname_r.dat layout (tb-NP_r.dat of siesta2wtb.py --rmatrix, or the BSE_CENTER_FILE of a run).

Steps (the offline counterpart of the idealization that BSE_SYM= PG / ALL performs inside wtb.x):
  1. operations {W|t} of the structure from spglib at --symprec (Angstrom), with the atom map pi and the lattice
     offsets L_a (W x_a + t = x_pi(a) + L_a), taken from the unwrapped centres of the basis file;
  2. idealization: the metric is averaged over the group (A' = G'^1/2 G^-1/2 A keeps the orientation), and the
     positions and translations are the closest (least squares) that satisfy every W x'_a + t' = x'_pi(a) + L_a exactly;
  3. every orbital, H(R), S(R) and r(R) are transformed by each operation, with the real-harmonic matrices D^l(R) of
     the signs of BASIS_SET= (utils/wtb_symmodels.py) and, for spinors (basis_set-soc), D^1/2(det R R) x D^l:
        H_{pi(a) pi(b)}(W n + L_b - L_a) = D H_ab(n) D^+,
        r_{pi(a) pi(b)}(W n + L_b - L_a) = D [R r_ab(n) + (t - L_a) S_ab(n)] D^+;
     the deviation of each operation (before) is reported, and the model is replaced by the group average, on the
     union of the lattice vectors that the operations produce, then made Hermitian;
  4. with --tr, the time-reversal average as well: H(R) -> Re H(R) without spin, (H + Theta H^* Theta^+)/2 with
     Theta = i sigma_y for spinors;
  5. the files are written into --outdir with their original names (a run directory), with a report.

--check only reports the invariance of the model as it is (no idealization, nothing written).
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wtb_symmodels as wsm                       # noqa: E402
import wtb_tbfile as wtf                          # noqa: E402

# --------------------------------------------------------------------------------------------------------------
# files


def read_basis(fname):
    """rows (species, position (3,), l, m, spin); l, m, spin are None when the file has no such columns"""
    rows = []
    with open(fname) as f:
        f.readline()
        for line in f:
            p = line.split()
            if not p:
                continue
            pos = np.array([float(v) for v in p[2:5]])
            l = int(p[5]) if len(p) > 5 else None
            m = int(p[6]) if len(p) > 6 else None
            s = int(p[7]) if len(p) > 7 else None
            rows.append((p[1], pos, l, m, s))
    return rows


def write_basis(fname, rows, header):
    out = [header]
    for k, (sp, pos, l, m, s) in enumerate(rows):
        cols = [str(k + 1), sp] + [repr(float(v)) for v in pos]
        if l is not None:
            cols += [str(l), str(m), str(s)]
        out.append(' '.join(cols))
    Path(fname).write_text('\n'.join(out) + '\n')


def read_rmatrix(fname):
    """(header line, {integer R: complex (3, N, N)}) of a seedname_r.dat file"""
    with open(fname) as f:
        head = f.readline().rstrip('\n')
        n = int(f.readline())
        nr = int(f.readline())
        data = np.loadtxt(f, ndmin=2)
    if data.shape[0] != n * n * nr:
        raise ValueError('%s: %d rows, expected %d' % (fname, data.shape[0], n * n * nr))
    out = {}
    for ir in range(nr):
        blk = data[ir * n * n:(ir + 1) * n * n]
        r = tuple(int(round(v)) for v in blk[0, :3])
        mat = np.zeros((3, n, n), dtype=complex)
        i = blk[:, 3].astype(int) - 1
        j = blk[:, 4].astype(int) - 1
        for c in range(3):
            mat[c, i, j] = blk[:, 5 + 2 * c] + 1j * blk[:, 6 + 2 * c]
        out[r] = mat
    return head, out


def write_rmatrix(fname, head, rm):
    keys = sorted(rm)
    n = rm[keys[0]].shape[1]
    with open(fname, 'w') as f:
        f.write('%s\n%d\n%d\n' % (head, n, len(keys)))
        for r in keys:
            mat = rm[r]
            for j in range(n):
                for i in range(n):
                    f.write('%5d%5d%5d%5d%5d' % (r[0], r[1], r[2], i + 1, j + 1)
                            + ''.join('  %.15e  %.15e' % (mat[c, i, j].real, mat[c, i, j].imag) for c in range(3)) + '\n')


# --------------------------------------------------------------------------------------------------------------
# structure from the basis file


class Basis:
    """atoms (species, Cartesian centre) and their shells from the rows of a basis_set file"""

    def __init__(self, rows, nbasis):
        if any(r[2] is None or r[3] is None for r in rows):
            raise ValueError('the basis file has no l and m columns: the orbitals cannot be transformed')
        spins = [r[4] for r in rows]
        self.soc = nbasis == 2 * len([s for s in spins if s == 1]) and any(s == -1 for s in spins)
        self.n = nbasis // 2 if self.soc else nbasis
        if len(rows) < nbasis:
            raise ValueError('the basis file has %d rows, the tight-binding file %d orbitals' % (len(rows), nbasis))
        if self.soc:
            for a, b in zip(rows[:self.n], rows[self.n:2 * self.n]):
                if a[0] != b[0] or a[2:4] != b[2:4] or np.abs(a[1] - b[1]).max() > 1e-8 or (a[4], b[4]) != (1, -1):
                    raise ValueError('spinor basis: the spin-down rows do not repeat the spin-up rows')
        rows = rows[:self.n]
        self.rows = rows
        self.atoms = []          # [species, centre, [orbital indices], [(l, [indices ordered by m = -l..l])]]
        i = 0
        while i < self.n:
            sp, pos = rows[i][0], rows[i][1]
            j = i
            while j < self.n and rows[j][0] == sp and np.abs(rows[j][1] - pos).max() < 1e-6:
                j += 1
            idx = list(range(i, j))
            shells = []
            k = i
            while k < j:
                l = rows[k][2]
                block = list(range(k, k + 2 * l + 1))
                ms = [rows[q][3] for q in block]
                if k + 2 * l + 1 > j or any(rows[q][2] != l for q in block) or sorted(ms) != list(range(-l, l + 1)):
                    raise ValueError('orbitals %d-%d: not a complete shell l = %d (m = %s)' % (k + 1, k + 2 * l + 1, l, ms))
                shells.append((l, [block[ms.index(m)] for m in range(-l, l + 1)]))
                k += 2 * l + 1
            self.atoms.append([sp, pos, idx, shells])
            i = j

    def signature(self, a):
        return (self.atoms[a][0], tuple(l for l, _ in self.atoms[a][3]))


# --------------------------------------------------------------------------------------------------------------
# operations


def su2(rot):
    """exp(-i theta n.sigma/2) of a proper rotation matrix (overall sign arbitrary)"""
    R = np.asarray(rot, float)
    tr = np.trace(R)
    if tr > 0:
        s = math.sqrt(tr + 1.0) * 2
        w, x, y, z = s / 4, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
        w, x, y, z = (R[2, 1] - R[1, 2]) / s, s / 4, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
        w, x, y, z = (R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, s / 4, (R[1, 2] + R[2, 1]) / s
    else:
        s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
        w, x, y, z = (R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, s / 4
    return np.array([[w - 1j * z, -1j * x - y], [-1j * x + y, w + 1j * z]])


def frac_positions(lattice, basis):
    """fractional coordinates (unwrapped) of the atom centres; lattice rows a_i"""
    return np.array([np.linalg.solve(np.asarray(lattice).T, a[1]) for a in basis.atoms])


def operations(lattice, basis, symprec):
    """spglib operations of the structure with the atom map: list of dict W (int), t (fractional), perm, L (int),
    residual (Angstrom); the structure tolerance symprec in Angstrom"""
    import spglib
    lattice = np.asarray(lattice, float)
    x = frac_positions(lattice, basis)
    sigs = sorted(set(basis.signature(a) for a in range(len(basis.atoms))))
    types = [sigs.index(basis.signature(a)) + 1 for a in range(len(basis.atoms))]
    sym = spglib.get_symmetry((lattice, x, types), symprec=symprec)
    ds = spglib.get_symmetry_dataset((lattice, x, types), symprec=symprec)
    ops = []
    for W, t in zip(sym['rotations'], sym['translations']):
        perm, L, res = [], [], 0.0
        for a in range(len(x)):
            y = W @ x[a] + t
            best = None
            for b in range(len(x)):
                if types[b] != types[a]:
                    continue
                d = y - x[b]
                Lb = np.round(d)
                err = np.linalg.norm(lattice.T @ (d - Lb))
                if best is None or err < best[0]:
                    best = (err, b, Lb.astype(int))
            if best is None or best[0] > 4 * symprec:
                raise ValueError('operation without an image of atom %d' % (a + 1))
            res = max(res, best[0])
            perm.append(best[1])
            L.append(best[2])
        if sorted(perm) != list(range(len(x))):
            raise ValueError('an operation does not permute the atoms')
        ops.append({'W': np.array(W, int), 't': np.array(t, float), 'perm': perm, 'L': np.array(L, int), 'residual': res})
    return ops, {'number': int(ds.number), 'international': str(ds.international), 'pointgroup': str(ds.pointgroup)}


def idealize(lattice, basis, ops):
    """(lattice A', fractional positions x', ops with exact t') that satisfy every operation exactly"""
    A = np.asarray(lattice, float)
    G = A @ A.T
    Gs = sum(op['W'].T @ G @ op['W'] for op in ops) / len(ops)

    def sqrtm(M, p):
        w, v = np.linalg.eigh(M)
        return (v * w ** p) @ v.T
    A2 = sqrtm(Gs, 0.5) @ sqrtm(G, -0.5) @ A
    x = frac_positions(A, basis)
    na = len(x)
    # t'_g = x'_pi(a0) + L_g,a0 - W x'_a0 (a0 = 0) eliminates the translations; constraints on the positions only:
    # W x'_a + x'_pi(0) + L_0 - W x'_0 - x'_pi(a) = L_a
    rows, rhs = [], []
    for op in ops:
        W, perm, L = op['W'], op['perm'], op['L']
        for a in range(1, na):
            for c in range(3):
                r = np.zeros(3 * na)
                r[3 * a:3 * a + 3] += W[c]
                r[3 * perm[0] + c] += 1.0
                r[0:3] -= W[c]
                r[3 * perm[a] + c] -= 1.0
                rows.append(r)
                rhs.append(L[a][c] - L[0][c])
    x0 = x.ravel()
    if rows:
        C = np.array(rows)
        d = np.array(rhs, float)
        # minimize (x'-x)^T Q (x'-x), Q = blockdiag(G'), subject to C x' = d
        Q = np.kron(np.eye(na), Gs)
        Qi = np.linalg.inv(Q)
        M = C @ Qi @ C.T
        lam = np.linalg.pinv(M, rcond=1e-10) @ (C @ x0 - d)
        x2 = x0 - Qi @ C.T @ lam
    else:
        x2 = x0
    x2 = x2.reshape(na, 3)
    new = []
    for op in ops:
        W, perm, L = op['W'], op['perm'], op['L']
        t = np.mean([x2[perm[a]] + L[a] - W @ x2[a] for a in range(na)], axis=0)
        residual = max(np.linalg.norm(A2.T @ (W @ x2[a] + t - x2[perm[a]] - L[a])) for a in range(na))
        new.append(dict(op, t=t, residual=float(residual)))
    return A2, x2, new


def cartesian(op, A):
    """Cartesian rotation R = A^T W A^-T and translation A^T t"""
    R = A.T @ op['W'] @ np.linalg.inv(A.T)
    return R, A.T @ op['t']


def atom_blocks(basis, op, R):
    """for each atom a: (orbital indices of a, of pi(a), block B with rows on pi(a)'s orbitals, columns on a's)"""
    out = []
    spin = su2(np.linalg.det(R) * R) if basis.soc else None
    n = basis.n
    for a, (sp, _, idx, shells) in enumerate(basis.atoms):
        b = op['perm'][a]
        if basis.signature(a) != basis.signature(b):
            raise ValueError('operation maps atom %d onto atom %d of another species or basis' % (a + 1, b + 1))
        sh_b = basis.atoms[b][3]
        ia = idx
        ib = basis.atoms[b][2]
        pos_a = {q: k for k, q in enumerate(ia)}
        pos_b = {q: k for k, q in enumerate(ib)}
        U = np.zeros((len(ib), len(ia)))
        for (l, ma), (_, mb) in zip(shells, sh_b):
            D = np.array(wsm.dmat(l, R.tolist()))
            for p, qb in enumerate(mb):
                for q, qa in enumerate(ma):
                    U[pos_b[qb], pos_a[qa]] = D[p, q]
        if basis.soc:
            U = np.kron(spin, U)
            ia = list(ia) + [q + n for q in ia]
            ib = list(ib) + [q + n for q in ib]
        out.append((np.array(ia), np.array(ib), U))
    return out


def transform(mats, basis, op, R, tcart, A, rmat=None, smat=None):
    """T_g of {n: (N, N)} matrices (or of the position matrix: rmat {n: (3, N, N)} with the overlap smat)"""
    blocks = atom_blocks(basis, op, R)
    L = op['L']
    W = op['W']
    out = {}
    for n, M in (mats.items() if rmat is None else rmat.items()):
        nv = np.array(n)
        for a, (ia, ja, Ua) in enumerate(blocks):
            for b, (ib, jb, Ub) in enumerate(blocks):
                n2 = tuple(int(v) for v in W @ nv + L[b] - L[a])
                if rmat is None:
                    blk = M[np.ix_(ia, ib)]
                    if not blk.any():
                        continue
                    new = Ua @ blk @ Ub.conj().T
                    if n2 not in out:
                        out[n2] = np.zeros_like(M, dtype=complex)
                    out[n2][np.ix_(ja, jb)] += new
                else:
                    S = smat.get(n)
                    sblk = S[np.ix_(ia, ib)] if S is not None else 0.0
                    shift = tcart - A.T @ L[a]
                    blk = np.einsum('cd,dij->cij', R, M[:, ia][:, :, ib]) + shift[:, None, None] * sblk
                    if not np.any(blk):
                        continue
                    new = np.einsum('ij,cjk,lk->cil', Ua, blk, Ub.conj())
                    if n2 not in out:
                        out[n2] = np.zeros_like(M, dtype=complex)
                    out[n2][:, ja[:, None], jb[None, :]] += new
    return out


def deviation(a, b):
    keys = set(a) | set(b)
    worst = 0.0
    for k in keys:
        x = a.get(k)
        y = b.get(k)
        if x is None:
            worst = max(worst, np.abs(y).max())
        elif y is None:
            worst = max(worst, np.abs(x).max())
        else:
            worst = max(worst, np.abs(x - y).max())
    return float(worst)


def average(mats_list):
    out = {}
    for mats in mats_list:
        for k, v in mats.items():
            out[k] = out.get(k, 0) + v
    return {k: v / len(mats_list) for k, v in out.items()}


def hermitize(mats):
    out = {}
    for k, v in mats.items():
        mk = tuple(-x for x in k)
        w = mats.get(mk)
        out[k] = 0.5 * (v + (w.conj().T if w is not None else 0))
        if w is None:
            out[mk] = 0.5 * v.conj().T
    return out


def time_reversal(mats, soc, n):
    if not soc:
        return {k: v.real.astype(complex) for k, v in mats.items()}
    th = np.kron(np.array([[0.0, 1.0], [-1.0, 0.0]]), np.eye(n))
    return {k: 0.5 * (v + th @ v.conj() @ th.T) for k, v in mats.items()}


# --------------------------------------------------------------------------------------------------------------


def load(directory, tb=None, basis=None, rmatrix=None):
    d = Path(directory)
    if tb is None:
        cands = [p for p in ['tb.dat', 'tb-NP.dat', 'tb-NP.bin', 'tb-soc.dat', 'tb-soc.bin'] if (d / p).exists()]
        if not cands:
            raise SystemExit('%s: no tight-binding file (give --tb)' % d)
        tb = cands[0]
    model = wtf.read_tb(str(d / tb))
    n = model['nbasis']
    if basis is None:
        cands = [p for p in ['basis_set-NP', 'basis_set-soc', 'basis_set-sp', 'basis_set-nc'] if (d / p).exists()]
        if not cands:
            raise SystemExit('%s: no basis_set file (give --basis)' % d)
        basis = cands[0]
    rows = read_basis(d / basis)
    B = Basis(rows, n)
    A = np.asarray(model['lattice'], float)
    ints = np.rint(np.linalg.solve(A.T, model['rvec'].T).T).astype(int)
    if np.abs(ints @ A - model['rvec']).max() > 1e-4:
        raise ValueError('the lattice vectors of the file are not integer combinations of the lattice')
    H = {tuple(r): model['H'][i] for i, r in enumerate(ints)}
    S = {tuple(r): model['S'][i].astype(complex) for i, r in enumerate(ints)}
    rm = None
    rhead = None
    if rmatrix is not None:
        rhead, rm = read_rmatrix(d / rmatrix)
    return {'dir': d, 'tb': tb, 'basis_name': basis, 'rmatrix': rmatrix, 'model': model, 'basis': B, 'rows': rows,
            'lattice': A, 'H': H, 'S': S, 'r': rm, 'rhead': rhead,
            'basis_header': open(d / basis).readline().rstrip('\n')}


def invariance(data, ops, A):
    """per operation: largest deviation of H, S, r from their transforms"""
    B = data['basis']
    out = []
    for op in ops:
        R, tc = cartesian(op, A)
        dh = deviation(transform(data['H'], B, op, R, tc, A), data['H'])
        ds = deviation(transform(data['S'], B, op, R, tc, A), data['S'])
        dr = None
        if data['r'] is not None:
            dr = deviation(transform(None, B, op, R, tc, A, rmat=data['r'], smat=data['S']), data['r'])
        out.append({'W': op['W'].tolist(), 't': [float(v) for v in op['t']], 'residual': op['residual'],
                    'dH': dh, 'dS': ds, 'dr': dr, 'det': int(round(np.linalg.det(op['W'])))})
    return out


def symmetrize(data, ops, A, tr=False):
    B = data['basis']
    # Hermitian first (a float32 file is Hermitian only to rounding): r is transformed with the S that is averaged, so
    # that the average of (r, S) is exactly covariant
    H0 = hermitize(data['H'])
    S0 = hermitize(data['S'])
    Hs, Ss, rs = [], [], []
    for op in ops:
        R, tc = cartesian(op, A)
        Hs.append(transform(H0, B, op, R, tc, A))
        Ss.append(transform(S0, B, op, R, tc, A))
        if data['r'] is not None:
            rs.append(transform(None, B, op, R, tc, A, rmat=data['r'], smat=S0))
    H = average(Hs)
    S = average(Ss)
    r = average(rs) if rs else None
    if tr:
        H = time_reversal(H, B.soc, B.n)
        S = time_reversal(S, B.soc, B.n)
        if r is not None:
            r = time_reversal(r, B.soc, B.n)
    if r is not None:
        # The Hermitian position operator in this layout obeys r(R) - r(-R)^+ = R S(R).
        keys = set(S) | set(r) | {tuple(-v for v in k) for k in r}
        zero = np.zeros_like(next(iter(r.values())))
        r = {k: .5 * (r.get(k, zero) + r.get(tuple(-v for v in k), zero).conj().swapaxes(1, 2)
                       + (k @ A)[:, None, None] * S.get(k, 0)) for k in keys}
    return H, S, r


def write_tb(fname, systype, scissor, fermi, A, H, S, binary):
    keys = sorted(k for k in set(H) | set(S) if (H.get(k) is not None and np.any(H[k])) or (S.get(k) is not None and np.any(S[k])))
    n = next(iter(H.values())).shape[0]
    rvec = np.array([np.array(k) @ A for k in keys])
    if binary:
        w = wtf.BinaryWriter(str(fname), systype, scissor, fermi, A, rvec, n)
        for k in keys:
            h = H.get(k, np.zeros((n, n), complex))
            s = S.get(k, np.zeros((n, n), complex)).real
            w.add_block(h.real, h.imag, s)
        w.close()
        return len(keys)
    lines = [systype, repr(float(scissor)), repr(float(fermi))]
    lines += [' '.join(repr(float(v)) for v in row) for row in A]
    lines += [str(n), str(len(keys)), '# x y z i j ReH ImH S # #']
    for k, rv in zip(keys, rvec):
        h = H.get(k, np.zeros((n, n), complex))
        s = S.get(k, np.zeros((n, n), complex)).real
        head = ' '.join(repr(float(v)) for v in rv)
        for j in range(n):
            for i in range(n):
                lines.append('%s %d %d %r %r %r' % (head, i + 1, j + 1, float(h[i, j].real), float(h[i, j].imag), float(s[i, j])))
    Path(fname).write_text('\n'.join(lines) + '\n')
    return len(keys)


def form_factors(path, data, ops, lat, overlap, centres, dest=None, tr=False, tol=1e-3):
    """Check or project a WTBFF001 file, one Q at a time. Q' = W^-T Q in fractional coordinates.
    F'(W n + L_b - L_a, Q') = exp(2 pi i Q'.(t-L_a)) U_a F(n,Q) U_b^dagger.
    Only images with nonzero blocks contribute. Missing R blocks are zeros, missing Q samples are errors.
    """
    import wtb_formfactor as ff
    table = ff.read_ff(path)
    b = data['basis']
    n = data['model']['nbasis']
    qc, nd = table['Qc'], table['ndir']
    if (table['F'].shape[-1] != n or np.max(abs(table['lat'] - data['lattice'])) > tol or
            np.max(abs(table['tau'] - np.array([row[1] for row in data['rows'][:n]]))) > tol):
        raise ValueError('BSE_FF_FILE basis, centres or lattice do not match the model')
    # Keep all tied shortest images separately. Never reduce Q modulo a reciprocal vector.
    mesh = np.array(table['mesh'])
    if np.any(mesh <= 0) or np.max(abs(qc * mesh - np.rint(qc * mesh))) > 1e-6:
        raise ValueError('BSE_FF_FILE has off-mesh coordinates')
    keys = {(i < nd, *np.rint(q * mesh).astype(int)): i for i, q in enumerate(qc)}
    images = {tuple(r): i for i, r in enumerate(table['R'])}
    if len(keys) != len(qc) or len(images) != len(table['R']):
        raise ValueError('duplicate R or Q in BSE_FF_FILE')

    def source(direct, q):
        key = (direct, *np.rint(q * mesh).astype(int))
        if key not in keys or np.max(abs(qc[keys[key]] - q)) > 1e-7:
            raise ValueError('BSE_FF_FILE is missing a star member at Q = %s' % q)
        return keys[key]

    iq0 = source(True, np.zeros(3))
    transforms = []
    # Only close the support of nonzero atom pairs. Rotating every zero block of every
    # image would grow the R list indefinitely on successive symmetrizations.
    neg = [source(i < nd, -q) for i, q in enumerate(qc)]
    base = sorted(set(images) | {tuple(-np.asarray(r)) for r in images})
    base_idx = {r: i for i, r in enumerate(base)}
    orig = [base_idx[r] for r in images]
    opposite = [base_idx[tuple(-np.asarray(r))] for r in base]
    active = np.zeros((len(base), n, n), dtype=bool)
    for sample in table['F']:
        if not np.isfinite(sample).all():
            raise ValueError('non-finite BSE_FF_FILE')
        active[orig] |= sample.swapaxes(1, 2) != 0
    active |= active[opposite].swapaxes(1, 2)
    out_images = set(base) | set(overlap)
    for op in ops:
        rot, _ = cartesian(op, lat)
        blocks = atom_blocks(b, op, rot)
        idx = [source(i < nd, op['W'].T @ q) for i, q in enumerate(qc)]
        pairs = []
        for a, (ia, ja, ua) in enumerate(blocks):
            for c, (ic, jc, uc) in enumerate(blocks):
                src_rows = np.flatnonzero(active[:, ia[:, None], ic].any(axis=(1, 2)))
                if not len(src_rows):
                    continue
                target = np.asarray(base)[src_rows] @ op['W'].T + op['L'][c] - op['L'][a]
                out_images.update(map(tuple, target))
                pairs.append((ia, ja, ua, ic, jc, uc.conj().T, target, op['t'] - op['L'][a], src_rows))
        transforms.append((idx, pairs))
    rv = sorted(out_images)
    slot = {r: i for i, r in enumerate(rv)}
    for _, pairs in transforms:
        for j, pair in enumerate(pairs):
            pairs[j] = (*pair[:6], [slot[tuple(r)] for r in pair[6]], *pair[7:])
    out_idx = [slot[r] for r in images]
    if tr and b.soc:
        theta = np.kron([[0., 1.], [-1., 0.]], np.eye(b.n))

    def block(i):
        src = np.zeros((len(base), n, n), complex)
        src[orig] = table['F'][i].swapaxes(1, 2)
        return src

    def project(i):
        src, rev = block(i), block(neg[i]).conj()
        if tr:
            src = (src + (theta @ rev @ theta.T if b.soc else rev)) * .5
            rev = theta.T @ src @ theta if b.soc else src
        # F(R,Q) = exp(i Q.R) F(-R,-Q)^+.
        phase = np.exp(2j * np.pi * (base @ qc[i]))
        return .5 * (src + phase[:, None, None] * rev[opposite].swapaxes(1, 2))

    writer = None
    if dest is not None:
        if Path(dest).resolve() == Path(path).resolve():
            raise ValueError('the output would overwrite the input BSE_FF_FILE')
        writer = ff.FFWriter(dest, lat, centres, rv, qc, nd, table['mesh'], table['ecut'])
    worst, change, zero = 0., 0., 0.
    ref = np.zeros((len(rv), n, n), complex)
    for r, mat in overlap.items():
        ref[slot[r]] = mat
    for i, q in enumerate(qc):
        raw = np.zeros_like(ref)
        raw[out_idx] = table['F'][i].swapaxes(1, 2)
        if i == iq0:
            zero = float(np.max(abs(raw - ref)))
        avg = np.zeros_like(ref)
        for idx, pairs in transforms:
            src = project(idx[i])
            moved = np.zeros_like(ref)
            for ia, ja, ua, ic, jc, uc, target, shift, src_rows in pairs:
                phase = np.exp(2j * np.pi * (q @ shift))
                moved[np.ix_(target, ja, jc)] = phase * (ua @ src[np.ix_(src_rows, ia, ic)] @ uc)
            worst = max(worst, float(np.max(abs(moved - raw))))
            avg += moved
        avg /= len(ops)
        if i == iq0:
            avg = ref
        change = max(change, float(np.max(abs(avg - raw))))
        if writer is not None:
            writer.F[i] = avg.swapaxes(1, 2)
    if writer is not None:
        writer.close()
    return dict(deviation=worst, change=change, overlap_error=zero, images=len(rv), nq=len(qc))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir')
    ap.add_argument('--tb')
    ap.add_argument('--basis')
    ap.add_argument('--rmatrix')
    ap.add_argument('--ff', '--formfactor', help='also check or average a BSE_FF_FILE (WTBFF001)')
    ap.add_argument('--symprec', type=float, default=1e-3)
    ap.add_argument('--tr', action='store_true', help='also average over time reversal')
    ap.add_argument('--check', action='store_true', help='report the invariance only')
    ap.add_argument('--outdir')
    ap.add_argument('--report')
    a = ap.parse_args(argv)
    data = load(a.dir, a.tb, a.basis, a.rmatrix)
    A = data['lattice']
    ops, group = operations(A, data['basis'], a.symprec)
    report = {'group': group, 'operations': len(ops), 'soc': data['basis'].soc, 'norb': data['model']['nbasis']}
    before = invariance(data, ops, A)
    report['before'] = before
    print('%s: space group %s (%d), %d operations at symprec %g; spinors: %s' % (
        a.dir, group['international'], group['number'], len(ops), a.symprec, data['basis'].soc))
    print('  largest site residual %.2e A; largest deviation of H %.2e eV, S %.2e%s' % (
        max(o['residual'] for o in before), max(o['dH'] for o in before), max(o['dS'] for o in before),
        '' if data['r'] is None else ', r %.2e A' % max(o['dr'] for o in before)))
    if a.ff:
        src = data['dir'] / a.ff
        centres = [row[1] for row in data['rows'][:data['model']['nbasis']]]
        report['ff_before'] = form_factors(src, data, ops, A, data['S'], centres, tol=a.symprec)
        print('  BSE_FF_FILE before:', report['ff_before'])
    if a.check:
        if a.report:
            Path(a.report).write_text(json.dumps(report, indent=1) + '\n')
        return 0
    A2, x2, ops2 = idealize(A, data['basis'], ops)
    moved = max(np.linalg.norm(A2.T @ x2[i] - at[1]) for i, at in enumerate(data['basis'].atoms))
    report['lattice_change'] = float(np.abs(A2 - A).max())
    report['largest_site_move'] = float(moved)
    # the idealized model: the same matrices on the idealized geometry
    B = data['basis']
    shift = {i: A2.T @ x2[ai] - at[1] for ai, at in enumerate(B.atoms) for i in at[2]}
    original_r = data['r']
    if data['r'] is not None:
        # the centres move by delta (of order symprec): <m|r|n,R> -> <m|r|n,R> + (delta_m + delta_n)/2 S_mn(R) to first
        # order (exact for a rigid shift); the average below is exactly covariant whatever r is
        dl = np.array([shift[i % B.n] for i in range(B.n * (2 if B.soc else 1))])
        rr = {}
        for k, v in data['r'].items():
            sk = data['S'].get(k)
            rr[k] = v if sk is None else v + 0.5 * (dl.T[:, :, None] + dl.T[:, None, :]) * sk[None]
        data = dict(data, r=rr)
    H, S, r = symmetrize(data, ops2, A2, tr=a.tr)
    report['change_H'] = deviation(H, data['H'])
    report['change_S'] = deviation(S, data['S'])
    if r is not None:
        report['change_r'] = deviation(r, original_r)
    after = invariance(dict(data, H=H, S=S, r=r), ops2, A2)
    report['after'] = after
    print('  idealized: lattice changed by %.2e A, sites moved by up to %.2e A' % (report['lattice_change'], moved))
    print('  averaged: H changed by %.2e eV, S by %.2e%s; deviation after: H %.2e, S %.2e%s' % (
        report['change_H'], report['change_S'], '' if r is None else ', r by %.2e A' % report['change_r'],
        max(o['dH'] for o in after), max(o['dS'] for o in after),
        '' if r is None else ', r %.2e' % max(o['dr'] for o in after)))
    out = Path(a.outdir) if a.outdir else data['dir'] / 'sym'
    out.mkdir(parents=True, exist_ok=True)
    if any((out / name).resolve() == (data['dir'] / name).resolve()
           for name in [data['tb'], data['basis_name'], data['rmatrix'], a.ff] if name):
        raise ValueError('choose a separate output directory and relative input names')
    m = data['model']
    nk = write_tb(out / data['tb'], m['systype'], m['scissor'], m['fermi'], A2, H, S,
                  binary=wtf.is_binary(str(data['dir'] / data['tb'])))
    rows = []
    for k, (sp, pos, l, mm, s) in enumerate(data['rows']):
        i = k % B.n if B.soc else k
        rows.append((sp, pos + shift.get(i, 0.0) if k < (2 * B.n if B.soc else B.n) else pos, l, mm, s))
    write_basis(out / data['basis_name'], rows, data['basis_header'])
    if r is not None:
        write_rmatrix(out / Path(data['rmatrix']).name, data['rhead'] + ' (symmetrized)', r)
    if a.ff:
        dest = out / Path(a.ff).name
        centres = [row[1] for row in rows[:m['nbasis']]]
        report['ff_change'] = form_factors(src, data, ops2, A2, S, centres, dest, a.tr, a.symprec)['change']
        report['ff_after'] = form_factors(dest, dict(data, rows=rows, lattice=A2), ops2, A2, S, centres, tol=a.symprec)
        print('  BSE_FF_FILE after:', report['ff_after'], 'largest change', report['ff_change'])
    report['images'] = nk
    (out / 'symmetrize_report.json').write_text(json.dumps(report, indent=1) + '\n')
    if a.report:
        Path(a.report).write_text(json.dumps(report, indent=1) + '\n')
    print('  written to %s (%d lattice vectors)' % (out, nk))
    return 0


if __name__ == '__main__':
    sys.exit(main())
