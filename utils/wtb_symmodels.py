#!/usr/bin/env python3
"""Exactly symmetric Slater-Koster tight-binding models with overlap, in the DFT=S layout of WanTiBEXOS.

Usage:
    python3 utils/wtb_symmodels.py list
    python3 utils/wtb_symmodels.py write MODEL DIR [--soc] [--no-rmatrix]
    python3 utils/wtb_symmodels.py check [MODEL ...]          (needs spglib: the space group of each model)

Each model is written as tb.dat (text layout of utils/wtb_tbfile.py, systype NP or SOC), basis_set-NP or basis_set-soc
(index species x y z l m spin, as utils/siesta2wtb.py writes them) and, unless --no-rmatrix, position.dat: the matrix
<m,0|r|n,R> in the Wannier90 seedname_r.dat layout (integer R) that BSE_CENTER_FILE= takes.  model.json records the
space group and the number of occupied bands (NOCPF).  utils/wtb_tbfile.py convert makes the binary layout.

Conventions (those of siesta2wtb.py and the Fortran code):
  * H_ij(R) = <i,0|H|j,R>, H(k) = sum_R exp(+i k.R) H(R), R Cartesian (Angstrom);
  * the orbitals are real spherical harmonics with the signs of SIESTA, Y_lm ~ (-1)^m Re/Im (x+iy)^|m| P(z, r^2):
    p = (-y, z, -x) and d = (xy, -yz, 3z^2-r^2, -xz, x^2-y^2) for m = -l..l;
  * with spin-orbit coupling the basis is spin-major: every orbital spin up, then every orbital spin down; the overlap
    is S0 x 1 and H = H0 x 1 + sum_shells lambda_l L.S.

Construction.  A two-centre element between shell (A, l) and shell (B, l') at bond vector d is
    H_{A l m, B l' m'}(d) = sum_mu V_{A l, B l', |mu|}(|d|) D^l_{m mu}(R_d) D^l'_{m' mu}(R_d),
the Slater-Koster table rotated from the bond frame (R_d z = d/|d|) by the matrices D^l of the real harmonics.  With
V_{B l', A l} = (-1)^(l+l') V_{A l, B l'} this is Hermitian, and D^l(g) H(d) D^l'(g)^T = H(g d) for every orthogonal g:
a model whose parameters depend only on the species, the shells and the distance, with every neighbour inside a cutoff
that lies between two neighbour shells, has the full space group of its structure, to rounding.  On-site blocks are
eps_l * 1 (plus the spin-orbit term), so they commute with every site symmetry.

The module needs only the Python standard library, so the tests can import it; with spglib installed (`check`) the
space group of each model is asserted.
"""
import json
import math
import os
from pathlib import Path
import sys

# --------------------------------------------------------------------------------------------------------------
# polynomials in (x, y, z): dict {(a, b, c): coefficient}


def padd(p, q, s=1.0):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0.0) + s * v
    return {k: v for k, v in r.items() if v != 0.0}


def pmul(p, q):
    r = {}
    for (a, b, c), u in p.items():
        for (d, e, f), v in q.items():
            k = (a + d, b + e, c + f)
            r[k] = r.get(k, 0.0) + u * v
    return {k: v for k, v in r.items() if v != 0.0}


def pscale(p, s):
    return {k: s * v for k, v in p.items()}


X = {(1, 0, 0): 1.0}
Y = {(0, 1, 0): 1.0}
Z = {(0, 0, 1): 1.0}
ONE = {(0, 0, 0): 1.0}


def ppow(p, n):
    r = dict(ONE)
    for _ in range(n):
        r = pmul(r, p)
    return r


def sphere_monomial(a, b, c):
    """integral of x^a y^b z^c over the unit sphere"""
    if a % 2 or b % 2 or c % 2:
        return 0.0
    return 2.0 * math.gamma((a + 1) / 2) * math.gamma((b + 1) / 2) * math.gamma((c + 1) / 2) / math.gamma((a + b + c + 3) / 2)


def sphere_inner(p, q):
    s = 0.0
    for (a, b, c), u in p.items():
        for (d, e, f), v in q.items():
            s += u * v * sphere_monomial(a + d, b + e, c + f)
    return s


def psubst(p, m):
    """p(m^T r): the polynomial q with q(r) = p(m^T r) for a 3x3 matrix m (rows); x' = sum_b m[b][0] r_b etc."""
    lin = [{(1, 0, 0): m[0][a], (0, 1, 0): m[1][a], (0, 0, 1): m[2][a]} for a in range(3)]
    lin = [{k: v for k, v in f.items() if v != 0.0} for f in lin]
    r = {}
    for (a, b, c), u in p.items():
        t = pscale(pmul(pmul(ppow(lin[0], a), ppow(lin[1], b)), ppow(lin[2], c)), u)
        r = padd(r, t)
    return r


def pderiv(p, axis):
    r = {}
    for k, v in p.items():
        if k[axis]:
            kk = list(k)
            kk[axis] -= 1
            kk = tuple(kk)
            r[kk] = r.get(kk, 0.0) + v * k[axis]
    return {k: v for k, v in r.items() if v != 0.0}


# --------------------------------------------------------------------------------------------------------------
# real spherical harmonics with the SIESTA signs


def _legendre_deriv(l, m):
    """coefficients c_j of d^m P_l / du^m = sum_j c_j u^j"""
    # P_l(u) = 1/2^l sum_k (-1)^k C(l,k) C(2l-2k, l) u^(l-2k)
    coef = {}
    for k in range(l // 2 + 1):
        coef[l - 2 * k] = (-1) ** k * math.comb(l, k) * math.comb(2 * l - 2 * k, l) / 2 ** l
    for _ in range(m):
        coef = {j - 1: c * j for j, c in coef.items() if j > 0}
    return coef


_YLM = {}


def ylm(l, m):
    """Y_lm as a homogeneous polynomial of degree l, normalized on the unit sphere, SIESTA signs"""
    key = (l, m)
    if key in _YLM:
        return _YLM[key]
    am = abs(m)
    # r^(l-am) (d^am P_l/du^am)(z/r) = sum_j c_j z^j r^(l-am-j), with l-am-j even
    r2 = padd(padd(pmul(X, X), pmul(Y, Y)), pmul(Z, Z))
    radial = {}
    for j, c in _legendre_deriv(l, am).items():
        radial = padd(radial, pscale(pmul(ppow(Z, j), ppow(r2, (l - am - j) // 2)), c))
    # (x + i y)^am: real and imaginary parts
    re, im = dict(ONE), {}
    for _ in range(am):
        re, im = padd(pmul(re, X), pmul(im, Y), -1.0), padd(pmul(re, Y), pmul(im, X))
    ang = re if m >= 0 else im
    p = pscale(pmul(radial, ang), (-1.0) ** am)
    p = pscale(p, 1.0 / math.sqrt(sphere_inner(p, p)))
    _YLM[key] = p
    return p


def dmat(l, rot):
    """D^l(rot)[m'][m] (indices 0..2l for m = -l..l): Y_lm(rot^-1 r) = sum_m' Y_lm'(r) D_m'm, for any orthogonal rot"""
    # rot^-1 = rot^T: Y(rot^T r), psubst(p, m) gives p(m^T r) -> pass m = rot
    out = []
    ys = [ylm(l, m) for m in range(-l, l + 1)]
    rotated = [psubst(y, rot) for y in ys]
    for mp in range(2 * l + 1):
        out.append([sphere_inner(ys[mp], rotated[m]) for m in range(2 * l + 1)])
    return out


def lmat(l):
    """matrices of L_x, L_y, L_z (hbar = 1) in the real harmonics of shell l: complex [a][m'][m] = <Y_lm'|L_a|Y_lm>"""
    ys = [ylm(l, m) for m in range(-l, l + 1)]
    out = []
    # L_x = -i (y d_z - z d_y), L_y = -i (z d_x - x d_z), L_z = -i (x d_y - y d_x)
    pairs = [((Y, 2), (Z, 1)), ((Z, 0), (X, 2)), ((X, 1), (Y, 0))]
    for (f1, a1), (f2, a2) in pairs:
        mat = []
        for mp in range(2 * l + 1):
            row = []
            for m in range(2 * l + 1):
                lp = padd(pmul(f1, pderiv(ys[m], a1)), pmul(f2, pderiv(ys[m], a2)), -1.0)
                row.append(-1j * sphere_inner(ys[mp], lp))
            mat.append(row)
        out.append(mat)
    return out


# --------------------------------------------------------------------------------------------------------------
# small linear algebra on lists


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(r) for r in zip(*a)]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    c = [[m[1][1] * m[2][2] - m[1][2] * m[2][1], m[0][2] * m[2][1] - m[0][1] * m[2][2], m[0][1] * m[1][2] - m[0][2] * m[1][1]],
         [m[1][2] * m[2][0] - m[1][0] * m[2][2], m[0][0] * m[2][2] - m[0][2] * m[2][0], m[0][2] * m[1][0] - m[0][0] * m[1][2]],
         [m[1][0] * m[2][1] - m[1][1] * m[2][0], m[0][1] * m[2][0] - m[0][0] * m[2][1], m[0][0] * m[1][1] - m[0][1] * m[1][0]]]
    return [[c[i][j] / d for j in range(3)] for i in range(3)]


def bond_rotation(n):
    """a rotation matrix R (Cartesian, R z = n) for a unit vector n"""
    nx, ny, nz = n
    if nz > 1.0 - 1e-14:
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    if nz < -1.0 + 1e-14:
        return [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]
    # rotation about the axis z x n = (-ny, nx, 0)/s by the angle acos(nz)
    s = math.hypot(nx, ny)
    ux, uy = -ny / s, nx / s
    c = nz
    v = 1.0 - c
    return [[c + ux * ux * v, ux * uy * v, uy * s],
            [ux * uy * v, c + uy * uy * v, -ux * s],
            [-uy * s, ux * s, c]]


# --------------------------------------------------------------------------------------------------------------
# models


class Species:
    def __init__(self, name, shells):
        """shells: list of (l, onsite energy, spin-orbit lambda)"""
        self.name = name
        self.shells = shells


class Model:
    """atoms: list of (species name, Cartesian position); lattice: rows a1, a2, a3 (Angstrom);
    hop(spA, iA, spB, iB, mu, d) and ovl(...) give the bond-frame integrals <A iA mu|H|B iB mu> (bond from A to B along
    +z) at distance d; they must obey hop(spB, iB, spA, iA) = (-1)^(lA+lB) hop(spA, iA, spB, iB), or H is not Hermitian"""

    def __init__(self, name, lattice, species, atoms, hop, ovl, cutoff, nocc, spacegroup, planar=False,
                 dipole=None, notes='', in_plane_only=False):
        self.name = name
        self.lattice = lattice
        self.species = {s.name: s for s in species}
        self.atoms = atoms
        self.hop = hop
        self.ovl = ovl
        self.cutoff = cutoff
        self.nocc = nocc
        self.spacegroup = spacegroup
        self.planar = planar
        self.dipole = dipole or (lambda sp, i, j: 0.0)
        self.notes = notes
        self.in_plane_only = in_plane_only

    # the orbital list: (atom, shell index, l, m), atom-major, shells in order, m = -l..l
    def orbitals(self):
        out = []
        for a, (sp, _) in enumerate(self.atoms):
            for ish, (l, _, _) in enumerate(self.species[sp].shells):
                for m in range(-l, l + 1):
                    out.append((a, ish, l, m))
        return out

    def build(self, soc=False, perturb=None):
        """dictionary {R integer triple: (H, S)} with H complex N x N, S real N x N, lists of lists"""
        orbs = self.orbitals()
        n = len(orbs)
        first = {}
        for i, (a, ish, l, m) in enumerate(orbs):
            first.setdefault((a, ish), i)
        lat = self.lattice
        pos = [p for _, p in self.atoms]
        # lattice vectors that can hold a neighbour inside the cutoff
        inv = inv3(transpose(lat))
        span = [int(math.ceil(self.cutoff * math.sqrt(sum(inv[i][k] ** 2 for k in range(3))))) + 1 for i in range(3)]
        if self.in_plane_only:
            span[2] = 0
        rlist = [(i, j, k) for i in range(-span[0], span[0] + 1) for j in range(-span[1], span[1] + 1)
                 for k in range(-span[2], span[2] + 1)]
        blocks = {}
        nearest_gap = float('inf')
        for rv in rlist:
            rc = [sum(rv[t] * lat[t][c] for t in range(3)) for c in range(3)]
            H = None
            for a, (spa, pa) in enumerate(self.atoms):
                for b, (spb, pb) in enumerate(self.atoms):
                    d = [pb[c] + rc[c] - pa[c] for c in range(3)]
                    dist = math.sqrt(sum(x * x for x in d))
                    nearest_gap = min(nearest_gap, abs(dist - self.cutoff))
                    if dist > self.cutoff:
                        continue
                    if H is None:
                        H = [[0.0] * n for _ in range(n)]
                        S = [[0.0] * n for _ in range(n)]
                    if dist < 1e-9:
                        # on-site block: eps_l on the diagonal, unit overlap
                        for ish, (l, eps, _) in enumerate(self.species[spa].shells):
                            i0 = first[(a, ish)]
                            for m in range(2 * l + 1):
                                H[i0 + m][i0 + m] = eps
                                S[i0 + m][i0 + m] = 1.0
                        continue
                    nvec = [x / dist for x in d]
                    rot = bond_rotation(nvec)
                    shells_a = self.species[spa].shells
                    shells_b = self.species[spb].shells
                    for ia, (la, _, _) in enumerate(shells_a):
                        da = dmat(la, rot)
                        for ib, (lb, _, _) in enumerate(shells_b):
                            db = dmat(lb, rot)
                            for mu in range(min(la, lb) + 1):
                                vh = self.hop(spa, ia, spb, ib, mu, dist)
                                vs = self.ovl(spa, ia, spb, ib, mu, dist)
                                if vh == 0.0 and vs == 0.0:
                                    continue
                                cols = [mu + la] if mu == 0 else [la + mu, la - mu]
                                colsb = [mu + lb] if mu == 0 else [lb + mu, lb - mu]
                                i0, j0 = first[(a, ia)], first[(b, ib)]
                                for ma in range(2 * la + 1):
                                    for mb in range(2 * lb + 1):
                                        f = sum(da[ma][ca] * db[mb][cb] for ca, cb in zip(cols, colsb))
                                        H[i0 + ma][j0 + mb] += vh * f
                                        S[i0 + ma][j0 + mb] += vs * f
            if H is not None:
                blocks[rv] = (H, S)
        self.cutoff_gap = nearest_gap
        if nearest_gap < 1e-4:
            raise ValueError('%s: a neighbour lies %.2e Angstrom from the cutoff %.4f' % (self.name, nearest_gap, self.cutoff))
        # complex H
        blocks = {r: ([[complex(v) for v in row] for row in h], s) for r, (h, s) in blocks.items()}
        if perturb:
            perturb(self, blocks, orbs)
        if soc:
            blocks = self.add_soc(blocks, orbs)
        return blocks, orbs

    def add_soc(self, blocks, orbs):
        n = len(orbs)
        out = {}
        for r, (h, s) in blocks.items():
            H = [[0j] * (2 * n) for _ in range(2 * n)]
            S = [[0.0] * (2 * n) for _ in range(2 * n)]
            for i in range(n):
                for j in range(n):
                    for sp in range(2):
                        H[sp * n + i][sp * n + j] = h[i][j]
                        S[sp * n + i][sp * n + j] = s[i][j]
            out[r] = (H, S)
        H = out[(0, 0, 0)][0]
        # sigma matrices [a][s][s']
        sig = [[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
        i = 0
        while i < n:
            a, ish, l, m = orbs[i]
            lam = self.species[self.atoms[a][0]].shells[ish][2]
            if l > 0 and lam != 0.0:
                L = lmat(l)
                for mp in range(2 * l + 1):
                    for mm in range(2 * l + 1):
                        for s1 in range(2):
                            for s2 in range(2):
                                v = sum(L[c][mp][mm] * sig[c][s1][s2] for c in range(3)) * 0.5 * lam
                                H[s1 * n + i + mp][s2 * n + i + mm] += v
            i += 2 * l + 1
        return out

    def positions(self, orbs):
        return [self.atoms[a][1] for (a, _, _, _) in orbs]

    def rmatrix(self, blocks, orbs, soc=False):
        """<m,0|r|n,R> = (tau_m + tau_n + R)/2 S_mn(R) + on-site dipoles between shells of one atom"""
        n = len(orbs)
        pos = self.positions(orbs)
        lat = self.lattice
        first = {}
        for i, (a, ish, l, m) in enumerate(orbs):
            first.setdefault((a, ish), i)
        out = {}
        for rv, (h, s) in blocks.items():
            rc = [sum(rv[t] * lat[t][c] for t in range(3)) for c in range(3)]
            nn = len(s)
            mats = [[[0.0] * nn for _ in range(nn)] for _ in range(3)]
            for i in range(nn):
                for j in range(nn):
                    if s[i][j] != 0.0:
                        pi, pj = pos[i % n], pos[j % n]
                        for c in range(3):
                            mats[c][i][j] = 0.5 * (pi[c] + pj[c] + rc[c]) * s[i][j]
            if rv == (0, 0, 0):
                # on-site dipoles: <Y_l m|r_hat|Y_l' m'> times a radial constant, for shells of one atom with |l-l'| = 1
                rhat = [X, Y, Z]
                for a, (sp, _) in enumerate(self.atoms):
                    shells = self.species[sp].shells
                    for ia, (la, _, _) in enumerate(shells):
                        for ib, (lb, _, _) in enumerate(shells):
                            if abs(la - lb) != 1:
                                continue
                            rad = self.dipole(sp, min(ia, ib), max(ia, ib))
                            if rad == 0.0:
                                continue
                            i0, j0 = first[(a, ia)], first[(a, ib)]
                            for ma in range(2 * la + 1):
                                for mb in range(2 * lb + 1):
                                    for c in range(3):
                                        v = rad * sphere_inner(ylm(la, ma - la), pmul(rhat[c], ylm(lb, mb - lb)))
                                        for sp_ in range(2 if soc else 1):
                                            mats[c][sp_ * n + i0 + ma][sp_ * n + j0 + mb] += v
            out[rv] = mats
        return out


def _exp_param(v0, d0, q):
    return lambda d: v0 * math.exp(-q * (d / d0 - 1.0))


def table_model(name, lattice, species, atoms, table, cutoff, nocc, spacegroup, dipoles=None, **kw):
    """parameters from a table {(spA, iA, spB, iB, mu): (V0, S0)} at the distance d0 = table['d0'], decaying as
    exp(-q (d/d0 - 1)) with q = table['q'] (H) and table['qs'] (S); missing entries are zero"""
    d0, q, qs = table['d0'], table['q'], table['qs']
    lq = {(sp.name, i): sh[0] for sp in species for i, sh in enumerate(sp.shells)}
    # an entry and its reverse must agree: V(B iB, A iA) = (-1)^(lA+lB) V(A iA, B iB)
    for k, v in table.items():
        if isinstance(k, tuple):
            r = (k[2], k[3], k[0], k[1], k[4])
            if r in table and r != k:
                sign = (-1) ** (lq[k[0], k[1]] + lq[k[2], k[3]])
                if any(abs(a - sign * b) > 1e-15 for a, b in zip(v, table[r])):
                    raise ValueError('%s: the entries %s and %s are not related by the parity sign' % (name, k, r))

    def get(spa, ia, spb, ib, mu):
        k = (spa, ia, spb, ib, mu)
        if k in table:
            return table[k]
        r = (spb, ib, spa, ia, mu)
        if r in table:
            sign = (-1) ** (lq[spa, ia] + lq[spb, ib])
            return tuple(sign * v for v in table[r])
        return (0.0, 0.0)

    def hop(spa, ia, spb, ib, mu, d):
        return get(spa, ia, spb, ib, mu)[0] * math.exp(-q * (d / d0 - 1.0))

    def ovl(spa, ia, spb, ib, mu, d):
        return get(spa, ia, spb, ib, mu)[1] * math.exp(-qs * (d / d0 - 1.0))

    dip = None
    if dipoles:
        dip = lambda sp, i, j: dipoles.get((sp, i, j), 0.0)
    return Model(name, lattice, species, atoms, hop, ovl, cutoff, nocc, spacegroup, dipole=dip, **kw)


def sk_table(pairs, d0, q=2.0, qs=2.5):
    """pairs: {(spA, iA, spB, iB): [(V_sigma, S_sigma), (V_pi, S_pi), (V_delta, S_delta)]}"""
    t = {'d0': d0, 'q': q, 'qs': qs}
    for (spa, ia, spb, ib), vals in pairs.items():
        for mu, v in enumerate(vals):
            t[(spa, ia, spb, ib, mu)] = v
    return t


A_HEX = 2.50
VAC = 20.0


def hexagonal(a=A_HEX, c=VAC):
    return [[a, 0.0, 0.0], [-a / 2, a * math.sqrt(3) / 2, 0.0], [0.0, 0.0, c]]


def frac(lat, f):
    return [sum(f[t] * lat[t][c] for t in range(3)) for c in range(3)]


def sp_pairs(spa, spb, ss, sp, ps, pps, ppp):
    """s and p shells 0 and 1 of two species: ss sigma, s(A)-p(B) sigma, p(A)-s(B) sigma, pp sigma, pp pi; each (V, S)"""
    return {(spa, 0, spb, 0): [ss], (spa, 0, spb, 1): [sp], (spa, 1, spb, 0): [ps], (spa, 1, spb, 1): [pps, ppp]}


def model_hbn(soc=False):
    """h-BN-like: B and N with s and p shells on the honeycomb lattice, P-6m2 (187), D3h"""
    lat = hexagonal()
    sp_b = Species('B', [(0, -2.0, 0.0), (1, 4.0, 0.25 if soc else 0.0)])
    sp_n = Species('N', [(0, -7.0, 0.0), (1, -1.0, 0.35 if soc else 0.0)])
    atoms = [('B', frac(lat, [1 / 3, 2 / 3, 0.5])), ('N', frac(lat, [2 / 3, 1 / 3, 0.5]))]
    d0 = A_HEX / math.sqrt(3)
    pairs = {}
    pairs.update(sp_pairs('B', 'N', (-4.0, 0.10), (4.2, -0.10), (-4.6, 0.11), (5.4, -0.12), (-2.3, 0.05)))
    # second neighbours (same species), weaker
    pairs.update(sp_pairs('B', 'B', (-0.30, 0.01), (0.35, -0.01), (-0.35, 0.01), (0.45, -0.012), (-0.15, 0.004)))
    pairs.update(sp_pairs('N', 'N', (-0.25, 0.01), (0.30, -0.01), (-0.30, 0.01), (0.40, -0.012), (-0.12, 0.004)))
    t = sk_table(pairs, d0)
    dip = {('B', 0, 1): 0.62, ('N', 0, 1): 0.48}
    # neighbours at a/sqrt 3 = 1.44 (B-N), a = 2.5 (B-B, N-N), 2a/sqrt 3 = 2.89 (B-N): the cutoff keeps the first two
    return table_model('hbn', lat, [sp_b, sp_n], atoms, t, cutoff=2.7,
                       nocc=4, spacegroup=187, dipoles=dip, planar=True,
                       notes='planar honeycomb with two species, D3h; T halves the irreducible zone')


def model_hbn_2x2(soc=False):
    """Four primitive cells for BSE_QFOLD=2. Keep unwrapped Cartesian centres."""
    model = model_hbn(soc=soc)
    a, b, c = model.lattice
    model.atoms = [(sp, [p[k] + i * a[k] + j * b[k] for k in range(3)])
                   for i in range(2) for j in range(2) for sp, p in model.atoms]
    model.lattice = [[2 * x for x in a], [2 * x for x in b], c]
    model.nocc *= 4
    model.name = 'hbn-2x2'
    model.notes = 'BSE_QFOLD=2, four translations. On a 2x2 mesh use NBANDSV=6, NBANDSC=8.'
    return model


def model_graphene(n1=1, n2=1, soc=False):
    """graphene: two C atoms with s and p shells, P6/mmm (191), D6h; n1 x n2 supercell"""
    lat0 = hexagonal(2.46)
    lat = [[n1 * x for x in lat0[0]], [n2 * x for x in lat0[1]], lat0[2]]
    sp_c = Species('C', [(0, -8.0, 0.0), (1, 0.0, 0.01 if soc else 0.0)])
    atoms = []
    for i in range(n1):
        for j in range(n2):
            atoms.append(('C', frac(lat0, [1 / 3 + i, 2 / 3 + j, 0.5])))
            atoms.append(('C', frac(lat0, [2 / 3 + i, 1 / 3 + j, 0.5])))
    d0 = 2.46 / math.sqrt(3)
    pairs = sp_pairs('C', 'C', (-5.3, 0.10), (5.6, -0.11), (-5.6, 0.11), (6.4, -0.12), (-2.7, 0.06))
    t = sk_table(pairs, d0)
    name = 'graphene' if (n1, n2) == (1, 1) else 'graphene-%dx%d' % (n1, n2)
    return table_model(name, lat, [sp_c], atoms, t, cutoff=1.9, nocc=4 * n1 * n2, spacegroup=191,
                       dipoles={('C', 0, 1): 0.55}, planar=True,
                       notes='semimetal: the Dirac point at K is on the mesh when 3 divides the mesh size')


def model_triangular(soc=False):
    """one atom with s, p and d shells on the triangular lattice, P6/mmm (191), D6h, gapped (s band occupied)"""
    a = 2.9
    lat = hexagonal(a)
    sp_m = Species('M', [(0, -6.0, 0.0), (1, 3.0, 0.2 if soc else 0.0), (2, 0.5, 0.15 if soc else 0.0)])
    atoms = [('M', [0.0, 0.0, 10.0])]
    pairs = {('M', 0, 'M', 0): [(-0.9, 0.06)], ('M', 0, 'M', 1): [(1.1, -0.05)], ('M', 0, 'M', 2): [(-0.8, 0.03)],
             ('M', 1, 'M', 1): [(1.6, -0.07), (-0.5, 0.02)], ('M', 1, 'M', 2): [(-1.0, 0.03), (0.45, -0.015)],
             ('M', 2, 'M', 2): [(-0.9, 0.02), (0.55, -0.01), (-0.12, 0.003)]}
    t = sk_table(pairs, a, q=2.5, qs=3.0)
    return table_model('triangular', lat, [sp_m], atoms, t, cutoff=3.5, nocc=1, spacegroup=191,
                       dipoles={('M', 0, 1): 0.7, ('M', 1, 2): 0.6}, planar=True,
                       notes='24 operations with inversion; d shell; first neighbours only')


def model_buckled(soc=False):
    """buckled honeycomb with two species (0.45 Angstrom buckling): P3m1 (156), C3v (no sigma_h)"""
    lat = hexagonal(3.1)
    sp_a = Species('A', [(0, -3.0, 0.0), (1, 2.5, 0.2 if soc else 0.0)])
    sp_b = Species('B', [(0, -6.0, 0.0), (1, -0.5, 0.3 if soc else 0.0)])
    atoms = [('A', frac(lat, [1 / 3, 2 / 3, 0.5])), ('B', frac(lat, [2 / 3, 1 / 3, 0.5]))]
    atoms[1] = ('B', [atoms[1][1][0], atoms[1][1][1], atoms[1][1][2] + 0.45])
    d0 = math.sqrt((3.1 / math.sqrt(3)) ** 2 + 0.45 ** 2)
    pairs = {}
    pairs.update(sp_pairs('A', 'B', (-3.2, 0.09), (3.6, -0.09), (-3.9, 0.10), (4.4, -0.11), (-1.6, 0.04)))
    pairs.update(sp_pairs('A', 'A', (-0.2, 0.008), (0.25, -0.008), (-0.25, 0.008), (0.3, -0.01), (-0.1, 0.003)))
    pairs.update(sp_pairs('B', 'B', (-0.15, 0.006), (0.2, -0.006), (-0.2, 0.006), (0.25, -0.008), (-0.08, 0.002)))
    t = sk_table(pairs, d0)
    return table_model('buckled', lat, [sp_a, sp_b], atoms, t, cutoff=3.3, nocc=4, spacegroup=156,
                       dipoles={('A', 0, 1): 0.6, ('B', 0, 1): 0.5}, planar=False,
                       notes='no sigma_h: orbits of the full group size; polar (z is in A1)')


def model_c3h(soc=False):
    """h-BN plus three identical X atoms (s shell) around B at r = 0.6 A, rotated by 20 degrees: P-6 (174), C3h"""
    lat = hexagonal()
    sp_b = Species('B', [(0, -2.0, 0.0), (1, 4.0, 0.0)])
    sp_n = Species('N', [(0, -7.0, 0.0), (1, -1.0, 0.0)])
    sp_x = Species('X', [(0, 1.5, 0.0)])
    pb = frac(lat, [1 / 3, 2 / 3, 0.5])
    atoms = [('B', pb), ('N', frac(lat, [2 / 3, 1 / 3, 0.5]))]
    # the B-N bonds point at 90, 210, 330 degrees from B (towards the N atoms); X at 20 degrees off them
    for k in range(3):
        ang = math.radians(90.0 + 120.0 * k + 20.0)
        atoms.append(('X', [pb[0] + 0.6 * math.cos(ang), pb[1] + 0.6 * math.sin(ang), pb[2]]))
    d0 = A_HEX / math.sqrt(3)
    pairs = {}
    pairs.update(sp_pairs('B', 'N', (-4.0, 0.10), (4.2, -0.10), (-4.6, 0.11), (5.4, -0.12), (-2.3, 0.05)))
    pairs.update({('B', 0, 'X', 0): [(-0.8, 0.03)], ('B', 1, 'X', 0): [(0.9, -0.03)],
                  ('N', 0, 'X', 0): [(-0.5, 0.02)], ('N', 1, 'X', 0): [(0.6, -0.02)], ('X', 0, 'X', 0): [(-0.3, 0.01)]})
    t = sk_table(pairs, d0, q=1.2, qs=1.5)
    # the X-X bonds are short (1.04 A): the cutoff 2.2 A keeps B-N (1.44), B-X (0.6), X-X (1.04), X-N and drops
    # the second neighbours of the honeycomb (2.5)
    return table_model('c3h', lat, [sp_b, sp_n, sp_x], atoms, t, cutoff=2.2, nocc=4, spacegroup=174,
                       dipoles={('B', 0, 1): 0.62, ('N', 0, 1): 0.48}, planar=True,
                       notes='C3h: the irreps E and E\'\' are pairs of complex irreps (Frobenius-Schur 0)')


def model_pmmn(soc=False):
    """two identical atoms at (0,0,+h) and (1/2,1/2,-h) of an orthorhombic cell, a != b: Pmmn (59), D2h"""
    a, b, c, h = 3.3, 4.4, VAC, 0.8
    lat = [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]]
    sp_p = Species('P', [(0, -11.0, 0.0), (1, 0.5, 0.25 if soc else 0.0)])
    z0 = 0.5 * c
    atoms = [('P', [0.0, 0.0, z0 + h]), ('P', [0.5 * a, 0.5 * b, z0 - h])]
    d0 = math.sqrt((a / 2) ** 2 + (b / 2) ** 2 + (2 * h) ** 2)
    pairs = sp_pairs('P', 'P', (-1.2, 0.06), (2.2, -0.06), (-2.2, 0.06), (2.9, -0.07), (-0.9, 0.025))
    t = sk_table(pairs, d0, q=1.8, qs=2.2)
    # neighbours: 2h-plane pairs at 3.14 A (4), a = 3.3 (2), b = 4.4 (2); cutoff 4.6 keeps them and drops 5.5
    # the two s bands are filled (gap 2.3 eV); the bands stick in pairs on the zone faces, so the windows are even
    return table_model('pmmn', lat, [sp_p], atoms, t, cutoff=4.6, nocc=2, spacegroup=59,
                       dipoles={('P', 0, 1): 0.55}, planar=False,
                       notes='nonsymmorphic (glides, screws): bands stick in pairs on the zone faces; even windows')


def model_rocksalt(soc=False):
    """rocksalt: cation with s, p, d shells, anion with s, p shells, fcc primitive cell: Fm-3m (225), Oh"""
    a = 5.0
    lat = [[0.0, a / 2, a / 2], [a / 2, 0.0, a / 2], [a / 2, a / 2, 0.0]]
    sp_c = Species('Ca', [(0, 2.0, 0.0), (1, 6.0, 0.2 if soc else 0.0), (2, 3.5, 0.1 if soc else 0.0)])
    sp_a = Species('An', [(0, -9.0, 0.0), (1, -2.0, 0.3 if soc else 0.0)])
    atoms = [('Ca', [0.0, 0.0, 0.0]), ('An', [a / 2, 0.0, 0.0])]
    d0 = a / 2
    pairs = {}
    pairs.update(sp_pairs('Ca', 'An', (-1.2, 0.05), (1.6, -0.05), (-1.5, 0.05), (2.2, -0.06), (-0.5, 0.015)))
    pairs.update({('Ca', 2, 'An', 0): [(-1.1, 0.03)], ('Ca', 2, 'An', 1): [(-1.4, 0.04), (0.7, -0.02)]})
    # second neighbours a/sqrt(2) = 3.54: cation-cation and anion-anion
    pairs.update({('Ca', 0, 'Ca', 0): [(-0.3, 0.01)], ('Ca', 2, 'Ca', 2): [(-0.25, 0.006), (0.15, -0.004), (-0.04, 0.001)],
                  ('Ca', 0, 'Ca', 2): [(-0.2, 0.005)], ('Ca', 1, 'Ca', 1): [(0.4, -0.012), (-0.1, 0.003)],
                  ('Ca', 0, 'Ca', 1): [(0.25, -0.008)], ('Ca', 1, 'Ca', 2): [(-0.2, 0.005), (0.08, -0.002)]})
    pairs.update(sp_pairs('An', 'An', (-0.2, 0.008), (0.25, -0.008), (-0.25, 0.008), (0.45, -0.012), (-0.12, 0.003)))
    t = sk_table(pairs, d0, q=2.0, qs=2.5)
    return table_model('rocksalt', lat, [sp_c, sp_a], atoms, t, cutoff=3.8, nocc=4, spacegroup=225,
                       dipoles={('Ca', 0, 1): 0.7, ('Ca', 1, 2): 0.6, ('An', 0, 1): 0.5}, planar=False,
                       notes='48 operations; the threefold axes mix x, y, z and the d orbitals (orbital signs)')


def model_square(c=None, soc=False):
    """one atom with s and p shells on a square lattice with in-plane hoppings only; c = a gives a cubic cell
    (spglib: Pm-3m) whose Hamiltonian has only D4h"""
    a = 3.0
    c = VAC if c is None else c
    lat = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, c]]
    sp_m = Species('M', [(0, -5.0, 0.0), (1, 2.0, 0.0)])
    atoms = [('M', [0.0, 0.0, 0.0])]
    pairs = {('M', 0, 'M', 0): [(-0.8, 0.05)], ('M', 0, 'M', 1): [(1.0, -0.05)], ('M', 1, 'M', 0): [(-1.0, 0.05)],
             ('M', 1, 'M', 1): [(1.5, -0.06), (-0.4, 0.02)]}
    t = sk_table(pairs, a)
    return table_model('square' if c == VAC else 'square-cubic', lat, [sp_m], atoms, t, cutoff=4.4, nocc=1,
                       spacegroup=123 if c == VAC else 221, dipoles={('M', 0, 1): 0.6}, planar=True,
                       in_plane_only=True, notes='with c = a spglib reports the cubic group; H has only D4h')


MODELS = {
    'hbn': model_hbn,
    'hbn-2x2': model_hbn_2x2,
    'graphene': model_graphene,
    'graphene-2x1': lambda soc=False: model_graphene(2, 1, soc=soc),
    'triangular': model_triangular,
    'buckled': model_buckled,
    'c3h': model_c3h,
    'pmmn': model_pmmn,
    'rocksalt': model_rocksalt,
    'square': model_square,
    'square-cubic': lambda soc=False: model_square(c=3.0, soc=soc),
}


# --------------------------------------------------------------------------------------------------------------
# writers


def _f(v):
    return repr(float(v))


def write_model(model, path, soc=False, rmatrix=True, perturb=None, basis_lm=True, fermi=0.0, scissor=0.0):
    """write tb.dat, basis_set-NP (-soc), position.dat and model.json into path; returns the dictionary of model.json"""
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    blocks, orbs = model.build(soc=soc, perturb=perturb)
    n = len(orbs) * (2 if soc else 1)
    rvs = sorted(blocks)
    lat = model.lattice
    lines = ['SOC' if soc else 'NP', _f(scissor), _f(fermi)]
    lines += [' '.join(_f(x) for x in row) for row in lat]
    lines += [str(n), str(len(rvs)), '# x y z i j ReH ImH S # #']
    for rv in rvs:
        h, s = blocks[rv]
        rc = [sum(rv[t] * lat[t][c] for t in range(3)) for c in range(3)]
        head = ' '.join(_f(x) for x in rc)
        for j in range(n):
            for i in range(n):
                lines.append('%s %d %d %s %s %s' % (head, i + 1, j + 1, _f(h[i][j].real), _f(h[i][j].imag), _f(s[i][j])))
    (path / 'tb.dat').write_text('\n'.join(lines) + '\n')
    pos = model.positions(orbs)
    rows = ['#bindex aspecie ax ay az l m spin' if soc else 'bindex aspecie ax ay az l m spin']
    spins = [1, -1] if soc else [0]
    k = 0
    for sp in spins:
        for (a, ish, l, m), p in zip(orbs, pos):
            k += 1
            name = model.atoms[a][0]
            if basis_lm:
                rows.append('%d %s %s %s %s %d %d %d' % (k, name, _f(p[0]), _f(p[1]), _f(p[2]), l, m, sp))
            else:
                rows.append('%d %s %s %s %s' % (k, name, _f(p[0]), _f(p[1]), _f(p[2])))
    (path / ('basis_set-soc' if soc else 'basis_set-NP')).write_text('\n'.join(rows) + '\n')
    if rmatrix:
        rm = model.rmatrix(blocks, orbs, soc=soc)
        out = ['wtb_symmodels.py: <m,0|r|n,R> (Angstrom) of model %s' % model.name, str(n), str(len(rvs))]
        for rv in rvs:
            mats = rm[rv]
            for j in range(n):
                for i in range(n):
                    out.append('%5d%5d%5d%5d%5d' % (rv[0], rv[1], rv[2], i + 1, j + 1)
                               + ''.join('  %s  0.0' % _f(mats[c][i][j]) for c in range(3)))
        (path / 'position.dat').write_text('\n'.join(out) + '\n')
    info = {'model': model.name, 'spacegroup': model.spacegroup, 'soc': soc, 'norb': n,
            'nocpf': model.nocc * (2 if soc else 1), 'nvec': len(rvs), 'planar': model.planar,
            'cutoff': model.cutoff, 'cutoff_gap': model.cutoff_gap, 'notes': model.notes,
            'lattice': lat, 'atoms': [[sp, list(p)] for sp, p in model.atoms]}
    (path / 'model.json').write_text(json.dumps(info, indent=1) + '\n')
    return info


def spglib_cell(model):
    """(lattice, fractional positions, type numbers) for spglib"""
    lat = model.lattice
    inv = inv3(transpose(lat))      # Cartesian -> fractional: f = inv r (columns of transpose(lat) are a_i)
    names = sorted(model.species)
    pos = [[sum(inv[i][c] * p[c] for c in range(3)) for i in range(3)] for _, p in model.atoms]
    types = [names.index(sp) + 1 for sp, _ in model.atoms]
    return lat, pos, types


def main(argv):
    if argv and argv[0] == 'list':
        for k, f in MODELS.items():
            m = f()
            print('%-14s space group %3d  atoms %d  orbitals %d  occupied %d  %s' % (
                k, m.spacegroup, len(m.atoms), len(m.orbitals()), m.nocc, m.notes))
        return 0
    if len(argv) >= 3 and argv[0] == 'write':
        soc = '--soc' in argv
        m = MODELS[argv[1]](soc=soc)
        info = write_model(m, argv[2], soc=soc, rmatrix='--no-rmatrix' not in argv)
        print(json.dumps({k: info[k] for k in ('model', 'spacegroup', 'soc', 'norb', 'nocpf', 'nvec')}))
        return 0
    if argv and argv[0] == 'check':
        import spglib
        names = argv[1:] or list(MODELS)
        bad = 0
        for k in names:
            m = MODELS[k]()
            ds = spglib.get_symmetry_dataset(spglib_cell(m), symprec=1e-5)
            ok = ds.number == m.spacegroup
            bad += not ok
            print('%-14s expected %3d  spglib %3d %-10s %3d operations  %s' % (
                k, m.spacegroup, ds.number, ds.international, len(ds.rotations), 'ok' if ok else 'MISMATCH'))
        return 1 if bad else 0
    print(__doc__)
    return 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
