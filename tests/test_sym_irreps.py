#!/usr/bin/env python3
"""Irreps of the point groups of the test models against spgrep (standard library only).

Usage: python3 tests/test_sym_irreps.py --exe BUILD/test_sym_irreps.x [--json tests/data/sym_irreps_ref.json]
                                        [--exe2 OTHER_BUILD/test_sym_irreps.x] [--keep DIR]

The driver is built from tests/test_sym_irreps.F90 and src/subroutines/sym_irreps.F90 (see the header of the driver).
For each model of tests/data/sym_irreps_ref.json (h-BN P-6m2, graphene and triangular P6/mmm, buckled P3m1, c3h P-6,
pmmn Pmmn, rocksalt Fm-3m, square P4/mmm) the Cartesian rotations R = A^T W A^-T of the operations of its Gamma little
group (A: the lattice vectors as rows, W in spglib's order) are given to the driver on stdin, and:
  * the multiset of (dim, fs, vector multiplicity, characters on the operations) equals that of the spgrep irreps in
    the JSON (characters to 1e-9);
  * the labels are the expected ones in the canonical order, the bright irreps (nvec > 0) the expected ones, FS = 0
    exactly for the complex pairs 1E/2E, and FS = +1 with real matrices (isreal) for all others;
  * every label follows from its characters by the conventions of the module, re-derived here independently from the
    geometry of the operations (principal axis and element, C2' closest to x, sv whose plane contains x, sh,
    inversion, D2-type axes, cubic C4): A/B, the subscripts 1/2 and B1/B2/B3, E1/E2, 1E/2E, g/u and p/pp;
  * the operation names agree with the geometry (E, i, C2/C2'/C2'' and sh/sv/sd as defined in the module);
  * the Cartesian partner rows of the bright irreps: z for A2'' (h-BN), A2u (graphene, triangular, square), A1
    (buckled), A'' (c3h), B1u (pmmn); (x, y) for E', E1u, E, Eu; y for B2u, x for B3u; (x, y, z) for T1u;
  * the driver's own independent checks (homomorphism, unitarity, orthogonality, ...) pass;
  * determinism: a second run gives byte-identical output, for the models and for the self test
    (test_sym_irreps.x self, which must pass).
With --exe2 (another build of the driver, e.g. with -O3 -march=native) the outputs of the two builds must be identical
apart from the error magnitudes of the 'check' lines.  --keep DIR writes the driver input and outputs to DIR.
"""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]

EXPECTED = {
    '-6m2': ('A1p A2p Ep A1pp A2pp Epp', 'Ep A2pp'),
    '6/mmm': ('A1g A2g B1g B2g E1g E2g A1u A2u B1u B2u E1u E2u', 'A2u E1u'),
    '3m': ('A1 A2 E', 'A1 E'),
    '-6': ('Ap 1Ep 2Ep App 1Epp 2Epp', '1Ep 2Ep App'),
    'mmm': ('Ag B1g B2g B3g Au B1u B2u B3u', 'B1u B2u B3u'),
    'm-3m': ('A1g A2g Eg T1g T2g A1u A2u Eu T1u T2u', 'T1u'),
    '4/mmm': ('A1g A2g B1g B2g Eg A1u A2u B1u B2u Eu', 'A2u Eu'),
}
UNIT = {'x': (1.0, 0.0, 0.0), 'y': (0.0, 1.0, 0.0), 'z': (0.0, 0.0, 1.0)}
CART = {
    'hbn': {'A2pp': 'z', 'Ep': 'xy'},
    'graphene': {'A2u': 'z', 'E1u': 'xy'},
    'triangular': {'A2u': 'z', 'E1u': 'xy'},
    'buckled': {'A1': 'z', 'E': 'xy'},
    'c3h': {'App': 'z'},
    'pmmn': {'B1u': 'z', 'B2u': 'y', 'B3u': 'x'},
    'rocksalt': {'T1u': 'xyz'},
    'square': {'A2u': 'z', 'Eu': 'xy'},
}
TOL = 1e-6


# ----------------------------------------------------------------------------------------------- 3 x 3 linear algebra
def mat_mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(a):
    return [[a[j][i] for j in range(3)] for i in range(3)]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    c = [[m[(j + 1) % 3][(i + 1) % 3] * m[(j + 2) % 3][(i + 2) % 3] - m[(j + 1) % 3][(i + 2) % 3] * m[(j + 2) % 3][(i + 1) % 3]
          for j in range(3)] for i in range(3)]
    return [[c[i][j] / d for j in range(3)] for i in range(3)]


def close(a, b, tol=TOL):
    return max(abs(a[i][j] - b[i][j]) for i in range(3) for j in range(3)) < tol


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def cartesian_rotations(model):
    """R = A^T W A^-T for the operations of the Gamma little group (rows of A: lattice vectors)"""
    a = model['lattice']
    at = transpose(a)
    ati = inv3(at)
    ops = model['operations']
    idx = model['little_groups']['G']['operations']
    if sorted(idx) != list(range(len(ops))):
        raise ValueError('the little group of Gamma is not the whole group')
    return [mat_mul(mat_mul(at, [[float(v) for v in row] for row in op['W']]), ati) for op in ops]


# ------------------------------------------------------------------------------------- geometry of the operations
def orient(u):
    if abs(u[2]) > TOL:
        return u if u[2] > 0 else [-x for x in u]
    for j in range(2):
        if abs(u[j]) > TOL:
            return u if u[j] > 0 else [-x for x in u]
    return u


def geometry(r):
    """(kind, n, sense, axis): kind E, i, C (rotation), m (mirror), S (rotoreflection); the axis (normal of a mirror)
    oriented to +z or a positive first non-zero component; sense +1 counter-clockwise about it, 0 for half turns"""
    det = det3(r)
    p = r if det > 0 else [[-x for x in row] for row in r]
    tr = p[0][0] + p[1][1] + p[2][2]
    a = [0.5 * (p[2][1] - p[1][2]), 0.5 * (p[0][2] - p[2][0]), 0.5 * (p[1][0] - p[0][1])]
    th = math.atan2(math.sqrt(dot(a, a)), max(-1.0, min(1.0, 0.5 * (tr - 1.0))))
    if th < 1e-3:
        return ('E' if det > 0 else 'i', 1, 0, [0.0, 0.0, 1.0])
    if th > math.pi - 1e-3:
        # half turn: p + 1 = 2 u u^T
        cols = [[p[i][j] + (1.0 if i == j else 0.0) for i in range(3)] for j in range(3)]
        c = max(cols, key=lambda v: dot(v, v))
        u = orient([x / math.sqrt(dot(c, c)) for x in c])
        return ('C' if det > 0 else 'm', 2, 0, u)
    u = orient([x / math.sqrt(dot(a, a)) for x in a])
    s = 1 if dot(a, u) > 0 else -1
    if det > 0:
        return ('C', round(2 * math.pi / th), s, u)
    return ('S', round(2 * math.pi / (math.pi - th)), -s, u)


def closer(u, v, order):
    """u closer than v to the Cartesian axis order[0] (larger |u|), ties by the next axes, then by signed components"""
    for c in order:
        if abs(u[c]) > abs(v[c]) + TOL:
            return True
        if abs(u[c]) < abs(v[c]) - TOL:
            return False
    for c in order:
        if u[c] > v[c] + TOL:
            return True
        if u[c] < v[c] - TOL:
            return False
    return False


def group_table(rots):
    n = len(rots)
    mult = [[next(k for k in range(n) if close(mat_mul(rots[i], rots[j]), rots[k])) for j in range(n)] for i in range(n)]
    inv = [next(j for j in range(n) if mult[i][j] == 0) for i in range(n)]
    cls = [-1] * n
    ncls = 0
    for i in range(n):
        if cls[i] < 0:
            for h in range(n):
                cls[mult[mult[h][i]][inv[h]]] = ncls
            ncls += 1
    return mult, cls


class Conventions:
    """The reference elements of the label conventions of sym_irreps, found from the geometry of the operations"""

    def __init__(self, rots):
        self.geo = [geometry(r) for r in rots]
        self.mult, self.cls = group_table(rots)
        geo = self.geo
        n = len(rots)
        nmax = max([g[1] for g in geo if g[0] == 'C'] + [1])
        self.cubic = sum(1 for g in geo if g[0] == 'C' and g[1] == 3) >= 8
        self.inv = next((i for i in range(n) if geo[i][0] == 'i'), None)
        self.p = None           # principal element
        self.npr = 1
        self.d2 = None          # D2 type: the axes assigned to z, y, x
        if not self.cubic and nmax >= 2:
            if nmax % 2 == 0:
                self.p = next((i for i in range(n) if geo[i][0] == 'S' and geo[i][1] == 2 * nmax and geo[i][2] == 1),
                              None)
                if self.p is not None:
                    self.npr = 2 * nmax
            if self.p is None:
                c2 = [i for i in range(n) if geo[i][0] == 'C']
                if nmax == 2 and len(c2) == 3:
                    left = list(c2)
                    self.d2 = []
                    for order in ([2, 1, 0], [1, 0, 2], [0, 1, 2]):
                        best = left[0]
                        for i in left[1:]:
                            if closer(geo[i][3], geo[best][3], order):
                                best = i
                        self.d2.append(best)
                        left.remove(best)
                else:
                    self.p = next(i for i in range(n) if geo[i][0] == 'C' and geo[i][1] == nmax
                                  and (nmax == 2 or geo[i][2] == 1))
                    self.npr = nmax
        self.c2p = self.sv = self.sh = None
        if self.p is not None:
            ax = geo[self.p][3]
            for i in range(n):
                kind, order, _, u = geo[i]
                c = abs(dot(u, ax))
                if kind == 'C' and order == 2 and c < TOL:
                    if self.c2p is None or closer(u, geo[self.c2p][3], [0, 1, 2]):
                        self.c2p = i
                if kind == 'm' and c > 1 - TOL:
                    self.sh = i
                if kind == 'm' and c < TOL:
                    if self.sv is None or abs(u[0]) < abs(geo[self.sv][3][0]) - TOL or (
                            abs(u[0]) <= abs(geo[self.sv][3][0]) + TOL and closer(u, geo[self.sv][3], [1, 2, 0])):
                        self.sv = i
        elif not self.cubic and self.d2 is None:
            self.sh = next((i for i in range(n) if geo[i][0] == 'm'), None)
        self.c4 = next((i for i in range(n) if geo[i][0] == 'C' and geo[i][1] == 4), None)
        self.s4 = next((i for i in range(n) if geo[i][0] == 'S' and geo[i][1] == 4), None)
        self.c3ref = None
        if self.cubic:
            best = None
            for i in range(n):
                kind, order, s, u = geo[i]
                if kind != 'C' or order != 3:
                    continue
                c = sum(u) / math.sqrt(3.0)
                if c < 0:
                    u, s, c = [-x for x in u], -s, -c
                if s == 1 and (best is None or c > best[0] + TOL or (c > best[0] - TOL and closer(u, best[1], [2, 1, 0]))):
                    best = (c, u, i)
            self.c3ref = best[2]

    def label(self, chi, dim, fs):
        """the label of the irrep with the characters chi by the conventions of the module"""
        re = [z.real for z in chi]
        pre = num = par = ''
        if fs == 0:
            ref = self.c3ref if self.cubic else self.p
            pre = '1' if chi[ref].imag > 0 else '2'
            letter = 'E'
        elif dim == 1:
            letter = 'A'
            if self.d2 is not None:
                if any(re[i] < 0 for i in self.d2):
                    letter = 'B'
                    num = str(1 + next(j for j, i in enumerate(self.d2) if re[i] > 0))
            elif not self.cubic and self.p is not None and re[self.p] < 0:
                letter = 'B'
        else:
            letter = {2: 'E', 3: 'T'}[dim]
        if self.cubic:
            ref = self.c4 if self.c4 is not None else self.s4
            if letter in 'AT' and ref is not None:
                num = '1' if re[ref] > 0 else '2'
        elif self.d2 is None and letter in 'AB':
            ref = self.c2p if self.c2p is not None else self.sv
            if ref is not None:
                num = '1' if re[ref] > 0 else '2'
        elif letter == 'E' and self.npr >= 5:
            z = chi[self.p]
            ang = math.acos(max(-1.0, min(1.0, z.real / dim))) if fs == 1 else abs(cmath.phase(z))
            num = str(round(ang * self.npr / (2 * math.pi)))
        if self.inv is not None:
            par = 'g' if re[self.inv] > 0 else 'u'
        elif not self.cubic and self.sh is not None:
            par = 'p' if re[self.sh] > 0 else 'pp'
        return pre + letter + num + par

    def opnames(self):
        """the names of E, i, the twofold rotations and the mirrors (None for the others)"""
        geo = self.geo
        n = len(geo)
        names = [None] * n
        ax = geo[self.p][3] if self.p is not None else None
        c4axes = [geo[i][3] for i in range(n) if geo[i][0] in 'CS' and geo[i][1] == 4]
        for i, (kind, order, _, u) in enumerate(geo):
            if kind in 'Ei':
                names[i] = kind
            elif kind == 'C' and order == 2:
                if self.cubic:
                    names[i] = 'C2' if not c4axes or any(abs(abs(dot(u, v)) - 1) < TOL for v in c4axes) else "C2'"
                elif self.d2 is not None:
                    names[i] = {self.d2[0]: 'C2z', self.d2[1]: 'C2y', self.d2[2]: 'C2x'}[i]
                elif ax is not None and abs(dot(u, ax)) < TOL:
                    names[i] = "C2'" if self.cls[i] == self.cls[self.c2p] else "C2''"
                else:
                    names[i] = 'C2'
            elif kind == 'm':
                if self.cubic:
                    names[i] = 'sh' if any(abs(abs(dot(u, geo[j][3])) - 1) < TOL for j in range(n)
                                           if geo[j][0] == 'C' and geo[j][1] == 2 and names[j] == 'C2') else 'sd'
                elif self.d2 is not None:
                    for j, nm in zip(self.d2, ('s(xy)', 's(xz)', 's(yz)')):
                        if abs(abs(dot(u, geo[j][3])) - 1) < TOL:
                            names[i] = nm
                elif ax is None or abs(abs(dot(u, ax)) - 1) < TOL:
                    names[i] = 'sh'
                elif self.c2p is not None:
                    names[i] = 'sv' if any(abs(dot(u, geo[j][3])) < TOL for j in range(n)
                                           if self.cls[j] == self.cls[self.c2p]) else 'sd'
                elif self.cls[i] == self.cls[self.sv]:
                    names[i] = 'sv'
                else:
                    names[i] = "sv'" if self.npr == 2 else 'sd'
        return names


# ------------------------------------------------------------------------------------------------------ the driver
def driver_input(data):
    lines = []
    for name, model in data['models'].items():
        rots = cartesian_rotations(model)
        lines.append('group %s %d' % (name, len(rots)))
        for r in rots:
            lines.append(' '.join(repr(float(v)) for row in r for v in row))
    return '\n'.join(lines) + '\n'


def parse(out):
    groups = {}
    cur = None
    for line in out.splitlines():
        w = line.split()
        if not w or line[0] == ' ':
            continue            # the character tables of si_print are indented
        if w[0] == 'group' and len(w) >= 8 and w[2] == 'nop':
            cur = {'nop': int(w[3]), 'ncls': int(w[5]), 'nirr': int(w[7]), 'ops': [], 'irreps': [], 'check': None}
            groups[w[1]] = cur
        elif w[0] == 'op' and cur is not None:
            cur['ops'].append({'name': w[2], 'cls': int(w[4])})
        elif w[0] == 'irrep' and cur is not None:
            cur['irreps'].append({'label': w[2], 'dim': int(w[4]), 'fs': int(w[6]), 'nvec': int(w[8]),
                                  'isreal': w[10] == 'T', 'conj': int(w[12]), 'cart': []})
        elif w[0] == 'chi' and cur is not None:
            v = [float(x) for x in w[2:]]
            cur['irreps'][int(w[1]) - 1]['chi'] = [complex(v[2 * i], v[2 * i + 1]) for i in range(len(v) // 2)]
        elif w[0] == 'cart' and cur is not None:
            v = [float(x) for x in w[2:]]
            cur['irreps'][int(w[1]) - 1]['cart'] = [v[3 * j:3 * j + 3] for j in range(len(v) // 3)]
        elif w[0] == 'check' and cur is not None:
            cur['check'] = line.rstrip().endswith('-> PASS')
    return groups


def strip_errors(out):
    """the output without the error magnitudes of the checks, which may differ at the rounding level between builds"""
    return [x for x in out.splitlines() if not x.startswith('check ') and not x.startswith('largest error')]


def run(exe, args=(), stdin=''):
    p = subprocess.run([str(exe)] + list(args), input=stdin, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--exe', required=True, type=Path, help='test_sym_irreps.x')
    ap.add_argument('--exe2', type=Path, help='another build of test_sym_irreps.x to compare with')
    ap.add_argument('--json', type=Path, default=ROOT / 'tests' / 'data' / 'sym_irreps_ref.json')
    ap.add_argument('--keep', type=Path, help='directory for the driver input and outputs')
    args = ap.parse_args()
    exe = args.exe.resolve(strict=True)
    data = json.loads(args.json.read_text())
    failures = []

    def check(cond, text):
        print('%s %s' % ('PASS' if cond else 'FAIL', text))
        if not cond:
            failures.append(text)

    text = driver_input(data)
    rc, out = run(exe, stdin=text)
    rc2, out2 = run(exe, stdin=text)
    if args.keep:
        args.keep.mkdir(parents=True, exist_ok=True)
        (args.keep / 'models.in').write_text(text)
        (args.keep / 'models.out').write_text(out)
    check(rc == 0 and out.rstrip().endswith('ALL PASS'), 'driver on the %d models: exit %d' % (len(data['models']), rc))
    check(rc2 == rc and out2 == out, 'determinism: two runs on the models give byte-identical output')
    groups = parse(out)

    for name, model in data['models'].items():
        pg = model['pointgroup']
        ref = model['little_groups']['G']['irreps']
        g = groups.get(name)
        if g is None:
            check(False, '%s: no output of the driver' % name)
            continue
        rots = cartesian_rotations(model)
        irr = g['irreps']
        check(g['check'] is True, '%s (%s): checks of the driver' % (name, pg))

        # spgrep irreps: one-to-one by dim, fs, vector multiplicity and characters
        used = [False] * len(irr)
        unmatched = 0
        worst = 0.0
        for r in ref:
            chis = [complex(c[0], c[1]) for c in r['characters']]
            hit = None
            for k, ir in enumerate(irr):
                if used[k] or (ir['dim'], ir['fs'], ir['nvec']) != (r['dim'], r['fs'], r['vector_multiplicity']):
                    continue
                d = max(abs(a - b) for a, b in zip(ir['chi'], chis))
                if d < 1e-9:
                    hit = k
                    worst = max(worst, d)
                    break
            if hit is None:
                unmatched += 1
            else:
                used[hit] = True
        check(unmatched == 0 and len(irr) == len(ref) and all(used),
              '%s (%s): %d irreps equal to spgrep (dim, fs, nvec, characters; largest difference %.1e)'
              % (name, pg, len(ref), worst))

        # labels, bright irreps, FS of the complex pairs
        labels, bright = EXPECTED[pg]
        got = ' '.join(ir['label'] for ir in irr)
        gotb = ' '.join(ir['label'] for ir in irr if ir['nvec'] > 0)
        check(got == labels and gotb == bright, '%s (%s): labels %s; bright %s' % (name, pg, got, gotb))
        fsok = all((ir['label'][0] in '12') == (ir['fs'] == 0) and (ir['fs'] == 1) == ir['isreal'] for ir in irr)
        check(fsok, '%s (%s): FS 0 exactly for 1E/2E, real matrices for FS +1' % (name, pg))

        # the conventions, re-derived from the geometry
        conv = Conventions(rots)
        derived = [conv.label(ir['chi'], ir['dim'], ir['fs']) for ir in irr]
        check(derived == [ir['label'] for ir in irr],
              '%s (%s): every label follows from its characters (re-derived: %s)' % (name, pg, ' '.join(derived)))
        names = conv.opnames()
        bad = [(i + 1, g['ops'][i]['name'], nm) for i, nm in enumerate(names) if nm is not None and nm != g['ops'][i]['name']]
        check(not bad, '%s (%s): names of E, i, the twofold axes and the mirrors%s' % (name, pg, (' ' + str(bad)) if bad else ''))

        # partner rows of the bright irreps
        for lab, axes in CART[name].items():
            ir = next((x for x in irr if x['label'] == lab), None)
            ok = ir is not None and len(ir['cart']) == len(axes) and all(
                abs(abs(dot(row, UNIT[c])) - 1.0) < 1e-12 for row, c in zip(ir['cart'], axes))
            check(ok, '%s (%s): Cartesian rows of %s = %s' % (name, pg, lab, ', '.join(axes)))

    # self test of the driver, twice
    rc, out = run(exe, ['self'])
    rc2, out2 = run(exe, ['self'])
    if args.keep:
        (args.keep / 'self.out').write_text(out)
    npass = sum(1 for line in out.splitlines() if line.startswith('PASS '))
    check(rc == 0 and out.rstrip().endswith('ALL PASS'), 'self test of the driver: exit %d, %d PASS lines' % (rc, npass))
    check(rc2 == rc and out2 == out, 'determinism: two runs of the self test give byte-identical output')

    if args.exe2:
        exe2 = args.exe2.resolve(strict=True)
        for what, a, stdin in (('models', [], text), ('self test', ['self'], '')):
            _, o1 = run(exe, a, stdin)
            _, o2 = run(exe2, a, stdin)
            check(strip_errors(o1) == strip_errors(o2),
                  '%s: the two builds give identical output (apart from the error magnitudes)' % what)

    print('%d failure(s)' % len(failures))
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
