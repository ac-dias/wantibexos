"""utils/wtb_symmetrize.py for DFT=W on synthetic Wannier90 files (.chk, .amn, *-NP.dat, *-SOC.dat): a symmetric model of
s, p orbitals on a honeycomb layer, seen from localized functions that mix the orbitals of neighbouring atoms, with one atom
in another cell, bands outside the functions (disentanglement) and noise in H; without spin, with spinors, and
spin-polarized (a ferromagnet, and an antiferromagnet, which has half of the operations).
    python3 tests/test_sym_wannier.py            (needs numpy and spglib)"""
import json, sys, tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'utils'))
import wtb_symmetrize as ws

A = np.array([[2.5, 0, 0], [-1.25, 2.5 * np.sqrt(0.75), 0], [0, 0, 15.0]])
SITES = [('B', np.array([0, 0, 7.5])), ('N', (A[0] * 2 + A[1]) / 3 + [0, 0, 7.5])]
CELL = np.array([1, -1, 0])                                       # where Wannier90 has the functions of the second atom
MESH, NOISE = np.array([5, 5, 1]), 1e-3
RS = np.array([(i, j, 0) for i in range(-2, 3) for j in range(-2, 3)])
KPT = np.array([(i / 5, j / 5, 0) for i in range(5) for j in range(5)])
EK = np.exp(2j * np.pi * KPT @ RS.T)


def to_k(mats, n):
    return sum(np.exp(2j * np.pi * KPT @ np.array(r))[:, None, None] * m for r, m in mats.items())


def to_r(M):
    return np.tensordot(EK.conj().T, M, 1) / len(KPT)


def make(d, soc, seed='wan', rnd=3, alike=False, equal=False):
    """the run seed in d; H(k) of the localized functions without the noise. alike: one species; equal: and one H"""
    rng = np.random.default_rng(rnd)
    lm = [(0, 0), (1, 0), (1, 1), (1, -1)]
    rows = [(sp, x, l, m, s) for s in ((1, -1) if soc else (0,)) for sp, x in SITES for l, m in lm]
    n = len(rows)
    B = ws.Basis(rows, n)
    if equal:
        for at in B.atoms:
            at[0] = 'X'
    ops, group = ws.operations(A, B, 1e-3)
    assert len(ops) == (24 if equal else 12), group
    A2, _, ops = ws.idealize(A, B, ops)

    def rand(scale, hermitian=True):
        near = [r for r in RS if abs(r).max() <= 1]
        x = {tuple(int(v) for v in r): scale * (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) for r in near}
        return ws.time_reversal(ws.hermitize(x) if hermitian else x, soc, B.n)
    H0 = ws.average([ws.transform(rand0, B, op, *ws.cartesian(op, A2), A2) for rand0 in [rand(1.0)] for op in ops])
    H0 = ws.time_reversal(H0, soc, B.n)
    mix = rand(0.04, False)
    P = np.array([ws.polar(np.eye(n) + m)[0] for m in to_k(mix, n)])        # <localized function|orbital>
    exact = np.einsum('kij,kjl,kml->kim', P, to_k(H0, n), P.conj())
    noisy = exact + to_k(rand(NOISE), n)
    order = np.arange(n) if not soc else np.arange(n).reshape(2, -1).T.ravel()   # up, down alternate in the files
    ij = np.ix_(order, order)
    exact, noisy, P = (np.array([m[ij] for m in M]) for M in (exact, noisy, P))
    files = [rows[i] for i in order]
    cell = np.array([CELL * (r[0] == 'N') for r in files])
    move = np.exp(2j * np.pi * KPT @ cell.T)                      # the functions, as the projections, in the cell of Wannier90
    exact, noisy = (move[:, :, None] * m * move[:, None, :].conj() for m in (exact, noisy))
    P = move[:, :, None] * P
    nb, nk = n + 3, len(KPT)
    Q = [np.linalg.qr(rng.normal(size=(nb, nb)) + 1j * rng.normal(size=(nb, nb)))[0][:, :n] for _ in KPT]
    U = [np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0] for _ in KPT]
    amn = [q @ p * np.exp(-2j * np.pi * cell @ k) @ np.diag(rng.uniform(.6, .9, n)) for q, p, k in zip(Q, P, KPT)]
    amn = [q @ ws.polar(q.conj().T @ a)[0] * 0.8 for q, a in zip(Q, amn)]
    if alike:
        files = [('X',) + r[1:] for r in files]
    kind = 'SOC' if soc else 'NP'
    ws.write_basis(d / ('basis_set-' + kind), files, '# index species x y z l m spin')
    top = '%s\n0.0\n0.0\n' % kind + ''.join('%15.10f%15.10f%15.10f\n' % tuple(v) for v in A)
    head = ' written on\n%d\n%d\n' % (n, len(RS)) + ''.join(' '.join(['1'] * len(c)) + '\n' for c in (RS[:15], RS[15:]))
    ws.write_wannier(d / ('%s-%s.dat' % (seed, kind)), top, [(head, RS, None, to_r(noisy))])
    with open(d / (seed + '.amn'), 'w') as f:
        f.write('synthetic\n%d %d %d\n' % (nb, nk, n))
        for k, a in enumerate(amn):
            for p in range(n):
                for b in range(nb):
                    f.write('%d %d %d %.14e %.14e\n' % (b + 1, p + 1, k + 1, a[b, p].real, a[b, p].imag))
    i4 = lambda *v: np.array(v, '<i4')
    centres = np.array([r[1] + c @ A for r, c in zip(files, cell)])
    opt = np.array([q @ u.conj().T for q, u in zip(Q, U)])        # V = opt U
    with open(d / (seed + '.chk'), 'wb') as f:
        for a in (np.frombuffer(b'x' * 33, 'u1'), i4(nb), i4(0), i4(), A, A, i4(nk), i4(*MESH), KPT, i4(1), i4(n),
                  np.frombuffer(b'x' * 20, 'u1'), i4(1), np.zeros(1), np.ones((nk, nb), '<i4'), i4(*[nb] * nk),
                  opt.transpose(0, 2, 1), np.array(U).transpose(0, 2, 1), np.zeros(2), centres, np.zeros(n)):
            b = np.ascontiguousarray(a).tobytes()
            f.write(np.int32(len(b)).tobytes() + b + np.int32(len(b)).tobytes())
    return kind, exact, ops


def bands(H, k):
    return np.linalg.eigvalsh(np.tensordot(np.exp(2j * np.pi * RS @ k), H, 1))


for soc in (False, True):
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        kind, exact, ops = make(d, soc)
        tb = 'wan-%s.dat' % kind
        old = (d / tb).read_bytes()
        assert ws.is_wannier(d / tb)
        args = [str(d), '--tb', tb, '--tr']
        ws.main(args + ['--check'])
        assert not (d / 'sym').exists()
        ws.main(args)
        assert (d / tb).read_bytes() == old, 'the old file changed'
        assert sorted(p.name for p in (d / 'sym').iterdir()) == ['symmetrize_report.json', tb]
        rep = json.loads((d / 'sym' / 'symmetrize_report.json').read_text())
        assert rep['before'] > NOISE / 2 and rep['after'] < 1e-10, rep
        H, Ho = (ws.read_wannier(f)[3][0][3] for f in (d / 'sym' / tb, d / tb))
        error = abs(np.tensordot(EK, H, 1) - exact).max()
        star = max(abs(bands(H, k) - bands(H, np.linalg.inv(op['W']).T @ k)).max() for op in ops for k in KPT)
        star0 = max(abs(bands(Ho, k) - bands(Ho, np.linalg.inv(op['W']).T @ k)).max() for op in ops for k in KPT)
        if soc:
            pair, sign = np.arange(H.shape[1]) ^ 1, np.where(np.arange(H.shape[1]) % 2, -1, 1)
            tr = abs(H - sign[:, None] * sign * H[:, pair][:, :, pair].conj()).max()
        else:
            tr = abs(H.imag).max()
        print('%s: H - exact %.1e, bands at k and g.k %.1e (before %.1e), time reversal %.1e' % (kind, error, star, star0, tr))
        assert error < 10 * NOISE and star < 1e-9 < star0 and tr < 1e-10
        a = np.loadtxt(d / 'wan.amn', skiprows=2)
        a[(a[:, 1] == 1) & (a[:, 2] == 3), 3:] = 0                # one projection lost at one k point
        with open(d / 'wan.amn', 'r+') as f:
            head = [f.readline(), f.readline()]
        np.savetxt(d / 'wan.amn', a, fmt='%d %d %d %.14e %.14e', header=''.join(head).rstrip(), comments='')
        try:
            ws.main(args)
        except SystemExit as e:
            assert 'refused' in str(e), e
        else:
            raise AssertionError('not refused')
for equal in (True, False):
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        exact, parts, rows = [], [], []
        for spin, seed, rnd in ((1, 'up', 5), (-1, 'dn', 6)):
            _, e, ops = make(d, False, seed, rnd, alike=True, equal=equal)
            exact.append(e)
            top, _, _, run = ws.read_wannier(d / (seed + '-NP.dat'))
            parts += run
            rows += [r[:4] + (spin,) for r in ws.read_basis(d / 'basis_set-NP')]
        ws.write_basis(d / 'basis_set-SP', rows, '# index species x y z l m spin')
        ws.write_wannier(d / 'both-SP.dat', top.replace('NP', 'SP'), parts)
        ws.main([str(d), '--tb', 'both-SP.dat', '--seed', 'up', '--down', 'dn', '--tr'])
        rep = json.loads((d / 'sym' / 'symmetrize_report.json').read_text())
        new = ws.read_wannier(d / 'sym' / 'both-SP.dat')
        assert new[1] == 'SP' and len(new[3]) == 2
        for spin, e, (_, _, _, H) in zip(('up', 'down'), exact, new[3]):
            error = abs(np.tensordot(EK, H, 1) - e).max()
            print('SP %s %s: %d operations, H - exact %.1e' % ('FM' if equal else 'AFM', spin, rep[spin]['operations'], error))
            assert rep[spin]['operations'] == (24 if equal else 12) and rep[spin]['after'] < 1e-10, rep
            assert error < 10 * NOISE and abs(H.imag).max() < 1e-10
        try:
            ws.main([str(d), '--tb', 'both-SP.dat'])
        except SystemExit as e:
            assert '--down' in str(e), e
        else:
            raise AssertionError('SP without --down')
print('OK')
