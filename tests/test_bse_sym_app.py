#!/usr/bin/env python3
"""End-to-end DFT=S symmetry checks. Run in a scratch copy outside the repository."""
import argparse
import cmath
import itertools
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'utils'))
import wtb_symmodels as M  # noqa: E402


def write_ff(model, dest, mesh=(4, 4, 1), broken=False, missing=False, soc=False):
    """WTBFF001 for hexagonal test cells. Use the exact overlap at the bond midpoint.
    Include all tied images and the six in-plane G vectors of the first shell.
    """
    blocks, orbs = model.build(soc=soc)
    pos = model.positions(orbs) * (2 if soc else 1)
    n = len(pos)
    lat = model.lattice
    inv = M.inv3(lat)
    frac = [M.matmul([p], inv)[0] for p in pos]
    qlist = []
    for k in itertools.product(*(range(m) for m in mesh)):
        d = [i / m for i, m in zip(k, mesh)]
        candidates = []
        for g in itertools.product(range(-1, 2), repeat=2):
            q = [d[0] - g[0], d[1] - g[1], 0.]
            candidates.append((q[0]**2 + q[1]**2 + q[0]*q[1], q))
        best = min(v for v, _ in candidates)
        qlist.extend(q for v, q in candidates if v < best + 1e-9)
    nd = len(qlist)
    qlist.extend([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (1, -1, 0), (-1, 1, 0)])
    if missing:
        qlist.pop()
    with open(dest, 'wb') as f:
        f.write(struct.pack('<8s8id', b'WTBFF001', n, len(blocks), len(qlist), nd, len(qlist)-nd, *mesh, 35.))
        for row in lat + pos:
            f.write(struct.pack('<3d', *row))
        for r in blocks:
            f.write(struct.pack('<3i', *r))
        for q in qlist:
            f.write(struct.pack('<3d', *q))
        for iq, q in enumerate(qlist):
            for r, (_, s) in blocks.items():
                for j in range(n):
                    for i in range(n):
                        arg = sum(q[t]*(frac[i][t]+frac[j][t]+r[t]) for t in range(3))
                        z = s[i][j] * cmath.exp(1j*math.pi*arg)
                        if broken and iq == 1 and i == j == 0 and r == (0, 0, 0):
                            z += .4
                        f.write(struct.pack('<ff', z.real, z.imag))


# mesh, valence, conduction, usable group, order
CASES = {
    'hbn': (4, 2, 2, 'D3h', 12), 'hbn-2x2': (2, 6, 8, 'D3h', 12),
    'graphene': (4, 2, 2, 'D6h', 24), 'graphene-2x1': (4, 4, 4, 'D2h', 8),
    'triangular': (4, 1, 2, 'D6h', 24), 'square': (4, 1, 3, 'D4h', 16),
    'square-cubic': (4, 1, 3, 'D4h', 16), 'c3h': (4, 2, 1, 'C3h', 6),
    'buckled': (4, 2, 2, 'C3v', 6), 'pmmn': (4, 2, 2, 'D2h', 8),
    'rocksalt': (2, 3, 5, 'Oh', 48), 'hbn-soc': (4, 4, 4, 'D3h', 12),
    'pmmn-soc': (4, 4, 4, 'D2h', 8), 'rocksalt-soc': (2, 4, 4, 'Oh', 48)
}


def defect(kind):
    def change(model, blocks, orbs):
        if kind == 'sign':
            # A single p orbital of one atom uses the opposite sign. Block norms are preserved.
            for h, _ in blocks.values():
                for j in range(len(h)):
                    h[j][1] *= -1
                    h[1][j] *= -1
        else:
            r = min(blocks)
            blocks[r][0][0][0] += kind
            blocks[tuple(-x for x in r)][0][0][0] += kind.conjugate()
    return change


def change_file(p, kind):
    if kind == 'swap':
        f = p / 'basis_set-NP'
        rows = f.read_text().splitlines()
        for i in (2, 3):
            fields = rows[i].split()
            fields[6] = str(2-i)
            rows[i] = ' '.join(fields)
    elif kind == 'dipole':
        f = p / 'position.dat'
        rows = f.read_text().splitlines()
        for i, row in enumerate(rows[3:], 3):
            fields = row.split()
            if fields[:5] == ['0', '0', '0', '1', '1']:
                fields[5] = str(float(fields[5]) + .4)
                rows[i] = ' '.join(fields)
    else:
        f = p / 'tb.dat'
        rows = f.read_text().splitlines()
        for i, row in enumerate(rows[9:], 9):
            fields = row.split()
            if fields[:3] == ['0.0'] * 3 and fields[3] == fields[4]:
                fields[5] = str(float(fields[5]) + (.03 if int(fields[3]) <= 8 else -.03))
                rows[i] = ' '.join(fields)
    f.write_text('\n'.join(rows) + '\n')


def test_blocks(run, models, ranks, elpa):
    """Compare the blocks with the full complex solve of exactly the same averaged model."""
    worst_energy = worst_strength = worst_spectrum = 0.
    comparisons = 0

    def solve(name='hbn', *, full=False, tr=False, **kw):
        return run(name, solve=True, files=True, BSE_SYM='NONE' if full else ('ALL' if tr else 'PG'),
                   BSE_SYM_AVERAGE='T' if full else 'F', **kw)

    def rows(path):
        return [list(map(float, r.split())) for r in path.read_text().splitlines() if r.strip() and '#' not in r]

    def estimate(path, nodes=1):
        return subprocess.check_output([sys.executable, ROOT / 'utils/bse_memory_estimate.py',
                                        path.parent / 'input.dat', '--ranks', str(nodes), '--symmetry-log',
                                        path / 'log_bse_optics.dat'], text=True)

    def levels(path):
        log = (path / 'log_bse_optics.dat').read_text()
        mult = {r[1]: (int(r[2]), int(r[4])) for r in map(str.split, log.splitlines())
                if len(r) == 8 and r[0] == 'C10' and r[-1] in ('T', 'F')}
        nk, pg, grey = map(int, re.search(r'C5 mesh (\d+) irreducible k (\d+) with T (\d+)', log).groups())
        tr = 'time reversal T' in log
        if tr:
            fs = {r[1]: int(r[3]) for r in map(str.split, log.splitlines())
                  if len(r) == 8 and r[0] == 'C10' and r[-1] in ('T', 'F')}
            nr = sum(m*m for label, (_, m) in mult.items() if fs[label] == 1)
            nz = sum(m*m for label, (_, m) in mult.items() if fs[label] == 0) // 2
            assert f'ALL grey stars {grey} paired {pg-grey} ' in log
            assert f'ALL sum(n_Gamma^2) {nr+nz} real {nr} complex {nz} ' in log
            assert log.count(' conjugate of ') == sum(fs[g] == 0 and m > 0 for g, (_, m) in mult.items()) // 2
        else:
            n2 = sum(m*m for d, m in mult.values())
            assert f'PG sum(n_Gamma^2) {n2} ' in log
        mode = 'ALL' if tr else 'PG'
        pairs, total = map(int, re.search(rf'{mode} seed k pairs (\d+) of (\d+)', log).groups())
        assert 0 < pairs <= total == nk * (grey if tr else pg)
        added = set(re.findall(r'^C9 BRIGHT adds (\S+) ', log, re.M))
        dark = {r[1] for r in map(str.split, log.splitlines())
                if len(r) == 8 and r[0] == 'C10' and r[-2] == 'F'} - added
        weights = {g: float(w) for g, w in re.findall(r'^C9 weight (\S+) +(\S+)$', log, re.M)}
        assert weights.keys() == mult.keys(), path
        strength = dict.fromkeys(mult, 0.)
        seen = dict.fromkeys(mult, 0)
        states = rows(path / 'bse_oscf.dat')
        start = 0
        data = []
        for line in (path / 'bse_irreps.dat').read_text().splitlines()[1:]:
            first, e, label, dim, *f = line.split()
            d = int(dim)
            assert int(first) == start+1 and d == mult[label][0] and len(f) == 3, (path, line)
            if label in dark:
                assert max(map(float, f)) < 1.e-6, (path, line)
            seen[label] += 1
            strength[label] += sum(map(float, f))
            group = states[start:start+d]
            assert group and all(abs(r[0]-float(e)) < 5.e-6 for r in group), (path, line)
            if len(group) == d:
                for i, v in enumerate(f, 1):
                    assert math.isclose(float(v), sum(r[i] for r in group), rel_tol=2.e-6, abs_tol=3.e-6), line
            data.append((start, d, label))
            start += d
        dim = sum(d*m for d, m in mult.values())
        assert start >= len(states)
        if len(states) == dim:
            assert start == dim and all(seen[g] == m for g, (_, m) in mult.items()), path
            # Each irrep's excitons span its subspace, so their summed
            # strengths are the C9 projection of the dipoles on it.
            total = sum(strength.values())
            selected = {r[1] for r in map(str.split, log.splitlines())
                        if len(r) == 8 and r[0] == 'C10' and r[-1] == 'T'}
            if total > 0 and selected == set(mult):
                for g in mult:
                    assert abs(strength[g]/total - weights[g]) < 1.e-3, (path, g, strength[g]/total, weights[g])
        return data

    def compare(path, ref, *, per_level=True, spectra=False):
        nonlocal comparisons, worst_energy, worst_strength, worst_spectrum
        groups = levels(path)
        comparisons += 1
        for file in ('bse_oscf.dat', 'bse_oscf-pol.dat'):
            a, b = rows(path / file), rows(ref / file)
            assert 0 < len(a) <= len(b)
            delta = max(abs(x[0]-y[0]) for x, y in zip(a, b))
            assert delta < 2.e-4, (path, file, delta)
            worst_energy = max(worst_energy, delta)
            # Group by the reported representation dimension, never by an energy gap.
            # Distinct irreps can coincide exactly (e.g. conjugate C3h partners).
            # A full solve can mix these, so compare the total tensor and the
            # broadened spectrum in those cases, and the separate PG labels above.
            spans = [(i, d) for i, d, _ in groups if i+d <= len(a)] if per_level else [(0, len(a))]
            if not spans:
                continue  # the requested cut falls inside the very first multiplet
            def sums(table):
                return [sum(r[j] for r in table[i:i+d]) for i, d in spans for j in range(1, len(table[0]))]
            u, v = sums(a), sums(b)
            err = max(abs(x-y) for x, y in zip(u, v)) / max(1., max(map(abs, v)))
            assert err < 3.e-3, (path, file, err)
            worst_strength = max(worst_strength, err)
        if spectra:
            files = list(ref.glob('bse_diel*.dat'))
            assert len(files) == 11, ref
            for f in files:
                a, b = rows(path / f.name), rows(f)
                assert len(a) == len(b) == 51
                err = max(abs(x-y) for r, s in zip(a, b) for x, y in zip(r, s))
                err /= max(1., max(abs(x) for r in b for x in r[1:]))
                assert err < 1.e-3, (path, f.name, err)
                worst_spectrum = max(worst_spectrum, err)

    def compare_by_label(a, b):
        # A full-space eigenvector may mix distinct symmetry types when the
        # splitting is of the order of the single-precision eigensolver error.
        # Match the nth copy of each irrep across two independent drivers.
        def labeled(path):
            levels(path)
            data = {}
            for r in (path / 'bse_irreps.dat').read_text().splitlines()[1:]:
                _, energy, label, _, *strength = r.split()
                data.setdefault(label, []).append((float(energy), list(map(float, strength))))
            return data

        left, right = labeled(a), labeled(b)
        assert left.keys() == right.keys()
        for label, entries in left.items():
            assert len(entries) == len(right[label])
            scale = max(1., max(max(f) for _, f in entries))
            for (x, u), (y, v) in zip(entries, right[label]):
                assert abs(x-y) < 2.e-4, (a, label, x, y)
                assert max(abs(p-q) for p, q in zip(u, v)) < 2.e-3*scale, (a, label, x, u, v)

    def density(folder, size):
        columns = []
        for i in (1, 2):
            psi = rows(folder / f'exc_wf_{i}.dat')
            assert len(psi) == size and abs(sum(x[-2]**2+x[-1]**2 for x in psi)-1.) < 1.e-3
            columns.append([x[-1] for x in rows(folder / f'exc_den_{i}.dat')])
        return list(map(sum, zip(*columns)))

    spec = dict(IPA='T', SPEC='T', ENSPECI=.1, ENSPECF=19., NESPEC=51)
    wf = dict(BSE_WF='T', EXC_WF_I=1, EXC_WF_F=2, TMCOEF='T')
    ref = solve(full=True, **wf, **spec)
    for algo in ('cheev', 'cheevd', 'cheevr', 'cheevx'):
        for tr in (False, True):
            opts = dict(tr=tr, BSE_ALGO=f'"{algo}"')
            path = solve(NTHREADS=2, **opts, **wf, **spec)
            compare(path, ref, spectra=True)
            assert levels(path)[0] == (0, 2, 'Ep')
            log = (path / 'log_bse_optics.dat').read_text()
            mem = estimate(path)
            assert 'Largest predicted block: 11' in mem and f'Largest single-block {algo} workspace' in mem
            assert 'Seed partner columns on rank zero:' in mem and 'Projection work per OpenMP thread' in mem
            if tr:
                compare_by_label(path, pg)
                assert '343 real and 0 complex entries' in mem and 'IPA diagonalizations: 4 of 16' in mem
                assert f'ALL Ep ssy{algo[3:]} size 11' in log and 'ALL seed k pairs 46 of 64' in log
                assert 'ALL fast seed rows 4 columns 16' in log
            else:
                pg = path
                assert 'IPA diagonalizations: 5 of 16' in mem
                assert 'PG fast seed rows 5 columns 16' in log and 'PG seed k pairs 58 of 80' in log
            for file in ('tm_coef.dat', 'tm_coef-pol.dat'):
                assert len((path / file).read_text().splitlines()) == 68
            for file in ('ipa_oscf.dat', 'ipa_oscf-pol.dat'):
                a, b = rows(path / file), rows(ref / file)
                assert len(a) == len(b) == 64
                assert max(abs(x[0]-y[0]) for x, y in zip(a, b)) < 2.e-4
                assert max(abs(sum(x)-sum(y)) for x, y in zip(zip(*a), zip(*b))) < 1.e-3
            assert max(abs(x-y) for x, y in zip(density(path, 64), density(ref, 64))) < 1.e-3
            bright = solve(BSE_SYM_IRREPS='BRIGHT', **opts, **spec)
            compare(bright, ref, spectra=True)
            assert 'vectors F' in (bright / 'log_bse_optics.dat').read_text()
            partial = solve(BSE_NSTATES=5, BSE_SYM_IRREPS='BRIGHT', **opts)
            compare(partial, ref)
            assert levels(partial)[-1] == (4, 2, 'Ep')
    alias = solve(BSE_REAL='T')
    compare(alias, ref)
    assert '343 real and 0 complex entries' in estimate(alias)
    assert 'ALL merged' in (alias / 'log_bse_optics.dat').read_text()
    for kw in (dict(BSE_SYM_IRREPS='"Ep,A2pp"'), dict(variant='shift'), dict(variant='permute'),
               dict(BSE_NSTATES=1), dict(BSE_NSTATES=100)):
        compare(solve(**kw), ref)
        compare(solve(tr=True, **kw), ref)
    for ff in ('direct', 'exchange'):
        baseline = solve(ff=ff, full=True)
        compare(solve(ff=ff, NTHREADS=2), baseline)
        compare(solve(ff=ff, tr=True, NTHREADS=2), baseline)
    for name in CASES:
        if name == 'hbn':
            continue
        separate = name in ('hbn-2x2', 'graphene', 'triangular', 'square', 'square-cubic', 'buckled')
        opts = {} if separate else dict(spec)
        if name == 'hbn-soc':
            opts.update(wf)
        pg = solve(name, NTHREADS=2, **opts)
        baseline = solve(name, full=True, **opts)
        compare(pg, baseline, per_level=separate, spectra=not separate)
        combined = solve(name, tr=True, NTHREADS=2, **opts)
        compare(combined, baseline, per_level=separate, spectra=not separate)
        if name.endswith('-soc'):
            assert 'C8 Kramers gauge at ' in (combined / 'log_bse_optics.dat').read_text()
        if name == 'hbn-soc':
            assert levels(combined)[0] == (0, 2, 'Ep')
            assert ' sh even 128 odd 128' in (combined / 'log_bse_optics.dat').read_text()
            assert max(abs(x-y) for x, y in zip(density(combined, 256), density(baseline, 256))) < 1.e-3
        if name == 'c3h':
            compare_by_label(combined, pg)
            assert '688 B (50 real and 61 complex entries)' in estimate(combined)
            for algo in ('cheevd', 'cheevr', 'cheevx'):
                other = solve(name, tr=True, BSE_ALGO=f'"{algo}"', **spec)
                compare(other, baseline, per_level=False, spectra=True)
                compare_by_label(other, pg)
                assert f'ALL 1Ep {algo} size ' in (other / 'log_bse_optics.dat').read_text()
            # Select only the conjugate of the matrix that is actually solved.
            peer = solve(name, tr=True, BSE_SYM_IRREPS='"2Ep"', BSE_ALGO='"cheevr"')
            expected = rows(combined / 'bse_oscf.dat')
            selected = rows(peer / 'bse_oscf.dat')
            assert max(x[1] for x in selected) > .01
            for i, _, label in levels(peer):
                target = expected[i][1:] if label == '2Ep' else [0.] * (len(expected[i])-1)
                assert max(abs(u-v) for u, v in zip(target, selected[i][1:])) < 1.e-4
            reduced = solve(name, tr=True, BSE_NSTATES=4, BSE_ALGO='"cheevx"', **wf)
            compare(reduced, baseline, per_level=False)
            # Time reversal exchanges circular polarizations and sends
            # the density of each state to its partner at the opposite k.
            pol = rows(combined / 'bse_oscf-pol.dat')
            indices = levels(combined)
            for i, _, label in indices:
                if label == '1Ep':
                    assert indices[i+1][2] == '2Ep' and pol[i][0] == pol[i+1][0]
                    assert max(abs(x-y) for x, y in zip(pol[i][-2:], pol[i+1][-1:-3:-1])) < 2.e-5
            assert levels(reduced)[:2] == [(0, 1, '1Epp'), (1, 1, '2Epp')]
            a, b = (rows(reduced / f'exc_den_{j}.dat') for j in (1, 2))
            assert len(a) == len(b) == 16 and abs(sum(x[-1] for x in a)-1) < 1.e-3
            for x, y in itertools.product(range(4), repeat=2):
                assert abs(a[4*x+y][-1]-b[4*(-x % 4)+(-y % 4)][-1]) < 2.e-4

        if name == 'graphene-2x1':
            compare_by_label(pg, solve(name, BSE_ALGO='"cheevr"', BSE_SYM_IRREPS='BRIGHT'))
    for opts in (dict(BSE_SYM_GROUP='"1"'), dict(SHIFT_1=.13), dict(NGX=1, NGY=1)):
        baseline = solve(full=True, **opts)
        pg = solve(**opts)
        compare(pg, baseline, per_level=False)
        if 'SHIFT_1' in opts:
            assert 'Predicted complex PG block matrices' in estimate(pg)
        else:
            compare(solve(tr=True, **opts), baseline, per_level=False)
    for name, opts, warning in [('hbn-soc', dict(variant='zeeman'), 'C4T failed'),
                                ('hbn', dict(ff='broken', BSE_SYM_GROUP='"1"'), 'C7T failed')]:
        fallback = solve(name, tr=True, **opts)
        report = (fallback / 'log_bse_optics.dat').read_text()
        assert warning in report and 'PG merged' in report
        mem = estimate(fallback)
        assert 'Using the complex PG estimate' in mem and 'Predicted ALL block matrices' not in mem
        if warning == 'C7T failed':
            assert 'IPA diagonalizations: 10 of 16' in mem
        compare(fallback, solve(name, full=True, **opts), per_level=False)
    solve(tr=True, ff='broken', BSE_SYM_GROUP='"1"', BSE_SYM_STRICT='T', reject='C7T:')
    solve(tr=True, SHIFT_1=.13, reject='C5:')
    shifted = dict(SHIFT_1=.125, SHIFT_2=.125, **spec)
    compare(solve('hbn-soc', tr=True, **shifted), solve('hbn-soc', full=True, **shifted),
            per_level=False, spectra=True)
    for folder in models:
        species = {r.split()[1] for r in (folder / 'basis_set-NP').read_text().splitlines()[1:] if r.strip()}
        name, mesh = ('graphene', 10) if len(species) == 1 else ('hbn', 18)
        opts = dict(model=folder, NGX=mesh, NGY=mesh, NTHREADS=2)
        baseline = solve(name, full=True, **opts)
        compare(solve(name, **opts), baseline)
        compare(solve(name, tr=True, **opts), baseline)
    plain = solve(DTDIAG='F', CPOL='F')
    assert all(row[4:] == [0., 0., 0.] for row in rows(plain / 'bse_oscf.dat'))
    assert not rows(plain / 'bse_oscf-pol.dat')
    dark = solve(BSE_SYM_IRREPS='"A1p"', BSE_WF='T', EXC_WF_I=3, EXC_WF_F=3)
    assert (dark / 'exc_wf_3.dat').exists() and not (dark / 'exc_wf_1.dat').exists()
    assert all(max(map(abs, row[1:])) < 1.e-5 for row in rows(dark / 'bse_oscf.dat'))
    if ranks > 1:
        def grid(path, expected):
            log = (path / 'log_bse_optics.dat').read_text()
            line = next(row for row in log.splitlines() if row.startswith('MPI block grid '))
            assert f'tile 64 distributed {expected} ' in line, (path, line)
            assert line in estimate(path, ranks), (path, line)
            if expected:
                total, high = map(int, re.search(r'MPI seed k pairs across ranks (\d+) max per rank (\d+)', log).groups())
                distinct = int(re.search(r'(?:PG|ALL) seed k pairs (\d+) of ', log)[1])
                # Each star pair is projected by exactly one rank.
                assert total == distinct and total > high > 0, (path, total, high, distinct)
                assert re.search(r'MPI star pairs \d+ exchange rounds 1 ', log), path
            return log

        # Even the largest block has just eleven copies. Every matrix must
        # take the rank-zero path on this grid, including ELPA requests.
        assert 'rank 0 (empty grid tile)' in grid(alias, 0)
        if elpa:
            tiny = solve(tr=True, BSE_ALGO='"elpa"', BSE_NSTATES=5)
            compare(tiny, ref)
            assert 'ssyevr' in grid(tiny, 0)
        if ranks in (2, 4):
            # Orders 43, 52 and 88, 105 exercise both decisions on the
            # same grid. The first Ep doublet needs distributed columns.
            mesh = dict(NGX=12, NGY=12, NTHREADS=2)
            reference = solve(full=True, **mesh, **wf, **spec)
            for tr in (False, True):
                for algo in (['cheev', 'elpa1', 'elpa2'] if elpa else ['cheev']):
                    opts = dict(mesh, tr=tr, BSE_ALGO=f'"{algo}"', BSE_SYM_IRREPS='BRIGHT')
                    path = solve(**opts, **wf, **spec)
                    compare(path, reference, per_level=False, spectra=True)
                    assert max(abs(x-y) for x, y in zip(density(path, 576), density(reference, 576))) < 1.e-3
                    log = grid(path, 2)
                    if not tr and algo == 'cheev':
                        pg_reference = path
                    else:
                        compare_by_label(path, pg_reference)
                    driver = ('pssyev' if tr else 'pcheev') if algo == 'cheev' else (algo if tr else 'elpa1')
                    assert f'Ep {driver} size 105 retained 105 vectors T' in log
                    assert f'Epp {driver} size 88 retained 88 vectors F' in log
                    assert 'rank 0 (empty grid tile)' in log
                    assert log.count('MPI ELPA verified') == (2 if algo.startswith('elpa') else 0)
                    partial = solve(**opts, **wf, BSE_NSTATES=15)
                    compare(partial, reference)
                    assert f'Ep {driver} size 105 retained 8 vectors T' in grid(partial, 2)
            # Mixed real and conjugate complex blocks, all distributed.
            mesh = dict(NGX=16, NGY=16, NTHREADS=2)
            reference = solve('c3h', full=True, **mesh, **spec)
            for algo in (['cheev', 'elpa2'] if elpa else ['cheev']):
                opts = dict(mesh, tr=True, BSE_ALGO=f'"{algo}"')
                path = solve('c3h', **opts, **wf, **spec)
                compare(path, reference, per_level=False, spectra=True)
                log = grid(path, 4)
                assert '2Ep conjugate of 1Ep' in log
                if algo == 'elpa2':
                    compare_by_label(path, c3h_reference)
                    assert '1Ep elpa1' in log and 'Ap elpa2' in log and log.count('MPI ELPA verified') == 4
                else:
                    c3h_reference = path
                    assert '1Ep pcheev' in log and 'Ap pssyev' in log
                # Time reversal maps the density at k to the density at -k.
                a, b = (rows(path / f'exc_den_{j}.dat') for j in (1, 2))
                assert len(a) == len(b) == 256 and abs(sum(x[-1] for x in a)-1) < 1.e-3
                for x, y in itertools.product(range(16), repeat=2):
                    assert abs(a[16*x+y][-1]-b[16*(-x % 16)+(-y % 16)][-1]) < 2.e-4
                partial = solve('c3h', **opts, BSE_NSTATES=8, BSE_SYM_IRREPS='BRIGHT')
                compare(partial, reference, per_level=False)
                assert 'retained 8 vectors F' in grid(partial, 4)
            # The identity subgroup makes one distributed block. These cases
            # cannot pass if the workers lack exchange vectors or folded images.
            for name, kw, tr in [('hbn', dict(ff='direct', NBANDSV=4, NBANDSC=4), False),
                                 ('hbn', dict(ff='exchange', NBANDSV=4, NBANDSC=4), True),
                                 ('hbn-2x2', {}, False), ('hbn-soc', {}, True)]:
                opts = dict(kw, BSE_SYM_GROUP='"1"', NTHREADS=2)
                reference = solve(name, full=True, **opts)
                path = solve(name, tr=tr, **opts)
                compare(path, reference, per_level=False)
                grid(path, 1)
    solve(BSE_ALGO='"unknown"', reject='PG requires BSE_ALGO')
    if ranks == 1:
        solve(BSE_ALGO='"elpa1"', reject='requires an MPI')
    solve(BSE_NSTATES=1, reject='EXC_WF_F', **wf)
    solve(BSE_SYM_IRREPS='BRIGHT', BSE_WF='T', EXC_WF_I=3, EXC_WF_F=3, reject='excluded irrep')
    solve(ff='broken', reject='C7:')
    # Position data that breaks operations leaves a smaller group. BRIGHT
    # still runs and keeps the strength of the full solve of that model.
    # H keeps D3h, so E' pairs split into exactly degenerate Cs irreps that
    # a full solve mixes: compare the total tensor and the spectra.
    reference = solve(variant='dipole', full=True, **spec)
    path = solve(variant='dipole', BSE_SYM_IRREPS='BRIGHT', **spec)
    log = (path / 'log_bse_optics.dat').read_text()
    assert 'C9 warning' in log and 'Usable group Cs order 2 ' in log
    compare(path, reference, per_level=False, spectra=True)
    print(f'PG and ALL ({comparisons} comparisons) max energy {worst_energy:.3g} eV, '
          f'scaled strengths {worst_strength:.3g}, dielectric {worst_spectrum:.3g}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--utility', type=Path)
    parser.add_argument('--other-utility', type=Path, help='compare spglib and built-in operation maps')
    parser.add_argument('--ipa-driver', type=Path, help='compare with direct IPA on every rank')
    parser.add_argument('--model', type=Path, action='append', default=[], help='optional raw SIESTA model directory')
    parser.add_argument('--mpiexec', type=Path)
    parser.add_argument('--ranks', type=int, default=2)
    parser.add_argument('--elpa', action='store_true', help='also exercise ELPA on distributed symmetry blocks')
    args = parser.parse_args()
    if args.elpa and (not args.mpiexec or args.ranks not in (2, 4)):
        parser.error('--elpa needs --mpiexec and --ranks 2 or 4')
    exe = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-sym-app-'))
    count = 0
    errors = []
    ipa = args.ipa_driver.resolve(strict=True) if args.ipa_driver else None

    def run(name='hbn', *, model=None, variant=None, ff=None, reject=None, utility=None, solve=False,
            files=False, **overrides):
        nonlocal count
        count += 1
        work = root / f'{count:03d}-{name}'
        (work / 'out').mkdir(parents=True)
        soc = name.endswith('-soc')
        mesh, nv, nc, group, order = CASES[name]
        is3 = name.startswith('rocksalt')
        options = dict(DFT='S', BASIS_SET='"basis_set-soc"' if soc else '"basis_set-NP"', PARAMS_FILE='"tb.dat"', PARAMS_FORMAT='text', OUTPUT='"./out/"',
                       CALC_DATA='"./out/"', NTHREADS=1, NGX=mesh, NGY=mesh, NGZ=mesh if is3 else 1,
                       NBANDSV=nv, NBANDSC=nc, SIGMA=0., CSHIFT=.03, FERMI_SHIFT=0., IPA='F',
                       OPT_BZ='F', BSE='T', BSE_ALGO='"cheev"', DTDIAG='T', CPOL='T', RNMD='F',
                       SPEC='F', ENSPECI=1., ENSPECF=4., NESPEC=9, TEMP=0, EDIEL=3.5,
                       SYSDIM='3D' if is3 else '2D', COULOMB_POT='V3D' if is3 else 'V2DTAVG',
                       BSE_CENTER_FILE='"position.dat"', BSE_SYM='NONE' if solve else 'ALL',
                       BSE_SYM_CHECK='F' if solve else 'FULL')
        if name == 'hbn-2x2':
            options['BSE_QFOLD'] = 2
        if model:
            for file in ['tb-NP.bin', 'tb-NP_r.dat', 'basis_set-NP']:
                shutil.copyfile(model / file, work / file)
            options.update(PARAMS_FORMAT='binary', PARAMS_FILE='"tb-NP.bin"', BSE_CENTER_FILE='"tb-NP_r.dat"', NOCPF=4)
        else:
            fixture = M.MODELS[name.removesuffix('-soc')](soc=soc)
            if variant == 'shift':
                fixture.atoms = [(sp, [x + dx for x, dx in zip(pos, (-2.12857, .7521, -1.204))])
                                 for sp, pos in fixture.atoms]
            if variant == 'permute':
                fixture.atoms.reverse()
            change = defect(variant) if isinstance(variant, (float, complex)) or variant == 'sign' else None
            info = M.write_model(fixture, work, soc=soc, perturb=change, basis_lm=variant != 'nolabel',
                                 scissor=.25 if variant == 'scissor' else 0.)
            options['NOCPF'] = info['nocpf']
            if variant in ('swap', 'dipole', 'zeeman'):
                change_file(work, variant)
            if ff:
                write_ff(fixture, work / 'ff.bin', broken=ff == 'broken', missing=ff == 'missing')
                options.update(BSE_FF='T', BSE_FF_FILE='"ff.bin"')
                if ff in ('exchange', 'missing'):
                    options.update(BSE_FF_EXCHANGE='T', BSE_FF_ECUT=3.80998212*(4*math.pi/(math.sqrt(3)*2.5))**2)
        options.update(overrides)
        inp = ''.join(f'{k}= {v}\n' for k, v in options.items())
        (work / 'input.dat').write_text(inp)
        cmd = [utility.resolve(strict=True) if utility else exe]
        if args.mpiexec and not utility:
            cmd = [args.mpiexec.resolve(strict=True), '-n', str(args.ranks), *cmd]
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS=str(options['NTHREADS']))
        proc = subprocess.run(cmd, cwd=work, input=inp, text=True, capture_output=True, timeout=180, env=env)
        text = proc.stdout
        (work / 'run.log').write_text(text+proc.stderr)
        out = work / 'out'
        spec = out / 'bse_oscf.dat'
        if not solve:
            assert not spec.exists() and not (out / 'ipa_oscf.dat').exists(), work
        if reject:
            assert proc.returncode != 0 and reject in text, (work, reject, text[-450:], proc.stderr[-250:])
        else:
            assert proc.returncode == 0, (work, text[-450:], proc.stderr[-300:])
            if solve:
                e = [float(row.split()[0]) for row in spec.read_text().splitlines() if row.strip() and '#' not in row]
                dim = math.prod(options[key] for key in ('NGX', 'NGY', 'NGZ', 'NBANDSV', 'NBANDSC'))
                assert len(e) == min(options.get('BSE_NSTATES') or dim, dim) and all(map(math.isfinite, e)), work
                return out if files else e
            assert 'BSE_SYM check completed' in text, (work, text[-350:], proc.stderr[-180:])
            nk, pg, grey = map(int, re.search(r'C5 mesh (\d+) irreducible k (\d+) with T (\d+)', text).groups())
            tr = (options['BSE_SYM'] == 'ALL' or options.get('BSE_REAL') == 'T') and 'C4T failed' not in text
            stats = re.search(r'IPA eigsys (\d+) of (\d+) k points, spatial images (\d+) '
                              r'time-reversed images (\d+) ranks (\d+)', text)
            assert stats, (work, text[-400:])
            nrep, total, spatial, reversed_k, ranks = map(int, stats.groups())
            assert nrep == (grey if tr else pg) and nrep + spatial + reversed_k == total == nk, work
            assert (reversed_k > 0) == (tr and grey < pg), work
            assert ranks == (args.ranks if args.mpiexec and not utility else 1), work
            if utility:
                assert 'C7 ' not in text and 'C9 ' not in text and 'C1 map' in text
            else:
                report = (out / 'log_bse_optics.dat').read_text()
                assert 'C10 classes' in report and 'C8 max sewing' in report and 'C9 optical' in report
                assert ('C7 FULL' if options['BSE_SYM_CHECK'] == 'FULL' else 'C7 sampled') in report
                if ipa:
                    ref = subprocess.run([*cmd[:-1], ipa], cwd=work, input=inp, text=True, capture_output=True,
                                         timeout=180, env=env)
                    (work / 'ipa.log').write_text(ref.stdout + ref.stderr)
                    passed = f'sym_ipa: PASS on {ranks} ranks, eigsys {nrep} of {nk}'
                    assert ref.returncode == 0 and passed in ref.stdout, (work, ref.stdout[-450:], ref.stderr[-250:])
                    values = re.search(r'IPA reference errors .+?\) (.+)', ref.stdout)[1].split()
                    assert len(values) == 5
                    errors.append(list(map(float, values)))
        return text

    def group_order(text):
        return int(re.search(r'Usable group \S+ order (\d+)', text)[1])

    def compare_spectra(a, b):
        assert len(a) == len(b) and max(abs(x-y) for x, y in zip(a, b)) < 1.e-4

    def summary(text):
        return [row for row in text.splitlines() if row.startswith(('C5 mesh', 'Usable group', 'C10 '))]

    for name, (mesh, nv, nc, group, order) in CASES.items():
        text = run(name)
        assert f'Usable group {group} order {order} ' in text and 'C9 warning' not in text, name
        assert 'C7T time reversal' in text and 'falling back' not in text
        if name.endswith('-soc'):
            assert 'C8 Kramers gauge at ' in text
        dim = mesh**(3 if name.startswith('rocksalt') else 2)*nv*nc
        assert f'sum(d*n) = N = {dim} ' in text, name
        if name == 'hbn':
            base = text
        if name == 'hbn-2x2':
            assert 'pure translations 4' in text
        if name == 'graphene-2x1':
            assert 'pure translations 2' in text
        print(name, group, next(row for row in text.splitlines() if 'C7 FULL' in row))
    for folder in args.model:
        species = {line.split()[1] for line in (folder / 'basis_set-NP').read_text().splitlines()[1:] if line.strip()}
        name = 'graphene' if len(species) == 1 else 'hbn'
        mesh = 10 if name == 'graphene' else 18
        text = run(name, model=folder)
        assert group_order(text) == CASES[name][-1] and 'C9 warning' not in text
        print(folder, next(row for row in text.splitlines() if 'C4 average' in row))
        text = run(name, model=folder, NGX=mesh, NGY=mesh, BSE_SYM_CHECK='T')
        blocks = {r[1]: int(r[4]) for r in map(str.split, text.splitlines())
                  if len(r) == 8 and r[0] == 'C10' and r[-1] in ('T', 'F')}
        if name == 'hbn':
            assert 'irreducible k 64 with T 37' in text
            assert blocks == dict(A1p=107, A2p=107, Ep=217, A1pp=108, A2pp=108, Epp=216), blocks
        else:
            assert 'irreducible k 14 with T 14' in text and blocks['E1u'] == 37, blocks
        assert 'C9 warning' not in text
        print(folder, mesh, 'x', mesh, 'blocks', blocks)
        if name == 'hbn':
            assert 'IPA eigsys 64 of 324 ' in run(name, model=folder, NGX=mesh, NGY=mesh, BSE_SYM='PG',
                                                 BSE_SYM_CHECK='T', NTHREADS=2)

    case = root / '001-hbn'
    mem = subprocess.check_output([sys.executable, ROOT / 'utils/bse_memory_estimate.py', case / 'input.dat',
                                   '--symmetry-log', case / 'out/log_bse_optics.dat'], text=True)
    assert 'Largest predicted block' in mem and 'Full-matrix check cache' in mem
    assert 'IPA diagonalizations: 4 of 16' in mem and 'Full-mesh IPA band vectors per rank' in mem
    assert 'IPA eigsys 16 of 16 ' in run(BSE_SYM='PG', BSE_SYM_GROUP='"1"')
    assert 'IPA eigsys 1 of 1 ' in run(NGX=1, NGY=1, NTHREADS=2)
    assert 'IPA eigsys 10 of 16 ' in run('hbn-soc', BSE_SYM_GROUP='"1"', NTHREADS=2)
    assert 'with T 0 ' in run(SHIFT_1=.13, BSE_SYM='PG')
    shifted = run(variant='scissor', NTHREADS=2)

    def gap(text):
        return float(re.search(r'IPA direct gap \(eV\)\s+(\S+)', text)[1])

    assert abs(gap(run(NOCPF=0)) - gap(base)) < 1.e-5
    assert abs(gap(shifted) - gap(base) - .25) < 1.e-5
    assert 'C9 warning' not in run(BSE_CENTER_FILE='""')
    assert 'exchange G count 0' in run(ff='direct')
    assert 'exchange G count 6' in run(ff='exchange')
    assert 'C6 incomplete exchange star' in run(ff='missing')
    run(ff='broken', reject='C7:')
    assert 'C7T failed' in run(ff='broken', BSE_SYM_GROUP='"1"')
    assert 'C7 sampled' in run(BSE_SYM_CHECK='T')
    run(NGX=25, NGY=25, reject='FULL requires')
    run(BSE_SYM_CHECK='invalid', reject='BSE_SYM_CHECK')
    run(BSE_SYM_TOL=0, reject='BSE_SYM_TOL')
    assert 'C7T time reversal' in run(BSE_SYM='PG', BSE_REAL='T')
    assert 'C7T time reversal' not in run(BSE_SYM='PG')
    assert 'safe NV' in run(NBANDSV=1, reject='C8:')
    assert 'safe NC' in run(NBANDSC=1, reject='C8:')
    run('graphene', NGX=6, NGY=6, reject='C8:')
    run('hbn-2x2', NBANDSV=8, reject='C8:')
    run(variant='nolabel', reject='BASIS_SET=')
    assert 'C9 warning' in run(variant='dipole', BSE_SYM_IRREPS='BRIGHT')
    assert 'C9 warning' in run(variant='dipole')
    text = run()
    outside = float(re.search(r'C9 dipole weight outside the vector irreps +(\S+) +closure +(\S+)', text)[1])
    assert outside < 1.e-6 and 'C9 weight Ep ' in text
    for name, variant in [('hbn', 'swap'), ('rocksalt', 'sign'), ('hbn', .02)]:
        assert group_order(run(name, variant=variant)) < CASES[name][-1]
    text = run(variant=.002)
    assert group_order(text) == 12 and float(re.search(r'C4 average change H S r\s+(\S+)', text)[1]) > .001
    run(variant=.002, BSE_SYM_STRICT='T', reject='STRICT')
    text = run(variant=.002, BSE_SYM_HTOL=.001)
    assert group_order(text) < 12 and 'python3 wtb_symmetrize.py' in text
    assert 'wtb_symmetrize.py' not in run()
    assert 'C4T failed' in run(variant=.02j)
    assert 'C4T failed' not in run(variant=.002j)
    assert 'C4T failed' in run('hbn-soc', variant='zeeman')
    assert group_order(run(SHIFT_1=.125)) < 12
    assert group_order(run(NGY=5)) < 12
    run(SHIFT_1=.13, reject='C5:')
    assert group_order(run(TPV_CELLAVG='T')) < 12
    for potential in ('V2DTAVG', 'V1DT'):
        assert group_order(run('rocksalt', COULOMB_POT=potential)) == 16
    # EDIEL precedes COULOMB_POT in this input. The cubic group must respect
    # the tensor as well as the lattice, including in the reduced solve.
    for eps, order in [(3.5, 48), ('3.5, 3.5, 6', 16), ('2 3.5 6', 8)]:
        assert group_order(run('rocksalt', COULOMB_POT='V3DANISO', EDIEL=eps)) == order
    for eps in ['2 3', '1 2 3 4', '0 2 3', '1 -2 3', '1 2 NaN', 'Inf']:
        run('rocksalt', COULOMB_POT='V3DANISO', EDIEL=eps, reject='V3DANISO requires EDIEL')
    compare_spectra(run('rocksalt', solve=True, COULOMB_POT='V3DLAVG'),
                    run('rocksalt', solve=True, COULOMB_POT='V3DANISO', EDIEL='3.5 3.5 3.5'))
    aniso = dict(solve=True, COULOMB_POT='V3DANISO', EDIEL='2 3.5 6', NTHREADS=2)
    compare_spectra(run('rocksalt', **aniso), run('rocksalt', BSE_SYM='ALL', **aniso))
    assert group_order(run(BSE_SYM_GROUP='"1-12"')) == 12
    assert group_order(run(BSE_SYM_GROUP='"1, 7"')) == 2
    run(BSE_SYM_GROUP='"1,5"', reject='not closed')
    run(BSE_SYM_IRREPS='"Ep,A2pp"')
    run(BSE_SYM_IRREPS='BAD', reject='unknown irrep')
    assert 'C9 warning' not in run(BSE_SYM_IRREPS='BRIGHT')
    ops = '"' + ','.join(str(i) for i in range(1,49)) + '"'
    assert group_order(run('rocksalt', BSE_SYM_GROUP=ops)) == 48
    run(BSE_SYM_CHECK='F', BSE_ALGO='"unknown"', reject='ALL requires BSE_ALGO')
    for key, val in dict(DFT='W', TEMP=1, BSE_BND='T', BSE_HAM_SAVE='T', BSE_HAM_READ='T',
                         BSE_EPH_FILE='"absent"', SPIN_EXC=1, TPV_LAYERS=2).items():
        run(**{key: val}, PARAMS_FILE='"missing.dat"', reject=key)
    avg = run(solve=True, BSE_SYM_AVERAGE='T')
    compare_spectra(avg, run(solve=True))
    compare_spectra(run(solve=True, BSE_REAL='T'), run(solve=True, BSE_SYM='TR'))
    compare_spectra(avg, run(solve=True, BSE_SYM='TR', BSE_SYM_AVERAGE='T'))
    for variant in ('shift', 'permute'):
        assert summary(run(variant=variant)) == summary(base)
        compare_spectra(avg, run(variant=variant, solve=True, BSE_SYM_AVERAGE='T'))
    test_blocks(run, args.model, args.ranks if args.mpiexec else 1, args.elpa)
    if args.utility:
        for name in ('hbn', 'graphene-2x1', 'pmmn', 'hbn-2x2'):
            first = run(name, utility=args.utility, variant='shift')
            if name == 'hbn':
                assert summary(first) == summary(base)
            if args.other_utility:
                other = run(name, utility=args.other_utility, variant='shift')
                assert ('C1 spglib' in first) != ('C1 spglib' in other)
                assert summary(first) == summary(other), name
                maps = lambda s: [line for line in s.splitlines() if line.startswith('C1 map')]
                assert maps(first) == maps(other), name
    if errors:
        print(f'IPA reference ({len(errors)} runs), max errors (E gap unitary ED-DE dipole):',
              *(f'{max(col):.4e}' for col in zip(*errors)))
    print(f'bse_sym_app: PASS ({count} runs), artifacts in {root}')


if __name__ == '__main__':
    main()
