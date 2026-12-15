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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--utility', type=Path)
    parser.add_argument('--other-utility', type=Path, help='compare spglib and built-in operation maps')
    parser.add_argument('--ipa-driver', type=Path, help='compare with direct IPA on every rank')
    parser.add_argument('--model', type=Path, action='append', default=[], help='optional raw SIESTA model directory')
    parser.add_argument('--mpiexec', type=Path)
    parser.add_argument('--ranks', type=int, default=2)
    args = parser.parse_args()
    exe = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-sym-app-'))
    count = 0
    errors = []
    ipa = args.ipa_driver.resolve(strict=True) if args.ipa_driver else None

    def run(name='hbn', *, model=None, variant=None, ff=None, reject=None, utility=None, solve=False, **overrides):
        nonlocal count
        count += 1
        work = root / f'{count:03d}-{name}'
        (work / 'out').mkdir(parents=True)
        soc = name.endswith('-soc')
        mesh, nv, nc, group, order = CASES[name]
        is3 = name.startswith('rocksalt')
        options = dict(DFT='S', PARAMS_FILE='"tb.dat"', PARAMS_FORMAT='text', OUTPUT='"./out/"',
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
                assert len(e) == mesh**(3 if is3 else 2)*nv*nc and all(map(math.isfinite, e)), work
                return e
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
    run(variant='nolabel', PARAMS_FILE='"missing.dat"', reject='C2:')
    run(variant='dipole', BSE_SYM_IRREPS='BRIGHT', reject='C9:')
    assert 'C9 warning' in run(variant='dipole')
    for name, variant in [('hbn', 'swap'), ('rocksalt', 'sign'), ('hbn', .02)]:
        assert group_order(run(name, variant=variant)) < CASES[name][-1]
    text = run(variant=.002)
    assert group_order(text) == 12 and float(re.search(r'C4 average change H S r\s+(\S+)', text)[1]) > .001
    run(variant=.002, BSE_SYM_STRICT='T', reject='STRICT')
    assert group_order(run(variant=.002, BSE_SYM_HTOL=.001)) < 12
    assert 'C4T failed' in run(variant=.02j)
    assert 'C4T failed' not in run(variant=.002j)
    assert 'C4T failed' in run('hbn-soc', variant='zeeman')
    assert group_order(run(SHIFT_1=.125)) < 12
    assert group_order(run(NGY=5)) < 12
    run(SHIFT_1=.13, reject='C5:')
    assert group_order(run(TPV_CELLAVG='T')) < 12
    for potential in ('V2DTAVG', 'V1DT'):
        assert group_order(run('rocksalt', COULOMB_POT=potential)) == 16
    assert group_order(run(BSE_SYM_GROUP='"1-12"')) == 12
    assert group_order(run(BSE_SYM_GROUP='"1, 7"')) == 2
    run(BSE_SYM_GROUP='"1,5"', reject='not closed')
    run(BSE_SYM_IRREPS='"Ep,A2pp"')
    run(BSE_SYM_IRREPS='BAD', reject='unknown irrep')
    assert 'C9 warning' not in run(BSE_SYM_IRREPS='BRIGHT')
    ops = '"' + ','.join(str(i) for i in range(1,49)) + '"'
    assert group_order(run('rocksalt', BSE_SYM_GROUP=ops)) == 48
    run(BSE_SYM_CHECK='F', reject='block solves')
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
