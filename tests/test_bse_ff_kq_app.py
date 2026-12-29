#!/usr/bin/env python3
"""Application checks of BSE_FF on the q path (BSE_BND= T, exciton momentum Q != 0).

python3 tests/test_bse_ff_kq_app.py /path/to/wtb.x [--baseline /path/to/old-wtb.x] [--mpiexec /path/to/mpiexec]

The two-orbital DFT=S model of test_nonorth_optics_app.py (8x8 mesh, 1+1 bands) gets a form-factor
file written here, with no third-party package, as the midpoint form of its own overlap,

    F_mn(R; Q) = S_mn(R) exp[iQ.(t_m + t_n + R)/2],

so that F(R; 0) = S(R). The electrons of the q-path BSE are at k+Q, and the direct vertex takes
B(k2+Q; q) = sum_R exp[i(k2+Q).R] F(R; q) with the same q = k1-k2 of the file as at Q=0. Checks:
  * Q = Gamma of the q path gives the excitons of the Q=0 BSE with BSE_FF (no exchange at Q = 0);
  * Q, Q + b1 and Q - b2 give the same excitons (B is periodic in k);
  * BSE_FF changes the excitons at Q != 0 (the keyword is not ignored), and the log says so;
  * with --baseline, BSE_FF= F on the q path is byte-identical to the older executable;
  * with --mpiexec, two ranks give the excitons of one rank (Q is shared between the ranks).
"""
import argparse
import math
import os
import re
from pathlib import Path
import struct
import subprocess
import tempfile

from test_nonorth_optics_app import fixture, rows

TWO_PI = 2.0*math.pi
MESH = (8, 8, 1)
LAT = [[1., 0., 0.], [0., 4., 0.], [0., 0., 20.]]
TAU = [[0., 0., 0.], [.32, -.12, .08]]
# the overlaps of the fixture of test_nonorth_optics_app.py, for R = 0, +1, -1 along a1
OVERLAP = [[[1., .08], [.08, 1.]], [[.02, .07], [.01, .015]], [[.02, .01], [.07, .015]]]
RLIST = [0, 1, -1]


def write_ff(path):
    """the form-factor file (layout of utils/wtb_formfactor.py): every q = (n1/8, n2/8, 0) of the mesh with
    n_i from -4 to 4 (all the shortest images, the zone boundary twice), no exchange G"""
    qc = [(n1/MESH[0], n2/MESH[1], 0.) for n1 in range(-MESH[0]//2, MESH[0]//2+1)
          for n2 in range(-MESH[1]//2, MESH[1]//2+1)]
    b = [[TWO_PI/LAT[0][0], 0., 0.], [0., TWO_PI/LAT[1][1], 0.], [0., 0., TWO_PI/LAT[2][2]]]
    norb, nr, nq = 2, len(RLIST), len(qc)
    with open(path, 'wb') as f:
        f.write(b'WTBFF001')
        f.write(struct.pack('<8i', norb, nr, nq, nq, 0, *MESH))
        f.write(struct.pack('<d', 100.))
        f.write(struct.pack('<9d', *[LAT[i][c] for i in range(3) for c in range(3)]))
        f.write(struct.pack('<6d', *[TAU[n][c] for n in range(norb) for c in range(3)]))
        f.write(struct.pack('<%di' % (3*nr), *[r if c == 0 else 0 for r in RLIST for c in range(3)]))
        f.write(struct.pack('<%dd' % (3*nq), *[x for q in qc for x in q]))
        for q in qc:
            qcart = [sum(q[i]*b[i][c] for i in range(3)) for c in range(3)]
            for ir, r in enumerate(RLIST):
                for n in range(norb):
                    for m in range(norb):
                        mid = [0.5*(TAU[m][c]+TAU[n][c]+(r*LAT[0][c])) for c in range(3)]
                        phase = sum(qcart[c]*mid[c] for c in range(3))
                        s = OVERLAP[ir][m][n]
                        f.write(struct.pack('<2f', s*math.cos(phase), s*math.sin(phase)))


def bands(path):
    """bands_bse.dat of a path run: E[iq][state], the blocks of the file being the states"""
    blocks = [b for b in re.split(r'\n[ \t]*\n', path.read_text().strip()) if b.strip()]
    table = [[float(line.split()[1]) for line in b.strip().splitlines()] for b in blocks]
    return [list(col) for col in zip(*table)]


def worst(a, b):
    return max(abs(x-y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    exe = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-ff-kq-app-'))
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='2')

    def run(name, mode, ff=True, binary=exe, ranks=1, qpoints=None):
        path = root/name
        path.mkdir()
        (path/'out').mkdir()
        fixture(path, 0., 0.)
        text = (path/'tb.dat').read_text().splitlines()
        text[5] = '0 0 20'
        (path/'tb.dat').write_text('\n'.join(text)+'\n')
        write_ff(path/'tb_ff.bin')
        config = {'DFT': '"S"', 'SYSDIM': '"2D"', 'BASIS_SET': '"basis_set-NP"', 'PARAMS_FILE': '"tb.dat"', 'PARAMS_FORMAT': '"text"',
                  'BSE_CENTER_FILE': '"position.dat"', 'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"',
                  'NTHREADS': 2, 'NGX': MESH[0], 'NGY': MESH[1], 'NGZ': 1, 'NOCPF': 1, 'NBANDSV': 1,
                  'NBANDSC': 1, 'SHIFT_1': .017, 'SHIFT_2': .019, 'SIGMA': .02, 'CSHIFT': .08,
                  'RNMD': 'F', 'BSE_ALGO': 'cheev', 'COULOMB_POT': 'V2DLAVG', 'EDIEL': 5.1622,
                  'ENSPECI': .1, 'ENSPECF': 8., 'NESPEC': 101, 'THMAX': 20.e-10, 'NI': 1.33, 'NS': 1.6,
                  'BSE_FF': 'T' if ff else 'F', 'BSE_FF_FILE': '"tb_ff.bin"'}
        if mode == 'q0':
            config.update({'BSE': 'T', 'SPEC': 'F', 'BSE_FF_EXCHANGE': 'F'})
        else:
            # the q path: one segment of two points per pair of Q, in units of b_i
            lines = ['%d' % (2*len(qpoints)), '2']
            for a, b in qpoints:
                lines += [' '.join('%.12f' % x for x in a), ' '.join('%.12f' % x for x in b)]
            (path/'qpath.dat').write_text('\n'.join(lines)+'\n')
            config.update({'BSE': 'F', 'SPEC': 'F', 'BSE_BND': 'T', 'KPATH_BSE': '"qpath.dat"'})
        inp = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'input.dat').write_text(inp)
        command = [str(binary)] if ranks == 1 else [str(args.mpiexec.resolve()), '-n', str(ranks), str(binary)]
        proc = subprocess.run(command, cwd=path, env=env, input=inp, capture_output=True, text=True, timeout=300)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        assert proc.returncode == 0, path/'run.log'
        return path

    gamma = (0., 0., 0.)
    q1 = (0.30, 0.10, 0.)
    q1b1 = (1.30, 0.10, 0.)          # Q + b1
    q1b2 = (0.30, -0.90, 0.)         # Q - b2
    qs = [(gamma, q1), (q1b1, q1b2)]

    # Q=0 BSE with the form factors (the oscillator file lists the excitons, 64 states)
    q0 = run('q0', 'q0')
    e0 = sorted(r[0] for r in rows(q0/'out/bse_oscf.dat'))
    assert len(e0) == 64, len(e0)
    # the q path: Gamma, Q, Q + b1, Q - b2
    qp = run('qpath', 'qpath', qpoints=qs)
    e = bands(qp/'out/bands_bse.dat')
    assert len(e) == 4 and all(len(r) == 64 for r in e), (len(e), len(e[0]))
    log = (qp/'out/log_bse_kpath.dat').read_text()
    assert 'orbital form factors (BSE_FF), electrons at k+Q' in log, 'the q path did not report the form factors'
    assert 'not applied' not in log, 'the q path still says the form factors are not applied'

    gap = worst([e[0]], [e0])
    assert gap < 2.e-5, ('Q=Gamma of the q path against the Q=0 BSE with BSE_FF', gap)
    periodic = max(worst([e[1]], [e[2]]), worst([e[1]], [e[3]]))
    assert periodic < 2.e-5, ('Q, Q+b1, Q-b2', periodic)

    # the form factors act at Q != 0: the excitons differ from those of the point-centre kernel
    off = run('qpath-noff', 'qpath', ff=False, qpoints=qs)
    eo = bands(off/'out/bands_bse.dat')
    shift = worst([e[1]], [eo[1]])
    assert shift > 1.e-4, ('BSE_FF changed nothing at Q != 0', shift)
    assert 'BSE_FF_FILE not read' in (off/'out/log_bse_kpath.dat').read_text()
    # the Q=Gamma level of the form factors is the Q=0 one, the point centres' is not
    assert worst([eo[0]], [e0]) > 1.e-4, 'the point-centre and the form-factor kernels coincide at Gamma'

    results = {'gamma_vs_Q0': gap, 'Q_vs_Q+G': periodic, 'BSE_FF_shift_at_Q': shift}
    if args.baseline:
        before = run('qpath-noff-baseline', 'qpath', ff=False, binary=args.baseline.resolve(strict=True), qpoints=qs)
        assert (before/'out/bands_bse.dat').read_bytes() == (off/'out/bands_bse.dat').read_bytes(), \
            'BSE_FF= F on the q path differs from the baseline executable'
        results['baseline'] = 'byte-identical'
    if args.mpiexec:
        two = run('qpath-mpi2', 'qpath', ranks=2, qpoints=qs)
        spread = worst(bands(two/'out/bands_bse.dat'), e)
        assert spread < 2.e-5, ('two ranks against one', spread)
        results['mpi2'] = spread
    print('bse_ff_kq_app: PASS', {k: (v if isinstance(v, str) else '%.2e' % v) for k, v in results.items()},
          '; artifacts:', root)


if __name__ == '__main__':
    main()
