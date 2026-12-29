#!/usr/bin/env python3
"""Offline regression, requires NumPy and spglib. Optional --model DIR accepts SIESTA h-BN or graphene."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from test_bse_sym_app import M, write_ff
import wtb_formfactor as ff
import wtb_symmetrize as sym


def onsite(data):
    # Fit just one radial factor per neighbouring pair of shells. Relative orbital signs are then fixed.
    worst, pairs = 0., 0
    for _, _, _, shells in data['basis'].atoms:
        for l, ii in shells:
            for lp, jj in shells:
                if lp != l + 1:
                    continue
                block = data['r'][0, 0, 0][:, ii][:, :, jj]
                angular = np.array([[[M.sphere_inner(M.ylm(l, m), M.pmul(axis, M.ylm(lp, mp)))
                                      for mp in range(-lp, lp+1)] for m in range(-l, l+1)]
                                    for axis in (M.X, M.Y, M.Z)])
                radial = np.vdot(angular, block) / np.vdot(angular, angular)
                worst = max(worst, np.max(abs(radial * angular - block)))
                pairs += 1
    assert pairs and worst < 1.e-9, (pairs, worst)


def roundtrip(src, dest, name, expected, with_ff=False):
    argv = [str(src), '--rmatrix', name, '--tr', '--outdir', str(dest)]
    if with_ff:
        argv.extend(['--ff', 'ff.bin'])
    assert sym.main(argv) == 0
    assert sym.main([str(dest), '--rmatrix', name, '--symprec', '1e-5', '--check',
                     '--report', str(dest / 'readback.json')]) == 0
    report = json.loads((dest / 'readback.json').read_text())
    assert report['group']['number'] == expected
    assert max(max(o['dH'], o['dS'], o['dr']) for o in report['before']) < (2e-6 if name.startswith('tb-') else 1e-12)
    return json.loads((dest / 'symmetrize_report.json').read_text())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--model', type=Path, action='append', default=[])
    args = ap.parse_args()
    with TemporaryDirectory() as root:
        for name, soc in [('hbn', False), ('pmmn', True), ('rocksalt', True), ('hbn-2x2', False), ('hbn', True)]:
            path = Path(root) / (name + ('-soc' if soc else ''))
            model = M.MODELS[name](soc=soc)
            M.write_model(model, path, soc=soc)
            if name == 'hbn':
                write_ff(model, path / 'ff.bin', broken=True, soc=soc)
            report = roundtrip(path, path / 'sym', 'position.dat', model.spacegroup, name == 'hbn')
            if name == 'hbn':
                assert report['ff_before']['deviation'] > .1
                assert report['ff_after']['deviation'] < 1e-6
                assert report['ff_after']['overlap_error'] < 1e-6
                table = ff.read_ff(path / 'sym' / 'ff.bin')
                assert report['ff_after']['images'] == len(table['R']) == len(model.build(soc=soc)[0])
                lookup = {tuple(r): i for i, r in enumerate(table['R'])}
                opposite = [lookup[tuple(-r)] for r in table['R']]
                for i, q in enumerate(table['Qc']):
                    j = np.argmin(np.linalg.norm(table['Qc'] + q, axis=1))
                    phase = np.exp(2j*np.pi*(table['R'] @ q))
                    adjoint = table['F'][j, opposite].conj().swapaxes(1, 2)
                    assert np.max(abs(table['F'][i] - phase[:, None, None]*adjoint)) < 1e-6
                    if not soc:
                        assert np.max(abs(table['F'][i] - table['F'][j].conj())) < 1e-6
                lat = np.array(model.lattice, dtype=np.float32)
                b = ff.recip(lat)
                cutoff = ff.HB2M2 * min(sum(g*g) for g in [b[0], b[1], b[0]-b[1]])
                assert sum(g[2] == 0 for g in ff.exchange_g(lat, cutoff*(1+1e-6))) == 6
        for i, path in enumerate(args.model):
            data = sym.load(path, rmatrix='tb-NP_r.dat')
            onsite(data)
            expected = 187 if data['basis'].atoms[0][0] != data['basis'].atoms[1][0] else 191
            roundtrip(path, Path(root) / str(i), 'tb-NP_r.dat', expected)
    print('sym_roundtrip: PASS')


if __name__ == '__main__':
    main()
