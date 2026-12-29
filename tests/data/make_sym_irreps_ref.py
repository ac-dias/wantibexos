#!/usr/bin/env python3
"""Write tests/data/sym_irreps_ref.json: reference irreducible representations of the space groups of the models of
utils/wtb_symmodels.py, from spgrep (and spglib, numpy).  The tests read the JSON and need none of these packages.

Usage: python3 tests/data/make_sym_irreps_ref.py [output.json]

For each model (its own cell and setting):
  * the operations {W|t} of spglib (fractional, W x + t), in spglib's order, with the Cartesian trace and determinant;
  * Gamma: the irreps of the point group (the little group of Gamma), as characters on every operation, with the
    dimension, the Frobenius-Schur indicator (1 real, 0 complex pair, -1 quaternionic) and the multiplicity of the
    irrep in the vector representation (x, y, z): the irreps that can be bright at Q = 0;
  * the little groups of the high-symmetry k points of the cell (dimensions of their irreps: the degeneracies that
    a band window must not cut), with the operations that keep k (indices into the list above);
  * the spinor irreps at Gamma (double group; the SU(2) matrices are spgrep's, so the sign of a character depends on
    that choice: the dimensions and the moduli are what a comparison can use).
"""
import json
import sys
from pathlib import Path

import numpy as np
import spglib
import spgrep
from spgrep.rep.irreps import frobenius_schur_indicator

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'utils'))
import wtb_symmodels as wsm  # noqa: E402

KPOINTS = {
    'hexagonal': {'G': [0, 0, 0], 'M': [0.5, 0, 0], 'K': [1 / 3, 1 / 3, 0]},
    'rectangular': {'G': [0, 0, 0], 'X': [0.5, 0, 0], 'Y': [0, 0.5, 0], 'S': [0.5, 0.5, 0]},
    'fcc': {'G': [0, 0, 0], 'X': [0, 0.5, 0.5], 'L': [0.5, 0.5, 0.5], 'W': [0.25, 0.5, 0.75]},
}
MODELS = {'hbn': 'hexagonal', 'graphene': 'hexagonal', 'triangular': 'hexagonal', 'buckled': 'hexagonal',
          'c3h': 'hexagonal', 'pmmn': 'rectangular', 'rocksalt': 'fcc', 'square': 'rectangular'}


def cx(z):
    return [round(float(np.real(z)), 12), round(float(np.imag(z)), 12)]


def entry(name, kind):
    model = wsm.MODELS[name]()
    lat, pos, types = wsm.spglib_cell(model)
    lat = np.array(lat)
    cell = (lat, np.array(pos), types)
    ds = spglib.get_symmetry_dataset(cell, symprec=1e-5)
    sym = spglib.get_symmetry(cell, symprec=1e-5)
    ops = list(zip(sym['rotations'], sym['translations']))

    def find(W, t):
        for i, (W2, t2) in enumerate(ops):
            d = np.asarray(t) - t2
            if np.array_equal(W, W2) and np.abs(d - np.round(d)).max() < 1e-6:
                return i
        raise ValueError('%s: operation of spgrep not among spglib operations' % name)

    out = {'spacegroup': int(ds.number), 'international': ds.international, 'pointgroup': ds.pointgroup,
           'lattice': lat.tolist(), 'operations': []}
    for W, t in ops:
        R = lat.T @ W @ np.linalg.inv(lat.T)
        out['operations'].append({'W': W.tolist(), 't': [round(float(v), 12) for v in t],
                                  'trace': int(round(np.trace(R))), 'det': int(round(np.linalg.det(R)))})
    vec = np.array([o['trace'] for o in out['operations']], float)
    little = {}
    for label, k in KPOINTS[kind].items():
        irreps, rots, trans, mapping = spgrep.get_spacegroup_irreps(lat, np.array(pos), np.array(types), np.array(k))
        idx = [find(rots[i], trans[i]) for i in mapping]
        rec = {'k': k, 'operations': idx, 'dims': [int(ir.shape[1]) for ir in irreps]}
        if label == 'G':
            order = len(idx)
            if order != len(ops):
                raise ValueError('%s: the little group of Gamma is not the whole group' % name)
            rec['irreps'] = []
            for ir in irreps:
                chars = np.zeros(len(ops), complex)
                for j, i in enumerate(idx):
                    chars[i] = np.trace(ir[j])
                mult = np.vdot(chars, vec).real / len(ops)
                rec['irreps'].append({'dim': int(ir.shape[1]), 'fs': int(frobenius_schur_indicator(ir)),
                                      'vector_multiplicity': int(round(mult)),
                                      'characters': [cx(c) for c in chars]})
        little[label] = rec
    out['little_groups'] = little
    # spinor irreps at Gamma
    res = spgrep.get_spacegroup_spinor_irreps(lat, np.array(pos), np.array(types), kpoint=np.zeros(3))
    sirreps, spins, _, rots, trans, mapping = res[:6]
    sidx = [find(rots[i], trans[i]) for i in mapping]
    out['spinor_gamma'] = {'operations': sidx, 'dims': [int(ir.shape[1]) for ir in sirreps],
                           'abs_characters': [[round(float(abs(np.trace(ir[j]))), 12) for j in range(len(sidx))]
                                              for ir in sirreps]}
    return out


def main(argv):
    path = Path(argv[0]) if argv else Path(__file__).resolve().parent / 'sym_irreps_ref.json'
    data = {'source': 'spgrep %s, spglib %s; tests/data/make_sym_irreps_ref.py' % (spgrep.__version__, spglib.__version__),
            'models': {name: entry(name, kind) for name, kind in MODELS.items()}}
    path.write_text(json.dumps(data, indent=1) + '\n')
    for name, e in data['models'].items():
        g = e['little_groups']['G']
        print('%-10s %-8s order %2d  Gamma irreps %s  FS %s  bright %s  little groups %s  spinor dims %s' % (
            name, e['international'], len(e['operations']), [ir['dim'] for ir in g['irreps']],
            [ir['fs'] for ir in g['irreps']], [i for i, ir in enumerate(g['irreps']) if ir['vector_multiplicity']],
            {k: v['dims'] for k, v in e['little_groups'].items() if k != 'G'}, e['spinor_gamma']['dims']))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
