#!/usr/bin/env python3
"""Occupied bands, scissor and gap when some, all or none of the bands are below the Fermi level.

Usage: python3 tests/test_occupation_app.py /absolute/path/to/wtb.x

The two-band model of test_nonorth_optics_app.py, without NOCPF=, with the Fermi level in the gap, in the second band (a metal
with k points where every band is occupied), above and below all the bands. The scissor must move only the empty bands, and the
gap files must not give a number when there is no gap.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_nonorth_optics_app import fixture

SCISSOR = .6


def numbers(path):
    """rows of numbers of a file"""
    out = []
    for line in path.read_text().splitlines():
        try:
            out.append([float(v) for v in line.split()])
        except ValueError:
            pass
    return [r for r in out if r]


def run(executable, path, fermi, scissor):
    path.mkdir()
    fixture(path, fermi, scissor)
    (path/'kp.dat').write_text('2\n21\n0. 0. 0. G\n0.5 0. 0. X\n')
    text = ('DFT= "S"\nPARAMS_FILE= "tb.dat"\nPARAMS_FORMAT= "text"\nBASIS_SET= "basis_set-NP"\nOUTPUT= "./"\n'
            'CALC_DATA= "./"\nNTHREADS= 1\nNGX= 12\nNGY= 2\nNGZ= 1\nKPATH_FILE= "kp.dat"\nBANDS= T\nDOS= T\n')
    proc = subprocess.run([str(executable)], cwd=path, input=text, capture_output=True, text=True, timeout=60)
    (path/'run.log').write_text(proc.stdout+proc.stderr)
    assert proc.returncode == 0, path/'run.log'
    return [r[1] for r in numbers(path/'bands.dat') if len(r) > 2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-occ-app-'))
    for name, fermi in (('gap', 0.), ('metal', 1.648), ('above', 50.), ('below', -50.)):
        plain = run(executable, root/name, fermi, 0.)
        moved = run(executable, root/(name+'-scissor'), fermi, SCISSOR)
        assert len(plain) == len(moved) == 42, (name, len(plain))
        occupied = [e <= 0. for e in plain]
        expected = {'gap': 21, 'above': 42, 'below': 0}.get(name)
        if expected is None:
            assert 21 < sum(occupied) < 42, 'the model is not a metal with full k points'
        else:
            assert sum(occupied) == expected, (name, sum(occupied))
        for e, f, occ in zip(plain, moved, occupied):
            assert abs(f-e-(0. if occ else SCISSOR)) < 1.e-5, (name, 'scissor', e, f)
        for gap, edges in (('gap-kpath.dat', 'cbm_vbm-kpath.dat'), ('gap-kmesh.dat', 'cbm_vbm-kmesh.dat')):
            text = (root/name/gap).read_text()
            table = numbers(root/name/edges)
            nedge = 2 if name in ('gap', 'metal') else 1
            assert ('no band gap' in text) == (nedge == 1), (name, gap)
            assert table[0] == [nedge] and len(table) == nedge+1, (name, edges, table)
            assert all(abs(r[-1]) < 60. for r in table[1:]), (name, edges, table)
        if name == 'gap':
            gap = float((root/name/'gap-kpath.dat').read_text().split(':')[1].split()[0])
            empty = [e for e in plain if e > 0.]
            assert abs(gap-(min(empty)-max(e for e in plain if e <= 0.))) < 1.e-4, gap
    print(f'occupation_app: PASS (8 runs); artifacts: {root}')


if __name__ == '__main__':
    main()
