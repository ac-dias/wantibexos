#!/usr/bin/env python3
"""BSE_HAM_SAVE= / BSE_HAM_READ=: a saved BSE matrix is used only with the input it was made with.

Usage: python3 tests/test_bse_ham_restart_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec] [--saver /path/to/other/wtb.x]
--saver: the matrices are saved (serial) by this executable, of another compiler, and read by the first one.

The generated two-orbital DFT=S insulator of test_nonorth_optics_app.py, at TEMP= 0 and 80, serial and with 2 MPI ranks
(ScaLAPACK). Reading with the same input must reproduce the spectrum; with one input changed the run must stop and the message must
name that input and no other. A file of an earlier version (without the input) is used with a warning; an incomplete one is refused. What changes only the spectrum (CSHIFT, ...) must not prevent the reading.
"""
import argparse
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_nonorth_optics_app import fixture, rows

BASE = {'DFT': '"S"', 'PARAMS_FILE': '"tb.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis_set-NP"',
        'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"', 'NTHREADS': 1, 'NGX': 12, 'NGY': 12, 'NGZ': 1, 'NOCPF': 1,
        'NBANDSC': 1, 'NBANDSV': 1, 'COULOMB_POT': 'V2DK', 'EDIEL': 4.0, 'LC': 6.0, 'CSHIFT': .03,
        'BSE': 'T', 'BSE_ALGO': '"cheev"', 'BSE_HAM_FILE': 'h.bin'}
CHANGES = [{'COULOMB_POT': 'V3D'}, {'EDIEL': 4.5}, {'LC': 7.0}, {'SHIFT_1': .03}, {'KTOL': .5}, {'NGX': 9, 'NGY': 16},
           {'BSE_QFOLD': 2}, {'SPIN_EXC': .1}]
THERMAL = {'TEMP': 80, 'TA': '"VE"', 'ST': .2, 'PHAVG': .005}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    parser.add_argument('--saver', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-ham-app-'))
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
    runs = 0

    def run(path, ranks, change, executable=executable):
        """exciton table (None when the run stopped) and the output"""
        nonlocal runs
        text = ''.join(f'{k}= {v}\n' for k, v in {**BASE, **change}.items())
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        table = path/'out'/'bse_oscf.dat'
        table.unlink(missing_ok=True)
        proc = subprocess.run(command, cwd=path, env=env, capture_output=True, text=True, input=text, timeout=120)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        runs += 1
        return rows(table) if proc.returncode == 0 else None, proc.stdout+proc.stderr

    def same_result(table, ref):
        """energies, and the broadened spectrum: degenerate states may share the intensity in another way"""
        def spectrum(rows_, x):
            return [sum(a[c]*.05/((x-a[0])**2+.05**2) for a in rows_) for c in (1, 2, 3)]
        lo, hi = ref[0][0]-.2, ref[-1][0]+.2
        points = [(spectrum(table, x), spectrum(ref, x)) for x in (lo+(hi-lo)*i/100 for i in range(101))]
        peak = max(max(b) for _, b in points)
        return (len(table) == len(ref) and all(abs(a[0]-b[0]) <= 3.e-5 for a, b in zip(table, ref))
                and all(abs(x-y) <= 2.e-3*peak for a, b in points for x, y in zip(a, b)))

    def refused(path, ranks, change, expected):
        table, out = run(path, ranks, {**change, 'BSE_HAM_READ': 'T'})
        assert table is None, (change, ranks, 'should have been refused', path/'run.log')
        flags = set(re.findall(r'^   (\S+=).*saved: ', out, re.M))
        assert flags == expected, (change, ranks, 'flags of the message', flags)
        return out

    for ranks in (1, 2) if args.mpiexec else (1,):
        for thermal in ({}, THERMAL):
            path = root/f'r{ranks}-T{thermal.get("TEMP", 0)}'
            path.mkdir(); (path/'out').mkdir()
            fixture(path, 0., .6)
            ref, _ = run(path, ranks, {**thermal, 'BSE_HAM_SAVE': 'T'})
            assert ref, ('save', path/'run.log')
            if args.saver and ranks == 1:
                assert run(path, 1, {**thermal, 'BSE_HAM_SAVE': 'T'}, args.saver.resolve())[0], ('saver', path/'run.log')
            for same in ({}, {'CSHIFT': .2}):
                table, _ = run(path, ranks, {**thermal, **same, 'BSE_HAM_READ': 'T'})
                assert table and same_result(table, ref), ('read', same, path/'run.log')
            for change in CHANGES:
                refused(path, ranks, {**thermal, **change}, {k+'=' for k in change})
            for bad, message in (({'TEMP': -1}, ' TEMP= must not be negative'), ({'BTEMP': -1}, 'BTEMP= must be positive'),
                                 ({'BTEMP': 0}, 'BTEMP= must be positive')):
                table, out = run(path, ranks, {**thermal, **bad})
                assert table is None and message in out, (bad, path/'run.log')
            if thermal:
                refused(path, ranks, {**thermal, 'TEMP': 90}, {'TEMP='})
                refused(path, ranks, {}, {k+'=' for k in THERMAL})
            else:
                refused(path, ranks, THERMAL, {k+'=' for k in THERMAL})
            original = (path/'tb.dat').read_text()
            fixture(path, 0., .5)
            refused(path, ranks, thermal, {'PARAMS_FILE='})
            (path/'tb.dat').write_text(original)
            saved = path/'out'/'h.bin'
            data = saved.read_bytes()
            matrix = data[12:24+8*len(ref)**2]
            # interrupted: before the input was written, and inside the band states
            for part in (data[:12]+matrix, data[:-100]):
                saved.write_bytes(part)
                assert 'incomplete' in refused(path, ranks, thermal, set())
            # a file of an earlier version: version 2, the matrix alone
            saved.write_bytes(data[:8]+struct.pack('i', 2)+matrix)
            table, out = run(path, ranks, {**thermal, 'BSE_HAM_READ': 'T'})
            assert table and 'WARNING: BSE_HAM_READ' in out, ('earlier version', path/'run.log')
            if not args.saver:
                assert same_result(table, ref), ('earlier version', 'result')
            # a file made before a flag existed (here LC= has another name): used, with a warning, and still checked
            assert data.count(b'LC= ') == 1
            saved.write_bytes(data.replace(b'LC= ', b'XX= '))
            table, out = run(path, ranks, {**thermal, 'BSE_HAM_READ': 'T'})
            assert table and same_result(table, ref) and 'WARNING: LC=' in out, ('flag not in the file', path/'run.log')
            refused(path, ranks, {**thermal, 'EDIEL': 4.5}, {'EDIEL='})
    print(f'bse_ham_restart_app: PASS ({runs} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
