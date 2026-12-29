#!/usr/bin/env python3
"""BSE_KPATH_CHECKPOINT= T: a checkpoint is used only by the calculation that wrote it.

Usage: python3 tests/test_kpath_checkpoint_app.py /absolute/path/to/wtb.x [--mpiexec /path/to/mpiexec]

The generated two-orbital DFT=S insulator of test_nonorth_optics_app.py, 6 x 6 mesh, 5 Q points. In one folder with the
checkpoints of a reference run, one input is changed at a time: the result must be that of a run without checkpoints and no
Q point may be restored, and the message must name that input and no other. Threads, BSE_ALGO= and the name of the Hamiltonian file must not prevent the reuse.
"""
import argparse
import os
import re
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_nonorth_optics_app import fixture, rows

NQ = 5
BASE = {'DFT': '"S"', 'PARAMS_FILE': '"tb.dat"', 'PARAMS_FORMAT': '"text"', 'BASIS_SET': '"basis_set-NP"',
        'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"', 'NTHREADS': 2, 'NGX': 6, 'NGY': 6, 'NGZ': 1, 'NOCPF': 1,
        'NBANDSC': 1, 'NBANDSV': 1, 'COULOMB_POT': 'V2DK', 'EDIEL': 4.0, 'LC': 6.0,
        'BSE_BND': 'T', 'KPATH_BSE': '"kq.dat"'}
CHANGES = [{'COULOMB_POT': 'V3D'}, {'EDIEL': 4.5}, {'EDIEL_T': 1.5}, {'EDIEL_B': 1.5}, {'LC': 7.0}, {'SHIFT_1': 0.03}, {'KTOL': 0.5},
           {'TEMP': 80, 'TA': '"VE"', 'ST': .2, 'PHAVG': .005}, {'TEMP': 80, 'TA': '"VE"', 'ST': .3, 'PHAVG': .005},
           {'NGX': 4, 'NGY': 9}]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--mpiexec', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-ckpt-app-'))
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
    runs = 0

    def folder(name):
        path = root/name
        path.mkdir(); (path/'out').mkdir()
        fixture(path, 0., .6)
        (path/'kq.dat').write_text(f'2\n{NQ}\n0. 0. 0. G\n0.5 0. 0. M\n')
        return path

    def run(path, change, checkpoint=True, ranks=1):
        """bands_bse.dat, checkpoints restored, checkpoints that cannot be used, flags that differ"""
        nonlocal runs
        config = {**BASE, **change, 'BSE_KPATH_CHECKPOINT': 'T' if checkpoint else 'F'}
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        command = [str(executable)] if ranks == 1 else [str(args.mpiexec), '-n', str(ranks), str(executable)]
        for name in ('bands_bse.dat', 'log_bse_kpath.dat'):
            (path/'out'/name).unlink(missing_ok=True)
        proc = subprocess.run(command, cwd=path, env=env, capture_output=True, text=True, input=text, timeout=120)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        runs += 1
        assert proc.returncode == 0, (change, path/'run.log')
        log = (path/'out'/'log_bse_kpath.dat').read_text()
        restored = re.search(r'checkpoints restored: *(\d+)', log)
        other = 0
        for line in re.findall(r'BSE_KPATH_CHECKPOINT: .*', log):
            assert line in proc.stdout, (change, 'message on the screen', line)
            other += int(line.split()[1])
        # the flags the message says are different
        flags = set(re.findall(r'^   (\S+=).*saved: ', log, re.M))
        return rows(path/'out'/'bands_bse.dat'), int(restored[1]) if restored else 0, other, flags

    def same(a, b):
        return len(a) == len(b) and all(abs(x-y) <= 2.e-5 for r, s in zip(a, b) for x, y in zip(r, s))

    clean = folder('clean')
    ref, _, _, _ = run(clean, {}, checkpoint=False)
    for ranks in (1, 2) if args.mpiexec else (1,):
        path = folder(f'ranks{ranks}')
        bands, restored, other, flags = run(path, {}, ranks=ranks)
        assert same(bands, ref) and (restored, other) == (0, 0), ('first run', restored, other)
        kept = path/'kept'
        kept.mkdir()
        for f in (path/'out').glob('*.bin'):
            shutil.copy(f, kept)
        assert len(list(kept.iterdir())) == NQ

        def reset():
            for f in kept.iterdir():
                shutil.copy(f, path/'out')

        shutil.copy(path/'tb.dat', path/'other-name.dat')
        for change in ({}, {'NTHREADS': 1}, {'BSE_ALGO': '"cheevr"'}, {'PARAMS_FILE': '"other-name.dat"'}):
            bands, restored, other, flags = run(path, change, ranks=ranks)
            assert same(bands, ref) and (restored, other) == (NQ, 0), (change, 'must reuse', restored, other)

        for change in CHANGES:
            reset()
            expected, _, _, _ = run(clean, change, checkpoint=False)
            assert not same(expected, ref), (change, 'the change must change the energies')
            bands, restored, other, flags = run(path, change, ranks=ranks)
            assert (restored, other) == (0, NQ), (change, 'must recalculate', restored, other)
            assert same(bands, expected), (change, 'energies after a restart')
            assert flags == {k+'=' for k in change}, (change, 'flags of the message', flags)
            bands, restored, other, flags = run(path, change, ranks=ranks)
            assert same(bands, expected) and (restored, other) == (NQ, 0), (change, 'second run', restored, other)

        # another Hamiltonian under the same name
        reset()
        original = (path/'tb.dat').read_text()
        fixture(path, 0., .5)
        assert (path/'tb.dat').read_text() != original
        bands, restored, other, flags = run(path, {}, ranks=ranks)
        assert (restored, other) == (0, NQ) and not same(bands, ref), ('Hamiltonian', restored, other)
        assert flags == {'PARAMS_FILE='}, flags
        (path/'tb.dat').write_text(original)

        # one missing file, and two of the earlier formats (version 1; version 2, with a hash of 16 bytes): these do not hold the
        # input and are used, with a warning
        reset()
        files = sorted((path/'out').glob('*.bin'))
        files[1].unlink()
        head = 8+4+4+4+16
        for n, version, extra in ((2, 1, b''), (3, 2, bytes(16))):
            data = files[n].read_bytes()
            dim = struct.unpack('i', data[16:20])[0]
            files[n].write_bytes(data[:8]+struct.pack('i', version)+data[12:head]+extra+data[-4*dim:])
        bands, restored, other, flags = run(path, {}, ranks=ranks)
        assert same(bands, ref) and (restored, other) == (NQ-1, 2), ('missing and old files', restored, other)
        assert 'used unchecked' in (path/'out'/'log_bse_kpath.dat').read_text()
    print(f'kpath_checkpoint_app: PASS ({runs} runs); artifacts: {root}')


if __name__ == '__main__':
    main()
