#!/usr/bin/env python3
"""Every subprogram gives the same files alone and in a run with all the others.

Usage: python3 tests/test_isolation_app.py /absolute/path/to/wtb.x

Generated models (two orbitals DFT=S, and its spinor version in DFT=S and DFT=W). Each tool runs with its own flag only, in a
fresh folder, and then all of them in one run: every output file, logs aside, must be the same, byte by byte (one thread).
GW_MESH= T applies the correction it has just calculated to the tools of the same run: that run is compared with each tool alone
under GW_COR= T, with the correction file of a run of the GW alone.
The spectra (SPEC=) must also be the same when they are made by a second run with PP_ONLY= T.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_bse_real_app import fixture_soc
from test_nonorth_optics_app import fixture

COR = 'gw_qp_energy_cor_avg.dat'
TOOLS = {
    'bands': {'BANDS': 'T'},
    'dos': {'DOS': 'T', 'SPIN_TXT': 'T', 'LORB_TXT': 'T'},
    'mass-an': {'EM_TENSOR': 'T', 'EF_MASS_ALGO': '"an"'},
    'mass-num': {'EM_TENSOR': 'T', 'EF_MASS_ALGO': '"num"'},
    'boltz': {'BOLTZ': 'T'},
    'bse': {'BSE': 'T', 'SPEC': 'T'},
    'bse-kpath': {'BSE_BND': 'T'},
    'ipa': {'IPA': 'T', 'SPEC': 'T'},
    'optbz': {'OPT_BZ': 'T'},
    'berry': {'BERRY': 'T'},
    'berrybz': {'BERRY_BZ': 'T'},
}


def position_soc(path, dft):
    """position.dat of fixture_soc: spin-diagonal, in the orbital order of the layout"""
    tau = [[0., 0., 0.], [.32, -.12, .08]]
    s_r = [[[1., .08], [.08, 1.]], [[.02, .07], [.01, .015]], [[.02, .01], [.07, .015]]]
    lines = ['synthetic position matrix', '4', '3']
    for ir, r in enumerate([0, 1, -1]):
        for col in range(4):
            for row in range(4):
                (s, o), (t, p) = (divmod(i, 2) if dft == 'S' else divmod(i, 2)[::-1] for i in (row, col))
                ov = s_r[ir][o][p] if dft == 'S' else float(ir == 0 and o == p)
                xyz = [(.5*(tau[o][c]+tau[p][c]+(r if c == 0 else 0))*ov + (.12*(c+1) if ir == 0 and o != p else 0.))
                       if s == t else 0. for c in range(3)]
                lines.append(f'{r} 0 0 {row+1} {col+1} '+' '.join(f'{x} 0' for x in xyz))
    (path/'position.dat').write_text('\n'.join(lines)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix='wtb-isolation-'))

    def run(model, temp, name, flags, folder=None, cor=None):
        path = root/f'{model}-T{temp}'/(folder or name)
        soc = model != 'NP'
        if folder is None:
            (path/'out').mkdir(parents=True)
            if cor:
                (path/'out'/COR).write_bytes(cor)
            if soc:
                fixture_soc(path, 0., 0., dft=model[-1])
                position_soc(path, model[-1])
            else:
                fixture(path, 0., 0.)
            (path/'kp.dat').write_text('2\n7\n0. 0. 0. G\n0.5 0. 0. X\n')
            nocc = 2 if soc else 1
            (path/'em.dat').write_text(f'2\nF\n0.1 0. 0. {nocc} 1\n0.1 0. 0. {nocc+1} 1\n')
        config = {'DFT': '"W"' if model == 'SOC-W' else '"S"', 'PARAMS_FORMAT': '"text"',
                  'PARAMS_FILE': '"hr.dat"' if model == 'SOC-W' else '"tb.dat"',
                  'BASIS_SET': '"basis_set-soc"' if soc else '"basis_set-NP"',
                  'OUTPUT': '"./out/"', 'CALC_DATA': '"./out/"', 'NTHREADS': 1, 'NGX': 6, 'NGY': 2, 'NGZ': 1,
                  'BSE_CENTER_FILE': '"position.dat"', 'KPATH_FILE': '"kp.dat"', 'KPATH_BSE': '"kp.dat"', 'EM_FILE': '"em.dat"',
                  'NBANDSC': 2 if soc else 1, 'NBANDSV': 2 if soc else 1, 'CSHIFT': .03, 'CPOL': 'T', 'DTDIAG': 'F',
                  'ENSPECI': 1., 'ENSPECF': 4., 'NESPEC': 9, 'BSE_ALGO': '"cheev"', 'COULOMB_POT': 'V3D',
                  'TEMP': temp, 'TA': '"VE"', 'ST': .2, 'PHAVG': .005, 'NEBOLTZ': 21, 'NEMU': 3, 'NOMEGA': 20, **flags}
        text = ''.join(f'{k}= {v}\n' for k, v in config.items())
        (path/'input.dat').write_text(text)
        proc = subprocess.run([str(executable)], cwd=path, input=text, capture_output=True, text=True, timeout=300)
        (path/'run.log').write_text(proc.stdout+proc.stderr)
        assert proc.returncode == 0, (model, name, path/'run.log')
        files = {p.name: p.read_bytes() for p in (path/'out').iterdir() if not p.name.startswith('log')}
        assert files, (model, name, 'no output', path)
        return files

    errors, nfiles, nruns = [], 0, 0
    for model, temp in (('NP', 0.), ('SOC-S', 0.), ('SOC-W', 0.), ('NP', 80.)):
        gw = run(model, temp, 'gw', {'GW_MESH': 'T'})
        assert any(abs(float(line.split()[0])) > .01 for line in gw[COR].decode().splitlines()[1:]), (model, 'no GW correction')
        nruns += 1
        for tag, cor in (('', None), ('-gw', gw[COR])):
            alone_flag, all_flag = ({'GW_COR': 'T'}, {'GW_MESH': 'T'}) if cor else ({}, {})
            with ThreadPoolExecutor(4) as pool:
                jobs = {t: pool.submit(run, model, temp, t+tag, {**f, **alone_flag}, cor=cor) for t, f in TOOLS.items()}
                # one run has one EF_MASS_ALGO=, and takes the IPA files from the BSE: a second combined run for the others
                for mass, left_out in (('an', 'ipa'), ('num', 'bse')):
                    flags = {k: v for t, f in TOOLS.items() if t != left_out for k, v in f.items()}
                    jobs['all-'+mass] = pool.submit(run, model, temp, 'all-'+mass+tag,
                                                    {**flags, **all_flag, 'EF_MASS_ALGO': f'"{mass}"'})
                alone = {t: j.result() for t, j in jobs.items()}
            nruns += len(jobs)
            for mass, left_out in (('an', 'ipa'), ('num', 'bse')):
                together = alone['all-'+mass]
                tools = [t for t in TOOLS if t != left_out and (not t.startswith('mass') or t == 'mass-'+mass)]
                expected = [(t, name, data) for t in tools for name, data in alone[t].items()]
                expected += [('gw', name, data) for name, data in gw.items()] if cor else []
                nfiles += len(expected)
                errors += [(model, temp, tool+tag, name, 'differs' if name in together else 'missing')
                           for tool, name, data in expected if together.get(name) != data]
                errors += [(model, temp, 'all-'+mass+tag, name, 'made by no tool alone')
                           for name in set(together)-{name for _, name, _ in expected}]
            if cor:
                changed = [t for t in TOOLS if alone[t] != {**plain[t], COR: cor}]
                print(f'{model} T={temp}: the GW correction changes', *changed)
            else:
                plain = alone
        for tool in ('bse', 'ipa'):
            name = tool+'-then-pp'
            run(model, temp, name, {k: v for k, v in TOOLS[tool].items() if k != 'SPEC'})
            later = run(model, temp, name, {**TOOLS[tool], 'PP_ONLY': 'T'}, folder=name)
            nruns += 2
            errors += [(model, temp, tool, f, 'PP_ONLY= T') for f in plain[tool] if later.get(f) != plain[tool][f]]
    for e in errors:
        print(*e)
    assert not errors, (len(errors), 'files differ', root)
    print(f'isolation_app: PASS ({nruns} runs, {nfiles} files compared); artifacts: {root}')


if __name__ == '__main__':
    main()
