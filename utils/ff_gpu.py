"""ff_gpu.py: the form factors (BSE_FF) of the wtb_interfaces converters computed on NVIDIA GPUs.

    module load wtb_interfaces
    python3 utils/ff_gpu.py CONVERTER [options of the converter]

CONVERTER is the interface of the code that wrote your files (siesta2wtb-hsx for SIESTA, openmx2wtb for OpenMX, ...). It runs
as usual, with the same options and output files; only its integrals on the real-space grid go to the GPU.
    python3 utils/ff_gpu.py siesta2wtb-hsx --help            this text and the options of that converter

One example of each converter (NGX NGY NGZ: the k mesh of the BSE; --ff-only: write only the *_ff.bin):
  ABACUS, the folder of the run (INPUT, STRU, OUT.*):
    ff_gpu.py abacus2wtb RUN_FOLDER --mesh 12 12 1 --ff-only
  CP2K, the log, next to the *.csr files; the basis file of the run:
    ff_gpu.py cp2k2wtb RUN.out --basis-file BASIS_MOLOPT --mesh 12 12 1 --ff-only
  GPAW, a .gpw of an LCAO calculation:
    ff_gpu.py gpaw2wtb RUN.gpw --mesh 12 12 1 --ff-only
  HONPAS, the .HSX, next to the .XV and .EIG; the Gaussian fits of the orbitals:
    ff_gpu.py honpas2wtb-hsx RUN.HSX --fit nao2gto_fit.yml --mesh 12 12 1 --ff-only
  OpenMX, the .scfout; the folder of the *.pao files:
    ff_gpu.py openmx2wtb RUN.scfout --pao-dir DFT_DATA19/PAO --mesh 12 12 1 --ff-only
  Quantum ESPRESSO with PAOFLOW, the .save folder:
    ff_gpu.py paoflow2wtb PREFIX.save --seedname NAME --mesh 12 12 1 --ff-only
  PySCF, the chkfile, with the functional of the run; only --ff-method grid uses the GPU:
    ff_gpu.py pyscf2wtb RUN.chk --xc pbe --ff-method grid --mesh 12 12 1 --ff-only
  SIESTA through sisl, the .fdf, next to the .HSX and the *.ion.nc or *.ion.xml:
    ff_gpu.py siesta2wtb RUN.fdf --mesh 12 12 1 --ff-only
  SIESTA without sisl, the .HSX, next to the *.ion.xml (SIESTA 4: also the .XV and .EIG):
    ff_gpu.py siesta2wtb-hsx RUN.HSX --mesh 12 12 1 --ff-only
  Wannier90, the seed name; the functions from the UNK files and SEEDNAME.chk, or from SEEDNAME_wf.bin with --ff-load:
    ff_gpu.py wannier2wtb SEEDNAME --ff-unk --mesh 12 12 1 --ff-only
  YAeHMOP, the .bind, next to its .HAM and .OV; the parameters of the run (two files, up and down, for SP):
    ff_gpu.py yaehmop2wtb RUN.bind --params PARAMS.dat --mesh 12 12 1 --ff-only
Above 1 GB the converters ask before writing; --yes answers (batch jobs).
lowdin2wtb transforms a finished *_ff.bin: make that file here, then run lowdin2wtb (CPU) with --formfactor FILE_ff.bin.

CONVERTER: abacus2wtb, cp2k2wtb, gpaw2wtb, honpas2wtb-hsx, openmx2wtb, paoflow2wtb, pyscf2wtb (with --ff-method grid; its
default, analytic, stays on the CPU), siesta2wtb, siesta2wtb-hsx, wannier2wtb (with --ff-unk or --ff-load) and yaehmop2wtb.
The others do not integrate on a grid. Layers, chains and bulk. In a Python script that calls the export() of pyscf2wtb or
gpaw2wtb: import ff_gpu; gpaw2wtb.compute = ff_gpu.compute
Environment variables:
  FF_GPU_PYTHON=...    the Python with NumPy and PyTorch with CUDA [the one that runs this script, which needs what the
                       converter needs]
  FF_GPUS=0,1          the cards to use [0]
  FF_GPU_R=0,5,9       only these lattice vectors, without the final file (test)
  WTB_INTERFACES_HOME  where source/ with the converters is (set by the module) [the wtb_interfaces folder next to wantibexos]

Same pairs, boxes and Q as the CPU version, in single precision; pairs of weight 0 (ws_weights of wannier2wtb.py) are
skipped. Each finished lattice vector is kept in ff_parts_<key>/ of the current folder: run again to continue after a stop;
delete the folder when the file is done. The dipole check of wannier2wtb.py is not done here."""
import ast, hashlib, os, pickle, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
START = os.getcwd()                                          # --ff-only of some converters moves to a temporary folder
CHUNK = 2 ** 26                                              # complex numbers of one array on the card (512 MB)
CONVERTERS = ("abacus2wtb", "cp2k2wtb", "gpaw2wtb", "honpas2wtb-hsx", "openmx2wtb", "paoflow2wtb", "pyscf2wtb", "siesta2wtb",
              "siesta2wtb-hsx", "wannier2wtb", "yaehmop2wtb")
used = False


def part(folder, iR):
    return os.path.join(folder, "R{:04d}.npy".format(iR))


def worker(dev, folder, lat, M, spins, R, Qsets, weights, todo):
    """F of the lattice vectors todo, one file each: (nQ, n, m), the orbitals in the order of the groups"""
    import torch
    sys.path.insert(0, HERE)
    from wtb_formfactor import Grid, Group, _pair_region
    torch.set_num_threads(1)
    d = torch.device("cuda", dev)
    grid = Grid(lat, M)
    M = grid.M
    groups = []                                              # per spin component: (first orbital, Group, values on the card)
    for comp in spins:
        groups.append([])
        p = 0
        for index, centre, radius, lo, v in comp:            # lo None: periodic, v is one period from the grid index 0
            g = Group(index, centre, radius, lo=lo, values=v) if lo is not None else Group(index, centre, radius, full=v)
            t = torch.from_numpy(np.asarray(v, np.complex64)).to(d).reshape(len(v), -1, v.shape[3])
            groups[-1].append((p, g, t))
            p += len(index)
        norb = p
    index = np.concatenate([g.index for _, g, _ in groups[0]])
    # exp(2 pi i u n / M_i) for the grid indices -off..off of every box
    off = np.abs(np.asarray(R) * M).max(axis=0)
    off = off + np.max([np.abs(np.concatenate([lo, lo + sh])) for comp in groups for _, g, _ in comp for lo, sh in
                        [grid.box(g.centre, g.radius) if g.extended else (g.lo, np.array(g.values.shape[1:]))]],
                       axis=0).reshape(2, 3).max(axis=0) + 1

    def table(u, i):
        return torch.from_numpy(np.exp(2j * np.pi * np.outer(np.arange(-off[i], off[i]) / M[i], u)).astype(np.complex64)).to(d)

    q3 = np.unique(np.round(np.vstack([q for q, _ in Qsets])[:, 2], 12))
    E3 = table(q3, 2)
    sets, nQ = [], sum(len(q) for q, _ in Qsets)
    for q, c0 in Qsets:
        if len(q):
            (u1, i1), (u2, i2), (u3, i3) = (np.unique(np.round(q[:, i], 12), return_inverse=True) for i in range(3))
            idx = [torch.from_numpy(np.ravel(i)).to(d) for i in (i3, i2, i1)]
            sets.append((c0, len(q), table(u1, 0), table(u2, 1), torch.from_numpy(np.searchsorted(q3, u3)).to(d), idx))
    grown = max(max(len(q3), 1), max(e2.shape[1] * len(iz) for _, _, _, e2, iz, _ in sets))

    def on(g, t, lo, shape):
        """the values on the box (lo, shape): (n, L1 L2, L3)"""
        if g.extended:
            x, y, z = ((lo[i] + np.arange(shape[i])) % g.period[i] for i in range(3))
        else:
            x, y, z = (lo[i] - g.lo[i] + np.arange(shape[i]) for i in range(3))
        n2 = (g.period if g.extended else g.values.shape[1:])[1]
        rows = torch.from_numpy((x[:, None] * n2 + y).ravel()).to(d)
        if z[-1] - z[0] == len(z) - 1:                       # no wrap along z
            return t[:, :, z[0]:z[-1] + 1].index_select(1, rows)
        return t.index_select(1, rows).index_select(2, torch.from_numpy(z).to(d))

    t0, npair = time.time(), 0
    for num, iR in enumerate(todo):
        out = torch.zeros((norb, norb, nQ), dtype=torch.complex64, device=d)
        rc, shift = np.asarray(R[iR]) @ grid.lat, np.asarray(R[iR]) * M
        w = None if weights is None else weights[iR][np.ix_(index, index)]
        for comp in groups:
            for pa, A, ta in comp:
                for pb, B, tb in comp:
                    na, nb = len(A.index), len(B.index)
                    if w is not None and not w[pb:pb + nb, pa:pa + na].any():
                        continue
                    if np.linalg.norm(B.centre + rc - A.centre) >= A.radius + B.radius:
                        continue
                    if A.extended:
                        lo, shape = _pair_region(grid, A, B, B.centre + rc)
                    else:
                        lo = np.maximum(A.lo, B.lo + shift)
                        shape = np.minimum(A.lo + A.values.shape[1:], B.lo + shift + B.values.shape[1:]) - lo
                        if np.any(shape <= 0):
                            continue
                    lo, shape = [int(x) for x in lo], [int(x) for x in shape]
                    assert all(-off[i] <= lo[i] and lo[i] + shape[i] <= off[i] for i in range(3))
                    e3 = E3[lo[2] + off[2]:lo[2] + off[2] + shape[2]]
                    wA, wB = on(A, ta, lo, shape), on(B, tb, np.array(lo) - shift, shape)
                    step = max(1, CHUNK // (nb * shape[0] * max(shape[1] * max(shape[2], len(q3)), grown)))
                    for a in range(0, na, step):
                        rho = wA[a:a + step, None].conj() * wB[None]               # (a, nb, L1 L2, L3)
                        k = len(rho)
                        T = (rho.reshape(-1, shape[2]) @ e3).reshape(k * nb, shape[0], shape[1], -1)
                        for c0, nq, E1, E2, iz, idx in sets:
                            e1, e2 = (E[lo[i] + off[i]:lo[i] + off[i] + shape[i]] for i, E in ((0, E1), (1, E2)))
                            f = torch.einsum("pxzv,xu->pzvu", torch.einsum("pxyz,yv->pxzv", T[:, :, :, iz], e2), e1)
                            f = f[:, idx[0], idx[1], idx[2]].reshape(k, nb, nq).transpose(0, 1)
                            out[pb:pb + nb, pa + a:pa + a + k, c0:c0 + nq] += f * grid.dV
                    npair += 1
        F = out.permute(2, 0, 1).cpu().numpy()
        if w is not None:
            F = F * w.astype(np.float32)
        with open(part(folder, iR) + ".tmp", "wb") as f:
            np.save(f, F)
            f.flush()
            os.fsync(f.fileno())
        os.replace(part(folder, iR) + ".tmp", part(folder, iR))
        t = time.time() - t0
        print("GPU {}: {} of {} lattice vectors, {} pairs, {:.0f} s, {:.1f} ms/pair".format(
            dev, num + 1, len(todo), npair, t, 1e3 * t / max(npair, 1)), flush=True)


def compute_spins(writer, grid, spins, R, Qsets, weights=None, nproc=1, offsets=(0,), add=False):
    """in place of compute_spins of wannier2wtb.py: F summed over the spin components, times weights; offsets and add as in
    the compute of the other converters"""
    global used
    used = True
    comps = []
    for groups in spins:
        comps.append([])
        for g in groups:
            v, lo = getattr(g, "full", None), None
            if v is None:
                v = g.values
                if getattr(g, "periodic", None) is None:
                    lo = np.asarray(g.lo)
                elif not all(g.periodic) or np.any(g.lo):
                    raise SystemExit("ff_gpu.py: wannier2wtb.py needs --ff-unk or --ff-load here")
            comps[-1].append((list(g.index), np.asarray(g.centre), float(g.radius), lo, np.asarray(v)))
    R = np.asarray(R)
    key = hashlib.blake2b(open(os.path.abspath(__file__), "rb").read())
    for x in (grid.lat, grid.M, R, weights if weights is not None else 0, *(q for q, _ in Qsets)):
        key.update(np.ascontiguousarray(x))
    for index, centre, radius, lo, v in (g for comp in comps for g in comp):
        key.update(repr((index, centre.tolist(), radius, None if lo is None else lo.tolist(), v.shape, v.dtype.str)).encode())
        key.update(np.ascontiguousarray(v))
    folder = os.path.join(START, "ff_parts_" + key.hexdigest()[:12])
    os.makedirs(folder, exist_ok=True)
    test = os.environ.get("FF_GPU_R")
    want = [int(i) for i in test.split(",")] if test else range(len(R))
    todo = [i for i in want if not os.path.exists(part(folder, i))]
    gpus = [int(i) for i in os.environ.get("FF_GPUS", "0").split(",")]
    print("{}: {} lattice vectors done, {} to do on GPU {}".format(folder, len(want) - len(todo), len(todo), gpus), flush=True)
    jobs = []
    for i, g in enumerate(gpus):
        if todo[i::len(gpus)]:
            j = subprocess.Popen([os.environ.get("FF_GPU_PYTHON", sys.executable), os.path.abspath(__file__), "--worker"],
                                 stdin=subprocess.PIPE)
            jobs.append(j)
            try:
                with j.stdin as f:
                    pickle.dump((g, folder, grid.lat, grid.M, comps, R, Qsets, weights, todo[i::len(gpus)]), f, protocol=5)
            except BrokenPipeError:                          # it stopped; its message is on the screen
                pass
    if any([j.wait() for j in jobs]):
        raise SystemExit("a GPU process stopped (FF_GPU_PYTHON: a Python with NumPy and PyTorch with CUDA); run again to continue")
    if test:
        sys.exit("test: only the lattice vectors " + test)
    index = np.concatenate([g[0] for g in comps[0]])
    for iR in want:
        F = np.load(part(folder, iR))
        for o in offsets:
            ix = (slice(None), iR, (index + o)[:, None], index + o)
            writer.F[ix] = writer.F[ix] + F if add else F


def compute(writer, grid, groups, R, Qsets, offsets=(0,), add=False):
    """in place of compute of the converters"""
    compute_spins(writer, grid, [groups], R, Qsets, offsets=offsets, add=add)


def main():
    source = os.path.join(os.environ.get("WTB_INTERFACES_HOME", os.path.join(HERE, "..", "..", "wtb_interfaces")), "source")
    args = sys.argv[1:]
    name = args.pop(0).removesuffix(".py") if args else ""
    asked = {"-h", "--help"} & {name, *args}
    if asked:
        print(__doc__, flush=True)
        if name in asked:
            return
        print("\n\nThe options of {}:\n".format(name), flush=True)
    if name not in CONVERTERS:
        sys.exit("ff_gpu.py: the first argument is the converter of your files, one of {}{}; see --help".format(
            ", ".join(CONVERTERS), " (not {!r})".format(name) if name else ""))
    path = os.path.join(source, name + ".py")
    new = {"compute_spins": compute_spins, "dipole_check": lambda *a: None} if name == "wannier2wtb" else {"compute": compute}
    with open(path) as f:                                    # siesta2wtb.py runs at import: its compute is replaced in the source
        tree = ast.parse(f.read(), path)
    tree.body = [n for n in tree.body if not (isinstance(n, ast.FunctionDef) and n.name in new)]
    if not asked:
        print("ff_gpu.py: {} ({}), form factors on the GPU".format(name, path), flush=True)
    sys.argv = [path] + args
    sys.path.insert(0, source)
    try:
        exec(compile(tree, path, "exec"), dict(new, __name__="__main__", __file__=path))
    finally:
        if not used and not asked:
            print("ff_gpu.py: the GPU was not used (no form factors on a grid in this run)", file=sys.stderr)


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker(*pickle.load(sys.stdin.buffer))
    else:
        main()
