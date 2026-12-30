"""ff_gpu.py: the form factors (BSE_FF) of wannier2wtb.py computed on NVIDIA GPUs, for layers in the plane of a1 and a2.

    module load wtb_interfaces
    python3 utils/ff_gpu.py SEEDNAME --ff-only --mesh NGX NGY NGZ --ff-load --yes

Run it in the folder of the Wannier90 files; it writes SEEDNAME_ff.bin. It takes the options of wannier2wtb.py, with one of
  --ff-load            the Wannier functions from SEEDNAME_wf.bin (written by wannier2wtb.py --ff-unk --ff-save)
  --ff-unk             the Wannier functions from the UNK files and SEEDNAME.chk
Environment variables:
  FF_GPUS=0,1          the cards to use [0]
  FF_GPU_R=0,5,9       only these lattice vectors, without the final file (test)
  WTB_INTERFACES_HOME  where source/wannier2wtb.py is (set by the module) [the wtb_interfaces folder next to wantibexos]

Python needs NumPy and PyTorch with CUDA. Same pairs, boxes and Q as the CPU version; pairs of weight 0 (ws_weights) are
skipped. Each finished lattice vector is kept in ff_parts_<key>/: run again to continue after a stop; delete the folder
when the file is done. The dipole check of wannier2wtb.py is not done here."""
import hashlib, multiprocessing, os, sys, time
import numpy as np
if __name__ == "__main__" and {"-h", "--help"} & set(sys.argv[1:]):
    print(__doc__ + "\n\nThe options of wannier2wtb.py:\n", flush=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("WTB_INTERFACES_HOME", os.path.join(HERE, "..", "..", "wtb_interfaces")), "source"))
import wannier2wtb as w


def part(folder, iR):
    return os.path.join(folder, "R{:04d}.npy".format(iR))


def worker(dev, folder, nQ, grid, spins, R, Qsets, weights, todo):
    import torch                                             # after the fork: CUDA does not survive it
    torch.set_num_threads(1)
    d = torch.device("cuda", dev)
    N = np.array(spins[0][0].values.shape[1:])               # points of the supercell
    norb = len(spins[0])
    # (Nx Ny, Nz): the box is a choice of rows in x, y and a mask of the phases in z
    vals = [[torch.from_numpy(np.asarray(g.values[0], np.complex64)).to(d).reshape(-1, int(N[2])) for g in groups] for groups in spins]

    def table(u, i, n):                                      # exp(2 pi i u n / M_i)
        return torch.from_numpy(np.exp(2j * np.pi * np.outer(n / grid.M[i], u)).astype(np.complex64)).to(d)

    off = 3 * N                                              # the x and y tables start at the grid index -off
    q3 = np.unique(np.round(np.vstack([q for q, _ in Qsets])[:, 2], 12))
    E3 = table(q3, 2, np.arange(N[2]))
    sets = []
    for q, c0 in Qsets:
        if len(q):
            (u1, i1), (u2, i2), (u3, i3) = (np.unique(np.round(q[:, i], 12), return_inverse=True) for i in range(3))
            idx = [torch.from_numpy(np.ravel(i)).to(d) for i in (i3, i2, i1)]
            sets.append((c0, len(q), table(u1, 0, np.arange(-off[0], off[0])), table(u2, 1, np.arange(-off[1], off[1])),
                         torch.from_numpy(np.searchsorted(q3, u3)).to(d), idx))
    masks = {}

    def zphase(lo, n):
        if (lo, n) not in masks:
            j = torch.from_numpy((lo + np.arange(n)) % N[2]).to(d)
            masks[lo, n] = torch.zeros_like(E3).index_copy_(0, j, E3[j])
        return masks[lo, n]

    def rows(lo, shape):
        x, y = ((lo[i] + np.arange(shape[i])) % N[i] for i in (0, 1))
        return torch.from_numpy((x[:, None] * N[1] + y).ravel()).to(d)

    t0, npair = time.time(), 0
    for num, iR in enumerate(todo):
        out = torch.zeros((norb, norb, nQ), dtype=torch.complex64, device=d)
        rc, shift = np.asarray(R[iR]) @ grid.lat, np.asarray(R[iR]) * grid.M
        for groups, vs in zip(spins, vals):
            for m, (A, vA) in enumerate(zip(groups, vs)):
                for n, (B, vB) in enumerate(zip(groups, vs)):
                    if weights is not None and not weights[iR, n, m]:
                        continue
                    if np.linalg.norm(B.centre + rc - A.centre) >= A.radius + B.radius:
                        continue
                    lo, shape = (tuple(int(x) for x in v) for v in w._pair_region(grid, A, B, B.centre + rc))
                    assert all(-off[i] <= lo[i] and lo[i] + shape[i] <= off[i] for i in (0, 1))
                    rho = vA[rows(lo, shape)].conj_physical_().mul_(vB[rows(lo - shift, shape)])
                    T = (rho @ zphase(lo[2], shape[2])).reshape(shape[0], shape[1], -1)
                    for c0, nq, E1, E2, iz, idx in sets:
                        e1, e2 = (E[lo[i] + off[i]:lo[i] + off[i] + shape[i]] for i, E in ((0, E1), (1, E2)))
                        f = torch.einsum("xzv,xu->zvu", torch.einsum("xyz,yv->xzv", T[:, :, iz], e2), e1)
                        out[n, m, c0:c0 + nq] += f[idx[0], idx[1], idx[2]] * grid.dV
                    npair += 1
        F = out.permute(2, 0, 1).cpu().numpy()
        if weights is not None:
            F = F * weights[iR].astype(np.float32)
        with open(part(folder, iR) + ".tmp", "wb") as f:
            np.save(f, F)
            f.flush()
            os.fsync(f.fileno())
        os.replace(part(folder, iR) + ".tmp", part(folder, iR))
        t = time.time() - t0
        print("GPU {}: {} of {} lattice vectors, {} pairs, {:.0f} s, {:.1f} ms/pair".format(
            dev, num + 1, len(todo), npair, t, 1e3 * t / max(npair, 1)), flush=True)


def compute_spins(writer, grid, spins, R, Qsets, weights=None, nproc=1):
    flat = [g for groups in spins for g in groups]
    N = np.array(flat[0].values.shape[1:])
    q3 = np.vstack([q for q, _ in Qsets])[:, 2] * (N[2] // grid.M[2])
    if not all(all(g.periodic) and g.values.shape == (1, *N) and not g.lo.any() for g in flat):
        raise SystemExit("ff_gpu.py is for --ff-unk / --ff-load")
    if np.any(np.asarray(R)[:, 2]) or np.abs(q3 - np.round(q3)).max() > 1e-9:
        raise SystemExit("ff_gpu.py is for layers in the plane of a1 and a2; use wannier2wtb.py")
    key = hashlib.sha256(open(os.path.abspath(__file__), "rb").read())
    for x in (grid.lat, grid.M, R, weights if weights is not None else 0, *(q for q, _ in Qsets)):
        key.update(np.ascontiguousarray(x).tobytes())
    for g in flat:
        key.update(g.centre.tobytes() + np.float64(g.radius).tobytes() + g.values[0, ::29, ::31, ::7].tobytes())
    folder = "ff_parts_" + key.hexdigest()[:12]
    os.makedirs(folder, exist_ok=True)
    test = os.environ.get("FF_GPU_R")
    want = [int(i) for i in test.split(",")] if test else range(len(R))
    todo = [i for i in want if not os.path.exists(part(folder, i))]
    gpus = [int(i) for i in os.environ.get("FF_GPUS", "0").split(",")]
    print("{}: {} lattice vectors done, {} to do on GPU {}".format(folder, len(want) - len(todo), len(todo), gpus), flush=True)
    fork = multiprocessing.get_context("fork")
    jobs = [fork.Process(target=worker, args=(g, folder, writer.shape[0], grid, spins, R, Qsets, weights, todo[i::len(gpus)]))
            for i, g in enumerate(gpus) if todo[i::len(gpus)]]
    for j in jobs:
        j.start()
    for j in jobs:
        j.join()
    if any(j.exitcode for j in jobs):
        raise SystemExit("a GPU process stopped; run again to continue")
    if test:
        sys.exit("test: only the lattice vectors " + test)
    for iR in want:
        writer.F[:, iR] = np.load(part(folder, iR))


if __name__ == "__main__":
    w.compute_spins = compute_spins
    w.dipole_check = lambda *a: None                         # minutes on one core; run it apart
    sys.exit(w.main())
