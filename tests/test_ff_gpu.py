"""utils/ff_gpu.py against the CPU compute of utils/wtb_formfactor.py on random functions: confined and periodic groups of
several orbitals, R and Q in the three directions, spin offsets, weights, sum of components, and resuming.
    [FF_GPU_PYTHON=/path/to/python-with-torch] python3 tests/test_ff_gpu.py        (needs an NVIDIA GPU)"""
import os, sys, tempfile
import numpy as np
work = tempfile.TemporaryDirectory()
os.chdir(work.name)                                          # before the import: ff_parts_* goes to the current folder
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "utils"))
import ff_gpu, wtb_formfactor as wff

rng = np.random.default_rng(1)
lat = np.array([[3.0, 0.2, 0.0], [-1.4, 2.7, 0.1], [0.3, 0.0, 4.0]])
grid = wff.Grid(lat, [12, 11, 15])
R = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 2) for k in (-1, 0, 1)])
Qsets = [(np.array([(i / 3, j / 4 - 1, k / 5) for i in range(3) for j in range(4) for k in range(5)]), 0),
         (rng.integers(-3, 4, (20, 3)).astype(float), 60)]
centres = [((0.1, 0.2, 0.3), 2.1, 3), ((1.2, 1.0, 2.5), 1.7, 4)]


class Writer:
    def __init__(self, n):
        self.F = np.zeros((80, len(R), n, n), np.complex64)


def confined():
    out, first = [], 0
    for c, r, n in centres:
        lo, sh = grid.box(c, r)
        out.append(wff.Group(range(first, first + n), c, r, lo=lo, values=rng.normal(size=(n, *sh)).astype(np.float32)))
        first += n
    return out


def periodic():
    out, first, D = [], 0, grid.M * (3, 2, 2)
    for c, r, n in centres:
        full = (rng.normal(size=(n, *D)) + 1j * rng.normal(size=(n, *D))).astype(np.complex64)
        out.append(wff.Group(range(first, first + n), c, r, full=full))
        first += n
    return out


def check(name, gpu, cpu):
    e = abs(gpu.F - cpu.F).max() / abs(cpu.F).max()
    print("{:28s} max |dF| / max |F| = {:.1e}".format(name, e))
    assert abs(cpu.F).max() > 0 and e < 1e-5, name


for name, make in (("confined, two spin blocks", confined), ("periodic, two spin blocks", periodic)):
    groups, a, b = make(), Writer(14), Writer(14)
    ff_gpu.compute(a, grid, groups, R, Qsets, offsets=(0, 7))
    wff.compute(b, grid, groups, R, Qsets, offsets=(0, 7))
    check(name, a, b)
two, weights = [periodic(), periodic()], rng.integers(0, 3, (len(R), 7, 7)) / 2
a, b, c = Writer(7), Writer(7), Writer(7)
for groups in two:
    t = Writer(7)
    wff.compute(t, grid, groups, R, Qsets)
    b.F += t.F
    ff_gpu.compute(a, grid, groups, R, Qsets, add=True)
check("sum of components (add)", a, b)
ff_gpu.compute_spins(c, grid, two, R, Qsets, weights)
b.F *= weights.astype(np.float32)
check("components, weights", c, b)
folder = max((f for f in os.listdir(".") if f.startswith("ff_parts_")), key=os.path.getmtime)
kept = ff_gpu.part(folder, 5)
t = os.path.getmtime(kept)
os.remove(ff_gpu.part(folder, 3))
c = Writer(7)
ff_gpu.compute_spins(c, grid, two, R, Qsets, weights)
check("resumed", c, b)
assert os.path.getmtime(kept) == t, "resume repeated a finished lattice vector"
os.chdir("/")
print("OK")
