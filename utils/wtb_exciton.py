"""Read the BeXos BSE_WF_EXPORT stream and reconstruct a fixed-hole exciton.

Lengths are in angstroms, k and Q are Cartesian inverse angstroms. Lattice
vectors are rows. The orbital convention is exp(+i k.R), with no centre
phase in the basis transformation. See bse_tables.F90 and hamiltonians.F90.

WTBEXC01 is an unformatted Fortran stream without record markers. The
following arrays use NumPy C order, with the last index varying fastest.
Integers and reals occupy 4 bytes each in the writer's native byte order.
Complex values are pairs of reals (real part first).

    char[8]    WTBEXC01
    char[8]    DFT (1), system type (4), padding (3)
    int[9]     byte-order marker 1, Nx, Ny, Nz, Nv, Nc, Norb, first, last
    real       lattice[3,3] (rows), Q[3], centres[Norb,3], k[Nk,3]
    int        occ[2,Nk] (last occupied band at k and k+Q)
    complex    bands[Nk,Nv+Nc,Norb] (valence at k, conduction at k+Q)
    for each state from first through last, inclusive:
        int      one-based state index
        real     energy in eV
        complex  A[Nk,Nc,Nv]

Nk = Nx * Ny * Nz. The mesh runs fastest along the third reciprocal
vector. The centres are zero-filled when unavailable.
"""
from dataclasses import dataclass, replace
from itertools import product
from math import factorial, prod
from pathlib import Path
from typing import Callable

import numpy as np


@dataclass
class Exciton:
    state: int
    energy: float
    dft: str
    spin: str
    mesh: tuple
    lat: np.ndarray
    q: np.ndarray
    tau: np.ndarray
    k: np.ndarray
    occ: np.ndarray                 # (2,k), last occupied at k and k+Q
    bands: np.ndarray               # (k,v followed by c,orbital)
    a: np.ndarray                   # (k,c,v), as diagonalized


def read_exciton(path, state=None):
    """Map the shared band coefficients and read only the requested state."""
    with open(path, 'rb') as f:
        if f.read(8) != b'WTBEXC01':
            raise ValueError('real space needs exciton.bin or exciton_qN.bin from BSE_WF_EXPORT= T')
        model = f.read(8).decode('ascii').strip()
        endian = {b'\x01\0\0\0': '<', b'\0\0\0\x01': '>'}.get(f.read(4))
        if not endian or len(model) < 2:
            raise ValueError('invalid or truncated BeXos export')

        def read(dtype, *shape):
            data = np.fromfile(f, endian + dtype, count=prod(shape))
            if data.size != prod(shape):
                raise ValueError('truncated BeXos export')
            return data.reshape(shape)

        nx, ny, nz, nv, nc, n, first, last = map(int, read('i4', 8))
        mesh = nx, ny, nz
        nk = prod(mesh)
        if min(nx, ny, nz, nv, nc, first) < 1 or n < nv+nc or not first <= last <= nk*nv*nc:
            raise ValueError('invalid dimensions in BeXos export')
        state = first if state is None else state
        if not first <= state <= last:
            raise ValueError(f'state {state} outside exported range {first}..{last}')
        band_bytes = 8*nk*(nv+nc)*n
        record = 8 + 8*nk*nv*nc
        size = f.tell() + 48 + 12*n + 20*nk + band_bytes + record*(last-first+1)
        if Path(path).stat().st_size != size:
            raise ValueError('incorrect BeXos export size (incomplete calculation?)')
        lat = read('f4', 3, 3).astype(float)
        q = read('f4', 3).astype(float)
        tau = read('f4', n, 3).astype(float)
        k = read('f4', nk, 3).astype(float)
        occ = read('i4', 2, nk)
        bands = np.memmap(path, endian+'c8', 'r', offset=f.tell(), shape=(nk, nv+nc, n))
        f.seek(band_bytes + record*(state-first), 1)
        if read('i4', 1)[0] != state:
            raise ValueError('wrong state index in BeXos export')
        energy = float(read('f4', 1)[0])
        a = read('c8', nk, nc, nv).astype(complex)
    if not np.isfinite(energy) or not np.isfinite(a).all():
        raise ValueError('nonfinite exciton energy or amplitudes')
    return Exciton(state, energy, model[0], model[1:], mesh, lat, q, tau, k, occ, bands, a)


def reciprocal(ex, transition=None):
    """Per-k probability or a single complex amplitude (absolute V,C labels)."""
    if transition is None:
        return np.sum(np.abs(ex.a)**2, axis=(1, 2))
    v, c = transition
    nk, nc, nv = ex.a.shape
    iv = v - ex.occ[0] + nv - 1
    ic = c - ex.occ[1] - 1
    keep = (iv >= 0) & (iv < nv) & (ic >= 0) & (ic < nc)
    if not keep.any():
        raise ValueError('transition outside the BSE band window')
    out = np.zeros(nk, complex)
    out[keep] = ex.a[keep, ic[keep], iv[keep]]
    return out


def check_geometry(ex, lat, tau):
    if not np.allclose(lat, ex.lat, atol=2e-5, rtol=2e-6):
        raise ValueError('basis lattice differs from the BeXos lattice')
    if np.shape(tau) != ex.tau.shape or not np.isfinite(tau).all():
        raise ValueError('wrong number of orbitals or invalid centres')
    if np.any(ex.tau) and not np.allclose(tau, ex.tau, atol=2e-4, rtol=2e-6):
        raise ValueError('basis centres or orbital order differ from the BeXos calculation')


@dataclass
class Group:
    """One atom or Wannier function. Support bounds in lattice coordinates."""
    orbitals: np.ndarray            # indices in the model
    low: np.ndarray
    high: np.ndarray
    evaluate: Callable              # fractional coordinates -> (points,spin components,orbitals)


def siesta_basis(ex, fdf):
    """The sisl orbitals in the order of siesta2wtb.py, times its (-1)^m (px ~ +x)."""
    if ex.dft != 'S' or ex.spin not in ('NP', 'SP', 'SOC', 'NC'):
        raise ValueError('--siesta needs a DFT=S model from siesta2wtb.py')
    import sisl
    geom = sisl.get_sile(str(fdf)).read_geometry()
    if any(o.R <= 0 or not hasattr(o, 'psi') for atom in geom.atoms for o in atom.orbitals):
        raise ValueError('SIESTA numerical orbitals missing. Put *.ion.xml or *.ion.nc beside the FDF')
    nspin = 1 if ex.spin == 'NP' else 2
    tau = np.repeat(geom.xyz, [len(a.orbitals) for a in geom.atoms], axis=0)
    check_geometry(ex, geom.cell, np.tile(tau, (nspin, 1)))
    inv = np.linalg.inv(ex.lat)
    groups = []
    start = 0
    for xyz, atom in zip(geom.xyz, geom.atoms):
        orbitals = atom.orbitals
        radius = max(o.R for o in orbitals)
        centre = xyz @ inv
        half = radius * np.linalg.norm(inv, axis=0)

        def evaluate(frac, xyz=xyz, orbitals=orbitals):
            r = frac @ ex.lat - xyz
            values = np.column_stack([(-1)**o.m * o.psi(r) for o in orbitals])
            return np.stack([np.kron(np.eye(nspin)[s], values) for s in range(nspin)], axis=1)

        first = np.arange(start, start+len(orbitals))
        groups.append(Group(np.concatenate([first+s*len(tau) for s in range(nspin)]),
                            centre-half, centre+half, evaluate))
        start += len(orbitals)
    return groups, nspin


def orbital_basis(ex, path):
    """(ex, groups, nspin) from the orbital file of the converters: *_orb.npz (radial functions,
    wtb_orbitals.py) or *_wf.bin (functions on a grid, wannier2wtb.py --ff-save). For a Loewdin
    model ex is returned with its bands in the atomic orbitals."""
    with open(path, 'rb') as f:
        magic = f.read(8)
    if magic == b'WTBWF001':
        return (ex, *grid_basis(ex, path))
    if magic[:2] != b'PK':
        raise ValueError(f'{path} is not an orbital file (*_orb.npz or *_wf.bin)')
    return radial_basis(ex, path)


def radial_basis(ex, path):
    from scipy.interpolate import CubicSpline
    from scipy.special import lpmv
    with np.load(path) as z:
        o = {k: z[k] for k in z.files}
    if int(o['format']) != 1:
        raise ValueError('orbital file of a newer format')
    kind, spin = str(o['kind']), ex.spin.upper()
    if kind != ('SOC' if spin == 'NC' else spin):
        raise ValueError(f'the orbital file is of a {kind} model, the exciton of a {ex.spin} one')
    tau, loewdin = o['tau'], 'T' in o
    if loewdin != (ex.dft == 'W'):
        raise ValueError('the exciton is of a DFT=W model: use the orbital file of lowdin2wtb.py' if ex.dft == 'W'
                         else 'the orbital file is of a Loewdin model (DFT=W), the exciton is not')
    if loewdin:
        try:                                # BSE_CENTER_FILE has the centres or only the atoms
            check_geometry(ex, o['lat'], o['centres'])
        except ValueError:
            check_geometry(ex, o['lat'], o['atoms'])
        nv = ex.a.shape[2]
        bands = np.empty(ex.bands.shape, complex)
        for sl, k in ((slice(0, nv), ex.k), (slice(nv, None), ex.k+ex.q)):
            t = np.tensordot(np.exp(1j*(k @ (o['T_R'] @ ex.lat).T)), o['T'], 1)
            bands[:, sl] = np.einsum('kij,kbj->kbi', t, ex.bands[:, sl])
        ex = replace(ex, bands=bands, tau=tau)
    else:
        check_geometry(ex, o['lat'], tau)
    nspin = 1 if kind == 'NP' else 2
    start = o['start']
    tables = [(CubicSpline(o['r'][a:b], o['f'][a:b]), o['r'][b-1]) for a, b in zip(start[:-1], start[1:])]
    inv = np.linalg.inv(ex.lat)

    def harmonic(l, m, cos, phi):           # sign of the names of basis_set-*: px ~ +x
        a = abs(m)
        y = (-1)**a * np.sqrt((2*l+1)/(4*np.pi)*factorial(l-a)/factorial(l+a)) * lpmv(a, l, cos)
        return y if m == 0 else np.sqrt(2)*y*(np.cos(a*phi) if m > 0 else np.sin(a*phi))

    groups = []
    for xyz in np.unique(tau, axis=0):
        orbitals = np.flatnonzero(np.all(tau == xyz, axis=1))
        half = max(tables[t][1] for t in o['table'][orbitals])*np.linalg.norm(inv, axis=0)

        def evaluate(frac, xyz=xyz, orbitals=orbitals):
            v = frac @ ex.lat - xyz
            r = np.linalg.norm(v, axis=1)
            cos = np.divide(v[:, 2], r, out=np.ones_like(r), where=r > 0)
            phi = np.arctan2(v[:, 1], v[:, 0])
            radial, angular = {}, {}
            out = np.zeros((len(r), nspin, len(orbitals)))
            for j, i in enumerate(orbitals):
                t, lm = int(o['table'][i]), (int(o['l'][i]), int(o['m'][i]))
                if t not in radial:
                    spline, cut = tables[t]
                    radial[t] = np.where(r <= cut, spline(np.maximum(r, spline.x[0])), 0.)
                if lm not in angular:
                    angular[lm] = harmonic(*lm, cos, phi)
                out[:, o['spin'][i], j] = radial[t]*angular[lm]
            return out

        groups.append(Group(orbitals, xyz @ inv-half, xyz @ inv+half, evaluate))
    return ex, groups, nspin


def grid_basis(ex, path):
    """Functions on the grid of the supercell of the k mesh (wannier2wtb.py, paoflow2wtb.py). They
    have its period: each one is taken in the period around its centre. The far tails are cut."""
    with open(path, 'rb') as f:
        f.seek(8)
        n, ns, *v = map(int, np.fromfile(f, '<i4', 8))
        f.seek(32, 1)
        head = np.fromfile(f, '<f8', 9+4*n)
        offset = f.tell()
    if n != len(ex.tau) or ns != (2 if ex.spin.upper() == 'SOC' else 1) or ex.spin.upper() == 'SP':
        raise ValueError(f'the file has {n} functions of {ns} spin components, the exciton is of a {ex.spin} '
                         f'model of {len(ex.tau)} orbitals')
    mesh, per_cell = np.array(v[:3]), np.array(v[3:])
    size = mesh*per_cell
    lat, tau = head[:9].reshape(3, 3), head[9:9+3*n].reshape(n, 3)
    if not np.allclose(lat, ex.lat, atol=2e-5, rtol=2e-6):
        raise ValueError('basis lattice differs from the BeXos lattice')
    d = (tau-ex.tau) @ np.linalg.inv(lat)
    # a direction with a single k point is left out: Wannier90's _r.dat can have a wrong centre there
    d = np.linalg.norm(((d-np.rint(d))*(mesh > 1)) @ lat, axis=1).max()
    if np.any(ex.tau) and d > .05:
        raise ValueError(f'the centres of the functions are up to {d:.2f} A away from those of the exciton: '
                         'they are of another wannierization')
    w = np.memmap(path, '<c8', 'r', offset=offset, shape=(n, ns, *size))
    groups = []
    for m, centre in enumerate(tau @ np.linalg.inv(lat)):
        values = np.array(w[m])
        lo, count = np.round(centre*per_cell).astype(int) - size//2, size.copy()
        weight = np.sum(np.abs(values)**2, axis=0)
        for j in range(3):                  # keep the box outside which each side has 1e-6 of the norm
            side = np.take(weight.sum(axis=tuple({0, 1, 2}-{j})), (lo[j]+np.arange(size[j])) % size[j])
            inside = np.cumsum(side)/side.sum()
            a, b = np.searchsorted(inside, [1e-6, 1-1e-6])
            if b-a+2 < size[j]:
                lo[j], count[j] = lo[j]+max(a-1, 0), b-a+2
            values = np.take(values, (lo[j]+np.arange(count[j]+1)) % size[j], axis=j+1)

        def evaluate(frac, lo=lo, values=values):
            x = frac*per_cell-lo
            i0 = np.clip(np.floor(x).astype(int), 0, np.array(values.shape[1:])-2)
            x = x-i0
            out = np.zeros((ns, len(x)), complex)
            for corner in product((0, 1), repeat=3):
                i = i0+corner
                out += np.prod(np.where(corner, x, 1-x), axis=1)*values[:, i[:, 0], i[:, 1], i[:, 2]]
            return out.T[:, :, None]

        groups.append(Group(np.array([m]), lo/per_cell, (lo+count)/per_cell-1e-9, evaluate))
    return groups, ns


def wannier_centres(ex, path):
    """Embedded centres or the diagonal at R=0 from a separate position file."""
    if ex.dft != 'W':
        raise ValueError('site probabilities require orthonormal Wannier orbitals (DFT=W)')
    if path is None:
        if not np.any(ex.tau):
            raise ValueError('no embedded Wannier centres. Supply --centres seed.wout or seed_r.dat')
        return ex.tau
    import wannier2wtb as w90
    lat = ex.lat
    if str(path).endswith('.wout'):
        lat, tau, _, _ = w90.read_wout(path)
    else:
        # Read just the diagonal, even when the full matrix is very large.
        with open(path) as f:
            f.readline()
            if int(f.readline()) != len(ex.tau):
                raise ValueError('wrong number of Wannier centres')
            f.readline()
            tau = np.full_like(ex.tau, np.nan)
            for line in f:
                row = line.split()
                if row[:3] == ['0', '0', '0'] and row[3] == row[4]:
                    tau[int(row[3])-1] = [float(x) for x in row[5:11:2]]
    check_geometry(ex, lat, tau)
    return tau


def wannier_basis(ex, seed):
    """Restore phases and normalizations using the form-factor converter."""
    if ex.dft != 'W' or ex.spin != 'NP':
        raise ValueError('Wannier XSF reconstruction requires real, non-spinor DFT=W functions')
    from scipy.ndimage import map_coordinates
    import wannier2wtb as w90

    seed = str(seed)
    lat, tau, spreads, nk = w90.read_wout(seed+'.wout')
    check_geometry(ex, lat, tau)
    rdat = w90.read_rdat(seed+'_r.dat')
    if not all((0, 0, 0, i, i) in rdat for i in range(1, len(tau)+1)):
        raise ValueError('incomplete Wannier90 position matrix')
    diag = np.array([rdat[0, 0, 0, i, i].real for i in range(1, len(tau)+1)])
    if not np.allclose(diag, tau, atol=2e-4, rtol=2e-6):
        raise ValueError('Wannier90 centres in .wout and _r.dat disagree')
    plots, grid, norms = w90.plotted_groups(seed, lat, tau, 5*np.sqrt(spreads), nk)
    if not np.all(np.isfinite(norms) & (norms > 0)):
        raise ValueError('empty or invalid Wannier90 plot')
    # A plot may contain repeated copies when the plotting supercell
    # exceeds the Wannierization mesh, especially for slab calculations.
    periods = grid.M * nk if nk else ()
    for g in plots:
        for j, period in enumerate(periods):
            if g.values.shape[j+1] < period:
                continue
            lo = round((g.centre @ np.linalg.inv(lat))[j]*grid.M[j]) - period//2
            idx = (lo - g.lo[j] + np.arange(period)) % period
            g.values = np.take(g.values, idx, axis=j+1)
            g.lo[j] = lo
            g.periodic[j] = True
            g.period[j] = period
        g.values /= np.sqrt(np.sum(g.values**2)*grid.dV)
    try:
        with np.errstate(invalid='raise', divide='raise'):
            _, checks = w90.fix_phases(grid, plots, rdat)
    except (FloatingPointError, SystemExit) as exc:
        raise ValueError(f'cannot recover relative Wannier phases from _r.dat ({exc})') from exc
    for key, scale in checks:
        m, n = key[3:]
        r = w90.pair_dipole(grid, plots[m-1], plots[n-1], np.array(key[:3]))
        if not np.isfinite(scale) or np.linalg.norm(r-rdat[key]) > .1*np.linalg.norm(rdat[key]):
            raise ValueError(f'Wannier dipole {key} disagrees with _r.dat. Check the grid, window and gauge')
    groups = []
    for m, g in enumerate(plots):
        # Exactly one translated copy per lattice vector. Interpolate to
        # zero at the window edge rather than periodically repeating tails.
        def evaluate(frac, g=g):
            xyz = (frac*grid.M-g.lo).T
            return map_coordinates(g.values[0], xyz, order=1, mode='grid-constant')[:, None, None]

        groups.append(Group(np.array([m]), (g.lo-1)/grid.M,
                            (g.lo+g.values.shape[1:])/grid.M, evaluate))
    return groups, 1


def samples(groups, frac):
    """Yield only translated orbitals whose support meets these points."""
    lower, upper = frac.min(axis=0), frac.max(axis=0)
    for g in groups:
        lo = np.ceil(lower-g.high).astype(int)
        hi = np.floor(upper-g.low).astype(int)
        for cell in product(*(range(a, b+1) for a, b in zip(lo, hi))):
            idx = np.flatnonzero(np.all((frac >= g.low+cell) & (frac <= g.high+cell), axis=1))
            if idx.size:
                yield cell, g.orbitals, idx, g.evaluate(frac[idx]-cell)


def hole_bloch(ex, groups, nspin, hole):
    """Valence states at r_h, with the common 1/sqrt(Nk) left out."""
    frac = np.asarray(hole).reshape(1, 3) @ np.linalg.inv(ex.lat)
    phi = np.zeros((len(ex.k), nspin, len(ex.tau)), complex)
    for cell, orb, _, values in samples(groups, frac):
        phi[:, :, orb] += np.exp(1j * (ex.k @ (cell @ ex.lat)))[:, None, None] * values
    result = np.einsum('kva,kha->kvh', ex.bands[:, :ex.a.shape[2]], phi)
    if not np.any(result):
        raise ValueError('zero valence amplitude at the hole. Choose a point away from nodes or vacuum')
    return result


def electron_coefficients(ex, hole):
    """Fourier coefficients (mesh,hole spin,orbital) for an electron given a hole (k,v,hole spin).

    Use the solver's uniform mesh order. The inverse FFT supplies both
    1/sqrt(Nk) factors. The k offset and Q enter at the actual image R.
    """
    nk, nc, nv = ex.a.shape
    grid = np.indices(ex.mesh).reshape(3, nk).T / ex.mesh
    if not np.allclose((ex.k-ex.k[0]) @ ex.lat.T, 2*np.pi*grid, atol=3e-5, rtol=0):
        raise ValueError('unexpected k mesh or ordering')
    weights = np.einsum('kcv,kvh->kch', ex.a, hole.conj())
    coeff = np.einsum('kch,kca->kha', weights, ex.bands[:, nv:])
    if not np.isfinite(coeff).all() or not np.any(coeff):
        raise ValueError('zero or invalid amplitude for this hole and state')
    return np.fft.ifftn(coeff.reshape(ex.mesh + coeff.shape[1:]), axes=(0, 1, 2))


def real_space(ex, groups, coeff, points):
    """Complex psi at Cartesian points, final axes (hole spin,electron spin)."""
    frac = np.asarray(points).reshape(-1, 3) @ np.linalg.inv(ex.lat)
    nh = coeff.shape[3]
    out = np.zeros((len(frac), nh, nh), complex)
    for cell, orb, idx, values in samples(groups, frac):
        d = coeff[tuple(np.mod(cell, ex.mesh))][:, orb]
        phase = np.exp(1j * ((cell @ ex.lat) @ (ex.k[0]+ex.q)))
        out[idx] += phase * np.einsum('ha,pea->phe', d, values)
    return out


def site_weights(ex, centres, orbital):
    """Pin orbital (one-based) in cell zero, sum electron weights at each centre."""
    if ex.dft != 'W' or not 1 <= orbital <= len(centres):
        raise ValueError(f'choose a DFT=W hole orbital from 1 to {len(centres)}')
    hole = ex.bands[:, :ex.a.shape[2], orbital-1, None]
    coeff = electron_coefficients(ex, hole)
    cells = np.indices(ex.mesh).reshape(3, -1).T - np.array(ex.mesh)//2
    d = coeff[tuple((cells % ex.mesh).T)][:, 0]
    xyz = (cells @ ex.lat)[:, None, :] + centres
    xyz, index = np.unique(np.round(xyz.reshape(-1, 3), 7), axis=0, return_inverse=True)
    weights = np.bincount(index.ravel(), weights=(np.abs(d)**2).ravel())
    return xyz, weights / weights.sum()
