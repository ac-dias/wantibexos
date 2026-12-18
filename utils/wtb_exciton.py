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
from dataclasses import dataclass
from itertools import product
from math import prod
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
    orbitals: slice
    low: np.ndarray
    high: np.ndarray
    evaluate: Callable              # fractional coordinates -> (points,orbitals)


def siesta_basis(ex, fdf):
    """Use the same sisl orbitals and atom order as siesta2wtb.py."""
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
            return np.column_stack([o.psi(r) for o in orbitals])

        stop = start + len(orbitals)
        groups.append(Group(slice(start, stop), centre-half, centre+half, evaluate))
        start = stop
    return groups, nspin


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
    import wtb_formfactor as wff

    seed = str(seed)
    lat, tau, spreads, nk = w90.read_wout(seed+'.wout')
    check_geometry(ex, lat, tau)
    rdat = w90.read_rdat(seed+'_r.dat')
    if not all((0, 0, 0, i, i) in rdat for i in range(1, len(tau)+1)):
        raise ValueError('incomplete Wannier90 position matrix')
    diag = np.array([rdat[0, 0, 0, i, i].real for i in range(1, len(tau)+1)])
    if not np.allclose(diag, tau, atol=2e-4, rtol=2e-6):
        raise ValueError('Wannier90 centres in .wout and _r.dat disagree')
    plots, grid, norms = w90.plotted_groups(wff, seed, lat, tau, 5*np.sqrt(spreads), nk)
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
            _, checks = w90.fix_phases(wff, grid, plots, rdat)
    except (FloatingPointError, SystemExit) as exc:
        raise ValueError(f'cannot recover relative Wannier phases from _r.dat ({exc})') from exc
    for key, scale in checks:
        m, n = key[3:]
        r = w90.pair_dipole(wff, grid, plots[m-1], plots[n-1], np.array(key[:3]))
        if not np.isfinite(scale) or np.linalg.norm(r-rdat[key]) > .1*np.linalg.norm(rdat[key]):
            raise ValueError(f'Wannier dipole {key} disagrees with _r.dat. Check the grid, window and gauge')
    groups = []
    for m, g in enumerate(plots):
        # Exactly one translated copy per lattice vector. Interpolate to
        # zero at the window edge rather than periodically repeating tails.
        def evaluate(frac, g=g):
            xyz = (frac*grid.M-g.lo).T
            return map_coordinates(g.values[0], xyz, order=1, mode='grid-constant')[:, None]

        groups.append(Group(slice(m, m+1), (g.lo-1)/grid.M,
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
    phi = np.zeros((len(ex.k), len(ex.tau)//nspin), complex)
    for cell, sl, _, values in samples(groups, frac):
        phi[:, sl] += np.exp(1j * (ex.k @ (cell @ ex.lat)))[:, None] * values
    nv = ex.a.shape[2]
    v = ex.bands[:, :nv].reshape(len(ex.k), nv, nspin, -1)
    result = np.einsum('kvha,ka->kvh', v, phi)
    if not np.any(result):
        raise ValueError('zero valence amplitude at the hole. Choose a point away from nodes or vacuum')
    return result


def electron_coefficients(ex, hole, nspin=1):
    """Fourier coefficients for an electron given a hole (k,v,hole spin).

    Use the solver's uniform mesh order. The inverse FFT supplies both
    1/sqrt(Nk) factors. The k offset and Q enter at the actual image R.
    """
    nk, nc, nv = ex.a.shape
    grid = np.indices(ex.mesh).reshape(3, nk).T / ex.mesh
    if not np.allclose((ex.k-ex.k[0]) @ ex.lat.T, 2*np.pi*grid, atol=3e-5, rtol=0):
        raise ValueError('unexpected k mesh or ordering')
    weights = np.einsum('kcv,kvh->kch', ex.a, hole.conj())
    c = ex.bands[:, nv:].reshape(nk, nc, nspin, -1)
    coeff = np.einsum('kch,kcea->khea', weights, c)
    if not np.isfinite(coeff).all() or not np.any(coeff):
        raise ValueError('zero or invalid amplitude for this hole and state')
    return np.fft.ifftn(coeff.reshape(ex.mesh + coeff.shape[1:]), axes=(0, 1, 2))


def real_space(ex, groups, coeff, points):
    """Complex psi at Cartesian points, final axes (hole spin,electron spin)."""
    frac = np.asarray(points).reshape(-1, 3) @ np.linalg.inv(ex.lat)
    out = np.zeros((len(frac),) + coeff.shape[3:5], complex)
    for cell, sl, idx, values in samples(groups, frac):
        d = coeff[tuple(np.mod(cell, ex.mesh))][..., sl]
        phase = np.exp(1j * ((cell @ ex.lat) @ (ex.k[0]+ex.q)))
        out[idx] += phase * np.einsum('hea,pa->phe', d, values)
    return out


def site_weights(ex, centres, orbital):
    """Pin orbital (one-based) in cell zero, sum electron weights at each centre."""
    if ex.dft != 'W' or not 1 <= orbital <= len(centres):
        raise ValueError(f'choose a DFT=W hole orbital from 1 to {len(centres)}')
    hole = ex.bands[:, :ex.a.shape[2], orbital-1, None]
    coeff = electron_coefficients(ex, hole)
    cells = np.indices(ex.mesh).reshape(3, -1).T - np.array(ex.mesh)//2
    d = coeff[tuple((cells % ex.mesh).T)][:, 0, 0]
    xyz = (cells @ ex.lat)[:, None, :] + centres
    xyz, index = np.unique(np.round(xyz.reshape(-1, 3), 7), axis=0, return_inverse=True)
    weights = np.bincount(index.ravel(), weights=(np.abs(d)**2).ravel())
    return xyz, weights / weights.sum()
