#!/usr/bin/env python3
"""Plot a BeXos exciton in reciprocal space, on Wannier sites or in real space.

  plot_exciton.py k out/exc_den_1.dat
  plot_exciton.py k out/exciton.bin --state 2 --fold --log
  plot_exciton.py sites out/exciton.bin --hole-orbital 1
  plot_exciton.py real out/exciton.bin --orbitals siesta-NP_orb.npz --hole 0 0 10.6
  plot_exciton.py real out/exciton.bin --siesta graphene.fdf --hole 0 0 10.6
  plot_exciton.py real out/exciton.bin --wannier seed --hole 0 0 0 --size 20 20 6

Run a subcommand with -h for its options. Each figure has an accompanying
NumPy archive. Three-dimensional grids also produce an XCrySDen XSF file.
"""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

import wtb_exciton as wf


def text_kspace(path, state, transition):
    """Read either legacy table, using k blocks to avoid merging rounded k's."""
    meta = {}
    q = np.zeros(3)
    with open(path) as f:
        for line in f:
            if not line.lstrip().startswith('#'):
                break
            if 'excitonic momentum' in line:
                q = np.array(line.split()[-3:], float)
            for key in ('excitonic state', 'exciton energy:', 'Number of kpoints',
                        'Number of conduction states', 'Number of valence states'):
                if key in line:
                    meta[key] = line.split()[-1]
    if 'excitonic state' not in meta or 'exciton energy:' not in meta:
        raise ValueError('expected a BeXos exc_wf_*.dat or exc_den_*.dat table')
    number = int(meta['excitonic state'])
    if state is not None and state != number:
        raise ValueError(f'this file contains state {number}')
    table = np.loadtxt(path, ndmin=2)
    nk = int(meta['Number of kpoints'])
    if not np.isfinite(table).all():
        raise ValueError('nonfinite wavefunction table')
    if table.shape == (nk, 4):
        if transition:
            raise ValueError('use exc_wf_*.dat or an export for a band-resolved plot')
        k, value = table[:, :3], table[:, 3]
    elif table.shape[1] == 8:
        nc, nv = (int(meta[f'Number of {x} states']) for x in ('conduction', 'valence'))
        rows = table.reshape(nk, nc*nv, 8)
        k = rows[:, 0, 1:4]
        if not np.all(rows[:, :, 1:4] == k[:, None]):
            raise ValueError('inconsistent k blocks in wavefunction')
        amp = rows[:, :, 6] + 1j*rows[:, :, 7]
        if transition:
            v, c = transition
            keep = (rows[:, :, 4] == c) & (rows[:, :, 5] == v)
            if not np.any(keep):
                raise ValueError('transition outside the band window')
            value = np.sum(amp*keep, axis=1)
        else:
            value = np.sum(np.abs(amp)**2, axis=1)
    else:
        raise ValueError('unexpected wavefunction table shape')
    return number, float(meta['exciton energy:']), q, k, value


def first_zone(k, lat):
    """Nearest reciprocal image, including skew lattices. Keep one copy on ties."""
    b = 2*np.pi*np.linalg.inv(lat).T
    frac = k @ lat.T/(2*np.pi)
    frac -= np.rint(frac)
    nearest = frac @ b
    norm = np.linalg.norm(nearest, axis=1)
    bounds = np.floor(.5 + norm.max()*np.linalg.norm(lat, axis=1)/(2*np.pi)).astype(int)
    for g in product(*(range(-n, n+1) for n in bounds)):
        trial = (frac-g) @ b
        dist = np.linalg.norm(trial, axis=1)
        better = dist < norm-1e-7
        nearest[better], norm[better] = trial[better], dist[better]
    return nearest


def component(values, kind):
    if kind == 'density':
        return np.abs(values)**2 if np.iscomplexobj(values) else values
    if not np.iscomplexobj(values):
        raise ValueError('a complex amplitude requires --transition V C in k space')
    if kind == 'phase':
        return np.angle(values)
    return values.real if kind == 'real' else values.imag


def project(points, values, plane, cut=None):
    """Sum projected weights, never add complex amplitudes from different k's."""
    x, y = ['xyz'.index(a) for a in plane]
    if cut is not None:
        keep = np.isclose(points[:, 3-x-y], cut, atol=5.1e-5)
        if not keep.any():
            raise ValueError('no k points in the requested slice')
        points, values = points[keep], values[keep]
    xy, index = np.unique(np.round(points[:, [x, y]], 6), axis=0, return_inverse=True)
    if np.iscomplexobj(values):
        if len(xy) != len(values):
            raise ValueError('overlapping projected amplitudes. Select a single --slice or change --plane')
        out = np.empty(len(xy), complex)
        out[index.ravel()] = values
        return xy, out
    return xy, np.bincount(index.ravel(), weights=values)


def write_xsf(path, axes, field):
    """XSF general grid, both endpoints included and x fastest."""
    with open(path, 'w') as f:
        f.write('BEGIN_BLOCK_DATAGRID_3D\n exciton\n BEGIN_DATAGRID_3D_exciton\n')
        f.write(' %d %d %d\n' % field.shape)
        f.write(' %.10g %.10g %.10g\n' % tuple(a[0] for a in axes))
        np.savetxt(f, np.diag([a[-1]-a[0] for a in axes]), fmt='%.10g')
        values = field.ravel(order='F')
        end = len(values)//6*6
        np.savetxt(f, values[:end].reshape(-1, 6), fmt='%.8e')
        if end < len(values):
            np.savetxt(f, values[None, end:], fmt='%.8e')
        f.write(' END_DATAGRID_3D\nEND_BLOCK_DATAGRID_3D\n')


def real_grid(ex, args):
    """Evaluate a Cartesian slice or volume in bounded batches."""
    hole = np.asarray(args.hole)
    center = np.asarray(args.center) if args.center is not None else hole
    size = args.size
    grid = args.grid or ([201, 201] if len(size) == 2 else [101, 101, 51])
    if len(size) not in (2, 3) or len(size) != len(grid) or min(size) <= 0 or min(grid) < 2:
        raise ValueError('give 2 or 3 positive lengths and matching grid counts >= 2')
    if not np.isfinite([hole, center]).all() or not np.isfinite(size).all():
        raise ValueError('coordinates and sizes must be finite')
    order = 'xyz' if len(size) == 3 else args.plane
    axes = [np.array([x]) for x in center]
    for dim, width, count in zip(order, size, grid):
        j = 'xyz'.index(dim)
        axes[j] = center[j] + np.linspace(-width/2, width/2, count)
    if args.orbitals:
        ex, groups, ns = wf.orbital_basis(ex, args.orbitals)
    elif args.siesta:
        groups, ns = wf.siesta_basis(ex, args.siesta)
    else:
        groups, ns = wf.wannier_basis(ex, args.wannier)
    if args.spins and not all(1 <= i <= ns for i in args.spins):
        raise ValueError(f'spin indices must lie in 1..{ns}')
    if ns > 1 and not args.spins and args.component != 'density':
        raise ValueError('select --spins H E to plot a single complex spin channel')
    valence = wf.hole_bloch(ex, groups, ns, hole)
    coeff = wf.electron_coefficients(ex, valence)
    shape = tuple(map(len, axes))
    psi = np.empty((int(np.prod(shape)), ns, ns), complex)
    for start in range(0, len(psi), 16384):
        block = psi[start:start+16384]
        idx = np.unravel_index(np.arange(start, start+len(block)), shape)
        points = np.column_stack([axis[i] for axis, i in zip(axes, idx)])
        block[:] = wf.real_space(ex, groups, coeff, points)
    psi = psi.reshape(shape+(ns, ns))
    if ns > 1 and not args.spins:
        field = np.sum(np.abs(psi)**2, axis=(-1, -2))
    else:
        h, e = args.spins or (1, 1)
        field = component(psi[..., h-1, e-1], args.component)
    return axes, psi, field


def figure(args, title, detail, xy, values, label, hole=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
    from matplotlib.ticker import MaxNLocator

    if not np.isfinite(values).all():
        raise ValueError('nonfinite plot values')
    limit = np.abs(values).max()
    if args.log:
        if limit == 0 or args.component != 'density':
            raise ValueError('--log needs a nonzero density')
        cmap, norm = 'magma', LogNorm(limit*1e-5, limit, clip=True)
    elif args.component == 'density':
        cmap, norm = 'magma', Normalize(0, limit or 1)
    elif args.component == 'phase':
        cmap, norm = 'twilight', Normalize(-np.pi, np.pi)
        label = 'Phase (rad)'
    else:
        cmap, norm = 'RdBu_r', Normalize(-limit or -1, limit or 1)
    fig, ax = plt.subplots(figsize=(6.5, 5.6), layout='constrained')
    ax.set_title(title+'\n'+detail, loc='left', pad=13, fontsize=11, linespacing=1.6)
    if args.mode == 'real':
        artist = ax.pcolormesh(*xy, values.T, shading='nearest', cmap=cmap, norm=norm)
    else:
        if args.component == 'density':
            cmap = LinearSegmentedColormap.from_list('weight', [
                '#d6e0eb', '#799cca', '#375aa2', '#642b86', '#b62053', '#ec4712'])
        # Point areas adapt to mesh density. In site mode colour and area
        # both encode weight. Draw the strongest overlapping centres last.
        area = np.clip(58000/len(values), 8, 340)
        if args.mode == 'sites':
            order = np.argsort(values)
            xy, values = xy[order], values[order]
            area = min(6, area/8) + np.clip(2*area, 105, 450)*np.sqrt(values/(limit or 1))
        artist = ax.scatter(*xy.T, c=values, s=area, cmap=cmap, norm=norm, linewidths=0)
        ax.margins(.075)
    if hole is not None:
        x, y = [hole['xyz'.index(d)] for d in args.plane]
        if ax.get_xlim()[0] <= x <= ax.get_xlim()[1] and ax.get_ylim()[0] <= y <= ax.get_ylim()[1]:
            ax.scatter(x, y, marker='+', s=150, color='black', linewidths=3)
            ax.scatter(x, y, marker='+', s=120, color='cyan', linewidths=1.6)
    if args.mode == 'real' or np.all(np.ptp(xy, axis=0) > 0):
        ax.set_aspect('equal', adjustable='box')
    for d, axis, setter in zip(args.plane, (ax.xaxis, ax.yaxis), (ax.set_xlabel, ax.set_ylabel)):
        setter(rf'$k_{d}$ (Å$^{{-1}}$)' if args.mode == 'k' else f'{d} (Å)')
        axis.set_major_locator(MaxNLocator(nbins=6))
    fig.colorbar(artist, ax=ax, label=label, shrink=.82, pad=.04)
    fig.savefig(args.output, dpi=180, bbox_inches='tight')
    plt.close(fig)


def run(args):
    with args.file.open('rb') as f:
        binary = f.read(8) == b'WTBEXC01'
    if binary or args.mode != 'k':
        ex = wf.read_exciton(args.file, args.state)
        state, energy, q = ex.state, ex.energy, ex.q
    else:
        state, energy, q, k, raw = text_kspace(args.file, args.state, args.transition)
    output = args.output or Path(f'exciton_{state}_{args.mode}.png')
    if output.suffix.lower() not in ('.png', '.svg', '.pdf'):
        raise ValueError('choose a .png, .svg or .pdf figure')
    args.output = output
    archive = output.with_suffix('.npz')
    data = dict(state=state, energy_eV=energy, q=q, component=args.component, plane=args.plane)
    if binary:
        data.update(lat=ex.lat, mesh=ex.mesh)
    title = f'Exciton {state}   ·   {energy:.5f} eV'
    if np.any(q):
        title += '   ·   Q = (' + ', '.join(f'{i:.3g}' for i in q) + ') Å⁻¹'
    hole = None
    part = 'Imaginary' if args.component == 'imag' else 'Real'
    if args.mode == 'k':
        if binary:
            k, raw = ex.k, wf.reciprocal(ex, args.transition)
        if args.fold:
            if not binary:
                raise ValueError('--fold needs the lattice in a BeXos binary export')
            k = first_zone(k, ex.lat)
        data.update(k=k, weight=component(raw, 'density'))
        detail, label = 'Reciprocal space  ·  all transitions', 'Weight per k point'
        if args.transition:
            data.update(amplitude=raw, transition=args.transition)
            detail = 'Reciprocal space  ·  v = {}, c = {}'.format(*args.transition)
            if args.component != 'density':
                label = part+' part of A'
        if args.slice is not None:
            detail += f'  ·  k{"".join(d for d in "xyz" if d not in args.plane)} = {args.slice:g} Å⁻¹'
        xy, value = project(k, data['weight'] if args.component == 'density' else raw, args.plane, args.slice)
        values = component(value, args.component)
        print(f'Sum of weights on the full mesh = {data["weight"].sum():.9g}')
    elif args.mode == 'sites':
        tau = wf.wannier_centres(ex, args.centres)
        points, weights = wf.site_weights(ex, tau, args.hole_orbital)
        hole = tau[args.hole_orbital-1]
        data.update(xyz=points, weight=weights, hole=hole, hole_orbital=args.hole_orbital)
        xy, values = project(points, weights, args.plane)
        detail = f'Wannier centres  ·  hole in orbital {args.hole_orbital} (+)'
        label = 'Conditional site probability'
    else:
        axes, psi, field = real_grid(ex, args)
        data.update(x=axes[0], y=axes[1], z=axes[2], psi=psi, field=field, hole=args.hole)
        if args.spins:
            data.update(spins=args.spins)
        if len(args.size) == 3:
            xsf = output.with_suffix('.xsf')
            write_xsf(xsf, axes, field)
            print(f'Volume written to {xsf}')
        dim = next(i for i, a in enumerate('xyz') if a not in args.plane)
        mid = len(axes[dim])//2
        xy = [axes['xyz'.index(a)] for a in args.plane]
        values = np.take(field, mid, axis=dim)
        cut = axes[dim][mid]
        if abs(cut-args.hole[dim]) < 1.e-6:
            hole = args.hole
        detail = 'Hole at (' + ', '.join(f'{i:g}' for i in args.hole) + f') Å   ·   {"xyz"[dim]} = {cut:g} Å'
        label = r'$|\Psi|^2$ (Å$^{-6}$)' if args.component == 'density' else part+r' part of $\Psi$ (Å$^{-3}$)'
    figure(args, title, detail, xy, values, label, hole)
    np.savez_compressed(archive, **data)
    print(f'Wrote {output} and {archive}')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = parser.add_subparsers(dest='mode', required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument('file', type=Path, help='exciton.bin or exciton_qN.bin (k also reads exc_den/exc_wf text)')
    common.add_argument('--state', type=int, help='one-based index, default first exported state')
    common.add_argument('--plane', choices=['xy', 'xz', 'yz'], default='xy', help='projection or slice plane')
    common.add_argument('--log', action='store_true', help='show five decades of density on a log scale')
    common.add_argument('-o', '--output', type=Path, help='figure path (.png, .pdf, .svg)')
    k = modes.add_parser('k', parents=[common], help='reciprocal space')
    k.add_argument('--transition', nargs=2, type=int, metavar=('V', 'C'), help='absolute valence and conduction band numbers')
    k.add_argument('--fold', action='store_true', help='fold into the first Brillouin zone')
    k.add_argument('--slice', type=float, help='fix the omitted Cartesian k coordinate in inverse angstroms')
    sites = modes.add_parser('sites', parents=[common], help='orthogonal Wannier site probabilities')
    sites.add_argument('--centres', type=Path, help='seed.wout or seed_r.dat if centres were not embedded')
    sites.add_argument('--hole-orbital', type=int, required=True, help='one-based Wannier index in cell zero')
    sites.set_defaults(component='density')
    real = modes.add_parser('real', parents=[common], help='continuous fixed-hole wavefunction')
    basis = real.add_mutually_exclusive_group(required=True)
    basis.add_argument('--orbitals', type=Path, help='orbital file of the wtb_interfaces converters '
                       '(*_orb.npz of --orbitals, or *_wf.bin of wannier2wtb.py --ff-save)')
    basis.add_argument('--siesta', type=Path, help='FDF with numerical ion files alongside')
    basis.add_argument('--wannier', type=Path, help='Wannier90 seed path without extension')
    real.add_argument('--hole', type=float, required=True, nargs=3, metavar=('X', 'Y', 'Z'), help='hole in angstroms')
    real.add_argument('--center', type=float, nargs=3, help='slice or box centre in angstroms (default hole)')
    real.add_argument('--size', type=float, nargs='+', default=[20., 20.], help='plane widths in Å, or three lengths XYZ for a volume')
    real.add_argument('--grid', type=int, nargs='+', help='sample counts, endpoints included (default 201² or 101×101×51)')
    real.add_argument('--spins', type=int, nargs=2, metavar=('H', 'E'), help='hole and electron spin (1 up, 2 down)')
    for sub in (k, real):
        sub.add_argument('--component', choices=['density', 'real', 'imag', 'phase'], default='density')
    try:
        run(parser.parse_args())
    except (ValueError, OSError, ImportError, KeyError, FloatingPointError, np.linalg.LinAlgError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
