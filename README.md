# wantibexos-dev
WanTiBEXOS DEV Repository

The online documentation is available in:
[https://wantibexos.readthedocs.io/en/latest/](https://wantibexos.readthedocs.io/)

Companion repositories
----------------------

Two other repositories go with this one:

* **[wtb_interfaces](https://github.com/ac-dias/wtb_interfaces)** prepares the input. Its converters read the output
  of an electronic-structure code (Wannier90, SIESTA, FHI-aims, CRYSTAL, OpenMX, CP2K, Gaussian, GPAW and others)
  and write the tight-binding files that `wtb.x` reads: the Hamiltonian, the overlap when the basis is not
  orthogonal, and the `BASIS_SET=` file. Start here if you do not have a tight-binding model yet
  ([documentation](https://ac-dias.github.io/wtb_interfaces/)).
* **[wantibexos-recipes](https://github.com/ac-dias/wantibexos-recipes)** has worked examples for the MoS2 monolayer:
  runs of the features of WanTiBEXOS (bands, DOS, optics, BSE, Berry curvature, thermoelectrics and others) and
  examples of most of the interfaces, from the electronic-structure code to `wtb.x`. Start here to see how the input
  files are written.

Performance build
-----------------

The checked-in `makefile.inc` is the production build with ifort, Intel MPI, MKL and ELPA
(`makefiles/makefile-ifort+elpa`): load the ELPA module, or set `ELPA_ROOT`, before `make -j8 main && make pp`.
For another compiler copy one of the files of `makefiles/` to `makefile.inc`, and run `make clean` first: the
`.mod` files of two compilers cannot be mixed.

Wall time of a BSE run on a Ryzen 9 3900X (MoS2 with SOC, 7,744 transitions, `BSE_ALGO= elpa1`, 4 ranks with 3
threads, all builds optimized for the CPU, one or more runs each):

| Compiler | `BSE_SYM= NONE` | `BSE_SYM= ALL` |
| --- | ---: | ---: |
| ifort + MKL | 51 s | 7.6 s |
| nvfortran | 54 s | 10.8 s |
| gfortran + OpenBLAS | 60 s | 11.1 s |
| AOCC + AOCL | 59 s | 13.2 s |

The distributed BSE solvers of ELPA (`BSE_ALGO= elpa1` or `elpa2`) need an ELPA built with the same compiler
and MPI as the code. Copy one of these to `makefile.inc` and set `ELPA_ROOT`:

| Compiler | Makefile | BLAS and ScaLAPACK |
| --- | --- | --- |
| AOCC (flang) | `makefiles/makefile-aocc+aocl+elpa` | AOCL |
| gfortran | `makefiles/makefile-gnu+openblas+elpa` | OpenBLAS built with `USE_OPENMP=1`, ScaLAPACK |
| ifort | `makefiles/makefile-ifort+elpa` | MKL |
| ifx | `makefiles/makefile-intel(ifx)+mkl+elpa` | MKL |
| nvfortran (NVIDIA HPC SDK) | `makefiles/makefile-nvhpc+elpa` | the libraries of the SDK (CPU only) |

`tests/test_elpa_solver_app.py` checks the result against LAPACK.

The BSE dielectric post-processing routines use OpenMP and take their thread
count from the `NTHREADS=` input setting.  Choose a value that matches the CPU
cores allocated to the calculation.

`log.dat` lists every input flag and, at the end, the environment variables that change a run: `WTB_KERNEL`,
`WTB_SYMMETRY`, `WTB_SYM_TOL` and `WTB_SYM_CLUSTER`.

For memory problems during parallel run, please export the following environment variable:
export KMP_STACKSIZE=XXXmb, being XXX the amount of virtual RAM per thread, I suggest something around 300mb, but for some situations, more could be necessary.

Spin and orbital angular momentum textures
------------------------------------------

`BANDS= T` writes, on the k-path and always, three files with the same columns (`k-path
energy`, the three components and the orbital weight):

- `bands.dat`: the expectation values of sigma (no factor 1/2);
- `bands_lorb.dat`: those of L in units of hbar;
- `bands_j.dat`: L + sigma/2.

When L cannot be calculated (hybrid orbitals, or `DFT=W` with SOC and a basis set without
alternating spin) the last two are not written and `log.dat` says why.

With `DOS= T`, on the k mesh of the DOS, one file per band (`kx ky kz energy` and the
three components):

- `SPIN_TXT= T`: `spin_texture_band_N.dat`, the expectation values of sigma (no factor 1/2);
- `LORB_TXT= T`: `lorb_texture_band_N.dat`, the expectation values of L in units of hbar,
  each orbital about its own atom, from the l, m of `BASIS_SET=` (hybrid orbitals stop the
  program);
- both: also `j_texture_band_N.dat`, L + sigma/2.

In a `NP` model S = 0 in the sums L + sigma/2: each band holds both spins.

The basis set must come from the current `wtb_interfaces` (orbitals with the sign of their
names). For a Wannier90 model `log.dat` warns that the localization (`num_iter` > 0) can
mix the orbitals, and L may then be wrong.

Projected DOS and fatbands
--------------------------

`LORBIT=` projects the DOS (`DOS= T`) and the bands (`BANDS= T`) on the orbitals of `BASIS_SET=`:

- `LORBIT= 0` (default): off;
- `LORBIT= 1`: per species, on s, p, d, f;
- `LORBIT= 2`: per species, on each orbital (s, py, pz, px, dxy, ...);
- `LORBIT= 3`: per atom, on each orbital; atoms are numbered in the order of the basis set.

It writes `pdos_X.dat` (`energy`, on the grid of `dos.dat`) and `fatbands_X.dat` (`k-path energy`, in the
blocks of `bands.dat`), X = `Mo` or, per atom, `Mo_1`. The first projection is the total of the species
or atom; the header names the columns. Functions of the same orbital (several zetas) are added. Spin up
and down are added with SOC and separated (`_up`, `_dn`) in a `SP` model; the spin down PDOS is negative,
as in `dos.dat`. The projections add up to the total DOS and to 1 in each band.

With `DFT=S` the projection is that of `PROJ_ALGO=`: `lowdin` (default) or `mulliken`. `ORB_W=` still gives
one projection with weights chosen by hand. The warning about Wannier90 models above also holds here.

Bands, DOS, Boltzmann and Berry curvature under MPI
---------------------------------------------------

`BANDS=`, `DOS=` (with `SPIN_TXT=`, `LORB_TXT=` and `LORBIT=`), `BOLTZ=`, `BERRY=`, `BERRY_BZ=`, `Z2=` and `OPT_BZ=` divide their k points between the MPI ranks; rank 0 writes the
files. `EM_TENSOR=` has no loop worth sharing and runs on rank 0. `NTHREADS=` is the number of threads of each
rank, so keep ranks times `NTHREADS` within the allocated cores, and let each rank use its cores (for example
`I_MPI_PIN_DOMAIN=omp`).

G0W0 (`GW_MESH= T`): memory and MPI
-----------------------------------

`GW_MESH= T` also adds the average correction of each band to the energies of the bands, DOS, transport, IPA and BSE tools
of the same run. To use the correction of an earlier run, `GW_COR= T` reads its `gw_qp_energy_cor_avg.dat` from `OUTPUT=`.

The k points are divided between the MPI ranks (rank 0 reads the Hamiltonian and writes). `G0W0_ALGO=` chooses
how many of the squared overlaps between the states of the k mesh are kept in memory; the results are the same:

```text
G0W0_ALGO= "fast"     # keep all of them: 4 N**2 nk**2 bytes, shared between the ranks (default)
G0W0_ALGO= "hybrid"   # keep up to GW_MEM= gigabytes per rank, compute the rest again
G0W0_ALGO= "normal"   # keep none: about 4 N**2 nk bytes per thread, overlaps computed twice
GW_MEM= 8.0           # only for hybrid (default 4)
```

`N` is the number of orbitals and `nk = NGX*NGY*NGZ`. All three also keep two index tables of
8 nk**2 bytes per rank.

`GW_FREQ=` chooses how the frequency dependence of the screening is treated:

```text
GW_FREQ= "full"        # integral on NOMEGA real frequencies up to OMEGAMAX (default)
GW_FREQ= "ppm"         # one plasmon pole per q (Godby-Needs), NOMEGA and OMEGAMAX are not used
GW_PPM_OMEGA= 20.0     # ppm: imaginary frequency (eV) of the second fit point; check convergence
GW_FREQ= "mpa"         # GW_NPOLES= poles per q (MPA, Phys. Rev. B 104, 115157), check convergence
GW_NPOLES= 8           # mpa: Pi0 at 2*GW_NPOLES complex frequencies up to OMEGAMAX (default 8)
NOCP_ONLY= F           # T: GW correction only on the occupied states, 0 eV on the unoccupied ones
```

With `ppm` the Pi0 and W0 files have two rows per q, at frequency 0 and at i*GW_PPM_OMEGA, and very small
`SIGMA_GW=` values give spikes in states that fall on a pole. With `mpa` the rows are the
fit points on the lines Im z = 1 and 10 eV (the first point is z = 0); the column is Re z.

`COULOMB_POT_GW=` accepts only the three-dimensional potentials: `V3D`, `V3DA` (default), `V3DT`,
`V3DT2` and `V3DL`.

The N x N work arrays (N = number of basis functions) of the diagonalization of H(k), of the optical transitions and of the BSE matrix
elements, and the eigenvectors of the k point in hand, are on the heap, so the stack that a thread needs does not depend on N for `DFT=S` runs
with the centre phases or form factors of the default input: a 4x4 supercell (N = 3104) runs with `KMP_STACKSIZE=20mb` and a 6x6 supercell
(N = 6984) with `KMP_STACKSIZE=100mb`, where the build before needed several GB per thread.  The spin exchange (`SPIN_EXC=` different from 0) and the `BSE_CENTER_FILE=`
path of the optical transitions still keep N x N arrays on the stack.

BSE Hamiltonian restart
-----------------------

The optical BSE solver can checkpoint the Hamiltonian before diagonalization and
reuse it in a later run.  The feature is disabled by default.  To save the
matrix, add the following to the input:

```
BSE_HAM_SAVE= T
BSE_HAM_FILE= bse_hamiltonian.bin
```

`BSE_HAM_FILE` is relative to `OUTPUT=`.  For a restart, set `BSE_HAM_READ= T`
and leave `BSE_HAM_SAVE` false.  The restart still evaluates the single-particle
quantities needed for the optical spectrum, but skips construction of the BSE
Hamiltonian.  The file keeps the flags the matrix depends on, with their values,
and a hash of the content of the input files (Hamiltonian, basis set, centres,
form factors, GW correction).  With another input the run stops and lists what is
different, for example:

```
 BSE_HAM_READ: ./out/bse_hamiltonian.bin was made with another input:
   COULOMB_POT=              saved: V2DT   now: V3D
   PARAMS_FILE=              saved: m.dat (content 2570B2D3)   now: m5.dat (content 097FED18)
   scissor (PARAMS_FILE)     saved: 0.000000   now: 0.500000
```

What changes only the spectrum (`CSHIFT`, `NESPEC`, ...) can be changed freely.
The file also keeps the band states the matrix was built with, and the restart
uses them: a matrix saved by one compiler can be read by another.  Files of
earlier versions of `wtb.x` hold neither the input nor the states.  They are used
with a warning and without any check: keep the flags of the run that saved them
and the same executable and machine, otherwise the energies or the spectrum are
wrong.  A file left incomplete by an interrupted run is refused.
`python3 tests/test_bse_ham_restart_app.py /path/to/wtb.x [--mpiexec /path/to/mpiexec] [--saver /path/to/other/wtb.x]`
checks it.

For distributed MPI BSE runs, the checkpoint is a single global matrix written
with MPI-IO.  It can be restarted with a different MPI rank count or
process-grid layout; each rank reads its own block-cyclic part of the matrix.

Plotting exciton wavefunctions
-----------------------------

`utils/plot_exciton.py` plots the distribution on the k mesh, electron weights at Wannier
centres, or the wavefunction at a fixed hole position. `make main` rebuilds the solver.
`make pp` copies the Python utilities into `bin/`. You can also run them directly from
`utils/`. Use Python 3.10+ with NumPy and Matplotlib. Continuous Wannier plots also
use SciPy, as does `--orbitals`. `--siesta` uses `sisl` (tested with 0.16.4) and may need `netCDF4` for ion.nc.

| Quantity | Command | Required data |
| --- | --- | --- |
| Reciprocal weight | `plot_exciton.py k` | Existing `exc_den_*.dat`, `exc_wf_*.dat` or binary export |
| Probability at Wannier centres | `plot_exciton.py sites` | Binary export, centres and a hole orbital index |
| Fixed-hole wavefunction | `plot_exciton.py real` | Binary export, hole coordinates and the orbital file of the converter (`--orbitals`), SIESTA orbitals or Wannier90 grids |

With a Python environment active, install the dependencies for all three modes with
`python3 -m pip install numpy matplotlib scipy sisl netCDF4`. Run
`python3 utils/plot_exciton.py real --help` for the real-space options.

### Exporting states

Add these lines to a `BSE= T` or `BSE_BND= T` input, choosing the one-based range of
states to plot. For a single state, set both limits to its index.

```
BSE_WF_EXPORT= T
EXC_WF_I= 1
EXC_WF_F= 3
```

The export is off by default. It enables `BSE_WF= T` and keeps the usual
`exc_wf_*.dat` and `exc_den_*.dat` tables. In the same `OUTPUT` directory it writes
`exciton.bin` for the optical solver or `exciton_q1.bin`, `exciton_q2.bin`, … for the
Q path or grid. The file contains the lattice, available orbital centres, k points, Q,
band windows, complex single-particle coefficients and all selected BSE eigenvectors.
Its main storage cost per Q in bytes is
`8 Nk [Norb (Nv + Nc) + Nstates Nv Nc]`. Each Q shares the band coefficients among
its selected states. Use a separate output directory per calculation.
The limits must satisfy `1 <= EXC_WF_I <= EXC_WF_F <= Nk Nv Nc`. When requesting
a partial spectrum, keep the upper limit within the retained states. With
`BSE_SYM_IRREPS`, select all blocks containing the requested states.
`--state` defaults to the first exported state. Use distinct `-o` filenames
for different Q points, slices or hole positions to keep all outputs.

Real-space reconstruction needs the band coefficients **in the same gauge as the BSE
eigenvectors**. A separate diagonalization can rephase or mix degenerate bands.
Use a fresh solve for the export. A `BSE_HAM_READ` checkpoint does not record the
original band gauge. The text tables alone suffice for reciprocal-space plots.
At finite temperature the utility uses the eigenvectors of the symmetrized BSE
as written, without additional optical occupation factors.

### Reciprocal space

```sh
python3 utils/plot_exciton.py k out/exc_den_1.dat -o weight.png
python3 utils/plot_exciton.py k out/exciton.bin --state 2 --fold --log -o zone.pdf
python3 utils/plot_exciton.py k out/exc_wf_1.dat --transition 4 5 --component phase -o phase.png
```

The default weight is $P(\mathbf k)=\sum_{vc}|A_{vc\mathbf k}|^2$.
It sums to one for a normalized state, up to rounding. `--transition V C` selects
absolute band numbers and makes `--component real`, `imag` or `phase` available.
The complex amplitude of one transition depends on the band gauge. For a varying
occupation count at finite Q, use the binary export, which includes separate band
offsets at k and k+Q. `--fold` uses the exported lattice to choose one nearest
reciprocal image per point. The default xy projection adds coincident weights.
Use `--plane xz` or `--plane yz` to change axes and `--slice 0` to fix the omitted
Cartesian component to zero. k and Q are in inverse angstroms.

### Wannier site weights

```sh
python3 utils/plot_exciton.py sites out/exciton.bin --state 1 --hole-orbital 2 --centres seed.wout -o sites.png
```

This pins the hole in Wannier orbital 2 of cell zero. The electron probabilities in
orthonormal Wannier orbitals are summed at coincident centres and normalized over
one k-mesh supercell. The cross marks the hole. `--centres` accepts a `.wout` or
`_r.dat` file and can be omitted when the export contains the Wannier centres.
This mode requires `DFT=W`. Squared expansion coefficients in a nonorthogonal
basis (`DFT=S`) would not be probabilities.

### Continuous real space

```sh
python3 utils/plot_exciton.py real out/exciton.bin --state 1 --orbitals siesta-NP_orb.npz \
    --hole 0 0 10.6 --size 18 18 --grid 301 301 --log -o electron.png
python3 utils/plot_exciton.py real out/exciton_q2.bin --state 1 --wannier seed \
    --hole 1.2 0 0.6 --size 20 20 6 --grid 151 151 51 -o volume.png
```

All real-space coordinates and widths are Cartesian, in Å. Choose a hole where
the valence wavefunction is appreciable. For example, for a sheet at z = 10 Å
with $p_z$ states, try a point just above an atom. The default slice is xy through
the hole. `--center X Y Z` moves the slice or box. Two sizes and counts refer to
the selected plane. Three refer to x, y and z and produce a volume with an XSF
file and a central slice. The grid includes both endpoints. Use
`--component density` (default), `real`, `imag` or `phase` (radians) to choose
the field shown in the figure and written to XSF. For a spinor amplitude,
select a single pair with `--spins H E`. `--log` affects only the displayed density.

* **`--orbitals FILE`** works for every converter of `wtb_interfaces` except phonopy. Run
  the converter with `--orbitals` (`--orbitals-only` leaves the other files as they are) to
  get `<name>-<TYPE>_orb.npz`: the radial functions and the l, m and spin of each orbital,
  in the order of the model. NP, SP and SOC are supported. For a Loewdin model
  (`DFT=W`) use the file that `lowdin2wtb.py` or `bin/lowdin2wtb.x` (its Fortran version,
  `utils/lowdin2wtb.F90`) writes from the one of the basis: `--orbitals siesta-NP_orb.npz`. Functions on a grid,
  `seed_wf.bin` from `wannier2wtb.py --ff-save` (spinors included) or
  `paoflow2wtb.py --orbitals`, are read with the same option and interpolated linearly
  (they are loaded into memory without their far tails, up to the size of the file), and
  must be of the same wannierization as the model.
  The lattice, spin type, orbital count and available centres are checked. The options
  below read the files of the original code instead.
* **SIESTA** (`--siesta`) uses the original FDF and its matching `*.ion.xml` or `*.ion.nc` files.
  Keep these together as for `siesta2wtb.py`. The utility evaluates the numerical
  orbitals with [sisl](https://sisl.readthedocs.io/en/latest/api/generated/sisl.AtomicOrbital.html),
  including translated neighbours, using the overlap-normalized eigenvectors
  from the solver. Keep the exact species, orbital order, radial functions and geometry
  used for conversion. The lattice, orbital count and available centres are checked.
  Spin blocks follow `siesta2wtb.py`. The default density sums the squared moduli
  for all hole and electron spin pairs. `--spins 1 2` selects hole up and electron down.
* **Wannier90** (`--wannier`) uses `seed.wout`, `seed_r.dat` and `seed_00001.xsf`, … from the same
  Wannierization. Supply the seed path without an extension. Set `write_rmn = true`,
  `wannier_plot = true` and `wannier_plot_format = xcrysden`. Provide the UNK files
  and choose a [plot supercell](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/parameters/#post-processing)
  large enough to contain the tails. Only real, non-spinor functions (`NP`) are
  supported by this XSF route. The grids are normalized and their relative phases
  are recovered using the position matrix as in `wannier2wtb.py`. The utility
  rejects disconnected phase references or calibration dipoles differing by more
  than 10%. It linearly interpolates the sampled functions. Check convergence with
  the plot window and resolution. Hoppings and centres alone cannot specify the shapes.

The complex amplitude is

$$
\Psi(\mathbf r_e,\mathbf r_h) =
\sum_{vc\mathbf k} A_{vc\mathbf k} \,
\psi_{c,\mathbf k+\mathbf Q}(\mathbf r_e)\,
\psi^*_{v,\mathbf k}(\mathbf r_h), \qquad
\psi_{n\mathbf k}(\mathbf r) = \frac{1}{\sqrt{N_k}}
\sum_{a\mathbf R} C_{an}(\mathbf k) e^{i\mathbf k\cdot\mathbf R}
\phi_a(\mathbf r-\mathbf R).
$$

Here $\phi_a$ already includes its home-cell centre. The inverse FFT uses the full
mesh with its shift and the electron momentum Q. The density repeats after the k-mesh
supercell. Increase the mesh to separate periodic images. The plotted
$|\Psi|^2$ is a slice of the joint density in Å⁻⁶, with no renormalization over
the plotting window. The overall phase is arbitrary and individual members of a
degenerate multiplet can mix between runs.

Every figure has a same-stem `.npz` archive. For real space it contains
`x, y, z, hole, field` and the complex `psi[x,y,z,hole_spin,electron_spin]`.
For k space it contains `k, weight` and, for a chosen transition, `amplitude`.
Site data contain `xyz, weight, hole, hole_orbital`. The k-space and site archives
retain the full three-dimensional point lists before projection or slicing.

### Reading and checking the data

From the repository root, inspect the amplitudes before plotting or read back
the full complex grid saved alongside `electron.png`.

```python
import numpy as np
from utils.wtb_exciton import read_exciton, reciprocal

ex = read_exciton("out/exciton.bin", state=1)
print(ex.energy, ex.a.shape)       # eV and (Nk, Nc, Nv)
print(reciprocal(ex).sum())        # approximately one

with np.load("electron.npz") as grid:
    density = (np.abs(grid["psi"])**2).sum(axis=(-2, -1))
    print(density.shape)           # (301, 301, 1) for the xy example
```

The [binary reader](utils/wtb_exciton.py) documents the `WTBEXC01` layout.
It checks the file size, memory-maps the shared band coefficients and reads only
the requested exciton. Run `make test-plot-exciton PYTHON=python3` for the solver,
gauge, grid and plotting tests. The numerical ion test runs when sisl is installed.
To test a two-rank MPI build, run
`python3 tests/test_plot_exciton.py bin/wtb.x --mpiexec "$(command -v mpiexec)"`.

Q=0 position matrix and orbital centres
---------------------------------------

The optical BSE solvers can use the position matrix <0m|r|Rn> of the
tight-binding basis, for `DFT=W` (Wannier90's `write_rmn` output,
`seedname_r.dat`) and for `DFT=S` (`siesta2wtb.py file.fdf --rmatrix`,
`tb-NP_r.dat`), with the same keyword:

```
BSE_CENTER_FILE= seedname_r.dat
```

When this setting is absent, the legacy derivative-only optical matrix element
and, for `DFT=W`, the scalar Coulomb kernel are retained unchanged. For `DFT=W`
the code reconstructs
`A(k) = sum_R exp(i k.R) <0|r|R>` exactly at each BSE k point and uses
`dH/dk - i[A,H]` for Q=0 transitions. It also extracts the Wannier centres
`t_m=<0m|r|0m>` from the R=0 diagonal and replaces the direct-kernel vertices by

```
sum_m C1_m^* C2_m exp[+i (k1-k2).t_m]
sum_n V2_n^* V1_n exp[-i (k1-k2).t_n].
```

This is the centre-resolved G=0 approximation
`V_mn(q)=V(q) exp[i q.(t_m-t_n)]`, with q the shortest image of k1-k2 (see
BSE kernel conventions below). It changes the BSE Hamiltonian, exciton
energies, and oscillator strengths. The screened scalar Coulomb potential and
its q=0 averaging are otherwise unchanged.

`BSE_CENTER_GRAD= T` (`DFT=W`) adds the next order in q of the vertices: the first-order
term of <m,0|exp(iq.r)|n,R> expanded about the pair midpoint (t_m+t_n+R)/2,

```
i q.sum_mn C1_m^* C2_n exp[+i q.(t_m+t_n)/2] [A(kb) - diag(t)]_mn
```

added to the electron vertex, and the same with V2^*, V1, -q and
exp[-i q.(t_m+t_n)/2] to the hole vertex, with A at the mean kb = (k1+k2)/2 of
the two states. Without the midpoint phase the term would depend on the
coordinate origin and break the lattice symmetry. It uses the whole position
matrix and costs one Fourier sum of r(R) per matrix element. It is not
implemented for `DFT=S`, where the form factors (`BSE_FF`, below) give the
vertices exactly, and it cannot be combined with `BSE_FF`.

The finite-temperature optical BSE (`TEMP` > 0) uses the same vertex and
kernel, and the single-particle tools (`IPA= T`, `OPT_BZ= T`) the same optical
vertex, for `DFT=W` as for `DFT=S`. The q-path BSE (`BSE_BND= T`, at zero and
finite temperature) uses the centre phases in its direct kernel, unless `BSE_FF= T`
replaces them by the orbital form factors (below), and in the exchange vertices

```
sum_m C_m^*(k+Q) V_m(k) exp[+i Q.t_m],
```

with Q the shortest image of the exciton momentum; `BSE_CENTER_GRAD` applies
to the Q=0 kernels only. For `DFT=W` the path is intentionally rejected when the companion
`seedname_wsvec.dat` is present: Wannier90 `use_ws_distance` requires its
additional Wigner-Seitz correction, which has not yet been implemented.
The positions of `seedname_r.dat` are divided by the degeneracy of each lattice vector, taken from the Hamiltonian file
(before 2026-12-30 they were not).
`BSE_CENTER_FILE` is resolved from the run directory, and all MPI ranks must be
able to read it.

`BSE_RMAT_FILE`, the former name of this keyword (the optical vertex only,
without the Wannier centres in the `DFT=W` kernel), is no longer read: an input
that has it stops with a message to rename it `BSE_CENTER_FILE`. For `DFT=S`
the results with the new name are the same; for `DFT=W` the kernel then has
its centre phases.

For `DFT=S` the orbital centres come from the basis set of the model, the
`basis_set-*` file that the interfaces write next to the tight-binding file:

```
BASIS_SET= "basis_set-SOC"
```

The file (columns `bindex aspecie ax ay az l m spin orbital`, one row per basis
function in the order of the Hamiltonian, positions in Angstrom) is read by
`src/subroutines/basis_set_subs.F90`, checked against `PARAMS_FILE` (number of
functions, spin) and summarized in `log.dat`. `BASIS_SET=` is mandatory in every
calculation, with `DFT=S` and `DFT=W`: `wtb.x` stops without it and no longer looks
for `basis_set-NP`, `-sp`, `-nc` or `-soc` in the run directory. With `DFT=W` the
centres of the file are not used in the calculation. All
MPI ranks must be able to read it. `make test-basis-set` tests the reader. The
kernel uses the centres with or without `BSE_CENTER_FILE`. The optical vertex is
`<c| dH/dk - (Ec+Ev)/2 dS/dk |v>/(Ec-Ev)` in the atomic gauge, which treats
each orbital as if its charge sat on its centre. `BSE_CENTER_FILE= tb-NP_r.dat`,
the position matrix `<a,0|r|b,R>` of the basis written by
`siesta2wtb.py file.fdf --rmatrix`, adds what the orbital shapes give, the
dipoles between basis orbitals

```
<c|D|v>,    D_ab(R) = <a,0| r - (t_a+t_b+R)/2 |b,R>,
```

With `Delta=Ec-Ev` and `eta=SIGMA`, the combined vertex is
`[<c|dH/dk-(Ec+Ev)/2 dS/dk|v> + i Delta <c|D|v>]/(Delta+i eta)`.
Both terms use the same regularization. At `SIGMA=0` and a nonzero gap this
is `i` times the full interband dipole of the basis. The eigenvalues in the
numerator use the original Hamiltonian reference: the code restores the
header Fermi energy and `FERMI_SHIFT` after undoing the conduction-band
scissor and temperature gap correction. Occupations and output transition
energies retain their shifted values. `SIGMA` regularizes optical matrix
elements; `CSHIFT` separately broadens spectral peaks. Earlier versions
passed `CSHIFT` to these optical vertices in all four application paths;
set `SIGMA` to the former `CSHIFT` value to retain that regularization.

For monolayer h-BN the residual dipoles lower the strength of the gap
transition at K by 11% and bring the momentum matrix elements to within 1.5% of plane-wave (Quantum ESPRESSO)
values with the same pseudopotentials, from 8-21% too large. The kernel does
not change, and neither do exciton energies.

The scissor on the second line of the tight-binding file shifts the
conduction bands, and so every transition energy (the BSE diagonal and the
IPA spectra). The optical vertex takes the unshifted energies: the scissor
leaves the eigenvectors, and so the interband dipoles and the oscillator
strengths, as they are.
The Berry curvature (`BERRY`, `BERRY_BZ`) is a property of the eigenvectors and
does not use the scissor either.

`BERRY_BZ= T` also writes `chern_number.dat`: the Chern number of the occupied bands on each plane of two reciprocal
vectors with more than one k point (in 3D, averaged over the third one), from the link variables of Fukui, Hatsugai and
Suzuki (J. Phys. Soc. Jpn. 74, 1674 (2005)). It is an integer when the number of occupied bands is the same at every k point
(otherwise it is not computed) and does not need `BSE_CENTER_FILE`. The last column should be well below 1: if it is not, use a
denser mesh. With `KMESH_GEN= 2DBZ` it is
computed on the Monkhorst-Pack mesh of the same `RK=`, without shift. In a `NP` model it is the number of one spin; it is zero with time-reversal symmetry.

`KMESH_GEN=` chooses the k points of `BERRY_BZ=` and `OPT_BZ=`: `MKH` (default), the Monkhorst-Pack mesh of `NGX/NGY/NGZ`, or
`2DBZ`, for maps of the first Brillouin zone of any 2D lattice. `2DBZ` needs `RK=`, the density of k points (N_i = RK |b_i|/2pi, as in
`MESH_TYPE= RK2D`); it does not use `NGX/NGY/NGZ` nor `SHIFT_*`, and repeats the equivalent points of the border (a K point
appears three times), so its values must not be summed over the zone. The layer must be in the xy plane, with a3 along z. It replaces
`2DHEX` and `2DRET`, which no longer exist.

`Z2= T` (default `F`) computes the Z2 invariant of an insulator with spin-orbit coupling (`SOC` model) and time-reversal
symmetry, from the flow of the hybrid Wannier centres (Yu et al., PRB 84, 075119 (2011); Soluyanov and Vanderbilt, PRB 83, 235401
(2011)). It needs neither inversion symmetry nor `BSE_CENTER_FILE`.

- With two directions with more than one k point (`NGZ= 1` for a layer): one invariant, 1 for a topological insulator. With three:
  the six planes k_i = 0 and 1/2, and the strong and weak indices.
- `NGX/NGY/NGZ` are only the starting mesh: it is doubled until the centres can be followed and two meshes agree.
- `z2.dat` has the invariants; `z2_wcc.dat` the centres of each line of k points, to plot the flow.
- Nothing is computed when the number of occupied bands changes with k, or when the Kramers pairs are split by more than
  0.02 eV (no time-reversal symmetry); `SPIN_EXC=` must be zero.

The Berry curvature, the Chern number and the Z2 invariant do not use the G0W0 correction (`GW_MESH=`, `GW_COR=`), and `log.dat` says
so: it is one energy per band, which does not change the eigenvectors. If the bands overlap in DFT, fix the occupied ones with `NOCPF=`.

Anisotropic 3D screening for the BSE
-----------------------------------

Use `V3DANISO` for a bulk crystal whose electronic dielectric tensor is diagonal
in the Cartesian frame of the model. For example, the following input sets
the dimensionless DFT values $(\varepsilon_{xx},\varepsilon_{yy},\varepsilon_{zz})=(4,5,7)$.

```
SYSDIM= 3D
COULOMB_POT= V3DANISO
EDIEL= 4.0 5.0 7.0
```

Supply the **electronic (clamped-ion)** relative permittivities in $x,y,z$ order.
Use positive, finite values separated by spaces or commas. The axes are Cartesian
even for a nonorthogonal cell. BeXos reads these values from the input and sets
the off-diagonal entries to zero. A single `EDIEL` value sets all three entries.
The default is 1 (vacuum). The layer parameters `EDIEL_T`, `EDIEL_B` and `EDIEL_Z`
do not enter this model.

For the direct electron–hole attraction, BeXos uses the long-range interaction

$$
W(\mathbf q)=\frac{4\pi e^2}{\mathbf q^{T}\boldsymbol{\varepsilon}^{\mathrm{DFT}}_\infty\mathbf q}
=\frac{4\pi e^2}{\varepsilon_{xx}q_x^2+\varepsilon_{yy}q_y^2+\varepsilon_{zz}q_z^2}.
$$

This is the $\mathbf G=\mathbf G'=0$ term of [Freysoldt et al., *Dielectric
anisotropy in the GW space–time method*, Comput. Phys. Commun. **176**, 1
(2007)](https://doi.org/10.1016/j.cpc.2006.07.018),
[Eq. (19)](https://arxiv.org/pdf/cond-mat/0608215#page=8). Here the macroscopic
tensor is held fixed for all momentum transfers. The direct kernel includes
the attractive sign and mesh weight $-W/(N_k\Omega)$, with $\Omega$ the
real-space unit-cell volume. Equal diagonal entries reproduce the direct
interaction of `V3DLAVG`.

At $\mathbf q=0$ and for $|\mathbf q|<\mathrm{KTOL}$, BeXos averages the screened
interaction over the centered reciprocal cell spanned by $\mathbf b_i/N_i$.
At a zone boundary each equally short image contributes its own $W$ times
its own vertices. Finite-$Q$ exchange stays bare. Both the optical and
finite-$Q$ BSE support this model at zero and finite temperature.

For the zero-temperature optical BSE with `DFT=S`, `BSE_SYM= PG` and
`BSE_SYM= ALL` retain only crystal operations whose Cartesian rotations
satisfy $R^T\varepsilon R=\varepsilon$. For example, on the cubic rocksalt
test mesh, `EDIEL= 3.5 3.5 3.5` allows 48 operations, `3.5 3.5 6` allows
16, and `2 3.5 6` allows 8. The kernel is even in $\mathbf q$, so the tensor
preserves time reversal when the underlying model and mesh allow it.
Use `BSE_SYM_CHECK= T` to inspect the usable group before solving.
Run `make test-v3daniso` to check the kernel and its cell integral.

Two-dimensional Coulomb interactions
------------------------------------

`COULOMB_POT= V2DTPV` is the two-dimensional interaction of Trolle, Pedersen
and Veniard, Sci. Rep. 7, 39844 (2017), Eq. (10), per unit area like `V2D`,
`V2DK` and `V2DRK`: the Coulomb interaction of two charges spread uniformly
across a slab of thickness d, screened by the finite-thickness model dielectric
function of their Eqs. (1) and (12),

```
W(q) = e^2 F(|q| d) / (2 eps0 A |q| eps_TPV(|q|))
F(b) = 2 (b - 1 + exp(-b)) / b^2
```

with `TPV_KAPPA`, `TPV_QTF` (1/Angstrom), `TPV_HWP` (eV), `TPV_THICKNESS` = d
(Angstrom), `TPV_ALPHA` and the half-spaces `EDIEL_T`, `EDIEL_B`; `EDIEL` other
than 1 switches the screening on (`EDIEL= 1` is the bare slab interaction
F/(2 eps0 A |q|)). eps_TPV is defined as the ratio of the bare to the screened
interaction, both averaged across the slab, so F is part of W: eps_TPV goes
back to 1 at large |q|, and without F the interaction would return to the
point-charge Coulomb there. F = 1 for d = 0. The q = 0 term is W averaged over
the k-grid cell around q = 0.

`TPV_CELLAVG= T` (default `F`) extends that average to the screened term at
every other q: W(q) is replaced by its mean over the k-grid cell centred at q,
the parallelogram spanned by `b1/NGX` and `b2/NGY`, so that the k sum
approximates the integral of W over the Brillouin zone instead of sampling it.
The mean is taken with 8 x 8 Gauss-Legendre points up to 3.5 cells from the
centre (the larger of the two cell coordinates of q), 4 x 4 points up to 10.5
cells, and the point value beyond. The exchange term (`EDIEL= 1`) keeps its
point values, and with the keyword unset the output is the same as without it.
It matters when the mesh step is not small against 1/r0, r0 = (`TPV_KAPPA` - 1)
`TPV_THICKNESS` / 2, where W goes from 1/|q| to about 1/(r0 q^2): the point
values of the first shells of cells do not resolve that crossover and the
excitons drift as 1/N with the mesh. For monolayer MoSi2N4 (d = 9.73
Angstrom, `TPV_KAPPA` 5.7, `EDIEL_T` = `EDIEL_B` = 1, 2+2 bands) the lowest
bright level A is 1.3243, 1.3184, 1.3118 and 1.3066 eV on the 24x24, 36x36,
48x48 and 60x60 meshes, and 1.2854, 1.2813, 1.2788, 1.2774 and 1.2766 eV on
the 24x24 to 72x72 meshes with `TPV_CELLAVG= T` (steps of 4.1, 2.5, 1.4 and
0.8 meV). The cell is a parallelogram, not the Wigner-Seitz cell, which splits
levels that the C6 symmetry makes degenerate by up to 0.65 meV. The average is
recomputed for every k-pair, and the Hamiltonian construction takes 1.4 to 7.7
times longer (the diagonalization is unchanged).

`BSE_QFOLD= M` (default `1`) is for the BSE of an M x M supercell run (a supercell of the cell
whose exciton is wanted, with the supercell's own k-mesh `NGX x NGY`). The direct kernel of a pair of
k-points K, K' needs the transfer q = K - K' + G for every reciprocal vector G of the periodic part of the
Bloch functions, and by default `wtb.x` keeps one term, the shortest image of q over the reciprocal
lattice of the run. For the folded states of a unit cell that term is the unit-cell kernel only for the
pairs whose own shortest transfer is also a shortest image of the supercell lattice (b/M), |q| below
|b|/(2M): the attraction at larger |q| is dropped and the excitons come out too high, by 21 (A) and 26 (B)
meV for M = 4 and by 60 and 70 meV for M = 6, whatever the mesh. With `BSE_QFOLD= M` the kernel is the sum
over the M^2 classes g of Gamma_SC/Gamma_UC, g = i B1 + j B2 (i, j = 0..M-1, B1, B2 the reciprocal vectors of
the run, Gamma_UC = M Gamma_SC), of the shortest image of {K - K' + g + Gamma_UC}, each with its own
W(|q|) (and `TPV_CELLAVG`) and its own vertices, weight 1 per class (equally short images within a class,
1e-4, share it); the vertices of the classes that do not connect two folded states vanish. The result is the
direct kernel of the unit cell for the folded states. The in-plane lattice vectors of the run (a1, a2) are
taken as the supercell's (a3 perpendicular to them), the transitions of the diagonal keep the transition
energy once (with the q = 0 image), and the exchange term is not changed. `BSE_FF= T` (the form-factor
file holds only the shortest images) and the q-path tools are not supported with M > 1, nor is a non-square fold
(the program stops for the first two); with `BSE_QFOLD` unset or 1 the output is the same as without it, to the last bit.
Monolayer MoSi2N4, 4 x 4 supercell (M = 4), `TPV_CELLAVG= T`, `CSHIFT= 0.05`: with all 32+32 bands on the 3x3
mesh the levels A and B are 1.228959 and 1.347226 eV, 0.21 and 0.22 meV above the 12x12 unit cell
(1.228752, 1.347008 eV; the two tight-binding models differ by that much), against 1.242593 and 1.365719
eV without the keyword (+13.8 and +18.7 meV); 24+24 bands give +2.5 and +1.9 meV and 12+12 bands +6.6 and
+14.5 meV (band truncation); on the 6x6 and 9x9 meshes with 12+12 bands the offset to the unit cell falls
from +23 and +23 meV (A) to +7 and +8 meV, the same truncation. The kernel is evaluated for 16 to 21 images
per pair of k-points and the vertex table (`WTB_KERNEL= fast`) is that many times larger (0.24 to 3.2 s on the
6x6 mesh), each rank storing only the pairs it uses, as for M = 1 (`fk_setup` takes M); W is kept for the last k-pair of each thread, so with `TPV_CELLAVG= T` (where the W of every matrix
element is otherwise recomputed) the Hamiltonian construction is shorter than without the keyword: 1.6 against
14.2 s on the 6x6 mesh and 8.6 against 49.7 s on the 9x9 mesh (12+12 bands, 4 threads). `make -j1 test-bse-qfold`
checks the images against brute force and the kernel sums.

`COULOMB_POT= V2DLAVG` is the strictly 2D constant-screened interaction
`W(q) = e^2 / (2 eps0 A Nk EDIEL |q|)`. For nonzero q it is identical to
`V2DL`; at q = 0 it averages `1/|q|` over the centered parallelogram spanned
by the two reciprocal sampling steps `b1/NGX` and `b2/NGY`. The average is
evaluated analytically by an edge integral, including nonorthogonal cells
and unequal mesh dimensions. Its normalization uses the sheet area, so it
does not depend on the vacuum height. `EDIEL= 1` gives the bare interaction;
other positive values divide both the nonzero-q and averaged q = 0 terms.
The direct term uses `EDIEL`, while finite-Q exchange is bare; the bare
form-factor exchange selected by `BSE_FF_EXCHANGE` is unchanged. The option
is available for zero- and finite-temperature BSE at Q = 0 and finite Q.
For neutral free-standing graphene, a constant Dirac-RPA factor can be used
as `EDIEL` (about 5.16 with the saved PBE/TZP Dirac velocity); this remains
a long-wavelength model rather than full-band screened `W_GG'(q)`.
Run `make -j1 test-v2dlavg` for independent cell-integral, screening,
normalization, cache, and zero-/finite-Q kernel checks. The application
regression is `python3 tests/test_v2dlavg_app.py /path/to/wtb.x`; optionally
pass `--baseline /path/to/old-wtb.x` and `--mpiexec /path/to/mpiexec`.

`V2DTAVG` and `V2DAVGTPV` instead use the cell-averaged truncated Coulomb
`4 pi e^2 (1 - exp(-|q| L/2)) / (V q^2)`, divided by `EDIEL` or by eps_TPV(q):
the point-charge 2D Coulomb times `2 (1 - exp(-|q| L/2)) / (|q| L)`, as if the
charges were spread over the whole cell height L instead of d. Their excitons
therefore depend on the vacuum: for monolayer h-BN (`V2DTAVG`, `EDIEL= 1.7`)
the binding energy of the lowest exciton drops from 1.38 to 0.86 eV when the
cell height grows from 12.5 to 25 Angstrom, while with `V2DTPV` it does not
change.

BSE kernel conventions
----------------------

All BSE kernels (Q=0 and finite Q, zero and finite temperature, `DFT=W` and
`DFT=S`) use the standard direct term

```
W(q) <c1|c2> <v2|v1>,    q = k1 - k2 - G,
```

with the hole overlap `<v2|v1>` (earlier versions used its complex conjugate
`<v1|v2>`), and with q the shortest image of the grid difference k1-k2: the
screened potential and the Wannier-centre phases are not periodic in q, and
the raw difference made the kernel depend on how the k-grid cell is chosen.
Where several images are equally short (the zone boundary), the kernels
average over them; the finite-Q exchange term takes the shortest images of Q
in the same way. Exciton oscillator strengths are contracted as
`|sum_j A_j^* <c|r|v>_j|^2`, consistent with these overlaps (earlier versions
used `A_j`).

Together with the Wannier-centre phases of `BSE_CENTER_FILE`, this keeps the
lattice symmetry of the kernel: in monolayer h-BN the lowest bright exciton is
the degenerate E' doublet, independent of the k-grid cell,
where the earlier kernel split it by 145 meV (36x36 grid), and the q-path
energies at the three M points agree to 0.5 meV (16 meV apart without the
centre phases). BSE Hamiltonians
(`BSE_HAM_SAVE`) and q-path checkpoints written by earlier builds hold the
earlier kernel and must be regenerated.

DFT=S direct kernel from per-state vectors
-------------------------------------------

For `DFT=S` every element of the direct kernel needs two vertices, the electron one
(c1 k1 -> c2 k2) and the hole one (v1 k1 -> v2 k2), each a sandwich of the states
`l` (at k1) and `r` (at k2) with the overlap matrices of the non-orthogonal basis,

```
V = 1/2 sum_ij conj(l_i) [ S(k1)_ij exp(iq.tau_j) + S(k2)_ij exp(iq.tau_i) ] r_j,    q = k1 - k2 - G.
```

Evaluated per element this is a dense N x N double sum (N = the number of basis functions),
repeated for every band pair that shares the same k1, k2: 78 ms per element on 4 threads for
the 4 x 4 x 1 MoSi2N4 supercell (N = 3104), about 3e6 core-seconds for a 9x9 mesh with 8+8 bands.
The phase factorizes, `exp(iq.tau_j) = e_j(k1) conj(e_j(k2)) conj(eG_j)`, so the default kernel
computes four vectors per state, once, with the overlap matrix of one k point at a time,

```
A = e(k1) * S(k1)^T conj(l),   L = conj(l) * e(k1),   R = conj(e(k2)) * r,   B = conj(e(k2)) * S(k2) r,
```

tabulates `V = 1/2 sum_j conj(eG_j) [A_j R_j + L_j B_j]` for all band pairs of every (k1, k2, image)
with small matrix products, and a kernel element is two table lookups. It is the same arithmetic in
another order: the elements differ from the per-element kernel by single-precision rounding
(`max |old - fast|` 3e-7 eV of a largest element of 2.6 eV, 4 x 4 supercell, 3x3 mesh, 8+8 bands,
2080 elements; 2e-7 of the largest element for the unit cell at 12x12), the excitons by less than 4e-6 eV.
The Hamiltonian of the supercell smoke test (3x3 mesh, 2+2 bands) takes 52 s with the per-element kernel
and 0.15 s with the table, the unit cell (12x12, 2+2 bands) 3.95 s and 0.14 s; the 81 overlap
matrices of a 9x9 mesh (6.2 GB) are no longer all stored. What is left is the diagonalization of
H(k) for every k and the single-particle optics.

Each MPI rank stores only the part of the table it uses. A rank builds the elements (i, j), i <= j,
of its blocks of the distributed Hamiltonian, i = (k1, c1, v1), j = (k2, c2, v2), so it needs the pairs
(k1, k2) of its row k points times its column k points with k1 <= k2, and for each pair the images
of `bse_q_images` (1 away from the zone boundary, 2 to 4 on it). The table is `nb^2` x (pairs, images) x
8 bytes, nb = NBANDSC + NBANDSV, about 1/P of that of all pairs on P ranks (the former table held all
nk^2 pairs on every rank, each with the largest image count), and it is freed once the Hamiltonian is
built, before the diagonalization. With `BSE_HAM_READ= T` it is not built. `log_bse_optics.dat` gives
its size on rank 0 and on the largest rank. The Hamiltonian is not changed: saved with `BSE_HAM_SAVE= T`
it is byte-identical to that of the former table, 1 to 6 ranks, 24x24 and 36x36 meshes of the
two-orbital model of `tests/test_nonorth_optics_app.py` (1+1 bands). On its 48x48 mesh on 2 ranks the
table goes from 648 to 43 MiB per rank and the peak resident size reported for the run from 787 to 193 MiB.

`WTB_KERNEL` (environment variable) selects it: `fast` (default), `old` (the per-element sandwich),
or `check` (both, on a regular sample of about 60 x 60 / 2 elements, the largest difference is
written to `log_bse_optics.dat`). The table is used for `DFT= "S"` without `BSE_FF`; `BSE_FF`, finite
temperature, `DFT= "W"` and the q-path BSE keep their kernels.

Independent-particle stage under MPI
-------------------------------------

The single-particle part of a BSE run (H(k) c = E S(k) c for every k, the optical vertices of all
transitions, the sorted `ipa_oscf*.dat` tables; at zero and at finite temperature) and the `IPA= T` tool share
their k points between the MPI ranks. Rank r takes a block of consecutive k points (`ipa_kblock`: nk/P points each, the first
mod(nk, P) ranks one more), diagonalizes them with OpenMP over the block, builds the vertices of their
transitions, and then every rank receives the eigenvectors and vertices of the others, one broadcast per
block (`ipa_share_kblocks_*`, in pieces of 16777216 elements); rank 0 sorts and writes the tables.
Before, rank 0 alone diagonalized while the other ranks waited, and then every rank computed the vertices
of all transitions, so that more ranks did not shorten the stage; `IPA= T` ran on rank 0 only.

With `DFT= "S"` and `BSE_CENTER_FILE`, the residual position term i delta/(delta + i SIGMA) <c|D(k)|v> of the
vertex rebuilt D(k), a sum over the lattice vectors of three N x N matrices (N the number of basis
functions), for every transition. D(k) is now built once per k point and contracted with all (c, v) pairs by
matrix products (`optdip_s_kall`, as `optsp_s_kall` does for dH/dk and dS/dk), in the BSE solvers and in
`IPA= T`, the finite-temperature solver and `IPA= T` also taking `optsp_s_kall`. 4 x 4 supercell of graphene (SIESTA, N = 544), 4 x 4 mesh,
32+32 bands, with the position file, `-O3`: the vertices take 23.1 s on 1 rank of 4 threads before and 0.06 s
now; on 4 ranks of 1 thread the stage took 4.7 s (eigensystems) + 120.7 s (vertices) and takes 1.2 s + 0.09 s.
With `TEMP` > 0 the vertices took 80.1 s (1 rank of 4 threads) and 321.9 s (4 ranks of 1 thread) and take
0.06 s and 0.09 s.

What is left is the diagonalization of H(k): the time of the stage is about ceil(nk / (P x threads)) times
that of one k point (0.3 s at N = 544, 3.0 s at N = 1224, one thread), and cores beyond the number of k points
do not shorten it. Going below that needs each H(k) split over a group of ranks (ScaLAPACK, ELPA); it is not
done, because while there are at least as many k points as cores the k points need no communication.
`log_bse_optics.dat` (`log_ipa-diel.dat` for `IPA= T`) gives the wall time of the eigensystems, of the
vertices and of sending the results, on the slowest rank. The outputs are those of the former code for 1 to 7
ranks, also with more ranks than k points (compare runs of the same number of threads: the threads of
`eigsys` change the eigenvectors of degenerate states): the BSE solver writes identical `ipa_oscf*.dat`
without the position file and for `DFT= "W"`, and with it they agree to the last printed digit (1e-6; the
sum is made by matrix products instead of a loop); `IPA= T` and the finite-temperature solver with `DFT= "S"`
agree to single-precision rounding (2e-6 of the value), since they did not have `optsp_s_kall` before, and are
identical for `DFT= "W"`. `tests/test_ipa_kblocks.F90` (`make -j1 test-ipa-kblocks`, and
`mpiexec -n 3 build/tests/test_ipa_kblocks.x`) checks the block partition, `optdip_s_kall` against `optdip_s`
and the transfers.

`IPA= T` together with `BSE= T`: the BSE solvers (`bsesolver` at `TEMP` = 0, `bsesolvertemp` otherwise) write the
same `ipa_oscf*.dat` and `tm_coef*.dat` as `IPA= T`, so the `IPA= T` pass is skipped when `BSE= T` (the log
says so). It would repeat the independent-particle stage, and at `TEMP` > 0 it would overwrite the tables
with the Fermi factors by those of `IPA= T`, which has no temperature. `IPA= T` alone is unchanged: at `TEMP` > 0 it
still gives the table without Fermi factors. Run a separate job with `TEMP` = 0 for the zero-temperature table
next to a BSE at finite temperature.

ELPA BSE diagonalization
-------------------------

The distributed optical-BSE solver can use ELPA instead of ScaLAPACK.  Build an
MPI+OpenMP executable with `makefiles/makefile-intel(ifx)+mkl+elpa` as the
`makefile.inc` template, after loading ELPA and Intel MPI modules that were built
against the same MPI implementation.  Set `ELPA_ROOT`, or override
`ELPA_FCFLAGS` and `ELPA_LDFLAGS` with the paths supplied by the cluster.
ELPA itself must have been built with OpenMP enabled; the code passes its
existing `nthreads` setting to ELPA as `omp_threads`.

Choose the ELPA solver in the input and launch with at least two MPI ranks:

```
BSE_ALGO= "elpa1"        # ELPA 1-stage solver ("elpa" is the same, as before)
BSE_ALGO= "elpa2"        # ELPA 2-stage solver
BSE_NSTATES= 200         # compute only the 200 lowest excitons (default 0 = all of them)
```

ELPA uses the existing 64-by-64 BLACS block-cyclic distribution.  ELPA builds
both triangles of the Hermitian matrix
and needs an additional distributed local matrix for the eigenvectors while
diagonalizing, so its matrix construction work and peak memory are respectively
about twice and one extra local BSE matrix per MPI rank. Executables built
without `-DELPA` reject `BSE_ALGO=elpa1`, `elpa2` and `elpa` explicitly. Other
distributed choices use ScaLAPACK `PCHEEV` for complex matrices and `PSSYEV`
for real matrices. Both ELPA drivers can read a full Hamiltonian saved by either
driver with `BSE_HAM_SAVE= T`. The space-group solver selects a driver for each
block as described below.

`BSE_ALGO= "cheevd"` (LAPACK `CHEEVD`, one rank) stops above dimension 32766, where its workspace no longer fits in
a 32-bit integer.  `BSE_ALGO= "cheevd64"` is the same solver through MKL's `CHEEVD_64` and is available only in
builds with MKL (`-DMKL`).  It needs about 4 times the memory of the Hamiltonian (some 50 GB at dimension 40000).

`BSE_NSTATES= n` computes only the `n` lowest eigenpairs (ELPA, or `BSE_ALGO=
"cheevr"`/`"cheevx"` in a run with one rank; on the q path, `cheevr`/`cheevx` with
any number of ranks, and `bse-kpath` output then has `n` bands), the optical
strengths of those states, and nothing for the others.  `bse_oscf.dat` and
`bse_oscf-pol.dat` then have `n` rows, and the spectra (`SPEC= T`), the exciton
lifetimes and the photoluminescence sum over those states: they are complete
only below the energy of the last one, which `log_bse_optics.dat` gives.  A value
above the dimension of the Hamiltonian means all the states.  `BSE_NSTATES` is
refused with the other solvers (`cheev`, `cheevd`, `PCHEEV`); the space-group solver
(`BSE_SYM= PG` or `ALL`, below) accepts it with every solver. `EXC_WF_F` must not exceed it.  The
spectra add to `CSHIFT` ten times the mean level spacing of the states in
`bse_oscf.dat` (`avgsme`, `optics.F90`), which with fewer states differs from its
value with all of them (`log_bse_optics.dat` gives it): to compare with a run
over all the states, change `CSHIFT` by the difference of the two.  With that
difference, the spectrum of 100 and 300 of the 576 states of a two-orbital test
model agrees with that of all the states to 6e-7 below the last of them.  The
eigenvector storage does not shrink with `n`, only the time does.

The 2-stage solver is faster than the 1-stage solver only for a part of the
eigenvectors.  Two-orbital model, `DFT= "S"`, 1+1 bands on a 72 x 72 mesh (5184
states), 4 MPI ranks of 3 threads on an Apple M-series laptop, ELPA 2025.06 with
the generic kernels built with `-O2 -fno-tree-vectorize`, wall time of the
diagonalization: ScaLAPACK `PCHEEV` 39.5 s,
`elpa1` 12.0 s (8.3 s for `BSE_NSTATES= 100`), `elpa2` 36.5 s (3.9 s for
`BSE_NSTATES= 100`, 8.8 s for 1000); energies agree with `PCHEEV` to 5e-5 eV
(the solvers run in single precision).  Measure on your machine and ELPA build.

The ELPA 2-stage solver can return wrong eigenvalues with status zero.  ELPA
2025.06 built with gfortran 15.2 at `-O2` did (its auto-vectorizer: standalone
tests of ELPA, double and single precision, any number of ranks, any kernel; the
same library built with `-O1`, `-O0` or `-O2 -fno-tree-vectorize` is right, and so
was a real-valued symmetric matrix), while its 1-stage solver was right; this is
why `elpa` stayed 1-stage.  After every ELPA diagonalization the solver therefore
checks that the eigenvalues lie within the Gershgorin bounds of the Hamiltonian
and, with all the states, that they add up to its trace, and stops with a
message otherwise (a gross failure only: an error of 1e-3 eV is not caught).
Build ELPA with `FCFLAGS="-O2 -fno-tree-vectorize"` if it happens, or use `elpa1`.
`python3 tests/test_elpa_solver_app.py /path/to/wtb.x --mpiexec /path/to/mpiexec`
compares `elpa`, `elpa1`, `elpa2` and `BSE_NSTATES=` with `cheev` on a generated
model, at `TEMP= 0` and `80`; run it on every new ELPA build.

BSE in the time-reversal real basis (`BSE_REAL`)
------------------------------------------------

`BSE_REAL= T` (default `F`) solves the optical Q=0 BSE of `bsesolver` as a **real symmetric** eigenproblem instead of a
complex Hermitian one. The Hamiltonian keeps its dimension $N=N_kN_vN_c$ but is stored in real single precision:
half of the memory, the real solvers (`SSYEV`, `SSYEVD`, `SSYEVR`, `SSYEVX`, ScaLAPACK `PSSYEV`, ELPA real) in place of
the complex ones, and the kernel is evaluated for half of the matrix elements. The spectra are the same.

**Which routine runs.** `BSE_ALGO= cheev`, `cheevd`, `cheevr` and `cheevx` are the names of the complex Hermitian drivers
of LAPACK; with `BSE_REAL= T` the keyword selects the real symmetric driver of the same family (`SSYEV`, `SSYEVD`, `SSYEVR`,
`SSYEVX`), never the complex one. With two or more MPI ranks every keyword but `elpa1`/`elpa2` is ScaLAPACK (`PSSYEV`, or
`PCHEEV` for `BSE_REAL= F`). The log (`Eigensolver:` line) names the routine that was called.

**Workspace of `SSYEVD`.** The workspace query returns the size in a single precision number, which holds every integer only
up to $2^{24}$. `SSYEVD` needs $1+6N+2N^2$ numbers, an odd number for every $N$, and for $N\ge2895$ it exceeds $2^{24}$ and
rounds down by one. LAPACK 3.10 and OpenBLAS round it up before they return it; MKL does not, so `LWORK` was one too small and
`SSYEVD` refused it (`INFO=-8`, reported as a failed diagonalization) for every $N\ge2895$ with MKL. The size is now taken from
the next single precision number above the query and never below the documented minimum (`rb_lwork`), and `INFO` of the
real solvers is checked for both signs. A matrix of $N>32766$ does not fit a 32-bit `LWORK` at all (the message says so):
use ScaLAPACK or ELPA.

**Parallel runs, with and without spin-orbit coupling.** The real matrix is distributed on the same BLACS grid as the
complex one (block size 64, an even number, so an $s,t$ couple of the real basis never splits across blocks) and solved by
`PSSYEV`, or by ELPA real (`BSE_ALGO= elpa1`, `elpa2`, `BSE_NSTATES=`). The vectors of the self-conjugate k points (real
vectors, or Kramers pairs with spin-orbit coupling) are made by the rank that owns the k block, and the partner of a k point
that lives on another rank is generated after the vectors are shared, so no rank count is special. Tested against the
serial complex solver on 2, 3, 4, 5, 6 and 8 ranks (grids 1x2, 1x3, 2x2, 1x5, 2x3, 2x4), without spin-orbit coupling and with
it (`DFT=S` and `DFT=W` layouts), for ScaLAPACK, ELPA 1-stage, ELPA 2-stage and `BSE_NSTATES= 1` and `50`: the energies
agree to $3.3\times10^{-5}$ eV. The real 2-stage ELPA solver is right with the ELPA build whose *complex* 2-stage solver
returns wrong eigenvalues (see the ELPA notes above), so `elpa2` can be used for `BSE_REAL= T` where it cannot for
`BSE_REAL= F`. ELPA fails (`status = -13`) when a rank holds no rows or columns of the matrix, that is for
$N\le64\,(n_{\rm columns}-1)$ (81 states on 3 or 8 ranks), with `BSE_REAL= F` as well: the run now stops before the build
with a message that names the matrix, the process grid and the alternatives (fewer ranks, or `BSE_ALGO= cheev`, which has no
such limit).

**The transformation.** Let $|a\rangle=|v\,c\,\mathbf k\rangle$ be the exciton basis of the k mesh.

1. *Time-reversal gauge.* For real $H(\mathbf R)$ and $S(\mathbf R)$ (time-reversal invariant model, no `SPIN_EXC`),
   $\psi^*_{n\mathbf k}$ is an eigenvector of $H(-\mathbf k)$ with the same energy. The k points of the mesh are
   paired, $\bar{\mathbf k}=-\mathbf k+\mathbf G$, and the eigenvectors, band energies and Fermi-level band index of
   $\bar{\mathbf k}$ are *set* to those of $\mathbf k$, conjugated: $\psi_{n\bar{\mathbf k}}=\psi^*_{n\mathbf k}$. This is a
   legitimate choice of eigenvectors, also inside a degenerate subspace. At a self-conjugate point
   ($\bar{\mathbf k}=\mathbf k$, e.g. $\Gamma$ and the M points of an even mesh) $H(\mathbf k)$ and $S(\mathbf k)$ are real, and
   the vectors of the bands of the BSE window are taken from the real solver (`SSYGV`) so that they are real.
   The state $|\bar a\rangle$ of the same bands at $\bar{\mathbf k}$ is then the time-reversed partner of $|a\rangle$.
2. *Symmetry of the matrix.* The diagonal energies, the direct kernel $W(\mathbf k-\mathbf k')\langle c\mathbf k|c'\mathbf k'\rangle\langle v'\mathbf k'|v\mathbf k\rangle$
   (under $\mathbf q\to-\mathbf q$ the shortest image of $\mathbf q$ goes to its negative, and the orbital-centre or
   form-factor phases to their complex conjugates, as the vectors do) and the exchange term obey
   $$H_{\bar a\bar b}=H_{ab}^{*}.$$
3. *Real combinations.* For each transition of each pair $\mathbf k<\bar{\mathbf k}$
   $$|s\rangle=\frac{|a\rangle+|\bar a\rangle}{\sqrt2},\qquad |t\rangle=\frac{|a\rangle-|\bar a\rangle}{i\sqrt2},$$
   and a state of a self-conjugate point stays as it is, $|e\rangle=|a\rangle$. The change of basis $U$ is unitary and block
   diagonal ($2\times2$ blocks $\tfrac1{\sqrt2}\begin{pmatrix}1&-i\\1&i\end{pmatrix}$ on $(|a\rangle,|\bar a\rangle)$).
4. *Matrix elements.* With $h_1=H_{ab}$ and $h_2=H_{a\bar b}$ every element of $U^\dagger HU$ is real:
   $$\langle s_a|H|s_b\rangle=\mathrm{Re}\,h_1+\mathrm{Re}\,h_2,\quad \langle s_a|H|t_b\rangle=\mathrm{Im}\,h_1-\mathrm{Im}\,h_2,$$
   $$\langle t_a|H|s_b\rangle=-(\mathrm{Im}\,h_1+\mathrm{Im}\,h_2),\quad \langle t_a|H|t_b\rangle=\mathrm{Re}\,h_1-\mathrm{Re}\,h_2,$$
   $$\langle e_a|H|s_b\rangle=\langle s_a|H|e_b\rangle=\sqrt2\,\mathrm{Re}\,h_1,\quad \langle e_a|H|t_b\rangle=-\langle t_a|H|e_b\rangle=\sqrt2\,\mathrm{Im}\,h_1,\quad \langle e_a|H|e_b\rangle=\mathrm{Re}\,h_1.$$
   Two complex kernel elements give four real ones (a $2\times2$ block), so the kernel is evaluated for half of the elements.
   The $s,t$ couples are adjacent in the matrix (the pairs first, then the self-conjugate points), so with the even
   block size of the distributed matrix a couple never splits between ranks.
5. *Eigenvectors and optical amplitudes.* The eigenvectors $\mathbf x$ of the real matrix are real. The optical amplitude of an
   exciton, $\sum_j A_j^*h_j$ with $A=U\mathbf x$, is $\sum_r x_r h'_r$ with $h'=U^\dagger h$ (the vertices $h$ are transformed once:
   $h'_s=(h_a+h_{\bar a})/\sqrt2$, $h'_t=i(h_a-h_{\bar a})/\sqrt2$, $h'_e=h_a$). The complex amplitudes $A=U\mathbf x$ on the states of the mesh
   are only rebuilt for the exciton wavefunction output (`BSE_WF`).

The time-reversal gauge fixes only the arbitrary phases of the eigenvectors; the exciton energies and the spectra do not
depend on it. Inside a degenerate level the single-state strengths in `bse_oscf.dat` are free (as for any eigensolver):
compare sums over a degenerate level or the spectra.

**Requirements** (the run stops with a message otherwise): a time-reversal invariant model: a real $H(\mathbf R)$ (largest imaginary part
below $10^{-4}$ eV), or the spin-orbit form of the next section, and the eigensolver energies $E(\mathbf k)=E(-\mathbf k)$
to $10^{-3}$ eV; `SPIN_EXC= 0`; a k mesh symmetric under
$\mathbf k\to-\mathbf k$ (an unshifted mesh, or a shift of half a mesh step: `SHIFT_1= 0.5/NGX` of the reciprocal vector;
a shift such as 1/36 on a 12-point mesh is not symmetric). The mesh, with `TEMP`, `BSE_HAM_SAVE/READ`, `BSE_EPH_FILE` and
`SPIN_EXC`, is tested first thing from the input alone, on every rank, before the tight-binding file is read or anything is
computed: the mesh $\mathbf k=\mathbf b_i(j/N_i+s_i)$ contains $-\mathbf k$ exactly when $2s_iN_i$ is an integer for each
direction, and the message names the offending `SHIFT_i`/`NG` and the shifts that work. `wtb_symmetry.x` reports it too. A Wannier90 model in an arbitrary gauge has a complex $H(\mathbf R)$ (the `three-way-V2DTAVG` MoSi2N4 benchmark has imaginary
parts up to 1.65 eV) and is refused: time reversal is then a symmetry represented by a unitary matrix on the orbitals, which is
not used (only the identity and the spin flip of the next section are). SIESTA (`DFT=S`, no SOC) and PAOFLOW models are real.
Not (yet) supported: `BSE_HAM_SAVE`/`BSE_HAM_READ`, `BSE_EPH_FILE`, `TEMP > 0`, the q-path BSE.

Before the build the run also tests the symmetry that the whole construction rests on, on a spread of states:
$H_{\tilde a\tilde b}=H_{ab}^{*}$ for the kernel (deviation, relative to $1+|H|$, in `log_bse_optics.dat`; above $10^{-4}$ the run
stops). A Coulomb potential or a form-factor model that is not even in $\mathbf q$ would fail it instead of giving wrong
spectra. All the potentials of `COULOMB_POT` pass it, and agree with the complex solver (energies to $10^{-4}$ eV), on the
generated test models with and without SOC (before the thread fix of `V1D` and `V1DL` described below).
`make test-v1d` checks `V1D` and `V1DL` against tabulated values and between 1 and 8 threads.
`make test-v1dt` checks the Bessel function arguments and the transverse integral for `V1DT`.

### Spin-orbit coupling (time reversal with $T^2=-1$)

A spinor model with spin-orbit coupling has $T=i\sigma_y K$, $T^2=-1$, and no basis makes $H(\mathbf R)$ real: the
single-particle space has no real structure. The **exciton** space has one: the pair operator $\Theta=T_e\otimes T_h$ has
$\Theta^2=(-1)(-1)=+1$. `BSE_REAL= T` therefore runs for these models too, with three changes (the real combinations, the
matrix elements, the solvers and the post-processing are those above):

1. *Time reversal on the orbitals.* $T=UK$ with $U=i\sigma_y\otimes1$, a signed permutation of the spinor components
   ($\psi_{\uparrow i}\to\psi^*_{\downarrow i}$, $\psi_{\downarrow i}\to-\psi^*_{\uparrow i}$), in the layout of the file: spin up
   orbitals first and spin down second (`DFT=S`, systype `SOC` or `NC`, as `siesta2wtb.py` writes them), or interleaved
   (`DFT=W`: $2m-1$ up, $2m$ down). The model must have it as a symmetry,
   $$H_{ij}(\mathbf R)=s_is_j\,H^{*}_{p(i)p(j)}(\mathbf R)\quad(s=+1\ \text{up},\ -1\ \text{down}),$$
   for $H$ and $S$ at every $\mathbf R$ (tested on the elements of the file, to $10^{-4}$ eV, and the two spin orbitals of an
   orbital must have the same centre); otherwise the run stops. A model with a real $H(\mathbf R)$ keeps $U=1$ (spinors without SOC
   included). The gauge of the pairs is $\psi_{n\bar{\mathbf k}}=U\psi^*_{n\mathbf k}$.
2. *Kramers partners at the self-conjugate k points.* At $\bar{\mathbf k}=\mathbf k$ the partner of a band is another band of the
   Kramers doublet, $T\psi_{2j-1}=\psi_{2j}$ and $T\psi_{2j}=-\psi_{2j-1}$ (the code keeps the first eigenvector of an isolated
   doublet and builds the second as $U\psi^*_{2j-1}$). The partner of $a=(v,c,\mathbf k)$ is then $\bar a=(\bar v,\bar c,\mathbf k)$, another
   transition of the same k point, and no unpaired $|e\rangle$ functions remain: every function belongs to an $s,t$ couple.
   The bands of the window must therefore be whole doublets there: **`NBANDSV` and `NBANDSC` even** (the Fermi level must
   not cut a doublet, `NOCPF` even) on a mesh that has self-conjugate points, otherwise the run stops. A mesh shifted by half a
   step has none and takes any number of bands. When several doublets coincide, the code selects each new pair in
   the orthogonal complement of the previous pairs using the overlap matrix $S$ and checks the final Gram matrix.
3. *Signs.* With $\sigma_n=+1$ for the first and $-1$ for the second member of a doublet and $\sigma_a=\sigma_c\sigma_v$, the
   time-reversed state is $\tilde a=\Theta a=\sigma_a\bar a$, and $\Theta\tilde a=a$ because $\sigma_{\bar n}=-\sigma_n$. Everything above
   holds with $\bar a\to\tilde a$: $H_{\tilde a\tilde b}=H_{ab}^*$, $h_2=H_{a\tilde b}=\sigma_bH_{a\bar b}$,
   $h'_s=(h_a+\sigma_ah_{\bar a})/\sqrt2$, $h'_t=i(h_a-\sigma_ah_{\bar a})/\sqrt2$, and the amplitude of $\bar a$ carries $\sigma_a$ in the
   complex amplitudes $A=U\mathbf x$. For the pairs $\mathbf k<\bar{\mathbf k}$, $\sigma=+1$. (Without these signs the pairs of a
   self-conjugate point built from the first member of one doublet and the second of another are mixed wrongly: the exciton
   energies of the generated test model change by 0.5 eV, and the kernel test above stops the run.)

The test model is a spinor version of the two-orbital insulator, $H=A\otimes1+i\sum_ab_a\otimes\sigma_a$ with real $A$, $b_a$.
Real and complex solvers agree to $10^{-4}$ eV in the exciton energies and to $10^{-3}$ in the strengths summed over
the levels closer than 1 meV (the exciton levels come in doublets a few $10^{-4}$ eV apart), for meshes with 4, 1 and 0
self-conjugate points, in both file layouts, with every serial solver, ScaLAPACK on 2 and 4 ranks and ELPA.
Not covered: a spinor model in an arbitrary Wannier gauge (its $U$ would have to be found numerically,
$H(\mathbf R)U=UH(\mathbf R)^{*}$; it would also give the complex-gauge Wannier models without SOC), `SPIN_EXC /= 0`, and the other
limits above. The real basis does not need the bands to be non-degenerate: it needs the window not to cut a Kramers doublet
at a self-conjugate point.

**Threads and the 1D potentials.** `COULOMB_POT= V1D` and `V1DL` run with any `NTHREADS`. Before December 2026 their
exponential integral shared its arguments between the threads: energies obtained with these two potentials and
`NTHREADS > 1` were wrong by up to about 1 eV and changed from run to run, and should be calculated again.

Measured with a `-O1 -fcheck=all` build, serial `cheevd`, 4 threads (the real build and diagonalization are `SSYEVD`; the
spectra of both paths agree to $10^{-4}$ relative, the energies of all states to $1.5\times10^{-4}$ eV, single precision):

| model (V2DLAVG/V2DTPV kernel, form factors, exchange) | N | build, complex → real | diagonalization, complex → real |
|---|---|---|---|
| graphene 12x12, 4+4 bands, half-step shifted mesh | 2304 | 34.6 s → 15.2 s | 5.4 s → 0.86 s |
| h-BN 36x36, 2+2 bands | 5184 | 186 s → 88 s | 68 s → 10.4 s |

The matrix itself takes half of the memory and the diagonalization workspace ($1+6N+2N^2$ single-precision numbers for
`SSYEVD` against $2N+N^2$ complex and $1+5N+2N^2$ real for `CHEEVD`) about half of it as well, so the peak of a `cheevd` run is
close to $12N^2$ bytes instead of $24N^2$ (`utils/bse_memory_estimate.py` reads `BSE_REAL` and estimates the real matrix and workspace).
`python3 tests/test_bse_real_app.py /path/to/wtb.x --mpiexec /path/to/mpiexec [--elpa]` compares the real path (all serial
solvers, ScaLAPACK, ELPA 1-stage) with the complex one on odd, even and non-square meshes, runs `cheevd` on a matrix
whose workspace is above $2^{24}$ numbers ($N=2916$), and checks the refusals.
The point-group symmetry of the structure is a further reduction that this does not use: see below.

Symmetry of the system
----------------------

`bin/wtb_symmetry.x < input.dat` reads a BeXos input file as `wtb.x` does and prints the symmetry of the system; the
same analysis is written to `log_bse_optics.dat` at the start of every optical BSE run (`WTB_SYMMETRY=off` in the
environment skips it; `WTB_SYM_TOL=` sets the tolerance on the positions, 3e-3 Angstrom by default). It reports:

* the point group (Schoenflies and Hermann-Mauguin names) and its order, with the number of operations of each class;
* every operation: class, rotation axis (normal of a mirror plane), angle, Cartesian matrix and fractional translation (the
  translation of a screw axis or glide plane, of the first space-group operation with that rotation);
* the pure translations of the cell: more than one means that the cell is a supercell of a smaller one;
* which operations map the k mesh (`NGX NGY NGZ`, `SHIFT_1..3`) onto itself, the group of the mesh, and whether the mesh is
  symmetric under $\mathbf k\to-\mathbf k$ (the condition of `BSE_REAL`);
* how well the Hamiltonian has the symmetry (below), and the group that can be used with this mesh and this Hamiltonian.

*How.* The candidates are the rotations that map the lattice onto itself; each is tried with the translations that take a
reference site onto a site of its own kind, and it is kept when every site goes onto a site of the same kind. A site is a
group of orbitals with the same centre; two sites are of the same kind when the species (`basis_set-*`), the number of
orbitals and shells and the on-site energy (summed over the orbitals of the site, which does not depend on how the
orbitals of a shell are rotated into each other) agree. Orbital centres come from `BASIS_SET=`; for `DFT=W` the
Wannier centres of `BSE_CENTER_FILE`, when it is given, take their place. The analysis is exact for atomic orbitals (`DFT=S`: species, shells and positions are
known). Wannier functions are not symmetry-adapted and their centres are symmetric only approximately, so for `DFT=W`
the sites are told apart by their number of orbitals only, `WTB_SYM_CLUSTER=` (Angstrom) groups the Wannier functions
of an atom into one site, a larger `WTB_SYM_TOL=` is needed, and the result is as reliable as the Hamiltonian check
(the MoSi2N4 Wannier model of the benchmarks gives C3v at 0.6 Angstrom instead of D3h). The geometry only says that the structure has the symmetry: the Hamiltonian is then checked
for every operation by comparing the norm of the block $\langle a,0|H|b,\mathbf R\rangle$ (and of $S$) between the orbitals of
two sites with that of the image block, which needs no rotation matrices of the orbitals; a deviation above $5\times10^{-3}$
(relative to the largest block) prints a warning, as for a strained model with the old positions.
`python3 tests/test_symmetry_app.py /path/to/wtb_symmetry.x` checks graphene (D6h), h-BN (D3h), a supercell, a model whose
Hamiltonian has less symmetry than its structure, and the meshes.

DFT=S crystal symmetry for the optical BSE
-----------------------------------------

For a zero-temperature optical BSE solve in space-group blocks, use the following settings and run
`bin/wtb.x < input.dat`. The model is idealized and averaged in memory. Check the reported changes to H,
S and the position matrix before interpreting a small splitting.

```text
DFT= S
BSE= T
BSE_SYM= PG
BSE_SYM_CHECK= F
BSE_ALGO= "cheevr"
```

For a solve with space-group symmetry and time reversal, change `BSE_SYM` to `ALL` and keep
`BSE_SYM_CHECK= F`. To check the model and predict the blocks without solving, use the following settings.

```text
BSE_SYM= ALL
BSE_SYM_CHECK= T
```

The check writes the report to standard output and `OUTPUT/log_bse_optics.dat`, then stops before the BSE solve.
`T` samples up to 20 k-point pairs, including zone faces, and tests the complete valence–conduction
blocks at those pairs. `FULL` checks both triangles of the entire matrix and accepts up to
2048 transitions. Only `FULL` caches that matrix, using 16 bytes per element on rank zero. The fast kernel,
`BSE_FF` and `BSE_FF_EXCHANGE` use the same matrix elements as the optical solver.

| Input | Default | Effect |
| --- | --- | --- |
| `BSE_SYM` | `NONE` | `TR` enables the existing `BSE_REAL` solver. `PG` uses complex space-group blocks. `ALL` also uses time reversal for real blocks and conjugate pairs. `PG` with `BSE_REAL= T` means `ALL`. |
| `BSE_SYM_CHECK` | `F` | `T` or `FULL` selects diagnostics. A check by itself selects `PG`. With `PG` or `ALL`, `F` runs the sampled checks and continues to the solve. |
| `BSE_SYM_GROUP` | `AUTO` | Select a closed subgroup with quoted operation numbers from the report, e.g. `"1,7"` or `"1-12"`. |
| `BSE_SYM_IRREPS` | `ALL` | Select the blocks for eigenvectors and oscillator strengths. Accepts `BRIGHT` or exact labels such as `"Ep,A2pp"`. |
| `BSE_SYM_TOL` | `1e-3` | Site tolerance in Å. |
| `BSE_SYM_HTOL` | `5e-3` | Maximum raw matrix discrepancy in eV for H. S and position tolerances scale by their largest entry, with a scale of at least one. |
| `BSE_SYM_STRICT` | `F` | Refuse failed requested operations, failed time reversal or optical checks. Limit the matrix tolerance to at most `1e-5` before scaling to expose small perturbations. |
| `BSE_SYM_AVERAGE` | `F` | With `NONE` or `TR` and `BSE= T`, run the existing full solver on the in-memory projected model. |

### Space-group blocks with and without time reversal

Each star is the set of distinct points reached from one representative k. At that representative, the
sewing matrices give the action on electron–hole pairs. For an irrep of dimension `d`, the code uses all
`d` projector columns. Only the little group of the representative is needed: a pivoted Cholesky
factorization of that projector gives the independent copies (no factorization when the little group
is trivial). The coset representatives carry them to the other points of the star when needed, so
the basis is stored only at the representative, about $n_t^2$ numbers per k point.

The kernel uses one row of k points per star. OpenMP assigns each pair of stars to one thread, keeping
all band pairs for a given pair of k points together. The code accumulates each irrep matrix directly and
uses Hermiticity for the opposite triangle. With one process, `BSE_ALGO` selects the LAPACK driver
`cheev`, `cheevd`, `cheevr` or `cheevx`.

With `ALL`, the grey group adds time reversal to the spatial operations. If it joins two distinct
spatial stars, the kernel needs just one representative for the pair. The log reports the number of
grey stars, how many join two spatial stars and the largest error in the time-reversal basis.

* For a real irrep (Frobenius–Schur indicator $+1$), a pair of stars gives the sum and the imaginary
  difference of time-reversed columns, each normalized by $\sqrt{2}$. Within a self-conjugate star the
  code factors the time-reversal sewing on the copies as $E^\dagger\Theta E=WW^T$ and uses $EW$.
  Covariance makes every point of the star give the same sewing, so it is formed at the representative.
  The matrix is real symmetric. The four `BSE_ALGO` choices above select `ssyev`, `ssyevd`,
  `ssyevr` and `ssyevx` respectively.
* For conjugate irreps (indicator 0), only one complex matrix is built and solved. Its conjugate
  supplies the other eigenvectors in the time-reversed basis. Each irrep still has its own label,
  projected dipoles and selection in `BSE_SYM_IRREPS`.
* With spin–orbit coupling the spinor time reversal squares to $-1$. It acts twice on a transition,
  giving $\Theta^2=+1$. The transition sewing is $D_c\otimes D_v^*$, so mirror parities enter as
  $p_c p_v^*$. At time-reversal invariant k points the band window must contain whole Kramers pairs.

For example, SIESTA h-BN on an 18×18 mesh with two valence and two conduction bands has 1,296 transitions.
The six matrices have orders 107, 107, 217, 108, 108 and 216. Each of the two modes stores 139,971
numbers. The full matrix stores 1,679,616 complex numbers (12.81 MiB).

| Mode | Representatives | Evaluated k pairs | Block storage |
| --- | ---: | ---: | ---: |
| `PG` | 64 | 11,709 of 20,736 | 1.07 MiB, complex |
| `ALL` | 37 | 6,615 of 11,988 | 0.534 MiB, real |

The log gives the matrix storage separately from the seed basis and fast vertex table. The line
`seed entries per rank` compares the stored representatives with the columns of the full stars.
The solver allocates workspace for one block at a time.

#### MPI distribution of the space-group blocks

The ranks share the irreducible IPA and sewing calculations. When any block is distributed, the
stars are divided among the ranks by estimated cost. Each star is built once by its owner, which
broadcasts the representative columns and sewing matrices, so all ranks use the same phases and
partner ordering. Otherwise rank zero builds every star. The independent matrices
share one BLACS grid with 64×64 tiles. Each matrix has its own block-cyclic layout. If any process
would have zero rows or columns, rank zero builds and solves that block with LAPACK. For example,
a 2×2 grid distributes orders above 64. Smaller blocks can coexist with distributed blocks.

* With `cheev`, `cheevd`, `cheevr` or `cheevx`, distributed blocks use ScaLAPACK `PCHEEV` or `PSSYEV`.
  Rank zero uses the requested LAPACK driver for small blocks.
* With an ELPA build and at least two ranks, `elpa` and `elpa1` select the one-stage solver.
  `elpa2` selects two stages for real blocks and one stage for complex blocks because of the
  complex two-stage failure described above. Each ELPA solve checks its own spectral bounds and,
  for a complete spectrum, its trace. Small blocks use `cheevr` or `ssyevr` on rank zero.
  `log_bse_optics.dat` records the driver, order and retained levels of every independent block.

Each pair of stars that shares an irrep is projected by one rank, chosen by its number of kernel
blocks (longest first). That rank evaluates the seed rows against the whole right star once and
projects them on every irrep. It then sends each element to the rank whose tile holds it. Both sides
derive the order of the elements from the pair list, so only the values travel (`MPI_Alltoallv`).
Exchange rounds keep each rank's sent and received values near 128 MiB. A round grows (up to 1 GiB)
when that leaves fewer than eight star pairs per OpenMP thread. ScaLAPACK reads the upper triangle. ELPA needs both triangles,
so the projecting rank also sends the adjoint of each off-diagonal patch. Without `BSE_FF`, each
rank's vertex table holds only the k pairs it projects. That is about $1/P$ of the needed pairs on $P$
ranks; on one rank it is about half of the seed rows against every k. The matrices stay distributed
throughout the build and solve.

The log gives the star pairs, the exchange rounds and the most data a rank sends or receives in one
round. It also gives the distinct k pairs, their sum across ranks (equal to the distinct count) and
the most on any one rank. With `BSE_FF`, workers receive the direct form factors and, when enabled,
the contracted exchange vectors.

The ranks contract their local eigenvector entries with the projected dipoles and sum the three
complex amplitudes per partner on rank zero. Only `BSE_WF` collects eigenvector columns, one
requested level at a time. Rank zero merges the levels and writes the same tables as a serial run.

#### Outputs and partial spectra

* Every level of a block contributes `d` states to the energy-ordered `bse_oscf.dat` and, with `CPOL= T`,
  `bse_oscf-pol.dat`. The IPA and optional transition tables retain the full mesh.
  `bse_irreps.dat` has one row per multiplet with the first state number (starting at 1), energy in eV,
  irrep, dimension and the sums of the xx, yy and zz strengths over its partners. The sums are independent
  of the choice of partner basis. Distinct irreps may have the same energy.
* `BSE_SYM_IRREPS= BRIGHT` computes eigenvectors only for irreps in the Cartesian vector representation.
  If the other irreps together hold more than $10^{-6}$ of the dipole weight (C9), it also selects the
  heaviest of them until the weight left out is at most $10^{-6}$.
  An explicit list selects the named irreps. In both cases the other blocks supply eigenvalues with zero
  strength, preserving the state count and the broadening for that count. Omitting a bright irrep removes
  its optical contribution. `BSE_WF= T` requires all requested states to belong to selected blocks.
* With `BSE_NSTATES= n`, each block supplies up to `ceil(n/d)` levels. ELPA receives this limit
  as `nev`. LAPACK `cheevr`, `cheevx` and their real counterparts can solve just that range.
  ScaLAPACK and the other LAPACK drivers diagonalize the block and retain the required levels.
  The merged list is cut to `n` states. If the cut splits a multiplet, `bse_irreps.dat` still gives
  its full dimension and summed strengths. Choose a cut after a complete multiplet for its full
  optical response.
  Only states requested by `EXC_WF_I` through `EXC_WF_F` are expanded into the transition basis.

### h-BN with form factors

A 36×36 SIESTA h-BN run with two valence and two conduction bands gives 5,184 states.
The table uses the same model and form factors averaged by `wtb_symmetrize.py --tr` for all three
solves. It includes exchange with a 100 eV cutoff (220 G vectors), `COULOMB_POT= V2DTAVG`,
`EDIEL= 3.5` and `BSE_ALGO= cheevd`. These are single wall-clock measurements with GNU Fortran 15,
`-O2 -fcheck=bounds`, one process, four OpenMP threads and one OpenBLAS thread. The total includes input,
checks and output. The offline averaging step is separate.

| Solver | Build (s) | Solve (s) | Total (s) | Matrices (MiB) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full complex | 13.68 | 70.62 | 84.58 | 205.03 | 593.2 |
| `BSE_REAL= T` | 19.45 | 10.73 | 30.45 | 102.52 | 380.6 |
| `BSE_SYM= ALL` | 0.82 | 0.14 | 1.97 | 8.54 | 294.6 |

`ALL` uses 127 representatives and evaluates 86,724 k pairs. Its solve time includes projecting
the dipoles. The form factors and exchange vectors alone account for about 260 MiB of storage.
Across the sorted spectrum, the maximum absolute difference from the full complex calculation
is 0.137 meV for `ALL` and 0.151 meV for `BSE_REAL`.

A separate full complex calculation on the raw model gives a maximum change of 1.678 meV
and a mean absolute change of 0.284 meV on averaging. The ground state shifts by 0.032 meV,
within the numerical spread of the solvers.

At 16.196 eV the full complex eigenvectors mix a dark `A1p` state and a bright `Ep` doublet
separated by 0.126 meV. The largest discrepancy in a single level's summed strength is 1.65%
of the peak strength. Matching the 3,455 levels by irrep and copy between `PG` and `ALL`
gives a maximum difference of 0.090% of the peak. For `ALL` and the full complex solve,
a Lorentzian convolution with 30 meV half-width on a 10 meV grid from 7 to 25 eV gives
a maximum difference of 0.094% of the peak.

#### MPI on the same 36×36 mesh

The table below uses the same averaged model and four OpenMP threads in total, split evenly
over the processes on one machine. Each row is a separate run with one OpenBLAS thread per
process. Wall time includes process launch. Matrix storage and peak RSS are maxima over
processes. The last column compares all 5,184 sorted energies with the full complex result.

| Mode | Driver | Processes | Wall (s) | Matrices (MiB) | Peak RSS (MiB) | Max energy error (meV) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `ALL` | `SSYEVD` | 1 | 1.93 | 8.54 | 294.4 | 0.137 |
| `ALL` | `PSSYEV` | 2 | 3.03 | 4.53 | 327.3 | 0.143 |
| `ALL` | `PSSYEV` | 4 | 4.65 | 2.41 | 320.8 | 0.127 |
| `ALL` | ELPA 1-stage | 2 | 3.68 | 4.53 | 323.1 | 0.139 |
| `ALL` | ELPA 2-stage | 4 | 4.50 | 2.41 | 323.3 | 0.136 |
| `PG` | `PCHEEV` | 2 | 4.59 | 9.06 | 333.2 | 0.126 |
| `PG` | ELPA 1-stage | 4 | 6.80 | 4.81 | 308.8 | 0.115 |

All six blocks are distributed in each MPI run. For this mesh, the single-process `ALL` solve
was fastest and had the lowest peak RSS. Each rank holds a copy of the direct form factors and
exchange vectors. Four ranks evaluated the 86,724 distinct `ALL` k pairs 165,311 times in total
with ScaLAPACK and 219,962 times with ELPA.

Matching levels by irrep and copy against single-process `ALL`, the largest difference in a
level's strength was 1.03% of the peak. Two `Ep` doublets near 15.648 eV, only 0.018 meV apart
in the serial run, exchange strength between solvers. Their combined in-plane strength varied
by less than 0.024% of that pair's strength. With the same 30 meV Lorentzian broadening as above,
all six MPI spectra agreed with the full complex calculation to within 0.10% of its peak.

### IPA and checks

For the IPA, `PG` diagonalizes H and S once per spatial star. `ALL` also pairs stars related by time reversal
when C4T passes. A failure at C4T falls back to the spatial list unless strict. C7T checks the kernel later.
MPI ranks divide the representative list and share those eigenvectors, energies and occupations. Each rank
then reconstructs the full mesh in its original order, using the orbital rotations and Bloch phases for spatial
images and the spin flip for time-reversed spinors. The optical routines evaluate all three dipoles at every k.
The transition count and storage for the band vectors still scale with the full mesh.

The `IPA eigsys` line gives the number of diagonalizations, the full mesh size and how many points each
symmetry supplied. The direct gap includes the scissor shift. The `NONE` and `TR` reference solves, including
`BSE_SYM_AVERAGE= T`, still diagonalize at every k.

The basis file needs species, centres, l and m in orbital order. Spinors use the SIESTA spin-major layout.
`BSE_CENTER_FILE` supplies the optional position matrix. The symmetry path rejects finite temperature, q paths,
Hamiltonian checkpoint input or output, exciton–phonon files, spin exchange and multilayer TPV. `ALL` needs
a mesh closed under k → −k. Check the input before using averaging on a deliberately distorted system.
It can remove small physical terms. The log gives the maximum change to each matrix.

* **C1–C5** match sites using unwrapped coordinates, verify space-group products modulo translations, compare
  the raw orbital blocks, select a largest closed subgroup and build the mesh maps. Supercells retain one
  representative per rotation. Rank zero projects the lattice, sites and matrices before distributing them.
* **C6–C9** check the kernel rules, exchange stars, band windows, sewing unitarity and optical covariance.
  A cut multiplet produces lists of safe valence and conduction counts. Degeneracy across the gap rejects the mesh.
  C7 reports the maximum absolute error and the maximum elementwise error divided by `1 + abs(H)`, with a
  relative limit of `1e-4`. Failed time reversal falls back to `PG` unless strict. C9 reports the
  elementwise dipole error, which grows with the number of bands, and the projection of the dipoles on
  every irrep, $w_\Gamma=\sum_a\langle d_a|P_\Gamma|d_a\rangle/\sum_a\langle d_a|d_a\rangle$. A weight
  above $10^{-6}$ outside the vector irreps, or position data that failed C4, gives a warning (an error
  with `BSE_SYM_STRICT= T`). `BRIGHT` then also solves the heaviest of those irreps until at most
  $10^{-6}$ is left out, and the log gives the weight of the irreps left out. With all irreps solved, the summed strengths of each irrep
  equal $w_\Gamma$ times the total.
* **C10** gives the multiplicity of each irrep, dimension, Frobenius–Schur indicator, vector content, parity
  counts and projected block storage and work. The sum of dimension times multiplicity must equal the number
  of transitions. `python3 utils/bse_memory_estimate.py input.dat --symmetry-log out/log_bse_optics.dat`
  reads these sizes and the IPA count. With a `PG` or `ALL` input, add `--ranks 4` to estimate the
  largest matrix allocation per rank, the additional distributed eigenvector matrix and the LAPACK
  workspace for blocks on rank zero. The estimate excludes internal ScaLAPACK and ELPA workspaces.
  Use `--symmetry pg` or `--symmetry all` with a check report to estimate the solve.
  The `ALL` estimate uses complex `PG` storage unless C10 confirms time reversal. Use `--symmetry check`
  or `--symmetry full` to estimate the diagnostics.

With the same symmetry options, `bin/wtb_symmetry.x` runs C1–C5 and C10 and prints site permutations and
integer offsets. It computes the band subspaces needed for C10. It omits kernel restrictions and optical checks,
so the usable group can be larger than in `wtb.x`. The default utility retains the structural report above.

The built-in finder needs no external symmetry library. For spglib, build in a fresh directory with
`SPGLIB_FCFLAGS=-DSPGLIB` and `SPGLIB_LDFLAGS="-L/path/to/lib -lsymspg"`. The Python averaging tool needs NumPy
and spglib. For example, `python3 utils/wtb_symmetrize.py model --rmatrix tb-NP_r.dat --ff tb-NP_ff.bin --tr`
writes new files in `model/sym` and a JSON report. When `wtb.x` refuses the Hamiltonian, or
some of its operations, because it is not symmetric enough (`BSE_SYM`, `BSE_REAL`), it prints the deviation and this
command with the files of the input. Use the new Hamiltonian together with the new basis set. Omit `--ff` for models without form factors. The table must
contain complete Q stars, including opposite vectors and tied images. `--check` only measures the input.

The same script takes `DFT= W` models of `wannier2wtb.py` (`-NP`, `-SOC` and `-SP`), with the `.chk` and `.amn` files of the
Wannier90 run next to them: `python3 utils/wtb_symmetrize.py DIR --tb wannier90-NP.dat --basis basis_set-NP --tr`.
The localized Wannier functions are kept: H is averaged in the basis of the projections, to which these files relate the
functions at each k, and taken back. `sym/` then holds only the new tight-binding file; the old one is not touched, and its
`basis_set`, `*_r.dat` (not symmetrized) and `*_ff.bin` go with the new one. It refuses a model whose projections do not
span the Wannier functions at some k (smallest singular value below 0.1). Monolayer NiO2 (16x16): the deviation of H goes
from 8e-3 eV to 2e-14 eV, the bands on the k mesh change by up to 1.3e-4 eV and the imaginary part of H(R), 2.4e-4 eV
before, for which `BSE_REAL= T` refused it, is zero. `BSE_SYM= PG` and `ALL` still require `DFT= S`.
A spin-polarized model (`PREFIX-SP.dat`) takes the seednames of its two runs, `--seed SEED_UP --down SEED_DN`. Each spin is
averaged by itself, over the operations that keep the magnetic moments: atoms whose mean orbital energies differ by more
than 0.05 eV, in either spin, count as different species (the sublattices of an antiferromagnet); the operations that
exchange the spins are not used. `--tr` then only makes H(R) real, as it is without spin-orbit coupling.
`python3 tests/test_sym_wannier.py` tests it on synthetic Wannier90 files; the SP case has not been run on a real model.

From a scratch copy, `make test-symmetry` runs the model and Fortran driver tests, `make test-sym-full` runs
the Python round trips and `make test-bse-sym` runs application checks. The last target also compares the
reconstructed IPA with a direct diagonalization at every k of the same projected model. It checks occupations,
energies, the gap, the band subspaces in the overlap metric and the three dipoles in a common band gauge.
It compares `PG` and `ALL` with `BSE_SYM= NONE` and `BSE_SYM_AVERAGE= T` on the same model, including the direct and
exchange form factors, folded kernel, four LAPACK drivers, partial spectra and ground-state density.
It checks complex conjugate pairs, spinor wavefunctions, and recovery of `PG` when C4T or C7T fails.
Set `PYTHON` on the make command if needed. Pass `--model DIR` to `tests/test_sym_roundtrip.py` or
`tests/test_bse_sym_app.py` to also check a SIESTA h-BN or graphene directory with `tb-NP.bin`, `basis_set-NP`
and `tb-NP_r.dat`. When running the application script directly, add `--ipa-driver build/tests/test_sym_ipa.x`
for the full-mesh comparison on each rank.

For MPI, build the executable and IPA driver with the same MPI compiler and run the script from
the scratch copy. The following command exercises ScaLAPACK, ELPA and the rank-zero fallback.

```
python3 tests/test_bse_sym_app.py bin/wtb.x --ipa-driver build/tests/test_sym_ipa.x \
    --mpiexec "$(command -v mpiexec)" --ranks 4 --elpa
```

Repeat with `--ranks 2` for a 1×2 grid. Omit `--elpa` for a build with ScaLAPACK alone.
The MPI tests check mixed block sizes, real and conjugate complex blocks, selected eigenvectors,
partial spectra, optical strengths, wavefunctions and the per-rank matrix estimate.

Input file format
-----------------

Each line of the input file is `KEY= value`. Any number of blanks or tabs (or none) may surround the key, the `=` and the
value (`NGX=24`, `NGX = 24` and `NGX=<tab>24` are the same), keys may be upper or lower case, a comment starts at `#` or `!`
(outside quotes), and blank lines are skipped; Windows line endings are accepted. A value is the text between matching
quotes, or the first word after the `=` (an unquoted path with `/` is read as it is). For `COULOMB_POT= V3DANISO`,
`EDIEL` also accepts three unquoted values on one line. A line without `=` and an unknown key are ignored, as before.

BSE q-path MPI parallelism
--------------------------

The BSE q-path calculation (`BSE_BND= T`) can distribute independent exciton
momenta over MPI ranks.  The default is:

```
BSE_KPATH_MPI= Q
```

Each rank diagonalizes complete fixed-Q BSE Hamiltonians for a cyclic subset of
the requested path, and rank zero collects the eigenvalues and writes the
q-path output.  This is therefore most useful when the number of q-path points
is at least the number of MPI ranks.  `HYBRID` is reserved for a future mode
that will split ranks into multiple intra-Q communicator groups; it is not yet
implemented and is rejected explicitly.

For restartable q-path calculations, enable per-Q checkpoints:

```
BSE_KPATH_CHECKPOINT= T
BSE_KPATH_CHECKPOINT_FILE= bse_kpath_checkpoint
```

Each completed Q point writes its eigenvalue block in the output directory as
`<prefix>_q########.bin`.  On the next run with the same option, valid
files of the same calculation are reused automatically; missing or incomplete
files are recalculated.  Each file keeps the input it was made with, as the
matrix of `BSE_HAM_SAVE=` does.  Checkpoints made with another input are
recalculated and overwritten; the flags that differ are listed at the start of
the q loop, on the screen and in `log_bse_kpath.dat`.  Checkpoints of earlier
versions of `wtb.x` do not hold the input: they are used, with a warning.
To keep the checkpoints of two calculations in one
folder use different prefixes.  The file is first written as a temporary
file and then atomically renamed, so an interrupted write cannot replace a
previous valid checkpoint.  Checkpoints are native binary files: reuse them
only with the same executable and platform.
`python3 tests/test_kpath_checkpoint_app.py /path/to/wtb.x [--mpiexec /path/to/mpiexec]` checks it.
Wavefunction requests recompute each Q because these checkpoints contain only energies.

BSE q-grid sampling
-------------------

`KPATH_BSE=` normally points to the legacy q-path file: an even number of
endpoints, then the number of points per segment, then the endpoint records.
That format is unchanged. The same file can now instead request a uniform
reciprocal-space grid:

```
GRID
8 8 1
0.0 0.0 0.0
```

The first line selects grid mode. The second gives `Nq1 Nq2 Nq3`; the optional
third line is a shift in units of a grid spacing and defaults to `0 0 0`.
Thus the example covers an 8-by-8-by-1 grid and includes Gamma. A shift of
`0.5 0.5 0.0` creates a half-grid-shifted mesh. The grid is enumerated in the
reciprocal-lattice basis and passed to the finite-Q BSE solver in Cartesian
coordinates. In grid mode `bands_bse.dat` has four columns: Cartesian
`qx qy qz` and exciton energy. Path mode retains its existing two-column
path-distance/energy output and `KLABELS-BSE.dat` file.

BSE memory estimates
--------------------

Before allocating a dense BSE Hamiltonian, the BSE log and standard output now
report its exact storage as a default-precision complex matrix (8 bytes per
element). Optical BSE reports both the global dense equivalent and, for a
distributed run, the rank-zero local block. For `BSE_SYM= PG` or `ALL` the log gives the
combined block storage and, with MPI, the maximum matrix storage on any rank. Use
`--symmetry-log` with a C10 report for these estimates. Finite-Q BSE reports the full
matrix per active rank because MPI-over-Q assigns complete Q sectors to ranks.

For a pre-run estimate, use:

```
python3 utils/bse_memory_estimate.py input.dat --nodes 4 --threads 8
```

The script reads `NGX`, `NGY`, `NGZ`, `NBANDSC`, `NBANDSV`, `BSE_ALGO`,
`PARAMS_FILE`, (for `BSE_FF`) `BSE_FF_FILE` and `BSE_FF_EXCHANGE`, which every
rank holds while it builds its part of the Hamiltonian, and (for `BSE_BND`)
`KPATH_BSE` (and, with `BSE_FF`, the direct part of `BSE_FF_FILE`, which each active rank holds). `--nodes` means MPI ranks, not
physical compute nodes. It reports the Hamiltonian, explicit source-array peak
per rank, and a conservative planning value that includes source-level
OpenMP eigensystem scratch and a configurable safety factor. MPI/OpenMP,
BLAS, ELPA, allocator, and operating-system overhead are outside the source
model; add a per-thread reserve with `--external-thread-mib` when appropriate.

The Siesta/Honpas Hamiltonian extract script (siesta2wtb.py) was tested in SISL version 0.16.2, could not be work in other versions.
`siesta2wtb.py file.fdf --rmatrix` also writes `tb-*_r.dat`, the position matrix `<a,0|r|b,R>` of the basis (its `BSE_CENTER_FILE`, see above); it needs the `*.ion.nc` or `*.ion.xml` files SIESTA writes next to the fdf.
The PAOFLOW script, `paoflow2wtb.py prefix.save [--configuration minimal|standard|extended] [--basispath DIR] [--pthr 0.95] [--shift auto]`, builds the PAOFLOW tight-binding Hamiltonian of a Quantum ESPRESSO run (projections, projectability, pao_hamiltonian; the save directory of a pw.x run on a Monkhorst-Pack grid) and writes it for both readers: `paoflow-NP.dat` with `paoflow_r.dat` (the orbital centres, for `BSE_CENTER_FILE`) for `DFT=W`, `tb-NP.dat` with `basis_set-NP` for `DFT=S`. H(R) is placed at the minimal images of each orbital pair, as Wannier90's `use_ws_distance`. It was tested with PAOFLOW 3.0.0, unpolarized runs only; run it with `mpirun` to use PAOFLOW's MPI parallelism.
`wannier2wtb.py seedname [--efermi E]` writes `seedname-NP.dat`, the `DFT=W` tight-binding file (the WanTiBEXOS header followed by `seedname_hr.dat`), from a Wannier90 run (`seedname.wout`, `seedname_hr.dat`); `seedname_r.dat` is its `BSE_CENTER_FILE`.

Orbital form factors
--------------------

`siesta2wtb.py`, `paoflow2wtb.py` and `wannier2wtb.py` take `--formfactor --mesh NGX NGY NGZ` to also write
`*_ff.bin`, the form factors of the orbitals of the tight-binding basis,

```
F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>,
<c k| exp(iQ.r) |c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
```

with which the pair densities of the tight-binding states are exact instead of point-centred
(`sum_m c_m^* c'_m exp(iQ.t_m)`); `F(R; 0)` is the overlap. The file holds two sets of Q:

- every shortest image q - G of the vectors q of the BSE mesh `NGX NGY NGZ`, ties on the zone
  boundary included, as `bse_q_images` chooses them: the direct term;
- the G != 0 with hbar^2 G^2/2m up to `--ff-ecut` (default 100 eV): the exchange term (the local
  fields).

The size of the file is printed before anything is computed; above 1 GB the scripts ask for
confirmation, and stop when they cannot ask (a batch job), unless `--yes` is given. The layout (a
little-endian stream in single precision, for `access='stream'`) is described in
`utils/wtb_formfactor.py`, which the three scripts share. The BSE reads them with `BSE_FF` (below).

- SIESTA, `siesta2wtb.py file.fdf --formfactor --mesh ...`: the numerical orbitals of the
  `*.ion.nc` or `*.ion.xml` files, integrated where they overlap (`--ff-spacing`, default 0.15 A:
  for h-BN with a DZP basis the lowest exciton is within 0.01 meV of 0.1 A, in a fifth of the
  time, and 0.3 A moves it by 10 meV); `F(R; 0)` is checked against SIESTA's overlap.
- PAOFLOW, `paoflow2wtb.py prefix.save ... --formfactor --mesh ...`: the Loewdin orbitals of the
  model, from PAOFLOW's orthonormalised Bloch sums on its k grid; `--ff-tail` (default 1e-3) sets
  their radii from their own norm. The pseudo-atomic orbitals, whose radii are smaller, give the
  first estimate of the size printed before PAOFLOW starts; the final size follows before the
  integrals. The Loewdin orbitals of the box-state bases (`--configuration standard`,
  `extended`) are delocalized: for monolayer h-BN 1% of their norm lies beyond 6-11 A. With the
  minimal basis the default tail gives a 0.042 GB file on a 36x36 mesh, with the lowest exciton
  within 0.15 meV and the exchange term unchanged against `1e-6` (0.17 GB, nine times the time);
  the box-state bases have radii of 8.6-16 A at that tail and files of 4.6 GB (standard) and
  8.5 GB (extended), 2.1 and 3.7 GB at `1e-2`, 46 and 76 GB at `1e-6`. For standard use
  `--ff-tail 1e-1` (0.88 GB on a 36x36 mesh): it puts the lowest exciton 0.8 meV above that of
  the exact plane-wave vertices and the exchange term within 0.1 meV of them (V2DTPV, 2+2
  bands), and the file takes 42 min on 4 cores. For extended use `3e-2` (2.32 GB): the lowest
  exciton 0.6 meV above, its E' doublet split by 0.12 meV and the exchange term within 0.03 meV,
  in 7.7 h on one core with a peak of 7.5 GiB of memory, of which the Loewdin orbitals on
  the supercell of PAOFLOW's k grid take 3.3 GiB (24x24); at `1e-1` (1.33 GB) the lowest
  exciton is 3.4 meV above and the doublet splits by 1.1 meV. Radii from the pseudo-atomic
  orbitals, before, left 1-11% of their norm out and moved the lowest exciton by 5-12 meV.
- Wannier90, `wannier2wtb.py seedname --formfactor --mesh ...`: the Wannier functions Wannier90
  plots (`wannier_plot = .true.`, `wannier_plot_format = xcrysden`, `wannier_plot_mode = crystal`,
  a `wannier_plot_supercell` that holds each function, on UNK files of pw2wannier90 with
  `write_unk = .true.` and `reduce_unk = .false.`), with their phases matched to `seedname_r.dat`;
  real Wannier functions only. `--ff-radius` (default 5) times the square root of each spread sets
  their radii; the plot supercell should reach that far. The script prints the norm of each function
  within its radius and how far `F(R; 0)` is from the identity: check both.

`utils/ff_gpu.py` computes the same files on NVIDIA GPUs (PyTorch). Its first argument is the converter of
`wtb_interfaces` the files come from; the options that follow are those of that converter:

```
python3 utils/ff_gpu.py siesta2wtb-hsx RUN.HSX --formfactor --mesh 24 24 1 --ff-only
python3 utils/ff_gpu.py wannier2wtb SEEDNAME --ff-only --mesh 37 37 1 --ff-load --yes
python3 utils/ff_gpu.py openmx2wtb --help
```

It takes the converters that integrate on a real-space grid: `abacus2wtb`, `cp2k2wtb`, `gpaw2wtb`,
`honpas2wtb-hsx`, `openmx2wtb`, `paoflow2wtb`, `pyscf2wtb` (only `--ff-method grid`), `siesta2wtb`,
`siesta2wtb-hsx`, `wannier2wtb` (`--ff-unk` or `--ff-load`) and `yaehmop2wtb`, for chains, layers and bulk.
`gaussian2wtb` and the others use quadratures or analytic integrals and run on the CPU only. The converter and
PyTorch may be in different Python environments: `FF_GPU_PYTHON=/path/to/python` names the one with PyTorch.
`FF_GPUS=0,1` chooses the cards. Each finished lattice vector is kept in `ff_parts_*/`, so a run that stops continues
when it is started again; delete the folder at the end. `python3 tests/test_ff_gpu.py` compares it with the CPU
integrals on random functions.

The optical BSE (`BSE= T`, Q=0, at zero and finite temperature) uses them with

```
BSE_FF= T                    # default F: the file is not read
BSE_FF_FILE= "hbn_ff.bin"
BSE_FF_EXCHANGE= T           # optional, default F: the exchange term
BSE_FF_ECUT= 50              # optional: the G of the exchange term up to 50 eV (default: all)
```

(quote file names that contain a `/`, as for `OUTPUT`). `BSE_FF= T` replaces the point-centre
vertices of the direct kernel (the Wannier-centre phases of `BSE_CENTER_FILE` for `DFT=W`, the
orbital centres of `BASIS_SET` for `DFT=S`) by the pair densities of the orbitals,

```
<c k1| exp(iq.r) |c' k2> = sum_mn c_m(k1)^* c'_n(k2) sum_R exp(ik2.R) F_mn(R; q),
```

at each shortest image q of k1-k2, for `DFT=W` and `DFT=S` alike. The optical vertex does not
change (`BSE_CENTER_FILE` gives the position matrix). The number of orbitals and the lattice must be
those of the tight-binding file, and the BSE mesh must divide the `--mesh` of the file; the solver
checks that every q of the BSE mesh is in the file, and writes to the log the largest deviation of
the overlaps of the BSE bands, computed from F(R; 0), from the identity (for `DFT=S`, F(R; 0) is
S(R)). `BSE_FF_EXCHANGE= T` adds the exchange term with the G != 0 of the file,

```
K^x(vck, v'c'k') = spinf sum_G v(G) <c k| exp(iG.r) |v k> <v' k'| exp(-iG.r) |c' k'>,
```

v(G) = e^2/(eps0 G^2 N_k Omega) the bare Coulomb interaction (for `SYSDIM= "2D"` truncated at half the
cell height, as `V2DT`; 1D and 0D systems are not implemented), spinf = 2 for the singlets of an
unpolarized (NP) model and 1 otherwise. G = 0 is left out, so the BSE gives the macroscopic
dielectric function with local fields, as Yambo's exchange term (`BSENGexx`); without the exchange
term the excitons of an unpolarized model are the triplets. In a layer the G along the axis hardly
couple in-plane transitions (for h-BN they do not move the lowest exciton); the first shell with an
in-plane component is at 32 eV, and 60 eV give 95% of the shift of 100 eV, the default of
`--ff-ecut`. `BSE_FF_ECUT` converges the term with one file. Saved Hamiltonians
(`BSE_HAM_SAVE`) record whether the form factors and the exchange term were used. `BSE_CENTER_GRAD`
cannot be combined with `BSE_FF`.

The q-path BSE (`BSE_BND= T`, at zero and finite temperature) takes `BSE_FF` and `BSE_FF_FILE` as well. At the
exciton momentum Q the electrons are at k+Q and the holes at k, and the direct kernel is

```
K^d(vck, v'c'k') = W(q) <c k+Q| exp(iq.r) |c' k'+Q> <v' k'| exp(-iq.r) |v k>,   q = k - k',
<c k1+Q| exp(iq.r) |c' k2+Q> = sum_mn c_m(k1+Q)^* c'_n(k2+Q) sum_R exp[i(k2+Q).R] F_mn(R; q),
```

with the hole vertex of the Q=0 BSE, at the same shortest images q of k1-k2 (averaged over the equally short ones).
The q of the kernel are differences of mesh vectors whatever Q is, so the file written for the Q=0 BSE is used as it
is, for every Q of the path or grid; only its direct Q are read on the q path. Only the Bloch sum of the electron
vertex moves from k2 to k2+Q, and as it is periodic in k, Q and Q+G give the same excitons. The checks are those of
the Q=0 BSE (the BSE mesh divides the mesh of the file, every q of the mesh is in it), and the log gives the largest
deviation from the identity of the overlaps of the BSE bands at k and at k+Q computed from F(R; 0), over the Q
computed in the run. The exchange term of the exciton momentum Q+G has no form factors in the file of the mesh (its
Q is not on the mesh): with `BSE_FF_EXCHANGE= F` (default) it keeps the centre phases of Q (the Wannier centres of
`BSE_CENTER_FILE` for `DFT=W`, the orbital centres of `basis_set-*` for `DFT=S`), and with `BSE_FF_EXCHANGE= T` it
takes the form factors of Q+G, with the local fields, from one extra file per Q of the path or grid (below). With
`BSE_FF= F` the q path is as before, to the last bit. `BSE_QFOLD` > 1 is not supported on the
q path. Monolayer h-BN (DZP basis, 36x36 file, 12x12 mesh, 2+2 bands, `V2DTPV`): with form factors the q path at
Q = Gamma gives the levels of the Q=0 BSE with `BSE_FF` (no exchange at Q = 0) to 9e-5 eV on all 576 states, while
the point-centre kernel differs from it by 35 meV for the lowest one; the lowest exciton goes up by 25 to 38 meV
over the point centres for Q = b1/12, (0.2, 0.1, 0), K and (0.35, 0, 0) b_i, and Q and Q+G agree to 5e-5 eV.
`make -j1 test-bse-ff-kq` (`tests/test_bse_ff_kq.F90`) writes a form-factor file for two
orbitals, reads it with and without `direct_only`, and compares `matrizelbsekq` and `matrizelbsekqtemp` with a sum over
R written out in the test: Q off the mesh, Q+G, Q = 0 against `matrizelbse`, a pair with two equally short images,
Q changed and repeated in a row (the cache of the electron Bloch sum), and four OpenMP threads.
`python3 tests/test_bse_ff_kq_app.py /path/to/wtb.x [--baseline /path/to/old-wtb.x] [--mpiexec /path/to/mpiexec]`
runs the two-orbital model of `tests/test_nonorth_optics_app.py` with a form-factor file written by the test (the
midpoint form S(R) exp[iQ.(t_m+t_n+R)/2]): Q = Gamma of the q path against the Q=0 BSE with `BSE_FF`, Q against Q+b1
and Q-b2, `BSE_FF` against the point-centre kernel at Q != 0, `BSE_FF= F` against an older executable (byte for byte)
and two ranks against one.
`make -j1 test-bse-ff-exlay` (`tests/test_bse_ff_exlay.F90`) tests the two extensions below with the same kind of
synthetic file: `ff_exchange_setup_q` (U(G,T) against the sums over G and R written out, with and without `BSE_FF_ECUT`, and
a file of another Q refused), `ff_adopt_exchange` and the matrix element with the exchange term (which replaces the
centre-phase exchange), the layer parts of the vertices (`ff_set_layers`, `ff_direct_vertices_kql`, `ff_direct_vertices_l`)
against sums over R, `v2dtpvl` against `tpv_layer_g`, and the layered matrix element of `matrizelbsekq` (pairs, images, Q,
the diagonal element, with and without `TPV_CELLAVG`; `TPV_LAYERS= 3` against `TPV_LAYERS= 1`).

*Exchange term with local fields at Q != 0 (`BSE_FF_EXCHANGE= T` on the q path, zero temperature).* As at Q=0 the
exchange term is `spinf sum_G v(Q+G) rho_vck(Q+G) rho_v'c'k'(Q+G)^*`, `rho_vck(Q+G) = <c k+Q| exp(i(Q+G).r) |v k>`, with
the truncated Coulomb interaction of the Q=0 term (half the cell height for `SYSDIM= "2D"`, `BSE_FF_ECUT`), the spin
factor 2 for `NP`, and, now that Q is not zero, the G=0 term included (the long-range part of the exchange, which the
Q=0 BSE leaves out to get the macroscopic dielectric function). It needs F_mn(R; Q+G) for every G, which depends on Q:
`utils/ff_qpath.py FDF OUTPREFIX QFILE [--ecut E] [--first N --last M] [--skip-existing]` writes one file per Q of the
`KPATH_BSE` file QFILE (path or `GRID` format, in the order of the q loop of `wtb.x`), `OUTPREFIX.x<8-digit index of the
Q>`, in the layout of `utils/wtb_formfactor.py` with no direct Q; OUTPREFIX is the `BSE_FF_FILE` of the run. The files are
independent, so ranges of Q can be generated in parallel (`--first`, `--last`), and they are large (about 0.35 GB per Q for the h-BN
bilayer at 100 eV), so delete them after the run. The run reads the file of each Q, builds
U(G,T) of the transitions of that Q (`ff_exchange_setup_q`; it stops if the file is not for that Q) and the matrix
elements add `ff_exchange_element`. The finite-temperature q path does not apply `BSE_FF_EXCHANGE`.

*Density matrix elements of the excitons at Q (`BSE_WF= T` with `BSE_FF_EXCHANGE= T` on the q path, zero temperature).* For
the states `EXC_WF_I` .. `EXC_WF_F` the run writes `<OUTPUT>exc_dens_q<8-digit index of Q>.dat` with the amplitude
`rho_lambda(Q+G) = sum_T A_T^* <c k+Q| exp(i(Q+G).r) |v k>` (A the eigenvector of the BSE Hamiltonian over the transitions
T = (v,c,k), the matrix elements the ones of the exchange term, `ff_exciton_density`): one row per state with its energy,
`|rho(Q)|^2/N_k` (G=0, the strength with which a probe of momentum Q, as in electron energy loss or inelastic X-ray
scattering, creates the exciton: a longitudinal quantity, not the transverse optical absorption), and the expectation values
of the exchange term, `spinf v(Q) |rho(Q)|^2` (G=0) and `spinf sum_G v(Q+G) |rho(Q+G)|^2` (all G of the file, `BSE_FF_ECUT`).
The first line gives Q (Cartesian), the second N_k, the number of exchange vectors and the index of G=0. At Q=0 the file has no
G=0 vector and `|rho|^2` is written as 0. For Q -> 0, `|rho|^2/|Q|^2` times N_k tends to the dipole strength of the Q=0 solver
(`bse_oscf.dat`) for the longitudinal member of a doublet, the transverse one has none. `BSE_WF= T` also writes the
`exc_wf_*`/`exc_den_*` files of the wavefunction output, and needs the full eigenvector solution of the Q (as it already did).
`make test-bse-ff-exlay` compares the amplitudes with sums over R and G and the exchange expectation value with the exchange
term of the same states.

*Layer-resolved direct term of a bilayer (`TPV_LAYERS= 2`, `V2DTPV`, `BSE_FF`).* One slab of thickness d screens a
pair of charges alike whether they sit on the same layer or on two, so for a bilayer the excitons made of the two layers
(interlayer, charge-transfer) come out far too low: for AA' h-BN with d = 6.5 A the lowest Q=0 state is a singlet of
that kind 0.17 eV *below* the intralayer E_g doublet, where GW-BSE puts the interlayer states 0.5-0.75 eV above it.
`TPV_LAYERS= 2` treats the bilayer as two identical sheets of thickness `TPV_THICKNESS` (the d of ONE layer, 3.2 A for
h-BN) a distance s apart (`TPV_LAYERSEP`; default and `<= 0`: the distance of the mean z of the two halves of the orbital
centres), screened by the random-phase combination of the sheet response chi = (1 - eps_TPV)/u, u = F(|q| d)/|q|, of the
monolayer: with u_+- = u +- u_12, u_12 = exp(-|q| s) [sinh(|q| d/2) / (|q| d/2)]^2 / |q|, W_+- = u_+- / (1 + (eps_TPV - 1)
u_+-/u), and the interaction of two charges on the same layer, W_intra = (W_+ + W_-)/2, or on the two, W_inter =
(W_+ - W_-)/2 (`tpv_layer_g`, `v2dtpvl`, with the same cell averages as `V2DTPV`). Their mean is the single slab of
thickness 2d + (s - d) to 0.5 % for h-BN, which is what the old calculation used; W_intra goes to the monolayer
interaction at large q and W_inter dies as exp(-|q| s). The pair densities of the orbitals are split over the two
layers (the orbitals, told apart by the z of their centres in `BSE_FF_FILE`, must split into two halves; the pair (m, n)
counts half on the layer of m and half on that of n), `ff_direct_vertices_l` at Q=0 and `ff_direct_vertices_kql` on
the q path, and the matrix element of the direct term is `sum_LL' W_LL' vc(L) vv(L')`, the diagonal ones included.
The exchange term is not changed (the local-field G_z structure already resolves the layers). `TPV_LAYERS= 3` is a
check: the same code with the layer-blind W of one slab, equal to `TPV_LAYERS= 1` to rounding. Needs `COULOMB_POT=
V2DTPV` and `BSE_FF= T`; not with `BSE_REAL`, `BSE_QFOLD` > 1 or finite temperature. AA' bilayer h-BN, 24x24 mesh,
0 % strain, 2+2 bands, scissor 2.44 eV: `TPV_LAYERS= 2` gives the dark E_g doublet at 5.232 eV, the bright E_u doublet 20
meV above it, and the lowest interlayer states 0.71 eV above E_g (a layer-blind slab of 6.5 A: interlayer singlet 5.565,
E_g 5.733, E_u 5.765 eV).

Optical conductivity: units and scope
------------------------------------

The `ipa_opt_cond_*` and `bse_opt_cond_*` files contain Gaussian conductivity
in **s^-1**, using `exp(-i omega t)` and
`sigma_ab = -i omega (epsilon_ab-delta_ab)/(4 pi)`. The vacuum subtraction
is one for diagonal and circular channels, and zero for Cartesian cross
terms (`xy`, `xz`, `yz`). Convert to SI S/m with
`sigma_SI = 4 pi epsilon_0 sigma_Gaussian`. For an in-plane 2D sheet represented
by a vacuum supercell, multiply this SI volume response by the perpendicular
cell height in metres to obtain sheet conductivity in S.

The `*_transmittance`, `*_reflectance` and `*_absorptance` files treat the
material as a sheet of thickness `THMAX` (m; default 5E-06, also the maximum
thickness of `PCE`) at normal incidence from a medium of index `NI` (default 1)
onto a substrate of index `NS` (default 1.47). With `y = 4 pi THMAX sigma/c`,
`T = 4 NI NS/|NI+NS+y|^2`, `R = |NI-NS-y|^2/|NI+NS+y|^2` and
`A = 1-R-T = 4 NI Re(y)/|NI+NS+y|^2`, so a lossless sheet (`Re sigma = 0`)
does not absorb and `T` is the same from either side. For a vacuum supercell,
`THMAX` is the cell height.

The dielectric construction uses positive-frequency resonant poles and
omits intraband/Drude terms. `RNMD= T` (the internal `renorm` flag) modifies the imaginary dielectric
part independently of the real part, so the pair is not generally
Kramers-Kronig consistent. These outputs are therefore a resonant interband
approximation, with additional limits on static and broadband complex
conductivity. Scalar refractive-index, reflectivity, loss and transmittance
formulas applied to individual Cartesian cross terms are not tensor optical
observables; the conductivity correction does not change those columns.

`DTDIAG= T` calculates the cross terms `xy`, `xz` and `yz` of the BSE dielectric
function; with `F` (default) they are zero. The IPA files always have them.
The loss function `e2/(e1^2+e2^2)` of a cross term that is zero, because it was
not calculated or by symmetry, is `NaN` in `bse_en_loss_func.dat` and
`ipa_en_loss_func.dat`, or a very large number when only rounding noise is left
(monolayer MoS2, all three). The columns `xx`, `yy` and `zz` are not affected.

Use `RNMD= F` to disable that clipping. The built-in spectra use the total
Lorentzian half-width `CSHIFT + 10*(Emax-Emin)/Ntransitions`, so equal
`CSHIFT` values alone do not fix the width across meshes or band windows.

Run `make -j1 test-nonorth-optics` for the independent two-orbital vertex,
conductivity and sheet-optics regression. Use an isolated `BUILD_DIR` when another build is
present, since Fortran module files depend on the compiler and build flags.
`python3 tests/test_nonorth_optics_app.py /absolute/path/to/wtb.x` exercises
IPA, `OPT_BZ`, and zero/finite-temperature BSE with a generated insulating
model: Fermi-reference and scissor invariance, separation of `SIGMA` from
`CSHIFT`, the dielectric-to-conductivity conversion, and the sheet
transmittance, reflectance and absorptance at `NI` and `NS` other than 1. It keeps each run
in a fresh temporary directory for inspection. This checks implementation
consistency; it does not replace material-specific convergence tests.

`make test-isolation` runs every tool alone and then all of them in one run, on generated models (no spin, and spin-orbit
coupling in the `DFT=S` and `DFT=W` layouts), and requires identical output files, also with the GW correction and
with the spectra made later with `PP_ONLY= T`. One process and one thread; MPI is not covered.

`make test-gw-cor` (numpy) checks the values of the BSE and of its q path with `GW_COR= T`, at `TEMP=` 0, 80 and 3000, against
the scissor of `PARAMS_FILE=` and against a Hamiltonian that already has the correction of each band. `--mpiexec` adds 2 ranks.

`make test-electronic` (numpy) checks the energies, spins, projections and gaps of `BANDS= T` and `DOS= T`, the DOS and the
effective masses (`EF_MASS_ALGO= an` and `num`) against an independent calculation, for generated models without spin, spin
polarized and with spin-orbit coupling, in the `DFT=S` and `DFT=W` layouts.

`make test-transport` (numpy) does the same for `BOLTZ= T`: transport distribution function, conductivity, Seebeck
coefficient, electronic thermal conductivity, power factor and ZT with `KappaL_X/Y/Z=`. The thermal conductivity written, and
used in ZT, is the one at zero electric field (without the subtraction of `T sigma S^2`).

`make test-berry` (numpy) does the same for `BERRY= T` and `BERRY_BZ= T` with a position matrix, and for the Chern number.
`make test-z2` compares `Z2= T` with the parity criterion of Fu and Kane in 2D and 3D models.
`make test-2dbz` checks the points of `KMESH_GEN= 2DBZ` on square, rectangular, hexagonal, centered and oblique lattices.

Tight-binding file layout (`DFT=S`)
-----------------------------------

`siesta2wtb.py` writes the Hamiltonian and overlap matrices `H_ij(R)`, `S_ij(R)` as a binary file,
`tb-NP.bin`, `tb-sp.bin`, `tb-nc.bin` or `tb-soc.bin`, and `wtb.x` reads that layout by default
(`PARAMS_FORMAT= "binary"`):

```
PARAMS_FILE= "tb-soc.bin"
```

The file holds only the non-zero elements, in single precision (what WanTiBEXOS keeps in memory;
SIESTA's HSX file is single precision too), 20 bytes each. For the 4 x 4 x 1 MoSi2N4 supercell
(3104 spinor states, 9 lattice vectors, 7 % of the elements non-zero) the text file of earlier
versions is 11.5 GB, takes 2 h to write (a Python loop over every element) and 204 s to read; the
binary file is 0.12 GB (95 times smaller), `siesta2wtb.py` takes a few seconds and `wtb.x` 0.3 s to read
it (unit cell, 194 states: 246 MB and 7.6 MB). The text layout stays available:

- `siesta2wtb.py file.fdf --format text` writes `tb-*.dat` as before (byte for byte), and `wtb.x` reads
  it as text (`PARAMS_FORMAT= "text"` says so and skips the note);
- `python3 utils/wtb_tbfile.py convert tb-soc.dat tb-soc.bin` (or the reverse) converts a file of
  either layout, `wtb_tbfile.py info file` prints its header, and `wtb_tbfile.read_tb(file)` reads
  either layout from Python (`H[image, row, column]`, `S`, the lattice and the translations). The
  binary layout is described at the top of `utils/wtb_tbfile.py`.

Without the keyword the binary layout is expected, and a file that is not binary (it lacks `WTBTB001`
at its start) is read as text, with a note on the screen, so that existing inputs keep working. With
`PARAMS_FORMAT` set the layout is strict: a file of the other layout stops the run with a message.
`PARAMS_FORMAT` applies to `DFT= "S"` only; the files of `DFT= "W"` (Wannier90's `seedname_hr.dat`
layout) stay text, and `paoflow2wtb.py` still writes the text `tb-NP.dat`. The text file has 13
significant digits: converting it to binary can change an element by one unit in the last place of
single precision (one element of 5.5 million in a spin-polarized test, one of 87 million in the
supercell, none in the others); the writer rounds the values of SIESTA once.
`utils/bse_memory_estimate.py` reads the header of either layout.

Citing
   ------

   If you would like to cite the WanTiBEXOS package in a paper or presentation, the
   following references can be used:

- BibTeX::
        
        @article{DIAS_CPC_2023,
          title = {WanTiBEXOS: a Wannier based Tight Binding code for electronic band structure, excitonic and optoelectronic properties of solids},
          journal = {Computer Physics Communications},
          pages = {108636},
          year = {2023},
          issn = {0010-4655},
          doi = {https://doi.org/10.1016/j.cpc.2022.108636},
          url = {https://www.sciencedirect.com/science/article/pii/S0010465522003551},
          author = {Alexandre C. Dias and Julian F.R.V. Silveira and Fanyao Qu},
          keywords = {Tight-Binding, Wannier functions, Excitons, Electronic and optical properties}
        }
