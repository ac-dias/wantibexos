#!/usr/bin/env python3
"""Estimate the memory required by WanTiBEXOS BSE calculations.

The model follows the explicit allocatable and automatic arrays in the BSE
solvers.  It deliberately does not claim to include MPI, OpenMP, BLAS, ELPA,
or operating-system runtime allocations that are outside the source tree.
"""

from __future__ import annotations

import argparse
import math
import re
import struct
import sys
from dataclasses import dataclass
from pathlib import Path


REAL_BYTES = 4
INTEGER_BYTES = 4
COMPLEX_BYTES = 8
MIB = 1024**2
GIB = 1024**3


@dataclass
class InputData:
    path: Path
    values: dict[str, str]

    def integer(self, key: str, default: int | None = None) -> int:
        value = self.values.get(key)
        if value is None:
            if default is None:
                raise ValueError(f"{key} is not set in {self.path}")
            return default
        try:
            return int(float(value))
        except ValueError as error:
            raise ValueError(f"{key}={value!r} is not an integer") from error

    def text(self, key: str, default: str | None = None) -> str:
        value = self.values.get(key, default)
        if value is None:
            raise ValueError(f"{key} is not set in {self.path}")
        return value.strip().strip("\"'")

    def logical(self, key: str, default: bool = False) -> bool:
        value = self.values.get(key)
        if value is None:
            return default
        normalized = value.strip().strip("\"'").upper().strip(".")
        if normalized in {"T", "TRUE", "1", "YES"}:
            return True
        if normalized in {"F", "FALSE", "0", "NO"}:
            return False
        raise ValueError(f"{key}={value!r} is not a logical value")


@dataclass
class HamiltonianInfo:
    path: Path
    basis: int
    nvec: int
    layout: str


def stripped_record(line: str) -> str:
    """Remove input-file comments while preserving Fortran values."""
    return line.split("!", 1)[0].split("#", 1)[0].strip()


def read_input(path: Path) -> InputData:
    values: dict[str, str] = {}
    pattern = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_]*)\s*=\s*(.*?)\s*$")
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        match = pattern.match(stripped_record(raw_line))
        if match:
            values[match.group(1).upper()] = match.group(2).strip()
    return InputData(path=path, values=values)


def resolve_from_input(input_path: Path, name: str) -> Path:
    candidate = Path(name)
    if candidate.is_absolute():
        return candidate
    beside_input = input_path.parent / candidate
    return beside_input if beside_input.exists() else candidate


def first_integer(record: str) -> int | None:
    try:
        return int(record.split()[0])
    except (IndexError, ValueError):
        return None


def read_hamiltonian(path: Path, dft: str) -> HamiltonianInfo:
    if dft == "S":
        # PARAMS_FORMAT= "binary" (utils/wtb_tbfile.py): 'WTBTB001', version, w90basis, nvec in the first 20 bytes
        with open(path, "rb") as handle:
            head = handle.read(20)
        if head[:8] == b"WTBTB001":
            _, basis, nvec = struct.unpack("<iii", head[8:20])
            return HamiltonianInfo(path, basis, nvec, "non-orthogonal (binary)")
    records = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(records) < 2:
        raise ValueError(f"Hamiltonian file {path} is too short")

    # Hückel conversion output begins directly with basis size and vector count.
    compact_basis = first_integer(records[0])
    compact_nvec = first_integer(records[1])
    if compact_basis is not None and compact_nvec is not None:
        return HamiltonianInfo(path, compact_basis, compact_nvec, "compact Hückel")

    if dft == "S":
        # hamiltonian_nort_input_read: systype, scs, efermi, 3 lattice rows,
        # w90basis, nvec, then a header record.
        if len(records) < 8:
            raise ValueError(f"Non-orthogonal Hamiltonian file {path} is too short")
        basis = first_integer(records[6])
        nvec = first_integer(records[7])
        if basis is None or nvec is None:
            raise ValueError(f"Could not read basis size and vector count from {path}")
        return HamiltonianInfo(path, basis, nvec, "non-orthogonal")

    # hamiltonian_input_read: systype, scs, efermi, 3 lattice rows, a label,
    # w90basis and nvec.  The SP form has two independent blocks and needs a
    # record-level skip through the spin-up matrix entries.
    if len(records) < 9:
        raise ValueError(f"Wannier Hamiltonian file {path} is too short")
    systype = records[0].split()[0].upper()
    if systype != "SP":
        basis = first_integer(records[7])
        nvec = first_integer(records[8])
        if basis is None or nvec is None:
            raise ValueError(f"Could not read basis size and vector count from {path}")
        return HamiltonianInfo(path, basis, nvec, "Wannier")

    basis_up = first_integer(records[7])
    nvec_up = first_integer(records[8])
    if basis_up is None or nvec_up is None:
        raise ValueError(f"Could not read spin-up dimensions from {path}")

    # The source consumes nvec_up degeneracy factors list-directed before one
    # record per matrix element.  Generated files normally use one factor row;
    # consume enough numeric tokens to permit wrapped factor lists as well.
    index = 9
    factors_seen = 0
    while index < len(records) and factors_seen < nvec_up:
        try:
            factors_seen += len([int(token) for token in records[index].split()])
        except ValueError as error:
            raise ValueError(f"Invalid spin-up degeneracy factors in {path}") from error
        index += 1
    if factors_seen < nvec_up:
        raise ValueError(f"Truncated spin-up degeneracy factors in {path}")
    index += nvec_up * basis_up * basis_up
    if index + 2 >= len(records):
        raise ValueError(f"Truncated spin-down block in {path}")
    basis_down = first_integer(records[index + 1])
    nvec_down = first_integer(records[index + 2])
    if basis_down is None or nvec_down is None:
        raise ValueError(f"Could not read spin-down dimensions from {path}")
    return HamiltonianInfo(path, basis_up + basis_down, nvec_up + nvec_down, "spin-polarized Wannier")


def qpoint_count(path: Path) -> int:
    records = [stripped_record(line) for line in path.read_text(encoding="utf-8").splitlines()]
    records = [record for record in records if record]
    if not records:
        raise ValueError(f"Q-point file {path} is empty")
    mode = records[0].split()[0].upper()
    if mode == "GRID":
        if len(records) < 2:
            raise ValueError(f"Q-grid file {path} has no dimensions")
        dimensions = [int(value) for value in records[1].split()[:3]]
        if len(dimensions) != 3 or any(value <= 0 for value in dimensions):
            raise ValueError(f"Invalid Q-grid dimensions in {path}")
        return math.prod(dimensions)
    if mode == "PATH":
        if len(records) < 3:
            raise ValueError(f"Q-path file {path} is incomplete")
        endpoints = int(records[1].split()[0])
        points_per_segment = int(records[2].split()[0])
    else:
        if len(records) < 2:
            raise ValueError(f"Legacy Q-path file {path} is incomplete")
        endpoints = int(records[0].split()[0])
        points_per_segment = int(records[1].split()[0])
    if endpoints <= 0 or endpoints % 2 or points_per_segment < 2:
        raise ValueError(f"Invalid Q-path dimensions in {path}")
    return (endpoints // 2) * points_per_segment


def formfactor_bytes(path: Path, dimension: int, exchange: bool, direct_only: bool = False) -> tuple[int, int]:
    """the form-factor table of BSE_FF_FILE (layout of utils/wtb_formfactor.py) and the
    exchange vectors U(G,T) of BSE_FF_EXCHANGE (at most all the G of the file).
    direct_only: the q-path BSE, which keeps the F of the direct Q only and has no exchange vectors"""
    with open(path, "rb") as handle:
        if handle.read(8) != b"WTBFF001":
            raise ValueError(f"{path} is not a form-factor file of utils/wtb_formfactor.py")
        norb, nr, nq, ndir, nexc = struct.unpack("<5i", handle.read(20))
    # F is kept for the first nkeep Q; the Q vectors themselves are all read
    nkeep = ndir if direct_only else nq
    table = norb * norb * nr * nkeep * COMPLEX_BYTES + (3 * nr + 3 * nq) * 8 + 3 * nr * REAL_BYTES
    if direct_only:
        return table, 0
    return table, (max(nexc, 1) * dimension * COMPLEX_BYTES if exchange else 0)


def human_bytes(value: int) -> str:
    if value >= GIB:
        return f"{value / GIB:,.3f} GiB"
    if value >= MIB:
        return f"{value / MIB:,.3f} MiB"
    if value >= 1024:
        return f"{value / 1024:,.3f} KiB"
    return f"{value:,} B"


def hamiltonian_resident_bytes(basis: int, nvec: int) -> int:
    # rvec, ffactor, hopmatrices, ihopmatrices and ovp.
    return nvec * (3 * REAL_BYTES + INTEGER_BYTES + 3 * basis * basis * REAL_BYTES)


def eigsys_thread_scratch_bytes(basis: int, nvec: int) -> int:
    """Automatic arrays plus eaux/vaux used by the OpenMP eigsys loops."""
    matrices = 5 * basis * basis * COMPLEX_BYTES
    lapack = (
        (1 + 5 * basis + 2 * basis * basis) * REAL_BYTES
        + (2 * basis + basis * basis) * COMPLEX_BYTES
        + (3 + 5 * basis) * INTEGER_BYTES
    )
    eigen_io = basis * REAL_BYTES + basis * basis * COMPLEX_BYTES
    kphase = nvec * COMPLEX_BYTES
    return matrices + lapack + eigen_io + kphase


def serial_workspace_bytes(algorithm: str, dimension: int, real_basis: bool = False) -> int:
    algorithm = algorithm.lower()
    if real_basis:
        # BSE_REAL= T: real symmetric solvers of the time-reversal basis (SSYEV, SSYEVR, SSYEVX, SSYEVD)
        if algorithm == "cheev":
            return max(1, 3 * dimension - 1) * REAL_BYTES
        if algorithm == "cheevr":
            return (
                dimension * dimension * REAL_BYTES
                + 26 * dimension * REAL_BYTES
                + 10 * dimension * INTEGER_BYTES
                + 2 * dimension * INTEGER_BYTES
            )
        if algorithm == "cheevx":
            return (
                dimension * dimension * REAL_BYTES
                + 8 * dimension * REAL_BYTES
                + 5 * dimension * INTEGER_BYTES
                + dimension * INTEGER_BYTES
            )
        if algorithm == "cheevd":
            return (1 + 6 * dimension + 2 * dimension * dimension) * REAL_BYTES + (3 + 5 * dimension) * INTEGER_BYTES
        raise ValueError(f"Unsupported serial BSE_ALGO={algorithm!r}; use cheev, cheevr, cheevx, or cheevd")
    if algorithm == "cheev":
        return max(0, 3 * dimension - 2) * REAL_BYTES + max(0, 2 * dimension - 1) * COMPLEX_BYTES
    if algorithm == "cheevr":
        return (
            dimension * dimension * COMPLEX_BYTES
            + 2 * dimension * COMPLEX_BYTES
            + 2 * dimension * INTEGER_BYTES
            + 10 * dimension * INTEGER_BYTES
            + 24 * dimension * REAL_BYTES
        )
    if algorithm == "cheevx":
        return (
            dimension * dimension * COMPLEX_BYTES
            + 2 * dimension * COMPLEX_BYTES
            + 5 * dimension * INTEGER_BYTES
            + 7 * dimension * REAL_BYTES
            + dimension * INTEGER_BYTES
        )
    if algorithm == "cheevd":
        return (
            (2 * dimension + dimension * dimension) * COMPLEX_BYTES
            + (3 + 5 * dimension) * INTEGER_BYTES
            + (1 + 5 * dimension + 2 * dimension * dimension) * REAL_BYTES
        )
    raise ValueError(f"Unsupported serial BSE_ALGO={algorithm!r}; use cheev, cheevr, cheevx, or cheevd")


def numroc(length: int, block: int, process: int, processes: int) -> int:
    full_blocks, remainder = divmod(length, block)
    owned = (full_blocks // processes) * block
    extra_blocks = full_blocks % processes
    if process < extra_blocks:
        owned += block
    elif process == extra_blocks:
        owned += remainder
    return owned


def process_grid(ranks: int) -> tuple[int, int]:
    rows = int(math.sqrt(ranks))
    while ranks % rows:
        rows -= 1
    return rows, ranks // rows


def local_matrix_bytes(dimension: int, ranks: int, element_bytes: int = COMPLEX_BYTES) -> list[int]:
    rows, columns = process_grid(ranks)
    sizes: list[int] = []
    for rank in range(ranks):
        row = rank // columns
        column = rank % columns
        local_rows = max(1, numroc(dimension, 64, row, rows))
        local_columns = max(1, numroc(dimension, 64, column, columns))
        sizes.append(local_rows * local_columns * element_bytes)
    return sizes


def base_optical_bytes(nk: int, dimension: int, basis: int, nvec: int, nc: int, nv: int, dft: str) -> int:
    value = hamiltonian_resident_bytes(basis, nvec)
    value += 3 * nk * REAL_BYTES  # kpt
    value += nk * (nc + nv) * REAL_BYTES  # eigv
    value += basis * (nc + nv) * nk * COMPLEX_BYTES  # vector
    value += nk * INTEGER_BYTES  # nocpk
    value += 4 * dimension * INTEGER_BYTES  # stt
    value += 5 * dimension * COMPLEX_BYTES  # hrx/hry/hrz/hrsp/hrsm
    value += 8 * dimension * REAL_BYTES  # optical tensor arrays
    if dft == "S":
        value += basis * basis * nk * COMPLEX_BYTES  # sk
    value += 4 * dimension * INTEGER_BYTES  # stt_bse
    value += 3 * nk * REAL_BYTES  # kpt_bse
    value += dimension * REAL_BYTES  # W
    return value


def base_qpath_bytes(nk: int, nq: int, dimension: int, basis: int, nvec: int, nc: int, nv: int, dft: str) -> int:
    value = hamiltonian_resident_bytes(basis, nvec)
    value += nq * 4 * REAL_BYTES  # qauxv
    value += 9 * nk * REAL_BYTES  # kpt, kpt_bse and qpt
    value += 2 * nk * (nc + nv) * REAL_BYTES  # energy and energyq
    value += 2 * basis * (nc + nv) * nk * COMPLEX_BYTES  # vector and vectorq
    value += 2 * nk * INTEGER_BYTES  # nocpk and nocpq
    value += dimension * nq * REAL_BYTES  # exk, replicated on every rank
    value += 8 * dimension * INTEGER_BYTES  # stt and stt_bse
    if dft == "S":
        value += 2 * basis * basis * nk * COMPLEX_BYTES  # sk and skq
    return value


def print_optical_estimate(
    nk: int,
    dimension: int,
    basis: int,
    nvec: int,
    nc: int,
    nv: int,
    dft: str,
    algorithm: str,
    ranks: int,
    threads: int,
    thread_reserve: int,
    safety_factor: float,
    formfactors: tuple[int, int] = (0, 0),
    real_basis: bool = False,
) -> None:
    element_bytes = REAL_BYTES if real_basis else COMPLEX_BYTES
    dense = dimension * dimension * element_bytes
    base = base_optical_bytes(nk, dimension, basis, nvec, nc, nv, dft)
    # BSE_FF: every rank holds the form factors (and the exchange vectors) while it builds
    # its part of H; they are freed before the diagonalization
    building = sum(formfactors)
    thread_scratch = threads * (eigsys_thread_scratch_bytes(basis, nvec) + thread_reserve)
    print("\nOptical BSE (BSE=T)")
    kind = "real symmetric, BSE_REAL=T" if real_basis else "complex"
    print(f"  Dense Hamiltonian H({dimension},{dimension}), {kind}: {human_bytes(dense)}")
    if building:
        print(f"  BSE_FF form factors {human_bytes(formfactors[0])}, exchange vectors "
              f"{human_bytes(formfactors[1])} per rank while H is built")
    if ranks == 1:
        workspace = serial_workspace_bytes(algorithm, dimension, real_basis)
        source_peak = base + dense + max(workspace, building)
        planning_peak = math.ceil((source_peak + thread_scratch) * safety_factor)
        print(f"  BSE_ALGO={algorithm} source workspace: {human_bytes(workspace)}")
        print(f"  Explicit source peak, one rank: {human_bytes(source_peak)}")
        print(f"  Conservative plan with {threads} OpenMP threads: {human_bytes(planning_peak)}")
        return

    locals_ = local_matrix_bytes(dimension, ranks, element_bytes)
    source_peak = base + max(locals_) + max(max(locals_), building)
    planning_peak = math.ceil((source_peak + thread_scratch) * safety_factor)
    rows, columns = process_grid(ranks)
    print(f"  MPI process grid: {rows} x {columns}; 64 x 64 ScaLAPACK blocks")
    print(f"  Local H storage: {human_bytes(min(locals_))} to {human_bytes(max(locals_))} per rank")
    print("  Peak includes H and one distributed eigenvector matrix; ELPA/ScaLAPACK internal workspace is excluded.")
    print(f"  Explicit source peak, most-loaded rank: {human_bytes(source_peak)}")
    print(f"  Conservative plan with {threads} OpenMP threads: {human_bytes(planning_peak)} per rank")
    print(f"  Conservative job total (all {ranks} ranks): {human_bytes(ranks * planning_peak)}")


def print_qpath_estimate(
    nk: int,
    nq: int,
    dimension: int,
    basis: int,
    nvec: int,
    nc: int,
    nv: int,
    dft: str,
    algorithm: str,
    ranks: int,
    threads: int,
    thread_reserve: int,
    safety_factor: float,
    formfactors: tuple[int, int] = (0, 0),
) -> None:
    dense = dimension * dimension * COMPLEX_BYTES
    base = base_qpath_bytes(nk, nq, dimension, basis, nvec, nc, nv, dft)
    workspace = serial_workspace_bytes(algorithm, dimension)
    thread_scratch = threads * (eigsys_thread_scratch_bytes(basis, nvec) + thread_reserve)
    # BSE_FF: the direct form factors are held by each active rank until the end of the run
    source_peak = base + dense + workspace + sum(formfactors)
    planning_peak = math.ceil((source_peak + thread_scratch) * safety_factor)
    active_ranks = min(ranks, nq)
    print("\nFinite-Q BSE path/grid (BSE_BND=T)")
    print(f"  Q points: {nq}; active ranks at once: {active_ranks} of {ranks}")
    print(f"  Dense Hamiltonian per active rank H({dimension},{dimension}): {human_bytes(dense)}")
    print(f"  BSE_ALGO={algorithm} source workspace: {human_bytes(workspace)}")
    if sum(formfactors):
        print(f"  BSE_FF direct form factors {human_bytes(formfactors[0])} per active rank")
    print("  The full H is replicated for each active Q rank; MPI-over-Q does not distribute one H.")
    print(f"  Explicit source peak, active rank: {human_bytes(source_peak)}")
    print(f"  Conservative plan with {threads} OpenMP threads: {human_bytes(planning_peak)} per active rank")
    print(f"  Conservative job upper bound ({ranks} ranks): {human_bytes(ranks * planning_peak)}")


def print_symmetry_estimate(nk: int, nc: int, nv: int, model: HamiltonianInfo, position: bool,
                            formfactors: tuple[int, int], mode: str, report: Path | None,
                            algorithm: str, nstates: int, ranks: int = 1) -> None:
    """Dominant check and block solver allocations. C10 gives exact multiplicities without a solver run."""
    dim = nk * nc * nv
    n, nr = model.basis, model.nvec
    nb, nt = nv + nc, nv * nc
    ng, images, nrep = None, None, None
    if mode == "full" and dim > 2048:
        raise ValueError("FULL accepts at most 2048 transitions")
    solve = mode in ("pg", "all")
    tr = False  # Without a C10 result account for possible fallback to PG.
    print(f"\nBSE {mode.upper()} block solve" if solve else f"\nBSE symmetry diagnostics ({mode})")
    blocks = [(1, 1, dim)]  # dimension, Frobenius-Schur indicator, multiplicity
    seeds = partner_entries = None
    distributed = 0
    if report:
        text = report.read_text(encoding="utf-8")
        size = re.search(r"C5 mesh (\d+) ", text)
        ipa = re.search(r"IPA eigsys (\d+) of (\d+) k points", text)
        if ipa:
            nrep = int(ipa[1])
            if not 1 <= nrep <= nk or int(ipa[2]) != nk:
                raise ValueError("incompatible IPA mesh in symmetry report")
        group = re.search(r"Usable group \S+ order (\d+)", text)
        vectors = re.search(r"C4 average change .* images (\d+)", text)
        if solve:
            mesh = re.search(r"C5 mesh \d+ irreducible k (\d+) with T (\d+)", text)
            if not mesh or not 1 <= int(mesh[1]) <= nk or int(mesh[2]) > int(mesh[1]):
                raise ValueError("missing spatial or grey representatives in symmetry report")
            # C8 keeps every spatial seed until the kernel passes C7T. In
            # particular, C7T fallback retains the already reduced IPA count.
            seeds = int(mesh[1])
            tr = mode == "all" and bool(re.search(r"^C10 classes .* time reversal T", text, re.M))
            if mode == "all" and not tr:
                print("  Time reversal unconfirmed or failed. Using the complex PG estimate.")
            if tr:
                nrep = int(mesh[2])
                if not nrep:
                    raise ValueError("no grey representatives for ALL in symmetry report")
            elif mode == "pg" or "C7T failed" not in text:
                nrep = seeds
            prefix = "ALL" if tr else "PG"
            basis = re.search(rf"{prefix} seed entries per rank (\d+)", text)
            if basis:
                partner_entries = int(basis[1])
        fast = re.search(r"C7 fast \S+ images (\d+)", text)
        blocks = [(int(d), int(fs), int(m)) for d, fs, m in re.findall(
            r"^C10\s+\S+\s+(\d+)\s+(-?\d+)\s+(\d+)\s+\d+\s+[TF]\s+[TF]", text, re.M)]
        if (not size or int(size[1]) != nk or not group or not vectors
                or sum(d * m for d, _, m in blocks) != dim):
            raise ValueError("incomplete or incompatible symmetry report")
        ng, nr = int(group[1]), int(vectors[1])
        if fast:
            images = int(fast[1])
        if solve:
            solve_fast = re.search(rf"{prefix} fast seed rows \d+ columns \d+ images (\d+)", text)
            if solve_fast:
                images = max(images or 0, int(solve_fast[1]))
            elif not sum(formfactors):
                print(f"  Fast solve table needs the tied image counts of a {prefix} run. The check table is separate.")
        print(f"  Predicted complex PG block matrices from C10: "
              f"{human_bytes(COMPLEX_BYTES * sum(m*m for _, _, m in blocks))}")
        if tr:
            real = sum(m*m for _, fs, m in blocks if fs == 1)
            complex_pairs = sum(m*m for _, fs, m in blocks if fs == 0) // 2
            other = sum(m*m for _, fs, m in blocks if fs == -1)
            storage = REAL_BYTES * real + COMPLEX_BYTES * (other + complex_pairs)
            print(f"  Predicted ALL block matrices from C10: {human_bytes(storage)} "
                  f"({real} real and {complex_pairs + other} complex entries)")
        print(f"  Largest predicted block: {max(m for _, _, m in blocks)}")
    if solve:
        if not report:
            print(f"  {mode.upper()} block matrices, upper bound: {human_bytes(COMPLEX_BYTES * dim**2)}")
        # Match the BLACS layout, including complete matrices on rank zero
        # when even one process would have no rows or columns. Conjugate
        # irreps have identical orders, so count one of every two equal sizes.
        rows, columns = process_grid(ranks)
        matrices = [0] * ranks
        largest_z = largest_work = fallback = 0
        unpaired = set()
        driver = "cheevr" if algorithm in ("elpa", "elpa1", "elpa2") else algorithm
        for d, fs, m in blocks:
            if not m:
                continue
            if tr and fs == 0:
                if (d, m) in unpaired:
                    unpaired.remove((d, m))
                    continue
                unpaired.add((d, m))
            real_basis = tr and fs == 1
            width = REAL_BYTES if real_basis else COMPLEX_BYTES
            if ranks > 1 and min(numroc(m, 64, rows - 1, rows), numroc(m, 64, columns - 1, columns)) > 0:
                distributed += 1
                sizes = local_matrix_bytes(m, ranks, width)
                matrices = [x + y for x, y in zip(matrices, sizes)]
                largest_z = max(largest_z, max(sizes))
                continue
            matrices[0] += width * m * m
            fallback += 1
            if m < 2:
                continue
            work = serial_workspace_bytes(driver, m, real_basis)
            if driver in ("cheevr", "cheevx"):
                retained = min(m, ((nstates or dim) + d - 1) // d)
                work -= width * m * (m - retained)
            if driver == "cheevx":
                work += m * INTEGER_BYTES  # idx(2*m) also serves as IFAIL
            largest_work = max(largest_work, work)
        if unpaired:
            raise ValueError("unmatched conjugate block in C10 report")
        if ranks > 1 and report:
            print(f"  MPI block grid {rows} x {columns} tile 64 distributed {distributed} "
                  f"max matrix bytes per rank {max(matrices)}")
            print(f"  Block matrices on the busiest rank: {human_bytes(max(matrices))}, "
                  f"{fallback} LAPACK blocks on rank zero")
            print(f"  Largest additional distributed eigenvector matrix per rank: {human_bytes(largest_z)}")
            # One rank projects each star pair and sends the values to the
            # ranks holding them, in rounds of about 128 MiB each way.
            exchange = 2 * min(max(matrices), 2**27)
            print(f"  Patch exchange send and receive buffers per rank, about: {human_bytes(exchange)}")
            print("  ScaLAPACK and ELPA internal workspaces are excluded.")
        elif ranks > 1:
            print("  A C10 report is needed for the distributed allocation and rank-zero fallback counts.")
        if fallback and (ranks == 1 or report):
            print(f"  Largest single-block {driver} workspace (full vectors, LAPACK minima): {human_bytes(largest_work)}")
        # Each star keeps the sewing of its coset representatives, and of
        # time reversal, at its own points: at most two nb x nb matrices per k.
        location = "per rank" if distributed else "on rank zero"
        print(f"  Star sewing matrices {location}, upper bound: {human_bytes(16 * nb**2 * nk * 2)}")
        # Only the seed point of each star is stored. In a spatial star of
        # size r, sum(d*m_star) = r*nt, so the seeds take at most nt^2 per k.
        if partner_entries is not None:
            print(f"  Seed partner columns {location}: {human_bytes(16 * partner_entries)}")
        else:
            print(f"  Seed partner columns, upper bound: {human_bytes(16 * nt**2 * nk)}")
        # A thread projects one pair of stars. It holds one kernel block, the
        # sums over the right star of every irrep (sum_j (nt d_j)^2 = |G| nt^2
        # for stars without little group, twice that when time reversal pairs
        # stars), one patch with its time-reversed partner and lifted columns.
        group = ng or 48
        dmax = max((d for d, _, m in blocks if m), default=3) if report else 3
        pairs = 2 if tr or mode == "all" and not report else 1
        work = 16 * nt**2 * (1 + pairs * group + 4 * pairs * dmax**2 + 4 * dmax)
        print(f"  Projection work per OpenMP thread, upper bound: {human_bytes(work)}")
    # Raw and projected matrices are complex doubles. The image count can grow under closure.
    fields = 5 if position else 2
    projection = 16 * fields * n**2 * (model.nvec + nr)
    dense = 16 * dim**2 if mode == "full" else 0
    print(f"  H/S/position projection on rank zero (estimated image support): {human_bytes(projection)}")
    # Without a report the subgroup and the result of the time-reversal check are unknown.
    print(f"  IPA diagonalizations: {nrep} of {nk}" if nrep else f"  IPA diagonalizations: at most {nk}")
    windows = (nrep or nk) * (n * REAL_BYTES + 2 * INTEGER_BYTES)
    print(f"  Temporary IPA energies, occupations and indices per rank: {human_bytes(windows)}")
    print(f"  Full-mesh IPA energies and occupations per rank: {human_bytes(nk * (nb * REAL_BYTES + INTEGER_BYTES))}")
    print(f"  Full-mesh IPA band vectors per rank: {human_bytes(COMPLEX_BYTES * n * nb * nk)}")
    print(f"  Overlap scratch per rank: {human_bytes(COMPLEX_BYTES * n**2)}")
    print(f"  Sewing matrices for one operation per rank: {human_bytes(16 * nb**2 * nk)}")
    print(f"  Optical vertices and four transition blocks on rank zero: {human_bytes(16 * (3*dim + 4*nt**2))}")
    print(f"  Full-matrix check cache on rank zero: {human_bytes(dense)}")
    if ng:
        print(f"  Mesh images and reciprocal shifts per rank: {human_bytes(4 * INTEGER_BYTES * ng * nk)}")
    if images is not None:
        placement = "maximum in report" if distributed else "on rank zero"
        print(f"  Fast vertex table {placement}: {human_bytes(COMPLEX_BYTES * nb**2 * images)}")
    if sum(formfactors):
        placement = "per rank, upper bound" if distributed else "on rank zero"
        print(f"  Form factors and exchange vectors {placement}: {human_bytes(sum(formfactors))}")
    print("  Components only. Lifetimes overlap and additional temporaries depend on the model.")
    if not report:
        print("  Use --symmetry-log with a completed check for IPA and image counts and block sizes.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="WanTiBEXOS input file")
    parser.add_argument("--nodes", "--ranks", dest="ranks", type=int, default=1,
                        help="MPI ranks launched for the job (default: 1)")
    parser.add_argument("--threads", type=int, help="OpenMP threads per rank (default: NTHREADS in input)")
    parser.add_argument("--mode", choices=("auto", "optical", "qpath", "all"), default="auto",
                        help="calculation(s) to estimate (default: infer from BSE/BSE_BND)")
    parser.add_argument("--external-thread-mib", type=float, default=0.0,
                        help="extra unmodelled stack/BLAS reserve per OpenMP thread")
    parser.add_argument("--safety-factor", type=float, default=1.25,
                        help="multiply the source estimate for planning (default: 1.25)")
    parser.add_argument("--symmetry", choices=("check", "full", "pg", "all"), help="estimate symmetry checks or a PG or ALL block solve")
    parser.add_argument("--symmetry-log", type=Path, help="read IPA and image counts and predicted block sizes from a symmetry report")
    args = parser.parse_args()

    if args.ranks <= 0 or args.safety_factor < 1.0 or args.external_thread_mib < 0.0:
        parser.error("ranks must be positive; safety factor must be at least 1; thread reserve cannot be negative")
    try:
        data = read_input(args.input)
        dft = data.text("DFT", "W").upper()[0]
        threads = args.threads if args.threads is not None else data.integer("NTHREADS", 1)
        if threads <= 0:
            raise ValueError("thread count must be positive")
        nx, ny, nz = (data.integer("NGX"), data.integer("NGY"), data.integer("NGZ"))
        nc, nv = data.integer("NBANDSC"), data.integer("NBANDSV")
        if min(nx, ny, nz, nc, nv) <= 0:
            raise ValueError("NGX, NGY, NGZ, NBANDSC and NBANDSV must be positive")
        params = resolve_from_input(args.input, data.text("PARAMS_FILE"))
        hamiltonian = read_hamiltonian(params, dft)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    nk = nx * ny * nz
    dimension = nk * nc * nv
    algorithm = data.text("BSE_ALGO", "cheev").lower()
    thread_reserve = round(args.external_thread_mib * MIB)
    check = data.text("BSE_SYM_CHECK", "F").upper()
    symmetry = args.symmetry
    requested = data.text("BSE_SYM", "NONE").upper()
    if not symmetry and requested in ("PG", "ALL") and check in ("F", "FALSE", ".FALSE."):
        symmetry = "all" if requested == "ALL" or data.logical("BSE_REAL") else "pg"
    if not symmetry and (args.symmetry_log or check == "FULL" or data.logical("BSE_SYM_CHECK")):
        symmetry = "full" if check == "FULL" else "check"
    optical_selected = data.logical("BSE") or bool(symmetry)
    qpath_selected = data.logical("BSE_BND")
    if args.mode == "optical":
        optical_selected, qpath_selected = True, False
    elif args.mode == "qpath":
        optical_selected, qpath_selected = False, True
    elif args.mode == "all":
        optical_selected, qpath_selected = True, True
    if not optical_selected and not qpath_selected:
        print("error: the input enables neither BSE nor BSE_BND; use --mode to select an estimate", file=sys.stderr)
        return 2

    print(f"Input: {args.input}")
    print(f"Hamiltonian: {hamiltonian.path} ({hamiltonian.layout}; basis={hamiltonian.basis}, nvec={hamiltonian.nvec})")
    print(f"BSE basis: Nk={nk} ({nx}x{ny}x{nz}), Nv={nv}, Nc={nc}, dimension={dimension}")
    print(f"Execution model: {args.ranks} MPI rank(s), {threads} OpenMP thread(s) per rank")
    print("Assumptions: default REAL/INTEGER=4 B and COMPLEX=8 B; source arrays only.")
    print(f"Planning safety factor: {args.safety_factor:.2f}; external reserve: {args.external_thread_mib:.3f} MiB/thread")

    try:
        if optical_selected:
            formfactors = (0, 0)
            if data.logical("BSE_FF"):
                formfactors = formfactor_bytes(resolve_from_input(args.input, data.text("BSE_FF_FILE")),
                                               dimension, data.logical("BSE_FF_EXCHANGE"))
            if symmetry:
                if dft != "S" or qpath_selected:
                    raise ValueError("symmetry checks require DFT=S and the optical path")
                print_symmetry_estimate(nk, nc, nv, hamiltonian, bool(data.text("BSE_CENTER_FILE", "")),
                                        formfactors, symmetry, args.symmetry_log, algorithm, data.integer("BSE_NSTATES", 0),
                                        args.ranks)
            else:
                real_basis = data.logical("BSE_REAL") or data.text("BSE_SYM", "NONE").upper() == "TR"
                print_optical_estimate(nk, dimension, hamiltonian.basis, hamiltonian.nvec, nc, nv, dft,
                                       algorithm, args.ranks, threads, thread_reserve, args.safety_factor,
                                       formfactors, real_basis)
        if qpath_selected:
            qfile = resolve_from_input(args.input, data.text("KPATH_BSE"))
            nq = qpoint_count(qfile)
            qformfactors = (0, 0)
            if data.logical("BSE_FF"):
                qformfactors = formfactor_bytes(resolve_from_input(args.input, data.text("BSE_FF_FILE")),
                                                dimension, False, direct_only=True)
            print_qpath_estimate(nk, nq, dimension, hamiltonian.basis, hamiltonian.nvec, nc, nv, dft,
                                 algorithm, args.ranks, threads, thread_reserve, args.safety_factor,
                                 qformfactors)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
