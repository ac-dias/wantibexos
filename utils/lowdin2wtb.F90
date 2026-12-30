! Compile: gfortran -O2 -fopenmp -ffree-line-length-none lowdin2wtb.f90 -o lowdin2wtb -llapack -lblas
! Compile (AMD flang 5.0 + AOCL 4.2, the fastest in the tests; needs LD_LIBRARY_PATH with the AOCC lib and the AOCL lib_LP64 folders):
!   flang -O2 -fopenmp lowdin2wtb.f90 -o lowdin2wtb -L/home/adias/aocl/4.2.0/aocc/lib_LP64 -lflame -lblis -lm
! lowdin2wtb.f90: Fortran version of lowdin2wtb.py (same options, same files, same checks).
!
! The orthogonal (Loewdin) model of a non-orthogonal tight-binding model of WanTiBEXOS. Reads a DFT= "S" model
! written by any of the interfaces (H(R), S(R): tb-*.dat or .bin, NP, SP or SOC, and its basis_set-*) and writes
! the equivalent model in the symmetrically orthogonalized basis, DFT= "W". With the position matrix (*_r.dat of
! --rmatrix) and the form factors (*_ff.bin of --formfactor) of the original basis, it writes them exactly in
! the new basis.
!
!   T(k) = S(k)^(-1/2),   H'(k) = T(k) H(k) T(k),
!   X'(k) = T(k) X(k) T(k) - Y(k)^+ S(k) T(k),   Y(k) = sum_R R T(R) exp(ik.R),
!   F'(k; Q) = T(k+Q)^+ F(k; Q) T(k).
!
! See the docstring of lowdin2wtb.py for the conventions and the checks (they are the same here). Everything is
! computed on a k mesh and brought back to real space by a direct (separable) discrete Fourier transform; every
! element (m, n) goes to the minimal images of R + tau_n - tau_m in the supercell of the mesh, split equally among
! the images of equal length (degeneracies written as 1).
!
! Build (LAPACK and BLAS; OpenMP optional, use a sequential or OpenMP-aware BLAS):
!   gfortran -O2 -fopenmp -ffree-line-length-none lowdin2wtb.f90 -o lowdin2wtb -llapack -lblas
!   ifort -O2 -qopenmp lowdin2wtb.f90 -o lowdin2wtb -qmkl
! Run `lowdin2wtb --help` for the options.

module lw
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real32, real64
  implicit none
  integer, parameter :: dp = real64
  real(dp), parameter :: PI = 3.14159265358979323846264338327950288_dp
  real(dp), parameter :: TWO_PI = 2.0_dp * PI
  complex(dp), parameter :: CONE = (1.0_dp, 0.0_dp), CZERO = (0.0_dp, 0.0_dp)

  type rtab_t                                   ! lattice vector -> index (dense table over a box)
    integer :: lo(3), hi(3)
    integer, allocatable :: t(:, :, :)
  end type

  type supercell_t
    integer :: nk(3), n, nbox, nR, ntc, nw
    integer, allocatable :: R(:, :)              ! (3, nR) sorted like the python version
    integer, allocatable :: iRmap(:, :)          ! (ntc, nbox): index of R of every (translation, box point), 0 none
    integer(int64), allocatable :: mask(:, :, :, :)   ! (n, n, nbox, nw): bit t set when translation t ties
    real(real32), allocatable :: dist(:, :, :)   ! (n, n, nbox) distance of the minimal image
    real(dp) :: half
  end type

contains

  subroutine die(msg)
    character(*), intent(in) :: msg
    write (0, '(a)') 'lowdin2wtb: '//trim(msg)
    stop 1
  end subroutine

  function itoa(i) result(s)
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=32) :: b
    write (b, '(i0)') i
    s = trim(b)
  end function

  function es(x, fm) result(s)
    real(dp), intent(in) :: x
    character(*), intent(in) :: fm
    character(len=:), allocatable :: s
    character(len=40) :: b
    write (b, fm) x
    s = lower(trim(adjustl(b)))
  end function

  ! ------------------------------------------------------------------ small tools
  subroutine inv3(a, b)
    real(dp), intent(in) :: a(3, 3)
    real(dp), intent(out) :: b(3, 3)
    real(dp) :: d
    b(1, 1) = a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)
    b(1, 2) = a(1, 3) * a(3, 2) - a(1, 2) * a(3, 3)
    b(1, 3) = a(1, 2) * a(2, 3) - a(1, 3) * a(2, 2)
    b(2, 1) = a(2, 3) * a(3, 1) - a(2, 1) * a(3, 3)
    b(2, 2) = a(1, 1) * a(3, 3) - a(1, 3) * a(3, 1)
    b(2, 3) = a(1, 3) * a(2, 1) - a(1, 1) * a(2, 3)
    b(3, 1) = a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1)
    b(3, 2) = a(1, 2) * a(3, 1) - a(1, 1) * a(3, 2)
    b(3, 3) = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
    d = a(1, 1) * b(1, 1) + a(1, 2) * b(2, 1) + a(1, 3) * b(3, 1)
    b = b / d
  end subroutine

  subroutine rtab_init(rt, lo, hi)
    type(rtab_t), intent(out) :: rt
    integer, intent(in) :: lo(3), hi(3)
    rt%lo = lo
    rt%hi = hi
    allocate (rt%t(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
    rt%t = 0
  end subroutine

  function rtab_get(rt, r) result(id)
    type(rtab_t), intent(in) :: rt
    integer, intent(in) :: r(3)
    integer :: id
    if (any(r < rt%lo) .or. any(r > rt%hi)) then
      id = 0
    else
      id = rt%t(r(1), r(2), r(3))
    end if
  end function

  subroutine rtab_from_list(rt, nR, R)
    type(rtab_t), intent(out) :: rt
    integer, intent(in) :: nR, R(3, nR)
    integer :: i
    call rtab_init(rt, minval(R, dim=2), maxval(R, dim=2))
    do i = 1, nR
      rt%t(R(1, i), R(2, i), R(3, i)) = i
    end do
  end subroutine

  subroutine split_tokens(line, tok, ntok)
    character(*), intent(in) :: line
    character(len=40), intent(out) :: tok(:)
    integer, intent(out) :: ntok
    integer :: i, st, L
    logical :: inw
    ntok = 0
    inw = .false.
    L = len_trim(line)
    st = 1
    do i = 1, L + 1
      if (i <= L) then
        if (line(i:i) /= ' ' .and. line(i:i) /= char(9)) then
          if (.not. inw) then
            inw = .true.
            st = i
          end if
          cycle
        end if
      end if
      if (inw) then
        ntok = ntok + 1
        if (ntok <= size(tok)) tok(ntok) = line(st:i - 1)
        inw = .false.
      end if
    end do
    ntok = min(ntok, size(tok))
  end subroutine

  subroutine path_split(path, dir, base)
    character(*), intent(in) :: path
    character(len=:), allocatable, intent(out) :: dir, base
    integer :: k
    k = index(path, '/', back=.true.)
    if (k == 0) then
      dir = '.'
      base = trim(path)
    else
      dir = path(1:max(k - 1, 1))
      base = trim(path(k + 1:))
    end if
  end subroutine

  function abs_dir(d) result(s)
    character(*), intent(in) :: d
    character(len=:), allocatable :: s
    character(len=1024) :: cwd
    integer :: L
    s = trim(d)
    L = len(s)
    do while (L > 1 .and. s(L:L) == '/')
      L = L - 1
    end do
    s = s(1:L)
    if (s(1:1) == '/') return
    cwd = ' '
    call get_environment_variable('PWD', cwd)
    if (s == '.' .or. s == '') then
      s = trim(cwd)
    else
      if (len_trim(cwd) > 0) s = trim(cwd)//'/'//s
    end if
  end function

  ! ------------------------------------------------------------------ BLAS/LAPACK wrappers (element designators)
  subroutine mm(ta, tb, n, alpha, A, B, beta, C)
    character, intent(in) :: ta, tb
    integer, intent(in) :: n
    complex(dp), intent(in) :: alpha, beta, A(n, *), B(n, *)
    complex(dp), intent(inout) :: C(n, *)
    external :: zgemm
    call zgemm(ta, tb, n, n, n, alpha, A, n, B, n, beta, C, n)
  end subroutine

  subroutine gemm_nn(m, nn, k, A, B, C)
    integer, intent(in) :: m, nn, k
    complex(dp), intent(in) :: A(m, *), B(k, *)
    complex(dp), intent(out) :: C(m, *)
    external :: zgemm
    call zgemm('N', 'N', m, nn, k, CONE, A, m, B, k, CZERO, C, m)
  end subroutine

  subroutine heev(n, a, w, jobz, info)       ! a (n, n) is overwritten
    integer, intent(in) :: n
    complex(dp), intent(inout) :: a(n, n)
    real(dp), intent(out) :: w(n)
    character, intent(in) :: jobz
    integer, intent(out) :: info
    complex(dp), allocatable :: work(:)
    real(dp), allocatable :: rwork(:)
    complex(dp) :: wq(1)
    integer :: lwork
    external :: zheev
    allocate (rwork(max(1, 3 * n - 2)))
    call zheev(jobz, 'U', n, a, n, w, wq, -1, rwork, info)
    lwork = max(2 * n, int(real(wq(1))))
    allocate (work(lwork))
    call zheev(jobz, 'U', n, a, n, w, work, lwork, rwork, info)
  end subroutine

  subroutine eigvals(n, a, e)                 ! eigenvalues of the Hermitian part of a
    integer, intent(in) :: n
    complex(dp), intent(in) :: a(n, n)
    real(dp), intent(out) :: e(n)
    complex(dp), allocatable :: c(:, :)
    integer :: info
    allocate (c(n, n))
    c = 0.5_dp * (a + conjg(transpose(a)))
    call heev(n, c, e, 'N', info)
    if (info /= 0) call die('zheev failed (info '//itoa(info)//')')
  end subroutine

  subroutine geig(n, h, s, e)                 ! eigenvalues of H c = E S c
    integer, intent(in) :: n
    complex(dp), intent(in) :: h(n, n), s(n, n)
    real(dp), intent(out) :: e(n)
    complex(dp), allocatable :: L(:, :), t(:, :), hm(:, :)
    integer :: info, i, j
    external :: zpotrf, ztrtri
    allocate (L(n, n), t(n, n), hm(n, n))
    L = 0.5_dp * (s + conjg(transpose(s)))
    call zpotrf('L', n, L, n, info)
    if (info /= 0) call die('S(k) is not positive definite (Cholesky failed)')
    do j = 2, n
      do i = 1, j - 1
        L(i, j) = CZERO
      end do
    end do
    call ztrtri('L', 'N', n, L, n, info)
    t = 0.5_dp * (h + conjg(transpose(h)))
    call mm('N', 'N', n, CONE, L, t, CZERO, hm)
    call mm('N', 'C', n, CONE, hm, L, CZERO, t)
    call eigvals(n, t, e)
  end subroutine

  ! ------------------------------------------------------------------ k mesh and Fourier transforms
  subroutine mesh_k(nk, kc)
    integer, intent(in) :: nk(3)
    real(dp), intent(out) :: kc(3, product(nk))
    integer :: ik, i1, i2, i3
    do ik = 1, product(nk)
      i1 = (ik - 1) / (nk(2) * nk(3))
      i2 = mod((ik - 1) / nk(3), nk(2))
      i3 = mod(ik - 1, nk(3))
      kc(:, ik) = [real(i1, dp) / nk(1), real(i2, dp) / nk(2), real(i3, dp) / nk(3)]
    end do
  end subroutine

  integer function lin_k(nk, i)                ! linear index (1-based) of the mesh point i (0-based, any integers)
    integer, intent(in) :: nk(3), i(3)
    lin_k = (modulo(i(1), nk(1)) * nk(2) + modulo(i(2), nk(2))) * nk(3) + modulo(i(3), nk(3)) + 1
  end function

  ! M(k) = sum_R exp(2 pi i k.R) M(R) at crystal k
  subroutine to_k(n, nR, Rint, MR, nkp, kc, out)
    integer, intent(in) :: n, nR, Rint(3, nR), nkp
    complex(dp), intent(in) :: MR(n, n, nR)
    real(dp), intent(in) :: kc(3, nkp)
    complex(dp), intent(out) :: out(n, n, nkp)
    complex(dp), allocatable :: ph(:, :)
    integer :: ik, iR, k0, k1, nc, ib
    integer, parameter :: BLK = 8                 ! k points per block (one zgemm each, blocks in parallel)
    real(dp) :: arg
    nc = (nkp + BLK - 1) / BLK
    !$omp parallel private(ph, ik, iR, k0, k1, arg)
    allocate (ph(nR, BLK))
    !$omp do schedule(dynamic)
    do ib = 1, nc
      k0 = (ib - 1) * BLK + 1
      k1 = min(nkp, ib * BLK)
      do ik = k0, k1
        do iR = 1, nR
          arg = TWO_PI * (kc(1, ik) * Rint(1, iR) + kc(2, ik) * Rint(2, iR) + kc(3, ik) * Rint(3, iR))
          ph(iR, ik - k0 + 1) = cmplx(cos(arg), sin(arg), dp)
        end do
      end do
      call gemm_nn(n * n, k1 - k0 + 1, nR, MR(1, 1, 1), ph(1, 1), out(1, 1, k0))
    end do
    !$omp end do
    !$omp end parallel
  end subroutine

  ! one axis of the direct DFT (exp(-2 pi i k r/N)), in place, on the mesh array a(n, n, Nk)
  subroutine dft_axis(n, nk, a, ax)
    integer, intent(in) :: n, nk(3), ax
    complex(dp), intent(inout), contiguous :: a(:, :, :)
    complex(dp), allocatable :: wt(:), tmp(:, :, :)
    integer :: N1, stride, nbox, ib0, r, k, base
    N1 = nk(ax)
    if (N1 == 1) return
    nbox = product(nk)
    stride = 1
    if (ax < 3) stride = product(nk(ax + 1:3))
    allocate (wt(0:N1 - 1))
    do k = 0, N1 - 1
      wt(k) = cmplx(cos(TWO_PI * k / N1), -sin(TWO_PI * k / N1), dp)
    end do
    !$omp parallel private(tmp, r, k, base)
    allocate (tmp(n, n, 0:N1 - 1))
    !$omp do
    do ib0 = 0, nbox - 1
      if (mod(ib0 / stride, N1) /= 0) cycle
      tmp = CZERO
      do r = 0, N1 - 1
        do k = 0, N1 - 1
          base = ib0 + k * stride + 1
          tmp(:, :, r) = tmp(:, :, r) + wt(mod(k * r, N1)) * a(:, :, base)
        end do
      end do
      do r = 0, N1 - 1
        a(:, :, ib0 + r * stride + 1) = tmp(:, :, r)
      end do
    end do
    !$omp end do
    !$omp end parallel
  end subroutine

  ! M(R) on the box from M(k) on the mesh: (1/N) sum_k exp(-2 pi i k.R) M(k), in place
  subroutine k_to_box(n, nk, a)
    integer, intent(in) :: n, nk(3)
    complex(dp), intent(inout), contiguous :: a(:, :, :)
    integer :: ax
    do ax = 1, 3
      call dft_axis(n, nk, a, ax)
    end do
    a = a / real(product(nk), dp)
  end subroutine

  ! ------------------------------------------------------------------ the supercell
  subroutine sc_build(sc, nk, lat, tau, n)
    type(supercell_t), intent(out) :: sc
    integer, intent(in) :: nk(3), n
    real(dp), intent(in) :: lat(3, 3), tau(3, n)
    real(dp), parameter :: tol = 1.0e-5_dp
    integer :: nbox, ntc, a, b, c, t, ib, r(3), e, m, nn, nw, w, bt, k, ip, np, id, rc(3)
    integer :: tlo(3), thi(3), rlo(3), rhi(3), i, j, gap, O, M2, v(3), cnt
    integer, allocatable :: tc(:, :), plist(:, :), order(:), newid(:)
    integer(int64), allocatable :: key(:)
    integer(int64) :: kk
    logical, allocatable :: active(:, :)
    real(dp), allocatable :: dd(:, :, :), dmin(:, :)
    real(dp) :: cart(3), vec(3), d, L, cv(3)
    type(rtab_t) :: kt

    sc%nk = nk
    sc%n = n
    nbox = product(nk)
    sc%nbox = nbox
    do i = 1, 3
      if (nk(i) > 1) then
        tlo(i) = -2
        thi(i) = 2
        rlo(i) = -2 * nk(i)
        rhi(i) = 3 * nk(i) - 1
      else
        tlo(i) = 0
        thi(i) = 0
        rlo(i) = 0
        rhi(i) = 0
      end if
    end do
    ntc = product(thi - tlo + 1)
    sc%ntc = ntc
    allocate (tc(3, ntc))
    t = 0
    do a = tlo(1), thi(1)
      do b = tlo(2), thi(2)
        do c = tlo(3), thi(3)
          t = t + 1
          tc(:, t) = [a, b, c]
        end do
      end do
    end do
    nw = (ntc + 63) / 64
    sc%nw = nw
    allocate (sc%mask(n, n, nbox, nw), sc%dist(n, n, nbox), sc%iRmap(ntc, nbox), active(ntc, nbox))
    sc%mask = 0_int64

    !$omp parallel default(shared) private(ib, r, t, m, nn, dd, dmin, cart, rc, vec, d, w, bt, k)
    allocate (dd(n, n, ntc), dmin(n, n))
    !$omp do
    do ib = 1, nbox
      r(1) = (ib - 1) / (nk(2) * nk(3))
      r(2) = mod((ib - 1) / nk(3), nk(2))
      r(3) = mod(ib - 1, nk(3))
      dmin = huge(1.0_dp)
      do t = 1, ntc
        rc = r + tc(:, t) * nk
        do k = 1, 3
          cart(k) = sum(rc * lat(:, k))
        end do
        do nn = 1, n
          do m = 1, n
            vec = cart + tau(:, nn) - tau(:, m)
            d = sqrt(sum(vec * vec))
            dd(m, nn, t) = d
            if (d < dmin(m, nn)) dmin(m, nn) = d
          end do
        end do
      end do
      sc%dist(:, :, ib) = real(dmin, real32)
      do t = 1, ntc
        w = (t - 1) / 64 + 1
        bt = mod(t - 1, 64)
        active(t, ib) = .false.
        do nn = 1, n
          do m = 1, n
            if (dd(m, nn, t) <= dmin(m, nn) + tol) then
              sc%mask(m, nn, ib, w) = ibset(sc%mask(m, nn, ib, w), bt)
              active(t, ib) = .true.
            end if
          end do
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    ! indices of the lattice vectors (provisional, then sorted)
    call rtab_init(kt, rlo, rhi)
    allocate (plist(3, max(1, count(active))))
    np = 0
    do ib = 1, nbox
      r(1) = (ib - 1) / (nk(2) * nk(3))
      r(2) = mod((ib - 1) / nk(3), nk(2))
      r(3) = mod(ib - 1, nk(3))
      do t = 1, ntc
        sc%iRmap(t, ib) = 0
        if (.not. active(t, ib)) cycle
        rc = r + tc(:, t) * nk
        id = kt%t(rc(1), rc(2), rc(3))
        if (id == 0) then
          np = np + 1
          plist(:, np) = rc
          kt%t(rc(1), rc(2), rc(3)) = np
          id = np
        end if
        sc%iRmap(t, ib) = id
      end do
    end do
    sc%nR = np
    O = 3 * maxval(nk) + 1
    M2 = 2 * O + 1
    allocate (key(np), order(np), newid(np))
    do i = 1, np
      order(i) = i
      kk = int(abs(plist(1, i)) + abs(plist(2, i)) + abs(plist(3, i)), int64) * int(M2, int64)**3
      kk = kk + (int(plist(1, i) + O, int64) * M2 + int(plist(2, i) + O, int64)) * M2 + int(plist(3, i) + O, int64)
      key(i) = kk
    end do
    gap = np / 2                                  ! shell sort of the keys
    do while (gap > 0)
      do i = gap + 1, np
        ip = order(i)
        j = i
        do while (j > gap)
          if (key(order(j - gap)) <= key(ip)) exit
          order(j) = order(j - gap)
          j = j - gap
        end do
        order(j) = ip
      end do
      gap = gap / 2
    end do
    allocate (sc%R(3, np))
    do i = 1, np
      sc%R(:, i) = plist(:, order(i))
      newid(order(i)) = i
    end do
    do ib = 1, nbox
      do t = 1, ntc
        if (sc%iRmap(t, ib) > 0) sc%iRmap(t, ib) = newid(sc%iRmap(t, ib))
      end do
    end do

    ! the edge: farther than half the shortest translation of the supercell
    L = huge(1.0_dp)
    do a = -1, 1
      do b = -1, 1
        do c = -1, 1
          v = [a, b, c]
          if (.not. any(v /= 0)) cycle
          if (any(v /= 0 .and. nk == 1)) cycle
          do k = 1, 3
            cv(k) = sum(v * nk * lat(:, k))
          end do
          L = min(L, sqrt(sum(cv * cv)))
        end do
      end do
    end do
    if (any(nk > 1)) then
      sc%half = 0.5_dp * L
    else
      sc%half = huge(1.0_dp)
    end if
    cnt = 0
  end subroutine

  ! box (n, n, nbox) -> out (n, n, nR)
  subroutine sc_fold(sc, box, out)
    type(supercell_t), intent(in) :: sc
    complex(dp), intent(in), contiguous :: box(:, :, :)
    complex(dp), intent(out), contiguous :: out(:, :, :)
    integer :: nn, m, ib, t, iR, w, bt, cnt, n
    n = sc%n
    out = CZERO
    !$omp parallel do private(m, ib, t, iR, w, bt, cnt)
    do nn = 1, n
      do ib = 1, sc%nbox
        do t = 1, sc%ntc
          iR = sc%iRmap(t, ib)
          if (iR == 0) cycle
          w = (t - 1) / 64 + 1
          bt = mod(t - 1, 64)
          do m = 1, n
            if (btest(sc%mask(m, nn, ib, w), bt)) then
              cnt = popcnt(sc%mask(m, nn, ib, 1))
              if (sc%nw > 1) cnt = cnt + popcnt(sc%mask(m, nn, ib, 2))
              out(m, nn, iR) = out(m, nn, iR) + box(m, nn, ib) / real(cnt, dp)
            end if
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine

  function sc_edge_max(sc, box) result(mx)
    type(supercell_t), intent(in) :: sc
    complex(dp), intent(in) :: box(:, :, :)
    real(dp) :: mx
    integer :: ib, m, nn
    mx = 0.0_dp
    do ib = 1, sc%nbox
      do nn = 1, sc%n
        do m = 1, sc%n
          if (real(sc%dist(m, nn, ib), dp) >= sc%half) mx = max(mx, abs(box(m, nn, ib)))
        end do
      end do
    end do
  end function

  ! ------------------------------------------------------------------ reading
  subroutine read_tb(fname, systype, scissor, fermi, lat, n, nvec, rvec, H, S)
    character(*), intent(in) :: fname
    character(len=4), intent(out) :: systype
    real(dp), intent(out) :: scissor, fermi, lat(3, 3)
    integer, intent(out) :: n, nvec
    real(dp), allocatable, intent(out) :: rvec(:, :)
    complex(dp), allocatable, intent(out) :: H(:, :, :), S(:, :, :)
    integer :: u, ios, version, iR, k, i, j, c
    character(len=8) :: magic
    character(len=4) :: st
    real(real32) :: sc4, fe4, lf(3, 3)
    real(real32), allocatable :: rv4(:, :), re(:), im(:), ss(:)
    integer(int32), allocatable :: ii(:), jj(:)
    integer(int64) :: n8
    character(len=512) :: line
    real(dp) :: rx, ry, rz, di, dj, a, b, s0

    open (newunit=u, file=fname, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) call die('cannot open '//trim(fname))
    magic = ' '
    read (u, iostat=ios) magic
    if (ios == 0 .and. magic == 'WTBTB001') then
      read (u) version, n, nvec
      read (u) sc4, fe4
      read (u) st
      read (u) lf
      if (version /= 1) call die('binary tight-binding file of version '//itoa(version)//', this reader knows version 1')
      systype = st
      scissor = sc4
      fermi = fe4
      lat = real(transpose(lf), dp)
      allocate (rv4(nvec, 3), rvec(nvec, 3), H(n, n, nvec), S(n, n, nvec))
      read (u) rv4
      rvec = real(rv4, dp)
      H = CZERO
      S = CZERO
      do iR = 1, nvec
        read (u) n8
        allocate (ii(n8), jj(n8), re(n8), im(n8), ss(n8))
        read (u) ii
        read (u) jj
        read (u) re
        read (u) im
        read (u) ss
        do k = 1, int(n8)
          H(ii(k), jj(k), iR) = cmplx(real(re(k), dp), real(im(k), dp), dp)
          S(ii(k), jj(k), iR) = cmplx(real(ss(k), dp), 0.0_dp, dp)
        end do
        deallocate (ii, jj, re, im, ss)
      end do
      close (u)
    else
      close (u)
      open (newunit=u, file=fname, status='old', action='read', iostat=ios)
      read (u, '(a)') line
      systype = adjustl(line)
      read (u, *) scissor
      read (u, *) fermi
      do i = 1, 3
        read (u, *) lat(i, :)
      end do
      read (u, *) n
      read (u, *) nvec
      read (u, '(a)') line
      allocate (rvec(nvec, 3), H(n, n, nvec), S(n, n, nvec))
      H = CZERO
      S = CZERO
      do iR = 1, nvec
        do k = 1, n * n
          read (u, *, iostat=ios) rx, ry, rz, di, dj, a, b, s0
          if (ios /= 0) call die(trim(fname)//': the file ends inside a lattice vector')
          i = nint(di)
          j = nint(dj)
          H(i, j, iR) = cmplx(a, b, dp)
          S(i, j, iR) = cmplx(s0, 0.0_dp, dp)
        end do
        rvec(iR, :) = [rx, ry, rz]
      end do
      close (u)
    end if
    c = 0
  end subroutine

  subroutine read_basis_set(path, head, has_head, nrows, tok, ntok, tau)
    character(*), intent(in) :: path
    character(len=:), allocatable, intent(out) :: head
    logical, intent(out) :: has_head
    integer, intent(out) :: nrows
    character(len=40), allocatable, intent(out) :: tok(:, :)
    integer, allocatable, intent(out) :: ntok(:)
    real(dp), allocatable, intent(out) :: tau(:, :)
    integer :: u, ios, nl, i, first, k
    character(len=2048) :: line
    character(len=2048), allocatable :: lines(:)

    open (newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) call die('cannot open '//trim(path))
    nl = 0
    allocate (lines(0))
    do
      read (u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      lines = [lines, line]
      nl = nl + 1
    end do
    close (u)
    if (nl == 0) call die(trim(path)//' is empty')
    line = adjustl(lines(1))
    has_head = line(1:1) == '#'
    first = 1
    head = ''
    if (has_head) then
      head = trim(lines(1))
      first = 2
    end if
    nrows = nl - first + 1
    allocate (tok(24, nrows), ntok(nrows), tau(3, nrows))
    do i = 1, nrows
      call split_tokens(lines(first + i - 1), tok(:, i), ntok(i))
      if (ntok(i) < 5) call die(trim(path)//': a row has fewer than 5 columns')
      do k = 1, 3
        read (tok(2 + k, i), *) tau(k, i)
      end do
    end do
  end subroutine

  subroutine read_rdat(path, n, nR, R, XR)
    character(*), intent(in) :: path
    integer, intent(out) :: n, nR
    integer, allocatable, intent(out) :: R(:, :)
    complex(dp), allocatable, intent(out) :: XR(:, :, :, :)
    integer :: u, ios, nRh, irow, iR, rr(3), last, m, nn, i, c
    real(dp) :: v(11)
    character(len=512) :: line
    integer, allocatable :: Rl(:, :)

    open (newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) call die('cannot open '//trim(path))
    read (u, '(a)') line
    read (u, *) n
    read (u, *) nRh
    allocate (Rl(3, nRh), XR(n, n, nRh, 3))
    XR = CZERO
    nR = 0
    last = 0
    do irow = 1, nRh * n * n
      read (u, *, iostat=ios) v
      if (ios /= 0) call die(trim(path)//': fewer rows than the header says ('//itoa(nRh)//' x '//itoa(n)//'^2)')
      rr = nint(v(1:3))
      if (last == 0) then
        iR = 0
      else if (all(Rl(:, last) == rr)) then
        iR = last
      else
        iR = 0
      end if
      if (iR == 0) then
        do i = 1, nR
          if (all(Rl(:, i) == rr)) then
            iR = i
            exit
          end if
        end do
      end if
      if (iR == 0) then
        nR = nR + 1
        if (nR > nRh) call die(trim(path)//': more distinct lattice vectors than the header says')
        Rl(:, nR) = rr
        iR = nR
      end if
      last = iR
      m = nint(v(4))
      nn = nint(v(5))
      do c = 1, 3
        XR(m, nn, iR, c) = cmplx(v(4 + 2 * c), v(5 + 2 * c), dp)
      end do
    end do
    close (u)
    allocate (R(3, nR))
    R = Rl(:, 1:nR)
  end subroutine

  ! ------------------------------------------------------------------ writing
  ! ---- fast text output: fixed-width lines are formatted by hand into memory blocks (in parallel over R) and
  ! written in bulk through a stream file; the Fortran formatted write was the main cost of the program
  subroutine wline(u, str)
    integer, intent(in) :: u
    character(*), intent(in) :: str
    write (u) str//achar(10)
  end subroutine

  subroutine put_i(buf, pos, i, w)             ! integer, right-aligned in w characters (I<w>)
    character(len=1), intent(inout) :: buf(*)
    integer, intent(in) :: pos, i, w
    integer :: v, p, k
    do k = pos, pos + w - 1
      buf(k) = ' '
    end do
    v = abs(i)
    p = pos + w - 1
    if (v == 0) then
      buf(p) = '0'
      return
    end if
    do while (v > 0 .and. p >= pos)
      buf(p) = achar(48 + mod(v, 10))
      v = v / 10
      p = p - 1
    end do
    if (v > 0) then
      do k = pos, pos + w - 1
        buf(k) = '*'
      end do
    else if (i < 0) then
      if (p >= pos) then
        buf(p) = '-'
      else
        do k = pos, pos + w - 1
          buf(k) = '*'
        end do
      end if
    end if
  end subroutine

  subroutine put_f10(buf, pos, v, w)           ! real with 10 decimals, right-aligned in w characters (F<w>.10)
    character(len=1), intent(inout) :: buf(*)
    integer, intent(in) :: pos, w
    real(dp), intent(in) :: v
    integer(int64) :: x, ip, fp
    integer :: p, k, last
    logical :: neg
    last = pos + w - 1
    do k = pos, last
      buf(k) = ' '
    end do
    if (.not. (abs(v) < 9.0e8_dp)) then            ! also catches NaN
      do k = pos, last
        buf(k) = '*'
      end do
      return
    end if
    x = nint(abs(v) * 1.0e10_dp, int64)
    neg = (v < 0.0_dp) .and. x /= 0_int64
    ip = x / 10000000000_int64
    fp = mod(x, 10000000000_int64)
    p = last
    do k = 1, 10
      buf(p) = achar(48 + int(mod(fp, 10_int64)))
      fp = fp / 10_int64
      p = p - 1
    end do
    buf(p) = '.'
    p = p - 1
    if (ip == 0_int64) then
      if (p >= pos) buf(p) = '0'
      p = p - 1
    else
      do while (ip > 0_int64 .and. p >= pos)
        buf(p) = achar(48 + int(mod(ip, 10_int64)))
        ip = ip / 10_int64
        p = p - 1
      end do
    end if
    if (neg) then
      if (p >= pos) buf(p) = '-'
      p = p - 1
    end if
    if (p < pos - 1 .or. ip > 0_int64) then
      do k = pos, last
        buf(k) = '*'
      end do
    end if
  end subroutine

  ! one block of an hr.dat: lines "R1 R2 R3 i j Re Im" (5I5, 2F18.10), row index fastest, degeneracies 1
  subroutine hr_block(u, nR, R, HR, perm, n, i0, nloc, header)
    integer, intent(in) :: u, nR, R(3, nR), n, perm(n), i0, nloc
    complex(dp), intent(in) :: HR(n, n, nR)
    character(*), intent(in) :: header
    integer, parameter :: LL = 5 * 5 + 2 * 18 + 1, BATCH = 32
    character(len=1), allocatable :: buf(:, :)
    character(len=80) :: line
    integer :: iR, i, j, k, ib, nb, pos, r0
    call wline(u, header)
    write (line, '(i12)') nloc
    call wline(u, trim(line))
    write (line, '(i12)') nR
    call wline(u, trim(line))
    do i = 1, nR, 15
      write (line, '(15i5)') (1, k=1, min(15, nR - i + 1))
      call wline(u, trim(line))
    end do
    allocate (buf(LL * nloc * nloc, BATCH))
    do r0 = 1, nR, BATCH
      nb = min(BATCH, nR - r0 + 1)
      !$omp parallel do private(iR, i, j, pos)
      do ib = 1, nb
        iR = r0 + ib - 1
        pos = 1
        do j = 1, nloc
          do i = 1, nloc
            call put_i(buf(1, ib), pos, R(1, iR), 5)
            call put_i(buf(1, ib), pos + 5, R(2, iR), 5)
            call put_i(buf(1, ib), pos + 10, R(3, iR), 5)
            call put_i(buf(1, ib), pos + 15, i, 5)
            call put_i(buf(1, ib), pos + 20, j, 5)
            call put_f10(buf(1, ib), pos + 25, real(HR(perm(i0 + i), perm(i0 + j), iR)), 18)
            call put_f10(buf(1, ib), pos + 43, aimag(HR(perm(i0 + i), perm(i0 + j), iR)), 18)
            buf(pos + 61, ib) = achar(10)
            pos = pos + LL
          end do
        end do
      end do
      !$omp end parallel do
      do ib = 1, nb
        write (u) buf(:, ib)
      end do
    end do
  end subroutine

  subroutine write_w(path, kind, scissor, efermi, lat, nR, R, HR, perm, n, header)
    character(*), intent(in) :: path, kind, header
    real(dp), intent(in) :: scissor, efermi, lat(3, 3)
    integer, intent(in) :: nR, R(3, nR), n, perm(n)
    complex(dp), intent(in) :: HR(n, n, nR)
    integer :: u, i
    character(len=80) :: line
    open (newunit=u, file=path, access='stream', form='unformatted', status='replace', action='write')
    call wline(u, trim(kind))
    call wline(u, es(scissor, '(f20.6)'))
    call wline(u, es(efermi, '(f20.6)'))
    do i = 1, 3
      write (line, '(f16.10,1x,f16.10,1x,f16.10)') lat(i, :)
      call wline(u, trim(line))
    end do
    if (kind == 'SP') then
      call hr_block(u, nR, R, HR, perm, n, 0, n / 2, header//' (spin up)')
      call hr_block(u, nR, R, HR, perm, n, n / 2, n / 2, header//' (spin down)')
    else
      call hr_block(u, nR, R, HR, perm, n, 0, n, header)
    end if
    close (u)
  end subroutine

  ! seedname_r.dat layout: R, m, n, then Re, Im of x, y, z (A): 5I5, 6F16.10
  subroutine write_rdat(path, n, nR, R, XR, perm, header)
    character(*), intent(in) :: path, header
    integer, intent(in) :: n, nR, R(3, nR), perm(n)
    complex(dp), intent(in) :: XR(n, n, nR, 3)
    integer, parameter :: LL = 5 * 5 + 6 * 16 + 1, BATCH = 32
    character(len=1), allocatable :: buf(:, :)
    character(len=64) :: line
    integer :: u, iR, i, j, c, ib, nb, pos, r0
    open (newunit=u, file=path, access='stream', form='unformatted', status='replace', action='write')
    call wline(u, header)
    write (line, '(i12)') n
    call wline(u, trim(line))
    write (line, '(i12)') nR
    call wline(u, trim(line))
    allocate (buf(LL * n * n, BATCH))
    do r0 = 1, nR, BATCH
      nb = min(BATCH, nR - r0 + 1)
      !$omp parallel do private(iR, i, j, c, pos)
      do ib = 1, nb
        iR = r0 + ib - 1
        pos = 1
        do j = 1, n
          do i = 1, n
            call put_i(buf(1, ib), pos, R(1, iR), 5)
            call put_i(buf(1, ib), pos + 5, R(2, iR), 5)
            call put_i(buf(1, ib), pos + 10, R(3, iR), 5)
            call put_i(buf(1, ib), pos + 15, i, 5)
            call put_i(buf(1, ib), pos + 20, j, 5)
            do c = 1, 3
              call put_f10(buf(1, ib), pos + 25 + 32 * (c - 1), real(XR(perm(i), perm(j), iR, c)), 16)
              call put_f10(buf(1, ib), pos + 41 + 32 * (c - 1), aimag(XR(perm(i), perm(j), iR, c)), 16)
            end do
            buf(pos + LL - 1, ib) = achar(10)
            pos = pos + LL
          end do
        end do
      end do
      !$omp end parallel do
      do ib = 1, nb
        write (u) buf(:, ib)
      end do
    end do
    close (u)
  end subroutine

  subroutine write_basis(path, has_head, head, nrows, tok, ntok, perm)
    character(*), intent(in) :: path, head
    logical, intent(in) :: has_head
    integer, intent(in) :: nrows, ntok(nrows), perm(nrows)
    character(len=40), intent(in) :: tok(:, :)
    integer :: u, i, k
    character(len=:), allocatable :: s
    open (newunit=u, file=path, status='replace', action='write')
    if (has_head) then
      write (u, '(a)') trim(head)
    else
      write (u, '(a)') '#bindex aspecie ax ay az l m spin orbital'
    end if
    do i = 1, nrows
      s = itoa(i)
      do k = 2, ntok(perm(i))
        s = s//'   '//trim(tok(k, perm(i)))
      end do
      write (u, '(a)') s
    end do
    close (u)
  end subroutine


  ! ------------------------------------------------------------------ transformation helpers
  logical function file_exists(f)
    character(*), intent(in) :: f
    inquire (file=f, exist=file_exists)
  end function

  function upper(s) result(r)
    character(*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i
    r = s
    do i = 1, len(s)
      if (r(i:i) >= 'a' .and. r(i:i) <= 'z') r(i:i) = achar(iachar(r(i:i)) - 32)
    end do
  end function

  function lower(s) result(r)
    character(*), intent(in) :: s
    character(len=len(s)) :: r
    integer :: i
    r = s
    do i = 1, len(s)
      if (r(i:i) >= 'A' .and. r(i:i) <= 'Z') r(i:i) = achar(iachar(r(i:i)) + 32)
    end do
  end function

  subroutine hermitize(n, nk, a)
    integer, intent(in) :: n, nk
    complex(dp), intent(inout) :: a(n, n, nk)
    integer :: k
    do k = 1, nk
      a(:, :, k) = 0.5_dp * (a(:, :, k) + conjg(transpose(a(:, :, k))))
    end do
  end subroutine

  ! T(k) = S(k)^(-1/2) at every k; smin = smallest eigenvalue of every S(k)
  subroutine loewdin(n, nk, Sk, T, smin)
    integer, intent(in) :: n, nk
    complex(dp), intent(in) :: Sk(n, n, nk)
    complex(dp), intent(out) :: T(n, n, nk)
    real(dp), intent(out) :: smin(nk)
    complex(dp), allocatable :: U(:, :), Us(:, :)
    real(dp), allocatable :: w(:)
    integer :: ik, info, j
    logical :: bad
    real(dp) :: worst
    bad = .false.
    worst = 0.0_dp
    !$omp parallel default(shared) private(U, Us, w, info, j, ik)
    allocate (U(n, n), Us(n, n), w(n))
    !$omp do
    do ik = 1, nk
      U = Sk(:, :, ik)
      call heev(n, U, w, 'V', info)
      if (info /= 0) then
        bad = .true.
        cycle
      end if
      smin(ik) = w(1)
      if (w(1) <= 0.0_dp) then
        bad = .true.
        worst = w(1)
        cycle
      end if
      do j = 1, n
        Us(:, j) = U(:, j) / sqrt(w(j))
      end do
      call mm('N', 'C', n, CONE, Us, U, CZERO, T(1, 1, ik))
    end do
    !$omp end do
    !$omp end parallel
    if (bad) call die('S(k) is not positive definite on the mesh (smallest eigenvalue '//es(minval(smin), '(es10.3)')// &
                      '): the overlap of the input is not that of a basis')
  end subroutine

  subroutine need(i, narg, opt)
    integer, intent(in) :: i, narg
    character(*), intent(in) :: opt
    if (i > narg) call die(opt//' needs a value')
  end subroutine

  subroutine usage()
    write (*, '(a)') 'usage: lowdin2wtb [options] tb', &
      '', &
      'Non-orthogonal tight-binding model (DFT= "S", from any of the interfaces) -> orthogonal (Loewdin) model', &
      '(DFT= "W"): reads tb-<TYPE>.dat or .bin (H(R), S(R); NP, SP or SOC) and its basis_set-<TYPE>, writes', &
      '<prefix>-<TYPE>.dat (DFT= "W"), basis_set-<TYPE> (same labels; SOC with the spin alternating), the position', &
      'matrix <prefix>-<TYPE>_r.dat (exact from the *_r.dat of the basis given with --rmatrix, else only the', &
      'centres) and, with --formfactor, the form factors <prefix>-<TYPE>_ff.bin, all in the Loewdin basis, in', &
      '--outdir.', &
      '', &
      'positional arguments:', &
      '  tb                 the DFT= "S" tight-binding file (text or binary, as the interfaces write it)', &
      '', &
      'options:', &
      '  --orbitals ORB_NPZ orbitals of the basis in real space (*_orb.npz of the interface): also write', &
      '                     <prefix>-<TYPE>_orb.npz, the same with the Loewdin expansion (plot_exciton.py)', &
      '  --orbitals-only    write only the file of --orbitals', &
      '  -h, --help         show this help message and exit', &
      '  --basis FILE       its basis_set file [basis_set-<TYPE> next to the tight-binding file (TYPE in upper', &
      '                     or lower case)]', &
      '  --rmatrix R_DAT    position matrix <m,0|r|n,R> of the basis (the *_r.dat of the interface''s --rmatrix);', &
      '                     transformed exactly into the Loewdin basis', &
      '  --formfactor FF    form factors of the basis (the *_ff.bin of the interface''s --formfactor);', &
      '                     transformed exactly into the Loewdin basis, with the same Q vectors', &
      '  --mesh N1 N2 N3    k mesh of the orthogonalization: must cover the reach of the Loewdin orbitals (see', &
      '                     the edge values printed) and, with --formfactor, be a multiple of the mesh of the', &
      '                     *_ff.bin [the mesh of the *_ff.bin; required without --formfactor]', &
      '  -o, --prefix P     prefix of the output files [lowdin]', &
      '  --outdir DIR       output folder (must not hold the input basis_set) [lowdin]', &
      '  --ff-only          write only the form factor file (needs --formfactor); no other file is touched', &
      '  --smin-warn X      warn when the smallest eigenvalue of S(k) is below this (long Loewdin tails) [1e-3]', &
      '  --check-k N        random k points off the mesh where the bands of the Loewdin model are compared with', &
      '                     H c = E S c (0: no check) [20]'
  end subroutine

end module lw

! ====================================================================================================================
! The .npz of numpy (a zip of .npy arrays, stored without compression) as far as --orbitals needs it.
module npz
  use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
  use lw, only: die, itoa
  implicit none
  integer, parameter :: MAXE = 64
  type npz_t
    integer(int8), allocatable :: raw(:)
    integer :: n = 0
    character(len=32) :: name(MAXE)
    integer :: first(MAXE), size(MAXE), crc(MAXE)          ! bytes of each .npy in raw, their CRC-32
  end type
  type npz_out_t                                           ! file being written: the entries of the directory
    integer :: u, n = 0
    character(len=32) :: name(MAXE)
    integer :: offset(MAXE), size(MAXE), crc(MAXE)
  end type
  integer(int32), save :: table(0:255)
  logical, save :: have_table = .false.

contains

  integer function u16(b, i)
    integer(int8), intent(in) :: b(:)
    integer, intent(in) :: i
    u16 = iand(int(b(i)), 255) + 256 * iand(int(b(i + 1)), 255)
  end function

  integer function i32(b, i)
    integer(int8), intent(in) :: b(:)
    integer, intent(in) :: i
    i32 = ior(u16(b, i), ishft(u16(b, i + 2), 16))
  end function

  subroutine npz_read(path, z)
    character(*), intent(in) :: path
    type(npz_t), intent(out) :: z
    integer :: u, ios, e, i, k, c, loc, nl
    integer(int64) :: nb
    open (newunit=u, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) call die('cannot open '//path)
    inquire (unit=u, size=nb)
    if (nb < 22 .or. nb > 2000000000_int64) call die(path//' is not an orbital file (*_orb.npz)')
    allocate (z%raw(nb))
    read (u) z%raw
    close (u)
    e = 0
    do i = int(nb) - 21, max(1, int(nb) - 66000), -1       ! end of the central directory
      if (i32(z%raw, i) == int(z'06054b50')) then
        e = i
        exit
      end if
    end do
    if (e == 0) call die(path//' is not an orbital file (*_orb.npz)')
    z%n = u16(z%raw, e + 10)
    if (z%n > MAXE - 4) call die(path//': too many arrays')
    c = i32(z%raw, e + 16) + 1
    do k = 1, z%n
      if (c < 1 .or. c + 46 > nb) call die(path//' is damaged')
      if (i32(z%raw, c) /= int(z'02014b50')) call die(path//' is damaged')
      if (u16(z%raw, c + 10) /= 0) call die(path//' is compressed: write it again with the present version of the '// &
        'interface (--orbitals), or use lowdin2wtb.py')
      z%crc(k) = i32(z%raw, c + 16)
      z%size(k) = i32(z%raw, c + 20)
      nl = u16(z%raw, c + 28)
      z%name(k) = ' '
      do i = 1, min(nl, 32)
        z%name(k)(i:i) = achar(iand(int(z%raw(c + 45 + i)), 255))
      end do
      loc = i32(z%raw, c + 42) + 1
      if (loc < 1 .or. loc + 30 > nb) call die(path//' is damaged')
      z%first(k) = loc + 30 + u16(z%raw, loc + 26) + u16(z%raw, loc + 28)
      if (z%size(k) < 12 .or. int(z%first(k), int64) + z%size(k) - 1 > nb) call die(path//' is damaged')
      c = c + 46 + nl + u16(z%raw, c + 30) + u16(z%raw, c + 32)
    end do
  end subroutine

  integer function npz_find(z, name)                       ! 0: not in the file
    type(npz_t), intent(in) :: z
    character(*), intent(in) :: name
    do npz_find = z%n, 1, -1
      if (z%name(npz_find) == name//'.npy') return
    end do
  end function

  subroutine npz_data(z, name, descr, first, nbytes)
    ! where the data of an array begin and how many bytes they are; descr: the type it must have (kind: '<U')
    type(npz_t), intent(in) :: z
    character(*), intent(in) :: name, descr
    integer, intent(out) :: first, nbytes
    character(len=:), allocatable :: h
    integer :: k, i, nh
    k = npz_find(z, name)
    if (k == 0) call die('the file of --orbitals has no array '//name)
    nh = u16(z%raw, z%first(k) + 8)
    if (10 + nh > z%size(k)) call die('the file of --orbitals is damaged')
    allocate (character(len=nh) :: h)
    do i = 1, nh
      h(i:i) = achar(iand(int(z%raw(z%first(k) + 9 + i)), 255))
    end do
    if (index(h, "'"//descr) == 0 .or. index(h, "'fortran_order': False") == 0) &
      call die('unexpected layout of '//name//' in the file of --orbitals')
    first = z%first(k) + 10 + nh
    nbytes = z%size(k) - 10 - nh
  end subroutine

  integer(int32) function crc32(crc0, b)
    integer(int32), intent(in) :: crc0
    integer(int8), intent(in) :: b(:)
    integer(int32) :: c
    integer(int64) :: i
    integer :: j, k
    if (.not. have_table) then
      do j = 0, 255
        c = j
        do k = 1, 8
          if (btest(c, 0)) then
            c = ieor(ishft(c, -1), -306674912_int32)          ! EDB88320
          else
            c = ishft(c, -1)
          end if
        end do
        table(j) = c
      end do
      have_table = .true.
    end if
    c = not(crc0)
    do i = 1, size(b, kind=int64)
      c = ieor(table(iand(ieor(c, int(b(i), int32)), 255)), ishft(c, -8))
    end do
    crc32 = not(c)
  end function

  subroutine entry_head(o, name, nbytes, crc)
    type(npz_out_t), intent(inout) :: o
    character(*), intent(in) :: name                       ! with .npy
    integer(int64), intent(in) :: nbytes
    integer(int32), intent(in) :: crc
    integer(int64) :: pos
    inquire (unit=o%u, pos=pos)
    if (pos + nbytes > 2000000000_int64) call die('the file of --orbitals would exceed 2 GB: use lowdin2wtb.py')
    o%n = o%n + 1
    o%name(o%n) = name
    o%offset(o%n) = int(pos - 1)
    o%size(o%n) = int(nbytes)
    o%crc(o%n) = crc
    write (o%u) int(z'04034b50', int32), 20_int16, 0_int16, 0_int16, 0_int16, 33_int16, crc, int(nbytes, int32), &
      int(nbytes, int32), int(len_trim(name), int16), 0_int16, trim(name)
  end subroutine

  subroutine npz_copy(o, z)                                ! every array of z as it is
    type(npz_out_t), intent(inout) :: o
    type(npz_t), intent(in) :: z
    integer :: k
    do k = 1, z%n
      call entry_head(o, trim(z%name(k)), int(z%size(k), int64), z%crc(k))
      write (o%u) z%raw(z%first(k):z%first(k) + z%size(k) - 1)
    end do
  end subroutine

  subroutine npz_add(o, name, descr, dims, p, nbytes)      ! dims: C order, the last one runs fastest in memory
    type(npz_out_t), intent(inout) :: o
    character(*), intent(in) :: name, descr, dims
    type(c_ptr), intent(in) :: p
    integer(int64), intent(in) :: nbytes
    integer(int8), pointer :: b(:)
    character(len=:), allocatable :: h
    integer(int8), allocatable :: hb(:)
    integer :: i, nh
    h = "{'descr': '"//descr//"', 'fortran_order': False, 'shape': ("//dims//"), }"
    nh = 64 * ((10 + len(h) + 1 + 63) / 64)                ! the data begin at a multiple of 64
    h = achar(147)//'NUMPY'//achar(1)//achar(0)//achar(mod(nh - 10, 256))//achar((nh - 10) / 256)//h// &
      repeat(' ', nh - 11 - len(h))//achar(10)
    allocate (hb(nh))
    do i = 1, nh
      hb(i) = transfer(h(i:i), hb(i))
    end do
    call c_f_pointer(p, b, [nbytes])
    call entry_head(o, name//'.npy', nh + nbytes, crc32(crc32(0_int32, hb), b))
    write (o%u) hb
    write (o%u) b
  end subroutine

  subroutine npz_close(o)
    type(npz_out_t), intent(inout) :: o
    integer(int64) :: p0, p1
    integer :: k
    inquire (unit=o%u, pos=p0)
    do k = 1, o%n
      write (o%u) int(z'02014b50', int32), 20_int16, 20_int16, 0_int16, 0_int16, 0_int16, 33_int16, o%crc(k), &
        o%size(k), o%size(k), int(len_trim(o%name(k)), int16), 0_int16, 0_int16, 0_int16, 0_int16, 0_int32, &
        o%offset(k), trim(o%name(k))
    end do
    inquire (unit=o%u, pos=p1)
    write (o%u) int(z'06054b50', int32), 0_int16, 0_int16, int(o%n, int16), int(o%n, int16), int(p1 - p0, int32), &
      int(p0 - 1, int32), 0_int16
    close (o%u)
  end subroutine
end module npz

program lowdin2wtb
  use lw
  use npz
  use, intrinsic :: iso_c_binding, only: c_loc
  implicit none

  character(len=1024) :: tbfile, basisfile, rfile, fffile, prefix, outdir, arg, bpath
  logical :: have_basis, have_r, have_ff, have_mesh, ff_only
  integer :: mesh(3), check_k, iarg, narg, i, j, k, c, ios, m
  real(dp) :: smin_warn

  character(len=4) :: systype
  character(len=3) :: ctype
  real(dp) :: scissor, fermi, lat(3, 3), latinv(3, 3), rf(3), dev, dmesh, tmax
  integer :: n, nvec, nk(3), Nkp, nR, ismn
  real(dp), allocatable :: rvec(:, :), tau(:, :), kc(:, :), smin(:)
  integer, allocatable :: Rint(:, :), perm(:)
  complex(dp), allocatable :: H(:, :, :), S(:, :, :), Sk(:, :, :), Hk(:, :, :), T(:, :, :), Hw(:, :, :)
  complex(dp), allocatable :: Tbox(:, :, :), Hbox(:, :, :), TR(:, :, :), HR(:, :, :), tmp(:, :, :)
  type(supercell_t) :: sc
  type(rtab_t) :: rt

  character(len=:), allocatable :: bhead, src, bdir, bbase, stem
  logical :: bhas
  integer :: nrows
  character(len=40), allocatable :: btok(:, :)
  integer, allocatable :: bntok(:)

  complex(dp), allocatable :: h0(:, :, :), s0(:, :, :), hw2(:, :, :), hk2(:, :, :)
  real(dp), allocatable :: kr(:, :), e0(:), ew(:), e1(:)
  complex(dp), allocatable :: XRin(:, :, :, :), Xk(:, :, :), Yk(:, :, :), XW(:, :, :), XWR(:, :, :, :)
  complex(dp), allocatable :: Xbox(:, :, :), TRs(:, :, :), tmp2(:, :, :)
  integer, allocatable :: RX(:, :)
  integer :: nXn, nXR, i0, j0
  real(dp) :: herm, Rcart(3)

  integer :: ffn, ffnR, ffnQ, ffndir, ffnexc, ffmesh(3), uin, uout, iq, jq, ish(3), ff_hdr
  real(dp) :: ffecut, fflat(3, 3), f0dev, sh(3), sym, q(3), argr
  real(dp), allocatable :: fftau(:, :), Qc(:, :), tauo(:, :)
  integer, allocatable :: ffR(:, :), kidx(:, :), ikqa(:)
  complex(real32), allocatable :: Fb(:, :, :), A4(:, :, :), B4(:, :, :)
  complex(dp), allocatable :: Fq(:, :, :), Fk(:, :, :), Fw(:, :, :), FRq(:, :, :)
  integer(int64) :: slab
  character(len=512) :: out_main, out_r, out_ff
  character(len=1024) :: orbfile
  logical :: have_orb, orb_only
  type(npz_t) :: orb
  real(dp), allocatable, target :: centres(:, :), atoms(:, :), cent_m(:, :)
  complex(real32), allocatable, target :: Tout(:, :, :)
  integer(int32), allocatable, target :: Rout(:, :)
  integer :: jR, iR

  ! ------------------------------------------------------------------ arguments
  tbfile = ' '
  basisfile = ' '
  rfile = ' '
  fffile = ' '
  prefix = 'lowdin'
  outdir = 'lowdin'
  have_basis = .false.
  have_r = .false.
  have_ff = .false.
  have_mesh = .false.
  ff_only = .false.
  have_orb = .false.
  orb_only = .false.
  check_k = 20
  smin_warn = 1.0e-3_dp
  narg = command_argument_count()
  iarg = 1
  do while (iarg <= narg)
    call get_command_argument(iarg, arg)
    select case (trim(arg))
    case ('-h', '--help')
      call usage()
      stop
    case ('--basis')
      iarg = iarg + 1
      call need(iarg, narg, '--basis')
      call get_command_argument(iarg, basisfile)
      have_basis = .true.
    case ('--rmatrix')
      iarg = iarg + 1
      call need(iarg, narg, '--rmatrix')
      call get_command_argument(iarg, rfile)
      have_r = .true.
    case ('--formfactor')
      iarg = iarg + 1
      call need(iarg, narg, '--formfactor')
      call get_command_argument(iarg, fffile)
      have_ff = .true.
    case ('--ff-only')
      ff_only = .true.
    case ('--orbitals')
      iarg = iarg + 1
      call need(iarg, narg, '--orbitals')
      call get_command_argument(iarg, orbfile)
      have_orb = .true.
    case ('--orbitals-only')
      orb_only = .true.
    case ('--mesh')
      do k = 1, 3
        iarg = iarg + 1
        call need(iarg, narg, '--mesh')
        call get_command_argument(iarg, arg)
        read (arg, *, iostat=ios) mesh(k)
        if (ios /= 0) call die('--mesh takes three integers')
      end do
      have_mesh = .true.
    case ('-o', '--prefix')
      iarg = iarg + 1
      call need(iarg, narg, '--prefix')
      call get_command_argument(iarg, prefix)
    case ('--outdir')
      iarg = iarg + 1
      call need(iarg, narg, '--outdir')
      call get_command_argument(iarg, outdir)
    case ('--smin-warn')
      iarg = iarg + 1
      call need(iarg, narg, '--smin-warn')
      call get_command_argument(iarg, arg)
      read (arg, *, iostat=ios) smin_warn
      if (ios /= 0) call die('--smin-warn takes a number')
    case ('--check-k')
      iarg = iarg + 1
      call need(iarg, narg, '--check-k')
      call get_command_argument(iarg, arg)
      read (arg, *, iostat=ios) check_k
      if (ios /= 0) call die('--check-k takes an integer')
    case default
      if (arg(1:1) == '-') call die('unknown option '//trim(arg)//' (see --help)')
      if (len_trim(tbfile) > 0) call die('more than one tight-binding file given')
      tbfile = arg
    end select
    iarg = iarg + 1
  end do
  if (len_trim(tbfile) == 0) then
    call usage()
    call die('the tight-binding file is required')
  end if

  if (orb_only) then                            ! only the *_orb.npz is written
    if (ff_only .or. .not. have_orb) call die('--orbitals-only needs --orbitals ORB_NPZ, without --ff-only')
    have_ff = .false.
    check_k = 0
  end if
  if (ff_only) then                             ! only the *_ff.bin is written
    if (.not. have_ff) call die('--ff-only needs --formfactor FF_BIN')
    have_r = .false.
    check_k = 0
  end if

  ! ------------------------------------------------------------------ inputs
  call read_tb(trim(tbfile), systype, scissor, fermi, lat, n, nvec, rvec, H, S)
  ctype = trim(upper(adjustl(systype)))
  if (ctype /= 'NP' .and. ctype /= 'SP' .and. ctype /= 'SOC') &
    call die('unknown calculation type '//trim(ctype)//' in '//trim(tbfile))
  call inv3(lat, latinv)
  allocate (Rint(3, nvec))
  dev = 0.0_dp
  do i = 1, nvec
    do j = 1, 3
      rf(j) = sum(rvec(i, :) * latinv(:, j))
      Rint(j, i) = nint(rf(j))
      dev = max(dev, abs(rf(j) - Rint(j, i)))
    end do
  end do
  if (dev > 1.0e-3_dp) call die('the translations of '//trim(tbfile)//' are not lattice vectors')
  call path_split(trim(tbfile), bdir, bbase)
  src = bbase
  write (*, '(a)') trim(tbfile)//': type '//trim(ctype)//', '//itoa(n)//' basis functions, '//itoa(nvec)//' lattice vectors'

  if (have_basis) then
    bpath = basisfile
  else
    bpath = ' '
    if (file_exists(bdir//'/basis_set-'//trim(ctype))) then
      bpath = bdir//'/basis_set-'//trim(ctype)
    else if (file_exists(bdir//'/basis_set-'//lower(trim(ctype)))) then
      bpath = bdir//'/basis_set-'//lower(trim(ctype))
    end if
  end if
  if (len_trim(bpath) == 0) call die('basis_set-'//trim(ctype)//' not found next to '//trim(tbfile)//': give it with --basis')
  if (.not. file_exists(trim(bpath))) call die('basis_set-'//trim(ctype)//' not found next to '//trim(tbfile)//': give it with --basis')
  call read_basis_set(trim(bpath), bhead, bhas, nrows, btok, bntok, tau)
  if (nrows /= n) call die(trim(bpath)//' has '//itoa(nrows)//' rows for '//itoa(n)//' basis functions')

  if (have_orb) then
    call npz_read(trim(orbfile), orb)
    block
      integer :: b0, nb
      character(len=8) :: okind
      if (npz_find(orb, 'T') /= 0) call die(trim(orbfile)//' is already of a Loewdin model: give the file of the interface')
      call npz_data(orb, 'kind', '<U', b0, nb)
      okind = ' '
      do i = 1, min(nb / 4, 8)
        okind(i:i) = achar(iand(int(orb%raw(b0 + 4 * (i - 1))), 127))
      end do
      call npz_data(orb, 'tau', '<f8', b0, nb)
      allocate (centres(3, n))
      if (nb == 24 * n) centres = reshape(transfer(orb%raw(b0:b0 + nb - 1), centres, 3 * n), [3, n])
      if (nb /= 24 * n .or. okind /= ctype) call die(trim(orbfile)//': not the orbitals of the basis of '//trim(tbfile))
      if (maxval(abs(centres - tau)) > 1.0e-3_dp) call die(trim(orbfile)//': not the orbitals of the basis of '//trim(tbfile))
      deallocate (centres)
    end block
  end if

  if (have_ff) then
    open (newunit=uin, file=trim(fffile), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) call die('cannot open '//trim(fffile))
    block
      character(len=8) :: mg
      integer(int32) :: hh(8)
      real(dp) :: lat9(3, 3), ec
      mg = ' '
      read (uin) mg
      if (mg /= 'WTBFF001') call die(trim(fffile)//' is not a WanTiBEXOS form-factor file')
      read (uin) hh
      read (uin) ec
      read (uin) lat9
      ffn = hh(1)
      ffnR = hh(2)
      ffnQ = hh(3)
      ffndir = hh(4)
      ffnexc = hh(5)
      ffmesh = hh(6:8)
      ffecut = ec
      fflat = transpose(lat9)
    end block
    allocate (fftau(3, ffn), ffR(3, ffnR), Qc(3, ffnQ))
    read (uin) fftau
    read (uin) ffR
    read (uin) Qc
    inquire (unit=uin, pos=ff_hdr)
  end if
  if (have_mesh) then
    nk = mesh
  else if (have_ff) then
    nk = ffmesh
  else
    call die('give the k mesh of the orthogonalization with --mesh N1 N2 N3')
  end if
  if (any(nk < 1)) call die('the mesh must be positive')
  if (have_ff) then
    if (ffn /= n) call die(trim(fffile)//': '//itoa(ffn)//' orbitals for a model of '//itoa(n))
    if (any(mod(nk, ffmesh) /= 0)) call die('--mesh '//itoa(nk(1))//' '//itoa(nk(2))//' '//itoa(nk(3))// &
      ' is not a multiple of the mesh '//itoa(ffmesh(1))//' '//itoa(ffmesh(2))//' '//itoa(ffmesh(3))//' of '// &
      trim(fffile)//': k+Q would fall off the mesh')
  end if
  if (have_r) then
    call read_rdat(trim(rfile), nXn, nXR, RX, XRin)
    if (nXn /= n) call die(trim(rfile)//': '//itoa(nXn)//' orbitals for a model of '//itoa(n))
  end if

  block
    character(len=:), allocatable :: d2, b2
    call path_split(trim(bpath), d2, b2)
    if (.not. (ff_only .or. orb_only) .and. abs_dir(d2) == abs_dir(trim(outdir))) call die('--outdir is the folder of the input basis_set: choose another one')
  end block
  call execute_command_line('mkdir -p "'//trim(outdir)//'"')
  stem = trim(prefix)//'-'//trim(ctype)

  ! ------------------------------------------------------------------ T(k), H'(k)
  Nkp = product(nk)
  allocate (kc(3, Nkp))
  call mesh_k(nk, kc)
  write (*, '(a)') 'Loewdin orthogonalization on the '//itoa(nk(1))//' x '//itoa(nk(2))//' x '//itoa(nk(3))// &
    ' mesh ('//itoa(Nkp)//' k points)'
  allocate (Sk(n, n, Nkp), Hk(n, n, Nkp), T(n, n, Nkp), Hw(n, n, Nkp), smin(Nkp))
  call to_k(n, nvec, Rint, S, Nkp, kc, Sk)
  call to_k(n, nvec, Rint, H, Nkp, kc, Hk)
  call hermitize(n, Nkp, Sk)
  call hermitize(n, Nkp, Hk)
  call loewdin(n, Nkp, Sk, T, smin)
  ismn = minloc(smin, dim=1)
  write (*, '(a)') '  smallest eigenvalue of S(k): '//es(smin(ismn), '(es12.4)')//' (k = '//es(kc(1, ismn), '(f10.4)')//' '// &
    es(kc(2, ismn), '(f10.4)')//' '//es(kc(3, ismn), '(f10.4)')//')'
  if (smin(ismn) < smin_warn) write (*, '(a)') '  WARNING: S(k) is close to singular (below '//es(smin_warn, '(es9.1)')// &
    '): the Loewdin orbitals have long tails, check the edge values and the bands off the mesh'
  !$omp parallel private(tmp, k)
  allocate (tmp(n, n, 1))
  !$omp do
  do k = 1, Nkp
    call mm('N', 'N', n, CONE, T(1, 1, k), Hk(1, 1, k), CZERO, tmp(1, 1, 1))
    call mm('N', 'N', n, CONE, tmp(1, 1, 1), T(1, 1, k), CZERO, Hw(1, 1, k))
  end do
  !$omp end do
  !$omp end parallel

  call sc_build(sc, nk, lat, tau, n)
  nR = sc%nR
  allocate (Tbox(n, n, Nkp), Hbox(n, n, Nkp), TR(n, n, nR), HR(n, n, nR))
  Tbox = T
  call k_to_box(n, nk, Tbox)
  Hbox = Hw
  call k_to_box(n, nk, Hbox)
  call sc_fold(sc, Tbox, TR)
  call sc_fold(sc, Hbox, HR)
  where (abs(HR) < 1.0e-14_dp) HR = CZERO
  tmax = maxval(abs(Tbox))
  write (*, '(a)') '  '//itoa(nR)//' lattice vectors in the supercell; at its edge (beyond '//es(sc%half, '(f8.2)')// &
    ' A): max |T(R)| = '//es(sc_edge_max(sc, Tbox), '(es9.2)')//' (max '//es(tmax, '(es9.2)')//'), max |H''(R)| = '// &
    es(sc_edge_max(sc, Hbox), '(es9.2)')//' eV'
  deallocate (Tbox, Hbox)

  ! ------------------------------------------------------------------ bands off the mesh
  if (check_k > 0) then
    allocate (kr(3, check_k), h0(n, n, check_k), s0(n, n, check_k), hw2(n, n, check_k), e0(n), ew(n), e1(n))
    call random_number(kr)
    do c = 1, 3
      if (nk(c) == 1) kr(c, :) = 0.0_dp
    end do
    call to_k(n, nvec, Rint, H, check_k, kr, h0)
    call to_k(n, nvec, Rint, S, check_k, kr, s0)
    call to_k(n, nR, sc%R, HR, check_k, kr, hw2)
    dev = 0.0_dp
    do i = 1, check_k
      call geig(n, h0(:, :, i), s0(:, :, i), e0)
      call eigvals(n, hw2(:, :, i), ew)
      dev = max(dev, maxval(abs(e0 - ew)))
    end do
    k = min(Nkp, 50)
    allocate (hk2(n, n, k))
    call to_k(n, nR, sc%R, HR, k, kc(:, 1:k), hk2)
    dmesh = 0.0_dp
    do i = 1, k
      call eigvals(n, hk2(:, :, i), ew)
      call eigvals(n, Hw(:, :, i), e1)
      dmesh = max(dmesh, maxval(abs(ew - e1)))
    end do
    write (*, '(a)') '  bands of H''(k) - bands of H c = E S c: '//es(dmesh, '(es9.2)')//' eV on the mesh, '// &
      es(dev, '(es9.2)')//' eV at '//itoa(check_k)//' random k off the mesh (all bands)'
    deallocate (h0, s0, hw2, hk2)
  end if
  deallocate (H, S)

  ! ------------------------------------------------------------------ H'(R), basis_set
  allocate (perm(n))
  if (ctype == 'SOC') then
    do i = 1, n / 2
      perm(2 * i - 1) = i
      perm(2 * i) = i + n / 2
    end do
  else
    do i = 1, n
      perm(i) = i
    end do
  end if
  if (.not. (ff_only .or. orb_only)) then
    out_main = trim(outdir)//'/'//stem//'.dat'
    call write_w(trim(out_main), trim(ctype), scissor, fermi, lat, nR, sc%R, HR, perm, n, &
      'lowdin2wtb.f90: Loewdin model of '//src//' ('//itoa(nk(1))//' x '//itoa(nk(2))//' x '//itoa(nk(3))//' mesh)')
    call write_basis(trim(outdir)//'/basis_set-'//trim(ctype), bhas, bhead, n, btok, bntok, perm)
    if (ctype == 'SOC') then
      write (*, '(a)') 'wrote '//trim(out_main)//' (DFT= "W", type SOC, spin alternating) and basis_set-SOC'
    else
      write (*, '(a)') 'wrote '//trim(out_main)//' (DFT= "W", type '//trim(ctype)//') and basis_set-'//trim(ctype)
    end if
  end if

  call rtab_from_list(rt, nR, sc%R)
  i0 = rtab_get(rt, [0, 0, 0])

  ! ------------------------------------------------------------------ position matrix
  out_r = trim(outdir)//'/'//stem//'_r.dat'
  centres = tau
  if (ff_only .or. (orb_only .and. .not. have_r)) then
    continue
  else if (have_r) then
    allocate (Xk(n, n, Nkp), Yk(n, n, Nkp), XW(n, n, Nkp), tmp(n, n, Nkp), tmp2(n, n, Nkp), TRs(n, n, nR), &
              XWR(n, n, nR, 3))
    do c = 1, 3
      call to_k(n, nXR, RX, XRin(:, :, :, c), Nkp, kc, Xk)
      do iR = 1, nR
        Rcart(1) = sum(sc%R(:, iR) * lat(:, c))
        TRs(:, :, iR) = TR(:, :, iR) * Rcart(1)
      end do
      call to_k(n, nR, sc%R, TRs, Nkp, kc, Yk)
      !$omp parallel do private(k)
      do k = 1, Nkp
        call mm('N', 'N', n, CONE, Xk(1, 1, k), T(1, 1, k), CZERO, tmp(1, 1, k))
        call mm('N', 'N', n, CONE, T(1, 1, k), tmp(1, 1, k), CZERO, XW(1, 1, k))
        call mm('N', 'N', n, CONE, Sk(1, 1, k), T(1, 1, k), CZERO, tmp2(1, 1, k))
        call mm('C', 'N', n, -CONE, Yk(1, 1, k), tmp2(1, 1, k), CONE, XW(1, 1, k))
      end do
      !$omp end parallel do
      call k_to_box(n, nk, XW)
      call sc_fold(sc, XW, XWR(:, :, :, c))
    end do
    herm = 0.0_dp
    do iR = 1, nR
      jR = rtab_get(rt, -sc%R(:, iR))
      if (jR == 0) cycle
      do c = 1, 3
        herm = max(herm, maxval(abs(XWR(:, :, iR, c) - conjg(transpose(XWR(:, :, jR, c))))))
      end do
    end do
    dev = 0.0_dp
    do c = 1, 3
      do m = 1, n
        centres(c, m) = real(XWR(m, m, i0, c), dp)
        dev = max(dev, abs(centres(c, m) - tau(c, m)))
      end do
    end do
    write (*, '(a)') '  position matrix: max |X''_ij(R) - X''_ji(-R)*| = '//es(herm, '(es9.2)')// &
      ' A (connection term; zero for an exact Loewdin basis), centres - atoms: max '//es(dev, '(es10.3)')//' A'
    if (.not. orb_only) then
      call write_rdat(trim(out_r), n, nR, sc%R, XWR, perm, &
        'lowdin2wtb.f90: <m,0|r|n,R> (Angstrom) of the Loewdin basis of '//src)
      write (*, '(a)') 'wrote '//trim(out_r)//' (exact, from '//trim(rfile)//')'
    end if
    deallocate (Xk, Yk, XW, tmp, tmp2, TRs, XWR, XRin)
  else
    block
      complex(dp), allocatable :: Xc(:, :, :, :)
      integer :: z(3, 1)
      allocate (Xc(n, n, 1, 3))
      Xc = CZERO
      do m = 1, n
        Xc(m, m, 1, :) = cmplx(tau(:, m), 0.0_dp, dp)
      end do
      z = 0
      call write_rdat(trim(out_r), n, 1, z, Xc, perm, &
        'lowdin2wtb.f90: centres only (atomic positions of '//bbase_of(trim(bpath))//')')
    end block
    write (*, '(a)') 'wrote '//trim(out_r)//' (only the centres, the atomic positions; give --rmatrix for the exact matrix)'
  end if

  ! ------------------------------------------------------------------ orbitals in real space
  if (have_orb) then
    allocate (atoms(3, n), cent_m(3, n), Tout(n, n, nR), Rout(3, nR))
    do i = 1, n
      atoms(:, i) = tau(:, perm(i))
      cent_m(:, i) = centres(:, perm(i))
    end do
    Rout = sc%R
    do iR = 1, nR                               ! T[iR, i, j], j (the Loewdin orbital) fastest
      do i = 1, n
        do j = 1, n
          Tout(j, i, iR) = cmplx(TR(i, perm(j), iR), kind=real32)
        end do
      end do
    end do
    block
      type(npz_out_t) :: o
      character(len=:), allocatable :: f, dn
      f = trim(outdir)//'/'//stem//'_orb.npz'
      dn = itoa(n)
      open (newunit=o%u, file=f, access='stream', form='unformatted', status='replace', action='write', iostat=ios)
      if (ios /= 0) call die('cannot write '//f)
      call npz_copy(o, orb)
      call npz_add(o, 'T_R', '<i4', itoa(nR)//', 3', c_loc(Rout), 12_int64 * nR)
      call npz_add(o, 'T', '<c8', itoa(nR)//', '//dn//', '//dn, c_loc(Tout), 8_int64 * nR * n * n)
      call npz_add(o, 'centres', '<f8', dn//', 3', c_loc(cent_m), 24_int64 * n)
      call npz_add(o, 'atoms', '<f8', dn//', 3', c_loc(atoms), 24_int64 * n)
      call npz_close(o)
      write (*, '(a)') 'wrote '//f//' (plot_exciton.py --orbitals)'
    end block
    deallocate (Tout)
  end if

  ! ------------------------------------------------------------------ form factors
  if (have_ff) then
    out_ff = trim(outdir)//'/'//stem//'_ff.bin'
    if (ff_only) out_ff = trim(out_ff)//'.tmp'    ! renamed when complete: the input may be the target
    open (newunit=uout, file=trim(out_ff), access='stream', form='unformatted', status='replace', action='write')
    write (uout) 'WTBFF001'
    write (uout) int([n, nR, ffnQ, ffndir, ffnQ - ffndir, ffmesh(1), ffmesh(2), ffmesh(3)], int32)
    write (uout) ffecut
    write (uout) transpose(fflat)
    allocate (tauo(3, n))
    do i = 1, n
      tauo(:, i) = tau(:, perm(i))
    end do
    write (uout) tauo
    write (uout) int(sc%R, int32)
    write (uout) Qc
    allocate (kidx(3, Nkp), ikqa(Nkp), Fb(n, n, ffnR), Fq(n, n, ffnR), Fk(n, n, Nkp), Fw(n, n, Nkp), FRq(n, n, nR))
    do k = 1, Nkp
      kidx(:, k) = nint(kc(:, k) * nk)
    end do
    f0dev = 0.0_dp
    do iq = 1, ffnQ
      read (uin) Fb
      Fq = cmplx(Fb, kind=dp)
      call to_k(n, ffnR, ffR, Fq, Nkp, kc, Fk)
      sh = Qc(:, iq) * nk
      if (maxval(abs(sh - nint(sh))) > 1.0e-6_dp) call die('Q is not on the mesh')
      ish = nint(sh)
      do k = 1, Nkp
        ikqa(k) = lin_k(nk, kidx(:, k) + ish)
      end do
      !$omp parallel private(tmp, k)
      allocate (tmp(n, n, 1))
      !$omp do
      do k = 1, Nkp
        call mm('C', 'N', n, CONE, T(1, 1, ikqa(k)), Fk(1, 1, k), CZERO, tmp(1, 1, 1))
        call mm('N', 'N', n, CONE, tmp(1, 1, 1), T(1, 1, k), CZERO, Fw(1, 1, k))
      end do
      !$omp end do
      !$omp end parallel
      call k_to_box(n, nk, Fw)
      call sc_fold(sc, Fw, FRq)
      if (maxval(abs(Qc(:, iq))) < 1.0e-12_dp) then
        do m = 1, n
          FRq(m, m, i0) = FRq(m, m, i0) - CONE
        end do
        f0dev = maxval(abs(FRq))
        do m = 1, n
          FRq(m, m, i0) = FRq(m, m, i0) + CONE
        end do
      end if
      ! file layout F[iQ, iR, a, b] (b fastest) = FR(perm b, perm a)
      do iR = 1, nR
        do j = 1, n
          do i = 1, n
            Fb(i, j, 1) = cmplx(FRq(perm(i), perm(j), iR), kind=real32)
          end do
        end do
        write (uout) Fb(:, :, 1)
      end do
    end do
    close (uout)
    close (uin)
    ! symmetry F'_ij(R; Q) = exp(iQ.R) F'_ji(-R; -Q)* over the pairs Q, -Q of the file
    deallocate (Fb)
    allocate (A4(n, n, nR), B4(n, n, nR))
    open (newunit=uout, file=trim(out_ff), access='stream', form='unformatted', status='old', action='read')
    slab = int(n, int64) * n * nR * 8_int64
    ff_hdr = 8 + 32 + 8 + 72 + 24 * n + 12 * nR + 24 * ffnQ + 1
    sym = 0.0_dp
    do iq = 1, min(ffnQ, 40)
      q = Qc(:, iq)
      jq = 0
      do k = 1, ffnQ
        if (maxval(abs(Qc(:, k) + q)) < 1.0e-7_dp) then
          jq = k
          exit
        end if
      end do
      if (jq == 0) cycle
      read (uout, pos=ff_hdr + (iq - 1) * slab) A4
      read (uout, pos=ff_hdr + (jq - 1) * slab) B4
      do iR = 1, nR
        jR = rtab_get(rt, -sc%R(:, iR))
        if (jR == 0) cycle
        argr = TWO_PI * sum(q * sc%R(:, iR))
        do j = 1, n
          do i = 1, n
            sym = max(sym, abs(cmplx(A4(j, i, iR), kind=dp) - cmplx(cos(argr), sin(argr), dp) * conjg(cmplx(B4(i, j, jR), kind=dp))))
          end do
        end do
      end do
    end do
    close (uout)
    write (*, '(a)') '  form factors: max |F''(R; 0) - delta| = '//es(f0dev, '(es9.2)')// &
      ', max |F''_ij(R; Q) - exp(iQ.R) F''_ji(-R; -Q)*| = '//es(sym, '(es9.2)')
    if (ff_only) then
      call execute_command_line('mv -f "'//trim(out_ff)//'" "'//out_ff(1:len_trim(out_ff) - 4)//'"', exitstat=ios)
      if (ios /= 0) call die('cannot rename '//trim(out_ff))
      out_ff = out_ff(1:len_trim(out_ff) - 4)
    end if
    write (*, '(a)') 'wrote '//trim(out_ff)//' ('//itoa(n)//' orbitals, '//itoa(nR)//' lattice vectors, '//itoa(ffnQ)//' Q: '// &
      itoa(ffndir)//' direct, '//itoa(ffnQ - ffndir)//' exchange)'
  end if

contains

  function bbase_of(p) result(b)
    character(*), intent(in) :: p
    character(len=:), allocatable :: b, d
    call path_split(p, d, b)
  end function

end program lowdin2wtb
