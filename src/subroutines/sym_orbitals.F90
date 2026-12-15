module sym_orbitals

	! Orbital part of the crystal symmetry of a tight-binding basis: the real spherical harmonics of the basis, their
	! rotation matrices D^l(R), the SU(2) matrices of the spin, the atom/shell layout of a basis file and the matrices
	! U_g(k) by which an operation of the space group acts on Bloch sums.  The module uses no other module of the code
	! and keeps no state (no save, no module variables): every routine may be called inside an OpenMP region.
	!
	! Conventions (shared with sym_irreps, sym_spglib, utils/wtb_symmodels.py and utils/wtb_symmetrize.py).
	!   * Lattice rows lat(i,:) = a_i (Cartesian, Angstrom); fractional x with r = sum_i x_i a_i.  An operation
	!     g = {W|t} maps x -> W x + t; its Cartesian rotation is R = A^T W A^-T (A with rows a_i).  It moves the atoms as
	!     R tau_a + t = tau_pi(a) + L_a, with L_a a lattice vector.
	!   * H_ij(R) = <i,0|H|j,R> and H(k) = sum_R exp(+i k.R) H(R).  The operation acts on the orbitals as
	!         g |a l m, n> = sum_m' D^l_m'm(R) |pi(a) l m', R n + L_a>,
	!     so that an invariant model has H_pi(a)pi(b)(R n + L_b - L_a) = D H_ab(n) D^+ (S likewise), and on Bloch sums
	!         g |i,k> = sum_i' |i',Rk> U_g(k)_i'i,   U_g(k)_i'i = D^l_m'm(R) exp(-i Rk.L_a)
	!     (i on atom a, i' the same shell on pi(a)), with H(Rk) = U_g H(k) U_g^+, S(Rk) = U_g S(k) U_g^+ and
	!     c(Rk) = U_g c(k) for the eigenvectors.
	!   * Real spherical harmonics with the signs of SIESTA (measured on SIESTA files): on the unit sphere
	!         Y_lm = N_lm (-1)^|m| {Re (m > 0), 1 (m = 0), Im (m < 0)} [(x + i y)^|m|] P_l^(|m|)(z),
	!     P_l^(|m|) the |m|-th derivative of the Legendre polynomial P_l and N_lm > 0 the normalization to
	!     int Y_lm^2 dOmega = 1, N_lm = sqrt((2l+1)/(4 pi) (l-|m|)!/(l+|m|)!), times sqrt(2) for m /= 0.  These are the
	!     standard real harmonics with the Condon-Shortley phase; in the order m = -l..l
	!         p = (-y, z, -x),   d = (xy, -yz, 3z^2-r^2, -xz, x^2-y^2)   (up to positive normalizations).
	!     They are evaluated as homogeneous polynomials of degree l: r^(l-|m|) P_l^(|m|)(z/r) follows from the recursion
	!     of the Legendre polynomials at fixed |m| with r^2 in place of 1, so there is no division by r or sin(theta).
	!   * D^l_m'm(R) = <Y_lm'|R Y_lm> = int Y_lm'(r) Y_lm(R^-1 r) dOmega, i.e. Y_lm(R^-1 r) = sum_m' Y_lm'(r) D^l_m'm(R),
	!     for proper and improper R: D^l(-1) = (-1)^l, D(R1) D(R2) = D(R1 R2), D^1 = P R P^T with
	!     P = ((0,-1,0),(0,0,1),(-1,0,0)) (rows m = -1,0,1).  The integrand is a polynomial of degree 2l on the sphere,
	!     so the product rule of l+1 Gauss-Legendre nodes in z = cos(theta) and 2l+1 equally spaced angles phi integrates
	!     it exactly: D^l is exact to rounding.  R^T r is put into the polynomial as it is (not normalized), so D^l(R) is
	!     the polynomial function of R that dmat of utils/wtb_symmodels.py computes, also for an R orthogonal to rounding.
	!   * Spin: D^1/2(R) = exp(-i theta n.sigma/2) of the proper rotation det(R) R (spin is a pseudovector), from the
	!     quaternion (w,x,y,z) = (cos theta/2, n sin theta/2) as ((w - iz, -ix - y), (-ix + y, w + iz)), so that
	!     u sigma_j u^+ = sum_i R'_ij sigma_i with R' = det(R) R.  The overall sign is a convention: the quaternion comes
	!     from the same four branches as su2 of utils/wtb_symmetrize.py (trace > 0, else the largest diagonal element),
	!     so that the Fortran and Python matrices agree; u(R1) u(R2) = +-u(R1 R2).
	!   * Spinor layout of DFT=S files (systype SOC): spin-major, orbital i spin up is index i and spin down i + nsp (nsp
	!     spatial orbitals, norb = 2 nsp); the matrix of an atom is D^1/2 (x) D^orb in that layout.
	!
	! Basis layout (so_basis_build).  An atom is the set of spatial orbitals of one species whose centres agree within a
	! tolerance (atoms in order of first appearance; the orbitals of an atom keep their file order and need not be
	! consecutive in the file).  Within the file-ordered orbitals of an atom the shells are consecutive runs of 2l+1
	! orbitals of the same l whose m are a permutation of -l..l; zeta counts the shells of the same l on the atom.  Two
	! atoms are of the same kind when they have the same species and the same sequence of shell l's: an operation may
	! map an atom only onto an atom of its kind, the k-th shell onto the k-th shell (so_atom_blocks).

	implicit none

	private
	public :: so_lmax,so_basis,so_atomblock
	public :: so_ylm,so_dmat,so_su2,so_basis_build,so_same_kind,so_atom_blocks,so_apply_ug

	integer,parameter :: so_lmax = 5                          ! largest l of a shell of the basis
	real(kind=8),parameter :: so_pi = 3.14159265358979323846d0
	! largest |R R^T - 1| and ||det R| - 1| that so_atom_blocks accepts (the tolerance of sym_lattice_rotations)
	real(kind=8),parameter :: so_rot_tol = 1.0d-3

	type so_basis
		integer :: norb = 0                         ! orbitals of the tight-binding file (w90basis)
		integer :: nsp = 0                          ! spatial orbitals (norb with spinors = 2*nsp, spin-major layout)
		logical :: soc = .false.
		integer :: natom = 0, nshell = 0, lmax = -1
		integer,allocatable :: atom_of(:)           ! (nsp) atom of each spatial orbital
		integer,allocatable :: shell_of(:)          ! (nsp) shell of each spatial orbital
		integer,allocatable :: m_of(:)              ! (nsp) m of each spatial orbital
		real(kind=8),allocatable :: apos(:,:)       ! (3,natom) Cartesian centre of the atom (mean of its orbital centres)
		character(len=8),allocatable :: aspec(:)    ! (natom) species
		integer,allocatable :: anorb(:)             ! (natom) spatial orbitals of the atom
		integer,allocatable :: aorb(:,:)            ! (maxval(anorb),natom) their indices, in file order
		integer,allocatable :: ash1(:), ansh(:)     ! (natom) shells of atom a: ash1(a) .. ash1(a)+ansh(a)-1, in file order
		integer,allocatable :: sh_atom(:), sh_l(:), sh_zeta(:)   ! (nshell)
		integer,allocatable :: sh_orb(:,:)          ! (2*so_lmax+1,nshell): spatial orbital of m = -l..l (entries 1..2l+1)
	end type so_basis

	type so_atomblock
		integer :: n = 0                            ! orbitals of the atom, both spins with spinors
		integer,allocatable :: src(:), dst(:)       ! (n) orbital indices 1..norb on atom a and on its image pi(a), same layout
		complex(kind=8),allocatable :: u(:,:)       ! (n,n) rows on dst, columns on src
	end type so_atomblock

contains

	subroutine so_ylm(l,r,y)

		! Y_lm(r/|r|), m = -l..l (y(l+1+m)), SIESTA signs, normalized on the unit sphere; r any non-zero vector (the zero
		! vector gives the polynomial at zero: Y_00 for l = 0, zeros otherwise).  Any l >= 0; the basis uses l <= so_lmax.

		integer,intent(in) :: l
		real(kind=8),intent(in) :: r(3)
		real(kind=8),intent(out) :: y(2*l+1)

		real(kind=8) :: s,v(3)

		if (l < 0) return
		! scaled by the largest component before the normalization, so that |r|^2 neither underflows nor overflows
		s = max(abs(r(1)),abs(r(2)),abs(r(3)))
		v = r
		if (s > 0.0d0) then
			v = r/s
			v = v/sqrt(v(1)*v(1)+v(2)*v(2)+v(3)*v(3))
		end if
		call so_ylm_poly(l,v,y)

	end subroutine so_ylm

	subroutine so_ylm_poly(l,v,y)

		! The real harmonics of shell l as homogeneous polynomials of degree l at any vector v, y(l+1+m) = |v|^l Y_lm(v/|v|):
		! N_lm (-1)^|m| {Re, 1, Im}[(x+iy)^|m|] t_l, with t_j = r^(j-|m|) P_j^(|m|)(z/r) from the Legendre recursion in j at
		! fixed |m| (r^2 = |v|^2 in place of 1):
		!   t_|m| = (2|m|-1)!!,  t_|m|+1 = (2|m|+1) z t_|m|,  t_j = ((2j-1) z t_j-1 - (j+|m|-1) r^2 t_j-2)/(j-|m|).

		integer,intent(in) :: l
		real(kind=8),intent(in) :: v(3)
		real(kind=8),intent(out) :: y(2*l+1)

		integer :: m,j
		real(kind=8) :: r2,t0,t1,t2,dfac,nrm
		complex(kind=8) :: c

		if (l < 0) return
		r2 = v(1)*v(1)+v(2)*v(2)+v(3)*v(3)
		c = (1.0d0,0.0d0)
		dfac = 1.0d0
		do m=0,l
			if (m > 0) then
				c = c*cmplx(v(1),v(2),kind=8)
				dfac = dfac*(2*m-1)
			end if
			t1 = dfac
			if (l > m) then
				t0 = t1
				t1 = (2*m+1)*v(3)*t0
				do j=m+2,l
					t2 = ((2*j-1)*v(3)*t1-(j+m-1)*r2*t0)/(j-m)
					t0 = t1
					t1 = t2
				end do
			end if
			! N_lm^2 = (2l+1)/(4 pi) (l-m)!/(l+m)!, times 2 for m > 0
			nrm = (2*l+1)/(4.0d0*so_pi)
			do j=l-m+1,l+m
				nrm = nrm/j
			end do
			if (m == 0) then
				y(l+1) = sqrt(nrm)*t1
			else
				nrm = sqrt(2.0d0*nrm)
				if (mod(m,2) == 1) nrm = -nrm
				y(l+1+m) = nrm*real(c,kind=8)*t1
				y(l+1-m) = nrm*aimag(c)*t1
			end if
		end do

	end subroutine so_ylm_poly

	subroutine so_legendre(n,z,p,dp)

		! P_n(z) and P_n'(z) for |z| < 1: (j+1) P_j+1 = (2j+1) z P_j - j P_j-1 and P_n' = n (z P_n - P_n-1)/(z^2 - 1)

		integer,intent(in) :: n
		real(kind=8),intent(in) :: z
		real(kind=8),intent(out) :: p,dp

		integer :: j
		real(kind=8) :: p0,p1

		if (n < 1) then
			p = 1.0d0
			dp = 0.0d0
			return
		end if
		p0 = 1.0d0
		p1 = z
		do j=1,n-1
			p = ((2*j+1)*z*p1-j*p0)/(j+1)
			p0 = p1
			p1 = p
		end do
		p = p1
		dp = n*(z*p1-p0)/(z*z-1.0d0)

	end subroutine so_legendre

	subroutine so_gauss_legendre(n,x,w)

		! Nodes x (ascending) and weights w of the n-point Gauss-Legendre rule on [-1,1] (exact for polynomials of degree
		! 2n-1): Newton's method on P_n from cos(pi (i-1/4)/(n+1/2)), weights 2/((1-x^2) P_n'(x)^2).

		integer,intent(in) :: n
		real(kind=8),intent(out) :: x(n),w(n)

		integer :: i,it
		real(kind=8) :: z,p,dp,dz

		do i=1,(n+1)/2
			z = cos(so_pi*(i-0.25d0)/(n+0.5d0))
			do it=1,100
				call so_legendre(n,z,p,dp)
				dz = p/dp
				z = z-dz
				if (abs(dz) <= 1.0d-15) exit
			end do
			call so_legendre(n,z,p,dp)
			x(i) = -z
			x(n+1-i) = z
			w(i) = 2.0d0/((1.0d0-z*z)*dp*dp)
			w(n+1-i) = w(i)
		end do

	end subroutine so_gauss_legendre

	subroutine so_dmat(l,rot,d)

		! D^l_m'm(rot) = int Y_lm'(r) Y_lm(rot^T r) dOmega (rows m' = -l..l, columns m), rot orthogonal (det +-1), by the
		! product rule of l+1 Gauss-Legendre nodes in z = cos(theta) times 2l+1 equally spaced phi, which is exact for the
		! integrand (a polynomial of degree 2l on the sphere).  D^0 = 1 exactly.

		integer,intent(in) :: l
		real(kind=8),intent(in) :: rot(3,3)
		real(kind=8),intent(out) :: d(2*l+1,2*l+1)

		integer :: iz,ip,m,mp
		real(kind=8) :: zn(l+1),wz(l+1),y(2*l+1),yr(2*l+1),r(3),rr(3),st,phi,wgt

		if (l < 0) return
		if (l == 0) then
			d = 1.0d0
			return
		end if
		call so_gauss_legendre(l+1,zn,wz)
		d = 0.0d0
		do iz=1,l+1
			st = sqrt(max(0.0d0,1.0d0-zn(iz)*zn(iz)))
			wgt = wz(iz)*(2.0d0*so_pi)/(2*l+1)
			do ip=0,2*l
				phi = (2.0d0*so_pi*ip)/(2*l+1)
				r(1) = st*cos(phi)
				r(2) = st*sin(phi)
				r(3) = zn(iz)
				! rot^T r = rot^-1 r
				rr(1) = rot(1,1)*r(1)+rot(2,1)*r(2)+rot(3,1)*r(3)
				rr(2) = rot(1,2)*r(1)+rot(2,2)*r(2)+rot(3,2)*r(3)
				rr(3) = rot(1,3)*r(1)+rot(2,3)*r(2)+rot(3,3)*r(3)
				call so_ylm_poly(l,r,y)
				call so_ylm_poly(l,rr,yr)
				do m=1,2*l+1
					do mp=1,2*l+1
						d(mp,m) = d(mp,m)+wgt*y(mp)*yr(m)
					end do
				end do
			end do
		end do

	end subroutine so_dmat

	subroutine so_su2(rot,u)

		! The SU(2) matrix exp(-i theta n.sigma/2) of the proper rotation R' = det(rot) rot (rot proper or improper):
		! u sigma_j u^+ = sum_i R'_ij sigma_i.  Quaternion (w,x,y,z) of R' with the four branches of su2 of
		! utils/wtb_symmetrize.py (trace > 0; else the largest diagonal element), u = ((w - iz, -ix - y), (-ix + y, w + iz)).

		real(kind=8),intent(in) :: rot(3,3)
		complex(kind=8),intent(out) :: u(2,2)

		real(kind=8) :: r(3,3),tr,s,w,x,y,z

		r = rot
		if (so_det3(rot) < 0.0d0) r = -rot
		tr = r(1,1)+r(2,2)+r(3,3)
		if (tr > 0.0d0) then
			s = sqrt(tr+1.0d0)*2.0d0
			w = s/4.0d0
			x = (r(3,2)-r(2,3))/s
			y = (r(1,3)-r(3,1))/s
			z = (r(2,1)-r(1,2))/s
		else if (r(1,1) > r(2,2) .and. r(1,1) > r(3,3)) then
			s = sqrt(1.0d0+r(1,1)-r(2,2)-r(3,3))*2.0d0
			w = (r(3,2)-r(2,3))/s
			x = s/4.0d0
			y = (r(1,2)+r(2,1))/s
			z = (r(1,3)+r(3,1))/s
		else if (r(2,2) > r(3,3)) then
			s = sqrt(1.0d0+r(2,2)-r(1,1)-r(3,3))*2.0d0
			w = (r(1,3)-r(3,1))/s
			x = (r(1,2)+r(2,1))/s
			y = s/4.0d0
			z = (r(2,3)+r(3,2))/s
		else
			s = sqrt(1.0d0+r(3,3)-r(1,1)-r(2,2))*2.0d0
			w = (r(2,1)-r(1,2))/s
			x = (r(1,3)+r(3,1))/s
			y = (r(2,3)+r(3,2))/s
			z = s/4.0d0
		end if
		u(1,1) = cmplx(w,-z,kind=8)
		u(1,2) = cmplx(-y,-x,kind=8)
		u(2,1) = cmplx(y,-x,kind=8)
		u(2,2) = cmplx(w,z,kind=8)

	end subroutine so_su2

	subroutine so_basis_build(norb,soc,tau,spec,lq,mq,spin,tol,b,ok,msg)

		! The atom/shell layout of a basis from the columns of its basis_set file, in the layout of orbital_centres (row =
		! orbital): centres tau (Cartesian, Angstrom), species, l and m (lq < 0: the file has no l/m columns) and spin
		! (0: no spin column).
		!   * soc: spin-major spinors, nsp = norb/2 spatial orbitals; rows nsp+1..norb must repeat rows 1..nsp (species,
		!     centre within tol, l, m), with spin +1 on the first half and -1 on the second when the spin column is given.
		!   * Atoms: spatial orbitals of one species whose centres agree within tol (Angstrom) with the centre of the first
		!     orbital of the atom; atoms in order of first appearance, their orbitals in file order; apos is the mean of the
		!     centres.
		!   * Shells: within the file-ordered orbitals of an atom, each run starts at the next orbital, whose l gives the
		!     shell: the 2l+1 orbitals of the run must all have that l and m must be a permutation of -l..l; sh_orb maps m
		!     to the orbital and sh_zeta = 1 + the number of earlier shells of the same l on the atom.
		! ok = .false. with msg (which orbitals, which rule) when l is missing or above so_lmax, |m| > l, a shell is
		! incomplete, the spinor layout is broken, norb is odd with soc, or two species share the 8 characters of aspec;
		! b is then incomplete.

		integer,intent(in) :: norb
		logical,intent(in) :: soc
		real(kind=8),intent(in) :: tau(norb,3)
		character(len=*),intent(in) :: spec(norb)
		integer,intent(in) :: lq(norb),mq(norb),spin(norb)
		real(kind=8),intent(in) :: tol
		type(so_basis),intent(out) :: b
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		character(len=600) :: buf
		character(len=16) :: what
		integer,allocatable :: first(:),cnt(:),tsh_atom(:),tsh_l(:),tsh_zeta(:),tsh_orb(:,:)
		integer :: nsp,i,j,a,a2,na,p,k,l,n,o,nsh,mlist(2*so_lmax+1)
		logical :: seen(2*so_lmax+1),spincol

		ok = .false.
		msg = ''
		if (norb < 1) then
			msg = 'basis: no orbitals'
			return
		end if
		nsp = norb
		if (soc) then
			if (mod(norb,2) /= 0) then
				msg = 'basis: '//trim(so_i2s(norb))//' orbitals with spin-orbit coupling: the spin-major spinor layout'// &
					' (spin up 1..nsp, spin down nsp+1..2 nsp) needs an even number'
				return
			end if
			nsp = norb/2
		end if

		! l and m of the spatial orbitals
		do i=1,nsp
			if (lq(i) < 0) then
				msg = 'basis: orbital '//trim(so_i2s(i))//' ('//trim(adjustl(spec(i)))//') has no l: the basis_set file'// &
					' needs the columns l and m to transform the orbitals'
				return
			end if
			if (lq(i) > so_lmax) then
				msg = 'basis: orbital '//trim(so_i2s(i))//' ('//trim(adjustl(spec(i)))//') has l = '//trim(so_i2s(lq(i)))// &
					', above so_lmax = '//trim(so_i2s(so_lmax))
				return
			end if
			if (abs(mq(i)) > lq(i)) then
				msg = 'basis: orbital '//trim(so_i2s(i))//' ('//trim(adjustl(spec(i)))//') has m = '//trim(so_i2s(mq(i)))// &
					', outside -l..l for l = '//trim(so_i2s(lq(i)))
				return
			end if
		end do

		! spinors: the second half repeats the first
		if (soc) then
			spincol = any(spin /= 0)
			do i=1,nsp
				j = i+nsp
				what = ''
				if (adjustl(spec(j)) /= adjustl(spec(i))) then
					what = 'species'
				else if (norm2(tau(j,:)-tau(i,:)) > max(tol,0.0d0)) then
					what = 'centre'
				else if (lq(j) /= lq(i) .or. mq(j) /= mq(i)) then
					what = 'l and m'
				else if (spincol .and. (spin(i) /= 1 .or. spin(j) /= -1)) then
					what = 'spin'
				end if
				if (what /= '') then
					msg = 'basis: spinor layout: orbital '//trim(so_i2s(j))//' does not repeat orbital '//trim(so_i2s(i))// &
						' ('//trim(what)//'); spin-major spinors need rows nsp+1..norb = rows 1..nsp, spin +1 then -1'
					return
				end if
			end do
		end if

		! atoms: same species, centre within tol of the first orbital of the atom
		allocate(b%atom_of(nsp),b%shell_of(nsp),b%m_of(nsp),first(nsp),cnt(nsp))
		b%shell_of = 0
		b%m_of = 0
		na = 0
		do i=1,nsp
			a = 0
			do k=1,na
				o = first(k)
				if (adjustl(spec(o)) /= adjustl(spec(i))) cycle
				if (norm2(tau(i,:)-tau(o,:)) <= max(tol,0.0d0)) then
					a = k
					exit
				end if
			end do
			if (a == 0) then
				na = na+1
				first(na) = i
				cnt(na) = 0
				a = na
			end if
			cnt(a) = cnt(a)+1
			b%atom_of(i) = a
		end do
		allocate(b%apos(3,na),b%aspec(na),b%anorb(na),b%aorb(maxval(cnt(1:na)),na),b%ash1(na),b%ansh(na))
		b%apos = 0.0d0
		b%anorb = 0
		b%aorb = 0
		do i=1,nsp
			a = b%atom_of(i)
			b%anorb(a) = b%anorb(a)+1
			b%aorb(b%anorb(a),a) = i
			b%apos(:,a) = b%apos(:,a)+tau(i,:)
		end do
		do a=1,na
			b%apos(:,a) = b%apos(:,a)/b%anorb(a)
			b%aspec(a) = adjustl(spec(first(a)))
		end do
		! aspec keeps 8 characters: two species must not agree in them
		do a=1,na
			do a2=a+1,na
				if (adjustl(spec(first(a))) /= adjustl(spec(first(a2))) .and. b%aspec(a) == b%aspec(a2)) then
					msg = 'basis: the species '//trim(adjustl(spec(first(a))))//' and '//trim(adjustl(spec(first(a2))))// &
						' agree in their first 8 characters (so_basis%aspec): the atoms could not be told apart'
					return
				end if
			end do
		end do

		! shells: runs of 2l+1 orbitals of an atom (file order) with the l of the first and m a permutation of -l..l
		allocate(tsh_atom(nsp),tsh_l(nsp),tsh_zeta(nsp),tsh_orb(2*so_lmax+1,nsp))
		tsh_orb = 0
		nsh = 0
		do a=1,na
			b%ash1(a) = nsh+1
			p = 1
			do while (p <= b%anorb(a))
				l = lq(b%aorb(p,a))
				n = 2*l+1
				if (p+n-1 > b%anorb(a)) then
					buf = 'basis: atom '//trim(so_i2s(a))//' ('//trim(b%aspec(a))//'), orbitals '// &
						trim(so_list(b%aorb(p:b%anorb(a),a)))//': incomplete shell l = '//trim(so_i2s(l))//' ('// &
						trim(so_i2s(n))//' orbitals of l = '//trim(so_i2s(l))//' needed from orbital '// &
						trim(so_i2s(b%aorb(p,a)))//', '//trim(so_i2s(b%anorb(a)-p+1))//' left on the atom)'
					msg = buf
					return
				end if
				seen = .false.
				do k=p,p+n-1
					o = b%aorb(k,a)
					mlist(k-p+1) = mq(o)
					if (lq(o) /= l) then
						buf = 'basis: atom '//trim(so_i2s(a))//' ('//trim(b%aspec(a))//'), orbitals '// &
							trim(so_list(b%aorb(p:p+n-1,a)))//': the shell l = '//trim(so_i2s(l))//' that starts at orbital '// &
							trim(so_i2s(b%aorb(p,a)))//' contains orbital '//trim(so_i2s(o))//' with l = '//trim(so_i2s(lq(o)))// &
							' (incomplete shell)'
						msg = buf
						return
					end if
				end do
				do k=1,n
					if (seen(mlist(k)+l+1)) then
						buf = 'basis: atom '//trim(so_i2s(a))//' ('//trim(b%aspec(a))//'), orbitals '// &
							trim(so_list(b%aorb(p:p+n-1,a)))//': m = '//trim(so_list(mlist(1:n)))// &
							' is not a permutation of -'//trim(so_i2s(l))//'..'//trim(so_i2s(l))//' (incomplete shell)'
						msg = buf
						return
					end if
					seen(mlist(k)+l+1) = .true.
				end do
				nsh = nsh+1
				tsh_atom(nsh) = a
				tsh_l(nsh) = l
				tsh_zeta(nsh) = 1+count(tsh_l(b%ash1(a):nsh-1) == l)
				do k=p,p+n-1
					o = b%aorb(k,a)
					tsh_orb(mq(o)+l+1,nsh) = o
					b%shell_of(o) = nsh
					b%m_of(o) = mq(o)
				end do
				p = p+n
			end do
			b%ansh(a) = nsh-b%ash1(a)+1
		end do

		allocate(b%sh_atom(nsh),b%sh_l(nsh),b%sh_zeta(nsh),b%sh_orb(2*so_lmax+1,nsh))
		b%sh_atom = tsh_atom(1:nsh)
		b%sh_l = tsh_l(1:nsh)
		b%sh_zeta = tsh_zeta(1:nsh)
		b%sh_orb = tsh_orb(:,1:nsh)
		b%norb = norb
		b%nsp = nsp
		b%soc = soc
		b%natom = na
		b%nshell = nsh
		b%lmax = maxval(tsh_l(1:nsh))
		ok = .true.

	end subroutine so_basis_build

	logical function so_same_kind(b,a1,a2)

		! atoms a1 and a2 have the same species and the same sequence of shell l's (an operation may map one onto the other)

		type(so_basis),intent(in) :: b
		integer,intent(in) :: a1,a2

		integer :: k

		so_same_kind = .false.
		if (a1 < 1 .or. a1 > b%natom .or. a2 < 1 .or. a2 > b%natom) return
		if (b%aspec(a1) /= b%aspec(a2) .or. b%ansh(a1) /= b%ansh(a2)) return
		do k=0,b%ansh(a1)-1
			if (b%sh_l(b%ash1(a1)+k) /= b%sh_l(b%ash1(a2)+k)) return
		end do
		so_same_kind = .true.

	end function so_same_kind

	subroutine so_atom_blocks(b,rot,perm,blk,ok,msg)

		! The orbital blocks of an operation with Cartesian rotation rot that maps atom a onto perm(a):
		!   src = the spatial orbitals of a in aorb order (with spinors [up block, down block], the down block +nsp),
		!   dst = the same layout for perm(a),
		!   u(p,q) = D^l_m'm(rot) for dst(p) = orbital m' of the k-th shell of perm(a) and src(q) = orbital m of the k-th
		!            shell of a, zero elsewhere; with spinors u((s'-1) n0+p, (s-1) n0+q) = su2(s',s) u_orb(p,q), su2 the
		!            SU(2) matrix of det(rot) rot (so_su2) and n0 the spatial orbitals of the atom.
		! ok = .false. (blk not allocated) when rot is not orthogonal to so_rot_tol (e.g. W was given instead of the
		! Cartesian R), perm is not a permutation of 1..natom, or an atom goes onto an atom of another kind (so_same_kind).

		type(so_basis),intent(in) :: b
		real(kind=8),intent(in) :: rot(3,3)
		integer,intent(in) :: perm(b%natom)
		type(so_atomblock),allocatable,intent(out) :: blk(:)
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		real(kind=8) :: dl(2*so_lmax+1,2*so_lmax+1,0:so_lmax),rrt(3,3),dev,det
		real(kind=8),allocatable :: dtmp(:,:),uo(:,:)
		complex(kind=8) :: s2(2,2)
		logical :: hit(b%natom)
		integer :: a,c,i,j,k,l,n0,p,q,o,o2,ss,sd

		ok = .false.
		msg = ''
		if (b%natom < 1) then
			msg = 'atom blocks: empty basis (call so_basis_build first)'
			return
		end if
		rrt = matmul(rot,transpose(rot))
		dev = 0.0d0
		do j=1,3
			do i=1,3
				if (i == j) then
					dev = max(dev,abs(rrt(i,j)-1.0d0))
				else
					dev = max(dev,abs(rrt(i,j)))
				end if
			end do
		end do
		det = so_det3(rot)
		if (dev > so_rot_tol .or. abs(abs(det)-1.0d0) > so_rot_tol) then
			msg = 'atom blocks: the rotation is not orthogonal (|R R^T - 1| = '//trim(so_r2s(dev))//', det = '// &
				trim(so_r2s(det))//'): it must be the Cartesian R = A^T W A^-T'
			return
		end if
		hit = .false.
		do a=1,b%natom
			if (perm(a) < 1 .or. perm(a) > b%natom) then
				msg = 'atom blocks: the image '//trim(so_i2s(perm(a)))//' of atom '//trim(so_i2s(a))//' is outside 1..'// &
					trim(so_i2s(b%natom))
				return
			end if
			if (hit(perm(a))) then
				msg = 'atom blocks: the atom map is not a permutation: atom '//trim(so_i2s(perm(a)))// &
					' is the image of two atoms'
				return
			end if
			hit(perm(a)) = .true.
		end do
		do a=1,b%natom
			c = perm(a)
			if (.not. so_same_kind(b,a,c)) then
				msg = 'atom blocks: the operation maps atom '//trim(so_i2s(a))//' ('//trim(b%aspec(a))//', l = '// &
					trim(so_list(b%sh_l(b%ash1(a):b%ash1(a)+b%ansh(a)-1)))//') onto atom '//trim(so_i2s(c))//' ('// &
					trim(b%aspec(c))//', l = '//trim(so_list(b%sh_l(b%ash1(c):b%ash1(c)+b%ansh(c)-1)))//') of another kind'
				return
			end if
		end do

		dl = 0.0d0
		do l=0,b%lmax
			allocate(dtmp(2*l+1,2*l+1))
			call so_dmat(l,rot,dtmp)
			dl(1:2*l+1,1:2*l+1,l) = dtmp
			deallocate(dtmp)
		end do
		s2 = (0.0d0,0.0d0)
		if (b%soc) call so_su2(rot,s2)

		allocate(blk(b%natom))
		do a=1,b%natom
			c = perm(a)
			n0 = b%anorb(a)
			allocate(uo(n0,n0))
			uo = 0.0d0
			do p=1,n0
				o2 = b%aorb(p,c)
				k = b%shell_of(o2)-b%ash1(c)
				l = b%sh_l(b%shell_of(o2))
				do q=1,n0
					o = b%aorb(q,a)
					if (b%shell_of(o)-b%ash1(a) /= k) cycle
					uo(p,q) = dl(b%m_of(o2)+l+1,b%m_of(o)+l+1,l)
				end do
			end do
			if (b%soc) then
				blk(a)%n = 2*n0
				allocate(blk(a)%src(2*n0),blk(a)%dst(2*n0),blk(a)%u(2*n0,2*n0))
				blk(a)%src(1:n0) = b%aorb(1:n0,a)
				blk(a)%src(n0+1:2*n0) = b%aorb(1:n0,a)+b%nsp
				blk(a)%dst(1:n0) = b%aorb(1:n0,c)
				blk(a)%dst(n0+1:2*n0) = b%aorb(1:n0,c)+b%nsp
				do ss=1,2
					do sd=1,2
						blk(a)%u((sd-1)*n0+1:sd*n0,(ss-1)*n0+1:ss*n0) = s2(sd,ss)*uo
					end do
				end do
			else
				blk(a)%n = n0
				allocate(blk(a)%src(n0),blk(a)%dst(n0),blk(a)%u(n0,n0))
				blk(a)%src = b%aorb(1:n0,a)
				blk(a)%dst = b%aorb(1:n0,c)
				blk(a)%u = uo
			end if
			deallocate(uo)
		end do
		ok = .true.

	end subroutine so_atom_blocks

	subroutine so_apply_ug(b,blk,lcart,rk,nb,c,uc)

		! uc = U_g(k) c for nb columns: uc(dst_a(p),:) = exp(-i rk.L_a) sum_q u_a(p,q) c(src_a(q),:), with blk from
		! so_atom_blocks, lcart(:,a) the Cartesian L_a of the operation and rk = R k in the units of the code's k vectors
		! (the phase is exp(-i rk.lcart(:,a))).  Every orbital is the dst of exactly one atom block.  The sewing matrices
		! are then c(Rk)^+ S(Rk) U_g(k) c(k), built by the caller.

		type(so_basis),intent(in) :: b
		type(so_atomblock),intent(in) :: blk(:)
		real(kind=8),intent(in) :: lcart(3,b%natom)
		real(kind=8),intent(in) :: rk(3)
		integer,intent(in) :: nb
		complex(kind=8),intent(in) :: c(b%norb,nb)
		complex(kind=8),intent(out) :: uc(b%norb,nb)

		integer :: a,j,p,q
		complex(kind=8) :: ph(b%natom),acc

		do a=1,b%natom
			ph(a) = exp(cmplx(0.0d0,-dot_product(rk,lcart(:,a)),kind=8))
		end do
		uc = (0.0d0,0.0d0)
		do j=1,nb
			do a=1,b%natom
				do p=1,blk(a)%n
					acc = (0.0d0,0.0d0)
					do q=1,blk(a)%n
						acc = acc+blk(a)%u(p,q)*c(blk(a)%src(q),j)
					end do
					uc(blk(a)%dst(p),j) = ph(a)*acc
				end do
			end do
		end do

	end subroutine so_apply_ug

	function so_det3(a) result(det)

		! determinant of a 3 x 3 matrix

		real(kind=8),intent(in) :: a(3,3)
		real(kind=8) :: det

		det = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2))-a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1))+a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))

	end function so_det3

	function so_i2s(i) result(s)

		! an integer as text (for the messages)

		integer,intent(in) :: i
		character(len=12) :: s

		write(s,'(I0)') i

	end function so_i2s

	function so_r2s(x) result(s)

		! a real as text (for the messages)

		real(kind=8),intent(in) :: x
		character(len=16) :: s

		write(s,'(ES10.3)') x
		s = adjustl(s)

	end function so_r2s

	function so_list(v) result(s)

		! the integers of v separated by blanks (for the messages)

		integer,intent(in) :: v(:)
		character(len=200) :: s

		integer :: i

		s = ''
		do i=1,size(v)
			if (len_trim(s)+13 > len(s)) exit
			if (i == 1) then
				s = so_i2s(v(i))
			else
				s = trim(s)//' '//trim(so_i2s(v(i)))
			end if
		end do

	end function so_list

end module sym_orbitals
