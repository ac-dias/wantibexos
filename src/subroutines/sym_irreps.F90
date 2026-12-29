module sym_irreps

	! Irreducible representations (irreps) of a crystallographic point group given by its Cartesian rotation matrices
	! R(g) (proper and improper, at most si_maxop = 48), computed with no tables, for the symmetry blocks of the BSE: the
	! group table and the conjugacy classes, every irrep as unitary matrices D(g) with its characters chi(g), its
	! Frobenius-Schur indicator, its multiplicity in the vector representation (x, y, z), real orthogonal matrices for
	! the irreps of real type, Cartesian partner rows for the irreps that x, y, z belong to, and ASCII Mulliken labels
	! in a canonical order.
	!
	! Dixon's method.  The left regular representation rho(g) e_h = e_gh (|G| x |G| permutation matrices) contains
	! every irrep Gamma d_Gamma times.  A = sum_g rho(g) X rho(g)^T, with X a random real symmetric matrix, is real
	! symmetric and commutes with every rho(g), so its eigenspaces (dsyev) are invariant subspaces.  For a generic X
	! each eigenspace is one real irreducible component, told apart by its characters chi(g) = tr V^T rho(g) V (V the
	! orthonormal eigenvectors) through s = sum_g |chi(g)|^2/|G| and nu = sum_g chi(g^2)/|G|:
	!  * s = 1, nu = 1: an irrep of real type with the real orthogonal matrices D(g) = V^T rho(g) V;
	!  * s = 2, nu = 0: a pair Gamma + Gamma* of complex irreps (dimension 2d, chi = 2 Re chi_Gamma), split by a random
	!    complex Hermitian commutant B = sum_g D(g) Y D(g)^+ on that eigenspace (zheev) into its two eigenspaces W of
	!    dimension d, D_Gamma(g) = W^+ D(g) W;
	!  * s = 4, nu = -2 would be an irrep of quaternionic type, which no crystallographic point group has: an error;
	!  * anything else is an accidental degeneracy of the random matrix.  Then, and when two eigenvalues of A or of B are
	!    too close to separate their eigenvectors cleanly (gap below si_gap of the spread) or a check below fails, the
	!    next random matrix of the sequence is tried (at most si_ntry).
	! One irrep is kept per equivalence class (equal characters).  The random numbers come from a fixed seed and the
	! generator of this module (a 32-bit linear congruential generator combined with xorshift32, in integer(kind=8)
	! arithmetic on numbers below 2**32, never random_number), whose state is a local variable passed around: the
	! routines keep no state between calls and may be called from several threads.
	!
	! Checks of the splitting: sum_Gamma d^2 = |G|, as many irreps as classes, row and column orthogonality of the
	! characters, D(g) D(h) = D(gh) and D(g) D(g)^+ = 1 to 1e-10, and the Frobenius-Schur indicator nu (+1 real, 0
	! complex) agrees with the type that was found.  The final matrices are checked again (homomorphism and unitarity to
	! 1e-10, or to 100 times the closure error of the given rotation matrices, which the canonical forms below inherit;
	! characters equal to the traces; orthogonality; indicators; conjugates).
	!
	! Canonical matrices.  The characters are fixed by the group, the matrices of an irrep only up to an equivalence, and
	! those of the splitting depend on the random numbers and on the rounding inside LAPACK.  They are replaced by forms
	! that depend only on the rotation matrices:
	!  * one-dimensional irreps: D(g) = chi(g), exactly +-1 for the real ones and exp(2 pi i j/m) (m the order of g;
	!    exact to the rounding of sqrt(3)/2 for the multiples of 30 degrees) for the complex ones;
	!  * vector irreps (real type, nvec = 1): the projector P = d/|G| sum_g chi(g)^* R(g) (3 x 3, rank d) gives the
	!    Cartesian rows cart(:,1..d), the Gram-Schmidt basis of P x, P y, P z in that order (vectors of norm below 1e-6
	!    after the projections skipped), and D(g) = cart^T R(g) cart: (x, y) for E' of D3h, z for A2'' of D3h,
	!    (x, y, z) for T1u of Oh;
	!  * the other irreps of real type with d >= 2: the same construction in the first of three more representations
	!    that contains the irrep exactly once: the axial vectors det R(g) R(g) (basis Rx, Ry, Rz), the quadrupoles
	!    Q(g): S -> R S R^T on the symmetric traceless matrices (orthonormal basis 3z^2-r^2, x^2-y^2, xy, xz, yz) and the
	!    pseudo-quadrupoles det R(g) Q(g); e.g. (Rx, Ry) for E'' of D3h, (x^2-y^2, xy) for E2g of D6h, (3z^2-r^2, x^2-y^2)
	!    for Eg of Oh and, from det R Q, for Eu of Oh.  Every such irrep of the 32 crystallographic point groups is in one
	!    of them; for other groups the matrices of the splitting are kept.  cart stays zero for these irreps.
	! The characters are the traces of the final matrices, set to the nearest integer when within 1e-9 of one.  So for
	! the 32 crystallographic point groups the whole result, matrices included, is the same for any order of the
	! operations (operation 1 first) and any random sequence, and agrees between compilers to the rounding of the
	! rotation matrices.
	!
	! Geometry of an operation.  Its axis (the normal of a mirror) is oriented to point to +z or, when it is
	! perpendicular to z, to have a positive first non-zero component.  C_n+ is the counter-clockwise rotation by
	! 360/n degrees about the oriented axis; S_n+ is the rotoreflection sigma_h C_n+ (Schoenflies: S6+ = -C3-,
	! S4+ = -C4-, S3+ = -C6-).  The order n comes from the angle (2 pi k/n with the smallest n; k > 1 only in groups that
	! are not crystallographic, written Cn^k).
	!
	! Labels (ASCII Mulliken: p = prime, pp = double prime, 1E/2E for the complex pairs), made of
	! [1|2] letter [number] [g|u|p|pp], e.g. A1g, E1u, Ep, A2pp, 1Ep, T1u, B3u:
	!  * principal axis: the axis of the proper rotation of highest order n.  Cubic groups (8 or more threefold
	!    rotations: T, Th, Td, O, Oh) are treated separately.  The principal element P+ is C_n+, except that S_2n+ is used
	!    when n is even and an S_2n exists: S4+ in S4 and D2d (S8 and S12 in S8, D4d, S12, D6d, which are not
	!    crystallographic).  Groups with three twofold axes and no higher axis (D2, D2h: "D2 type") assign their axes to
	!    z, y, x in that order, each the remaining axis closest to that Cartesian axis;
	!  * letter: d = 3 T, d = 2 E, d = 1 of complex type (fs = 0) 1E or 2E, 1E having Im chi(P+) > 0 (cubic: C3+ about
	!    the threefold axis closest to [111], oriented towards it); d = 1 of real type A if chi(P+) = +1, B if -1 (D2
	!    type: A when the three twofold characters are +1, else B1, B2 or B3 for the axis assigned to z, y or x with
	!    the character +1); groups with no rotation (C1, Ci, Cs) have only A;
	!  * subscript 1/2 of A and B (non-cubic): chi(C2') = +1/-1 when there are twofold axes perpendicular to the
	!    principal axis, C2' being the class of the one closest to the Cartesian x axis; else chi(sv) = +1/-1 when there
	!    are mirrors containing the principal axis, sv being the class of the mirror whose plane contains the x axis or
	!    comes closest to it (normal closest to y); else none;
	!  * subscript of E when the order N of P+ is 5 or more (C6, C6h, C6v, D6, D6h): E_k with chi(P+) = 2 cos(360 k/N)
	!    (real) or chi(P+) = exp(+-i 360 k/N) (complex pairs), i.e. E1 and E2; none when N <= 4;
	!  * cubic: A, E (1E/2E in T and Th), T, with the subscript 1/2 of A and T from the sign of chi(C4) (O, Oh) or of
	!    chi(S4) (Td), + 1 and - 2; none in T and Th;
	!  * parity: g/u from chi(i)/d = +1/-1 when the inversion is present; otherwise p/pp from chi(sh)/d = +1/-1 when
	!    a mirror sh perpendicular to the principal axis exists (Cs: its only mirror);
	!  * canonical order, independent of the random numbers and of the order of the operations: g, p or no parity
	!    before u or pp, then the letter (A < B < E < T), then the numeric subscript, then 1E before 2E; e.g. D3h: A1p
	!    A2p Ep A1pp A2pp Epp, D6h: A1g A2g B1g B2g E1g E2g A1u A2u B1u B2u E1u E2u, C3h: Ap 1Ep 2Ep App 1Epp 2Epp.
	! Ties in "closest" (equal absolute components) are broken by the next Cartesian axes, then by the larger signed
	! components of the oriented directions, so that no choice depends on the order of the operations.
	!
	! Operation names (oplabel): E, i, Cn+/Cn- and Sn+/Sn- (n >= 3); C2 about the principal axis (the coordinate axes
	! of the cubic groups); C2' and C2'' perpendicular to it (the class C2' above and the other one; the face diagonals
	! of O and Oh); C2z, C2y, C2x and s(xy), s(xz), s(yz) in the D2 type (assigned axes); sh perpendicular to the
	! principal axis (the mirror of Cs; the coordinate planes of Th and Oh); sv containing the principal axis and a C2'
	! axis, or of the class sv above; sv' the other mirror of C2v; sd the other mirrors.  The threefold axes of the
	! cubic groups are oriented so that the product of their components is positive (C3+ is then one class of T).

	implicit none

	private

	integer,parameter,public :: si_maxop = 48

	type,public :: si_group
		integer :: nop = 0, nirr = 0, ncls = 0, dmax = 0
		real(kind=8) :: rot(3,3,si_maxop) = 0.0d0       ! Cartesian rotations (as given)
		integer :: mult(si_maxop,si_maxop) = 0          ! rot(:,:,mult(i,j)) = rot(:,:,i) rot(:,:,j)
		integer :: inv(si_maxop) = 0
		integer :: cls(si_maxop) = 0                    ! conjugacy class of each operation
		integer :: clsize(si_maxop) = 0                 ! size of each class (1..ncls)
		integer :: dim(si_maxop) = 0                    ! (1..nirr) dimension
		integer :: fs(si_maxop) = 0                     ! Frobenius-Schur indicator: +1 real, 0 complex, -1 quaternionic
		integer :: conj(si_maxop) = 0                   ! the complex-conjugate irrep (itself when fs = +1)
		integer :: nvec(si_maxop) = 0                   ! multiplicity in the vector representation (x,y,z)
		logical :: isreal(si_maxop) = .false.           ! matrices real orthogonal (imaginary parts exactly zero)
		character(len=8) :: label(si_maxop) = ''        ! ASCII Mulliken label (see the header)
		character(len=12) :: oplabel(si_maxop) = ''     ! short name of each operation (E, C3+, C2', i, S6-, sh, sv, sd, ...)
		complex(kind=8),allocatable :: chi(:,:)         ! (nop,nirr) characters
		complex(kind=8),allocatable :: mat(:,:,:,:)     ! (dmax,dmax,nop,nirr) unitary irrep matrices
		real(kind=8),allocatable :: cart(:,:,:)         ! (3,dmax,nirr) Cartesian partner rows of the vector irreps, else 0
	end type si_group

	public :: si_build, si_decompose, si_print

	real(kind=8),parameter :: si_pi = 3.14159265358979323846d0
	real(kind=8),parameter :: si_h3 = 0.86602540378443864676d0   ! sqrt(3)/2
	real(kind=8),parameter :: si_tolop = 1.0d-6     ! operations: matching, orthogonality, directions
	real(kind=8),parameter :: si_tolchi = 1.0d-6    ! characters: equality and integer values
	real(kind=8),parameter :: si_tolrep = 1.0d-10   ! D(g) D(h) = D(gh), unitarity, orthogonality of the characters
	real(kind=8),parameter :: si_clus = 1.0d-8      ! largest spread of the eigenvalues of one cluster (relative)
	real(kind=8),parameter :: si_gap = 1.0d-5       ! smallest gap accepted between two clusters (relative)
	integer,parameter :: si_ntry = 20               ! random matrices tried
	integer(kind=8),parameter :: si_seed_lcg = 20261212_8, si_seed_xs = 2463534242_8
	integer(kind=8),parameter :: si_mask32 = 4294967295_8

	! state of the random generator (a local variable of si_build, passed around)
	type si_rng
		integer(kind=8) :: lcg, xs
	end type si_rng

	! geometry of an operation (see si_opgeom)
	type si_geo
		integer :: kind, n, k, sense
		real(kind=8) :: axis(3)
	end type si_geo

contains

	! Irreps of the point group rot(:,:,1:nop): Cartesian orthogonal matrices that form a group, operation 1 the
	! identity (matching, orthogonality and closure to 1e-6).  ok = .false. with msg when the input is not such a group
	! or the splitting fails; see the header for the method, the checks and the conventions.
	subroutine si_build(nop,rot,g,ok,msg)
		integer,intent(in) :: nop
		real(kind=8),intent(in) :: rot(3,3,nop)
		type(si_group),intent(out) :: g
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		type(si_rng) :: rng
		integer :: itry,nir,dlim
		integer,allocatable :: rdim(:),rtyp(:)
		complex(kind=8),allocatable :: rchi(:,:),rmat(:,:,:,:)
		logical :: okt,fatal
		character(len=256) :: buf

		ok = .false.
		msg = ''
		if (nop < 1 .or. nop > si_maxop) then
			write(buf,'(a,i0,a,i0,a)') 'si_build: ',nop,' operations (1 to ',si_maxop,' are accepted)'
			msg = buf
			return
		end if
		g%nop = nop
		g%rot(:,:,1:nop) = rot
		call si_table(g,okt,buf)
		if (.not. okt) then
			msg = buf
			return
		end if

		! largest dimension of an irrep: d^2 <= |G|
		dlim = 1
		do while ((dlim+1)**2 <= nop)
			dlim = dlim+1
		end do
		allocate(rdim(nop),rtyp(nop),rchi(nop,nop),rmat(dlim,dlim,nop,nop))
		rng%lcg = si_seed_lcg
		rng%xs = si_seed_xs
		okt = .false.
		buf = ''
		do itry=1,si_ntry
			call si_dixon(g,rng,dlim,nir,rdim,rtyp,rchi,rmat,okt,fatal,buf)
			if (fatal) then
				msg = 'si_build: '//trim(buf)
				return
			end if
			if (okt) call si_check_raw(g,dlim,nir,rdim,rtyp,rchi,rmat,okt,buf)
			if (okt) exit
		end do
		if (.not. okt) then
			write(msg,'(a,i0,2a)') 'si_build: no clean splitting of the regular representation with ',si_ntry, &
				' random matrices: ',trim(buf)
			return
		end if
		call si_finish(g,dlim,nir,rdim,rtyp,rchi,rmat,okt,buf)
		if (.not. okt) then
			msg = 'si_build: '//trim(buf)
			return
		end if
		ok = .true.

	end subroutine si_build

	! Multiplicities n(Gamma) = sum_g chi_Gamma(g)^* chi_in(g)/|G| (rounded) of the irreps in the representation with
	! the characters chi_in (in the order of the operations of g); dev is the largest distance of a sum from an integer.
	subroutine si_decompose(g,chi_in,n,dev)
		type(si_group),intent(in) :: g
		complex(kind=8),intent(in) :: chi_in(g%nop)
		integer,intent(out) :: n(g%nirr)
		real(kind=8),intent(out) :: dev

		integer :: k
		complex(kind=8) :: z

		dev = 0.0d0
		do k=1,g%nirr
			z = sum(conjg(g%chi(1:g%nop,k))*chi_in(1:g%nop))/dble(g%nop)
			n(k) = nint(dble(z))
			dev = max(dev,abs(z-dble(n(k))))
		end do

	end subroutine si_decompose

	! The character table on unit: one column per class (a representative operation, preferably not a "-" one, and the
	! size of the class), one row per irrep with its label, dimension, Frobenius-Schur indicator, characters (3
	! decimals, with the imaginary part when it is not zero) and multiplicity in the vector representation ("bright"
	! when it is not zero).
	subroutine si_print(unit,g)
		integer,intent(in) :: unit
		type(si_group),intent(in) :: g

		integer :: c,k,i,w,p,l,rep(si_maxop)
		logical :: cplx
		character(len=1024) :: line
		character(len=24) :: cell

		do c=1,g%ncls
			rep(c) = 0
			do i=g%nop,1,-1
				if (g%cls(i) /= c) cycle
				l = len_trim(g%oplabel(i))
				if (rep(c) == 0) then
					rep(c) = i
				else if (l == 0) then
					rep(c) = i
				else if (g%oplabel(i)(l:l) /= '-') then
					rep(c) = i
				end if
			end do
		end do
		cplx = .false.
		do k=1,g%nirr
			do i=1,g%nop
				if (abs(aimag(g%chi(i,k))) >= 5.0d-4) cplx = .true.
			end do
		end do
		w = 8
		if (cplx) w = 15
		write(unit,'(a,i0,a,i0,a,i0,a)') ' Character table: ',g%nop,' operations, ',g%ncls,' classes, ',g%nirr, &
			' irreducible representations'
		line = ' operation'
		do c=1,g%ncls
			cell = g%oplabel(rep(c))
			p = 19+c*w-len_trim(cell)
			line(p:) = trim(cell)
		end do
		write(unit,'(a)') trim(line)
		line = ' class size'
		do c=1,g%ncls
			write(cell,'(i0)') g%clsize(c)
			p = 19+c*w-len_trim(cell)
			line(p:) = trim(cell)
		end do
		write(unit,'(a)') trim(line)
		write(unit,'(a)') ' irrep     dim  FS'
		do k=1,g%nirr
			write(line,'(1x,a8,i4,i4)') g%label(k),g%dim(k),g%fs(k)
			do c=1,g%ncls
				cell = si_cfmt(g%chi(rep(c),k))
				p = 19+c*w-len_trim(cell)
				line(p:) = trim(cell)
			end do
			p = 20+g%ncls*w
			if (g%nvec(k) > 0) then
				write(line(p:),'(a,i0,a)') '   vector ',g%nvec(k),'  bright'
			else
				write(line(p:),'(a)') '   vector 0'
			end if
			write(unit,'(a)') trim(line)
		end do

	end subroutine si_print

	! A character rounded to 3 decimals, with the imaginary part when it is not zero (e.g. -0.500+0.866i).
	function si_cfmt(z) result(s)
		complex(kind=8),intent(in) :: z
		character(len=24) :: s

		real(kind=8) :: re,im
		character(len=12) :: a,b

		re = dble(z)
		im = aimag(z)
		if (abs(re) < 5.0d-4) re = 0.0d0
		write(a,'(f12.3)') re
		if (abs(im) < 5.0d-4) then
			s = adjustl(a)
		else
			write(b,'(f12.3)') abs(im)
			if (im > 0.0d0) then
				s = trim(adjustl(a))//'+'//trim(adjustl(b))//'i'
			else
				s = trim(adjustl(a))//'-'//trim(adjustl(b))//'i'
			end if
		end if

	end function si_cfmt

	! Next number of the generator, uniform in (-1,1): a 32-bit linear congruential generator (Numerical Recipes
	! constants) combined with Marsaglia's xorshift32 (13, 17, 5).  Every intermediate stays below 2**63.
	subroutine si_rand(st,u)
		type(si_rng),intent(inout) :: st
		real(kind=8),intent(out) :: u

		integer(kind=8) :: v

		st%lcg = iand(1664525_8*st%lcg+1013904223_8,si_mask32)
		st%xs = ieor(st%xs,iand(ishft(st%xs,13),si_mask32))
		st%xs = ieor(st%xs,ishft(st%xs,-17))
		st%xs = ieor(st%xs,iand(ishft(st%xs,5),si_mask32))
		v = ieor(st%lcg,st%xs)
		u = (dble(v)+0.5d0)/2147483648.0d0-1.0d0

	end subroutine si_rand

	function si_det3(r) result(det)
		real(kind=8),intent(in) :: r(3,3)
		real(kind=8) :: det

		det = r(1,1)*(r(2,2)*r(3,3)-r(2,3)*r(3,2))-r(1,2)*(r(2,1)*r(3,3)-r(2,3)*r(3,1)) &
			+r(1,3)*(r(2,1)*r(3,2)-r(2,2)*r(3,1))

	end function si_det3

	! Group table, inverses and classes (numbered in the order of their first operation) of g%rot(:,:,1:g%nop);
	! checks that operation 1 is the identity, that the matrices are orthogonal and distinct, and closure.
	subroutine si_table(g,ok,msg)
		type(si_group),intent(inout) :: g
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		integer :: n,i,j,k,h,found
		real(kind=8) :: p(3,3),eye(3,3)

		ok = .false.
		msg = ''
		n = g%nop
		eye = 0.0d0
		do i=1,3
			eye(i,i) = 1.0d0
		end do
		if (maxval(abs(g%rot(:,:,1)-eye)) > si_tolop) then
			msg = 'si_build: operation 1 is not the identity'
			return
		end if
		do i=1,n
			p = matmul(g%rot(:,:,i),transpose(g%rot(:,:,i)))
			if (maxval(abs(p-eye)) > si_tolop) then
				write(msg,'(a,i0,a)') 'si_build: operation ',i,' is not an orthogonal matrix'
				return
			end if
		end do
		do i=1,n
			do j=i+1,n
				if (maxval(abs(g%rot(:,:,i)-g%rot(:,:,j))) < si_tolop) then
					write(msg,'(a,i0,a,i0,a)') 'si_build: operations ',i,' and ',j,' are equal'
					return
				end if
			end do
		end do
		do i=1,n
			do j=1,n
				p = matmul(g%rot(:,:,i),g%rot(:,:,j))
				found = 0
				do k=1,n
					if (maxval(abs(p-g%rot(:,:,k))) < si_tolop) then
						found = k
						exit
					end if
				end do
				if (found == 0) then
					write(msg,'(a,i0,a,i0,a)') 'si_build: not a group: the product of operations ',i,' and ',j, &
						' is not among them'
					return
				end if
				g%mult(i,j) = found
			end do
		end do
		do i=1,n
			do j=1,n
				if (g%mult(i,j) == 1) g%inv(i) = j
			end do
		end do
		g%cls = 0
		g%ncls = 0
		do i=1,n
			if (g%cls(i) /= 0) cycle
			g%ncls = g%ncls+1
			do h=1,n
				g%cls(g%mult(g%mult(h,i),g%inv(h))) = g%ncls
			end do
		end do
		g%clsize = 0
		do i=1,n
			g%clsize(g%cls(i)) = g%clsize(g%cls(i))+1
		end do
		ok = .true.

	end subroutine si_table

	! Order of every operation: the smallest p >= 1 with g^p = E.
	subroutine si_orders(g,ord)
		type(si_group),intent(in) :: g
		integer,intent(out) :: ord(si_maxop)

		integer :: i,h,p

		ord = 0
		do i=1,g%nop
			h = i
			p = 1
			do while (h /= 1 .and. p <= g%nop)
				h = g%mult(h,i)
				p = p+1
			end do
			ord(i) = p
		end do

	end subroutine si_orders

	! One attempt of Dixon's splitting with the next random matrices of the sequence: the distinct irreps (one per
	! equivalence class) with their dimension, type (1 real, 0 complex), characters and matrices.  ok = .false. on an
	! accidental cluster or a gap too small (the caller tries again); fatal for an irrep of quaternionic type.
	subroutine si_dixon(g,rng,dlim,nir,rdim,rtyp,rchi,rmat,ok,fatal,msg)
		type(si_group),intent(in) :: g
		type(si_rng),intent(inout) :: rng
		integer,intent(in) :: dlim
		integer,intent(out) :: nir
		integer,intent(out) :: rdim(g%nop),rtyp(g%nop)
		complex(kind=8),intent(out) :: rchi(g%nop,g%nop),rmat(dlim,dlim,g%nop,g%nop)
		logical,intent(out) :: ok,fatal
		character(len=*),intent(out) :: msg

		integer :: n,i,j,ia,ib,ig,gi,jj,k,l,i0,i1,m,info,kk
		real(kind=8) :: u,scale,s,ss,nu,chir(si_maxop)
		real(kind=8),allocatable :: x(:,:),a(:,:),w(:),work(:),dm(:,:,:)
		complex(kind=8) :: chi1(si_maxop),chi2(si_maxop)
		complex(kind=8),allocatable :: d1(:,:,:),d2(:,:,:)
		logical :: known,oks
		external :: dsyev

		ok = .false.
		fatal = .false.
		msg = ''
		nir = 0
		rdim = 0
		rtyp = 0
		rchi = (0.0d0,0.0d0)
		rmat = (0.0d0,0.0d0)
		n = g%nop

		! commutant A = sum_g rho(g) X rho(g)^T of a random symmetric X: A(a,b) = sum_g X(g^-1 a, g^-1 b)
		allocate(x(n,n),a(n,n),w(n),work(66*n))
		do j=1,n
			do i=1,j
				call si_rand(rng,u)
				x(i,j) = u
				x(j,i) = u
			end do
		end do
		a = 0.0d0
		do ig=1,n
			gi = g%inv(ig)
			do ib=1,n
				jj = g%mult(gi,ib)
				do ia=1,n
					a(ia,ib) = a(ia,ib)+x(g%mult(gi,ia),jj)
				end do
			end do
		end do
		call dsyev('V','U',n,a,n,w,work,size(work),info)
		if (info /= 0) then
			write(msg,'(a,i0)') 'dsyev failed, info = ',info
			return
		end if
		scale = max(w(n)-w(1),abs(w(1)),abs(w(n)))

		! clusters of equal eigenvalues
		i0 = 1
		do while (i0 <= n)
			i1 = i0
			do while (i1 < n)
				if (w(i1+1)-w(i1) > si_clus*scale) exit
				i1 = i1+1
			end do
			if (i1 < n) then
				if (w(i1+1)-w(i1) < si_gap*scale) then
					msg = 'two eigenvalues of the random commutant are too close'
					return
				end if
			end if
			m = i1-i0+1

			! D(g) = V^T rho(g) V: (rho(g) V)(a,l) = V(g^-1 a,l)
			if (allocated(dm)) deallocate(dm)
			allocate(dm(m,m,n))
			do ig=1,n
				gi = g%inv(ig)
				do l=1,m
					do k=1,m
						s = 0.0d0
						do ia=1,n
							s = s+a(ia,i0+k-1)*a(g%mult(gi,ia),i0+l-1)
						end do
						dm(k,l,ig) = s
					end do
				end do
				s = 0.0d0
				do k=1,m
					s = s+dm(k,k,ig)
				end do
				chir(ig) = s
			end do
			ss = sum(chir(1:n)**2)/dble(n)
			nu = 0.0d0
			do ig=1,n
				nu = nu+chir(g%mult(ig,ig))
			end do
			nu = nu/dble(n)

			if (abs(ss-1.0d0) < si_tolchi .and. abs(nu-1.0d0) < si_tolchi) then
				! an irrep of real type
				if (m > dlim) then
					msg = 'an eigenspace too large for an irreducible representation'
					return
				end if
				known = .false.
				do kk=1,nir
					if (rtyp(kk) == 1 .and. rdim(kk) == m) then
						if (maxval(abs(dble(rchi(1:n,kk))-chir(1:n))) < si_tolchi) known = .true.
					end if
				end do
				if (.not. known) then
					nir = nir+1
					rdim(nir) = m
					rtyp(nir) = 1
					rchi(1:n,nir) = cmplx(chir(1:n),0.0d0,kind=8)
					rmat(1:m,1:m,1:n,nir) = cmplx(dm,0.0d0,kind=8)
				end if
			else if (abs(ss-2.0d0) < si_tolchi .and. abs(nu) < si_tolchi .and. mod(m,2) == 0) then
				! a pair of complex conjugate irreps of dimension m/2
				if (m/2 > dlim) then
					msg = 'an eigenspace too large for a pair of irreducible representations'
					return
				end if
				known = .false.
				do kk=1,nir
					if (rtyp(kk) == 0 .and. 2*rdim(kk) == m) then
						if (maxval(abs(2.0d0*dble(rchi(1:n,kk))-chir(1:n))) < si_tolchi) known = .true.
					end if
				end do
				if (.not. known) then
					if (allocated(d1)) deallocate(d1,d2)
					allocate(d1(m/2,m/2,n),d2(m/2,m/2,n))
					call si_split(g,m,dm,rng,d1,d2,chi1,chi2,oks,msg)
					if (.not. oks) return
					nir = nir+1
					rdim(nir) = m/2
					rtyp(nir) = 0
					rchi(1:n,nir) = chi1(1:n)
					rmat(1:m/2,1:m/2,1:n,nir) = d1
					nir = nir+1
					rdim(nir) = m/2
					rtyp(nir) = 0
					rchi(1:n,nir) = chi2(1:n)
					rmat(1:m/2,1:m/2,1:n,nir) = d2
				end if
			else if (abs(ss-4.0d0) < si_tolchi .and. abs(nu+2.0d0) < si_tolchi) then
				fatal = .true.
				msg = 'an irreducible representation of quaternionic type (Frobenius-Schur indicator -1)'
				return
			else
				write(msg,'(a,i0,a,f9.4,a,f9.4)') 'accidental degeneracy: eigenspace of dimension ',m,', s = ',ss, &
					', nu = ',nu
				return
			end if
			i0 = i1+1
		end do
		ok = .true.

	end subroutine si_dixon

	! Split the eigenspace of a pair Gamma + Gamma* of complex irreps (real matrices dm, dimension m = 2d) with a
	! random complex Hermitian commutant B = sum_g D(g) Y D(g)^T: the eigenvectors W1, W2 of its two eigenvalues give
	! D1(g) = W1^+ D(g) W1 and D2(g) = W2^+ D(g) W2, with conjugate characters.
	subroutine si_split(g,m,dm,rng,d1,d2,chi1,chi2,ok,msg)
		type(si_group),intent(in) :: g
		integer,intent(in) :: m
		real(kind=8),intent(in) :: dm(m,m,g%nop)
		type(si_rng),intent(inout) :: rng
		complex(kind=8),intent(out) :: d1(m/2,m/2,g%nop),d2(m/2,m/2,g%nop)
		complex(kind=8),intent(out) :: chi1(si_maxop),chi2(si_maxop)
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		integer :: n,d,i,j,ig,info
		real(kind=8) :: u,v,scale,s1,s2
		real(kind=8) :: wb(m),rwork(3*m)
		complex(kind=8) :: y(m,m),b(m,m),dc(m,m),work(66*m),w1(m,m/2),w2(m,m/2)
		external :: zheev

		ok = .false.
		msg = ''
		n = g%nop
		d = m/2
		chi1 = (0.0d0,0.0d0)
		chi2 = (0.0d0,0.0d0)
		do j=1,m
			do i=1,j
				call si_rand(rng,u)
				if (i == j) then
					y(i,i) = cmplx(u,0.0d0,kind=8)
				else
					call si_rand(rng,v)
					y(i,j) = cmplx(u,v,kind=8)
					y(j,i) = conjg(y(i,j))
				end if
			end do
		end do
		b = (0.0d0,0.0d0)
		do ig=1,n
			dc = cmplx(dm(:,:,ig),0.0d0,kind=8)
			b = b+matmul(dc,matmul(y,transpose(dc)))
		end do
		call zheev('V','U',m,b,m,wb,work,size(work),rwork,info)
		if (info /= 0) then
			write(msg,'(a,i0)') 'zheev failed, info = ',info
			return
		end if
		scale = max(wb(m)-wb(1),abs(wb(1)),abs(wb(m)))
		if (wb(d)-wb(1) > si_clus*scale .or. wb(m)-wb(d+1) > si_clus*scale .or. wb(d+1)-wb(d) < si_gap*scale) then
			msg = 'the random commutant does not split a pair of complex irreps cleanly'
			return
		end if
		w1 = b(:,1:d)
		w2 = b(:,d+1:m)
		do ig=1,n
			dc = cmplx(dm(:,:,ig),0.0d0,kind=8)
			d1(:,:,ig) = matmul(conjg(transpose(w1)),matmul(dc,w1))
			d2(:,:,ig) = matmul(conjg(transpose(w2)),matmul(dc,w2))
			do i=1,d
				chi1(ig) = chi1(ig)+d1(i,i,ig)
				chi2(ig) = chi2(ig)+d2(i,i,ig)
			end do
		end do
		s1 = sum(abs(chi1(1:n))**2)/dble(n)
		s2 = sum(abs(chi2(1:n))**2)/dble(n)
		if (abs(s1-1.0d0) > si_tolchi .or. abs(s2-1.0d0) > si_tolchi .or. &
			maxval(abs(chi2(1:n)-conjg(chi1(1:n)))) > si_tolchi .or. maxval(abs(aimag(chi1(1:n)))) < 1.0d-3) then
			msg = 'the splitting of a pair of complex irreps failed'
			return
		end if
		ok = .true.

	end subroutine si_split

	! Largest error of D(g) D(h) = D(gh) and of D(g) D(g)^+ = 1 for the d x d matrices mat(1:d,1:d,g).
	function si_rep_error(g,ld,d,mat) result(err)
		type(si_group),intent(in) :: g
		integer,intent(in) :: ld,d
		complex(kind=8),intent(in) :: mat(ld,ld,g%nop)
		real(kind=8) :: err

		integer :: i,j,k
		complex(kind=8) :: p(d,d)

		err = 0.0d0
		do i=1,g%nop
			do j=1,g%nop
				p = matmul(mat(1:d,1:d,i),mat(1:d,1:d,j))-mat(1:d,1:d,g%mult(i,j))
				err = max(err,maxval(abs(p)))
			end do
			p = matmul(mat(1:d,1:d,i),conjg(transpose(mat(1:d,1:d,i))))
			do k=1,d
				p(k,k) = p(k,k)-1.0d0
			end do
			err = max(err,maxval(abs(p)))
		end do

	end function si_rep_error

	! Largest error of the row and column orthogonality of the characters chi(1:nop,1:nir) of g.
	function si_orth_error(g,nir,chi) result(err)
		type(si_group),intent(in) :: g
		integer,intent(in) :: nir
		complex(kind=8),intent(in) :: chi(g%nop,nir)
		real(kind=8) :: err

		integer :: n,k,l,i,j
		complex(kind=8) :: z

		n = g%nop
		err = 0.0d0
		do k=1,nir
			do l=1,nir
				z = sum(conjg(chi(1:n,k))*chi(1:n,l))/dble(n)
				if (k == l) z = z-1.0d0
				err = max(err,abs(z))
			end do
		end do
		do i=1,n
			do j=1,n
				z = sum(conjg(chi(i,1:nir))*chi(j,1:nir))
				if (g%cls(i) == g%cls(j)) z = z-dble(n)/dble(g%clsize(g%cls(i)))
				err = max(err,abs(z)/dble(n))
			end do
		end do

	end function si_orth_error

	! Checks of one splitting: sum d^2 = |G|, as many irreps as classes, row and column orthogonality of the
	! characters, D(g) D(h) = D(gh) and unitarity, and the Frobenius-Schur indicator against the type found.
	subroutine si_check_raw(g,dlim,nir,rdim,rtyp,rchi,rmat,ok,msg)
		type(si_group),intent(in) :: g
		integer,intent(in) :: dlim,nir
		integer,intent(in) :: rdim(g%nop),rtyp(g%nop)
		complex(kind=8),intent(in) :: rchi(g%nop,g%nop),rmat(dlim,dlim,g%nop,g%nop)
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		integer :: n,k,i
		real(kind=8) :: nu

		ok = .false.
		msg = ''
		n = g%nop
		if (sum(rdim(1:nir)**2) /= n) then
			msg = 'the squared dimensions of the irreps do not add up to the order of the group'
			return
		end if
		if (nir /= g%ncls) then
			msg = 'the number of irreps differs from the number of classes'
			return
		end if
		if (si_orth_error(g,nir,rchi(:,1:nir)) > si_tolrep) then
			msg = 'orthogonality of the characters'
			return
		end if
		do k=1,nir
			if (si_rep_error(g,dlim,rdim(k),rmat(:,:,:,k)) > si_tolrep) then
				msg = 'D(g) D(h) = D(gh) or unitarity'
				return
			end if
			nu = 0.0d0
			do i=1,n
				nu = nu+dble(rchi(g%mult(i,i),k))
			end do
			if (abs(nu/dble(n)-dble(rtyp(k))) > si_tolchi) then
				msg = 'the Frobenius-Schur indicator does not match the type of an irrep'
				return
			end if
		end do
		ok = .true.

	end subroutine si_check_raw

	! Store the irreps of a successful splitting in g: the characters without the rounding of the splitting, the
	! conjugates, the vector multiplicities, the canonical matrices (Cartesian rows for the vector irreps), the labels
	! and the canonical order; then check the stored representation.
	subroutine si_finish(g,dlim,nir,rdim,rtyp,rchi,rmat,ok,msg)
		type(si_group),intent(inout) :: g
		integer,intent(in) :: dlim,nir
		integer,intent(in) :: rdim(g%nop),rtyp(g%nop)
		complex(kind=8),intent(in) :: rchi(g%nop,g%nop),rmat(dlim,dlim,g%nop,g%nop)
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		integer :: n,k,l,i,j,d,key(si_maxop),ord(si_maxop)
		real(kind=8),allocatable :: tv(:,:,:),ta(:,:,:),tq(:,:,:),tp(:,:,:)
		complex(kind=8) :: z,w
		logical :: done

		ok = .false.
		msg = ''
		n = g%nop
		g%nirr = nir
		g%dmax = maxval(rdim(1:nir))
		allocate(g%chi(n,nir),g%mat(g%dmax,g%dmax,n,nir),g%cart(3,g%dmax,nir))
		g%mat = (0.0d0,0.0d0)
		g%cart = 0.0d0
		call si_orders(g,ord)
		do k=1,nir
			d = rdim(k)
			g%dim(k) = d
			if (rtyp(k) == 1) then
				g%fs(k) = 1
				g%isreal(k) = .true.
				g%mat(1:d,1:d,1:n,k) = cmplx(dble(rmat(1:d,1:d,1:n,k)),0.0d0,kind=8)
			else
				g%fs(k) = 0
				g%isreal(k) = .false.
				g%mat(1:d,1:d,1:n,k) = rmat(1:d,1:d,1:n,k)
			end if

			! characters without the rounding of the splitting: exactly +-1 (one-dimensional, real type) or a root of
			! unity of the order of the operation (one-dimensional, complex type), else the nearest integer when within
			! 1e-9 of one; so the canonical matrices below do not depend on the random numbers
			do i=1,n
				z = rchi(i,k)
				if (d == 1 .and. rtyp(k) == 1) then
					w = cmplx(sign(1.0d0,dble(z)),0.0d0,kind=8)
				else if (d == 1) then
					j = nint(atan2(aimag(z),dble(z))*dble(ord(i))/(2.0d0*si_pi))
					w = si_root(j,ord(i))
				else
					w = cmplx(si_snap(dble(z)),si_snap(aimag(z)),kind=8)
				end if
				if (abs(w-z) > si_tolchi) then
					msg = 'a one-dimensional irrep is not a root of unity'
					return
				end if
				g%chi(i,k) = w
			end do
		end do

		! complex conjugates
		do k=1,nir
			g%conj(k) = 0
			do l=1,nir
				if (maxval(abs(g%chi(1:n,l)-conjg(g%chi(1:n,k)))) < si_tolchi) g%conj(k) = l
			end do
			if (g%conj(k) == 0 .or. ((g%fs(k) == 1) .neqv. (g%conj(k) == k))) then
				msg = 'the complex conjugate of an irrep is missing'
				return
			end if
		end do

		! multiplicities in the vector representation
		do k=1,nir
			z = (0.0d0,0.0d0)
			do i=1,n
				z = z+conjg(g%chi(i,k))*(g%rot(1,1,i)+g%rot(2,2,i)+g%rot(3,3,i))
			end do
			z = z/dble(n)
			g%nvec(k) = nint(dble(z))
			if (abs(z-dble(g%nvec(k))) > 1.0d-4) then
				msg = 'the multiplicity of an irrep in the vector representation is not an integer'
				return
			end if
		end do

		! canonical matrices of the irreps of real type: the Cartesian rows of the vector irreps, then the axial vectors,
		! quadrupoles and pseudo-quadrupoles for the other ones with d >= 2
		allocate(tv(3,3,n),ta(3,3,n),tq(5,5,n),tp(5,5,n))
		call si_polyreps(g,tv,ta,tq,tp)
		do k=1,nir
			if (g%fs(k) /= 1) cycle
			if (g%nvec(k) == 1) then
				call si_canon(g,k,3,tv,.true.,done,ok,msg)
				if (.not. ok) return
				if (.not. done) then
					msg = 'the projector of a vector irrep does not give its Cartesian rows'
					ok = .false.
					return
				end if
			else if (g%dim(k) >= 2) then
				call si_canon(g,k,3,ta,.false.,done,ok,msg)
				if (.not. ok) return
				if (.not. done) call si_canon(g,k,5,tq,.false.,done,ok,msg)
				if (.not. ok) return
				if (.not. done) call si_canon(g,k,5,tp,.false.,done,ok,msg)
				if (.not. ok) return
			end if
		end do
		ok = .false.

		! one-dimensional irreps: D(g) = chi(g) (exactly +-1 or a root of unity); the others: the characters of the
		! final matrices, set to the nearest integer when within 1e-9 of one
		do k=1,nir
			if (g%dim(k) == 1) then
				g%mat(1,1,1:n,k) = g%chi(1:n,k)
				cycle
			end if
			do i=1,n
				z = (0.0d0,0.0d0)
				do l=1,g%dim(k)
					z = z+g%mat(l,l,i,k)
				end do
				w = cmplx(si_snap(dble(z)),si_snap(aimag(z)),kind=8)
				if (abs(w-g%chi(i,k)) > si_tolchi) then
					msg = 'the matrices of an irrep do not reproduce its characters'
					return
				end if
				g%chi(i,k) = w
			end do
		end do

		call si_labels(g,key,ok,msg)
		if (.not. ok) return
		call si_reorder(g,key)
		call si_check_final(g,ok,msg)

	end subroutine si_finish

	! x rounded to the nearest integer when it is within 1e-9 of one.
	function si_snap(x) result(y)
		real(kind=8),intent(in) :: x
		real(kind=8) :: y

		y = x
		if (abs(x-dble(nint(x))) < 1.0d-9) y = dble(nint(x))

	end function si_snap

	! exp(2 pi i j/m); exact to the rounding of sqrt(3)/2 when the angle is a multiple of 30 degrees.
	function si_root(j,m) result(z)
		integer,intent(in) :: j,m
		complex(kind=8) :: z

		real(kind=8),parameter :: cs(0:11) = (/1.0d0,si_h3,0.5d0,0.0d0,-0.5d0,-si_h3,-1.0d0,-si_h3,-0.5d0,0.0d0,0.5d0,si_h3/)
		real(kind=8),parameter :: sn(0:11) = (/0.0d0,0.5d0,si_h3,1.0d0,si_h3,0.5d0,0.0d0,-0.5d0,-si_h3,-1.0d0,-si_h3,-0.5d0/)
		integer :: t
		real(kind=8) :: a

		if (mod(12*j,m) == 0) then
			t = modulo(12*j/m,12)
			z = cmplx(cs(t),sn(t),kind=8)
		else
			a = 2.0d0*si_pi*dble(j)/dble(m)
			z = cmplx(cos(a),sin(a),kind=8)
		end if

	end function si_root

	! The real orthogonal representations used for the canonical matrices: the vector representation tv = R(g), the
	! axial vectors ta = det R(g) R(g), the quadrupoles tq = Q(g), S -> R S R^T on the symmetric traceless matrices in
	! the orthonormal basis 3z^2-r^2, x^2-y^2, xy, xz, yz, and the pseudo-quadrupoles tp = det R(g) Q(g).
	subroutine si_polyreps(g,tv,ta,tq,tp)
		type(si_group),intent(in) :: g
		real(kind=8),intent(out) :: tv(3,3,g%nop),ta(3,3,g%nop),tq(5,5,g%nop),tp(5,5,g%nop)

		integer :: i,a,b
		real(kind=8) :: qb(3,3,5),r(3,3),s(3,3),sg,r2,r6

		r2 = 1.0d0/sqrt(2.0d0)
		r6 = 1.0d0/sqrt(6.0d0)
		qb = 0.0d0
		qb(1,1,1) = -r6
		qb(2,2,1) = -r6
		qb(3,3,1) = 2.0d0*r6
		qb(1,1,2) = r2
		qb(2,2,2) = -r2
		qb(1,2,3) = r2
		qb(2,1,3) = r2
		qb(1,3,4) = r2
		qb(3,1,4) = r2
		qb(2,3,5) = r2
		qb(3,2,5) = r2
		do i=1,g%nop
			r = g%rot(:,:,i)
			sg = sign(1.0d0,si_det3(r))
			tv(:,:,i) = r
			ta(:,:,i) = sg*r
			do b=1,5
				s = matmul(r,matmul(qb(:,:,b),transpose(r)))
				do a=1,5
					tq(a,b,i) = sum(qb(:,:,a)*s)
				end do
			end do
			tp(:,:,i) = sg*tq(:,:,i)
		end do

	end subroutine si_polyreps

	! When the irrep k (real type) is contained exactly once in the real orthogonal representation tm of dimension nt,
	! replace its matrices by c^T tm(g) c, with c the orthonormal basis of the range of the projector
	! P = d/|G| sum_g chi(g) tm(g) from Gram-Schmidt of P e_1, P e_2, ... in that order (vectors of norm below 1e-6
	! after the projections skipped); done = .true. then, and c is stored as the Cartesian rows when cart.
	! ok = .false. with msg when the projector does not have rank d or c does not reproduce the characters.
	subroutine si_canon(g,k,nt,tm,cart,done,ok,msg)
		type(si_group),intent(inout) :: g
		integer,intent(in) :: k,nt
		real(kind=8),intent(in) :: tm(nt,nt,g%nop)
		logical,intent(in) :: cart
		logical,intent(out) :: done,ok
		character(len=*),intent(out) :: msg

		integer :: n,d,i,j,l,nc,pass
		real(kind=8) :: p(nt,nt),c(nt,nt),v(nt),x,tr,nrm,dg(nt,nt)

		done = .false.
		ok = .true.
		msg = ''
		n = g%nop
		d = g%dim(k)
		x = 0.0d0
		do i=1,n
			tr = 0.0d0
			do j=1,nt
				tr = tr+tm(j,j,i)
			end do
			x = x+dble(g%chi(i,k))*tr
		end do
		x = x/dble(n)
		if (abs(x-1.0d0) > 1.0d-4) return
		p = 0.0d0
		do i=1,n
			p = p+dble(g%chi(i,k))*tm(:,:,i)
		end do
		p = p*dble(d)/dble(n)
		c = 0.0d0
		nc = 0
		do j=1,nt
			v = p(:,j)
			do pass=1,2
				do l=1,nc
					v = v-dot_product(c(:,l),v)*c(:,l)
				end do
			end do
			nrm = sqrt(dot_product(v,v))
			if (nrm < 1.0d-6) cycle
			if (nc == d) then
				ok = .false.
				msg = 'the projector of an irrep has a rank above its dimension'
				return
			end if
			nc = nc+1
			c(:,nc) = v/nrm
		end do
		if (nc /= d) then
			ok = .false.
			msg = 'the projector of an irrep has a rank below its dimension'
			return
		end if
		do i=1,n
			dg(1:d,1:d) = matmul(transpose(c(:,1:d)),matmul(tm(:,:,i),c(:,1:d)))
			tr = 0.0d0
			do j=1,d
				tr = tr+dg(j,j)
			end do
			if (abs(tr-dble(g%chi(i,k))) > 1.0d-6) then
				ok = .false.
				msg = 'the canonical basis of an irrep does not reproduce its characters'
				return
			end if
			g%mat(1:d,1:d,i,k) = cmplx(dg(1:d,1:d),0.0d0,kind=8)
		end do
		if (cart) g%cart(:,1:d,k) = c(1:3,1:d)
		done = .true.

	end subroutine si_canon

	! The angle th (0 < th <= pi) as 2 pi k/n with the smallest n (at most 2 si_maxop), k and n without common factor.
	subroutine si_angle(th,n,k)
		real(kind=8),intent(in) :: th
		integer,intent(out) :: n,k

		integer :: m
		real(kind=8) :: x

		do m=1,2*si_maxop
			x = th*dble(m)/(2.0d0*si_pi)
			if (abs(x-dble(nint(x))) < 1.0d-4) then
				n = m
				k = nint(x)
				return
			end if
		end do
		n = max(1,nint(2.0d0*si_pi/th))
		k = 1

	end subroutine si_angle

	! Kind, order, oriented axis and sense of the orthogonal matrix r:
	!   kind 1 identity, 2 proper rotation C_n, 3 inversion, 4 mirror, 5 rotoreflection S_n;
	!   n, k: the angle 2 pi k/n of C_n or of S_n (n = 1, k = 0 for E, i and mirrors);
	!   axis the rotation axis (the normal of a mirror), oriented to +z, or, perpendicular to z, with a positive first
	!   non-zero component;
	!   sense +1 counter-clockwise about the axis, -1 clockwise, 0 for E, i, mirrors and half turns.
	! An improper r = -p with p a rotation by th about u is the rotoreflection sigma_u C_u(th + 180): S_n with the
	! angle 180 - th and the opposite sense.
	subroutine si_opgeom(r,geo)
		real(kind=8),intent(in) :: r(3,3)
		type(si_geo),intent(out) :: geo

		real(kind=8) :: p(3,3),m(3,3),a(3),u(3),det,tr,ct,th,nrm,best
		integer :: j,sp

		det = si_det3(r)
		p = r
		if (det < 0.0d0) p = -r
		tr = p(1,1)+p(2,2)+p(3,3)
		ct = max(-1.0d0,min(1.0d0,0.5d0*(tr-1.0d0)))
		a(1) = 0.5d0*(p(3,2)-p(2,3))
		a(2) = 0.5d0*(p(1,3)-p(3,1))
		a(3) = 0.5d0*(p(2,1)-p(1,2))
		th = atan2(sqrt(dot_product(a,a)),ct)
		geo%axis = (/0.0d0,0.0d0,1.0d0/)
		geo%n = 1
		geo%k = 0
		geo%sense = 0
		if (th < 1.0d-3) then
			geo%kind = 1
			if (det < 0.0d0) geo%kind = 3
			return
		end if
		u = 0.0d0
		if (tr < 0.0d0) then
			! (p + p^T)/2 - cos(th) = (1 - cos(th)) u u^T: the axis is its largest column
			m = 0.5d0*(p+transpose(p))
			do j=1,3
				m(j,j) = m(j,j)-ct
			end do
			best = -1.0d0
			do j=1,3
				nrm = sqrt(dot_product(m(:,j),m(:,j)))
				if (nrm > best) then
					best = nrm
					u = m(:,j)/nrm
				end if
			end do
		else
			! (p - p^T)/2 = sin(th) [u]_x
			u = a/sqrt(dot_product(a,a))
		end if
		call si_orient(u)
		geo%axis = u
		sp = 0
		if (th < si_pi-1.0d-3) then
			if (dot_product(a,u) > 0.0d0) then
				sp = 1
			else
				sp = -1
			end if
		end if
		if (det > 0.0d0) then
			geo%kind = 2
			call si_angle(th,geo%n,geo%k)
			geo%sense = sp
		else if (sp == 0) then
			geo%kind = 4
		else
			geo%kind = 5
			call si_angle(si_pi-th,geo%n,geo%k)
			geo%sense = -sp
		end if

	end subroutine si_opgeom

	! Orientation of an axis: towards +z or, perpendicular to z, with a positive first non-zero component.
	subroutine si_orient(u)
		real(kind=8),intent(inout) :: u(3)

		integer :: j

		if (abs(u(3)) > si_tolop) then
			if (u(3) < 0.0d0) u = -u
			return
		end if
		do j=1,2
			if (abs(u(j)) > si_tolop) then
				if (u(j) < 0.0d0) u = -u
				return
			end if
		end do

	end subroutine si_orient

	logical function si_parallel(u,v)
		real(kind=8),intent(in) :: u(3),v(3)

		si_parallel = abs(dot_product(u,v)) > 1.0d0-si_tolop

	end function si_parallel

	! The oriented direction u is closer than v to the Cartesian axis c1 (larger |u(c1)|), ties broken by the axis c2,
	! then c3, then by the larger signed components u(c1), u(c2), u(c3).
	logical function si_closer(u,v,c1,c2,c3)
		real(kind=8),intent(in) :: u(3),v(3)
		integer,intent(in) :: c1,c2,c3

		integer :: j,c(3)

		c = (/c1,c2,c3/)
		si_closer = .false.
		do j=1,3
			if (abs(u(c(j))) > abs(v(c(j)))+si_tolop) then
				si_closer = .true.
				return
			end if
			if (abs(u(c(j))) < abs(v(c(j)))-si_tolop) return
		end do
		do j=1,3
			if (u(c(j)) > v(c(j))+si_tolop) then
				si_closer = .true.
				return
			end if
			if (u(c(j)) < v(c(j))-si_tolop) return
		end do

	end function si_closer

	! The plane of normal u contains the x axis more nearly than the plane of normal v (smaller |u(1)|), ties broken
	! by the normal closest to y, then z (si_closer).
	logical function si_planecloser(u,v)
		real(kind=8),intent(in) :: u(3),v(3)

		si_planecloser = .false.
		if (abs(u(1)) < abs(v(1))-si_tolop) then
			si_planecloser = .true.
		else if (abs(u(1)) <= abs(v(1))+si_tolop) then
			si_planecloser = si_closer(u,v,2,3,1)
		end if

	end function si_planecloser

	! Name Cn+/Cn- or Sn+/Sn- (Cn^k+ when the angle is 2 pi k/n with k > 1) of a rotation or rotoreflection; the
	! threefold axes of the cubic groups (C3 and S6) are oriented so that the product of their components is positive.
	subroutine si_rotname(letter,geo,cubic,name)
		character(len=1),intent(in) :: letter
		type(si_geo),intent(in) :: geo
		logical,intent(in) :: cubic
		character(len=*),intent(out) :: name

		integer :: s
		character(len=1) :: sg

		s = geo%sense
		if (cubic .and. ((letter == 'C' .and. geo%n == 3) .or. (letter == 'S' .and. geo%n == 6))) then
			if (all(abs(geo%axis) > si_tolop) .and. geo%axis(1)*geo%axis(2)*geo%axis(3) < 0.0d0) s = -s
		end if
		sg = '+'
		if (s < 0) sg = '-'
		if (geo%k > 1) then
			write(name,'(a,i0,a,i0,a)') letter,geo%n,'^',geo%k,sg
		else
			write(name,'(a,i0,a)') letter,geo%n,sg
		end if

	end subroutine si_rotname

	! The names of the operations (oplabel), the Mulliken labels of the irreps and the key of their canonical order;
	! the conventions are those of the header.
	subroutine si_labels(g,key,ok,msg)
		type(si_group),intent(inout) :: g
		integer,intent(out) :: key(si_maxop)
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		type(si_geo) :: geo(si_maxop)
		integer :: n,i,j,k,l,d,nmax,npr,n3,nc2,iinv,ip,ish,ic2p,isv,iref,ic4,is4,iuse,s,ax(3),c2(3)
		integer :: rpre,rlet,rnum,rpar
		logical :: cubic,d2type,c4s4,better
		real(kind=8) :: paxis(3),u(3),bestax(3),best,c,ang
		complex(kind=8) :: z
		character(len=1) :: pre,let
		character(len=4) :: num
		character(len=2) :: par

		ok = .false.
		msg = ''
		key = 0
		n = g%nop
		do i=1,n
			call si_opgeom(g%rot(:,:,i),geo(i))
		end do
		nmax = 1
		n3 = 0
		iinv = 0
		do i=1,n
			if (geo(i)%kind == 2) nmax = max(nmax,geo(i)%n)
			if (geo(i)%kind == 2 .and. geo(i)%n == 3) n3 = n3+1
			if (geo(i)%kind == 3) iinv = i
		end do
		cubic = n3 >= 8

		! principal element ip of order npr: S_2n+ when the highest proper order n is even and S_2n exists (S4, D2d),
		! else C_n+ (the only C2 when n = 2); none for C1, Ci, Cs, the D2 type and the cubic groups
		ip = 0
		npr = 1
		d2type = .false.
		c2 = 0
		if (.not. cubic .and. nmax >= 2) then
			if (mod(nmax,2) == 0) then
				do i=1,n
					if (geo(i)%kind == 5 .and. geo(i)%n == 2*nmax .and. geo(i)%k == 1 .and. geo(i)%sense == 1) then
						ip = i
						npr = 2*nmax
						exit
					end if
				end do
			end if
			if (ip == 0 .and. nmax == 2) then
				nc2 = 0
				do i=1,n
					if (geo(i)%kind == 2) then
						nc2 = nc2+1
						if (nc2 <= 3) c2(nc2) = i
					end if
				end do
				if (nc2 == 3) then
					d2type = .true.
				else
					ip = c2(1)
					npr = 2
				end if
			else if (ip == 0) then
				do i=1,n
					if (geo(i)%kind == 2 .and. geo(i)%n == nmax .and. geo(i)%k == 1 .and. geo(i)%sense == 1) then
						ip = i
						npr = nmax
						exit
					end if
				end do
			end if
		end if
		paxis = (/0.0d0,0.0d0,1.0d0/)
		if (ip > 0) paxis = geo(ip)%axis

		! C2' (perpendicular twofold axis closest to x), sv (vertical mirror whose plane contains x), sh
		ic2p = 0
		isv = 0
		ish = 0
		if (.not. cubic .and. .not. d2type) then
			do i=1,n
				if (ip == 0) then
					if (geo(i)%kind == 4) ish = i
					cycle
				end if
				c = abs(dot_product(geo(i)%axis,paxis))
				if (geo(i)%kind == 2 .and. geo(i)%n == 2 .and. c < si_tolop) then
					if (ic2p == 0) then
						ic2p = i
					else if (si_closer(geo(i)%axis,geo(ic2p)%axis,1,2,3)) then
						ic2p = i
					end if
				end if
				if (geo(i)%kind == 4 .and. c > 1.0d0-si_tolop) ish = i
				if (geo(i)%kind == 4 .and. c < si_tolop) then
					if (isv == 0) then
						isv = i
					else if (si_planecloser(geo(i)%axis,geo(isv)%axis)) then
						isv = i
					end if
				end if
			end do
		end if

		! D2 type: the twofold axes assigned to z, y, x
		ax = 0
		if (d2type) then
			ax(1) = c2(1)
			do j=2,3
				if (si_closer(geo(c2(j))%axis,geo(ax(1))%axis,3,2,1)) ax(1) = c2(j)
			end do
			do j=1,3
				if (c2(j) == ax(1)) cycle
				if (ax(2) == 0) then
					ax(2) = c2(j)
				else if (si_closer(geo(c2(j))%axis,geo(ax(2))%axis,2,1,3)) then
					ax(2) = c2(j)
				end if
			end do
			do j=1,3
				if (c2(j) /= ax(1) .and. c2(j) /= ax(2)) ax(3) = c2(j)
			end do
		end if

		! cubic: a C4 and an S4, and C3+ about the threefold axis closest to [111], oriented towards it
		ic4 = 0
		is4 = 0
		iref = 0
		if (cubic) then
			best = -1.0d0
			bestax = 0.0d0
			do i=1,n
				if (geo(i)%kind == 2 .and. geo(i)%n == 4 .and. ic4 == 0) ic4 = i
				if (geo(i)%kind == 5 .and. geo(i)%n == 4 .and. is4 == 0) is4 = i
				if (geo(i)%kind /= 2 .or. geo(i)%n /= 3) cycle
				u = geo(i)%axis
				s = geo(i)%sense
				c = (u(1)+u(2)+u(3))/sqrt(3.0d0)
				if (c < 0.0d0) then
					u = -u
					s = -s
					c = -c
				end if
				if (s /= 1) cycle
				better = iref == 0 .or. c > best+si_tolop
				if (.not. better .and. c > best-si_tolop) then
					do j=3,1,-1
						if (u(j) > bestax(j)+si_tolop) then
							better = .true.
							exit
						end if
						if (u(j) < bestax(j)-si_tolop) exit
					end do
				end if
				if (better) then
					iref = i
					best = c
					bestax = u
				end if
			end do
		end if

		! labels of the irreps
		do k=1,g%nirr
			d = g%dim(k)
			pre = ' '
			num = ''
			par = ''
			rpre = 0
			rnum = 0
			rpar = 0
			if (g%fs(k) /= 1) then
				! complex type: 1E has Im chi(P+) > 0 (the first operation with a complex character if P+ has none)
				let = 'E'
				iuse = ip
				if (cubic) iuse = iref
				z = (0.0d0,0.0d0)
				if (iuse > 0) z = g%chi(iuse,k)
				if (abs(aimag(z)) < si_tolchi) then
					do i=1,n
						if (abs(aimag(g%chi(i,k))) > si_tolchi) then
							z = g%chi(i,k)
							exit
						end if
					end do
				end if
				if (aimag(z) > 0.0d0) then
					pre = '1'
					rpre = 1
				else
					pre = '2'
					rpre = 2
				end if
			else if (d == 1) then
				let = 'A'
				if (d2type) then
					do j=1,3
						if (dble(g%chi(ax(j),k)) < 0.0d0) let = 'B'
					end do
					if (let == 'B') then
						do j=1,3
							if (dble(g%chi(ax(j),k)) > 0.0d0) rnum = j
						end do
					end if
				else if (.not. cubic .and. ip > 0) then
					if (dble(g%chi(ip,k)) < 0.0d0) let = 'B'
				end if
			else if (d == 2) then
				let = 'E'
			else if (d == 3) then
				let = 'T'
			else if (d == 4) then
				let = 'G'
			else if (d == 5) then
				let = 'H'
			else
				let = 'X'
			end if
			rlet = index('ABETGHX',let)-1

			! numeric subscript
			if (cubic) then
				if (let == 'A' .or. let == 'T') then
					iuse = ic4
					if (iuse == 0) iuse = is4
					if (iuse > 0) then
						rnum = 2
						if (dble(g%chi(iuse,k)) > 0.0d0) rnum = 1
					end if
				end if
			else if (.not. d2type .and. (let == 'A' .or. let == 'B')) then
				iuse = ic2p
				if (iuse == 0) iuse = isv
				if (iuse > 0) then
					rnum = 2
					if (dble(g%chi(iuse,k)) > 0.0d0) rnum = 1
				end if
			else if (let == 'E' .and. npr >= 5 .and. ip > 0) then
				z = g%chi(ip,k)
				if (g%fs(k) == 1) then
					ang = acos(max(-1.0d0,min(1.0d0,dble(z)/dble(d))))
				else
					ang = abs(atan2(aimag(z),dble(z)))
				end if
				rnum = nint(ang*dble(npr)/(2.0d0*si_pi))
			end if
			if (rnum > 0) write(num,'(i0)') rnum

			! parity
			if (iinv > 0) then
				if (dble(g%chi(iinv,k)) > 0.0d0) then
					par = 'g'
				else
					par = 'u'
					rpar = 1
				end if
			else if (.not. cubic .and. ish > 0) then
				if (dble(g%chi(ish,k)) > 0.0d0) then
					par = 'p'
				else
					par = 'pp'
					rpar = 1
				end if
			end if
			g%label(k) = trim(pre)//let//trim(num)//trim(par)
			key(k) = ((rpar*8+rlet)*100+rnum)*4+rpre
		end do
		do k=1,g%nirr
			do l=k+1,g%nirr
				if (g%label(k) == g%label(l)) then
					msg = 'two irreps get the same label '//trim(g%label(k))
					return
				end if
			end do
		end do

		! names of the rotations, then of the mirrors (those of the cubic groups refer to the twofold axes)
		c4s4 = .false.
		do i=1,n
			if ((geo(i)%kind == 2 .or. geo(i)%kind == 5) .and. geo(i)%n == 4) c4s4 = .true.
		end do
		do i=1,n
			select case (geo(i)%kind)
			case (1)
				g%oplabel(i) = 'E'
			case (3)
				g%oplabel(i) = 'i'
			case (2)
				if (geo(i)%n /= 2) then
					call si_rotname('C',geo(i),cubic,g%oplabel(i))
					cycle
				end if
				g%oplabel(i) = 'C2'
				if (cubic) then
					if (c4s4) then
						g%oplabel(i) = "C2'"
						do j=1,n
							if ((geo(j)%kind == 2 .or. geo(j)%kind == 5) .and. geo(j)%n == 4) then
								if (si_parallel(geo(i)%axis,geo(j)%axis)) g%oplabel(i) = 'C2'
							end if
						end do
					end if
				else if (d2type) then
					if (i == ax(1)) g%oplabel(i) = 'C2z'
					if (i == ax(2)) g%oplabel(i) = 'C2y'
					if (i == ax(3)) g%oplabel(i) = 'C2x'
				else if (ip > 0) then
					if (abs(dot_product(geo(i)%axis,paxis)) < si_tolop) then
						if (g%cls(i) == g%cls(ic2p)) then
							g%oplabel(i) = "C2'"
						else
							g%oplabel(i) = "C2''"
						end if
					end if
				end if
			case (5)
				call si_rotname('S',geo(i),cubic,g%oplabel(i))
			end select
		end do
		do i=1,n
			if (geo(i)%kind /= 4) cycle
			u = geo(i)%axis
			g%oplabel(i) = 's'
			if (cubic) then
				g%oplabel(i) = 'sd'
				do j=1,n
					if (geo(j)%kind == 2 .and. geo(j)%n == 2 .and. g%oplabel(j) == 'C2') then
						if (si_parallel(u,geo(j)%axis)) g%oplabel(i) = 'sh'
					end if
				end do
			else if (d2type) then
				if (si_parallel(u,geo(ax(1))%axis)) g%oplabel(i) = 's(xy)'
				if (si_parallel(u,geo(ax(2))%axis)) g%oplabel(i) = 's(xz)'
				if (si_parallel(u,geo(ax(3))%axis)) g%oplabel(i) = 's(yz)'
			else if (ip == 0) then
				g%oplabel(i) = 'sh'
			else if (si_parallel(u,paxis)) then
				g%oplabel(i) = 'sh'
			else if (abs(dot_product(u,paxis)) < si_tolop) then
				if (ic2p > 0) then
					g%oplabel(i) = 'sd'
					do j=1,n
						if (g%cls(j) /= g%cls(ic2p)) cycle
						if (abs(dot_product(u,geo(j)%axis)) < si_tolop) g%oplabel(i) = 'sv'
					end do
				else if (g%cls(i) == g%cls(isv)) then
					g%oplabel(i) = 'sv'
				else if (nmax == 2) then
					g%oplabel(i) = "sv'"
				else
					g%oplabel(i) = 'sd'
				end if
			end if
		end do
		ok = .true.

	end subroutine si_labels

	! Put the irreps in the order of increasing key.
	subroutine si_reorder(g,key)
		type(si_group),intent(inout) :: g
		integer,intent(in) :: key(si_maxop)

		integer :: perm(si_maxop),pos(si_maxop),k,l,t,nr
		integer :: idim(si_maxop),ifs(si_maxop),iconj(si_maxop),invec(si_maxop)
		logical :: lreal(si_maxop)
		character(len=8) :: lab(si_maxop)
		complex(kind=8),allocatable :: chi(:,:),mat(:,:,:,:)
		real(kind=8),allocatable :: cart(:,:,:)

		nr = g%nirr
		do k=1,nr
			perm(k) = k
		end do
		do k=2,nr
			t = perm(k)
			l = k-1
			do while (l >= 1)
				if (key(perm(l)) <= key(t)) exit
				perm(l+1) = perm(l)
				l = l-1
			end do
			perm(l+1) = t
		end do
		do k=1,nr
			pos(perm(k)) = k
		end do
		idim = g%dim
		ifs = g%fs
		iconj = g%conj
		invec = g%nvec
		lreal = g%isreal
		lab = g%label
		chi = g%chi
		mat = g%mat
		cart = g%cart
		do k=1,nr
			g%dim(k) = idim(perm(k))
			g%fs(k) = ifs(perm(k))
			g%conj(k) = pos(iconj(perm(k)))
			g%nvec(k) = invec(perm(k))
			g%isreal(k) = lreal(perm(k))
			g%label(k) = lab(perm(k))
			g%chi(:,k) = chi(:,perm(k))
			g%mat(:,:,:,k) = mat(:,:,:,perm(k))
			g%cart(:,:,k) = cart(:,:,perm(k))
		end do

	end subroutine si_reorder

	! Checks of the stored representation: D(g) D(h) = D(gh) and unitarity to 1e-10 (or to 100 times the closure error
	! of the rotation matrices, which the canonical forms inherit), real matrices for the irreps of real type,
	! characters equal to the traces, orthogonality of the characters, Frobenius-Schur indicators and conjugates.
	subroutine si_check_final(g,ok,msg)
		type(si_group),intent(in) :: g
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		integer :: i,j,k,n
		real(kind=8) :: eps,tol,nu
		complex(kind=8) :: z

		ok = .false.
		msg = ''
		n = g%nop
		eps = 0.0d0
		do i=1,n
			do j=1,n
				eps = max(eps,maxval(abs(matmul(g%rot(:,:,i),g%rot(:,:,j))-g%rot(:,:,g%mult(i,j)))))
			end do
		end do
		tol = max(si_tolrep,100.0d0*eps)
		do k=1,g%nirr
			if (si_rep_error(g,g%dmax,g%dim(k),g%mat(:,:,:,k)) > tol) then
				msg = 'the stored irrep '//trim(g%label(k))//' is not a unitary representation'
				return
			end if
			if (g%isreal(k)) then
				if (maxval(abs(aimag(g%mat(:,:,:,k)))) > 0.0d0) then
					msg = 'the stored irrep '//trim(g%label(k))//' of real type has imaginary parts'
					return
				end if
			end if
			nu = 0.0d0
			do i=1,n
				z = (0.0d0,0.0d0)
				do j=1,g%dim(k)
					z = z+g%mat(j,j,i,k)
				end do
				if (abs(z-g%chi(i,k)) > tol) then
					msg = 'the characters of the stored irrep '//trim(g%label(k))//' are not the traces'
					return
				end if
				nu = nu+dble(g%chi(g%mult(i,i),k))
			end do
			if (abs(nu/dble(n)-dble(g%fs(k))) > si_tolchi .or. (g%fs(k) == 1 .neqv. g%isreal(k))) then
				msg = 'the Frobenius-Schur indicator of the stored irrep '//trim(g%label(k))
				return
			end if
			if (maxval(abs(g%chi(1:n,g%conj(k))-conjg(g%chi(1:n,k)))) > tol) then
				msg = 'the conjugate of the stored irrep '//trim(g%label(k))
				return
			end if
		end do
		if (si_orth_error(g,g%nirr,g%chi) > tol) then
			msg = 'orthogonality of the stored characters'
			return
		end if
		ok = .true.

	end subroutine si_check_final

end module sym_irreps
