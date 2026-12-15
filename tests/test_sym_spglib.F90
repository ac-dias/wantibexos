program test_sym_spglib

	! Tests of sym_spglib (src/subroutines/sym_spglib.F90): a standalone program that prints FAIL lines and a PASS or FAIL
	! summary and stops with 1 on a failure.  Build and run it twice:
	!   * without -DSPGLIB: ssg_available() is .false. and ssg_operations returns ok = .false., nop = 0, number = 0,
	!     symbol = '' and the message 'built without spglib (-DSPGLIB)', for any input;
	!   * with -DSPGLIB (link -lsymspg): the cells below.
	!
	! Built-in cells (lattices and positions of utils/wtb_symmodels.py, as in tests/data/sym_irreps_ref.json):
	!   1. hbn: P-6m2 (187), 12 operations, the W of the JSON with t = 0, as a set; the same with a_3 -> -a_3 (left-handed),
	!      with the origin moved by s (t = s - W s: the sign of t and x' = W x + t), with the atoms moved by lattice
	!      vectors (t exactly 0, not 1 - 2.2e-16) and with B moved by 1e10 a_1 (beyond the C int of spglib's wrapping);
	!   2. rocksalt in the primitive fcc cell, the anion at the fractional (-1/2,1/2,1/2): Fm-3m (225), 48 operations
	!      whose Cartesian rotations are the 48 signed permutation matrices, all with t = 0;
	!   3. the SIESTA h-BN model (benchmark-results/hbn-full-ff-all-20261014/model: the lattice of tb-NP.bin, the centres
	!      of basis_set-NP): B at x = -4.73e-5 Angstrom, the fractional coordinate -1.25e-5.  At symprec 1e-3: P-6m2 with
	!      the 12 operations of hbn (t = 0 to 4e-5 modulo 1); the same operations with B given at 1 - 1.25e-5 and with the
	!      atoms moved by lattice vectors; at symprec 1e-5 only Amm2 (38), 4 of the 12;
	!   4. a 2 x 1 graphene supercell: P6/mmm (191) with 16 operations, two of them with W = 1 (t = 0 and (1/2,0,0));
	!   5. a triclinic cell with three different atoms: P1, the identity only;
	!   6. a buffer that is too short (ok = .false., nop = the number of operations), maxop = nop (ok) and nop - 1 (too
	!      short), and wrong input: symprec <= 0 or NaN, no atoms, linearly dependent lattice vectors, a NaN coordinate,
	!      two atoms of a type on top of each other.
	! Every set of operations is also checked on its own: |det W| = 1, R = A^T W A^-T orthogonal, t in [0,1), the
	! identity first and once, no two operations equal modulo 1, closure (W_i W_j, W_i t_j + t_i modulo 1), and every
	! atom on an atom of its type, W x_a + t = x_pi(a) + L_a with the raw (unwrapped) coordinates: L_a an integer
	! vector, the Cartesian residual below symprec and pi a permutation.
	!
	! Case file: test_sym_spglib.x FILE also runs the cases of FILE and compares the operations with the expected ones as
	! sets of (W, t modulo 1).  FILE holds one or more cases (blank lines and lines that start with # between them):
	!   case NAME
	!   symprec SYMPREC TOL                 (TOL: tolerance of t modulo 1 and of the orthogonality of R)
	!   three lines: a_1, a_2, a_3          (Angstrom)
	!   atoms N cartesian|fractional        then N lines: TYPE X Y Z
	!   expect NUMBER "SYMBOL" NOP          then NOP lines: W11 W12 W13 W21 W22 W23 W31 W32 W33 T1 T2 T3
	! (the symbol in quotes: a / would end a list-directed read).  The models of tests/data/sym_irreps_ref.json are
	! written that way from the JSON (lattice, operations, number, symbol) and the atoms of the model.json that
	! python3 utils/wtb_symmodels.py write MODEL DIR writes; without -DSPGLIB every case must give the stub answer.

	use sym_spglib, only: ssg_available,ssg_operations
	use,intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
	implicit none

	integer,parameter :: maxop = 192
	character(len=*),parameter :: stub_msg = 'built without spglib (-DSPGLIB)'
	! the 12 operations of P-6m2 of model hbn, in the order of tests/data/sym_irreps_ref.json, W by rows (all t = 0)
	integer,parameter :: hbn_w(9,12) = reshape((/ &
		 1, 0, 0,  0, 1, 0,  0, 0, 1,   -1, 1, 0, -1, 0, 0,  0, 0,-1,    0,-1, 0,  1,-1, 0,  0, 0, 1, &
		 1, 0, 0,  0, 1, 0,  0, 0,-1,   -1, 1, 0, -1, 0, 0,  0, 0, 1,    0,-1, 0,  1,-1, 0,  0, 0,-1, &
		 0,-1, 0, -1, 0, 0,  0, 0,-1,    1, 0, 0,  1,-1, 0,  0, 0, 1,   -1, 1, 0,  0, 1, 0,  0, 0,-1, &
		 0,-1, 0, -1, 0, 0,  0, 0, 1,    1, 0, 0,  1,-1, 0,  0, 0,-1,   -1, 1, 0,  0, 1, 0,  0, 0, 1 /),(/ 9,12 /))

	integer :: checks,failures
	character(len=512) :: casefile

	checks = 0
	failures = 0
	casefile = ''
	if (command_argument_count() >= 1) call get_command_argument(1,casefile)

	if (ssg_available()) then
		write(*,'(A)') 'sym_spglib: built with spglib (-DSPGLIB)'
		call test_hbn()
		call test_rocksalt()
		call test_siesta_hbn()
		call test_graphene_2x1()
		call test_p1()
		call test_short_buffer()
		call test_bad_input()
	else
		write(*,'(A)') 'sym_spglib: built without spglib'
		call test_stub()
	end if
	if (len_trim(casefile) > 0) call run_case_file(trim(casefile))

	if (failures == 0) then
		write(*,'(A,I0,A)') 'sym_spglib: PASS (',checks,' checks)'
	else
		write(*,'(A,I0,A,I0,A)') 'sym_spglib: FAIL (',failures,' of ',checks,' checks)'
		stop 1
	end if

contains

	subroutine check(cond,label)

		! count a check; print the label of a failed one

		logical,intent(in) :: cond
		character(len=*),intent(in) :: label

		checks = checks+1
		if (.not. cond) then
			failures = failures+1
			write(*,'(A)') 'FAIL: '//trim(label)
		end if

	end subroutine check

	subroutine inv3(a,ainv)

		! the inverse of a 3 x 3 matrix (adjugate over determinant)

		real(kind=8),intent(in) :: a(3,3)
		real(kind=8),intent(out) :: ainv(3,3)
		real(kind=8) :: det

		det = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2)) - a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1)) &
			+ a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
		ainv(1,1) = (a(2,2)*a(3,3)-a(2,3)*a(3,2))/det
		ainv(1,2) = (a(1,3)*a(3,2)-a(1,2)*a(3,3))/det
		ainv(1,3) = (a(1,2)*a(2,3)-a(1,3)*a(2,2))/det
		ainv(2,1) = (a(2,3)*a(3,1)-a(2,1)*a(3,3))/det
		ainv(2,2) = (a(1,1)*a(3,3)-a(1,3)*a(3,1))/det
		ainv(2,3) = (a(1,3)*a(2,1)-a(1,1)*a(2,3))/det
		ainv(3,1) = (a(2,1)*a(3,2)-a(2,2)*a(3,1))/det
		ainv(3,2) = (a(1,2)*a(3,1)-a(1,1)*a(3,2))/det
		ainv(3,3) = (a(1,1)*a(2,2)-a(1,2)*a(2,1))/det

	end subroutine inv3

	integer function idet3(m)

		! the determinant of an integer 3 x 3 matrix

		integer,intent(in) :: m(3,3)

		idet3 = m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2)) - m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1)) &
			+ m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))

	end function idet3

	subroutine cart_rot(lat,w,r)

		! the Cartesian rotation R = A^T W A^-T of W, A with the rows a_i = lat(i,:)

		real(kind=8),intent(in) :: lat(3,3)
		integer,intent(in) :: w(3,3)
		real(kind=8),intent(out) :: r(3,3)
		real(kind=8) :: at(3,3),ati(3,3)

		at = transpose(lat)
		call inv3(at,ati)
		r = matmul(matmul(at,real(w,kind=8)),ati)

	end subroutine cart_rot

	real(kind=8) function dist1(d)

		! the largest distance of the components of d from integers (a difference of fractional coordinates modulo 1)

		real(kind=8),intent(in) :: d(3)

		dist1 = maxval(abs(d-anint(d)))

	end function dist1

	subroutine to_fractional(lat,n,r,x)

		! fractional coordinates x = A^-T r of the Cartesian positions r(:,1:n)

		real(kind=8),intent(in) :: lat(3,3)
		integer,intent(in) :: n
		real(kind=8),intent(in) :: r(3,n)
		real(kind=8),intent(out) :: x(3,n)
		real(kind=8) :: at(3,3),ati(3,3)

		at = transpose(lat)
		call inv3(at,ati)
		x = matmul(ati,r)

	end subroutine to_fractional

	subroutine hexagonal(a,c,lat)

		! the hexagonal lattice of utils/wtb_symmodels.py: a_1 = (a,0,0), a_2 = (-a/2,a sqrt(3)/2,0), a_3 = (0,0,c)

		real(kind=8),intent(in) :: a,c
		real(kind=8),intent(out) :: lat(3,3)

		lat = 0.0d0
		lat(1,1) = a
		lat(2,1) = -0.5d0*a
		lat(2,2) = 0.5d0*sqrt(3.0d0)*a
		lat(3,3) = c

	end subroutine hexagonal

	subroutine hbn_cell(lat,x,types)

		! model hbn: B (type 1) at (1/3,2/3,1/2) and N (type 2) at (2/3,1/3,1/2), a = 2.5, c = 20 Angstrom

		real(kind=8),intent(out) :: lat(3,3),x(3,2)
		integer,intent(out) :: types(2)

		call hexagonal(2.5d0,20.0d0,lat)
		x(:,1) = (/ 1.0d0/3.0d0,2.0d0/3.0d0,0.5d0 /)
		x(:,2) = (/ 2.0d0/3.0d0,1.0d0/3.0d0,0.5d0 /)
		types = (/ 1,2 /)

	end subroutine hbn_cell

	subroutine hbn_expected(w,t)

		! the operations of hbn in the JSON: W from hbn_w (rows), t = 0

		integer,intent(out) :: w(3,3,12)
		real(kind=8),intent(out) :: t(3,12)
		integer :: e

		do e=1,12
			w(:,:,e) = transpose(reshape(hbn_w(:,e),(/ 3,3 /)))
		end do
		t = 0.0d0

	end subroutine hbn_expected

	subroutine check_ops(name,lat,natom,xfrac,types,symprec,tol,nop,w,t)

		! the operations on their own (see the header); prints the largest deviation from orthogonality of R and the
		! largest residual of the atom map

		character(len=*),intent(in) :: name
		real(kind=8),intent(in) :: lat(3,3)
		integer,intent(in) :: natom
		integer,intent(in) :: nop
		real(kind=8),intent(in) :: xfrac(3,natom)
		integer,intent(in) :: types(natom)
		real(kind=8),intent(in) :: symprec,tol
		integer,intent(in) :: w(3,3,nop)
		real(kind=8),intent(in) :: t(3,nop)

		integer,parameter :: one(3,3) = reshape((/ 1,0,0, 0,1,0, 0,0,1 /),(/ 3,3 /))
		real(kind=8) :: r(3,3),devmax,res,best,resmax,xp(3),d(3),tt(3)
		integer :: i,j,k,a,b,bbest,nid,ndup,nmiss,nbad,ndet,wij(3,3)
		logical :: hit(natom),found

		ndet = 0
		devmax = 0.0d0
		do i=1,nop
			if (abs(idet3(w(:,:,i))) /= 1) ndet = ndet+1
			call cart_rot(lat,w(:,:,i),r)
			devmax = max(devmax,maxval(abs(matmul(r,transpose(r))-real(one,kind=8))))
		end do
		call check(ndet == 0,name//': |det W| = 1')
		call check(devmax < tol,name//': R = A^T W A^-T orthogonal')
		call check(all(t >= 0.0d0 .and. t < 1.0d0),name//': t in [0,1)')

		nid = 0
		do i=1,nop
			if (all(w(:,:,i) == one) .and. dist1(t(:,i)) < tol) nid = nid+1
		end do
		call check(nid == 1,name//': the identity once')
		call check(all(w(:,:,1) == one) .and. dist1(t(:,1)) < tol,name//': the identity first')

		ndup = 0
		nmiss = 0
		do i=1,nop
			do j=1,nop
				if (j > i .and. all(w(:,:,i) == w(:,:,j)) .and. dist1(t(:,i)-t(:,j)) < tol) ndup = ndup+1
				wij = matmul(w(:,:,i),w(:,:,j))
				tt = matmul(real(w(:,:,i),kind=8),t(:,j))+t(:,i)
				found = .false.
				do k=1,nop
					if (all(w(:,:,k) == wij) .and. dist1(tt-t(:,k)) < 3.0d0*tol) then
						found = .true.
						exit
					end if
				end do
				if (.not. found) nmiss = nmiss+1
			end do
		end do
		call check(ndup == 0,name//': no two operations equal modulo 1')
		call check(nmiss == 0,name//': closed under products modulo 1')

		! atoms: W x_a + t = x_b + L_a, L_a = anint(W x_a + t - x_b) from the raw coordinates
		nbad = 0
		resmax = 0.0d0
		do i=1,nop
			hit = .false.
			do a=1,natom
				xp = matmul(real(w(:,:,i),kind=8),xfrac(:,a))+t(:,i)
				best = huge(1.0d0)
				bbest = 0
				do b=1,natom
					if (types(b) /= types(a)) cycle
					d = xp-xfrac(:,b)
					d = d-anint(d)
					res = norm2(matmul(transpose(lat),d))
					if (res < best) then
						best = res
						bbest = b
					end if
				end do
				resmax = max(resmax,best)
				if (bbest == 0 .or. best >= symprec) then
					nbad = nbad+1
				else
					if (hit(bbest)) nbad = nbad+1
					hit(bbest) = .true.
				end if
			end do
		end do
		call check(nbad == 0,name//': every atom on an atom of its type (a permutation, residual below symprec)')
		write(*,'(A,I3,A,ES9.2,A,ES9.2,A)') '    '//name//': ',nop,' operations, |R R^T - 1| ',devmax, &
			', atom residual ',resmax,' A'

	end subroutine check_ops

	subroutine compare_ops(name,nop,w,t,nexp,wexp,texp,tol,tdev)

		! the operations found and the expected ones as sets of (W, t modulo 1): the same number, each expected operation
		! found once and each operation found expected; tdev = the largest |t - t_expected| modulo 1 of the pairs

		character(len=*),intent(in) :: name
		integer,intent(in) :: nop,nexp
		integer,intent(in) :: w(3,3,nop),wexp(3,3,nexp)
		real(kind=8),intent(in) :: t(3,nop),texp(3,nexp),tol
		real(kind=8),intent(out) :: tdev

		integer :: i,e,nf,nbad

		call check(nop == nexp,name//': the number of operations')
		nbad = 0
		tdev = 0.0d0
		do e=1,nexp
			nf = 0
			do i=1,nop
				if (all(w(:,:,i) == wexp(:,:,e)) .and. dist1(t(:,i)-texp(:,e)) < tol) then
					nf = nf+1
					tdev = max(tdev,dist1(t(:,i)-texp(:,e)))
				end if
			end do
			if (nf /= 1) nbad = nbad+1
		end do
		do i=1,nop
			nf = 0
			do e=1,nexp
				if (all(w(:,:,i) == wexp(:,:,e)) .and. dist1(t(:,i)-texp(:,e)) < tol) nf = nf+1
			end do
			if (nf /= 1) nbad = nbad+1
		end do
		call check(nbad == 0,name//': the operations are the expected set of (W, t modulo 1)')

	end subroutine compare_ops

	subroutine test_hbn()

		! model hbn: P-6m2 (187), the 12 operations of the JSON

		real(kind=8) :: lat(3,3),x(3,2),t(3,maxop),texp(3,12),tdev,s(3)
		integer :: types(2),w(3,3,maxop),wexp(3,3,12),nop,number,e
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		call hbn_cell(lat,x,types)
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'hbn: ok ('//trim(msg)//')')
		call check(len_trim(msg) == 0,'hbn: no message')
		call check(number == 187,'hbn: number 187')
		call check(symbol == 'P-6m2','hbn: symbol P-6m2')
		call check(nop == 12,'hbn: 12 operations')
		if (.not. ok) return
		call check(all(w(:,:,nop+1:) == 0) .and. maxval(abs(t(:,nop+1:))) < tiny(1.0d0),'hbn: w and t zero after nop')
		call check_ops('hbn',lat,2,x,types,1.0d-5,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
		call hbn_expected(wexp,texp)
		call compare_ops('hbn',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-9,tdev)
		write(*,'(A,I0,1X,A,A,I0,A,ES9.2)') 'hbn: ',number,trim(symbol),', ',nop,' operations; largest |t - t_JSON| ',tdev

		! a left-handed cell (a_3 -> -a_3, the atoms at the same fractional coordinates): the same operations
		lat(3,:) = -lat(3,:)
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok .and. number == 187 .and. symbol == 'P-6m2' .and. nop == 12,'hbn left-handed: P-6m2 (187), 12 operations')
		if (.not. ok) return
		call check_ops('hbn left-handed',lat,2,x,types,1.0d-5,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
		call compare_ops('hbn left-handed',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-9,tdev)

		! the origin moved: the atoms at x + s give {W | s - W s} (t = 0 before), which tells t from -t
		call hbn_cell(lat,x,types)
		s = (/ 0.137d0,0.0721d0,0.0419d0 /)
		x(:,1) = x(:,1)+s
		x(:,2) = x(:,2)+s
		do e=1,12
			texp(:,e) = s-matmul(real(wexp(:,:,e),kind=8),s)
		end do
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok .and. number == 187 .and. nop == 12,'hbn shifted origin: P-6m2 (187), 12 operations')
		if (ok) then
			call check_ops('hbn shifted origin',lat,2,x,types,1.0d-5,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
			call compare_ops('hbn shifted origin',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-9,tdev)
		end if

		! the atoms moved by lattice vectors: the same operations with t exactly 0 (spglib gives -2.2e-16 for some
		! components here); then B moved by 1e10 a_1, beyond the C int with which spglib wraps the positions
		call hbn_cell(lat,x,types)
		x(:,1) = x(:,1)+(/ 3.0d0,-2.0d0,1.0d0 /)
		x(:,2) = x(:,2)-(/ 0.0d0,1.0d0,0.0d0 /)
		texp = 0.0d0
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok .and. number == 187 .and. nop == 12,'hbn moved: P-6m2 (187), 12 operations')
		if (ok) then
			call compare_ops('hbn moved',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-9,tdev)
			call check(maxval(abs(t(:,1:nop))) < tiny(1.0d0),'hbn moved: t exactly 0')
		end if
		x(1,1) = x(1,1)+1.0d10
		call ssg_operations(lat,2,x,types,1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok .and. number == 187 .and. nop == 12,'hbn, B moved by 1e10 a_1: P-6m2 (187), 12 operations')
		if (ok) call compare_ops('hbn, B moved by 1e10 a_1',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-5,tdev)

	end subroutine test_hbn

	subroutine test_rocksalt()

		! model rocksalt, primitive fcc cell: Fm-3m (225), 48 operations, the Cartesian rotations the signed permutation
		! matrices and t = 0 (the cation at the origin has the full site symmetry)

		real(kind=8) :: lat(3,3),x(3,2),t(3,maxop),r(3,3),rr(3,3,48)
		integer :: types(2),w(3,3,maxop),nop,number,i,j,nbad,nrow
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		lat(1,:) = (/ 0.0d0,2.5d0,2.5d0 /)
		lat(2,:) = (/ 2.5d0,0.0d0,2.5d0 /)
		lat(3,:) = (/ 2.5d0,2.5d0,0.0d0 /)
		! Ca (type 2) at the origin, the anion An (type 1) at the Cartesian (a/2,0,0) = fractional (-1/2,1/2,1/2)
		x(:,1) = (/ 0.0d0,0.0d0,0.0d0 /)
		x(:,2) = (/ -0.5d0,0.5d0,0.5d0 /)
		types = (/ 2,1 /)
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'rocksalt: ok ('//trim(msg)//')')
		call check(number == 225,'rocksalt: number 225')
		call check(symbol == 'Fm-3m','rocksalt: symbol Fm-3m')
		call check(nop == 48,'rocksalt: 48 operations')
		if (.not. ok .or. nop /= 48) return
		call check_ops('rocksalt',lat,2,x,types,1.0d-5,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
		nbad = 0
		do i=1,nop
			call cart_rot(lat,w(:,:,i),r)
			rr(:,:,i) = anint(r)
			if (maxval(abs(r-rr(:,:,i))) > 1.0d-12) nbad = nbad+1
			do j=1,3
				nrow = count(abs(rr(j,:,i)) > 0.5d0)
				if (nrow /= 1) nbad = nbad+1
			end do
			if (dist1(t(:,i)) > 1.0d-9) nbad = nbad+1
			do j=1,i-1
				if (all(abs(rr(:,:,i)-rr(:,:,j)) < 0.5d0)) nbad = nbad+1
			end do
		end do
		call check(nbad == 0,'rocksalt: the 48 distinct signed permutation matrices, t = 0')
		write(*,'(A,I0,1X,A,A,I0,A)') 'rocksalt: ',number,trim(symbol),', ',nop,' operations = the signed permutations'

	end subroutine test_rocksalt

	subroutine test_siesta_hbn()

		! the SIESTA h-BN model: B slightly off the origin, at the fractional coordinate -1.25e-5

		real(kind=8) :: lat(3,3),r(3,2),x(3,2),x2(3,2),t(3,maxop),t2(3,maxop),texp(3,12),tdev
		integer :: types(2),w(3,3,maxop),w2(3,3,maxop),wexp(3,3,12),nop,nop2,number,number2,i,e,nin
		character(len=16) :: symbol,symbol2
		character(len=200) :: msg
		logical :: ok,ok2

		lat = 0.0d0
		lat(1,:) = (/ 2.52118707d0,0.0d0,0.0d0 /)
		lat(2,:) = (/ -1.26059353d0,2.18341208d0,0.0d0 /)
		lat(3,:) = (/ 0.0d0,0.0d0,20.0d0 /)
		r(:,1) = (/ -4.725838979648d-5,2.734286838834d-5,10.0d0 /)
		r(:,2) = (/ 4.713359103966d-5,1.455580727429d0,10.0d0 /)
		call to_fractional(lat,2,r,x)
		types = (/ 1,2 /)
		call check(x(1,1) < 0.0d0 .and. x(1,1) > -2.0d-5,'siesta-hbn: B at a small negative fractional coordinate')
		call hbn_expected(wexp,texp)

		call ssg_operations(lat,2,x,types,1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'siesta-hbn 1e-3: ok ('//trim(msg)//')')
		call check(number == 187 .and. symbol == 'P-6m2','siesta-hbn 1e-3: P-6m2 (187)')
		call check(nop == 12,'siesta-hbn 1e-3: 12 operations')
		if (.not. ok) return
		call check_ops('siesta-hbn 1e-3',lat,2,x,types,1.0d-3,1.0d-4,nop,w(:,:,1:nop),t(:,1:nop))
		call compare_ops('siesta-hbn 1e-3',nop,w(:,:,1:nop),t(:,1:nop),12,wexp,texp,1.0d-4,tdev)
		write(*,'(A,ES9.2,A,F12.9)') 'siesta-hbn 1e-3: P-6m2, 12 operations; largest |t - t_hbn| modulo 1 ',tdev, &
			'; t_1 of operation 2 (-6) ',t(1,2)

		! the same operations whatever the range of the coordinates: B wrapped into [0,1), atoms moved by lattice vectors
		x2 = x
		x2(1,1) = x(1,1)+1.0d0
		call ssg_operations(lat,2,x2,types,1.0d-3,maxop,nop2,w2,t2,number2,symbol2,ok2,msg)
		call check(ok2 .and. nop2 == nop .and. number2 == number .and. symbol2 == symbol, &
			'siesta-hbn, B wrapped: the same group')
		if (ok2 .and. nop2 == nop) call check(all(w2(:,:,1:nop) == w(:,:,1:nop)) .and. &
			maxval(abs(t2(:,1:nop)-t(:,1:nop))) < 1.0d-12,'siesta-hbn, B wrapped: the same operations')
		x2(:,1) = x(:,1)+(/ 3.0d0,-2.0d0,1.0d0 /)
		x2(:,2) = x(:,2)+(/ -1.0d0,0.0d0,-5.0d0 /)
		call ssg_operations(lat,2,x2,types,1.0d-3,maxop,nop2,w2,t2,number2,symbol2,ok2,msg)
		call check(ok2 .and. nop2 == nop .and. number2 == number,'siesta-hbn, atoms moved by lattice vectors: the same group')
		if (ok2 .and. nop2 == nop) call check(all(w2(:,:,1:nop) == w(:,:,1:nop)) .and. &
			maxval(abs(t2(:,1:nop)-t(:,1:nop))) < 1.0d-12,'siesta-hbn, atoms moved by lattice vectors: the same operations')
		if (ok2) call check_ops('siesta-hbn moved',lat,2,x2,types,1.0d-3,1.0d-4,nop2,w2(:,:,1:nop2),t2(:,1:nop2))

		! below the distortion of the model: Amm2, a subgroup of 4 of the 12 operations
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'siesta-hbn 1e-5: ok ('//trim(msg)//')')
		call check(number == 38 .and. symbol == 'Amm2','siesta-hbn 1e-5: Amm2 (38)')
		call check(nop == 4,'siesta-hbn 1e-5: 4 operations')
		if (.not. ok) return
		call check_ops('siesta-hbn 1e-5',lat,2,x,types,1.0d-5,1.0d-4,nop,w(:,:,1:nop),t(:,1:nop))
		nin = 0
		do i=1,nop
			do e=1,12
				if (all(w(:,:,i) == wexp(:,:,e)) .and. dist1(t(:,i)) < 1.0d-4) then
					nin = nin+1
					exit
				end if
			end do
		end do
		call check(nin == nop,'siesta-hbn 1e-5: the operations are among those of hbn')
		write(*,'(A,I0,1X,A,A,I0,A)') 'siesta-hbn 1e-5: ',number,trim(symbol),', ',nop,' operations, a subgroup'

	end subroutine test_siesta_hbn

	subroutine test_graphene_2x1()

		! a 2 x 1 graphene supercell (model graphene-2x1): 16 operations of P6/mmm, two of them pure translations

		real(kind=8) :: lat(3,3),x(3,4),t(3,maxop)
		integer :: types(4),w(3,3,maxop),nop,number,i,npure,nhalf
		integer,parameter :: one(3,3) = reshape((/ 1,0,0, 0,1,0, 0,0,1 /),(/ 3,3 /))
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		call hexagonal(2.46d0,20.0d0,lat)
		lat(1,:) = 2.0d0*lat(1,:)
		x(:,1) = (/ 1.0d0/6.0d0,2.0d0/3.0d0,0.5d0 /)
		x(:,2) = (/ 1.0d0/3.0d0,1.0d0/3.0d0,0.5d0 /)
		x(:,3) = (/ 2.0d0/3.0d0,2.0d0/3.0d0,0.5d0 /)
		x(:,4) = (/ 5.0d0/6.0d0,1.0d0/3.0d0,0.5d0 /)
		types = 1
		call ssg_operations(lat,4,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'graphene-2x1: ok ('//trim(msg)//')')
		call check(number == 191 .and. symbol == 'P6/mmm','graphene-2x1: P6/mmm (191)')
		call check(nop == 16,'graphene-2x1: 16 operations')
		if (.not. ok) return
		call check_ops('graphene-2x1',lat,4,x,types,1.0d-5,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
		npure = 0
		nhalf = 0
		do i=1,nop
			if (all(w(:,:,i) == one)) then
				npure = npure+1
				if (dist1(t(:,i)-(/ 0.5d0,0.0d0,0.0d0 /)) < 1.0d-9) nhalf = nhalf+1
			end if
		end do
		call check(npure == 2 .and. nhalf == 1,'graphene-2x1: W = 1 twice, t = 0 and (1/2,0,0)')
		write(*,'(A,I0,1X,A,A,I0,A)') 'graphene-2x1: ',number,trim(symbol),', ',nop,' operations, one pure translation'

	end subroutine test_graphene_2x1

	subroutine test_p1()

		! a triclinic cell with three different atoms: P1

		real(kind=8) :: lat(3,3),x(3,3),t(3,maxop)
		integer :: types(3),w(3,3,maxop),nop,number
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		lat(1,:) = (/ 3.1d0,0.2d0,0.1d0 /)
		lat(2,:) = (/ 0.4d0,3.7d0,0.3d0 /)
		lat(3,:) = (/ 0.2d0,0.5d0,4.3d0 /)
		x(:,1) = (/ 0.1d0,0.2d0,0.3d0 /)
		x(:,2) = (/ 0.45d0,0.61d0,0.27d0 /)
		x(:,3) = (/ 0.83d0,0.12d0,0.66d0 /)
		types = (/ 1,2,3 /)
		call ssg_operations(lat,3,x,types,1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(ok,'p1: ok ('//trim(msg)//')')
		call check(number == 1 .and. symbol == 'P1' .and. nop == 1,'p1: P1 (1), the identity only')
		if (ok) call check_ops('p1',lat,3,x,types,1.0d-3,1.0d-9,nop,w(:,:,1:nop),t(:,1:nop))
		write(*,'(A,I0,1X,A,A,I0,A)') 'p1: ',number,trim(symbol),', ',nop,' operation'

	end subroutine test_p1

	subroutine test_short_buffer()

		! more operations than maxop: ok = .false., nop the number found, number and symbol set, w and t zero

		real(kind=8) :: lat(3,3),x(3,2),t(3,5),t0(3,1),t12(3,12)
		integer :: types(2),w(3,3,5),w0(3,3,1),w12(3,3,12),nop,number
		character(len=16) :: symbol
		character(len=200) :: msg
		character(len=3) :: sym3
		character(len=10) :: msg10
		logical :: ok

		call hbn_cell(lat,x,types)
		call ssg_operations(lat,2,x,types,1.0d-5,5,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok,'short buffer: ok = .false.')
		call check(nop == 12,'short buffer: nop = 12, the number found')
		call check(number == 187 .and. symbol == 'P-6m2','short buffer: number and symbol set')
		call check(all(w == 0) .and. maxval(abs(t)) < tiny(1.0d0),'short buffer: w and t zero')
		call check(index(msg,'maxop = 5') > 0,'short buffer: the message names maxop ('//trim(msg)//')')
		write(*,'(A)') 'short buffer: '//trim(msg)
		call ssg_operations(lat,2,x,types,1.0d-5,0,nop,w0,t0,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 12,'maxop = 0: ok = .false. and the count 12')

		! the edge: maxop = nop is enough, nop - 1 is not
		call ssg_operations(lat,2,x,types,1.0d-5,12,nop,w12,t12,number,symbol,ok,msg)
		call check(ok .and. nop == 12 .and. len_trim(msg) == 0 .and. all(w12(:,:,1) == reshape((/ 1,0,0, 0,1,0, 0,0,1 /), &
			(/ 3,3 /))),'maxop = 12 = nop: ok, 12 operations, the identity first')
		call ssg_operations(lat,2,x,types,1.0d-5,11,nop,w12(:,:,1:11),t12(:,1:11),number,symbol,ok,msg)
		call check(.not. ok .and. nop == 12 .and. index(msg,'maxop = 11') > 0,'maxop = 11: ok = .false. and the count 12')

		! symbol and message longer than the arguments: cut, not overrun
		call ssg_operations(lat,2,x,types,1.0d-5,5,nop,w,t,number,sym3,ok,msg10)
		call check(.not. ok .and. nop == 12 .and. sym3 == 'P-6' .and. msg10 == 'spglib fin', &
			'short symbol and message: cut to their length ('//sym3//', '//msg10//')')

	end subroutine test_short_buffer

	subroutine test_bad_input()

		! wrong input: ok = .false., nop = 0 and a message

		real(kind=8) :: lat(3,3),bad(3,3),x(3,3),x3(3,3),t(3,maxop),nan
		integer :: types(3),w(3,3,maxop),nop,number
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		call hbn_cell(lat,x(:,1:2),types(1:2))
		nan = ieee_value(1.0d0,ieee_quiet_nan)

		call ssg_operations(lat,2,x(:,1:2),types(1:2),0.0d0,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == 'symprec must be positive and finite','symprec = 0: '//trim(msg))
		call ssg_operations(lat,2,x(:,1:2),types(1:2),-1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == 'symprec must be positive and finite','symprec < 0: '//trim(msg))
		call ssg_operations(lat,2,x(:,1:2),types(1:2),nan,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == 'symprec must be positive and finite','symprec NaN: '//trim(msg))
		call ssg_operations(lat,0,x(:,1:0),types(1:0),1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == 'no atoms (natom < 1)','no atoms: '//trim(msg))

		bad = lat
		bad(3,:) = lat(1,:)+lat(2,:)
		call ssg_operations(bad,2,x(:,1:2),types(1:2),1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. index(msg,'linearly dependent') > 0,'dependent lattice: '//trim(msg))

		x3(:,1:2) = x(:,1:2)
		x3(:,3) = (/ 0.1d0,nan,0.2d0 /)
		types(3) = 3
		call ssg_operations(lat,3,x3,types,1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == 'atom 3 has a fractional coordinate that is not finite', &
			'NaN coordinate: '//trim(msg))

		! a third atom of type 1 on top of the first one: spglib refuses the cell
		x3(:,3) = x(:,1)+(/ 1.0d-6,0.0d0,0.0d0 /)
		types(3) = 1
		call ssg_operations(lat,3,x3,types,1.0d-3,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. number == 0 .and. index(msg,'spglib') > 0,'overlapping atoms: '//trim(msg))
		write(*,'(A)') 'overlapping atoms: '//trim(msg)

	end subroutine test_bad_input

	subroutine test_stub()

		! without -DSPGLIB: the same answer for any input

		real(kind=8) :: lat(3,3),x(3,2),t(3,maxop)
		integer :: types(2),w(3,3,maxop),nop,number
		character(len=16) :: symbol
		character(len=200) :: msg
		logical :: ok

		call hbn_cell(lat,x,types)
		call ssg_operations(lat,2,x,types,1.0d-5,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok,'stub: ok = .false.')
		call check(nop == 0 .and. number == 0 .and. symbol == '','stub: nop = 0, number = 0, symbol empty')
		call check(all(w == 0) .and. maxval(abs(t)) < tiny(1.0d0),'stub: w and t zero')
		call check(msg == stub_msg,'stub: the message ('//trim(msg)//')')
		write(*,'(A)') 'stub: '//trim(msg)
		call ssg_operations(lat,0,x(:,1:0),types(1:0),-1.0d0,maxop,nop,w,t,number,symbol,ok,msg)
		call check(.not. ok .and. nop == 0 .and. msg == stub_msg,'stub, wrong input: the stub message')

	end subroutine test_stub

	subroutine run_case_file(fname)

		! the cases of a case file (format in the header)

		character(len=*),intent(in) :: fname

		character(len=512) :: line
		character(len=64) :: key,coord,symbol
		character(len=128) :: name
		real(kind=8) :: lat(3,3),symprec,tol
		real(kind=8),allocatable :: pos(:,:),xfrac(:,:),texp(:,:)
		integer,allocatable :: types(:),wexp(:,:,:)
		integer :: u,ios,natom,nexp,number,a,e,i,j,ncase
		logical :: complete

		name = ''
		open(newunit=u,file=fname,status='old',action='read',iostat=ios)
		call check(ios == 0,'case file '//fname//' opens')
		if (ios /= 0) return
		ncase = 0
		complete = .true.
		do
			read(u,'(A)',iostat=ios) line
			if (ios /= 0) exit
			line = adjustl(line)
			if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
			if (line(1:5) /= 'case ') then
				call check(.false.,'case file: "case NAME" expected, found: '//trim(line))
				exit
			end if
			complete = .false.
			name = adjustl(line(6:))
			key = ''
			read(u,*,iostat=ios) key,symprec,tol
			if (ios /= 0 .or. key /= 'symprec') exit
			read(u,*,iostat=ios) lat(1,:)
			if (ios == 0) read(u,*,iostat=ios) lat(2,:)
			if (ios == 0) read(u,*,iostat=ios) lat(3,:)
			if (ios == 0) read(u,*,iostat=ios) key,natom,coord
			if (ios /= 0 .or. key /= 'atoms' .or. natom < 1) exit
			if (coord /= 'cartesian' .and. coord /= 'fractional') exit
			allocate(types(natom),pos(3,natom),xfrac(3,natom))
			do a=1,natom
				if (ios == 0) read(u,*,iostat=ios) types(a),pos(:,a)
			end do
			nexp = -1
			if (ios == 0) read(u,*,iostat=ios) key,number,symbol,nexp
			if (ios /= 0 .or. key /= 'expect' .or. nexp < 0) exit
			allocate(wexp(3,3,nexp),texp(3,nexp))
			do e=1,nexp
				if (ios == 0) read(u,*,iostat=ios) ((wexp(i,j,e),j=1,3),i=1,3),texp(:,e)
			end do
			if (ios /= 0) exit
			if (coord == 'cartesian') then
				call to_fractional(lat,natom,pos,xfrac)
			else
				xfrac = pos
			end if
			call run_case(trim(name),lat,natom,xfrac,types,symprec,tol,number,trim(symbol),nexp,wexp,texp)
			ncase = ncase+1
			complete = .true.
			deallocate(types,pos,xfrac,wexp,texp)
		end do
		call check(ios < 0 .and. complete,'case file: complete cases to the end of the file (last case: '//trim(name)//')')
		close(u)
		call check(ncase > 0,'case file: at least one case')
		write(*,'(A,I0,A)') 'case file: ',ncase,' cases'

	end subroutine run_case_file

	subroutine run_case(name,lat,natom,xfrac,types,symprec,tol,number,symbol,nexp,wexp,texp)

		! one case: spglib against the expected space group and operations

		character(len=*),intent(in) :: name,symbol
		real(kind=8),intent(in) :: lat(3,3),symprec,tol
		integer,intent(in) :: natom,nexp,number
		real(kind=8),intent(in) :: xfrac(3,natom),texp(3,nexp)
		integer,intent(in) :: types(natom),wexp(3,3,nexp)

		real(kind=8) :: t(3,maxop),tdev
		integer :: w(3,3,maxop),nop,num
		character(len=16) :: sym
		character(len=200) :: msg
		logical :: ok

		call ssg_operations(lat,natom,xfrac,types,symprec,maxop,nop,w,t,num,sym,ok,msg)
		if (.not. ssg_available()) then
			call check(.not. ok .and. nop == 0 .and. msg == stub_msg,name//': the stub answer')
			return
		end if
		call check(ok,name//': ok ('//trim(msg)//')')
		if (.not. ok) return
		call check(num == number,name//': the space-group number')
		call check(sym == symbol,name//': the symbol '//symbol//' ('//trim(sym)//')')
		call check_ops(name,lat,natom,xfrac,types,symprec,tol,nop,w(:,:,1:nop),t(:,1:nop))
		call compare_ops(name,nop,w(:,:,1:nop),t(:,1:nop),nexp,wexp,texp,tol,tdev)
		write(*,'(A,I0,1X,A,A,I0,A,ES9.2)') 'case '//name//': ',num,trim(sym),', ',nop, &
			' operations; largest |t - t_expected| modulo 1 ',tdev

	end subroutine run_case

end program test_sym_spglib
