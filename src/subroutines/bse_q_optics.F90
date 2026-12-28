module bse_q_optics

	implicit none
	private

	type,public :: rmn_data
		integer :: num_wann=0
		integer :: nrpts=0
		integer,allocatable :: rvec(:,:)
		complex,allocatable :: rmn(:,:,:,:)
	end type rmn_data

	public :: rmn_read
	public :: rmn_destroy
	public :: rmn_bloch
	public :: rmn_centers
	public :: rmn_center_setup
	public :: rmn_check_centres
	public :: rmn_r0_block
	public :: center_phase_build
	public :: center_phase_direct_vertices
	public :: center_phase_gradient_correction
	public :: rmn_apply_q0_optical_correction
	public :: rmn_dfts_dipoles

contains

subroutine rmn_destroy(data)

	type(rmn_data),intent(inout) :: data

	if (allocated(data%rvec)) deallocate(data%rvec)
	if (allocated(data%rmn)) deallocate(data%rmn)
	data%num_wann=0
	data%nrpts=0

end subroutine rmn_destroy


subroutine rmn_read(filename,data,ok,message)

	! Read Wannier90 seedname_r.dat. The file stores
	! r_mn(R)=<m,0|r|n,R>, with the x, y, and z complex components on each row.
	! We intentionally retain the complete Wigner-Seitz table exactly as written:
	! unlike seedname_hr.dat, seedname_r.dat has no degeneracy block to divide by.
	! W90's use_ws_distance representation needs seedname_wsvec.dat-dependent
	! corrections. Those are deliberately not approximated by this first path.

	character(len=*),intent(in) :: filename
	type(rmn_data),intent(inout) :: data
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: unit,ios,ir,m,n,mfile,nfile
	integer :: rfile(3)
	logical,allocatable :: seen(:,:)
	logical :: wsvec_exists
	character(len=256) :: header
	character(len=512) :: wsvecfile
	real :: xre,xim,yre,yim,zre,zim

	ok=.false.
	message=''
	call rmn_destroy(data)

	wsvec_exists=.false.
	if (len_trim(filename) > 6 .and. filename(len_trim(filename)-5:len_trim(filename)) == '_r.dat') then
		wsvecfile=filename(:len_trim(filename)-6)//'_wsvec.dat'
		inquire(file=trim(wsvecfile),exist=wsvec_exists)
	end if
	if (wsvec_exists) then
		message='Wannier90 use_ws_distance data require wsvec support, which is not implemented'
		return
	end if

	open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
	if (ios /= 0) then
		message='Unable to open Wannier90 r-matrix file: '//trim(filename)
		return
	end if

	read(unit,'(A)',iostat=ios) header
	if (ios == 0) read(unit,*,iostat=ios) data%num_wann
	if (ios == 0) read(unit,*,iostat=ios) data%nrpts
	if (ios /= 0 .or. data%num_wann <= 0 .or. data%nrpts <= 0) then
		message='Invalid Wannier90 r-matrix header'
		close(unit)
		call rmn_destroy(data)
		return
	end if

	allocate(data%rvec(3,data%nrpts),data%rmn(3,data%num_wann,data%num_wann,data%nrpts), &
		seen(data%num_wann,data%num_wann),stat=ios)
	if (ios /= 0) then
		message='Unable to allocate Wannier90 r-matrix table'
		close(unit)
		call rmn_destroy(data)
		return
	end if
	data%rmn=cmplx(0.0,0.0)

	do ir=1,data%nrpts
		seen=.false.
		do m=1,data%num_wann
			do n=1,data%num_wann
				read(unit,*,iostat=ios) rfile(1),rfile(2),rfile(3),mfile,nfile, &
					xre,xim,yre,yim,zre,zim
				if (ios /= 0) then
					message='Unexpected or malformed record in Wannier90 r-matrix file'
					close(unit)
					deallocate(seen)
					call rmn_destroy(data)
					return
				end if
				if (mfile < 1 .or. mfile > data%num_wann .or. &
					nfile < 1 .or. nfile > data%num_wann) then
					message='Wannier90 r-matrix record has an out-of-range Wannier index'
					close(unit)
					deallocate(seen)
					call rmn_destroy(data)
					return
				end if
				if (m == 1 .and. n == 1) then
					data%rvec(:,ir)=rfile
				else if (any(data%rvec(:,ir) /= rfile)) then
					message='Wannier90 r-matrix records are not grouped by lattice vector'
					close(unit)
					deallocate(seen)
					call rmn_destroy(data)
					return
				end if
				if (seen(mfile,nfile)) then
					message='Duplicate Wannier-index pair in a Wannier90 r-matrix block'
					close(unit)
					deallocate(seen)
					call rmn_destroy(data)
					return
				end if
				seen(mfile,nfile)=.true.
				data%rmn(1,mfile,nfile,ir)=cmplx(xre,xim)
				data%rmn(2,mfile,nfile,ir)=cmplx(yre,yim)
				data%rmn(3,mfile,nfile,ir)=cmplx(zre,zim)
			end do
		end do
		if (.not. all(seen)) then
			message='Incomplete Wannier-index block in Wannier90 r-matrix file'
			close(unit)
			deallocate(seen)
			call rmn_destroy(data)
			return
		end if
	end do

	close(unit)
	deallocate(seen)
	ok=.true.
	message=''

end subroutine rmn_read


subroutine rmn_centers(data,centers,ok,message)

	! Extract the Wannier centres t_m=<0,m|r|0,m> from the R=0 block of
	! seedname_r.dat.  The full r-matrix remains available for the optical
	! position correction; this routine only provides its diagonal centres to
	! the G=0 Coulomb embedding.

	type(rmn_data),intent(in) :: data
	real,dimension(:,:),intent(out) :: centers
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: ir,irzero,m
	real,parameter :: imaginary_tolerance=1.0e-5

	ok=.false.
	message=''
	centers=0.0

	if (.not. allocated(data%rvec) .or. .not. allocated(data%rmn) .or. &
		data%num_wann <= 0 .or. data%nrpts <= 0) then
		message='Wannier90 r-matrix table has not been initialized'
		return
	end if
	if (size(centers,1) /= 3 .or. size(centers,2) /= data%num_wann) then
		message='Incompatible output dimensions for Wannier centres'
		return
	end if

	irzero=0
	do ir=1,data%nrpts
		if (all(data%rvec(:,ir) == 0)) then
			if (irzero /= 0) then
				message='Wannier90 r-matrix table contains duplicate R=0 blocks'
				return
			end if
			irzero=ir
		end if
	end do
	if (irzero == 0) then
		message='Wannier90 r-matrix table has no R=0 block for Wannier centres'
		return
	end if

	do m=1,data%num_wann
		if (maxval(abs(aimag(data%rmn(:,m,m,irzero)))) > imaginary_tolerance) then
			message='Wannier90 R=0 diagonal position matrix is not real within tolerance'
			return
		end if
		centers(:,m)=real(data%rmn(:,m,m,irzero))
	end do

	ok=.true.

end subroutine rmn_centers


subroutine rmn_center_setup(filename,dft,w90basis,data,ok,message,centers)

	! Read the position matrix of BSE_CENTER_FILE (the seedname_r.dat layout)
	! for a BSE solver, with the checks of bsesolver: the Hamiltonian's basis
	! size, and with centers present (the Wannier-centre phases of the kernel)
	! the orthonormal Wannier representation (DFT=W), whose centres are
	! extracted. For DFT=S (no centers) the file is the position matrix of the
	! basis, siesta2wtb.py --rmatrix, and the centres are those of basis_set-*.

	character(len=*),intent(in) :: filename
	character(len=1),intent(in) :: dft
	integer,intent(in) :: w90basis
	type(rmn_data),intent(inout) :: data
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message
	real,dimension(:,:),intent(out),optional :: centers

	ok=.false.
	message=''
	if (present(centers)) centers=0.0
	if (dft == 'S' .and. present(centers)) then
		message='The Wannier centres of BSE_CENTER_FILE need the orthonormal Wannier '// &
			'representation (DFT=W); DFT=S takes its orbital centres from basis_set-*'
		return
	end if
	call rmn_read(filename,data,ok,message)
	if (.not. ok) return
	if (data%num_wann /= w90basis) then
		ok=.false.
		write(message,'(A,I0,A,I0)') 'Incompatible Wannier position and Hamiltonian bases: ', &
			data%num_wann,' and ',w90basis
		return
	end if
	if (present(centers)) call rmn_centers(data,centers,ok,message)

end subroutine rmn_center_setup

subroutine rmn_check_centres(filename,rlat,sysdim,logunit)

	! Warning (screen and log) when the Wannier centres of seedname_r.dat span more than half of the cell along a
	! non-periodic direction. Wannier90 takes a position from the phase of the overlaps, so a layer or wire that
	! crosses the cell boundary (+-c/2) gets meaningless coordinates there. A file that cannot be read is left to
	! the calculation that needs it, which stops with its own message.

	character(len=*),intent(in) :: filename,sysdim
	real,dimension(3,3),intent(in) :: rlat
	integer,intent(in) :: logunit

	type(rmn_data) :: data
	real,allocatable :: centres(:,:)
	logical :: ok
	character(len=256) :: message
	character(len=200) :: line
	integer :: d,dfirst,i,u(2)
	real :: span,cell

	select case (trim(sysdim))
	case ('2D')
		dfirst = 3
	case ('1D')
		dfirst = 2
	case default
		return
	end select

	call rmn_read(filename,data,ok,message)
	if (.not. ok) return
	allocate(centres(3,data%num_wann))
	call rmn_centers(data,centres,ok,message)
	if (ok) then
		u = (/6,logunit/)
		do d=dfirst,3
			span = maxval(centres(d,:)) - minval(centres(d,:))
			cell = norm2(rlat(d,:))
			if (span <= 0.5*cell) cycle
			write(line,'(3A,F0.1,4A,F0.1,A)') 'WARNING: BSE_CENTER_FILE: the Wannier ',&
				'centres span',' ',span,' Angstrom along ','xyz'(d:d),', more than half',' of the cell (',cell,' Angstrom).'
			do i=1,2
				write(u(i),'(A)') ' '//trim(line)
				write(u(i),'(A)') ' The system probably crosses the cell boundary and these positions are wrong'
				write(u(i),'(A)') ' (Berry curvature, polarisation along this direction and the BSE kernel).'
				write(u(i),'(A)') ' Move it away from the boundary, to the centre at 0, and run Wannier90 again.'
			end do
		end do
	end if
	call rmn_destroy(data)

end subroutine rmn_check_centres


subroutine center_phase_build(centers,kpoints,phases,ok,message)

	! P_m(k)=exp(+i k.t_m), using the same positive Fourier convention as
	! hamiltonian() and rmn_bloch().  Precomputing this table avoids evaluating
	! exponentials inside every BSE Hamiltonian matrix element.

	real,dimension(:,:),intent(in) :: centers,kpoints
	complex,dimension(:,:),intent(out) :: phases
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: ik,m
	real :: angle

	ok=.false.
	message=''
	phases=cmplx(1.0,0.0)

	if (size(centers,1) /= 3 .or. size(kpoints,2) /= 3 .or. &
		size(phases,1) /= size(centers,2) .or. size(phases,2) /= size(kpoints,1)) then
		message='Incompatible dimensions for Wannier-centre phase table'
		return
	end if

	do ik=1,size(kpoints,1)
		do m=1,size(centers,2)
			angle=dot_product(kpoints(ik,:),centers(:,m))
			phases(m,ik)=cmplx(cos(angle),sin(angle))
		end do
	end do

	ok=.true.

end subroutine center_phase_build


subroutine center_phase_direct_vertices(c1,c2,v1,v2,phase1,phase2,vc,vv)

	! For q=k1-k2, construct the two vertices whose product gives
	!
	!   sum_ij c1_i^* c2_i v1_j^* v2_j
	!          exp(+i q.t_i) exp(-i q.t_j).
	!
	! This is the G=0 centre-resolved direct kernel.  The screened Coulomb
	! scalar, normalization, and sign remain in the existing Coulomb routines.

	complex,dimension(:),intent(in) :: c1,c2,v1,v2,phase1,phase2
	complex,intent(out) :: vc,vv

	integer :: m
	complex :: relative_phase

	vc=cmplx(0.0,0.0)
	vv=cmplx(0.0,0.0)
	do m=1,size(c1)
		relative_phase=phase1(m)*conjg(phase2(m))
		vc=vc+conjg(c1(m))*c2(m)*relative_phase
		vv=vv+conjg(v2(m))*v1(m)*conjg(relative_phase)   ! hole: <v2|v1>
	end do

end subroutine center_phase_direct_vertices


subroutine rmn_bloch(data,kpoint,rlat,connection,ok,message)

	! Evaluate the finite Fourier representation at one Cartesian k point:
	! A^W_alpha(k)=sum_R exp(+i k.R) <0,m|r_alpha|R,n>.
	! This is an exact reconstruction of the supplied finite Wannier90 table,
	! not a fitted or truncated interpolation. The positive phase is the same
	! convention used for H(k) by hamiltonian() in this code.

	type(rmn_data),intent(in) :: data
	real,dimension(3),intent(in) :: kpoint
	real,dimension(3,3),intent(in) :: rlat
	complex,dimension(:,:,:),intent(out) :: connection
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: ir
	real,dimension(3) :: rcart
	real :: phase
	complex :: factor

	ok=.false.
	message=''
	connection=cmplx(0.0,0.0)

	if (.not. allocated(data%rvec) .or. .not. allocated(data%rmn) .or. &
		data%num_wann <= 0 .or. data%nrpts <= 0) then
		message='Wannier90 r-matrix table has not been initialized'
		return
	end if
	if (size(connection,1) /= 3 .or. size(connection,2) /= data%num_wann .or. &
		size(connection,3) /= data%num_wann) then
		message='Incompatible output dimensions for the Wannier connection matrix'
		return
	end if

	do ir=1,data%nrpts
		rcart=real(data%rvec(1,ir))*rlat(1,:)+real(data%rvec(2,ir))*rlat(2,:) + &
			real(data%rvec(3,ir))*rlat(3,:)
		phase=dot_product(kpoint,rcart)
		factor=cmplx(cos(phase),sin(phase))
		connection=connection+factor*data%rmn(:,:,:,ir)
	end do

	ok=.true.

end subroutine rmn_bloch


subroutine rmn_apply_q0_optical_correction(data,kpoint,rlat,ev,vv,ec,vc,sme,hrx,hry,hrz,ok,message)

	! Add the <0|r|R> contribution to one vertical (Q=0) optical matrix element.
	! The legacy optical path returns <c|dH/dk|v>/(Ec-Ev+i*sme). In the
	! Wannier gauge the corresponding velocity numerator is
	!
	!   <c| dH/dk - i [A,H] |v> = <c|dH/dk|v> + i (Ec-Ev) <c|A|v>,
	!
	! where A(k) is reconstructed by rmn_bloch. We apply the added numerator
	! with the same finite-sme convention as the existing path. At sme=0 this
	! is simply +i<c|A|v>, so no new approximation is introduced.

	type(rmn_data),intent(in) :: data
	real,dimension(3),intent(in) :: kpoint
	real,dimension(3,3),intent(in) :: rlat
	real,intent(in) :: ev,ec,sme
	complex,dimension(:),intent(in) :: vv,vc
	complex,intent(inout) :: hrx,hry,hrz
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	complex :: connection(3,data%num_wann,data%num_wann)
	complex :: acv(3),factor
	integer :: alpha,m,n

	ok=.false.
	message=''
	if (size(vv) /= data%num_wann .or. size(vc) /= data%num_wann) then
		message='Incompatible eigenvector dimensions for the Wannier connection matrix'
		return
	end if

	call rmn_bloch(data,kpoint,rlat,connection,ok,message)
	if (.not. ok) return

	acv=cmplx(0.0,0.0)
	do alpha=1,3
		do m=1,data%num_wann
			do n=1,data%num_wann
				acv(alpha)=acv(alpha)+conjg(vc(m))*connection(alpha,m,n)*vv(n)
			end do
		end do
	end do

	factor=cmplx(0.0,ec-ev)/cmplx(ec-ev,sme)
	hrx=hrx+factor*acv(1)
	hry=hry+factor*acv(2)
	hrz=hrz+factor*acv(3)

	! factor is i*(Ec-Ev)/(Ec-Ev+i*sme), matching the legacy convention.
	ok=.true.

end subroutine rmn_apply_q0_optical_correction

subroutine rmn_dfts_dipoles(data,w90basis,nvec,rvec,rlat,ovp,tau,dmat,ok,message)
	! Dipoles between the orbitals of the non-orthogonal DFT=S basis,
	!
	!   D_ab(R) = <a,0| r - (t_a+t_b+R)/2 |b,R> = r_ab(R) - (t_a+t_b+R)/2 S_ab(R),
	!
	! on the lattice vectors rvec of tb-*.dat, from the position matrix
	! r_ab(R) = <a,0|r|b,R> of the basis (siesta2wtb.py --rmatrix, read by
	! rmn_read), with the overlap ovp and the orbital centres t (tau) of
	! orbital_centres. optdip_s adds them to the optical vertex of optsp_s. A
	! lattice vector absent from the file must carry no overlap.
	type(rmn_data),intent(in) :: data
	integer,intent(in) :: w90basis,nvec
	real,dimension(nvec,3),intent(in) :: rvec
	real,dimension(3,3),intent(in) :: rlat
	real,dimension(nvec,w90basis,w90basis),intent(in) :: ovp
	real,dimension(w90basis,3),intent(in) :: tau
	real,dimension(nvec,w90basis,w90basis,3),intent(out) :: dmat
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message
	integer :: ir,jr,found,a,b
	real :: rcart(3)
	ok=.false.
	message=''
	dmat=0.0
	if (data%num_wann /= w90basis) then
		write(message,'(A,I0,A,I0)') 'Incompatible DFT=S position matrix and Hamiltonian bases: ', &
			data%num_wann,' and ',w90basis
		return
	end if
	do ir=1,nvec
		found=0
		do jr=1,data%nrpts
			rcart=matmul(real(data%rvec(:,jr)),rlat)
			if (all(abs(rcart-rvec(ir,:)) < 1.0e-4)) then
				found=jr
				exit
			end if
		end do
		if (found == 0) then
			if (any(ovp(ir,:,:) /= 0.0)) then
				write(message,'(A,3F10.5)') 'The DFT=S position matrix lacks the lattice vector',rvec(ir,:)
				return
			end if
			cycle
		end if
		do b=1,w90basis
			do a=1,w90basis
				dmat(ir,a,b,:)=real(data%rmn(:,a,b,found))-0.5*(tau(a,:)+tau(b,:)+rvec(ir,:))*ovp(ir,a,b)
			end do
		end do
	end do
	ok=.true.
end subroutine rmn_dfts_dipoles


subroutine rmn_r0_block(data,r0,ok,message)

	! Extract the full R=0 block of the r-matrix as a (3,num_wann,num_wann)
	! complex array.  The diagonal elements equal the Wannier centres; off-diagonal
	! elements are the position matrix elements between distinct Wannier functions.
	! Used by center_phase_gradient_correction to compute the first-order kernel.

	type(rmn_data),intent(in) :: data
	complex,dimension(:,:,:),intent(out) :: r0
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: ir,irzero

	ok=.false.
	message=''
	r0=cmplx(0.0,0.0)

	if (.not. allocated(data%rvec) .or. .not. allocated(data%rmn) .or. &
		data%num_wann <= 0 .or. data%nrpts <= 0) then
		message='Wannier90 r-matrix table has not been initialized'
		return
	end if
	if (size(r0,1) /= 3 .or. size(r0,2) /= data%num_wann .or. &
		size(r0,3) /= data%num_wann) then
		message='Incompatible output dimensions for R=0 r-matrix block'
		return
	end if

	irzero=0
	do ir=1,data%nrpts
		if (all(data%rvec(:,ir) == 0)) then
			if (irzero /= 0) then
				message='Wannier90 r-matrix table contains duplicate R=0 blocks'
				return
			end if
			irzero=ir
		end if
	end do
	if (irzero == 0) then
		message='Wannier90 r-matrix table has no R=0 block'
		return
	end if

	r0=data%rmn(:,:,:,irzero)
	ok=.true.

end subroutine rmn_r0_block


subroutine center_phase_gradient_correction(c1,c2,v1,v2, &
	a_od_p,a_od_m,w90basis,qcart,vc0,vv0,delta_k)

	! First-order gradient correction to the centre-phase direct kernel.
	! Returns delta_k such that the corrected kernel element is V(q)*(vc0*vv0 + delta_k).
	!
	!   delta_k = iq.(A_c*vv0 - vc0*A_v)
	!   (A_c)_a = sum_{m,m'} c1_m* c2_m' A_od_p(a,m,m')
	!   (A_v)_a = sum_{n,n'} v2_n* v1_n' A_od_m(a,n,n')
	!   (the hole overlap is <v2|v1>, as in center_phase_direct_vertices)
	!
	! It is the first order in q of <m,0|exp(iq.r)|n,R>, expanded about the
	! pair midpoint (t_m+t_n+R)/2, as matrizelbse builds the two matrices:
	!
	!   A_od_p(:,m,n) = exp(+iq.(t_m+t_n)/2) [A(kb) - diag(t)]_mn
	!   A_od_m(:,m,n) = exp(-iq.(t_m+t_n)/2) [A(kb) - diag(t)]_mn
	!
	! with A(kb) = sum_R exp(i kb.R) r(R) at the mean kb = (k1+k2)/2 of the two
	! states and t the centres of the zeroth-order phases. The midpoint phase is
	! what keeps the term independent of the coordinate origin (and C3 intact);
	! the diagonal keeps sum_{R/=0} exp(i kb.R) r_mm(R). For a Hermitian r(R) the
	! corrected kernel stays Hermitian.

    integer,intent(in) :: w90basis

	complex,dimension(w90basis),intent(in) :: c1,c2,v1,v2
	complex,dimension(3,w90basis,w90basis),intent(in) :: a_od_p,a_od_m
	real,dimension(3),intent(in) :: qcart
	complex,intent(in) :: vc0,vv0
	complex,intent(out) :: delta_k

	integer :: m,mp,alpha
	complex :: dotc,dotv
	complex,dimension(3) :: ac,av

	ac=cmplx(0.0,0.0)
	av=cmplx(0.0,0.0)

	do m=1,w90basis
		do mp=1,w90basis
			do alpha=1,3
				ac(alpha)=ac(alpha)+conjg(c1(m))*c2(mp)*a_od_p(alpha,m,mp)
				av(alpha)=av(alpha)+conjg(v2(m))*v1(mp)*a_od_m(alpha,m,mp)
			end do
		end do
	end do

	dotc=cmplx(0.0,0.0)
	dotv=cmplx(0.0,0.0)
	do alpha=1,3
		dotc=dotc+cmplx(0.0,qcart(alpha))*ac(alpha)
		dotv=dotv+cmplx(0.0,qcart(alpha))*av(alpha)
	end do

	delta_k=dotc*vv0-vc0*dotv

end subroutine center_phase_gradient_correction


end module bse_q_optics
