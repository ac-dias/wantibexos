module bse_formfactor

	! Orbital form factors of the tight-binding basis (BSE_FF= T, BSE_FF_FILE),
	!
	!   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>,
	!
	! the *_ff.bin files of utils/siesta2wtb.py, paoflow2wtb.py and
	! wannier2wtb.py with --formfactor (layout in utils/wtb_formfactor.py).
	! With them the pair densities of the Q=0 BSE kernel are those of the
	! orbitals of the basis instead of point charges at their centres,
	!
	!   <c k1| exp(iq.r) |c' k2> = sum_mn c_m(k1)^* c'_n(k2) B_mn(k2; q),
	!   B(k; q) = sum_R exp(ik.R) F(R; q),
	!
	! for DFT=W and DFT=S alike (F(R; 0) is the overlap S(R), and the
	! eigenvectors are those of H(k) = sum_R exp(ik.R) H(R)). The direct term
	! takes q = k1-k2 at each of its shortest images (bse_q_images), which the
	! file holds for every mesh that divides its own. At the exciton momentum
	! Q of the q-path BSE (BSE_BND= T) the electrons are at k+Q, and the
	! electron vertex takes B(k2+Q; q) with the same q (ff_direct_vertices_kq);
	! the q-path exchange term (momentum Q+G, not on the mesh) is not in the
	! file. The exchange term of the Q=0 BSE (BSE_FF_EXCHANGE= T) takes the
	! G != 0 of the file, up to BSE_FF_ECUT:
	!
	!   K^x(vck, v'c'k') = spinf sum_G v(G) rho_vck(G) rho_v'c'k'(G)^*,
	!   rho_vck(G) = <c k| exp(iG.r) |v k>,
	!
	! v(G) the bare Coulomb interaction e^2/(eps0 G^2) per N_k Omega, cut at
	! half the cell height for SYSDIM 2D as in V2DT, and spinf = 2 (the
	! singlets of an unpolarized model, NP) or 1. The G = 0 term is left out,
	! so the BSE gives the macroscopic dielectric function with local fields.

	implicit none
	private

	type,public :: ff_data
		logical :: direct=.false.                 ! the kernel uses the form factors
		logical :: exchange=.false.               ! and adds the exchange term
		integer :: id=0
		integer :: norb=0,nr=0,nq=0,ndir=0,nexc=0
		integer,dimension(3) :: mesh=0
		real(8) :: ecut=0.0d0                     ! eV, the G of the file
		real(8),dimension(3,3) :: lat=0.0d0       ! lat(:,i) = a_i (A)
		real(8),allocatable :: tau(:,:)           ! (3,norb) orbital centres (A)
		real,allocatable :: rcart(:,:)            ! (3,nr) lattice vectors R (A)
		real(8),allocatable :: qc(:,:)            ! (3,nq) Q in units of b_i
		complex,allocatable :: f(:,:,:,:)         ! (norb,norb,nr,nq) F(m,n,iR,iQ)
		integer,dimension(3) :: klo=0,khi=0
		integer,allocatable :: qkey(:,:,:)        ! nint(Q_i mesh_i) -> iQ, direct Q
		integer :: ng=0                           ! exchange: the G used,
		real :: gmax=0.0                          ! the largest hbar^2 G^2/2m (eV),
		complex,allocatable :: u(:,:)             ! (ng,dimbse) sqrt(spinf v(G)) rho(G)
		real,allocatable :: wx(:)                 ! (ng) sqrt(spinf v(Q+G)): u = wx rho (q path, ff_exchange_setup_q)
		integer :: ig0=0                          ! index of the vector Q+G with G = 0 among the ng (0: none, Q = 0)
		integer :: nlay=1                         ! 2 (TPV_LAYERS): the direct term resolves the two layers (3: debug, W of 1 slab)
		real(8) :: laysep=0.0d0                   ! distance of the two layers (A), from the orbital centres
		real,allocatable :: wl1(:,:)              ! (norb,norb) weight of the orbital pair (m,n) on layer 1: (d(l_m,1)+d(l_n,1))/2
	end type ff_data

	integer,save :: ff_count=0

	! B(k2; q) of the last element of each thread, for the next one with the
	! same k2 and q (the band pairs of one pair of k-points)
	complex,allocatable,save :: bcache(:,:)
	integer,dimension(3),save :: bkey=-1
	!$omp threadprivate(bcache,bkey)

	! finite exciton momentum: B(k2+Q; q) of the electron vertex, kept for the
	! same k2, q and k2+Q (a later Q has another k2+Q and refills it)
	complex,allocatable,save :: bqcache(:,:)
	integer,dimension(3),save :: bqkey=-1
	real,dimension(3),save :: bqk=huge(1.0)
	!$omp threadprivate(bqcache,bqkey,bqk)

	! TPV_LAYERS = 2: the layer-1 parts of the three caches above, with their own keys
	complex,allocatable,save :: bcache1(:,:),bqcache1(:,:)
	integer,dimension(3),save :: b1key=-1,b1qkey=-1
	real,dimension(3),save :: b1qk=huge(1.0)
	!$omp threadprivate(bcache1,bqcache1,b1key,b1qkey,b1qk)

	public :: ff_read
	public :: ff_destroy
	public :: ff_setup_check
	public :: ff_mesh_check
	public :: ff_overlap_check
	public :: ff_q_index
	public :: ff_direct_vertices
	public :: ff_direct_vertices_kq
	public :: ff_exchange_setup
	public :: ff_exchange_setup_q
	public :: ff_adopt_exchange
	public :: ff_set_layers
	public :: ff_direct_vertices_l
	public :: ff_direct_vertices_kql
	public :: ff_layer_contract
	public :: ff_exchange_element
	public :: ff_exciton_density

#ifdef MPI
	public :: ff_share_kernel
#endif

contains
#ifdef MPI
subroutine ff_share_kernel(ff,dim,node)
	! Rank zero has already checked the mesh and contracted the exchange
	! vertices. Workers only need the direct Q slabs and the resulting U.
	use mpi
	implicit none
	type(ff_data),intent(inout) :: ff
	integer,intent(in) :: dim,node
	integer :: meta(13),ierr
	integer(8) :: count
	integer,parameter :: comm=MPI_COMM_WORLD,chunk=1048576
	if (node==0) meta=[ff%norb,ff%nr,ff%ndir,ff%ng,ff%mesh,ff%klo,ff%khi]
	call MPI_Bcast(meta,size(meta),MPI_INTEGER,0,comm,ierr)
	call MPI_Bcast(ff%exchange,1,MPI_LOGICAL,0,comm,ierr)
	if (node/=0) then
		ff%direct=.true.
		ff_count=ff_count+1
		ff%id=ff_count
		ff%norb=meta(1)
		ff%nr=meta(2)
		ff%ndir=meta(3)
		ff%nq=ff%ndir
		ff%ng=meta(4)
		ff%mesh=meta(5:7)
		ff%klo=meta(8:10)
		ff%khi=meta(11:13)
		allocate(ff%rcart(3,ff%nr),ff%f(ff%norb,ff%norb,ff%nr,ff%ndir))
		allocate(ff%qkey(ff%klo(1):ff%khi(1),ff%klo(2):ff%khi(2),ff%klo(3):ff%khi(3)))
		if (ff%exchange) allocate(ff%u(max(1,ff%ng),dim))
	end if
	call MPI_Bcast(ff%rcart,size(ff%rcart),MPI_REAL,0,comm,ierr)
	call MPI_Bcast(ff%qkey,size(ff%qkey),MPI_INTEGER,0,comm,ierr)
	count=int(ff%norb,8)**2*ff%nr*ff%ndir
	call bse_mpi_bcast_complex_blocks(ff%f,count,0,comm,ierr,chunk)
	if (ierr/=MPI_SUCCESS) call bse_mpi_collective_abort('sharing direct form factors',ierr)
	if (ff%exchange) then
		call bse_mpi_bcast_complex_blocks(ff%u,size(ff%u,kind=8),0,comm,ierr,chunk)
		if (ierr/=MPI_SUCCESS) call bse_mpi_collective_abort('sharing exchange vectors',ierr)
	end if
end subroutine
#endif


subroutine ff_read(filename,ff,ok,message,direct_only)

	! Read a form-factor file: little-endian stream, single-precision F.
	! direct_only: keep the F of the direct Q only (the first ndir of the file),
	! as the q-path BSE needs no exchange G; ff%nq = ndir and ff%nexc = 0 then

	character(len=*),intent(in) :: filename
	type(ff_data),intent(inout) :: ff
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message
	logical,intent(in),optional :: direct_only

	character(len=8) :: magic
	integer(4),dimension(8) :: hdr
	integer(4),allocatable :: rv(:,:)
	integer :: unit,ios,ir,iq,nkeep
	integer,dimension(3) :: n

	ok=.false.
	message=''
	call ff_destroy(ff)
	open(newunit=unit,file=trim(filename),access='stream',form='unformatted', &
		status='old',action='read',iostat=ios)
	if (ios /= 0) then
		message='Unable to open the form-factor file '//trim(filename)
		return
	end if
	read(unit,iostat=ios) magic
	if (ios /= 0 .or. magic /= 'WTBFF001') then
		message=trim(filename)//' is not a form-factor file of utils/wtb_formfactor.py'
		close(unit)
		return
	end if
	read(unit,iostat=ios) hdr
	if (ios == 0) read(unit,iostat=ios) ff%ecut
	if (ios == 0) read(unit,iostat=ios) ff%lat
	if (ios /= 0 .or. any(hdr(1:5) < 0) .or. hdr(1) == 0 .or. hdr(2) == 0 .or. &
		hdr(4)+hdr(5) /= hdr(3) .or. any(hdr(6:8) < 1)) then
		message='Corrupt header in the form-factor file '//trim(filename)
		close(unit)
		return
	end if
	ff%norb=hdr(1)
	ff%nr=hdr(2)
	ff%nq=hdr(3)
	ff%ndir=hdr(4)
	ff%nexc=hdr(5)
	ff%mesh=hdr(6:8)
	nkeep=ff%nq
	if (present(direct_only)) then
		if (direct_only) nkeep=ff%ndir
	end if
	allocate(ff%tau(3,ff%norb),rv(3,ff%nr),ff%qc(3,ff%nq))
	allocate(ff%f(ff%norb,ff%norb,ff%nr,nkeep))
	read(unit,iostat=ios) ff%tau
	if (ios == 0) read(unit,iostat=ios) rv
	if (ios == 0) read(unit,iostat=ios) ff%qc
	! F(m,n,iR,iQ): iQ is the slowest index, so the direct Q are the first slabs
	if (ios == 0) read(unit,iostat=ios) ff%f
	close(unit)
	if (nkeep < ff%nq) then
		ff%nq=nkeep
		ff%nexc=0
	end if
	if (ios /= 0) then
		message='The form-factor file '//trim(filename)//' is shorter than its header says'
		call ff_destroy(ff)
		return
	end if

	allocate(ff%rcart(3,ff%nr))
	do ir=1,ff%nr
		ff%rcart(:,ir)=real(rv(1,ir)*ff%lat(:,1)+rv(2,ir)*ff%lat(:,2)+rv(3,ir)*ff%lat(:,3))
	end do

	! the direct Q by their integer coordinates on the mesh of the file
	ff%klo=huge(1)
	ff%khi=-huge(1)
	do iq=1,ff%ndir
		n=nint(ff%qc(:,iq)*ff%mesh)
		ff%klo=min(ff%klo,n)
		ff%khi=max(ff%khi,n)
	end do
	if (ff%ndir == 0) then
		ff%klo=0
		ff%khi=0
	end if
	allocate(ff%qkey(ff%klo(1):ff%khi(1),ff%klo(2):ff%khi(2),ff%klo(3):ff%khi(3)))
	ff%qkey=0
	do iq=1,ff%ndir
		n=nint(ff%qc(:,iq)*ff%mesh)
		if (ff%qkey(n(1),n(2),n(3)) /= 0) then
			message='Repeated direct Q in the form-factor file '//trim(filename)
			call ff_destroy(ff)
			return
		end if
		ff%qkey(n(1),n(2),n(3))=iq
	end do

	ff_count=ff_count+1
	ff%id=ff_count
	ok=.true.

end subroutine ff_read


subroutine ff_destroy(ff)

	type(ff_data),intent(inout) :: ff

	if (allocated(ff%tau)) deallocate(ff%tau)
	if (allocated(ff%rcart)) deallocate(ff%rcart)
	if (allocated(ff%qc)) deallocate(ff%qc)
	if (allocated(ff%f)) deallocate(ff%f)
	if (allocated(ff%qkey)) deallocate(ff%qkey)
	if (allocated(ff%u)) deallocate(ff%u)
	if (allocated(ff%wx)) deallocate(ff%wx)
	if (allocated(ff%wl1)) deallocate(ff%wl1)
	ff%ig0=0
	ff%nlay=1
	ff%laysep=0.0d0
	ff%direct=.false.
	ff%exchange=.false.
	ff%id=0
	ff%norb=0
	ff%nr=0
	ff%nq=0
	ff%ndir=0
	ff%nexc=0
	ff%ng=0

end subroutine ff_destroy


subroutine ff_setup_check(ff,w90basis,rlat,ngrid,ok,message)

	! The file must belong to this model: its basis size, its lattice, and a
	! mesh that the BSE mesh divides (the q = k1-k2 of the BSE mesh are then
	! among the direct Q of the file)

	type(ff_data),intent(in) :: ff
	integer,intent(in) :: w90basis
	real,dimension(3,3),intent(in) :: rlat
	integer,dimension(3),intent(in) :: ngrid
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: i
	real :: dlat

	ok=.false.
	message=''
	if (ff%norb /= w90basis) then
		write(message,'(A,I0,A,I0)') 'Form factors of ',ff%norb, &
			' orbitals for a tight-binding basis of ',w90basis
		return
	end if
	dlat=0.0
	do i=1,3
		dlat=max(dlat,maxval(abs(real(ff%lat(:,i))-rlat(i,:))))
	end do
	if (dlat > 1.0e-3) then
		write(message,'(A,ES9.2,A)') 'The lattice of the form-factor file differs from that of '// &
			'the tight-binding file by ',dlat,' A'
		return
	end if
	if (any(mod(ff%mesh,ngrid) /= 0)) then
		write(message,'(A,3(1X,I0),A,3(1X,I0))') 'The form factors were written for the mesh', &
			ff%mesh,', which the BSE mesh does not divide:',ngrid
		return
	end if
	ok=.true.

end subroutine ff_setup_check


subroutine ff_mesh_check(ff,kpts,rlat,ok,message)

	! Every shortest image of every q = k1-k2 of the BSE mesh (k1 the first
	! k-point, k2 all of them: the classes q+G of a uniform mesh) in the file

	type(ff_data),intent(in) :: ff
	real,dimension(:,:),intent(in) :: kpts          ! (3,nk)
	real,dimension(3,3),intent(in) :: rlat
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	real,parameter :: pi=acos(-1.)
	integer :: ik,img,nimg,i
	real,dimension(3,27) :: gshift
	real,dimension(3) :: q

	ok=.false.
	message=''
	do ik=1,size(kpts,2)
		call bse_q_images(kpts(:,1),kpts(:,ik),rlat,nimg,gshift)
		do img=1,nimg
			q=kpts(:,1)-kpts(:,ik)-gshift(:,img)
			if (ff_q_index(ff,q,rlat) == 0) then
				write(message,'(A,3F10.5,A)') 'q =',(dot_product(q,rlat(i,:))/(2.0*pi),i=1,3), &
					' (units of b_i) of the BSE mesh is not in the form-factor file'
				return
			end if
		end do
	end do
	ok=.true.

end subroutine ff_mesh_check


subroutine ff_overlap_check(ff,stt,vector,kpts,rlat,dev)

	! max |<n k|n' k> - delta_nn'| over the bands of the BSE transitions,
	! with the overlaps from F(R; 0): the file and the eigenvectors use the
	! same basis and the same Bloch sums (DFT=S: F(R; 0) = S(R))

	type(ff_data),intent(in) :: ff
	integer,dimension(:,:),intent(in) :: stt          ! (4,dimbse): state, v, c, k
	complex,dimension(:,:,:),intent(in) :: vector     ! (orbital, band, k)
	real,dimension(:,:),intent(in) :: kpts            ! (3,nk)
	real,dimension(3,3),intent(in) :: rlat
	real,intent(out) :: dev

	integer :: ik,it,iq0,ir,nlo,nhi,n1,n2
	real :: ang,d
	complex :: s
	complex,allocatable :: b(:,:)

	dev=0.0
	iq0=ff_q_index(ff,(/ 0.0,0.0,0.0 /),rlat)
	if (iq0 == 0) return
	allocate(b(ff%norb,ff%norb))
	do ik=1,size(kpts,2)
		nlo=huge(1)
		nhi=-huge(1)
		do it=1,size(stt,2)
			if (stt(4,it) /= ik) cycle
			nlo=min(nlo,stt(2,it))
			nhi=max(nhi,stt(3,it))
		end do
		if (nhi < nlo) cycle
		b=cmplx(0.0,0.0)
		do ir=1,ff%nr
			ang=dot_product(kpts(:,ik),ff%rcart(:,ir))
			b=b+cmplx(cos(ang),sin(ang))*ff%f(:,:,ir,iq0)
		end do
		do n2=nlo,nhi
			do n1=nlo,nhi
				s=dot_product(vector(:,n1,ik),matmul(b,vector(:,n2,ik)))
				d=abs(s)
				if (n1 == n2) d=abs(s-cmplx(1.0,0.0))
				dev=max(dev,d)
			end do
		end do
	end do
	deallocate(b)

end subroutine ff_overlap_check


integer function ff_q_index(ff,q,rlat)

	! the direct Q of the file equal to q (Cartesian, 1/A), 0 if none

	type(ff_data),intent(in) :: ff
	real,dimension(3),intent(in) :: q
	real,dimension(3,3),intent(in) :: rlat

	real,parameter :: pi=acos(-1.)
	real,dimension(3) :: x
	integer,dimension(3) :: n
	integer :: i

	ff_q_index=0
	do i=1,3
		x(i)=dot_product(q,rlat(i,:))/(2.0*pi)*real(ff%mesh(i))
	end do
	n=nint(x)
	if (any(abs(x-real(n)) > 1.0e-2)) return
	if (any(n < ff%klo) .or. any(n > ff%khi)) return
	ff_q_index=ff%qkey(n(1),n(2),n(3))

end function ff_q_index


subroutine ff_direct_vertices(ff,q,kpt2,ik2,rlat,c1,c2,v1,v2,vc,vv)

	! vc = <c1 k1| exp(iq.r) |c2 k2> and the hole vertex
	! vv = <v2 k2| exp(-iq.r) |v1 k1> = conjg(<v1 k1| exp(iq.r) |v2 k2>)
	! for the image q = k1-k2-G of the transfer, from B(k2; q)

	type(ff_data),intent(in) :: ff
	real,dimension(3),intent(in) :: q,kpt2
	integer,intent(in) :: ik2
	real,dimension(3,3),intent(in) :: rlat
	complex,dimension(:),intent(in) :: c1,c2,v1,v2
	complex,intent(out) :: vc,vv

	integer :: iq,ir
	real :: ang

	iq=ff_q_index(ff,q,rlat)
	if (iq == 0) stop 'BSE_FF: a q of the BSE mesh is missing from BSE_FF_FILE'
	if (bkey(1) /= ff%id .or. bkey(2) /= ik2 .or. bkey(3) /= iq) then
		if (allocated(bcache)) then
			if (size(bcache,1) /= ff%norb) deallocate(bcache)
		end if
		if (.not. allocated(bcache)) allocate(bcache(ff%norb,ff%norb))
		bcache=cmplx(0.0,0.0)
		do ir=1,ff%nr
			ang=dot_product(kpt2,ff%rcart(:,ir))
			bcache=bcache+cmplx(cos(ang),sin(ang))*ff%f(:,:,ir,iq)
		end do
		bkey=(/ ff%id,ik2,iq /)
	end if
	vc=dot_product(c1,matmul(bcache,c2))
	vv=conjg(dot_product(v1,matmul(bcache,v2)))

end subroutine ff_direct_vertices


subroutine ff_direct_vertices_kq(ff,q,kpt2,kq2,ik2,rlat,c1,c2,v1,v2,vc,vv)

	! The direct vertices of the BSE at the exciton momentum Q (q-path), the
	! electrons at k+Q and the holes at k:
	!
	!   vc = <c1 k1+Q| exp(iq.r) |c2 k2+Q> = sum_mn c1_m^* c2_n B_mn(k2+Q; q)
	!   vv = <v2 k2| exp(-iq.r) |v1 k1> = conjg(<v1 k1| exp(iq.r) |v2 k2>)
	!
	! for the image q = k1-k2-G of the transfer, which is the same q of the
	! file as at Q=0 (the (k1+Q)-(k2+Q) of the electron pair is k1-k2): only
	! the Bloch sum of the electron vertex moves from k2 to kq2 = k2+Q, as
	! the states c1, c2 are those of H(k1+Q) and H(k2+Q). B is periodic in
	! k, so it does not matter which image of Q is given.

	type(ff_data),intent(in) :: ff
	real,dimension(3),intent(in) :: q,kpt2,kq2
	integer,intent(in) :: ik2
	real,dimension(3,3),intent(in) :: rlat
	complex,dimension(:),intent(in) :: c1,c2,v1,v2
	complex,intent(out) :: vc,vv

	integer :: iq

	iq=ff_q_index(ff,q,rlat)
	if (iq == 0) stop 'BSE_FF: a q of the BSE mesh is missing from BSE_FF_FILE'
	! the hole vertex: B(k2; q), as at Q=0
	if (bkey(1) /= ff%id .or. bkey(2) /= ik2 .or. bkey(3) /= iq) then
		if (allocated(bcache)) then
			if (size(bcache,1) /= ff%norb) deallocate(bcache)
		end if
		if (.not. allocated(bcache)) allocate(bcache(ff%norb,ff%norb))
		call ff_bloch_sum(ff,iq,kpt2,bcache)
		bkey=(/ ff%id,ik2,iq /)
	end if
	! the electron vertex: B(k2+Q; q)
	if (bqkey(1) /= ff%id .or. bqkey(2) /= ik2 .or. bqkey(3) /= iq .or. any(bqk /= kq2)) then
		if (allocated(bqcache)) then
			if (size(bqcache,1) /= ff%norb) deallocate(bqcache)
		end if
		if (.not. allocated(bqcache)) allocate(bqcache(ff%norb,ff%norb))
		call ff_bloch_sum(ff,iq,kq2,bqcache)
		bqkey=(/ ff%id,ik2,iq /)
		bqk=kq2
	end if
	vc=dot_product(c1,matmul(bqcache,c2))
	vv=conjg(dot_product(v1,matmul(bcache,v2)))

end subroutine ff_direct_vertices_kq


subroutine ff_bloch_sum(ff,iq,k,b)

	! B(k; q) = sum_R exp(ik.R) F(R; q) of the iq-th Q of the file: one matrix-vector product of the
	! (norb^2 x nR) block F(:,:,:,iq) with the phases (BLAS), not nR array operations

	type(ff_data),intent(in) :: ff
	integer,intent(in) :: iq
	real,dimension(3),intent(in) :: k
	complex,dimension(:,:),contiguous,intent(out) :: b

	complex,dimension(ff%nr) :: ph
	integer :: ir,norb
	real :: ang

	norb=size(b,1)
	do ir=1,ff%nr
		ang=dot_product(k,ff%rcart(:,ir))
		ph(ir)=cmplx(cos(ang),sin(ang))
	end do
	call cgemv('N',norb*norb,ff%nr,cmplx(1.0,0.0),ff%f(1,1,1,iq),norb*norb,ph,1,cmplx(0.0,0.0),b,1)

end subroutine ff_bloch_sum


subroutine ff_set_layers(ff,nlay,sep,ok,message)

	! TPV_LAYERS = 2: the orbitals of the two layers of a bilayer are told apart by the z of their centres (below or above the
	! middle between the lowest and the highest one), the pair density of the orbitals (m,n) counts half on the layer of m and
	! half on that of n, and sep = the distance of the mean z of the two layers. nlay = 3 is the debug mode (the layer-resolved
	! code path with the layer-blind W of one slab: it has to reproduce the TPV_LAYERS = 1 results). nlay = 1: nothing.

	type(ff_data),intent(inout) :: ff
	integer,intent(in) :: nlay
	real,intent(out) :: sep
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	real(8) :: zmid
	integer,allocatable :: lay(:)
	integer :: m,n,n1,n2

	ok=.true.
	message=''
	sep=0.0
	ff%nlay=1
	if (nlay == 1) return
	ok=.false.
	if (nlay /= 2 .and. nlay /= 3) then
		message='TPV_LAYERS must be 1 or 2'
		return
	end if
	if (.not. allocated(ff%tau)) then
		message='ff_set_layers: no orbital centres'
		return
	end if
	zmid=0.5d0*(minval(ff%tau(3,:))+maxval(ff%tau(3,:)))
	allocate(lay(ff%norb))
	lay=merge(1,2,ff%tau(3,:) < zmid)
	n1=count(lay == 1)
	n2=ff%norb-n1
	if (n1 == 0 .or. n1 /= n2) then
		message='TPV_LAYERS = 2: the orbitals do not split into two equal layers by z'
		deallocate(lay)
		return
	end if
	ff%laysep=sum(ff%tau(3,:),mask=(lay == 2))/real(n2,8)-sum(ff%tau(3,:),mask=(lay == 1))/real(n1,8)
	sep=real(ff%laysep)
	if (allocated(ff%wl1)) deallocate(ff%wl1)
	allocate(ff%wl1(ff%norb,ff%norb))
	do n=1,ff%norb
		do m=1,ff%norb
			ff%wl1(m,n)=0.5*(merge(1.0,0.0,lay(m) == 1)+merge(1.0,0.0,lay(n) == 1))
		end do
	end do
	deallocate(lay)
	ff%nlay=nlay
	ok=.true.

end subroutine ff_set_layers


subroutine ff_direct_vertices_l(ff,q,kpt2,ik2,rlat,c1,c2,v1,v2,vc,vv)

	! Q = 0, layer-resolved (ff_set_layers): vc(L) and vv(L) are the parts of the electron vertex <c1 k1|exp(iq.r)|c2 k2> and
	! of the hole vertex <v2 k2|exp(-iq.r)|v1 k1> that sit on layer L (sum over L = ff_direct_vertices)

	type(ff_data),intent(in) :: ff
	real,dimension(3),intent(in) :: q,kpt2
	integer,intent(in) :: ik2
	real,dimension(3,3),intent(in) :: rlat
	complex,dimension(:),intent(in) :: c1,c2,v1,v2
	complex,dimension(2),intent(out) :: vc,vv

	integer :: iq
	complex :: t

	iq=ff_q_index(ff,q,rlat)
	if (iq == 0) stop 'BSE_FF: a q of the BSE mesh is missing from BSE_FF_FILE'
	call ff_hole_caches(ff,iq,kpt2,ik2)
	t=dot_product(c1,matmul(bcache,c2))
	vc(1)=dot_product(c1,matmul(bcache1,c2))
	vc(2)=t-vc(1)
	t=dot_product(v1,matmul(bcache,v2))
	vv(1)=conjg(dot_product(v1,matmul(bcache1,v2)))
	vv(2)=conjg(t)-vv(1)

end subroutine ff_direct_vertices_l


subroutine ff_direct_vertices_kql(ff,q,kpt2,kq2,ik2,rlat,c1,c2,v1,v2,vc,vv)

	! finite exciton momentum Q (the electrons at k+Q), layer-resolved: ff_direct_vertices_kq split over the two layers

	type(ff_data),intent(in) :: ff
	real,dimension(3),intent(in) :: q,kpt2,kq2
	integer,intent(in) :: ik2
	real,dimension(3,3),intent(in) :: rlat
	complex,dimension(:),intent(in) :: c1,c2,v1,v2
	complex,dimension(2),intent(out) :: vc,vv

	integer :: iq
	complex :: t

	iq=ff_q_index(ff,q,rlat)
	if (iq == 0) stop 'BSE_FF: a q of the BSE mesh is missing from BSE_FF_FILE'
	call ff_hole_caches(ff,iq,kpt2,ik2)
	! the electron vertex: B(k2+Q; q) and its layer-1 part
	if (bqkey(1) /= ff%id .or. bqkey(2) /= ik2 .or. bqkey(3) /= iq .or. any(bqk /= kq2) .or. &
	    b1qkey(1) /= ff%id .or. b1qkey(2) /= ik2 .or. b1qkey(3) /= iq .or. any(b1qk /= kq2)) then
		if (allocated(bqcache)) then
			if (size(bqcache,1) /= ff%norb) deallocate(bqcache)
		end if
		if (.not. allocated(bqcache)) allocate(bqcache(ff%norb,ff%norb))
		if (allocated(bqcache1)) then
			if (size(bqcache1,1) /= ff%norb) deallocate(bqcache1)
		end if
		if (.not. allocated(bqcache1)) allocate(bqcache1(ff%norb,ff%norb))
		call ff_bloch_sum(ff,iq,kq2,bqcache)
		bqcache1=ff%wl1*bqcache
		bqkey=(/ ff%id,ik2,iq /)
		bqk=kq2
		b1qkey=bqkey
		b1qk=kq2
	end if
	t=dot_product(c1,matmul(bqcache,c2))
	vc(1)=dot_product(c1,matmul(bqcache1,c2))
	vc(2)=t-vc(1)
	t=dot_product(v1,matmul(bcache,v2))
	vv(1)=conjg(dot_product(v1,matmul(bcache1,v2)))
	vv(2)=conjg(t)-vv(1)

end subroutine ff_direct_vertices_kql


subroutine ff_hole_caches(ff,iq,kpt2,ik2)

	! B(k2; q) and its layer-1 part for the next vertices of the thread (both refilled together when either key differs)

	type(ff_data),intent(in) :: ff
	integer,intent(in) :: iq,ik2
	real,dimension(3),intent(in) :: kpt2

	if (bkey(1) /= ff%id .or. bkey(2) /= ik2 .or. bkey(3) /= iq .or. &
	    b1key(1) /= ff%id .or. b1key(2) /= ik2 .or. b1key(3) /= iq) then
		if (allocated(bcache)) then
			if (size(bcache,1) /= ff%norb) deallocate(bcache)
		end if
		if (.not. allocated(bcache)) allocate(bcache(ff%norb,ff%norb))
		if (allocated(bcache1)) then
			if (size(bcache1,1) /= ff%norb) deallocate(bcache1)
		end if
		if (.not. allocated(bcache1)) allocate(bcache1(ff%norb,ff%norb))
		call ff_bloch_sum(ff,iq,kpt2,bcache)
		bcache1=ff%wl1*bcache
		bkey=(/ ff%id,ik2,iq /)
		b1key=bkey
	end if

end subroutine ff_hole_caches


subroutine ff_adopt_exchange(ff,ffq)

	! the exchange term of the q-path Q: U(G,T) of ffq (the file of Q+G of this Q, ff_exchange_setup_q) becomes the exchange
	! term of ff, the data of the direct term (the matrix element reads ff%u through ff_exchange_element)

	type(ff_data),intent(inout) :: ff
	type(ff_data),intent(inout) :: ffq

	if (allocated(ff%u)) deallocate(ff%u)
	call move_alloc(ffq%u,ff%u)
	if (allocated(ff%wx)) deallocate(ff%wx)
	if (allocated(ffq%wx)) call move_alloc(ffq%wx,ff%wx)
	ff%ig0=ffq%ig0
	ff%ng=ffq%ng
	ff%gmax=ffq%gmax
	ff%exchange=.true.

end subroutine ff_adopt_exchange


subroutine ff_exchange_setup_q(ff,stt,vectorc,vectorv,kpts,rlat,ngrid,sysdim,spinf,ecut,qcart,ok,message)

	! U(G,T) = sqrt(spinf v(Q+G)) <c k+Q| exp(i(Q+G).r) |v k> for each transition
	! T = (v,c,k) of stt and each vector Q+G of the file (written for this Q:
	! the list of exchange vectors, in units of b_i, G = 0 included) with
	! hbar^2 |Q+G|^2/2m up to ecut (eV; all of them for ecut <= 0), so that the
	! exchange term is K^x(T,T') = sum_G U(G,T) U(G,T')^*, as ff_exchange_setup
	! for Q = 0. vectorc holds the eigenvectors at k+Q (orbital, band, k) and
	! vectorv those at k; qcart is Q (Cartesian, 1/A): every vector of the file
	! must be Q plus a reciprocal lattice vector.

	type(ff_data),intent(inout) :: ff
	integer,dimension(:,:),intent(in) :: stt          ! (4,dimbse): state, v, c, k
	complex,dimension(:,:,:),intent(in) :: vectorc,vectorv
	real,dimension(:,:),intent(in) :: kpts            ! (3,nk)
	real,dimension(3,3),intent(in) :: rlat
	integer,dimension(3),intent(in) :: ngrid
	character(len=*),intent(in) :: sysdim
	real,intent(in) :: spinf,ecut
	real,dimension(3),intent(in) :: qcart
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	real(8),parameter :: cic=-0.0904756d3       ! -e^2/(2 eps0), eV A, as in coulomb_pot
	real(8),parameter :: hb2m2=3.80998212d0      ! hbar^2/2m, eV A^2
	real(8),dimension(3) :: b1,b2,b3,g,qcr
	real :: vcell,ang
	real(8) :: rc,g2,gpar,gz,tz,vg,dev
	integer :: nk,dimbse,ig,ng,iq,ik,it,ir,i
	integer,allocatable :: gsel(:),first(:),order(:),fill(:)
	real,allocatable :: wg(:)
	complex,allocatable :: b(:,:)

	ok=.false.
	message=''
	if (trim(sysdim) /= '2D' .and. trim(sysdim) /= '3D') then
		message='BSE_FF_EXCHANGE needs SYSDIM 2D or 3D'
		return
	end if
	if (ff%ndir /= 0) then
		message='A finite-Q exchange file must hold only exchange vectors (no direct Q)'
		return
	end if
	b1=ff_cross(ff%lat(:,2),ff%lat(:,3))
	b2=ff_cross(ff%lat(:,3),ff%lat(:,1))
	b3=ff_cross(ff%lat(:,1),ff%lat(:,2))
	g2=2.0d0*acos(-1.0d0)/dot_product(ff%lat(:,1),b1)
	b1=g2*b1
	b2=g2*b2
	b3=g2*b3
	! Q in units of b_i, to check that the file belongs to this Q
	do i=1,3
		qcr(i)=dot_product(dble(qcart),ff%lat(:,i))/(2.0d0*acos(-1.0d0))
	end do
	dev=0.0d0
	do iq=1,ff%nq
		do i=1,3
			dev=max(dev,abs(ff%qc(i,iq)-qcr(i)-anint(ff%qc(i,iq)-qcr(i))))
		end do
	end do
	if (dev > 2.0d-4) then
		write(message,'(A,ES9.2)') 'The exchange file is not for this exciton momentum Q (Q+G of the file differ from Q by non-integers, up to ',dev
		return
	end if
	call vcell3D(rlat,vcell)
	nk=ngrid(1)*ngrid(2)*ngrid(3)
	dimbse=size(stt,2)
	rc=0.5d0*ff%lat(3,3)

	allocate(gsel(ff%nexc),wg(ff%nexc))
	ng=0
	ff%gmax=0.0
	ff%ig0=0
	do ig=1,ff%nexc
		iq=ff%ndir+ig
		g=ff%qc(1,iq)*b1+ff%qc(2,iq)*b2+ff%qc(3,iq)*b3
		g2=dot_product(g,g)
		if (g2 < 1.0d-12) cycle
		if (ecut > 0.0 .and. hb2m2*g2 > ecut*(1.0d0+1.0d-5)) cycle
		if (trim(sysdim) == '2D') then
			gpar=sqrt(g(1)*g(1)+g(2)*g(2))
			gz=abs(g(3))
			if (gpar < 1.0d-6) then
				tz=1.0d0-cos(gz*rc)-gz*rc*sin(gz*rc)
			else
				tz=1.0d0+exp(-gpar*rc)*((gz/gpar)*sin(gz*rc)-cos(gz*rc))
			end if
		else
			tz=1.0d0
		end if
		vg=-2.0d0*cic*tz/(dble(nk)*dble(vcell)*g2)
		if (vg <= 1.0d-12) cycle
		ff%gmax=max(ff%gmax,real(hb2m2*g2))
		ng=ng+1
		gsel(ng)=iq
		wg(ng)=real(sqrt(spinf*vg))
		! the vector with G = 0 (Q+G = Q): the density matrix element of the exciton momentum Q itself
		if (maxval(abs(ff%qc(:,iq)-qcr)) < 1.0d-6) ff%ig0=ng
	end do
	ff%ng=ng
	if (allocated(ff%u)) deallocate(ff%u)
	allocate(ff%u(max(ng,1),dimbse))
	ff%u=cmplx(0.0,0.0)
	if (allocated(ff%wx)) deallocate(ff%wx)
	allocate(ff%wx(max(ng,1)))
	ff%wx=1.0
	if (ng > 0) ff%wx(1:ng)=wg(1:ng)
	if (ng == 0) then
		ok=.true.
		return
	end if

	allocate(first(nk+1),order(dimbse),fill(nk))
	first=0
	do it=1,dimbse
		first(stt(4,it)+1)=first(stt(4,it)+1)+1
	end do
	first(1)=1
	do ik=1,nk
		first(ik+1)=first(ik+1)+first(ik)
	end do
	fill=0
	do it=1,dimbse
		ik=stt(4,it)
		order(first(ik)+fill(ik))=it
		fill(ik)=fill(ik)+1
	end do

	!$omp parallel do private(ik,ig,iq,ir,it,ang,b) schedule(dynamic)
	do ik=1,nk
		if (first(ik+1) == first(ik)) cycle
		allocate(b(ff%norb,ff%norb))
		do ig=1,ng
			iq=gsel(ig)
			call ff_bloch_sum(ff,iq,kpts(:,ik),b)
			do it=first(ik),first(ik+1)-1
				ff%u(ig,order(it))=wg(ig)*dot_product(vectorc(:,stt(3,order(it)),ik), &
					matmul(b,vectorv(:,stt(2,order(it)),ik)))
			end do
		end do
		deallocate(b)
	end do
	!$omp end parallel do

	deallocate(gsel,wg,first,order,fill)
	ok=.true.

end subroutine ff_exchange_setup_q


pure complex function ff_layer_contract(w,vc,vv)

	! the direct matrix element sum_{LL'} W_{LL'} vc(L) vv(L'), W_LL = w(1) (same layer), W_12 = W_21 = w(2)

	real,dimension(2),intent(in) :: w
	complex,dimension(2),intent(in) :: vc,vv

	ff_layer_contract=w(1)*(vc(1)*vv(1)+vc(2)*vv(2))+w(2)*(vc(1)*vv(2)+vc(2)*vv(1))

end function ff_layer_contract


subroutine ff_exchange_setup(ff,stt,vector,kpts,rlat,ngrid,sysdim,spinf,ecut,ok,message)

	! U(G,T) = sqrt(spinf v(G)) <c k| exp(iG.r) |v k> for each transition
	! T = (v,c,k) of stt and each G != 0 of the file with hbar^2 G^2/2m up to
	! ecut (eV; all of them for ecut <= 0), so that the exchange term is
	! K^x(T,T') = sum_G U(G,T) U(G,T')^*

	type(ff_data),intent(inout) :: ff
	integer,dimension(:,:),intent(in) :: stt          ! (4,dimbse): state, v, c, k
	complex,dimension(:,:,:),intent(in) :: vector     ! (orbital, band, k)
	real,dimension(:,:),intent(in) :: kpts            ! (3,nk)
	real,dimension(3,3),intent(in) :: rlat
	integer,dimension(3),intent(in) :: ngrid
	character(len=*),intent(in) :: sysdim
	real,intent(in) :: spinf,ecut
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	real(8),parameter :: cic=-0.0904756d3       ! -e^2/(2 eps0), eV A, as in coulomb_pot
	real(8),parameter :: hb2m2=3.80998212d0      ! hbar^2/2m, eV A^2
	real(8),dimension(3) :: b1,b2,b3,g
	real :: vcell,ang
	real(8) :: rc,g2,gpar,gz,tz,vg
	integer :: nk,dimbse,ig,ng,iq,ik,it,ir
	integer,allocatable :: gsel(:),first(:),order(:),fill(:)
	real,allocatable :: wg(:)
	complex,allocatable :: b(:,:)

	ok=.false.
	message=''
	if (trim(sysdim) /= '2D' .and. trim(sysdim) /= '3D') then
		message='BSE_FF_EXCHANGE needs SYSDIM 2D or 3D'
		return
	end if
	! the G from the lattice of the file, in double precision: the T(G) of the
	! G on the axis are then exactly 0 or 2
	b1=ff_cross(ff%lat(:,2),ff%lat(:,3))
	b2=ff_cross(ff%lat(:,3),ff%lat(:,1))
	b3=ff_cross(ff%lat(:,1),ff%lat(:,2))
	g2=2.0d0*acos(-1.0d0)/dot_product(ff%lat(:,1),b1)
	b1=g2*b1
	b2=g2*b2
	b3=g2*b3
	call vcell3D(rlat,vcell)
	nk=ngrid(1)*ngrid(2)*ngrid(3)
	dimbse=size(stt,2)
	rc=0.5d0*ff%lat(3,3)

	! the G of the file within the cutoff, and their weights sqrt(spinf v(G))
	allocate(gsel(ff%nexc),wg(ff%nexc))
	ng=0
	ff%gmax=0.0
	do ig=1,ff%nexc
		iq=ff%ndir+ig
		g=ff%qc(1,iq)*b1+ff%qc(2,iq)*b2+ff%qc(3,iq)*b3
		g2=dot_product(g,g)
		if (ecut > 0.0 .and. hb2m2*g2 > ecut*(1.0d0+1.0d-5)) cycle
		if (trim(sysdim) == '2D') then
			! the slab-truncated interaction of V2DT, cut at |z| = c/2
			gpar=sqrt(g(1)*g(1)+g(2)*g(2))
			gz=abs(g(3))
			if (gpar < 1.0d-6) then
				tz=1.0d0-cos(gz*rc)-gz*rc*sin(gz*rc)
			else
				tz=1.0d0+exp(-gpar*rc)*((gz/gpar)*sin(gz*rc)-cos(gz*rc))
			end if
		else
			tz=1.0d0
		end if
		vg=-2.0d0*cic*tz/(dble(nk)*dble(vcell)*g2)
		if (vg <= 1.0d-12) cycle
		ff%gmax=max(ff%gmax,real(hb2m2*g2))
		ng=ng+1
		gsel(ng)=iq
		wg(ng)=real(sqrt(spinf*vg))
	end do
	ff%ng=ng
	if (allocated(ff%u)) deallocate(ff%u)
	allocate(ff%u(max(ng,1),dimbse))
	ff%u=cmplx(0.0,0.0)
	if (ng == 0) then
		ok=.true.
		return
	end if

	! the transitions of each k-point
	allocate(first(nk+1),order(dimbse),fill(nk))
	first=0
	do it=1,dimbse
		first(stt(4,it)+1)=first(stt(4,it)+1)+1
	end do
	first(1)=1
	do ik=1,nk
		first(ik+1)=first(ik+1)+first(ik)
	end do
	fill=0
	do it=1,dimbse
		ik=stt(4,it)
		order(first(ik)+fill(ik))=it
		fill(ik)=fill(ik)+1
	end do

	!$omp parallel do private(ik,ig,iq,ir,it,ang,b) schedule(dynamic)
	do ik=1,nk
		if (first(ik+1) == first(ik)) cycle
		allocate(b(ff%norb,ff%norb))
		do ig=1,ng
			iq=gsel(ig)
			b=cmplx(0.0,0.0)
			do ir=1,ff%nr
				ang=dot_product(kpts(:,ik),ff%rcart(:,ir))
				b=b+cmplx(cos(ang),sin(ang))*ff%f(:,:,ir,iq)
			end do
			do it=first(ik),first(ik+1)-1
				ff%u(ig,order(it))=wg(ig)*dot_product(vector(:,stt(3,order(it)),ik), &
					matmul(b,vector(:,stt(2,order(it)),ik)))
			end do
		end do
		deallocate(b)
	end do
	!$omp end parallel do

	deallocate(gsel,wg,first,order,fill)
	ok=.true.

end subroutine ff_exchange_setup


function ff_cross(a,b)

	real(8),dimension(3),intent(in) :: a,b
	real(8),dimension(3) :: ff_cross

	ff_cross=(/ a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1) /)

end function ff_cross


subroutine ff_exciton_density(ff,wf,rho)

	! Density matrix elements of one exciton of the q-path BSE, Q the exciton momentum (electron at k+Q, hole at k):
	!
	!   rho(G) = <lambda| sum_{vck} <c k+Q| exp(i(Q+G).r) |v k> c^+_{ck+Q} c_{vk} |0> = sum_T wf(T)^* <c k+Q| exp(i(Q+G).r) |v k>,
	!
	! T = (v,c,k) of the exchange setup of this Q (ff_exchange_setup_q, ff_adopt_exchange) and wf the eigenvector of the BSE
	! Hamiltonian over the same T. rho(ff%ig0) is the strength with which a probe of momentum Q creates the exciton (G = 0,
	! the optical limit is rho/|Q|); the other entries are the local-field components. With the weights of the exchange
	! term, spinf v(Q+G) |rho(G)|^2 = |sum_T wf(T)^* U(G,T)|^2, summed over G, is the expectation value of the exchange term.

	type(ff_data),intent(in) :: ff
	complex,intent(in) :: wf(:)
	complex,intent(out) :: rho(:)

	integer :: ig

	rho=cmplx(0.0,0.0)
	if (.not. allocated(ff%u) .or. .not. allocated(ff%wx)) return
	do ig=1,min(ff%ng,size(rho))
		rho(ig)=dot_product(wf,ff%u(ig,:))/ff%wx(ig)
	end do

end subroutine ff_exciton_density


complex function ff_exchange_element(ff,i,j)

	! K^x(T_i,T_j) = sum_G U(G,T_i) U(G,T_j)^*

	type(ff_data),intent(in) :: ff
	integer,intent(in) :: i,j

	ff_exchange_element=dot_product(ff%u(:,j),ff%u(:,i))

end function ff_exchange_element


end module bse_formfactor
