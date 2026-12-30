! the position table used by berryct2, from BSE_CENTER_FILE (the same file and checks as the optics)
module berry_position
	use bse_q_optics
	use basis_set_subs, only: basis_t
	use hamiltonian_input_variables, only: ffactor
	implicit none
contains

subroutine berry_position_table(dft,filename,basis,w90basis,nvec,rvec,rlat,ovp,tau,npos,prv,pos)

	character(len=1),intent(in) :: dft
	character(len=70),intent(in) :: filename
	type(basis_t),intent(in) :: basis
	integer,intent(in) :: w90basis,nvec
	real,dimension(nvec,3),intent(in) :: rvec
	real,dimension(3,3),intent(in) :: rlat
	real,dimension(nvec,w90basis,w90basis),intent(in) :: ovp
	real,allocatable,intent(out) :: tau(:,:),prv(:,:)
	complex,allocatable,intent(out) :: pos(:,:,:,:)
	integer,intent(out) :: npos

	type(rmn_data) :: rmn
	real,allocatable :: dmat(:,:,:,:)
	logical :: ok
	character(len=256) :: message
	integer :: i,a

	allocate(tau(w90basis,3))
	tau = 0.0

	if (len_trim(filename) == 0) then
		if (dft .eq. "S") then
			write(*,*) 'The Berry curvature with DFT= S needs BSE_CENTER_FILE, the position matrix of the'
			write(*,*) 'basis (the *_r.dat written by the --rmatrix option of the interfaces).'
			stop 'BSE_CENTER_FILE is missing'
		end if
		write(*,*) 'WARNING: Berry curvature without BSE_CENTER_FILE (the Wannier position matrix): the'
		write(*,*) 'positions of the Wannier functions are neglected and the values are only approximate.'
		npos = 0
		allocate(prv(0,3),pos(0,w90basis,w90basis,3))
		return
	end if

	call rmn_center_setup(trim(filename),dft,w90basis,rmn,ok,message)
	if (.not. ok) then
		write(*,*) trim(message)
		stop 'Unable to read BSE_CENTER_FILE'
	end if
	call rmn_degeneracy(rmn,nvec,rvec,rlat,ffactor)

	if (dft .eq. "S") then
		tau = basis%pos
		allocate(dmat(nvec,w90basis,w90basis,3))
		call rmn_dfts_dipoles(rmn,w90basis,nvec,rvec,rlat,ovp,tau,dmat,ok,message)
		if (.not. ok) then
			write(*,*) trim(message)
			stop 'Unable to build the DFT=S orbital dipoles'
		end if
		npos = nvec
		allocate(prv(npos,3),pos(npos,w90basis,w90basis,3))
		prv = rvec
		pos = dmat
	else
		npos = rmn%nrpts
		allocate(prv(npos,3),pos(npos,w90basis,w90basis,3))
		do i=1,npos
			prv(i,:) = rmn%rvec(1,i)*rlat(1,:) + rmn%rvec(2,i)*rlat(2,:) + rmn%rvec(3,i)*rlat(3,:)
			do a=1,3
				pos(i,:,:,a) = rmn%rmn(a,:,:,i)
			end do
		end do
	end if

	call rmn_destroy(rmn)

end subroutine berry_position_table

! Chern numbers of the occupied bands on the full mesh of monhkhorst_pack, from the link variables of Fukui, Hatsugai and
! Suzuki (J. Phys. Soc. Jpn. 74, 1674 (2005)): integers on any mesh with a gap at every k point, without the position matrix.
! One number per plane of two reciprocal vectors with more than one point, averaged over the third one.
! occ(basis,band,k) are the occupied states, with the phase convention exp(ik.R): periodic in k.
subroutine berry_chern(filename,dft,ngrid,nk,nocp,w90basis,nvec,rvec,ovp,kpts,occ)
	use mpi_kdist

	character(len=*),intent(in) :: filename
	character(len=1),intent(in) :: dft
	integer,intent(in) :: ngrid(3),nk,nocp,w90basis,nvec
	real,dimension(nvec,3),intent(in) :: rvec
	real,dimension(nvec,w90basis,w90basis),intent(in) :: ovp
	real,dimension(nk,3),intent(in) :: kpts
	complex,dimension(w90basis,nocp,nk),intent(in) :: occ

	real(kind=8),parameter :: pi=acos(-1.d0)
	real(kind=8) :: link(3,nk),flux,total,largest
	complex :: m(nocp,nocp),bra(w90basis,nocp),d
	complex,allocatable :: s(:,:)
	integer :: ipiv(nocp),next(3,nk),i,j,l,k,a,b,n,info,kfirst,klast

	k=0
	do i=0,ngrid(1)-1
		do j=0,ngrid(2)-1
			do l=0,ngrid(3)-1
				k=k+1
				next(1,k)=(mod(i+1,ngrid(1))*ngrid(2)+j)*ngrid(3)+l+1
				next(2,k)=(i*ngrid(2)+mod(j+1,ngrid(2)))*ngrid(3)+l+1
				next(3,k)=(i*ngrid(2)+j)*ngrid(3)+mod(l+1,ngrid(3))+1
			end do
		end do
	end do

	! phase of det <u_m(k)|u_n(k+b_a/n_a)>
	link=0.d0
	call kdist_range(nk,kfirst,klast)
	!$omp parallel do default(shared) private(k,a,n,m,bra,d,s,ipiv,info)
	do k=kfirst,klast
		bra=occ(:,:,k)
		if (dft .eq. "S") then
			allocate(s(w90basis,w90basis))
			call overlap(w90basis,nvec,rvec,ovp,kpts(k,1),kpts(k,2),kpts(k,3),s)
			bra=matmul(s,bra)
			deallocate(s)
		end if
		do a=1,3
			m=matmul(conjg(transpose(bra)),occ(:,:,next(a,k)))
			call cgetrf(nocp,nocp,m,nocp,ipiv,info)
			d=cmplx(1.0,0.0)
			do n=1,nocp
				if (abs(m(n,n)) .gt. 0.0) d=d*m(n,n)/abs(m(n,n))
				if (ipiv(n) .ne. n) d=-d
			end do
			link(a,k)=atan2(aimag(d),real(d))
		end do
	end do
	!$omp end parallel do
	call kdist_sum_d(link,size(link))

	if (.not. kdist_root()) return
	open(unit=301,file=filename,status='unknown')
	write(301,'(A)') '# Chern number of the occupied bands (NP: of one spin), averaged over the third direction'
	write(301,'(A,3(1X,I0))') '# Monkhorst-Pack mesh:',ngrid
	write(301,'(A)') '# plane, Chern number, largest phase of a mesh cell / pi (close to 1: use a denser mesh)'
	do l=3,1,-1
		a=mod(l,3)+1
		b=mod(a,3)+1
		if (ngrid(a) .lt. 2 .or. ngrid(b) .lt. 2) cycle
		total=0.d0
		largest=0.d0
		do k=1,nk
			flux=link(a,k)+link(b,next(a,k))-link(a,next(b,k))-link(b,k)
			flux=flux-2.d0*pi*anint(flux/(2.d0*pi))
			total=total-flux
			largest=max(largest,abs(flux))
		end do
		write(301,'(2(A,I0),2F12.5)') 'b',a,'-b',b,total/(2.d0*pi*ngrid(l)),largest/pi
	end do
	close(301)

end subroutine berry_chern

end module berry_position

! Berry curvature of the occupied bands at one k point:
!   b_ab = sum_{n occ, i empty} 2 M_a(n,i) M_b(n,i)^* / (E_n - E_i)^2
! with the interband velocity matrix element
!   DFT= "W": M = <n| dH/dk - i [A,H] |i>,  A(k) = sum_R exp(ik.R) <0|r|R>  (position matrix, BSE_CENTER_FILE)
!   DFT= "S": M = <n| dH/dk - (E_n+E_i)/2 dS/dk - i (E_i-E_n) D(k) |i>, dH/dk and dS/dk in the atomic gauge
!             (hlm_s, orbital centres tau), D the dipoles between basis orbitals (rmn_dfts_dipoles)
! pos(npos,:,:,3) is the R-space table of A (DFT=W) or D (DFT=S) on the lattice vectors prv; npos = 0: without
! it (DFT=W only, approximate). energias: the eigenvalues given by eigsys without scissor; eshift = efermi +
! fermishift restores the energy reference of the input Hamiltonian, needed by the dS/dk term.
subroutine berryct2(dft,systype,exc,mag,eshift,nocp,kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		  ihopmatrices,ovp,tau,npos,prv,pos,energias,autovetores,bxy,bxz,byz)

	implicit none

	character(len=1) :: dft
	character(len=4) :: systype
	real :: exc,eshift,kx,ky,kz
	real,dimension(3) :: mag
	integer :: nocp,w90basis,nvec,npos
	integer,dimension(nvec) :: ffactor
	real,dimension(3,3) :: rlat
	real,dimension(nvec,3) :: rvec
	real,dimension(nvec,w90basis,w90basis) :: hopmatrices,ihopmatrices,ovp
	real,dimension(w90basis,3) :: tau
	real,dimension(npos,3) :: prv
	complex,dimension(npos,w90basis,w90basis,3) :: pos
	real,dimension(w90basis) :: energias
	complex,dimension(w90basis,w90basis) :: autovetores !(band,basis function)
	complex :: bxy,bxz,byz

	integer :: n,i,j,a
	real :: ebar,berryaux,phase
	complex :: res,ph
	complex,dimension(3) :: v
	complex,dimension(w90basis) :: vn,vi
	complex,allocatable,dimension(:,:,:) :: dh,ds,pk
	complex,allocatable,dimension(:,:) :: dexc

	allocate(dh(w90basis,w90basis,3))

	if (dft .eq. "S") then

		allocate(ds(w90basis,w90basis,3))
		call hlm_s(kx,ky,kz,w90basis,nvec,rvec,hopmatrices,ihopmatrices,ovp,tau,&
			   dh(:,:,1),dh(:,:,2),dh(:,:,3),ds(:,:,1),ds(:,:,2),ds(:,:,3))

		!the exchange field is linear in S(k), so it also contributes to dH/dk
		if (abs(exc) .gt. 0.0) then
			allocate(dexc(w90basis,w90basis))
			do a=1,3
				call spin_exchange(w90basis,dft,systype,exc,mag,ds(:,:,a),dexc)
				dh(:,:,a) = dh(:,:,a) + dexc
			end do
		end if

	else

		call hlm(kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
			 ihopmatrices,dh(:,:,1),dh(:,:,2),dh(:,:,3))

	end if

	if (npos .gt. 0) then
		allocate(pk(w90basis,w90basis,3))
		pk = 0.0
		do j=1,npos
			phase = kx*prv(j,1)+ky*prv(j,2)+kz*prv(j,3)
			ph = cmplx(cos(phase),sin(phase))
			pk = pk + ph*pos(j,:,:,:)
		end do
	end if

	bxy=cmplx(0.0,0.0)
	bxz=cmplx(0.0,0.0)
	byz=cmplx(0.0,0.0)

	do n=1,nocp

		vn = autovetores(n,:)

		do i=nocp+1,w90basis

			if (abs(1.0/(energias(i)-energias(n))) .gt. huge(1.0) ) cycle

			vi = autovetores(i,:)
			ebar = 0.5*(energias(i)+energias(n)) + eshift

			do a=1,3

				call sandwich(w90basis,vn,dh(:,:,a),vi,v(a))

				if (dft .eq. "S") then
					call sandwich(w90basis,vn,ds(:,:,a),vi,res)
					v(a) = v(a) - ebar*res
				end if

				if (npos .gt. 0) then
					call sandwich(w90basis,vn,pk(:,:,a),vi,res)
					v(a) = v(a) - cmplx(0.0,energias(i)-energias(n))*res
				end if

			end do

			berryaux = (energias(n)-energias(i))**2
			bxy = bxy - 2.*((v(1)*conjg(v(2)))/berryaux)
			bxz = bxz - 2.*((v(1)*conjg(v(3)))/berryaux)
			byz = byz - 2.*((v(2)*conjg(v(3)))/berryaux)

		end do
	end do

end subroutine berryct2

