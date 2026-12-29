! the position table used by berryct2, from BSE_CENTER_FILE (the same file and checks as the optics)
module berry_position
	use bse_q_optics
	use basis_set_subs, only: basis_t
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


subroutine berryct(nocp,kx,ky,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		  ihopmatrices,efermi,energias,autovetores,nthread,gammas,berry)
		   

	implicit none

	integer :: nthread

	real :: kx,ky,kz,ezz
	integer :: nocp,w90basis
	integer :: nvec
	integer :: n,i,j

	real,parameter :: ktol = 0.001

	integer,dimension(nvec) :: ffactor

	real,dimension(3,3) :: rlat
	real,dimension(nvec,3) :: rvec

	integer :: nsite

	complex, dimension(w90basis,w90basis) :: hx,hy,hz
	complex, dimension(w90basis,w90basis) :: autovetores,autovetores2

	real,dimension(nvec,w90basis,w90basis) :: hopmatrices,ihopmatrices

	real, dimension(w90basis) :: energias,energias2

	!real,dimension(3) :: mag

	real :: efermi

	complex, dimension(w90basis) :: vflagx,vflagy
	complex, dimension(w90basis) :: vn,vm

	complex,dimension(w90basis) :: vx,vy

	complex,dimension(w90basis) :: vxa,vya
	complex, dimension(w90basis) :: vflagxa,vflagya
	complex, dimension(w90basis) :: vna,vma

	complex :: berry,berryf

	real:: gammas

	real :: berryaux


	
	call hlm(kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		 ihopmatrices,hx,hy,hz)
	

	berry=cmplx(0.,0.)

	do n=1,nocp,1
	

	do i=nocp+1,w90basis,1

	call vecconjg(autovetores(n,:),w90basis,vn)

	call matvec(hx,autovetores(i,:),w90basis,vflagx)

	call prodintsq(vn,vflagx,w90basis,vx(i))

	!write(*,*) vx(i)


	call vecconjg(autovetores(i,:),w90basis,vm)

	call matvec(hy,autovetores(n,:),w90basis,vflagy)

	call prodintsq(vm,vflagy,w90basis,vy(i))

	!write(*,*) vy(i)

	if (i == n) then

	berryf=0.


	else if (abs(energias(i)-energias(n)) .lt. 0.0001 ) then

	
	!call eigsys(nthread,kx+ktol,ky+ktol,w90basis,nvec,rlat1,rlat2,rlat3,rvec,hopmatrices,&
	!	   ihopmatrices,efermi,energias2,autovetores2)

	!call vecconjg(autovetores2(n,:),w90basis,vna)

	!call matvec(hx,autovetores2(i,:),w90basis,vflagxa)

	!call prodintsq(vna,vflagxa,w90basis,vxa(i))


	!call vecconjg(autovetores2(i,:),w90basis,vma)

	!call matvec(hy,autovetores2(n,:),w90basis,vflagya)

	!call prodintsq(vma,vflagya,w90basis,vya(i))


	!berryf=-2.*(((vxa(i))*vya(i))/((energias2(n)-energias2(i))**2+(gammas)**2))

	berryf=0.

	else
	
	berryaux= (energias(n)-energias(i))**2+(gammas)**2
	berryf=-2.*(((vx(i))*vy(i))/(berryaux))

	end if

	berry=berry+berryf

	end do

	end do



end subroutine berryct


subroutine berryc(n,nocp,kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		  ihopmatrices,efermi,energias,autovetores,nthread,gammas,berry)
		   

	implicit none

	integer :: nthread

	real :: kx,ky,kz,ezz
	integer :: nocp,w90basis
	integer :: nvec
	integer :: n,i,j

	real,parameter :: ktol = 0.001


	real,dimension(3,3) :: rlat
	real,dimension(nvec,3) :: rvec
	integer,dimension(nvec) :: ffactor
	integer :: nsite

	complex, dimension(w90basis,w90basis) :: hx,hy,hz
	complex, dimension(w90basis,w90basis) :: autovetores,autovetores2

	real,dimension(nvec,w90basis,w90basis) :: hopmatrices,ihopmatrices

	real, dimension(w90basis) :: energias,energias2

	!real,dimension(3) :: mag

	real :: efermi

	complex, dimension(w90basis) :: vflagx,vflagy
	complex, dimension(w90basis) :: vn,vm

	complex,dimension(w90basis) :: vx,vy

	complex,dimension(w90basis) :: vxa,vya
	complex, dimension(w90basis) :: vflagxa,vflagya
	complex, dimension(w90basis) :: vna,vma

	complex :: berry,berryf

	real:: gammas


	
	call hlm(kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		 ihopmatrices,hx,hy,hz)
	

	berry=cmplx(0.,0.)
	

	do i=nocp+1,w90basis,1

	call vecconjg(autovetores(n,:),w90basis,vn)

	call matvec(hx,autovetores(i,:),w90basis,vflagx)

	call prodintsq(vn,vflagx,w90basis,vx(i))

	!write(*,*) vx(i)


	call vecconjg(autovetores(i,:),w90basis,vm)

	call matvec(hy,autovetores(n,:),w90basis,vflagy)

	call prodintsq(vm,vflagy,w90basis,vy(i))

	!write(*,*) vy(i)

	if (i == n) then

	berryf=0.


	else if (abs(energias(i)-energias(n)) .lt. 0.0001 ) then

	
	!call eigsys(nthread,kx+ktol,ky+ktol,w90basis,nvec,rlat1,rlat2,rlat3,rvec,hopmatrices,&
	!	   ihopmatrices,efermi,energias2,autovetores2)

	!call vecconjg(autovetores2(n,:),w90basis,vna)

	!call matvec(hx,autovetores2(i,:),w90basis,vflagxa)

	!call prodintsq(vna,vflagxa,w90basis,vxa(i))


	!call vecconjg(autovetores2(i,:),w90basis,vma)

	!call matvec(hy,autovetores2(n,:),w90basis,vflagya)

	!call prodintsq(vma,vflagya,w90basis,vya(i))


	!berryf=-2.*(((vxa(i))*vya(i))/((energias2(n)-energias2(i))**2+(gammas)**2))

	berryf=0.

	else

	berryf=-2.*(((vx(i))*vy(i))/((energias(n)-energias(i))**2+(gammas)**2))

	end if

	berry=berry+berryf

	end do



end subroutine berryc



	

