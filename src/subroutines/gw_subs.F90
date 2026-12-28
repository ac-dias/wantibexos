function enocp(fermishift,en)

	implicit none
	
	real :: enocp,fermishift,en
	
	if (en .gt. fermishift) then
	
		enocp = 0.0
	
	else
	
		enocp = 1.0
	
	end if


end function





subroutine w0coul(qpt,nomega,rlat,ngrid,nk,coultype,ediel,lc,ez,w,r0,tolr,pol,vqa,w0)  !given W0 (Coulomb interaction) for a given q for all w-freq

	implicit none
	integer :: nomega,i
	real,dimension(3,3) :: rlat
	integer,dimension(3) :: ngrid
	integer :: nk
	real,dimension(3) :: qpt,v0
	character(len=5) :: coultype
	complex,dimension(nomega) :: pol,w0
	real,dimension(nomega) :: vqa
	real :: vq
	real :: tolr
	real,dimension(3) :: ediel
	real :: lc,ez,w,r0
	
	real :: v2dkgw,vcoulgw,v3dielgw,v2dgw,v2dielgw,v2dtgw,vcoulgwt
	real :: v0dtgw,v2dt2gw,v2drkgw,v2dohonogw,v1dtgw,v1dgw,v1dielgw
	real :: v3davggw,v2dtavggw
	
	v0 = 0.0
	
	select case (coultype)

	case("V2DK")

		vq= v2dkgw(qpt,v0,ediel,rlat,ngrid,lc,tolr)

	case("V3D")

		vq= vcoulgw(qpt,v0,rlat,ngrid,tolr)
		
	case("V3DA")

		vq= v3davggw(qpt,v0,ngrid,rlat,tolr)		
		
	case("V3DT")

		vq= vcoulgwt(qpt,v0,rlat,ngrid,tolr)		

	case("V3DL")

		vq= v3dielgw(qpt,v0,ediel,rlat,ngrid,tolr)
		
	case("V2D")

		vq= v2dgw(qpt,v0,rlat,ngrid,tolr)

	case("V2DL")

		vq= v2dielgw(qpt,v0,ediel,rlat,ngrid,tolr)		

	case("V2DT")

		vq= v2dtgw(qpt,v0,ngrid,rlat,tolr)
		
	case("V2DTA")

		vq= v2dtavggw(qpt,v0,ngrid,rlat,tolr)		

	case("V2DT2")

		vq= v2dt2gw(qpt,v0,ngrid,rlat,lc,tolr)
		
	case("V2DOH")

		vq= v2dohonogw(qpt,v0,ngrid,rlat,ediel,w,ez,tolr)
		
	case("V2DRK")

		vq= v2drkgw(qpt,v0,ngrid,rlat,ediel,lc,ez,w,r0,tolr)
		
	case("V1D")
	
		vq= v1dgw(qpt,v0,ngrid,rlat,lc,tolr)
		
		
	case("V1DL")
	
		vq= v1dielgw(qpt,v0,ngrid,rlat,lc,ediel,tolr)
						
		
	case("V1DT")
	
		vq= v1dtgw(qpt,v0,ngrid,rlat,tolr,lc)	
				

	case("V0DT")

		vq= v0dtgw(qpt,v0,ngrid,rlat,tolr)

	case default

		write(*,*) "Wrong Coulomb Potential"
		STOP

	end select
	
	do i=1,nomega
	
		vqa(i) = vq
		w0(i) = (vq)/(1.0-(vq*pol(i)))
		!w0(i) = pol(i)
	
	end do


end subroutine w0coul



function auxself1(fermishift,en,em,omega,eta)

	implicit none
	complex :: auxself1
	real :: fermishift,en,em,omega,eta
	
	real :: fmkq
	complex :: aux1,aux2
	
	if (em .gt. fermishift) then
	
		fmkq = 0.0
	
	else 
	
		fmkq = 1.0
	end if
	
	aux1 = (1.0 - fmkq)/(en-(em+omega)+eta*cmplx(0.0,1.0))
	aux2 = (fmkq)/(en-(em-omega)+eta*cmplx(0.0,1.0))	

	auxself1 = aux1+aux2

end function

function auxself2(fermishift,en,em,omega,eta)

	implicit none
	real :: auxself2
	real :: fermishift,en,em,omega,eta
	
	real :: fmkq
	real :: xp,xm,etasqr
	real :: aux1,aux2,aux3,aux4
	
	if (em .gt. fermishift) then
	
		fmkq = 0.0
	
	else 
	
		fmkq = 1.0
	end if
	
	etasqr = eta*eta
	xp = en - em + omega		
	xm = en - em - omega
	
	aux1 = ((xm*xm)+(etasqr))*((xm*xm)+(etasqr))
	aux2 = ((xp*xp)+(etasqr))*((xp*xp)+(etasqr))
	
	aux3 = (1.0-fmkq)*(etasqr-(xm*xm))
	aux4 = (fmkq)*(etasqr-(xp*xp))
	
	auxself2 = (aux3/aux1) + (aux4/aux2)	

end function




subroutine selfavg(nqpt,w90basis,selfx,selfc,znk,selfxavg,selfcavg,znkavg)

	implicit none
	
	integer :: i,j
	integer :: nqpt,w90basis
	
	real,dimension(w90basis,nqpt) :: selfx,znk
	complex,dimension(w90basis,nqpt) :: selfc
	
	real,dimension(w90basis) :: selfxavg,znkavg
	complex,dimension(w90basis) :: selfcavg
	
	real :: aux
	
	aux = 1.0/real(nqpt)
	
	selfxavg = 0.0
	selfcavg = 0.0
	znkavg = 0.0
	
	do i=1,w90basis
	 do j=1,nqpt
	 
	 	selfxavg(i) = selfxavg(i) + aux*selfx(i,j)
	 	selfcavg(i) = selfcavg(i) + aux*selfc(i,j)
	 	znkavg(i) = znkavg(i) + aux*znk(i,j)	 		 
	 end do
	end do
	


end subroutine selfavg

! energies on the two meshes that hold k+k' and k-k', and the index of each pair in them.
! With k = blat.(i/n + shift): k-k' falls on the unshifted mesh and k+k' on the mesh shifted
! by 2*shift (both are the k mesh itself when shift=0), up to a reciprocal lattice vector,
! which does not change the energies: 2*nk diagonalizations instead of 2*nk**2
subroutine gw_pair_energies(nthreads,dft,exc,nocpf,fermishift,mag,ngrid,mshift,nk,peig,meig,ipq,imq)

	use omp_lib
	use hamiltonian_input_variables

	implicit none

	integer :: nthreads,nocpf,nk
	character(len=1) :: dft
	real :: exc,fermishift
	real,dimension(3) :: mag,mshift
	integer,dimension(3) :: ngrid
	real,dimension(nk,w90basis) :: peig,meig
	integer,dimension(nk,nk) :: ipq,imq

	integer :: i,j,nocpq
	integer,dimension(3) :: a,b
	real,dimension(nk,3) :: pkpt,mkpt
	real,dimension(w90basis) :: eaux
	complex,dimension(w90basis,w90basis) :: vaux

	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),2.0*mshift,rlat(1,:),rlat(2,:),rlat(3,:),pkpt)
	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),0.0*mshift,rlat(1,:),rlat(2,:),rlat(3,:),mkpt)

	! index of the mesh point, in the loop order of monhkhorst_pack (third direction fastest)
	do j=1,nk
		b = (/ (j-1)/(ngrid(2)*ngrid(3)), mod((j-1)/ngrid(3),ngrid(2)), mod(j-1,ngrid(3)) /)
		do i=1,nk
			a = (/ (i-1)/(ngrid(2)*ngrid(3)), mod((i-1)/ngrid(3),ngrid(2)), mod(i-1,ngrid(3)) /)
			ipq(i,j) = dot_product(modulo(a+b,ngrid),(/ ngrid(2)*ngrid(3), ngrid(3), 1 /)) + 1
			imq(i,j) = dot_product(modulo(a-b,ngrid),(/ ngrid(2)*ngrid(3), ngrid(3), 1 /)) + 1
		end do
	end do

	!$omp parallel do default(shared) private(i,j,nocpq,eaux,vaux)
	do i=1,2*nk

#ifdef MKL
		call MKL_SET_NUM_THREADS(1)
#endif
#ifdef AOCL
		call bli_thread_set_num_threads(1)
#endif
#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(1)
#endif
		j = modulo(i-1,nk) + 1
		if (i .le. nk) then
			call eigsys(nthreads,dft,systype,scs,exc,nocpq,ffactor,pkpt(j,1),pkpt(j,2),pkpt(j,3),w90basis,nvec,&
				    rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,eaux,vaux,nocpf,fermishift,mag)
			peig(j,:) = eaux
		else
			call eigsys(nthreads,dft,systype,scs,exc,nocpq,ffactor,mkpt(j,1),mkpt(j,2),mkpt(j,3),w90basis,nvec,&
				    rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,eaux,vaux,nocpf,fermishift,mag)
			meig(j,:) = eaux
		end if
#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif
#ifdef AOCL
		call bli_thread_set_num_threads(nthreads)
#endif
#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
#endif
	end do
	!$omp end parallel do

end subroutine gw_pair_energies

! bare Coulomb potential of COULOMB_POT_GW= between two k points
function gw_vq(coultype,kpt1,kpt2,ediel,rlat,ngrid,lc,ez,w,r0,tolr) result(vq)

	implicit none

	character(len=5) :: coultype
	real,dimension(3) :: kpt1,kpt2,ediel
	real,dimension(3,3) :: rlat
	integer,dimension(3) :: ngrid
	real :: lc,ez,w,r0,tolr
	real :: vq

	real :: v2dkgw,vcoulgw,v3dielgw,v2dgw,v2dielgw,v2dtgw,vcoulgwt,vcoulgwt2
	real :: v0dtgw,v2dt2gw,v2drkgw,v2dohonogw,v1dtgw,v1dgw,v1dielgw,v3davggw,v2dtavggw

	select case (coultype)

	case("V2DK")

		vq= v2dkgw(kpt1,kpt2,ediel,rlat,ngrid,lc,tolr)

	case("V3D")

		vq= vcoulgw(kpt1,kpt2,rlat,ngrid,tolr)
		
	case("V3DA")

		vq= v3davggw(kpt1,kpt2,ngrid,rlat,tolr)		

	case("V3DT")

		vq= vcoulgwt(kpt1,kpt2,rlat,ngrid,tolr)
		
	case("V3DT2")

		vq= vcoulgwt2(kpt1,kpt2,rlat,ngrid,tolr)			

	case("V3DL")

		vq= v3dielgw(kpt1,kpt2,ediel,rlat,ngrid,tolr)
		
	case("V2D")

		vq= v2dgw(kpt1,kpt2,rlat,ngrid,tolr)

	case("V2DL")

		vq= v2dielgw(kpt1,kpt2,ediel,rlat,ngrid,tolr)		

	case("V2DT")

		vq= v2dtgw(kpt1,kpt2,ngrid,rlat,tolr)
		
	case("V2DTA")

		vq= v2dtavggw(kpt1,kpt2,ngrid,rlat,tolr)		

	case("V2DT2")

		vq= v2dt2gw(kpt1,kpt2,ngrid,rlat,lc,tolr)
		
	case("V2DOH")

		vq= v2dohonogw(kpt1,kpt2,ngrid,rlat,ediel,w,ez,tolr)
		
	case("V2DRK")

		vq= v2drkgw(kpt1,kpt2,ngrid,rlat,ediel,lc,ez,w,r0,tolr)
		
	case("V1D")
	
		vq= v1dgw(kpt1,kpt2,ngrid,rlat,lc,tolr)
		
		
	case("V1DL")
	
		vq= v1dielgw(kpt1,kpt2,ngrid,rlat,lc,ediel,tolr)		
		
	case("V1DT")
	
		vq= v1dtgw(kpt1,kpt2,ngrid,rlat,tolr,lc)	
				

	case("V0DT")

		vq= v0dtgw(kpt1,kpt2,ngrid,rlat,tolr)

	case default

		write(*,*) "Wrong Coulomb Potential"
		STOP

	end select

end function gw_vq

! squared overlaps m(n,l,k) = |<n kpt(i)|l kpt(k)>|**2 for every k, from the eigenvectors
! vec(orbital,band,k); DFT=S: with (S(kpt(i))+S(kpt(k)))/2, svec = S(k) vec
subroutine gw_overlap_row(dft,n,nk,i,vec,svec,m)

	implicit none

	character(len=1) :: dft
	integer :: n,nk,i,k
	complex,dimension(n,n,nk) :: vec
	complex,dimension(n,n,*) :: svec
	real,dimension(n,n,nk) :: m
	complex,allocatable,dimension(:,:) :: a
	complex,parameter :: one=(1.0,0.0),half=(0.5,0.0),zero=(0.0,0.0)

	allocate(a(n,n))

	do k=1,nk
		if (dft .eq. "S") then
			call cgemm('C','N',n,n,n,half,svec(1,1,i),n,vec(1,1,k),n,zero,a,n)
			call cgemm('C','N',n,n,n,half,vec(1,1,i),n,svec(1,1,k),n,one,a,n)
		else
			call cgemm('C','N',n,n,n,one,vec(1,1,i),n,vec(1,1,k),n,zero,a,n)
		end if
		m(:,:,k) = real(a)**2 + aimag(a)**2
	end do

end subroutine gw_overlap_row

! BLAS threads inside and outside the OpenMP loops of the GW
subroutine gw_blas_threads(n)

	implicit none

	integer :: n

#ifdef MKL
	call MKL_SET_NUM_THREADS(n)
#endif
#ifdef AOCL
	call bli_thread_set_num_threads(n)
#endif
#ifdef OPENBLAS
	call OPENBLAS_SET_NUM_THREADS(n)
#endif

end subroutine gw_blas_threads
