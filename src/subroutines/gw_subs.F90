function enocp(fermishift,en)

	implicit none
	
	real :: enocp,fermishift,en
	
	if (en .gt. fermishift) then
	
		enocp = 0.0
	
	else
	
		enocp = 1.0
	
	end if


end function





subroutine w0coul(qpt,nomega,rlat,ngrid,nk,coultype,ediel,tolr,pol,vqa,w0)  !given W0 (Coulomb interaction) for a given q for all w-freq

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
	
	real :: gw_vq
	
	v0 = 0.0
	
	vq= gw_vq(coultype,qpt,v0,ediel,rlat,ngrid,tolr)
	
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
function gw_vq(coultype,kpt1,kpt2,ediel,rlat,ngrid,tolr) result(vq)

	implicit none

	character(len=5) :: coultype
	real,dimension(3) :: kpt1,kpt2,ediel
	real,dimension(3,3) :: rlat
	integer,dimension(3) :: ngrid
	real :: tolr
	real :: vq

	real :: vcoulgw,v3dielgw,vcoulgwt,vcoulgwt2,v3davggw

	select case (coultype)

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

	case default

		write(*,*) "Wrong COULOMB_POT_GW: "//trim(coultype)//" (GW accepts V3D, V3DA, V3DT, V3DT2, V3DL)"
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

! fit of Wc(z) = v**2 Pi/(1 - v Pi) to sum_p 2 om_p r_p/(z**2 - om_p**2), from Pi at the
! 2n points z (MPA, Phys. Rev. B 104, 115157); scale is the energy range of the points
subroutine gw_mpa_fit(n,z,v,pi,scale,om,r,info)

	implicit none

	integer,intent(in) :: n
	complex,intent(in) :: z(2*n)
	real(kind=8),intent(in) :: v,scale
	complex(kind=8),intent(in) :: pi(2*n)
	complex,intent(out) :: om(n),r(n)
	integer,intent(out) :: info

	integer :: i,k,rank,nm
	complex(kind=8) :: x(2*n),y(2*n),a(2*n,2*n),b(2*n),c(n,n),root(n),dum(1,1)
	complex(kind=8) :: work(10*n+10)
	real(kind=8) :: sv(2*n),rwork(10*n+10)

	om = (1.0,0.0)
	r = (0.0,0.0)
	nm = 2*n

	do i=1,nm
		x(i) = (cmplx(z(i),kind=8)/scale)**2
		y(i) = v*v*pi(i)/(1d0-v*pi(i))
	end do

	! Wc(x) = P(x)/Q(x), Q monic of degree n: linear system for both sets of coefficients
	do i=1,nm
		do k=1,n
			a(i,k) = x(i)**(k-1)
			a(i,n+k) = -y(i)*x(i)**(k-1)
		end do
		b(i) = y(i)*x(i)**n
	end do
	call zgelss(nm,nm,1,a,nm,b,nm,sv,-1d0,rank,work,size(work),rwork,info)
	if (info .ne. 0) return

	! poles: roots of Q, from its companion matrix
	c = 0d0
	do k=2,n
		c(k,k-1) = 1d0
	end do
	do k=1,n
		c(k,n) = -b(n+k)
	end do
	call zgeev('N','N',n,c,n,root,dum,1,dum,1,work,size(work),rwork,info)
	if (info .ne. 0) return

	do k=1,n
		root(k) = root(k)*scale**2
		! physical poles have Re(om**2) > 0 and decay in time
		if (dble(root(k)) .lt. 0d0) root(k) = cmplx(-dble(root(k)),dimag(root(k)),8)
		root(k) = sqrt(root(k))
		if (dimag(root(k)) .gt. 0d0) root(k) = conjg(root(k))
	end do

	! residues: least squares on all the points
	do i=1,nm
		do k=1,n
			a(i,k) = 2d0*root(k)/(cmplx(z(i),kind=8)**2-root(k)**2)
		end do
		b(i) = y(i)
	end do
	call zgelss(nm,n,1,a,nm,b,nm,sv,-1d0,rank,work,size(work),rwork,info)
	if (info .ne. 0) return

	do k=1,n
		if (.not. (abs(b(k)) .lt. huge(1.0))) then
			info = 1
			r = (0.0,0.0)
			return
		end if
		om(k) = cmplx(root(k))
		r(k) = cmplx(b(k))
	end do

end subroutine gw_mpa_fit

! correlation self-energy of one pole and the derivative of its real part with respect to en,
! with the same sign of the weight as the full and ppm branches
subroutine gw_pole_self(fermishift,en,em,om,r,eta,s,ds)

	implicit none

	real,intent(in) :: fermishift,en,em,eta
	complex,intent(in) :: om,r
	complex(kind=8),intent(out) :: s
	real(kind=8),intent(out) :: ds
	complex(kind=8) :: d,w

	if (em .gt. fermishift) then
		w = cmplx(r,kind=8)
		d = cmplx(en-em,eta,8) - cmplx(om,kind=8)
	else
		w = conjg(cmplx(r,kind=8))
		d = cmplx(en-em,eta,8) + conjg(cmplx(om,kind=8))
	end if

	s = -w/d
	ds = dble(w/(d*d))

end subroutine gw_pole_self
