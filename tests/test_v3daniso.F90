program test_v3daniso
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	use bse_formfactor, only: ff_data
	use bse_q_optics, only: rmn_data
	implicit none
	character(10),parameter :: pot='V3DANISO'
	real,parameter :: pi=acos(-1.),tol=1.e-6,zero(3)=0.,temperature=3000.
	real,external :: v3daniso,v3davg,fermidisteh
	complex,external :: matrizelbse,matrizelbsetemp,matrizelbsekq,matrizelbsekqtemp
	type(ff_data) :: ff
	type(rmn_data) :: rmn
	integer :: i,grid(3),s1(4),s2(4)
	real :: lat(3,3),ed(3),k(3),kp(3),q(4),pref,v0,values(32),w1,w2,expected
	real :: centers(3,2),rvec(1,3)
	complex :: c(2),v(2),sk(2,2),phase1(2),phase2(2),got,want

	grid=[5,5,6]
	lat=0.
	lat(1,1)=4.
	lat(2,2)=5.
	lat(3,3)=6.
	pref=-180.9512/(120*product(grid))
	ed=[2.,3.5,6.]
	do i=1,3
		k=0.
		k(i)=0.25
		call check(v3daniso(k,zero,ed,lat,grid,tol),pref/(ed(i)*.25**2),'Cartesian axis')
	end do
	k=[.25,.125,.375]
	kp=[.125,.375,0.]
	expected=pref/(2.*.125**2+3.5*.25**2+6.*.375**2)
	call check(v3daniso(k,kp,ed,lat,grid,tol),expected,'mixed transfer')
	call check(v3daniso(kp,k,ed,lat,grid,tol),expected,'even in q')
	call check(v3daniso(k,kp,[4.,4.,4.],lat,grid,tol),v3davg(k,kp,4.,lat,grid,tol),'isotropic q/=0')

	! First evaluation on concurrent threads, then change only the tensor.
	!$omp parallel do num_threads(4)
	do i=1,size(values)
		values(i)=v3daniso(zero,zero,ed,lat,grid,tol)
	end do
	!$omp end parallel do
	v0=pref*box_average(ed)
	do i=1,size(values)
		call check(values(i),v0,'threaded q=0')
	end do
	call check(v3daniso(zero,zero,[1.,1.,100.],lat,grid,tol),pref*box_average([1.,1.,100.]),'strong anisotropy')
	call check(v3daniso(zero,zero,[4.,4.,4.],lat,grid,tol),v3davg(zero,zero,4.,lat,grid,tol),'isotropic q=0')
	call check(v3daniso(zero,zero,ed,lat,2*grid,tol),v0/2,'mesh refinement')
	call check(v3daniso(zero,zero,ed,2*lat,grid,tol),v0/2,'lattice scaling')
	call check(v3daniso([1.e-8,0.,0.],zero,ed,lat,grid,tol),v0,'KTOL and cache')

	c=[1.,0.]
	v=[0.,1.]
	sk=0.
	sk(1,1)=1.
	sk(2,2)=1.
	centers=0.
	rvec=0.
	phase1=1.
	phase2=1.
	s1=[1,1,2,1]
	s2=[2,1,2,2]
	got=matrizelbsetemp(pot,tol,2,ed,0.,1.,0.,0.,grid,lat,s1,2.,-1.,c,v,zero,s1,2.,-1.,c,v,zero, &
		temperature,'W',1,rvec,sk,sk,.false.,phase1,phase2,.false.,rmn,centers,ff)
	call check(real(got),3.+v0*fermidisteh(2.,-1.,temperature),'thermal optical diagonal')

	! Rotated square, b1=(1,1,0), b2=(-1,1,0). At the boundary the two
	! shortest images (.75,.25,0), (-.25,-.75,0) have distinct W and phases.
	lat(1,:)=[pi,pi,0.]
	lat(2,:)=[-pi,pi,0.]
	lat(3,:)=[0.,0.,5.]
	grid=4
	ed=[2.,6.,4.]
	k=[.75,.25,0.]
	q=[0.,.2,0.,0.]
	pref=-180.9512/(10*pi**2*product(grid))
	w1=pref/1.5
	w2=pref/3.5
	centers(1,1)=1.2
	phase1(1)=exp(cmplx(0.,.75*1.2))
	want=(w1*phase1(1)+w2*exp(cmplx(0.,-.25*1.2)))/2
	got=matrizelbse(pot,tol,2,ed,0.,1.,0.,0.,grid,lat,s1,2.,-1.,c,v,k,s2,2.,-1.,c,v,zero, &
		'W',1,rvec,sk,sk,.true.,phase1,phase2,.false.,rmn,centers,ff)
	call check(real(got),real(want),'optical boundary real')
	call check(aimag(got),aimag(want),'optical boundary imaginary')
	got=matrizelbsekq(pot,tol,2,ed,0.,1.,0.,0.,grid,q,lat,s1,2.,-1.,c,v,k,s2,2.,-1.,c,v,zero, &
		'W',1,rvec,sk,sk,sk,sk,.true.,centers,ff)
	call check(real(got),real(want),'finite-Q boundary real')
	call check(aimag(got),aimag(want),'finite-Q boundary imaginary')
	got=matrizelbsekq(pot,tol,2,ed,0.,1.,0.,0.,grid,q,lat,s1,2.,-1.,c,v,k,s2,2.,-1.,c,v,zero, &
		'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
	call check(real(got),(w1+w2)/2,'finite-Q without phases')

	! Mixed states give nonzero exchange, which must stay bare.
	c=1./sqrt(2.)
	v=[c(1),-c(2)]
	expected=(w1*cos(.75*.6)**2+w2*cos(.25*.6)**2)/2-pref/.2**2*sin(.2*.6)**2
	got=matrizelbsekqtemp(pot,tol,2,ed,0.,1.,0.,0.,grid,q,lat,s1,2.,-1.,c,v,k,s2,2.,-1.,c,v,zero, &
		temperature,'W',1,rvec,sk,sk,sk,sk,.true.,centers,ff)
	call check(real(got),expected*fermidisteh(2.,-1.,temperature),'thermal finite-Q bare exchange')
	print *, 'v3daniso: PASS'

contains
	subroutine check(actual,reference,label)
		real,intent(in) :: actual,reference
		character(*),intent(in) :: label
		if (.not.ieee_is_finite(actual).or.abs(actual-reference)>3.e-6*abs(reference)) then
			print *, 'FAIL ',label,actual,reference
			stop 1
		end if
	end subroutine

	real function box_average(eps)
		! Independent reference in p_i=sqrt(eps_i)*q_i. The divergence
		! of p/|p|^2 is 1/|p|^2. On each box face integrate one coordinate
		! analytically and use a midpoint rule for the remaining coordinate.
		real,intent(in) :: eps(3)
		real(8) :: h(3),a,b,d,total
		integer,parameter :: n=10000
		integer :: j,m
		h=acos(-1.d0)*sqrt(dble(eps))/([4.d0,5.d0,6.d0]*grid)
		total=0
		do j=1,3
			a=h(j)
			b=h(mod(j,3)+1)
			do m=1,n
				d=hypot(a,b*(m-.5d0)/n)
				total=total+a*b*atan(h(mod(j+1,3)+1)/d)/d
			end do
		end do
		box_average=real(total/(n*product(h)))
	end function
end program test_v3daniso
