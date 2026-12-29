! COULOMB_POT= V1D and V1DL: exp(x) E1(x) with x=(lc q)^2, the same from every thread and finite for large x
! references: Abramowitz and Stegun, table 5.1 (x= 0.25, 1, 4), and 1/x-1/x^2+2/x^3 at x= 2500
program test_v1d

	implicit none
	real,external :: v1d,v1diel
	integer,parameter :: nq=4000
	real,parameter :: q(4)=[0.5,1.,2.,50.]
	real(8),parameter :: ref(4)=[1.34088544d0,0.59634736d0,0.20634565d0,3.99840128d-4]
	real,parameter :: fac=90.4756/(2.0*acos(-1.))
	real :: lat(3,3),zero(3),k(3),v(nq),w(nq),s(nq)
	integer :: i

	lat = 0.0
	zero = 0.0
	do i=1,3
		lat(i,i) = 1.0
	end do
	do i=1,4
		if (.not. abs(v1d([q(i),0.,0.],zero,[1,1,1],lat,1.,1.e-3)/fac-ref(i)) < 1.e-5*ref(i)) then
			write(*,*) 'v1d: FAIL',i,v1d([q(i),0.,0.],zero,[1,1,1],lat,1.,1.e-3)/fac,ref(i)
			stop 1
		end if
	end do
	do i=1,nq
		s(i) = v1d([0.01+0.001*i,0.,0.],zero,[1,1,1],lat,1.,1.e-3)
	end do
	!$omp parallel do private(k) schedule(dynamic) num_threads(8)
	do i=1,nq
		k = [0.01+0.001*i,0.,0.]
		v(i) = v1d(k,zero,[1,1,1],lat,1.,1.e-3)
		w(i) = 2.0*v1diel(k,zero,[1,1,1],lat,1.,[1.,2.,1.],1.e-3)
	end do
	!$omp end parallel do
	if (any(v /= s) .or. any(.not. abs(w-s) <= 1.e-6*abs(s))) then
		write(*,*) 'v1d threads: FAIL',count(v /= s),count(.not. abs(w-s) <= 1.e-6*abs(s)),'of',nq
		stop 1
	end if
	write(*,'(A)') 'v1d: PASS'

end program test_v1d
