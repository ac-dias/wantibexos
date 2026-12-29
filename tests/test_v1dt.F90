! COULOMB_POT= V1DT: both argument ranges of the Bessel routines and the q_x= 0 branch
! references: J0, J1, K0, K1 at 1 and the same 100-point trapezoid, in double precision
program test_v1dt

	implicit none
	real,external :: v1dt
	real,parameter :: q(3,3)=reshape([1.,0.,0.,1.,1.,0.,0.,1.,0.],[3,3])
	real,parameter :: ref(3)=[1.6019072302,1.6458500707,-.2347417422]
	real :: lat(3,3),zero(3),v
	integer :: i

	lat = 0.0
	zero = 0.0
	do i=1,3
		lat(i,i) = 1.0
	end do
	do i=1,3
		v = -v1dt(q(:,i),zero,[1,1,1],lat,1.e-3,1.)/90.4756
		if (.not. abs(v-ref(i)) < 1.e-5) then
			write(*,*) 'v1dt: FAIL',i,v,ref(i)
			stop 1
		end if
	end do
	write(*,'(A)') 'v1dt: PASS'

end program test_v1dt
