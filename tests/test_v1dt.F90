program test_v1dt
	! Cover both argument paths of the Bessel routines. Reference values from
	! J0, J1, K0, K1 at 1 and the same 100-point trapezoid evaluated in double precision.
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	real,external :: v1dt,v1dtgw
	real,parameter :: q(3,3)=reshape([1.,0.,0.,1.,1.,0.,0.,1.,0.],[3,3])
	real,parameter :: ref(3)=[1.6019072302,1.6458500707,-.2347417422]
	real :: lat(3,3),zero(3),value(2)
	integer :: i
	lat=0
	zero=0
	do i=1,3
		lat(i,i)=1
	end do
	do i=1,3
		value(1)=-v1dt(q(:,i),zero,[1,1,1],lat,1.e-3,1.)/90.4756
		value(2)=v1dtgw(q(:,i),zero,[1,1,1],lat,1.e-3,1.)/90.4756
		if (.not.all(ieee_is_finite(value)).or.maxval(abs(value-ref(i)))>1.e-6) then
			print *, 'V1DT normalized values ',value,' expected ',ref(i)
			stop 1
		end if
	end do
	print *, 'v1dt: PASS'
end program
