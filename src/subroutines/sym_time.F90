module sym_time
	! Time reversal on electron-hole pairs squares to +1, also for spinors.
	! sym_blocks applies it to the seed of a star. This module only factors
	! the sewing of Theta on the copies of an orthogonal irrep.
	use sym_model, only: sym_fail
	use sym_lapack, only: real_projector_range
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: fixed_columns
contains
	subroutine fixed_columns(b,w,err)
		! B is the symmetric unitary sewing of Theta on the copies of an
		! orthogonal irrep. Columns of W solve B conj(W) = W. With X + iY the
		! symmetric part of B, M = [X Y; Y -X] is a real symmetric involution.
		! Its +1 eigenspace, the range of the projector (1 + M)/2, holds the
		! real and imaginary parts of W. Its -1 space is iW, so real
		! orthonormality also gives W^+ W = I.
		complex(8),intent(in) :: b(:,:)
		complex(8),allocatable,intent(out) :: w(:,:)
		real(8),intent(inout) :: err
		real(8),allocatable :: p(:,:),q(:,:)
		real(8) :: res
		integer :: n,i

		n=size(b,1)
		allocate(w(n,n))
		if (n==1) then
			if (abs(b(1,1))<0.5d0) call sym_fail('ALL: singular time-reversal sewing')
			w(1,1)=sqrt(b(1,1)/abs(b(1,1)))
		else
			allocate(p(2*n,2*n))
			p(:n,:n)=0.25d0*real(b+transpose(b),8)
			p(n+1:,n+1:)=-p(:n,:n)
			p(:n,n+1:)=0.25d0*aimag(b+transpose(b))
			p(n+1:,:n)=transpose(p(:n,n+1:))
			do i=1,2*n
				p(i,i)=p(i,i)+0.5d0
			end do
			call real_projector_range(p,n,q,res)
			if (res>1.d-3) call sym_fail('ALL: wrong number of T-invariant columns')
			w=cmplx(q(:n,:),q(n+1:,:),8)
		end if
		if (.not.all(ieee_is_finite(abs(w)))) call sym_fail('ALL: nonfinite time-reversal basis')
		err=max(err,maxval(abs(b-matmul(w,transpose(w)))))
	end subroutine
end module sym_time
