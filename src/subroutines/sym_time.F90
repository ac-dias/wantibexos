module sym_time
	! Time reversal on electron-hole pairs squares to +1, also for spinors.
	! Work locally on a spatial star and its image, never on the full BSE.
	use sym_model, only: sym_fail
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: tr_real_basis,tr_complex_pair
contains
	subroutine time_image(e,theta,map,t)
		complex(8),intent(in) :: e(:,:,:,:),theta(:,:,:)
		integer,intent(in) :: map(:)
		complex(8),allocatable,intent(out) :: t(:,:,:,:)
		integer :: i,r
		allocate(t,mold=e)
		if (size(e,2)==0) return
		do r=1,size(map)
			do i=1,size(e,3)
				t(:,:,i,map(r))=matmul(theta(:,:,r),conjg(e(:,:,i,r)))
			end do
		end do
	end subroutine

	subroutine fixed_columns(b,w,err)
		! B is the symmetric unitary sewing of Theta on the copies of an
		! orthogonal irrep. Columns of W solve B conj(W) = W. In real and
		! imaginary parts they span the +1 eigenspace of a real involution.
		! Its -1 space is iW, so real orthonormality also gives W^+ W = I.
		complex(8),intent(in) :: b(:,:)
		complex(8),allocatable,intent(out) :: w(:,:)
		real(8),intent(inout) :: err
		real(8),allocatable :: a(:,:),eval(:),work(:)
		real(8) :: query(1)
		integer :: n,info,lw

		n=size(b,1)
		allocate(w(n,n))
		if (n==1) then
			if (abs(b(1,1))<0.5d0) call sym_fail('ALL: singular time-reversal sewing')
			w(1,1)=sqrt(b(1,1)/abs(b(1,1)))
		else
			allocate(a(2*n,2*n),eval(2*n))
			a(:n,:n)=0.5d0*real(b+transpose(b),8)
			a(n+1:,n+1:)=-a(:n,:n)
			a(:n,n+1:)=0.5d0*aimag(b+transpose(b))
			call dsyev('V','U',2*n,a,2*n,eval,query,-1,info)
			if (info/=0) call sym_fail('ALL: time-reversal workspace query failed')
			lw=max(6*n-1,int(query(1)))
			allocate(work(lw))
			call dsyev('V','U',2*n,a,2*n,eval,work,lw,info)
			if (info/=0) call sym_fail('ALL: time-reversal factorization failed')
			if (eval(n)>=0.or.eval(n+1)<=0) call sym_fail('ALL: wrong number of T-invariant columns')
			w=cmplx(a(:n,n+1:),a(n+1:,n+1:),8)
		end if
		if (.not.all(ieee_is_finite(abs(w)))) call sym_fail('ALL: nonfinite time-reversal basis')
		err=max(err,maxval(abs(b-matmul(w,transpose(w)))))
	end subroutine

	subroutine tr_real_basis(e,theta,map,paired,err)
		complex(8),allocatable,intent(inout) :: e(:,:,:,:)
		complex(8),intent(in) :: theta(:,:,:)
		integer,intent(in) :: map(:)
		logical,intent(in) :: paired
		real(8),intent(inout) :: err
		complex(8),allocatable :: t(:,:,:,:),z(:,:,:,:),b(:,:),w(:,:)
		integer :: nt,n,d,m,i,r
		real(8),parameter :: f=1.d0/sqrt(2.d0)

		nt=size(e,1)
		n=size(e,2)
		d=size(e,3)
		m=size(e,4)
		call time_image(e,theta,map,t)
		if (paired) then
			! Disjoint stars have the two real combinations of BSE_REAL.
			! Each partner row uses the same change of multiplicity basis.
			allocate(z(nt,2*n,d,2*m))
			z(:,:n,:,:m)=f*e
			z(:,:n,:,m+1:)=f*t
			z(:,n+1:,:,:m)=(0,1)*f*e
			z(:,n+1:,:,m+1:)=-(0,1)*f*t
			call move_alloc(z,e)
		else if (n>0) then
			! Theta commutes with the space group. Average the equivalent
			! partner sewings before factoring B = W W^T on the copies.
			allocate(b(n,n))
			b=0
			do i=1,d
				do r=1,m
					b=b+matmul(conjg(transpose(e(:,:,i,r))),t(:,:,i,r))
				end do
			end do
			call fixed_columns(b/d,w,err)
			do i=1,d
				do r=1,m
					e(:,:,i,r)=matmul(e(:,:,i,r),w)
					err=max(err,maxval(abs(e(:,:,i,r)-matmul(t(:,:,i,r),conjg(w)))))
				end do
			end do
		end if
	end subroutine

	subroutine tr_complex_pair(e,peer,theta,map,paired)
		! Use exactly Theta E for the conjugate irrep. For two distinct
		! spatial stars their multiplicities in E can differ. The first
		! star contributes E, the other contributes Theta E_peer.
		complex(8),allocatable,intent(inout) :: e(:,:,:,:),peer(:,:,:,:)
		complex(8),intent(in) :: theta(:,:,:)
		integer,intent(in) :: map(:)
		logical,intent(in) :: paired
		complex(8),allocatable :: t(:,:,:,:),u(:,:,:,:),z(:,:,:,:),y(:,:,:,:)
		integer :: nt,n,p,d,m
		nt=size(e,1)
		n=size(e,2)
		p=size(peer,2)
		d=size(e,3)
		m=size(e,4)
		call time_image(e,theta,map,t)
		if (paired) then
			call time_image(peer,theta,map,u)
			allocate(z(nt,n+p,d,2*m),y(nt,n+p,d,2*m))
			z=0
			y=0
			z(:,:n,:,:m)=e
			z(:,n+1:,:,m+1:)=u
			y(:,:n,:,m+1:)=t
			y(:,n+1:,:,:m)=peer
			call move_alloc(z,e)
			call move_alloc(y,peer)
		else
			if (n/=p) call sym_fail('ALL: unequal conjugate multiplicities on a self-conjugate star')
			call move_alloc(t,peer)
		end if
	end subroutine
end module sym_time
