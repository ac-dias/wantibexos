module sym_lapack
	use bse_realbasis, only: rb_lwork
	use sym_model, only: sym_fail
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: pg_eigensystem,real_eigensystem,projector_range,real_projector_range
contains
	subroutine pg_eigensystem(algo,a,nev,vectors,e)
		! Work and (for the range solvers) Z exist only for this irrep.
		! On exit the first nev columns of A are its retained eigenvectors.
		character(*),intent(in) :: algo
		complex,allocatable,intent(inout) :: a(:,:)
		integer,intent(in) :: nev
		logical,intent(in) :: vectors
		real,allocatable,intent(out) :: e(:)
		complex,allocatable :: z(:,:),work(:)
		real,allocatable :: rw(:)
		integer,allocatable :: iw(:),idx(:)
		complex :: wq(1)
		real :: rq(1)
		integer :: iq(1),n,nz,ldz,lw,lr,li,info,found
		integer(8) :: lrmin,lwmin
		character :: job,rng
		character(160) :: msg

		n=size(a,1)
		if (nev<1.or.nev>n) call sym_fail('PG: invalid block eigenvalue count')
		job=merge('V','N',vectors)
		rng=merge('I','A',nev<n)
		allocate(e(n))
		if (n==1) then
			e(1)=real(a(1,1))
			a(1,1)=1
		else
			select case (algo)
			case ('cheev')
				call cheev(job,'U',n,a,n,e,wq,-1,rq,info)
				call check_info()
				lw=rb_lwork(real(wq(1)),2_8*n-1)
				if (lw<1) call sym_fail('PG: CHEEV workspace too large')
				allocate(work(lw),rw(3*n-2))
				call cheev(job,'U',n,a,n,e,work,lw,rw,info)
			case ('cheevd')
				lwmin=merge(2_8*n+int(n,8)*n,1_8+n,vectors)
				lrmin=merge(1_8+5_8*n+2_8*n*n,int(n,8),vectors)
				if (max(lwmin,lrmin)>huge(1)) call sym_fail('PG: CHEEVD workspace too large')
				call cheevd(job,'U',n,a,n,e,wq,-1,rq,-1,iq,-1,info)
				call check_info()
				lw=rb_lwork(real(wq(1)),lwmin)
				lr=rb_lwork(rq(1),lrmin)
				li=iq(1)
				if (min(lw,lr,li)<1) call sym_fail('PG: invalid CHEEVD workspace')
				allocate(work(lw),rw(lr),iw(li))
				call cheevd(job,'U',n,a,n,e,work,lw,rw,lr,iw,li,info)
			case ('cheevr','cheevx')
				nz=merge(nev,1,vectors)
				ldz=merge(n,1,vectors)
				allocate(z(ldz,nz),idx(2*n))
				if (algo=='cheevr') then
					call cheevr(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,idx,wq,-1,rq,-1,iq,-1,info)
					call check_info()
					lw=rb_lwork(real(wq(1)),2_8*n)
					lr=rb_lwork(rq(1),24_8*n)
					li=max(iq(1),10*n)
					if (min(lw,lr,li)<1) call sym_fail('PG: invalid CHEEVR workspace')
					allocate(work(lw),rw(lr),iw(li))
					call cheevr(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,idx,work,lw,rw,lr,iw,li,info)
				else
					call cheevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,wq,-1,rq,iq,idx,info)
					call check_info()
					lw=rb_lwork(real(wq(1)),2_8*n)
					if (lw<1) call sym_fail('PG: invalid CHEEVX workspace')
					allocate(work(lw),rw(7*n),iw(5*n))
					call cheevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,work,lw,rw,iw,idx,info)
				end if
				call check_info()
				if (found/=nev) call sym_fail('PG: incomplete block eigensystem')
				if (vectors) call move_alloc(z,a)
			case default
				call sym_fail('PG: unsupported LAPACK solver')
			end select
			call check_info()
		end if
		if (.not.all(ieee_is_finite(e(:nev)))) call sym_fail('PG: nonfinite exciton energies')
		if (.not.vectors) deallocate(a)
	contains
		subroutine check_info()
			if (info==0) return
			write(msg,'(3a,i0,a,i0)') 'PG: ',trim(algo),' block size ',n,' INFO=',info
			call sym_fail(msg)
		end subroutine
	end subroutine

	subroutine real_eigensystem(algo,a,nev,vectors,e)
		! Work and (for the range solvers) Z exist only for this irrep.
		! On exit the first nev columns of A are its retained eigenvectors.
		character(*),intent(in) :: algo
		real,allocatable,intent(inout) :: a(:,:)
		integer,intent(in) :: nev
		logical,intent(in) :: vectors
		real,allocatable,intent(out) :: e(:)
		real,allocatable :: z(:,:),work(:)
		integer,allocatable :: iw(:),idx(:)
		real :: wq(1)
		integer :: iq(1),n,nz,ldz,lw,li,info,found
		integer(8) :: lwmin
		character :: job,rng
		character(160) :: msg

		n=size(a,1)
		if (nev<1.or.nev>n) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): invalid block eigenvalue count')
		job=merge('V','N',vectors)
		rng=merge('I','A',nev<n)
		allocate(e(n))
		if (n==1) then
			e(1)=a(1,1)
			a(1,1)=1
		else
			select case (algo)
			case ('cheev')
				call ssyev(job,'U',n,a,n,e,wq,-1,info)
				call check_info()
				lw=rb_lwork(wq(1),3_8*n-1)
				if (lw<1) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): SSYEV workspace too large')
				allocate(work(lw))
				call ssyev(job,'U',n,a,n,e,work,lw,info)
			case ('cheevd')
				lwmin=merge(1_8+6_8*n+2_8*n*n,1_8+2_8*n,vectors)
				if (lwmin>huge(1)) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): SSYEVD workspace above 32 bits, use BSE_ALGO= cheevr or elpa1')
				call ssyevd(job,'U',n,a,n,e,wq,-1,iq,-1,info)
				call check_info()
				lw=rb_lwork(wq(1),lwmin)
				li=max(iq(1),merge(3+5*n,1,vectors))
				if (min(lw,li)<1) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): invalid SSYEVD workspace')
				allocate(work(lw),iw(li))
				call ssyevd(job,'U',n,a,n,e,work,lw,iw,li,info)
			case ('cheevr','cheevx')
				nz=merge(nev,1,vectors)
				ldz=merge(n,1,vectors)
				allocate(z(ldz,nz),idx(2*n))
				if (algo=='cheevr') then
					call ssyevr(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,idx,wq,-1,iq,-1,info)
					call check_info()
					lw=rb_lwork(wq(1),26_8*n)
					li=max(iq(1),10*n)
					if (min(lw,li)<1) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): invalid SSYEVR workspace')
					allocate(work(lw),iw(li))
					call ssyevr(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,idx,work,lw,iw,li,info)
				else
					call ssyevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,wq,-1,iq,idx,info)
					call check_info()
					lw=rb_lwork(wq(1),8_8*n)
					if (lw<1) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): invalid SSYEVX workspace')
					allocate(work(lw),iw(5*n))
					call ssyevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,work,lw,iw,idx,info)
				end if
				call check_info()
				if (found/=nev) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): incomplete block eigensystem')
				if (vectors) call move_alloc(z,a)
			case default
				call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): unsupported LAPACK solver')
			end select
			call check_info()
		end if
		if (.not.all(ieee_is_finite(e(:nev)))) call sym_fail('real matrix (BSE_REAL, BSE_SYM= ALL): nonfinite exciton energies')
		if (.not.vectors) deallocate(a)
	contains
		subroutine check_info()
			if (info==0) return
			write(msg,'(3a,i0,a,i0)') 'real matrix (BSE_REAL, BSE_SYM= ALL): ','ssy'//algo(4:),' block size ',n,' INFO=',info
			call sym_fail(msg)
		end subroutine
	end subroutine

	subroutine projector_range(a,rank,q,res)
		! Orthonormal basis of the range of a Hermitian projector of known rank.
		! A pivoted Cholesky factorization costs O(n^2 rank), against O(n^3)
		! with a large constant for an SVD. Since A = Q Q^+, the leading rank
		! columns of P U^+ are already nearly orthonormal. Subspace iteration
		! then removes the noise that imperfect sewing leaves in A.
		complex(8),intent(in) :: a(:,:)
		integer,intent(in) :: rank
		complex(8),allocatable,intent(out) :: q(:,:)
		real(8),intent(out) :: res
		complex(8),allocatable :: c(:,:),y(:,:),y1(:),x1(:)
		real(8),allocatable :: work(:)
		integer,allocatable :: piv(:)
		integer :: n,j,k,rk,info,it
		real(8) :: last
		n=size(a,1)
		allocate(q(n,rank))
		res=0
		if (rank==0) return
		allocate(c(n,n),piv(n),work(2*n))
		c=a
		call zpstrf('U',n,c,n,piv,rk,-1.d0,work,info)
		if (info<0) call sym_fail('PG: ZPSTRF argument error')
		if (rk<rank) call sym_fail('PG: rank-deficient little-group projector')
		q=0
		do j=1,rank
			do k=j,n
				q(piv(k),j)=conjg(c(j,k))
			end do
		end do
		deallocate(c,work)
		allocate(y(n,rank))
		last=huge(last)
		do it=1,4
			call orthonormalize(q)
			call zgemm('N','N',n,rank,n,(1.d0,0.d0),a,n,q,n,(0.d0,0.d0),y,n)
			! Column by column: ifx keeps whole-array temporaries on the stack.
			res=0
			do j=1,rank
				res=max(res,norm2(abs(y(:,j)-q(:,j))))
			end do
			if (.not.ieee_is_finite(res)) call sym_fail('PG: nonfinite little-group projector')
			if (res<1.d-10.or.res>0.1d0*last.or.it==4) exit
			last=res
			q=y
		end do
		! The columns test the range. A fixed probe tests the complement:
		! (A - Q Q^+) x vanishes for an exact projector.
		allocate(y1(n),x1(n))
		x1=[(cmplx(cos(1.3d0*j),sin(0.7d0*j),8),j=1,n)]
		x1=x1/norm2(abs(x1))
		y1=matmul(a,x1)-matmul(q,conjg(matmul(conjg(x1),q)))
		res=max(res,norm2(abs(y1)))
	end subroutine

	subroutine orthonormalize(q)
		complex(8),intent(inout) :: q(:,:)
		complex(8),allocatable :: tau(:),work(:)
		complex(8) :: wq(1)
		integer :: n,r,lw,info
		n=size(q,1)
		r=size(q,2)
		if (r==0) return
		allocate(tau(r))
		call zgeqrf(n,r,q,n,tau,wq,-1,info)
		lw=max(n,int(real(wq(1))))
		call zungqr(n,r,r,q,n,tau,wq,-1,info)
		lw=max(lw,int(real(wq(1))))
		allocate(work(lw))
		call zgeqrf(n,r,q,n,tau,work,lw,info)
		if (info/=0) call sym_fail('PG: ZGEQRF failed')
		call zungqr(n,r,r,q,n,tau,work,lw,info)
		if (info/=0) call sym_fail('PG: ZUNGQR failed')
	end subroutine

	subroutine real_projector_range(a,rank,q,res)
		! Real counterpart of projector_range for a symmetric projector.
		real(8),intent(in) :: a(:,:)
		integer,intent(in) :: rank
		real(8),allocatable,intent(out) :: q(:,:)
		real(8),intent(out) :: res
		real(8),allocatable :: c(:,:),y(:,:),work(:),tau(:),x1(:)
		real(8) :: wq(1),last
		integer,allocatable :: piv(:)
		integer :: n,j,k,rk,info,it,lw
		n=size(a,1)
		allocate(q(n,rank))
		res=0
		if (rank==0) return
		allocate(c(n,n),piv(n),work(2*n))
		c=a
		call dpstrf('U',n,c,n,piv,rk,-1.d0,work,info)
		if (info<0) call sym_fail('ALL: DPSTRF argument error')
		if (rk<rank) call sym_fail('ALL: rank-deficient time-reversal projector')
		q=0
		do j=1,rank
			do k=j,n
				q(piv(k),j)=c(j,k)
			end do
		end do
		deallocate(c,work)
		allocate(y(n,rank),tau(rank))
		call dgeqrf(n,rank,q,n,tau,wq,-1,info)
		lw=max(n,int(wq(1)))
		call dorgqr(n,rank,rank,q,n,tau,wq,-1,info)
		lw=max(lw,int(wq(1)))
		allocate(work(lw))
		last=huge(last)
		do it=1,4
			call dgeqrf(n,rank,q,n,tau,work,lw,info)
			if (info/=0) call sym_fail('ALL: DGEQRF failed')
			call dorgqr(n,rank,rank,q,n,tau,work,lw,info)
			if (info/=0) call sym_fail('ALL: DORGQR failed')
			call dgemm('N','N',n,rank,n,1.d0,a,n,q,n,0.d0,y,n)
			res=0
			do j=1,rank
				res=max(res,norm2(y(:,j)-q(:,j)))
			end do
			if (.not.ieee_is_finite(res)) call sym_fail('ALL: nonfinite time-reversal projector')
			if (res<1.d-10.or.res>0.1d0*last.or.it==4) exit
			last=res
			q=y
		end do
		x1=[(cos(1.3d0*j)+sin(0.7d0*j),j=1,n)]
		x1=x1/norm2(x1)
		res=max(res,norm2(matmul(a,x1)-matmul(q,matmul(x1,q))))
	end subroutine
end module sym_lapack
