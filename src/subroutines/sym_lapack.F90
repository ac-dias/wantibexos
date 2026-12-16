module sym_lapack
	use bse_realbasis, only: rb_lwork
	use sym_model, only: sym_fail
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: pg_eigensystem,real_eigensystem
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
		if (nev<1.or.nev>n) call sym_fail('ALL: invalid block eigenvalue count')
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
				if (lw<1) call sym_fail('ALL: SSYEV workspace too large')
				allocate(work(lw))
				call ssyev(job,'U',n,a,n,e,work,lw,info)
			case ('cheevd')
				lwmin=merge(1_8+6_8*n+2_8*n*n,1_8+2_8*n,vectors)
				if (lwmin>huge(1)) call sym_fail('ALL: SSYEVD workspace too large')
				call ssyevd(job,'U',n,a,n,e,wq,-1,iq,-1,info)
				call check_info()
				lw=rb_lwork(wq(1),lwmin)
				li=max(iq(1),merge(3+5*n,1,vectors))
				if (min(lw,li)<1) call sym_fail('ALL: invalid SSYEVD workspace')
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
					if (min(lw,li)<1) call sym_fail('ALL: invalid SSYEVR workspace')
					allocate(work(lw),iw(li))
					call ssyevr(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,idx,work,lw,iw,li,info)
				else
					call ssyevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,wq,-1,iq,idx,info)
					call check_info()
					lw=rb_lwork(wq(1),8_8*n)
					if (lw<1) call sym_fail('ALL: invalid SSYEVX workspace')
					allocate(work(lw),iw(5*n))
					call ssyevx(job,rng,'U',n,a,n,0.,0.,1,nev,0.,found,e,z,ldz,work,lw,iw,idx,info)
				end if
				call check_info()
				if (found/=nev) call sym_fail('ALL: incomplete block eigensystem')
				if (vectors) call move_alloc(z,a)
			case default
				call sym_fail('ALL: unsupported LAPACK solver')
			end select
			call check_info()
		end if
		if (.not.all(ieee_is_finite(e(:nev)))) call sym_fail('ALL: nonfinite exciton energies')
		if (.not.vectors) deallocate(a)
	contains
		subroutine check_info()
			if (info==0) return
			write(msg,'(3a,i0,a,i0)') 'ALL: ','ssy'//algo(4:),' block size ',n,' INFO=',info
			call sym_fail(msg)
		end subroutine
	end subroutine
end module sym_lapack
