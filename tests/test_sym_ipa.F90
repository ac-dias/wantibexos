program test_sym_ipa
	! Independent full-mesh diagonalizations on the same projected model.
	! On every rank compare the spectrum, filling, band subspaces in the
	! overlap metric, and all three optical vertices in the same band gauge.
	use input_variables
	use hamiltonian_input_variables
	use bse_realbasis, only: rb_spin_map
	use sym_model, only: sym_state,sym_validate,sym_prepare,sym_share,sym_fail
	use sym_ipa, only: bands,irreducible_ipa,optical
	use bse_formfactor, only: ff_data
	use bse_q_optics, only: rmn_data
	use omp_lib, only: omp_set_num_threads
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef MPI
	use mpi
#endif
	implicit none
	type(sym_state) :: s
	type(bands) :: b,ref
	type(rmn_data) :: rmn
	type(ff_data) :: ff
	integer :: node,nodes,i,k,n,nb,nk,nsolve
	real,allocatable :: eval(:)
	complex,allocatable :: v(:,:),sk(:,:)
	complex(8),allocatable :: d(:,:),gram(:,:),dip(:,:,:),direct(:,:,:),vertex(:,:)
	real(8) :: err(5),scale
#ifdef MPI
	integer :: ierr
	call MPI_Init(ierr)
	call MPI_Comm_rank(MPI_COMM_WORLD,node,ierr)
	call MPI_Comm_size(MPI_COMM_WORLD,nodes,ierr)
#else
	node=0
	nodes=1
#endif
	if (node==0) call input_read
#ifdef MPI
	call bcast_input_read()
#endif
	call check_fourfold()
	call sym_validate(.false.)
	call omp_set_num_threads(nthreads)
	if (node==0) then
		call hamiltonian_nort_input_read(200,params)
		call sym_prepare(s,rmn,ff,.false.)
	end if
#ifdef MPI
	call bcast_hamil()
	call sym_share(rmn,node,s)
#endif
	call irreducible_ipa(s,b,node,nodes)
#ifdef MPI
	call MPI_Allreduce(b%nlocal,nsolve,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
#else
	nsolve=b%nlocal
#endif
	if (nsolve/=merge(size(s%grey),size(s%seeds),s%tr)) call sym_fail('wrong number of eigsys calls')
	n=w90basis
	nk=product(ngrid)
	nb=nv+nc
	ref%nk=nk
	ref%nb=nb
	ref%nt=nv*nc
	allocate(ref%k(nk,3),ref%e(nb,nk),ref%v(n,nb,nk),ref%occ(nk),eval(n),v(n,n),sk(n,n))
	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),ref%k)
	ref%occ=n
	do k=1,nk
		call eigsys(nthreads,dft,systype,scs,exc,ref%occ(k),ffactor,ref%k(k,1),ref%k(k,2),ref%k(k,3),n,nvec, &
			rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,eval,v,nocpf,fermishift,mag)
		i=ref%occ(k)
		if (i/=b%occ(k)) call sym_fail('IPA occupation mismatch')
		ref%e(:,k)=eval(i-nv+1:i+nc)
		ref%v(:,:,k)=transpose(v(i-nv+1:i+nc,:))
	end do
	ref%egap=minval(ref%e(nv+1,:)-ref%e(nv,:))
	call optical(b,rmn,dip,0,1)
	call optical(ref,rmn,direct,0,1)
	err=0
	err(1)=maxval(abs(b%e-ref%e))
	err(2)=abs(b%egap-ref%egap)
	scale=max(1.d-12,maxval(abs(direct)))
	allocate(d(nb,nb),gram(nb,nb),vertex(nc,nv))
	do k=1,nk
		call overlap(n,nvec,rvec,ovp,ref%k(k,1),ref%k(k,2),ref%k(k,3),sk)
		! D = V_direct^+ S V_star. Require each window to be complete
		! and each state to transform within its own energy eigenspace.
		d=matmul(conjg(transpose(ref%v(:,:,k))),matmul(cmplx(sk,kind=8),b%v(:,:,k)))
		d(:nv,nv+1:)=0
		d(nv+1:,:nv)=0
		gram=matmul(conjg(transpose(d)),d)
		do i=1,nb
			gram(i,i)=gram(i,i)-1
			err(4)=max(err(4),maxval(abs(d(:,i)*(ref%e(:,k)-b%e(i,k)))))
		end do
		err(3)=max(err(3),maxval(abs(gram)))
		do i=1,3
			vertex=transpose(reshape(direct(:,i,k),[nv,nc]))
			vertex=matmul(conjg(transpose(d(nv+1:,nv+1:))),matmul(vertex,d(:nv,:nv)))
			err(5)=max(err(5),maxval(abs(reshape(transpose(vertex),[nc*nv])-dip(:,i,k)))/scale)
		end do
	end do
	if (.not.all(ieee_is_finite(err))) call sym_fail('nonfinite IPA comparison')
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,err,size(err),MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
	if (node==0) write(*,'(a,5es12.4)') 'IPA reference errors (E gap unitary ED-DE dipole) ',err
	if (any(err>[2.d-4,2.d-4,1.d-3,2.d-4,1.d-4])) call sym_fail('irreducible and direct IPA disagree')
	if (node==0) write(*,'(a,i0,a,i0,a,i0)') 'sym_ipa: PASS on ',nodes,' ranks, eigsys ',nsolve,' of ',nk
#ifdef MPI
	call MPI_Finalize(ierr)
#endif
contains
	subroutine check_fourfold()
		! The first and third input eigenvectors are a Kramers pair.
		! Keeping both as generators would lose the second doublet.
		integer :: j,perm(4)
		real :: signs(4),e(4),r(1,3),s(1,4,4),de,ds
		complex :: u(4,4)
		call rb_spin_map('S',4,perm,signs)
		e=0
		r=0
		s=0
		u=0
		do j=1,4
			s(1,j,j)=merge(2.,1.,mod(j,2)==1)
			u(j,j)=(0.,1.)/sqrt(s(1,j,j))
		end do
		call rb_kramers_gauge('S',4,1,r,s,0.,0.,0.,perm,signs,4,e,u,de,ds)
		if (max(de,ds)>1.e-6) call sym_fail('nonorthogonal Kramers pairs')
		do j=1,4,2
			if (maxval(abs(signs*conjg(u(perm,j))-u(:,j+1)))>1.e-6.or. &
				maxval(abs(signs*conjg(u(perm,j+1))+u(:,j)))>1.e-6) call sym_fail('wrong spinor time reversal')
		end do
	end subroutine
end program
