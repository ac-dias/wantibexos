module sym_ipa
	! The irreducible list indexes the work, while k, e, occ and v retain
	! the original full-mesh order for the optical and BSE matrix elements.
	use input_variables, only: ngrid,mshift,nc,nv,nthreads,dft,exc,nocpf,fermishift,mag,sme
	use hamiltonian_input_variables
	use bse_realbasis, only: rb_partners,rb_spin_map
	use sym_model, only: sym_state,sym_centres,sym_note,sym_fail
	use sym_orbitals, only: so_apply_ug
	use bse_q_optics, only: rmn_data,rmn_dfts_dipoles
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef MPI
	use mpi
#endif
	implicit none
	private
	public :: bands,irreducible_ipa,optical,transform_states,sewing
	type bands
		integer :: nk,nb,nt,nrep,nlocal
		real :: egap
		real,allocatable :: k(:,:),e(:,:)
		complex,allocatable :: v(:,:,:)
		integer,allocatable :: occ(:),st(:,:)
	end type
contains
	subroutine irreducible_ipa(s,b,node,nodes)
		type(sym_state),intent(in) :: s
		type(bands),intent(out) :: b
		integer,intent(in) :: node,nodes
		integer,allocatable :: reps(:),occ(:),st(:,:)
		real,allocatable :: e(:,:)
		complex,allocatable :: v(:,:)
		integer :: first,last,i,k,n,nk,lo,hi,ntr
		character(256) :: line
#ifdef MPI
		integer :: ierr
		integer,parameter :: chunk=1048576
#endif
		n=w90basis
		nk=product(ngrid)
		b%nk=nk
		b%nb=nv+nc
		b%nt=nv*nc
		if (b%nb>n.or.nocpf>=n) call sym_fail('C8: invalid band window or NOCPF')
		if (s%tr) then
			reps=s%grey
		else
			reps=s%seeds
		end if
		b%nrep=size(reps)
		if (b%nrep<1) call sym_fail('C5: empty irreducible mesh')
		allocate(b%k(nk,3),b%occ(nk),b%e(b%nb,nk),b%v(n,b%nb,nk))
		call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),b%k)
		! Keep the complete eigenvalue lists at the representatives until C8
		! has inspected both window boundaries and the unshifted gap.
		allocate(occ(b%nrep),e(n,b%nrep))
		occ=n
		call ipa_kblock(nodes,node,b%nrep,first,last)
		b%nlocal=max(0,last-first+1)
		if (b%nlocal>0) then
			!$omp parallel default(shared) private(i,k,lo,hi,v) num_threads(min(nthreads,b%nlocal))
			allocate(v(n,n))
			!$omp do schedule(static)
			do i=first,last
				k=reps(i)
				call eigsys(nthreads,dft,systype,scs,exc,occ(i),ffactor,b%k(k,1),b%k(k,2),b%k(k,3),n,nvec, &
					rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,e(:,i),v,nocpf,fermishift,mag)
				lo=occ(i)-nv+1
				hi=occ(i)+nc
				if (lo>=1.and.hi<=n) b%v(:,:,k)=transpose(v(lo:hi,:))
			end do
			!$omp end do
			deallocate(v)
			!$omp end parallel
		end if
#ifdef MPI
		if (nodes>1) then
			call ipa_share_kblocks_integer(occ,b%nrep,MPI_COMM_WORLD,ierr)
			if (ierr/=MPI_SUCCESS) call sym_fail('IPA: sharing representative occupations')
			call ipa_share_kblocks_real(e,n,b%nrep,MPI_COMM_WORLD,ierr,chunk)
			if (ierr/=MPI_SUCCESS) call sym_fail('IPA: sharing representative energies')
		end if
#endif
		call check_windows(occ,e)
#ifdef MPI
		if (nodes>1) then
			call ipa_share_klist_complex(b%v,size(b%v(:,:,1),kind=8),nk,b%nrep,reps,MPI_COMM_WORLD,ierr,chunk)
			if (ierr/=MPI_SUCCESS) call sym_fail('IPA: sharing representative eigenvectors')
		end if
#endif
		b%occ=0
		do i=1,b%nrep
			k=reps(i)
			b%occ(k)=occ(i)
			b%e(:,k)=e(occ(i)-nv+1:occ(i)+nc,i)
		end do
		deallocate(occ,e)
		call fill_stars(s,b,reps,ntr)
		if (s%tr) call time_gauge(s,b,node)
		b%egap=minval(b%e(nv+1,:)-b%e(nv,:))
		if (node/=0) return
		allocate(st(nk*b%nt,4))
		call quantumnumbers2(n,nk,nc,nv,b%occ,b%occ,st)
		b%st=transpose(st)
		write(line,'(5(a,i0))') 'IPA eigsys ',b%nrep,' of ',nk,' k points, spatial images ',nk-b%nrep-ntr, &
			' time-reversed images ',ntr,' ranks ',nodes
		call sym_note(line)
		write(line,'(a,es15.7,a,i0)') 'IPA direct gap (eV) ',b%egap,' transitions ',nk*b%nt
		call sym_note(line)
	end subroutine

	subroutine time_gauge(s,b,node)
		type(sym_state),intent(in) :: s
		type(bands),intent(inout) :: b
		integer,intent(in) :: node
		integer :: k,nself
		integer,allocatable :: partner(:),pmap(:)
		real,allocatable :: sign(:)
		real :: de,ds,emax,smax
		logical :: ok
		character(180) :: msg
		allocate(partner(b%nk))
		call rb_partners(b%nk,b%k,rlat,1.e-4,partner,nself,ok,s%partner)
		if (.not.ok) call sym_fail('C5: inconsistent time-reversal partners')
		if (.not.s%basis%soc) return
		allocate(pmap(w90basis),sign(w90basis))
		call rb_spin_map(dft,w90basis,pmap,sign)
		emax=0
		smax=0
		do k=1,b%nk
			if (partner(k)/=k) cycle
			if (mod(b%occ(k),2)/=0.or.mod(nv,2)/=0.or.mod(nc,2)/=0) &
				call sym_fail('C8: incomplete Kramers doublets at a self-conjugate k')
			call rb_kramers_gauge(dft,w90basis,nvec,rvec,ovp,b%k(k,1),b%k(k,2),b%k(k,3),pmap,sign,b%nb, &
				b%e(:,k),b%v(:,:,k),de,ds)
			emax=max(emax,de)
			smax=max(smax,ds)
		end do
		if (node==0) then
			write(msg,'(a,i0,a,2es12.4)') 'C8 Kramers gauge at ',nself,' TRIM, max splitting (eV) and S error ',emax,smax
			call sym_note(msg)
		end if
		if (max(emax,smax)>1.e-3) call sym_fail('C8: Kramers pairing failed')
	end subroutine

	subroutine check_windows(occ,e)
		integer,intent(in) :: occ(:)
		real,intent(in) :: e(:,:)
		logical :: safev(w90basis),safec(w90basis),gap
		real,parameter :: degen=1.e-4
		integer :: i,j,lo,hi,n
		character(512) :: line
		n=w90basis
		if (.not.all(ieee_is_finite(e))) call sym_fail('C8: nonfinite eigenvalues')
		safev=.true.
		safec=.true.
		gap=.true.
		do i=1,size(occ)
			j=occ(i)
			if (j<=0.or.j>=n) then
				gap=.false.
				cycle
			end if
			safev(j+1:)=.false.
			safec(n-j+1:)=.false.
			if (e(j+1,i)-scs-e(j,i)<=degen) gap=.false.
			do lo=1,j-1
				if (e(j-lo+1,i)-e(j-lo,i)<=degen) safev(lo)=.false.
			end do
			do hi=1,n-j-1
				if (e(j+hi+1,i)-e(j+hi,i)<=degen) safec(hi)=.false.
			end do
		end do
		if (.not.gap) call sym_fail('C8: valence-conduction degeneracy or empty window. No safe windows on this mesh')
		if (.not.safev(nv).or..not.safec(nc)) then
			do i=1,n,32
				write(line,'(a,32(1x,i0))') 'C8 safe NV',pack([(j,j=i,min(i+31,n))],safev(i:min(i+31,n)))
				call sym_note(line)
				write(line,'(a,32(1x,i0))') 'C8 safe NC',pack([(j,j=i,min(i+31,n))],safec(i:min(i+31,n)))
				call sym_note(line)
			end do
			call sym_fail('C8: window cuts a degenerate multiplet or exceeds the basis')
		end if
	end subroutine

	subroutine transform_states(s,b,ig,k,uc)
		! ig = 0 denotes time reversal, including the spin-major i sigma_y
		! for SOC. For space-group operations use R k before zone folding.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: ig,k
		complex(8),intent(out) :: uc(w90basis,b%nb)
		integer :: h
		if (ig==0) then
			if (s%basis%soc) then
				h=w90basis/2
				uc(:h,:)=conjg(b%v(h+1:,:,k))
				uc(h+1:,:)=-conjg(b%v(:h,:,k))
			else
				uc=conjg(b%v(:,:,k))
			end if
		else
			associate(o=>s%op(s%ids(ig)))
			call so_apply_ug(s%basis,o%block,matmul(transpose(s%lat),dble(o%off)),matmul(o%r,dble(b%k(k,:))), &
				b%nb,cmplx(b%v(:,:,k),kind=8),uc)
			end associate
		end if
	end subroutine

	subroutine sewing(s,b,ig,k,kp,d,err,sk,uc,test,sv)
		! D = c(kp)^+ S(kp) U_g c(k) on the band window. The valence and
		! conduction blocks are kept apart, as on transitions.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: ig,k,kp
		complex(8),intent(out) :: d(b%nb,b%nb)
		real(8),intent(inout) :: err
		complex,intent(out) :: sk(w90basis,w90basis)
		complex(8),intent(out) :: uc(w90basis,b%nb),test(b%nb,b%nb)
		complex,intent(in),optional :: sv(w90basis,b%nb) ! S(kp) c(kp), when the caller has it
		integer :: j
		call transform_states(s,b,ig,k,uc)
		if (present(sv)) then
			d=matmul(conjg(transpose(sv)),uc)
		else
			call overlap(w90basis,nvec,rvec,ovp,b%k(kp,1),b%k(kp,2),b%k(kp,3),sk)
			d=matmul(conjg(transpose(b%v(:,:,kp))),matmul(sk,uc))
		end if
		if (.not.all(ieee_is_finite(abs(d)))) call sym_fail('C8: nonfinite sewing matrix')
		d(:nv,nv+1:)=0
		d(nv+1:,:nv)=0
		test=matmul(conjg(transpose(d)),d)
		do j=1,b%nb
			test(j,j)=test(j,j)-1
		end do
		err=max(err,maxval(abs(test)))
	end subroutine

	subroutine fill_stars(s,b,reps,ntr)
		type(sym_state),intent(in) :: s
		type(bands),intent(inout) :: b
		integer,intent(in) :: reps(:)
		integer,intent(out) :: ntr
		complex(8),allocatable :: uc(:,:)
		integer :: i,k,kp,ig
		allocate(uc(w90basis,b%nb))
		! C8 guarantees occ > 0. Keep each representative's own gauge and
		! fill a point just once, even when its little group is nontrivial.
		do i=1,size(reps)
			k=reps(i)
			do ig=1,s%n
				kp=s%km(k,ig)
				if (b%occ(kp)>0) cycle
				call transform_states(s,b,ig,k,uc)
				b%v(:,:,kp)=cmplx(uc)
				b%e(:,kp)=b%e(:,k)
				b%occ(kp)=b%occ(k)
			end do
		end do
		ntr=count(b%occ==0)
		if (s%tr) then
			! A grey orbit is either one spatial star or two related by T.
			! Only the latter requires a second pass. Never overwrite a TRIM.
			do kp=1,b%nk
				if (b%occ(kp)>0) cycle
				k=s%partner(kp)
				if (k<1) call sym_fail('C5: missing time-reversal partner')
				if (b%occ(k)==0) call sym_fail('C5: incomplete grey orbit')
				call transform_states(s,b,0,k,uc)
				b%v(:,:,kp)=cmplx(uc)
				b%e(:,kp)=b%e(:,k)
				b%occ(kp)=b%occ(k)
			end do
		end if
		if (any(b%occ==0)) call sym_fail('C5: incomplete spatial star')
	end subroutine

	subroutine optical(b,rmn,dip,node,nodes)
		! every rank does its share of the k points; the result is on rank 0
		integer,intent(in) :: node,nodes
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		complex(8),allocatable,intent(out) :: dip(:,:,:)
		real,allocatable :: dmat(:,:,:,:)
		complex :: vert(nc,nv,3)
		integer :: i,j,first,last
#ifdef MPI
		integer :: ierr
#endif
		logical :: ok
		character(512) :: msg
		if (rmn%nrpts>0) then
			allocate(dmat(nvec,w90basis,w90basis,3))
			call rmn_dfts_dipoles(rmn,w90basis,nvec,rvec,rlat,ovp,sym_centres,dmat,ok,msg)
			if (.not.ok) call sym_fail('C9: '//msg)
		end if
		allocate(dip(b%nt,3,b%nk))
		dip=0
		call ipa_kblock(nodes,node,b%nk,first,last)
		! Each k has its own vertex, evaluated in the gauge of the filled states.
		!$omp parallel do default(shared) private(i,j,vert) schedule(static) num_threads(min(nthreads,b%nk))
		do i=first,last
			call optsp_s_kall(nv,nc,b%e(:nv,i),b%e(nv+1:,i),scs,efermi,fermishift,b%v(:,:nv,i),b%v(:,nv+1:,i), &
				b%k(i,1),b%k(i,2),b%k(i,3),sme,w90basis,nvec,rvec,hopmatrices,ihopmatrices,ovp,sym_centres, &
				vert(:,:,1),vert(:,:,2),vert(:,:,3))
			if (allocated(dmat)) call optdip_s_kall(nv,nc,b%e(:nv,i),b%e(nv+1:,i),scs,sme,b%v(:,:nv,i),b%v(:,nv+1:,i), &
				b%k(i,1),b%k(i,2),b%k(i,3),w90basis,nvec,rvec,dmat,vert(:,:,1),vert(:,:,2),vert(:,:,3))
			do j=1,3
				dip(:,j,i)=reshape(transpose(vert(:,:,j)),[b%nt])
			end do
		end do
		!$omp end parallel do
#ifdef MPI
		if (nodes>1) then
			if (node==0) then
				call MPI_Reduce(MPI_IN_PLACE,dip,size(dip),MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
			else
				call MPI_Reduce(dip,dip,size(dip),MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
				deallocate(dip)
				return
			end if
		end if
#endif
		if (.not.all(ieee_is_finite(abs(dip)))) call sym_fail('C9: nonfinite optical vertex')
	end subroutine

end module sym_ipa
