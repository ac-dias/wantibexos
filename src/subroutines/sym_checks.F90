module sym_checks
	! Phase 1 uses the unreduced IPA, including energies on both sides of
	! each requested window. No diagonalizer or spectrum output is needed.
	use input_variables
	use hamiltonian_input_variables
	use sym_model
	use sym_irreps, only: si_decompose,si_maxop
	use sym_orbitals, only: so_apply_ug
	use bse_formfactor, only: ff_data,ff_mesh_check,ff_overlap_check,ff_exchange_setup,ff_destroy
	use bse_fastkernel, only: fk_setup,fk_active,fk_free
	use bse_q_optics, only: rmn_data,rmn_dfts_dipoles
	use omp_lib, only: omp_set_num_threads
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef MPI
	use mpi
#endif
	implicit none
	private
	public :: sym_run
	integer,parameter :: max_full=2048
	real(8),parameter :: tol=1.d-4
	type bands
		integer :: nk,nb,nt
		real,allocatable :: k(:,:),e(:,:)
		complex,allocatable :: v(:,:,:)
		integer,allocatable :: st(:,:)
	end type
contains
	subroutine sym_run(standalone,node,nodes)
		logical,intent(in) :: standalone
		integer,intent(in) :: node,nodes
		type(sym_state) :: s
		type(bands) :: b
		type(rmn_data) :: rmn
		type(ff_data) :: ff
		integer :: io
		call omp_set_num_threads(nthreads)
		if (node==0) then
			if (.not.standalone) then
				open(300,file=trim(outputfolder)//'log_bse_optics.dat',status='replace',action='write',iostat=io)
				if (io/=0) call sym_fail('cannot open log_bse_optics.dat')
				call sym_open_log(300)
			end if
			call sym_note('BSE_SYM='//trim(bse_sym)//' BSE_SYM_CHECK='//trim(bse_sym_check))
			call hamiltonian_nort_input_read(200,params)
			select case (meshtype)
			case ('RK3D')
				call rkmesh(rk,rlat,ngrid)
			case ('RK2D')
				call rkmesh2D(rk,rlat,ngrid)
			case ('RK1D')
				call rkmesh1D(rk,rlat,ngrid)
			end select
			call sym_prepare(s,rmn,ff,standalone)
		end if
#ifdef MPI
		if (.not.standalone) then
			call MPI_Bcast(ngrid,3,MPI_INTEGER,0,MPI_COMM_WORLD,io)
			call bcast_hamil()
			call sym_share(rmn,node,s)
		end if
#endif
		if (.not.standalone.and.bse_sym_check=='FULL'.and.product(ngrid)*nv*nc>max_full) &
			call sym_fail('FULL requires at most 2048 transitions')
		call full_ipa(b,node,nodes)
		call check_bands(s,b,rmn,ff,standalone,node,nodes)
		if (node/=0) return
		call sym_note('BSE_SYM check completed before the BSE solve')
		if (.not.standalone) then
			call sym_open_log(6)
			close(300)
		end if
	end subroutine

	subroutine full_ipa(b,node,nodes)
		type(bands),intent(out) :: b
		integer,intent(in) :: node,nodes
		integer :: first,last,i,j,n,nk,lo,hi,ierr
		integer,allocatable :: occ(:),st(:,:)
		real,allocatable :: e(:,:)
		complex,allocatable :: v(:,:)
		logical :: safev(w90basis),safec(w90basis),gap
		real,parameter :: degen=1.e-4
		character(512) :: line
		n=w90basis
		nk=product(ngrid)
		b%nk=nk
		b%nb=nv+nc
		b%nt=nv*nc
		if (b%nb>n.or.nocpf>=n) call sym_fail('C8: invalid band window or NOCPF')
		allocate(occ(nk),e(n,nk),v(n,n),b%k(nk,3),b%e(b%nb,nk),b%v(n,b%nb,nk))
		call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),b%k)
		call ipa_kblock(nodes,node,nk,first,last)
		occ=n
		do i=first,last
			call eigsys(nthreads,dft,systype,scs,exc,occ(i),ffactor,b%k(i,1),b%k(i,2),b%k(i,3),n,nvec, &
				rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,e(:,i),v,nocpf,fermishift,mag)
			lo=occ(i)-nv+1
			hi=occ(i)+nc
			if (lo>=1.and.hi<=n) b%v(:,:,i)=transpose(v(lo:hi,:))
		end do
#ifdef MPI
		if (nodes>1) then
			call ipa_share_kblocks_integer(occ,nk,MPI_COMM_WORLD,ierr)
			call ipa_share_kblocks_real(e,n,nk,MPI_COMM_WORLD,ierr,1048576)
			call ipa_share_kblocks_complex(b%v,n*b%nb,nk,MPI_COMM_WORLD,ierr,1048576)
		end if
#endif
		if (node/=0) return
		if (.not.all(ieee_is_finite(e))) call sym_fail('C8: nonfinite eigenvalues')
		safev=.true.
		safec=.true.
		gap=.true.
		do i=1,nk
			j=occ(i)
			safev(j+1:)=.false.
			safec(n-j+1:)=.false.
			if (j<=0.or.j>=n) then
				gap=.false.
				cycle
			end if
			if (nv<=j.and.nc<=n-j) b%e(:,i)=e(j-nv+1:j+nc,i)
			e(j+1:,i)=e(j+1:,i)-scs
			if (e(j+1,i)-e(j,i)<=degen) gap=.false.
			do lo=1,j-1
				if (e(j-lo+1,i)-e(j-lo,i)<=degen) safev(lo)=.false.
			end do
			do hi=1,n-j-1
				if (e(j+hi+1,i)-e(j+hi,i)<=degen) safec(hi)=.false.
			end do
		end do
		if (.not.gap.or..not.safev(nv).or..not.safec(nc)) then
			if (.not.gap) call sym_fail('C8: valence-conduction degeneracy or empty window. No safe windows on this mesh')
			do i=1,n,32
				write(line,'(a,32(1x,i0))') 'C8 safe NV',pack([(j,j=i,min(i+31,n))],safev(i:min(i+31,n)))
				call sym_note(line)
				write(line,'(a,32(1x,i0))') 'C8 safe NC',pack([(j,j=i,min(i+31,n))],safec(i:min(i+31,n)))
				call sym_note(line)
			end do
			call sym_fail('C8: window cuts a degenerate multiplet or exceeds the basis')
		end if
		allocate(st(nk*b%nt,4))
		call quantumnumbers2(n,nk,nc,nv,occ,occ,st)
		b%st=transpose(st)
		write(line,'(a,i0,a,i0,a,i0)') 'Full IPA k points ',nk,' ranks ',nodes,' transitions ',nk*b%nt
		call sym_note(line)
	end subroutine

	subroutine sewing(s,b,ig,k,kp,d,err)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: ig,k,kp
		complex(8),intent(out) :: d(b%nb,b%nb)
		real(8),intent(inout) :: err
		complex :: sk(w90basis,w90basis)
		complex(8) :: uc(w90basis,b%nb),test(b%nb,b%nb)
		integer :: h,j
		call overlap(w90basis,nvec,rvec,ovp,b%k(kp,1),b%k(kp,2),b%k(kp,3),sk)
		if (ig==0) then
			uc=conjg(b%v(:,:,k))
			if (s%basis%soc) then
				h=w90basis/2
				uc(:h,:)=conjg(b%v(h+1:,:,k))
				uc(h+1:,:)=-conjg(b%v(:h,:,k))
			end if
		else
			associate(o=>s%op(s%ids(ig)))
			call so_apply_ug(s%basis,o%block,matmul(transpose(s%lat),dble(o%off)),matmul(o%r,dble(b%k(k,:))), &
				b%nb,cmplx(b%v(:,:,k),kind=8),uc)
			end associate
		end if
		d=matmul(conjg(transpose(b%v(:,:,kp))),matmul(sk,uc))
		if (.not.all(ieee_is_finite(abs(d)))) call sym_fail('C8: nonfinite sewing matrix')
		d(:nv,nv+1:)=0
		d(nv+1:,:nv)=0
		test=matmul(conjg(transpose(d)),d)
		do j=1,b%nb
			test(j,j)=test(j,j)-1
		end do
		err=max(err,maxval(abs(test)))
	end subroutine

	subroutine transition(d,o)
		complex(8),intent(in) :: d(:,:)
		complex(8),intent(out) :: o(:,:)
		integer :: i,j
		do j=1,nc
			do i=1,nc
				o((i-1)*nv+1:i*nv,(j-1)*nv+1:j*nv)=d(nv+i,nv+j)*conjg(d(:nv,:nv))
			end do
		end do
	end subroutine

	subroutine optical(b,rmn,dip)
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		complex(8),allocatable,intent(out) :: dip(:,:,:)
		real,allocatable :: dmat(:,:,:,:)
		complex :: vert(nc,nv,3)
		integer :: i,j
		logical :: ok
		character(512) :: msg
		if (rmn%nrpts>0) then
			allocate(dmat(nvec,w90basis,w90basis,3))
			call rmn_dfts_dipoles(rmn,w90basis,nvec,rvec,rlat,ovp,sym_centres,dmat,ok,msg)
			if (.not.ok) call sym_fail('C9: '//msg)
		end if
		allocate(dip(b%nt,3,b%nk))
		do i=1,b%nk
			call optsp_s_kall(nv,nc,b%e(:nv,i),b%e(nv+1:,i),scs,efermi,fermishift,b%v(:,:nv,i),b%v(:,nv+1:,i), &
				b%k(i,1),b%k(i,2),b%k(i,3),sme,w90basis,nvec,rvec,hopmatrices,ihopmatrices,ovp,sym_centres, &
				vert(:,:,1),vert(:,:,2),vert(:,:,3))
			if (allocated(dmat)) call optdip_s_kall(nv,nc,b%e(:nv,i),b%e(nv+1:,i),scs,sme,b%v(:,:nv,i),b%v(:,nv+1:,i), &
				b%k(i,1),b%k(i,2),b%k(i,3),w90basis,nvec,rvec,dmat,vert(:,:,1),vert(:,:,2),vert(:,:,3))
			do j=1,3
				dip(:,j,i)=reshape(transpose(vert(:,:,j)),[b%nt])
			end do
		end do
		if (.not.all(ieee_is_finite(abs(dip)))) call sym_fail('C9: nonfinite optical vertex')
	end subroutine

	subroutine kernel_block(b,rmn,ff,k,l,h)
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		integer,intent(in) :: k,l
		complex(8),intent(out) :: h(:,:)
		integer :: i,j,u(4),v(4)
		complex :: matrizelbse,sk(w90basis,w90basis),phase(w90basis)
		! S and the Wannier phases are unused in both the fast and FF paths.
		sk=0
		phase=1
		do j=1,b%nt
			v=b%st(:,(l-1)*b%nt+j)
			do i=1,b%nt
				u=b%st(:,(k-1)*b%nt+i)
				h(i,j)=matrizelbse(coultype,ktol,w90basis,ediel,lc,ez,w,r0,ngrid,rlat,u, &
					b%e(u(3),k),b%e(u(2),k),b%v(:,u(3),k),b%v(:,u(2),k),b%k(k,:),v, &
					b%e(v(3),l),b%e(v(2),l),b%v(:,v(3),l),b%v(:,v(2),l),b%k(l,:),dft,nvec,rvec, &
					sk,sk,.false.,phase,phase,.false.,rmn,transpose(sym_centres),ff)
			end do
		end do
		if (.not.all(ieee_is_finite(abs(h)))) call sym_fail('C7: nonfinite BSE element')
	end subroutine

	subroutine kernel_setup(s,b,ff,pairs)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(ff_data),intent(inout) :: ff
		integer,allocatable,intent(out) :: pairs(:,:)
		integer :: i,j,nk,nimg,ncheck,step(3),k,l,face
		logical :: needr(b%nk),needc(b%nk),ok
		real(8) :: t1,t2
		real :: dev,spin
		character(512) :: msg
		nk=b%nk
		ncheck=20
		if (nk<=4.or.bse_sym_check=='FULL') ncheck=nk*nk
		allocate(pairs(2,ncheck))
		if (bse_sym_check=='FULL'.or.nk<=4) then
			do i=1,ncheck
				pairs(:,i)=[1+(i-1)/nk,1+mod(i-1,nk)]
			end do
		else
			! Use distinct pairs even on a 1D or 2D mesh. Include primitive steps
			! and tied shortest images at zone faces before sampling the interior.
			step=[ngrid(2)*ngrid(3),ngrid(3),1]
			pairs(:,1)=[1,1]
			i=1
			do j=1,3
				if (ngrid(j)==1) cycle
				i=i+1
				pairs(:,i)=[1,1+step(j)]
				face=ngrid(j)/2
				if (face<=1) cycle
				i=i+1
				pairs(:,i)=[1,1+step(j)*face]
			end do
			do while (i<ncheck)
				k=1+mod(7*i+3,nk)
				l=1+mod(i*i+5*i+1,nk)
				do while (any(pairs(1,:i)==k.and.pairs(2,:i)==l))
					l=mod(l,nk)+1
					if (l==1) k=mod(k,nk)+1
				end do
				i=i+1
				pairs(:,i)=[k,l]
			end do
		end if
		fk_active=.false.
		call bse_qfold_check(bse_qfold,rlat,bseff)
		if (bseff) then
			call ff_mesh_check(ff,transpose(b%k),rlat,ok,msg)
			if (.not.ok) call sym_fail('C7: '//msg)
			call ff_overlap_check(ff,b%st,b%v,transpose(b%k),rlat,dev)
			if (.not.ieee_is_finite(dev).or.dev>tol) call sym_fail('C7: inconsistent F(R,0) overlap')
			if (bseffexch) then
				spin=merge(2.,1.,systype=='NP')
				call ff_exchange_setup(ff,b%st,b%v,transpose(b%k),rlat,ngrid,sysdim,spin,bseffecut,ok,msg)
				if (.not.ok) call sym_fail('C7: '//msg)
				ff%exchange=.true.
			end if
			write(msg,'(a,i0)') 'C7 BSE_FF exchange G count ',ff%ng
		else
			needr=.false.
			needc=.false.
			do i=1,ncheck
				needr(s%km(pairs(1,i),:))=.true.
				needc(s%km(pairs(2,i),:))=.true.
				if (s%tr) then
					needr(s%partner(pairs(1,i)))=.true.
					needc(s%partner(pairs(2,i)))=.true.
				end if
			end do
			call fk_setup(w90basis,nvec,b%nb,nk,rvec,ovp,transpose(b%k),rlat,b%v,sym_centres, &
				max(1,bse_qfold),needr,needc,.false.,nimg,t1,t2)
			fk_active=.true.
			write(msg,'(a,a,a,i0)') 'C7 fast ',trim(coultype),' images ',nimg
		end if
		call sym_note(msg)
	end subroutine

	subroutine check_bands(s,b,rmn,ff,standalone,node,nodes)
		integer,intent(in) :: node,nodes
#ifdef MPI
		integer :: ierr
#endif
		type(sym_state),intent(inout) :: s
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(inout) :: ff
		logical,intent(in) :: standalone
		integer :: i,k,l,ig,nk,nt,p,q,idx(b%nk),owner
		integer,allocatable :: pairs(:,:)
		real(8) :: err,unit,ddev,scale,delta,res,trres,absmax
		complex(8) :: chi(s%n),cv,cc
		complex(8),allocatable :: d(:,:,:),dip(:,:,:),left(:,:),right(:,:),h(:,:),hg(:,:),ref(:,:,:)
		character(512) :: line
		logical :: full
		nk=b%nk
		nt=b%nt
		full=bse_sym_check=='FULL'
		allocate(d(b%nb,b%nb,nk))
		chi=0
		unit=0
		ddev=0
		res=0
		absmax=0
		trres=0
		if (.not.standalone.and.node==0) then
			call optical(b,rmn,dip)
			call kernel_setup(s,b,ff,pairs)
			allocate(left(nt,nt),right(nt,nt),h(nt,nt),hg(nt,nt))
			! Only FULL caches the entire matrix. Keep both triangles to test the actual kernel.
			if (full) then
				allocate(ref(nt,nt,nk*nk))
				do i=1,nk*nk
					call kernel_block(b,rmn,ff,pairs(1,i),pairs(2,i),ref(:,:,i))
				end do
			end if
		end if
		do ig=s%n,merge(0,1,s%tr.and..not.standalone),-1
			if (ig==0) then
				idx=s%partner
			else
				idx=s%km(:,ig)
			end if
			! Distribute operations, preserving the order of sums on the report rank.
			owner=mod(ig,nodes)
			if (node==owner) then
				err=0
				do k=1,nk
					call sewing(s,b,ig,k,idx(k),d(:,:,k),err)
				end do
			end if
#ifdef MPI
			if (owner/=0) then
				if (node==owner) then
					call MPI_Send(err,1,MPI_DOUBLE_PRECISION,0,1,MPI_COMM_WORLD,ierr)
					call MPI_Send(d,size(d),MPI_DOUBLE_COMPLEX,0,2,MPI_COMM_WORLD,ierr)
				else if (node==0) then
					call MPI_Recv(err,1,MPI_DOUBLE_PRECISION,owner,1,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
					call MPI_Recv(d,size(d),MPI_DOUBLE_COMPLEX,owner,2,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
				end if
			end if
#endif
			if (node/=0) cycle
			do k=1,nk
				if (ig==0.or.idx(k)/=k) cycle
				cc=sum([(d(i,i,k),i=nv+1,b%nb)])
				cv=sum([(d(i,i,k),i=1,nv)])
				chi(ig)=chi(ig)+cc*conjg(cv)
			end do
			unit=max(unit,err)
			if (err>1.d-3) then
				write(line,'(a,i0,a,es12.4)') 'C8: non-unitary sewing, operation ',ig,' residual ',err
				call sym_fail(line)
			end if
			if (standalone) cycle
			if (ig>0) then
				do k=1,nk
					call transition(d(:,:,k),left)
					ddev=max(ddev,maxval(abs(dip(:,:,idx(k))-matmul(matmul(left,dip(:,:,k)),transpose(s%ir%rot(:,:,ig))))))
				end do
			end if
			do i=1,size(pairs,2)
				k=pairs(1,i)
				l=pairs(2,i)
				p=idx(k)
				q=idx(l)
				if (full) then
					h=ref(:,:,i)
					hg=ref(:,:,(p-1)*nk+q)
				else
					call kernel_block(b,rmn,ff,k,l,h)
					call kernel_block(b,rmn,ff,p,q,hg)
				end if
				if (ig==0) h=conjg(h)
				call transition(d(:,:,k),left)
				call transition(d(:,:,l),right)
				! Use the same elementwise scale as rb_kernel_check. Transform the
				! full multiplet, since individual eigenvectors have arbitrary gauges.
				h=matmul(matmul(left,h),conjg(transpose(right)))
				delta=maxval(abs(hg-h))
				scale=maxval(abs(hg-h)/(1.d0+abs(hg)))
				if (ig==0) then
					trres=max(trres,scale)
				else
					absmax=max(absmax,delta)
					res=max(res,scale)
				end if
			end do
		end do
		if (node/=0) return
		if (.not.standalone) then
			if (fk_active) call fk_free()
			fk_active=.false.
			if (bseff) call ff_destroy(ff)
			write(line,'(a,es12.4)') 'C8 max sewing unitarity error ',unit
			call sym_note(line)
			write(line,'(a,a,i0,2(a,es12.4))') 'C7 ',merge('FULL    ','sampled ',full),size(pairs,2), &
				' k pairs, max absolute ',absmax,' relative ',res
			call sym_note(line)
			if (res>tol) call sym_fail('C7: BSE kernel violates spatial covariance')
			if (s%tr) then
				write(line,'(a,es12.4)') 'C7T time reversal relative ',trres
				call sym_note(line)
				if (trres>tol) then
					if (bse_sym_strict) call sym_fail('C7T: time reversal broken')
					call sym_note('C7T failed, falling back to PG')
					s%tr=.false.
				end if
			end if
			ddev=ddev/max(1.d-12,maxval(abs(dip)))
			write(line,'(a,es12.4)') 'C9 optical relative ',ddev
			call sym_note(line)
			if (ddev>tol.or.s%bad_position) then
				call sym_note('C9 warning: optical covariance or raw position data failed')
				if (bse_sym_irreps=='BRIGHT'.or.bse_sym_strict) call sym_fail('C9: BRIGHT requires covariant dipoles')
			end if
		end if
		call prediction(s,chi,nt*nk)
	end subroutine

	subroutine prediction(s,chi,n)
		type(sym_state),intent(in) :: s
		complex(8),intent(in) :: chi(:)
		integer,intent(in) :: n
		integer :: i,j,m(s%ir%nirr),total,p,even
		real(8) :: dev,mem,cost
		character(1025) :: list,word,line
		logical :: take(s%ir%nirr)
		call si_decompose(s%ir,chi,m,dev)
		total=sum(s%ir%dim(:size(m))*m)
		if (total/=n.or.minval(m)<0.or.dev>1.d-3) call sym_fail('C10: inconsistent sewing characters or dimension')
		take=.false.
		select case (bse_sym_irreps)
		case ('ALL')
			take=.true.
		case ('BRIGHT')
			take=s%ir%nvec(:size(m))>0
		case default
			list=trim(bse_sym_irreps)//','
			do while (len_trim(list)>0)
				p=index(list,',')
				word=adjustl(list(:p-1))
				list=adjustl(list(p+1:))
				do j=1,size(m)
					if (word==s%ir%label(j)) exit
				end do
				if (j>size(m)) call sym_fail('C10: unknown irrep '//word)
				take(j)=.true.
			end do
		end select
		write(line,'(a,i0,a,i0,a,l1)') 'C10 classes ',s%ir%ncls,' sum(d*n) = N = ',total,' time reversal ',s%tr
		call sym_note(line)
		call sym_note('C10 irrep   dim  FS   multiplicity  vector copies  bright  selected')
		do i=1,size(m)
			write(line,'(a,a8,i4,i4,i14,i14,2l9)') 'C10 ',s%ir%label(i),s%ir%dim(i),s%ir%fs(i),m(i), &
				s%ir%nvec(i),s%ir%nvec(i)>0,take(i)
			call sym_note(line)
		end do
		do i=1,s%n
			select case(s%ir%oplabel(i))
			case ('i','sh','sv','sd','s')
				even=nint((n+dble(chi(i)))/2)
				write(line,'(a,i0,1x,a,a,i0,a,i0)') 'C10 parity op ',s%ids(i),trim(s%ir%oplabel(i)), &
					' even ',even,' odd ',n-even
				call sym_note(line)
			end select
		end do
		mem=sum(dble(m)**2)
		cost=sum(dble(m)**3)
		write(line,'(a,es12.4,a,es12.4,a,es12.4)') 'C10 PG complex blocks MiB ',8*mem/2**20, &
			' full MiB ',8*dble(n)**2/2**20,' cubic work fraction ',cost/dble(n)**3
		call sym_note(line)
		if (s%tr) then
			! Estimate real storage for FS +1 and one complex block per conjugate
			! pair. No real reduction is assumed for quaternionic representations.
			mem=0
			do i=1,size(m)
				if (s%ir%fs(i)==0) then
					j=s%ir%conj(i)
					if (m(i)/=m(j)) call sym_fail('C10: unequal multiplicities for a time-reversed pair')
					if (j<i) cycle
				end if
				mem=mem+merge(4,8,s%ir%fs(i)==1)*dble(m(i))**2
			end do
			write(line,'(a,es12.4)') 'C10 predicted ALL block storage MiB ',mem/2**20
			call sym_note(line)
		end if
	end subroutine
end module sym_checks
