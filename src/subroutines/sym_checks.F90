module sym_checks
	! The IPA reconstructs every star before testing the full-mesh observables.
	use input_variables
	use hamiltonian_input_variables
	use sym_model
	use sym_blocks, only: transition,kernel_block,kernel_view
	use sym_pg, only: pg_solve
	use sym_irreps, only: si_decompose,si_maxop
	use sym_ipa, only: bands,irreducible_ipa,optical,sewing
	use bse_formfactor, only: ff_data,ff_mesh_check,ff_overlap_check,ff_exchange_setup,ff_destroy
	use bse_fastkernel, only: fk_setup,fk_active,fk_free
	use bse_q_optics, only: rmn_data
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
	! Largest fraction of the dipole weight outside the vector irreps that
	! is treated as noise. Weights are quadratic in the covariance error.
	real(8),parameter :: dark_tol=1.d-6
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
		call irreducible_ipa(s,b,node,nodes)
		call check_bands(s,b,rmn,ff,standalone,node,nodes)
		! The dielectric and emission postprocessors read the model again.
		deallocate(rvec,hopmatrices,ihopmatrices,ovp,ffactor,sym_centres)
#ifdef MPI
		if (.not.standalone.and.bse_sym_check=='F') call MPI_Barrier(MPI_COMM_WORLD,io)
#endif
		if (node/=0) return
		close(200)
		if (standalone.or.bse_sym_check/='F') call sym_note('BSE_SYM check completed before the BSE solve')
		if (.not.standalone) then
			call sym_open_log(6)
			close(300)
		end if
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
		type(bands),intent(inout) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(inout) :: ff
		logical,intent(in) :: standalone
		integer :: i,k,l,ig,nk,nt,p,q,idx(b%nk),owner
		integer,allocatable :: pairs(:,:)
		real(8) :: err,unit,ddev,scale,delta,res,trres,absmax
		complex(8) :: chi(s%n),cv,cc,cw(3,s%n)
		complex(8),allocatable :: d(:,:,:),dip(:,:,:),left(:,:),right(:,:),h(:,:),hg(:,:),ref(:,:,:),od(:,:)
		character(512) :: line
		logical :: full,solve
		type(kernel_view) :: view
		integer :: m(s%ir%nirr),a
		logical :: take(s%ir%nirr)
		real(8) :: wgt(s%ir%nirr),weight,outside
		complex(8),allocatable :: uc(:,:),test(:,:)
		complex,allocatable :: sv(:,:,:),sk(:,:)
		nk=b%nk
		nt=b%nt
		full=bse_sym_check=='FULL'
		solve=.not.standalone.and.bse_sym_check=='F'
		! Keep the N x N overlap off the stack and reuse it for every sewing.
		call view%init(b)
		allocate(d(b%nb,b%nb,nk),uc(w90basis,b%nb),test(b%nb,b%nb))
		chi=0
		unit=0
		ddev=0
		res=0
		absmax=0
		trres=0
		cw=0
		if (.not.standalone) call optical(b,rmn,dip,node,nodes)
		if (.not.standalone.and.node==0) then
			call kernel_setup(s,b,ff,pairs)
			allocate(left(nt,nt),right(nt,nt),h(nt,nt),hg(nt,nt),od(nt,3))
			! Only FULL caches the entire matrix. Keep both triangles to test the actual kernel.
			if (full) then
				allocate(ref(nt,nt,nk*nk))
				do i=1,nk*nk
					call kernel_block(view,b,rmn,ff,pairs(1,i),pairs(2,i),ref(:,:,i))
				end do
			end if
		end if
		! S(k) c(k), once for all the operations
		allocate(sv(w90basis,b%nb,nk),sk(w90basis,w90basis))
		!$omp parallel do private(k,sk) num_threads(min(nthreads,nk))
		do k=1,nk
			call overlap(w90basis,nvec,rvec,ovp,b%k(k,1),b%k(k,2),b%k(k,3),sk)
			sv(:,:,k)=matmul(sk,b%v(:,:,k))
		end do
		!$omp end parallel do
		deallocate(sk)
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
				!$omp parallel do private(k,uc,test) reduction(max:err) num_threads(min(nthreads,nk))
				do k=1,nk
					call sewing(s,b,ig,k,idx(k),d(:,:,k),err,view%sk,uc,test,sv(:,:,idx(k)))
				end do
				!$omp end parallel do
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
				! The elementwise test compares each dipole with its image. The
				! weights <d_a|O_g|d_a> give the projections on every irrep.
				do k=1,nk
					call transition(d(:,:,k),left)
					od=matmul(left,dip(:,:,k))
					ddev=max(ddev,maxval(abs(dip(:,:,idx(k))-matmul(od,transpose(s%ir%rot(:,:,ig))))))
					do a=1,3
						cw(a,ig)=cw(a,ig)+dot_product(dip(:,a,idx(k)),od(:,a))
					end do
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
					call kernel_block(view,b,rmn,ff,k,l,h)
					call kernel_block(view,b,rmn,ff,p,q,hg)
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
		deallocate(sv)
		if (node==0.and..not.standalone) then
			if (fk_active) call fk_free()
			fk_active=.false.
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
			! The elementwise error grows with the number of bands and is
			! only reported. Decisions use the weight in each irrep.
			ddev=ddev/max(1.d-12,maxval(abs(dip)))
			write(line,'(a,es12.4)') 'C9 optical relative ',ddev
			call sym_note(line)
			weight=sum(abs(dip)**2)
			do i=1,s%ir%nirr
				wgt(i)=0
				do a=1,3
					wgt(i)=wgt(i)+real(sum(conjg(s%ir%chi(:s%n,i))*cw(a,:)),8)
				end do
				wgt(i)=wgt(i)*s%ir%dim(i)/(dble(s%n)*max(weight,tiny(weight)))
				write(line,'(3a,es12.4)') 'C9 weight ',trim(s%ir%label(i)),' ',wgt(i)
				call sym_note(line)
			end do
			outside=sum(max(0.d0,wgt),mask=s%ir%nvec(:s%ir%nirr)==0)
			write(line,'(2(a,es12.4))') 'C9 dipole weight outside the vector irreps ',outside, &
				' closure ',abs(sum(wgt)-1)
			call sym_note(line)
			if (weight>0.and.abs(sum(wgt)-1)>1.d-3) call sym_fail('C9: dipole weights do not add up')
			if (outside>dark_tol.or.s%bad_position) then
				call sym_note('C9 warning: dipoles outside the vector irreps or raw position data failed')
				if (bse_sym_strict) call sym_fail('C9: dipoles are not covariant')
			end if
			call prediction(s,chi,nt*nk,m,take,wgt)
		else if (node==0) then
			call prediction(s,chi,nt*nk,m,take)
		end if
		if (solve) then
			if (node==0) deallocate(left,right,h,hg,od,pairs)
			deallocate(uc,test)
#ifdef MPI
			! C7T can change the choice of spatial or grey stars after
			! the IPA. Every rank must follow the same block sequence.
			call MPI_Bcast(s%tr,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
			call MPI_Bcast(m,size(m),MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			call MPI_Bcast(take,size(take),MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
#endif
			deallocate(d)
			call pg_solve(s,b,view,rmn,ff,dip,m,take,node,nodes)
		end if
		if (.not.standalone.and.bseff) call ff_destroy(ff)
	end subroutine

	subroutine prediction(s,chi,n,m,take,wgt)
		type(sym_state),intent(in) :: s
		complex(8),intent(in) :: chi(:)
		integer,intent(in) :: n
		real(8),optional,intent(in) :: wgt(:)
		integer :: i,j,total,p,even
		integer,intent(out) :: m(:)
		real(8) :: dev,mem,cost
		character(1025) :: list,word,line
		logical,intent(out) :: take(:)
		call si_decompose(s%ir,chi,m,dev)
		total=sum(s%ir%dim(:size(m))*m)
		if (total/=n.or.minval(m)<0.or.dev>1.d-3) call sym_fail('C10: inconsistent sewing characters or dimension')
		take=.false.
		select case (bse_sym_irreps)
		case ('ALL')
			take=.true.
		case ('BRIGHT')
			take=s%ir%nvec(:size(m))>0
			! Dipoles that are not exactly covariant give weight to other
			! irreps. Solve the heaviest of those until the omitted weight
			! is within the tolerance of the C9 warning.
			if (present(wgt)) then
				do while (sum(max(0.d0,wgt(:size(m))),mask=.not.take.and.m>0)>dark_tol)
					i=maxloc(wgt(:size(m)),mask=.not.take.and.m>0,dim=1)
					take(i)=.true.
					write(line,'(3a,es12.4)') 'C9 BRIGHT adds ',trim(s%ir%label(i)),' dipole weight ',wgt(i)
					call sym_note(line)
				end do
			end if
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
		if (present(wgt).and..not.all(take)) then
			write(line,'(a,es12.4)') 'C9 omitted irreps carry dipole weight ', &
				sum(max(0.d0,wgt(:size(m))),mask=.not.take)
			call sym_note(line)
		end if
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
