module sym_blocks
	! The transition basis is sparse in k. A column and all its partners
	! have support on one spatial star. Store only those rows.
	use input_variables, only: nv,nc,coultype,ktol,ediel,lc,ez,w,r0,ngrid,dft,bse_qfold,bseff
	use hamiltonian_input_variables, only: w90basis,nvec,rvec,rlat,ovp
	use sym_model, only: sym_state,sym_centres,sym_fail,sym_note
	use sym_ipa, only: bands
	use sym_dist, only: pg_block,process_grid
#ifdef MPI
	use mpi
#endif
	use sym_time, only: tr_real_basis,tr_complex_pair
	use bse_formfactor, only: ff_data
	use bse_fastkernel, only: fk_setup,fk_active,fk_free
	use bse_q_optics, only: rmn_data
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: kernel_view,transition,kernel_block,pg_star,pg_basis,pg_build
#ifdef MPI
	public :: share_stars
#endif

	type kernel_view
		real,allocatable :: k(:,:),centres(:,:)
		complex,allocatable :: sk(:,:),phase(:)
	contains
		procedure :: init => init_view
	end type
	type local_basis
		integer :: first,last
		logical :: has_row=.false.,has_col=.false.
		complex(8),allocatable :: e(:,:,:,:) ! transition, local copy, partner, point in star
	end type
	type pg_star
		integer,allocatable :: k(:) ! the seed is first
		logical :: paired=.false. ! two spatial stars related by time reversal
		type(local_basis),allocatable :: basis(:)
	end type
contains
	subroutine init_view(view,b)
		class(kernel_view),intent(out) :: view
		type(bands),intent(in) :: b
		view%k=transpose(b%k)
		view%centres=transpose(sym_centres)
		! The overlap is C8 scratch. Both it and phase are unused arguments
		! of matrizelbse in the fast and form-factor kernels.
		allocate(view%sk(w90basis,w90basis),view%phase(w90basis))
		view%phase=1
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

	subroutine kernel_block(view,b,rmn,ff,k,l,h,ok)
		type(kernel_view),intent(in) :: view
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		integer,intent(in) :: k,l
		complex(8),intent(out) :: h(:,:)
		integer :: i,j,u(4),v(4)
		logical,optional,intent(out) :: ok
		complex :: matrizelbse
		! S and the Wannier phases are unused in both the fast and FF paths.
		do j=1,b%nt
			v=b%st(:,(l-1)*b%nt+j)
			do i=1,b%nt
				u=b%st(:,(k-1)*b%nt+i)
				h(i,j)=matrizelbse(coultype,ktol,w90basis,ediel,lc,ez,w,r0,ngrid,rlat,u, &
					b%e(u(3),k),b%e(u(2),k),b%v(:,u(3),k),b%v(:,u(2),k),view%k(:,k),v, &
					b%e(v(3),l),b%e(v(2),l),b%v(:,v(3),l),b%v(:,v(2),l),view%k(:,l),dft,nvec,rvec, &
					view%sk,view%sk,.false.,view%phase,view%phase,.false.,rmn,view%centres,ff)
			end do
		end do
		if (present(ok)) then
			ok=all(ieee_is_finite(abs(h)))
		else if (.not.all(ieee_is_finite(abs(h)))) then
			call sym_fail('C7: nonfinite BSE element')
		end if
	end subroutine

	subroutine pg_basis(s,b,seed_d,tr_d,m,stars)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		complex(8),intent(in) :: seed_d(:,:,:,:),tr_d(:,:,:)
		integer,intent(in) :: m(:)
		type(pg_star),allocatable,intent(out) :: stars(:)
		integer :: a,g,r,n,j,d,seed,k,ia,offset(size(m)),coset(s%n),nt
		complex(8),allocatable :: op(:,:,:)
		real(8) :: err,terr
		integer,allocatable :: seeds(:),index_of(:)
		character(160) :: msg
		character(3) :: mode

		mode=merge('ALL','PG ',s%tr)
		nt=b%nt
		if (s%tr) then
			seeds=s%grey
		else
			seeds=s%seeds
		end if
		! Keep sewing for every spatial seed until C7T has decided whether
		! the kernel admits the additional antiunitary symmetry.
		allocate(stars(size(seeds)),op(nt,nt,s%n),index_of(b%nk))
		index_of=0
		index_of(s%seeds)=[(a,a=1,size(s%seeds))]
		terr=0
		offset=0
		err=0
		do a=1,size(stars)
			seed=seeds(a)
			ia=index_of(seed)
			if (ia==0) call sym_fail('C5: invalid spatial representative')
			n=s%n/s%little(seed)
			associate(star=>stars(a))
			allocate(star%k(n),star%basis(size(m)))
			star%k(1)=seed
			r=1
			coset(1)=1
			do g=1,s%n
				call transition(seed_d(:,:,g,ia),op(:,:,g))
				k=s%km(seed,g)
				if (any(star%k(:r)==k)) cycle
				r=r+1
				if (r>n) call sym_fail('PG: inconsistent orbit size')
				star%k(r)=k
				coset(r)=g
			end do
			if (r/=n) call sym_fail('PG: incomplete orbit')
			do j=1,size(m)
				d=s%ir%dim(j)
				call star_basis(s,seed,coset(:n),op,j,d,star%basis(j),err)
			end do
			if (s%tr) call time_basis(s,star,tr_d,nt,terr)
			do j=1,size(m)
				associate(v=>star%basis(j))
				v%first=offset(j)+1
				offset(j)=offset(j)+size(v%e,2)
				v%last=offset(j)
				end associate
			end do
			if (sum([(size(star%basis(j)%e,2)*s%ir%dim(j),j=1,size(m))])/=nt*size(star%k)) &
				call sym_fail('PG: incomplete star basis')
			end associate
		end do
		if (s%tr) then
			write(msg,'(a,i0,a,i0,a,es12.4)') 'ALL grey stars ',size(stars),' paired ',count(stars%paired), &
				' maximum T basis error ',terr
			call sym_note(msg)
			if (.not.ieee_is_finite(terr).or.terr>1.d-3) call sym_fail('ALL: inconsistent time-reversal sewing')
		end if
		write(msg,'(a,i0)') trim(mode)//' sparse partner entries ',sum([(int(size(stars(a)%k),8)**2,a=1,size(stars))])*nt*nt
		call sym_note(msg)
		if (any(offset/=m)) call sym_fail('PG: star multiplicities disagree with C10')
		write(msg,'(a,es12.4)') trim(mode)//' maximum partner orthonormality error ',err
		call sym_note(msg)
		if (.not.ieee_is_finite(err).or.err>1.d-3) call sym_fail('PG: non-orthogonal partners')
	end subroutine

	subroutine time_basis(s,star,tr_d,nt,err)
		type(sym_state),intent(in) :: s
		type(pg_star),intent(inout) :: star
		complex(8),intent(in) :: tr_d(:,:,:)
		integer,intent(in) :: nt
		real(8),intent(inout) :: err
		integer :: m,r,k,l,j,p,i,nb
		integer,allocatable :: map(:)
		complex(8),allocatable :: theta(:,:,:),sq(:,:)
		m=size(star%k)
		nb=size(tr_d,1)
		allocate(map(m),theta(nt,nt,m),sq(nb,nb))
		star%paired=.not.any(star%k==s%partner(star%k(1)))
		do r=1,m
			k=star%k(r)
			l=s%partner(k)
			if (star%paired) then
				map(r)=r
			else
				map(r)=findloc(star%k,l,dim=1)
				if (map(r)==0) call sym_fail('ALL: incomplete time-reversal orbit')
			end if
			! The spinor minus sign occurs twice on a transition. Form
			! D_c (x) D_v* even at fourfold sticking points and at TRIM.
			sq=matmul(tr_d(:,:,l),conjg(tr_d(:,:,k)))
			do i=1,nb
				sq(i,i)=sq(i,i)-merge(-1,1,s%basis%soc)
			end do
			err=max(err,maxval(abs(sq)))
			call transition(tr_d(:,:,k),theta(:,:,r))
		end do
		do j=1,s%ir%nirr
			select case (s%ir%fs(j))
			case (1)
				if (.not.s%ir%isreal(j)) call sym_fail('ALL: missing real orthogonal irrep')
				call tr_real_basis(star%basis(j)%e,theta,map,star%paired,err)
			case (0)
				p=s%ir%conj(j)
				if (j>p) cycle
				call tr_complex_pair(star%basis(j)%e,star%basis(p)%e,theta,map,star%paired)
			case default
				call sym_fail('ALL: unsupported Frobenius-Schur indicator')
			end select
		end do
		if (star%paired) star%k=[star%k,s%partner(star%k)]
	end subroutine

	subroutine star_basis(s,seed,coset,op,j,d,v,err)
		! Stack the d partners of each candidate P_1j |seed,t> at the seed.
		! Apart from the common d/|star| factor this is the projector
		! A = sum_h conj(D(h)) (x) O_h / |little group|, with h fixing the
		! seed. Its range gives ALL partner columns, including j /= 1.
		! This SVD is only d*nt square even for a general k with a long star.
		type(sym_state),intent(in) :: s
		integer,intent(in) :: seed,coset(:),j,d
		complex(8),intent(in) :: op(:,:,:)
		type(local_basis),intent(out) :: v
		real(8),intent(inout) :: err
		integer :: n,g,i,l,r,t,p,q,nt,rank,info,lw
		complex(8),allocatable :: a(:,:),work(:),gram(:,:),x(:,:)
		complex(8) :: wq(1),u(1,1),vt(1,1)
		real(8),allocatable :: sv(:),rw(:)
		nt=size(op,1)
		n=nt*d
		allocate(a(n,n),sv(n),rw(5*n))
		a=0
		do g=1,s%n
			if (s%km(seed,g)/=seed) cycle
			do l=1,d
				q=(l-1)*nt
				do i=1,d
					p=(i-1)*nt
					a(p+1:p+nt,q+1:q+nt)=a(p+1:p+nt,q+1:q+nt)+conjg(s%ir%mat(i,l,g,j))*op(:,:,g)
				end do
			end do
		end do
		a=a/s%little(seed)
		call zgesvd('O','N',n,n,a,n,sv,u,1,vt,1,wq,-1,rw,info)
		if (info/=0) call sym_fail('PG: SVD workspace query failed')
		lw=max(3*n,int(real(wq(1))))
		allocate(work(lw))
		call zgesvd('O','N',n,n,a,n,sv,u,1,vt,1,work,lw,rw,info)
		if (info/=0) call sym_fail('PG: SVD failed')
		if (.not.all(ieee_is_finite(sv)).or.maxval(min(sv,abs(1-sv)))>1.d-3) &
			call sym_fail('PG: little-group projector singular values differ from zero and one')
		rank=count(sv>0.5d0)
		allocate(v%e(nt,rank,d,size(coset)))
		if (rank==0) return
		! The partners have equal norm over the star. Lift the normalized
		! seed columns using E_i(g k) = O_g sum_l conj(D_il(g)) E_l(k).
		do i=1,d
			v%e(:,:,i,1)=a((i-1)*nt+1:i*nt,:rank)*sqrt(dble(d)/size(coset))
		end do
		allocate(x(nt,rank))
		do r=2,size(coset)
			g=coset(r)
			do i=1,d
				x=0
				do l=1,d
					x=x+conjg(s%ir%mat(i,l,g,j))*v%e(:,:,l,1)
				end do
				v%e(:,:,i,r)=matmul(op(:,:,g),x)
			end do
		end do
		allocate(gram(rank,rank))
		do i=1,d
			do l=1,i
				gram=0
				do r=1,size(coset)
					gram=gram+matmul(conjg(transpose(v%e(:,:,i,r))),v%e(:,:,l,r))
				end do
				if (i==l) then
					do t=1,rank
						gram(t,t)=gram(t,t)-1
					end do
				end if
				err=max(err,maxval(abs(gram)))
			end do
		end do
	end subroutine

#ifdef MPI
	subroutine share_stars(s,b,stars,node)
		! The SVD and T factorization have arbitrary gauges. Send the
		! actual sparse columns from rank zero, in the order used for C10.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(pg_star),allocatable,intent(inout) :: stars(:)
		integer,intent(in) :: node
		integer :: a,j,ns,nj,nk,info(2+2*s%n),ierr
		nj=s%ir%nirr
		ns=merge(size(s%grey),size(s%seeds),s%tr)
		if (node/=0) allocate(stars(ns))
		do a=1,ns
			associate(star=>stars(a))
			if (node==0) then
				info(1:2)=[size(star%k),merge(1,0,star%paired)]
				info(3:2+nj)=star%basis%first
				info(3+nj:2+2*nj)=star%basis%last
			end if
			call MPI_Bcast(info,2+2*nj,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			nk=info(1)
			if (node/=0) then
				allocate(star%k(nk),star%basis(nj))
				star%paired=info(2)/=0
				star%basis%first=info(3:2+nj)
				star%basis%last=info(3+nj:2+2*nj)
			end if
			call MPI_Bcast(star%k,nk,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			do j=1,nj
				associate(v=>star%basis(j))
				if (node/=0) allocate(v%e(b%nt,v%last-v%first+1,s%ir%dim(j),nk))
				if (v%last>=v%first) call share_columns(v%e,size(v%e,kind=8))
				end associate
			end do
			end associate
		end do
	end subroutine

	subroutine share_columns(e,n)
		complex(8),intent(inout) :: e(*)
		integer(8),intent(in) :: n
		integer(8) :: pos
		integer :: ierr
		do pos=1,n,1048576
			call MPI_Bcast(e(pos),int(min(1048576_8,n-pos+1)),MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
			if (ierr/=MPI_SUCCESS) call sym_fail('MPI: sharing symmetry columns')
		end do
	end subroutine
#endif

	subroutine pg_build(s,b,view,rmn,ff,stars,m,blocks,g)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(kernel_view),intent(in) :: view
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		type(pg_star),intent(inout) :: stars(:)
		integer,intent(in) :: m(:)
		type(pg_block),intent(inout) :: blocks(:)
		type(process_grid),intent(in) :: g
		logical :: needr(b%nk),needc(b%nk)
		integer :: i,a,c,nimg,ns,ierr,counts(3)
		integer(8) :: pairs,nelem,nreal,ncomplex,logical_pairs,work(2)
		real(8) :: t1,t2,dev
		character(240) :: msg
		character(3) :: mode
		mode=merge('ALL','PG ',s%tr)
		ns=size(stars)
		nreal=0
		ncomplex=0
		do i=1,size(m)
			associate(z=>blocks(i))
			if (z%owner/=i.or.m(i)==0) cycle
			if (z%real_form) then
				nreal=nreal+int(m(i),8)**2
				allocate(z%hr(z%nr,z%nc))
			else
				ncomplex=ncomplex+int(m(i),8)**2
				allocate(z%h(z%nr,z%nc))
			end if
			! Each star has a contiguous range of copies in every irrep,
			! possibly crossing one or more BLACS tile boundaries.
			do a=1,ns
				associate(v=>stars(a)%basis(i))
				v%has_row=any(z%row(v%first:v%last)>0)
				v%has_col=any(z%col(v%first:v%last)>0)
				end associate
			end do
			end associate
		end do
		nelem=nreal+ncomplex
		if (s%tr) then
			write(msg,'(3(a,i0),a,f12.3)') 'ALL sum(n_Gamma^2) ',nelem,' real ',nreal,' complex ',ncomplex, &
				' matrices MiB ',(4.d0*nreal+8.d0*ncomplex)/2**20
		else
			write(msg,'(a,i0,a,i0,a,f12.3)') 'PG sum(n_Gamma^2) ',nelem,' largest block ',maxval(m), &
				' complex matrices MiB ',nelem*8.d0/2**20
		end if
		if (g%rank==0) call sym_note(msg)
		if (.not.bseff) then
			needr=.false.
			needc=.false.
			do a=1,ns
				do c=a,ns
					if (.not.needed(stars(a),stars(c),blocks)) cycle
					needr(stars(a)%k(1))=.true.
					needc(stars(c)%k)=.true.
				end do
			end do
			call fk_setup(w90basis,nvec,b%nb,b%nk,rvec,ovp,view%k,rlat,b%v,sym_centres, &
				max(1,bse_qfold),needr,needc,.false.,nimg,t1,t2)
			fk_active=.true.
			counts=[count(needr),count(needc),nimg]
#ifdef MPI
			if (g%active) call MPI_Allreduce(MPI_IN_PLACE,counts,3,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
			write(msg,'(a,i0,a,i0,a,i0)') trim(mode)//' fast seed rows ',counts(1),' columns ',counts(2),' images ',counts(3)
			if (g%active) msg=trim(msg)//' (maxima per rank)'
			if (g%rank==0) call sym_note(msg)
		end if
		! No redistribution. For ELPA the owner of a lower tile computes
		! the adjoint of the same upper seed projection as its counterpart.
		! Keep all transitions of a (seed k, column k) pair on one thread.
		pairs=0
		logical_pairs=0
		dev=0
		!$omp parallel do collapse(2) schedule(dynamic) reduction(+:pairs,logical_pairs) reduction(max:dev)
		do a=1,ns
			do c=1,ns
				if (c<a) cycle
				! Count a pair once if the two stars share an irrep, even
				! when more than one rank owns part of its projection.
				if (g%active.and.g%rank==0) then
					if (any(stars(a)%basis%first<=stars(a)%basis%last.and. &
						stars(c)%basis%first<=stars(c)%basis%last)) logical_pairs=logical_pairs+size(stars(c)%k)
				end if
				if (.not.needed(stars(a),stars(c),blocks)) cycle
				call project_pair(view,b,rmn,ff,stars(a),stars(c),a==c,blocks,dev)
				pairs=pairs+size(stars(c)%k)
			end do
		end do
		!$omp end parallel do
		if (fk_active) call fk_free()
		if (.not.g%active) logical_pairs=pairs
#ifdef MPI
		if (g%active) then
			call MPI_Allreduce(MPI_IN_PLACE,dev,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
			call MPI_Allreduce(pairs,work(1),1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
			call MPI_Allreduce(pairs,work(2),1,MPI_INTEGER8,MPI_MAX,MPI_COMM_WORLD,ierr)
			if (g%rank==0) then
				write(msg,'(a,i0,a,i0)') 'MPI seed k pairs across ranks ',work(1),' max per rank ',work(2)
				call sym_note(msg)
			end if
		end if
#endif
		write(msg,'(a,i0,a,i0,a,es12.4)') trim(mode)//' seed k pairs ',logical_pairs,' of ',int(ns,8)*b%nk, &
			' projection error ',dev
		if (g%rank==0) call sym_note(msg)
		if (dev>=huge(dev)) call sym_fail('PG: nonfinite BSE element')
		if (dev>1.d-4) call sym_fail(trim(mode)//': failed Hermiticity or reality of a projected block')
	end subroutine

	pure logical function owns_patch(u,v,stage)
		type(local_basis),intent(in) :: u,v
		integer,intent(in) :: stage
		owns_patch=(u%has_row.and.v%has_col).or.(stage>0.and.v%has_row.and.u%has_col)
	end function

	logical function needed(left,right,blocks)
		type(pg_star),intent(in) :: left,right
		type(pg_block),intent(in) :: blocks(:)
		integer :: j
		needed=.false.
		do j=1,size(blocks)
			needed=owns_patch(left%basis(j),right%basis(j),blocks(j)%stage)
			if (needed) return
		end do
	end function

	subroutine store_patch(block,u,v,z,adjoint)
		type(pg_block),intent(inout) :: block
		type(local_basis),intent(in) :: u,v
		complex(8),intent(in) :: z(:,:)
		logical,intent(in) :: adjoint
		integer :: i,j,li,lj
		complex(8) :: value
		if (.not.u%has_row.or..not.v%has_col) return
		do j=1,v%last-v%first+1
			lj=block%col(v%first+j-1)
			if (lj==0) cycle
			do i=1,u%last-u%first+1
				li=block%row(u%first+i-1)
				if (li==0) cycle
				if (adjoint) then
					value=conjg(z(j,i))
				else
					value=z(i,j)
				end if
				if (block%real_form) then
					block%hr(li,lj)=real(value)
				else
					block%h(li,lj)=cmplx(value)
				end if
			end do
		end do
	end subroutine

	subroutine project_pair(view,b,rmn,ff,left,right,diagonal,blocks,dev)
		type(kernel_view),intent(in) :: view
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		type(pg_star),intent(in) :: left,right
		logical,intent(in) :: diagonal
		type(pg_block),intent(inout) :: blocks(:)
		real(8),intent(inout) :: dev
		complex(8),allocatable :: h(:,:,:),z(:,:),zp(:,:)
		integer :: r,j,p,d,na,nb
		logical :: ok
		allocate(h(b%nt,b%nt,size(right%k)))
		do r=1,size(right%k)
			call kernel_block(view,b,rmn,ff,left%k(1),right%k(r),h(:,:,r),ok)
			if (.not.ok) then
				! A worker cannot call MPI_Abort. Report the failure after the reduction.
				dev=huge(dev)
				return
			end if
		end do
		! Average <E_i|H|E_i> over partners. The trace is the same at each
		! point of the left star, hence its size times the seed contribution.
		do j=1,size(blocks)
			if (blocks(j)%owner/=j) cycle
			associate(u=>left%basis(j),v=>right%basis(j))
			na=size(u%e,2)
			nb=size(v%e,2)
			if (.not.owns_patch(u,v,blocks(j)%stage)) cycle
			d=size(u%e,3)
			allocate(z(na,nb))
			call seed_trace(u,v,h,z)
			p=blocks(j)%peer
			if (left%paired.and.p/=j) then
				! The row of the partner star equals the conjugate of the
				! same seed row projected on the conjugate representation.
				allocate(zp(na,nb))
				call seed_trace(left%basis(p),right%basis(p),h,zp)
				z=0.5d0*(z+conjg(zp))
				deallocate(zp)
			end if
			z=z*(dble(size(left%k))/d)
			if (blocks(j)%real_form) then
				! For a paired star the two row contributions are z and
				! conj(z). A self-conjugate star must already be real.
				if (.not.left%paired) dev=max(dev,maxval(abs(aimag(z))/(1.d0+abs(z))))
				z=real(z,8)
			end if
			if (diagonal) then
				dev=max(dev,maxval(abs(z-conjg(transpose(z)))/(1.d0+abs(z))))
				z=0.5d0*(z+conjg(transpose(z)))
			end if
			call store_patch(blocks(j),u,v,z,.false.)
			if (blocks(j)%stage>0.and..not.diagonal) call store_patch(blocks(j),v,u,z,.true.)
			deallocate(z)
			end associate
		end do
	end subroutine

	subroutine seed_trace(u,v,h,z)
		type(local_basis),intent(in) :: u,v
		complex(8),intent(in) :: h(:,:,:)
		complex(8),intent(out) :: z(:,:)
		complex(8),allocatable :: he(:,:)
		integer :: i,r
		allocate(he(size(h,1),size(z,2)))
		z=0
		do i=1,size(u%e,3)
			he=0
			do r=1,size(h,3)
				he=he+matmul(h(:,:,r),v%e(:,:,i,r))
			end do
			z=z+matmul(conjg(transpose(u%e(:,:,i,1))),he)
		end do
	end subroutine
end module sym_blocks
