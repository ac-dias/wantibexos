module sym_blocks
	! The transition basis is sparse in k. A column and all its partners have
	! support on one (grey) star. Every rank stores only the seed point of each
	! star. Other points are lifted when needed with the sewing of a coset
	! representative, applied to a transition as D_c (x) conj(D_v) without
	! forming the nt x nt operator. One owner rank builds each star.
	use input_variables, only: nv,nc,coultype,ktol,ediel,lc,ez,w,r0,ngrid,dft,bse_qfold,bseff,nthreads
	use hamiltonian_input_variables, only: w90basis,nvec,rvec,rlat,ovp
	use sym_model, only: sym_state,sym_centres,sym_fail,sym_note
	use sym_ipa, only: bands,sewing
	use sym_dist, only: pg_block,process_grid,element_rank,tile
	use sym_lapack, only: projector_range
	use sym_time, only: fixed_columns
#ifdef MPI
	use mpi
#endif
	use bse_formfactor, only: ff_data
	use bse_fastkernel, only: fk_setup,fk_active,fk_free
	use bse_q_optics, only: rmn_data
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: kernel_view,transition,kernel_block,pg_star,pg_basis,pg_build,lift_vector,project_star
	complex(8),parameter :: one=(1.d0,0.d0),zero=(0.d0,0.d0)
	! Columns per partner that test the lifted basis on every point of a star.
	! The seed checks cover all columns.
	integer,parameter :: nsample=16
	! Single-precision values a rank sends per round of the patch exchange.
	integer(8),parameter :: round_reals=2_8**25

	type kernel_view
		real,allocatable :: k(:,:),centres(:,:)
		complex,allocatable :: sk(:,:),phase(:)
	contains
		procedure :: init => init_view
	end type
	type local_basis
		integer :: first=1,last=0
		! Spatial seed: the range of the little-group projector at the seed,
		! or sqrt(d/|star|) times the identity if the little group is trivial.
		logical :: identity=.false.
		integer :: ns=0
		complex(8),allocatable :: s(:,:,:) ! transition, spatial copy, partner
		! A block column is a phase times one spatial copy, or zero on the
		! spatial star (src 0). Time reversal adds the partners of a pair.
		integer,allocatable :: src(:)
		complex(8),allocatable :: ph(:)
	end type
	type pg_star
		integer,allocatable :: k(:) ! the spatial star from its seed, then the partners if paired
		integer :: m=0,owner=0 ! spatial star size, building rank
		logical :: paired=.false. ! two spatial stars related by time reversal
		integer,allocatable :: coset(:) ! operation taking the seed to k(r)
		integer,allocatable :: imap(:) ! self-conjugate star: the point whose time image is q
		complex(8),allocatable :: dg(:,:,:) ! sewing of coset(r) at the seed
		complex(8),allocatable :: tg(:,:,:) ! sewing of Theta at k(r), r <= m
		type(local_basis),allocatable :: basis(:)
	end type
	type pair_side
		! Distinct seed columns of the selected copies. pos maps a copy to its
		! seed column, or zero where it vanishes; ph is the phase of the copy.
		integer,allocatable :: seeds(:),pos(:)
		complex(8),allocatable :: ph(:)
	end type
	type pair_work
		! Rows of the left seed against the columns of the right star for one
		! target irrep x: the block's own irrep, or its conjugate for the rows
		! of the time-reversed half of a paired left star. Copies are lifted
		! without phases, once per seed column, separately at spatial (s)
		! and time-reversed (t) points of the right star.
		logical :: on=.false.
		integer :: x=0,mode=0,lr=1,ly=0
		logical :: lt=.false.
		type(pair_side) :: l,rs,rt
		complex(8),allocatable :: xs(:,:),xt(:,:),ws(:,:,:),wt(:,:,:)
	end type
	type pair_list
		! Star pairs a <= c that share an irrep, the rank that projects each
		! and the exchange round it belongs to.
		integer :: n=0,rounds=1
		integer,allocatable :: a(:),c(:),rank(:),round(:)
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

	subroutine apply_o(dg,x)
		! x <- (D_c (x) conj(D_v)) x, the action of transition(dg), on columns
		! with the valence index fastest: X <- conj(D_v) X D_c^T.
		complex(8),intent(in) :: dg(:,:)
		complex(8),contiguous,intent(inout) :: x(:,:)
		complex(8),allocatable :: y(:,:),dv(:,:),dc(:,:)
		integer :: c,n
		n=size(x,2)
		if (n==0) return
		dv=conjg(dg(:nv,:nv))
		dc=dg(nv+1:nv+nc,nv+1:nv+nc)
		allocate(y(nv*nc,n))
		call zgemm('N','N',nv,nc*n,nv,one,dv,nv,x,nv,zero,y,nv)
		do c=1,n
			call zgemm('N','T',nv,nc,nc,one,y(:,c),nv,dc,nc,zero,x(:,c),nv)
		end do
	end subroutine

	subroutine apply_oh(dg,x)
		! x <- O^+ x for O = transition(dg): X <- D_v^T X conj(D_c).
		complex(8),intent(in) :: dg(:,:)
		complex(8),contiguous,intent(inout) :: x(:,:)
		complex(8),allocatable :: y(:,:),dv(:,:),dc(:,:)
		integer :: c,n
		n=size(x,2)
		if (n==0) return
		dv=dg(:nv,:nv)
		dc=conjg(dg(nv+1:nv+nc,nv+1:nv+nc))
		allocate(y(nv*nc,n))
		call zgemm('T','N',nv,nc*n,nv,one,dv,nv,x,nv,zero,y,nv)
		do c=1,n
			call zgemm('N','N',nv,nc,nc,one,y(:,c),nv,dc,nc,zero,x(:,c),nv)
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

	pure subroutine recipe(s,star,x,q,r,t,y)
		! Point q of a grey star is the spatial point r, or the time image of
		! r (t). A time image takes its columns from the conjugate irrep y.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: x,q
		integer,intent(out) :: r,y
		logical,intent(out) :: t
		r=q
		t=.false.
		y=x
		if (.not.s%tr) return
		if (star%paired) then
			if (q<=star%m) return
			r=q-star%m
		else if (s%ir%fs(x)==0.and.x>s%ir%conj(x)) then
			r=star%imap(q)
		else
			return
		end if
		t=.true.
		if (s%ir%fs(x)==0) y=s%ir%conj(x)
	end subroutine

	subroutine seed_columns(s,star,y,i,r,scs,out)
		! out(:,c) = sum_l conj(D_il(g_r)) S_l(:,scs(c)) for irrep y, before the
		! sewing of g_r. A zero index gives a zero column.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: y,i,r,scs(:)
		complex(8),intent(out) :: out(:,:)
		complex(8) :: f(s%ir%dmax)
		integer :: c,l,sc,d,nt,lsc,tsc
		real(8) :: scale
		d=s%ir%dim(y)
		nt=size(out,1)
		do l=1,d
			f(l)=conjg(s%ir%mat(i,l,star%coset(r),y))
		end do
		associate(v=>star%basis(y))
		scale=sqrt(dble(d)/star%m)
		do c=1,size(scs)
			out(:,c)=0
			sc=scs(c)
			if (sc==0) cycle
			if (v%identity) then
				lsc=(sc-1)/nt+1
				tsc=sc-(lsc-1)*nt
				out(tsc,c)=f(lsc)*scale
			else
				do l=1,d
					if (f(l)/=zero) out(:,c)=out(:,c)+f(l)*v%s(:,sc,l)
				end do
			end if
		end do
		end associate
	end subroutine

	subroutine spatial_columns(s,star,y,i,r,sel,out)
		! Partner i of the selected columns of irrep y, with their phases,
		! before the sewing of g_r.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: y,i,r,sel(:)
		complex(8),intent(out) :: out(:,:)
		integer :: c
		call seed_columns(s,star,y,i,r,star%basis(y)%src(sel),out)
		do c=1,size(sel)
			out(:,c)=out(:,c)*star%basis(y)%ph(sel(c))
		end do
	end subroutine

	subroutine lift_seeds(s,star,y,i,r,t,scs,out)
		! Phase-free seed columns of irrep y at spatial point r, or their time
		! image Theta conj(...) at the partner of r.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: y,i,r,scs(:)
		logical,intent(in) :: t
		complex(8),contiguous,intent(out) :: out(:,:)
		call seed_columns(s,star,y,i,r,scs,out)
		if (r>1) call apply_o(star%dg(:,:,r),out)
		if (t) then
			out=conjg(out)
			call apply_o(star%tg(:,:,r),out)
		end if
	end subroutine

	subroutine lift_columns(s,star,x,i,q,sel,out)
		! Columns sel of partner i of irrep x at point q of the grey star:
		! E_i(g k) = O_g sum_l conj(D_il(g)) E_l(k), and Theta conj(...) for
		! a time image.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: x,i,q,sel(:)
		complex(8),contiguous,intent(out) :: out(:,:)
		integer :: r,y
		logical :: t
		call recipe(s,star,x,q,r,t,y)
		call spatial_columns(s,star,y,i,r,sel,out)
		if (r>1) call apply_o(star%dg(:,:,r),out)
		if (t) then
			out=conjg(out)
			call apply_o(star%tg(:,:,r),out)
		end if
	end subroutine

	subroutine combine_seed(s,star,y,wts,out)
		! out(:,l) = sum_c S_l(:,src(c)) ph(c) wts(c) for partner l of irrep y
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: y
		complex(8),intent(in) :: wts(:)
		complex(8),intent(out) :: out(:,:)
		complex(8),allocatable :: cw(:)
		integer :: c,l,sc,nt,lsc,tsc
		real(8) :: scale
		associate(v=>star%basis(y))
		nt=size(out,1)
		out=0
		allocate(cw(v%ns))
		cw=0
		do c=1,size(v%src)
			sc=v%src(c)
			if (sc>0) cw(sc)=cw(sc)+v%ph(c)*wts(c)
		end do
		if (v%identity) then
			scale=sqrt(dble(s%ir%dim(y))/star%m)
			do sc=1,v%ns
				lsc=(sc-1)/nt+1
				tsc=sc-(lsc-1)*nt
				out(tsc,lsc)=out(tsc,lsc)+scale*cw(sc)
			end do
		else
			do l=1,s%ir%dim(y)
				out(:,l)=matmul(v%s(:,:,l),cw)
			end do
		end if
		end associate
	end subroutine

	subroutine lift_vector(s,star,x,i,coef,psi)
		! psi(:,q) = E_{x,i}(q) coef at every point q of the grey star. The
		! seed columns are combined once, so a point costs one sewing.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: x,i
		complex(8),intent(in) :: coef(:)
		complex(8),intent(out) :: psi(:,:)
		complex(8),allocatable :: lin(:,:),anti(:,:),v(:,:)
		integer :: q,r,y,l,d,nt,peer
		logical :: t
		nt=size(psi,1)
		d=s%ir%dim(x)
		peer=x
		if (s%ir%fs(x)==0) peer=s%ir%conj(x)
		allocate(lin(nt,d),anti(nt,d),v(nt,1))
		lin=0
		anti=0
		if (.not.(s%tr.and..not.star%paired.and.peer<x)) call combine_seed(s,star,x,coef,lin)
		! A time image is Theta conj(E_peer) applied to conj(coef).
		if (s%tr.and.(star%paired.or.peer<x)) call combine_seed(s,star,peer,conjg(coef),anti)
		do q=1,size(star%k)
			call recipe(s,star,x,q,r,t,y)
			v=0
			do l=1,d
				if (t) then
					v(:,1)=v(:,1)+conjg(s%ir%mat(i,l,star%coset(r),y))*anti(:,l)
				else
					v(:,1)=v(:,1)+conjg(s%ir%mat(i,l,star%coset(r),y))*lin(:,l)
				end if
			end do
			if (r>1) call apply_o(star%dg(:,:,r),v)
			if (t) then
				v=conjg(v)
				call apply_o(star%tg(:,:,r),v)
			end if
			psi(:,q)=v(:,1)
		end do
	end subroutine

	subroutine seed_adjoint(s,star,y,zl,res)
		! res(c,:) = conj(ph(c)) sum_l S_l(:,src(c))^+ zl(:,:,l) for irrep y
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: y
		complex(8),intent(in) :: zl(:,:,:)
		complex(8),intent(out) :: res(:,:)
		complex(8),allocatable :: w3(:,:)
		integer :: c,l,sc,nt,lsc,tsc
		real(8) :: scale
		associate(v=>star%basis(y))
		nt=size(zl,1)
		allocate(w3(v%ns,size(zl,2)))
		w3=0
		if (v%identity) then
			scale=sqrt(dble(s%ir%dim(y))/star%m)
			do sc=1,v%ns
				lsc=(sc-1)/nt+1
				tsc=sc-(lsc-1)*nt
				w3(sc,:)=scale*zl(tsc,:,lsc)
			end do
		else if (v%ns>0) then
			do l=1,s%ir%dim(y)
				call zgemm('C','N',v%ns,size(zl,2),nt,one,v%s(:,:,l),nt,zl(:,:,l),nt,one,w3,v%ns)
			end do
		end if
		do c=1,size(v%src)
			sc=v%src(c)
			if (sc==0) then
				res(c,:)=0
			else
				res(c,:)=conjg(v%ph(c))*w3(sc,:)
			end if
		end do
		end associate
	end subroutine

	subroutine project_star(s,star,x,dip,out)
		! out(c,:,i) = sum_q E_{x,i}(q)(:,c)^+ dip(:,:,k(q)) for every column
		! c of irrep x on this star. The sewing acts on the three dipole
		! columns, and the irrep matrices are summed before the seed.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: star
		integer,intent(in) :: x
		complex(8),intent(in) :: dip(:,:,:)
		complex(8),intent(out) :: out(:,:,:)
		complex(8),allocatable :: za(:,:,:,:),zt(:,:,:,:),v(:,:),res(:,:)
		integer :: q,r,y,i,l,d,nt,g,peer
		logical :: t,needt
		nt=size(dip,1)
		d=s%ir%dim(x)
		peer=x
		if (s%ir%fs(x)==0) peer=s%ir%conj(x)
		allocate(za(nt,3,d,d),zt(nt,3,d,d),v(nt,3),res(size(out,1),3))
		za=0
		zt=0
		needt=.false.
		do q=1,size(star%k)
			call recipe(s,star,x,q,r,t,y)
			v=dip(:,:,star%k(q))
			if (t) then
				! E_x(q) = Theta conj(E_y(r)), so E_x^+ v = conj(E_y^+ conj(Theta^+ v)).
				call apply_oh(star%tg(:,:,r),v)
				v=conjg(v)
				needt=.true.
			end if
			if (r>1) call apply_oh(star%dg(:,:,r),v)
			g=star%coset(r)
			do i=1,d
				do l=1,d
					if (t) then
						zt(:,:,l,i)=zt(:,:,l,i)+s%ir%mat(i,l,g,y)*v
					else
						za(:,:,l,i)=za(:,:,l,i)+s%ir%mat(i,l,g,y)*v
					end if
				end do
			end do
		end do
		do i=1,d
			out(:,:,i)=0
			if (any(za(:,:,:,i)/=zero)) call seed_adjoint(s,star,x,za(:,:,:,i),out(:,:,i))
			if (needt) then
				call seed_adjoint(s,star,peer,zt(:,:,:,i),res)
				out(:,:,i)=out(:,:,i)+conjg(res)
			end if
		end do
	end subroutine

	subroutine pg_basis(s,b,m,stars,node,nodes,active)
		! With a distributed grid every rank builds the stars it owns and then
		! sends their seeds to all. Each basis is computed once, so every rank
		! uses the same gauge. Otherwise rank 0 builds all stars alone.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: m(:),node,nodes
		logical,intent(in) :: active
		type(pg_star),allocatable,intent(out) :: stars(:)
		integer :: a,j,offset(size(m)),me,nown
		integer,allocatable :: seeds(:)
		integer(8) :: stored,full
		real(8) :: err(3) ! projector residual, time reversal, partner orthonormality
		character(240) :: msg
		character(3) :: mode
#ifdef MPI
		integer :: ierr
#endif
		mode=merge('ALL','PG ',s%tr)
		if (s%tr) then
			seeds=s%grey
		else
			seeds=s%seeds
		end if
		allocate(stars(size(seeds)))
		call assign_owners(s,b,seeds,merge(nodes,1,active),stars)
		me=merge(node,0,active)
		err=0
		nown=0
		do a=1,size(stars)
			if (stars(a)%owner/=me) cycle
			call build_star(s,b,seeds(a),stars(a),err)
			nown=nown+1
		end do
#ifdef MPI
		if (active) then
			call MPI_Allreduce(MPI_IN_PLACE,err,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
			call MPI_Allreduce(MPI_IN_PLACE,nown,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
			call share_stars(s,b,stars,node)
		end if
#endif
		offset=0
		stored=0
		full=0
		do a=1,size(stars)
			do j=1,size(m)
				associate(v=>stars(a)%basis(j))
				v%first=offset(j)+1
				offset(j)=offset(j)+size(v%src)
				v%last=offset(j)
				if (allocated(v%s)) stored=stored+size(v%s,kind=8)
				end associate
			end do
			full=full+int(size(stars(a)%k),8)**2*int(b%nt,8)**2
			if (sum([(size(stars(a)%basis(j)%src)*s%ir%dim(j),j=1,size(m))])/=b%nt*size(stars(a)%k)) &
				call sym_fail('PG: incomplete star basis')
		end do
		if (s%tr) then
			write(msg,'(a,i0,a,i0,a,es12.4)') 'ALL grey stars ',size(stars),' paired ',count(stars%paired), &
				' maximum T basis error ',err(2)
			if (node==0) call sym_note(msg)
			if (.not.ieee_is_finite(err(2)).or.err(2)>1.d-3) call sym_fail('ALL: inconsistent time-reversal sewing')
		end if
		! Every rank holds the seeds. Lifted stars would need the full-star entries.
		write(msg,'(a,i0,a,i0,a,i0,a,i0)') trim(mode)//' seed entries per rank ',stored,' full-star entries ',full, &
			' stars ',size(stars),' max built per rank ',nown
		if (node==0) call sym_note(msg)
		if (any(offset/=m)) call sym_fail('PG: star multiplicities disagree with C10')
		write(msg,'(a,es12.4,a,es12.4)') trim(mode)//' maximum partner orthonormality error ',err(3), &
			' projector residual ',err(1)
		if (node==0) call sym_note(msg)
		if (.not.ieee_is_finite(err(3)).or.err(3)>1.d-3) call sym_fail('PG: non-orthogonal partners')
		if (.not.ieee_is_finite(err(1)).or.err(1)>1.d-3) &
			call sym_fail('PG: little-group projector eigenvalues differ from zero and one')
	end subroutine

	subroutine assign_owners(s,b,seeds,nr,stars)
		! Longest processing time first over the ranks. The factorization of
		! the projectors dominates for nontrivial little groups.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: seeds(:),nr
		type(pg_star),intent(inout) :: stars(:)
		real(8) :: cost(size(seeds)),load(nr),n
		integer :: order(size(seeds)),a,i,j,nl
		do a=1,size(seeds)
			nl=s%little(seeds(a))
			cost(a)=dble(s%n/nl)*b%nt*b%nb*sum(s%ir%dim(:s%ir%nirr))
			if (nl>1) then
				do j=1,s%ir%nirr
					n=dble(b%nt)*s%ir%dim(j)
					cost(a)=cost(a)+n**3/nl+nl*n**2
				end do
			end if
			order(a)=a
		end do
		do i=2,size(order)
			a=order(i)
			j=i-1
			do while (j>=1)
				if (cost(order(j))>=cost(a)) exit
				order(j+1)=order(j)
				j=j-1
			end do
			order(j+1)=a
		end do
		load=0
		do i=1,size(order)
			j=minloc(load,dim=1)
			stars(order(i))%owner=j-1
			load(j)=load(j)+cost(order(i))
		end do
	end subroutine

	subroutine build_star(s,b,seed,star,err)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		integer,intent(in) :: seed
		type(pg_star),intent(inout) :: star
		real(8),intent(inout) :: err(3)
		integer :: g,r,k,mm,nl,j,h,nb
		integer,allocatable :: lg(:)
		complex(8),allocatable :: ld(:,:,:),uc(:,:),test(:,:)
		complex,allocatable :: sk(:,:)
		real(8) :: unit
		nb=b%nb
		mm=s%n/s%little(seed)
		allocate(star%k(mm),star%coset(mm),star%dg(nb,nb,mm),star%basis(s%ir%nirr))
		allocate(sk(w90basis,w90basis),uc(w90basis,nb),test(nb,nb))
		! The first operation is the identity (C3). The coset representatives
		! are the first operations reaching each point, as in the star fill.
		star%k(1)=seed
		star%coset(1)=1
		r=1
		do g=1,s%n
			k=s%km(seed,g)
			if (any(star%k(:r)==k)) cycle
			r=r+1
			if (r>mm) call sym_fail('PG: inconsistent orbit size')
			star%k(r)=k
			star%coset(r)=g
		end do
		if (r/=mm) call sym_fail('PG: incomplete orbit')
		star%m=mm
		! C8 has already tested the unitarity of every sewing matrix.
		unit=0
		star%dg=0
		do j=1,nb
			star%dg(j,j,1)=1
		end do
		do r=2,mm
			call sewing(s,b,star%coset(r),seed,star%k(r),star%dg(:,:,r),unit,sk,uc,test)
		end do
		nl=s%little(seed)
		allocate(lg(nl),ld(nb,nb,nl))
		h=0
		do g=1,s%n
			if (s%km(seed,g)/=seed) cycle
			h=h+1
			if (h>nl) call sym_fail('PG: inconsistent little group')
			lg(h)=g
			call sewing(s,b,g,seed,seed,ld(:,:,h),unit,sk,uc,test)
		end do
		if (h/=nl) call sym_fail('PG: inconsistent little group')
		do j=1,s%ir%nirr
			call star_seed(s,b%nt,mm,lg,ld,j,star%basis(j),err(1))
		end do
		if (s%tr) call time_seed(s,b,star,err(2))
		call check_star(s,b%nt,star,err(3))
	end subroutine

	subroutine star_seed(s,nt,mm,lg,ld,j,v,err)
		! A = sum_h conj(D(h)) (x) O_h / |little group|, with h fixing the seed,
		! projects on the copies of irrep j at the seed. It is d*nt square even
		! for a general k with a long star. Its range gives all d partners of
		! each copy, including j /= 1. A trivial little group makes A = 1.
		type(sym_state),intent(in) :: s
		integer,intent(in) :: nt,mm,lg(:),j
		complex(8),intent(in) :: ld(:,:,:)
		type(local_basis),intent(inout) :: v
		real(8),intent(inout) :: err
		complex(8),allocatable :: a(:,:),o(:,:),q(:,:)
		integer :: d,n,h,i,l,rank
		real(8) :: tr,res
		d=s%ir%dim(j)
		n=nt*d
		if (size(lg)==1) then
			v%identity=.true.
			v%ns=n
		else
			allocate(a(n,n),o(nt,nt))
			a=0
			do h=1,size(lg)
				call transition(ld(:,:,h),o)
				do l=1,d
					do i=1,d
						a((i-1)*nt+1:i*nt,(l-1)*nt+1:l*nt)=a((i-1)*nt+1:i*nt,(l-1)*nt+1:l*nt)+ &
							conjg(s%ir%mat(i,l,lg(h),j))*o
					end do
				end do
			end do
			a=a/size(lg)
			tr=0
			do i=1,n
				tr=tr+real(a(i,i),8)
			end do
			rank=nint(tr)
			if (.not.ieee_is_finite(tr).or.abs(tr-rank)>0.1d0.or.rank<0) &
				call sym_fail('PG: little-group projector trace is not an integer')
			deallocate(o)
			call projector_range(a,rank,q,res)
			err=max(err,res)
			allocate(v%s(nt,rank,d))
			do i=1,d
				v%s(:,:,i)=q((i-1)*nt+1:i*nt,:)*sqrt(dble(d)/mm)
			end do
			v%ns=rank
		end if
		v%src=[(i,i=1,v%ns)]
		allocate(v%ph(v%ns))
		v%ph=one
	end subroutine

	subroutine time_seed(s,b,star,err)
		! Time reversal joins a spatial star with its image (paired) or maps
		! it onto itself. Only the seed changes; the points follow the recipe.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(pg_star),intent(inout) :: star
		real(8),intent(inout) :: err
		integer :: mm,r,k,l,j,p,i,nb,ns,np
		real(8) :: unit
		complex(8),allocatable :: sq(:,:),back(:,:),uc(:,:),test(:,:)
		complex,allocatable :: sk(:,:)
		real(8),parameter :: f=1.d0/sqrt(2.d0)
		mm=star%m
		nb=b%nb
		allocate(star%tg(nb,nb,mm),back(nb,nb),sq(nb,nb),sk(w90basis,w90basis),uc(w90basis,nb),test(nb,nb))
		star%paired=.not.any(star%k==s%partner(star%k(1)))
		unit=0
		do r=1,mm
			k=star%k(r)
			l=s%partner(k)
			call sewing(s,b,0,k,l,star%tg(:,:,r),unit,sk,uc,test)
			call sewing(s,b,0,l,k,back,unit,sk,uc,test)
			! The spinor minus sign occurs twice on a transition. Form
			! D_c (x) D_v* even at fourfold sticking points and at TRIM.
			sq=matmul(back,conjg(star%tg(:,:,r)))
			do i=1,nb
				sq(i,i)=sq(i,i)-merge(-1,1,s%basis%soc)
			end do
			err=max(err,maxval(abs(sq)))
		end do
		if (.not.star%paired) then
			allocate(star%imap(mm))
			star%imap=0
			do r=1,mm
				l=findloc(star%k,s%partner(star%k(r)),dim=1)
				if (l==0) call sym_fail('ALL: incomplete time-reversal orbit')
				star%imap(l)=r
			end do
			if (any(star%imap==0)) call sym_fail('ALL: incomplete time-reversal orbit')
		end if
		do j=1,s%ir%nirr
			select case (s%ir%fs(j))
			case (1)
				if (.not.s%ir%isreal(j)) call sym_fail('ALL: missing real orthogonal irrep')
				ns=star%basis(j)%ns
				if (star%paired) then
					! Disjoint stars have the two real combinations of BSE_REAL.
					! Each partner row uses the same change of multiplicity basis.
					star%basis(j)%src=[(i,i=1,ns),(i,i=1,ns)]
					star%basis(j)%ph=[(cmplx(f,0.d0,8),i=1,ns),(cmplx(0.d0,f,8),i=1,ns)]
				else if (ns>0) then
					call real_seed(s,star,j,err)
				end if
			case (0)
				p=s%ir%conj(j)
				if (j>p) cycle
				ns=star%basis(j)%ns
				np=star%basis(p)%ns
				if (star%paired) then
					! For two distinct spatial stars the multiplicities can differ.
					! The first star contributes E, the other Theta E_peer.
					star%basis(j)%src=[(i,i=1,ns),(0,i=1,np)]
					star%basis(p)%src=[(0,i=1,ns),(i,i=1,np)]
					star%basis(j)%ph=[(one,i=1,ns+np)]
					star%basis(p)%ph=[(one,i=1,ns+np)]
				else
					! Use exactly Theta E for the conjugate irrep. Its own seed is unused.
					if (ns/=np) call sym_fail('ALL: unequal conjugate multiplicities on a self-conjugate star')
					if (allocated(star%basis(p)%s)) deallocate(star%basis(p)%s)
					star%basis(p)%identity=.false.
				end if
			case default
				call sym_fail('ALL: unsupported Frobenius-Schur indicator')
			end select
		end do
		if (star%paired) star%k=[star%k,s%partner(star%k)]
	end subroutine

	subroutine real_seed(s,star,j,err)
		! Theta maps this spatial star onto itself and commutes with the space
		! group, so every point gives the same partner trace of the sewing B on
		! the copies. Factor B = W W^T from the seed and its time image, and
		! store E W, whose columns are invariant under Theta.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(inout) :: star
		integer,intent(in) :: j
		real(8),intent(inout) :: err
		integer :: d,n,i,rt,q,nt
		integer,allocatable :: sel(:)
		complex(8),allocatable :: e(:,:),t(:,:),bm(:,:),wm(:,:),dense(:,:,:)
		nt=nv*nc
		d=s%ir%dim(j)
		n=star%basis(j)%ns
		rt=star%imap(1)
		sel=[(i,i=1,n)]
		allocate(e(nt,n),t(nt,n),bm(n,n))
		bm=0
		do i=1,d
			call spatial_columns(s,star,j,i,1,sel,e)
			call spatial_columns(s,star,j,i,rt,sel,t)
			if (rt>1) call apply_o(star%dg(:,:,rt),t)
			t=conjg(t)
			call apply_o(star%tg(:,:,rt),t)
			call zgemm('C','N',n,n,nt,one,e,nt,t,nt,one,bm,n)
		end do
		bm=bm*(dble(star%m)/d)
		call fixed_columns(bm,wm,err)
		allocate(dense(nt,n,d))
		do i=1,d
			call spatial_columns(s,star,j,i,1,sel,e)
			call zgemm('N','N',nt,n,n,one,e,nt,wm,n,zero,dense(:,:,i),nt)
		end do
		call move_alloc(dense,star%basis(j)%s)
		star%basis(j)%identity=.false.
		! Test E(map(r)) = Theta conj(E(r)) at every point.
		deallocate(e,t)
		call spread_columns(n,sel)
		allocate(e(nt,size(sel)),t(nt,size(sel)))
		do q=1,star%m
			rt=star%imap(q)
			do i=1,d
				call lift_columns(s,star,j,i,q,sel,e)
				call lift_columns(s,star,j,i,rt,sel,t)
				t=conjg(t)
				call apply_o(star%tg(:,:,rt),t)
				err=max(err,maxval(abs(e-t)))
			end do
		end do
	end subroutine

	subroutine spread_columns(n,sel)
		integer,intent(in) :: n
		integer,allocatable,intent(out) :: sel(:)
		integer :: c,ns
		ns=min(n,nsample)
		if (ns<=1) then
			sel=[(c,c=1,ns)]
		else
			sel=[(1+((c-1)*(n-1))/(ns-1),c=1,ns)]
		end if
	end subroutine

	subroutine check_star(s,nt,star,err)
		! Partners lifted to every point must be orthonormal over the grey star.
		type(sym_state),intent(in) :: s
		integer,intent(in) :: nt
		type(pg_star),intent(in) :: star
		real(8),intent(inout) :: err
		integer :: x,d,i,l,q,c,nf
		integer,allocatable :: sel(:)
		complex(8),allocatable :: e(:,:,:),gm(:,:,:,:)
		do x=1,s%ir%nirr
			nf=size(star%basis(x)%src)
			if (nf==0) cycle
			call spread_columns(nf,sel)
			d=s%ir%dim(x)
			allocate(e(nt,size(sel),d),gm(size(sel),size(sel),d,d))
			gm=0
			do q=1,size(star%k)
				do i=1,d
					call lift_columns(s,star,x,i,q,sel,e(:,:,i))
				end do
				do l=1,d
					do i=1,d
						gm(:,:,i,l)=gm(:,:,i,l)+matmul(conjg(transpose(e(:,:,i))),e(:,:,l))
					end do
				end do
			end do
			do i=1,d
				do c=1,size(sel)
					gm(c,c,i,i)=gm(c,c,i,i)-1
				end do
			end do
			err=max(err,maxval(abs(gm)))
			deallocate(e,gm)
		end do
	end subroutine

#ifdef MPI
	subroutine share_stars(s,b,stars,node)
		! Each owner sends the seeds of its stars, with the sewing needed to
		! lift them. This is |star| times smaller than the lifted columns.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(pg_star),intent(inout) :: stars(:)
		integer,intent(in) :: node
		integer :: a,j,nj,root,ierr,info(4+4*s%ir%nirr)
		nj=s%ir%nirr
		do a=1,size(stars)
			associate(star=>stars(a))
			root=star%owner
			if (node==root) then
				info(1:4)=[star%m,size(star%k),merge(1,0,star%paired),merge(1,0,allocated(star%imap))]
				do j=1,nj
					associate(v=>star%basis(j))
					info(4*j+1:4*j+4)=[v%ns,size(v%src),merge(1,0,v%identity),merge(1,0,allocated(v%s))]
					end associate
				end do
			end if
			call MPI_Bcast(info,size(info),MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
			if (node/=root) then
				star%m=info(1)
				star%paired=info(3)/=0
				allocate(star%k(info(2)),star%coset(star%m),star%dg(b%nb,b%nb,star%m),star%basis(nj))
				if (s%tr) allocate(star%tg(b%nb,b%nb,star%m))
				if (info(4)/=0) allocate(star%imap(star%m))
				do j=1,nj
					associate(v=>star%basis(j))
					v%ns=info(4*j+1)
					v%identity=info(4*j+3)/=0
					allocate(v%src(info(4*j+2)),v%ph(info(4*j+2)))
					if (info(4*j+4)/=0) allocate(v%s(b%nt,v%ns,s%ir%dim(j)))
					end associate
				end do
			end if
			call MPI_Bcast(star%k,size(star%k),MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
			call MPI_Bcast(star%coset,star%m,MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
			if (allocated(star%imap)) call MPI_Bcast(star%imap,star%m,MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
			call share_complex(star%dg,size(star%dg,kind=8),root)
			if (s%tr) call share_complex(star%tg,size(star%tg,kind=8),root)
			do j=1,nj
				associate(v=>star%basis(j))
				if (size(v%src)>0) then
					call MPI_Bcast(v%src,size(v%src),MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
					call share_complex(v%ph,size(v%ph,kind=8),root)
				end if
				if (allocated(v%s)) call share_complex(v%s,size(v%s,kind=8),root)
				end associate
			end do
			end associate
		end do
	end subroutine

	subroutine share_complex(e,n,root)
		complex(8),intent(inout) :: e(*)
		integer(8),intent(in) :: n
		integer,intent(in) :: root
		integer(8) :: pos
		integer :: ierr
		do pos=1,n,1048576
			call MPI_Bcast(e(pos),int(min(1048576_8,n-pos+1)),MPI_DOUBLE_COMPLEX,root,MPI_COMM_WORLD,ierr)
			if (ierr/=MPI_SUCCESS) call sym_fail('MPI: sharing symmetry seeds')
		end do
	end subroutine
#endif

	subroutine pg_build(s,b,view,rmn,ff,stars,m,blocks,g)
		! Each star pair is projected by one rank, on all irreps. The patches
		! go to the ranks holding the block elements, in an order that the
		! sender and the receiver both derive, so that only values travel.
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(kernel_view),intent(in) :: view
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		type(pg_star),intent(inout) :: stars(:)
		integer,intent(in) :: m(:)
		type(pg_block),intent(inout) :: blocks(:)
		type(process_grid),intent(in) :: g
		type(pair_list) :: pl
		logical :: needr(b%nk),needc(b%nk),bad
		integer :: i,p,k,nimg,nkp,ns,np,me,ierr,counts(3),round,nmine
		integer(8) :: pairs,nelem,nreal,ncomplex,logical_pairs,work(3)
		integer(8),allocatable :: vol(:),start(:,:),sendc(:),recvc(:)
		integer,allocatable :: mine(:),kpairs(:,:)
		real,allocatable :: sendbuf(:),recvbuf(:)
		real(8) :: t1,t2,dev
		character(240) :: msg
		character(3) :: mode
		mode=merge('ALL','PG ',s%tr)
		ns=size(stars)
		np=1
		me=0
		if (g%active) then
			np=g%nprow*g%npcol
			me=g%rank
		end if
		nreal=0
		ncomplex=0
		do i=1,size(m)
			associate(z=>blocks(i))
			if (z%owner/=i.or.m(i)==0) cycle
			if (z%real_form) then
				nreal=nreal+int(m(i),8)**2
				allocate(z%hr(z%nr,z%nc))
				z%hr=0
			else
				ncomplex=ncomplex+int(m(i),8)**2
				allocate(z%h(z%nr,z%nc))
				z%h=0
			end if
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
		call plan_pairs(stars,blocks,g,np,pl,work)
		logical_pairs=0
		do p=1,pl%n
			logical_pairs=logical_pairs+size(stars(pl%c(p))%k)
		end do
		if (g%rank==0.and.np>1) then
			write(msg,'(a,i0,a,i0,a,f12.3)') 'MPI star pairs ',pl%n,' exchange rounds ',pl%rounds, &
				' max MiB sent or received per rank and round ',4.d0*work(1)/2**20
			call sym_note(msg)
		end if
		if (.not.bseff) then
			! The vertex table holds only the k pairs this rank projects.
			needr=.false.
			needc=.false.
			allocate(kpairs(2,count(pl%rank==me)*maxval([(size(stars(k)%k),k=1,ns)])))
			nkp=0
			do p=1,pl%n
				if (pl%rank(p)/=me) cycle
				associate(a=>stars(pl%a(p)),c=>stars(pl%c(p)))
				needr(a%k(1))=.true.
				needc(c%k)=.true.
				do k=1,size(c%k)
					nkp=nkp+1
					kpairs(:,nkp)=[a%k(1),c%k(k)]
				end do
				end associate
			end do
			call fk_setup(w90basis,nvec,b%nb,b%nk,rvec,ovp,view%k,rlat,b%v,sym_centres, &
				max(1,bse_qfold),needr,needc,.false.,nimg,t1,t2,kpairs(:,:nkp))
			deallocate(kpairs)
			fk_active=.true.
			counts=[count(needr),count(needc),nimg]
#ifdef MPI
			if (g%active) call MPI_Allreduce(MPI_IN_PLACE,counts,3,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
			write(msg,'(a,i0,a,i0,a,i0)') trim(mode)//' fast seed rows ',counts(1),' columns ',counts(2),' images ',counts(3)
			if (g%active) msg=trim(msg)//' (maxima per rank)'
			if (g%rank==0) call sym_note(msg)
		end if
		pairs=0
		dev=0
		bad=.false.
		allocate(vol(0:np-1),sendc(0:np-1),recvc(0:np-1))
		do round=1,pl%rounds
			! Positions of each of this rank's pairs in the send buffer.
			mine=pack([(p,p=1,pl%n)],pl%rank==me.and.pl%round==round)
			nmine=size(mine)
			allocate(start(0:np-1,nmine))
			sendc=0
			do k=1,nmine
				associate(a=>pl%a(mine(k)),c=>pl%c(mine(k)))
				call pair_volume(stars(a),stars(c),a==c,blocks,g,np,vol)
				end associate
				start(:,k)=sendc
				sendc=sendc+vol
			end do
			call displacements(sendc,start,nmine)
			allocate(sendbuf(max(1_8,sum(sendc))))
			!$omp parallel do schedule(dynamic) reduction(+:pairs) reduction(max:dev) reduction(.or.:bad)
			do k=1,nmine
				! no associate: the flang of AOCC 5.0 passes wrong addresses with it inside an OpenMP region
				call project_pair(s,view,b,rmn,ff,stars(pl%a(mine(k))),stars(pl%c(mine(k))), &
					pl%a(mine(k))==pl%c(mine(k)),blocks,g,sendbuf,start(:,k),dev,bad)
				pairs=pairs+size(stars(pl%c(mine(k)))%k)
			end do
			!$omp end parallel do
			deallocate(start)
#ifdef MPI
			if (g%active) then
				call MPI_Allreduce(MPI_IN_PLACE,dev,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
				call MPI_Allreduce(MPI_IN_PLACE,bad,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,ierr)
			end if
#endif
			if (dev>=huge(dev)) call sym_fail('PG: nonfinite BSE element')
			if (bad) call sym_fail('PG: patch exchange sizes disagree')
			call exchange_patches(g,np,sendc,sendbuf,recvc,recvbuf)
			call unpack_round(stars,blocks,g,np,pl,round,recvc,recvbuf)
			deallocate(recvbuf)
		end do
		if (fk_active) call fk_free()
#ifdef MPI
		if (g%active) then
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
		if (dev>1.d-4) call sym_fail(trim(mode)//': failed Hermiticity or reality of a projected block')
	end subroutine

	subroutine displacements(counts,start,n)
		! Turn the per-pair offsets within each destination into offsets in
		! the send buffer, where destinations follow each other.
		integer(8),intent(in) :: counts(0:)
		integer(8),intent(inout) :: start(0:,:)
		integer,intent(in) :: n
		integer(8) :: base
		integer :: d
		base=0
		do d=0,size(counts)-1
			start(d,:n)=start(d,:n)+base
			base=base+counts(d)
		end do
	end subroutine

	logical function shares_irrep(left,right,blocks)
		type(pg_star),intent(in) :: left,right
		type(pg_block),intent(in) :: blocks(:)
		integer :: j
		shares_irrep=.false.
		do j=1,size(blocks)
			if (blocks(j)%owner/=j.or.blocks(j)%n==0) cycle
			if (left%basis(j)%last<left%basis(j)%first) cycle
			if (right%basis(j)%last<right%basis(j)%first) cycle
			shares_irrep=.true.
			return
		end do
	end function

	subroutine pair_volume(left,right,diagonal,blocks,g,np,vol)
		! Single-precision values sent to each rank for one star pair: the
		! upper patch of every irrep, and its adjoint for ELPA (stage > 0).
		type(pg_star),intent(in) :: left,right
		logical,intent(in) :: diagonal
		type(pg_block),intent(in) :: blocks(:)
		type(process_grid),intent(in) :: g
		integer,intent(in) :: np
		integer(8),intent(out) :: vol(0:np-1)
		integer :: j
		vol=0
		do j=1,size(blocks)
			associate(z=>blocks(j),u=>left%basis(j),v=>right%basis(j))
			if (z%owner/=j.or.z%n==0) cycle
			if (u%last<u%first.or.v%last<v%first) cycle
			call add_volume(g,z,u%first,u%last,v%first,v%last,np,vol)
			if (z%stage>0.and..not.diagonal) call add_volume(g,z,v%first,v%last,u%first,u%last,np,vol)
			end associate
		end do
	end subroutine

	subroutine add_volume(g,z,r1,r2,c1,c2,np,vol)
		type(process_grid),intent(in) :: g
		type(pg_block),intent(in) :: z
		integer,intent(in) :: r1,r2,c1,c2,np
		integer(8),intent(inout) :: vol(0:np-1)
		integer(8) :: nr(0:g%nprow-1),nc(0:g%npcol-1)
		integer :: i,pr,pc,nw
		nw=merge(1,2,z%real_form)
		if (.not.z%distributed) then
			vol(0)=vol(0)+int(nw,8)*(r2-r1+1)*(c2-c1+1)
			return
		end if
		nr=0
		nc=0
		do i=r1,r2
			pr=mod((i-1)/tile,g%nprow)
			nr(pr)=nr(pr)+1
		end do
		do i=c1,c2
			pc=mod((i-1)/tile,g%npcol)
			nc(pc)=nc(pc)+1
		end do
		do pr=0,g%nprow-1
			if (nr(pr)==0) cycle
			do pc=0,g%npcol-1
				if (nc(pc)==0) cycle
				i=g%pnum(pr,pc)
				vol(i)=vol(i)+nw*nr(pr)*nc(pc)
			end do
		end do
	end subroutine

	subroutine plan_pairs(stars,blocks,g,np,pl,peak)
		! Longest processing time first over the ranks, with the kernel blocks
		! of the right star as the cost. Each rank splits its pairs into the
		! same number of rounds, enough to keep every rank's sent and
		! received values per round near round_reals, but with at least
		! eight pairs per OpenMP thread on the rank with the fewest pairs,
		! as long as a round stays below 8 round_reals.
		! Every rank derives the same plan from the same stars.
		type(pg_star),intent(in) :: stars(:)
		type(pg_block),intent(in) :: blocks(:)
		type(process_grid),intent(in) :: g
		integer,intent(in) :: np
		type(pair_list),intent(out) :: pl
		integer(8),intent(out) :: peak(3)
		integer(8) :: load(0:np-1),sent(0:np-1),got(0:np-1),vol(0:np-1),done(0:np-1)
		integer(8),allocatable :: sr(:,:),gr(:,:)
		integer :: a,c,p,cost,maxcost,r,n,d,owned(0:np-1)
		n=0
		do a=1,size(stars)
			do c=a,size(stars)
				if (shares_irrep(stars(a),stars(c),blocks)) n=n+1
			end do
		end do
		pl%n=n
		allocate(pl%a(n),pl%c(n),pl%rank(n),pl%round(n))
		n=0
		maxcost=0
		do a=1,size(stars)
			do c=a,size(stars)
				if (.not.shares_irrep(stars(a),stars(c),blocks)) cycle
				n=n+1
				pl%a(n)=a
				pl%c(n)=c
				maxcost=max(maxcost,size(stars(c)%k))
			end do
		end do
		load=0
		do cost=maxcost,1,-1
			do p=1,n
				if (size(stars(pl%c(p))%k)/=cost) cycle
				r=minloc(load,dim=1)-1
				pl%rank(p)=r
				load(r)=load(r)+cost
			end do
		end do
		sent=0
		got=0
		do p=1,n
			call pair_volume(stars(pl%a(p)),stars(pl%c(p)),pl%a(p)==pl%c(p),blocks,g,np,vol)
			sent(pl%rank(p))=sent(pl%rank(p))+sum(vol)
			got=got+vol
		end do
		owned=0
		do p=1,n
			owned(pl%rank(p))=owned(pl%rank(p))+1
		end do
		pl%rounds=int(max(1_8,(max(maxval(sent),maxval(got))+round_reals-1)/round_reals))
		pl%rounds=max(1,min(pl%rounds,minval(owned)/(8*max(1,nthreads))))
		! Never more than 8 round_reals (1 GiB, below the MPI count limit)
		! per rank and round, whatever the thread count.
		pl%rounds=max(pl%rounds,int((max(maxval(sent),maxval(got))+8*round_reals-1)/(8*round_reals)))
		! Rounds of about equal cost on each rank, in pair order.
		done=0
		do p=1,n
			r=pl%rank(p)
			cost=size(stars(pl%c(p))%k)
			pl%round(p)=min(pl%rounds,int(done(r)*pl%rounds/max(1_8,load(r)))+1)
			done(r)=done(r)+cost
		end do
		! The largest values sent and received by a rank in one round.
		allocate(sr(0:np-1,pl%rounds),gr(0:np-1,pl%rounds))
		sr=0
		gr=0
		do p=1,n
			call pair_volume(stars(pl%a(p)),stars(pl%c(p)),pl%a(p)==pl%c(p),blocks,g,np,vol)
			sr(pl%rank(p),pl%round(p))=sr(pl%rank(p),pl%round(p))+sum(vol)
			do d=0,np-1
				if (vol(d)>0) gr(d,pl%round(p))=gr(d,pl%round(p))+vol(d)
			end do
		end do
		peak(1)=max(maxval(sr),maxval(gr))
		peak(2)=maxval(sent)
		peak(3)=maxval(got)
	end subroutine

	subroutine exchange_patches(g,np,sendc,sendbuf,recvc,recvbuf)
		type(process_grid),intent(in) :: g
		integer,intent(in) :: np
		integer(8),intent(in) :: sendc(0:np-1)
		real,allocatable,intent(inout) :: sendbuf(:)
		integer(8),intent(out) :: recvc(0:np-1)
		real,allocatable,intent(out) :: recvbuf(:)
#ifdef MPI
		integer :: sc(0:np-1),rc(0:np-1),sd(0:np-1),rd(0:np-1),d,ierr
#endif
		if (np==1) then
			recvc=sendc
			call move_alloc(sendbuf,recvbuf)
			return
		end if
#ifdef MPI
		if (sum(sendc)>huge(1)) call sym_fail('MPI: patch exchange round exceeds 2^31 values')
		sc=int(sendc)
		call MPI_Alltoall(sc,1,MPI_INTEGER,rc,1,MPI_INTEGER,MPI_COMM_WORLD,ierr)
		if (ierr/=MPI_SUCCESS) call sym_fail('MPI: patch exchange counts')
		recvc=rc
		if (sum(recvc)>huge(1)) call sym_fail('MPI: patch exchange round exceeds 2^31 values')
		sd(0)=0
		rd(0)=0
		do d=1,np-1
			sd(d)=sd(d-1)+sc(d-1)
			rd(d)=rd(d-1)+rc(d-1)
		end do
		allocate(recvbuf(max(1_8,sum(recvc))))
		call MPI_Alltoallv(sendbuf,sc,sd,MPI_REAL,recvbuf,rc,rd,MPI_REAL,MPI_COMM_WORLD,ierr)
		if (ierr/=MPI_SUCCESS) call sym_fail('MPI: patch exchange')
		deallocate(sendbuf)
#else
		call sym_fail('MPI: patch exchange without MPI')
#endif
	end subroutine

	subroutine unpack_round(stars,blocks,g,np,pl,round,recvc,recvbuf)
		! The values from each sender, pair by pair in its order, for the
		! elements held here. Every value must be consumed exactly.
		type(pg_star),intent(in) :: stars(:)
		type(pg_block),intent(inout) :: blocks(:)
		type(process_grid),intent(in) :: g
		integer,intent(in) :: np,round
		type(pair_list),intent(in) :: pl
		integer(8),intent(in) :: recvc(0:np-1)
		real,intent(in) :: recvbuf(:)
		integer(8) :: pos,last
		integer :: sender,p,j,q,q0,first(0:np)
		integer,allocatable :: here(:),order(:)
		logical :: diagonal
		! This round's pairs by sender, each sender's in pair order.
		here=pack([(p,p=1,pl%n)],pl%round==round)
		allocate(order(size(here)))
		first=0
		do q=1,size(here)
			first(pl%rank(here(q))+1)=first(pl%rank(here(q))+1)+1
		end do
		do sender=1,np
			first(sender)=first(sender)+first(sender-1)
		end do
		do q=1,size(here)
			sender=pl%rank(here(q))
			first(sender)=first(sender)+1
			order(first(sender))=here(q)
		end do
		! first(s) is now the last slot of sender s.
		last=0
		do sender=0,np-1
			pos=last
			last=last+recvc(sender)
			q0=1
			if (sender>0) q0=first(sender-1)+1
			do q=q0,first(sender)
				p=order(q)
				diagonal=pl%a(p)==pl%c(p)
				do j=1,size(blocks)
					associate(z=>blocks(j),u=>stars(pl%a(p))%basis(j),v=>stars(pl%c(p))%basis(j))
					if (z%owner/=j.or.z%n==0) cycle
					if (u%last<u%first.or.v%last<v%first) cycle
					call take_patch(z,u%first,u%last,v%first,v%last,.false.,recvbuf,pos,last)
					if (z%stage>0.and..not.diagonal) call take_patch(z,v%first,v%last,u%first,u%last,.true.,recvbuf,pos,last)
					end associate
				end do
			end do
			if (pos/=last) call sym_fail('PG: patch exchange values left over')
		end do
	end subroutine

	subroutine take_patch(z,r1,r2,c1,c2,adjoint,buf,pos,last)
		! Elements (r1:r2, c1:c2) held here, columns outer. For the adjoint
		! part the sender loops over the columns of its patch, which are
		! these rows: the order is the same.
		type(pg_block),intent(inout) :: z
		integer,intent(in) :: r1,r2,c1,c2
		logical,intent(in) :: adjoint
		real,intent(in) :: buf(:)
		integer(8),intent(inout) :: pos
		integer(8),intent(in) :: last
		integer,allocatable :: li(:),lj(:)
		integer :: i,j,nw
		if (.not.allocated(z%row)) return
		nw=merge(1,2,z%real_form)
		if (adjoint) then
			! Sender order: its columns (our rows r1:r2) outer, its rows
			! (our columns c1:c2) inner.
			li=pack(z%row(r1:r2),z%row(r1:r2)>0)
			lj=pack(z%col(c1:c2),z%col(c1:c2)>0)
			if (pos+int(nw,8)*size(li)*size(lj)>last) call sym_fail('PG: patch exchange values missing')
			do i=1,size(li)
				do j=1,size(lj)
					call put_value(z,li(i),lj(j),buf,pos,nw)
				end do
			end do
		else
			li=pack(z%row(r1:r2),z%row(r1:r2)>0)
			lj=pack(z%col(c1:c2),z%col(c1:c2)>0)
			if (pos+int(nw,8)*size(li)*size(lj)>last) call sym_fail('PG: patch exchange values missing')
			do j=1,size(lj)
				do i=1,size(li)
					call put_value(z,li(i),lj(j),buf,pos,nw)
				end do
			end do
		end if
	end subroutine

	subroutine put_value(z,i,j,buf,pos,nw)
		type(pg_block),intent(inout) :: z
		integer,intent(in) :: i,j,nw
		real,intent(in) :: buf(:)
		integer(8),intent(inout) :: pos
		if (nw==1) then
			z%hr(i,j)=buf(pos+1)
		else
			z%h(i,j)=cmplx(buf(pos+1),buf(pos+2))
		end if
		pos=pos+nw
	end subroutine

	subroutine emit_patch(g,z,r1,c1,p,adjoint,buf,at)
		! Values of patch p at rows r1-1+(1:size(p,1)) and columns
		! c1-1+(1:size(p,2)), columns outer, to the ranks holding them. The
		! adjoint goes to rows c1.. and columns r1.., in the same loop order.
		type(process_grid),intent(in) :: g
		type(pg_block),intent(in) :: z
		integer,intent(in) :: r1,c1
		complex(8),intent(in) :: p(:,:)
		logical,intent(in) :: adjoint
		real,intent(inout) :: buf(:)
		integer(8),intent(inout) :: at(0:)
		integer :: a,c,d
		complex(8) :: x
		do c=1,size(p,2)
			do a=1,size(p,1)
				if (adjoint) then
					d=element_rank(g,z,c1+c-1,r1+a-1)
					x=conjg(p(a,c))
				else
					d=element_rank(g,z,r1+a-1,c1+c-1)
					x=p(a,c)
				end if
				buf(at(d)+1)=real(x)
				if (z%real_form) then
					at(d)=at(d)+1
				else
					buf(at(d)+2)=real(aimag(x))
					at(d)=at(d)+2
				end if
			end do
		end do
	end subroutine

	subroutine project_pair(s,view,b,rmn,ff,left,right,diagonal,blocks,g,buf,start,dev,bad)
		! <E_i(seed of left)| H |E_i(right)>, averaged over the partners i. The
		! trace is the same at each point of the left star, hence its size
		! times the seed contribution. One kernel block of the right star is
		! held at a time. Every copy is projected, on every irrep, and the
		! patches are written to the send buffer from start.
		type(sym_state),intent(in) :: s
		type(kernel_view),intent(in) :: view
		type(bands),intent(in) :: b
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		type(pg_star),intent(in) :: left,right
		logical,intent(in) :: diagonal
		type(pg_block),intent(in) :: blocks(:)
		type(process_grid),intent(in) :: g
		real,intent(inout) :: buf(:)
		integer(8),intent(in) :: start(0:)
		real(8),intent(inout) :: dev
		logical,intent(inout) :: bad
		type(pair_work) :: pw(2,size(blocks))
		complex(8),allocatable :: h(:,:),z(:,:),zp(:,:)
		integer,allocatable :: ra(:),cc(:)
		integer(8) :: at(0:size(start)-1),vol(0:size(start)-1)
		integer :: r,j,k,nt
		logical :: ok
		nt=b%nt
		at=start
		do j=1,size(blocks)
			if (blocks(j)%owner/=j.or.blocks(j)%n==0) cycle
			associate(u=>left%basis(j),v=>right%basis(j))
			if (u%last<u%first.or.v%last<v%first) cycle
			ra=[(k,k=1,u%last-u%first+1)]
			cc=[(k,k=1,v%last-v%first+1)]
			end associate
			call pair_setup(s,left,right,j,ra,cc,nt,pw(1,j))
			! The row of the partner star equals the conjugate of the same
			! seed row projected on the conjugate representation.
			if (left%paired.and.blocks(j)%peer/=j) call pair_setup(s,left,right,blocks(j)%peer,ra,cc,nt,pw(2,j))
		end do
		if (.not.any(pw%on)) return
		allocate(h(nt,nt))
		do r=1,size(right%k)
			call kernel_block(view,b,rmn,ff,left%k(1),right%k(r),h,ok)
			if (.not.ok) then
				! A worker cannot call MPI_Abort. Report the failure after the reduction.
				dev=huge(dev)
				return
			end if
			do j=1,size(blocks)
				do k=1,2
					if (pw(k,j)%on) call pair_point(s,left,right,r,h,pw(k,j))
				end do
			end do
		end do
		deallocate(h)
		do j=1,size(blocks)
			if (.not.pw(1,j)%on) cycle
			call pair_patch(s,left,pw(1,j),nt,z)
			if (pw(2,j)%on) then
				call pair_patch(s,left,pw(2,j),nt,zp)
				z=0.5d0*(z+conjg(zp))
				deallocate(zp)
			end if
			z=z*(dble(size(left%k))/s%ir%dim(j))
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
			call emit_patch(g,blocks(j),left%basis(j)%first,right%basis(j)%first,z,.false.,buf,at)
			if (blocks(j)%stage>0.and..not.diagonal) &
				call emit_patch(g,blocks(j),left%basis(j)%first,right%basis(j)%first,z,.true.,buf,at)
			deallocate(z)
		end do
		! The writes must end where the next pair (or destination) starts.
		call pair_volume(left,right,diagonal,blocks,g,size(start),vol)
		if (any(at/=start+vol)) bad=.true.
	end subroutine

	subroutine side_init(v,sel,conjugate,side)
		type(local_basis),intent(in) :: v
		integer,intent(in) :: sel(:)
		logical,intent(in) :: conjugate
		type(pair_side),intent(out) :: side
		integer,allocatable :: slot(:)
		integer :: c,sc,n
		allocate(side%pos(size(sel)),side%ph(size(sel)),side%seeds(size(sel)),slot(max(1,v%ns)))
		slot=0
		n=0
		do c=1,size(sel)
			sc=v%src(sel(c))
			side%pos(c)=0
			side%ph(c)=v%ph(sel(c))
			if (conjugate) side%ph(c)=conjg(side%ph(c))
			if (sc==0) cycle
			if (slot(sc)==0) then
				n=n+1
				slot(sc)=n
				side%seeds(n)=sc
			end if
			side%pos(c)=slot(sc)
		end do
		! not seeds=seeds(:n): the flang of AOCC 5.0 leaves garbage in the shortened array
		slot=side%seeds(:n)
		call move_alloc(slot,side%seeds)
	end subroutine

	subroutine pair_setup(s,left,right,x,ra,cc,nt,w)
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: left,right
		integer,intent(in) :: x,ra(:),cc(:),nt
		type(pair_work),intent(inout) :: w
		integer :: r,rr,yy,y,d,nl
		logical :: tt,spatial,reversed
		w%on=.true.
		w%x=x
		d=s%ir%dim(x)
		y=x
		if (s%tr) then
			if (s%ir%fs(x)==0) y=s%ir%conj(x)
		end if
		! The left seed of a time-image irrep is Theta conj of its peer.
		call recipe(s,left,x,1,w%lr,w%lt,w%ly)
		call side_init(left%basis(w%ly),ra,w%lt,w%l)
		call side_init(right%basis(x),cc,.false.,w%rs)
		call side_init(right%basis(y),cc,.true.,w%rt)
		spatial=.false.
		reversed=.false.
		do r=1,size(right%k)
			call recipe(s,right,x,r,rr,tt,yy)
			if (tt) then
				reversed=.true.
			else
				spatial=.true.
			end if
		end do
		if (.not.spatial) then
			deallocate(w%rs%seeds)
			allocate(w%rs%seeds(0))
		end if
		if (.not.reversed) then
			deallocate(w%rt%seeds)
			allocate(w%rt%seeds(0))
		end if
		nl=size(w%l%seeds)
		if (left%basis(w%ly)%identity.and..not.w%lt) then
			! Each row selects one transition of one partner.
			w%mode=1
		else if (2*nl>=d*nt) then
			! Sum H E over the star, then apply the dense rows once.
			w%mode=2
			allocate(w%ws(nt,size(w%rs%seeds),d),w%wt(nt,size(w%rt%seeds),d))
			w%ws=0
			w%wt=0
		else
			! Few rows: apply them at each point, in the cheaper order.
			w%mode=3
		end if
		if (w%mode/=2) then
			allocate(w%xs(nl,size(w%rs%seeds)),w%xt(nl,size(w%rt%seeds)))
			w%xs=0
			w%xt=0
		end if
	end subroutine

	subroutine pair_point(s,left,right,r,h,w)
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: left,right
		integer,intent(in) :: r
		complex(8),intent(in) :: h(:,:)
		type(pair_work),intent(inout) :: w
		integer :: rr,yy
		logical :: tt
		call recipe(s,right,w%x,r,rr,tt,yy)
		if (tt) then
			call pair_accumulate(s,left,right,w%x,w%mode,w%lr,w%lt,w%ly,w%l%seeds,yy,rr,tt,w%rt%seeds,h,w%xt,w%wt)
		else
			call pair_accumulate(s,left,right,w%x,w%mode,w%lr,w%lt,w%ly,w%l%seeds,yy,rr,tt,w%rs%seeds,h,w%xs,w%ws)
		end if
	end subroutine

	subroutine pair_accumulate(s,left,right,x,mode,lr,lt,ly,lseeds,y,r,t,rseeds,h,acc,wsum)
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: left,right
		integer,intent(in) :: x,mode,lr,ly,lseeds(:),y,r,rseeds(:)
		logical,intent(in) :: lt,t
		complex(8),intent(in) :: h(:,:)
		complex(8),allocatable,intent(inout) :: acc(:,:),wsum(:,:,:)
		complex(8),allocatable :: e(:,:),tmp(:,:),u(:,:),g(:,:)
		integer :: i,c,d,nt,nl,nr,lsc,tsc
		real(8) :: scale
		nt=size(h,1)
		d=s%ir%dim(x)
		nl=size(lseeds)
		nr=size(rseeds)
		if (nl==0.or.nr==0) return
		allocate(e(nt,nr))
		if (mode/=2) allocate(tmp(nt,nr))
		if (mode==3) allocate(u(nt,nl))
		scale=sqrt(dble(d)/left%m)
		do i=1,d
			call lift_seeds(s,right,y,i,r,t,rseeds,e)
			select case (mode)
			case (1)
				call zgemm('N','N',nt,nr,nt,one,h,nt,e,nt,zero,tmp,nt)
				do c=1,nl
					lsc=(lseeds(c)-1)/nt+1
					if (lsc/=i) cycle
					tsc=lseeds(c)-(lsc-1)*nt
					acc(c,:)=acc(c,:)+scale*tmp(tsc,:)
				end do
			case (2)
				call zgemm('N','N',nt,nr,nt,one,h,nt,e,nt,one,wsum(:,:,i),nt)
			case default
				call lift_seeds(s,left,ly,i,lr,lt,lseeds,u)
				if (nl<nr) then
					if (.not.allocated(g)) allocate(g(nl,nt))
					call zgemm('C','N',nl,nt,nt,one,u,nt,h,nt,zero,g,nl)
					call zgemm('N','N',nl,nr,nt,one,g,nl,e,nt,one,acc,nl)
				else
					call zgemm('N','N',nt,nr,nt,one,h,nt,e,nt,zero,tmp,nt)
					call zgemm('C','N',nl,nr,nt,one,u,nt,tmp,nt,one,acc,nl)
				end if
			end select
		end do
	end subroutine

	subroutine pair_patch(s,left,w,nt,z)
		! The patch of the selected copies from the seed-column sums.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: left
		type(pair_work),intent(inout) :: w
		integer,intent(in) :: nt
		complex(8),allocatable,intent(out) :: z(:,:)
		complex(8),allocatable :: u(:,:)
		complex(8) :: val
		integer :: a,c,i,nl,pa
		nl=size(w%l%seeds)
		if (w%mode==2) then
			allocate(w%xs(nl,size(w%rs%seeds)),w%xt(nl,size(w%rt%seeds)),u(nt,nl))
			w%xs=0
			w%xt=0
			do i=1,s%ir%dim(w%x)
				if (nl==0) exit
				call lift_seeds(s,left,w%ly,i,w%lr,w%lt,w%l%seeds,u)
				if (size(w%rs%seeds)>0) call zgemm('C','N',nl,size(w%rs%seeds),nt,one,u,nt,w%ws(:,:,i),nt,one,w%xs,nl)
				if (size(w%rt%seeds)>0) call zgemm('C','N',nl,size(w%rt%seeds),nt,one,u,nt,w%wt(:,:,i),nt,one,w%xt,nl)
			end do
			deallocate(w%ws,w%wt)
		end if
		allocate(z(size(w%l%pos),size(w%rs%pos)))
		do c=1,size(z,2)
			do a=1,size(z,1)
				pa=w%l%pos(a)
				val=0
				if (pa>0) then
					if (w%rs%pos(c)>0.and.size(w%rs%seeds)>0) val=val+w%rs%ph(c)*w%xs(pa,w%rs%pos(c))
					if (w%rt%pos(c)>0.and.size(w%rt%seeds)>0) val=val+w%rt%ph(c)*w%xt(pa,w%rt%pos(c))
					val=conjg(w%l%ph(a))*val
				end if
				z(a,c)=val
			end do
		end do
		deallocate(w%xs,w%xt)
	end subroutine
end module sym_blocks
