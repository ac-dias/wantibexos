module sym_blocks
	! The transition basis is sparse in k. A column and all its partners
	! have support on one spatial star. Store only those rows.
	use input_variables, only: nv,nc,coultype,ktol,ediel,lc,ez,w,r0,ngrid,dft,bse_qfold,bseff
	use hamiltonian_input_variables, only: w90basis,nvec,rvec,rlat,ovp
	use sym_model, only: sym_state,sym_centres,sym_fail,sym_note
	use sym_ipa, only: bands
	use bse_formfactor, only: ff_data
	use bse_fastkernel, only: fk_setup,fk_active,fk_free
	use bse_q_optics, only: rmn_data
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: kernel_view,transition,kernel_block,pg_star,pg_block,pg_basis,pg_build

	type kernel_view
		real,allocatable :: k(:,:),centres(:,:)
		complex,allocatable :: sk(:,:),phase(:)
	contains
		procedure :: init => init_view
	end type
	type local_basis
		integer :: first,last
		complex(8),allocatable :: e(:,:,:,:) ! transition, local copy, partner, point in star
	end type
	type pg_star
		integer,allocatable :: k(:) ! the seed is first
		type(local_basis),allocatable :: basis(:)
	end type
	type pg_block
		complex,allocatable :: h(:,:)
		real,allocatable :: energy(:)
		integer :: nev=0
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

	subroutine pg_basis(s,b,seed_d,m,stars)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		complex(8),intent(in) :: seed_d(:,:,:,:)
		integer,intent(in) :: m(:)
		type(pg_star),allocatable,intent(out) :: stars(:)
		integer :: a,g,r,n,j,d,seed,k,offset(size(m)),coset(s%n),nt
		complex(8),allocatable :: op(:,:,:)
		real(8) :: err
		character(160) :: msg

		nt=b%nt
		allocate(stars(size(s%seeds)),op(nt,nt,s%n))
		offset=0
		err=0
		do a=1,size(stars)
			seed=s%seeds(a)
			n=s%n/s%little(seed)
			associate(star=>stars(a))
			allocate(star%k(n),star%basis(size(m)))
			star%k(1)=seed
			r=1
			coset(1)=1
			do g=1,s%n
				call transition(seed_d(:,:,g,a),op(:,:,g))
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
				associate(v=>star%basis(j))
				call star_basis(s,seed,coset(:n),op,j,d,v,err)
				v%first=offset(j)+1
				offset(j)=offset(j)+size(v%e,2)
				v%last=offset(j)
				end associate
			end do
			if (sum([(size(star%basis(j)%e,2)*s%ir%dim(j),j=1,size(m))])/=nt*n) &
				call sym_fail('PG: incomplete star basis')
			end associate
		end do
		write(msg,'(a,i0)') 'PG sparse partner entries ',sum([(int(size(stars(a)%k),8)**2,a=1,size(stars))])*nt*nt
		call sym_note(msg)
		if (any(offset/=m)) call sym_fail('PG: star multiplicities disagree with C10')
		write(msg,'(a,es12.4)') 'PG maximum partner orthonormality error ',err
		call sym_note(msg)
		if (.not.ieee_is_finite(err).or.err>1.d-3) call sym_fail('PG: non-orthogonal partners')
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

	subroutine pg_build(s,b,view,rmn,ff,stars,m,blocks)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(kernel_view),intent(in) :: view
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		type(pg_star),intent(in) :: stars(:)
		integer,intent(in) :: m(:)
		type(pg_block),allocatable,intent(out) :: blocks(:)
		logical :: needr(b%nk),needc(b%nk)
		integer :: i,a,c,nimg,ns
		integer(8) :: pairs,nelem
		real(8) :: t1,t2,dev
		character(240) :: msg
		ns=size(stars)
		nelem=sum(int(m,8)**2)
		write(msg,'(a,i0,a,i0,a,f12.3)') 'PG sum(n_Gamma^2) ',nelem,' largest block ',maxval(m), &
			' complex matrices MiB ',nelem*8.d0/2**20
		call sym_note(msg)
		if (.not.bseff) then
			needr=.false.
			needr(s%seeds)=.true.
			needc=.true.
			call fk_setup(w90basis,nvec,b%nb,b%nk,rvec,ovp,view%k,rlat,b%v,sym_centres, &
				max(1,bse_qfold),needr,needc,.false.,nimg,t1,t2)
			fk_active=.true.
			write(msg,'(a,i0,a,i0,a,i0)') 'PG fast seed rows ',ns,' columns ',b%nk,' images ',nimg
			call sym_note(msg)
		end if
		allocate(blocks(size(m)))
		do i=1,size(m)
			allocate(blocks(i)%h(m(i),m(i)))
		end do
		! Each star pair owns disjoint submatrices in every irrep. Hermiticity
		! gives the transposed pair, so build just the upper triangle of pairs.
		! Keep all band pairs at one (seed k, column k) on the same thread.
		pairs=0
		dev=0
		!$omp parallel do collapse(2) schedule(dynamic) reduction(+:pairs) reduction(max:dev)
		do a=1,ns
			do c=1,ns
				if (c<a) cycle
				call project_pair(view,b,rmn,ff,stars(a),stars(c),a==c,blocks,dev)
				pairs=pairs+size(stars(c)%k)
			end do
		end do
		!$omp end parallel do
		if (fk_active) call fk_free()
		write(msg,'(a,i0,a,i0,a,es12.4)') 'PG seed k pairs ',pairs,' of ',int(ns,8)*b%nk, &
			' diagonal Hermiticity error ',dev
		call sym_note(msg)
		if (dev>=huge(dev)) call sym_fail('PG: nonfinite BSE element')
		if (dev>1.d-4) call sym_fail('PG: non-Hermitian diagonal star block')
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
		complex(8),allocatable :: h(:,:,:),he(:,:),z(:,:)
		integer :: r,j,i,d,na,nb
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
			associate(u=>left%basis(j),v=>right%basis(j))
			na=size(u%e,2)
			nb=size(v%e,2)
			if (na==0.or.nb==0) cycle
			d=size(u%e,3)
			allocate(he(b%nt,nb),z(na,nb))
			z=0
			do i=1,d
				he=0
				do r=1,size(right%k)
					he=he+matmul(h(:,:,r),v%e(:,:,i,r))
				end do
				z=z+matmul(conjg(transpose(u%e(:,:,i,1))),he)
			end do
			z=z*(dble(size(left%k))/d)
			if (diagonal) then
				dev=max(dev,maxval(abs(z-conjg(transpose(z)))/(1.d0+abs(z))))
				z=0.5d0*(z+conjg(transpose(z)))
			end if
			blocks(j)%h(u%first:u%last,v%first:v%last)=cmplx(z)
			deallocate(he,z)
			end associate
		end do
	end subroutine
end module sym_blocks
