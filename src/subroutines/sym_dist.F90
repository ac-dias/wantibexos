module sym_dist
	! One BLACS grid for all irreps, with the same ordering and block size
	! as the full optical solver. Only independent matrices have storage.
	use sym_model, only: sym_state,sym_fail,sym_note
	use sym_lapack, only: pg_eigensystem,real_eigensystem
	use bse_realbasis, only: rb_lwork
	use input_variables, only: bsealgo,nthreads
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef MPI
	use mpi
#endif
	implicit none
	private
	public :: process_grid,pg_block,layout_blocks,close_grid,solve_block,project_amplitudes,block_column,element_rank,tile
	integer,parameter :: tile=64
	type process_grid
		integer :: rank=0,ctxt=-1,nprow=1,npcol=1,myrow=0,mycol=0
		logical :: active=.false.
		integer,allocatable :: pnum(:,:) ! rank of each process row and column
	end type
	type pg_block
		integer :: owner,peer,n,nr,nc,nev=0,stage=0,desc(9)
		logical :: real_form,distributed=.false.
		integer,allocatable :: row(:),col(:) ! global to local, zero if held elsewhere
		real,allocatable :: hr(:,:),energy(:)
		complex,allocatable :: h(:,:)
	end type
contains
	subroutine layout_blocks(s,m,node,nodes,g,blocks)
		type(sym_state),intent(in) :: s
		integer,intent(in) :: m(:),node,nodes
		type(process_grid),intent(out) :: g
		type(pg_block),allocatable,intent(out) :: blocks(:)
		integer :: i,j,info
		integer(8) :: bytes
		character(200) :: msg
#ifdef MPI
		integer,external :: numroc,indxl2g
		integer :: ierr
#endif
		g%rank=node
#ifdef MPI
		if (nodes>1) then
			g%nprow=int(sqrt(real(nodes)))
			do while (mod(nodes,g%nprow)/=0)
				g%nprow=g%nprow-1
			end do
			g%npcol=nodes/g%nprow
			call blacs_get(-1,0,g%ctxt)
			call blacs_gridinit(g%ctxt,'R',g%nprow,g%npcol)
			call blacs_gridinfo(g%ctxt,g%nprow,g%npcol,g%myrow,g%mycol)
			allocate(g%pnum(0:g%nprow-1,0:g%npcol-1))
			block
				integer :: coords(2,nodes),k
				call MPI_Allgather([g%myrow,g%mycol],2,MPI_INTEGER,coords,2,MPI_INTEGER,MPI_COMM_WORLD,ierr)
				g%pnum=-1
				do k=1,nodes
					g%pnum(coords(1,k),coords(2,k))=k-1
				end do
				if (any(g%pnum<0)) call sym_fail('BLACS grid does not cover the MPI ranks')
			end block
		end if
#endif
		allocate(blocks(size(m)))
		bytes=0
		do j=1,size(m)
			associate(z=>blocks(j))
			z%n=m(j)
			z%real_form=s%tr.and.s%ir%fs(j)==1
			z%peer=j
			if (s%tr.and.s%ir%fs(j)==0) z%peer=s%ir%conj(j)
			z%owner=min(j,z%peer)
			if (z%owner/=j.or.z%n==0) cycle
			z%nr=merge(z%n,0,node==0)
			z%nc=z%nr
			allocate(z%row(z%n),z%col(z%n))
			z%row=0
			z%col=0
#ifdef MPI
			if (nodes>1) then
				! With source process (0,0) the last process row and column
				! attain the minimum local sizes. All ranks make the same
				! decision, including ranks with no piece of this irrep.
				z%distributed=min(numroc(z%n,tile,g%nprow-1,0,g%nprow), &
					numroc(z%n,tile,g%npcol-1,0,g%npcol))>0
			end if
			if (z%distributed) then
				g%active=.true.
				z%nr=numroc(z%n,tile,g%myrow,0,g%nprow)
				z%nc=numroc(z%n,tile,g%mycol,0,g%npcol)
				call descinit(z%desc,z%n,z%n,tile,tile,0,0,g%ctxt,z%nr,info)
				if (info/=0) call sym_fail('BLACS descriptor for '//trim(s%ir%label(j)))
				do i=1,z%nr
					z%row(indxl2g(i,tile,g%myrow,0,g%nprow))=i
				end do
				do i=1,z%nc
					z%col(indxl2g(i,tile,g%mycol,0,g%npcol))=i
				end do
				if (index(bsealgo,'elpa')==1) z%stage=merge(2,1,bsealgo=='elpa2'.and.z%real_form)
			else
#endif
				if (node==0) then
					z%row=[(i,i=1,z%n)]
					z%col=z%row
				end if
#ifdef MPI
			end if
#endif
			bytes=bytes+merge(4_8,8_8,z%real_form)*z%nr*z%nc
			end associate
		end do
#ifdef MPI
		if (nodes>1) then
			call MPI_Allreduce(MPI_IN_PLACE,bytes,1,MPI_INTEGER8,MPI_MAX,MPI_COMM_WORLD,ierr)
			if (node==0) then
				write(msg,'(a,i0,a,i0,3(a,i0))') 'MPI block grid ',g%nprow,' x ',g%npcol,' tile ',tile, &
					' distributed ',count(blocks%distributed),' max matrix bytes per rank ',bytes
				call sym_note(msg)
			end if
		end if
#endif
	end subroutine

	pure integer function element_rank(g,z,i,j)
		! The rank holding global element (i,j) of a block: block cyclic with
		! source process (0,0), or rank 0 for a block that is not distributed.
		type(process_grid),intent(in) :: g
		type(pg_block),intent(in) :: z
		integer,intent(in) :: i,j
		element_rank=0
		if (z%distributed) element_rank=g%pnum(mod((i-1)/tile,g%nprow),mod((j-1)/tile,g%npcol))
	end function

	subroutine close_grid(g)
		type(process_grid),intent(in) :: g
#ifdef MPI
		if (g%ctxt>=0) call blacs_gridexit(g%ctxt)
#endif
	end subroutine

	subroutine solve_block(g,z,label,vectors,mode)
		type(process_grid),intent(in) :: g
		type(pg_block),intent(inout) :: z
		character(*),intent(in) :: label,mode
		logical,intent(in) :: vectors
		character(12) :: algo,driver
		character(200) :: msg
		if (.not.z%distributed.and.g%rank/=0) return
		algo=bsealgo
		if (z%distributed) then
			driver=merge('pssyev','pcheev',z%real_form)
			if (z%stage>0) driver=merge('elpa2','elpa1',z%stage==2)
		else
			if (index(algo,'elpa')==1) algo='cheevr'
			driver=algo
			if (z%real_form) driver='ssy'//algo(4:)
		end if
		if (g%rank==0) then
			write(msg,'(5a,2(a,i0),a,l1)') trim(mode),' ',trim(label),' ',trim(driver), &
				' size ',z%n,' retained ',z%nev,' vectors ',vectors
			if (.not.z%distributed.and.g%ctxt>=0) msg=trim(msg)//' rank 0 (empty grid tile)'
			if (z%stage==1.and.bsealgo=='elpa2') msg=trim(msg)//' (complex block)'
			call sym_note(msg)
		end if
		if (.not.z%distributed) then
			if (z%real_form) then
				call real_eigensystem(algo,z%hr,z%nev,vectors,z%energy)
			else
				call pg_eigensystem(algo,z%h,z%nev,vectors,z%energy)
			end if
			return
		end if
#ifdef MPI
		allocate(z%energy(z%n))
		if (z%stage==0) then
			call scalapack_solve(z,vectors)
		else
#ifdef ELPA
			call elpa_solve(g,z,vectors)
			if (g%rank==0) call sym_note('MPI ELPA verified '//trim(label))
#else
			call sym_fail('ELPA support is absent')
#endif
		end if
		if (.not.all(ieee_is_finite(z%energy(:z%nev)))) call sym_fail('MPI: nonfinite block energies for '//label)
#endif
	end subroutine

#ifdef MPI
	subroutine scalapack_solve(z,vectors)
		type(pg_block),intent(inout) :: z
		logical,intent(in) :: vectors
		integer :: info,n,lw,lr,nr,nc
		real :: rq(1)
		complex :: wq(1)
		complex,allocatable :: q(:,:),work(:)
		real,allocatable :: qr(:,:),rw(:)
		character :: job
		job=merge('V','N',vectors)
		n=z%n
		nr=merge(z%nr,1,vectors)
		nc=merge(z%nc,1,vectors)
		! A and Z must be distinct during the back transformation.
		if (z%real_form) then
			allocate(qr(nr,nc))
			call pssyev(job,'U',n,z%hr,1,1,z%desc,z%energy,qr,1,1,z%desc,rq,-1,info)
			if (info/=0) call sym_fail('PSSYEV workspace query failed')
			lw=rb_lwork(rq(1),1_8)
			if (lw<1) call sym_fail('PSSYEV workspace too large')
			allocate(rw(lw))
			call pssyev(job,'U',n,z%hr,1,1,z%desc,z%energy,qr,1,1,z%desc,rw,lw,info)
			deallocate(z%hr)
			if (vectors) call move_alloc(qr,z%hr)
		else
			allocate(q(nr,nc))
			call pcheev(job,'U',n,z%h,1,1,z%desc,z%energy,q,1,1,z%desc,wq,-1,rq,-1,info)
			if (info/=0) call sym_fail('PCHEEV workspace query failed')
			lw=rb_lwork(real(wq(1)),1_8)
			lr=rb_lwork(rq(1),1_8)
			if (min(lw,lr)<1) call sym_fail('PCHEEV workspace too large')
			allocate(work(lw),rw(lr))
			call pcheev(job,'U',n,z%h,1,1,z%desc,z%energy,q,1,1,z%desc,work,lw,rw,lr,info)
			deallocate(z%h)
			if (vectors) call move_alloc(q,z%h)
		end if
		if (info/=0) then
			write(*,*) 'ScaLAPACK block size',n,' INFO=',info
			call sym_fail('ScaLAPACK block eigensolver failed')
		end if
	end subroutine

#ifdef ELPA
#ifndef ELPA_API_VERSION
#define ELPA_API_VERSION 20211125
#endif
	subroutine elpa_solve(g,z,vectors)
		use elpa
		type(process_grid),intent(in) :: g
		type(pg_block),intent(inout) :: z
		logical,intent(in) :: vectors
		class(elpa_t),pointer :: solver
		integer :: status,ierr
		logical :: ok
		real(8) :: emin,emax,trace
		complex,allocatable :: q(:,:)
		real,allocatable :: qr(:,:)
		if (z%real_form) then
			call bse_elpa_bounds_real(z%n,z%hr,z%nr,z%nr,z%nc,tile,tile,g%myrow,g%mycol,g%nprow,g%npcol, &
				emin,emax,trace,ierr)
		else
			call bse_elpa_bounds(z%n,z%h,z%nr,z%nr,z%nc,tile,tile,g%myrow,g%mycol,g%nprow,g%npcol, &
				emin,emax,trace,ierr)
		end if
		status=elpa_init(ELPA_API_VERSION)
		call elpa_check(status,'elpa_init',MPI_COMM_WORLD)
		solver=>elpa_allocate(status)
		call elpa_check(status,'elpa_allocate',MPI_COMM_WORLD)
		call set_int('na',z%n)
		call set_int('nev',z%nev)
		call set_int('local_nrows',z%nr)
		call set_int('local_ncols',z%nc)
		call set_int('nblk',tile)
		call set_int('mpi_comm_parent',MPI_COMM_WORLD)
		call set_int('process_row',g%myrow)
		call set_int('process_col',g%mycol)
		call set_int('omp_threads',nthreads)
		status=solver%setup()
		call elpa_check(status,'ELPA block setup',MPI_COMM_WORLD)
		call set_int('solver',merge(ELPA_SOLVER_2STAGE,ELPA_SOLVER_1STAGE,z%stage==2))
		if (z%real_form) then
			if (vectors) then
				allocate(qr(z%nr,z%nc))
				call solver%eigenvectors(z%hr,z%energy,qr,status)
			else
				call solver%eigenvalues(z%hr,z%energy,status)
			end if
			deallocate(z%hr)
			if (vectors) call move_alloc(qr,z%hr)
		else
			if (vectors) then
				allocate(q(z%nr,z%nc))
				call solver%eigenvectors(z%h,z%energy,q,status)
			else
				call solver%eigenvalues(z%h,z%energy,status)
			end if
			deallocate(z%h)
			if (vectors) call move_alloc(q,z%h)
		end if
		call elpa_check(status,'ELPA block solve',MPI_COMM_WORLD)
		call elpa_deallocate(solver,status)
		call elpa_check(status,'elpa_deallocate',MPI_COMM_WORLD)
		call elpa_uninit(status)
		call elpa_check(status,'elpa_uninit',MPI_COMM_WORLD)
		call bse_elpa_verify(z%n,z%nev,z%energy,emin,emax,trace,g%rank,ok)
		call MPI_Allreduce(MPI_IN_PLACE,ok,1,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,ierr)
		if (.not.ok) call sym_fail('ELPA block verification failed')
	contains
		subroutine set_int(key,value)
			character(*),intent(in) :: key
			integer,intent(in) :: value
			call solver%set(key,value,status)
			call elpa_check(status,'ELPA set '//key,MPI_COMM_WORLD)
		end subroutine
	end subroutine
#endif
#endif

	subroutine project_amplitudes(g,z,peer,dip,amp)
		! Contract each local part of an eigenvector against the projected
		! dipoles. Only three complex amplitudes per partner and level are
		! reduced. A conjugate irrep uses the conjugate of the same column.
		type(process_grid),intent(in) :: g
		type(pg_block),intent(in) :: z
		logical,intent(in) :: peer
		complex(8),intent(inout) :: dip(:,:,:)
		complex(8),allocatable,intent(out) :: amp(:,:,:)
		complex(8),allocatable :: local(:,:,:)
		complex,allocatable :: x(:)
		integer :: i,j,k,l,t
#ifdef MPI
		integer :: ierr
		complex(8) :: unused
		if (z%distributed) call MPI_Bcast(dip,size(dip),MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
#endif
		allocate(local(z%nr,3,size(dip,3)),amp(3,size(dip,3),z%nev),x(z%nr))
		do i=1,z%n
			if (z%row(i)>0) local(z%row(i),:,:)=dip(i,:,:)
		end do
		amp=0
		do j=1,z%nev
			l=z%col(j)
			if (l==0) cycle
			if (z%real_form) then
				x=cmplx(z%hr(:,l))
			else
				x=z%h(:,l)
				if (peer) x=conjg(x)
			end if
			do t=1,size(dip,3)
				do k=1,3
					amp(k,t,j)=dot_product(x,local(:,k,t))
				end do
			end do
		end do
#ifdef MPI
		if (z%distributed) then
			if (g%rank==0) then
				call MPI_Reduce(MPI_IN_PLACE,amp,size(amp),MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
			else
				call MPI_Reduce(amp,unused,size(amp),MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
				deallocate(amp)
			end if
		end if
#endif
	end subroutine

	subroutine block_column(g,z,peer,p,x)
		! Only BSE_WF needs a full column. Reuse the full solver's
		! block-cyclic column extraction with the order of this irrep.
		type(process_grid),intent(in) :: g
		type(pg_block),intent(in) :: z
		logical,intent(in) :: peer
		integer,intent(in) :: p
		complex,allocatable,intent(out) :: x(:)
		real,allocatable :: xr(:)
		integer :: ierr
		if (.not.z%distributed.and.g%rank/=0) return
		allocate(x(z%n))
		if (.not.z%distributed) then
			if (z%real_form) then
				x=cmplx(z%hr(:,p))
			else
				x=z%h(:,p)
			end if
#ifdef MPI
		else if (z%real_form) then
			allocate(xr(z%n))
			call bse_eigenvector_column_dist_real(z%n,z%hr,z%nr,z%nr,z%nc,tile,tile, &
				g%myrow,g%mycol,g%nprow,g%npcol,p,xr,ierr)
			x=cmplx(xr)
		else
			call bse_eigenvector_column_dist(z%n,z%h,z%nr,z%nr,z%nc,tile,tile, &
				g%myrow,g%mycol,g%nprow,g%npcol,p,x,ierr)
#endif
		end if
		if (peer) x=conjg(x)
	end subroutine
end module sym_dist
