module sym_pg
	use input_variables, only: nc,nv,outputfolder,tmcoef,cpol,dtfull,bseff,bse_nstates,bsewf,excwf0,excwff
	use sym_model, only: sym_state,sym_centres,sym_fail,sym_note
	use sym_ipa, only: bands
	use sym_blocks, only: kernel_view,pg_star,pg_basis,pg_build,lift_vector,project_star
	use sym_dist, only: process_grid,pg_block,layout_blocks,solve_block,project_amplitudes,block_column,close_grid
#ifdef MPI
	use mpi
	use bse_formfactor, only: ff_share_kernel
#endif
	use bse_formfactor, only: ff_data
	use bse_q_optics, only: rmn_data
	use bse_tables, only: open_bse_tables,write_ipa_tables,write_bse_row,write_exciton
	use omp_lib, only: omp_get_wtime
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: pg_solve
	type projected
		complex(8),allocatable :: amp(:,:,:) ! Cartesian direction, partner, retained level
	end type
contains
	subroutine pg_solve(s,b,view,rmn,ff,dip,m,take,node,nodes)
		type(sym_state),intent(in) :: s
		type(bands),intent(inout) :: b
		type(kernel_view),intent(in) :: view
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(inout) :: ff
		complex(8),allocatable,intent(in) :: dip(:,:,:)
		integer,intent(in) :: m(:),node,nodes
		logical,intent(in) :: take(:)
		type(pg_star),allocatable :: stars(:)
		type(pg_block),allocatable :: blocks(:)
		type(process_grid) :: g
		type(projected),allocatable :: optical(:)
		complex(8),allocatable :: proj(:,:,:)
		integer :: nstates,j,d,p,owner,ierr
		character(3) :: mode
		real(8) :: t0,t1,t2,t3
		character(240) :: msg

		mode=merge('ALL','PG ',s%tr)
		nstates=b%nk*b%nt
		if (bse_nstates>0) nstates=min(bse_nstates,nstates)
		if (bsewf.and.excwff>nstates) call sym_fail(trim(mode)//': EXC_WF_F exceeds the merged BSE_NSTATES count')
		t0=omp_get_wtime()
		call layout_blocks(s,m,node,nodes,g,blocks)
#ifdef MPI
		if (g%active) then
			if (node/=0) allocate(b%st(4,b%nt*b%nk))
			call MPI_Bcast(b%st,size(b%st),MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			if (bseff) call ff_share_kernel(ff,b%nt*b%nk,node)
		else if (node/=0) then
			call close_grid(g)
			return
		end if
#endif
		! With a distributed grid every rank builds and broadcasts its own
		! stars. Otherwise rank 0 alone continues.
		call pg_basis(s,b,m,stars,node,nodes,g%active)
		t1=omp_get_wtime()
		call pg_build(s,b,view,rmn,ff,stars,m,blocks,g)
		t2=omp_get_wtime()
		allocate(optical(size(m)))
		do j=1,size(m)
			if (m(j)==0) cycle
			d=s%ir%dim(j)
			blocks(j)%nev=min(m(j),1+(nstates-1)/d)
			p=blocks(j)%peer
			owner=blocks(j)%owner
			if (owner/=j) then
				if (node==0) then
					blocks(j)%energy=blocks(owner)%energy(:blocks(j)%nev)
					call sym_note('ALL '//trim(s%ir%label(j))//' conjugate of '//trim(s%ir%label(owner)))
				end if
			else
				call solve_block(g,blocks(j),s%ir%label(j),take(j).or.take(p),mode)
			end if
			if (.not.take(j)) cycle
			if (node/=0.and..not.blocks(owner)%distributed) cycle
			allocate(proj(m(j),3,d))
			if (node==0) call project_dipoles(s,stars,j,d,dip,proj)
			call project_amplitudes(g,blocks(owner),owner/=j,proj,optical(j)%amp)
			deallocate(proj)
		end do
		t3=omp_get_wtime()
		write(msg,'(a,3f12.4)') trim(mode)//' wall seconds (basis, build, solve and dipoles) ',t1-t0,t2-t1,t3-t2
		if (node==0) call sym_note(msg)
		if (node==0.or.bsewf) call write_levels(s,b,stars,blocks,optical,dip,nstates,g)
		call close_grid(g)
	end subroutine

	subroutine project_dipoles(s,stars,j,d,dip,out)
		! The dipoles are summed over each star with the adjoint of the lift,
		! so the transition basis is never formed at every k.
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: stars(:)
		integer,intent(in) :: j,d
		complex(8),intent(in) :: dip(:,:,:)
		complex(8),intent(out) :: out(:,:,:)
		integer :: a
		out=0
		!$omp parallel do schedule(dynamic)
		do a=1,size(stars)
			! no associate: the flang of AOCC 5.0 rejects it inside an OpenMP region
			if (stars(a)%basis(j)%last>=stars(a)%basis(j)%first) call project_star(s,stars(a),j,dip, &
				out(stars(a)%basis(j)%first:stars(a)%basis(j)%last,:,:))
		end do
		!$omp end parallel do
	end subroutine

	subroutine expand_partner(s,stars,j,i,x,psi)
		type(sym_state),intent(in) :: s
		type(pg_star),intent(in) :: stars(:)
		integer,intent(in) :: j,i
		complex,intent(in) :: x(:)
		complex,intent(out) :: psi(:,:)
		complex(8),allocatable :: w(:,:)
		integer :: a,r
		psi=0
		do a=1,size(stars)
			associate(v=>stars(a)%basis(j))
			if (v%last<v%first) cycle
			allocate(w(size(psi,1),size(stars(a)%k)))
			call lift_vector(s,stars(a),j,i,cmplx(x(v%first:v%last),kind=8),w)
			do r=1,size(stars(a)%k)
				psi(:,stars(a)%k(r))=cmplx(w(:,r))
			end do
			deallocate(w)
			end associate
		end do
		if (abs(sum(abs(psi)**2)-1)>1.e-3) call sym_fail('PG: unnormalized exciton wavefunction')
	end subroutine

	subroutine strengths(z,act)
		complex(8),intent(in) :: z(3)
		real,intent(out) :: act(8)
		act=0
		act(:3)=real(abs(z)**2)
		if (dtfull) act(4:6)=real([z(1)*conjg(z(2)),z(1)*conjg(z(3)),z(2)*conjg(z(3))],kind=kind(act))
		if (cpol) act(7:8)=real(0.5d0*abs([z(1)+(0,1)*z(2),z(1)-(0,1)*z(2)])**2)
		if (.not.all(ieee_is_finite(act))) call sym_fail('PG: nonfinite oscillator strength')
	end subroutine

	subroutine ipa_output(b,dip,stt)
		type(bands),intent(in) :: b
		complex(8),intent(in) :: dip(:,:,:)
		integer,intent(in) :: stt(:,:)
		complex,allocatable :: hr(:,:)
		integer :: i,n
		n=b%nt*b%nk
		allocate(hr(n,5))
		do i=1,3
			hr(:,i)=cmplx(reshape(dip(:,i,:),[n]))
		end do
		hr(:,4)=(hr(:,1)+(0,1)*hr(:,2))*(1./sqrt(2.))
		hr(:,5)=(hr(:,1)-(0,1)*hr(:,2))*(1./sqrt(2.))
		call write_ipa_tables(b%nk,nc,nv,b%k,b%occ,stt,transpose(b%e),hr(:,1),hr(:,2),hr(:,3),hr(:,4),hr(:,5),tmcoef)
	end subroutine

	subroutine write_levels(s,b,stars,blocks,optical,dip,nstates,g)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(pg_star),intent(in) :: stars(:)
		type(pg_block),intent(in) :: blocks(:)
		type(projected),intent(in) :: optical(:)
		type(process_grid),intent(in) :: g
		complex(8),allocatable,intent(in) :: dip(:,:,:)
		integer,intent(in) :: nstates
		integer :: next(size(blocks)),j,i,l,d,state,p,u,nlevel,first,owner,ierr
		integer,allocatable :: ir(:),idx(:),stt(:,:)
		real :: energy,act(8),f(3)
		complex,allocatable :: psi(:,:),x(:)
		character(240) :: msg
		character(3) :: mode
		mode=merge('ALL','PG ',s%tr)
		! Merge the already ordered spectra. Ties keep the canonical irrep order.
		! Check the requested wavefunctions before opening any result files.
		allocate(ir(nstates),idx(nstates))
		if (g%rank==0) then
			next=1
			state=1
			nlevel=0
			do while (state<=nstates)
				j=0
				energy=huge(1.)
				do i=1,size(blocks)
					if (next(i)>blocks(i)%nev) cycle
					if (blocks(i)%energy(next(i))>=energy) cycle
					j=i
					energy=blocks(i)%energy(next(i))
				end do
				if (j==0) call sym_fail(trim(mode)//': incomplete merged spectrum')
				nlevel=nlevel+1
				ir(nlevel)=j
				idx(nlevel)=next(j)
				next(j)=next(j)+1
				d=s%ir%dim(j)
				if (bsewf.and.state<=excwff.and.state+d-1>=excwf0.and..not.allocated(optical(j)%amp)) &
					call sym_fail(trim(mode)//': BSE_WF needs the excluded irrep '//trim(s%ir%label(j))// &
						'. Include it in BSE_SYM_IRREPS.')
				state=state+d
			end do
			stt=transpose(b%st)
			if (bsewf) allocate(psi(b%nt,b%nk))
			call open_bse_tables(outputfolder,tmcoef)
			call ipa_output(b,dip,stt)
			open(newunit=u,file=trim(outputfolder)//'bse_irreps.dat',status='replace',action='write')
			write(u,'(a)') '# first_state energy_eV irrep dimension fxx fyy fzz'
		end if
#ifdef MPI
		! Only ranks contributing to a requested wavefunction need to
		! follow the merge. Never collect an entire eigenvector matrix.
		if (g%active.and.bsewf) then
			call MPI_Bcast(nlevel,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			call MPI_Bcast(ir,nlevel,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
			call MPI_Bcast(idx,nlevel,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
		end if
#endif
		state=1
		do l=1,nlevel
			j=ir(l)
			p=idx(l)
			d=s%ir%dim(j)
			first=state
			if (bsewf.and.state<=excwff.and.state+d-1>=excwf0) then
				owner=blocks(j)%owner
				call block_column(g,blocks(owner),j/=owner,p,x)
			end if
			if (g%rank/=0) then
				state=state+d
				cycle
			end if
			energy=blocks(j)%energy(p)
			f=0
			do i=1,d
				act=0
				if (allocated(optical(j)%amp)) call strengths(optical(j)%amp(:,i,p),act)
				! Report the complete multiplet even if the last one straddles the cut.
				f=f+act(:3)
				if (state>nstates) cycle
				call write_bse_row(energy,act,cpol)
				if (allocated(psi).and.state>=excwf0.and.state<=excwff) then
					call expand_partner(s,stars,j,i,x,psi)
					call write_exciton(b%k,b%occ,stt,energy,state,psi,b%v,transpose(sym_centres))
				end if
				state=state+1
			end do
			write(u,'(i0,1x,es16.8,1x,a,1x,i0,3(1x,es16.8))') first,energy,trim(s%ir%label(j)),d,f
		end do
		if (g%rank/=0) return
		close(u)
		close(301)
		close(302)
		close(401)
		close(403)
		if (tmcoef) then
			close(402)
			close(404)
		end if
		write(msg,'(a,es16.8)') 'exciton ground state ',blocks(ir(1))%energy(1)
		call sym_note(msg)
		write(msg,'(a,i0,a,i0,a,es16.8)') trim(mode)//' merged ',nstates,' states from ',nlevel,' levels up to (eV) ',energy
		call sym_note(msg)
		if (nstates<b%nk*b%nt) then
			call sym_note('BSE_NSTATES: the spectrum is complete only below that energy')
			write(msg,'(a,es15.7)') 'avgsme addition to CSHIFT (eV) ',10*(energy-blocks(ir(1))%energy(1))/nstates
			call sym_note(msg)
		end if
	end subroutine
end module sym_pg
