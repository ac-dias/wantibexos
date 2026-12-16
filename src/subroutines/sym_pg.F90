module sym_pg
	use input_variables, only: nc,nv,outputfolder,tmcoef,cpol,dtfull,bsealgo,bse_nstates,bsewf,excwf0,excwff
	use sym_model, only: sym_state,sym_fail,sym_note
	use sym_ipa, only: bands
	use sym_blocks, only: kernel_view,pg_star,pg_block,pg_basis,pg_build
	use sym_lapack, only: pg_eigensystem,real_eigensystem
	use bse_formfactor, only: ff_data
	use bse_q_optics, only: rmn_data
	use bse_tables, only: open_bse_tables,write_ipa_tables,write_bse_row
	use omp_lib, only: omp_get_wtime
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	private
	public :: pg_solve
	type projected
		complex(8),allocatable :: dip(:,:,:) ! copy, Cartesian direction, partner
	end type
contains
	subroutine pg_solve(s,b,view,rmn,ff,seed_d,tr_d,dip,m,take)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(kernel_view),intent(in) :: view
		type(rmn_data),intent(in) :: rmn
		type(ff_data),intent(in) :: ff
		complex(8),allocatable,intent(inout) :: seed_d(:,:,:,:),tr_d(:,:,:)
		complex(8),intent(in) :: dip(:,:,:)
		integer,intent(in) :: m(:)
		logical,intent(in) :: take(:)
		type(pg_star),allocatable :: stars(:)
		type(pg_block),allocatable :: blocks(:)
		type(projected),allocatable :: optical(:)
		integer :: nstates,j,d,nev,p
		logical :: vectors
		character(3) :: mode
		character(6) :: driver
		real(8) :: t0,t1,t2,t3
		character(240) :: msg

		mode=merge('ALL','PG ',s%tr)
		nstates=b%nk*b%nt
		if (bse_nstates>0) nstates=min(bse_nstates,nstates)
		if (bsewf.and.excwff>nstates) call sym_fail(trim(mode)//': EXC_WF_F exceeds the merged BSE_NSTATES count')
		t0=omp_get_wtime()
		call pg_basis(s,b,seed_d,tr_d,m,stars)
		deallocate(seed_d,tr_d)
		t1=omp_get_wtime()
		call pg_build(s,b,view,rmn,ff,stars,m,blocks)
		t2=omp_get_wtime()
		allocate(optical(size(m)))
		do j=1,size(m)
			if (m(j)==0) cycle
			d=s%ir%dim(j)
			nev=min(m(j),1+(nstates-1)/d)
			blocks(j)%nev=nev
			p=blocks(j)%peer
			if (blocks(j)%owner/=j) then
				! The conjugate block has the same spectrum and conjugate
				! eigenvectors in the paired bases. Store only its energies.
				blocks(j)%energy=blocks(p)%energy(:nev)
				msg='ALL '//trim(s%ir%label(j))//' conjugate of '//trim(s%ir%label(p))
				call sym_note(msg)
			else
				vectors=take(j).or.take(p)
				driver=bsealgo
				if (blocks(j)%real_form) driver='ssy'//bsealgo(4:)
				write(msg,'(5a,2(a,i0),a,l1)') trim(mode),' ',trim(s%ir%label(j)),' ',trim(driver), &
					' size ',m(j),' retained ',nev,' vectors ',vectors
				call sym_note(msg)
				if (blocks(j)%real_form) then
					call real_eigensystem(bsealgo,blocks(j)%hr,nev,vectors,blocks(j)%energy)
				else
					call pg_eigensystem(bsealgo,blocks(j)%h,nev,vectors,blocks(j)%energy)
				end if
			end if
			if (take(j)) call project_dipoles(stars,j,m(j),d,dip,optical(j))
		end do
		t3=omp_get_wtime()
		write(msg,'(a,3f12.4)') trim(mode)//' wall seconds (basis, build, solve and dipoles) ',t1-t0,t2-t1,t3-t2
		call sym_note(msg)
		call write_levels(s,b,stars,blocks,optical,dip,nstates)
	end subroutine

	subroutine project_dipoles(stars,j,m,d,dip,out)
		type(pg_star),intent(in) :: stars(:)
		integer,intent(in) :: j,m,d
		complex(8),intent(in) :: dip(:,:,:)
		type(projected),intent(out) :: out
		integer :: a,r,i
		allocate(out%dip(m,3,d))
		out%dip=0
		do a=1,size(stars)
			associate(v=>stars(a)%basis(j))
			if (v%last<v%first) cycle
			do i=1,d
				do r=1,size(stars(a)%k)
					out%dip(v%first:v%last,:,i)=out%dip(v%first:v%last,:,i)+ &
						matmul(conjg(transpose(v%e(:,:,i,r))),dip(:,:,stars(a)%k(r)))
				end do
			end do
			end associate
		end do
	end subroutine

	subroutine expand_partner(stars,j,i,x,psi)
		type(pg_star),intent(in) :: stars(:)
		integer,intent(in) :: j,i
		complex,intent(in) :: x(:)
		complex,intent(out) :: psi(:,:)
		integer :: a,r
		psi=0
		do a=1,size(stars)
			associate(v=>stars(a)%basis(j))
			if (v%last<v%first) cycle
			do r=1,size(stars(a)%k)
				psi(:,stars(a)%k(r))=cmplx(matmul(v%e(:,:,i,r),x(v%first:v%last)))
			end do
			end associate
		end do
		if (abs(sum(abs(psi)**2)-1)>1.e-3) call sym_fail('PG: unnormalized exciton wavefunction')
	end subroutine

	subroutine strengths(x,dip,act)
		complex,intent(in) :: x(:)
		complex(8),intent(in) :: dip(:,:)
		real,intent(out) :: act(8)
		complex(8) :: z(3)
		integer :: i
		do i=1,3
			z(i)=dot_product(x,dip(:,i))
		end do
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

	subroutine write_levels(s,b,stars,blocks,optical,dip,nstates)
		type(sym_state),intent(in) :: s
		type(bands),intent(in) :: b
		type(pg_star),intent(in) :: stars(:)
		type(pg_block),intent(in) :: blocks(:)
		type(projected),intent(in) :: optical(:)
		complex(8),intent(in) :: dip(:,:,:)
		integer,intent(in) :: nstates
		integer :: next(size(blocks)),j,i,l,d,state,p,u,nlevel,first
		integer,allocatable :: ir(:),idx(:),stt(:,:)
		real :: energy,act(8),f(3)
		complex,allocatable :: psi(:,:),x(:)
		character(240) :: msg
		character(3) :: mode
		mode=merge('ALL','PG ',s%tr)
		! Merge the already ordered spectra. Ties keep the canonical irrep order.
		! Check the requested wavefunctions before opening any result files.
		allocate(ir(nstates),idx(nstates))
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
			if (bsewf.and.state<=excwff.and.state+d-1>=excwf0.and..not.allocated(optical(j)%dip)) &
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
		state=1
		do l=1,nlevel
			j=ir(l)
			p=idx(l)
			d=s%ir%dim(j)
			energy=blocks(j)%energy(p)
			first=state
			! Convert only one retained column, shared by all partners.
			if (allocated(optical(j)%dip)) then
				if (blocks(j)%real_form) then
					x=cmplx(blocks(j)%hr(:,p))
				else if (blocks(j)%owner/=j) then
					x=conjg(blocks(blocks(j)%owner)%h(:,p))
				else
					x=blocks(j)%h(:,p)
				end if
			end if
			f=0
			do i=1,d
				act=0
				if (allocated(optical(j)%dip)) call strengths(x,optical(j)%dip(:,:,i),act)
				! Report the complete multiplet even if the last one straddles the cut.
				f=f+act(:3)
				if (state>nstates) cycle
				call write_bse_row(energy,act,cpol)
				if (allocated(psi).and.state>=excwf0.and.state<=excwff) then
					call expand_partner(stars,j,i,x,psi)
					call excwf(outputfolder,b%nk,b%k,nc,nv,b%occ,stt,energy,state,psi)
				end if
				state=state+1
			end do
			write(u,'(i0,1x,es16.8,1x,a,1x,i0,3(1x,es16.8))') first,energy,trim(s%ir%label(j)),d,f
		end do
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
