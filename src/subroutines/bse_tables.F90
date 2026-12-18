module bse_tables
	! File formats shared by the full and space-group optical BSE solvers.
	implicit none
	private
	public :: open_bse_tables,write_ipa_tables,write_bse_row,write_exciton
contains
	! Retain the legacy text tables. For real-space reconstruction also
	! keep the actual band gauge (including rotations of degenerate states)
	! and unrounded amplitudes together in one stream per Q. Each rank
	! writes only its own Q, or rank zero writes the optical calculation.
	subroutine write_exciton(kpt,occ,stt,energy,state,psi,vector,centres,iq,q,occq,vectorq)
		use input_variables, only: outputfolder,nc,nv,ngrid,dft,bse_wf_export,excwf0,excwff
		use hamiltonian_input_variables, only: rlat,systype
		real,intent(in) :: kpt(:,:),energy
		integer,intent(in) :: occ(:),stt(:,:),state
		complex,intent(in) :: psi(nv*nc*size(occ)),vector(:,:,:)
		integer,optional,intent(in) :: iq,occq(:)
		real,optional,intent(in) :: centres(:,:),q(4)
		real,allocatable :: tau(:,:)
		complex,optional,intent(in) :: vectorq(:,:,:)
		character(120) :: path
		real :: momentum(3)
		integer :: u,k,nk

		nk=size(occ)
		if (present(iq)) then
			call excwfi(outputfolder,nk,kpt,q,nc,nv,occ,stt,energy,state,iq,psi)
		else
			call excwf(outputfolder,nk,kpt,nc,nv,occ,stt,energy,state,psi)
		end if
		if (.not.bse_wf_export) return
		path=trim(outputfolder)//'exciton.bin'
		momentum=0
		if (present(iq)) then
			write(path,'(a,i0,a)') trim(outputfolder)//'exciton_q',iq,'.bin'
			momentum=q(2:4)
		end if
		if (state==excwf0) then
			open(newunit=u,file=path,status='replace',action='write',access='stream',form='unformatted')
			! Native 4-byte scalars, complex pairs. First integer marks byte order.
			! Python reads C order (k,band,orbital) and (k,c,v), v fastest.
			write(u) 'WTBEXC01',dft,systype,'   ',1,ngrid,nv,nc,size(vector,1),excwf0,excwff
			allocate(tau(size(vector,1),3))
			tau=0
			if (dft=='S') then
				call orbital_centres(size(vector,1),tau)
			else if (present(centres)) then
				tau=transpose(centres)
			end if
			write(u) transpose(rlat),momentum,transpose(tau),transpose(kpt),occ
			if (present(iq)) then
				write(u) occq
				do k=1,nk
					write(u) vector(:,:nv,k),vectorq(:,nv+1:,k)
				end do
			else
				write(u) occ,vector
			end if
		else
			open(newunit=u,file=path,status='old',action='write',access='stream',form='unformatted',position='append')
		end if
		write(u) state,energy,psi
		close(u)
	end subroutine

	subroutine open_bse_tables(folder,tmcoef)
		character(*),intent(in) :: folder
		logical,intent(in) :: tmcoef
		call open_table(301,'bse_oscf.dat')
		call open_table(302,'bse_oscf-pol.dat')
		call open_table(401,'ipa_oscf.dat')
		call open_table(403,'ipa_oscf-pol.dat')
		if (tmcoef) then
			call open_table(402,'tm_coef.dat')
			call open_table(404,'tm_coef-pol.dat')
		end if
		write(301,*) '#  exciton energy  xx  yy  zz xy  xz  yz'
		write(302,*) '#  exciton energy  xx  yy  zz sp  sm'
		write(401,*) '#  energy  xx  yy  zz  xy  xz  yz'
		write(403,*) '#  energy  xx  yy  zz  sp  sm'
	contains
		subroutine open_table(unit,name)
			integer,intent(in) :: unit
			character(*),intent(in) :: name
			open(unit,file=trim(folder)//name,status='replace',action='write')
		end subroutine
	end subroutine

	subroutine write_ipa_tables(ngkpt,nc,nv,kpt,nocpk,stt,eigv,hrx,hry,hrz,hrsp,hrsm,tmcoef)
		integer,intent(in) :: ngkpt,nc,nv,nocpk(:),stt(:,:)
		real,intent(in) :: kpt(:,:),eigv(:,:)
		complex,intent(in) :: hrx(:),hry(:),hrz(:),hrsp(:),hrsm(:)
		logical,intent(in) :: tmcoef
		real,allocatable :: vecres(:,:)
		integer :: i,k,dimbse
		if (tmcoef) then
			do i=402,404,2
				write(i,*) 'number of kpoints:',ngkpt
				write(i,*) 'number of conduction states',nc
				write(i,*) 'number of valence states',nv
			end do
			write(402,*) '# kx ky kz nocp nc nv  ec  ev energy  xx  yy  zz  xy  xz  yz'
			write(404,*) '# kx ky kz nocp nc nv  ec  ev  energy  xx  yy  zz  sp  sm'
		end if
		dimbse=ngkpt*nc*nv
		allocate(vecres(dimbse,17))
		!$omp parallel do private(k)
		do i=1,dimbse
			k=stt(i,4)
			vecres(i,1:3)=kpt(k,:)
			vecres(i,4:6)=real([nocpk(k),nocpk(k)-nv+stt(i,3),nocpk(k)-nv+stt(i,2)])
			vecres(i,7)=eigv(k,stt(i,3))-eigv(k,stt(i,2))
			vecres(i,8:10)=real([hrx(i)*conjg(hrx(i)),hry(i)*conjg(hry(i)),hrz(i)*conjg(hrz(i))])
			vecres(i,11:13)=real([hrx(i)*conjg(hry(i)),hrx(i)*conjg(hrz(i)),hry(i)*conjg(hrz(i))])
			vecres(i,14:15)=real([hrsp(i)*conjg(hrsp(i)),hrsm(i)*conjg(hrsm(i))])
			vecres(i,16:17)=[eigv(k,stt(i,3)),eigv(k,stt(i,2))]
		end do
		!$omp end parallel do
		call Sortrows(7,17,vecres,dimbse)
		do i=1,dimbse
			write(401,"(7F15.6)") vecres(i,7:13)
			write(403,"(6F15.6)") vecres(i,7:10),vecres(i,14:15)
			if (tmcoef) then
				write(402,"(3F10.6,3I10.0,9F10.6)") vecres(i,1:3),int(vecres(i,4:6)),vecres(i,16:17),vecres(i,7:13)
				write(404,"(3F10.6,3I10.0,8F10.6)") vecres(i,1:3),int(vecres(i,4:6)),vecres(i,16:17), &
					vecres(i,7:10),vecres(i,14:15)
			end if
		end do
	end subroutine

	subroutine write_bse_row(energy,act,cpol)
		real,intent(in) :: energy,act(8)
		logical,intent(in) :: cpol
		write(301,"(7F15.6)") energy,act(1:6)
		if (cpol) write(302,"(6F15.6)") energy,act(1:3),act(7:8)
	end subroutine
end module bse_tables
