module bse_tables
	! File formats shared by the full and space-group optical BSE solvers.
	implicit none
	private
	public :: open_bse_tables,write_ipa_tables,write_bse_row
contains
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
