! The input that a saved BSE result depends on, kept in the file as a list (flag, value) and compared, flag by flag, when the
! file is used again: the matrix of BSE_HAM_SAVE= / BSE_HAM_READ= and the checkpoints of BSE_KPATH_CHECKPOINT=.
! A new flag that changes the bands or the kernel of the BSE has to be added to record_build. Not in the list: what does not
! change the result (threads, ranks) or only the spectrum made from it (CSHIFT, NESPEC, ...).
module bse_run_record

	implicit none
	private
	public :: run_record,record_build,record_compare,record_write,record_read,record_file_hash
	public :: record_append,record_check_file

	integer,parameter :: max_entries = 72

	type entry_t
		character(len=24) :: key = ''
		character(len=40) :: value = ''
		character(len=72) :: note = ''     ! name of a file: shown, not compared (value is the hash of its content)
	end type entry_t

	type run_record
		integer :: n = 0
		type(entry_t) :: e(max_entries)
	end type run_record

	character(len=8),parameter :: tail_magic = 'WTBREC01'

contains

	! optical: the matrix of the Q = 0 solvers, with the flags the q path does not have; layout: how the matrix is stored
	subroutine record_build(r,nbands,gwcor,optical,layout)

		use input_variables
		use hamiltonian_input_variables, only: scs,efermi
		implicit none

		type(run_record),intent(out) :: r
		integer,intent(in) :: nbands
		real,intent(in) :: gwcor(nbands)
		logical,intent(in) :: optical
		character(len=*),intent(in) :: layout
		integer(kind=8) :: h(2)
		logical :: thermal,exchange,average
		integer :: i

		thermal = temp /= 0.0
		exchange = bseff .and. bseffexch

		call add_text(r,'COULOMB_POT=',coultype)
		call add_real(r,'EDIEL=',ediel(2))
		call add_real(r,'EDIEL_T=',ediel(1))
		call add_real(r,'EDIEL_B=',ediel(3))
		call add_real(r,'EDIEL_Z=',ez)
		call add_real(r,'W_COUL=',w)
		call add_real(r,'R_0=',r0)
		call add_real(r,'LC=',lc)
		call add_real(r,'KTOL=',ktol)
		call add_real(r,'TPV_KAPPA=',tpv_kappa)
		call add_real(r,'TPV_QTF=',tpv_qtf)
		call add_real(r,'TPV_HWP=',tpv_hwp)
		call add_real(r,'TPV_THICKNESS=',tpv_thickness)
		call add_real(r,'TPV_ALPHA=',tpv_alpha)
		call add_logical(r,'TPV_CELLAVG=',tpv_cellavg)
		call add_int(r,'TPV_LAYERS=',tpv_layers)
		call add_real(r,'TPV_LAYERSEP=',tpv_layersep)
		call add_int(r,'NGX= (or RK=)',ngrid(1))
		call add_int(r,'NGY= (or RK=)',ngrid(2))
		call add_int(r,'NGZ= (or RK=)',ngrid(3))
		call add_real(r,'SHIFT_1=',mshift(1))
		call add_real(r,'SHIFT_2=',mshift(2))
		call add_real(r,'SHIFT_3=',mshift(3))
		call add_int(r,'NBANDSC=',nc)
		call add_int(r,'NBANDSV=',nv)
		call add_int(r,'NOCPF=',nocpf)
		call add_real(r,'FERMI_SHIFT=',fermishift)
		call add_real(r,'SPIN_EXC=',exc)
		call add_real(r,'MAG_X=',mag(1))
		call add_real(r,'MAG_Y=',mag(2))
		call add_real(r,'MAG_Z=',mag(3))
		call add_real(r,'TEMP=',temp)
		call add_text(r,'TA=',ta,thermal)
		call add_real(r,'ST=',st,thermal)
		call add_real(r,'PHAVG=',phavg,thermal)
		call add_text(r,'DFT=',dft)
		call add_text(r,'SYSDIM=',sysdim)
		call add_file(r,'PARAMS_FILE=',params,.true.)
		call add_real(r,'scissor (PARAMS_FILE)',scs)
		call add_real(r,'Fermi level (PARAMS_FILE)',efermi)
		call add_file(r,'BASIS_SET=',basisset,.true.)
		call add_file(r,'BSE_CENTER_FILE=',bsecenterfile,dft /= 'S' .and. len_trim(bsecenterfile) > 0)
		call add_logical(r,'BSE_FF=',bseff)
		call add_file(r,'BSE_FF_FILE=',bsefffile,bseff)
		call add_logical(r,'BSE_FF_EXCHANGE=',exchange)
		call add_real(r,'BSE_FF_ECUT=',bseffecut,exchange)
		h = 1
		do i=1,nbands
			call hash_words(size(transfer(gwcor(i),[0])),transfer(gwcor(i),[0]),h)
		end do
		if (any(gwcor /= 0.0)) then
			call add(r,'GW_COR= (GW correction)',hash_text(h),'gw_qp_energy_cor_avg.dat')
		else
			call add(r,'GW_COR= (GW correction)','not used','')
		end if

		if (optical) then
			average = bse_sym_average
			call add_int(r,'BSE_QFOLD=',bse_qfold)
			call add_logical(r,'BSE_CENTER_GRAD=',bsecentgrad)
			call add_logical(r,'BSE_SYM_AVERAGE=',average)
			call add_text(r,'BSE_SYM_GROUP=',bse_sym_group,average)
			call add_real(r,'BSE_SYM_TOL=',real(bse_sym_tol),average)
			call add_real(r,'BSE_SYM_HTOL=',real(bse_sym_htol),average)
			call add_text(r,'BSE_ALGO= (matrix)',layout)
		end if

	end subroutine record_build

	subroutine add(r,key,value,note)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key,value,note
		if (r%n == max_entries) error stop 'bse_run_record: increase max_entries'
		r%n = r%n+1
		r%e(r%n)%key = key
		r%e(r%n)%value = value
		r%e(r%n)%note = note
	end subroutine add

	subroutine add_text(r,key,x,used)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key,x
		logical,intent(in),optional :: used
		integer(kind=8) :: h(2)
		integer :: i
		if (present(used)) then
			if (.not. used) then
				call add(r,key,'not used','')
				return
			end if
		end if
		if (len_trim(x) <= 40) then
			call add(r,key,trim(adjustl(x)),'')
		else
			h = 1
			call hash_words(len_trim(x),[(iachar(x(i:i)),i=1,len_trim(x))],h)
			call add(r,key,hash_text(h),trim(adjustl(x)))
		end if
	end subroutine add_text

	subroutine add_int(r,key,x)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key
		integer,intent(in) :: x
		character(len=16) :: s
		write(s,'(I0)') x
		call add(r,key,s,'')
	end subroutine add_int

	subroutine add_logical(r,key,x)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key
		logical,intent(in) :: x
		call add(r,key,merge('T','F',x),'')
	end subroutine add_logical

	! all the digits of a single precision number, in one format for every compiler
	subroutine add_real(r,key,x,used)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key
		real,intent(in) :: x
		logical,intent(in),optional :: used
		character(len=16) :: s
		write(s,'(ES16.8E2)') merge(0.0,x,x == 0.0)
		if (present(used)) then
			if (.not. used) s = 'not used'
		end if
		call add(r,key,adjustl(s),'')
	end subroutine add_real

	subroutine add_file(r,key,filename,used)
		type(run_record),intent(inout) :: r
		character(len=*),intent(in) :: key,filename
		logical,intent(in) :: used
		if (used) then
			call add(r,key,hash_text(record_file_hash(filename)),filename)
		else
			call add(r,key,'not used','')
		end if
	end subroutine add_file

	function hash_text(h) result(s)
		integer(kind=8),intent(in) :: h(2)
		character(len=16) :: s
		write(s,'(2Z8.8)') h
	end function hash_text

	! ndiff: the flags with another value, one line each on the units of the list. A flag only one of the two sides knows (the file
	! is of another version of wtb.x) is not a difference; with unknown = T these are listed instead, as a warning
	subroutine record_compare(saved,now,ndiff,units,unknown)

		type(run_record),intent(in) :: saved,now
		integer,intent(out) :: ndiff
		integer,intent(in) :: units(:)
		logical,intent(in),optional :: unknown
		logical :: list_unknown
		integer :: i,j

		list_unknown = .false.
		if (present(unknown)) list_unknown = unknown
		ndiff = 0
		do i=1,now%n
			j = find(saved,now%e(i)%key)
			if (j == 0) then
				if (list_unknown) call line('WARNING: '//now%e(i)%key,'not in the file, not checked',shown(now%e(i)))
			else if (.not. list_unknown .and. saved%e(j)%value /= now%e(i)%value) then
				call line(now%e(i)%key,shown(saved%e(j)),shown(now%e(i)))
			end if
		end do
		if (.not. list_unknown) return
		do j=1,saved%n
			if (find(now,saved%e(j)%key) == 0) call line('WARNING: '//saved%e(j)%key,shown(saved%e(j)),'unknown to this wtb.x')
		end do

	contains

		subroutine line(key,a,b)
			character(len=*),intent(in) :: key,a,b
			integer :: iu
			ndiff = ndiff+1
			do iu=1,size(units)
				write(units(iu),'(7A)') '   ',key,'  saved: ',trim(a),'   now: ',trim(b)
			end do
		end subroutine line

	end subroutine record_compare

	integer function find(r,key)
		type(run_record),intent(in) :: r
		character(len=*),intent(in) :: key
		do find=1,r%n
			if (r%e(find)%key == key) return
		end do
		find = 0
	end function find

	! the value as the user would write it; for a file its name and the start of the hash of the content
	function shown(e) result(s)
		type(entry_t),intent(in) :: e
		character(len=96) :: s
		real :: x
		integer :: ios
		if (len_trim(e%note) > 0) then
			s = trim(e%note)//' (content '//e%value(1:8)//')'
			return
		end if
		s = e%value
		if (index(e%value,'E+') == 0 .and. index(e%value,'E-') == 0) return
		read(e%value,*,iostat=ios) x
		if (ios /= 0) return
		if (x == 0.0 .or. (abs(x) >= 1.0e-3 .and. abs(x) < 1.0e5)) write(s,'(F0.6)') x
		if (s(1:1) == '.') s = '0'//s(1:95)
		if (s(1:2) == '-.') s = '-0'//s(2:95)
	end function shown

	subroutine record_write(unit,r,ios)
		integer,intent(in) :: unit
		type(run_record),intent(in) :: r
		integer,intent(out) :: ios
		integer :: i
		write(unit,iostat=ios) tail_magic,r%n
		do i=1,r%n
			if (ios == 0) write(unit,iostat=ios) r%e(i)%key,r%e(i)%value,r%e(i)%note
		end do
	end subroutine record_write

	subroutine record_read(unit,r,ios)
		integer,intent(in) :: unit
		type(run_record),intent(out) :: r
		integer,intent(out) :: ios
		character(len=8) :: magic
		integer :: i
		read(unit,iostat=ios) magic,r%n
		if (ios == 0 .and. magic /= tail_magic) ios = 1
		if (ios == 0) then
			if (r%n < 0 .or. r%n > max_entries) ios = 1
		end if
		if (ios /= 0) then
			r%n = 0
			return
		end if
		do i=1,r%n
			if (ios == 0) read(unit,iostat=ios) r%e(i)%key,r%e(i)%value,r%e(i)%note
		end do
	end subroutine record_read

	! BSE_HAM_SAVE: the list and the band states go after the matrix, written (serial or MPI-IO) by bse_hamiltonian_write*; one
	! process only. The matrix is in the basis of these states: their phases, and the mixing of degenerate ones, change with the
	! compiler and the machine, so the run that reads the matrix has to use them and not its own.
	subroutine record_append(filename,r,nocpk,vector,ok)
		character(len=*),intent(in) :: filename
		type(run_record),intent(in) :: r
		integer,intent(in) :: nocpk(:)
		complex,intent(in) :: vector(:,:,:)
		logical,intent(out) :: ok
		integer :: unit,ios,k
		open(newunit=unit,file=trim(filename),status='old',access='stream',form='unformatted',action='readwrite', &
			position='append',iostat=ios)
		if (ios == 0) call record_write(unit,r,ios)
		if (ios == 0) write(unit,iostat=ios) shape(vector),nocpk
		do k=1,size(vector,3)
			if (ios == 0) write(unit,iostat=ios) vector(:,:,k)
		end do
		if (ios == 0) close(unit,iostat=ios)
		ok = ios == 0
	end subroutine record_append

	! BSE_HAM_READ, one process: is the matrix of this file that of the present input? If not (ok = F), says why on the screen and
	! in the log. has_states: vector now holds the band states of the file. A file of an earlier version (version 2) has neither
	! the input nor the states: it is used, with a warning.
	subroutine record_check_file(filename,now,logunit,nocpk,vector,has_states,ok)

		use iso_fortran_env, only: output_unit
		character(len=*),intent(in) :: filename
		type(run_record),intent(in) :: now
		integer,intent(in) :: logunit
		integer,intent(in) :: nocpk(:)
		complex,intent(inout) :: vector(:,:,:)
		logical,intent(out) :: has_states,ok
		type(run_record) :: saved
		character(len=8) :: magic
		character(len=1) :: before
		integer :: unit,ios,version,metadata(3),ndiff,dims(3),k
		integer :: saved_nocpk(size(nocpk))
		complex :: element

		ok = .false.
		has_states = .false.
		open(newunit=unit,file=trim(filename),status='old',access='stream',form='unformatted',action='read',iostat=ios)
		if (ios /= 0) then
			call say('BSE_HAM_READ: unable to open '//trim(filename))
			return
		end if
		read(unit,iostat=ios) magic,version,metadata
		if (ios /= 0 .or. magic /= 'WTBSEH02' .or. (version /= 2 .and. version /= 3)) then
			call say('BSE_HAM_READ: '//trim(filename)//' is not a BSE Hamiltonian of BSE_HAM_SAVE=')
			close(unit)
			return
		end if
		if (version == 2) then
			call say('WARNING: BSE_HAM_READ: '//trim(filename)//' is of an earlier version of wtb.x and does not hold the input it')
			call say('was made with. It is used without any check: the flags must be those of the run that saved it, and the spectrum')
			call say('is right only with the same executable and machine (the band states are not in the file).')
			close(unit)
			ok = .true.
			return
		end if

		! the last byte of the matrix, to stand at the start of the list
		read(unit,pos=24_8+int(metadata(1),8)**2*storage_size(element)/8,iostat=ios) before
		if (ios == 0) call record_read(unit,saved,ios)
		if (ios == 0) then
			call record_compare(saved,now,ndiff,[integer ::])
			if (ndiff > 0) then
				call say('BSE_HAM_READ: '//trim(filename)//' was made with another input:')
				call record_compare(saved,now,ndiff,[output_unit,logunit])
				call say('Set these flags as they were saved, or make the matrix again with BSE_HAM_SAVE= T.')
				close(unit)
				return
			end if
			call record_compare(saved,now,ndiff,[output_unit,logunit],.true.)
			read(unit,iostat=ios) dims
		end if
		if (ios == 0) then
			if (any(dims /= shape(vector))) ios = 1
		end if
		if (ios == 0) read(unit,iostat=ios) saved_nocpk
		if (ios == 0) then
			if (any(saved_nocpk /= nocpk)) then
				call say('BSE_HAM_READ: the number of occupied bands of some k points is not that of '//trim(filename))
				close(unit)
				return
			end if
		end if
		do k=1,size(vector,3)
			if (ios == 0) read(unit,iostat=ios) vector(:,:,k)
		end do
		close(unit)
		if (ios /= 0) then
			call say('BSE_HAM_READ: '//trim(filename)//' is incomplete. Make it again with BSE_HAM_SAVE= T.')
			return
		end if
		has_states = .true.
		ok = .true.

	contains

		subroutine say(text)
			character(len=*),intent(in) :: text
			write(output_unit,'(2A)') ' ',text
			write(logunit,'(2A)') ' ',text
			flush(output_unit)
			flush(logunit)
		end subroutine say

	end subroutine record_check_file

	! hash of the content of a file, not of its name or date
	function record_file_hash(filename) result(h)

		use iso_fortran_env, only: int8
		character(len=*),intent(in) :: filename
		integer(kind=8) :: h(2)
		integer,parameter :: block_words = 262144
		integer,allocatable :: words(:)
		integer(int8) :: tail(4)
		integer(kind=8) :: nbytes,left
		integer :: unit,ios,n

		h = 1
		open(newunit=unit,file=trim(filename),status='old',access='stream',form='unformatted',action='read',iostat=ios)
		if (ios /= 0) then
			write(*,*) 'BSE_HAM_SAVE= / BSE_HAM_READ= / BSE_KPATH_CHECKPOINT=: unable to read ',trim(filename)
			error stop 'bse_run_record'
		end if
		inquire(unit=unit,size=nbytes)
		allocate(words(block_words))
		left = nbytes/4
		do while (left > 0)
			n = int(min(left,int(block_words,kind=8)))
			read(unit,iostat=ios) words(1:n)
			if (ios /= 0) error stop 'bse_run_record: error reading an input file'
			call hash_words(n,words,h)
			left = left-n
		end do
		tail = 0
		n = int(mod(nbytes,4_8))
		if (n > 0) read(unit,iostat=ios) tail(1:n)
		close(unit)
		words(1:3) = [transfer(tail,0),int(mod(nbytes,2147483647_8)),int(nbytes/2147483647_8)]
		call hash_words(3,words,h)

	end function record_file_hash

	! two polynomial hashes modulo 2^31-1: the products stay below 2^63
	subroutine hash_words(n,words,h)
		integer,intent(in) :: n
		integer,intent(in) :: words(n)
		integer(kind=8),intent(inout) :: h(2)
		integer(kind=8),parameter :: p = 2147483647_8
		integer(kind=8) :: word
		integer :: i
		do i=1,n
			word = int(words(i),kind=8)+2147483648_8
			h(1) = mod(h(1)*1103515245_8+word,p)
			h(2) = mod(h(2)*1566083941_8+word,p)
		end do
	end subroutine hash_words

end module bse_run_record
