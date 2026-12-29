subroutine bse_hamiltonian_memory_report(unit,label,nrows,ncols)

	implicit none

	integer,intent(in) :: unit,nrows,ncols
	character(len=*),intent(in) :: label
	integer(kind=8) :: elements,bytes
	real(kind=8) :: mib,gib

	elements = int(nrows,kind=8)*int(ncols,kind=8)
	bytes = 8_8*elements
	mib = real(bytes,kind=8)/(1024.0d0*1024.0d0)
	gib = mib/1024.0d0

	write(unit,*) 'BSE Hamiltonian memory estimate before allocation:'
	write(unit,*) 'storage:',trim(label)
	write(unit,*) 'dimensions:',nrows,'x',ncols,'complex(single) elements:',elements
	write(unit,"(A,F12.3,A,F12.3,A)") 'memory:',mib,' MiB  (',gib,' GiB)'
	call flush(unit)
	if (unit /= 6) then
		write(6,*) 'BSE Hamiltonian memory estimate before allocation:'
		write(6,*) 'storage:',trim(label)
		write(6,*) 'dimensions:',nrows,'x',ncols,'complex(single) elements:',elements
		write(6,"(A,F12.3,A,F12.3,A)") 'memory:',mib,' MiB  (',gib,' GiB)'
		call flush(6)
	end if

end subroutine bse_hamiltonian_memory_report

subroutine bse_hamiltonian_memory_report_real(unit,label,nrows,ncols)

	! the same for the real symmetric matrix of BSE_REAL= T (real single precision, 4 bytes per element)

	implicit none

	integer,intent(in) :: unit,nrows,ncols
	character(len=*),intent(in) :: label
	integer(kind=8) :: elements,bytes
	real(kind=8) :: mib,gib

	elements = int(nrows,kind=8)*int(ncols,kind=8)
	bytes = 4_8*elements
	mib = real(bytes,kind=8)/(1024.0d0*1024.0d0)
	gib = mib/1024.0d0

	write(unit,*) 'BSE Hamiltonian memory estimate before allocation:'
	write(unit,*) 'storage:',trim(label)
	write(unit,*) 'dimensions:',nrows,'x',ncols,'real(single) elements:',elements
	write(unit,"(A,F12.3,A,F12.3,A)") 'memory:',mib,' MiB  (',gib,' GiB)'
	call flush(unit)
	if (unit /= 6) then
		write(6,*) 'BSE Hamiltonian memory estimate before allocation:'
		write(6,*) 'storage:',trim(label)
		write(6,*) 'dimensions:',nrows,'x',ncols,'real(single) elements:',elements
		write(6,"(A,F12.3,A,F12.3,A)") 'memory:',mib,' MiB  (',gib,' GiB)'
		call flush(6)
	end if

end subroutine bse_hamiltonian_memory_report_real

subroutine bse_hamiltonian_write(filename,metadata,nrows,ncols,hbse,ok)

	implicit none

	character(len=*),intent(in) :: filename
	integer,dimension(3),intent(in) :: metadata
	integer,intent(in) :: nrows,ncols
	complex,intent(in) :: hbse(nrows,ncols)
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBSEH02'
	integer,parameter :: format_version = 3
	integer :: unit,io_status

	ok = .false.
	open(newunit=unit,file=trim(filename),status='replace',access='stream', &
	     form='unformatted',action='write',iostat=io_status)
	if (io_status /= 0) return

	write(unit,iostat=io_status) magic,format_version,metadata
	if (io_status == 0) write(unit,iostat=io_status) hbse
	close(unit)
	ok = (io_status == 0)

end subroutine bse_hamiltonian_write


subroutine bse_hamiltonian_read(filename,metadata,nrows,ncols,hbse,ok)

	implicit none

	character(len=*),intent(in) :: filename
	integer,dimension(3),intent(in) :: metadata
	integer,intent(in) :: nrows,ncols
	complex,intent(out) :: hbse(nrows,ncols)
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBSEH02'
	integer,parameter :: format_version = 3
	character(len=8) :: file_magic
	integer :: unit,io_status,file_version,file_metadata(3)

	ok = .false.
	open(newunit=unit,file=trim(filename),status='old',access='stream', &
	     form='unformatted',action='read',iostat=io_status)
	if (io_status /= 0) return

	read(unit,iostat=io_status) file_magic,file_version,file_metadata
	if (io_status /= 0) then
		close(unit)
		return
	end if

	if (file_magic /= magic .or. (file_version /= format_version .and. file_version /= 2) .or. &
	    any(file_metadata /= metadata)) then
		close(unit)
		return
	end if

	read(unit,iostat=io_status) hbse
	close(unit)
	ok = (io_status == 0)

end subroutine bse_hamiltonian_read


subroutine bse_kpath_checkpoint_write(filename,iq,dimbse,qpoint,record,xhash,eigenvalues,ok)

	use bse_run_record, only: run_record,record_write
	implicit none

	character(len=*),intent(in) :: filename
	integer,intent(in) :: iq,dimbse
	real,intent(in) :: qpoint(4),eigenvalues(dimbse)
	type(run_record),intent(in) :: record
	integer(kind=8),intent(in) :: xhash(2)
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBQP001'
	integer,parameter :: format_version = 3
	integer :: unit,io_status
	character(len=320) :: temporary_filename

	ok = .false.
	temporary_filename = trim(filename)//'.tmp'
	open(newunit=unit,file=trim(temporary_filename),status='replace',access='stream', &
	     form='unformatted',action='write',iostat=io_status)
	if (io_status /= 0) return

	write(unit,iostat=io_status) magic,format_version,iq,dimbse,qpoint,xhash
	if (io_status == 0) call record_write(unit,record,io_status)
	if (io_status == 0) write(unit,iostat=io_status) eigenvalues
	close(unit,iostat=io_status)
	if (io_status /= 0) return

	call bse_kpath_checkpoint_replace(temporary_filename,filename,ok)

end subroutine bse_kpath_checkpoint_write


! ok: eigenvalues hold the energies of this Q for the present input (record; xhash: exchange form factors of this Q)
subroutine bse_kpath_checkpoint_read(filename,iq,dimbse,qpoint,record,xhash,eigenvalues,ok)

	use bse_run_record, only: run_record,record_read,record_compare
	implicit none

	character(len=*),intent(in) :: filename
	integer,intent(in) :: iq,dimbse
	real,intent(in) :: qpoint(4)
	real,intent(out) :: eigenvalues(dimbse)
	type(run_record),intent(in) :: record
	integer(kind=8),intent(in) :: xhash(2)
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBQP001'
	integer,parameter :: format_version = 3
	character(len=8) :: file_magic
	integer :: unit,io_status,file_version,file_iq,file_dimbse
	integer :: ndiff
	type(run_record) :: saved
	real :: file_qpoint(4)
	integer(kind=8) :: file_xhash(2),old_hash(2)
	real,allocatable :: file_eigenvalues(:)

	ok = .false.
	open(newunit=unit,file=trim(filename),status='old',access='stream', &
	     form='unformatted',action='read',iostat=io_status)
	if (io_status /= 0) return

	read(unit,iostat=io_status) file_magic,file_version,file_iq,file_dimbse,file_qpoint
	if (io_status /= 0 .or. file_magic /= magic .or. file_version < 1 .or. file_version > format_version .or. &
	    file_iq /= iq .or. file_dimbse /= dimbse .or. maxval(abs(file_qpoint-qpoint)) > 1.0e-6) then
		close(unit)
		return
	end if

	! versions 1 and 2 do not hold the input: used as they are (bse_kpath_checkpoint_scan gives the warning)
	file_xhash = xhash
	if (file_version == 2) read(unit,iostat=io_status) old_hash
	if (file_version == 3) then
		read(unit,iostat=io_status) file_xhash
		if (io_status == 0) call record_read(unit,saved,io_status)
		if (io_status == 0) then
			call record_compare(saved,record,ndiff,[integer ::])
			if (ndiff > 0) io_status = 1
		end if
	end if
	if (io_status /= 0) then
		close(unit)
		return
	end if
	if (any(file_xhash /= xhash)) then
		write(*,'(A,I0,A)') ' BSE_KPATH_CHECKPOINT: the exchange form factors of Q ',iq,' (BSE_FF_FILE.x*) changed: recalculated'
		close(unit)
		return
	end if

	allocate(file_eigenvalues(dimbse),stat=io_status)
	if (io_status /= 0) then
		close(unit)
		return
	end if
	read(unit,iostat=io_status) file_eigenvalues
	close(unit)
	if (io_status == 0) eigenvalues = file_eigenvalues
	deallocate(file_eigenvalues)
	ok = (io_status == 0)

end subroutine bse_kpath_checkpoint_read



! before the q loop, by one process: tells which checkpoints of the folder cannot be used, and why
subroutine bse_kpath_checkpoint_scan(prefix,nqpath,dimbse,qpoints,record,logunit)

	use iso_fortran_env, only: output_unit
	use bse_run_record, only: run_record,record_read,record_compare
	implicit none

	character(len=*),intent(in) :: prefix
	integer,intent(in) :: nqpath,dimbse,logunit
	real,intent(in) :: qpoints(nqpath,4)
	type(run_record),intent(in) :: record
	type(run_record) :: saved,first
	character(len=8) :: magic,label
	integer :: unit,io_status,file_version,head(2),i,iu,ndiff,nother,nold,nmoved,units(2)
	integer(kind=8) :: xhash(2)
	real :: q(4)

	nother = 0
	nold = 0
	nmoved = 0
	do i=1,nqpath
		write(label,'(I8.8)') i
		open(newunit=unit,file=trim(prefix)//'_q'//label//'.bin',status='old',access='stream', &
		     form='unformatted',action='read',iostat=io_status)
		if (io_status /= 0) cycle
		read(unit,iostat=io_status) magic,file_version,head,q
		if (io_status == 0 .and. magic == 'WTBQP001') then
			ndiff = 0
			if (file_version == 3) then
				read(unit,iostat=io_status) xhash
				if (io_status == 0) call record_read(unit,saved,io_status)
				if (io_status == 0) call record_compare(saved,record,ndiff,[integer ::])
			end if
			if (ndiff > 0) then
				if (nother == 0) first = saved
				nother = nother+1
			else if (head(2) /= dimbse .or. maxval(abs(q-qpoints(i,:))) > 1.0e-6) then
				nmoved = nmoved+1
			else if (file_version < 3) then
				nold = nold+1
			end if
		end if
		close(unit)
	end do

	units = [output_unit,logunit]
	do iu=1,2
		if (nother > 0) then
			write(units(iu),'(A,I0,A)') ' BSE_KPATH_CHECKPOINT: ',nother, &
				' checkpoints were made with another input and are recalculated:'
			call record_compare(first,record,ndiff,units(iu:iu))
		end if
		if (nold > 0) write(units(iu),'(A,I0,A)') ' WARNING: BSE_KPATH_CHECKPOINT: ',nold, &
			' checkpoints of an earlier version of wtb.x, without the input they were made with, are used unchecked'
		if (nmoved > 0) write(units(iu),'(A,I0,A)') ' BSE_KPATH_CHECKPOINT: ',nmoved, &
			' checkpoints are of another list of Q (KPATH_BSE=) or matrix size and are recalculated'
		flush(units(iu))
	end do

end subroutine bse_kpath_checkpoint_scan


subroutine bse_kpath_checkpoint_replace(source,destination,ok)

	use iso_c_binding, only: c_char,c_int,c_null_char
	implicit none

	character(len=*),intent(in) :: source,destination
	logical,intent(out) :: ok
	character(kind=c_char),allocatable :: source_c(:),destination_c(:)
	integer :: i,source_length,destination_length
	integer(c_int) :: rename_status

	interface
		function c_rename(old_name,new_name) bind(C,name='rename') result(status)
			import :: c_char,c_int
			character(kind=c_char),intent(in) :: old_name(*),new_name(*)
			integer(c_int) :: status
		end function c_rename
	end interface

	ok = .false.
	source_length = len_trim(source)
	destination_length = len_trim(destination)
	if (source_length == 0 .or. destination_length == 0) return

	allocate(source_c(source_length+1),destination_c(destination_length+1))
	do i=1,source_length
		source_c(i) = achar(iachar(source(i:i)),kind=c_char)
	end do
	do i=1,destination_length
		destination_c(i) = achar(iachar(destination(i:i)),kind=c_char)
	end do
	source_c(source_length+1) = c_null_char
	destination_c(destination_length+1) = c_null_char

	rename_status = c_rename(source_c,destination_c)
	ok = (rename_status == 0_c_int)

end subroutine bse_kpath_checkpoint_replace


subroutine ipa_kblock(nranks,rank,nk,kfirst,klast)

	implicit none

	integer,intent(in) :: nranks,rank,nk
	integer,intent(out) :: kfirst,klast
	integer :: base,extra

	! Block of consecutive k points (kfirst..klast, 1-based; empty when klast < kfirst) that rank (0-based) of nranks
	! takes in the independent-particle stage: nk/nranks points each, the first mod(nk,nranks) ranks one more.
	! Consecutive blocks keep the eigenvectors vector(:,:,k) and the transitions of those k points contiguous, which is
	! what ipa_share_kblocks_* below send.
	base = nk/nranks
	extra = mod(nk,nranks)
	kfirst = rank*base+min(rank,extra)+1
	klast = kfirst+base-1
	if (rank < extra) klast = klast+1

end subroutine ipa_kblock


#ifdef MPI
subroutine ipa_share_kblocks_complex(values,per_k,nk,comm,mpierror,block_elements)

	use mpi
	implicit none

	complex :: values(*)
	integer,intent(in) :: per_k,nk,comm,block_elements
	integer,intent(out) :: mpierror
	integer :: nranks,r,k1,k2
	integer(kind=8) :: first,nelem

	! values holds per_k complex numbers for each of nk k points (k slowest). Every rank has filled its own block of k
	! points, as ipa_kblock gives it; on return all ranks hold all of them. One broadcast per block, sent in pieces of
	! block_elements (no MPI count above the default integer), the rank that owns the block being the root.
	mpierror=MPI_SUCCESS
	call MPI_COMM_SIZE(comm,nranks,mpierror)
	if (mpierror /= MPI_SUCCESS) return
	do r=0,nranks-1
		call ipa_kblock(nranks,r,nk,k1,k2)
		if (k2 < k1) cycle
		first=int(k1-1,kind=8)*int(per_k,kind=8)+1_8
		nelem=int(k2-k1+1,kind=8)*int(per_k,kind=8)
		call bse_mpi_bcast_complex_blocks(values(first),nelem,r,comm,mpierror,block_elements)
		if (mpierror /= MPI_SUCCESS) return
	end do

end subroutine ipa_share_kblocks_complex


subroutine ipa_share_klist_complex(values,per_k,nk,nrep,reps,comm,mpierror,block_elements)
	! Each rank owns a consecutive range of positions in reps, but the
	! coefficients are already stored at their full-mesh indices. Send only
	! these columns, coalescing consecutive k without a second packed copy.
	use mpi
	implicit none
	complex :: values(*)
	integer(8),intent(in) :: per_k
	integer,intent(in) :: nk,nrep,reps(nrep),comm,block_elements
	integer,intent(out) :: mpierror
	integer :: nranks,r,k1,k2,i,j
	integer(8) :: first,nelem

	call MPI_Comm_size(comm,nranks,mpierror)
	if (mpierror/=MPI_SUCCESS) return
	if (any(reps<1).or.any(reps>nk).or.per_k<=0) then
		mpierror=MPI_ERR_ARG
		return
	end if
	do r=0,nranks-1
		call ipa_kblock(nranks,r,nrep,k1,k2)
		i=k1
		do while (i<=k2)
			j=i
			do while (j<k2)
				if (reps(j+1)/=reps(j)+1) exit
				j=j+1
			end do
			first=int(reps(i)-1,8)*per_k+1
			nelem=int(j-i+1,8)*per_k
			call bse_mpi_bcast_complex_blocks(values(first),nelem,r,comm,mpierror,block_elements)
			if (mpierror/=MPI_SUCCESS) return
			i=j+1
		end do
	end do
end subroutine ipa_share_klist_complex


subroutine ipa_share_kblocks_real(values,per_k,nk,comm,mpierror,block_elements)

	use mpi
	implicit none

	real :: values(*)
	integer,intent(in) :: per_k,nk,comm,block_elements
	integer,intent(out) :: mpierror
	integer :: nranks,r,k1,k2
	integer(kind=8) :: first,nelem

	! ipa_share_kblocks_complex for real numbers: values(per_k,nk)
	mpierror=MPI_SUCCESS
	call MPI_COMM_SIZE(comm,nranks,mpierror)
	if (mpierror /= MPI_SUCCESS) return
	do r=0,nranks-1
		call ipa_kblock(nranks,r,nk,k1,k2)
		if (k2 < k1) cycle
		first=int(k1-1,kind=8)*int(per_k,kind=8)+1_8
		nelem=int(k2-k1+1,kind=8)*int(per_k,kind=8)
		call bse_mpi_bcast_real_blocks(values(first),nelem,r,comm,mpierror,block_elements)
		if (mpierror /= MPI_SUCCESS) return
	end do

end subroutine ipa_share_kblocks_real


subroutine ipa_share_kblocks_integer(values,nk,comm,mpierror)

	use mpi
	implicit none

	integer :: values(*)
	integer,intent(in) :: nk,comm
	integer,intent(out) :: mpierror
	integer :: nranks,r,k1,k2

	! ipa_share_kblocks_complex for one default integer per k point (nk of them, far below the MPI count limit)
	mpierror=MPI_SUCCESS
	call MPI_COMM_SIZE(comm,nranks,mpierror)
	if (mpierror /= MPI_SUCCESS) return
	do r=0,nranks-1
		call ipa_kblock(nranks,r,nk,k1,k2)
		if (k2 < k1) cycle
		call MPI_BCAST(values(k1),k2-k1+1,MPI_INTEGER,r,comm,mpierror)
		if (mpierror /= MPI_SUCCESS) return
	end do

end subroutine ipa_share_kblocks_integer


subroutine bse_hamiltonian_write_parallel(filename,metadata,dimbse,hbse,locr,locc,lld, &
									  mb,nb,nprow,npcol,myrow,mycol,comm,ok)

	use mpi
	implicit none

	character(len=*),intent(in) :: filename
	integer,dimension(3),intent(in) :: metadata
	integer,intent(in) :: dimbse,locr,locc,lld,mb,nb,nprow,npcol,myrow,mycol,comm
	complex,intent(in) :: hbse(lld,max(1,locc))
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBSEH02'
	integer,parameter :: format_version = 3
	integer :: file_handle,filetype,io_status,mpi_ierr,status(MPI_STATUS_SIZE)
	integer :: char_bytes,integer_bytes,complex_bytes,darray_rank
	integer :: gsizes(2),distribs(2),dargs(2),psizes(2)
	integer(kind=MPI_OFFSET_KIND) :: header_bytes,file_bytes
	integer,parameter :: bse_mpi_block_elements=16777216

	ok = .false.
	call MPI_Type_size(MPI_CHARACTER,char_bytes,mpi_ierr)
	call MPI_Type_size(MPI_INTEGER,integer_bytes,mpi_ierr)
	call MPI_Type_size(MPI_COMPLEX,complex_bytes,mpi_ierr)
	if (mpi_ierr /= MPI_SUCCESS) return

	header_bytes = int(8*char_bytes + 4*integer_bytes,MPI_OFFSET_KIND)
	file_bytes = header_bytes + int(dimbse,MPI_OFFSET_KIND)*int(dimbse,MPI_OFFSET_KIND)* &
		     int(complex_bytes,MPI_OFFSET_KIND)

	call MPI_File_open(comm,trim(filename),MPI_MODE_CREATE+MPI_MODE_WRONLY,MPI_INFO_NULL,file_handle,io_status)
	if (io_status /= MPI_SUCCESS) return
	call MPI_File_set_size(file_handle,file_bytes,io_status)
	if (io_status /= MPI_SUCCESS) then
		call MPI_File_close(file_handle,io_status)
		return
	end if

	if (myrow == 0 .and. mycol == 0) then
		call MPI_File_write_at(file_handle,0_MPI_OFFSET_KIND,magic,8,MPI_CHARACTER,status,io_status)
		if (io_status == MPI_SUCCESS) then
			call MPI_File_write_at(file_handle,int(8*char_bytes,MPI_OFFSET_KIND),format_version,1,MPI_INTEGER,status,io_status)
		end if
		if (io_status == MPI_SUCCESS) then
			call MPI_File_write_at(file_handle,int(8*char_bytes+integer_bytes,MPI_OFFSET_KIND), &
							   metadata,3,MPI_INTEGER,status,io_status)
		end if
	end if
	call MPI_Bcast(io_status,1,MPI_INTEGER,0,comm,mpi_ierr)
	if (io_status /= MPI_SUCCESS .or. mpi_ierr /= MPI_SUCCESS) then
		call MPI_File_close(file_handle,mpi_ierr)
		return
	end if

	gsizes = (/ dimbse,dimbse /)
	distribs = (/ MPI_DISTRIBUTE_CYCLIC,MPI_DISTRIBUTE_CYCLIC /)
	dargs = (/ mb,nb /)
	psizes = (/ nprow,npcol /)
	darray_rank = myrow*npcol + mycol
	filetype = MPI_DATATYPE_NULL
	call MPI_Type_create_darray(nprow*npcol,darray_rank,2,gsizes,distribs,dargs,psizes, &
						   MPI_ORDER_FORTRAN,MPI_COMPLEX,filetype,io_status)
	if (io_status == MPI_SUCCESS) call MPI_Type_commit(filetype,io_status)
	if (io_status == MPI_SUCCESS) then
		call MPI_File_set_view(file_handle,header_bytes,MPI_COMPLEX,filetype,'native',MPI_INFO_NULL,io_status)
	end if
	if (io_status == MPI_SUCCESS) then
		call bse_mpi_file_write_all_complex_blocks(file_handle,hbse, &
			int(locr,kind=8)*int(locc,kind=8),comm,bse_mpi_block_elements,io_status)
	end if
	if (filetype /= MPI_DATATYPE_NULL) then
		call MPI_Type_free(filetype,mpi_ierr)
		if (io_status == MPI_SUCCESS .and. mpi_ierr /= MPI_SUCCESS) io_status = mpi_ierr
	end if
	call MPI_File_close(file_handle,mpi_ierr)
	if (io_status == MPI_SUCCESS .and. mpi_ierr /= MPI_SUCCESS) io_status = mpi_ierr
	ok = (io_status == MPI_SUCCESS)

end subroutine bse_hamiltonian_write_parallel


subroutine bse_hamiltonian_read_parallel(filename,metadata,dimbse,hbse,locr,locc,lld, &
									 mb,nb,nprow,npcol,myrow,mycol,comm,ok)

	use mpi
	implicit none

	character(len=*),intent(in) :: filename
	integer,dimension(3),intent(in) :: metadata
	integer,intent(in) :: dimbse,locr,locc,lld,mb,nb,nprow,npcol,myrow,mycol,comm
	complex,intent(out) :: hbse(lld,max(1,locc))
	logical,intent(out) :: ok
	character(len=8),parameter :: magic = 'WTBSEH02'
	integer,parameter :: format_version = 3
	character(len=8) :: file_magic
	integer :: file_handle,filetype,io_status,mpi_ierr,status(MPI_STATUS_SIZE)
	integer :: char_bytes,integer_bytes,complex_bytes,darray_rank,file_version,file_metadata(3)
	integer :: gsizes(2),distribs(2),dargs(2),psizes(2)
	integer(kind=MPI_OFFSET_KIND) :: header_bytes,file_bytes,actual_file_bytes
	logical :: header_ok
	integer,parameter :: bse_mpi_block_elements=16777216

	ok = .false.
	call MPI_Type_size(MPI_CHARACTER,char_bytes,mpi_ierr)
	call MPI_Type_size(MPI_INTEGER,integer_bytes,mpi_ierr)
	call MPI_Type_size(MPI_COMPLEX,complex_bytes,mpi_ierr)
	if (mpi_ierr /= MPI_SUCCESS) return

	header_bytes = int(8*char_bytes + 4*integer_bytes,MPI_OFFSET_KIND)
	file_bytes = header_bytes + int(dimbse,MPI_OFFSET_KIND)*int(dimbse,MPI_OFFSET_KIND)* &
		     int(complex_bytes,MPI_OFFSET_KIND)

	call MPI_File_open(comm,trim(filename),MPI_MODE_RDONLY,MPI_INFO_NULL,file_handle,io_status)
	if (io_status /= MPI_SUCCESS) return

	header_ok = .true.
	if (myrow == 0 .and. mycol == 0) then
		call MPI_File_read_at(file_handle,0_MPI_OFFSET_KIND,file_magic,8,MPI_CHARACTER,status,io_status)
		if (io_status == MPI_SUCCESS) then
			call MPI_File_read_at(file_handle,int(8*char_bytes,MPI_OFFSET_KIND),file_version,1,MPI_INTEGER,status,io_status)
		end if
		if (io_status == MPI_SUCCESS) then
			call MPI_File_read_at(file_handle,int(8*char_bytes+integer_bytes,MPI_OFFSET_KIND), &
							  file_metadata,3,MPI_INTEGER,status,io_status)
		end if
		if (io_status == MPI_SUCCESS) call MPI_File_get_size(file_handle,actual_file_bytes,io_status)
		if (io_status /= MPI_SUCCESS .or. file_magic /= magic .or. (file_version /= format_version .and. file_version /= 2) .or. &
		    any(file_metadata /= metadata) .or. actual_file_bytes < file_bytes) header_ok = .false.
	end if
	call MPI_Bcast(header_ok,1,MPI_LOGICAL,0,comm,mpi_ierr)
	if (.not. header_ok .or. mpi_ierr /= MPI_SUCCESS) then
		call MPI_File_close(file_handle,mpi_ierr)
		return
	end if

	gsizes = (/ dimbse,dimbse /)
	distribs = (/ MPI_DISTRIBUTE_CYCLIC,MPI_DISTRIBUTE_CYCLIC /)
	dargs = (/ mb,nb /)
	psizes = (/ nprow,npcol /)
	darray_rank = myrow*npcol + mycol
	filetype = MPI_DATATYPE_NULL
	call MPI_Type_create_darray(nprow*npcol,darray_rank,2,gsizes,distribs,dargs,psizes, &
						   MPI_ORDER_FORTRAN,MPI_COMPLEX,filetype,io_status)
	if (io_status == MPI_SUCCESS) call MPI_Type_commit(filetype,io_status)
	if (io_status == MPI_SUCCESS) then
		call MPI_File_set_view(file_handle,header_bytes,MPI_COMPLEX,filetype,'native',MPI_INFO_NULL,io_status)
	end if
	if (io_status == MPI_SUCCESS) then
		call bse_mpi_file_read_all_complex_blocks(file_handle,hbse, &
			int(locr,kind=8)*int(locc,kind=8),comm,bse_mpi_block_elements,io_status)
	end if
	if (filetype /= MPI_DATATYPE_NULL) then
		call MPI_Type_free(filetype,mpi_ierr)
		if (io_status == MPI_SUCCESS .and. mpi_ierr /= MPI_SUCCESS) io_status = mpi_ierr
	end if
	call MPI_File_close(file_handle,mpi_ierr)
	if (io_status == MPI_SUCCESS .and. mpi_ierr /= MPI_SUCCESS) io_status = mpi_ierr
	ok = (io_status == MPI_SUCCESS)

end subroutine bse_hamiltonian_read_parallel


subroutine bse_mpi_bcast_real_blocks(values,element_count,root,comm,mpierror,block_elements)

	use mpi
	implicit none

	real :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(in) :: root,comm,block_elements
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count
	integer :: chunk

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	offset=0_8
	do while (offset < element_count)
		chunk_count=min(element_count-offset,int(block_elements,kind=8))
		chunk=int(chunk_count)
		call MPI_BCAST(values(offset+1_8),chunk,MPI_REAL,root,comm,mpierror)
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+chunk_count
	end do

end subroutine bse_mpi_bcast_real_blocks


subroutine bse_mpi_bcast_complex_blocks(values,element_count,root,comm,mpierror,block_elements)

	use mpi
	implicit none

	complex :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(in) :: root,comm,block_elements
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count
	integer :: chunk

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	offset=0_8
	do while (offset < element_count)
		chunk_count=min(element_count-offset,int(block_elements,kind=8))
		chunk=int(chunk_count)
		call MPI_BCAST(values(offset+1_8),chunk,MPI_COMPLEX,root,comm,mpierror)
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+chunk_count
	end do

end subroutine bse_mpi_bcast_complex_blocks


subroutine bse_mpi_reduce_real_sum_blocks(values,element_count,root,rank,comm,mpierror,block_elements)

	use mpi
	implicit none

	real :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(in) :: root,rank,comm,block_elements
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count
	integer :: chunk

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	offset=0_8
	do while (offset < element_count)
		chunk_count=min(element_count-offset,int(block_elements,kind=8))
		chunk=int(chunk_count)
		if (rank == root) then
			call MPI_REDUCE(MPI_IN_PLACE,values(offset+1_8),chunk,MPI_REAL,MPI_SUM,root,comm,mpierror)
		else
			call MPI_REDUCE(values(offset+1_8),values(offset+1_8),chunk,MPI_REAL,MPI_SUM,root,comm,mpierror)
		end if
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+chunk_count
	end do

end subroutine bse_mpi_reduce_real_sum_blocks


subroutine bse_mpi_allreduce_complex_sum_blocks(values,element_count,comm,mpierror,block_elements)

	use mpi
	implicit none

	complex :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(in) :: comm,block_elements
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count
	integer :: chunk

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	offset=0_8
	do while (offset < element_count)
		chunk_count=min(element_count-offset,int(block_elements,kind=8))
		chunk=int(chunk_count)
		call MPI_ALLREDUCE(MPI_IN_PLACE,values(offset+1_8),chunk,MPI_COMPLEX,MPI_SUM,comm,mpierror)
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+chunk_count
	end do

end subroutine bse_mpi_allreduce_complex_sum_blocks


subroutine bse_mpi_file_write_all_complex_blocks(file_handle,values,element_count,comm,block_elements,mpierror)

	use mpi
	implicit none

	integer,intent(in) :: file_handle,comm,block_elements
	complex :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count,max_element_count
	integer :: chunk,status(MPI_STATUS_SIZE)

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	call MPI_ALLREDUCE(element_count,max_element_count,1,MPI_INTEGER8,MPI_MAX,comm,mpierror)
	if (mpierror /= MPI_SUCCESS) return

	offset=0_8
	do while (offset < max_element_count)
		chunk=0
		if (offset < element_count) then
			chunk_count=min(element_count-offset,int(block_elements,kind=8))
			chunk=int(chunk_count)
			call MPI_FILE_WRITE_ALL(file_handle,values(offset+1_8),chunk,MPI_COMPLEX,status,mpierror)
		else
			! MPI permits a zero count, but keep the Fortran array reference valid.
			call MPI_FILE_WRITE_ALL(file_handle,values(1),chunk,MPI_COMPLEX,status,mpierror)
		end if
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+int(block_elements,kind=8)
	end do

end subroutine bse_mpi_file_write_all_complex_blocks


subroutine bse_mpi_file_read_all_complex_blocks(file_handle,values,element_count,comm,block_elements,mpierror)

	use mpi
	implicit none

	integer,intent(in) :: file_handle,comm,block_elements
	complex :: values(*)
	integer(kind=8),intent(in) :: element_count
	integer,intent(out) :: mpierror
	integer(kind=8) :: offset,chunk_count,max_element_count
	integer :: chunk,status(MPI_STATUS_SIZE)

	mpierror=MPI_SUCCESS
	if (block_elements <= 0) then
		mpierror=MPI_ERR_COUNT
		return
	end if

	call MPI_ALLREDUCE(element_count,max_element_count,1,MPI_INTEGER8,MPI_MAX,comm,mpierror)
	if (mpierror /= MPI_SUCCESS) return

	offset=0_8
	do while (offset < max_element_count)
		chunk=0
		if (offset < element_count) then
			chunk_count=min(element_count-offset,int(block_elements,kind=8))
			chunk=int(chunk_count)
			call MPI_FILE_READ_ALL(file_handle,values(offset+1_8),chunk,MPI_COMPLEX,status,mpierror)
		else
			! MPI permits a zero count, but keep the Fortran array reference valid.
			call MPI_FILE_READ_ALL(file_handle,values(1),chunk,MPI_COMPLEX,status,mpierror)
		end if
		if (mpierror /= MPI_SUCCESS) return
		offset=offset+int(block_elements,kind=8)
	end do

end subroutine bse_mpi_file_read_all_complex_blocks


subroutine bse_mpi_collective_abort(operation,mpierror)

	use mpi
	implicit none

	character(len=*),intent(in) :: operation
	integer,intent(in) :: mpierror
	integer :: rank,abort_error

	call MPI_COMM_RANK(MPI_COMM_WORLD,rank,abort_error)
	if (rank == 0) then
		write(*,*) 'MPI collective failed while transferring ',trim(operation),': ',mpierror
	end if
	call MPI_ABORT(MPI_COMM_WORLD,1,abort_error)
	stop

end subroutine bse_mpi_collective_abort
#endif
