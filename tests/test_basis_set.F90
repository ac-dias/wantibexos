! basis_set_read (src/subroutines/basis_set_subs.F90) on the variants of the basis_set-* files
program test_basis_set

	use basis_set_subs
	implicit none

	character(len=*),parameter :: f='test_basis_set.tmp'
	type(basis_t) :: b

	! SP in blocks, header without #, blank line at the end, 9 columns
	call put([character(len=60) :: 'bindex aspecie ax ay az l m spin orbital', &
		'1 Mo 0.0 -0.0 9.0 2 0 1 dz2','2   S   1.595   0.92   7.44   1   -1   1   py', &
		'3 S 1.595 0.92 10.56 0 0 1 s','4 Mo 0.0 0.0 9.0 2 0 -1 dz2','5 S 1.595 0.92 7.44 1 -1 -1 py', &
		'6 S 1.595 0.92 10.56 0 0 -1 s',''])
	call basis_set_read(f,6,'SP  ',b)
	call ok(b%n == 6 .and. b%natoms == 3 .and. b%nspecies == 2,'sizes')
	call ok(all(b%atom == [1,2,3,1,2,3]) .and. all(b%species == [1,2,2,1,2,2]),'atoms and species')
	call ok(all(b%spname == [character(len=16) :: 'Mo','S']) .and. all(b%atspecies == [1,2,2]),'lists')
	call ok(all(b%l == [2,1,0,2,1,0]) .and. all(b%m == [0,-1,0,0,-1,0]) .and. b%orbital(5) == 'py','orbitals')
	call ok(all(b%pos(2,:) == [1.595,0.92,7.44]) .and. all(b%atpos(3,:) == [1.595,0.92,10.56]),'positions')

	! SOC with alternating spin, header with #, 8 columns
	call put([character(len=60) :: '#bindex aspecie ax ay az l m spin','1 C 0 0 0 0 0 1','2 C 0 0 0 0 0 -1'])
	call basis_set_read(f,2,'SOC ',b)
	call ok(all(b%spin == [1,-1]) .and. b%natoms == 1 .and. all(b%orbital == ''),'8 columns, alternating spin')

	! NP, hybrids of Wannier90
	call put([character(len=60) :: '# bindex aspecie ax ay az l m spin orbital','1 X 0 0 0 -3 1 0 sp3-1'])
	call basis_set_read(f,1,'NP  ',b)
	call ok(b%n == 1 .and. b%l(1) == -3 .and. b%orbital(1) == 'sp3-1','hybrid')

	! DFT=W SP: two runs of Wannier90 with different numbers of functions, size not known by the caller
	call put([character(len=60) :: '#bindex aspecie ax ay az l m spin orbital','1 Fe 0 0 0 0 0 1 s','2 Fe 0 0 0 2 0 1 dz2','3 Fe 0 0 0 0 0 -1 s'])
	call basis_set_read(f,0,'SP  ',b)
	call ok(b%n == 3 .and. count(b%spin == 1) == 2,'SP with different channels')

	! warning of Wannier90 models: 5 lines with a function X and hybrids (last basis read: none of them)
	call put([character(len=60) :: 'NP','0.0','0.0','1 0 0','0 1 0','0 0 1',' written on  1Jan2026 at 10:00:00'])
	call ok(nwarn() == 3,'Wannier90 warning')
	b%spname(1) = 'X'
	b%l(1) = -3
	call ok(nwarn() == 5,'Wannier90 warning, X and hybrids')
	call put([character(len=60) :: 'NP','0.0','0.0','1 0 0','0 1 0','0 0 1','paoflow2wtb.py: PAOFLOW 3.0.1'])
	call ok(nwarn() == 0,'no warning for the other models')

	open(97,file=f)
	close(97,status='delete')
	write(*,'(A)') 'basis_set: PASS'

contains

	subroutine put(lines)
	character(len=*),intent(in) :: lines(:)
	integer :: i
	open(97,file=f,status='replace')
	do i=1,size(lines)
		write(97,'(A)') trim(lines(i))
	end do
	close(97)
	end subroutine put

	! lines written by basis_w90_warning
	integer function nwarn()
	character(len=200) :: line
	integer :: u,ios
	open(newunit=u,status='scratch')
	call basis_w90_warning(f,b,u)
	rewind(u)
	nwarn = 0
	do
		read(u,'(A)',iostat=ios) line
		if (ios /= 0) exit
		nwarn = nwarn+1
	end do
	close(u)
	end function nwarn

	subroutine ok(passed,label)
	logical,intent(in) :: passed
	character(len=*),intent(in) :: label
	if (passed) return
	write(*,'(2A)') 'basis_set: FAIL ',label
	error stop 1
	end subroutine ok

end program test_basis_set
