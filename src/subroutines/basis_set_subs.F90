! the basis set of the tight-binding model, from the file of BASIS_SET= (basis_set-* of the wtb_interfaces)
module basis_set_subs

	implicit none
	private

	type,public :: basis_t
		integer :: n=0                                       ! basis functions (w90basis)
		integer :: natoms=0,nspecies=0
		! per basis function, in the order of the Hamiltonian
		integer,allocatable,dimension(:) :: atom,species     ! indices in the lists below
		integer,allocatable,dimension(:) :: l,m              ! real harmonics, m=-l..l as in sisl; l<0: Wannier90 hybrids
		integer,allocatable,dimension(:) :: spin             ! 0 (NP), 1 or -1 (SP, SOC)
		character(len=16),allocatable,dimension(:) :: orbital ! s, px, dz2, ...; blank in files without this column
		real,allocatable,dimension(:,:) :: pos               ! (n,3) centres (Angstrom)
		! lists
		character(len=16),allocatable,dimension(:) :: spname ! (nspecies)
		integer,allocatable,dimension(:) :: atspecies        ! (natoms)
		real,allocatable,dimension(:,:) :: atpos             ! (natoms,3) (Angstrom)
	end type basis_t

	public :: basis_set_read, basis_w90_warning

contains

! columns of the file: bindex aspecie ax ay az l m spin orbital
! w90basis= 0: the size of the Hamiltonian is not known by the caller and is not checked
subroutine basis_set_read(filename,w90basis,systype,basis)

	character(len=*),intent(in) :: filename,systype
	integer,intent(in) :: w90basis
	type(basis_t),intent(out) :: basis

	! atoms of the two spin blocks have the same printed positions
	real,parameter :: tolpos=1.0e-3
	character(len=512) :: line
	character(len=16) :: name
	character(len=16),allocatable,dimension(:) :: names
	integer,allocatable,dimension(:) :: iaux
	real,allocatable,dimension(:,:) :: raux
	integer :: unitin,erro,ipass,nrow,nline,idx,i,j

	if (len_trim(filename) == 0) call basis_stop('BASIS_SET= is missing in the input','')

	open(newunit=unitin,file=trim(filename),status='old',action='read',iostat=erro)
	if (erro /= 0) call basis_stop('cannot open the file',filename)

	! first pass: number of rows; second pass: the rows
	do ipass=1,2

		rewind(unitin)
		nrow = 0
		nline = 0

		do
			read(unitin,'(A)',iostat=erro) line
			if (is_iostat_end(erro)) exit
			if (erro /= 0) call basis_stop('error reading the file',filename)
			nline = nline+1
			do i=1,len_trim(line)
				if (line(i:i) == achar(9) .or. line(i:i) == achar(13)) line(i:i) = ' '
			end do
			line = adjustl(line)
			if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
			! some interfaces write the header without #
			if (nrow == 0 .and. line(1:6) == 'bindex') cycle
			nrow = nrow+1
			if (ipass == 1) cycle

			basis%orbital(nrow) = ''
			read(line,*,iostat=erro) idx,name,basis%pos(nrow,:),basis%l(nrow),basis%m(nrow),&
				basis%spin(nrow),basis%orbital(nrow)
			! older files do not have the last column
			if (erro /= 0) then
				basis%orbital(nrow) = ''
				read(line,*,iostat=erro) idx,name,basis%pos(nrow,:),basis%l(nrow),basis%m(nrow),basis%spin(nrow)
			end if
			if (erro /= 0 .or. idx /= nrow) then
				write(*,'(A,I0,2A)') ' line ',nline,': ',trim(line)
				call basis_stop('expected the columns bindex aspecie ax ay az l m spin orbital, bindex= 1,2,...',filename)
			end if

			do j=1,basis%nspecies
				if (basis%spname(j) == name) exit
			end do
			if (j > basis%nspecies) then
				basis%nspecies = j
				basis%spname(j) = name
			end if
			basis%species(nrow) = j

			do i=1,basis%natoms
				if (basis%atspecies(i) == j .and. all(abs(basis%atpos(i,:)-basis%pos(nrow,:)) < tolpos)) exit
			end do
			if (i > basis%natoms) then
				basis%natoms = i
				basis%atspecies(i) = j
				basis%atpos(i,:) = basis%pos(nrow,:)
			end if
			basis%atom(nrow) = i
		end do

		if (ipass == 2) exit

		if (nrow == 0) call basis_stop('no basis functions in the file',filename)
		if (w90basis > 0 .and. nrow /= w90basis) then
			write(*,'(A,I0,A,I0)') ' basis functions in the file: ',nrow,', in the Hamiltonian: ',w90basis
			call basis_stop('the file is not the basis of PARAMS_FILE',filename)
		end if
		basis%n = nrow
		allocate(basis%atom(nrow),basis%species(nrow),basis%l(nrow),basis%m(nrow),basis%spin(nrow))
		allocate(basis%orbital(nrow),basis%pos(nrow,3))
		allocate(basis%spname(nrow),basis%atspecies(nrow),basis%atpos(nrow,3))

	end do

	close(unitin)

	! lists cut to their size; through copies, a= a(1:n) of strings is garbled by the flang of AOCC 5.0
	allocate(names(basis%nspecies),iaux(basis%natoms),raux(basis%natoms,3))
	names = basis%spname(1:basis%nspecies)
	iaux = basis%atspecies(1:basis%natoms)
	raux = basis%atpos(1:basis%natoms,:)
	call move_alloc(names,basis%spname)
	call move_alloc(iaux,basis%atspecies)
	call move_alloc(raux,basis%atpos)

	if (systype == 'NP') then
		if (any(basis%spin /= 0)) call basis_stop('a NP calculation needs spin= 0 in all rows',filename)
	else if (systype == 'SP') then
		! DFT=W: the two spin channels can have different numbers of functions
		if (any(abs(basis%spin) /= 1) .or. all(basis%spin == basis%spin(1))) &
			call basis_stop('a SP calculation needs rows with spin= 1 and rows with spin= -1',filename)
	else
		if (2*count(basis%spin == 1) /= basis%n .or. 2*count(basis%spin == -1) /= basis%n) &
			call basis_stop('a '//trim(systype)//' calculation needs half of the rows with spin= 1 and half with -1',filename)
	end if

end subroutine basis_set_read

! the names of a Wannier90 model are those of its projections, not of the final functions
! to be called by the subprograms that use the orbital names (Lx, Ly, Lz of L_orb_txt_subs.F90)
subroutine basis_w90_warning(params,basis,unitout)

	character(len=*),intent(in) :: params
	type(basis_t),intent(in) :: basis
	integer,intent(in) :: unitout

	character(len=80) :: line
	integer :: unitin,erro,i,nx

	! DFT=W file: type, scissor, Fermi level, lattice (3 lines), then the first line of the hr.dat of Wannier90
	open(newunit=unitin,file=trim(params),status='old',action='read',iostat=erro)
	if (erro /= 0) return
	do i=1,7
		read(unitin,'(A)',iostat=erro) line
		if (erro /= 0) exit
	end do
	close(unitin)
	if (erro /= 0) return
	if (index(adjustl(line),'written on') /= 1) return

	write(unitout,'(A)') ' WARNING: Wannier90 model: the orbitals of BASIS_SET= are the initial projections. The localization'
	write(unitout,'(A)') '  (num_iter > 0) can mix them: orbital characters and Lx, Ly, Lz may be wrong, also near the Fermi level.'
	write(unitout,'(A)') '  Energies and spin are not affected.'

	nx = 0
	do i=1,basis%n
		if (basis%spname(basis%species(i)) == 'X') nx = nx+1
	end do
	if (nx > 0) write(unitout,'(A,I0,A)') '  ',nx,' functions on no atom (species X, random projections): they count as L= 0.'
	if (any(basis%l < 0)) write(unitout,'(A,I0,A)') '  ',count(basis%l < 0),&
		' hybrid functions (l < 0): Lx, Ly, Lz cannot be calculated.'

end subroutine basis_w90_warning

subroutine basis_stop(message,filename)

	character(len=*),intent(in) :: message,filename

	write(*,'(4A)') ' BASIS_SET= ',trim(filename),': ',trim(message)
	write(*,'(A)') ' Unable to read the basis set'
	flush(6)
	stop 1

end subroutine basis_stop

end module basis_set_subs
