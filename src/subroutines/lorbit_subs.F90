! LORBIT=: channels of the projected DOS (dostool) and of the fatbands (bandstool), from the basis set
!  1: per species, s p d f; 2: per species, s py pz px dxy ...; 3: per atom, s py pz px dxy ...
module lorbit_subs

	use basis_set_subs, only: basis_t
	implicit none
	private

	! one group (species or atom) per output file; the first channels of a group are its totals
	type,public :: lorbit_t
		integer :: ngroups=0,nch=0
		character(len=32),allocatable,dimension(:) :: gname  ! (ngroups) Mo, S; LORBIT= 3: Mo_1, S_2
		integer,allocatable,dimension(:) :: gfirst           ! (ngroups+1) first channel of each group
		character(len=24),allocatable,dimension(:) :: label  ! (nch)
		logical,allocatable,dimension(:) :: down             ! (nch) spin down channel (SP)
		integer,allocatable,dimension(:) :: ch,chtot         ! (n) channel and total of each basis function
	end type lorbit_t

	public :: lorbit_channels, lorbit_sum, lorbit_open

contains

! functions of the same shell (several zetas, atoms of a species) share a channel; the spin is separated
! only in SP, where each band has a definite one
subroutine lorbit_channels(lorbit,systype,basis,p)

	integer,intent(in) :: lorbit
	character(len=*),intent(in) :: systype
	type(basis_t),intent(in) :: basis
	type(lorbit_t),intent(out) :: p

	character(len=1),parameter :: shell(0:4)=['s','p','d','f','g']
	character(len=24) :: name
	integer,dimension(basis%n) :: group,m
	logical,dimension(basis%n) :: mask
	integer :: ig,il,l,im,is,first

	group = basis%species
	if (lorbit == 3) group = basis%atom
	m = basis%m
	if (lorbit == 1) m = 0

	p%ngroups = maxval(group)
	allocate(p%gname(p%ngroups),p%gfirst(p%ngroups+1),p%ch(basis%n),p%chtot(basis%n))
	! at most one channel per function and two totals per group
	allocate(p%label(basis%n+2*p%ngroups),p%down(basis%n+2*p%ngroups))

	do ig=1,p%ngroups

		if (lorbit == 3) then
			write(p%gname(ig),'(2A,I0)') trim(basis%spname(basis%atspecies(ig))),'_',ig
		else
			p%gname(ig) = basis%spname(ig)
		end if
		p%gfirst(ig) = p%nch+1

		call add(group == ig,'tot',p%chtot)

		! hybrids of Wannier90 (l < 0) after the pure orbitals
		do il=0,maxval(basis%l)-min(0,minval(basis%l))
			l = il
			if (il > maxval(basis%l)) l = maxval(basis%l)-il
			do im=minval(m),maxval(m)
				mask = group == ig .and. basis%l == l .and. m == im
				if (.not. any(mask)) cycle
				first = maxloc(merge(1,0,mask),dim=1) ! findloc of logicals does not exist in the flang of AOCC 5.0
				if (lorbit == 1 .and. l < 0) then
					write(name,'(A,I0)') 'hyb',-l
				else if (lorbit == 1 .and. l <= 4) then
					name = shell(l)
				else if (lorbit == 1) then
					write(name,'(A,I0)') 'l',l
				else if (len_trim(basis%orbital(first)) > 0) then
					name = basis%orbital(first)
				else
					write(name,'(A,I0,A,I0)') 'l',l,'m',im
				end if
				call add(mask,name,p%ch)
			end do
		end do

	end do
	p%gfirst(p%ngroups+1) = p%nch+1

contains

	subroutine add(sel,text,map)

	logical,dimension(:),intent(in) :: sel
	character(len=*),intent(in) :: text
	integer,dimension(:),intent(inout) :: map

	do is=1,-1,-2
		if (systype == 'SP') then
			if (.not. any(sel .and. basis%spin == is)) cycle
			p%nch = p%nch+1
			p%label(p%nch) = trim(text)//merge('_up','_dn',is == 1)
			where (sel .and. basis%spin == is) map = p%nch
			p%down(p%nch) = is == -1
		else
			p%nch = p%nch+1
			p%label(p%nch) = text
			where (sel) map = p%nch
			p%down(p%nch) = .false.
			exit
		end if
	end do

	end subroutine add

end subroutine lorbit_channels

! weights of the basis functions (orbital_weights) -> weights of the channels
subroutine lorbit_sum(p,w,wch)

	type(lorbit_t),intent(in) :: p
	real,dimension(:),intent(in) :: w
	real,dimension(:),intent(out) :: wch
	integer :: i

	wch = 0.0
	do i=1,size(w)
		wch(p%ch(i)) = wch(p%ch(i))+w(i)
		wch(p%chtot(i)) = wch(p%chtot(i))+w(i)
	end do

end subroutine lorbit_sum

! output file of a group, with its header
subroutine lorbit_open(p,ig,prefix,columns,unitout)

	type(lorbit_t),intent(in) :: p
	integer,intent(in) :: ig
	character(len=*),intent(in) :: prefix,columns
	integer,intent(out) :: unitout
	integer :: i,erro

	open(newunit=unitout,file=prefix//trim(p%gname(ig))//'.dat',status='unknown',iostat=erro)
	if (erro /= 0) stop "Error opening LORBIT= output file"
	write(unitout,'(*(A))') '#'//columns,(' '//trim(p%label(i)),i=p%gfirst(ig),p%gfirst(ig+1)-1)

end subroutine lorbit_open

end module lorbit_subs
