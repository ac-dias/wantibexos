! channels of LORBIT= (src/subroutines/lorbit_subs.F90)
program test_lorbit

	use basis_set_subs
	use lorbit_subs
	implicit none

	character(len=*),parameter :: f='test_lorbit.tmp'
	integer,parameter :: n=16
	type(basis_t) :: b
	type(lorbit_t) :: p
	real,dimension(n) :: w
	real,allocatable,dimension(:) :: wch
	integer :: i,lorbit,ig

	! per spin: A s, p, second s; two atoms B with a s (no orbital name) and a hybrid; spin blocks
	open(97,file=f)
	do i=1,-1,-2
		write(97,'(I0,A,I0,A)') merge(1,9,i==1),' A 0 0 0 0 0 ',i,' s'
		write(97,'(I0,A,I0,A)') merge(2,10,i==1),' A 0 0 0 1 1 ',i,' px'
		write(97,'(I0,A,I0,A)') merge(3,11,i==1),' A 0 0 0 1 -1 ',i,' py'
		write(97,'(I0,A,I0,A)') merge(4,12,i==1),' A 0 0 0 0 0 ',i,' s'
		write(97,'(I0,A,I0)') merge(5,13,i==1),' B 0 0 1 0 0 ',i
		write(97,'(I0,A,I0,A)') merge(6,14,i==1),' B 0 0 1 -1 1 ',i,' sp-1'
		write(97,'(I0,A,I0)') merge(7,15,i==1),' B 0 0 2 0 0 ',i
		write(97,'(I0,A,I0,A)') merge(8,16,i==1),' B 0 0 2 -1 1 ',i,' sp-1'
	end do
	close(97)
	w = [(real(2**(i-1)),i=1,n)]

	call basis_set_read(f,n,'SOC ',b)
	call lorbit_channels(1,'SOC ',b,p)
	call ok(p%ngroups == 2 .and. p%nch == 6,'LORBIT= 1, SOC: number of channels')
	call ok(all(p%label(1:6) == [character(len=5) :: 'tot','s','p','tot','s','hyb1']),'LORBIT= 1 labels')
	allocate(wch(p%nch))
	call lorbit_sum(p,w,wch)
	call ok(wch(2) == (1+8)*257. .and. wch(3) == (2+4)*257. .and. wch(4) == (16+32+64+128)*257.,'sums of the zetas, atoms and spins')
	deallocate(wch)

	call lorbit_channels(2,'SOC ',b,p)
	call ok(all(p%label(1:7) == [character(len=5) :: 'tot','s','py','px','tot','l0m0','sp-1']),'LORBIT= 2 labels')

	call lorbit_channels(3,'SP  ',b,p)
	call ok(p%ngroups == 3 .and. all(p%gname == [character(len=3) :: 'A_1','B_2','B_3']),'LORBIT= 3 atoms')
	call ok(all(p%label(1:4) == [character(len=6) :: 'tot_up','tot_dn','s_up','s_dn']) .and. all(p%down(1:4) .eqv. [.false.,.true.,.false.,.true.]),'SP: separated spins')

	! in every case each function is in one channel, and the channels of a group add up to its total
	do lorbit=1,3
		call lorbit_channels(lorbit,'SOC ',b,p)
		allocate(wch(p%nch))
		call lorbit_sum(p,w,wch)
		do ig=1,p%ngroups
			call ok(sum(wch(p%gfirst(ig)+1:p%gfirst(ig+1)-1)) == wch(p%gfirst(ig)),'channels = total')
		end do
		call ok(sum(wch(p%gfirst(1:p%ngroups))) == sum(w),'totals = everything')
		deallocate(wch)
	end do

	open(97,file=f)
	close(97,status='delete')
	write(*,'(A)') 'test_lorbit: PASS'

contains

	subroutine ok(cond,what)
	logical,intent(in) :: cond
	character(len=*),intent(in) :: what
	if (cond) return
	write(*,'(2A)') 'test_lorbit: FAIL: ',what
	stop 1
	end subroutine ok

end program test_lorbit
