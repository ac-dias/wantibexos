program test_sym_offsets

	! Check the absolute offsets used in Bloch phases. A check of L_b - L_a misses a common shift.
	! Build with src/subroutines/bse_symmetry.F90.
	use bse_symmetry, only: sym_group, sym_find
	implicit none

	type(sym_group) :: g
	real(kind=8) :: lat(3,3),tau(2,3),dr(3),worst
	real(kind=8),allocatable :: pos(:,:)
	integer,allocatable :: site(:),perm(:,:),off(:,:,:),kind(:),norb(:)
	integer :: nsite,nfound,nrot,ig,a

	! The two sites of the hbn fixture, with the second one moved by a lattice vector.
	lat = 0.d0
	lat(1,1) = 2.5d0
	lat(2,:) = (/-1.25d0,1.25d0*sqrt(3.d0),0.d0/)
	lat(3,3) = 20.d0
	tau(1,:) = matmul((/1.d0/3.d0,2.d0/3.d0,0.5d0/),lat)
	tau(2,:) = matmul((/-1.d0/3.d0,1.d0/3.d0,0.5d0/),lat)
	call sym_find(lat,2,tau,.true.,(/'B','N'/),(/0,0/),.true.,(/0.d0,0.d0/),.false.,1.d-5,1.d-5, &
		g,nsite,site,perm,off,nfound,pos,kind,norb,nrot)
	if (nsite /= 2 .or. g%nop /= 12) error stop 'expected h-BN with 12 operations'
	worst = 0.d0
	do ig=1,g%nop
		do a=1,nsite
			dr = matmul(g%rot(:,:,ig),pos(:,a)) + matmul(g%tra(:,ig)-off(:,a,ig),lat) - pos(:,perm(a,ig))
			worst = max(worst,norm2(dr))
		end do
	end do
	write(*,'(A,ES10.3,A)') 'Largest site residual ',worst,' Angstrom'
	if (worst > 1.d-10) error stop 'translations and site offsets are inconsistent'
	write(*,'(A)') 'sym_offsets: PASS'
end program test_sym_offsets
