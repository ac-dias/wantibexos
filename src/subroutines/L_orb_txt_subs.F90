! Orbital angular momentum of the basis functions, in units of hbar, each one about its own atom.
! The counterpart of spin_txt_subs.F90 (which gives sigma, without the factor 1/2).
! The orbitals must have the sign of their names (px ~ +x), as wtb_interfaces writes them. SIESTA and PAOFLOW models
! written before 2026-12-29 have -px, -py, -dxz, -dyz: Lx and Ly come with the opposite sign (Lz does not change).

! <l,m1|L|l,m2> for the real harmonics of the basis set: m=-l..l as in sisl, py pz px; dxy dyz dz2 dxz dx2-y2
subroutine l_real_harmonics(l,lx,ly,lz)

	implicit none

	integer :: l,m
	complex,dimension(-l:l,-l:l) :: lx,ly,lz
	complex,dimension(-l:l,-l:l) :: lp,c
	real :: s

	! complex harmonics, Condon-Shortley phase
	lp = 0.0
	lz = 0.0
	do m=-l,l
		lz(m,m) = cmplx(real(m),0.)
		if (m < l) lp(m+1,m) = cmplx(sqrt(real(l*(l+1)-m*(m+1))),0.)
	end do
	lx = 0.5*(lp+transpose(lp))
	ly = cmplx(0.,-0.5)*(lp-transpose(lp))

	! columns: real harmonics, all with positive cartesian sign
	c = 0.0
	c(0,0) = 1.0
	s = sqrt(0.5)
	do m=1,l
		c(-m,m) = cmplx(s,0.)
		c(m,m) = cmplx(s*(-1)**m,0.)
		c(-m,-m) = cmplx(0.,s)
		c(m,-m) = cmplx(0.,-s*(-1)**m)
	end do

	lx = matmul(conjg(transpose(c)),matmul(lx,c))
	ly = matmul(conjg(transpose(c)),matmul(ly,c))
	lz = matmul(conjg(transpose(c)),matmul(lz,c))

end subroutine l_real_harmonics


! why Lx, Ly and Lz cannot be calculated with this basis set; blank: they can
subroutine l_orb_check(dft,systype,basis,message)

	use basis_set_subs, only: basis_t
	implicit none

	character(len=1) :: dft
	character(len=4) :: systype
	type(basis_t) :: basis
	character(len=100) :: message

	message = ''
	if (any(basis%l < 0)) message = 'hybrid orbitals (l < 0) in BASIS_SET='
	! the same order as in spin_z_matrix
	if (dft .eq. "W" .and. systype .eq. "SOC") then
		if (any(basis%spin(1::2) /= 1) .or. any(basis%spin(2::2) /= -1)) &
			message = 'DFT=W with SOC needs alternating spin (1, -1, ...) in BASIS_SET='
	end if

end subroutine l_orb_check


! operators Lx, Ly and Lz in the basis of the Hamiltonian
! NP: one block; SP and SOC: diagonal in the spin, in the order of the rows of the basis set
! DFT=W: L; DFT=S: (S L + L S)/2, exact between functions of the same atom, symmetrized between atoms
subroutine l_orb_matrix(w90basis,dft,systype,basis,ovptp,lmx,lmy,lmz)

	use basis_set_subs, only: basis_t
	implicit none

	integer :: w90basis
	character(len=1) :: dft
	character(len=4) :: systype
	type(basis_t) :: basis
	complex,dimension(w90basis,w90basis) :: ovptp,lmx,lmy,lmz

	character(len=100) :: message
	integer,dimension(w90basis) :: shell
	complex,allocatable,dimension(:,:,:) :: lx,ly,lz
	integer :: i,j,l,lmax

	call l_orb_check(dft,systype,basis,message)
	if (len_trim(message) > 0) then
		write(*,'(2A)') ' Orbital angular momentum: ',trim(message)
		stop 'Unable to calculate the orbital angular momentum'
	end if

	lmax = maxval(basis%l)
	allocate(lx(-lmax:lmax,-lmax:lmax,0:lmax),ly(-lmax:lmax,-lmax:lmax,0:lmax),lz(-lmax:lmax,-lmax:lmax,0:lmax))
	do l=0,lmax
		call l_real_harmonics(l,lx(-l:l,-l:l,l),ly(-l:l,-l:l,l),lz(-l:l,-l:l,l))
	end do

	! radial function (zeta): the n-th one with the same atom, l, m and spin
	do i=1,w90basis
		shell(i) = count(basis%atom(1:i) == basis%atom(i) .and. basis%l(1:i) == basis%l(i) .and. &
			basis%m(1:i) == basis%m(i) .and. basis%spin(1:i) == basis%spin(i))
	end do

	lmx = 0.0
	lmy = 0.0
	lmz = 0.0

	do j=1,w90basis
		do i=1,w90basis
			if (basis%atom(i) /= basis%atom(j) .or. basis%l(i) /= basis%l(j) .or. &
				basis%spin(i) /= basis%spin(j) .or. shell(i) /= shell(j)) cycle
			lmx(i,j) = lx(basis%m(i),basis%m(j),basis%l(j))
			lmy(i,j) = ly(basis%m(i),basis%m(j),basis%l(j))
			lmz(i,j) = lz(basis%m(i),basis%m(j),basis%l(j))
		end do
	end do

	if (dft .eq. "S") then
		call l_overlap(w90basis,ovptp,lmx)
		call l_overlap(w90basis,ovptp,lmy)
		call l_overlap(w90basis,ovptp,lmz)
	end if

end subroutine l_orb_matrix


! lm -> (S lm + lm S)/2, S and lm hermitian; lm has few non-zero elements per column
subroutine l_overlap(w90basis,ovptp,lm)

	implicit none

	integer :: w90basis,i,j
	complex,dimension(w90basis,w90basis) :: ovptp,lm,slm

	slm = 0.0
	do j=1,w90basis
		do i=1,w90basis
			if (lm(i,j) /= cmplx(0.,0.)) slm(:,j) = slm(:,j)+ovptp(:,i)*lm(i,j)
		end do
	end do

	lm = 0.5*(slm+conjg(transpose(slm)))

end subroutine l_overlap


! expectation values of Lx, Ly and Lz in the state vec
subroutine lorbvl(w90basis,vec,dft,systype,basis,ovptp,lox,loy,loz)

	use basis_set_subs, only: basis_t
	implicit none

	integer :: w90basis
	character(len=1) :: dft
	character(len=4) :: systype
	type(basis_t) :: basis
	complex,dimension(w90basis) :: vec,vcconj,vaux
	complex,dimension(w90basis,w90basis) :: ovptp,lmx,lmy,lmz
	complex :: lox,loy,loz

	call l_orb_matrix(w90basis,dft,systype,basis,ovptp,lmx,lmy,lmz)

	call vecconjg(vec,w90basis,vcconj)

	call matvec(lmx,vec,w90basis,vaux)
	call prodintsq(vcconj,vaux,w90basis,lox)

	call matvec(lmy,vec,w90basis,vaux)
	call prodintsq(vcconj,vaux,w90basis,loy)

	call matvec(lmz,vec,w90basis,vaux)
	call prodintsq(vcconj,vaux,w90basis,loz)

end subroutine lorbvl
