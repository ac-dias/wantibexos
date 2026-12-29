! operators of src/subroutines/L_orb_txt_subs.F90: algebra, known elements, DFT=W and DFT=S
program test_l_orb

	use basis_set_subs
	implicit none

	character(len=*),parameter :: f='test_l_orb.tmp'
	complex,parameter :: im=cmplx(0.,1.)
	integer,parameter :: n=16
	type(basis_t) :: b
	complex,allocatable,dimension(:,:) :: x,y,z,one
	complex,dimension(n,n) :: s,lx,ly,lz
	complex,dimension(n) :: v
	complex :: ex,ey,ez
	integer :: l,m,i,j

	do l=0,4
		allocate(x(-l:l,-l:l),y(-l:l,-l:l),z(-l:l,-l:l),one(-l:l,-l:l))
		call l_real_harmonics(l,x,y,z)
		one = 0.0
		do m=-l,l
			one(m,m) = l*(l+1)
		end do
		call ok(all(abs(matmul(x,y)-matmul(y,x)-im*z) < 1e-4),'[Lx,Ly]= i Lz')
		call ok(all(abs(matmul(y,z)-matmul(z,y)-im*x) < 1e-4),'[Ly,Lz]= i Lx')
		call ok(all(abs(matmul(x,x)+matmul(y,y)+matmul(z,z)-one) < 1e-4),'L^2= l(l+1)')
		! r x p on the cartesian functions: Lz px= i py, Lx py= i pz, Ly pz= i px
		if (l == 1) call ok(all(abs([z(-1,1),x(0,-1),y(1,0)]-im) < 1e-6),'p functions')
		! Lz dx2-y2= 2i dxy, |<dz2|Lx|dyz>|= sqrt(3)
		if (l == 2) call ok(abs(z(-2,2)-2.0*im) < 1e-5 .and. abs(abs(x(0,-1))-sqrt(3.0)) < 1e-5,'d functions')
		deallocate(x,y,z,one)
	end do

	! atom A: s, p with two radial functions and the order of OpenMX; atom B: s; spin blocks
	open(97,file=f)
	write(97,'(A)') '#bindex aspecie ax ay az l m spin orbital'
	do i=0,1
		j = 8*i
		write(97,'(I0,A,I0,A)') j+1,' A 0 0 0 0 0 ',1-2*i,' s',j+2,' A 0 0 0 1 1 ',1-2*i,' px', &
			j+3,' A 0 0 0 1 -1 ',1-2*i,' py',j+4,' A 0 0 0 1 0 ',1-2*i,' pz', &
			j+5,' A 0 0 0 1 1 ',1-2*i,' px',j+6,' A 0 0 0 1 -1 ',1-2*i,' py', &
			j+7,' A 0 0 0 1 0 ',1-2*i,' pz',j+8,' B 0 0 2 0 0 ',1-2*i,' s'
	end do
	close(97)
	call basis_set_read(f,n,'SOC ',b)
	open(97,file=f)
	close(97,status='delete')

	! (px + i py)/sqrt(2), spin down: Lz= 1
	v = 0.0
	v(10) = sqrt(0.5)
	v(11) = im*sqrt(0.5)
	s = 0.0
	call lorbvl(n,v,'W','SP  ',b,s,ex,ey,ez)
	call ok(abs(ex) < 1e-6 .and. abs(ey) < 1e-6 .and. abs(ez-1.0) < 1e-6,'DFT=W, Lz= 1')

	! (py + i pz)/sqrt(2): Lx= 1; (pz + i px)/sqrt(2): Ly= 1
	v = 0.0
	v(3) = sqrt(0.5)
	v(4) = im*sqrt(0.5)
	call lorbvl(n,v,'W','SP  ',b,s,ex,ey,ez)
	call ok(abs(ex-1.0) < 1e-6 .and. abs(ey) < 1e-6 .and. abs(ez) < 1e-6,'DFT=W, Lx= 1')
	v = 0.0
	v(4) = sqrt(0.5)
	v(2) = im*sqrt(0.5)
	call lorbvl(n,v,'W','SP  ',b,s,ex,ey,ez)
	call ok(abs(ex) < 1e-6 .and. abs(ey-1.0) < 1e-6 .and. abs(ez) < 1e-6,'DFT=W, Ly= 1')

	! overlap 0.5 between the two radial functions and 0.2i between pz of A and s of B
	do i=1,n
		s(i,i) = 1.0
	end do
	do i=0,8,8
		do j=2,4
			s(i+j,i+j+3) = 0.5
			s(i+j+3,i+j) = 0.5
		end do
		s(i+4,i+8) = 0.2*im
		s(i+8,i+4) = -0.2*im
	end do
	call l_orb_matrix(n,'S','SOC ',b,s,lx,ly,lz)
	call ok(all(abs(lx-conjg(transpose(lx))) < 1e-6) .and. all(abs(ly-conjg(transpose(ly))) < 1e-6) .and. &
		all(abs(lz-conjg(transpose(lz))) < 1e-6),'DFT=S, hermitian')

	! the two radial functions added, norm 2(1+0.5): Lz= 1 for the normalized state
	v = 0.0
	v([2,5]) = sqrt(0.5/3.0)
	v([3,6]) = im*sqrt(0.5/3.0)
	call lorbvl(n,v,'S','SOC ',b,s,ex,ey,ez)
	call ok(abs(ex) < 1e-6 .and. abs(ey) < 1e-6 .and. abs(ez-1.0) < 1e-6,'DFT=S, Lz= 1')

	! between atoms: <py A|(S Lx + Lx S)/2|s B>= <py|Lx|pz><pz|s>/2= -i*0.2i/2
	call ok(abs(lx(3,8)-0.1) < 1e-6 .and. abs(lz(3,8)) < 1e-6,'DFT=S, between atoms')

	! NP, SP (spin blocks) and SOC of DFT=W (alternating spin): Lz(py,px)= i inside each spin only
	call spincase('NP  ',2,[0,0],[1,-1])
	call spincase('SP  ',4,[1,1,-1,-1],[1,-1,1,-1])
	call spincase('SOC ',4,[1,-1,1,-1],[1,1,-1,-1])

	write(*,'(A)') 'l_orb: PASS'

contains

	! nb functions px (m=1) and py (m=-1) of one atom
	subroutine spincase(systype,nb,sp,mm)
		character(len=4),intent(in) :: systype
		integer,intent(in) :: nb,sp(nb),mm(nb)
		complex,dimension(nb,nb) :: ov,ax,ay,az,ref
		character(len=1),parameter :: dfts(2)=['W','S']
		integer :: ia,ib,id

		open(97,file=f)
		do ia=1,nb
			write(97,'(I0,A,I0,1X,I0,A)') ia,' A 0 0 0 1 ',mm(ia),sp(ia),' p'
		end do
		close(97)
		call basis_set_read(f,nb,systype,b)
		open(97,file=f)
		close(97,status='delete')

		ov = 0.0
		ref = 0.0
		do ia=1,nb
			ov(ia,ia) = 1.0
			do ib=1,nb
				if (sp(ia) == sp(ib) .and. mm(ia) /= mm(ib)) ref(ia,ib) = -im*mm(ia)
			end do
		end do
		do id=1,2
			! DFT=S has the spin of SOC in blocks, the routine takes the order from the basis set
			call l_orb_matrix(nb,dfts(id),systype,b,ov,ax,ay,az)
			call ok(all(abs(az-ref) < 1e-6) .and. all(abs(ax) < 1e-6) .and. all(abs(ay) < 1e-6),'case '//systype//dfts(id))
		end do
	end subroutine spincase

	subroutine ok(cond,what)
		logical,intent(in) :: cond
		character(len=*),intent(in) :: what
		if (cond) return
		write(*,'(3A,I0)') 'l_orb: FAIL ',what,' l= ',l
		stop 1
	end subroutine ok

end program test_l_orb
