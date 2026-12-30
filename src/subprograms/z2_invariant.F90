! Z2 invariant of a time-reversal invariant insulator with spin-orbit coupling (Z2= T), from the flow of the hybrid Wannier
! centres between two time-reversal invariant lines (Yu et al., PRB 84, 075119 (2011); Soluyanov and Vanderbilt, PRB 83,
! 235401 (2011)). It needs no inversion symmetry and no position matrix.
! One plane of k points for a layer (two directions with more than one k point), the six planes k_i = 0 and 1/2 of a bulk
! crystal. NGX/NGY/NGZ are the starting mesh of each plane, doubled until the flow can be followed.
subroutine z2tool(nthreads,dft,outputfolder,params,ngrid,nocpf,fermishift,exc,mag)

	use mpi_kdist
	use hamiltonian_input_variables

	implicit none

	integer,intent(in) :: nthreads,ngrid(3),nocpf
	character(len=1),intent(in) :: dft
	character(len=70),intent(in) :: outputfolder,params
	real,intent(in) :: fermishift,exc,mag(3)

	integer :: a,b,c,half,nplanes,z2(3,0:1),strong(3)
	real :: blat(3,3)
	logical :: root,ok,done(3,0:1)

	root = kdist_root()
	call OMP_SET_NUM_THREADS(nthreads)

	if (root) then
		select case (dft)
		case ("S")
			call hamiltonian_nort_input_read(200,params)
		case default
			call hamiltonian_input_read(200,params)
			allocate(ovp(nvec,w90basis,w90basis))
			ovp = 0.0
		end select
	end if
	call bcast_hamil()

	if (systype .ne. "SOC") stop 'Z2= T needs a model with spin-orbit coupling (SOC)'
	if (abs(exc) .gt. 0.0) stop 'Z2= T needs time-reversal symmetry: SPIN_EXC= must be zero'
	if (count(ngrid .gt. 1) .lt. 2) stop 'Z2= T needs at least two directions with more than one k point (NGX, NGY, NGZ)'

	call recvec(rlat(1,:),rlat(2,:),rlat(3,:),blat(1,:),blat(2,:),blat(3,:))

	if (root) then
		open(unit=300,file=trim(outputfolder)//"z2.dat",status='unknown')
		open(unit=301,file=trim(outputfolder)//"z2_wcc.dat",status='unknown')
		write(300,'(A)') '# Z2 invariant of the occupied bands on each time-reversal invariant plane'
		write(300,'(A)') '# mesh: points of the loop, lines from 0 to 1/2 | margin: distance of the centres to the line that counts '// &
			'them, 0 to 1 | step: largest change of a centre between lines | pairs: largest splitting (eV) of the '// &
			'occupied Kramers pairs, 0 with time-reversal symmetry'
	end if

	z2 = 0
	done = .false.
	nplanes = 0
	do c=3,1,-1
		a = mod(c,3)+1
		b = mod(a,3)+1
		if (ngrid(a) .lt. 2 .or. ngrid(b) .lt. 2) cycle
		do half=0,1
			if (half .eq. 1 .and. ngrid(c) .lt. 2) cycle
			call plane(z2(c,half),ok)
			done(c,half) = ok
			nplanes = nplanes+1
		end do
	end do

	if (root) then
		if (nplanes .eq. 6 .and. all(done)) then
			strong = mod(z2(:,0)+z2(:,1),2)
			if (all(strong .eq. strong(1))) then
				write(300,'(A,I2,A,3I2,A)') 'strong and weak indices:',strong(1),' ; (',z2(:,1),' )'
			else
				write(300,'(A)') 'WARNING: the three pairs of planes give different strong indices: use a denser mesh'
			end if
		end if
		close(300)
		close(301)
	end if

	deallocate(rvec,hopmatrices,ihopmatrices,ffactor,ovp)

contains

	! loops along b_a, from k_b = 0 to 1/2, with k_c = half/2
	subroutine plane(inv,ok)
	integer,intent(out) :: inv
	logical,intent(out) :: ok

	integer,parameter :: maxtry=8
	real,parameter :: minmargin=0.3,maxmove=0.15,minoverlap=0.5,maxpairs=0.02
	integer :: nloop,nlines,nocc,try,i,first,last,bad(1),before
	real :: overlap_min,margin,move,pairs
	logical :: dense,lines
	real,allocatable :: x(:,:)
	character(len=24) :: name

	write(name,'(5(A,I0),A)') 'b',a,'-b',b,' k',c,'=',half,'/',2,' '
	inv = 0
	ok = .false.
	nloop = max(ngrid(a),4)
	nlines = max(ngrid(b)/2,4)
	call kramers(nocc,pairs)

	if (nocc .lt. 2 .or. mod(nocc,2) .ne. 0 .or. nocc .ge. w90basis) then
		if (root) write(300,'(A,I0,A)') name//'not computed: ',nocc,' occupied bands'
		return
	end if

	! the invariant is accepted when two successive meshes that resolve the flow agree
	before = -1
	if (pairs .gt. maxpairs) then
		if (root) write(300,'(A,F8.4,A)') name//'not computed: the model has no time-reversal symmetry, pairs split by',pairs,' eV'
		return
	end if

	do try=1,maxtry
		allocate(x(nocc,0:nlines))
		x = 0.0
		bad = 0
		overlap_min = 1.0
		call kdist_range(nlines+1,first,last)
#ifdef MKL
		call MKL_SET_NUM_THREADS(1)
#endif
#ifdef AOCL
		call bli_thread_set_num_threads(1)
#endif
#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(1)
#endif
		!$omp parallel do default(shared) private(i) reduction(+:bad) reduction(min:overlap_min) schedule(dynamic)
		do i=first-1,last-1
			call centres(0.5*real(i)/real(nlines),nloop,nocc,x(:,i),overlap_min,bad(1))
		end do
		!$omp end parallel do
#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif
#ifdef AOCL
		call bli_thread_set_num_threads(nthreads)
#endif
#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
#endif
		call kdist_sum_r(x,size(x))
		call kdist_sum_i(bad,1)
		call kdist_min_r(overlap_min)
		if (bad(1) .gt. 0) then
			if (root) write(300,'(A)') name//'not computed: the number of occupied bands changes with k'
			return
		end if
		call flow(nocc,nlines,x,inv,margin,move)
		dense = overlap_min .ge. minoverlap
		lines = margin .ge. minmargin .and. move .le. maxmove
		ok = dense .and. lines .and. inv .eq. before
		if (ok .or. try .eq. maxtry) exit
		before = -1
		if (dense .and. lines) before = inv
		if (.not. dense .or. lines) nloop = 2*nloop
		if (.not. lines .or. dense) nlines = 2*nlines
		deallocate(x)
	end do

	if (.not. root) return

	if (ok) then
		write(300,'(A,I2,A,2I6,3(A,F8.4))') name//'Z2=',inv,' | mesh',nloop,nlines+1,' | margin',margin,' | step',move,' | pairs',pairs
	else
		write(300,'(A,3F8.4)') name//'not computed: use a denser mesh (margin, step, overlap)',margin,move,overlap_min
	end if
	write(301,'(A)') '# '//trim(name)//': k (0 to 1/2), hybrid Wannier centres (0 to 1)'
	do i=0,nlines
		write(301,'(*(F10.6))') 0.5*real(i)/real(nlines),x(:,i)
	end do
	write(301,*)

	end subroutine plane

	! occupied bands at the first of the four time-reversal invariant momenta of the plane, largest splitting of their pairs
	subroutine kramers(nocc,pairs)
	integer,intent(out) :: nocc
	real,intent(out) :: pairs
	integer :: i,j,n,nocp
	complex :: v(w90basis,w90basis)
	real :: e(w90basis),k(3)

	pairs = 0.0
	do i=0,1
		do j=0,1
			k = 0.5*(real(i)*blat(a,:)+real(j)*blat(b,:)+real(half)*blat(c,:))
			call eigsys(nthreads,dft,systype,0.0,exc,nocp,ffactor,k(1),k(2),k(3),w90basis,nvec,rlat,rvec,hopmatrices,&
				    ihopmatrices,ovp,efermi,e,v,nocpf,fermishift,mag)
			if (i+j .eq. 0) nocc = nocp
			do n=2,nocc,2
				pairs = max(pairs,e(n)-e(n-1))
			end do
		end do
	end do
	end subroutine kramers

	! sorted centres of the line k_b, the phases of the eigenvalues of the product of the overlaps along the loop
	subroutine centres(kb,nloop,nocc,x,overlap_min,bad)
	real,intent(in) :: kb
	integer,intent(in) :: nloop,nocc
	real,intent(out) :: x(nocc)
	real,intent(inout) :: overlap_min
	integer,intent(inout) :: bad

	real,parameter :: twopi=2.0*acos(-1.)
	integer :: j,nocp,info,m,n
	real :: k(3),e(w90basis),sv(nocc),t
	complex :: phase(nocc),dum(1,1)
	real,allocatable :: rwork(:)
	complex,allocatable,dimension(:,:) :: v,c0,c1,c2,s0,s1,s2,link,u,vh,w
	complex,allocatable :: work(:)

	allocate(v(w90basis,w90basis),c0(w90basis,nocc),c1(w90basis,nocc),c2(w90basis,nocc))
	allocate(link(nocc,nocc),u(nocc,nocc),vh(nocc,nocc),w(nocc,nocc),work(8*nocc),rwork(5*nocc))
	if (dft .eq. "S") allocate(s0(w90basis,w90basis),s1(w90basis,w90basis),s2(w90basis,w90basis))

	x = 0.0
	w = 0.0
	do j=1,nocc
		w(j,j) = 1.0
	end do

	do j=0,nloop
		if (j .lt. nloop) then
			k = real(j)/real(nloop)*blat(a,:)+kb*blat(b,:)+0.5*real(half)*blat(c,:)
			call eigsys(nthreads,dft,systype,0.0,exc,nocp,ffactor,k(1),k(2),k(3),w90basis,nvec,rlat,rvec,hopmatrices,&
				    ihopmatrices,ovp,efermi,e,v,nocpf,fermishift,mag)
			if (nocp .ne. nocc) then
				bad = bad+1
				return
			end if
			c2 = transpose(v(1:nocc,:))
			if (dft .eq. "S") call overlap(w90basis,nvec,rvec,ovp,k(1),k(2),k(3),s2)
		else
			! the states are periodic in k: the loop closes on the first point
			c2 = c0
			if (dft .eq. "S") s2 = s0
		end if
		if (j .eq. 0) then
			c0 = c2
			if (dft .eq. "S") s0 = s2
		else
			! the mean S keeps the Kramers pairs exact on any mesh
			if (dft .eq. "S") then
				link = matmul(conjg(transpose(c1)),matmul(0.5*(s1+s2),c2))
			else
				link = matmul(conjg(transpose(c1)),c2)
			end if
			call cgesvd('A','A',nocc,nocc,link,nocc,sv,u,nocc,vh,nocc,work,size(work),rwork,info)
			if (info .ne. 0) stop 'Z2: the singular value decomposition failed'
			overlap_min = min(overlap_min,sv(nocc))
			w = matmul(w,matmul(u,vh))
		end if
		c1 = c2
		if (dft .eq. "S") s1 = s2
	end do

	call cgeev('N','N',nocc,w,nocc,phase,dum,1,dum,1,work,size(work),rwork,info)
	if (info .ne. 0) stop 'Z2: the diagonalization of the loop failed'
	x = modulo(atan2(aimag(phase),real(phase))/twopi,1.0)
	do m=2,nocc
		t = x(m)
		n = m-1
		do while (n .ge. 1)
			if (x(n) .le. t) exit
			x(n+1) = x(n)
			n = n-1
		end do
		x(n+1) = t
	end do

	end subroutine centres

	! parity of the number of centres crossed by the middle of the largest gap between them, from the first line to the last
	subroutine flow(nocc,nlines,x,inv,margin,move)
	integer,intent(in) :: nocc,nlines
	real,intent(in) :: x(nocc,0:nlines)
	integer,intent(out) :: inv
	real,intent(out) :: margin,move
	integer :: i,n,crossed,shift
	real :: gap,middle,g,gapnew,middlenew,d,best

	crossed = 0
	margin = 1.0
	move = 0.0
	do i=0,nlines
		gapnew = -1.0
		do n=1,nocc
			g = x(mod(n,nocc)+1,i)-x(n,i)
			if (n .eq. nocc) g = g+1.0
			if (g .gt. gapnew) then
				gapnew = g
				middlenew = modulo(x(n,i)+0.5*g,1.0)
			end if
		end do
		if (i .gt. 0) then
			! the centres keep their order around the circle: the best of the cyclic matches of the two lines
			best = 1.0
			do shift=0,nocc-1
				g = 0.0
				do n=1,nocc
					d = abs(x(mod(n-1+shift,nocc)+1,i)-x(n,i-1))
					g = max(g,min(d,1.0-d))
				end do
				best = min(best,g)
			end do
			move = max(move,best)
			do n=1,nocc
				d = abs(x(n,i)-middle)
				margin = min(margin,min(d,1.0-d)/(0.5*gap))
				if (x(n,i) .gt. min(middle,middlenew) .and. x(n,i) .le. max(middle,middlenew)) crossed = crossed+1
			end do
		end if
		gap = gapnew
		middle = middlenew
	end do
	inv = mod(crossed,2)

	end subroutine flow

end subroutine z2tool
