program test_bse_ff_kq

	! Orbital form factors in the direct kernel of the q-path BSE (BSE_FF with
	! BSE_BND= T, exciton momentum Q): the electron states are at k+Q, so
	!
	!   K^d = W(q) <c1 k1+Q| exp(iq.r) |c2 k2+Q> <v2 k2| exp(-iq.r) |v1 k1>,
	!   <a k1| exp(iq.r) |b k2> = sum_mn a_m^* b_n sum_R exp(ik2.R) F_mn(R; q),
	!
	! q = k1-k2 at each of its shortest images (averaged over the equally short
	! ones), with B(k2+Q; q) for the electron and B(k2; q) for the hole vertex.
	! A synthetic form-factor file (two orbitals, 9 lattice vectors, 63 direct Q,
	! 3 exchange G) is written in the layout of utils/wtb_formfactor.py and read
	! back with ff_read (all of it, and the direct Q only); the kernel of
	! matrizelbsekq and matrizelbsekqtemp is compared with a sum over R written
	! out here, for Q off the mesh, Q + G, Q = 0 (the kernel of matrizelbse),
	! a pair with two equally short images, several Q in a row (the cache of the
	! electron Bloch sum must follow Q) and several OpenMP threads.
	! The exchange vertices vanish: every c is orthogonal to its v.

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	use bse_formfactor, only: ff_data, ff_read, ff_destroy, ff_direct_vertices, ff_direct_vertices_kq
	use bse_q_optics, only: rmn_data
	implicit none

	integer,parameter :: norb=2,nr=9,ndir=63,nexc=3,nq=ndir+nexc
	integer,parameter :: nmesh(3)=(/4,3,1/)
	real(kind=8),parameter :: pi=acos(-1.0d0)
	character(len=*),parameter :: fname='test_bse_ff_kq.tmp.bin'

	real :: lat(3,3),ed(3),zero(3),rvec(1,3),centers(3,2),sk(2,2),temperature
	real :: v2dlavg,fermidisteh
	complex,external :: matrizelbse,matrizelbsekq,matrizelbsekqtemp
	complex :: phase(2)
	type(ff_data) :: ff,ffall
	type(rmn_data) :: rmn
	logical :: ok
	character(len=256) :: message
	integer :: u,i,j,n1,n2,iq,ir,m,n,checks
	integer(4) :: rv(3,nr)
	real(kind=8) :: qc(3,nq),tau(3,norb),lat8(3,3)
	complex :: f(norb,norb,nr,nq)
	real(kind=8) :: rc(3,nr)

	! the cases of the loops: Q (Cartesian, 1/A), the pairs of k-points (mesh indices)
	real :: qlist(3,6)
	integer :: pair(4,3),ip,jq
	complex :: res(24),want(24)
	complex :: got,expect,gotq,expq
	real :: qv(4),k1(3),k2(3),vd,vdt
	integer :: st1(4),st2(4)
	complex :: c1(norb),c2(norb),v1(norb),v2(norb)
	complex :: vc,vv,vca,vvb,vcn,vvn,vcd,vvd

	checks=0
	zero=0.0;ed=3.5;sk=0.;sk(1,1)=1.;sk(2,2)=1.;phase=1.;centers=0.;rvec=0.
	lat=0.0;lat(1,1)=4.0;lat(2,2)=5.0;lat(3,3)=20.0
	temperature=3000.

	! lattice vectors R = n1 a1 + n2 a2, n_i = -1, 0, 1
	ir=0
	do n2=-1,1
		do n1=-1,1
			ir=ir+1
			rv(:,ir)=(/n1,n2,0/)
			rc(:,ir)=n1*real(lat(1,:),8)+n2*real(lat(2,:),8)
		end do
	end do
	! the direct Q: n1/4 b1 + n2/3 b2, n1 = -4..4, n2 = -3..3, then three exchange G
	iq=0
	do n1=-4,4
		do n2=-3,3
			iq=iq+1
			qc(:,iq)=(/real(n1,8)/nmesh(1),real(n2,8)/nmesh(2),0.0d0/)
		end do
	end do
	qc(:,ndir+1)=(/1.0d0,0.0d0,0.0d0/)
	qc(:,ndir+2)=(/0.0d0,1.0d0,0.0d0/)
	qc(:,ndir+3)=(/0.0d0,0.0d0,1.0d0/)
	do iq=1,nq
		do ir=1,nr
			do n=1,norb
				do m=1,norb
					f(m,n,ir,iq)=0.3*cmplx(sin(0.7*m+1.3*n+0.37*ir+0.11*iq),cos(0.3*m-0.9*n+0.21*ir+0.05*iq))
				end do
			end do
		end do
	end do
	tau=0.0;tau(:,2)=(/1.0d0,1.0d0,0.0d0/)
	lat8=transpose(real(lat,8))

	open(newunit=u,file=fname,access='stream',form='unformatted',status='replace')
	write(u) 'WTBFF001'
	write(u) int((/norb,nr,nq,ndir,nexc,nmesh(1),nmesh(2),nmesh(3)/),4)
	write(u) 100.0d0
	write(u) lat8
	write(u) tau
	write(u) rv
	write(u) qc
	write(u) f
	close(u)

	! the whole file, and the direct Q only
	call ff_read(fname,ffall,ok,message)
	if (.not. ok) call fail('ff_read of the whole file: '//trim(message))
	call ff_read(fname,ff,ok,message,direct_only=.true.)
	if (.not. ok) call fail('ff_read, direct_only: '//trim(message))
	call check_int(ffall%nq,nq,'whole file: nq')
	call check_int(ffall%nexc,nexc,'whole file: nexc')
	call check_int(ff%nq,ndir,'direct only: nq')
	call check_int(ff%nexc,0,'direct only: nexc')
	call check_int(ff%ndir,ndir,'direct only: ndir')
	call check_int(size(ff%f,4),ndir,'direct only: F slabs')
	call check_int(size(ffall%f,4),nq,'whole file: F slabs')
	call check_cmplx(cmplx(maxval(abs(ff%f-ffall%f(:,:,:,1:ndir))),0.0),cmplx(0.0,0.0),1.0,'direct F is the first slabs')
	call check_cmplx(cmplx(maxval(abs(ff%f-f(:,:,:,1:ndir))),0.0),cmplx(0.0,0.0),1.0,'F as written')
	call ff_destroy(ffall)
	ff%direct=.true.

	! Q off the mesh and off Gamma, Q + b1, Q - b2, Q = 0, and a Q on the mesh
	qlist(:,1)=(/0.31,-0.12,0.0/)
	qlist(:,2)=qlist(:,1)+(/real(2.0d0*pi/4.0d0),0.0,0.0/)
	qlist(:,3)=qlist(:,1)-(/0.0,real(2.0d0*pi/5.0d0),0.0/)
	qlist(:,4)=0.0
	qlist(:,5)=(/real(2.0d0*pi/16.0d0),real(2.0d0*pi/15.0d0),0.0/)
	qlist(:,6)=(/-0.2,0.45,0.0/)
	! (k1, k2) of the mesh, k = i/4 b1 + j/3 b2: q = (1,1) of the mesh, (-1,2), and
	! q = b1/2 with two equally short images (+1/2 and -1/2)
	pair(:,1)=(/1,1,0,0/)
	pair(:,2)=(/0,0,1,2/)
	pair(:,3)=(/3,1,1,1/)

	call states(0.4,0.9,c1,v1)
	call states(1.1,-0.5,c2,v2)

	! the electron and hole vertices against ff_direct_vertices (Q=0 routine) of
	! B(k2+Q; q) and B(k2; q), and against the sum over R
	do jq=1,size(qlist,2)
		k1=kpt(1,1);k2=kpt(0,0)
		call ff_direct_vertices_kq(ff,k1-k2,k2,k2+qlist(:,jq),1,lat,c1,c2,v1,v2,vc,vv)
		call ff_direct_vertices(ff,k1-k2,k2+qlist(:,jq),101,lat,c1,c2,v1,v2,vca,vvn)
		call ff_direct_vertices(ff,k1-k2,k2,1,lat,c1,c2,v1,v2,vcn,vvb)
		call check_cmplx(vc,vca,1.0,'electron vertex = B(k2+Q) of ff_direct_vertices')
		call check_cmplx(vv,vvb,1.0,'hole vertex = B(k2) of ff_direct_vertices')
		call brute(k1,k2,qlist(:,jq),(/1,1/),c1,c2,v1,v2,vcd,vvd)
		call check_cmplx(vc,vcd,1.0,'electron vertex, sum over R')
		call check_cmplx(vv,vvd,1.0,'hole vertex, sum over R')
	end do

	! the kernel: every Q of the list for every pair, the Q repeated (cache hit)
	! and changed (cache refill) in a row
	do ip=1,size(pair,2)
		k1=kpt(pair(1,ip),pair(2,ip));k2=kpt(pair(3,ip),pair(4,ip))
		st1=(/1,1,2,1+pair(1,ip)+4*pair(2,ip)/);st2=(/2,1,2,1+pair(3,ip)+4*pair(4,ip)/)
		do jq=1,size(qlist,2)+1
			if (jq <= size(qlist,2)) then
				qv=(/0.0,qlist(:,jq)/)
			else
				qv=(/0.0,qlist(:,1)/)
			end if
			call kernel(k1,k2,qv,st1,st2,got,gotq)
			call expected(k1,k2,qv(2:4),pair(:,ip),expect,vd)
			expq=expect*fermidisteh(2.,-1.,temperature)
			call check_cmplx(got,expect,abs(vd),'finite-Q kernel')
			call check_cmplx(gotq,expq,abs(vd),'finite-T finite-Q kernel')
		end do
		! Q + b1 and Q - b2 give the same kernel as Q: B(k; q) is periodic in k
		call kernel(k1,k2,(/0.0,qlist(:,1)/),st1,st2,got,gotq)
		call kernel(k1,k2,(/0.0,qlist(:,2)/),st1,st2,expect,gotq)
		call check_cmplx(expect,got,abs(vd),'Q + b1 = Q')
		call kernel(k1,k2,(/0.0,qlist(:,3)/),st1,st2,expect,gotq)
		call check_cmplx(expect,got,abs(vd),'Q - b2 = Q')
	end do

	! Q = 0: the kernel of the Q=0 BSE with the same form factors
	k1=kpt(2,1);k2=kpt(0,2)
	st1=(/1,1,2,1+2+4*1/);st2=(/2,1,2,1+0+4*2/)
	qv=0.0
	call kernel(k1,k2,qv,st1,st2,got,gotq)
	call expected(k1,k2,qv(2:4),(/2,1,0,2/),expq,vd)
	expect=matrizelbse('V2DLAVG   ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,lat,st1,2.,-1.,c1,v1,k1, &
	    st2,2.,-1.,c2,v2,k2,'W',1,rvec,sk,sk,.false.,phase,phase,.false.,rmn,centers,ff)
	call check_cmplx(got,expect,abs(vd),'Q=0 kernel of matrizelbse')

	! the diagonal element does not take the form factors
	st2=st1
	call kernel(k1,k1,(/0.0,qlist(:,1)/),st1,st2,got,gotq)
	vd=v2dlavg(k1,k1,ed,nmesh,lat,1.e-6)
	call check_cmplx(got,cmplx(3.0+vd,0.0),abs(vd),'diagonal element')

	! several OpenMP threads, each with its own cache: the Q and the pair change with the index
	!$omp parallel do num_threads(4) private(ip,jq,k1,k2,st1,st2,qv,got,gotq) schedule(static,1)
	do i=1,size(res)
		ip=mod(i-1,size(pair,2))+1
		jq=mod(i-1,size(qlist,2))+1
		k1=kpt(pair(1,ip),pair(2,ip));k2=kpt(pair(3,ip),pair(4,ip))
		st1=(/1,1,2,1+pair(1,ip)+4*pair(2,ip)/);st2=(/2,1,2,1+pair(3,ip)+4*pair(4,ip)/)
		qv=(/0.0,qlist(:,jq)/)
		call kernel(k1,k2,qv,st1,st2,got,gotq)
		res(i)=got
	end do
	!$omp end parallel do
	do i=1,size(res)
		ip=mod(i-1,size(pair,2))+1
		jq=mod(i-1,size(qlist,2))+1
		k1=kpt(pair(1,ip),pair(2,ip));k2=kpt(pair(3,ip),pair(4,ip))
		call expected(k1,k2,qlist(:,jq),pair(:,ip),want(i),vd)
		call check_cmplx(res(i),want(i),abs(vd),'threaded finite-Q kernel')
	end do

	call ff_destroy(ff)
	open(newunit=u,file=fname,access='stream',form='unformatted',status='old')
	close(u,status='delete')
	write(*,'(A,I0,A)') 'bse_ff_kq: PASS (',checks,' checks)'

contains

	function kpt(i,j) result(k)
		! k = i/4 b1 + j/3 b2 of the rectangular cell 4 x 5 A
		integer,intent(in) :: i,j
		real :: k(3)
		k=(/real(2.0d0*pi*i/16.0d0),real(2.0d0*pi*j/15.0d0),0.0/)
	end function kpt

	subroutine states(a,p,c,v)
		! orthogonal pair: c = (cos a, e^{ip} sin a), v = (-e^{-ip} sin a, cos a)
		real,intent(in) :: a,p
		complex,intent(out) :: c(norb),v(norb)
		c=(/cmplx(cos(a),0.0),cmplx(cos(p),sin(p))*sin(a)/)
		v=(/-cmplx(cos(p),-sin(p))*sin(a),cmplx(cos(a),0.0)/)
	end subroutine states

	subroutine kernel(k1,k2,qv,st1,st2,hz,ht)
		! matrizelbsekq and matrizelbsekqtemp with the form factors, the pair st1, st2
		real,intent(in) :: k1(3),k2(3),qv(4)
		integer,intent(in) :: st1(4),st2(4)
		complex,intent(out) :: hz,ht
		hz=matrizelbsekq('V2DLAVG   ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,qv,lat,st1,2.,-1.,c1,v1,k1, &
		    st2,2.,-1.,c2,v2,k2,'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
		ht=matrizelbsekqtemp('V2DLAVG   ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,qv,lat,st1,2.,-1.,c1,v1,k1, &
		    st2,2.,-1.,c2,v2,k2,temperature,'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
	end subroutine kernel

	subroutine brute(k1,k2,qcart,nimg_idx,a1,a2,b1,b2,vc,vv)
		! vc = a1^* B(k2+Q; n) a2, vv = conjg(b1^* B(k2; n) b2) for the image
		! n = nimg_idx of the q coordinates in units of b_i / mesh
		real,intent(in) :: k1(3),k2(3),qcart(3)
		integer,intent(in) :: nimg_idx(2)
		complex,intent(in) :: a1(norb),a2(norb),b1(norb),b2(norb)
		complex,intent(out) :: vc,vv
		complex(kind=8) :: be(norb,norb),bh(norb,norb)
		call bsum(real(k2+qcart,8),nimg_idx(1),nimg_idx(2),be)
		call bsum(real(k2,8),nimg_idx(1),nimg_idx(2),bh)
		! dot_product conjugates its first argument
		vc=cmplx(dot_product(cmplx(a1,kind=8),matmul(be,cmplx(a2,kind=8))))
		vv=cmplx(conjg(dot_product(cmplx(b1,kind=8),matmul(bh,cmplx(b2,kind=8)))))
	end subroutine brute

	subroutine bsum(k,n1,n2,b)
		! B(k; q) = sum_R exp(ik.R) F(R; q) in double precision, q = (n1/4, n2/3, 0) b_i
		real(kind=8),intent(in) :: k(3)
		integer,intent(in) :: n1,n2
		complex(kind=8),intent(out) :: b(norb,norb)
		integer :: iqq,irr
		iqq=(n1+4)*7+(n2+3)+1
		b=cmplx(0.0d0,0.0d0,kind=8)
		do irr=1,nr
			b=b+exp(cmplx(0.0d0,dot_product(k,rc(:,irr)),kind=8))*cmplx(f(:,:,irr,iqq),kind=8)
		end do
	end subroutine bsum

	subroutine expected(k1,k2,qcart,pr,e,vd)
		! W(q) times the vertices averaged over the shortest images of k1-k2; W is
		! that of the shortest image (not periodic in q), vd
		real,intent(in) :: k1(3),k2(3),qcart(3)
		integer,intent(in) :: pr(4)
		complex,intent(out) :: e
		real,intent(out) :: vd
		real(kind=8) :: x(2),xr
		integer :: opt(2,2),nopt(2),nimg,a,b,d(2),dd
		complex :: vcl,vvl,s
		! crystal coordinates of k1-k2 reduced to [-1/2, 1/2]; a coordinate on the
		! boundary has two images
		d(1)=pr(1)-pr(3);d(2)=pr(2)-pr(4)
		do dd=1,2
			x(dd)=real(d(dd),8)/nmesh(dd)
			xr=x(dd)-anint(x(dd))
			if (abs(abs(xr)-0.5d0) < 1.0d-9) then
				nopt(dd)=2
				opt(dd,1)=nint(0.5d0*nmesh(dd));opt(dd,2)=-nint(0.5d0*nmesh(dd))
			else
				nopt(dd)=1
				opt(dd,1)=nint(xr*nmesh(dd));opt(dd,2)=0
			end if
		end do
		s=cmplx(0.0,0.0);nimg=0
		! W of the first image: q = (n1/4 b1, n2/3 b2)
		vd=v2dlavg((/real(2.0d0*pi*opt(1,1)/16.0d0),real(2.0d0*pi*opt(2,1)/15.0d0),0.0/),zero,ed,nmesh,lat,1.e-6)
		do a=1,nopt(1)
			do b=1,nopt(2)
				call brute(k1,k2,qcart,(/opt(1,a),opt(2,b)/),c1,c2,v1,v2,vcl,vvl)
				s=s+vcl*vvl
				nimg=nimg+1
			end do
		end do
		e=vd*s/real(nimg)
	end subroutine expected

	subroutine fail(label)
		character(len=*),intent(in) :: label
		write(*,*) 'FAIL: ',label
		stop 1
	end subroutine fail

	subroutine check_int(got,want,label)
		integer,intent(in) :: got,want
		character(len=*),intent(in) :: label
		checks=checks+1
		if (got /= want) then
			write(*,*) 'FAIL: ',label,got,want
			stop 1
		end if
	end subroutine check_int

	subroutine check_cmplx(got,want,scale,label)
		complex,intent(in) :: got,want
		real,intent(in) :: scale
		character(len=*),intent(in) :: label
		checks=checks+1
		if (.not. ieee_is_finite(real(got)) .or. .not. ieee_is_finite(aimag(got)) .or. &
			abs(got-want) > 2.0e-5*max(scale,1.0e-12)) then
			write(*,*) 'FAIL: ',label,got,want
			stop 1
		end if
	end subroutine check_cmplx

end program test_bse_ff_kq
