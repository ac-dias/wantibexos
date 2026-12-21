program test_bse_ff_exlay

	! Two extensions of the form-factor kernel of the q-path BSE (BSE_FF, BSE_BND= T):
	!
	! (1) the exchange term with local fields at the exciton momentum Q (BSE_FF_EXCHANGE= T on the q path),
	!
	!       K^x(T, T') = spinf sum_G v(Q+G) rho_T(Q+G) rho_T'(Q+G)^*,
	!       rho_T(Q+G) = <c k+Q| exp(i(Q+G).r) |v k> = sum_mn c_m^* v_n sum_R exp(ik.R) F_mn(R; Q+G),
	!
	!     from a file written for this Q (the Q+G in the list of exchange vectors, no direct Q): ff_exchange_setup_q builds
	!     U(G,T), ff_adopt_exchange hands it to the data of the direct term and matrizelbsekq adds it, instead of the
	!     centre-phase exchange (and without the bare potential at Q, which is then not computed);
	!
	! (2) the layer-resolved direct term of a bilayer (TPV_LAYERS), the orbitals split into two layers by the z of their
	!     centres, the pair density of (m, n) half on the layer of m and half on that of n,
	!
	!       K^d = sum_LL' W_LL'(q) vc(L) vv(L'),   sum_L vc(L) = vc,   sum_L vv(L) = vv,
	!
	!     W_LL = W_intra, W_12 = W_21 = W_inter (v2dtpvl). TPV_LAYERS = 3 (the layered code with the layer-blind W of one
	!     slab) must give the kernel of TPV_LAYERS = 1.
	!
	! A synthetic form-factor file (two orbitals one on each layer, 9 lattice vectors, 63 direct Q) and a file of Q+G
	! (four exchange vectors, Q off the mesh) are written in the layout of utils/wtb_formfactor.py and compared with sums
	! over R and G written out here, for several pairs of k-points, the diagonal elements included, and several Q in a row.

	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	use bse_formfactor, only: ff_data, ff_read, ff_destroy, ff_set_layers, ff_direct_vertices_l, ff_direct_vertices_kq, &
		ff_direct_vertices_kql, ff_direct_vertices, ff_layer_contract, ff_exchange_setup_q, ff_adopt_exchange, &
		ff_exchange_element, ff_exciton_density
	use input_variables, only: tpv_kappa,tpv_qtf,tpv_hwp,tpv_thickness,tpv_alpha,tpv_layersep,tpv_cellavg
	use dielectric_models, only: tpv_layer_g
	implicit none

	integer,parameter :: norb=2,nr=9,ndir=63,nexc=3,nq=ndir+nexc,nex=4
	integer,parameter :: nmesh(3)=(/4,3,1/)
	real(kind=8),parameter :: pi=acos(-1.0d0)
	character(len=*),parameter :: fname='test_bse_ff_exlay.tmp.bin',xname='test_bse_ff_exlay.tmp.bin.x00000001'

	real :: lat(3,3),ed(3),zero(3),rvec(1,3),centers(3,2),sep
	complex :: sk(2,2)
	complex,external :: matrizelbsekq
	type(ff_data) :: ff,ffq,ffl
	logical :: ok
	character(len=256) :: message
	integer :: u,i,j,n1,n2,iq,ir,m,n,checks,ip,jq,ig
	integer(4) :: rv(3,nr)
	real(kind=8) :: qc(3,nq),tau(3,norb),lat8(3,3),qcx(3,nex),rc(3,nr)
	complex :: f(norb,norb,nr,nq),fx(norb,norb,nr,nex)
	integer :: pair(4,3)
	real :: qlist(3,3),qv(4),k1(3),k2(3),vd,qcart(3)
	integer :: st1(4),st2(4)
	complex :: c1(norb),c2(norb),v1(norb),v2(norb)
	complex :: vct,vvt,vcl(2),vvl(2),vcb(2),vvb(2),got,want
	real :: wdum,wq(2),gi,gx,qq,vbz,cic
	integer :: icell

	checks=0
	zero=0.0;sk=cmplx(0.0,0.0);sk(1,1)=cmplx(1.0,0.0);sk(2,2)=cmplx(1.0,0.0);centers=0.;rvec=0.
	tpv_cellavg=.false.
	ed=(/1.0,2.0,1.0/)
	lat=0.0;lat(1,1)=4.0;lat(2,2)=5.0;lat(3,3)=20.0
	sep=3.0
	tpv_kappa=4.9;tpv_qtf=2.4;tpv_hwp=25.34;tpv_thickness=2.0;tpv_alpha=1.5;tpv_layersep=sep

	ir=0
	do n2=-1,1
		do n1=-1,1
			ir=ir+1
			rv(:,ir)=(/n1,n2,0/)
			rc(:,ir)=n1*real(lat(1,:),8)+n2*real(lat(2,:),8)
		end do
	end do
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
	! one orbital on each layer, 3 A apart
	tau=0.0;tau(:,2)=(/1.0d0,1.0d0,3.0d0/)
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

	! the file of Q+G of one exciton momentum: Q = (0.3, -0.12, 0.05) b_i, G = (0,0,0), (1,0,0), (0,-1,0), (0,0,1)
	qcx(:,1)=(/0.3d0,-0.12d0,0.05d0/)
	qcx(:,2)=qcx(:,1)+(/1.0d0,0.0d0,0.0d0/)
	qcx(:,3)=qcx(:,1)+(/0.0d0,-1.0d0,0.0d0/)
	qcx(:,4)=qcx(:,1)+(/0.0d0,0.0d0,1.0d0/)
	do iq=1,nex
		do ir=1,nr
			do n=1,norb
				do m=1,norb
					fx(m,n,ir,iq)=0.25*cmplx(cos(0.4*m+1.1*n+0.31*ir+0.17*iq),sin(0.6*m-0.7*n+0.23*ir+0.09*iq))
				end do
			end do
		end do
	end do
	open(newunit=u,file=xname,access='stream',form='unformatted',status='replace')
	write(u) 'WTBFF001'
	write(u) int((/norb,nr,nex,0,nex,nmesh(1),nmesh(2),nmesh(3)/),4)
	write(u) 100.0d0
	write(u) lat8
	write(u) tau
	write(u) rv
	write(u) qcx
	write(u) fx
	close(u)

	call ff_read(fname,ff,ok,message,direct_only=.true.)
	if (.not. ok) call fail('ff_read, direct_only: '//trim(message))
	ff%direct=.true.

	! ---------------------------------------------------------------- layers
	call ff_set_layers(ff,2,wdum,ok,message)
	if (.not. ok) call fail('ff_set_layers: '//trim(message))
	call check_cmplx(cmplx(wdum,0.0),cmplx(sep,0.0),1.0,'layer distance from the orbital centres')
	call check_int(ff%nlay,2,'nlay')
	call check_cmplx(cmplx(ff%wl1(1,1),ff%wl1(1,2)),cmplx(1.0,0.5),1.0,'layer-1 weight of the pairs (1,1) and (1,2)')
	call check_cmplx(cmplx(ff%wl1(2,1),ff%wl1(2,2)),cmplx(0.5,0.0),1.0,'layer-1 weight of the pairs (2,1) and (2,2)')
	call ff_read(fname,ffl,ok,message,direct_only=.true.)
	call ff_set_layers(ffl,4,wdum,ok,message)
	if (ok) call fail('ff_set_layers accepted TPV_LAYERS = 4')
	call ff_set_layers(ffl,1,wdum,ok,message)
	call check_int(ffl%nlay,1,'TPV_LAYERS = 1 leaves one layer')
	call ff_destroy(ffl)

	pair(:,1)=(/1,1,0,0/)
	pair(:,2)=(/0,0,1,2/)
	pair(:,3)=(/3,1,1,1/)
	qlist(:,1)=(/0.31,-0.12,0.0/)
	qlist(:,2)=0.0
	qlist(:,3)=(/-0.2,0.45,0.0/)
	call states(0.4,0.9,c1,v1)
	call states(1.1,-0.5,c2,v2)

	! the layer parts of the vertices: sum over the layers = the vertices of ff_direct_vertices_kq / _ff_direct_vertices,
	! each layer part against the sum over R written out
	do jq=1,size(qlist,2)
		k1=kpt(1,1);k2=kpt(0,0)
		call ff_direct_vertices_kql(ff,k1-k2,k2,k2+qlist(:,jq),1,lat,c1,c2,v1,v2,vcl,vvl)
		call ff_direct_vertices_kq(ff,k1-k2,k2,k2+qlist(:,jq),1,lat,c1,c2,v1,v2,vct,vvt)
		call check_cmplx(vcl(1)+vcl(2),vct,1.0,'electron vertex: sum over the layers')
		call check_cmplx(vvl(1)+vvl(2),vvt,1.0,'hole vertex: sum over the layers')
		call brute(k1,k2,qlist(:,jq),(/1,1/),c1,c2,v1,v2,vcb,vvb)
		call check_cmplx(vcl(1),vcb(1),1.0,'electron vertex, layer 1, sum over R')
		call check_cmplx(vcl(2),vcb(2),1.0,'electron vertex, layer 2, sum over R')
		call check_cmplx(vvl(1),vvb(1),1.0,'hole vertex, layer 1, sum over R')
		call check_cmplx(vvl(2),vvb(2),1.0,'hole vertex, layer 2, sum over R')
	end do
	k1=kpt(2,1);k2=kpt(0,2)
	call ff_direct_vertices_l(ff,k1-k2,k2,9,lat,c1,c2,v1,v2,vcl,vvl)
	call ff_direct_vertices(ff,k1-k2,k2,9,lat,c1,c2,v1,v2,vct,vvt)
	call check_cmplx(vcl(1)+vcl(2),vct,1.0,'Q=0 electron vertex: sum over the layers')
	call check_cmplx(vvl(1)+vvl(2),vvt,1.0,'Q=0 hole vertex: sum over the layers')
	! the contraction with W_intra = W_inter = W is W times the product of the sums
	call check_cmplx(ff_layer_contract((/0.7,0.7/),vcl,vvl),0.7*vct*vvt,1.0,'contraction with equal W')
	call check_cmplx(ff_layer_contract((/1.0,0.0/),vcl,vvl),vcl(1)*vvl(1)+vcl(2)*vvl(2),1.0,'contraction, W_inter = 0')

	! v2dtpvl against tpv_layer_g (W = cell factor * g/|q|), and the sum rule of the cell average: W(q = 0) is finite
	k1=kpt(1,0);k2=0.0
	call modvec(k1,k2,qq)
	call vcell2D(lat,vbz)
	vbz=1.0/(real(product(nmesh))*vbz)
	cic=-(0.0904756)*10**3
	call tpv_layer_g(qq,tpv_thickness,tpv_layersep,tpv_kappa,tpv_qtf,tpv_hwp,ed(1),ed(3),tpv_alpha,gi,gx)
	call v2dtpvl(k1,k2,ed,nmesh,lat,1.e-6,wq)
	call check_cmplx(cmplx(wq(1),wq(2)),cmplx(vbz*cic*gi/qq,vbz*cic*gx/qq),abs(wq(1))+abs(wq(2)),'v2dtpvl against tpv_layer_g')
	call v2dtpvl(zero,zero,ed,nmesh,lat,1.e-6,wq)
	if (.not. (ieee_is_finite(wq(1)) .and. ieee_is_finite(wq(2)))) call fail('v2dtpvl at q = 0 is not finite')

	! ---------------------------------------------------------------- the kernel, layered
	! TPV_LAYERS = 3 against the layer-blind kernel, TPV_LAYERS = 2 against the sum over R and W_intra/W_inter
	! (the cell-averaged W of TPV_CELLAVG too, which v2dtpv and v2dtpvl both take around every q)
	do icell=0,1
	tpv_cellavg=(icell == 1)
	do ip=1,size(pair,2)
		k1=kpt(pair(1,ip),pair(2,ip));k2=kpt(pair(3,ip),pair(4,ip))
		st1=(/1,1,2,1+pair(1,ip)+4*pair(2,ip)/);st2=(/2,1,2,1+pair(3,ip)+4*pair(4,ip)/)
		do jq=1,size(qlist,2)
			qv=(/0.0,qlist(:,jq)/)
			ff%nlay=1
			call kernel(k1,k2,qv,st1,st2,want)
			ff%nlay=3
			call kernel(k1,k2,qv,st1,st2,got)
			call check_cmplx(got,want,abs(want),'TPV_LAYERS = 3 against TPV_LAYERS = 1')
			ff%nlay=2
			call kernel(k1,k2,qv,st1,st2,got)
			call expected_layers(k1,k2,qlist(:,jq),pair(:,ip),want,vd)
			call check_cmplx(got,want,vd,'TPV_LAYERS = 2 kernel')
		end do
	end do
	! the diagonal element of the layered kernel: ec - ev plus the contraction of the layer parts of <c|c> and <v|v>
	ff%nlay=2
	k1=kpt(2,1)
	st1=(/1,1,2,1+2+4*1/);st2=st1
	qv=(/0.0,qlist(:,1)/)
	call kernel_same(k1,qv,st1,got)
	call expected_diag(k1,qlist(:,1),want,vd)
	call check_cmplx(got,want,vd,'TPV_LAYERS = 2 diagonal element')
	ff%nlay=1
	end do
	tpv_cellavg=.false.

	! ---------------------------------------------------------------- exchange at Q != 0
	qcart=(/real(2.0d0*pi*0.3d0/4.0d0),real(-2.0d0*pi*0.12d0/5.0d0),real(2.0d0*pi*0.05d0/20.0d0)/)
	call ff_read(xname,ffq,ok,message)
	if (.not. ok) call fail('ff_read of the exchange file: '//trim(message))
	call exchange_case(ffq,qcart,0.0)
	! a smaller cutoff leaves out the vectors with the larger |Q+G|
	call exchange_case(ffq,qcart,6.0)
	! another Q: the file is refused
	call ff_setup_dummy(ffq,qcart+(/0.1,0.0,0.0/))
	call ff_destroy(ffq)

	! the kernel with the exchange term: the element adds ff_exchange_element and does not depend on the bare potential at Q
	call ff_read(xname,ffq,ok,message)
	call exchange_kernel(ffq,qcart)
	call ff_destroy(ffq)
	call ff_destroy(ff)
	open(newunit=u,file=fname,access='stream',form='unformatted',status='old')
	close(u,status='delete')
	open(newunit=u,file=xname,access='stream',form='unformatted',status='old')
	close(u,status='delete')
	write(*,'(A,I0,A)') 'bse_ff_exlay: PASS (',checks,' checks)'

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

	subroutine kernel(k1,k2,qv,st1,st2,hz)
		! matrizelbsekq with V2DTPV and the form factors ff (its nlay), the pair st1, st2
		real,intent(in) :: k1(3),k2(3),qv(4)
		integer,intent(in) :: st1(4),st2(4)
		complex,intent(out) :: hz
		hz=matrizelbsekq('V2DTPV    ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,qv,lat,st1,2.,-1.,c1,v1,k1, &
		    st2,2.,-1.,c2,v2,k2,'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
	end subroutine kernel

	subroutine kernel_same(k1,qv,st1,hz)
		! the diagonal element: both transitions are the same one (c1, v1 at k1)
		real,intent(in) :: k1(3),qv(4)
		integer,intent(in) :: st1(4)
		complex,intent(out) :: hz
		hz=matrizelbsekq('V2DTPV    ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,qv,lat,st1,2.,-1.,c1,v1,k1, &
		    st1,2.,-1.,c1,v1,k1,'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
	end subroutine kernel_same

	subroutine layer_weights(w1m)
		real,intent(out) :: w1m(norb,norb)
		w1m=reshape((/1.0,0.5,0.5,0.0/),(/norb,norb/))
	end subroutine layer_weights

	subroutine brute(k1,k2,qcartq,nimg_idx,a1,a2,b1,b2,vcb2,vvb2)
		! layer parts (1, 2) of vc = a1^* B(k2+Q; n) a2 and vv = conjg(b1^* B(k2; n) b2) for the image n = nimg_idx of the q
		! coordinates in units of b_i / mesh
		real,intent(in) :: k1(3),k2(3),qcartq(3)
		integer,intent(in) :: nimg_idx(2)
		complex,intent(in) :: a1(norb),a2(norb),b1(norb),b2(norb)
		complex,intent(out) :: vcb2(2),vvb2(2)
		complex(kind=8) :: be(norb,norb),bh(norb,norb),t,s
		real :: wm(norb,norb)
		call layer_weights(wm)
		call bsum(real(k2+qcartq,8),nimg_idx(1),nimg_idx(2),be)
		call bsum(real(k2,8),nimg_idx(1),nimg_idx(2),bh)
		t=sum(conjg(cmplx(a1,kind=8))*matmul(be*wm,cmplx(a2,kind=8)))
		s=sum(conjg(cmplx(a1,kind=8))*matmul(be*(1.0-wm),cmplx(a2,kind=8)))
		vcb2(1)=cmplx(t);vcb2(2)=cmplx(s)
		t=sum(conjg(cmplx(b1,kind=8))*matmul(bh*wm,cmplx(b2,kind=8)))
		s=sum(conjg(cmplx(b1,kind=8))*matmul(bh*(1.0-wm),cmplx(b2,kind=8)))
		vvb2(1)=cmplx(conjg(t));vvb2(2)=cmplx(conjg(s))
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

	subroutine images(pr,nopt,opt)
		integer,intent(in) :: pr(4)
		integer,intent(out) :: nopt(2),opt(2,2)
		real(kind=8) :: x,xr
		integer :: d(2),dd
		d(1)=pr(1)-pr(3);d(2)=pr(2)-pr(4)
		do dd=1,2
			x=real(d(dd),8)/nmesh(dd)
			xr=x-anint(x)
			if (abs(abs(xr)-0.5d0) < 1.0d-9) then
				nopt(dd)=2
				opt(dd,1)=nint(0.5d0*nmesh(dd));opt(dd,2)=-nint(0.5d0*nmesh(dd))
			else
				nopt(dd)=1
				opt(dd,1)=nint(xr*nmesh(dd));opt(dd,2)=0
			end if
		end do
	end subroutine images

	subroutine expected_layers(k1,k2,qcartq,pr,e,vdd)
		! sum_LL' W_LL' vc(L) vv(L') averaged over the shortest images of k1-k2, W of the first image
		real,intent(in) :: k1(3),k2(3),qcartq(3)
		integer,intent(in) :: pr(4)
		complex,intent(out) :: e
		real,intent(out) :: vdd
		integer :: opt(2,2),nopt(2),nimg,a,b
		complex :: vcb2(2),vvb2(2),s
		real :: wq(2),qa(3)
		call images(pr,nopt,opt)
		qa=(/real(2.0d0*pi*opt(1,1)/16.0d0),real(2.0d0*pi*opt(2,1)/15.0d0),0.0/)
		call v2dtpvl(qa,zero,ed,nmesh,lat,1.e-6,wq)
		vdd=abs(wq(1))+abs(wq(2))
		s=cmplx(0.0,0.0);nimg=0
		do a=1,nopt(1)
			do b=1,nopt(2)
				call brute(k1,k2,qcartq,(/opt(1,a),opt(2,b)/),c1,c2,v1,v2,vcb2,vvb2)
				s=s+wq(1)*(vcb2(1)*vvb2(1)+vcb2(2)*vvb2(2))+wq(2)*(vcb2(1)*vvb2(2)+vcb2(2)*vvb2(1))
				nimg=nimg+1
			end do
		end do
		e=s/real(nimg)
	end subroutine expected_layers

	subroutine expected_diag(k1,qcartq,e,vdd)
		! ec - ev + the same contraction for the transition with itself (q = 0)
		real,intent(in) :: k1(3),qcartq(3)
		complex,intent(out) :: e
		real,intent(out) :: vdd
		complex :: vcb2(2),vvb2(2)
		real :: wq(2)
		call v2dtpvl(zero,zero,ed,nmesh,lat,1.e-6,wq)
		vdd=abs(wq(1))+abs(wq(2))
		call brute(k1,k1,qcartq,(/0,0/),c1,c1,v1,v1,vcb2,vvb2)
		e=cmplx(3.0,0.0)+wq(1)*(vcb2(1)*vvb2(1)+vcb2(2)*vvb2(2))+wq(2)*(vcb2(1)*vvb2(2)+vcb2(2)*vvb2(1))
	end subroutine expected_diag

	subroutine fx_bsum(k,ig,b)
		real(kind=8),intent(in) :: k(3)
		integer,intent(in) :: ig
		complex(kind=8),intent(out) :: b(norb,norb)
		integer :: irr
		b=cmplx(0.0d0,0.0d0,kind=8)
		do irr=1,nr
			b=b+exp(cmplx(0.0d0,dot_product(k,rc(:,irr)),kind=8))*cmplx(fx(:,:,irr,ig),kind=8)
		end do
	end subroutine fx_bsum

	subroutine exchange_case(fq,qcartx,ecut)
		! U(G,T) of ff_exchange_setup_q against the sums over R and over the vectors Q+G, two transitions at two k points
		type(ff_data),intent(inout) :: fq
		real,intent(in) :: qcartx(3),ecut
		integer,parameter :: dimbse=2,nk=12
		integer :: stt(4,dimbse),ik,it,ngsel
		complex :: vectorc(norb,2,nk),vectorv(norb,2,nk),elem,wantk(dimbse,dimbse)
		real :: kpts(3,nk),spin,gz,gpar,g2,vg,tz,rcut,vcell
		complex(kind=8) :: b(norb,norb),rho(dimbse,nex)
		real(kind=8) :: g(3),b1(3),b2(3),b3(3)
		real(kind=8),parameter :: cic=-0.0904756d3,hb2m2=3.80998212d0
		complex :: cc(norb),vv_(norb),aw(dimbse),rhoo(nex),wnt,kxa
		real :: kxb
		integer :: i1,i2,isel(nex),igs
		spin=2.0
		do i2=0,2
			do i1=0,3
				kpts(:,1+i1+4*i2)=kpt(i1,i2)
			end do
		end do
		stt(:,1)=(/1,1,2,5/);stt(:,2)=(/2,1,2,7/)
		do it=1,dimbse
			ik=stt(4,it)
			call states(0.3+0.2*it,0.5-0.3*it,cc,vv_)
			vectorv(:,1,ik)=vv_
			call states(0.9-0.25*it,0.2+0.4*it,cc,vv_)
			vectorc(:,2,ik)=cc
		end do
		call ff_exchange_setup_q(fq,stt,vectorc,vectorv,kpts,lat,nmesh,'2D',spin,ecut,qcartx,ok,message)
		if (.not. ok) call fail('ff_exchange_setup_q: '//trim(message))
		! the sum over G written out
		b1=(/2.0d0*pi/4.0d0,0.0d0,0.0d0/);b2=(/0.0d0,2.0d0*pi/5.0d0,0.0d0/);b3=(/0.0d0,0.0d0,2.0d0*pi/20.0d0/)
		rcut=0.5*lat(3,3)
		vcell=4.0*5.0*20.0
		ngsel=0
		wantk=cmplx(0.0,0.0)
		do ig=1,nex
			g=qcx(1,ig)*b1+qcx(2,ig)*b2+qcx(3,ig)*b3
			g2=real(dot_product(g,g))
			if (ecut > 0.0 .and. hb2m2*g2 > ecut*(1.0d0+1.0d-5)) cycle
			gpar=real(sqrt(g(1)*g(1)+g(2)*g(2)));gz=real(abs(g(3)))
			if (gpar < 1.0e-6) then
				tz=1.0-cos(gz*rcut)-gz*rcut*sin(gz*rcut)
			else
				tz=1.0+exp(-gpar*rcut)*((gz/gpar)*sin(gz*rcut)-cos(gz*rcut))
			end if
			vg=real(-2.0d0*cic*tz/(dble(nk)*dble(vcell)*g2))
			if (vg <= 1.0e-12) cycle
			ngsel=ngsel+1
			isel(ngsel)=ig
			do it=1,dimbse
				ik=stt(4,it)
				call fx_bsum(real(kpts(:,ik),8),ig,b)
				rho(it,ig)=dot_product(cmplx(vectorc(:,2,ik),kind=8),matmul(b,cmplx(vectorv(:,1,ik),kind=8)))
			end do
			do i1=1,dimbse
				do i2=1,dimbse
					wantk(i1,i2)=wantk(i1,i2)+spin*vg*cmplx(rho(i1,ig)*conjg(rho(i2,ig)))
				end do
			end do
		end do
		call check_int(fq%ng,ngsel,'number of exchange vectors used')
		call check_int(size(fq%u,2),dimbse,'U: transitions')
		do i1=1,dimbse
			do i2=1,dimbse
				elem=dot_product(fq%u(:,i2),fq%u(:,i1))
				call check_cmplx(elem,wantk(i1,i2),max(abs(wantk(i1,i2)),1.0e-12),'exchange element, sum over G and R')
			end do
		end do
		! density matrix elements of an exciton (a state over the two transitions): rho(G) = sum_T A(T)^* rho_T(G), against the
		! sums over R and the transition densities of this routine; the vector with G = 0 is the first of the file
		aw=(/cmplx(0.6,0.3),cmplx(-0.2,0.7071)/)
		rhoo=cmplx(0.0,0.0)
		call ff_exciton_density(fq,aw,rhoo)
		call check_int(fq%ig0,1,'index of the G = 0 vector')
		kxa=cmplx(0.0,0.0)
		kxb=0.0
		do igs=1,ngsel
			wnt=cmplx(0.0,0.0)
			do it=1,dimbse
				wnt=wnt+conjg(aw(it))*cmplx(rho(it,isel(igs)))
			end do
			call check_cmplx(rhoo(igs),wnt,max(abs(wnt),1.0e-12),'exciton density element, sum over G and R')
			kxb=kxb+fq%wx(igs)**2*abs(rhoo(igs))**2
		end do
		! the expectation value of the exchange term is sum_G spinf v(Q+G) |rho(G)|^2
		do i1=1,dimbse
			do i2=1,dimbse
				kxa=kxa+conjg(aw(i1))*wantk(i1,i2)*aw(i2)
			end do
		end do
		call check_cmplx(cmplx(kxb,0.0),kxa,abs(kxa),'exchange expectation value from the density elements')
	end subroutine exchange_case

	subroutine ff_setup_dummy(fq,qcartx)
		! the file of another Q is refused
		type(ff_data),intent(inout) :: fq
		real,intent(in) :: qcartx(3)
		integer,parameter :: dimbse=1,nk=12
		integer :: stt(4,dimbse)
		complex :: vectorc(norb,2,nk),vectorv(norb,2,nk)
		real :: kpts(3,nk)
		kpts=0.0;stt(:,1)=(/1,1,2,1/);vectorc=cmplx(1.0,0.0);vectorv=cmplx(1.0,0.0)
		call ff_exchange_setup_q(fq,stt,vectorc,vectorv,kpts,lat,nmesh,'2D',2.0,0.0,qcartx,ok,message)
		checks=checks+1
		if (ok) call fail('ff_exchange_setup_q accepted the file of another Q')
	end subroutine ff_setup_dummy

	subroutine exchange_kernel(fq,qcartx)
		! with the exchange term in ffd (BSE_FF_EXCHANGE) the matrix element is the one without it plus ff_exchange_element
		type(ff_data),intent(inout) :: fq
		real,intent(in) :: qcartx(3)
		integer,parameter :: nk=12
		integer :: stt(4,2),ik,it
		complex :: vectorc(norb,2,nk),vectorv(norb,2,nk),cc(norb),vv_(norb),a0,a1,x
		real :: kpts(3,nk)
		integer :: i1,i2
		do i2=0,2
			do i1=0,3
				kpts(:,1+i1+4*i2)=kpt(i1,i2)
			end do
		end do
		stt(:,1)=(/1,1,2,5/);stt(:,2)=(/2,1,2,7/)
		do it=1,2
			ik=stt(4,it)
			call states(0.3+0.2*it,0.5-0.3*it,cc,vv_)
			vectorv(:,1,ik)=vv_
			call states(0.9-0.25*it,0.2+0.4*it,cc,vv_)
			vectorc(:,2,ik)=cc
		end do
		call ff_exchange_setup_q(fq,stt,vectorc,vectorv,kpts,lat,nmesh,'2D',2.0,0.0,qcartx,ok,message)
		if (.not. ok) call fail('ff_exchange_setup_q: '//trim(message))
		qv=(/0.0,qcartx/)
		! the kernel for the pair of transitions of the two k points, without and with the exchange term
		k1=kpts(:,5);k2=kpts(:,7)
		call states(0.5,0.1,c1,v1)
		call states(0.9,0.4,c2,v2)
		! not orthogonal (<c|v> /= 0): the centre-phase exchange of the kernel without ff%exchange is not zero, and has to go
		v1=v1+cmplx(0.3,-0.2)*c1
		v2=v2+cmplx(-0.25,0.15)*c2
		ff%exchange=.false.
		call kernel_x(k1,k2,qv,stt(:,1),stt(:,2),a0)
		call ff_adopt_exchange(ff,fq)
		call check_int(merge(1,0,ff%exchange),1,'ff_adopt_exchange sets the exchange flag')
		call check_int(merge(1,0,allocated(fq%u)),0,'ff_adopt_exchange moves U')
		call kernel_x(k1,k2,qv,stt(:,1),stt(:,2),a1)
		x=ff_exchange_element(ff,1,2)
		! the kernel without it holds the bare exchange of the plain products of the eigenvector components; with it,
		! that term is replaced by ff_exchange_element (the direct term is the same in both)
		call check_cmplx(a1-a0,x-exchange_plain(k1,k2,qv),abs(x)+abs(exchange_plain(k1,k2,qv)), &
			'kernel with the form-factor exchange: direct + ff_exchange_element, without the plain exchange')
		ff%exchange=.false.
	end subroutine exchange_kernel

	subroutine kernel_x(k1,k2,qq,st1,st2,hz)
		! the kernel with the layer-blind V2DLAVG W (nlay = 1): the direct term is the same with and without ff%exchange
		real,intent(in) :: k1(3),k2(3),qq(4)
		integer,intent(in) :: st1(4),st2(4)
		complex,intent(out) :: hz
		hz=matrizelbsekq('V2DLAVG   ',1.e-6,2,ed,0.,1.,0.,0.,nmesh,qq,lat,st1,2.,-1.,c1,v1,k1, &
		    st2,2.,-1.,c2,v2,k2,'W',1,rvec,sk,sk,sk,sk,.false.,centers,ff)
	end subroutine kernel_x

	complex function exchange_plain(k1,k2,qq)
		! the centre-phase exchange term of matrizelbsekq for DFT=W without the centres of the Wannier functions
		! (use_center_phase = .false.): - V(Q) <c1|v1> conjg(...) products of the eigenvector overlaps
		real,intent(in) :: k1(3),k2(3),qq(4)
		complex :: a,b
		real :: vq,v0(3),vqv(3)
		real,external :: v2dlavg
		a=dot_product(c1,v1)
		b=dot_product(v2,c2)
		vqv=qq(2:4);v0=0.0
		vq=v2dlavg(vqv,v0,(/1.0,1.0,1.0/),nmesh,lat,1.e-6)
		exchange_plain=-vq*a*b
	end function exchange_plain

	subroutine fail(label)
		character(len=*),intent(in) :: label
		write(*,*) 'FAIL: ',label
		stop 1
	end subroutine fail

	subroutine check_int(got_,want_,label)
		integer,intent(in) :: got_,want_
		character(len=*),intent(in) :: label
		checks=checks+1
		if (got_ /= want_) then
			write(*,*) 'FAIL: ',label,got_,want_
			stop 1
		end if
	end subroutine check_int

	subroutine check_cmplx(got_,want_,scale,label)
		complex,intent(in) :: got_,want_
		real,intent(in) :: scale
		character(len=*),intent(in) :: label
		checks=checks+1
		if (.not. ieee_is_finite(real(got_)) .or. .not. ieee_is_finite(aimag(got_)) .or. &
			abs(got_-want_) > 2.0e-5*max(scale,1.0e-12)) then
			write(*,*) 'FAIL: ',label,got_,want_
			stop 1
		end if
	end subroutine check_cmplx

end program test_bse_ff_exlay
