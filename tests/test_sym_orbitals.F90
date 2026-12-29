! Tests of the module sym_orbitals (src/subroutines/sym_orbitals.F90): real spherical harmonics with the signs of BASIS_SET=,
! D^l(R), SU(2), the atom/shell layout of a basis and the orbital blocks of an operation.
!   so_ylm          orthonormal for l = 0..5 under an independent rule (Golub-Welsch nodes from dsyev, 24 shifted
!                   angles); s, p = (y, z, x) and d = (xy, yz, 3z^2-r^2, xz, x^2-y^2) with their positive
!                   normalizations at random points; independent of |r|; the f, g and h shells equal ylm(l, m) of
!                   utils/wtb_symmodels.py at three points;
!   so_dmat         D(R1) D(R2) = D(R1 R2), D D^T = 1, D(-1) = (-1)^l, D^1 = P R P^T, Y(R^-1 r) = sum_m' Y_m'(r) D_m'm at
!                   random points, for random proper and improper R and l = 0..5 (worst error < 1e-12); equal to
!                   dmat(l, R) of utils/wtb_symmodels.py for l = 1, 2, 3 and three fixed rotations (C3 about [111], a
!                   mirror, a general improper rotation);
!   so_su2          unitary, det 1, u sigma_j u^+ = sum_i R'_ij sigma_i (R' = det R R), u(R1) u(R2) = +-u(R1 R2) for
!                   random R; equal to su2 of utils/wtb_symmetrize.py for the three fixed rotations and four rotations
!                   that take the other branches of the quaternion;
!   so_basis_build  an s+p+d+p' atom and an s+p atom of another species, interleaved in the file, with a permuted d
!                   shell; the spinor layout with and without the spin column; every error case;
!   so_atom_blocks, so_apply_ug   a single s+p+d atom: u = blockdiag(1, D^1, D^2), and su2 (x) that with spinors; a
!                   permuted shell; two exchanged atoms with lattice phases against U_g(k) built orbital by orbital from
!                   its definition, with and without spinors; the error cases.
! Model mode (driven by tests/test_sym_orbitals_models.py): test_sym_orbitals.x model DIR [TOL] reads DIR/tb.dat,
! DIR/basis_set-NP or DIR/basis_set-soc and DIR/ops.dat (the operations {W|t}: a count, then W by rows and t for each)
! and checks for every operation H_pi(a)pi(b)(W n + L_b - L_a) = U_a H_ab(n) U_b^+ (S likewise; missing images count as
! zero), H(Rk) = U_g H(k) U_g^+, S(Rk) = U_g S(k) U_g^+ and U_g U_g^+ = 1 at four k points (TOL, default 1e-12), and that
! U_g c(k) are eigenvectors at Rk (residual 1e-10), with U_g from so_atom_blocks and so_apply_ug.
! Build (outside the repository tree):
!   mpifort -O0 -g -fbacktrace -fcheck=all -fopenmp -c src/subroutines/sym_orbitals.F90
!   mpifort -O0 -g -fbacktrace -fcheck=all -fopenmp tests/test_sym_orbitals.F90 sym_orbitals.o -o test_sym_orbitals.x \
!           -L/opt/local/lib -lopenblas
program test_sym_orbitals

	use sym_orbitals
	use,intrinsic :: ieee_arithmetic, only: ieee_is_nan
	!$ use omp_lib
	implicit none

	real(kind=8),parameter :: pi = 3.14159265358979323846d0
	integer :: failures,nargs
	character(len=1024) :: arg
	real(kind=8) :: tol

	failures = 0
	nargs = command_argument_count()
	if (nargs > 0) then
		call get_command_argument(1,arg)
		if (trim(arg) /= 'model' .or. nargs < 2) then
			write(*,'(A)') 'usage: test_sym_orbitals.x [model DIR [TOL]]'
			stop 1
		end if
		tol = 1.0d-12
		if (nargs > 2) then
			call get_command_argument(3,arg)
			read(arg,*) tol
		end if
		call get_command_argument(2,arg)
		call model_invariance(trim(arg),tol,failures)
	else
		call check_ylm(failures)
		call check_dmat(failures)
		call check_python(failures)
		call check_su2(failures)
		call check_basis(failures)
		call check_blocks(failures)
		call check_threads(failures)
		if (failures == 0) then
			write(*,'(A)') 'sym_orbitals: PASS'
		else
			write(*,'(A,I0,A)') 'sym_orbitals: FAIL (',failures,' failed checks)'
		end if
	end if
	if (failures /= 0) stop 1

contains

	subroutine check_ylm(failures)

		! so_ylm: orthonormality under an independent rule, the explicit s, p, d, independence of |r|, f g h against Python

		integer,intent(inout) :: failures

		! ylm(l, m) of utils/wtb_symmodels.py (the polynomial evaluated at the point), py_yL(m+l+1,p) for the points
		! p = (2,-3,6)/7, (-1,4,-8)/9, (6,-2,-9)/11 (coordinates rounded once from these fractions, as in Python)
		real(kind=8),parameter :: py_y3(7,3) = reshape((/ &
			-1.54821933216903532d-02,-3.03387789898134030d-01,-5.23670551572988474d-01,2.15419573914993806d-01, &
			3.49113701048658909d-01,-1.26411579124222517d-01,-7.91312103108618159d-02,-4.20881573061528957d-02, &
			1.26885550294235622d-01,5.99363215758613399d-01,-3.15331441530193601d-01,-1.49840803939653350d-01, &
			2.37910406801691732d-01,3.80412191036382033d-02,-9.22081643161095921d-02,2.34549989335221643d-01, &
			-1.95042835534047054d-01,-1.05980956963984879d-01,5.85128506602141107d-01,-3.12733319113628727d-01, &
			6.38364214496143223d-02 /),(/7,3/))
		real(kind=8),parameter :: py_y4(9,3) = reshape((/ &
			3.12787539583095145d-02,-3.98113542557752137d-02,-4.79983664903252061d-01,-5.26654713587370482d-01, &
			-1.57290463343306881d-02,3.51103142391580303d-01,-1.99993193709688322d-01,-2.03480255085073253d-01, &
			-3.10180976753235832d-02,2.28929395683283472d-02,1.12235086149741065d-01,-2.11703163141609196d-01, &
			-6.68944570299621732d-01,1.21296245914202294d-01,1.67236142574905350d-01,-3.96943430890517202d-01, &
			-1.01443250943035204d-01,1.53573469604202581d-02,-6.56569694453885966d-02,2.26329130594087213d-01, &
			-3.45873025865341410d-01,1.67798573044352695d-01,-1.47916243183393331d-01,-5.03395719133057917d-01, &
			4.61164034487121510d-01,-1.56689398103598776d-01,1.91499494215716659d-02 /),(/9,3/))
		real(kind=8),parameter :: py_y5(11,3) = reshape((/ &
			2.33152905297543608d-02,8.89199063910483950d-02,-7.20452663236891971d-02,-6.05787596316019639d-01, &
			-3.97861094282267680d-01,-2.42863101937846909d-01,2.65240729521511731d-01,-2.52411498465007988d-01, &
			-3.68231361209967134d-01,-8.81789071711229222d-02,4.76459873472366742d-03,4.49081865846040918d-03, &
			-6.74909252412674160d-02,-2.13263456239112220d-01,2.88347688533679702d-01,6.13685987607927919d-01, &
			1.01674232475892176d-01,-1.53421496901981952d-01,5.40651916000648991d-01,1.92757354677659254d-01, &
			-4.52751623493502023d-02,-1.24609101884507883d-02,-4.12126305255341302d-02,1.78166890245422399d-01, &
			-3.84170432346148116d-01,3.92171676542266534d-01,-8.55432461938661487d-02,3.47114825336794719d-01, &
			2.56629738581598266d-01,-5.22895568723021564d-01,2.65964145470410196d-01,-5.19653429882481616d-02, &
			-1.56503660223547732d-03 /),(/11,3/))
		integer,parameter :: nq = 12, nphi = 24, nf = 36
		real(kind=8) :: zq(nq),wq(nq),gram(nf,nf),allv(nf),r(3),y(11),y2(11),pts(3,3),cd(5)
		real(kind=8) :: st,phi,wgt,err,e2,cp
		integer :: iz,ip,l,i,j,rng

		! orthonormality: 12 Golub-Welsch nodes in z (exact to degree 23) times 24 angles shifted by half a step
		call golub_welsch(nq,zq,wq)
		gram = 0.0d0
		do iz=1,nq
			st = sqrt(1.0d0-zq(iz)*zq(iz))
			wgt = wq(iz)*2.0d0*pi/nphi
			do ip=1,nphi
				phi = 2.0d0*pi*(ip-0.5d0)/nphi
				r = (/st*cos(phi),st*sin(phi),zq(iz)/)
				do l=0,5
					call so_ylm(l,r,y(1:2*l+1))
					allv(l*l+1:(l+1)*(l+1)) = y(1:2*l+1)
				end do
				do j=1,nf
					do i=1,nf
						gram(i,j) = gram(i,j)+wgt*allv(i)*allv(j)
					end do
				end do
			end do
		end do
		err = maxval(errv(abs(gram-eye(nf))))
		call report('so_ylm orthonormal for l = 0..5 (independent 12 x 24 rule):',err,1.0d-13,failures)

		! the explicit shapes with their positive constants, and the normalization inside so_ylm
		rng = 12345
		err = 0.0d0
		e2 = 0.0d0
		cp = sqrt(3.0d0/(4.0d0*pi))
		cd = (/sqrt(15.0d0/(4.0d0*pi)),sqrt(15.0d0/(4.0d0*pi)),sqrt(5.0d0/(16.0d0*pi)),sqrt(15.0d0/(4.0d0*pi)), &
			sqrt(15.0d0/(16.0d0*pi))/)
		do ip=1,25
			call random_unit(rng,r)
			call so_ylm(0,r,y(1:1))
			err = max(err,errv(abs(y(1)-1.0d0/sqrt(4.0d0*pi))))
			call so_ylm(1,r,y(1:3))
			err = max(err,errv(abs(y(1)-cp*r(2))),errv(abs(y(2)-cp*r(3))),errv(abs(y(3)-cp*r(1))))
			call so_ylm(2,r,y(1:5))
			err = max(err,errv(abs(y(1)-cd(1)*r(1)*r(2))),errv(abs(y(2)-cd(2)*r(2)*r(3))), &
				errv(abs(y(3)-cd(3)*(3.0d0*r(3)**2-1.0d0))),errv(abs(y(4)-cd(4)*r(1)*r(3))), &
				errv(abs(y(5)-cd(5)*(r(1)**2-r(2)**2))))
			! |r| = 2.7, and 1e-200 and 1e200, where |r|^2 underflows or overflows
			do l=0,5
				call so_ylm(l,r,y(1:2*l+1))
				call so_ylm(l,2.7d0*r,y2(1:2*l+1))
				e2 = max(e2,maxval(errv(abs(y2(1:2*l+1)-y(1:2*l+1)))))
				call so_ylm(l,1.0d-200*r,y2(1:2*l+1))
				e2 = max(e2,maxval(errv(abs(y2(1:2*l+1)-y(1:2*l+1)))))
				call so_ylm(l,1.0d200*r,y2(1:2*l+1))
				e2 = max(e2,maxval(errv(abs(y2(1:2*l+1)-y(1:2*l+1)))))
			end do
		end do
		call report('so_ylm s, p = (y,z,x), d = (xy,yz,3z^2-r^2,xz,x^2-y^2), positive constants:',err,1.0d-14,failures)
		call report('so_ylm does not depend on |r| (2.7, 1e-200, 1e200):',e2,1.0d-14,failures)

		! f, g, h shells against ylm(l, m) of utils/wtb_symmodels.py
		pts(:,1) = (/2.0d0/7.0d0,-3.0d0/7.0d0,6.0d0/7.0d0/)
		pts(:,2) = (/-1.0d0/9.0d0,4.0d0/9.0d0,-8.0d0/9.0d0/)
		pts(:,3) = (/6.0d0/11.0d0,-2.0d0/11.0d0,-9.0d0/11.0d0/)
		err = 0.0d0
		do ip=1,3
			call so_ylm(3,pts(:,ip),y(1:7))
			err = max(err,maxval(errv(abs(y(1:7)-py_y3(:,ip)))))
			call so_ylm(4,pts(:,ip),y(1:9))
			err = max(err,maxval(errv(abs(y(1:9)-py_y4(:,ip)))))
			call so_ylm(5,pts(:,ip),y(1:11))
			err = max(err,maxval(errv(abs(y(1:11)-py_y5(:,ip)))))
		end do
		call report('so_ylm f, g, h = ylm(l, m) of utils/wtb_symmodels.py at three points:',err,1.0d-13,failures)

	end subroutine check_ylm

	subroutine check_dmat(failures)

		! so_dmat: representation, orthogonality, inversion, D^1 = P R P^T and the defining relation, l = 0..5

		integer,intent(inout) :: failures

		real(kind=8),allocatable :: d1(:,:),d2(:,:),d12(:,:)
		real(kind=8) :: r1(3,3),r2(3,3),r12(3,3),pm(3,3),x(3),xr(3),y(11),yr(11)
		real(kind=8) :: ehom,eorth,einv,ep,erel
		integer :: rng,it,l,n,ip

		! P: rows m = -1, 0, 1 of the p orbitals (y, z, x)
		pm(1,:) = (/0.0d0,1.0d0,0.0d0/)
		pm(2,:) = (/0.0d0,0.0d0,1.0d0/)
		pm(3,:) = (/1.0d0,0.0d0,0.0d0/)
		rng = 2024
		ehom = 0.0d0
		eorth = 0.0d0
		einv = 0.0d0
		ep = 0.0d0
		erel = 0.0d0
		do it=1,16
			call random_rotation(rng,mod(it,2) == 0,r1)
			call random_rotation(rng,mod(it,3) == 0,r2)
			r12 = matmul(r1,r2)
			do l=0,5
				n = 2*l+1
				allocate(d1(n,n),d2(n,n),d12(n,n))
				call so_dmat(l,r1,d1)
				call so_dmat(l,r2,d2)
				call so_dmat(l,r12,d12)
				ehom = max(ehom,maxval(errv(abs(matmul(d1,d2)-d12))))
				eorth = max(eorth,maxval(errv(abs(matmul(d1,transpose(d1))-eye(n)))))
				do ip=1,4
					call random_unit(rng,x)
					xr = matmul(transpose(r1),x)
					call so_ylm(l,x,y(1:n))
					call so_ylm(l,xr,yr(1:n))
					erel = max(erel,maxval(errv(abs(yr(1:n)-matmul(y(1:n),d1)))))
				end do
				if (l == 1) ep = max(ep,maxval(errv(abs(d1-matmul(matmul(pm,r1),transpose(pm))))))
				deallocate(d1,d2,d12)
			end do
		end do
		do l=0,5
			n = 2*l+1
			allocate(d1(n,n))
			call so_dmat(l,-eye(3),d1)
			einv = max(einv,maxval(errv(abs(d1-(-1)**l*eye(n)))))
			deallocate(d1)
		end do
		call report('so_dmat D(R1) D(R2) = D(R1 R2), l = 0..5, proper and improper:',ehom,1.0d-12,failures)
		call report('so_dmat orthogonal, l = 0..5:',eorth,1.0d-12,failures)
		call report('so_dmat D(-1) = (-1)^l, l = 0..5:',einv,1.0d-12,failures)
		call report('so_dmat D^1 = P R P^T, P = ((0,1,0),(0,0,1),(1,0,0)):',ep,1.0d-12,failures)
		call report('so_dmat Y(R^-1 r)_m = sum_m'' Y_m''(r) D_m''m at random points, l = 0..5:',erel,1.0d-12,failures)

	end subroutine check_dmat

	subroutine check_python(failures)

		! so_dmat against dmat(l, R) of utils/wtb_symmodels.py

		integer,intent(inout) :: failures

		! dmat(l, R) of utils/wtb_symmodels.py, py_dL_X(m'+l+1,m+l+1) = M.dmat(L, R_X)[m'+l][m+l], for
		! R_c3 = ((0,0,1),(1,0,0),(0,1,0)) (C3+ about [111]), R_mir = ((7,-4,-4),(-4,1,-8),(-4,-8,1))/9 (mirror with the
		! normal (1,2,2)/3) and R_imp = -R(q) with q = (1,2,3,4)/sqrt(30) (entries -integer/30), see fixed_rotations
		real(kind=8),parameter :: py_d1_c3(3,3) = reshape((/ &
			0.00000000000000000d+00,1.00000000000000022d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,9.99999999999999889d-01,9.99999999999999889d-01,-0.00000000000000000d+00, &
			0.00000000000000000d+00 /),(/3,3/))
		real(kind=8),parameter :: py_d2_c3(5,5) = reshape((/ &
			0.00000000000000000d+00,9.99999999999999889d-01,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			9.99999999999999889d-01,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			-5.00000000000000000d-01,-0.00000000000000000d+00,8.66025403784438819d-01,9.99999999999999889d-01, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-0.00000000000000000d+00,-8.66025403784438597d-01,-0.00000000000000000d+00, &
			-4.99999999999999889d-01 /),(/5,5/))
		real(kind=8),parameter :: py_d3_c3(7,7) = reshape((/ &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-7.90569415042094770d-01, &
			0.00000000000000000d+00,-6.12372435695794692d-01,0.00000000000000000d+00,-0.00000000000000000d+00, &
			1.00000000000000022d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-6.12372435695794359d-01,0.00000000000000000d+00,7.90569415042094992d-01, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-6.12372435695794470d-01,0.00000000000000000d+00,7.90569415042094770d-01, &
			9.68245836551854144d-01,-0.00000000000000000d+00,-2.50000000000000111d-01,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00,-0.00000000000000000d+00,0.00000000000000000d+00,-7.90569415042094992d-01, &
			0.00000000000000000d+00,-6.12372435695794692d-01,-2.49999999999999833d-01,-0.00000000000000000d+00, &
			-9.68245836551854255d-01,-0.00000000000000000d+00,0.00000000000000000d+00,-0.00000000000000000d+00, &
			0.00000000000000000d+00 /),(/7,7/))
		real(kind=8),parameter :: py_d1_mir(3,3) = reshape((/ &
			1.11111111111111105d-01,-8.88888888888889062d-01,-4.44444444444444420d-01,-8.88888888888888840d-01, &
			1.11111111111111133d-01,-4.44444444444444420d-01,-4.44444444444444420d-01,-4.44444444444444531d-01, &
			7.77777777777777790d-01 /),(/3,3/))
		real(kind=8),parameter :: py_d2_mir(5,5) = reshape((/ &
			2.83950617283950546d-01,3.45679012345678938d-01,6.84266985706223241d-01,-4.93827160493827022d-01, &
			-2.96296296296296280d-01,3.45679012345678938d-01,8.02469135802468925d-01,-1.71066746426555810d-01, &
			3.45679012345678938d-01,2.96296296296296280d-01,6.84266985706223019d-01,-1.71066746426555755d-01, &
			-4.81481481481481566d-01,-8.55333732132778635d-02,-5.13200239279667403d-01,-4.93827160493827022d-01, &
			3.45679012345678938d-01,-8.55333732132779329d-02,2.83950617283950546d-01,-7.40740740740740700d-01, &
			-2.96296296296296169d-01,2.96296296296296113d-01,-5.13200239279667181d-01,-7.40740740740740256d-01, &
			1.11111111111111077d-01 /),(/5,5/))
		real(kind=8),parameter :: py_d3_mir(7,7) = reshape((/ &
			2.48285322359396571d-01,1.68003411713523815d-01,-4.03767811127247800d-01,1.38810542010134624d-01, &
			8.50037497109995321d-01,4.03208188112456553d-02,-6.03566529492455262d-02,1.68003411713524009d-01, &
			3.16872427983539151d-01,-4.94512555911104656d-01,1.70007499421999109d-01,-3.64377672776603267d-01, &
			4.93827160493827244d-01,4.70409552797866892d-01,-4.03767811127247800d-01,-4.94512555911104490d-01, &
			1.93415637860082312d-01,5.10730371609112499d-01,2.13991769547325045d-01,4.68485579284204368d-01, &
			1.70007499421999053d-01,1.38810542010134569d-01,1.70007499421999136d-01,5.10730371609112499d-01, &
			-1.63237311385459494d-01,2.55365185804556416d-01,-1.27505624566499387d-01,7.63457981055740476d-01, &
			8.50037497109995321d-01,-3.64377672776603212d-01,2.13991769547324850d-01,2.55365185804556138d-01, &
			-1.27572016460905241d-01,7.80809298807007834d-02,-1.06254687138749415d-01,4.03208188112455512d-02, &
			4.93827160493827078d-01,4.68485579284204312d-01,-1.27505624566499304d-01,7.80809298807006447d-02, &
			6.04938271604938516d-01,-3.83047778706834374d-01,-6.03566529492456233d-02,4.70409552797866726d-01, &
			1.70007499421999025d-01,7.63457981055740253d-01,-1.06254687138749429d-01,-3.83047778706834485d-01, &
			-7.27023319615912045d-02 /),(/7,7/))
		real(kind=8),parameter :: py_d1_imp(3,3) = reshape((/ &
			3.33333333333333315d-01,-9.33333333333333459d-01,-1.33333333333333304d-01,-6.66666666666666630d-01, &
			-1.33333333333333331d-01,-7.33333333333333282d-01,-6.66666666666666630d-01,-3.33333333333333370d-01, &
			6.66666666666666630d-01 /),(/3,3/))
		real(kind=8),parameter :: py_d2_imp(5,5) = reshape((/ &
			3.11111111111111116d-01,5.11111111111111072d-01,5.38860251243650890d-01,-5.77777777777777724d-01, &
			1.33333333333333387d-01,-1.55555555555555530d-01,5.77777777777777724d-01,2.15544100497460284d-01, &
			7.02222222222222081d-01,3.20000000000000062d-01,8.46780394811450954d-01,1.53960071783900226d-01, &
			-4.73333333333333495d-01,1.69356078962290185d-01,8.08290376865475474d-02,4.44444444444443906d-02, &
			3.11111111111111116d-01,7.69800358919500299d-02,1.55555555555555530d-01,-9.33333333333333459d-01, &
			-3.99999999999999745d-01,5.33333333333333104d-01,-6.58179306876173320d-01,-3.46666666666666456d-01, &
			4.66666666666666619d-02 /),(/5,5/))
		real(kind=8),parameter :: py_d3_imp(7,7) = reshape((/ &
			9.37037037037038167d-02,3.30227506064102505d-01,-6.46931662644275818d-01,3.96807285653721031d-01, &
			4.99758295488393900d-01,-1.07777548682459839d-01,2.11703703703703727d-01,-3.88289485152296276d-01, &
			-3.11111111111110408d-02,-4.35691588734310020d-01,-1.60657086953789136d-01,-2.38927645434944103d-01, &
			7.46666666666667034d-01,1.34268326641448221d-01,-9.61073645169987500d-02,-6.88673801547780240d-01, &
			-2.83333333333333215d-01,5.20743374947238435d-01,-1.97777777777777747d-01,-1.36329303571703364d-01, &
			-3.27625702323619816d-01,-6.16058536758728792d-01,-2.52461136641668638d-01,3.71959553533742049d-01, &
			1.94074074074074066d-01,4.09155508887116159d-01,-2.40985630430683787d-02,4.61224052805299212d-01, &
			5.70906433996500318d-01,-2.67036780191996392d-01,7.77777777777776819d-02,1.85979776766870858d-01, &
			-2.33333333333333115d-01,1.72168450386945115d-01,6.91399249211842037d-01,3.21155321831572138d-01, &
			-1.06666666666666646d-01,2.88118631259785596d-01,1.96231156207842455d-01,5.13694437685130012d-01, &
			6.03555555555555734d-01,-3.68512123525380209d-01,-1.50370370370370376d-01,5.18928938100732595d-01, &
			2.89756531827369712d-01,6.59393452842517491d-01,-4.10249347042711598d-01,1.33361108218195246d-01, &
			-5.70370370370371360d-02 /),(/7,7/))
		real(kind=8) :: rc3(3,3),rmir(3,3),rimp(3,3),err

		call fixed_rotations(rc3,rmir,rimp)
		err = 0.0d0
		call cmp_dmat(1,rc3,py_d1_c3,err)
		call cmp_dmat(2,rc3,py_d2_c3,err)
		call cmp_dmat(3,rc3,py_d3_c3,err)
		call cmp_dmat(1,rmir,py_d1_mir,err)
		call cmp_dmat(2,rmir,py_d2_mir,err)
		call cmp_dmat(3,rmir,py_d3_mir,err)
		call cmp_dmat(1,rimp,py_d1_imp,err)
		call cmp_dmat(2,rimp,py_d2_imp,err)
		call cmp_dmat(3,rimp,py_d3_imp,err)
		call report('so_dmat = dmat(l, R) of utils/wtb_symmodels.py, l = 1..3, C3 [111], mirror, improper:',err,1.0d-12, &
			failures)

	end subroutine check_python

	subroutine cmp_dmat(l,rot,ref,err)

		integer,intent(in) :: l
		real(kind=8),intent(in) :: rot(3,3),ref(:,:)
		real(kind=8),intent(inout) :: err

		real(kind=8) :: d(2*l+1,2*l+1)

		call so_dmat(l,rot,d)
		err = max(err,maxval(errv(abs(d-ref))))

	end subroutine cmp_dmat

	subroutine check_su2(failures)

		! so_su2: SU(2), the adjoint action on the Pauli matrices, the projective product, and su2 of wtb_symmetrize.py

		integer,intent(inout) :: failures

		! su2(det(R) R) of utils/wtb_symmetrize.py, py_su2_X(1/2 = real/imaginary part,i,j), for the rotations of
		! check_python and for the rotations of the integer quaternions (3,1,1,1) (trace > 0), (1,4,1,2) (largest
		! diagonal element x), (1,0,3,1) (y) and (1,1,2,5) (z), entries integer/N as in int_quat_rot
		real(kind=8),parameter :: py_su2_c3(2,2,2) = reshape((/ &
			5.00000000000000000d-01,-5.00000000000000000d-01,5.00000000000000000d-01,-5.00000000000000000d-01, &
			-5.00000000000000000d-01,-5.00000000000000000d-01,5.00000000000000000d-01,5.00000000000000000d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_mir(2,2,2) = reshape((/ &
			0.00000000000000000d+00,-6.66666666666666630d-01,6.66666666666666630d-01,-3.33333333333333315d-01, &
			-6.66666666666666630d-01,-3.33333333333333315d-01,0.00000000000000000d+00,6.66666666666666630d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_imp(2,2,2) = reshape((/ &
			1.82574185835055386d-01,-7.30296743340221433d-01,5.47722557505166185d-01,-3.65148371670110772d-01, &
			-5.47722557505166185d-01,-3.65148371670110772d-01,1.82574185835055386d-01,7.30296743340221433d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_qtr(2,2,2) = reshape((/ &
			8.66025403784438597d-01,-2.88675134594812921d-01,2.88675134594812921d-01,-2.88675134594812921d-01, &
			-2.88675134594812921d-01,-2.88675134594812921d-01,8.66025403784438597d-01,2.88675134594812921d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_qx(2,2,2) = reshape((/ &
			2.13200716355610442d-01,-4.26401432711220885d-01,2.13200716355610442d-01,-8.52802865422441769d-01, &
			-2.13200716355610442d-01,-8.52802865422441769d-01,2.13200716355610442d-01,4.26401432711220885d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_qy(2,2,2) = reshape((/ &
			3.01511344577763574d-01,-3.01511344577763574d-01,9.04534033733290888d-01,0.00000000000000000d+00, &
			-9.04534033733290888d-01,-0.00000000000000000d+00,3.01511344577763574d-01,3.01511344577763574d-01 /),(/2,2,2/))
		real(kind=8),parameter :: py_su2_qz(2,2,2) = reshape((/ &
			1.79605302026774910d-01,-8.98026510133874467d-01,3.59210604053549876d-01,-1.79605302026774910d-01, &
			-3.59210604053549876d-01,-1.79605302026774910d-01,1.79605302026774910d-01,8.98026510133874467d-01 /),(/2,2,2/))
		complex(kind=8) :: u(2,2),u1(2,2),u2(2,2),u12(2,2),sig(2,2,3),lhs(2,2),rhs(2,2),prod(2,2),eye2(2,2)
		real(kind=8) :: r1(3,3),r2(3,3),r12(3,3),rp(3,3),rc3(3,3),rmir(3,3),rimp(3,3),rq(3,3)
		real(kind=8) :: eun,edet,eadj,eprod,epy
		integer :: rng,it,j

		sig(:,:,1) = reshape((/(0.0d0,0.0d0),(1.0d0,0.0d0),(1.0d0,0.0d0),(0.0d0,0.0d0)/),(/2,2/))
		sig(:,:,2) = reshape((/(0.0d0,0.0d0),(0.0d0,1.0d0),(0.0d0,-1.0d0),(0.0d0,0.0d0)/),(/2,2/))
		sig(:,:,3) = reshape((/(1.0d0,0.0d0),(0.0d0,0.0d0),(0.0d0,0.0d0),(-1.0d0,0.0d0)/),(/2,2/))
		eye2 = reshape((/(1.0d0,0.0d0),(0.0d0,0.0d0),(0.0d0,0.0d0),(1.0d0,0.0d0)/),(/2,2/))
		rng = 777
		eun = 0.0d0
		edet = 0.0d0
		eadj = 0.0d0
		eprod = 0.0d0
		do it=1,40
			call random_rotation(rng,mod(it,2) == 0,r1)
			call random_rotation(rng,mod(it,3) == 0,r2)
			r12 = matmul(r1,r2)
			call so_su2(r1,u1)
			call so_su2(r2,u2)
			call so_su2(r12,u12)
			eun = max(eun,maxval(errv(abs(matmul(u1,conjg(transpose(u1)))-eye2))))
			edet = max(edet,errv(abs(u1(1,1)*u1(2,2)-u1(1,2)*u1(2,1)-(1.0d0,0.0d0))))
			rp = r1
			if (det3(r1) < 0.0d0) rp = -r1
			do j=1,3
				lhs = matmul(u1,matmul(sig(:,:,j),conjg(transpose(u1))))
				rhs = rp(1,j)*sig(:,:,1)+rp(2,j)*sig(:,:,2)+rp(3,j)*sig(:,:,3)
				eadj = max(eadj,maxval(errv(abs(lhs-rhs))))
			end do
			prod = matmul(u1,u2)
			eprod = max(eprod,min(maxval(errv(abs(prod-u12))),maxval(errv(abs(prod+u12)))))
		end do
		call report('so_su2 unitary:',eun,1.0d-14,failures)
		call report('so_su2 det u = 1:',edet,1.0d-14,failures)
		call report('so_su2 u sigma_j u^+ = sum_i R''_ij sigma_i, R'' = det(R) R:',eadj,1.0d-14,failures)
		call report('so_su2 u(R1) u(R2) = +-u(R1 R2):',eprod,1.0d-14,failures)

		call fixed_rotations(rc3,rmir,rimp)
		epy = 0.0d0
		call so_su2(rc3,u)
		call cmp_su2(u,py_su2_c3,epy)
		call so_su2(rmir,u)
		call cmp_su2(u,py_su2_mir,epy)
		call so_su2(rimp,u)
		call cmp_su2(u,py_su2_imp,epy)
		call int_quat_rot(3,1,1,1,rq)
		call so_su2(rq,u)
		call cmp_su2(u,py_su2_qtr,epy)
		call int_quat_rot(1,4,1,2,rq)
		call so_su2(rq,u)
		call cmp_su2(u,py_su2_qx,epy)
		call int_quat_rot(1,0,3,1,rq)
		call so_su2(rq,u)
		call cmp_su2(u,py_su2_qy,epy)
		call int_quat_rot(1,1,2,5,rq)
		call so_su2(rq,u)
		call cmp_su2(u,py_su2_qz,epy)
		call report('so_su2 = su2(det(R) R) of utils/wtb_symmetrize.py, seven rotations, all four branches:',epy,1.0d-14, &
			failures)

	end subroutine check_su2

	subroutine cmp_su2(u,ref,err)

		complex(kind=8),intent(in) :: u(2,2)
		real(kind=8),intent(in) :: ref(2,2,2)
		real(kind=8),intent(inout) :: err

		err = max(err,maxval(errv(abs(u-cmplx(ref(1,:,:),ref(2,:,:),kind=8)))))

	end subroutine cmp_su2

	subroutine check_basis(failures)

		! so_basis_build on a two-species basis with interleaved orbitals, its spinor layouts, and every error case

		integer,intent(inout) :: failures

		integer,parameter :: n1 = 16, n2 = 32
		character(len=16) :: sp1(n1),sp2(n2),spx(n2)
		character(len=16),allocatable :: spa(:)
		real(kind=8) :: t1(n1,3),t2(n2,3),tx(n2,3),cmo(3),cs(3),mean(3)
		real(kind=8),allocatable :: ta(:,:)
		integer :: l1(n1),m1(n1),s1(n1),l2(n2),m2(n2),s2(n2),lx(n2),mx(n2),sx(n2)
		integer,allocatable :: la(:),ma(:),sa(:)
		type(so_basis) :: b
		logical :: ok,good
		character(len=400) :: msg
		integer :: i

		! file order: Mo s | Mo p | S s | Mo d with m = 2,-2,0,1,-1 | S p | Mo p (second zeta)
		sp1 = 'Mo'
		sp1(5) = 'S'
		sp1(11:13) = 'S'
		l1 = (/0,1,1,1,0,2,2,2,2,2,1,1,1,1,1,1/)
		m1 = (/0,-1,0,1,0,2,-2,0,1,-1,-1,0,1,-1,0,1/)
		s1 = 0
		cmo = (/0.1d0,0.2d0,0.3d0/)
		cs = (/1.5d0,0.8d0,1.2d0/)
		mean = 0.0d0
		do i=1,n1
			if (sp1(i) == 'Mo') then
				! centres spread by up to 2e-4 Angstrom, below the tolerance 1e-3: apos is their mean
				t1(i,:) = cmo+1.0d-5*(/dble(i),-dble(i),0.5d0*i/)
				mean = mean+t1(i,:)
			else
				t1(i,:) = cs
			end if
		end do
		mean = mean/12.0d0
		call so_basis_build(n1,.false.,t1,sp1,l1,m1,s1,1.0d-3,b,ok,msg)
		good = ok
		if (ok) then
			good = b%norb == 16 .and. b%nsp == 16 .and. (.not. b%soc) .and. b%natom == 2 .and. b%nshell == 6 .and. &
				b%lmax == 2
			good = good .and. b%aspec(1) == 'Mo' .and. b%aspec(2) == 'S' .and. all(b%anorb == (/12,4/))
			good = good .and. size(b%aorb,1) == 12 .and. all(b%aorb(:,1) == (/1,2,3,4,6,7,8,9,10,14,15,16/))
			good = good .and. all(b%aorb(:,2) == (/5,11,12,13,0,0,0,0,0,0,0,0/))
			good = good .and. all(b%ash1 == (/1,5/)) .and. all(b%ansh == (/4,2/))
			good = good .and. all(b%sh_atom == (/1,1,1,1,2,2/)) .and. all(b%sh_l == (/0,1,2,1,0,1/))
			good = good .and. all(b%sh_zeta == (/1,1,1,2,1,1/))
			good = good .and. all(b%sh_orb(1:5,3) == (/7,10,8,9,6/)) .and. all(b%sh_orb(6:,3) == 0)
			good = good .and. all(b%sh_orb(1:3,4) == (/14,15,16/)) .and. all(b%sh_orb(1:3,6) == (/11,12,13/))
			good = good .and. b%sh_orb(1,1) == 1 .and. b%sh_orb(1,5) == 5 .and. all(b%sh_orb(1:3,2) == (/2,3,4/))
			good = good .and. all(b%atom_of == (/1,1,1,1,2,1,1,1,1,1,2,2,2,1,1,1/))
			good = good .and. all(b%shell_of == (/1,2,2,2,5,3,3,3,3,3,6,6,6,4,4,4/)) .and. all(b%m_of == m1)
			good = good .and. maxval(errv(abs(b%apos(:,1)-mean))) < 1.0d-14 .and. maxval(errv(abs(b%apos(:,2)-cs))) < 1.0d-14
			good = good .and. so_same_kind(b,1,1) .and. so_same_kind(b,2,2) .and. (.not. so_same_kind(b,1,2))
		end if
		call expect(good,'so_basis_build: Mo s+p+d+p'' and S s+p, interleaved in the file, permuted d shell',failures)

		! the same basis as spin-major spinors
		sp2(1:n1) = sp1
		sp2(n1+1:n2) = sp1
		t2(1:n1,:) = t1
		t2(n1+1:n2,:) = t1
		l2(1:n1) = l1
		l2(n1+1:n2) = l1
		m2(1:n1) = m1
		m2(n1+1:n2) = m1
		s2(1:n1) = 1
		s2(n1+1:n2) = -1
		call so_basis_build(n2,.true.,t2,sp2,l2,m2,s2,1.0d-3,b,ok,msg)
		good = ok
		if (ok) good = b%norb == 32 .and. b%nsp == 16 .and. b%soc .and. b%natom == 2 .and. b%nshell == 6 .and. &
			all(b%aorb(:,1) == (/1,2,3,4,6,7,8,9,10,14,15,16/)) .and. all(b%sh_zeta == (/1,1,1,2,1,1/)) .and. &
			all(b%atom_of == (/1,1,1,1,2,1,1,1,1,1,2,2,2,1,1,1/))
		call expect(good,'so_basis_build: the same basis as spin-major spinors (spin column +1, -1)',failures)
		sx = 0
		call so_basis_build(n2,.true.,t2,sp2,l2,m2,sx,1.0d-3,b,ok,msg)
		call expect(ok .and. b%nsp == 16 .and. b%natom == 2,'so_basis_build: spinors without the spin column',failures)

		! every error case
		allocate(ta(0,3),spa(0),la(0),ma(0),sa(0))
		call expect_refusal('an empty basis',0,.false.,ta,spa,la,ma,sa,failures)
		deallocate(ta,spa,la,ma,sa)
		lx(1:n1) = l1
		lx(5) = -1
		call expect_refusal('a missing l (no l, m columns)',n1,.false.,t1,sp1,lx(1:n1),m1,s1,failures)
		lx(1:n1) = l1
		lx(1) = 6
		call expect_refusal('l above so_lmax',n1,.false.,t1,sp1,lx(1:n1),m1,s1,failures)
		mx(1:n1) = m1
		mx(3) = 2
		call expect_refusal('|m| > l',n1,.false.,t1,sp1,l1,mx(1:n1),s1,failures)
		ta = t1(1:15,:)
		call expect_refusal('an incomplete shell (last orbital missing)',15,.false.,ta,sp1(1:15),l1(1:15),m1(1:15), &
			s1(1:15),failures)
		mx(1:n1) = m1
		mx(4) = 0
		call expect_refusal('a repeated m (p shell with m = -1 0 0)',n1,.false.,t1,sp1,l1,mx(1:n1),s1,failures)
		lx(1:n1) = l1
		mx(1:n1) = m1
		lx(8) = 1
		mx(8) = 0
		call expect_refusal('a d shell interrupted by an orbital of l = 1',n1,.false.,t1,sp1,lx(1:n1),mx(1:n1),s1,failures)
		ta = t2(1:31,:)
		call expect_refusal('an odd norb with spin-orbit coupling',31,.true.,ta,sp2(1:31),l2(1:31),m2(1:31),s2(1:31), &
			failures)
		spx = sp2
		spx(n1+5) = 'Se'
		call expect_refusal('spinor rows of another species',n2,.true.,t2,spx,l2,m2,s2,failures)
		tx = t2
		tx(n1+3,1) = tx(n1+3,1)+0.01d0
		call expect_refusal('spinor rows with another centre',n2,.true.,tx,sp2,l2,m2,s2,failures)
		mx = m2
		mx(n1+2) = 1
		call expect_refusal('spinor rows with another m',n2,.true.,t2,sp2,l2,mx,s2,failures)
		sx = s2
		sx(3) = -1
		call expect_refusal('spinor rows with a wrong spin',n2,.true.,t2,sp2,l2,m2,sx,failures)
		spx(1:n1) = 'Carbon_A1'
		spx(5) = 'Carbon_A2'
		spx(11:13) = 'Carbon_A2'
		call expect_refusal('two species with the same first 8 characters',n1,.false.,t1,spx(1:n1),l1,m1,s1,failures)

	end subroutine check_basis

	subroutine expect_refusal(what,norb,soc,tau,spec,lq,mq,spin,failures)

		! so_basis_build must refuse the basis, with a message

		character(len=*),intent(in) :: what
		integer,intent(in) :: norb
		logical,intent(in) :: soc
		real(kind=8),intent(in) :: tau(norb,3)
		character(len=*),intent(in) :: spec(norb)
		integer,intent(in) :: lq(norb),mq(norb),spin(norb)
		integer,intent(inout) :: failures

		type(so_basis) :: b
		logical :: ok
		character(len=400) :: msg

		call so_basis_build(norb,soc,tau,spec,lq,mq,spin,1.0d-3,b,ok,msg)
		call expect((.not. ok) .and. len_trim(msg) > 0,'so_basis_build refuses '//what//': '//trim(msg),failures)

	end subroutine expect_refusal

	subroutine check_blocks(failures)

		! so_atom_blocks and so_apply_ug

		integer,intent(inout) :: failures

		character(len=16) :: spx(18),spy(16)
		real(kind=8) :: t9(9,3),t18(18,3),ty(16,3),rot(3,3),d1(3,3),d2(5,5),ex(9,9),lcart(3,2),rk(3),cy(3),hexw(3,3)
		real(kind=8) :: err,errs,eperm,eug,euc,xr(2)
		real(kind=8),allocatable :: ty8(:,:)
		integer :: lx(18),mx(18),sx(18),ly(16),my(16),sy(16),rng,it,i,j,p,q,ss,sd,n,ns
		complex(kind=8) :: s2m(2,2),exs(18,18)
		complex(kind=8),allocatable :: u(:,:),uref(:,:),c(:,:),uc(:,:),eyec(:,:)
		type(so_basis) :: b
		type(so_atomblock),allocatable :: blk(:)
		logical :: ok,good
		character(len=400) :: msg

		! one atom X with s, p, d at the origin (and its spinor layout): u = blockdiag(1, D^1, D^2)
		spx = 'X'
		lx(1:9) = (/0,1,1,1,2,2,2,2,2/)
		mx(1:9) = (/0,-1,0,1,-2,-1,0,1,2/)
		lx(10:18) = lx(1:9)
		mx(10:18) = mx(1:9)
		sx = 0
		t9 = 0.0d0
		t18 = 0.0d0
		rng = 4242
		err = 0.0d0
		errs = 0.0d0
		good = .true.
		do it=1,6
			call random_rotation(rng,mod(it,2) == 0,rot)
			call so_dmat(1,rot,d1)
			call so_dmat(2,rot,d2)
			ex = 0.0d0
			ex(1,1) = 1.0d0
			ex(2:4,2:4) = d1
			ex(5:9,5:9) = d2
			call so_basis_build(9,.false.,t9,spx(1:9),lx(1:9),mx(1:9),sx(1:9),1.0d-3,b,ok,msg)
			if (ok) call so_atom_blocks(b,rot,(/1/),blk,ok,msg)
			good = good .and. ok
			if (ok) then
				good = good .and. blk(1)%n == 9 .and. all(blk(1)%src == (/(i,i=1,9)/)) .and. all(blk(1)%dst == (/(i,i=1,9)/))
				err = max(err,maxval(errv(abs(blk(1)%u-ex))))
			end if
			call so_basis_build(18,.true.,t18,spx,lx,mx,sx,1.0d-3,b,ok,msg)
			if (ok) call so_atom_blocks(b,rot,(/1/),blk,ok,msg)
			good = good .and. ok
			if (ok) then
				call so_su2(rot,s2m)
				do ss=1,2
					do sd=1,2
						exs((sd-1)*9+1:sd*9,(ss-1)*9+1:ss*9) = s2m(sd,ss)*ex
					end do
				end do
				good = good .and. blk(1)%n == 18 .and. all(blk(1)%src == (/(i,i=1,18)/)) .and. &
					all(blk(1)%dst == (/(i,i=1,18)/))
				errs = max(errs,maxval(errv(abs(blk(1)%u-exs))))
			end if
		end do
		call expect(good,'so_atom_blocks: one s+p+d atom, layout of src and dst (spatial and spinor)',failures)
		call report('so_atom_blocks: u = blockdiag(1, D^1, D^2):',err,1.0d-15,failures)
		call report('so_atom_blocks: spinor u = su2(det(R) R) (x) blockdiag(1, D^1, D^2):',errs,1.0d-15,failures)

		! a p shell listed as m = 1, -1, 0: u(p,q) = D^1(m(p),m(q))
		mx(2:4) = (/1,-1,0/)
		eperm = 0.0d0
		good = .true.
		do it=1,4
			call random_rotation(rng,mod(it,2) == 1,rot)
			call so_dmat(1,rot,d1)
			call so_basis_build(9,.false.,t9,spx(1:9),lx(1:9),mx(1:9),sx(1:9),1.0d-3,b,ok,msg)
			if (ok) call so_atom_blocks(b,rot,(/1/),blk,ok,msg)
			good = good .and. ok
			if (.not. ok) cycle
			do q=2,4
				do p=2,4
					eperm = max(eperm,errv(abs(real(blk(1)%u(p,q),kind=8)-d1(mx(p)+2,mx(q)+2))))
				end do
			end do
		end do
		call expect(good,'so_atom_blocks: permuted p shell accepted',failures)
		call report('so_atom_blocks: permuted p shell, u(p,q) = D^1(m(p),m(q)):',eperm,1.0d-15,failures)

		! two atoms Y (s and p) at +-cy, interleaved in the file (Y1 s, Y2 s, Y1 p, Y2 p), exchanged by the operation,
		! with lattice vectors L_a and a k point: so_apply_ug against U_g(k) built orbital by orbital
		cy = (/0.5d0,0.3d0,0.2d0/)
		spy = 'Y'
		ly(1:8) = (/0,0,1,1,1,1,1,1/)
		my(1:8) = (/0,0,-1,0,1,-1,0,1/)
		ly(9:16) = ly(1:8)
		my(9:16) = my(1:8)
		sy = 0
		do i=1,8
			if (i == 1 .or. (i >= 3 .and. i <= 5)) then
				ty(i,:) = cy
			else
				ty(i,:) = -cy
			end if
		end do
		ty(9:16,:) = ty(1:8,:)
		ty8 = ty(1:8,:)
		lcart(:,1) = (/1.3d0,-0.4d0,2.0d0/)
		lcart(:,2) = (/-0.7d0,0.9d0,0.1d0/)
		rk = (/0.37d0,-1.21d0,0.55d0/)
		eug = 0.0d0
		euc = 0.0d0
		good = .true.
		do ns=1,2
			n = 8*ns
			if (ns == 1) then
				call so_basis_build(8,.false.,ty8,spy(1:8),ly(1:8),my(1:8),sy(1:8),1.0d-3,b,ok,msg)
			else
				call so_basis_build(16,.true.,ty,spy,ly,my,sy,1.0d-3,b,ok,msg)
			end if
			good = good .and. ok
			if (.not. ok) cycle
			good = good .and. b%natom == 2 .and. all(b%aorb(:,1) == (/1,3,4,5/)) .and. all(b%aorb(:,2) == (/2,6,7,8/))
			allocate(u(n,n),uref(n,n),c(n,3),uc(n,3),eyec(n,n))
			eyec = (0.0d0,0.0d0)
			do i=1,n
				eyec(i,i) = (1.0d0,0.0d0)
			end do
			do j=1,3
				do i=1,n
					call urand(rng,xr(1))
					call urand(rng,xr(2))
					c(i,j) = cmplx(xr(1)-0.5d0,xr(2)-0.5d0,kind=8)
				end do
			end do
			do it=1,4
				call random_rotation(rng,mod(it,2) == 0,rot)
				call so_atom_blocks(b,rot,(/2,1/),blk,ok,msg)
				good = good .and. ok
				if (.not. ok) cycle
				call so_apply_ug(b,blk,lcart,rk,n,eyec,u)
				call ug_reference(b,rot,(/2,1/),lcart,rk,uref)
				eug = max(eug,maxval(errv(abs(u-uref))))
				call so_apply_ug(b,blk,lcart,rk,3,c,uc)
				euc = max(euc,maxval(errv(abs(uc-matmul(uref,c)))))
			end do
			deallocate(u,uref,c,uc,eyec)
		end do
		call expect(good,'so_atom_blocks: two exchanged s+p atoms, interleaved (spatial and spinor)',failures)
		call report('so_apply_ug: U_g(k)_i''i = D^l_m''m(R) exp(-i Rk.L_a) [x su2], exchanged atoms, phases:',eug, &
			1.0d-14,failures)
		call report('so_apply_ug: U_g c for three random columns:',euc,1.0d-14,failures)

		! errors: not a permutation, an image outside 1..natom, an atom of another kind, a non-orthogonal matrix
		call so_basis_build(8,.false.,ty8,spy(1:8),ly(1:8),my(1:8),sy(1:8),1.0d-3,b,ok,msg)
		call random_rotation(rng,.false.,rot)
		call so_atom_blocks(b,rot,(/1,1/),blk,ok,msg)
		call expect((.not. ok) .and. (.not. allocated(blk)),'so_atom_blocks refuses: '//trim(msg),failures)
		call so_atom_blocks(b,rot,(/3,1/),blk,ok,msg)
		call expect((.not. ok) .and. (.not. allocated(blk)),'so_atom_blocks refuses: '//trim(msg),failures)
		hexw(1,:) = (/0.0d0,-1.0d0,0.0d0/)
		hexw(2,:) = (/1.0d0,-1.0d0,0.0d0/)
		hexw(3,:) = (/0.0d0,0.0d0,1.0d0/)
		call so_atom_blocks(b,hexw,(/1,2/),blk,ok,msg)
		call expect((.not. ok) .and. (.not. allocated(blk)),'so_atom_blocks refuses: '//trim(msg),failures)
		spy(2) = 'Z'
		spy(6:8) = 'Z'
		call so_basis_build(8,.false.,ty8,spy(1:8),ly(1:8),my(1:8),sy(1:8),1.0d-3,b,ok,msg)
		call so_atom_blocks(b,rot,(/2,1/),blk,ok,msg)
		call expect((.not. ok) .and. (.not. allocated(blk)),'so_atom_blocks refuses: '//trim(msg),failures)

	end subroutine check_blocks

	subroutine check_threads(failures)

		! the routines keep no state: D^l (l = 0..5), the basis, the blocks and U_g c of 96 rotations computed inside an
		! OpenMP parallel loop equal the serial results bit for bit

		integer,intent(inout) :: failures

		integer,parameter :: nrot = 96
		real(kind=8) :: rots(3,3,nrot),lcart(3,2),rk(3),xr(2),err
		real(kind=8),allocatable :: dser(:,:,:,:),dpar(:,:,:,:)
		complex(kind=8) :: c(16,2)
		complex(kind=8),allocatable :: user(:,:,:),upar(:,:,:)
		integer :: rng,i,j,nth
		logical :: ok,okall

		rng = 99
		do i=1,nrot
			call random_rotation(rng,mod(i,2) == 0,rots(:,:,i))
		end do
		do j=1,2
			do i=1,16
				call urand(rng,xr(1))
				call urand(rng,xr(2))
				c(i,j) = cmplx(xr(1)-0.5d0,xr(2)-0.5d0,kind=8)
			end do
		end do
		lcart(:,1) = (/1.3d0,-0.4d0,2.0d0/)
		lcart(:,2) = (/-0.7d0,0.9d0,0.1d0/)
		rk = (/0.37d0,-1.21d0,0.55d0/)
		allocate(dser(11,11,0:5,nrot),dpar(11,11,0:5,nrot),user(16,2,nrot),upar(16,2,nrot))
		dser = 0.0d0
		dpar = 0.0d0
		okall = .true.
		do i=1,nrot
			call one_rotation(rots(:,:,i),c,lcart,rk,dser(:,:,:,i),user(:,:,i),ok)
			okall = okall .and. ok
		end do
		!$omp parallel do default(shared) private(i,ok) reduction(.and.:okall) schedule(dynamic,1)
		do i=1,nrot
			call one_rotation(rots(:,:,i),c,lcart,rk,dpar(:,:,:,i),upar(:,:,i),ok)
			okall = okall .and. ok
		end do
		!$omp end parallel do
		nth = 1
		!$ nth = omp_get_max_threads()
		err = max(maxval(errv(abs(dser-dpar))),maxval(errv(abs(user-upar))))
		call expect(okall,'so_basis_build, so_atom_blocks inside an OpenMP region',failures)
		call report('threads ('//trim(itoa(nth))//'): so_dmat, so_atom_blocks, so_apply_ug equal the serial results:',err, &
			0.0d0,failures)

	end subroutine check_threads

	subroutine one_rotation(rot,c,lcart,rk,d,uc,ok)

		! D^l(rot), l = 0..5, and U_g c for the two exchanged Y atoms of check_blocks as spinors; every object local

		real(kind=8),intent(in) :: rot(3,3),lcart(3,2),rk(3)
		complex(kind=8),intent(in) :: c(16,2)
		real(kind=8),intent(out) :: d(11,11,0:5)
		complex(kind=8),intent(out) :: uc(16,2)
		logical,intent(out) :: ok

		character(len=16) :: spy(16)
		character(len=400) :: msg
		real(kind=8) :: ty(16,3)
		real(kind=8),allocatable :: dt(:,:)
		integer :: ly(16),my(16),sy(16),i,l
		type(so_basis) :: b
		type(so_atomblock),allocatable :: blk(:)

		d = 0.0d0
		do l=0,5
			allocate(dt(2*l+1,2*l+1))
			call so_dmat(l,rot,dt)
			d(1:2*l+1,1:2*l+1,l) = dt
			deallocate(dt)
		end do
		spy = 'Y'
		ly(1:8) = (/0,0,1,1,1,1,1,1/)
		my(1:8) = (/0,0,-1,0,1,-1,0,1/)
		ly(9:16) = ly(1:8)
		my(9:16) = my(1:8)
		sy(1:8) = 1
		sy(9:16) = -1
		do i=1,16
			if (mod(i-1,8)+1 == 1 .or. (mod(i-1,8)+1 >= 3 .and. mod(i-1,8)+1 <= 5)) then
				ty(i,:) = (/0.5d0,0.3d0,0.2d0/)
			else
				ty(i,:) = (/-0.5d0,-0.3d0,-0.2d0/)
			end if
		end do
		uc = (0.0d0,0.0d0)
		call so_basis_build(16,.true.,ty,spy,ly,my,sy,1.0d-3,b,ok,msg)
		if (ok) call so_atom_blocks(b,rot,(/2,1/),blk,ok,msg)
		if (ok) call so_apply_ug(b,blk,lcart,rk,2,c,uc)

	end subroutine one_rotation

	function itoa(i) result(s)

		integer,intent(in) :: i
		character(len=12) :: s

		write(s,'(I0)') i

	end function itoa

	subroutine ug_reference(b,rot,perm,lcart,rk,uref)

		! U_g(k) from its definition, orbital by orbital: U(i',i) = D^l_m'm(R) exp(-i rk.L_a) [su2(s',s)] for i on atom a
		! and i' on perm(a) in the same shell position (and spin s')

		type(so_basis),intent(in) :: b
		real(kind=8),intent(in) :: rot(3,3)
		integer,intent(in) :: perm(b%natom)
		real(kind=8),intent(in) :: lcart(3,b%natom),rk(3)
		complex(kind=8),intent(out) :: uref(b%norb,b%norb)

		integer :: i,ip,i0,ip0,s,sp,a,l,k
		real(kind=8),allocatable :: dd(:,:)
		complex(kind=8) :: s2m(2,2),ph,spinf

		uref = (0.0d0,0.0d0)
		call so_su2(rot,s2m)
		do i=1,b%norb
			i0 = mod(i-1,b%nsp)+1
			s = (i-1)/b%nsp+1
			a = b%atom_of(i0)
			k = b%shell_of(i0)-b%ash1(a)
			l = b%sh_l(b%shell_of(i0))
			allocate(dd(2*l+1,2*l+1))
			call so_dmat(l,rot,dd)
			ph = exp(cmplx(0.0d0,-dot_product(rk,lcart(:,a)),kind=8))
			do ip=1,b%norb
				ip0 = mod(ip-1,b%nsp)+1
				sp = (ip-1)/b%nsp+1
				if (b%atom_of(ip0) /= perm(a)) cycle
				if (b%shell_of(ip0)-b%ash1(perm(a)) /= k) cycle
				spinf = (1.0d0,0.0d0)
				if (b%soc) spinf = s2m(sp,s)
				uref(ip,i) = spinf*dd(b%m_of(ip0)+l+1,b%m_of(i0)+l+1)*ph
			end do
			deallocate(dd)
		end do

	end subroutine ug_reference

	subroutine model_invariance(dir,tol,failures)

		! H(R), S(R), H(k), S(k) and the eigenvectors of the model in dir under every operation of dir/ops.dat

		character(len=*),intent(in) :: dir
		real(kind=8),intent(in) :: tol
		integer,intent(inout) :: failures

		integer,parameter :: nk = 4
		real(kind=8),parameter :: kfrac(3,nk) = reshape((/0.1234d0,0.3456d0,0.0789d0, 0.5d0,0.0d0,0.0d0, &
			1.0d0/3.0d0,1.0d0/3.0d0,0.0d0, 0.25d0,0.5d0,0.75d0/),(/3,nk/))
		character(len=16) :: systype
		character(len=16),allocatable :: spec(:)
		character(len=400) :: msg
		real(kind=8) :: lat(3,3),at(3,3),atinv(3,3),brec(3,3),rot(3,3),wr(3,3),t(3),xyz(3),dd(3),xa(3),xb(3)
		real(kind=8) :: reh,imh,sval,err,best,kc(3),rkc(3),dh,ds,dhk,dsk,du,dc,outh,outs,worst(6)
		real(kind=8),allocatable :: tau(:,:),lcart(:,:),eig(:),rwork(:)
		complex(kind=8),allocatable :: hr(:,:,:),sr(:,:,:),hn(:,:,:),sn(:,:,:),hab(:,:),sab(:,:)
		complex(kind=8),allocatable :: hk(:,:),sk(:,:),hrk(:,:),srk(:,:),umat(:,:),eyec(:,:),ck(:,:),crk(:,:),sw(:,:)
		complex(kind=8),allocatable :: work(:)
		integer,allocatable :: nv(:,:),lq(:),mq(:),spn(:),perm(:),lfrac(:,:)
		integer :: u,ios,norb,nvec,iv,jv,i,j,jj,idx,nop,iop,w(3,3),a,c,pa,ik,lwork,info,n2(3)
		type(so_basis) :: b
		type(so_atomblock),allocatable :: blk(:)
		logical :: soc,ok

		! tb.dat: systype, scissor, Fermi energy, three lattice rows, N, number of lattice vectors, a comment, then the
		! rows x y z i j ReH ImH S (i fastest)
		open(newunit=u,file=dir//'/tb.dat',status='old',action='read',iostat=ios)
		if (ios /= 0) then
			write(*,'(3A)') 'FAIL model ',dir,': cannot open tb.dat'
			failures = failures+1
			return
		end if
		read(u,*) systype
		read(u,*)
		read(u,*)
		do i=1,3
			read(u,*) lat(i,:)
		end do
		read(u,*) norb
		read(u,*) nvec
		read(u,*)
		soc = trim(adjustl(systype)) == 'SOC'
		at = transpose(lat)
		call inv3(at,atinv)
		brec = 2.0d0*pi*atinv
		allocate(hr(norb,norb,nvec),sr(norb,norb,nvec),nv(3,nvec))
		do iv=1,nvec
			do jj=1,norb*norb
				read(u,*) xyz,i,j,reh,imh,sval
				if (jj == 1) then
					dd = matmul(atinv,xyz)
					nv(:,iv) = nint(dd)
					if (maxval(abs(dd-nv(:,iv))) > 1.0d-6) then
						write(*,'(3A,I0)') 'FAIL model ',dir,': not a lattice vector in block ',iv
						failures = failures+1
						close(u)
						return
					end if
				end if
				hr(i,j,iv) = cmplx(reh,imh,kind=8)
				sr(i,j,iv) = cmplx(sval,0.0d0,kind=8)
			end do
		end do
		close(u)

		! basis_set-NP or basis_set-soc: a header, then idx species x y z l m spin
		if (soc) then
			open(newunit=u,file=dir//'/basis_set-soc',status='old',action='read',iostat=ios)
		else
			open(newunit=u,file=dir//'/basis_set-NP',status='old',action='read',iostat=ios)
		end if
		if (ios /= 0) then
			write(*,'(3A)') 'FAIL model ',dir,': cannot open the basis_set file'
			failures = failures+1
			return
		end if
		read(u,*)
		allocate(tau(norb,3),spec(norb),lq(norb),mq(norb),spn(norb))
		do i=1,norb
			read(u,*) idx,spec(i),tau(i,1),tau(i,2),tau(i,3),lq(i),mq(i),spn(i)
		end do
		close(u)
		call so_basis_build(norb,soc,tau,spec,lq,mq,spn,1.0d-4,b,ok,msg)
		if (.not. ok) then
			write(*,'(4A)') 'FAIL model ',dir,': ',trim(msg)
			failures = failures+1
			return
		end if
		write(*,'(3A,I0,A,I0,A,I0,A,I0,A,L1,A,I0)') ' model ',dir,': norb ',norb,', atoms ',b%natom,', shells ', &
			b%nshell,', lmax ',b%lmax,', spinors ',soc,', lattice vectors ',nvec

		! operations
		open(newunit=u,file=dir//'/ops.dat',status='old',action='read',iostat=ios)
		if (ios /= 0) then
			write(*,'(3A)') 'FAIL model ',dir,': cannot open ops.dat'
			failures = failures+1
			return
		end if
		read(u,*) nop
		allocate(perm(b%natom),lfrac(3,b%natom),lcart(3,b%natom),hn(norb,norb,nvec),sn(norb,norb,nvec))
		allocate(hk(norb,norb),sk(norb,norb),hrk(norb,norb),srk(norb,norb),umat(norb,norb),eyec(norb,norb))
		allocate(ck(norb,norb),crk(norb,norb),sw(norb,norb),eig(norb),rwork(3*norb))
		lwork = 64*norb
		allocate(work(lwork))
		eyec = (0.0d0,0.0d0)
		do i=1,norb
			eyec(i,i) = (1.0d0,0.0d0)
		end do
		worst = 0.0d0
		do iop=1,nop
			read(u,*) w(1,:)
			read(u,*) w(2,:)
			read(u,*) w(3,:)
			read(u,*) t
			wr = dble(w)
			rot = matmul(matmul(at,wr),atinv)

			! atom map: W x_a + t = x_pi(a) + L_a
			ok = .true.
			msg = 'an atom has no image of its kind'
			do a=1,b%natom
				xa = matmul(atinv,b%apos(:,a))
				best = huge(1.0d0)
				pa = 0
				do c=1,b%natom
					if (.not. so_same_kind(b,a,c)) cycle
					xb = matmul(atinv,b%apos(:,c))
					dd = matmul(wr,xa)+t-xb
					err = norm2(matmul(at,dd-dble(nint(dd))))
					if (err < best) then
						best = err
						pa = c
						lfrac(:,a) = nint(dd)
					end if
				end do
				if (pa == 0 .or. best > 1.0d-6) then
					ok = .false.
					exit
				end if
				perm(a) = pa
				lcart(:,a) = matmul(at,dble(lfrac(:,a)))
			end do
			if (ok) call so_atom_blocks(b,rot,perm,blk,ok,msg)
			if (.not. ok) then
				write(*,'(A,I0,2A)') 'FAIL operation ',iop,': ',trim(msg)
				failures = failures+1
				cycle
			end if

			! H_pi(a)pi(b)(W n + L_b - L_a) = U_a H_ab(n) U_b^+; images outside the file count against zero
			hn = (0.0d0,0.0d0)
			sn = (0.0d0,0.0d0)
			outh = 0.0d0
			outs = 0.0d0
			do iv=1,nvec
				do a=1,b%natom
					do c=1,b%natom
						n2 = matmul(w,nv(:,iv))+lfrac(:,c)-lfrac(:,a)
						jv = find_vec(n2,nv)
						hab = hr(blk(a)%src,blk(c)%src,iv)
						sab = sr(blk(a)%src,blk(c)%src,iv)
						hab = matmul(blk(a)%u,matmul(hab,conjg(transpose(blk(c)%u))))
						sab = matmul(blk(a)%u,matmul(sab,conjg(transpose(blk(c)%u))))
						if (jv == 0) then
							outh = max(outh,maxval(errv(abs(hab))))
							outs = max(outs,maxval(errv(abs(sab))))
						else
							hn(blk(a)%dst,blk(c)%dst,jv) = hn(blk(a)%dst,blk(c)%dst,jv)+hab
							sn(blk(a)%dst,blk(c)%dst,jv) = sn(blk(a)%dst,blk(c)%dst,jv)+sab
						end if
					end do
				end do
			end do
			dh = max(maxval(errv(abs(hn-hr))),outh)
			ds = max(maxval(errv(abs(sn-sr))),outs)

			! Bloch sums: H(Rk) = U_g H(k) U_g^+ with U_g from so_apply_ug, and U_g c(k) solves the problem at Rk
			dhk = 0.0d0
			dsk = 0.0d0
			du = 0.0d0
			dc = 0.0d0
			do ik=1,nk
				kc = matmul(transpose(brec),kfrac(:,ik))
				rkc = matmul(rot,kc)
				call bloch(at,nv,hr,sr,kc,hk,sk)
				call bloch(at,nv,hr,sr,rkc,hrk,srk)
				call so_apply_ug(b,blk,lcart,rkc,norb,eyec,umat)
				dhk = max(dhk,maxval(errv(abs(hrk-matmul(umat,matmul(hk,conjg(transpose(umat))))))))
				dsk = max(dsk,maxval(errv(abs(srk-matmul(umat,matmul(sk,conjg(transpose(umat))))))))
				du = max(du,maxval(errv(abs(matmul(umat,conjg(transpose(umat)))-eyec))))
				ck = hk
				sw = sk
				call zhegv(1,'V','U',norb,ck,norb,sw,norb,eig,work,lwork,rwork,info)
				if (info /= 0) then
					write(*,'(A,I0,A,I0)') 'FAIL zhegv info ',info,' at operation ',iop
					failures = failures+1
					exit
				end if
				call so_apply_ug(b,blk,lcart,rkc,norb,ck,crk)
				do j=1,norb
					dc = max(dc,maxval(errv(abs(matmul(hrk,crk(:,j))-eig(j)*matmul(srk,crk(:,j))))))
				end do
			end do
			write(*,'(A,I3,A,I3,6(A,ES9.2))') ' op',iop,' det',nint(det3(wr)),' dH',dh,' dS',ds,' dHk',dhk,' dSk',dsk, &
				' dU',du,' dC',dc
			worst = max(worst,(/dh,ds,dhk,dsk,du,dc/))
		end do
		close(u)
		ok = all(worst(1:5) <= tol) .and. worst(6) <= max(1.0d-10,tol)
		if (.not. ok) failures = failures+1
		write(*,'(3A,I0,A,6(A,ES9.2),2A)') ' model ',dir,': ',nop,' operations; worst',' dH',worst(1),' dS',worst(2), &
			' dHk',worst(3),' dSk',worst(4),' dU',worst(5),' dC',worst(6),': ',merge('PASS','FAIL',ok)

	end subroutine model_invariance

	subroutine bloch(at,nv,hr,sr,k,hk,sk)

		! H(k) = sum_R exp(i k.R) H(R) and S(k) likewise, R = A^T n

		real(kind=8),intent(in) :: at(3,3),k(3)
		integer,intent(in) :: nv(:,:)
		complex(kind=8),intent(in) :: hr(:,:,:),sr(:,:,:)
		complex(kind=8),intent(out) :: hk(:,:),sk(:,:)

		integer :: iv
		complex(kind=8) :: ph

		hk = (0.0d0,0.0d0)
		sk = (0.0d0,0.0d0)
		do iv=1,size(nv,2)
			ph = exp(cmplx(0.0d0,dot_product(k,matmul(at,dble(nv(:,iv)))),kind=8))
			hk = hk+ph*hr(:,:,iv)
			sk = sk+ph*sr(:,:,iv)
		end do

	end subroutine bloch

	integer function find_vec(n,nv)

		! the column of nv equal to n, 0 if none

		integer,intent(in) :: n(3),nv(:,:)

		integer :: iv

		find_vec = 0
		do iv=1,size(nv,2)
			if (all(nv(:,iv) == n)) then
				find_vec = iv
				return
			end if
		end do

	end function find_vec

	elemental function errv(x) result(e)

		! an error for the worst-case accumulations: x, or 1e99 when x is a NaN.  max(e,NaN) may return e and maxval skips
		! NaN elements, so without this a routine that returns NaN would pass every check

		real(kind=8),intent(in) :: x
		real(kind=8) :: e

		e = x
		if (ieee_is_nan(x)) e = 1.0d99

	end function errv

	subroutine report(what,worst,tol,failures)

		! one PASS/FAIL line: the worst error of a check against its tolerance (NaN fails)

		character(len=*),intent(in) :: what
		real(kind=8),intent(in) :: worst,tol
		integer,intent(inout) :: failures

		if (worst <= tol) then
			write(*,'(3A,ES9.2,A,ES8.1,A)') 'PASS ',what,' worst ',worst,' (tolerance ',tol,')'
		else
			write(*,'(3A,ES9.2,A,ES8.1,A)') 'FAIL ',what,' worst ',worst,' (tolerance ',tol,')'
			failures = failures+1
		end if

	end subroutine report

	subroutine expect(good,what,failures)

		logical,intent(in) :: good
		character(len=*),intent(in) :: what
		integer,intent(inout) :: failures

		if (good) then
			write(*,'(2A)') 'PASS ',what
		else
			write(*,'(2A)') 'FAIL ',what
			failures = failures+1
		end if

	end subroutine expect

	subroutine urand(st,x)

		! uniform deviate in (0,1): the minimal standard generator of Park and Miller with Schrage's factorization (no
		! overflow in 32-bit integers), so that the tests draw the same numbers with every compiler

		integer,intent(inout) :: st
		real(kind=8),intent(out) :: x

		integer :: hi,lo

		hi = st/127773
		lo = mod(st,127773)
		st = 16807*lo-2836*hi
		if (st <= 0) st = st+2147483647
		x = dble(st)/2147483647.0d0

	end subroutine urand

	subroutine random_unit(st,r)

		! a random unit vector (uniform in the ball, then normalized)

		integer,intent(inout) :: st
		real(kind=8),intent(out) :: r(3)

		integer :: i
		real(kind=8) :: nr

		do
			do i=1,3
				call urand(st,r(i))
				r(i) = 2.0d0*r(i)-1.0d0
			end do
			nr = norm2(r)
			if (nr > 0.1d0 .and. nr <= 1.0d0) exit
		end do
		r = r/nr

	end subroutine random_unit

	subroutine quat_rot(q,r)

		! the rotation of the unit quaternion q = (w,x,y,z): angle 2 acos(w) about (x,y,z)

		real(kind=8),intent(in) :: q(4)
		real(kind=8),intent(out) :: r(3,3)

		r(1,1) = q(1)*q(1)+q(2)*q(2)-q(3)*q(3)-q(4)*q(4)
		r(1,2) = 2.0d0*(q(2)*q(3)-q(1)*q(4))
		r(1,3) = 2.0d0*(q(2)*q(4)+q(1)*q(3))
		r(2,1) = 2.0d0*(q(2)*q(3)+q(1)*q(4))
		r(2,2) = q(1)*q(1)-q(2)*q(2)+q(3)*q(3)-q(4)*q(4)
		r(2,3) = 2.0d0*(q(3)*q(4)-q(1)*q(2))
		r(3,1) = 2.0d0*(q(2)*q(4)-q(1)*q(3))
		r(3,2) = 2.0d0*(q(3)*q(4)+q(1)*q(2))
		r(3,3) = q(1)*q(1)-q(2)*q(2)-q(3)*q(3)+q(4)*q(4)

	end subroutine quat_rot

	subroutine random_rotation(st,improper,r)

		! a random rotation (quaternion uniform in the 4-ball, normalized), times -1 when improper

		integer,intent(inout) :: st
		logical,intent(in) :: improper
		real(kind=8),intent(out) :: r(3,3)

		real(kind=8) :: q(4),nq
		integer :: i

		do
			do i=1,4
				call urand(st,q(i))
				q(i) = 2.0d0*q(i)-1.0d0
			end do
			nq = norm2(q)
			if (nq > 0.1d0 .and. nq <= 1.0d0) exit
		end do
		q = q/nq
		call quat_rot(q,r)
		if (improper) r = -r

	end subroutine random_rotation

	subroutine int_quat_rot(a,b,c,d,r)

		! the rotation of the integer quaternion (a,b,c,d)/sqrt(N), each entry (integer)/N rounded once, as the Python
		! reference computed it

		integer,intent(in) :: a,b,c,d
		real(kind=8),intent(out) :: r(3,3)

		integer :: n,num(3,3)

		n = a*a+b*b+c*c+d*d
		num(1,:) = (/a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)/)
		num(2,:) = (/2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)/)
		num(3,:) = (/2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d/)
		r = dble(num)/dble(n)

	end subroutine int_quat_rot

	subroutine fixed_rotations(rc3,rmir,rimp)

		! the rotations of the Python references: C3+ about [111], the mirror with the normal (1,2,2)/3 and the improper
		! rotation -R(q), q = (1,2,3,4)/sqrt(30), each entry rounded once from its fraction as in Python

		real(kind=8),intent(out) :: rc3(3,3),rmir(3,3),rimp(3,3)

		rc3(1,:) = (/0.0d0,0.0d0,1.0d0/)
		rc3(2,:) = (/1.0d0,0.0d0,0.0d0/)
		rc3(3,:) = (/0.0d0,1.0d0,0.0d0/)
		rmir(1,:) = (/7.0d0,-4.0d0,-4.0d0/)
		rmir(2,:) = (/-4.0d0,1.0d0,-8.0d0/)
		rmir(3,:) = (/-4.0d0,-8.0d0,1.0d0/)
		rmir = rmir/9.0d0
		call int_quat_rot(1,2,3,4,rimp)
		rimp = -rimp

	end subroutine fixed_rotations

	function eye(n) result(e)

		integer,intent(in) :: n
		real(kind=8) :: e(n,n)

		integer :: i

		e = 0.0d0
		do i=1,n
			e(i,i) = 1.0d0
		end do

	end function eye

	function det3(a) result(d)

		real(kind=8),intent(in) :: a(3,3)
		real(kind=8) :: d

		d = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2))-a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1))+a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))

	end function det3

	subroutine inv3(a,ainv)

		real(kind=8),intent(in) :: a(3,3)
		real(kind=8),intent(out) :: ainv(3,3)

		real(kind=8) :: det

		det = det3(a)
		ainv(1,1) = (a(2,2)*a(3,3)-a(2,3)*a(3,2))/det
		ainv(1,2) = (a(1,3)*a(3,2)-a(1,2)*a(3,3))/det
		ainv(1,3) = (a(1,2)*a(2,3)-a(1,3)*a(2,2))/det
		ainv(2,1) = (a(2,3)*a(3,1)-a(2,1)*a(3,3))/det
		ainv(2,2) = (a(1,1)*a(3,3)-a(1,3)*a(3,1))/det
		ainv(2,3) = (a(1,3)*a(2,1)-a(1,1)*a(2,3))/det
		ainv(3,1) = (a(2,1)*a(3,2)-a(2,2)*a(3,1))/det
		ainv(3,2) = (a(1,2)*a(3,1)-a(1,1)*a(3,2))/det
		ainv(3,3) = (a(1,1)*a(2,2)-a(1,2)*a(2,1))/det

	end subroutine inv3

	subroutine golub_welsch(n,x,w)

		! Gauss-Legendre nodes and weights from the eigenvalues and eigenvectors of the Jacobi matrix (LAPACK dsyev), a
		! method independent of the Newton iteration of sym_orbitals

		integer,intent(in) :: n
		real(kind=8),intent(out) :: x(n),w(n)

		real(kind=8) :: jac(n,n),work(12*n)
		integer :: k,info

		jac = 0.0d0
		do k=1,n-1
			jac(k,k+1) = k/sqrt(4.0d0*k*k-1.0d0)
			jac(k+1,k) = jac(k,k+1)
		end do
		call dsyev('V','U',n,jac,n,x,work,12*n,info)
		if (info /= 0) stop 'golub_welsch: dsyev failed'
		w = 2.0d0*jac(1,:)**2

	end subroutine golub_welsch

end program test_sym_orbitals
