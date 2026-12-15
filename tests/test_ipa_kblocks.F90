! The independent-particle stage shared between MPI ranks (IPA stage of bsesolver, IPA= T of spoptics):
!   ipa_kblock           the block of consecutive k points of a rank: covers 1..nk once, sizes differ by at most one;
!   optdip_s_kall        the residual position term of all (c,v) pairs of a k point equals optdip_s of every pair;
!   hamiltonian, overlap, hlm_s_dir, optsp_s_kall   the k point matrices built without N x N temporaries (hamiltonian, overlap) or one direction at
!                        a time (hlm_s_dir, optsp_s_kall) equal the whole-array sums, hlm_s and optsp_s of every pair;
!   eigsys               eigenvalues and eigenvectors of a k point (generalized with DFT=S, standard otherwise) solve H c = E S c, and the
!                        DFT=S vectors are normalized with S(k), with the work arrays on the heap;
!   ipa_share_kblocks_*  (MPI build) every rank fills its own block and receives the others, with blocks of 3 elements
!                        so that the transfers are split, and with fewer k points than ranks (empty blocks).
! make -j1 test-ipa-kblocks runs it on one rank; with an MPI build, mpiexec -n 3 build/tests/test_ipa_kblocks.x
program test_ipa_kblocks

#ifdef MPI
	use mpi
#endif
	implicit none

	integer :: failures,total_failures,rank,nodes,ierr

	rank = 0
	nodes = 1
	ierr = 0
#ifdef MPI
	call MPI_INIT(ierr)
	call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
	call MPI_COMM_SIZE(MPI_COMM_WORLD,nodes,ierr)
#endif

	failures = 0
	call check_partition(failures)
	call check_dipole_kall(failures)
	call check_tb_matrices(failures)
	call check_eigsys(failures)
#ifdef MPI
	call check_sharing(rank,nodes,failures)
#endif

	total_failures = failures
#ifdef MPI
	call MPI_ALLREDUCE(failures,total_failures,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
#endif
	if (rank == 0) then
		if (total_failures == 0) then
			write(*,*) 'ipa_kblocks: PASS on ',nodes,' rank(s)'
		else
			write(*,*) 'ipa_kblocks: FAIL; mismatches: ',total_failures
		end if
	end if
#ifdef MPI
	call MPI_FINALIZE(ierr)
#endif
	if (total_failures /= 0) stop 1

contains

	subroutine check_partition(failures)

		integer,intent(inout) :: failures
		integer,parameter :: nks(7) = (/0,1,2,5,7,36,100/)
		integer :: nranks,ik,nk,r,k1,k2,expected_first,smallest,largest

		do ik=1,size(nks)
			nk = nks(ik)
			do nranks=1,9
				expected_first = 1
				smallest = nk+1
				largest = -1
				do r=0,nranks-1
					call ipa_kblock(nranks,r,nk,k1,k2)
					if (k1 /= expected_first) failures = failures+1
					if (k2 < k1-1) failures = failures+1
					smallest = min(smallest,k2-k1+1)
					largest = max(largest,k2-k1+1)
					expected_first = k2+1
				end do
				if (expected_first /= nk+1) failures = failures+1
				if (largest-smallest > 1) failures = failures+1
			end do
		end do

	end subroutine check_partition


	subroutine check_dipole_kall(failures)

		integer,intent(inout) :: failures
		integer,parameter :: n=7,nvec=5,nv=3,nc=2
		real,parameter :: scs=0.4,sme=0.05
		real :: rvec(nvec,3),dmat(nvec,n,n,3),evraw(nv),ecraw(nc)
		real :: kx,ky,kz,delta,scale,diff,u(2)
		complex :: vv(n,nv),vc(n,nc)
		complex :: hrx(nc,nv),hry(nc,nv),hrz(nc,nv),refx(nc,nv),refy(nc,nv),refz(nc,nv)
		integer :: c,v,a,b,seed_size
		integer,allocatable :: seed(:)

		call random_seed(size=seed_size)
		allocate(seed(seed_size))
		seed = 20261124
		call random_seed(put=seed)
		deallocate(seed)

		call random_number(rvec)
		call random_number(dmat)
		rvec = 4.0*(rvec-0.5)
		dmat = dmat-0.5
		do b=1,nv
			do a=1,n
				call random_number(u)
				vv(a,b) = cmplx(u(1)-0.5,u(2)-0.5)
			end do
		end do
		do b=1,nc
			do a=1,n
				call random_number(u)
				vc(a,b) = cmplx(u(1)-0.5,u(2)-0.5)
			end do
		end do
		! valence energies below the conduction ones (the gap is the DFT one, ecraw has the scissor in it)
		do v=1,nv
			evraw(v) = -3.0+0.5*real(v)
		end do
		do c=1,nc
			ecraw(c) = 1.0+scs+0.7*real(c)
		end do
		kx = 0.3
		ky = -0.7
		kz = 0.1

		! a nonzero vertex to add to, as after optsp_s_kall
		do v=1,nv
			do c=1,nc
				call random_number(u)
				hrx(c,v) = cmplx(u(1),u(2))
				hry(c,v) = cmplx(u(2),-u(1))
				hrz(c,v) = cmplx(-u(1),u(2))
			end do
		end do
		refx = hrx
		refy = hry
		refz = hrz
		do v=1,nv
			do c=1,nc
				delta = ecraw(c)-scs-evraw(v)
				call optdip_s(delta,sme,vv(:,v),vc(:,c),kx,ky,kz,n,nvec,rvec,dmat,refx(c,v),refy(c,v),refz(c,v))
			end do
		end do

		call optdip_s_kall(nv,nc,evraw,ecraw,scs,sme,vv,vc,kx,ky,kz,n,nvec,rvec,dmat,hrx,hry,hrz)

		scale = 1.0
		do v=1,nv
			do c=1,nc
				scale = max(scale,abs(refx(c,v)),abs(refy(c,v)),abs(refz(c,v)))
			end do
		end do
		do v=1,nv
			do c=1,nc
				diff = max(abs(hrx(c,v)-refx(c,v)),abs(hry(c,v)-refy(c,v)),abs(hrz(c,v)-refz(c,v)))
				if (diff > 2.0e-5*scale) then
					failures = failures+1
					write(*,*) 'optdip_s_kall differs from optdip_s at c,v = ',c,v,': ',diff,' of ',scale
				end if
			end do
		end do
		! the term itself is not negligible, so that the check means something
		if (abs(refx(1,1)-cmplx(0.0,0.0)) < 1.0e-3) failures = failures+1

	end subroutine check_dipole_kall


	subroutine check_tb_matrices(failures)

		integer,intent(inout) :: failures
		integer,parameter :: n=7,nvec=5,nv=3,nc=2
		real,parameter :: scs=0.4,sme=0.05,efermi=0.3,fshift=0.1
		complex,parameter :: imag=cmplx(0.0,1.0)
		real :: rvec(nvec,3),hop(nvec,n,n),ihop(nvec,n,n),ovp(nvec,n,n),tau(n,3)
		real :: evraw(nv),ecraw(nc),kx,ky,kz,u(2),ev,ec,scale,diff
		complex :: vv(n,nv),vc(n,nc),kv(nvec)
		complex :: hk(n,n),sk(n,n),hkref(n,n),skref(n,n)
		complex :: hx(n,n),hy(n,n),hz(n,n),sx(n,n),sy(n,n),sz(n,n),hd(n,n),sd(n,n)
		complex :: hrx(nc,nv),hry(nc,nv),hrz(nc,nv),z(3)
		integer :: ff(nvec),i,c,v,a,b,d,seed_size
		integer,allocatable :: seed(:)

		call random_seed(size=seed_size)
		allocate(seed(seed_size))
		seed = 20261204
		call random_seed(put=seed)
		deallocate(seed)
		call random_number(rvec)
		call random_number(hop)
		call random_number(ihop)
		call random_number(ovp)
		call random_number(tau)
		rvec = 4.0*(rvec-0.5)
		hop = hop-0.5
		ihop = ihop-0.5
		ovp = ovp-0.5
		tau = tau-0.5
		do i=1,nvec
			ff(i) = 1+mod(i,2)
		end do
		do v=1,nv
			do a=1,n
				call random_number(u)
				vv(a,v) = cmplx(u(1)-0.5,u(2)-0.5)
			end do
		end do
		do c=1,nc
			do a=1,n
				call random_number(u)
				vc(a,c) = cmplx(u(1)-0.5,u(2)-0.5)
			end do
		end do
		do v=1,nv
			evraw(v) = -3.0+0.5*real(v)
		end do
		do c=1,nc
			ecraw(c) = 1.0+scs+0.7*real(c)
		end do
		kx = 0.3
		ky = -0.7
		kz = 0.1

		! H(k) and S(k) against the whole-array sums that hamiltonian and overlap used to evaluate
		do i=1,nvec
			kv(i) = cmplx(0.0,kx*rvec(i,1)+ky*rvec(i,2)+kz*rvec(i,3))
		end do
		hkref = 0.0
		skref = 0.0
		do i=1,nvec
			hkref = hkref+exp(kv(i))*(hop(i,:,:)+imag*ihop(i,:,:))*(1.0/real(ff(i)))
			skref = skref+exp(kv(i))*ovp(i,:,:)
		end do
		call hamiltonian(n,nvec,rvec,hop,ihop,ff,kx,ky,kz,hk)
		call overlap(n,nvec,rvec,ovp,kx,ky,kz,sk)
		if (maxval(abs(hk-hkref)) > 2.0e-6*max(1.0,maxval(abs(hkref)))) then
			failures = failures+1
			write(*,*) 'hamiltonian differs from the whole-array sum: ',maxval(abs(hk-hkref)),' of ',maxval(abs(hkref))
		end if
		if (maxval(abs(sk-skref)) > 2.0e-6*max(1.0,maxval(abs(skref)))) then
			failures = failures+1
			write(*,*) 'overlap differs from the whole-array sum: ',maxval(abs(sk-skref)),' of ',maxval(abs(skref))
		end if
		if (maxval(abs(hkref)) < 1.0e-2) failures = failures+1

		! dH/dk and dS/dk of one direction against hlm_s
		call hlm_s(kx,ky,kz,n,nvec,rvec,hop,ihop,ovp,tau,hx,hy,hz,sx,sy,sz)
		do d=1,3
			call hlm_s_dir(d,kx,ky,kz,n,nvec,rvec,hop,ihop,ovp,tau,hd,sd)
			select case (d)
			case (1)
				diff = max(maxval(abs(hd-hx)),maxval(abs(sd-sx)))
				scale = max(1.0,maxval(abs(hx)),maxval(abs(sx)))
			case (2)
				diff = max(maxval(abs(hd-hy)),maxval(abs(sd-sy)))
				scale = max(1.0,maxval(abs(hy)),maxval(abs(sy)))
			case default
				diff = max(maxval(abs(hd-hz)),maxval(abs(sd-sz)))
				scale = max(1.0,maxval(abs(hz)),maxval(abs(sz)))
			end select
			if (diff > 2.0e-6*scale) then
				failures = failures+1
				write(*,*) 'hlm_s_dir differs from hlm_s, direction ',d,': ',diff,' of ',scale
			end if
		end do

		! optsp_s_kall (one direction at a time) against optsp_s of every pair
		call optsp_s_kall(nv,nc,evraw,ecraw,scs,efermi,fshift,vv,vc,kx,ky,kz,sme,n,nvec,rvec,hop,ihop,ovp,tau,hrx,hry,hrz)
		scale = 1.0
		do v=1,nv
			do c=1,nc
				ev = evraw(v)+efermi+fshift
				ec = ecraw(c)-scs+efermi+fshift
				call optsp_s(ev,vv(:,v),ec,vc(:,c),kx,ky,kz,sme,n,nvec,rvec,hop,ihop,ovp,tau,z(1),z(2),z(3))
				scale = max(scale,abs(z(1)),abs(z(2)),abs(z(3)))
				diff = max(abs(hrx(c,v)-z(1)),abs(hry(c,v)-z(2)),abs(hrz(c,v)-z(3)))
				if (diff > 2.0e-5*max(1.0,abs(z(1)),abs(z(2)),abs(z(3)))) then
					failures = failures+1
					write(*,*) 'optsp_s_kall differs from optsp_s at c,v = ',c,v,': ',diff
				end if
			end do
		end do
		if (scale < 1.0e-2) failures = failures+1

	end subroutine check_tb_matrices


	subroutine check_eigsys(failures)

		integer,intent(inout) :: failures
		integer,parameter :: n=7,nvec=5
		character(len=1),parameter :: dfts(2) = (/'S','W'/)
		real :: rvec(nvec,3),hop(nvec,n,n),ihop(nvec,n,n),ovp(nvec,n,n),mag(3),e(n),u,res,norm
		complex :: c(n,n),hk(n,n),sk(n,n),r(n)
		integer :: ff(nvec),nocp,idft,i,a,b,seed_size
		real :: lat(3,3),kx,ky,kz
		integer,allocatable :: seed(:)

		call random_seed(size=seed_size)
		allocate(seed(seed_size))
		seed = 20261205
		call random_seed(put=seed)
		deallocate(seed)
		lat = 0.0
		do i=1,3
			lat(i,i) = 1.0
		end do
		mag = 0.0
		ff = 1
		rvec = 0.0
		rvec(2,:) = (/1.0,0.3,-0.2/)
		rvec(3,:) = -rvec(2,:)
		rvec(4,:) = (/-0.4,1.1,0.0/)
		rvec(5,:) = -rvec(4,:)
		! a Hermitian model with a positive definite S(k): R and -R carry transposed (conjugate) blocks
		hop = 0.0
		ihop = 0.0
		ovp = 0.0
		do a=1,n
			do b=a,n
				call random_number(u)
				hop(1,a,b) = u-0.5
				hop(1,b,a) = hop(1,a,b)
				if (b > a) then
					call random_number(u)
					ihop(1,a,b) = 0.3*(u-0.5)
					ihop(1,b,a) = -ihop(1,a,b)
					call random_number(u)
					ovp(1,a,b) = 0.04*(u-0.5)
					ovp(1,b,a) = ovp(1,a,b)
				end if
			end do
			ovp(1,a,a) = 1.0
		end do
		do i=2,4,2
			do a=1,n
				do b=1,n
					call random_number(u)
					hop(i,a,b) = 0.4*(u-0.5)
					call random_number(u)
					ihop(i,a,b) = 0.4*(u-0.5)
					call random_number(u)
					ovp(i,a,b) = 0.03*(u-0.5)
				end do
			end do
			hop(i+1,:,:) = transpose(hop(i,:,:))
			ihop(i+1,:,:) = -transpose(ihop(i,:,:))
			ovp(i+1,:,:) = transpose(ovp(i,:,:))
		end do
		kx = 0.73
		ky = -0.31
		kz = 0.0
		call hamiltonian(n,nvec,rvec,hop,ihop,ff,kx,ky,kz,hk)
		call overlap(n,nvec,rvec,ovp,kx,ky,kz,sk)
		do idft=1,2
			call eigsys(1,dfts(idft),'NP  ',0.0,0.0,nocp,ff,kx,ky,kz,n,nvec,lat,rvec,hop,ihop,ovp,0.0,e,c,1,0.0,mag)
			res = 0.0
			norm = 0.0
			do i=1,n
				if (dfts(idft) == 'S') then
					r = matmul(hk,c(i,:))-e(i)*matmul(sk,c(i,:))
					norm = max(norm,abs(dot_product(c(i,:),matmul(sk,c(i,:)))-1.0))
				else
					r = matmul(hk,c(i,:))-e(i)*c(i,:)
					norm = max(norm,abs(dot_product(c(i,:),c(i,:))-1.0))
				end if
				res = max(res,maxval(abs(r)))
				if (i > 1) then
					if (e(i) < e(i-1)) failures = failures+1
				end if
			end do
			if (res > 2.0e-5 .or. norm > 2.0e-5) then
				failures = failures+1
				write(*,*) 'eigsys, DFT=',dfts(idft),': residual ',res,', normalization ',norm
			end if
		end do

	end subroutine check_eigsys


#ifdef MPI
	subroutine check_sharing(rank,nodes,failures)

		integer,intent(in) :: rank,nodes
		integer,intent(inout) :: failures
		integer,parameter :: nks(5) = (/1,2,3,5,11/)
		integer,parameter :: per_k=4,block_elements=3
		integer :: ik,nk,k,j,k1,k2,ierr
		complex,allocatable :: zc(:,:)
		real,allocatable :: zr(:,:)
		integer,allocatable :: zi(:)

		do ik=1,size(nks)
			nk = nks(ik)
			allocate(zc(per_k,nk),zr(per_k,nk),zi(nk))
			zc = cmplx(-999.0,-999.0)
			zr = -999.0
			zi = -1
			call ipa_kblock(nodes,rank,nk,k1,k2)
			do k=k1,k2
				do j=1,per_k
					zc(j,k) = cmplx(real(10*k+j),-real(k))
					zr(j,k) = real(100*k+j)+0.5
				end do
				zi(k) = 1000+k
			end do
			call ipa_share_kblocks_complex(zc,per_k,nk,MPI_COMM_WORLD,ierr,block_elements)
			if (ierr /= MPI_SUCCESS) failures = failures+1
			call ipa_share_kblocks_real(zr,per_k,nk,MPI_COMM_WORLD,ierr,block_elements)
			if (ierr /= MPI_SUCCESS) failures = failures+1
			call ipa_share_kblocks_integer(zi,nk,MPI_COMM_WORLD,ierr)
			if (ierr /= MPI_SUCCESS) failures = failures+1
			do k=1,nk
				do j=1,per_k
					if (abs(zc(j,k)-cmplx(real(10*k+j),-real(k))) > 1.0e-6) failures = failures+1
					if (abs(zr(j,k)-(real(100*k+j)+0.5)) > 1.0e-6) failures = failures+1
				end do
				if (zi(k) /= 1000+k) failures = failures+1
			end do
			deallocate(zc,zr,zi)
		end do

		! Three runs of consecutive indices, in a nonmonotone order.
		! Missing points retain the local sentinel, including on empty ranks.
		block
			integer,parameter :: reps(*)=[7,8,9,2,3,5]
			integer :: nr,i
			do nr=1,size(reps)
				allocate(zc(per_k,10))
				zc=cmplx(-99.,real(rank))
				call ipa_kblock(nodes,rank,nr,k1,k2)
				do i=k1,k2
					k=reps(i)
					zc(:,k)=[(cmplx(real(k),real(j)),j=1,per_k)]
				end do
				call ipa_share_klist_complex(zc,int(per_k,8),10,nr,reps(:nr),MPI_COMM_WORLD,ierr,block_elements)
				if (ierr/=MPI_SUCCESS) failures=failures+1
				do k=1,10
					if (any(reps(:nr)==k)) then
						if (any(zc(:,k)/=[(cmplx(real(k),real(j)),j=1,per_k)])) failures=failures+1
					else
						if (any(zc(:,k)/=cmplx(-99.,real(rank)))) failures=failures+1
					end if
				end do
				deallocate(zc)
			end do
		end block

	end subroutine check_sharing
#endif

end program test_ipa_kblocks
