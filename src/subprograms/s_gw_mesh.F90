! G0W0 on a k mesh. G0W0_ALGO= chooses how many of the overlap rows |<n k_i|m k_j>|**2
! (all j, one row per i) are kept in memory between the two passes, with the same results:
!   fast   - all of them (4 w90basis**2 nk**2 bytes, shared between the MPI ranks)
!   hybrid - as many as fit in GW_MEM= gigabytes per MPI rank, the others are recomputed
!   normal - none, each one is computed again in the second pass
! The i points are divided between the MPI ranks; rank 0 reads the Hamiltonian and writes
subroutine sgw_mesh(nthreads,outputfolder,ngrid,smegw,ktolgw,params,edielgw,&
		    exc,mshift,coultypegw,nocpf,fermishift,dft,mag,&
		    nomega,omegamax,sysdim,selfxonly,rnmgw,gwalgo,gwmem,gwfreq,ppmomega,gwnpoles,nocponly)

	use omp_lib
	use hamiltonian_input_variables
	use mpi_kdist

	use basis_set_subs, only: basis_t, basis_set_read
	use input_variables, only: basisset
	implicit none

	type(basis_t) :: basis

	integer :: nthreads
	character(len=70) :: outputfolder    !pasta saida
	integer,dimension(3) :: ngrid
	real :: smegw,ktolgw
	character(len=70) :: params   !parametros TB
	real,dimension(3) :: edielgw
	real :: exc
	real,dimension(3) :: mshift,mag
	character(len=5) :: coultypegw
	integer :: nocpf
	real :: fermishift
	character(len=1) :: dft
	integer :: nomega
	real :: omegamax
	character(len=5) :: sysdim
	logical :: selfxonly
	logical :: nocponly	! correction only on the occupied states, zero on the others
	real :: rnmgw
	character(len=6) :: gwalgo
	real :: gwmem
	character(len=4) :: gwfreq
	real :: ppmomega
	! mpa: gwnpoles poles per q, fitted at 2*gwnpoles complex frequencies up to OMEGAMAX
	integer :: gwnpoles,info
	complex,allocatable,dimension(:,:) :: mpaom,mpar	! pole and weight of each one
	! frequencies of Pi: the real mesh plus i*SIGMA_GW (full), or 0 and i*GW_PPM_OMEGA (ppm)
	integer :: npol
	complex,allocatable,dimension(:) :: zfreq
	real,allocatable,dimension(:) :: ppmw,ppmc	! pole and weight of -Im W/pi for each q
	complex :: wc0,wci
	real :: om2

	real,parameter:: pi=acos(-1.)
	integer :: i,j,il,erro,nkpt,kfirst,klast,nloc,nkeep
	integer :: nkc,nkv,nkgap
	real :: cbm,vbm,gap,waux,gs,wk
	logical :: root
	integer,dimension(8) :: values,values2

	real,allocatable,dimension(:) :: omega,eaux,selfxavg,znkavg
	complex,allocatable,dimension(:,:) :: vaux,kovp
	real,allocatable,dimension(:,:) :: kpt,keigv,ebands,qpt,vqa
	real,allocatable,dimension(:,:) :: selfx,znk,eigcor,eigcoravg,encor,encoravg
	complex,allocatable,dimension(:,:) :: pol,w0,selfc
	complex,allocatable,dimension(:) :: selfcavg
	complex,allocatable,dimension(:,:,:) :: vec,svec	! (orbital,band,k): c and S(k) c
	real,allocatable,dimension(:,:,:,:) :: mm		! the kept overlap rows
	real,allocatable,dimension(:,:,:) :: row
	real(kind=8),allocatable,dimension(:,:) :: selfxd
	complex(kind=8),allocatable,dimension(:,:) :: pold
	integer,allocatable,dimension(:) :: nocpk
	integer,allocatable,dimension(:,:) :: imq
	integer,dimension(3) :: id,jd
	complex(kind=8),allocatable,dimension(:,:) :: pth	! Pi summed by one thread

	root = kdist_root()

	!OUTPUT files
	if (root) then
	OPEN(UNIT=300, FILE=trim(outputfolder)//"log_gw_mesh.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening log_gw_mesh output file"
	OPEN(UNIT=301, FILE=trim(outputfolder)//"gw_qp_energy_cor_mesh.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening gw_qp_energy_cor_mesh output file"
	OPEN(UNIT=302, FILE=trim(outputfolder)//"gw_pi0_gamma.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening gw_qp_gamma_pol output file"
	OPEN(UNIT=303, FILE=trim(outputfolder)//"gw_pi0_w0_mesh.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening gw_pi0_w0_mesh output file"
	OPEN(UNIT=304, FILE=trim(outputfolder)//"gw_qp_energy_cor_avg.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening gw_qp_energy_cor_avg output file"
	OPEN(UNIT=305, FILE=trim(outputfolder)//"gw_qp_energy_cor_mesh_renorm.dat",STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening gw_qp_energy_cor_mesh_renorm output file"
	end if

	call date_and_time(VALUES=values)
	call OMP_SET_NUM_THREADS(nthreads)

	!Hamiltonian read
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

	! basis set of the Hamiltonian
	call basis_set_read(basisset,w90basis,systype,basis)

	if (root) then
	write(300,*)
	write(300,*) 'threads:', nthreads
	write(300,*)
	write(300,*) 'grid:',ngrid(1),ngrid(2),ngrid(3)
	write(300,*)
	write(300,"(A13,3F15.4)") 'kmesh shift:',mshift(1),mshift(2),mshift(3)
	write(300,*)
	write(300,*) 'Coulomb Potential:',coultypegw
	write(300,*)
	write(300,*) 'NOMEGA:',nomega
	write(300,*) 'OMEGAMAX:',omegamax
	write(300,*) 'SIGMA_GW:',smegw
	write(300,*) 'GW_FREQ: ',gwfreq
	if (gwfreq .eq. 'ppm') write(300,*) 'GW_PPM_OMEGA:',ppmomega
	if (gwfreq .eq. 'mpa') write(300,*) 'GW_NPOLES:',gwnpoles
	write(300,*) 'SELF_X_ONLY:',selfxonly
	write(300,*) 'NOCP_ONLY:',nocponly
	write(300,*) 'KTOL_GW:', ktolgw
	write(300,*) 'RNM_GW:', rnmgw
	write(300,*)
	write(300,*) 'begin','  ','month',values(2),'day',values(3),'',values(5),'hours',values(6),'min',values(7),'seg'
	write(300,*)
	call flush(300)
	end if

	!k mesh and frequencies
	nkpt = ngrid(1)*ngrid(2)*ngrid(3)
	allocate(kpt(nkpt,3),omega(nomega))
	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),kpt)
	do i=1,nomega
		omega(i) = omegamax*(real(i-1.0)/real(nomega-1.0))
	end do
		if (gwfreq .eq. "mpa") then
			! two lines above the real axis (Im z = 1 and 10 eV), denser at low energy; first point z = 0
			npol = 2*gwnpoles
			allocate(zfreq(npol))
			do i=1,gwnpoles
				om2 = omegamax*(real(i-1)/real(max(1,gwnpoles-1)))**2
				zfreq(i) = cmplx(om2,1.0)
				zfreq(gwnpoles+i) = cmplx(om2,10.0)
			end do
			zfreq(1) = (0.0,0.0)
		else if (gwfreq .eq. "ppm") then
			npol = 2
			allocate(zfreq(npol))
			zfreq(1) = (0.0,0.0)
			zfreq(2) = cmplx(0.0,ppmomega)
		else
			npol = nomega
			allocate(zfreq(npol))
			zfreq = cmplx(omega,smegw)
		end if

	!eigenvalues and eigenvectors in the k mesh
	allocate(ebands(w90basis,nkpt),keigv(nkpt,w90basis),nocpk(nkpt))
	allocate(vec(w90basis,w90basis,nkpt))
	if (dft .eq. "S") then
		allocate(svec(w90basis,w90basis,nkpt))
	else
		allocate(svec(1,1,1))
	end if

	call gw_blas_threads(1)

	!$omp parallel default(shared) private(i,j,eaux,vaux,kovp)
	allocate(eaux(w90basis),vaux(w90basis,w90basis),kovp(w90basis,w90basis))
	!$omp do
	do i=1,nkpt
		call eigsys(nthreads,dft,systype,scs,exc,nocpk(i),ffactor,kpt(i,1),kpt(i,2),kpt(i,3),w90basis,nvec,&
			    rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,eaux,vaux,nocpf,fermishift,mag)
		call gw_blas_threads(1)
		keigv(i,:) = eaux
		ebands(:,i) = eaux
		! vaux holds one band per row
		do j=1,w90basis
			vec(:,j,i) = vaux(j,:)
		end do
		if (dft .eq. "S") then
			call overlap(w90basis,nvec,rvec,ovp,kpt(i,1),kpt(i,2),kpt(i,3),kovp)
			svec(:,:,i) = matmul(kovp,vec(:,:,i))
		end if
	end do
	!$omp end do
	deallocate(eaux,vaux,kovp)
	!$omp end parallel

	call gapfinder(w90basis,nkpt,nocpk,ebands,nkc,nkv,nkgap,gap,cbm,vbm)

	if (root) then
	write(300,*)"Eigenvalues and Eigenvectors in k-mesh calculated"
	write(300,*)
	if (min(nkc,nkv,nkgap) .eq. 0) then
	write(300,*) 'no band gap: no k point has both an occupied and an empty band (check the Fermi level, FERMI_SHIFT= and NOCPF=)'
	else
	write(300,*) "TB fundamental band gap (eV):",cbm-vbm
	write(300,*) "TB direct band gap (eV):",gap
	write(300,*)
	write(300,*)"TB kpoint cbm"
	write(300,"(3E18.8)")kpt(nkc,1),kpt(nkc,2),kpt(nkc,3)
	write(300,*)
	write(300,*)"TB kpoint vbm"
	write(300,"(3E18.8)")kpt(nkv,1),kpt(nkv,2),kpt(nkv,3)
	write(300,*)
	write(300,*)"TB kpoint direct band gap"
	write(300,"(3E18.8)")kpt(nkgap,1),kpt(nkgap,2),kpt(nkgap,3)
	end if
	call flush(300)
	end if

	!momentum transfers: unshifted mesh; imq(i,j) is the index of kpt(i)-kpt(j)
	allocate(qpt(nkpt,3),imq(nkpt,nkpt))
	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),0.0*mshift,rlat(1,:),rlat(2,:),rlat(3,:),qpt)
	do j=1,nkpt
		jd = (/ (j-1)/(ngrid(2)*ngrid(3)), mod((j-1)/ngrid(3),ngrid(2)), mod(j-1,ngrid(3)) /)
		do i=1,nkpt
			id = (/ (i-1)/(ngrid(2)*ngrid(3)), mod((i-1)/ngrid(3),ngrid(2)), mod(i-1,ngrid(3)) /)
			imq(i,j) = dot_product(modulo(id-jd,ngrid),(/ ngrid(2)*ngrid(3), ngrid(3), 1 /)) + 1
		end do
	end do

	call gw_blas_threads(1)

	!rows of overlaps kept in memory by this rank
	call kdist_range(nkpt,kfirst,klast)
	nloc = max(0,klast-kfirst+1)

	select case (gwalgo)
	case ("normal")
		nkeep = 0
	case ("hybrid")
		nkeep = int(min(real(nloc,8), real(gwmem,8)*1024d0**3/(4d0*real(w90basis,8)**2*nkpt)))
	case default
		nkeep = nloc
	end select
	! with SELF_X_ONLY there is no second pass, nothing to keep
	if (selfxonly) nkeep = 0

	allocate(mm(w90basis,w90basis,nkpt,nkeep),stat=erro)
	if (erro /= 0) stop "GW: not enough memory for the overlaps, use G0W0_ALGO= normal or hybrid"

	if (root) then
	write(300,*)
	write(300,*) 'G0W0_ALGO: ',gwalgo
	write(300,"(A,I0,A,I0,A,F10.3,A)") ' overlap rows kept by rank 0: ',nkeep,' of ',nloc,' (',&
		4d0*real(w90basis,8)**2*nkpt*nkeep/1024d0**3,' GB)'
	call flush(300)
	end if

	waux = wk(sysdim,ngrid,rlat)
	gs = 1.0
	if (systype .eq. "NP") gs = 2.0

	!first pass: self-energy exchange part and Pi0(q,w), q = kpt(i)
	allocate(selfxd(w90basis,nkpt),pold(nkpt,npol))
	selfxd = 0d0
	pold = 0d0

	!$omp parallel default(shared) private(il,i,row,pth)
	allocate(row(w90basis,w90basis,merge(nkpt,0,nloc > nkeep)))
	allocate(pth(nkpt,npol))
	pth = 0d0
	!$omp do schedule(dynamic)
	do il=1,nloc
		i = kfirst+il-1
		if (il .le. nkeep) then
			call gw_overlap_row(dft,w90basis,nkpt,i,vec,svec,mm(:,:,:,il))
			call gw_x_pol(i,mm(:,:,:,il),pth)
		else
			call gw_overlap_row(dft,w90basis,nkpt,i,vec,svec,row)
			call gw_x_pol(i,row,pth)
		end if
	end do
	!$omp end do
	!$omp critical (gw_pol_sum)
	pold = pold + pth
	!$omp end critical (gw_pol_sum)
	deallocate(row,pth)
	!$omp end parallel

	call kdist_sum_d(selfxd,size(selfxd))
	call kdist_sum_z(pold,size(pold))

	allocate(selfx(w90basis,nkpt),selfc(w90basis,nkpt),znk(w90basis,nkpt))
	selfx = real(selfxd)
	selfc = 0.0
	znk = 0.0
	deallocate(selfxd)

	if (root) then
	write(300,*)
	write(300,*)"self_x(n,q) calculated"
	write(300,*)
	call flush(300)
	end if

	if (selfxonly) then

		znk = 1.0

	else

	!W0(q,w)
	allocate(pol(nkpt,npol),w0(nkpt,npol),vqa(nkpt,npol))
	pol = cmplx(gs*waux*pold)

	!$omp parallel do default(shared) private(i)
	do i=1,nkpt
		call w0coul(qpt(i,:),npol,rlat,ngrid,nkpt,coultypegw,edielgw,ktolgw,&
			    pol(i,:),vqa(i,:),w0(i,:))
	end do
	!$omp end parallel do

	if (root) then
	write(300,*)"Pi0(q,w) and W0(q,w) calculated"
	write(300,*)
	call flush(300)

	do i=1,npol
		write(302,*) real(zfreq(i))+merge(aimag(zfreq(i)),0.0,gwfreq.eq."ppm"),real(pol(1,i)),aimag(pol(1,i))
	end do

	write(303,*) ngrid(1),ngrid(2),ngrid(3)
	write(303,*)

	do i=1,nkpt
		write(303,*) '#kpt n:',i,qpt(i,1),qpt(i,2),qpt(i,3)
		write(303,*) '#Omega Re(Pi0(q,omega)) Im(Pi0(q,omega)) V(q) Re(W0(q,omega)) Im(W0(q,omega))'
		write(303,*)
		do j=1,npol
			write(303,"(6E18.8)") real(zfreq(j))+merge(aimag(zfreq(j)),0.0,gwfreq.eq."ppm"),&
				real(pol(i,j)),aimag(pol(i,j)),&
				vqa(i,j),real(w0(i,j)),aimag(w0(i,j))
		end do
		write(303,*)
	end do
	end if

	! mpa: Wc(z) = sum_p 2 W_p R_p/(z**2 - W_p**2)

	if (gwfreq .eq. "mpa") then

		allocate(mpaom(nkpt,gwnpoles),mpar(nkpt,gwnpoles))

		mpaom = (1.0,0.0)

		mpar = (0.0,0.0)

		j = 0

		!$omp parallel do default(shared) private(i,info) reduction(+:j)

		do i=1,nkpt

			if (vqa(i,1) .eq. 0.0) cycle

			call gw_mpa_fit(gwnpoles,zfreq,real(vqa(i,1),8),real(gs,8)*real(waux,8)*pold(i,:),real(omegamax,8),&

					mpaom(i,:),mpar(i,:),info)

			if (info .ne. 0) j = j+1

		end do

		!$omp end parallel do

		if (root) write(300,"(A,I0,A,I0,A)") " multipole fit failed (no correlation) for ",j," of ",nkpt," q points"

	end if


	! one pole for Wc = W0 - v: Wc(iu) = Wc(0) W^2/(u^2+W^2); the weight of the pole has the
	! sign of the full frequency integral below (+Im W/pi)

	if (gwfreq .eq. "ppm") then

		allocate(ppmw(nkpt),ppmc(nkpt))

		ppmw = 0.0

		ppmc = 0.0

		j = 0

		do i=1,nkpt

			! Wc = v**2 Pi/(1-v Pi), without the cancellation of W0 - v

			wc0 = vqa(i,1)**2*pol(i,1)/(1.0-vqa(i,1)*pol(i,1))

			wci = vqa(i,1)**2*pol(i,2)/(1.0-vqa(i,1)*pol(i,2))

			if (real(wc0) .eq. 0.0) cycle

			om2 = ppmomega**2*real(wci)/(real(wc0)-real(wci))

			if (om2 .gt. 0.0) then

				ppmw(i) = sqrt(om2)

				ppmc(i) = 0.5*real(wc0)*ppmw(i)

			else

				j = j+1

			end if

		end do

		if (root) write(300,"(A,I0,A,I0,A)") " plasmon-pole fit failed (no correlation) for ",j," of ",nkpt," q points"

	else

		allocate(ppmw(1),ppmc(1))

	end if


	!second pass: self-energy correlation part
	!$omp parallel default(shared) private(il,i,row)
	allocate(row(w90basis,w90basis,merge(nkpt,0,nloc > nkeep)))
	!$omp do schedule(dynamic)
	do il=1,nloc
		i = kfirst+il-1
		if (il .le. nkeep) then
			call gw_corr(i,mm(:,:,:,il))
		else
			call gw_overlap_row(dft,w90basis,nkpt,i,vec,svec,row)
			call gw_corr(i,row)
		end if
	end do
	!$omp end do
	deallocate(row)
	!$omp end parallel

	call kdist_sum_c(selfc,size(selfc))
	call kdist_sum_r(znk,size(znk))

	if (root) then
	write(300,*)"self_c(n,q) calculated"
	write(300,*)
	call flush(300)
	end if

	deallocate(pol,w0,vqa,ppmw,ppmc)
	if (gwfreq .eq. "mpa") deallocate(mpaom,mpar)

	end if

	call gw_blas_threads(nthreads)
	deallocate(mm,vec,svec,keigv,qpt,imq,ovp)

	if (root) then

	!correct eigenvalues

	allocate(eigcor(w90basis,nkpt),eigcoravg(w90basis,nkpt))
	
	allocate(encor(w90basis,nkpt),encoravg(w90basis,nkpt))
	
	do i=1,nkpt
	 do j=1,w90basis
	
		eigcor(j,i) = znk(j,i)*(selfx(j,i)+real(selfc(j,i)))
	
	 end do
	end do	
	
	write(301,*) w90basis
	write(301,*) nkpt	
	write(301,*) ngrid(1),ngrid(2),ngrid(3)
	write(301,*)
	
	do i=1,nkpt
	
		write(301,*) '#kpt n:',i,kpt(i,1),kpt(i,2),kpt(i,3)
		write(301,*) '#EnTB G0W0cor selfx Re(selfc) Im(selfc) Znk'
		write(301,*)
		
	 do j=1,w90basis
	 
	 	write(301,'(6E18.8)') ebands(j,i),eigcor(j,i),selfx(j,i),real(selfc(j,i)),aimag(selfc(j,i)),znk(j,i)
	 
	 end do
	
		write(301,*)
	
	end do
	
	do i=1,w90basis
	
		
	 do j=1,nkpt
	 
	 	encor(i,j) = ebands(i,j)+eigcor(i,j)
	 	 
	 end do	
	
	end do		
	
	allocate(selfcavg(w90basis),selfxavg(w90basis),znkavg(w90basis))
	
	call selfavg(nkpt,w90basis,selfx,selfc,znk,selfxavg,selfcavg,znkavg)
	
	do i=1,nkpt
	 do j=1,w90basis
	
		eigcoravg(j,i) = znkavg(j)*(selfxavg(j)+real(selfcavg(j)))
	
	 end do
	end do	
	
	write(304,*) '#G0W0cor-avg selfx-avg Re(selfc-avg) Im(selfc-avg) Znk-avg'
	
	do i=1,w90basis
	
	  write(304,*) eigcoravg(i,1),selfxavg(i),real(selfcavg(i)),aimag(selfcavg(i)),znkavg(i)
	
	end do				
	
	!estimating GW gap
	
	!write(300,*)
	!write(300,*)"QP Eigenvalues and Eigenvectors in k-mesh calculated"	
	!write(300,*)
	
	!call gapfinder(w90basis,nkpt,nocpk,encor,nkc,nkv,nkgap,gap,cbm,vbm)
	
	!write(300,*) "G0W0 QP fundamental band gap (eV):",cbm-vbm
	!write(300,*) "G0W0 QP direct band gap (eV):",gap
	!write(300,*)
	!write(300,*)
	!write(300,*)"G0W0 QP kpoint cbm"
	!write(300,"(3E18.8)")kpt(nkc,1),kpt(nkc,2),kpt(nkc,3)
	!write(300,*)	
	!write(300,*)"G0W0 QP kpoint vbm"
	!write(300,"(3E18.8)")kpt(nkv,1),kpt(nkv,2),kpt(nkv,3)
	!write(300,*)		 
	!write(300,*)"G0W0 QP kpoint direct band gap"
	!write(300,"(3E18.8)")kpt(nkgap,1),kpt(nkgap,2),kpt(nkgap,3)	
	!call flush(300)	
	
	
	write(305,*) w90basis
	write(305,*) nkpt	
	write(305,*) ngrid(1),ngrid(2),ngrid(3)
	write(305,*)
	
	do i=1,nkpt
	
		write(305,*) '#kpt n:',i,kpt(i,1),kpt(i,2),kpt(i,3)
		write(305,*) '#EnTB G0W0cor selfx Re(selfc) Im(selfc) Znk'
		write(305,*)
		
	 do j=1,w90basis
	 
	 	if (abs(eigcor(j,i)-eigcoravg(j,i)) .gt. rnmgw ) then
	 	
	 		eigcor(j,i)= eigcoravg(j,i)
	 		selfx(j,i) = selfxavg(j)
	 		selfc(j,i) = selfcavg(j)
	 		znk(j,i) = znkavg(j)
	 	
	 	end if
	 
	 	write(305,'(6E18.8)') ebands(j,i),eigcor(j,i),selfx(j,i),real(selfc(j,i)),aimag(selfc(j,i)),znk(j,i)
	 
	 end do
	
		write(305,*)
	
	end do	
	
	do i=1,w90basis
	
		
	 do j=1,nkpt
	 
	 	encor(i,j) = ebands(i,j)+eigcor(i,j)
	 	encoravg(i,j) = ebands(i,j)+eigcoravg(i,j)	 
	 
	 end do	
	
	end do		

	!estimating GW gap
	
	!write(300,*)
	!write(300,*)"QP Eigenvalues and Eigenvectors renormalized in k-mesh calculated"	
	!write(300,*)
	
	!call gapfinder(w90basis,nkpt,nocpk,encor,nkc,nkv,nkgap,gap,cbm,vbm)
	
	!write(300,*) "G0W0 QP fundamental band gap (eV):",cbm-vbm
	!write(300,*) "G0W0 QP direct band gap (eV):",gap
	!write(300,*)
	!write(300,*)
	!write(300,*)"G0W0 QP kpoint cbm"
	!write(300,"(3E18.8)")kpt(nkc,1),kpt(nkc,2),kpt(nkc,3)
	!write(300,*)	
	!write(300,*)"G0W0 QP kpoint vbm"
	!write(300,"(3E18.8)")kpt(nkv,1),kpt(nkv,2),kpt(nkv,3)
	!write(300,*)		 
	!write(300,*)"G0W0 QP kpoint direct band gap"
	!write(300,"(3E18.8)")kpt(nkgap,1),kpt(nkgap,2),kpt(nkgap,3)	
	!call flush(300)	
							
	deallocate(encor)
	
	write(300,*)
	write(300,*)"QP Eigenvalues and Eigenvectors avg in k-mesh calculated"	
	write(300,*)
	
	call gapfinder(w90basis,nkpt,nocpk,encoravg,nkc,nkv,nkgap,gap,cbm,vbm)
	
	if (min(nkc,nkv,nkgap) .eq. 0) then
	write(300,*) 'no band gap: no k point has both an occupied and an empty band (check the Fermi level, FERMI_SHIFT= and NOCPF=)'
	else
	write(300,*) "G0W0 QP avg fundamental band gap (eV):",cbm-vbm
	write(300,*) "G0W0 QP avg direct band gap (eV):",gap
	write(300,*)
	write(300,*)
	write(300,*)"G0W0 QP avg kpoint cbm"
	write(300,"(3E18.8)")kpt(nkc,1),kpt(nkc,2),kpt(nkc,3)
	write(300,*)	
	write(300,*)"G0W0 QP avg kpoint vbm"
	write(300,"(3E18.8)")kpt(nkv,1),kpt(nkv,2),kpt(nkv,3)
	write(300,*)		 
	write(300,*)"G0W0 QP avg kpoint direct band gap"
	write(300,"(3E18.8)")kpt(nkgap,1),kpt(nkgap,2),kpt(nkgap,3)	
	end if
	call flush(300)
	
	deallocate(selfcavg,selfxavg,znkavg,encoravg)

	call date_and_time(VALUES=values2)

	write(300,*)
	write(300,*) 'end','   ','month',values2(2),'day',values2(3),'',values2(5),'hours',values2(6),'min',values2(7),'seg'
	write(300,*)

	close(300)
	close(301)
	close(302)
	close(303)
	close(304)
	close(305)

	end if

	deallocate(ebands,rvec,hopmatrices,ihopmatrices,ffactor,kpt)

	! the corrections are read by the other tools of the same run
	call kdist_barrier()

contains

	! exchange self-energy of the states of kpt(iq) and polarization at q = kpt(iq), from
	! the overlaps m(band of kpt(iq), band of kpt(k), k)
	subroutine gw_x_pol(iq,m,pth)
	complex(kind=8),intent(inout) :: pth(nkpt,npol)

	integer,intent(in) :: iq
	real,intent(in) :: m(w90basis,w90basis,nkpt)

	integer :: k,n,l,w
	real :: vq,gw_vq,enocp,df,de

	do k=1,nkpt

		vq = gw_vq(coultypegw,kpt(iq,:),kpt(k,:),edielgw,rlat,ngrid,ktolgw)

		do l=1,nocpk(k)
			do n=1,merge(nocpk(iq),w90basis,nocponly)
				selfxd(n,iq) = selfxd(n,iq) - real(waux,8)*vq*m(n,l,k)
			end do
		end do

		if (selfxonly) cycle

		do l=1,w90basis
			do n=1,w90basis
				df = enocp(fermishift,keigv(iq,n)) - enocp(fermishift,keigv(k,l))
				if (df .eq. 0.0) cycle
				de = keigv(k,l) - keigv(iq,n)
				do w=1,npol
					pth(imq(k,iq),w) = pth(imq(k,iq),w) + real(df*m(n,l,k),8)/cmplx(zfreq(w)-de,kind=8)
				end do
			end do
		end do

	end do

	end subroutine gw_x_pol

	! correlation self-energy and Z of the states of kpt(ik): frequency integral by the
	! trapezoidal rule
	subroutine gw_corr(ik,m)

	integer,intent(in) :: ik
	real,intent(in) :: m(w90basis,w90basis,nkpt)

	integer :: q,n,l,w,iqt,nmax
	real :: em,en,domega,auxself2
	complex :: auxself1
	integer :: nw
	real :: wim(nomega),node(nomega)
	complex(kind=8) :: s1,sc(w90basis)
	real(kind=8) :: s2,dsc(w90basis)

	! states of kpt(ik) that get a correction; l still runs over all the states

	nmax = merge(nocpk(ik),w90basis,nocponly)


	sc = 0d0
	dsc = 0d0
	domega = (omega(2)-omega(1))/pi

	do q=1,nkpt


		iqt = imq(ik,q)


		if (gwfreq .eq. "mpa") then

			do w=1,gwnpoles

				if (mpar(iqt,w) .eq. (0.0,0.0)) cycle

				do l=1,w90basis

					em = keigv(q,l)

					do n=1,nmax

						call gw_pole_self(fermishift,keigv(ik,n),em,mpaom(iqt,w),mpar(iqt,w),smegw,s1,s2)

						sc(n) = sc(n) + s1*m(n,l,q)*waux

						dsc(n) = dsc(n) + s2*m(n,l,q)*waux

					end do

				end do

			end do

			cycle

		end if

		if (gwfreq .eq. "ppm") then

			nw = 1

			node(1) = ppmw(iqt)

			wim(1) = ppmc(iqt)

			if (ppmc(iqt) .eq. 0.0) cycle

		else

			nw = nomega

			node = omega

			wim = aimag(w0(iqt,:))*domega

			wim(1) = 0.5*wim(1)

			wim(nomega) = 0.5*wim(nomega)

		end if

		do l=1,w90basis
			em = keigv(q,l)
			do n=1,nmax
				en = keigv(ik,n)
				s1 = 0d0
				s2 = 0d0
				do w=1,nw
					s1 = s1 + wim(w)*auxself1(fermishift,en,em,node(w),smegw)
					s2 = s2 + wim(w)*auxself2(fermishift,en,em,node(w),smegw)
				end do
				sc(n) = sc(n) + s1*m(n,l,q)*waux
				dsc(n) = dsc(n) + s2*m(n,l,q)*waux
			end do
		end do

	end do

	selfc(:,ik) = cmplx(sc)
	znk(:,ik) = real(1d0/(1d0-dsc))

	end subroutine gw_corr

end subroutine sgw_mesh
