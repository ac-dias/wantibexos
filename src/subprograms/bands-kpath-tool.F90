

!gfortran bands-kpath-tool.f90 -o bands_tool.x -llapack95 -lopenblas -fopenmp

subroutine bandstool(nthreads,outputfolder,params,kpaths,orbw, &
		     exc,mag,mshift,dft,nocpf,fermishift)

	use omp_lib
	use mpi_kdist
	use hamiltonian_input_variables
	use input_variables, only: projalgo,lorbit
	use lorbit_subs
	use basis_set_subs, only: basis_t, basis_set_read, basis_w90_warning
	use input_variables, only: basisset
	implicit none

	type(basis_t) :: basis
	integer :: kfirst,klast
	logical :: root

	real,allocatable,dimension(:) :: gwcor !G0W0 correction per band
	integer :: i,j,k,erro,j2
	real,parameter :: pi=acos(-1.)

	!complex,allocatable,dimension(:,:) :: htb
	real,allocatable,dimension(:) :: eigv

	real,allocatable,dimension(:,:,:) :: ebands
	real,allocatable,dimension(:,:,:) :: lbands !<L>: (band,k,xyz)
	logical :: lorb
	type(lorbit_t) :: chan
	real,allocatable,dimension(:,:,:) :: pbands !LORBIT= weights: (channel,band,k)
	real,allocatable,dimension(:) :: wbasis
	character(len=100) :: message

	complex,allocatable,dimension(:,:) :: autovetores

	real,allocatable,dimension(:,:) :: kpts

	real,allocatable,dimension(:) :: orbweight

	real :: kx,ky,kz,kp

	real :: lco

	complex :: spz,spx,spy
	complex :: lox,loy,loz

	!variaveis kpoints

	integer :: nks
	integer :: nkpts
	real,allocatable,dimension(:,:) :: ks

	!call input_read

	!modificacoes versao 2.1

	integer :: nthreads
	integer,dimension(3) :: ngrid
	integer :: nc,nv
	!integer :: ncrpa,nvrpa
	!integer :: ncbz,nvbz
	real :: edos0,edosf,numdos
	real :: ebse0,ebsef,numbse
	real :: sme,exc,rk
	real,dimension(3) :: mshift
	real :: ktol
	character(len=70) :: params   !parametros TB
	character(len=70) :: orbw     !peso orbitais lcount
	character(len=70) :: kpaths    !kpath
	character(len=70) :: kpathsbse    !kpath
	!character(len=70) :: diein    !ambiente dieletrico
	character(len=70) :: outputfolder    !pasta saida
	character(len=70) :: calcparms
	character(len=70) :: meshtype
	character(len=5) :: coultype
	real,dimension(3) :: ediel,mag
	character(len=1) :: dft	
	
	integer,allocatable,dimension(:) :: nocpj
	integer :: nkc,nkv,nkgap
	real :: cbm,vbm,gap
	
	integer :: nocpf
	real :: fermishift
	complex,allocatable,dimension(:,:) :: ovptb
	complex,allocatable,dimension(:,:) :: proj !S(k)^1/2 (Lowdin) or S(k) (Mulliken)
	logical :: lowdinproj
	
	!integer :: power
	!logical :: lowdin

	!fim modificacoes versao 2.1

	! INPUT : lendo os parametros do modelo de tight-binding
	
	OPEN(UNIT=202, FILE= kpaths,STATUS='old', IOSTAT=erro)
    	if (erro/=0) stop "Error opening kpath input file"


	!OUTPUT : criando arquivos de saida
	root = kdist_root()

	if (root) then
		OPEN(UNIT=300, FILE=trim(outputfolder)//"bands.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening bands output file"
		OPEN(UNIT=301, FILE=trim(outputfolder)//"bands_kpath_coord.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening bands kpath coord output file"
		OPEN(UNIT=500, FILE=trim(outputfolder)//"cbm_vbm-kpath.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening cbm-vbm kpath output file"
		OPEN(UNIT=501, FILE=trim(outputfolder)//"gap-kpath.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening gap kpath output file"
	end if

	!OPEN(UNIT=500, FILE=trim(outputfolder)//"nocp.dat",STATUS='unknown', IOSTAT=erro)
    	!if (erro/=0) stop "Erro na abertura do arquivo de saida nocp"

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

	! basis set of the Hamiltonian
	call basis_set_read(basisset,w90basis,systype,basis)

	! the bands do not need L: without it they are written as before
	call l_orb_check(dft,systype,basis,message)
	lorb = len_trim(message) == 0
	if (root) then
		if (dft .ne. "S") call basis_w90_warning(params,basis,2077)
		if (.not. lorb) write(2077,"(A)") " WARNING: bands_lorb.dat and bands_j.dat were NOT written: "//trim(message)
	end if


	

	read(202,*) nks
	read(202,*) nkpts

	allocate(ks(nks,3))

	do i=1,nks

		read(202,*) ks(i,1),ks(i,2),ks(i,3)
	
	end do

	allocate(orbweight(w90basis))

	OPEN(UNIT=203, FILE= orbw,STATUS='old', IOSTAT=erro)
    	if (erro/=0) then
	
	  orbweight= 1.0

	else

	  do i=1,w90basis
		read(203,*) orbweight(i)
	  end do

	end if



	!termino leitura parametros

	!parametros do calculo

	!OPEN(UNIT=2077, FILE= trim(calcparms)//"bands_calc.dat",STATUS='unknown', IOSTAT=erro)
    	!if (erro/=0) stop "Erro na abertura do arquivo de saida parametros calculo"

	!call param_out(2077,nthreads,outputfolder,calcparms,ngrid,nc,nv,edos0,edosf,numdos, &
	!	     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
	!	     exc,mshift,coultype)

	!close(2077)

	!termino parametros calculo
 

	allocate(autovetores(w90basis,w90basis),eigv(w90basis))
	allocate(ebands(w90basis,((nks/2)*nkpts),9))
	!allocate(kpts(nkpts*(nks-1),4))
	allocate(kpts((nks/2)*nkpts,4))
	allocate(nocpj((nks/2)*nkpts))

	!definindo kpath

	call kpath(outputfolder,rlat(1,:),rlat(2,:),rlat(3,:),nks,ks,nkpts,kpts)

	!termino definicao kpath

	allocate(lbands(w90basis,((nks/2)*nkpts),3))
	ebands=0.0
	lbands=0.0
	allocate(wbasis(w90basis))
	if (lorbit > 0) then
		call lorbit_channels(lorbit,systype,basis,chan)
		allocate(pbands(chan%nch,w90basis,(nks/2)*nkpts))
		pbands = 0.0
	end if
	nocpj=0
	call kdist_range((nks/2)*nkpts,kfirst,klast)
	
	
	allocate(ovptb(w90basis,w90basis))
	allocate(proj(w90basis,w90basis))
	lowdinproj = (projalgo .eq. "lowdin")
	
		!write(*,*) "before main loop"
	
	
	allocate(gwcor(w90basis))
	call gwcor_read(outputfolder,w90basis,gwcor,"band structure")
	!$omp parallel do default(shared) private(j,i,kp,kx,ky,kz,eigv,autovetores,ovptb,spx,spy,spz,lox,loy,loz,lco,proj,wbasis)	
	do j=kfirst,klast

	        kp= kpts(j,1)
		kx= kpts(j,2)
		ky= kpts(j,3)
		kz= kpts(j,4)
		

#ifdef MKL
		call MKL_SET_NUM_THREADS(1)
#endif		


#ifdef AOCL		
		call bli_thread_set_num_threads(1)
#endif	

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(1)
		
#endif	

		
		call eigsys(nthreads,dft,systype,scs,exc,nocpj(j),ffactor,kx,ky,kz,w90basis,nvec,rlat,rvec,hopmatrices,&
		    ihopmatrices,ovp,efermi,eigv,autovetores,nocpf,fermishift,mag)
		    
		!call eigsysl(nthreads,dft,systype,scs,exc,nocp,ffactor,kx,ky,kz,w90basis,nvec,rlat,rvec,hopmatrices,&
		 !   ihopmatrices,ovp,efermi,eigv,autovetores,nocpf,fermishift,mag,lowdin,power,ovptb,smh)	
		 
		 
		if (dft .eq. "S") then
		 call overlap(w90basis,nvec,rvec,ovp,kx,ky,kz,ovptb)
		 proj = ovptb
		 if (lowdinproj) call overlap_sqrt(w90basis,ovptb,proj)
		else
		 continue
		end if
		
		
		do i=1,w90basis

			call layercont(w90basis,dft,autovetores(i,:),orbweight,proj,lowdinproj,lco)
			call spinvl(w90basis,autovetores(i,:),dft,systype,ovptb,spx,spy,spz)

			
			ebands(i,j,1) = kp
			ebands(i,j,2) = eigv(i) + gwcor(i)
			ebands(i,j,3) = real(spx)
			ebands(i,j,4) = real(spy)
			ebands(i,j,5) = real(spz)						
			ebands(i,j,6) = lco
			ebands(i,j,7) = kx
			ebands(i,j,8) = ky
			ebands(i,j,9) = kz									

			if (lorb) then
				call lorbvl(w90basis,autovetores(i,:),dft,systype,basis,ovptb,lox,loy,loz)
				lbands(i,j,1) = real(lox)
				lbands(i,j,2) = real(loy)
				lbands(i,j,3) = real(loz)
			end if

			if (lorbit > 0) then
				call orbital_weights(w90basis,dft,autovetores(i,:),proj,lowdinproj,wbasis)
				call lorbit_sum(chan,wbasis,pbands(:,i,j))
			end if

		end do		 
		     
		
#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif		

#ifdef AOCL		
		call bli_thread_set_num_threads(nthreads)
#endif	

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
		
#endif	
    
		   
		    

		!write(500,*) nocp,kx,ky,kz 
		
		

		




	end do
	!$omp end parallel do

	! each rank filled its own block of k points, the rest is zero
	call kdist_sum_r(ebands,size(ebands))
	call kdist_sum_r(lbands,size(lbands))
	if (lorbit > 0) call kdist_sum_r(pbands,size(pbands))
	call kdist_sum_i(nocpj,size(nocpj))
	
	
	!write(*,*) "autovetores e autovalores"
	
	

	
	call gapfinder(w90basis,((nks/2)*nkpts),nocpj,ebands(:,:,2),nkc,nkv,nkgap,gap,cbm,vbm)

	if (root) then
		write(500,"(1X,I0)") count((/nkv,nkc/) .gt. 0)
		write(500,*) "C"
		if (nkv .gt. 0) write(500,"(3E18.8,I7,1F18.8)") kpts(nkv,2),kpts(nkv,3),kpts(nkv,4),nocpj(nkv),vbm
		if (nkc .gt. 0) write(500,"(3E18.8,I7,1F18.8)") kpts(nkc,2),kpts(nkc,3),kpts(nkc,4),nocpj(nkc)+1,cbm
	end if
	
	
	if (root) then
		if (min(nkc,nkv,nkgap) .eq. 0) then
		write(501,*) 'no band gap: no k point has both an occupied and an empty band (check the Fermi level, FERMI_SHIFT= and NOCPF=)'
		else
		write(501,*) "fundamental band gap (eV):",cbm-vbm
		write(501,*) "direct band gap (eV):",gap
		write(501,*)
		write(501,*)
		write(501,*)"kpoint cbm"
		write(501,"(3E18.8)")kpts(nkc,2),kpts(nkc,3),kpts(nkc,4)
		write(501,*)	
		write(501,*)"kpoint vbm"
		write(501,"(3E18.8)")kpts(nkv,2),kpts(nkv,3),kpts(nkv,4)
		write(501,*)		 
		write(501,*)"kpoint direct band gap"
		write(501,"(3E18.8)")kpts(nkgap,2),kpts(nkgap,3),kpts(nkgap,4)
		end if
	end if


	if (root) then
		write(300,*) "#k-path energy <sx> <sy> <sz> orbital"	
		write(301,*) "#kx ky kz k-path energy "	
	end if
	
	do i=1,w90basis

			if (root) then
				write(300,*) "#band",i
				write(301,*) "#band",i			
			end if

		
		do j=1,(nks/2)*nkpts

	               if (root) write(300,"(1E20.8,1F20.8,4F20.6)") ebands(i,j,1),ebands(i,j,2),ebands(i,j,3),&
	                            ebands(i,j,4),ebands(i,j,5),ebands(i,j,6)
	                            
	               if (root) write(301,"(4E20.8,1F20.8)") ebands(i,j,7),ebands(i,j,8),ebands(i,j,9),&
	                            ebands(i,j,1),ebands(i,j,2)	                            

		end do

			if (root) then
				write(300,*)
				write(301,*)			
			end if

	end do



	if (root .and. lorb) then
		call bands_write('bands_lorb.dat','<lx> <ly> <lz>',lbands)
		! J= L+S in units of hbar, S= sigma/2; NP: both spins in each band, <S>= 0 (spinvl gives <sz>= 1)
		if (systype .ne. "NP") lbands = lbands+0.5*ebands(:,:,3:5)
		call bands_write('bands_j.dat','<lx>+<sx>/2 <ly>+<sy>/2 <lz>+<sz>/2',lbands)
	end if

	if (root .and. lorbit > 0) call fatbands_write()

	deallocate(rvec,hopmatrices,ihopmatrices,ffactor)
	
	!if (dft .eq. "S") then
	deallocate(ovp,ovptb)
	!else
	! continue
	!end if

	deallocate(eigv)
	deallocate(kpts)
	deallocate(orbweight)
	deallocate(autovetores)
	deallocate(ebands,lbands)
	deallocate(ks)
	deallocate(nocpj)


	close(200)
	close(300)
	close(301)
	close(202)
	close(203)
	close(500)
	close(501)




contains

	! the layout of bands.dat with other expectation values
	subroutine bands_write(filename,labels,val)

	character(len=*),intent(in) :: filename,labels
	real,dimension(:,:,:),intent(in) :: val
	integer :: ib,ik,unitout,ierr

	open(newunit=unitout,file=trim(outputfolder)//filename,status='unknown',iostat=ierr)
	if (ierr /= 0) stop "Error opening bands angular momentum output file"

	write(unitout,*) "#k-path energy "//labels//" orbital"
	do ib=1,w90basis
		write(unitout,*) "#band",ib
		do ik=1,size(val,2)
			write(unitout,"(1E20.8,1F20.8,4F20.6)") ebands(ib,ik,1),ebands(ib,ik,2),val(ib,ik,:),ebands(ib,ik,6)
		end do
		write(unitout,*)
	end do

	close(unitout)

	end subroutine bands_write

	! LORBIT=: one file per species or atom, in the blocks of bands.dat
	subroutine fatbands_write()

	integer :: ig,ib,ik,unitout

	do ig=1,chan%ngroups
		call lorbit_open(chan,ig,trim(outputfolder)//'fatbands_','k-path energy',unitout)
		do ib=1,w90basis
			write(unitout,*) "#band",ib
			do ik=1,size(pbands,3)
				write(unitout,"(1E20.8,1F20.8,*(F12.6))") ebands(ib,ik,1),ebands(ib,ik,2),&
					pbands(chan%gfirst(ig):chan%gfirst(ig+1)-1,ib,ik)
			end do
			write(unitout,*)
		end do
		close(unitout)
	end do

	end subroutine fatbands_write

end subroutine bandstool
