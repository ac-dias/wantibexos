subroutine boltztransport(nthreads,outputfolder,ngrid,nsteps,smeboltz,params,exc,mag,mshift,dft,nocpf,fermishift, &
                           mu0,muf,nmu,btemp,klat,elft,hlft,sysdim)

	use omp_lib
	use hamiltonian_input_variables

	
	use mpi_kdist
	use basis_set_subs, only: basis_t, basis_set_read
	use input_variables, only: basisset
	use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
	implicit none

	type(basis_t) :: basis
	integer :: kfirst,klast
	logical :: root
	
	real,allocatable,dimension(:) :: gwcor !G0W0 correction per band
	integer :: i,j,k1,erro
	
	integer :: nthreads
	integer,dimension(3) :: ngrid
	character(len=70) :: outputfolder    !pasta saida
	character(len=70) :: params   !parametros TB	
	character(len=1) :: dft
	real,dimension(3) :: mag
	real,dimension(3) :: mshift	
	real :: smeboltz,exc
	integer :: nocpf
	real :: fermishift	
	
	integer :: nsteps,nmu
	real :: mu0,muf
	real,dimension(3) :: elft,hlft,klat
	real :: btemp
	real :: e0,ef
	
	integer :: ngkpt
	
	real,allocatable,dimension(:) :: eaux
	complex,allocatable,dimension(:,:) :: vaux 
	
	real,allocatable,dimension(:,:) :: autovalores
	complex,allocatable,dimension(:,:,:) :: autovetores
	
	real,allocatable,dimension(:,:) :: kpts
	integer,allocatable,dimension(:) :: nocpj
	
	real,allocatable,dimension(:) :: enint
	real,allocatable,dimension(:) :: mu
	real,allocatable,dimension(:,:,:)  :: elvel
	real,allocatable,dimension(:,:,:)  :: szero
	real,dimension(:),allocatable :: egen
	real,allocatable,dimension(:,:) :: tdfres
	real,allocatable,dimension(:,:) :: dfermi
	
	real,allocatable,dimension(:,:) :: kij,seij,sij,ztij,pfij,sigsij
	real,allocatable,dimension(:,:) :: sijaux,kijaux
	real :: auxkij,auxsij,auxseij,auxpfij
	character(len=5) :: sysdim
	integer :: ndim_zt !periodic directions: ZT is 0/0 along the others
	character(len=2),parameter :: axis(3) = (/"xx","yy","zz"/)

	real :: dfermidist,df1
	
	real,parameter :: keV = 8.617330350E-5  !Boltzmann's constant eV/K
	real,parameter :: a2m = 1.0E-10 !convert angstrom to meter
	real,parameter :: echarge = 1.602176620898E-19 !electron charge in coulomb
	real,parameter :: hbar = 6.582119569E-16 !hbar planck's constant	
	
	real:: t0,tf
	integer,dimension(8) :: values,values2
	
	character(len=200) :: file1,file2,file3,file4,file5,file6
	
	!real,parameter :: a2m = 1.0E-10 !convert angstrom to meter
	!real,parameter :: echarge = 1.602176620898E-19 !electron charge in coulomb

	
	!OUTPUT : criando arquivos de saida
	root = kdist_root()

	if (root) then
		OPEN(UNIT=400, FILE=trim(outputfolder)//"log_boltzmann_transport.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening boltzmann transport log file"
	end if
    	
    	write (file1,"(a17,F7.3,a6)") "elec_condutivity_",btemp,"_K.dat"
	write (file2,"(a8,F7.3,a6)") "seebeck_",btemp,"_K.dat"
	write (file3,"(a30,F7.3,a6)") "electron_thermal_conductivity_",btemp,"_K.dat"
	write (file4,"(a13,F7.3,a6)") "power_factor_",btemp,"_K.dat"
	write (file5,"(a3,F7.3,a6)") "ZT_",btemp,"_K.dat"
	write (file6,"(a4,F7.3,a6)") "TDF_",btemp,"_K.dat"    	
	
	if (root) then
		OPEN(UNIT=300, FILE=trim(outputfolder)//trim(file1),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening electrical conductivity output file"
		OPEN(UNIT=301, FILE=trim(outputfolder)//trim(file2),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening seebeck coeficient output file"
		OPEN(UNIT=302, FILE=trim(outputfolder)//trim(file3),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening electron thermal conductivity output file"
		OPEN(UNIT=303, FILE=trim(outputfolder)//trim(file4),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening power factor output file"
		OPEN(UNIT=304, FILE=trim(outputfolder)//trim(file5),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening ZT - figure of merit output file"
		OPEN(UNIT=305, FILE=trim(outputfolder)//trim(file6),STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening TDF - transport distribution function output file"
	end if
	!OPEN(UNIT=306, FILE=trim(outputfolder)//"DFERMI.dat",STATUS='unknown', IOSTAT=erro)
    	!if (erro/=0) stop "Error opening derivative fermi distribution output file"     	  	   	  	
    	
	call cpu_time(t0)
	call date_and_time(VALUES=values)
	    	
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
    	
   	ngkpt = ngrid(1)*ngrid(2)*ngrid(3) 	
   	allocate(kpts(ngkpt,3))
   	
   	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),kpts)
   	
	if (root) then
		write(400,*)
		write(400,*) 'calc type: ', systype
		write(400,*)
		write(400,*) 'threads:', nthreads
		write(400,*)
		write(400,*) 'grid:',ngrid(1),ngrid(2),ngrid(3)
		write(400,*)
		write(400,"(A13,3F15.4)") 'kmesh shift:',mshift(1),mshift(2),mshift(3)
		write(400,*)
		write(400,*) 'temperature:',btemp
		write(400,*) 'integration steps:',nsteps
		write(400,*) 'smearing:',smeboltz
		write(400,*) 		
		write(400,*) 'electron lifetime - x:',elft(1)
		write(400,*) 'electron lifetime - y:',elft(2)
		write(400,*) 'electron lifetime - z:',elft(3)		
		write(400,*) 'hole lifetime - x:',hlft(1)
		write(400,*) 'hole lifetime - y:',hlft(2)
		write(400,*) 'hole lifetime - z:',hlft(3)		
		write(400,*) 
		write(400,*) 'lattice thermal conductivity:',klat(1),klat(2),klat(3)					
		write(400,*)
		write(400,*) 'mu steps:',nmu
		write(400,*) 'mu initial:', mu0,' ','mu final:',muf
		write(400,*)				
		write(400,*) 'begin','  ','month',values(2),'day',values(3),'',values(5),'hours',values(6),'min',values(7),'seg'
		write(400,*) 

		call flush(400)	   	
	end if
   	
   	
   	allocate(nocpj(ngkpt))
   	
   	call kdist_range(ngkpt,kfirst,klast)
   	allocate(autovalores(kfirst:klast,w90basis))
   	allocate(autovetores(kfirst:klast,w90basis,w90basis))
   	
   	allocate(vaux(w90basis,w90basis),eaux(w90basis))
   	
   	
	e0= huge(e0)
	ef= -huge(ef)
   	
	!$omp parallel do default(shared) private(j,i,k1,eaux,vaux) &
	!$omp& reduction(min:e0) reduction(max:ef)
   	do j=kfirst,klast
   	
#ifdef MKL
		call MKL_SET_NUM_THREADS(1)
#endif		


#ifdef AOCL		
		call bli_thread_set_num_threads(1)
#endif

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(1)
		
#endif		
   		
		call eigsys(nthreads,dft,systype,scs,exc,nocpj(j),ffactor,kpts(j,1),kpts(j,2),kpts(j,3),w90basis,nvec,rlat,rvec,hopmatrices,&
		    ihopmatrices,ovp,efermi,eaux,vaux,nocpf,fermishift,mag)
		    
#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif		

#ifdef AOCL		
		call bli_thread_set_num_threads(nthreads)
#endif	

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
		
#endif
		
		
		
		do i=1,w90basis
		
			autovalores(j,i) = eaux(i)
		
		end do
		
		do i=1,w90basis
		 do k1=1,w90basis
		
			autovetores(j,i,k1) = vaux(i,k1)
		
		 end do
		end do
		
		if (eaux(1) .lt. e0 ) then
		
			e0 = eaux(1)
			
		end if
		
		
		if (eaux(w90basis) .gt. ef ) then
		
			ef = eaux(w90basis)
			
		end if				
   	
   	end do
   	!$omp end parallel do
   	
	if (root) then
		write(400,*) 'eigenvalues and eigenvectors calculated'
		call flush(400)   	
	end if
   	
   	deallocate(eaux,vaux)
   	
   	allocate(elvel(w90basis,kfirst:klast,3))
	allocate(egen(w90basis))
   	
	allocate(szero(nvec,w90basis,w90basis))
	szero = 0.0

   	!$omp parallel do default(shared) private(i,j,egen)
   	do i=kfirst,klast

		!eigenvalues in the reference of the input Hamiltonian: undo the Fermi shift and the scissor of eigsys
		do j=1,w90basis
			egen(j) = autovalores(i,j) + efermi + fermishift
			if (j .gt. nocpj(i)) egen(j) = egen(j) - scs
		end do

		call bndvel(dft,systype,exc,mag,kpts(i,1),kpts(i,2),kpts(i,3),ffactor,w90basis,nvec,rlat,rvec,&
		            hopmatrices,ihopmatrices,ovp,szero,egen,autovetores(i,:,:),elvel(:,i,1),elvel(:,i,2),elvel(:,i,3))

   	end do
	!$omp end parallel do

	deallocate(szero)
	
	! G0W0 quasi-particle energies (the band velocities above keep the DFT ones)
	allocate(gwcor(w90basis))
	call gwcor_read(outputfolder,w90basis,gwcor,"transport")
	do i=kfirst,klast
		autovalores(i,:) = autovalores(i,:) + gwcor
	end do
	e0 = minval(autovalores)
	ef = maxval(autovalores)
	call kdist_min_r(e0)
	call kdist_max_r(ef)
	deallocate(gwcor)

	if (root) then
		write(400,*) 'band velocities calculated'
		call flush(400)	
	end if
   	
   	allocate(enint(nsteps))
   	allocate(tdfres(nsteps,3))
   	
   	!write(*,*) e0,ef
   	
   	!$omp parallel do default(shared) private(i)
   	do i=1,nsteps
   	
   	 enint(i) = e0 + (ef-e0)*((real(i)-1.0)/(real(nsteps)-1.0))   
   	
   	if (klast .ge. kfirst) then
   	call tdf(systype,rlat,w90basis,klast-kfirst+1,autovalores,nocpj(i),smeboltz,enint(i),elft,hlft,elvel(:,:,1),&
   	          elvel(:,:,2),elvel(:,:,3),tdfres(i,:))
   	! tdf divides by the number of k points it receives
   	tdfres(i,:) = tdfres(i,:)*(real(klast-kfirst+1)/real(ngkpt))
   	else
   	tdfres(i,:) = 0.0
   	end if
   	 
   	
   	end do
   	!$omp end parallel do
   	
   	call kdist_sum_r(tdfres,size(tdfres))

   	if (root) write(305,*) "#","  ", "energy","  ","xx","  ","yy","  ","zz"
   	
   	do i=1,nsteps
   	   if (root) write(305,"(1F18.6,3E18.8)") enint(i),tdfres(i,1),tdfres(i,2),tdfres(i,3)
   	   
   	end do
   	
	if (root) then
		write(400,*) 'transport distribution function calculated'
		call flush(400)   	
	end if
   	
   	deallocate(nocpj)
   	deallocate(kpts)
   	deallocate(autovetores,autovalores)
   	deallocate(elvel)
   	deallocate(ovp)
   	deallocate(rvec,hopmatrices,ihopmatrices,ffactor)
   	
   	allocate(mu(nmu))
   	allocate(sij(nmu,3),sijaux(nmu,3))
   	allocate(seij(nmu,3))
   	allocate(kij(nmu,3),kijaux(nmu,3))
   	allocate(sigsij(nmu,3))
   	
   	!allocate(dfermi(6,nsteps))
   	
   	!write(306,*) "#","  ", "mu","  ","energy","  ","dfermi"
   	
   	!do i=1,nmu
   	 !       mu(i) = mu0 + (muf-mu0)*((real(i)-1.0)/(real(nmu)-1.0))
   	 !do j=1,nsteps
   	 
   	 	!dfermi(i,j) = dfermidist(mu(i),btemp,enint(j))
   	 	
   	 !	write(306,"(2F18.6,2E18.8)") mu(i),enint(j),dfermidist(mu(i),btemp,enint(j)),df1(mu(i),btemp,enint(j))
   	 	
   	 !end do
   	 
   	!end do
   	
   	!write(400,*) 'Fermi Distribution derivative calculated'
	!call flush(400) 
  	 
        !write(*,*) mu0,muf  	   	

   	!$omp parallel do default(shared) private(i)   	
   	do i=1,nmu
   	
   		mu(i) = mu0 + (muf-mu0)*((real(i)-1.0)/(real(nmu)-1.0))
   	
   		call eleccond(nsteps,enint,tdfres,mu(i),btemp,sij(i,:))
   		!call seebeck(nsteps,enint,tdfres,mu(i),btemp,sij(i,:),seij(i,:))
		call sigmas(nsteps,enint,tdfres,mu(i),btemp,sigsij(i,:))   		
   		call electermcond(nsteps,enint,tdfres,mu(i),btemp,kij(i,:))
   		

   		
   		
   		if ( mu(i) .gt. 0.0) then
   		
   			sijaux(i,1) = sij(i,1)*elft(1)
   			sijaux(i,2) = sij(i,2)*elft(2)
   			sijaux(i,3) = sij(i,3)*elft(3)
   			
   			   			
   			kijaux(i,1) = kij(i,1)*elft(1)
   			kijaux(i,2) = kij(i,2)*elft(2)
   			kijaux(i,3) = kij(i,3)*elft(3)
   			
   			!seij(i,1) = (sigsij(i,1)*elft(1))/(sijaux(i,1)+1.0E-37)
   			!seij(i,2) = (sigsij(i,2)*elft(2))/(sijaux(i,2)+1.0E-37)
   			!seij(i,3) = (sigsij(i,3)*elft(3))/(sijaux(i,3)+1.0E-37) 
   			
   			!seij(i,1) = (sigsij(i,1))/(sij(i,1))
   			!seij(i,2) = (sigsij(i,2))/(sij(i,2))
   			!seij(i,3) = (sigsij(i,3))/(sij(i,3))    			 			   						   						   			
   		
   		else
   		
   			sijaux(i,1) = sij(i,1)*hlft(1)
   			sijaux(i,2) = sij(i,2)*hlft(2)
   			sijaux(i,3) = sij(i,3)*hlft(3)
   			
 			
   			
   			kijaux(i,1) = kij(i,1)*hlft(1)
   			kijaux(i,2) = kij(i,2)*hlft(2)
   			kijaux(i,3) = kij(i,3)*hlft(3) 
   			
   			!seij(i,1) = (sigsij(i,1)*hlft(1))/(sijaux(i,1)+1.0E-37)
   			!seij(i,2) = (sigsij(i,2)*hlft(2))/(sijaux(i,2)+1.0E-37)
   			!seij(i,3) = (sigsij(i,3)*hlft(3))/(sijaux(i,3)+1.0E-37) 
   			
   	   			  			   			   		
   		
   		end if

   			seij(i,1) = (sigsij(i,1))/(sij(i,1))
   			seij(i,2) = (sigsij(i,2))/(sij(i,2))
   			seij(i,3) = (sigsij(i,3))/(sij(i,3))
   			
   			
   	 		do j=1,3
   	
   			 if ( ieee_is_nan(seij(i,j)) ) then
   		
   			  seij(i,j) = 0.0
   		
   			 else
   		
   			 continue
   		
   			 end if


   			 if (abs(seij(i,j)) .ge. huge(1.0) ) then
   		
   			  seij(i,j) = 0.0
   		
   			 else
   		
   			  continue
   		
   			 end if   		
   		
   		
   	  		end do
   			
   			   		
   		!write(403,*) mu(i)
 
   	end do
   	!$omp end parallel do   
   	
   	! $omp parallel do default(shared) private(i,j)
   	!do i=1,nmu
   	 ! do j=1,3
   	
   	!	if ( ieee_is_nan(seij(i,j)) ) then
   		
   	!		seij(i,j) = 0.0
   		
   	!	else
   		
   	!		continue
   		
   	!	end if


   	!	if (abs(seij(i,j)) .eq. (1.0/0.0) ) then
   		
   	!		seij(i,j) = 0.0
   		
   	!	else
   		
   	!		continue
   		
   	!	end if   		
   		
   		
   	 ! end do
   	!end do	
   	! $omp end parallel do
   	
   	allocate(pfij(nmu,3))
   	allocate(ztij(nmu,3)) 
   	
   	deallocate(enint,tdfres)
   	
   	auxkij = echarge/a2m
   	auxsij = 1.0/(echarge*a2m)
   	auxseij = echarge
   	auxpfij = echarge/a2m
   	
   	kijaux  = kijaux*auxkij
   	sijaux  = sijaux*auxsij
   	seij = seij*auxseij
   	!pfij = pfij*auxpfij
   	
   	!$omp parallel do default(shared) private(i,j) 
 	do i=1,nmu
 	 do j=1,3
 	 
 	 	pfij(i,j) = sijaux(i,j)*((seij(i,j))**2)
 	 	
 	 	ztij(i,j) = (pfij(i,j)*btemp)/(kijaux(i,j)+klat(j))
 	 	!ztij(i,j) = ((sij(i,j)*auxsij*((seij(i,j))**2))*btemp)/((kij(i,j)*auxkij)+klat(j))
 	 
 	 end do
 	end do  	
   	!$omp end parallel do
   	
   	


	if (root) then
		write(300,*) "#","  ", "mu","  ","xx","  ","yy","  ","zz"
		write(301,*) "#","  ", "mu","  ","xx","  ","yy","  ","zz"
		write(302,*) "#","  ", "mu","  ","xx","  ","yy","  ","zz"
		write(303,*) "#","  ", "mu","  ","xx","  ","yy","  ","zz"
	end if
	ndim_zt = 3
	if (trim(sysdim) .eq. "2D") ndim_zt = 2
	if (trim(sysdim) .eq. "1D") ndim_zt = 1

	if (root) write(304,*) "#","  ", "mu",("  ",trim(axis(j)),j=1,ndim_zt)

   	!"(7F15.8)"
   	do i=1,nmu
   	
   		if (root) then
   			write(300,"(1F18.6,3E18.8)") mu(i),sijaux(i,1),sijaux(i,2),sijaux(i,3)
   			write(301,"(1F18.6,3E18.8)") mu(i),seij(i,1),seij(i,2),seij(i,3)
   			write(302,"(1F18.6,3E18.8)") mu(i),kijaux(i,1),kijaux(i,2),kijaux(i,3)		
   			write(303,"(1F18.6,3E18.8)") mu(i),pfij(i,1),pfij(i,2),pfij(i,3)
   			write(304,"(1F18.6,3E18.8)") mu(i),ztij(i,1:ndim_zt)
   		end if
   		  		   		   	
   	end do
   	
	if (root) then
		write(400,*) 'Termoelectric properties finished'
		call flush(400)   
	end if
	
	call cpu_time(tf)
	call date_and_time(VALUES=values2)

	if (root) then
		write(400,*)
		write(400,*) 'end','   ','month',values2(2),'day',values2(3),'',values2(5),'hours',values2(6),'min',values2(7),'seg'
		write(400,*)	
	end if
	

   	deallocate(mu)
   	deallocate(sij)
   	deallocate(sijaux)
   	deallocate(seij)
   	deallocate(kij)
   	deallocate(kijaux)		
   	deallocate(pfij)
   	deallocate(ztij)
   	deallocate(sigsij)  
   	!deallocate(dfermi) 	
   	
   	close(400)
   	close(300)
   	close(301)
   	close(302)
   	close(303)
   	close(304)
   	close(305)
   	!close(306)   	
   	
   	
    		

end subroutine boltztransport
