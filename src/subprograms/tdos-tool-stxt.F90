
!gfortran tdos-tool.f90 -o tdos-tool.x -llapack95 -lopenblas -fopenmp

subroutine dostool(nthreads,outputfolder,ngrid,numdos, &
		     sme,params,orbw,exc,mag,mshift,dft,nocpf,fermishift,spintxt,lorbtxt)

	use omp_lib
	use hamiltonian_input_variables
	use mpi_kdist
	use input_variables, only: projalgo,lorbit
	use lorbit_subs

	use basis_set_subs, only: basis_t, basis_set_read, basis_w90_warning
	use input_variables, only: basisset
	implicit none

	type(basis_t) :: basis
	integer :: kfirst,klast
	logical :: root
	type(lorbit_t) :: chan
	! shortcut: LORBIT= weights of all the states of the rank in memory, use a second k loop if they do not fit
	real,allocatable,dimension(:,:) :: pres !(channel,state)
	real,allocatable,dimension(:) :: wbasis
	real(kind=8),allocatable :: accint(:)

	real,allocatable,dimension(:) :: gwcor !G0W0 correction per band
	integer :: i,j,k,erro
	real,parameter :: pi=acos(-1.)
	complex,parameter :: imag=cmplx(0.0,1.0)

	integer :: ngkpt
	!real,dimension(3) :: shift !shift no mhkpack

	complex,allocatable,dimension(:,:) :: autovetores
	real,allocatable,dimension(:) :: eigv

	real,allocatable,dimension(:,:) :: kpts

	real,allocatable,dimension(:,:) :: res
        real,allocatable,dimension(:,:,:) :: res2,res3 !<sigma> and <L>: (k,band,xyz)

	real,allocatable,dimension(:) :: orbweight

	real :: kx,ky,kz,kp


	integer  :: ndim,counter

	!variaveis para dos

	real :: tdos,wdos
	real,allocatable,dimension(:)   :: atdos,awdos

	real  :: cup,cdown
	real,allocatable,dimension(:)  :: updos,dndos,en
	
	real :: deltaen
	real :: sumdos
	real(kind=8) :: acc

	real :: spinf
	
	complex :: spinz,spinx,spiny	
	complex :: lorbx,lorby,lorbz

	!variaveis para grafico dos

	real :: at0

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
	character(len=1) :: dft
	real,dimension(3) :: ediel,mag
	integer :: nocpf
	real :: fermishift
	
	logical :: spintxt,lorbtxt
	
	integer,allocatable,dimension(:) :: nocpj
	integer :: nkc,nkv,nkgap
	real :: cbm,vbm,gap
	real,allocatable,dimension(:,:) :: ebands
	complex,allocatable,dimension(:,:) :: ovptb
	complex,allocatable,dimension(:,:) :: proj !S(k)^1/2 (Lowdin) or S(k) (Mulliken)
	logical :: lowdinproj
	
	

	!fim modificacoes versao 2.1

	!call input_read


	! INPUT : lendo os parametros do modelo de tight-binding

	!OPEN(UNIT=201, FILE= diein,STATUS='old', IOSTAT=erro)
    	!if (erro/=0) stop "Erro na abertura do arquivo de entrada ambiente dieletrico"



	!OUTPUT : criando arquivos de saida
	root = kdist_root()

	if (root) then
		OPEN(UNIT=300, FILE=trim(outputfolder)//"dos.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening dos output file"
		OPEN(UNIT=500, FILE=trim(outputfolder)//"cbm_vbm-kmesh.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening cbm-vbm kmesh output file"
		OPEN(UNIT=501, FILE=trim(outputfolder)//"gap-kmesh.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening gap kmesh output file"
	end if


	call OMP_SET_NUM_THREADS(nthreads)
	!call OPENBLAS_SET_NUM_THREADS(nthread)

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
	if (root .and. (lorbtxt .or. lorbit > 0) .and. dft .ne. "S") call basis_w90_warning(params,basis,2077)

	!ediel(2) = edielh
	
	
	if ( systype .eq. "NP" ) then

	spinf = 2.0
	if (root) write(300,*) "#energy tdos sumdos awdos"

	else

	spinf = 1.0
	if (root) write(300,*) "#energy tdos sumdos updos dndos awdos"
	
	end if
	

	allocate(orbweight(w90basis))

	OPEN(UNIT=203, FILE= orbw,STATUS='old', IOSTAT=erro)

    	if (erro/=0) then
	
	orbweight= 1.0

	else

	do i=1,w90basis
		read(203,*) orbweight(i)
	end do

	end if
	close(203)




	allocate(eigv(w90basis))
	allocate(autovetores(w90basis,w90basis))

	ngkpt = ngrid(1)*ngrid(2)*ngrid(3)
	allocate(kpts(ngkpt,3))

	allocate(ovptb(w90basis,w90basis))
	allocate(proj(w90basis,w90basis))
	lowdinproj = (projalgo .eq. "lowdin")
	
	!parametros do calculo

	!OPEN(UNIT=2077, FILE= trim(calcparms)//"dos_calc.dat",STATUS='unknown', IOSTAT=erro)
    	!if (erro/=0) stop "Erro na abertura do arquivo de saida parametros calculo"

	!call param_out(2077,nthreads,outputfolder,calcparms,ngrid,nc,nv,edos0,edosf,numdos, &
	!	     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
	!	     exc,mshift,coultype)

	!close(2077)

	!termino parametros calculo

	!shift = 0.0
	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),kpts)


	counter=0

	! res holds only the k points of this rank
	call kdist_range(ngkpt,kfirst,klast)
	ndim=(klast-kfirst+1)*w90basis
	
	allocate(res(ndim,5))
	allocate(wbasis(w90basis))
	if (lorbit > 0) then
		call lorbit_channels(lorbit,systype,basis,chan)
		allocate(pres(chan%nch,ndim))
	end if
	allocate(nocpj(ngkpt))
	allocate(ebands(w90basis,ngkpt))
	
	nocpj=0
	ebands=0.0

	if (spintxt) then

	allocate(res2(ngkpt,w90basis,3))
	res2=0.0

	end if

	if (lorbtxt) then

	allocate(res3(ngkpt,w90basis,3))
	res3=0.0

	end if

	edos0= huge(edos0)
	edosf= -huge(edosf)
	allocate(gwcor(w90basis))
	call gwcor_read(outputfolder,w90basis,gwcor,"DOS")

	!$omp parallel do default(shared) &
	!$omp& private(j,i,kx,ky,kz,eigv,autovetores,ovptb,spinx,spiny,spinz,lorbx,lorby,lorbz,cup,cdown,tdos,wdos,proj,wbasis) &
	!$omp& reduction(min:edos0) reduction(max:edosf)
	do j=kfirst,klast

		kx= kpts(j,1)
		ky= kpts(j,2)
		kz= kpts(j,3)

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
		eigv = eigv + gwcor

#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif		

#ifdef AOCL		
		call bli_thread_set_num_threads(nthreads)
#endif	

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
		
#endif	  	      
		       		    
		    

		if (minval(eigv) .lt. edos0 ) then
		
			edos0= minval(eigv)
			
		end if
		
		
		if (maxval(eigv) .gt. edosf ) then
		
			edosf= maxval(eigv)
			
		end if		


		if (dft .eq. "S") then
		 call overlap(w90basis,nvec,rvec,ovp,kx,ky,kz,ovptb)
		 proj = ovptb
		 if (lowdinproj) call overlap_sqrt(w90basis,ovptb,proj)
		else
		 continue
		end if
		
		

		do i=1,w90basis

			
			tdos = 1.0
			call spincont(w90basis,autovetores(i,:),cup,cdown,dft,systype,ovptb)
			call layercont(w90basis,dft,autovetores(i,:),orbweight,proj,lowdinproj,wdos)
			
 
			
			!counter=counter+1

			res(i+(j-kfirst)*w90basis,1) = eigv(i)
			res(i+(j-kfirst)*w90basis,2) = tdos
			res(i+(j-kfirst)*w90basis,3) = cup
			res(i+(j-kfirst)*w90basis,4) = cdown
			res(i+(j-kfirst)*w90basis,5) = wdos
			!res(counter,4) = dcont
			!res(counter,5) = pcont
			!res(counter,6) = 1.0
			ebands(i,j) = eigv(i)
			
			
			
			if (spintxt) then
			
			call spinvl(w90basis,autovetores(i,:),dft,systype,ovptb,spinx,spiny,spinz)
			
			res2(j,i,1) = real(spinx)
			res2(j,i,2) = real(spiny)
			res2(j,i,3) = real(spinz)
			
			end if

			if (lorbtxt) then

			call lorbvl(w90basis,autovetores(i,:),dft,systype,basis,ovptb,lorbx,lorby,lorbz)

			res3(j,i,1) = real(lorbx)
			res3(j,i,2) = real(lorby)
			res3(j,i,3) = real(lorbz)

			end if

			if (lorbit > 0) then
				call orbital_weights(w90basis,dft,autovetores(i,:),proj,lowdinproj,wbasis)
				call lorbit_sum(chan,wbasis,pres(:,i+(j-kfirst)*w90basis))
			end if


		end do
		



	end do
	!$omp end parallel do
	
	call kdist_sum_r(ebands,size(ebands))
	call kdist_sum_i(nocpj,size(nocpj))
	call kdist_min_r(edos0)
	call kdist_max_r(edosf)
	if (spintxt) call kdist_sum_r(res2,size(res2))
	if (lorbtxt) call kdist_sum_r(res3,size(res3))

	call gapfinder(w90basis,ngkpt,nocpj,ebands,nkc,nkv,nkgap,gap,cbm,vbm)
	
	if (root) then
		write(500,"(1X,I0)") count((/nkv,nkc/) .gt. 0)
		write(500,*) "C"	
		if (nkv .gt. 0) write(500,"(3E18.8,I7,1F18.8)") kpts(nkv,1),kpts(nkv,2),kpts(nkv,3),nocpj(nkv),vbm
		if (nkc .gt. 0) write(500,"(3E18.8,I7,1F18.8)") kpts(nkc,1),kpts(nkc,2),kpts(nkc,3),nocpj(nkc)+1,cbm

		if (min(nkc,nkv,nkgap) .eq. 0) then
		write(501,*) 'no band gap: no k point has both an occupied and an empty band (check the Fermi level, FERMI_SHIFT= and NOCPF=)'
		else
		write(501,*) "fundamental band gap (eV):",cbm-vbm
		write(501,*) "direct band gap (eV):",gap
		write(501,*)
		write(501,*)
		write(501,*)"kpoint cbm"
		write(501,"(3E18.8)")kpts(nkc,1),kpts(nkc,2),kpts(nkc,3)
		write(501,*)	
		write(501,*)"kpoint vbm"
		write(501,"(3E18.8)")kpts(nkv,1),kpts(nkv,2),kpts(nkv,3)
		write(501,*)		 
		write(501,*)"kpoint direct band gap"
		write(501,"(3E18.8)")kpts(nkgap,1),kpts(nkgap,2),kpts(nkgap,3)
		end if
	end if
	
	if (root .and. spintxt) call texture_write('spin_texture_band_','<sx> <sy> <sz>',res2)

	if (root .and. lorbtxt) call texture_write('lorb_texture_band_','<lx> <ly> <lz>',res3)

	! J= L+S in units of hbar: res2 is sigma, S= sigma/2
	if (root .and. spintxt .and. lorbtxt) then
		! NP: both spins in each band, <S>= 0 (spinvl gives <sz>= 1)
		if (systype .ne. "NP") res3 = res3+0.5*res2
		call texture_write('j_texture_band_','<lx>+<sx>/2 <ly>+<sy>/2 <lz>+<sz>/2',res3)
	end if

	if (spintxt) deallocate(res2)
	if (lorbtxt) deallocate(res3)
	deallocate(ebands)

	allocate(atdos(int(numdos)+1),updos(int(numdos)),dndos(int(numdos)),awdos(int(numdos)))
	allocate(en(int(numdos)))
	
	deltaen= dble(((edosf-edos0)))/(numdos-1.)
	
	sumdos = 0.0
	atdos = 0.0
	
	!$omp parallel do default(shared) private(i)
	do i=1,int(numdos)

		en(i) = edos0 + dble(((edosf-edos0)*(i-1))/(numdos-1.))


		call endos(rlat,ndim,ngrid(1),ngrid(2),ngrid(3),en(i),res(:,1),res(:,2),sme,atdos(i))
		call endos(rlat,ndim,ngrid(1),ngrid(2),ngrid(3),en(i),res(:,1),res(:,3),sme,updos(i))
		call endos(rlat,ndim,ngrid(1),ngrid(2),ngrid(3),en(i),res(:,1),res(:,4),sme,dndos(i))
		call endos(rlat,ndim,ngrid(1),ngrid(2),ngrid(3),en(i),res(:,1),res(:,5),sme,awdos(i))
		!call endos(a0,ndim,ngrid,ngrid,1,en,res(:,1),res(:,6),sme,tcont)

		!sumdos = sumdos+ deltaen*(at0)

		! $omp ordered
		!write(300,"(6F15.4)") en,atdos,sumdos,updos,-dndos,awdos
		!write(301,*) en,d2cont,p2cont,tcont
		! $omp end ordered

	end do
	!$omp end parallel do
	

	
	call kdist_sum_r(atdos,int(numdos))
	call kdist_sum_r(updos,int(numdos))
	call kdist_sum_r(dndos,int(numdos))
	call kdist_sum_r(awdos,int(numdos))

	atdos = spinf*atdos
	awdos = spinf*awdos
	
	! integrated DOS up to en(i): each Gaussian integrates to an error function, so the value does not
	! depend on the energy grid and nothing below the first grid point is lost
	allocate(accint(int(numdos)))
	do i=1,int(numdos)
		acc = 0.0d0
		!$omp parallel do default(shared) private(j) reduction(+:acc)
		do j=1,ndim
			acc = acc + dble(res(j,2))*0.5d0*(1.0d0+erf((dble(en(i))-dble(res(j,1)))/(sqrt(2.0d0)*dble(sme))))
		end do
		!$omp end parallel do
		accint(i) = acc
	end do
	call kdist_sum_d(accint,int(numdos))

	do i=1,int(numdos)

		sumdos = real(dble(spinf)*accint(i)/(dble(ngrid(1))*dble(ngrid(2))*dble(ngrid(3))))
	
		if ( systype .eq. "NP" ) then
	
		if (root) write(300,"(4F15.4)") en(i),atdos(i),sumdos,awdos(i)
		
		else
		
		if (root) write(300,"(6F15.4)") en(i),atdos(i),sumdos,updos(i),-dndos(i),awdos(i)	

		end if
		
	
	end do

	if (lorbit > 0) call pdos_write()

	deallocate(rvec,hopmatrices,ihopmatrices,ffactor)
	deallocate(ovp,ovptb)

	deallocate(eigv)
	deallocate(autovetores)
	deallocate(kpts)
	deallocate(res)
	deallocate(orbweight)
	deallocate(atdos,updos,dndos,awdos)
	deallocate(nocpj)


	close(200)

	close(300)
	!close(301)
	close(500)
	close(501)





contains

	! one file per band: k point, energy and the three components
	subroutine texture_write(filename,labels,txt)

	character(len=*),intent(in) :: filename,labels
	real,dimension(:,:,:),intent(in) :: txt
	character(len=10) :: band
	integer :: ib,ik,unitout,ierr

	do ib=1,w90basis

		write(band,"(I0)") ib
		open(newunit=unitout,file=trim(outputfolder)//filename//trim(band)//'.dat',status='unknown',iostat=ierr)
		if (ierr /= 0) stop "Error opening texture band bz output file"

		write(unitout,*) "#kx ky kz energy "//labels
		do ik=1,ngkpt
			write(unitout,"(7F18.4)") kpts(ik,:),ebands(ib,ik),txt(ik,ib,:)
		end do

		close(unitout)

	end do

	end subroutine texture_write

	! LORBIT=: one file per species or atom, on the energy grid of dos.dat; spin down is negative as there
	subroutine pdos_write()

	real(kind=8),allocatable,dimension(:,:) :: pdos
	real,external :: gaussian
	integer :: ie,is,ig,unitout

	allocate(pdos(chan%nch,int(numdos)))
	pdos = 0.0d0

	! each Gaussian is calculated once for all the channels, and neglected beyond 6 sigma (1e-8 of its maximum)
	!$omp parallel do default(shared) private(ie,is)
	do ie=1,int(numdos)
		do is=1,ndim
			if (abs(en(ie)-res(is,1)) > 6.0*sme) cycle
			pdos(:,ie) = pdos(:,ie)+gaussian(en(ie)-res(is,1),sme)*pres(:,is)
		end do
	end do
	!$omp end parallel do
	call kdist_sum_d(pdos,size(pdos))
	pdos = pdos*spinf/(dble(ngrid(1))*dble(ngrid(2))*dble(ngrid(3)))

	if (.not. root) return

	do is=1,chan%nch
		if (chan%down(is)) pdos(is,:) = -pdos(is,:)
	end do

	do ig=1,chan%ngroups
		call lorbit_open(chan,ig,trim(outputfolder)//'pdos_','energy',unitout)
		do ie=1,int(numdos)
			write(unitout,"(F15.4,*(F15.6))") en(ie),pdos(chan%gfirst(ig):chan%gfirst(ig+1)-1,ie)
		end do
		close(unitout)
	end do

	end subroutine pdos_write

end subroutine dostool
