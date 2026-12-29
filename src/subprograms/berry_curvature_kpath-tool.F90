
!gfortran berry_curvature_kpath-tool.f90 -o berry_ct-tool.x -llapack95 -lopenblas -fopenmp

subroutine berrycurv(nthreads,dft,outputfolder,params,kpaths,sme,nocpf,fermishift,exc,mag,bsecenterfile)

	use omp_lib
	use mpi_kdist
	use hamiltonian_input_variables
	use berry_position

	use basis_set_subs, only: basis_t, basis_set_read
	use input_variables, only: basisset
	implicit none

	type(basis_t) :: basis
	integer :: kfirst,klast
	logical :: root

	integer :: i,j,k,erro,j2,m
	real,parameter :: pi=acos(-1.)


	complex,allocatable,dimension(:,:) :: htb
	real,allocatable,dimension(:) :: eigv

	complex,allocatable,dimension(:,:) :: autovetores

	real,allocatable,dimension(:,:) :: kpts

	real :: kx,ky,kz
	real,allocatable,dimension(:,:) :: output

	real,allocatable,dimension(:,:) :: eigvf

	complex,allocatable,dimension(:,:,:) :: vector

	complex :: bxy,bxz,byz
	real,parameter :: gammas= 1.0E-37
	real :: noscs

	integer,allocatable,dimension(:) :: nocpk 

	!variaveis kpoints

	integer :: nks,nocp1
	integer :: nkpts
	real,allocatable,dimension(:,:) :: ks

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
	character(len=70) :: bsecenterfile
	integer :: npos
	real,allocatable :: tau(:,:),prv(:,:)
	complex,allocatable :: pos(:,:,:,:)
	
	integer :: nocpf
	real :: fermishift

	!fim modificacoes versao 2.1

	!call input_read


	OPEN(UNIT=202, FILE= kpaths,STATUS='old', IOSTAT=erro)
    	if (erro/=0) stop "Error opening kpath input file"

	!OUTPUT : criando arquivos de saida
	root = kdist_root()

	if (root) then
		OPEN(UNIT=300, FILE=trim(outputfolder)//"berry_curv_kpath.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening berry_curv_kpath output file"
	end if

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

	call berry_position_table(dft,bsecenterfile,basis,w90basis,nvec,rvec,rlat,ovp,tau,npos,prv,pos)

	!ediel(2) = edielh


	read(202,*) nks
	read(202,*) nkpts

	allocate(ks(nks,3))

	do i=1,nks

		read(202,*) ks(i,1),ks(i,2),ks(i,3)
	
	end do



	!termino leitura parametros

	!parametros do calculo


	!termino parametros calculo 

	allocate(autovetores(w90basis,w90basis),eigv(w90basis))
	
	!allocate(kpts(nkpts*(nks-1),4))
	!allocate(nocpk(nkpts*(nks-1)))
	
	! The Berry curvature is a property of the eigenvectors: berryct2 divides the
	! velocity matrix elements <n|dH/dk|i> of the tight-binding Hamiltonian by the
	! squared energy differences, and a scissor (scs, line 2 of the tight-binding
	! file) shifts the conduction bands but not the eigenvectors. With the shifted
	! energies each term of the sum would shrink by ((Ei-En)/(Ei-En+scs))**2, so
	! the bands are computed here without it.
	noscs = 0.0

	allocate(kpts((nks/2)*nkpts,4))
	allocate(nocpk((nks/2)*nkpts))

	!definindo kpath


	call kpath(outputfolder,rlat(1,:),rlat(2,:),rlat(3,:),nks,ks,nkpts,kpts)

	call kdist_range((nks/2)*nkpts,kfirst,klast)
	allocate(eigvf(kfirst:klast,w90basis),vector(kfirst:klast,w90basis,w90basis))
	allocate(output((nks/2)*nkpts,3))
	output=0.0


	!$omp parallel do default(shared) private(i,k,eigv,autovetores)
	!do i=1,nkpts*(nks-1)
	do i=kfirst,klast

#ifdef MKL
		call MKL_SET_NUM_THREADS(1)
#endif		

#ifdef AOCL		
		call bli_thread_set_num_threads(1)
#endif

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(1)
		
#endif
	
		call eigsys(nthreads,dft,systype,noscs,exc,nocpk(i),ffactor,kpts(i,2),kpts(i,3),kpts(i,4),w90basis,nvec,&
		           rlat,rvec,hopmatrices,ihopmatrices,ovp,efermi,eigv,autovetores,nocpf,fermishift,mag)
#ifdef MKL
		call MKL_SET_NUM_THREADS(nthreads)
#endif		

#ifdef AOCL		
		call bli_thread_set_num_threads(nthreads)
#endif

#ifdef OPENBLAS
		call OPENBLAS_SET_NUM_THREADS(nthreads)
		
#endif	
		
			do k=1,w90basis


				eigvf(i,k)=eigv(k)

				do m=1,w90basis

				vector(i,k,m)=autovetores(k,m)

				end do

				
			end do

			

	end do
	!$omp end parallel do
	!termino definicao kpath
	
	!do j=1,nkpts*(nks-1)
	do j=kfirst,klast

		kx= kpts(j,2)
		ky= kpts(j,3)
		kz= kpts(j,4)


		call berryct2(dft,systype,exc,mag,efermi+fermishift,nocpk(j),kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,&
		  	hopmatrices,ihopmatrices,ovp,tau,npos,prv,pos,eigvf(j,:),vector(j,:,:),bxy,bxz,byz)

		
		output(j,1) = aimag(byz)
		output(j,2) = aimag(bxz)
		output(j,3) = aimag(bxy)
		


	end do

	call kdist_sum_r(output,size(output))

	if (root) write(300,*) "kp yz xz xy"
	do j=1,(nks/2)*nkpts
		if (root) write(300,"(4F15.4)") kpts(j,1),output(j,1),output(j,2),output(j,3)
	end do
	




	deallocate(rvec,hopmatrices,ihopmatrices,eigv)
	deallocate(ovp)
	deallocate(ffactor)
	deallocate(kpts)
	deallocate(autovetores)
	deallocate(eigvf,vector)
	deallocate(nocpk)



	close(200)
	close(202)
	close(300)


end subroutine berrycurv
