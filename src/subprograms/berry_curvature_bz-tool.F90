
!gfortran berry_curvature_kpath-tool.f90 -o berry_ct-tool.x -llapack95 -lopenblas -fopenmp

subroutine berrycurvbz(nthreads,dft,outputfolder,params,sme,ngrid,mshift,nocpf,fermishift,meshgen,exc,mag,bsecenterfile)

	use omp_lib
	use mpi_kdist
	use bz2d_mod
	use hamiltonian_input_variables
	use berry_position

	use basis_set_subs, only: basis_t, basis_set_read
	use input_variables, only: basisset, rk
	implicit none

	type(basis_t) :: basis
	integer :: kfirst,klast
	logical :: root

	integer :: i,j,erro
	real,parameter :: pi=acos(-1.)


	real,allocatable,dimension(:) :: eigv

	complex,allocatable,dimension(:,:) :: autovetores

	real,allocatable,dimension(:,:) :: kpts

	real :: kx,ky,kz

	real,allocatable,dimension(:,:) :: eigvf

	complex,allocatable,dimension(:,:,:) :: vector,occ

	complex ::bxy,bxz,byz
	real,parameter :: gammas= 1.0E-37
	real :: noscs

	!real,allocatable,dimension(:,:) :: output

	!real,dimension(3) :: shift !shift no mhkpack

	!variaveis kpoints

	integer,allocatable,dimension(:) :: nocpk 
	
	real,allocatable,dimension(:,:) :: output

	!modificacoes versao 2.1

	integer :: nthreads
	integer,dimension(3) :: ngrid
	!integer :: ncrpa,nvrpa
	!integer :: ncbz,nvbz
	real :: sme,exc
	real,dimension(3) :: mshift
	character(len=70) :: params   !parametros TB
	!character(len=70) :: diein    !ambiente dieletrico
	character(len=70) :: outputfolder    !pasta saida
	character(len=70) :: meshgen	
	real,dimension(3,3) :: blat
	integer,dimension(3) :: chgrid
	real,dimension(3) :: mag
	character(len=1) :: dft
	character(len=70) :: bsecenterfile
	integer :: npos
	real,allocatable :: tau(:,:),prv(:,:)
	complex,allocatable :: pos(:,:,:,:)
	
	
	integer :: nocpf,ngkpt
	real :: fermishift

	!fim modificacoes versao 2.1

	!call input_read


	!OPEN(UNIT=202, FILE= kpaths,STATUS='old', IOSTAT=erro)
    	!if (erro/=0) stop "Erro na abertura do arquivo de entrada kpath"

	!OUTPUT : criando arquivos de saida
	root = kdist_root()

	if (root) then
		OPEN(UNIT=300, FILE=trim(outputfolder)//"berry_curv_bz.dat",STATUS='unknown', IOSTAT=erro)
		if (erro/=0) stop "Error opening berry_curv_bz output file"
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



 
	allocate(autovetores(w90basis,w90basis),eigv(w90basis))
	
	
	select case (meshgen)
	
	case ("2DBZ")

	! the first Brillouin zone of the 2D lattice, with the points of its border repeated; the density is RK=
	call rec_lattice(rlat,blat)
	call count_kpts_2dbz(blat,rk,ngkpt)

	allocate(kpts(ngkpt,3))

	call gen_kpts_2dbz(blat,rk,ngkpt,kpts)

	case default

	ngkpt = ngrid(1)*ngrid(2)*ngrid(3)
	
	allocate(kpts(ngkpt,3))

	call monhkhorst_pack(ngrid(1),ngrid(2),ngrid(3),mshift,rlat(1,:),rlat(2,:),rlat(3,:),kpts)
	
	end select






	call bands_on_mesh()

	!termino definicao kpath

	allocate(output(ngkpt,6))
	
	output= 0.0	

	!$omp parallel do default(shared) private(j,bxy,bxz,byz)    
	do j=kfirst,klast




		call berryct2(dft,systype,exc,mag,efermi+fermishift,nocpk(j),kpts(j,1),kpts(j,2),kpts(j,3),ffactor,&
		  	w90basis,nvec,rlat,rvec,hopmatrices,ihopmatrices,ovp,tau,npos,prv,pos,&
		  	eigvf(j,:),vector(j,:,:),bxy,bxz,byz)
		  	
		! $omp ordered
			 !write(300,*) kpts(j,1),kpts(j,2),aimag(berry)
		! $omp end ordered
			output(j,1) = kpts(j,1)
			output(j,2) = kpts(j,2)
			output(j,3) = kpts(j,3)
			!output(j,4) = aimag(bxx)
			output(j,4) = aimag(bxy)
			output(j,5) = aimag(bxz)
			!output(j,7) = aimag(byy)
			output(j,6) = aimag(byz)
			!output(j,9) = aimag(bzz)
			
			!write(300,"(6F15.4)") kpts(j,1),kpts(j,2),kpts(j,3),aimag(byz),aimag(bxz),aimag(bxy)
			!call flush(300)

	end do
	!$omp end parallel do


	call kdist_sum_r(output,size(output))

	if (root) write(300,*) "#kx ky kz yz xz xy"

	do j=1,ngkpt
		if (root) write(300,"(6F15.4)") output(j,1),output(j,2),output(j,3),output(j,6),output(j,5),output(j,4)
		!write(300,*) output(j,1),output(j,2),output(j,3),output(j,8),output(j,6),output(j,5)
	
	end do



	! the Chern number needs each k point once: the map of 2DBZ repeats those of the border, so it takes the Monkhorst-Pack
	! mesh of the same RK=, without shift
	chgrid = ngrid
	if (meshgen .eq. "2DBZ") then
		call rkmesh2D(rk,rlat,chgrid)
		ngkpt = product(chgrid)
		deallocate(kpts,nocpk,eigvf,vector)
		allocate(kpts(ngkpt,3))
		call monhkhorst_pack(chgrid(1),chgrid(2),chgrid(3),(/0.0,0.0,0.0/),rlat(1,:),rlat(2,:),rlat(3,:),kpts)
		call bands_on_mesh()
	end if
	call kdist_sum_i(nocpk,ngkpt)
	if (minval(nocpk) .eq. maxval(nocpk) .and. nocpk(1) .gt. 0) then
		allocate(occ(w90basis,nocpk(1),ngkpt))
		occ = 0.0
		do i=kfirst,klast
			occ(:,:,i) = transpose(vector(i,1:nocpk(1),:))
		end do
		do i=1,ngkpt
			call kdist_sum_c(occ(1,1,i),size(occ,1)*size(occ,2))
		end do
		call berry_chern(trim(outputfolder)//"chern_number.dat",dft,chgrid,ngkpt,nocpk(1),w90basis,nvec,rvec,ovp,kpts,occ)
		deallocate(occ)
	else if (root) then
		write(*,*) 'Chern number not computed: the number of occupied bands is zero or changes with k.'
	end if

	deallocate(rvec,hopmatrices,ihopmatrices,eigv)
	deallocate(ovp)
	deallocate(ffactor)
	deallocate(kpts)
	deallocate(autovetores)
	deallocate(eigvf,vector)
	deallocate(output)


	close(200)
	close(201)
	!close(202)

	close(300)

contains

	! energies, states and number of occupied bands of the k points kpts of this rank
	subroutine bands_on_mesh()
	integer :: i,k,m

	call kdist_range(ngkpt,kfirst,klast)
	allocate(eigvf(kfirst:klast,w90basis),vector(kfirst:klast,w90basis,w90basis))

	! The Berry curvature is a property of the eigenvectors: berryct2 divides the
	! velocity matrix elements <n|dH/dk|i> of the tight-binding Hamiltonian by the
	! squared energy differences, and a scissor (scs, line 2 of the tight-binding
	! file) shifts the conduction bands but not the eigenvectors. With the shifted
	! energies each term of the sum would shrink by ((Ei-En)/(Ei-En+scs))**2, so
	! the bands are computed here without it.
	noscs = 0.0

	allocate(nocpk(ngkpt))
	nocpk = 0

	!$omp parallel do default(shared) private(i,k,autovetores,eigv)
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

		call eigsys(nthreads,dft,systype,noscs,exc,nocpk(i),ffactor,kpts(i,1),kpts(i,2),kpts(i,3),w90basis,nvec,&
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

	end subroutine bands_on_mesh

end subroutine berrycurvbz
