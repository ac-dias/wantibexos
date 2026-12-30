module prec

	implicit none
	integer,parameter :: qprec= 8
	integer,parameter :: cqprec=4

end module prec

module hamiltonian_input_variables

	implicit none
	
	integer :: w90basis,ntype,nocp
	real :: efermi,scs
	!real:: edielh
	integer :: nvec
	real,dimension(3,3) :: rlat

	integer,allocatable,dimension(:,:) :: rveci
	real,allocatable,dimension(:,:) :: rvec
	real,allocatable,dimension(:,:,:) :: hopmatrices,ihopmatrices
	real,allocatable,dimension(:,:,:) :: ovp
	integer,allocatable,dimension(:) :: ffactor

	character(len=4) :: systype

	! layout of PARAMS_FILE for DFT= "S": "binary" (default; siesta2wtb.py, utils/wtb_tbfile.py) or "text". Without the
	! keyword a file that is not binary is read as text; with it the layout must be the one that was asked for
	character(len=6) :: paramsformat = 'binary'
	logical :: paramsformatset = .false.

	!real :: lc
	
	!variables for spin polarized hamiltonian w90
	real,allocatable,dimension(:,:,:) :: hopmatricesu,ihopmatricesu
	real,allocatable,dimension(:,:,:) :: hopmatricesd,ihopmatricesd
	integer,allocatable,dimension(:) :: ffactoru,ffactord
	integer,allocatable,dimension(:,:) :: rvecu,rvecd
	integer :: w90basisu,w90basisd
	integer :: nvecu,nvecd	
					

	

end module hamiltonian_input_variables

subroutine hamiltonian_nort_input_read(unidade,inputfile)

	use hamiltonian_input_variables
	implicit none
	integer :: i,j,k
	integer :: unidade,erro
	integer :: flagaux
	character(len=70) :: inputfile
	character(len=1) :: cflag

	! PARAMS_FORMAT= "binary" (default): the file of siesta2wtb.py in its binary layout, utils/wtb_tbfile.py
	call params_format_check(inputfile)
	if (trim(paramsformat) .eq. 'binary') then
		call hamiltonian_nort_binary_read(unidade,inputfile)
		return
	end if

	OPEN(UNIT=unidade, FILE= inputfile,STATUS='old', IOSTAT=erro)
    	if (erro/=0) stop "Error opening non-ortogonal hr input file"
    	
    	read(unidade,*) systype
	read(unidade,*) scs
	read(unidade,*) efermi 
	
	read(unidade,*) rlat(1,1),rlat(1,2),rlat(1,3)
	read(unidade,*) rlat(2,1),rlat(2,2),rlat(2,3)
	read(unidade,*) rlat(3,1),rlat(3,2),rlat(3,3)	
	
	read(unidade,*) w90basis
	read(unidade,*) nvec	
	
	read(unidade,*) cflag,cflag,cflag,cflag,cflag,cflag,cflag,cflag,cflag,cflag,cflag
	
	allocate(ffactor(nvec))	
	
	allocate(rvec(nvec,3),hopmatrices(nvec,w90basis,w90basis),ihopmatrices(nvec,w90basis,w90basis))
	allocate(ovp(nvec,w90basis,w90basis))
	
	do i=1,nvec

		do j=1,w90basis

			do k=1,w90basis

			read(unidade,*) rvec(i,1),rvec(i,2),rvec(i,3),flagaux,flagaux,hopmatrices(i,k,j),ihopmatrices(i,k,j),ovp(i,k,j)
			
			end do
		end do

	end do	
	
	ffactor = 1  	
    	
	! the unit is free for the next tool: reopening it would keep the position at the end
	close(unidade)

end subroutine hamiltonian_nort_input_read

subroutine params_format_check(inputfile)

	! PARAMS_FILE of DFT= "S" has the layout of PARAMS_FORMAT: say so, instead of failing inside a read statement
	use hamiltonian_input_variables, only: paramsformat,paramsformatset
	implicit none
	character(len=70) :: inputfile
	character(len=8) :: magic
	integer :: iun,erro,ios
	logical :: isbin

	if (trim(paramsformat) .ne. 'binary' .and. trim(paramsformat) .ne. 'text') then
		write(*,*) 'PARAMS_FORMAT= ',trim(paramsformat),': it must be "binary" (default) or "text"'
		error stop 'PARAMS_FORMAT'
	end if
	open(newunit=iun, file=trim(inputfile), access='stream', form='unformatted', status='old', action='read', iostat=erro)
	if (erro/=0) error stop "Error opening non-ortogonal hr input file"
	magic = ''
	read(iun,iostat=ios) magic
	close(iun)
	isbin = (ios == 0 .and. magic == 'WTBTB001')
	if (isbin .and. trim(paramsformat) .eq. 'text') then
		write(*,*) trim(inputfile),' is a binary tight-binding file (WTBTB001):'
		write(*,*) 'set PARAMS_FORMAT= "binary" (the default)'
		error stop 'PARAMS_FORMAT'
	else if (.not. isbin .and. trim(paramsformat) .eq. 'binary') then
		if (paramsformatset) then
			write(*,*) 'PARAMS_FORMAT= "binary", but ',trim(inputfile),' is not a binary tight-binding file.'
			write(*,*) 'A text file needs PARAMS_FORMAT= "text"; python3 utils/wtb_tbfile.py convert file.dat file.bin'
			write(*,*) 'makes the binary one.'
			error stop 'PARAMS_FORMAT'
		else
			! the default is the binary layout, but the text file of earlier versions is still read, as text
			paramsformat = 'text'
			write(*,*) trim(inputfile),' is not a binary tight-binding file: read as text.'
			write(*,*) 'PARAMS_FORMAT= "text" says so; utils/wtb_tbfile.py convert makes the (much smaller) binary file.'
		end if
	end if

end subroutine params_format_check

subroutine hamiltonian_nort_binary_read(unidade,inputfile)

	! binary layout of utils/wtb_tbfile.py: header, the translations of the lattice vectors, then for each of them the
	! elements that are not zero (row, column, Re H, Im H, S); the arrays are those of the text reader
	use hamiltonian_input_variables
	implicit none
	integer,parameter :: i8 = selected_int_kind(18)
	integer :: unidade,erro,version,i,p
	character(len=70) :: inputfile
	character(len=8) :: magic
	real,dimension(3,3) :: rtmp
	integer(i8) :: nnz
	integer,allocatable,dimension(:) :: rows,cols
	real,allocatable,dimension(:) :: re,im,sv

	OPEN(UNIT=unidade, FILE= trim(inputfile), ACCESS='stream', FORM='unformatted', STATUS='old', ACTION='read', IOSTAT=erro)
	if (erro/=0) error stop "Error opening non-ortogonal hr input file"

	read(unidade,iostat=erro) magic,version,w90basis,nvec,scs,efermi,systype,rtmp
	if (erro/=0 .or. magic /= 'WTBTB001') error stop "Error reading the header of the binary tight-binding file"
	if (version /= 1) then
		write(*,*) 'binary tight-binding file of version ',version,': this wtb.x reads version 1'
		error stop 'PARAMS_FORMAT'
	end if
	rlat = transpose(rtmp)

	allocate(ffactor(nvec))
	allocate(rvec(nvec,3),hopmatrices(nvec,w90basis,w90basis),ihopmatrices(nvec,w90basis,w90basis))
	allocate(ovp(nvec,w90basis,w90basis))

	read(unidade,iostat=erro) rvec
	if (erro/=0) error stop "Error reading the lattice vectors of the binary tight-binding file"

	hopmatrices = 0.0
	ihopmatrices = 0.0
	ovp = 0.0

	do i=1,nvec

		read(unidade,iostat=erro) nnz
		if (erro/=0) error stop "Error reading the binary tight-binding file"
		allocate(rows(nnz),cols(nnz),re(nnz),im(nnz),sv(nnz))
		read(unidade,iostat=erro) rows
		if (erro==0) read(unidade,iostat=erro) cols
		if (erro==0) read(unidade,iostat=erro) re
		if (erro==0) read(unidade,iostat=erro) im
		if (erro==0) read(unidade,iostat=erro) sv
		if (erro/=0) error stop "Error reading the binary tight-binding file (it ends inside a lattice vector)"
		do p=1,nnz
			hopmatrices(i,rows(p),cols(p)) = re(p)
			ihopmatrices(i,rows(p),cols(p)) = im(p)
			ovp(i,rows(p),cols(p)) = sv(p)
		end do
		deallocate(rows,cols,re,im,sv)

	end do

	close(unidade)
	ffactor = 1

end subroutine hamiltonian_nort_binary_read

subroutine params_header_read(inputfile,stype,scissor,fermi,rl,nb)

	! the header of PARAMS_FILE that the main program needs (calculation type, scissor, Fermi level, lattice vectors as
	! the rows of rl, number of basis functions nb) in either layout; the text layout is also that of DFT= "W", which has no binary layout
	use hamiltonian_input_variables, only: paramsformat
	implicit none
	character(len=70) :: inputfile
	character(len=4) :: stype
	real :: scissor,fermi
	real,dimension(3,3) :: rl
	integer,parameter :: unit_hdr = 2055
	integer,intent(out) :: nb
	integer :: erro,version,nv
	character(len=8) :: magic
	real,dimension(3,3) :: rtmp

	call params_format_check(inputfile)
	if (trim(paramsformat) .eq. 'binary') then
		OPEN(UNIT=unit_hdr, FILE= trim(inputfile), ACCESS='stream', FORM='unformatted', STATUS='old', ACTION='read', IOSTAT=erro)
		if (erro/=0) error stop "Error opening hamiltonian input file (main)"
		read(unit_hdr,iostat=erro) magic,version,nb,nv,scissor,fermi,stype,rtmp
		if (erro/=0) error stop "Error reading the header of the binary tight-binding file"
		rl = transpose(rtmp)
	else
		OPEN(UNIT=unit_hdr, FILE= inputfile,STATUS='old', IOSTAT=erro)
		if (erro/=0) stop "Error opening hamiltonian input file (main)"
		read(unit_hdr,*) stype
		read(unit_hdr,*) scissor
		read(unit_hdr,*) fermi
		read(unit_hdr,*) rl(1,1),rl(1,2),rl(1,3)
		read(unit_hdr,*) rl(2,1),rl(2,2),rl(2,3)
		read(unit_hdr,*) rl(3,1),rl(3,2),rl(3,3)
		read(unit_hdr,*) nb
	end if
	close(unit_hdr)

end subroutine params_header_read

subroutine hamiltonian_input_read(unidade,inputfile)
	
	use hamiltonian_input_variables
	implicit none
	integer :: i,j,k
	integer :: unidade,erro
	integer :: flagaux
	character(len=70) :: inputfile,charflag

	OPEN(UNIT=unidade, FILE= inputfile,STATUS='old', IOSTAT=erro)
    	if (erro/=0) stop "Error opening wannier90 hr input file"
	
	read(unidade,*) systype
	!read(unidade,*) edielh
	read(unidade,*) scs
	read(unidade,*) efermi


	read(unidade,*) rlat(1,1),rlat(1,2),rlat(1,3)
	read(unidade,*) rlat(2,1),rlat(2,2),rlat(2,3)
	read(unidade,*) rlat(3,1),rlat(3,2),rlat(3,3)
	
	select case (systype)
	
	case("SP")
	
	!lendo parte spin up
	
	read(unidade,*) charflag

	read(unidade,*) w90basisu
	read(unidade,*) nvecu

	allocate(ffactoru(nvecu))

	read(unidade,*)(ffactoru(i), i=1, nvecu)


	allocate(rvecu(nvecu,3),hopmatricesu(nvecu,w90basisu,w90basisu),ihopmatricesu(nvecu,w90basisu,w90basisu))
	

	do i=1,nvecu

		do j=1,w90basisu

			do k=1,w90basisu

			read(unidade,*) rvecu(i,1),rvecu(i,2),rvecu(i,3),flagaux,flagaux,hopmatricesu(i,k,j),ihopmatricesu(i,k,j)
			
			end do
		end do

	end do	
	
	!lendo parte spin down	
	
	read(unidade,*) charflag

	read(unidade,*) w90basisd
	read(unidade,*) nvecd

	allocate(ffactord(nvecd))

	read(unidade,*)(ffactord(i), i=1, nvecd)



	allocate(rvecd(nvecd,3),hopmatricesd(nvecd,w90basisd,w90basisd),ihopmatricesd(nvecd,w90basisd,w90basisd))
	

	do i=1,nvecd

		do j=1,w90basisd

			do k=1,w90basisd

			read(unidade,*) rvecd(i,1),rvecd(i,2),rvecd(i,3),flagaux,flagaux,hopmatricesd(i,k,j),ihopmatricesd(i,k,j)
			
			end do
		end do

	end do	
	
	!juntando as partes up e down
	
	w90basis = w90basisd+w90basisu
	nvec = nvecd+nvecu
	
	allocate(ffactor(nvec))	
	allocate(rveci(nvec,3))
	allocate(rvec(nvec,3),hopmatrices(nvec,w90basis,w90basis),ihopmatrices(nvec,w90basis,w90basis))	
	
	ffactor(1:nvecu) = ffactoru
	ffactor(nvecu+1:nvec) = ffactord
	
	rveci(1:nvecu,:) = rvecu
	rveci(nvecu+1:nvec,:) = rvecd	
	
	hopmatrices = 0.0
	ihopmatrices = 0.0 
	
	hopmatrices(1:nvecu,1:w90basisu,1:w90basisu) = hopmatricesu
	ihopmatrices(1:nvecu,1:w90basisu,1:w90basisu) = ihopmatricesu
	
	hopmatrices(nvecu+1:nvec,w90basisu+1:w90basis,w90basisu+1:w90basis) = hopmatricesd	
	ihopmatrices(nvecu+1:nvec,w90basisu+1:w90basis,w90basisu+1:w90basis) = ihopmatricesd				
	
	deallocate(ffactord)
	deallocate(rvecd,hopmatricesd,ihopmatricesd)	
	deallocate(ffactoru)
	deallocate(rvecu,hopmatricesu,ihopmatricesu)		
	
	case default


	read(unidade,*) charflag

	read(unidade,*) w90basis
	read(unidade,*) nvec

	allocate(ffactor(nvec))

	read(unidade,*)(ffactor(i), i=1, nvec)


	allocate(rveci(nvec,3))
	allocate(rvec(nvec,3),hopmatrices(nvec,w90basis,w90basis),ihopmatrices(nvec,w90basis,w90basis))
	

	do i=1,nvec

		do j=1,w90basis

			do k=1,w90basis

			read(unidade,*) rveci(i,1),rveci(i,2),rveci(i,3),flagaux,flagaux,hopmatrices(i,k,j),ihopmatrices(i,k,j)
			
			end do
		end do

	end do	

	end select
	
	
	do i=1,nvec
	
		rvec(i,1) = rveci(i,1)*rlat(1,1)+rveci(i,2)*rlat(2,1)+rveci(i,3)*rlat(3,1)
		rvec(i,2) = rveci(i,1)*rlat(1,2)+rveci(i,2)*rlat(2,2)+rveci(i,3)*rlat(3,2)
		rvec(i,3) = rveci(i,1)*rlat(1,3)+rveci(i,2)*rlat(2,3)+rveci(i,3)*rlat(3,3)
	
	end do
	
	deallocate(rveci)

	! the unit is free for the next tool: reopening it would keep the position at the end
	close(unidade)

end subroutine hamiltonian_input_read


module input_variables

	implicit none 

	integer :: nthreads
	integer,dimension(3) :: ngrid
	integer :: nc,nv
	!integer :: ncrpa,nvrpa
	!integer :: ncbz,nvbz
	real :: rk
	real :: numdos
	real :: ebse0,ebsef,numbse
	real :: sme,cshift,smeboltz
	real,dimension(3) :: mshift, ediel
	real :: ktol
	character(len=70) :: params   !parametros TB
	character(len=70) :: orbw     !peso orbitais lcount
	character(len=70) :: kpaths    !kpath
	character(len=70) :: kpathsbse    !kpath
	!character(len=70) :: diein    !ambiente dieletrico
	character(len=70) :: outputfolder    !pasta saida
	character(len=70) :: calcparms
	character(len=70) :: meshtype
        character(len=70) :: meshgen
	character(len=10) :: coultype
	character(len=5) :: sysdim
	character(len=1) :: dft
	character(len=2) :: ta
	character(len=6) :: ses
	character(len=70) :: emfile
	character(len=70) :: bsehamfile
	character(len=70) :: bsekpathcheckpointfile
	character(len=70) :: bsecenterfile
	character(len=70) :: basisset     !basis set of the model (basis_set_subs)
	logical :: bsecentgrad
	logical :: bsermatkey
	logical :: bseff,bseffexch
	character(len=70) :: bsefffile
	real :: bseffecut
	character(len=160) :: bse_eph_file
	real :: bse_eph_eta
	real :: bse_eph_temp


	logical :: bandscalc,doscalc
	logical :: bse,bsepol,bsekpath
	logical :: spdiel,spdielpol,sppolbz
	logical :: spec
	logical :: berryk,berrybz,z2calc
	logical :: pponly
	logical :: bsewf,bse_wf_export
	logical :: bsehamwrite,bsehamread
	logical :: bsekpathcheckpoint
	logical :: tmcoef
	logical :: dtfull,cpol
	!logical :: bset,bsetbnd
	logical :: renorm
	logical :: emt
	logical :: spintxt,lorbtxt
	logical :: boltz
	
	
	integer :: excwf0,excwff

	real :: ez,w,lc,r0
	real :: tpv_kappa,tpv_qtf,tpv_hwp,tpv_thickness,tpv_alpha
	logical :: tpv_cellavg
	integer :: tpv_layers = 1
	real :: tpv_layersep = -1.0
	integer :: bse_qfold = 1
	integer :: bse_nstates = 0
	character(len=16) :: bse_sym = 'NONE'
	character(len=1024) :: bse_sym_group = 'AUTO'
	character(len=1024) :: bse_sym_irreps = 'ALL'
	character(len=16) :: bse_sym_check = 'F'
	real(kind=8) :: bse_sym_tol = 1.0d-3
	real(kind=8) :: bse_sym_htol = 5.0d-3
	logical :: bse_sym_strict = .false.
	logical :: bse_sym_average = .false.
	logical :: bse_real = .false.
	real :: st,phavg,temp
	
	real :: ctemp,tmax,eg,egd
	real :: egs,ebgs
	real :: dk
	
	integer :: nocpf
	real :: fermishift
	character(len=12) :: bsealgo
	character(len=12) :: bsekpathmpi
	
	real :: exc
	real,dimension(3) :: mag
	
	integer :: power
	logical :: lowdin
	
	integer :: nmu
	integer :: nsteps
	real :: mu0,muf
	real :: btemp
	real,dimension(3) :: elft,hlft,klat
	
	real :: ni,ns
	
	!gw variables
	
	logical :: gwmesh
	logical :: selfxonly
	logical :: gwcorflag !GW_COR=
	character(len=16) :: efmassalgo !EF_MASS_ALGO= an or num
	character(len=16) :: projalgo !PROJ_ALGO= lowdin or mulliken
	integer :: lorbit !LORBIT= projected DOS and fatbands: 0 none, 1 species and l, 2 species and orbital, 3 atom and orbital
	
	integer :: nomega
	real :: omegamax
	
	character(len=5) :: coultypegw
	real,dimension(3) :: edielgw
	real :: ktolgw,smegw
	real :: rnmgw
	character(len=6) :: gwalgo
	real :: gwmem	! G0W0_ALGO= hybrid: GB of overlaps per MPI rank
	character(len=4) :: gwfreq	! full: frequency integral; ppm: plasmon-pole model
	real :: ppmomega	! GW_FREQ= ppm: imaginary frequency (eV) of the second fit point
	integer :: gwnpoles	! GW_FREQ= mpa: number of poles per q
	logical :: nocponly	! NOCP_ONLY=: GW correction only on the occupied states
	
	


	

end module input_variables

subroutine input_read
	
	use input_variables
	use hamiltonian_input_variables
	implicit none

	character(len=70) :: a
	character(len=1024) :: b
	character(len=1024) :: rawline
	character(len=1024) :: ediel_input
	logical :: hasline
	integer :: erro
	integer :: ic


	!default values

	nthreads = 1
	
	nocpf = 0
	fermishift = 0.0

	ngrid(1)= 1
	ngrid(2)= 1
	ngrid(3)= 1

	rk= 0.0

	nc = 1
	nv = 1

	!edos0 = -5.0
	!edosf = 5.0
	numdos = 6001

	ebse0 = 0.0
	ebsef = 3.0
	numbse = 6001

	sme = 0.08
	cshift = 0.01
	smeboltz = 0.01

	exc = 0.000
	mag(1) = 0.000
	mag(2) = 0.000
	mag(3) = 1.000

	mshift(1) = 0.0
	mshift(2) = 0.0
	mshift(3) = 0.0

	ktol = 0.001 


	outputfolder = "./"

	calcparms = "./"

	meshtype = "MKH"
	
	meshgen = "MKH"

	coultype = "V3D"

	orbw = "unknown"

	kpaths = "unknown"

	kpathsbse = "unknown"  
	
	emfile = "unknown"

	bandscalc = .false.

	doscalc = .false.

	bse = .false.

	bsepol = .false.

	bsekpath = .false.

	spdiel = .false.

	spdielpol = .false.

	sppolbz = .false.

	spec = .false.

	berryk = .false.

	berrybz = .false.
	z2calc = .false.
	
	pponly = .false.
	
	bsewf = .false.
	bse_wf_export = .false.

	bsehamwrite = .false.
	bsehamread = .false.
	bsehamfile = "bse_hamiltonian.bin"
	bsecenterfile = ""
	basisset = ""
	bsecentgrad = .false.
	bsermatkey = .false.
	bseff = .false.
	bsefffile = ""
	bseffexch = .false.
	bseffecut = 0.0
	bse_eph_file = ""
	bse_eph_eta = 0.01
	bse_eph_temp = 300.0
	bsekpathcheckpoint = .false.
	bsekpathcheckpointfile = "bse_kpath_checkpoint"
	
	tmcoef = .false.
	
	dtfull = .false.
	
	cpol = .false.
	

	
	excwf0 = 1
	excwff = 2
	


	sysdim = "3D"	
	dft = "W"
	ta = "FA"
	
	bsealgo = "cheev"
	bsekpathmpi = "Q"
	!bset = .false.
	!bsetbnd = .false.
	renorm = .true.
	
	ediel(1) = 1.0
	ediel(2) = 1.0
	ediel(3) = 1.0
	ediel_input = '1.0'
	ez = 1.0
	w = 0.0
	lc = 1.0
	r0 = 1.0

	! Defaults reduce to no screening (vacuum layer, EDIEL_T=EDIEL_B=1.0)
	! when V2DAVGTPV is selected without setting these explicitly.
	tpv_kappa = 1.0
	tpv_qtf = 1.0
	tpv_hwp = 1.0
	tpv_thickness = 0.0
	tpv_alpha = 1.5
	! W averaged over every k-grid cell near q = 0 (not only the q = 0 cell): off = the old point values
	tpv_cellavg = .false.
	! layer-resolved direct term (BSE_FF): 1 = one slab (TPV_THICKNESS), 2 = two sheets of thickness TPV_THICKNESS, interlayer distance
	! TPV_LAYERSEP (A; <= 0: from the orbital centres), coupled by the two-sheet RPA built on the screening of one sheet
	tpv_layers = 1
	tpv_layersep = -1.0
	! direct BSE kernel of an M x M supercell run: sum over the M^2 classes of the transfer q + Gamma_SC/Gamma_UC (M = BSE_QFOLD); 1 = the shortest image only
	bse_qfold = 1
	! number of lowest BSE eigenpairs computed by ELPA, cheevr and cheevx (BSE_NSTATES=); 0 = all of them
	bse_nstates = 0
	! BSE Hamiltonian in the real time-reversal basis (real symmetric matrix, half of the memory)
	bse_sym = 'NONE'
	bse_sym_group = 'AUTO'
	bse_sym_irreps = 'ALL'
	bse_sym_check = 'F'
	bse_sym_tol = 1.0d-3
	bse_sym_htol = 5.0d-3
	bse_sym_strict = .false.
	bse_sym_average = .false.
	bse_real = .false.

	st = 0.0
	phavg = 0.0 
	temp = 0.0
	
	
	ses = "AM15G"
	ctemp = 298.15 
	tmax = 5E-06
	eg = 0.00
	egd = 0.00
	egs = 0.00
	ebgs = 0.00
	
	emt = .false.
	dk = 0.14
	
	spintxt = .false.
	lorbtxt = .false.
	
	boltz = .false.
	nmu = 601
	nsteps = 6001
	mu0 = -2.0
	muf = 2.0
	btemp = 300
	klat = 0.0
	
	elft = 1.0
	hlft = 1.0
	
	ni = 1.00
	ns = 1.47
	
	!lowdin = .false.
	!power = 5

	!end default values
	
	!gw variables
		

	gwmesh = .false.
	gwcorflag = .false.
	efmassalgo = "an"
	projalgo = "lowdin"
	lorbit = 0
	selfxonly = .false.
	nocponly = .false.
	
	nomega = 300
	omegamax = 150
	smegw = 0.01

	coultypegw = "V3DA"
	
	edielgw(1) = 1.0
	edielgw(2) = 1.0
	edielgw(3) = 1.0
	ktolgw = 0.001
	rnmgw = 0.04
	gwalgo = "fast"
	gwfreq = "full"
	ppmomega = 20.0
	gwnpoles = 8
	gwmem = 4.0

	do 

	! one input line, KEY= value, with any number of blanks (or none) around the key, the = and the value
	read(*,'(A)',iostat=erro) rawline
	if (erro/=0) exit
	call input_split_line(rawline,a,b,hasline)
	if (.not. hasline) cycle

	select case (a)

	case ("NI=")

		read(b,*) ni
		
	case ("NS=")

		read(b,*) ns


	case ("MAG_X=")

		read(b,*) mag(1)
		
	case ("MAG_Y=")

		read(b,*) mag(2)
		
	case ("MAG_Z=")

		read(b,*) mag(3)					
	
	case ("SPIN_EXC=")

		read(b,*) exc
	
	case ("KMESH_GEN=")

		read(b,*) meshgen	
	
	case ("SPIN_TXT=")

		read(b,*) spintxt
	
	case ("LORB_TXT=")

		read(b,*) lorbtxt
	
	case ("FERMI_SHIFT=")

		read(b,*) fermishift	
	
	case ("NOCPF=")

		read(b,*) nocpf	
	
	case ("BSE_ALGO=")

		read(b,*) bsealgo

	case ("BSE_KPATH_MPI=")

		read(b,*) bsekpathmpi

	case ("BSE_KPATH_CHECKPOINT=")

		read(b,*) bsekpathcheckpoint

	case ("BSE_KPATH_CHECKPOINT_FILE=")

		bsekpathcheckpointfile = b

	case ("BSE_HAM_SAVE=")

		read(b,*) bsehamwrite

	case ("BSE_HAM_READ=")

		read(b,*) bsehamread

	case ("BSE_HAM_FILE=")

		bsehamfile = b

	case ("BASIS_SET=")

		basisset = b

	case ("BSE_CENTER_FILE=")

		bsecenterfile = b

	case ("BSE_RMAT_FILE=")

		! the former name of BSE_CENTER_FILE: wtb_main stops and asks for
		! BSE_CENTER_FILE, which for DFT=W also puts the Wannier centres in
		! the kernel (BSE_RMAT_FILE did not)
		bsermatkey = .true.

	case ("BSE_CENTER_GRAD=")

		read(b,*) bsecentgrad

	case ("BSE_FF=")

		read(b,*) bseff

	case ("BSE_FF_FILE=")

		bsefffile = b

	case ("BSE_FF_EXCHANGE=")

		read(b,*) bseffexch

	case ("BSE_FF_ECUT=")

		read(b,*) bseffecut

	case ("BSE_EPH_FILE=")

		bse_eph_file = b

	case ("BSE_EPH_ETA=")

		read(b,*) bse_eph_eta

	case ("BSE_EPH_TEMP=")

		read(b,*) bse_eph_temp

	case ("DK=")

		read(b,*) dk
	
	case ("EM_TENSOR=")

		read(b,*) emt 	
	
	case ("PROJ_ALGO=")

		read(b,*) projalgo
		if (projalgo .ne. "lowdin" .and. projalgo .ne. "mulliken") stop "PROJ_ALGO= must be lowdin or mulliken"

	case ("LORBIT=")

		read(b,*) lorbit
		if (lorbit .lt. 0 .or. lorbit .gt. 3) stop "LORBIT= must be 0, 1, 2 or 3"

	case ("EF_MASS_ALGO=")

		read(b,*) efmassalgo
		if (efmassalgo .ne. "an" .and. efmassalgo .ne. "num") stop "EF_MASS_ALGO= must be an or num"

	case ("EM_FILE=")

		read(b,*) emfile 	
	
	case ("RNMD=")

		read(b,*) renorm 	
	
	case ("SES=")

		read(b,*) ses
			
	case ("CTEMP=")

		read(b,*) ctemp
		
	case ("THMAX=")

		read(b,*) tmax	
		
	case ("EG=")

		read(b,*) eg	
		
	case ("EGD=")

		read(b,*) egd	
		
	case ("EGS=")

		read(b,*) egs	
		
	case ("EBGS=")

		read(b,*) ebgs														
	
	case ("TA=")

		read(b,*) ta 	
	
	!case ("BSET=")

	!	read(b,*) bset 	
	
	!case ("BSET_BND=")

	!	read(b,*) bsetbnd 	
	
	case ("TEMP=")

		read(b,*) temp 	
		if (temp < 0.0) then
			write(*,*) "TEMP= must not be negative (kelvin)"
			stop 1
		end if
	
	case ("PHAVG=")

		read(b,*) phavg 	
	
	case ("ST=")

		read(b,*) st 	
	
	case ("DFT=")

		read(b,*) dft 	
	
	case ("CSHIFT=")

		read(b,*) cshift 	
	
	case ("DTDIAG=")

		read(b,*) dtfull 
		
	case ("CPOL=")

		read(b,*) cpol 			
	
	case ("SYSDIM=")

		read(b,*) sysdim 	
	
	case ("R_0=")
	
		read(b,*) r0	
	
	case ("LC=")
	
		read(b,*) lc	
	
	case ("EDIEL_Z=")

		read(b,*) ez

	case ("W_COUL=")

		read(b,*) w

	case ("TPV_KAPPA=")

		read(b,*) tpv_kappa

	case ("TPV_QTF=")

		read(b,*) tpv_qtf

	case ("TPV_HWP=")

		read(b,*) tpv_hwp

	case ("TPV_THICKNESS=")

		read(b,*) tpv_thickness

	case ("TPV_ALPHA=")

		read(b,*) tpv_alpha

	case ("TPV_CELLAVG=")

		read(b,*) tpv_cellavg

	case ("TPV_LAYERS=")

		read(b,*) tpv_layers

	case ("TPV_LAYERSEP=")

		read(b,*) tpv_layersep

	case ("BSE_QFOLD=")

		read(b,*) bse_qfold
		if (bse_qfold .lt. 1) then
			write(*,*) "BSE_QFOLD= must be a positive integer (1 = the shortest image of q only)"
			stop
		end if

	case ("BSE_NSTATES=")

		read(b,*) bse_nstates
		if (bse_nstates .lt. 0) then
			write(*,*) "BSE_NSTATES= must not be negative (0 = all the states of the BSE Hamiltonian)"
			stop
		end if

	case ("BSE_SYM=")
		bse_sym = b
	case ("BSE_SYM_GROUP=")
		bse_sym_group = b
	case ("BSE_SYM_IRREPS=")
		bse_sym_irreps = b
	case ("BSE_SYM_CHECK=")
		bse_sym_check = b
	case ("BSE_SYM_TOL=")
		read(b,*) bse_sym_tol
	case ("BSE_SYM_HTOL=")
		read(b,*) bse_sym_htol
	case ("BSE_SYM_STRICT=")
		read(b,*) bse_sym_strict
	case ("BSE_SYM_AVERAGE=")
		read(b,*) bse_sym_average
	case ("BSE_REAL=")

		read(b,*) bse_real

	case ("TMCOEF=")

		read(b,*) tmcoef
	
	case ("EXC_WF_F=")
	
		read(b,*) excwff

	case ("EXC_WF_I=")
	
		read(b,*) excwf0
		
	case ("BSE_WF_EXPORT=")
		read(b,*) bse_wf_export

	case ("BSE_WF=")
	
		read(b,*) bsewf					
	
	case ("PP_ONLY=")
	
		read(b,*) pponly

	case ("BERRY_BZ=")

		read(b,*) berrybz

	case ("Z2=")

		read(b,*) z2calc

	case ("BERRY=")

		read(b,*) berryk

	case ("SPEC=")

		read(b,*) spec


	case ("OPT_BZ=")

		read(b,*) sppolbz

	!case ("DIEL_POL=")

	!	read(b,*) spdielpol

	case ("IPA=")

		read(b,*) spdiel

	case ("BSE_BND=")

		read(b,*) bsekpath

	!case ("BSE_POL=")

	!	read(b,*) bsepol

	case ("BSE=")

		read(b,*) bse

	case ("DOS=")

		read(b,*) doscalc

	case ("BANDS=")

		read(b,*) bandscalc

	case ("RK=")

		read(b,*) rk

	case ("COULOMB_POT=")

		coultype = b

	case ("MESH_TYPE=")

		meshtype = b

	case ("OUTPUT=")
		
		outputfolder = b

	case ("CALC_DATA=")
		
		calcparms = b

	case ("NGX=")

		read(b,*) ngrid(1) 

	case ("NGY=")

		read(b,*) ngrid(2) 

	case ("NGZ=")

		read(b,*) ngrid(3) 

	case ("NBANDSC=")

		read(b,*) nc 

	case ("NBANDSV=")

		read(b,*) nv 


	case ('NEDOS=')

		read(b,*) numdos 

	case ("ENSPECI=")

		read(b,*) ebse0 

	case ("ENSPECF=")

		read(b,*) ebsef 

	case ("NESPEC=")

		read(b,*) numbse 

	case ("SIGMA=")

		read(b,*) sme 		

	case ("KTOL=")

		read(b,*) ktol 

	case ("PARAMS_FILE=")

		params = b

	case ("PARAMS_FORMAT=")

		paramsformat = adjustl(b)
		paramsformatset = .true.
		do ic=1,len(paramsformat)
			if (paramsformat(ic:ic) >= 'A' .and. paramsformat(ic:ic) <= 'Z') &
				paramsformat(ic:ic) = achar(iachar(paramsformat(ic:ic)) + 32)
		end do

	case ("KPATH_FILE=")

		kpaths = b

	case ("KPATH_BSE=")

		kpathsbse = b

	case ("ORB_W=")

		orbw = b

	case ("EDIEL_T=")

		read(b,*) ediel(1) 

	case ("EDIEL=")

		! COULOMB_POT can occur later in the file.
		ediel_input = b

	case ("EDIEL_B=")

		read(b,*) ediel(3) 


	case ("NTHREADS=")

		read(b,*) nthreads 

	case ("SHIFT_1=")

		read(b,*) mshift(1) 

	case ("SHIFT_2=")

		read(b,*) mshift(2) 

	case ("SHIFT_3=")

		read(b,*) mshift(3)
		
	case ("BOLTZ=")

		read(b,*) boltz 
		
	case ("BTEMP=")

		read(b,*) btemp
		if (btemp <= 0.0) then
			write(*,*) "BTEMP= must be positive (kelvin)"
			stop 1
		end if
		
	case ("NEBOLTZ=")

		read(b,*) nsteps
		
	case ("NEMU=")

		read(b,*) nmu
		
	case ("MU_I=")

		read(b,*) mu0	
		
	case ("MU_F=")

		read(b,*) muf
	
	case ("KAPPAL_X=")
		
		read(b,*) klat(1)
		
	case ("KAPPAL_Y=")
		
		read(b,*) klat(2)
		
	case ("KAPPAL_Z=")
		
		read(b,*) klat(3)				
															 
	case ("ELFT_X=")
	
		read(b,*) elft(1)

	case ("ELFT_Y=")
	
		read(b,*) elft(2)

	case ("ELFT_Z=")
	
		read(b,*) elft(3)				
	
	case("HLFT_X=")
	
		read(b,*) hlft(1)
		
	case("HLFT_Y=")
	
		read(b,*) hlft(2)
		
	case("HLFT_Z=")
	
		read(b,*) hlft(3)
		
	case("SIGMA_BOLTZ=")
	
		read(b,*) smeboltz
		
	case ("EDIEL_T_GW=")

		read(b,*) edielgw(1) 

	case ("EDIEL_GW=")

		read(b,*) edielgw(2) 		

	case ("EDIEL_B_GW=")

		read(b,*) edielgw(3)
		
	case ("COULOMB_POT_GW=")

		coultypegw = b	
	
	case ("NOMEGA=")

		read(b,*) nomega	
		
	case ("OMEGAMAX=")

		read(b,*) omegamax		
		
	case ("GW_MESH=")

		read(b,*) gwmesh		

	case ("GW_COR=")

		read(b,*) gwcorflag

	case ("KTOL_GW=")

		read(b,*) ktolgw 
		
	case ("SIGMA_GW=")

		read(b,*) smegw 
		
	case ("NOCP_ONLY=")

		
		read(b,*) nocponly

		
	case ("SELF_X_ONLY=")

		read(b,*) selfxonly
		
	case ("RNM_GW=")

		read(b,*) rnmgw
		
	case ("GW_FREQ=")

		
		read(b,*) gwfreq
		
		if (gwfreq .ne. "full" .and. gwfreq .ne. "ppm" .and. gwfreq .ne. "mpa") stop "GW_FREQ= must be full, ppm or mpa"

		
	case ("GW_NPOLES=")


		
		read(b,*) gwnpoles

		
		if (gwnpoles .lt. 1) stop "GW_NPOLES= must be at least 1"


		
	case ("GW_PPM_OMEGA=")

		
		read(b,*) ppmomega

		
	case ("GW_MEM=")

		read(b,*) gwmem

	case ("G0W0_ALGO=")

		read(b,*) gwalgo																			

	case default
	 continue

	end select


	end do

	if (bse_wf_export) bsewf=.true.
	if (coultype=='V3DANISO') then
		call read_ediel_diagonal(ediel_input,ediel)
	else
		read(ediel_input,*) ediel(2)
	end if
end subroutine input_read


subroutine read_ediel_diagonal(value,diag)
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
	implicit none
	character(*),intent(in) :: value
	real,intent(out) :: diag(3)
	character(len=len(value)+2) :: fields
	character :: extra
	integer :: io

	! A slash terminates the list-directed read, leaving missing entries
	! at zero. The extra field detects more than three components.
	fields=trim(adjustl(value))//' /'
	diag=0.
	extra=' '
	if (scan(value,'/*')/=0) goto 100
	read(fields,*,iostat=io) diag,extra
	if (io/=0 .or. extra/=' ') goto 100
	if (scan(trim(adjustl(value)),' ,')==0) diag=diag(1)
	if (all(ieee_is_finite(diag)).and.all(diag>0.)) return
100	write(*,'(a)') 'V3DANISO requires EDIEL= eps_xx eps_yy eps_zz or one isotropic value, all finite and positive'
	stop 1
end subroutine read_ediel_diagonal


subroutine input_split_line(line,key,val,found)

	! One line of the input file, KEY= value.  Blanks and tabs around the key, the "=" and the value are free (the
	! value can follow the "=" directly, and "KEY =value" is read as well); the key can be written in lower case; a
	! comment starts at # or ! outside of quotes; blank and comment lines are skipped (found = .false.).
	! key comes back in upper case with its "=" (the form of the cases of input_read), val as the value: the text
	! between matching quotes, the EDIEL list, or the first blank-delimited word (including "/" in unquoted paths).

	implicit none

	character(len=*),intent(in) :: line
	character(len=*),intent(out) :: key,val
	logical,intent(out) :: found

	character(len=len(line)) :: work,rest
	integer :: i,n,ieq,iend
	logical :: inq
	character(len=1) :: quote,c

	key = ''
	val = ''
	found = .false.
	work = line

	! tabs and carriage returns are blanks; cut the comment
	inq = .false.
	quote = ' '
	n = len_trim(work)
	do i=1,n
		c = work(i:i)
		if (c == char(9) .or. c == char(13)) then
			work(i:i) = ' '
		else if (inq) then
			if (c == quote) inq = .false.
		else if (c == '"' .or. c == "'") then
			inq = .true.
			quote = c
		else if (c == '#' .or. c == '!') then
			work(i:) = ' '
			exit
		end if
	end do
	work = adjustl(work)
	if (len_trim(work) == 0) return
	found = .true.

	ieq = index(work,'=')
	if (ieq > 0) then
		key = trim(adjustl(work(1:ieq-1)))//'='
		rest = adjustl(work(ieq+1:))
	else
		ieq = index(work,' ')
		key = work(1:ieq-1)
		rest = adjustl(work(ieq:))
	end if
	do i=1,len(key)
		c = key(i:i)
		if (c >= 'a' .and. c <= 'z') key(i:i) = achar(iachar(c)-32)
	end do

	if (len_trim(rest) == 0) return
	c = rest(1:1)
	if (c == '"' .or. c == "'") then
		iend = index(rest(2:),c)
		if (iend == 0) then
			val = rest(2:)
		else if (iend > 1) then
			val = rest(2:iend)
		end if
	else if (key=='EDIEL=') then
		val = rest
	else
		iend = index(rest,' ')
		if (iend == 0) iend = len(rest)+1
		val = rest(1:iend-1)
	end if

end subroutine input_split_line

subroutine param_out(unitout,nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
		     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
		     mshift,coultype,bandscalc,doscalc,bse,bsepol,bsekpath,spec,&
		     spdiel,spdielpol,sppolbz,berryk,berrybz,pponly,bsewf,excwf0,excwff,&
		     tmcoef,ez,w,lc,r0,sysdim,dtfull,cpol,cshift,dft,&
		     st,phavg,temp,ta,ses,ctemp,tmax,eg,egd,egs,ebgs,renorm,emt,emfile,&
		     dk,nocpf,fermishift,bsealgo,bsekpathmpi,bsekpathcheckpoint,bsekpathcheckpointfile,spintxt,meshgen,exc,&
		     mag,boltz,nmu,nsteps,mu0,&
		     bsehamwrite,bsehamread,bsehamfile,&
		     muf,btemp,klat,elft,hlft,smeboltz,ni,ns,edielgw,coultypegw,&
		     nomega,omegamax,gwmesh,ktolgw,smegw,selfxonly,&
		     rnmgw,gwalgo,&
		     gwmem,gwfreq,ppmomega,gwnpoles,nocponly)
#ifdef MPI
        use mpi
#endif
	use input_variables, only: lorbtxt,bse_sym,bse_sym_group,bse_sym_irreps,bse_sym_check,bse_sym_tol,bse_sym_htol,bse_sym_strict, &
				   bse_sym_average,bse_real,bse_wf_export,tpv_layers,tpv_layersep, &
				   tpv_kappa,tpv_qtf,tpv_hwp,tpv_thickness,tpv_alpha,tpv_cellavg,bse_qfold,bse_nstates, &
				   gwcorflag,efmassalgo,projalgo,lorbit,basisset,bsecenterfile,bseff,bsefffile, &
				   bsecentgrad,bseffexch,bseffecut,bse_eph_file,bse_eph_eta,bse_eph_temp,rk,meshtype,z2calc
	use hamiltonian_input_variables, only: paramsformat
	implicit none
	integer :: unitout

	real,dimension(3) :: ediel

	integer :: nthreads
	integer,dimension(3) :: ngrid
	integer :: nc,nv,excwf0,excwff
	integer :: nocpf

#ifdef MPI
        integer Nodes,MPIError
#endif
	!integer :: power
	!integer :: ncrpa,nvrpa
	!integer :: ncbz,nvbz
	real :: numdos
	real :: ebse0,ebsef,numbse
	real :: sme,cshift,smeboltz
	real,dimension(3) :: mshift
	real :: ktol
	character(len=70) :: params   !parametros TB
	character(len=70) :: orbw     !peso orbitais lcount
	character(len=70) :: kpaths    !kpath
	character(len=70) :: kpathsbse    !kpath
	!character(len=70) :: diein    !ambiente dieletrico
	character(len=70) :: outputfolder    !pasta saida
	character(len=70) :: calcparms
	character(len=70) :: meshgen
	character(len=10) :: coultype
	character(len=5) :: sysdim
	character(len=1) :: dft
	character(len=2) :: ta	
	character(len=6) :: ses
	character(len=70) :: emfile
	character(len=70) :: bsehamfile
	character(len=70) :: bsekpathcheckpointfile
	character(len=12) :: bsealgo,bsekpathmpi

	logical :: bandscalc,doscalc
	logical :: bse,bsepol,bsekpath
	logical :: spdiel,spdielpol,sppolbz
	logical :: spec,tmcoef
	logical :: berryk,berrybz,pponly,bsewf
	logical :: dtfull,cpol	
	!logical :: bset,bsetbnd
	logical :: renorm
	logical :: emt,spintxt	
	!logical :: lowdin
	logical :: boltz
	logical :: bsehamwrite,bsehamread,bsekpathcheckpoint
	
	real :: fermishift
	real :: ez,w,lc,r0
	real :: st,phavg,temp
	
	real :: ctemp,tmax,eg,egd
	real :: egs,ebgs
	real :: dk	
	
	real :: exc
	real,dimension(3) :: mag,elft,hlft,klat
	
	integer :: nmu
	integer :: nsteps
	real :: mu0,muf
	real :: btemp
	
	real :: ni,ns
	
	!gw variables
	
	logical :: gwmesh
	logical :: selfxonly,nocponly
	real :: gwmem,ppmomega
	character(len=4) :: gwfreq
	integer :: gwnpoles
	
	integer :: nomega
	real :: omegamax
	
	character(len=5) :: coultypegw
	character(len=6) :: gwalgo	
	real,dimension(3) :: edielgw
	real :: ktolgw,smegw	
	real :: rnmgw	
				

	write(unitout,"(A10,I0)") "NTHREADS= ",nthreads
#ifdef MPI
        call MPI_Comm_Size( MPI_Comm_World, Nodes, MPIError )
        write(unitout,"(A13,I0)") "MPI THREADS= ",Nodes
#endif
	write(unitout,"(A8,A2)") "SYSDIM= ",sysdim
	write(unitout,"(A5,A1)") "DFT= ",dft		
	write(unitout,*)
	write(unitout,*) "INPUT/OUTPUT FILES"
	write(unitout,*)
	write(unitout,"(A8,A70)") "OUTPUT= ", outputfolder
	write(unitout,"(A11,A70)") "CALC_DATA= ", calcparms
	write(unitout,"(A13,A70)") "PARAMS_FILE= ", params
	write(unitout,"(A15,A6)") "PARAMS_FORMAT= ", paramsformat
	write(unitout,"(A)") "BASIS_SET= "//trim(basisset)
	write(unitout,"(A12,A70)") "KPATH_FILE= ", kpaths
	write(unitout,"(A11,A70)") "KPATH_BSE= ", kpathsbse
	write(unitout,"(A7,A70)") "ORB_W= ", orbw
	write(unitout,"(A9,A70)") "EM_FILE= ", emfile	
	write(unitout,*)	
	write(unitout,*) "CONTROL"
	write(unitout,*)
	write(unitout,"(A7,L1)")  "BANDS= ",bandscalc
	write(unitout,"(A5,L1)")  "DOS= ",doscalc	
	write(unitout,"(A5,L1)")  "BSE= ",bse
	!write(unitout,"(A6,L1)")  "BSET= ",bset	
	write(unitout,"(A9,L1)")  "BSE_BND= ",bsekpath
	!write(unitout,"(A10,L1)")  "BSET_BND= ",bsetbnd	
	write(unitout,"(A5,L1)")  "IPA= ",spdiel
	write(unitout,"(A8,L1)")  "OPT_BZ= ",sppolbz
	write(unitout,"(A6,L1)")  "SPEC= ",spec
	write(unitout,"(A10,L1)") "BERRY_BZ= ",berrybz
	write(unitout,"(A4,L1)") "Z2= ",z2calc
	write(unitout,"(A7,L1)")  "BERRY= ",berryk
	write(unitout,"(A9,L1)")  "PP_ONLY= ",pponly
	write(unitout,"(A8,L1)") "BSE_WF= ",bsewf	
	write(unitout,"(A,L1)") "BSE_WF_EXPORT= ",bse_wf_export
	write(unitout,"(A14,L1)") "BSE_HAM_SAVE= ",bsehamwrite
	write(unitout,"(A14,L1)") "BSE_HAM_READ= ",bsehamread
	write(unitout,"(A14,A70)") "BSE_HAM_FILE= ",bsehamfile
	write(unitout,"(A8,L1)") "TMCOEF= ",tmcoef
	write(unitout,"(A8,L1)") "DTDIAG= ",dtfull
	write(unitout,"(A6,L1)") "CPOL= ",cpol
	write(unitout,"(A11,L1)") "EM_TENSOR= ",emt


	write(unitout,"(A10,L1)") "SPIN_TXT= ",spintxt
	write(unitout,"(A10,L1)") "LORB_TXT= ",lorbtxt
	write(unitout,"(A7,L1)") "BOLTZ= ",boltz
	write(unitout,"(A9,L1)") "GW_MESH= ",gwmesh
	write(unitout,"(A8,L1)") "GW_COR= ",gwcorflag
	write(unitout,*)
	write(unitout,*) "K-MESH"
	write(unitout,*)
	write(unitout,"(A11,A15)") "KMESH_GEN= ", meshgen
	write(unitout,"(A11,A15)") "MESH_TYPE= ", meshtype
	write(unitout,"(A4,G0.7)") "RK= ", rk
	write(unitout,"(A5,I0)") "NGX= ", ngrid(1)
	write(unitout,"(A5,I0)") "NGY= ", ngrid(2)
	write(unitout,"(A5,I0)") "NGZ= ", ngrid(3)
	write(unitout,"(A9,G0.7)") "SHIFT_1= ", mshift(1)
	write(unitout,"(A9,G0.7)") "SHIFT_2= ", mshift(2)
	write(unitout,"(A9,G0.7)") "SHIFT_3= ", mshift(3)
	write(unitout,*)
	write(unitout,*) "DOS"
	write(unitout,*)
	!write(unitout,"(A8,F8.4)") "ENDOSI= ", edos0
	!write(unitout,"(A8,F8.4)") "ENDOSF= ", edosf
	write(unitout,"(A7,I0)") "NEDOS= ", int(numdos)
	write(unitout,"(A7,G0.7)") "SIGMA= ", sme
	write(unitout,"(A)") "PROJ_ALGO= "//trim(projalgo)	
	write(unitout,"(A8,I0)") "LORBIT= ",lorbit
	write(unitout,*)
	write(unitout,*) "BSE/OPTICAL PROPERTIES"
	write(unitout,*)
	write(unitout,"(A10,A12)") "BSE_ALGO= ", bsealgo
	write(unitout,"(A)") "BSE_CENTER_FILE= "//trim(bsecenterfile)
	! wtb_main stops before the log is opened when BSE_RMAT_FILE= is given
	write(unitout,"(A)") "BSE_RMAT_FILE= not used (former name of BSE_CENTER_FILE=)"
	write(unitout,"(A8,L1)") "BSE_FF= ",bseff
	write(unitout,"(A)") "BSE_FF_FILE= "//trim(bsefffile)
	write(unitout,"(A17,L1)") "BSE_FF_EXCHANGE= ",bseffexch
	write(unitout,"(A13,G0.7)") "BSE_FF_ECUT= ",bseffecut
	write(unitout,"(A17,L1)") "BSE_CENTER_GRAD= ",bsecentgrad
	write(unitout,"(A)") "BSE_EPH_FILE= "//trim(bse_eph_file)
	write(unitout,"(A13,G0.7)") "BSE_EPH_ETA= ",bse_eph_eta
	write(unitout,"(A14,G0.7)") "BSE_EPH_TEMP= ",bse_eph_temp
	write(unitout,"(A14,I0)") "BSE_NSTATES= ", bse_nstates
	write(unitout,"(A)") "BSE_SYM= "//trim(bse_sym)
	write(unitout,"(A)") "BSE_SYM_GROUP= "//trim(bse_sym_group)
	write(unitout,"(A)") "BSE_SYM_IRREPS= "//trim(bse_sym_irreps)
	write(unitout,"(A)") "BSE_SYM_CHECK= "//trim(bse_sym_check)
	write(unitout,"(A13,G0.7)") "BSE_SYM_TOL= ",bse_sym_tol
	write(unitout,"(A14,G0.7)") "BSE_SYM_HTOL= ",bse_sym_htol
	write(unitout,"(A16,L1)") "BSE_SYM_STRICT= ",bse_sym_strict
	write(unitout,"(A17,L1)") "BSE_SYM_AVERAGE= ",bse_sym_average
	write(unitout,"(A11,L1)") "BSE_REAL= ", bse_real
	write(unitout,"(A15,A12)") "BSE_KPATH_MPI= ", bsekpathmpi
	write(unitout,"(A22,L1)") "BSE_KPATH_CHECKPOINT= ", bsekpathcheckpoint
	write(unitout,"(A27,A70)") "BSE_KPATH_CHECKPOINT_FILE= ", bsekpathcheckpointfile
	write(unitout,"(A9,I0)") "NBANDSC= ", nc
	write(unitout,"(A9,I0)") "NBANDSV= ", nv
	write(unitout,"(A9,G0.7)") "ENSPECI= ", ebse0
	write(unitout,"(A9,G0.7)") "ENSPECF= ", ebsef
	write(unitout,"(A8,I0)") "NESPEC= ", int(numbse)
	write(unitout,"(A6,G0.7)") "KTOL= ", ktol
	write(unitout,"(A10,I0)") "EXC_WF_I= ",excwf0
	write(unitout,"(A10,I0)") "EXC_WF_F= ",excwff
	write(unitout,"(A13,A10)") "COULOMB_POT= ",coultype
	write(unitout,"(A8,G0.7)") "CSHIFT= ", cshift	
	write(unitout,"(A6,L1)") "RNMD= ",renorm
	write(unitout,"(A4,G0.7)") "NI= ",ni
	write(unitout,"(A4,G0.7)") "NS= ",ns				
	write(unitout,*)
	write(unitout,*) "PARAMETERS FOR COULOMB POTENTIALS"
	write(unitout,*)
	write(unitout,"(A9,G0.7)") "EDIEL_Z= ",ez
	write(unitout,"(A8,G0.7)") "W_COUL= ",w
	write(unitout,"(A4,G0.7)") "LC= ",lc
	write(unitout,"(A5,G0.7)") "R_0= ",r0
	if (coultype=='V3DANISO') then
		write(unitout,"(A6,3(1X,G0.7))") "EDIEL=",ediel
	else
		write(unitout,"(A9,G0.7)") "EDIEL_T= ", ediel(1)
		write(unitout,"(A9,G0.7)") "EDIEL_B= ", ediel(3)
		write(unitout,"(A7,G0.7)") "EDIEL= ", ediel(2)
	end if
	write(unitout,"(A11,G0.7)") "TPV_KAPPA= ",tpv_kappa
	write(unitout,"(A9,G0.7)") "TPV_QTF= ",tpv_qtf
	write(unitout,"(A9,G0.7)") "TPV_HWP= ",tpv_hwp
	write(unitout,"(A15,G0.7)") "TPV_THICKNESS= ",tpv_thickness
	write(unitout,"(A11,G0.7)") "TPV_ALPHA= ",tpv_alpha
	write(unitout,"(A14,L2)") "TPV_CELLAVG= ",tpv_cellavg
	write(unitout,"(A12,I0)") "TPV_LAYERS= ",tpv_layers
	write(unitout,"(A14,G0.7)") "TPV_LAYERSEP= ",tpv_layersep
	write(unitout,"(A12,I0)") "BSE_QFOLD= ",bse_qfold
	write(unitout,*)
	write(unitout,*) "PARAMETERS FOR BSE with Temperature Effects"
	write(unitout,*)
	write(unitout,"(A4,A2)") "TA= ",ta			
	write(unitout,"(A4,G0.7)") "ST= ",st
	write(unitout,"(A7,G0.7)") "PHAVG= ",phavg
	write(unitout,"(A6,G0.7)") "TEMP= ",temp
	write(unitout,*)	
	write(unitout,*) "PARAMETERS FOR PCE"
	write(unitout,*)
	write(unitout,"(A5,A6)") "SES= ",ses
	write(unitout,"(A7,G0.7)") "CTEMP= ",ctemp
	write(unitout,"(A7,E15.4)") "THMAX= ",tmax				
	write(unitout,"(A4,G0.7)") "EG= ",eg
	write(unitout,"(A5,G0.7)") "EGD= ",egd
	write(unitout,"(A5,G0.7)") "EGS= ",egs
	write(unitout,"(A6,G0.7)") "EBGS= ",ebgs
	write(unitout,*)
	write(unitout,*) "Effective Mass"
	write(unitout,*)
	write(unitout,"(A4,G0.7)") "dK= ",dk	
	write(unitout,"(A)") "EF_MASS_ALGO= "//trim(efmassalgo)					
	write(unitout,*)
	write(unitout,*) "OTHERS"
	write(unitout,*)
	write(unitout,"(A13,G0.7)") "FERMI_SHIFT= ",fermishift
	write(unitout,"(A7,I0)") "NOCPF= ", nocpf	
	write(unitout,*)
	write(unitout,*) "PARAMETERS FOR BOLTZMANN TRANSPORT"
	write(unitout,*)
	write(unitout,"(A7,G0.7)") "BTEMP= ",btemp
	write(unitout,"(A9,I0)") "NEBOLTZ= ",nsteps
	write(unitout,"(A6,I0)") "NEMU= ",nmu
	write(unitout,"(A6,G0.7)") "MU_I= ",mu0
	write(unitout,"(A6,G0.7)") "MU_F= ",muf
	write(unitout,"(A10,G0.7)") "KappaL_X= ",klat(1)
	write(unitout,"(A10,G0.7)") "KappaL_Y= ",klat(2)
	write(unitout,"(A10,G0.7)") "KappaL_Z= ",klat(3)		
	write(unitout,"(A8,E15.4)") "ELFT_X= ",elft(1)
	write(unitout,"(A8,E15.4)") "ELFT_Y= ",elft(2)
	write(unitout,"(A8,E15.4)") "ELFT_Z= ",elft(3)		
	write(unitout,"(A8,E15.4)") "HLFT_X= ",hlft(1)
	write(unitout,"(A8,E15.4)") "HLFT_Y= ",hlft(2)
	write(unitout,"(A8,E15.4)") "HLFT_Z= ",hlft(3)
	write(unitout,"(A13,E15.4)") "SIGMA_BOLTZ= ",smeboltz				
	write(unitout,*)								
	write(unitout,*) "EXTERNAL HAMILTONIANS"
	write(unitout,*)
	write(unitout,"(A10,G0.7)") "SPIN_EXC= ", exc
	write(unitout,"(A7,G0.7)") "MAG_X= ", mag(1)
	write(unitout,"(A7,G0.7)") "MAG_Y= ", mag(2)
	write(unitout,"(A7,G0.7)") "MAG_Z= ", mag(3)
	write(unitout,*)
	write(unitout,*) "PARAMETERS FOR GW CALCULATION"
	write(unitout,"(A11,A12)") "G0W0_ALGO= ", gwalgo	
	write(unitout,"(A8,G0.7)") "GW_MEM= ",gwmem
	write(unitout,"(A9,A4)") "GW_FREQ= ",gwfreq
	write(unitout,"(A14,G0.7)") "GW_PPM_OMEGA= ",ppmomega
	write(unitout,"(A11,I0)") "GW_NPOLES= ",gwnpoles
	write(unitout,"(A8,I0)") "NOMEGA= ",nomega
	write(unitout,"(A10,G0.7)") "OMEGAMAX= ",omegamax
	write(unitout,"(A8,G0.7)") "KTOL_GW= ", ktolgw
	write(unitout,"(A7,G0.7)") "RNM_GW= ", rnmgw	
	write(unitout,"(A9,G0.7)") "SIGMA_GW= ", smegw	
	write(unitout,"(A16,A5)") "COULOMB_POT_GW= ",coultypegw
	write(unitout,"(A13,L1)") "SELF_X_ONLY= ",selfxonly
	write(unitout,"(A11,L1)") "NOCP_ONLY= ",nocponly
	write(unitout,*)
	write(unitout,*) "PARAMETERS FOR GW COULOMB POTENTIALS"
	write(unitout,*)
	write(unitout,"(A12,G0.7)") "EDIEL_T_GW= ", edielgw(1)
	write(unitout,"(A12,G0.7)") "EDIEL_B_GW= ", edielgw(3)
	write(unitout,"(A10,G0.7)") "EDIEL_GW= ", edielgw(2)			
	!write(unitout,*) "LOWDIN ORBITALS"
	!write(unitout,*)
	!write(unitout,"(A8,L1)") "LOWDIN= ", lowdin
	!write(unitout,"(A7,I0)") "POWER= ", power
			
	!write(unitout,*)

	write(unitout,*)
	write(unitout,*) "ENVIRONMENT VARIABLES"
	write(unitout,*)
	call env_out("WTB_KERNEL","fast")
	call env_out("WTB_SYMMETRY","on")
	call env_out("WTB_SYM_TOL","0.003")
	call env_out("WTB_SYM_CLUSTER","WTB_SYM_TOL")
	write(unitout,*)
    call flush(unitout)

contains

	subroutine env_out(name,default)
		! the value in the environment, or the default the code takes without it
		character(len=*),intent(in) :: name,default
		character(len=256) :: val
		val = ''
		call get_environment_variable(name,val)
		if (len_trim(val) == 0) val = default
		write(unitout,"(A)") name//"= "//trim(val)
	end subroutine env_out

end subroutine param_out
