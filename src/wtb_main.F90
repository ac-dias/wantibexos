
program main

#ifdef MPI
!	include 'mpif.h'
        use mpi
#endif
	use input_variables
	use hamiltonian_input_variables
	use gwcor_mod, only: gwcor_on
	use bse_q_optics, only: rmn_check_centres
	use basis_set_subs, only: basis_t, basis_set_read
	use sym_model, only: sym_validate
	use sym_checks, only: sym_run
	use bse_realbasis, only: rb_input_check
	implicit none
	
	integer :: erro,ibasis,nbasis
	real:: t0,tf
	logical :: rb_ok
	character(len=400) :: rb_message
	integer,dimension(8) :: values,values2

	real,dimension(3,3) :: rlatv
	character(len=160) :: kmesh_message
	real :: flag
	character(len=70) ::cflag
	type(basis_t) :: basis

      integer:: MPIError, Node, Nodes

#ifdef MPI
      call MPI_Init(MPIError)
      call MPI_Comm_Rank( MPI_Comm_World, Node, MPIerror )
      call MPI_Comm_Size( MPI_Comm_World, Nodes, MPIerror )
#else
      Node =  0
      Nodes = 1
#endif

    if (Node == 0) then
	  call input_read
    endif

! Broadcast all variables between nodes
#ifdef MPI
    call bcast_input_read
#endif

! G0W0 correction only if computed in this run (GW_MESH=) or reused from a previous one (GW_COR=)
    gwcor_on = gwmesh .or. gwcorflag

! BSE_RMAT_FILE is now BSE_CENTER_FILE, for DFT=S and DFT=W: every rank stops
    if (bsermatkey) then
	if (Node == 0) write(*,*) 'BSE_RMAT_FILE is now BSE_CENTER_FILE: the same file (siesta2wtb.py', &
		' --rmatrix, Wannier90 seedname_r.dat), which for DFT=W now also gives the kernel its Wannier centres'
#ifdef MPI
	call MPI_Finalize(MPIError)
#endif
	stop 'Rename BSE_RMAT_FILE to BSE_CENTER_FILE in the input'
    end if

	if (bsewf.and.(bse.or.bsekpath)) then
		if (excwf0<1.or.excwff<excwf0.or.excwff>product(int(ngrid,8))*nv*nc) then
			if (Node==0) write(*,*) 'BSE_WF needs 1 <= EXC_WF_I <= EXC_WF_F <= number of transitions'
#ifdef MPI
			call MPI_Finalize(MPIError)
#endif
			stop 1
		end if
	end if
	call sym_validate(.false.)
	if (bse_sym_check/='F') then
		call sym_run(.false.,Node,Nodes)
#ifdef MPI
		call MPI_Finalize(MPIError)
#endif
		stop
	end if

! BSE_REAL= T: the k mesh must be symmetric under k -> -k (and the other options it cannot take are not used); tested
! first, before anything is read or computed, by every rank
    if (bse .and. bse_real .and. bse_sym/='ALL') then
	call rb_input_check(ngrid,mshift,temp,exc,bsehamwrite .or. bsehamread,len_trim(bse_eph_file) > 0,rb_ok,rb_message)
	if (.not. rb_ok) then
	if (Node == 0) write(*,*) trim(rb_message)
#ifdef MPI
	call MPI_Finalize(MPIError)
#endif
	stop 1
	end if
    end if

    if (Node == 0 ) then
	if (dft .eq. "S") then
	! PARAMS_FORMAT= "binary" (default) or "text"
	call params_header_read(params,systype,scs,efermi,rlatv,nbasis)
	else
	OPEN(UNIT=2055, FILE= params,STATUS='unknown', IOSTAT=erro)
    	if (erro/=0) stop "Error opening hamiltonian input file (main)"	

	read(2055,*) systype
	!read(2055,*) ediel(2)
	read(2055,*) scs
	read(2055,*) efermi
	!read(2055,*) lc


	read(2055,*) rlatv(1,1),rlatv(1,2),rlatv(1,3)
	read(2055,*) rlatv(2,1),rlatv(2,2),rlatv(2,3)
	read(2055,*) rlatv(3,1),rlatv(3,2),rlatv(3,3)
	read(2055,*) cflag
	read(2055,*) nbasis
	! SP: this is the size of the spin up block only; the subprograms check the total
	if (systype .eq. "SP") nbasis = 0
    close(2055)
	end if
    endif

#ifdef MPI
    call MPI_BCAST(rlatv, 9, MPI_REAL, 0, MPI_COMM_WORLD, MPIError)
#endif

! KMESH_GEN=, the k points of BERRY_BZ= and OPT_BZ=: MKH, or 2DBZ (bz2d_mod) with the density RK=; every rank stops
    kmesh_message = ''
    if (meshgen .eq. "2DHEX" .or. meshgen .eq. "2DRET") then
	kmesh_message = 'KMESH_GEN= '//trim(meshgen)//' no longer exists: use KMESH_GEN= 2DBZ, for any 2D lattice, with the density RK='
    else if (meshgen .ne. "MKH" .and. meshgen .ne. "2DBZ") then
	kmesh_message = 'KMESH_GEN= '//trim(meshgen)//' is unknown: use MKH or 2DBZ'
    else if (meshgen .eq. "2DBZ" .and. (berrybz .or. sppolbz)) then
	if (rk .le. 0.0) then
	 kmesh_message = 'KMESH_GEN= 2DBZ needs the density of k points RK= (larger than zero) in the input'
	else if (any(abs(rlatv(1:2,3)) .gt. 1.0e-4) .or. any(abs(rlatv(3,1:2)) .gt. 1.0e-4)) then
	 kmesh_message = 'KMESH_GEN= 2DBZ needs a layer in the xy plane: a1 and a2 in the plane, a3 along z'
	end if
    end if
    if (len_trim(kmesh_message) .gt. 0) then
	if (Node == 0) write(*,*) trim(kmesh_message)
#ifdef MPI
	call MPI_Finalize(MPIError)
#endif
	stop 'KMESH_GEN='
    end if

	if (meshtype .eq. "RK3D") then

		call rkmesh(rk,rlatv,ngrid)

	else if (meshtype .eq. "RK2D") then

		call rkmesh2D(rk,rlatv,ngrid)
		
	else if (meshtype .eq. "RK1D") then

		call rkmesh1D(rk,rlatv,ngrid)	
	else

		continue
	end if


    if (Node == 0) then
     OPEN(UNIT=2077, FILE= trim(calcparms)//"log.dat",STATUS='unknown', IOSTAT=erro)
     print*, trim(calcparms)//"log.dat"
    	if (erro/=0) stop "Error opening log output file "

! This subroutine only prints things
    call param_out(2077,nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
		     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
		     mshift,coultype,bandscalc,doscalc,bse,bsepol,bsekpath,spec,&
		     spdiel,spdielpol,sppolbz,berryk,berrybz,pponly,bsewf,excwf0,excwff,&
		     tmcoef,ez,w,lc,r0,sysdim,dtfull,cpol,cshift,dft,&
		     st,phavg,temp,ta,ses,ctemp,tmax,eg,egd,egs,ebgs,renorm,emt,emfile,&
		     dk,nocpf,fermishift,bsealgo,bsekpathmpi,bsekpathcheckpoint,bsekpathcheckpointfile,spintxt, &
		     meshgen,exc,mag,boltz,nmu,nsteps,mu0,&
		     bsehamwrite,bsehamread,bsehamfile,&
		     muf,btemp,klat,elft,hlft,smeboltz,ni,ns,edielgw,coultypegw,&
		     nomega,omegamax,gwmesh,ktolgw,smegw,selfxonly,&
		     rnmgw,gwalgo,&
		     gwmem,gwfreq,ppmomega,gwnpoles,nocponly)
		     
   

	call cpu_time(t0)
	call date_and_time(VALUES=values)

	write(2077,*)
	write(2077,*) 'Begin','  ','month',values(2),'day',values(3),'',values(5),'hours',values(6),'min',values(7),'seg'
	write(2077,*)

    endif

	! every calculation needs the basis set of the model; every rank stops
	if (len_trim(basisset) .eq. 0) then
	 if (Node == 0) then
	  write(2077,*) "ERROR: BASIS_SET= is missing (the basis_set-* file written with PARAMS_FILE)"
	  call flush(2077)
	  write(*,*) "BASIS_SET= is mandatory in the input: the basis_set-* file written by the interface with PARAMS_FILE"
	 end if
#ifdef MPI
	 call MPI_Finalize(MPIError)
#endif
	 stop 'BASIS_SET= is missing in the input'
	end if

	if (Node == 0) then
	 call basis_set_read(basisset,nbasis,systype,basis)
	 write(2077,"(A)") " Basis set read from "//trim(basisset)
	 write(2077,"(3(A,I0))") " basis functions: ",basis%n,", atoms: ",basis%natoms,", species: ",basis%nspecies
	 do ibasis=1,basis%nspecies
	  write(2077,"(3A,I0,A,I0,A)") "  ",basis%spname(ibasis)(1:4),": ",count(basis%atspecies == ibasis),&
	   " atoms, ",count(basis%species == ibasis)," basis functions"
	 end do
	 write(2077,*)
	 call flush(2077)
	end if

	! DFT=W takes the positions of BSE_CENTER_FILE as they are (DFT=S uses the orbital centres of BASIS_SET)
	if (Node == 0 .and. dft .ne. "S" .and. len_trim(bsecenterfile) .gt. 0 .and. .not. pponly) then
	 if (bse .or. bsekpath .or. spdiel .or. sppolbz .or. berryk .or. berrybz) then
	  call rmn_check_centres(trim(bsecenterfile),rlatv,sysdim,2077)
	  call flush(2077)
	 end if
	end if

	!calculo estrutura eletronica
	if (pponly) go to 131
	
	if (gwmesh) then

                       
	 call sgw_mesh(nthreads,outputfolder,ngrid,smegw,ktolgw,params,edielgw,&
		       exc,mshift,coultypegw,nocpf,fermishift,dft,mag,&
		       nomega,omegamax,sysdim,selfxonly,rnmgw,gwalgo,gwmem,gwfreq,ppmomega,gwnpoles,nocponly)                                               
	
	 if (Node == 0) then
	  write(2077,*) "G0W0 finished"
	  call flush(2077)
	 end if
	
	end if	
	
		


	if (bandscalc) then
	 call bandstool(nthreads,outputfolder,params,kpaths,orbw, &
		     exc,mag,mshift,dft,nocpf,fermishift)
	 if (Node == 0) then
	  write(2077,*) "Band Structure finished"
	  call flush(2077)
	 end if
	end if


	if (doscalc) then

	 call dostool(nthreads,outputfolder,ngrid,numdos, &
		      sme,params,orbw,exc,mag,mshift,dft,nocpf,fermishift,spintxt,lorbtxt)

	 if (Node == 0) then
	  write(2077,*) "DOS finished"
	  call flush(2077)
	 end if
	end if
	
	if (spintxt) then
	 !the spin texture is calculated inside dostool
	 if (Node == 0) then
	  if (doscalc) then
	   write(2077,*) "Spin Texture finished"
	  else
	   write(2077,*) "WARNING: spin texture was NOT calculated, set DOS= T to calculate it"
	  end if
	  call flush(2077)
	 end if
	end if

	if (lorbit > 0 .and. Node == 0 .and. .not. (doscalc .or. bandscalc)) then
	 write(2077,*) "WARNING: LORBIT= has no effect, set DOS= T and/or BANDS= T"
	 call flush(2077)
	end if

	if (lorbtxt) then
	 !the orbital angular momentum texture is calculated inside dostool
	 if (Node == 0) then
	  if (doscalc) then
	   write(2077,*) "Orbital Angular Momentum Texture finished"
	  else
	   write(2077,*) "WARNING: orbital angular momentum texture was NOT calculated, set DOS= T to calculate it"
	  end if
	  call flush(2077)
	 end if
	end if
	
		
	if (emt) then

	 ! no loop over k points worth sharing
	 if (Node == 0) then
	  if (efmassalgo .eq. "num") then
	   call efmass_num(nthreads,dft,outputfolder,params,emfile,dk,nocpf,fermishift,exc,mag,sysdim)
	  else
	   call efmass(nthreads,dft,outputfolder,params,emfile,nocpf,fermishift,exc,mag,sysdim)
	  end if
	 end if

	 if (Node == 0) then
	  write(2077,*) "Effective Mass Tensor finished"
	  call flush(2077)
	 end if
	end if	
	
	if (boltz) then
		call boltztransport(nthreads,outputfolder,ngrid,nsteps,smeboltz,params,exc,mag,mshift,dft,nocpf,fermishift, &
                           mu0,muf,nmu,btemp,klat,elft,hlft,sysdim)
                           
	 if (Node == 0) then
	  write(2077,*) "Boltzmann transport calculations finished"
	  call flush(2077)
	 end if
	
	end if

	! SIGMA (sme) regularizes the optical vertices; CSHIFT broadens spectra
	! in the dielectric postprocessing below. Keep the two inputs separate.
	!calculo optica
	
	if (bse) then
         if (Node==0) then
	  write(2077,*) "BSE and Single particle dielectric calculation started"
          call flush(2077)
         endif
		if (temp .eq. 0.0) then
		
		if (bse_sym=='PG'.or.bse_sym=='ALL') then
			call sym_run(.false.,Node,Nodes)
		else
			call bsesolver(nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
			     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
			     exc,mshift,coultype,ez,w,r0,lc,rk,meshtype,bsewf,excwf0,excwff,dtfull,cpol,tmcoef,&
			     nocpf,fermishift,bsealgo,bsehamwrite,bsehamread,bsehamfile,dft,mag)
		end if

                if (Node == 0) then
	 	  write(2077,*) "BSE and Single particle dielectric calculation finished"
     		  call flush(2077)
		endif

			else

			if (bse_real) then
				if (Node == 0) write(*,*) 'BSE_REAL= T is not implemented for TEMP > 0 (the finite-temperature BSE solver); set BSE_REAL= F'
#ifdef MPI
				call MPI_ABORT(MPI_COMM_WORLD,1,MPIError)
#endif
				stop 1
			end if

			call bsesolvertemp(nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
		     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
		     exc,mshift,coultype,ez,w,r0,lc,rk,meshtype,bsewf,excwf0,excwff,dtfull,&
		     cpol,tmcoef,st,phavg,ta,temp,nocpf,fermishift,bsealgo,bsehamwrite,bsehamread,bsehamfile,dft,mag)
		
                if (Node==0) then      
	 	 write(2077,*) "BSE and Single particle dielectric calculation, with temperature, finished"	
     		 call flush(2077)	     	
		endif

		end if
	
	end if
	

	if (bsekpath) then
	
		if (temp .eq. 0.0) then
		
		call bsebnds(nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
		     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
		     exc,mshift,coultype,ez,w,r0,lc,rk,meshtype,bsewf,excwf0,excwff,&
		     nocpf,fermishift,bsealgo,bsekpathmpi,bsekpathcheckpoint,bsekpathcheckpointfile,dft,mag)
		     
		 if (Node == 0) then
			 write(2077,*) "BSE exciton band structure finished"
			 call flush(2077)
		 end if
		
		else 
		
		call bsebndstemp(nthreads,outputfolder,calcparms,ngrid,nc,nv,numdos, &
		     ebse0,ebsef,numbse,sme,ktol,params,kpaths,kpathsbse,orbw,ediel, &
		     exc,mshift,coultype,ez,w,r0,lc,rk,meshtype,bsewf,excwf0,excwff,&
		     st,phavg,ta,temp,nocpf,fermishift,bsealgo,bsekpathmpi,bsekpathcheckpoint,bsekpathcheckpointfile,dft,mag)
		     
		if (Node == 0) then
			write(2077,*) "BSE exciton band structure, with temperature, finished"
			call flush(2077)
		end if
		
		end if
	
	end if
	
	
	! BSE= T already writes ipa_oscf*.dat and tm_coef*.dat (the finite-temperature
	! solver with the Fermi factors), so the single particle pass is skipped then:
	! it would repeat the work and, at TEMP > 0, overwrite the weighted tables
	! with the unweighted ones (spoptics has no temperature).
	if (spdiel .and. bse) then
	 if (Node == 0) then
	  write(2077,*) "IPA= T with BSE= T: IPA tables taken from the BSE solver, single particle pass skipped"
          call flush(2077)
	 end if
	end if

	! every rank takes part: the k points are shared between them, rank 0 writes the files
	if (spdiel .and. (.not. bse)) then

	call spoptics(nthreads,dft,outputfolder,ngrid,nc,nv, &
		     sme,params,exc,mshift,tmcoef,nocpf,fermishift,mag)

	 if (Node == 0) then
	  write(2077,*) "Single particle dielectric calculation finished"
	  call flush(2077)
	 end if

	end if


	if (sppolbz) then

	 call spoptpolbz(nthreads,dft,outputfolder,ngrid,nc,nv, &
		     sme,params,exc,mshift,nocpf,fermishift,meshgen,mag)

	 if (Node == 0) then
	  write(2077,*) "Single particle optical activity in BZ finished"
	  call flush(2077)
	 end if

	end if

	!calculo curvatura de berry

	if (berryk) then

	 call berrycurv(nthreads,dft,outputfolder,params,kpaths,sme,nocpf,fermishift,exc,mag,bsecenterfile)

	 if (Node == 0) then
	  write(2077,*) "Berry curvature in kpath finished"
	  call flush(2077)
	 end if
	end if


	if (Node == 0 .and. gwcor_on .and. (berryk .or. berrybz .or. z2calc)) then
	 write(2077,'(A)') " WARNING: the G0W0 correction does not enter the Berry curvature, the Chern number and the Z2 invariant"
	 call flush(2077)
	end if

	if (z2calc) then

	 call z2tool(nthreads,dft,outputfolder,params,ngrid,nocpf,fermishift,exc,mag)

	 if (Node == 0) then
	  write(2077,*) "Z2 invariant finished"
	  call flush(2077)
	 end if

	end if

	if (berrybz) then

	 call berrycurvbz(nthreads,dft,outputfolder,params,sme,ngrid,mshift,nocpf,fermishift,meshgen,exc,mag,bsecenterfile)

	 if (Node == 0) then
	  write(2077,*) "Berry curvature in BZ finished"
	  call flush(2077)
	 end if

	end if
	
		
	
131 continue

	! The spectrum post-processing routines below use ordinary formatted files.
	! Wait until all MPI ranks have finished producing their distributed results,
	! then let only rank zero create and consume the shared post-processing files.
#ifdef MPI
	call MPI_BARRIER(MPI_COMM_WORLD,MPIError)
#endif

	if (Node == 0) then

	!calculo espectro

	if ((spec) .and. (bse)) then

	call bsedielraw(nthreads,dft,outputfolder,renorm,params,ngrid,nc,nv,ebse0,ebsef,numbse,cshift) !calculate dielectric constants with BSE

	call bseoptprop(numbse,outputfolder,tmax,ni,ns) !calculate abs coeficient and other properties with BSE
		
	call lifetime(sysdim,numbse,ngrid,rlat,nc,nv,outputfolder)
	
	call emissionopt(nthreads,"BSE",outputfolder,numbse,ngrid,nc,nv,ctemp,cshift,egs)
	
	 write(2077,*) "BSE dielectric properties calculated"
	 call flush(2077)
 
	 if (cpol) then
	
	 call bsedielrawpol(nthreads,dft,outputfolder,renorm,params,ngrid,nc,nv,ebse0,ebsef,numbse,cshift) !calculate dielectric constants with BSE for 													different light polarization
	 call bseoptproppol(numbse,outputfolder,tmax,ni,ns) !calculate abs coeficient and other properties with BSE
	
	 call lifetimepol(sysdim,numbse,ngrid,rlat,nc,nv,outputfolder)
	 
	 call emissionopt(nthreads,"BSP",outputfolder,numbse,ngrid,nc,nv,ctemp,cshift,egs)
	
	  write(2077,*) "BSE absorption/PL spectrum with light polarization calculated"
          call flush(2077)

	end if
	
	end if

	if ((spec) .and. ((spdiel) .or. (bse) )) then

	call spdielraw(nthreads,dft,outputfolder,renorm,params,ngrid,nc,nv,ebse0,ebsef,numbse,cshift) !calculate dielectric constants

	call spoptprop(numbse,outputfolder,tmax,ni,ns) !calculate abs coeficient and other properties
	
	call emissionopt(nthreads,"IPA",outputfolder,numbse,ngrid,nc,nv,ctemp,cshift,eg)
       
	  write(2077,*) "Single particle dielectric properties calculated"
	  call flush(2077)
     		if (cpol) then
     		
     			call spdielrawpol(nthreads,dft,outputfolder,renorm,params,ngrid,nc,nv,ebse0,ebsef,numbse,cshift) !calculate dielectric constants different 												       light polarizations
			call spoptproppol(numbse,outputfolder,tmax,ni,ns) !calculate abs coeficient and other properties

			call emissionopt(nthreads,"IPP",outputfolder,numbse,ngrid,nc,nv,ctemp,cshift,eg)
	 		write(2077,*) "Single particle absorption/PL spectrum with light polarization calculated"
	 		call flush(2077)
     		
     		end if

	end if

	end if

#ifdef MPI
	! Do not let the remaining ranks finalize while rank zero still owns the files.
	call MPI_BARRIER(MPI_COMM_WORLD,MPIError)
#endif








	call cpu_time(tf)
	call date_and_time(VALUES=values2)
    if (Node == 0) then
	write(2077,*)
	write(2077,*) 'End','   ','month',values2(2),'day',values2(3),'',values2(5),'hours',values2(6), &
	&'min',values2(7),'seg'
	write(2077,*)
	!write(2077,*) "Total Time:",(tf-t0)/nthreads,"s"	




	close(2077)
    endif

#ifdef MPI
          call mpi_barrier(MPI_COMM_WORLD,MPIError)
          call mpi_finalize(MPIError)
#endif

end program main
