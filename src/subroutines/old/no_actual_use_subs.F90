! Routines without any call in the program, kept for future use. Files in old/ are not compiled.
! To use one again, move it back to the file named above it.

! from berry_curvature_subs.F90
subroutine berryct(nocp,kx,ky,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		  ihopmatrices,efermi,energias,autovetores,nthread,gammas,berry)
		   

	implicit none

	integer :: nthread

	real :: kx,ky,kz,ezz
	integer :: nocp,w90basis
	integer :: nvec
	integer :: n,i,j

	real,parameter :: ktol = 0.001

	integer,dimension(nvec) :: ffactor

	real,dimension(3,3) :: rlat
	real,dimension(nvec,3) :: rvec

	integer :: nsite

	complex, dimension(w90basis,w90basis) :: hx,hy,hz
	complex, dimension(w90basis,w90basis) :: autovetores,autovetores2

	real,dimension(nvec,w90basis,w90basis) :: hopmatrices,ihopmatrices

	real, dimension(w90basis) :: energias,energias2

	!real,dimension(3) :: mag

	real :: efermi

	complex, dimension(w90basis) :: vflagx,vflagy
	complex, dimension(w90basis) :: vn,vm

	complex,dimension(w90basis) :: vx,vy

	complex,dimension(w90basis) :: vxa,vya
	complex, dimension(w90basis) :: vflagxa,vflagya
	complex, dimension(w90basis) :: vna,vma

	complex :: berry,berryf

	real:: gammas

	real :: berryaux


	
	call hlm(kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		 ihopmatrices,hx,hy,hz)
	

	berry=cmplx(0.,0.)

	do n=1,nocp,1
	

	do i=nocp+1,w90basis,1

	call vecconjg(autovetores(n,:),w90basis,vn)

	call matvec(hx,autovetores(i,:),w90basis,vflagx)

	call prodintsq(vn,vflagx,w90basis,vx(i))

	!write(*,*) vx(i)


	call vecconjg(autovetores(i,:),w90basis,vm)

	call matvec(hy,autovetores(n,:),w90basis,vflagy)

	call prodintsq(vm,vflagy,w90basis,vy(i))

	!write(*,*) vy(i)

	if (i == n) then

	berryf=0.


	else if (abs(energias(i)-energias(n)) .lt. 0.0001 ) then

	
	!call eigsys(nthread,kx+ktol,ky+ktol,w90basis,nvec,rlat1,rlat2,rlat3,rvec,hopmatrices,&
	!	   ihopmatrices,efermi,energias2,autovetores2)

	!call vecconjg(autovetores2(n,:),w90basis,vna)

	!call matvec(hx,autovetores2(i,:),w90basis,vflagxa)

	!call prodintsq(vna,vflagxa,w90basis,vxa(i))


	!call vecconjg(autovetores2(i,:),w90basis,vma)

	!call matvec(hy,autovetores2(n,:),w90basis,vflagya)

	!call prodintsq(vma,vflagya,w90basis,vya(i))


	!berryf=-2.*(((vxa(i))*vya(i))/((energias2(n)-energias2(i))**2+(gammas)**2))

	berryf=0.

	else
	
	berryaux= (energias(n)-energias(i))**2+(gammas)**2
	berryf=-2.*(((vx(i))*vy(i))/(berryaux))

	end if

	berry=berry+berryf

	end do

	end do



end subroutine berryct


! from berry_curvature_subs.F90
subroutine berryc(n,nocp,kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		  ihopmatrices,efermi,energias,autovetores,nthread,gammas,berry)
		   

	implicit none

	integer :: nthread

	real :: kx,ky,kz,ezz
	integer :: nocp,w90basis
	integer :: nvec
	integer :: n,i,j

	real,parameter :: ktol = 0.001


	real,dimension(3,3) :: rlat
	real,dimension(nvec,3) :: rvec
	integer,dimension(nvec) :: ffactor
	integer :: nsite

	complex, dimension(w90basis,w90basis) :: hx,hy,hz
	complex, dimension(w90basis,w90basis) :: autovetores,autovetores2

	real,dimension(nvec,w90basis,w90basis) :: hopmatrices,ihopmatrices

	real, dimension(w90basis) :: energias,energias2

	!real,dimension(3) :: mag

	real :: efermi

	complex, dimension(w90basis) :: vflagx,vflagy
	complex, dimension(w90basis) :: vn,vm

	complex,dimension(w90basis) :: vx,vy

	complex,dimension(w90basis) :: vxa,vya
	complex, dimension(w90basis) :: vflagxa,vflagya
	complex, dimension(w90basis) :: vna,vma

	complex :: berry,berryf

	real:: gammas


	
	call hlm(kx,ky,kz,ffactor,w90basis,nvec,rlat,rvec,hopmatrices,&
		 ihopmatrices,hx,hy,hz)
	

	berry=cmplx(0.,0.)
	

	do i=nocp+1,w90basis,1

	call vecconjg(autovetores(n,:),w90basis,vn)

	call matvec(hx,autovetores(i,:),w90basis,vflagx)

	call prodintsq(vn,vflagx,w90basis,vx(i))

	!write(*,*) vx(i)


	call vecconjg(autovetores(i,:),w90basis,vm)

	call matvec(hy,autovetores(n,:),w90basis,vflagy)

	call prodintsq(vm,vflagy,w90basis,vy(i))

	!write(*,*) vy(i)

	if (i == n) then

	berryf=0.


	else if (abs(energias(i)-energias(n)) .lt. 0.0001 ) then

	
	!call eigsys(nthread,kx+ktol,ky+ktol,w90basis,nvec,rlat1,rlat2,rlat3,rvec,hopmatrices,&
	!	   ihopmatrices,efermi,energias2,autovetores2)

	!call vecconjg(autovetores2(n,:),w90basis,vna)

	!call matvec(hx,autovetores2(i,:),w90basis,vflagxa)

	!call prodintsq(vna,vflagxa,w90basis,vxa(i))


	!call vecconjg(autovetores2(i,:),w90basis,vma)

	!call matvec(hy,autovetores2(n,:),w90basis,vflagya)

	!call prodintsq(vma,vflagya,w90basis,vya(i))


	!berryf=-2.*(((vxa(i))*vya(i))/((energias2(n)-energias2(i))**2+(gammas)**2))

	berryf=0.

	else

	berryf=-2.*(((vx(i))*vy(i))/((energias(n)-energias(i))**2+(gammas)**2))

	end if

	berry=berry+berryf

	end do



end subroutine berryc


! from bse_subs.F90
subroutine opticalactivity(dimse,excitonvec,hopt,activity,description)
! <0|r|S> = sum_j conjg(A_j^S) <c|r|v>_j, consistent with the <v2|v1> kernel

	implicit none


	integer :: dimse
	real,dimension(dimse) :: activity
	complex :: actaux
	real :: description(dimse)
	complex,dimension(dimse) :: hopt
	complex,dimension(dimse,dimse) :: excitonvec

	integer :: i,j
	

	activity=0.
	actaux=cmplx(0.,0.)

	do i=1,dimse

		do j=1,dimse

		
		actaux=actaux+(conjg(excitonvec(j,i))*hopt(j))

		end do

		activity(i)=actaux*conjg(actaux)

		if (activity(i) .gt. 0.1) then

			description(i)= 1.

		else if ( (activity(i) .lt. 0.1) .and. (activity(i) .gt. 1.0e-8)) then

			description(i)= 0.

		else

			description(i)= -1.


		end if
	
		actaux=cmplx(0.,0.)


	end do



end subroutine opticalactivity


! from bse_subs.F90
subroutine excitonil(i,w90basis,nc,nv,ncount,stt,ndim,wf,lc,pinter,pintra)

	implicit none

	integer :: i !numero do estado excitonico

	integer :: j,k,nc,nv

	integer :: w90basis
	integer :: ncount,ndim
	integer,dimension(ncount*nc*nv,4) :: stt

	complex,dimension(ndim) :: wf

	real,dimension(ncount,2*w90basis) :: lc

	real :: pinter,pintra

	real :: inter,intra

	real :: p1c,p1v,p2c,p2v


	pinter = 0d0
	pintra = 0d0

	do j=1,ndim

		p1c = 1d0-lc(stt(j,4),stt(j,3))
		p1v = 1d0-lc(stt(j,4),stt(j,2))

		p2c = lc(stt(j,4),stt(j,3))
		p2v = lc(stt(j,4),stt(j,2))


		intra = (p1c*p1v)+(p2c*p2v)

		inter = (p1c*p2v)+(p2c*p1v)


		pinter = pinter + Real(conjg(wf(j))*wf(j)*inter)
 
		pintra = pintra + Real(conjg(wf(j))*wf(j)*intra)

	end do


end subroutine excitonil


! from bse_subs.F90
subroutine dielbse(dimse,excitonvec,hopt1,hopt2,activity)
! <0|r|S> = sum_j conjg(A_j^S) <c|r|v>_j, consistent with the <v2|v1> kernel

	implicit none


	integer :: dimse
	real,dimension(dimse) :: activity, exciton
	real :: actaux
	complex,dimension(dimse) :: hopt1,hopt2
	complex,dimension(dimse,dimse) :: excitonvec

	integer :: i,j,k
	

	activity=0.0
	actaux=0.0

	do i=1,dimse



		do j=1,dimse
			do k=1,dimse


		actaux=actaux+(conjg(excitonvec(j,i))*hopt1(j)*excitonvec(k,i)*conjg(hopt2(k)))

		end do
			end do

		activity(i)=actaux

	
	
		actaux=0.0


	end do



end subroutine dielbse


! from bse_q_optics.F90 (a procedure of the module bse_q_optics: it needs its types and private routines)
subroutine rmn_r0_block(data,r0,ok,message)

	! Extract the full R=0 block of the r-matrix as a (3,num_wann,num_wann)
	! complex array.  The diagonal elements equal the Wannier centres; off-diagonal
	! elements are the position matrix elements between distinct Wannier functions.
	! Used by center_phase_gradient_correction to compute the first-order kernel.

	type(rmn_data),intent(in) :: data
	complex,dimension(:,:,:),intent(out) :: r0
	logical,intent(out) :: ok
	character(len=*),intent(out) :: message

	integer :: ir,irzero

	ok=.false.
	message=''
	r0=cmplx(0.0,0.0)

	if (.not. allocated(data%rvec) .or. .not. allocated(data%rmn) .or. &
		data%num_wann <= 0 .or. data%nrpts <= 0) then
		message='Wannier90 r-matrix table has not been initialized'
		return
	end if
	if (size(r0,1) /= 3 .or. size(r0,2) /= data%num_wann .or. &
		size(r0,3) /= data%num_wann) then
		message='Incompatible output dimensions for R=0 r-matrix block'
		return
	end if

	irzero=0
	do ir=1,data%nrpts
		if (all(data%rvec(:,ir) == 0)) then
			if (irzero /= 0) then
				message='Wannier90 r-matrix table contains duplicate R=0 blocks'
				return
			end if
			irzero=ir
		end if
	end do
	if (irzero == 0) then
		message='Wannier90 r-matrix table has no R=0 block'
		return
	end if

	r0=data%rmn(:,:,:,irzero)
	ok=.true.

end subroutine rmn_r0_block


! from dos_subs.F90
subroutine lcount(w90basis,autovetor,dcont,pcont)

	implicit none

	integer :: i

	integer :: w90basis,wbasisaux
	complex,dimension(w90basis) :: autovetor

	real :: dcont,pcont

	dcont = 0.0
	pcont = 0.0

	wbasisaux=w90basis/2

	do i=1,5

		dcont=dcont+REAL(autovetor(i)*conjg(autovetor(i)))
		dcont=dcont+REAL(autovetor(wbasisaux+i)*conjg(autovetor(wbasisaux+i)))

	end do

	do i=1,6

		pcont=pcont+REAL(autovetor(5+i)*conjg(autovetor(5+i)))
		pcont=pcont+REAL(autovetor(wbasisaux+5+i)*conjg(autovetor(wbasisaux+5+i)))

	end do



end subroutine lcount


! from general_subs.F90
subroutine quantumnumbers(w90basis,ngkpt,nc,nv,nocpk,nocpq,stt)

	integer :: ngkpt,nc,nv,w90basis
	integer,dimension(ngkpt) :: nocpk,nocpq
	integer,dimension(ngkpt*nc*nv,4) :: stt

	integer :: i,c,v

	integer :: counter, ncaux,nvaux


	counter=1

	do i=1,ngkpt

	ncaux=(nocpq(i)+1)+nc-1

	nvaux=nocpk(i)-nv+1


				if (nv .gt. nocpk(i)) then

					write(*,*) "Number of valence states higher then ocuppied states"
					STOP

				else if (nc .gt. (w90basis-nocpq(i))) then

					write(*,*) "Number of conduction states higher then unocuppied states"
					STOP

				else 

					continue
					
				end if


		do c=(nocpq(i)+1),ncaux


			do v=nvaux,nocpk(i)



				stt(counter,1) = counter !numero do estado

				stt(counter,2) = v   !numero da banda da valencia

				stt(counter,3) = c   !numero da banda da condução

				stt(counter,4) = i   !numero do ponto k no grid

				counter=counter+1
 			

			end do



		end do



	end do


end subroutine quantumnumbers


! from general_subs.F90
subroutine sandwich_average(w90basis,lvec,hma,hmb,rvec,res)

	implicit none

	integer :: w90basis,i,j
	complex,dimension(w90basis) :: lvec,rvec
	complex,dimension(w90basis,w90basis) :: hma,hmb
	complex :: res,aux

	! Evaluate conjg(lvec)^T [(hma + hmb) / 2] rvec directly.  Passing
	! 0.5*(hma+hmb) to sandwich creates a full w90basis-by-w90basis
	! compiler temporary for every BSE Hamiltonian element.
	res = 0.0
	do i=1,w90basis
		aux = 0.0
		do j=1,w90basis
			aux = aux + 0.5*(hma(i,j)+hmb(i,j))*rvec(j)
		end do
		res = res + conjg(lvec(i))*aux
	end do

end subroutine sandwich_average


! from general_subs.F90
subroutine alat(systype,rlat,a0)

	character(len=2) :: systype
	real,dimension(3,3) :: rlat
	real :: a0

	real,dimension(3) :: vsize

	vsize(1)=sqrt(rlat(1,1)**2+rlat(1,2)**2+rlat(1,3)**2)
	vsize(2)=sqrt(rlat(2,1)**2+rlat(2,2)**2+rlat(2,3)**2)
	vsize(3)=sqrt(rlat(3,1)**2+rlat(3,2)**2+rlat(3,3)**2)


	if (systype .eq. "2D") then

		a0 = 0.5*(vsize(1)+vsize(2))
	else
		a0 = (1.0/3.0)*(vsize(1)+vsize(2)+vsize(3))

	end if
	

end subroutine alat


! from general_subs.F90
subroutine modvecq(q,modq) !subrotina que calcula o módulo do vetor q

	implicit none

	real, dimension(4) :: q
	real:: modq


	modq=sqrt((q(2))**2 + (q(3))**2 + (q(4))**2)


end subroutine modvecq


! from general_subs.F90
subroutine nelec4(nedos,efermi,en,tdos,neletrons) !simpson 3/8 - integral dos

	implicit none

	integer :: nedos,ifermi,i
	real,dimension(nedos) :: en,tdos

	real :: neletrons,hv
	real :: dx

	real :: flag1,efermi


	dx=abs(en(2)-en(1))

	neletrons=0
	
	do i=1,nedos/3
	
	flag1= (tdos(3*i-2)*hv(en(3*i-2),efermi))+3.0*(tdos(3*i-1)*hv(en(3*i-1),efermi))&
              +3.0*(tdos(3*i)*hv(en(3*i),efermi))+(tdos(3*i+1)*hv(en(3*i+1),efermi))
		
		neletrons=neletrons+flag1
	
		!write(*,*) "progresso:",i,"/",npassos

	end do
	
		neletrons=3.0*(dx/8.)*neletrons


end subroutine nelec4


! from general_subs.F90
!subrotina pra interpolação
subroutine interp1D(ndim,b,a,vec,x,res)

	implicit none

	integer :: a,b
	integer :: ndim,i,iaux
	real,dimension(ndim,b) :: vec
	real :: x,res

	do i=1,ndim

		if (x .le. vec(i,1)) then

			iaux=i

			go to 105
		else
			continue
		end if

	end do

105 continue
        
	res= vec(iaux-1,a) + (x-vec(iaux-1,1))*((vec(iaux,a)-vec(iaux-1,a))/(vec(iaux,1)-vec(iaux-1,1)))

end subroutine interp1D


! from hamiltonians.F90
subroutine fermilvl(w90basis,efermi,fermimt)

	implicit none

	integer :: w90basis,i
	real :: efermi
	complex,dimension(w90basis,w90basis) :: fermimt

	fermimt = cmplx(0.0,0.0)

	do i=1,w90basis

		fermimt(i,i) = cmplx(-efermi,0.0)

	end do


end subroutine fermilvl


! from mhkpack_subs.F90
subroutine monhkhorst_pack_adp(n1,n2,n3,shift,rlat1,rlat2,rlat3,kpt)

	implicit none
	
	integer :: n1,n2,n3
	real,dimension(3) :: shift,kshift
	real,dimension(3) :: rlat1,rlat2,rlat3
	real,dimension(n1*n2*n3,3) :: kpt

	integer :: i,j,k, counter
	real,dimension(3) :: blat1,blat2,blat3
	
	real :: n1aux,n2aux,n3aux

	call recvec(rlat1,rlat2,rlat3,blat1,blat2,blat3)

	counter = 1

	kshift(1) = blat1(1)*shift(1)+blat2(1)*shift(2)+blat3(1)*shift(3) 
	kshift(2) = blat1(2)*shift(1)+blat2(2)*shift(2)+blat3(2)*shift(3)
	kshift(3) = blat1(3)*shift(1)+blat2(3)*shift(2)+blat3(3)*shift(3)

	do i=0,n1-1
	
		n1aux = -0.5 + (1.0)/(real(n1))*(real(i))
		
	 do j=0,n2-1
	  
	  	n2aux = -0.5 + (1.0)/(real(n2))*(real(j))
	 
	  do k=0,n3-1

	  	n3aux = -0.5 + (1.0)/(real(n3))*(real(k))

	    kpt(counter,1) = (blat1(1)/real(n1))*(real(n1aux))+(blat2(1)/real(n2))*(real(n2aux))&
			     +(blat3(1)/real(n3))*(real(n3aux))+kshift(1)

	    kpt(counter,2) = (blat1(2)/real(n1))*(real(n1aux))+(blat2(2)/real(n2))*(real(n2aux))&
			     +(blat3(2)/real(n3))*(real(n3aux))+kshift(2)

	    kpt(counter,3) =(blat1(3)/real(n1))*(real(n1aux))+(blat2(3)/real(n2))*(real(n2aux))&
			     +(blat3(3)/real(n3))*(real(n3aux))+kshift(3)	
   
	    counter = counter+1

	  end do
	 end do
	end do

end subroutine monhkhorst_pack_adp
