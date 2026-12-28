function wk(sysdim,ngrid,rlat)

	implicit none
	character(len=5) :: sysdim
	integer,dimension(3) :: ngrid
	real,parameter:: pi=acos(-1.)
	real,dimension(3,3) :: rlat,blat
	real :: nk,wk
	real :: vbz
	real :: aux
	
	nk = ngrid(1)*ngrid(2)*ngrid(3)
	!call recvec(rlat(1,:),rlat(2,:),rlat(3,:),blat(1,:),blat(2,:),blat(3,:))
	
	select case (sysdim)
	
	case("3D")
	
	 call vcell3D(rlat,vbz)
	 aux = pi!(2.0*pi)*(2.0*pi)*(2.0*pi)  
	 wk = 1.0/(nk*vbz*aux)	
	
	case("2D")
	
	 call vcell2D(rlat,vbz)
	 aux = (2.0*pi)*(2.0*pi)
	 wk = 1.0/(nk*vbz*aux)	
	
	case("1D")
	
	 vbz = rlat(1,1)
	 aux = 2.0*pi
	 wk = 1.0/(nk*vbz*aux)	
	
	case default

	 call vcell3D(rlat,vbz)	
	 aux = (2.0*pi)*(2.0*pi)
	 wk = 1.0/(aux)	
	 
		!write(*,*) "Wrong value for system dimension"
		!STOP
	
	end select


end function

!potencial 3D tradicional

function vcoulgw(kpt1,kpt2,rlat,ngrid,tolr)

	implicit none

	real,parameter :: cic= (0.0904756)*10**(3) !constante da interação coulombiana (e^2/2 e0)
	real,parameter:: pi=acos(-1.)

	integer,dimension(3) :: ngrid
	real,dimension(3) :: kpt1,kpt2
	real,dimension(3,3) :: rlat
	real,dimension(3) :: ediel

	real :: modk,ed,tolr,vbz,vc
	real :: vcoulgw
	real :: vbz2,qc,nq

	call modvec(kpt1,kpt2,modk)
	call vcell3D(rlat,vc)

	ed = 1.0

	!vbz= 1./((ngrid(1)*ngrid(2)*ngrid(3))*(vc))
	 vbz = 1.0
	 
	 nq = real(ngrid(1)*ngrid(2)*ngrid(3))
	 qc = ((6.0*pi*pi)/(vc*nq))**(2/3)
	 
	 
	if (modk .lt. tolr) then

		vcoulgw = 0.0
	else 

		vcoulgw = vbz*(cic/ed)*(1.0/(modk*modk))
	end if

end function 

!potencial 3D considerando ambiente dielétrico

function v3dielgw(kpt1,kpt2,ediel,rlat,ngrid,tolr)

	implicit none

	real,parameter :: cic= (0.0904756)*10**(3) !constante da interação coulombiana (e^2/2 e0)
	real,parameter:: pi=acos(-1.)

	integer,dimension(3) :: ngrid
	real,dimension(3) :: kpt1,kpt2
	real,dimension(3,3) :: rlat
	real :: tolr
	real,dimension(3) :: ediel

	real :: modk,ed,vbz,vc
	real :: v3dielgw

	call modvec(kpt1,kpt2,modk)
	!call vcell3D(rlat,vc)

	ed = ediel(2)

	!vbz= 1./((ngrid(1)*ngrid(2)*ngrid(3))*(vc))
	vbz = 1.0
	if (modk .lt. tolr) then

		v3dielgw = 0.0
	else 

		v3dielgw = vbz*(cic/ed)*(1.0/(modk*modk))
	end if



end function 

!potencial 3D truncado

function vcoulgwt(kpt1, kpt2, rlat, ngrid, tolr)

    implicit none

    real, parameter :: cic = 0.0904756e3
    real, parameter :: pi  = acos(-1.0)

    real, parameter :: alpha_core = 1.50

    integer, dimension(3) :: ngrid

    real, dimension(3)   :: kpt1, kpt2
    real, dimension(3,3) :: rlat

    real :: modk
    real :: ed
    real :: tolr
    real :: vc
    real :: nq

    real :: qc
    real :: qc2
    real :: qreg
    real :: qreg2

    real :: x
    real :: x2
    real :: shape

    real :: vcoulgwt

    call modvec(kpt1, kpt2, modk)
    call vcell3D(rlat, vc)

    ed = 1.0

    nq = real(ngrid(1)) * real(ngrid(2)) * real(ngrid(3))

    qc2 = ((6.0*pi*pi)/(vc*nq))**(2.0/3.0)
    qc  = sqrt(qc2)

    qreg  = alpha_core * qc
    qreg2 = qreg * qreg

    if (modk < qreg) then

        x  = modk / qreg
        x2 = x * x


        shape = 12.0                             &
              - 30.0 * x2                       &
              + 28.0 * x2 * x2                  &
              -  9.0 * x2 * x2 * x2

        vcoulgwt = (cic/ed) * shape / qreg2

    else

        vcoulgwt = (cic/ed) / (modk * modk)

    end if

end function vcoulgwt

function vcoulgwt2(kpt1, kpt2, rlat, ngrid, tolr)

    implicit none

    real, parameter :: cic = 0.0904756e3
    real, parameter :: pi  = acos(-1.0)

    integer, dimension(3) :: ngrid

    real, dimension(3)   :: kpt1, kpt2
    real, dimension(3,3) :: rlat

    real :: modk
    real :: ed
    real :: tolr
    real :: vc
    real :: vbz
    real :: nq

    real :: qc
    real :: qc2
    real :: x
    real :: x2
    real :: invx2
    real :: logterm
    real :: gfun

    real :: vcoulgwt2

    call modvec(kpt1, kpt2, modk)
    call vcell3D(rlat, vc)

    ed  = 1.0
    vbz = 1.0

    nq = real(ngrid(1)) * real(ngrid(2)) * real(ngrid(3))

    qc2 = ((6.0*pi*pi)/(vc*nq))**(2.0/3.0)
    qc  = sqrt(qc2)

    if (modk <= tolr) then

        gfun = 3.0

    else

        x = modk / qc

        if (x < 1.0e-3) then

            ! Small-x expansion:
            !
            ! g(x) = 3 - x^2 - x^4/5 - 3*x^6/35 + ...
            x2 = x*x

            gfun = 3.0                          &
                 - x2                           &
                 - (1.0/5.0)*x2*x2              &
                 - (3.0/35.0)*x2*x2*x2

        else if (abs(x - 1.0) < 1.0e-5) then

            gfun = 1.5

        else if (x > 3.0) then

            invx2 = 1.0/(x*x)

            gfun = invx2 * (                         &
                     1.0                             &
                   + (1.0/5.0)*invx2                &
                   + (3.0/35.0)*invx2*invx2          &
                   + (1.0/21.0)*invx2*invx2*invx2 )

        else

            logterm = log(abs((1.0 + x)/(1.0 - x)))

            gfun = 1.5 * (                           &
                     1.0                             &
                   + ((1.0 - x*x)/(2.0*x))*logterm )

        end if

    end if

    vcoulgwt2 = vbz * (cic/ed) * gfun / qc2

end function vcoulgwt2



function v3davggw(kpt1,kpt2,ngrid,rlat,tolr)

    implicit none

    real,parameter :: cic=(0.0904756)*10**3
    real,dimension(3) :: kpt1,kpt2
    real,dimension(3,3) :: rlat
    integer,dimension(3) :: ngrid
    real :: tolr,modk,v3davggw
    real :: vc
    real(kind=8) :: vbz8,factor8,value8
    real(kind=8) :: v3davg_cellgw

    logical,save :: cache_valid=.false.
    integer,dimension(3),save :: cached_ngrid=(/0,0,0/)
    real,dimension(3,3),save :: cached_rlat=0.0
    real(kind=8),save :: cached_value=0.0d0

    call vcell3D(rlat,vc)
    call modvec(kpt1,kpt2,modk)
    
    !write(*,*) ngrid

    ! Form the mesh-size product in double precision to avoid integer overflow
    ! before conversion to real.
    vbz8=1.0d0!/(dble(ngrid(1))*dble(ngrid(2))*dble(ngrid(3))*dble(vc))
    factor8=1.0d0

    ! <= also handles the exact q=0 point if tolr is zero.
    if (modk .le. tolr) then
        !$omp critical (v3davg_cache)
        if (.not. cache_valid) then
            cached_value=v3davg_cellgw(ngrid,rlat)
            cached_ngrid=ngrid
            cached_rlat=rlat
            cache_valid=.true.
        else if (any(cached_ngrid .ne. ngrid) .or. any(cached_rlat .ne. rlat)) then
            cached_value=v3davg_cellgw(ngrid,rlat)
            cached_ngrid=ngrid
            cached_rlat=rlat
        end if
        value8=cached_value
        !$omp end critical (v3davg_cache)

    else
        value8=vbz8*dble(cic)*factor8/(dble(modk)*dble(modk))
    end if

    v3davggw=real(value8)

end function v3davggw

real(kind=8) function v3davg_cellgw(ngrid,rlat)

    implicit none

    integer,dimension(3) :: ngrid
    real,dimension(3,3) :: rlat

    integer,parameter :: nq=16
    real(kind=8),parameter,dimension(nq) :: xg=(/ &
        -0.989400934991650d0,-0.944575023073233d0,-0.865631202387832d0, &
        -0.755404408355003d0,-0.617876244402644d0,-0.458016777657227d0, &
        -0.281603550779259d0,-0.095012509837637d0, 0.095012509837637d0, &
         0.281603550779259d0, 0.458016777657227d0, 0.617876244402644d0, &
         0.755404408355003d0, 0.865631202387832d0, 0.944575023073233d0, &
         0.989400934991650d0 /)
    real(kind=8),parameter,dimension(nq) :: wg=(/ &
        0.027152459411754d0,0.062253523938648d0,0.095158511682493d0, &
        0.124628971255534d0,0.149595988816577d0,0.169156519395003d0, &
        0.182603415044924d0,0.189450610455069d0,0.189450610455069d0, &
        0.182603415044924d0,0.169156519395003d0,0.149595988816577d0, &
        0.124628971255534d0,0.095158511682493d0,0.062253523938648d0, &
        0.027152459411754d0 /)

    real(kind=8),parameter :: pi=acos(-1.0d0)
    real(kind=8),parameter :: cic=(0.0904756d0)*10.0d0**3
    real(kind=8),dimension(3) :: a1,a2,a3
    real(kind=8),dimension(3) :: cross23,cross31,cross12
    real(kind=8),dimension(3) :: b1,b2,b3,dq1,dq2,dq3
    real(kind=8),dimension(3,8) :: vertex
    integer,dimension(4,6) :: face
    real(kind=8),dimension(3) :: va,vb,vc,crossbc,direction
    real(kind=8) :: volume,cell_volume
    real(kind=8) :: integral,jacobian,t,r,wt,wr
    real(kind=8) :: direction_norm2,avg_kernel,grid_size
    integer :: iface,itri,j,k
    
    !ngrid(1) = 44
    !ngrid(2) = 44
    !ngrid(3) = 1

    if (any(ngrid .le. 0)) then
        write(*,*) 'ERROR in v3davg_cell: ngrid must be positive: ',ngrid
        stop
    end if

    a1=dble(rlat(1,:))
    a2=dble(rlat(2,:))
    a3=dble(rlat(3,:))

    cross23(1)=a2(2)*a3(3)-a2(3)*a3(2)
    cross23(2)=a2(3)*a3(1)-a2(1)*a3(3)
    cross23(3)=a2(1)*a3(2)-a2(2)*a3(1)
    volume=a1(1)*cross23(1)+a1(2)*cross23(2)+a1(3)*cross23(3)

    if (abs(volume) .le. tiny(1.0d0)) then
        write(*,*) 'ERROR in v3davg_cell: singular real-space lattice; volume=',volume
        stop
    end if

    cross31(1)=a3(2)*a1(3)-a3(3)*a1(2)
    cross31(2)=a3(3)*a1(1)-a3(1)*a1(3)
    cross31(3)=a3(1)*a1(2)-a3(2)*a1(1)

    cross12(1)=a1(2)*a2(3)-a1(3)*a2(2)
    cross12(2)=a1(3)*a2(1)-a1(1)*a2(3)
    cross12(3)=a1(1)*a2(2)-a1(2)*a2(1)

    b1=(2.0d0*pi/volume)*cross23
    b2=(2.0d0*pi/volume)*cross31
    b3=(2.0d0*pi/volume)*cross12

    dq1=b1/dble(ngrid(1))
    dq2=b2/dble(ngrid(2))
    dq3=b3/dble(ngrid(3))

    vertex(:,1)= 0.5d0*( dq1+dq2+dq3)
    vertex(:,2)= 0.5d0*( dq1+dq2-dq3)
    vertex(:,3)= 0.5d0*( dq1-dq2-dq3)
    vertex(:,4)= 0.5d0*( dq1-dq2+dq3)
    vertex(:,5)= 0.5d0*(-dq1+dq2+dq3)
    vertex(:,6)= 0.5d0*(-dq1+dq2-dq3)
    vertex(:,7)=-0.5d0*( dq1+dq2+dq3)
    vertex(:,8)= 0.5d0*(-dq1-dq2+dq3)

    face(:,1)=(/1,2,3,4/) ! +dq1 face
    face(:,2)=(/5,6,7,8/) ! -dq1 face
    face(:,3)=(/1,5,6,2/) ! +dq2 face
    face(:,4)=(/4,3,7,8/) ! -dq2 face
    face(:,5)=(/1,4,8,5/) ! +dq3 face
    face(:,6)=(/2,6,7,3/) ! -dq3 face

    crossbc(1)=dq2(2)*dq3(3)-dq2(3)*dq3(2)
    crossbc(2)=dq2(3)*dq3(1)-dq2(1)*dq3(3)
    crossbc(3)=dq2(1)*dq3(2)-dq2(2)*dq3(1)
    cell_volume=abs(dq1(1)*crossbc(1)+dq1(2)*crossbc(2)+dq1(3)*crossbc(3))

    if (cell_volume .le. tiny(1.0d0)) then
        write(*,*) 'ERROR in v3davg_cell: singular reciprocal sampling cell; volume=',cell_volume
        stop
    end if

    integral=0.0d0

    do iface=1,6
        do itri=1,2

            if (itri .eq. 1) then
                va=vertex(:,face(1,iface))
                vb=vertex(:,face(2,iface))
                vc=vertex(:,face(3,iface))
            else
                va=vertex(:,face(1,iface))
                vb=vertex(:,face(3,iface))
                vc=vertex(:,face(4,iface))
            end if

            crossbc(1)=vb(2)*vc(3)-vb(3)*vc(2)
            crossbc(2)=vb(3)*vc(1)-vb(1)*vc(3)
            crossbc(3)=vb(1)*vc(2)-vb(2)*vc(1)
            jacobian=abs(va(1)*crossbc(1)+va(2)*crossbc(2)+va(3)*crossbc(3))

            do j=1,nq
                t=0.5d0*(xg(j)+1.0d0)
                wt=0.5d0*wg(j)

                do k=1,nq
                    r=0.5d0*(xg(k)+1.0d0)
                    wr=0.5d0*wg(k)

                    direction=(1.0d0-t)*va+t*((1.0d0-r)*vb+r*vc)
                    direction_norm2=sum(direction*direction)

                    if (direction_norm2 .le. tiny(1.0d0)) then
                        write(*,*) 'ERROR in v3davg_cell: zero Duffy direction.'
                        write(*,*) 'iface,itri,t,r=',iface,itri,t,r
                        stop
                    end if

                    ! The integration over s is exactly unity after the
                    ! analytical cancellation of s^2 between Jacobian and 1/q^2.
                    integral=integral+wt*wr*jacobian*t/direction_norm2

                end do
            end do

        end do
    end do

    avg_kernel=integral/cell_volume
    grid_size=dble(ngrid(1))*dble(ngrid(2))*dble(ngrid(3))

    v3davg_cellgw=cic*avg_kernel!/(grid_size*abs(volume))

end function v3davg_cellgw
