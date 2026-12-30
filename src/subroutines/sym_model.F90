module sym_model
	! Common model preparation for the optical BSE and wtb_symmetry.x. Lattice vectors are
	! rows of A. W, t and L are fractional, R is Cartesian and F = W^(-T) acts on k.
	use input_variables
	use hamiltonian_input_variables
	use bse_symmetry
	use sym_spglib
	use sym_orbitals
	use basis_set_subs, only: basis_t, basis_set_read
	use sym_irreps
	use bse_q_optics, only: rmn_data, rmn_read, rmn_destroy
	use bse_formfactor, only: ff_data, ff_read, ff_setup_check
	use bse_realbasis, only: rb_tr_rep
	use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef MPI
	use mpi
#endif
	implicit none
	private
	public :: sym_validate,sym_prepare,sym_centres,sym_state,sym_fail,sym_note,sym_share,sym_open_log,sym_advice
	integer,parameter :: mx=48, eye(3,3)=reshape([1,0,0,0,1,0,0,0,1],[3,3])
	real(8),parameter :: pi=acos(-1.d0)
	real,allocatable :: sym_centres(:,:)
	integer :: logunit=6

	type operation
		integer :: w(3,3)=0,f(3,3)=0
		real(8) :: r(3,3)=0,t(3)=0,res=0,dev(3)=0
		integer,allocatable :: perm(:),off(:,:)
		type(so_atomblock),allocatable :: block(:)
		logical :: mesh=.true.,kernel=.true.,structure=.true.
	end type
	type sym_state
		type(so_basis) :: basis
		type(operation),allocatable :: op(:)
		type(si_group) :: ir
		real(8) :: lat(3,3)
		integer :: n=0, ids(mx)=0, ntrans=1
		integer,allocatable :: km(:,:),kg(:,:,:),partner(:),little(:),seeds(:),grey(:)
		logical :: tr=.false.,bad_position=.false.
	end type
	type images
		integer :: nr=0
		integer,allocatable :: key(:,:)
		complex(8),allocatable :: a(:,:,:,:) ! orbital, orbital, H/S/[x,y,z], image
	end type
contains

	subroutine sym_open_log(u)
		integer,intent(in) :: u
		logunit=u
	end subroutine

	subroutine sym_note(msg)
		character(*),intent(in) :: msg
		write(6,'(a)') trim(msg)
		if (logunit/=6) write(logunit,'(a)') trim(msg)
	end subroutine

	! The Hamiltonian of the input was refused (or some of its operations were) because it is not symmetric enough: how to
	! symmetrize it. dev: the deviation (eV); tr: of time reversal, otherwise of the space group.
	subroutine sym_advice(dev,tr)
		real(8),intent(in) :: dev
		logical,intent(in) :: tr
		character(24) :: value
		character(600) :: command
		write(value,'(es9.2)') dev
		call sym_note('WARNING: the Hamiltonian of PARAMS_FILE= does not have the '//trim(merge('time-reversal symmetry ', &
			'symmetry of the crystal',tr))//': deviation of '//trim(adjustl(value))//' eV.')
		if (dev<=bse_sym_htol) then
			call sym_note(' This is small, as the numerical noise of a DFT calculation. To symmetrize the Hamiltonian:')
		else
			call sym_note(' This is above BSE_SYM_HTOL= and may be real, not noise: a magnetic system, a distorted structure, orbitals')
			call sym_note(' in another order than BASIS_SET= or an arbitrary Wannier gauge. Symmetrize only if the symmetry should be')
			call sym_note(' there, otherwise the physics changes: use BSE_SYM= NONE and BSE_REAL= F instead. To symmetrize:')
		end if
		if (dft=='W') then
			call sym_note(' - a new PARAMS_FILE= (Python with numpy and spglib), written in the folder sym; the .chk and .amn files of the')
			call sym_note('   Wannier90 run have to be in the folder of the old one, which is kept:')
			call sym_note('     python3 wtb_symmetrize.py '//trim(folder(params))//' --tb '//trim(name(params))//' --basis '// &
				trim(name(basisset))//trim(merge(' --seed SEED_UP --down SEED_DN','                              ',systype=='SP'))//' --tr')
			if (systype=='SP') then
				call sym_note('   (the seednames of the spin-up and spin-down runs). The other input files stay the same.')
			else
				call sym_note('   (without --tr for a magnetic system). The other input files stay the same.')
			end if
			flush(6)
			return
		else if (dft/='S') then
			call sym_note(' the tools of WanTiBEXOS symmetrize only DFT= S and DFT= W models; use BSE_SYM= NONE and BSE_REAL= F with this one.')
			flush(6)
			return
		end if
		if (tr.and.dev<=bse_sym_htol.and..not.bse_sym_average.and.(bse_sym=='TR'.or.bse_sym=='NONE')) &
			call sym_note(' - in this run only: add BSE_SYM_AVERAGE= T to the input; or')
		call sym_note(' - new input files (Python with numpy and spglib), written in the folder sym:')
		command='python3 wtb_symmetrize.py '//trim(folder(params))//' --tb '//trim(name(params))//' --basis '//trim(name(basisset))
		if (len_trim(bsecenterfile)>0) command=trim(command)//' --rmatrix '//trim(name(bsecenterfile))
		if (bseff) command=trim(command)//' --ff '//trim(name(bsefffile))
		call sym_note('     '//trim(command)//' --tr')
		call sym_note('   (without --tr for a magnetic system). The files have to be in one folder. Then use all the files of sym')
		call sym_note('   in PARAMS_FILE=, BASIS_SET= and the others: the positions are adjusted together with the Hamiltonian.')
		flush(6)
	contains
		function folder(path) result(d)
			character(*),intent(in) :: path
			character(len(path)) :: d
			integer :: i
			i=index(path,'/',back=.true.)
			d='.'
			if (i>1) d=path(:i-1)
			if (i==1) d='/'
		end function
		function name(path) result(d)
			character(*),intent(in) :: path
			character(len(path)) :: d
			d=path(index(path,'/',back=.true.)+1:)
		end function
	end subroutine

	subroutine sym_fail(msg)
		character(*),intent(in) :: msg
#ifdef MPI
		logical :: started
		integer :: ierr
#endif
		call sym_note('BSE_SYM refused: '//trim(msg))
		flush(6)
		if (logunit/=6) flush(logunit)
#ifdef MPI
		call MPI_Initialized(started,ierr)
		if (started) call MPI_Abort(MPI_COMM_WORLD,1,ierr)
#endif
		stop 1
	end subroutine

	subroutine upper(s)
		character(*),intent(inout) :: s
		integer :: i,c
		do i=1,len_trim(s)
			c=iachar(s(i:i))
			if (c>=97.and.c<=122) s(i:i)=achar(c-32)
		end do
	end subroutine

	subroutine sym_validate(standalone)
		logical,intent(in) :: standalone
#if defined(MPI) && defined(ELPA)
		integer :: nproc,ierr
#endif
		call upper(bse_sym)
		call upper(bse_sym_check)
		select case (bse_sym_check)
		case ('TRUE','.TRUE.')
			bse_sym_check='T'
		case ('FALSE','.FALSE.')
			bse_sym_check='F'
		case ('T','F','FULL')
		case default
			call sym_fail('BSE_SYM_CHECK must be F, T or FULL')
		end select
		select case (bse_sym)
		case ('TR')
			bse_real=.true.
		case ('NONE','PG','ALL')
		case default
			call sym_fail('BSE_SYM must be NONE, TR, PG or ALL')
		end select
		if (bse_sym_check/='F'.and.(bse_sym=='NONE'.or.bse_sym=='TR')) bse_sym='PG'
		if (bse_sym=='PG'.and.bse_real) bse_sym='ALL'
		if (bse_sym/='PG'.and.bse_sym/='ALL'.and..not.bse_sym_average) return
		if (dft/='S') call sym_fail('requires DFT=S')
		if (temp/=0) call sym_fail('TEMP must be zero')
		if (bsekpath) call sym_fail('BSE_BND (q path) is unsupported')
		if (bsehamwrite.or.bsehamread) call sym_fail('BSE_HAM_SAVE / BSE_HAM_READ are unsupported')
		if (len_trim(bse_eph_file)>0) call sym_fail('BSE_EPH_FILE is unsupported')
		if (exc/=0) call sym_fail('SPIN_EXC must be zero')
		if (tpv_layers>1) call sym_fail('TPV_LAYERS must be 1')
		if (bsecentgrad) call sym_fail('BSE_CENTER_GRAD is unsupported for DFT=S')
		if (bseffexch.and..not.bseff) call sym_fail('BSE_FF_EXCHANGE requires BSE_FF')
		if (bseff.and.bse_qfold>1) call sym_fail('BSE_QFOLD > 1 requires BSE_FF=F')
		if (any(ngrid<=0).or.min(nv,nc)<1.or.nthreads<1) call sym_fail('invalid mesh, band count or thread count')
		if (.not.all(ieee_is_finite([bse_sym_tol,bse_sym_htol])).or.min(bse_sym_tol,bse_sym_htol)<=0) &
			call sym_fail('BSE_SYM_TOL and BSE_SYM_HTOL must be finite and positive')
		if (meshtype=='MKH') call validate_mesh()
		if (bse_sym_average.and.(bse_sym=='PG'.or.bse_sym=='ALL')) call sym_fail('use BSE_SYM_AVERAGE with NONE or TR')
		if (.not.standalone.and..not.bse_sym_average.and.bse_sym_check=='F') then
			if (.not.bse) call sym_fail(trim(bse_sym)//' requires BSE=T')
			select case (bsealgo)
			case ('cheev','cheevd','cheevr','cheevx')
			case ('elpa','elpa1','elpa2')
#if !defined(MPI) || !defined(ELPA)
				call sym_fail(trim(bse_sym)//' requires an MPI build with ELPA support for '//trim(bsealgo))
#else
				call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
				if (nproc<2) call sym_fail(trim(bsealgo)//' requires an MPI run with at least two ranks')
#endif
			case default
				call sym_fail(trim(bse_sym)//' requires BSE_ALGO= cheev, cheevd, cheevr, cheevx, elpa1 or elpa2')
			end select
			if (bsewf.and.(excwf0<1.or.excwff<excwf0)) call sym_fail('invalid EXC_WF_I or EXC_WF_F')
		end if
		if (.not.standalone.and.bse_sym_average.and..not.bse) call sym_fail('BSE_SYM_AVERAGE needs BSE=T')
	end subroutine

	subroutine validate_mesh()
		real(8) :: x(3)
		if (any(ngrid<1).or..not.all(ieee_is_finite(mshift))) call sym_fail('C5: invalid mesh or shift')
		if (product(dble(ngrid))*nv*nc>huge(1)) call sym_fail('transition count exceeds the integer range')
		x=2.d0*ngrid*dble(mshift)
		if ((bse_sym=='ALL'.or.bse_real).and.maxval(abs(x-anint(x)))>1.d-5) &
			call sym_fail('C5: ALL and TR require a mesh symmetric under k -> -k')
	end subroutine

	subroutine read_basis(b)
		type(so_basis),intent(out) :: b
		type(basis_t) :: bs
		character(600) :: msg
		logical :: ok,soc
		soc=systype=='SOC'.or.systype=='NC'
		if (.not.soc.and.systype/='NP') call sym_fail('C2: magnetic models are unsupported')
		call basis_set_read(basisset,w90basis,systype,bs)
		call so_basis_build(w90basis,soc,dble(bs%pos),bs%spname(bs%species),bs%l,bs%m,bs%spin,1.d-6,b,ok,msg)
		if (.not.ok) call sym_fail('C2: '//msg)
	end subroutine

	! Match unwrapped positions. Refine t by the common mean so that a small distortion
	! does not make the answer depend on the atom chosen as a reference.
	subroutine match_op(o,b,x,lat,ok)
		type(operation),intent(inout) :: o
		type(so_basis),intent(in) :: b
		real(8),intent(in) :: x(:,:),lat(3,3)
		logical,intent(out) :: ok
		integer :: i,j,na,p(3)
		real(8) :: d(3),dist,best,t(3)
		real(8),allocatable :: ts(:,:)
		na=b%natom
		! trial=blank does not free the components with the flang of AOCC 5.0
		if (allocated(o%perm)) deallocate(o%perm,o%off)
		allocate(o%perm(na),o%off(3,na),ts(3,na))
		ok=.false.
		do i=1,na
			best=huge(1.d0)
			do j=1,na
				if (.not.so_same_kind(b,i,j)) cycle
				d=matmul(o%w,x(:,i))+o%t-x(:,j)
				p=nint(d)
				dist=norm2(matmul(d-p,lat))
				if (dist>=best) cycle
				o%perm(i)=j
				o%off(:,i)=p
				best=dist
			end do
			if (best>4*bse_sym_tol) return
			if (any(o%perm(1:i-1)==o%perm(i))) return
			ts(:,i)=x(:,o%perm(i))+o%off(:,i)-matmul(o%w,x(:,i))
		end do
		t=sum(ts,dim=2)/na
		p=floor(t+1.d-9)
		o%t=t-p
		o%off=o%off-spread(p,2,na)
		o%res=maxval(norm2(matmul(transpose(lat),ts-spread(t,2,na)),dim=1))
		o%structure=o%res<=bse_sym_tol
		ok=.true.
	end subroutine

	! Find all translations of each rotation. Sorting the rotations identically in both
	! backends keeps user-selected operation numbers stable.
	subroutine find_ops(s)
		type(sym_state),intent(inout) :: s
		type(sym_group) :: g
		type(operation),allocatable :: cand(:)
		type(operation) :: trial,blank ! operation() does not compile with gfortran 9
		integer :: na,ns,nlat,i,j,k,p,ng,nop,nfound,number,order(mx),cap
		integer,allocatable :: wi(:,:,:),types(:),site(:),perm(:,:),off(:,:,:),kind(:),num(:),first(:),last(:)
		real(8) :: inv(3,3),a(3,3),r(3,3)
		real(8),allocatable :: xy(:,:),t(:,:),sitepos(:,:)
		character(8),allocatable :: sp(:)
		logical :: ok
		character(500) :: msg,line
		character(20) :: symbol
		na=s%basis%natom
		a=transpose(s%lat)
		call sym_inv3(a,inv)
		xy=matmul(inv,s%basis%apos)
		allocate(types(na),sp(na))
		do i=1,na
			types(i)=i
			do j=1,i-1
				if (so_same_kind(s%basis,i,j)) types(i)=types(j)
			end do
			write(sp(i),'(i8)') types(i)
		end do
		cap=mx*na
		allocate(wi(3,3,cap),t(3,cap))
		if (ssg_available()) then
			call ssg_operations(s%lat,na,xy,types,bse_sym_tol,cap,nop,wi,t,number,symbol,ok,msg)
			if (.not.ok) call sym_fail('C1: '//msg)
			write(line,'(a,a,i0,a,i0)') 'C1 spglib ',trim(symbol)//' #',number,' operations ',nop
			call sym_note(line)
			do i=1,nop
				r=matmul(matmul(a,wi(:,:,i)),inv)
				if (any([(maxval(abs(r-g%rot(:,:,j)))<1.d-7,j=1,g%nop)])) cycle
				if (g%nop==mx) call sym_fail('C3: too many rotations')
				g%nop=g%nop+1
				g%rot(:,:,g%nop)=r
			end do
			call sym_finish(g,order)
		else
			call sym_find(s%lat,na,transpose(s%basis%apos),.true.,sp,types*0,.true.,xy(1,:)*0,.false., &
				bse_sym_tol,1.d-6,g,ns,site,perm,off,nfound,sitepos,kind,num,nlat)
			call sym_note('C1 built-in sym_find')
		end if
		ng=g%nop
		if (ng<1) call sym_fail('C1: no valid operations')
		allocate(cand(cap),first(ng),last(ng))
		k=0
		do i=1,ng
			first(i)=k+1
			do j=1,na
				if (types(j)/=types(1)) cycle
				trial=blank
				trial%r=g%rot(:,:,i)
				trial%w=nint(matmul(matmul(inv,trial%r),a))
				trial%t=xy(:,j)-matmul(trial%w,xy(:,1))
				if (ssg_available()) then
					do p=1,nop
						if (any(wi(:,:,p)/=trial%w)) cycle
						if (norm2(matmul(a,trial%t-t(:,p)-anint(trial%t-t(:,p))))<=4*bse_sym_tol) exit
					end do
					if (p>nop) cycle
					trial%t=t(:,p)
				end if
				call match_op(trial,s%basis,xy,s%lat,ok)
				if (.not.ok) cycle
				call sym_inv3(dble(trial%w),r)
				trial%f=nint(transpose(r))
				k=k+1
				cand(k)=trial
			end do
			last(i)=k
			if (last(i)<first(i)) call sym_fail('C1/C2: no orbital-compatible site permutation')
		end do
		s%ntrans=last(1)
		s%n=ng
		allocate(s%op(ng))
		if (.not.pick_reps(s,cand,first,last,1)) then
			! Inexact candidates can still contain a closed subgroup.
			do i=1,ng
				s%op(i)=cand(first(i))
			end do
		end if
		write(line,'(a,i0,a,i0,a,a,a,i0)') 'C2 sites ',na,' shells ',s%basis%nshell, &
			'  C3 structure ',trim(g%schoenflies),' pure translations ',s%ntrans
		call sym_note(line)
	end subroutine

	! Multiplication in the space group modulo translations of the input cell.
	logical function product_ok(a,b,c)
		type(operation),intent(in) :: a,b,c
		real(8) :: d(3)
		integer :: i
		product_ok=.false.
		if (any(matmul(a%w,b%w)/=c%w)) return
		d=a%t+matmul(a%w,b%t)-c%t
		if (maxval(abs(d-anint(d)))>1.d-6) return
		if (any(a%perm(b%perm)/=c%perm)) return
		do i=1,size(a%perm)
			if (any(a%off(:,b%perm(i))+matmul(a%w,b%off(:,i))/=c%off(:,i)+nint(d))) return
		end do
		product_ok=.true.
	end function

	recursive logical function pick_reps(s,cand,first,last,i) result(found)
		type(sym_state),intent(inout) :: s
		type(operation),intent(in) :: cand(:)
		integer,intent(in) :: first(:),last(:),i
		integer :: j,k,l,m
		logical :: valid
		found=i>s%n
		if (found) return
		do j=first(i),last(i)
			if (i==1.and.j/=1) exit
			s%op(i)=cand(j)
			valid=.true.
			outer: do k=1,i
				do l=1,i
					do m=1,i
						if (max(k,l,m)/=i) cycle
						if (any(matmul(s%op(k)%w,s%op(l)%w)/=s%op(m)%w)) cycle
						valid=product_ok(s%op(k),s%op(l),s%op(m))
						if (.not.valid) exit outer
					end do
				end do
			end do outer
			if (valid) found=pick_reps(s,cand,first,last,i+1)
			if (found) return
		end do
	end function

	! Integer-indexed union of H, S, r and their images. No truncation of operations
	! when the input omitted a translated block.
	integer function image(m,key,add) result(i)
		type(images),intent(inout) :: m
		integer,intent(in) :: key(3)
		logical,intent(in) :: add
		integer,allocatable :: tmp(:,:)
		do i=1,m%nr
			if (all(m%key(:,i)==key)) return
		end do
		i=0
		if (.not.add) return
		if (.not.allocated(m%key)) allocate(m%key(3,32))
		if (m%nr==size(m%key,2)) then
			allocate(tmp(3,2*m%nr))
			tmp(:,1:m%nr)=m%key
			call move_alloc(tmp,m%key)
		end if
		m%nr=m%nr+1
		i=m%nr
		m%key(:,i)=key
	end function

	subroutine allocate_images(m,nfield)
		type(images),intent(inout) :: m
		integer,intent(in) :: nfield
		integer :: io
		allocate(m%a(w90basis,w90basis,nfield,m%nr),stat=io)
		if (io/=0) call sym_fail('C4: cannot allocate image blocks for a complete check')
		m%a=0
	end subroutine

	subroutine read_images(m,rmn,herm)
		type(images),intent(out) :: m
		type(rmn_data),intent(in) :: rmn
		real(8),intent(out) :: herm(3)
		integer :: im(nvec),ir(rmn%nrpts),i,j,k,h
		real(8) :: inv(3,3),frac(3),v(3)
		call sym_inv3(dble(rlat),inv)
		do i=1,nvec
			frac=matmul(dble(rvec(i,:)),inv)
			if (maxval(abs(frac-anint(frac)))>1.d-4) call sym_fail('C4: non-lattice hopping vector')
			im(i)=image(m,nint(frac),.true.)
			if (any(im(:i-1)==im(i))) call sym_fail('C4: duplicate hopping vector')
		end do
		do i=1,rmn%nrpts
			ir(i)=image(m,rmn%rvec(:,i),.true.)
			if (any(ir(:i-1)==ir(i))) call sym_fail('C4: duplicate position vector')
		end do
		do i=1,m%nr
			j=image(m,-m%key(:,i),.true.)
		end do
		call allocate_images(m,merge(5,2,rmn%nrpts>0))
		do i=1,nvec
			m%a(:,:,1,im(i))=cmplx(hopmatrices(i,:,:),ihopmatrices(i,:,:),8)
			m%a(:,:,2,im(i))=ovp(i,:,:)
		end do
		do i=1,rmn%nrpts
			do k=1,3
				m%a(:,:,2+k,ir(i))=rmn%rmn(k,:,:,i)
			end do
		end do
		if (.not.all(ieee_is_finite(abs(m%a)))) call sym_fail('C4: nonfinite matrix elements')
		herm=0
		do i=1,m%nr
			j=image(m,-m%key(:,i),.false.)
			v=matmul(dble(m%key(:,i)),dble(rlat))
			do h=1,2
				herm(h)=max(herm(h),maxval(abs(m%a(:,:,h,i)-conjg(transpose(m%a(:,:,h,j))))))
			end do
			do h=3,size(m%a,3)
				herm(3)=max(herm(3),maxval(abs(m%a(:,:,h,i)-conjg(transpose(m%a(:,:,h,j)))-v(h-2)*m%a(:,:,2,i))))
			end do
		end do
	end subroutine

	subroutine hermitize(m,lat)
		type(images),intent(inout) :: m
		real(8),intent(in) :: lat(3,3)
		integer :: i,j,h
		real(8) :: rv(3)
		do i=1,m%nr
			j=image(m,-m%key(:,i),.false.)
			if (j<i) cycle
			do h=1,2
				m%a(:,:,h,i)=0.5d0*(m%a(:,:,h,i)+conjg(transpose(m%a(:,:,h,j))))
				m%a(:,:,h,j)=conjg(transpose(m%a(:,:,h,i)))
			end do
			! For a position matrix the change of home cell adds R S(R).
			rv=matmul(dble(m%key(:,i)),lat)
			do h=3,size(m%a,3)
				m%a(:,:,h,i)=0.5d0*(m%a(:,:,h,i)+conjg(transpose(m%a(:,:,h,j)))+rv(h-2)*m%a(:,:,2,i))
				m%a(:,:,h,j)=conjg(transpose(m%a(:,:,h,i)))-rv(h-2)*m%a(:,:,2,j)
			end do
		end do
	end subroutine

	! The same transformation computes the raw deviations and accumulates the projection.
	! Tied to the row's lattice vector L_a because the bra sits in the home cell.
	subroutine transform(o,lat,m,dev,avg)
		type(operation),intent(in) :: o
		real(8),intent(in) :: lat(3,3)
		type(images),intent(inout) :: m
		real(8),intent(out) :: dev(3)
		type(images),optional,intent(inout) :: avg
		complex(8),allocatable :: a(:,:,:),v(:,:),h(:,:)
		real(8) :: shift(3),err
		integer :: i,j,p,q,k,l,nf,key(3),field
		dev=0
		nf=size(m%a,3)
		do p=1,size(o%block)
			shift=matmul(o%t-o%off(:,p),lat)
			do q=1,size(o%block)
				associate (u=>o%block(p),w=>o%block(q))
				allocate(a(u%n,w%n,nf),v(u%n,w%n),h(u%n,w%n))
				do i=1,m%nr
					a=m%a(u%src,w%src,:,i)
					key=matmul(o%w,m%key(:,i))+o%off(:,q)-o%off(:,p)
					if (present(avg)) then
						if (all(a==0)) cycle
						j=image(avg,key,.false.)
						if (j==0) call sym_fail('C4: missing target in closed image set')
					else
						j=image(m,key,.false.)
						if (j==0.and.all(a==0)) cycle
					end if
					do k=1,nf
						field=min(k,3)
						if (k<=2) then
							v=a(:,:,k)
						else
							v=shift(k-2)*a(:,:,2)
							do l=1,3
								v=v+o%r(k-2,l)*a(:,:,l+2)
							end do
						end if
						h=matmul(matmul(u%u,v),conjg(transpose(w%u)))
						if (present(avg)) then
							avg%a(u%dst,w%dst,k,j)=avg%a(u%dst,w%dst,k,j)+h
						else
							err=maxval(abs(h))
							if (j>0) err=maxval(abs(h-m%a(u%dst,w%dst,k,j)))
							dev(field)=max(dev(field),err)
						end if
					end do
				end do
				deallocate(a,v,h)
				end associate
			end do
		end do
	end subroutine

	! Enumerate the subgroups generated inside the passing set. Deduplicate by bit mask.
	! Keeping all individually acceptable operations can otherwise leave an open set.
	subroutine choose_group(s,pass)
		type(sym_state),intent(inout) :: s
		logical,intent(in) :: pass(:)
		integer :: i,j,k,n,p,lo,hi,io,dash,table(mx,mx),head,tail
		integer(8) :: allowed,asked,c,old,best,groups(4096)
		character(1025) :: list,word
		logical :: auto,valid
		n=s%n
		table=0
		do i=1,n
			do j=1,n
				do k=1,n
					if (product_ok(s%op(i),s%op(j),s%op(k))) table(i,j)=k
				end do
			end do
		end do
		list=bse_sym_group
		call upper(list)
		auto=list=='AUTO'
		asked=2_8**n-1
		if (.not.auto) then
			asked=0
			if (len_trim(list)==0) call sym_fail('C3: empty BSE_SYM_GROUP')
			list=trim(list)//','
			do while (len_trim(list)>0)
				p=index(list,',')
				word=adjustl(list(:p-1))
				list=adjustl(list(p+1:))
				if (verify(trim(word),'0123456789-')/=0) call sym_fail('C3: invalid BSE_SYM_GROUP')
				dash=index(word,'-')
				if (dash>0) then
					if (dash==1.or.index(word(dash+1:),'-')>0) call sym_fail('C3: invalid BSE_SYM_GROUP range')
					read(word(:dash-1),*,iostat=io) lo
					if (io==0) read(word(dash+1:),*,iostat=io) hi
				else
					read(word,*,iostat=io) lo
					if (io==0) hi=lo
				end if
				if (io/=0) call sym_fail('C3: invalid BSE_SYM_GROUP range')
				if (lo<1.or.hi>n.or.hi<lo) call sym_fail('C3: operation outside the report')
				do i=lo,hi
					asked=ibset(asked,i-1)
				end do
			end do
			if (.not.btest(asked,0)) call sym_fail('C3: selected subgroup lacks the identity')
			do i=1,n
				do j=1,n
					if (.not.(btest(asked,i-1).and.btest(asked,j-1))) cycle
					if (table(i,j)==0) call sym_fail('C3: selected representatives are not closed')
					if (.not.btest(asked,table(i,j)-1)) call sym_fail('C3: BSE_SYM_GROUP is not closed')
				end do
			end do
		end if
		allowed=asked
		do i=1,n
			if (.not.pass(i)) allowed=ibclr(allowed,i-1)
		end do
		if (.not.btest(allowed,0)) call sym_fail('C1-C6: identity failed')
		best=1
		groups(1)=best
		head=1
		tail=1
		do while (head<=tail.and.best/=allowed)
			do i=2,n
				if (btest(groups(head),i-1).or..not.btest(allowed,i-1)) cycle
				c=ibset(groups(head),i-1)
				valid=.true.
				do
					old=c
					pairs: do j=1,n
						if (.not.btest(c,j-1)) cycle
						do k=1,n
							if (.not.btest(c,k-1)) cycle
							p=table(j,k)
							if (p==0) then
								valid=.false.
								exit pairs
							end if
							c=ibset(c,p-1)
						end do
					end do pairs
					valid=valid.and.iand(c,allowed)==c
					if (.not.valid.or.old==c) exit
				end do
				if (.not.valid.or.any(groups(:tail)==c)) cycle
				tail=tail+1
				if (tail>size(groups)) call sym_fail('C3: subgroup search overflow')
				groups(tail)=c
				if (popcnt(c)>popcnt(best)) best=c
			end do
			head=head+1
		end do
		if (bse_sym_strict.and.best/=asked) call sym_fail('STRICT: a requested operation failed C1-C6 or closure')
		s%n=0
		do i=1,n
			if (.not.btest(best,i-1)) cycle
			s%n=s%n+1
			s%ids(s%n)=i
		end do
	end subroutine

	! Check the cutoff actually selected by ff_exchange_setup, in the fractional
	! coordinates of the file. A fixed G list is only invariant under its stabilizer.
	logical function kernel_ok(o,ff) result(ok)
		type(operation),intent(in) :: o
		type(ff_data),intent(in) :: ff
		integer :: i,j
		real(8) :: inv(3,3),q(3),len,lim,f(2,2)
		character(120) :: line
		ok=.true.
		select case (trim(coultype))
		case ('V2DT','V2DTAVG','V2DT2','V2DAVGTPV','V2DTPV')
			ok=abs(abs(o%r(3,3))-1)<1.d-5
		case ('V1DT')
			ok=abs(abs(o%r(1,1))-1)<1.d-5
		case ('V3DANISO')
			! R^T epsilon R = epsilon iff R only mixes axes with equal EDIEL.
			do i=1,3
				do j=1,3
					if (ediel(i)/=ediel(j).and.abs(o%r(i,j))>1.d-6) ok=.false.
				end do
			end do
		case ('V3D','V3DL','V3DAVG','V3DLAVG','V2D','V2DL','V2DLAVG','V2DK','V2DRK','V2DOH','V0DT','V1D','V1DL')
			continue
		case default
			call sym_fail('C6: unsupported COULOMB_POT='//trim(coultype))
		end select
		if (bseffexch.and.sysdim=='2D') ok=ok.and.abs(abs(o%r(3,3))-1)<1.d-5
		if (tpv_cellavg) then
			do i=1,2
				f(:,i)=dble(o%f(:2,i))*ngrid(:2)/ngrid(i)
			end do
			ok=ok.and.all(o%f(3,:2)==0).and.all(abs(sum(abs(f),dim=1)-1)<1.d-6) &
				.and.all(abs(sum(abs(f),dim=2)-1)<1.d-6)
		end if
		if (.not.bseffexch.or..not.ok) return
		call sym_inv3(transpose(ff%lat),inv)
		lim=dble(bseffecut)*(1.d0+1.d-5)
		do i=ff%ndir+1,ff%nq
			len=2*pi*norm2(matmul(inv,ff%qc(:,i)))
			if (lim>0.and.3.80998212d0*len**2>lim) cycle
			q=matmul(o%f,ff%qc(:,i))
			do j=ff%ndir+1,ff%nq
				if (maxval(abs(q-ff%qc(:,j)))>1.d-7) cycle
				if (lim>0.and.3.80998212d0*(2*pi*norm2(matmul(inv,q)))**2>lim) cycle
				exit
			end do
			if (j>ff%nq) then
				write(line,'(a,es12.4)') 'C6 incomplete exchange star, |G| (1/A) ',len
				call sym_note(line)
				ok=.false.
				return
			end if
		end do
	end function

	function metric_power(g,p) result(a)
		real(8),intent(in) :: g(3,3),p
		real(8) :: a(3,3),d(3),v(3,3),work(16)
		integer :: info
		v=g
		call dsyev('V','U',3,v,3,d,work,16,info)
		if (info/=0.or.minval(d)<=0) call sym_fail('C1: invalid lattice metric')
		a=matmul(v*spread(d**p,1,3),transpose(v))
	end function

	! Average the metric while preserving orientation. In centroid-relative fractional
	! coordinates, t_g is the mean of L_g. The affine group average then gives the
	! least-squares projection in the ideal metric, without a large constraint matrix.
	subroutine idealize(s,delta)
		type(sym_state),intent(inout) :: s
		real(8),intent(out) :: delta(:,:)
		real(8) :: g(3,3),gs(3,3),inv(3,3),centre(3),lm(3),res
		real(8),allocatable :: x(:,:),y(:,:)
		integer :: i,j,a,b,na
		character(500) :: line
		logical :: ok
		na=s%basis%natom
		call sym_inv3(transpose(s%lat),inv)
		x=matmul(inv,s%basis%apos)
		centre=sum(x,dim=2)/na
		allocate(y(3,na))
		y=0
		g=matmul(s%lat,transpose(s%lat))
		gs=0
		do j=1,s%n
			associate(o=>s%op(s%ids(j)))
			gs=gs+matmul(transpose(o%w),matmul(g,o%w))
			lm=sum(dble(o%off),dim=2)/na
			do a=1,na
				b=o%perm(a)
				y(:,b)=y(:,b)+matmul(o%w,x(:,a)-centre)+lm-o%off(:,a)
			end do
			end associate
		end do
		y=y/s%n+spread(centre,2,na)
		s%lat=matmul(metric_power(gs/s%n,0.5d0),matmul(metric_power(g,-0.5d0),s%lat))
		call sym_inv3(transpose(s%lat),inv)
		res=0
		do j=1,s%n
			associate(o=>s%op(s%ids(j)))
			o%t=centre-matmul(o%w,centre)+sum(dble(o%off),dim=2)/na
			o%r=matmul(matmul(transpose(s%lat),o%w),inv)
			call so_atom_blocks(s%basis,o%r,o%perm,o%block,ok,line)
			if (.not.ok) call sym_fail('C2: '//line)
			do a=1,na
				res=max(res,norm2(matmul(transpose(s%lat),matmul(o%w,y(:,a))+o%t-y(:,o%perm(a))-o%off(:,a))))
			end do
			end associate
		end do
		if (res>1.d-8) call sym_fail('C3: incompatible lattice offsets after idealization')
		y=matmul(transpose(s%lat),y)
		if (allocated(sym_centres)) deallocate(sym_centres)
		allocate(sym_centres(w90basis,3))
		do i=1,w90basis
			a=s%basis%atom_of(mod(i-1,s%basis%nsp)+1)
			delta(:,i)=y(:,a)-s%basis%apos(:,a)
			sym_centres(i,:)=real(y(:,a))
		end do
		s%basis%apos=y
		write(line,'(3(a,es12.4))') 'Idealization (A): lattice ',maxval(abs(s%lat-dble(rlat))), &
			' site move ',maxval(norm2(delta,dim=1)),' residual ',res
		call sym_note(line)
	end subroutine

	subroutine project_model(s,m,rmn,pmap,psgn)
		type(sym_state),intent(inout) :: s
		type(images),intent(inout) :: m
		type(rmn_data),intent(inout) :: rmn
		integer,intent(in) :: pmap(:)
		real,intent(in) :: psgn(:)
		type(images) :: avg
		integer :: i,j,k,l,ig,a,b,nf,key(3)
		real(8) :: delta(3,w90basis),dev(3),change(3),after(3),err
		complex(8),allocatable :: rev(:,:)
		call idealize(s,delta)
		call hermitize(m,s%lat)
		nf=size(m%a,3)
		do i=1,m%nr
			do k=3,nf
				do j=1,w90basis
					m%a(:,j,k,i)=m%a(:,j,k,i)+0.5d0*(delta(k-2,:)+delta(k-2,j))*m%a(:,j,2,i)
				end do
			end do
			j=image(avg,m%key(:,i),.true.)
		end do
		! First collect support, so even a previously missing image has a destination.
		do ig=1,s%n
			associate(o=>s%op(s%ids(ig)))
			do a=1,size(o%block)
				do b=1,size(o%block)
					do i=1,m%nr
						if (all(m%a(o%block(a)%src,o%block(b)%src,:,i)==0)) cycle
						key=matmul(o%w,m%key(:,i))+o%off(:,b)-o%off(:,a)
						j=image(avg,key,.true.)
						j=image(avg,-key,.true.)
					end do
				end do
			end do
			end associate
		end do
		call allocate_images(avg,nf)
		do ig=1,s%n
			call transform(s%op(s%ids(ig)),s%lat,m,dev,avg)
		end do
		avg%a=avg%a/s%n
		if (s%tr) then
			do i=1,avg%nr
				do k=1,nf
					rev=conjg(avg%a(pmap,pmap,k,i))
					do j=1,w90basis
						rev(:,j)=rev(:,j)*psgn(:)*psgn(j)
					end do
					avg%a(:,:,k,i)=0.5d0*(avg%a(:,:,k,i)+rev)
				end do
			end do
		end if
		call hermitize(avg,s%lat)
		! Compare with the input files, including the Hermitian and centre corrections.
		call read_images(m,rmn,dev)
		change=0
		after=0
		do i=1,avg%nr
			j=image(m,avg%key(:,i),.false.)
			do k=1,nf
				l=min(k,3)
				err=maxval(abs(avg%a(:,:,k,i)))
				if (j>0) err=maxval(abs(avg%a(:,:,k,i)-m%a(:,:,k,j)))
				change(l)=max(change(l),err)
			end do
		end do
		do ig=1,s%n
			call transform(s%op(s%ids(ig)),s%lat,avg,dev)
			after=max(after,dev)
		end do
		block
			character(300) :: line
			write(line,'(a,3es12.4,a,3es12.4,a,i0)') 'C4 average change H S r ',change, &
				' residual ',after,' images ',avg%nr
			call sym_note(line)
		end block
		if (maxval(after)>1.d-7.or..not.all(ieee_is_finite(after))) call sym_fail('C4: projection failed')
		if (maxval(abs(aimag(avg%a(:,:,2,:))))>1.d-7) call sym_fail('C4: projected overlap cannot be stored as real')
		deallocate(rvec,hopmatrices,ihopmatrices,ovp,ffactor)
		nvec=avg%nr
		rlat=real(s%lat)
		allocate(rvec(nvec,3),hopmatrices(nvec,w90basis,w90basis),ihopmatrices(nvec,w90basis,w90basis), &
			ovp(nvec,w90basis,w90basis),ffactor(nvec))
		ffactor=1
		if (nf==5) then
			call rmn_destroy(rmn)
			rmn%nrpts=nvec
			rmn%num_wann=w90basis
			allocate(rmn%rvec(3,nvec),rmn%rmn(3,w90basis,w90basis,nvec))
			rmn%rvec=avg%key(:,:nvec)
		end if
		do i=1,nvec
			rvec(i,:)=real(matmul(dble(avg%key(:,i)),s%lat))
			hopmatrices(i,:,:)=real(avg%a(:,:,1,i))
			ihopmatrices(i,:,:)=real(aimag(avg%a(:,:,1,i)))
			ovp(i,:,:)=real(avg%a(:,:,2,i))
			do k=3,nf
				rmn%rmn(k-2,:,:,i)=cmplx(avg%a(:,:,k,i))
			end do
		end do
	end subroutine

	subroutine mesh_map(f,km,kg,ok)
		integer,intent(in) :: f(3,3)
		integer,intent(out) :: km(:),kg(:,:)
		logical,intent(out) :: ok
		integer :: i,idx(3),j(3)
		real(8) :: scaled(3)
		ok=.false.
		do i=1,size(km)
			idx=[(i-1)/(ngrid(2)*ngrid(3)),mod((i-1)/ngrid(3),ngrid(2)),mod(i-1,ngrid(3))]
			scaled=(matmul(f,dble(idx)/ngrid+dble(mshift))-dble(mshift))*ngrid
			if (maxval(abs(scaled-anint(scaled)))>1.d-5) return
			j=modulo(nint(scaled),ngrid)
			kg(:,i)=(nint(scaled)-j)/ngrid
			km(i)=1+(j(1)*ngrid(2)+j(2))*ngrid(3)+j(3)
		end do
		ok=.true.
	end subroutine

	subroutine build_maps(s)
		type(sym_state),intent(inout) :: s
		integer :: i,k,nk,kg(3,product(ngrid)),idx(product(ngrid))
		logical :: ok
		character(300) :: line
		nk=product(ngrid)
		allocate(s%km(nk,s%n),s%kg(3,nk,s%n),s%partner(nk),s%little(nk))
		call mesh_map(-eye,s%partner,kg,ok)
		if (.not.ok) then
			if (s%tr) call sym_fail('C5: k -> -k failed')
			s%partner=0
		end if
		do i=1,s%n
			call mesh_map(s%op(s%ids(i))%f,s%km(:,i),s%kg(:,:,i),ok)
			if (.not.ok) call sym_fail('C5: inconsistent mesh maps')
		end do
		idx=[(k,k=1,nk)]
		s%little=count(s%km==spread(idx,2,s%n),dim=2)
		s%seeds=pack(idx,minval(s%km,dim=2)==idx)
		if (all(s%partner>0)) then
			s%grey=pack(idx,[(minval(s%partner(s%km(k,:)))>=k,k=1,nk)].and.minval(s%km,dim=2)==idx)
		else
			allocate(s%grey(0))
		end if
		write(line,'(a,i0,a,i0,a,i0,a,i0)') 'C5 mesh ',nk,' irreducible k ',size(s%seeds), &
			' with T ',size(s%grey),' max little group ',maxval(s%little)
		call sym_note(line)
	end subroutine

	subroutine sym_prepare(s,rmn,ff,standalone)
		type(sym_state),intent(out) :: s
		type(rmn_data),intent(inout) :: rmn
		type(ff_data),intent(inout) :: ff
		logical,intent(in) :: standalone
		type(images) :: m
		type(sym_group) :: g
		integer :: i,a,cls,mode,pmap(w90basis),order(mx),km(product(ngrid)),kg(3,product(ngrid))
		real :: dev1,dev2,psgn(w90basis)
		real(8) :: dev(3),herm(3),lim(3),axis(3),angle,rot(3,3,mx),inv(3,3),qmax,worst
		character(1024) :: line,msg
		character(24) :: label
		logical :: ok,pass(mx)
		s%lat=dble(rlat)
		if (.not.all(ieee_is_finite(s%lat)).or.abs(sym_det3(s%lat))<1.d-12) call sym_fail('C1: invalid lattice')
		call validate_mesh()
		call read_basis(s%basis)
		call find_ops(s)
		if (len_trim(bsecenterfile)>0) then
			call rmn_read(trim(bsecenterfile),rmn,ok,msg)
			if (.not.ok) call sym_fail('C4: '//msg)
			if (rmn%num_wann/=w90basis) call sym_fail('C4: incompatible BSE_CENTER_FILE basis')
		end if
		if (bseff.and..not.standalone) then
			call ff_read(trim(bsefffile),ff,ok,msg)
			if (ok) call ff_setup_check(ff,w90basis,rlat,ngrid,ok,msg)
			if (.not.ok) call sym_fail('C6: '//msg)
			ff%direct=.true.
		end if
		call read_images(m,rmn,herm)
		lim=bse_sym_htol
		if (bse_sym_strict) lim=min(lim,1.d-5)
		lim(2)=lim(2)*max(1.d0,maxval(abs(m%a(:,:,2,:))))
		if (rmn%nrpts>0) lim(3)=lim(3)*max(1.d0,maxval(abs(m%a(:,:,3:5,:))))
		write(line,'(a,3es12.4)') 'C4 file Hermiticity H S r ',herm
		call sym_note(line)
		if (any(herm(:2)>lim(:2))) call sym_fail('C4: file Hermiticity')
		s%bad_position=herm(3)>lim(3)
		if (s%bad_position.and.bse_sym_strict) call sym_fail('C4: position Hermiticity')
		call sym_inv3(s%lat,inv)
		qmax=pi*sum(norm2(inv,dim=1))*max(1,bse_qfold)
		if (ff%direct) qmax=max(qmax,2*pi*maxval(norm2(matmul(inv,ff%qc),dim=1)))
		call sym_note('C1-C6 op label axis(3) translation(3) site(A) phase_bound dH(eV) dS dr(A) mesh kernel pass')
		if (standalone) call sym_note('Standalone report omits kernel and optical checks')
		do i=1,s%n
			associate(o=>s%op(i))
			call so_atom_blocks(s%basis,o%r,o%perm,o%block,ok,msg)
			if (.not.ok) call sym_fail('C2: '//msg)
			call transform(o,s%lat,m,dev)
			o%dev=dev
			call mesh_map(o%f,km,kg,o%mesh)
			if (.not.standalone) o%kernel=kernel_ok(o,ff)
			pass(i)=o%structure.and.o%mesh.and.o%kernel.and.all(dev<=lim)
			if (dev(3)>lim(3).and.all(dev(:2)<=lim(:2))) s%bad_position=.true.
			call sym_classify(o%r,cls,axis,angle,label)
			write(line,'(i3,1x,a,6f10.5,5es12.4,3l3)') i,trim(label),axis,o%t,o%res,qmax*o%res,dev,o%mesh,o%kernel,pass(i)
			call sym_note(line)
			if (standalone) then
				do a=1,size(o%perm)
					write(line,'(a,6(1x,i0))') 'C1 map',i,a,o%perm(a),o%off(:,a)
					call sym_note(line)
				end do
			end if
			end associate
		end do
		worst=0
		do i=1,s%n
			if (s%op(i)%structure.and.any(s%op(i)%dev(:2)>lim(:2))) worst=max(worst,maxval(s%op(i)%dev(:2)))
		end do
		if (worst>0) call sym_advice(worst,.false.)
		call choose_group(s,pass)
		if (s%n<size(s%op)) call sym_note('C3 using a closed subgroup of the structural operations')
		s%tr=bse_sym=='ALL'.or.(bse_sym_average.and.bse_real)
		pmap=[(i,i=1,w90basis)]
		psgn=1
		if (s%tr) then
			call rb_tr_rep(dft,systype,w90basis,nvec,hopmatrices,ihopmatrices,ovp,mode,pmap,psgn,dev1,dev2,s%basis%soc)
			dev(1)=merge(dev2,dev1,s%basis%soc)
			write(line,'(a,es12.4)') 'C4T raw time reversal residual ',dev(1)
			call sym_note(line)
			if (dev(1)<0.or.dev(1)>lim(1)) then
				call sym_advice(dble(merge(dev1,real(dev(1)),dev(1)<0)),.true.)
				if (bse_sym_strict.or.bse_sym_average) call sym_fail('C4T: time reversal broken')
				s%tr=.false.
				call sym_note('C4T failed, falling back to PG')
			end if
		end if
		call project_model(s,m,rmn,pmap,psgn)
		call build_maps(s)
		g%nop=s%n
		do i=1,s%n
			rot(:,:,i)=s%op(s%ids(i))%r
		end do
		g%rot(:,:,:s%n)=rot(:,:,:s%n)
		call sym_finish(g,order)
		write(line,'(a,a,a,i0,a,48(1x,i0))') 'Usable group ',trim(g%schoenflies),' order ',s%n,' operations',s%ids(:s%n)
		call sym_note(line)
		call si_build(s%n,rot(:,:,:s%n),s%ir,ok,msg)
		if (.not.ok) call sym_fail('C3: '//msg)
	end subroutine

	! bcast_hamil handles H and S. Reference solves need just the new centres and r.
	subroutine sym_share(rmn,node,s)
		type(sym_state),optional,intent(inout) :: s
		type(rmn_data),intent(inout) :: rmn
		integer,intent(in) :: node
#ifdef MPI
		integer :: ierr
		if (present(s)) call share_group(s,node)
		if (node/=0) allocate(sym_centres(w90basis,3))
		call MPI_Bcast(sym_centres,3*w90basis,MPI_REAL,0,MPI_COMM_WORLD,ierr)
		call MPI_Bcast(rmn%nrpts,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
		if (rmn%nrpts==0) return
		if (node/=0) then
			rmn%num_wann=w90basis
			allocate(rmn%rvec(3,rmn%nrpts),rmn%rmn(3,w90basis,w90basis,rmn%nrpts))
		end if
		call MPI_Bcast(rmn%rvec,size(rmn%rvec),MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
		call MPI_Bcast(rmn%rmn,size(rmn%rmn),MPI_COMPLEX,0,MPI_COMM_WORLD,ierr)
#endif
	end subroutine
#ifdef MPI
	! Send the retained operations only. The local orbital blocks and the irrep
	! matrices carry gauge choices, so all ranks must use rank zero's matrices.
	subroutine share_group(s,node)
		type(sym_state),intent(inout) :: s
		integer,intent(in) :: node
		integer :: i,a,n,na,nk,ns(2),ierr
		integer,parameter :: comm=MPI_COMM_WORLD
		nk=product(ngrid)
		call MPI_Bcast(s%n,1,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%ntrans,1,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%ids,s%n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%lat,9,MPI_DOUBLE_PRECISION,0,comm,ierr)
		call MPI_Bcast(s%tr,1,MPI_LOGICAL,0,comm,ierr)
		call MPI_Bcast(s%basis%soc,1,MPI_LOGICAL,0,comm,ierr)
		call MPI_Bcast(s%basis%natom,1,MPI_INTEGER,0,comm,ierr)
		na=s%basis%natom
		if (node==0) ns=[size(s%seeds),size(s%grey)]
		call MPI_Bcast(ns,2,MPI_INTEGER,0,comm,ierr)
		if (node/=0) then
			! The worker needs only the shape and spin layout for so_apply_ug.
			s%basis%norb=w90basis
			s%basis%nsp=w90basis/merge(2,1,s%basis%soc)
			allocate(s%op(maxval(s%ids)),s%km(nk,s%n),s%kg(3,nk,s%n),s%partner(nk),s%little(nk))
			allocate(s%seeds(ns(1)),s%grey(ns(2)))
		end if
		call MPI_Bcast(s%km,size(s%km),MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%kg,size(s%kg),MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%partner,nk,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%little,nk,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%seeds,ns(1),MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(s%grey,ns(2),MPI_INTEGER,0,comm,ierr)
		do i=1,s%n
			associate(o=>s%op(s%ids(i)))
			if (node/=0) allocate(o%perm(na),o%off(3,na),o%block(na))
			call MPI_Bcast(o%w,9,MPI_INTEGER,0,comm,ierr)
			call MPI_Bcast(o%f,9,MPI_INTEGER,0,comm,ierr)
			call MPI_Bcast(o%r,9,MPI_DOUBLE_PRECISION,0,comm,ierr)
			call MPI_Bcast(o%t,3,MPI_DOUBLE_PRECISION,0,comm,ierr)
			call MPI_Bcast(o%perm,na,MPI_INTEGER,0,comm,ierr)
			call MPI_Bcast(o%off,3*na,MPI_INTEGER,0,comm,ierr)
			do a=1,na
				associate(b=>o%block(a))
				call MPI_Bcast(b%n,1,MPI_INTEGER,0,comm,ierr)
				n=b%n
				if (node/=0) allocate(b%src(n),b%dst(n),b%u(n,n))
				call MPI_Bcast(b%src,n,MPI_INTEGER,0,comm,ierr)
				call MPI_Bcast(b%dst,n,MPI_INTEGER,0,comm,ierr)
				call MPI_Bcast(b%u,n*n,MPI_DOUBLE_COMPLEX,0,comm,ierr)
				end associate
			end do
			end associate
		end do
		associate(g=>s%ir)
		g%nop=s%n
		call MPI_Bcast(g%nirr,1,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%ncls,1,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%dmax,1,MPI_INTEGER,0,comm,ierr)
		n=g%nirr
		if (node/=0) then
			do i=1,s%n
				g%rot(:,:,i)=s%op(s%ids(i))%r
			end do
			allocate(g%chi(s%n,n),g%mat(g%dmax,g%dmax,s%n,n),g%cart(3,g%dmax,n))
		end if
		call MPI_Bcast(g%mult,size(g%mult),MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%inv,s%n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%cls,s%n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%clsize,g%ncls,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%dim,n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%fs,n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%conj,n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%nvec,n,MPI_INTEGER,0,comm,ierr)
		call MPI_Bcast(g%isreal,n,MPI_LOGICAL,0,comm,ierr)
		call MPI_Bcast(g%label,len(g%label)*n,MPI_CHARACTER,0,comm,ierr)
		call MPI_Bcast(g%oplabel,len(g%oplabel)*s%n,MPI_CHARACTER,0,comm,ierr)
		call MPI_Bcast(g%chi,size(g%chi),MPI_DOUBLE_COMPLEX,0,comm,ierr)
		call MPI_Bcast(g%mat,size(g%mat),MPI_DOUBLE_COMPLEX,0,comm,ierr)
		call MPI_Bcast(g%cart,size(g%cart),MPI_DOUBLE_PRECISION,0,comm,ierr)
		end associate
	end subroutine
#endif
end module sym_model
