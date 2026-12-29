module sym_spglib

	! Space-group operations of a crystal from spglib (A. Togo, K. Shinohara and I. Tanaka, https://spglib.readthedocs.io),
	! compiled in with the preprocessor switch -DSPGLIB.  spglib finds the operations {W|t} that map the crystal (the lattice
	! and the atoms with their type numbers) onto itself within the distance tolerance symprec (Angstrom), and the space-group
	! type: its number and its international (Hermann-Mauguin) symbol.  Without -DSPGLIB the module is a stub:
	! ssg_available() is .false. and ssg_operations returns ok = .false., nop = 0 and the message
	! 'built without spglib (-DSPGLIB)', so that a caller falls back on the built-in search (sym_find of bse_symmetry).
	!
	! Conventions (those of the symmetry modules of the code):
	!   * lattice: lat(i,:) = a_i, the rows, Cartesian Angstrom.  The C argument double lattice[3][3] of spglib holds the
	!     lattice vectors as columns, lattice[j][i] = component j of vector i (0-based); at that place in memory the
	!     Fortran array lat(3,3) has lat(i+1,j+1), so lat goes to spglib as it is;
	!   * atoms: xfrac(:,a) the fractional coordinates of atom a, r_a = sum_i xfrac(i,a) a_i, in any range (the C
	!     position[a][i] is xfrac(i+1,a+1)); types(a) a number that is the same for atoms of the same kind (for the
	!     tight-binding code: the same species and the same orbitals);
	!   * operations: x' = W x + t on fractional coordinates, W integer, w(i,j,n) = W_ij.  The C int rotation[n][3][3] of
	!     spglib has rotation[n][i][j] = W_ij, which a Fortran integer(3,3,n) array reads as W^T, so it is transposed.  The
	!     Cartesian rotation is R = A^T W A^-T, A the matrix with the rows a_i:
	!     rot = matmul(matmul(transpose(lat),W),inv(transpose(lat)));
	!   * translations are defined modulo 1 and are returned in [0,1), a component within 1e-10 of an integer as 0.  That
	!     is the zero of spglib (its ZERO_PREC): it returns such a component as a small negative number (-2.2e-16, or
	!     -6e-11 for an atom 3e-11 off its site; small positive ones such as 3e-17 occur too), and modulo alone would turn
	!     -2.2e-16 into 0.9999999999999998, which happens for an exactly symmetric cell whose atoms are given outside
	!     [0,1).  A translation of -3.75e-5 comes as 0.9999625.  The atom map pi and the lattice vectors L_a of
	!     R tau_a + t = tau_pi(a) + L_a are left to the caller, which takes them from its own (unwrapped) coordinates,
	!     L_a = nint(W x_a + t - x_pi(a)): spglib wraps the positions into [0,1), so its own L_a would be those of the
	!     wrapped atoms (the B atom of the SIESTA h-BN model sits at the fractional coordinate -1.25e-5).  The positions
	!     are passed to spglib wrapped into [-1/2,1/2] (exact, and the same cell for spglib): its own wrapping rounds to a
	!     C int, which is undefined beyond 2^31 (from 1e10 on it gives a wrong group);
	!   * in a supercell the operations include the pure translations (W = 1, t /= 0): nop = (order of the point group
	!     that the cell keeps) x (number of primitive cells in the cell), while number and symbol are those of the
	!     space-group type of the crystal (a 2 x 1 graphene cell: 16 operations, P6/mmm, 191).
	!
	! spglib is called three times, and each call runs its whole search (fast for the cells of a tight-binding model):
	! spg_get_multiplicity (the number of operations, compared with maxop before anything is copied), spg_get_international
	! (number and symbol) and spg_get_symmetry (W and t).  spglib 2.x marks these entry points deprecated in favour of
	! spg_get_dataset, whose C structure changes between versions; they are part of its API (checked with spglib 2.8).
	! The interfaces are bind(c), so no header is needed.
	!
	! Thread safety: no module variables and no save, so ssg_operations is as thread-safe as spglib.  spglib 2.8 keeps the
	! error code of its last call in a thread-local variable (older versions in a global one, so that the message of a
	! failure could come from the call of another thread); the code calls it once, on node 0.
	!
	! Build: -DSPGLIB on this file, and -L<dir> -lsymspg on the link (-Wl,-rpath,<dir> for the shared library).  The pip
	! wheel of spglib ships the library in site-packages/spglib/lib (and spglib.h in site-packages/spglib/include).

#ifdef SPGLIB
	use,intrinsic :: iso_c_binding, only: c_int,c_double,c_char,c_ptr,c_null_char,c_associated,c_f_pointer
#else
	use,intrinsic :: iso_c_binding, only: c_int
#endif
	implicit none

	private
	public :: ssg_available,ssg_operations

#ifdef SPGLIB
	interface

		! int spg_get_multiplicity(const double lattice[3][3], const double position[][3], const int types[],
		!                          const int num_atom, const double symprec)
		function ssg_c_multiplicity(lattice,position,types,num_atom,symprec) bind(c,name='spg_get_multiplicity')
			import :: c_int,c_double
			real(c_double),intent(in) :: lattice(3,3),position(3,*)
			integer(c_int),intent(in) :: types(*)
			integer(c_int),value :: num_atom
			real(c_double),value :: symprec
			integer(c_int) :: ssg_c_multiplicity
		end function ssg_c_multiplicity

		! int spg_get_international(char symbol[11], const double lattice[3][3], const double position[][3],
		!                           const int types[], const int num_atom, const double symprec)
		function ssg_c_international(symbol,lattice,position,types,num_atom,symprec) &
				bind(c,name='spg_get_international')
			import :: c_int,c_double,c_char
			character(kind=c_char),intent(out) :: symbol(11)
			real(c_double),intent(in) :: lattice(3,3),position(3,*)
			integer(c_int),intent(in) :: types(*)
			integer(c_int),value :: num_atom
			real(c_double),value :: symprec
			integer(c_int) :: ssg_c_international
		end function ssg_c_international

		! int spg_get_symmetry(int rotation[][3][3], double translation[][3], const int max_size,
		!                      const double lattice[3][3], const double position[][3], const int types[],
		!                      const int num_atom, const double symprec)
		function ssg_c_symmetry(rotation,translation,max_size,lattice,position,types,num_atom,symprec) &
				bind(c,name='spg_get_symmetry')
			import :: c_int,c_double
			integer(c_int),intent(out) :: rotation(3,3,*)
			real(c_double),intent(out) :: translation(3,*)
			integer(c_int),value :: max_size
			real(c_double),intent(in) :: lattice(3,3),position(3,*)
			integer(c_int),intent(in) :: types(*)
			integer(c_int),value :: num_atom
			real(c_double),value :: symprec
			integer(c_int) :: ssg_c_symmetry
		end function ssg_c_symmetry

		! SpglibError spg_get_error_code(void)   (a C enum, passed as an int)
		function ssg_c_error_code() bind(c,name='spg_get_error_code')
			import :: c_int
			integer(c_int) :: ssg_c_error_code
		end function ssg_c_error_code

		! const char *spg_get_error_message(SpglibError spglib_error)
		function ssg_c_error_message(code) bind(c,name='spg_get_error_message')
			import :: c_int,c_ptr
			integer(c_int),value :: code
			type(c_ptr) :: ssg_c_error_message
		end function ssg_c_error_message

	end interface
#endif

contains

	logical function ssg_available()

		! .true. when the module is compiled with -DSPGLIB (and the program is linked with spglib)

#ifdef SPGLIB
		ssg_available = .true.
#else
		ssg_available = .false.
#endif

	end function ssg_available

	subroutine ssg_operations(lat,natom,xfrac,types,symprec,maxop,nop,w,t,number,symbol,ok,msg)

		! The space-group operations of the crystal with the lattice rows lat(i,:) = a_i (Angstrom) and the atoms at the
		! fractional coordinates xfrac(:,a) with the type numbers types(a), within the distance tolerance symprec
		! (Angstrom, the symprec of spglib).  On return: nop operations x' = W x + t, w(:,:,n) = W and t(:,n) in [0,1), in
		! the order of spglib (the identity first), and the number (1..230) and international symbol of the space-group
		! type (number = 0 and symbol = '' when spglib does not give them).  ok = .false. with an explanation in msg when
		! the input is not valid, when spglib finds no symmetry (with its error message), when there are more than maxop
		! operations (then nop is the number found, number and symbol are set and w, t are zero: call again with
		! maxop >= nop), and always without -DSPGLIB (then nop = 0).

		real(kind=8),intent(in) :: lat(3,3)
		integer,intent(in) :: natom
		integer,intent(in) :: maxop
		real(kind=8),intent(in) :: xfrac(3,natom)
		integer,intent(in) :: types(natom)
		real(kind=8),intent(in) :: symprec
		integer,intent(out) :: nop
		integer,intent(out) :: w(3,3,maxop)
		real(kind=8),intent(out) :: t(3,maxop)
		integer,intent(out) :: number
		character(len=*),intent(out) :: symbol
		logical,intent(out) :: ok
		character(len=*),intent(out) :: msg

		logical :: valid
#ifdef SPGLIB
		real(c_double) :: clat(3,3),cprec
		real(c_double),allocatable :: cpos(:,:),ctra(:,:)
		integer(c_int),allocatable :: ctyp(:),crot(:,:,:)
		integer(c_int) :: cnat,n,nsym,num
		character(kind=c_char) :: csym(11)
		character(len=400) :: line
		real(kind=8) :: x
		integer :: i,j
#endif

		nop = 0
		w = 0
		t = 0.0d0
		number = 0
		symbol = ''
		ok = .false.
		call ssg_check_input(lat,natom,xfrac,types,symprec,valid,msg)

#ifdef SPGLIB
		if (.not. valid) return

		cnat = int(natom,c_int)
		cprec = real(symprec,c_double)
		clat = real(lat,c_double)
		allocate(cpos(3,natom),ctyp(natom))
		! wrapped into [-1/2,1/2] (see the header): x - anint(x) is exact, and spglib wraps the result as it would x
		cpos = real(xfrac-anint(xfrac),c_double)
		ctyp = int(types,c_int)

		! the number of operations first: a buffer that is too short is reported with the count
		n = ssg_c_multiplicity(clat,cpos,ctyp,cnat,cprec)
		if (n < 1) then
			call ssg_spglib_error('spglib finds no space group',symprec,msg)
			return
		end if

		num = ssg_c_international(csym,clat,cpos,ctyp,cnat,cprec)
		if (num > 0) then
			number = int(num)
			call ssg_c_chars(csym,symbol)
		end if

		if (n > maxop) then
			nop = int(n)
			write(line,'(A,I0,A,I0,A,I0,A)') 'spglib finds ',n,' operations in this cell (space group ',number, &
				' '//trim(symbol)//'), more than maxop = ',max(maxop,0),': call again with a larger maxop'
			msg = line
			return
		end if

		allocate(crot(3,3,n),ctra(3,n))
		nsym = ssg_c_symmetry(crot,ctra,n,clat,cpos,ctyp,cnat,cprec)
		if (nsym /= n) then
			write(line,'(A,I0,A,I0,A)') 'spglib gives ',n,' operations with spg_get_multiplicity but ',nsym, &
				' with spg_get_symmetry'
			call ssg_spglib_error(trim(line),symprec,msg)
			return
		end if

		nop = int(n)
		do i=1,nop
			w(:,:,i) = transpose(crot(:,:,i))
			do j=1,3
				! into [0,1), and 0 within 1e-10 of an integer (the zero of spglib, see the header):
				! modulo turns a small negative translation into 1 minus it (or 1 itself) and keeps the sign of -0
				x = modulo(real(ctra(j,i),kind=8),1.0d0)
				if (x < 1.0d-10 .or. x > 1.0d0-1.0d-10) x = 0.0d0
				t(j,i) = x
			end do
		end do
		ok = .true.
#else
		! without spglib the input is checked, but nothing is searched
		msg = 'built without spglib (-DSPGLIB)'
#endif

	end subroutine ssg_operations

	subroutine ssg_check_input(lat,natom,xfrac,types,symprec,valid,msg)

		! the checks of the input that do not need spglib: at least one atom, finite numbers, a positive tolerance,
		! independent lattice vectors, and numbers that fit the C int of spglib

		real(kind=8),intent(in) :: lat(3,3)
		integer,intent(in) :: natom
		real(kind=8),intent(in) :: xfrac(3,natom)
		integer,intent(in) :: types(natom)
		real(kind=8),intent(in) :: symprec
		logical,intent(out) :: valid
		character(len=*),intent(out) :: msg

		character(len=200) :: line
		real(kind=8) :: len3(3),vol
		integer :: i,a

		valid = .false.
		msg = ''
		if (natom < 1) then
			msg = 'no atoms (natom < 1)'
			return
		end if
		if (natom > huge(0_c_int)) then
			msg = 'natom does not fit in a C int'
			return
		end if
		do a=1,natom
			if (types(a) > huge(0_c_int) .or. types(a) < -huge(0_c_int)) then
				write(line,'(A,I0,A)') 'the type number of atom ',a,' does not fit in a C int'
				msg = line
				return
			end if
		end do
		if (.not. (symprec > 0.0d0 .and. symprec < huge(symprec))) then
			msg = 'symprec must be positive and finite'
			return
		end if
		if (.not. all(abs(lat) < huge(lat))) then
			msg = 'the lattice has a component that is not finite'
			return
		end if
		do i=1,3
			len3(i) = sqrt(dot_product(lat(i,:),lat(i,:)))
		end do
		vol = lat(1,1)*(lat(2,2)*lat(3,3)-lat(2,3)*lat(3,2)) - lat(1,2)*(lat(2,1)*lat(3,3)-lat(2,3)*lat(3,1)) &
			+ lat(1,3)*(lat(2,1)*lat(3,2)-lat(2,2)*lat(3,1))
		if (.not. (abs(vol) > 1.0d-10*len3(1)*len3(2)*len3(3))) then
			msg = 'the lattice vectors a_1, a_2, a_3 are linearly dependent'
			return
		end if
		do a=1,natom
			if (.not. all(abs(xfrac(:,a)) < huge(xfrac))) then
				write(line,'(A,I0,A)') 'atom ',a,' has a fractional coordinate that is not finite'
				msg = line
				return
			end if
		end do
		valid = .true.

	end subroutine ssg_check_input

#ifdef SPGLIB
	subroutine ssg_spglib_error(what,symprec,msg)

		! msg = what, the tolerance and the error message of the last spglib call

		character(len=*),intent(in) :: what
		real(kind=8),intent(in) :: symprec
		character(len=*),intent(out) :: msg

		character(len=200) :: text
		character(len=500) :: line

		call ssg_c_string(ssg_c_error_message(ssg_c_error_code()),text)
		if (len_trim(text) == 0) text = 'no message'
		write(line,'(A,ES9.2,A)') trim(what)//' at symprec =',symprec,' Angstrom (spglib: '//trim(text)//')'
		msg = line

	end subroutine ssg_spglib_error

	subroutine ssg_c_string(p,s)

		! s = the NUL-terminated C string at the address p (blank-padded, cut at len(s))

		type(c_ptr),intent(in) :: p
		character(len=*),intent(out) :: s

		character(kind=c_char),pointer :: c(:)
		integer :: i

		s = ''
		if (.not. c_associated(p)) return
		call c_f_pointer(p,c,(/ len(s) /))
		do i=1,len(s)
			if (c(i) == c_null_char) exit
			s(i:i) = c(i)
		end do

	end subroutine ssg_c_string

	subroutine ssg_c_chars(c,s)

		! s = the NUL-terminated C string in the array c (blank-padded, cut at len(s))

		character(kind=c_char),intent(in) :: c(:)
		character(len=*),intent(out) :: s

		integer :: i

		s = ''
		do i=1,min(size(c),len(s))
			if (c(i) == c_null_char) exit
			s(i:i) = c(i)
		end do

	end subroutine ssg_c_chars
#endif

end module sym_spglib
