module bse_elpa

	! The ELPA solver object of the distributed diagonalizations (BSE_ALGO= elpa, elpa1, elpa2): the only place where its
	! options are set.  The caller runs solver%eigenvectors or %eigenvalues between elpa_start and elpa_stop.

#if defined(MPI) && defined(ELPA)
	use mpi
	use elpa
	implicit none
	private
	public :: elpa_start,elpa_stop,elpa_check

#ifndef ELPA_API_VERSION
#define ELPA_API_VERSION 20211125
#endif

contains

	subroutine elpa_start(solver,n,nev,nrows,ncols,nblk,myrow,mycol,nthreads,stage)

		! matrix of dimension n in blocks of nblk, nrows x ncols of it on this process; nev lowest eigenpairs; stage 1 or 2

		class(elpa_t),pointer,intent(out) :: solver
		integer,intent(in) :: n,nev,nrows,ncols,nblk,myrow,mycol,nthreads,stage
		integer :: status

		status = elpa_init(ELPA_API_VERSION)
		call elpa_check(status,'elpa_init',MPI_COMM_WORLD)
		solver => elpa_allocate(status)
		call elpa_check(status,'elpa_allocate',MPI_COMM_WORLD)
		call set_int('na',n)
		call set_int('nev',nev)
		call set_int('local_nrows',nrows)
		call set_int('local_ncols',ncols)
		call set_int('nblk',nblk)
		call set_int('mpi_comm_parent',MPI_COMM_WORLD)
		call set_int('process_row',myrow)
		call set_int('process_col',mycol)
		call set_int('omp_threads',nthreads)
		status = solver%setup()
		call elpa_check(status,'elpa setup',MPI_COMM_WORLD)
		call set_int('solver',merge(ELPA_SOLVER_2STAGE,ELPA_SOLVER_1STAGE,stage == 2))

	contains

		subroutine set_int(key,value)
			character(len=*),intent(in) :: key
			integer,intent(in) :: value
			call solver%set(key,value,status)
			call elpa_check(status,'set '//key,MPI_COMM_WORLD)
		end subroutine set_int

	end subroutine elpa_start


	subroutine elpa_stop(solver)

		class(elpa_t),pointer,intent(inout) :: solver
		integer :: status

		call elpa_deallocate(solver,status)
		call elpa_check(status,'elpa_deallocate',MPI_COMM_WORLD)
		call elpa_uninit(status)
		call elpa_check(status,'elpa_uninit',MPI_COMM_WORLD)

	end subroutine elpa_stop


	subroutine elpa_check(status,operation,comm)

		integer,intent(in) :: status,comm
		character(len=*),intent(in) :: operation
		integer :: mpi_ierr

		if (status /= ELPA_OK) then
			write(*,*) 'ELPA failed during ',trim(operation),'; status = ',status
			call MPI_ABORT(comm,1,mpi_ierr)
			stop
		end if

	end subroutine elpa_check
#endif

end module bse_elpa
