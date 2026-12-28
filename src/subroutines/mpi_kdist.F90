! k-point distribution among MPI ranks for the tools that only had OpenMP (bands, DOS, Boltzmann).
! Without MPI, or with one rank, every routine leaves the data as it is.
module mpi_kdist

#ifdef MPI
	use mpi
#endif
	implicit none

contains

	subroutine kdist_info(rank,nranks)
	integer,intent(out) :: rank,nranks
	integer :: ierr

	rank = 0
	nranks = 1
#ifdef MPI
	call MPI_Comm_Rank(MPI_Comm_World,rank,ierr)
	call MPI_Comm_Size(MPI_Comm_World,nranks,ierr)
#endif
	end subroutine kdist_info

	! block kfirst..klast of this rank, empty (klast < kfirst) when there are more ranks than k points
	subroutine kdist_range(nk,kfirst,klast)
	integer,intent(in) :: nk
	integer,intent(out) :: kfirst,klast
	integer :: rank,nranks

	call kdist_info(rank,nranks)
	call ipa_kblock(nranks,rank,nk,kfirst,klast)
	end subroutine kdist_range

	! as in the BSE solver, only rank 0 reads the Hamiltonian and writes the output files
	logical function kdist_root()
	integer :: rank,nranks

	call kdist_info(rank,nranks)
	kdist_root = rank == 0
	end function kdist_root

	subroutine kdist_sum_r(a,n)
	integer,intent(in) :: n
	real,intent(inout) :: a(*)
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_REAL,MPI_SUM,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_sum_r

	subroutine kdist_sum_i(a,n)
	integer,intent(in) :: n
	integer,intent(inout) :: a(*)
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_INTEGER,MPI_SUM,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_sum_i

	subroutine kdist_sum_d(a,n)
	integer,intent(in) :: n
	real(kind=8),intent(inout) :: a(*)
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_sum_d

	subroutine kdist_sum_c(a,n)
	integer,intent(in) :: n
	complex,intent(inout) :: a(*)
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_COMPLEX,MPI_SUM,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_sum_c

	subroutine kdist_sum_z(a,n)
	integer,intent(in) :: n
	complex(kind=8),intent(inout) :: a(*)
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_DOUBLE_COMPLEX,MPI_SUM,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_sum_z

	subroutine kdist_barrier()
#ifdef MPI
	integer :: ierr
	call MPI_Barrier(MPI_Comm_World,ierr)
#endif
	end subroutine kdist_barrier

	subroutine kdist_min_r(a)
	real,intent(inout) :: a
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,1,MPI_REAL,MPI_MIN,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_min_r

	subroutine kdist_max_r(a)
	real,intent(inout) :: a
	integer :: rank,nranks,ierr

	call kdist_info(rank,nranks)
	if (nranks == 1) return
#ifdef MPI
	call MPI_Allreduce(MPI_IN_PLACE,a,1,MPI_REAL,MPI_MAX,MPI_Comm_World,ierr)
#endif
	end subroutine kdist_max_r

end module mpi_kdist
