module mpi_mod

! backwards compatibility
#ifdef LAHEY
#define INCLUDE_MPIFH 1
#endif

#ifndef INCLUDE_MPIFH
#ifdef MPI_F08
  use mpi_f08
#else
  use mpi
#endif
#endif

  implicit none

  ! --- If 
#ifdef INCLUDE_MPIFH
  include 'mpif.h'
#endif
  !> Number of mpi tasks per node. 
  !> Will be determined by calling get_tasks_per_node.
  integer, private :: mpi_tasks_per_node = -1 
  
  contains
  
  !> Returns the number of MPI tasks per node.
  !! The number of tasks is determined at the first call to this function,
  !! and cached into the mpi_tasks_per_node module variable.
  !! The first call has a collective communication, therefore must be called by every task.
  integer function get_tasks_per_node()
    integer :: comm, ierr, myrank
    if (mpi_tasks_per_node < 0) then
      ! First call.
#if MPI_VERSION >= 3
      ! We create a shared memory communicator, and count the number of tasks in it.
      call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, comm, ierr)
      call MPI_Comm_size(comm, mpi_tasks_per_node, ierr)
      call MPI_Comm_free(comm, ierr)
#else
      ! MPI_COMM_TYPE_SHARED is only available since MPI 3.0
      ierr = 1
#endif
      if (ierr.ne.0 .or. mpi_tasks_per_node < 1) then
        ! We set a safe default in case there was an error
        mpi_tasks_per_node = 1
        call MPI_Comm_rank(MPI_COMM_WORLD, myrank, ierr)
        if (myrank == 0) then
          write(*,*) 'Could not determine the number of MPI tasks per node.'
          write(*,*) 'This information would be used to limit the number of PaStiX threads per node.'
          write(*,*) 'In case you are using pastix_maxthrd, then you should compile with MPI 3,'
          write(*,*) 'otherwise you can ignore this message.'
        endif
      endif
    endif
    get_tasks_per_node = mpi_tasks_per_node
  end function get_tasks_per_node

#ifdef USE_GPU
  subroutine check_omp_default_device
    implicit none
    integer :: mpi_rank, mpi_size, ierr, device
    character(len=255) :: device_env
    integer :: status
    integer :: length_of_value
    logical :: omp_available

    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, ierr)

    ! Initialize the environment variable length
    device_env = ''
    call get_environment_variable('OMP_DEFAULT_DEVICE', device_env, status=status)

    ! Check if the environment variable was found
    if (len_trim(device_env) > 0) then
        read(device_env, *) device
        call omp_set_default_device(device)
        write(*,*) 'MPI Rank ', mpi_rank, ' using GPU ', device
    else
        write(*,*) 'MPI Rank ', mpi_rank, ' could not determine GPU device'
    end if

  end subroutine check_omp_default_device

  subroutine omp_set_default_device(device)
    ! Declaration of OpenMP runtime function to set the default device
    use iso_c_binding
    integer(kind=C_INT), intent(in) :: device
    interface
        subroutine omp_set_default_device_f(device) bind(C, name="omp_set_default_device")
          use iso_c_binding
          integer(kind=C_INT), value :: device
        end subroutine omp_set_default_device_f
    end interface
    call omp_set_default_device_f(device)
  end subroutine omp_set_default_device

#endif

  
  
end module mpi_mod
