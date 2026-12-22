!> Mapping, updates and device addresses of arrays on the device (OpenMP target).
!!
!! The arrays have explicit shape, so that only their data is mapped (no descriptor).
!! Without USE_GPU all routines work on the host arrays.
module mod_device_arrays
  use iso_c_binding
  use mod_integer_types

  implicit none

  private
  public :: device_enter, device_exit, device_update_to, device_update_from, device_loc, device_pointer
  public :: device_copy, device_divide, device_fill, device_gather, device_scatter, device_sum_over_ranks

  !> Map an array to the device (copy: transfer its values)
  interface device_enter
    module procedure device_enter_r8, device_enter_i4, device_enter_i8
  end interface device_enter

  !> Remove the device copy of an array
  interface device_exit
    module procedure device_exit_r8, device_exit_i4, device_exit_i8
  end interface device_exit

  !> Copy the values of a mapped array from the host to the device
  interface device_update_to
    module procedure device_update_to_r8
  end interface device_update_to

  !> Copy the values of a mapped array from the device to the host
  interface device_update_from
    module procedure device_update_from_r8
  end interface device_update_from

  !> Device address of a mapped array. nvfortran does not translate the address with use_device_addr,
  !! hence omp_get_mapped_ptr.
  interface device_loc
    module procedure device_loc_r8, device_loc_i4, device_loc_i8
  end interface device_loc

  contains

  subroutine device_enter_r8(a, n, copy)
    integer(kind=c_int64_t), intent(in) :: n
    real(kind=c_double),     intent(in) :: a(n)
    logical,                 intent(in) :: copy
#ifdef USE_GPU
    if (copy) then
      !$omp target enter data map(to: a)
    else
      !$omp target enter data map(alloc: a)
    endif
#endif
  end subroutine device_enter_r8

  subroutine device_enter_i4(a, n, copy)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int),     intent(in) :: a(n)
    logical,                 intent(in) :: copy
#ifdef USE_GPU
    if (copy) then
      !$omp target enter data map(to: a)
    else
      !$omp target enter data map(alloc: a)
    endif
#endif
  end subroutine device_enter_i4

  subroutine device_enter_i8(a, n, copy)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int64_t), intent(in) :: a(n)
    logical,                 intent(in) :: copy
#ifdef USE_GPU
    if (copy) then
      !$omp target enter data map(to: a)
    else
      !$omp target enter data map(alloc: a)
    endif
#endif
  end subroutine device_enter_i8

  subroutine device_exit_r8(a, n)
    integer(kind=c_int64_t), intent(in) :: n
    real(kind=c_double),     intent(in) :: a(n)
#ifdef USE_GPU
    !$omp target exit data map(delete: a)
#endif
  end subroutine device_exit_r8

  subroutine device_exit_i4(a, n)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int),     intent(in) :: a(n)
#ifdef USE_GPU
    !$omp target exit data map(delete: a)
#endif
  end subroutine device_exit_i4

  subroutine device_exit_i8(a, n)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int64_t), intent(in) :: a(n)
#ifdef USE_GPU
    !$omp target exit data map(delete: a)
#endif
  end subroutine device_exit_i8

  subroutine device_update_to_r8(a, n)
    integer(kind=c_int64_t), intent(in) :: n
    real(kind=c_double),     intent(in) :: a(n)
#ifdef USE_GPU
    !$omp target update to(a)
#endif
  end subroutine device_update_to_r8

  subroutine device_update_from_r8(a, n)
    integer(kind=c_int64_t), intent(in)    :: n
    real(kind=c_double),     intent(inout) :: a(n)
#ifdef USE_GPU
    !$omp target update from(a)
#endif
  end subroutine device_update_from_r8

  function device_loc_r8(a, n) result(address)
#ifdef USE_GPU
    use omp_lib, only: omp_get_mapped_ptr, omp_get_default_device
#endif
    integer(kind=c_int64_t), intent(in) :: n
    real(kind=c_double),     target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    address = omp_get_mapped_ptr(c_loc(a), omp_get_default_device())
#else
    address = c_loc(a)
#endif
  end function device_loc_r8

  function device_loc_i4(a, n) result(address)
#ifdef USE_GPU
    use omp_lib, only: omp_get_mapped_ptr, omp_get_default_device
#endif
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int),     target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    address = omp_get_mapped_ptr(c_loc(a), omp_get_default_device())
#else
    address = c_loc(a)
#endif
  end function device_loc_i4

  function device_loc_i8(a, n) result(address)
#ifdef USE_GPU
    use omp_lib, only: omp_get_mapped_ptr, omp_get_default_device
#endif
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int64_t), target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    address = omp_get_mapped_ptr(c_loc(a), omp_get_default_device())
#else
    address = c_loc(a)
#endif
  end function device_loc_i8

  !> Pointer to the device copy of a mapped array, to be passed to a GPU-aware MPI library
  function device_pointer(a, n) result(p)
    integer(kind=c_int64_t), intent(in)       :: n
    real(kind=c_double),     target           :: a(n)
    real(kind=c_double), pointer, contiguous  :: p(:)
    call c_f_pointer(device_loc_r8(a, n), p, (/ n /))
  end function device_pointer

  !> x = value (mapped array)
  subroutine device_fill(n, value, x)
    integer(kind=c_int64_t), intent(in)    :: n
    real(kind=c_double),     intent(in)    :: value
    real(kind=c_double),     intent(inout) :: x(n)
    integer(kind=c_int64_t) :: i
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(tofrom: x)
#endif
    do i = 1, n
      x(i) = value
    enddo
  end subroutine device_fill

  !> y = x (mapped arrays)
  subroutine device_copy(n, x, y)
    integer(kind=c_int64_t), intent(in)    :: n
    real(kind=c_double),     intent(in)    :: x(n)
    real(kind=c_double),     intent(inout) :: y(n)
    integer(kind=c_int64_t) :: i
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: x) map(tofrom: y)
#endif
    do i = 1, n
      y(i) = x(i)
    enddo
  end subroutine device_copy

  !> z = x / y (mapped arrays)
  subroutine device_divide(n, x, y, z)
    integer(kind=c_int64_t), intent(in)    :: n
    real(kind=c_double),     intent(in)    :: x(n), y(n)
    real(kind=c_double),     intent(inout) :: z(n)
    integer(kind=c_int64_t) :: i
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: x, y) map(tofrom: z)
#endif
    do i = 1, n
      z(i) = x(i)/y(i)
    enddo
  end subroutine device_divide

  !> y(offset_y+i) = x(index(offset_index+i)), i = 1..n (mapped arrays)
  subroutine device_gather(n, n_index, offset_index, index, n_x, x, n_y, offset_y, y)
    integer(kind=int_all),   intent(in)    :: n, n_index, offset_index, n_x, n_y, offset_y
    integer(kind=int_all),   intent(in)    :: index(n_index)
    real(kind=c_double),     intent(in)    :: x(n_x)
    real(kind=c_double),     intent(inout) :: y(n_y)
    integer(kind=int_all) :: i
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: index, x) map(tofrom: y)
#else
    !$omp parallel do
#endif
    do i = 1, n
      y(offset_y+i) = x(index(offset_index+i))
    enddo
  end subroutine device_gather

  !> y(index(i)) = x(i), i = 1..n (mapped arrays, no index occurs twice)
  subroutine device_scatter(n, index, x, y)
    integer(kind=int_all),   intent(in)    :: n
    integer(kind=int_all),   intent(in)    :: index(n)
    real(kind=c_double),     intent(in)    :: x(n)
    real(kind=c_double),     intent(inout) :: y(n)
    integer(kind=int_all) :: i
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: index, x) map(tofrom: y)
#else
    !$omp parallel do
#endif
    do i = 1, n
      y(index(i)) = x(i)
    enddo
  end subroutine device_scatter

  !> Sum of a mapped array over the MPI ranks; x is zero on ranks that do not contribute
  subroutine device_sum_over_ranks(n, x, contributes, comm)
    use mpi_mod
    integer,             intent(in)    :: n
    real(kind=c_double), intent(inout) :: x(n)
    logical,             intent(in)    :: contributes
    integer,             intent(in)    :: comm
    integer :: n_mpi, ierr
    real(kind=c_double), pointer, contiguous :: x_device(:)

    call MPI_COMM_SIZE(comm, n_mpi, ierr)
    if (n_mpi .eq. 1) return

#if (defined USE_GPU) && (defined USE_GPU_AWARE_MPI)
    x_device => device_pointer(x, int(n,c_int64_t))
    call MPI_AllReduce(MPI_IN_PLACE,x_device,n,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
#else
    if (contributes) then
      call device_update_from(x, int(n,c_int64_t))
    else
      x(1:n) = 0.d0
    endif
    call MPI_AllReduce(MPI_IN_PLACE,x,n,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    call device_update_to(x, int(n,c_int64_t))
#endif
  end subroutine device_sum_over_ranks

end module mod_device_arrays
