!> Host arrays with a copy on the device (OpenMP target): mapping, updates, device addresses and
!! elementary device kernels for libraries that work on device memory.
!!
!! All routines take the array with explicit shape, so that only its data is passed and mapped
!! (no array descriptor, no enclosing derived type). Without USE_GPU nothing is mapped, the device
!! address is the host address and the kernels run on the host.
module mod_device_arrays
  use iso_c_binding

  implicit none

  private
  public :: device_enter, device_exit, device_update_to, device_update_from, device_loc
  public :: device_copy, device_divide

  !> Map an array to the device (copy: with its values; otherwise the device copy is undefined)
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

  !> Device address of a mapped array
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
    integer(kind=c_int64_t), intent(in) :: n
    real(kind=c_double),     target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    !$omp target data use_device_addr(a)
    address = c_loc(a)
    !$omp end target data
#else
    address = c_loc(a)
#endif
  end function device_loc_r8

  function device_loc_i4(a, n) result(address)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int),     target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    !$omp target data use_device_addr(a)
    address = c_loc(a)
    !$omp end target data
#else
    address = c_loc(a)
#endif
  end function device_loc_i4

  function device_loc_i8(a, n) result(address)
    integer(kind=c_int64_t), intent(in) :: n
    integer(kind=c_int64_t), target     :: a(n)
    type(c_ptr)                         :: address
#ifdef USE_GPU
    !$omp target data use_device_addr(a)
    address = c_loc(a)
    !$omp end target data
#else
    address = c_loc(a)
#endif
  end function device_loc_i8

  !> y = x on the device (both arrays are mapped)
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

  !> z = x / y on the device (all arrays are mapped)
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

end module mod_device_arrays
