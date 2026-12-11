!> Vector operations of the Krylov solvers, on the host (BLAS) or on the device (OpenMP target).
!!
!! With on_device the arrays are mapped to the device (see mod_device_arrays) and the operation
!! works on the device copies: nothing passes through host memory except the small coefficient
!! vectors. Without USE_GPU the device variants are plain loops on the host.
module mod_krylov_vectors

  implicit none

  private
  public :: kry_copy, kry_scale, kry_residual, kry_norm, kry_dots, kry_add_columns

  contains

  !> y = x
  subroutine kry_copy(on_device, n, x, y)
    use mod_device_arrays, only: device_copy
    use iso_c_binding,     only: c_int64_t

    logical,      intent(in)    :: on_device
    integer,      intent(in)    :: n
    real(kind=8), intent(in)    :: x(n)
    real(kind=8), intent(inout) :: y(n)

    external :: dcopy

    if (.not. on_device) then
      call dcopy(n, x, 1, y, 1)
    else
      call device_copy(int(n,c_int64_t), x, y)
    endif

  end subroutine kry_copy


  !> x = alpha * x
  subroutine kry_scale(on_device, n, alpha, x)
    logical,      intent(in)    :: on_device
    integer,      intent(in)    :: n
    real(kind=8), intent(in)    :: alpha
    real(kind=8), intent(inout) :: x(n)

    integer :: i

    external :: dscal

    if (.not. on_device) then
      call dscal(n, alpha, x, 1)
    else
#ifdef USE_GPU
      !$omp target teams distribute parallel do map(tofrom: x)
#else
      !$omp parallel do
#endif
      do i = 1, n
        x(i) = alpha*x(i)
      enddo
    endif

  end subroutine kry_scale


  !> x = b - x
  subroutine kry_residual(on_device, n, b, x)
    logical,      intent(in)    :: on_device
    integer,      intent(in)    :: n
    real(kind=8), intent(in)    :: b(n)
    real(kind=8), intent(inout) :: x(n)

    integer :: i

    external :: daxpby

    if (.not. on_device) then
      call daxpby(n, 1.d0, b, 1, -1.d0, x, 1)
    else
#ifdef USE_GPU
      !$omp target teams distribute parallel do map(to: b) map(tofrom: x)
#else
      !$omp parallel do
#endif
      do i = 1, n
        x(i) = b(i) - x(i)
      enddo
    endif

  end subroutine kry_residual


  !> Euclidean norm of x
  function kry_norm(on_device, n, x)
    logical,      intent(in) :: on_device
    integer,      intent(in) :: n
    real(kind=8), intent(in) :: x(n)
    real(kind=8)             :: kry_norm

    integer      :: i
    real(kind=8) :: sum_sq

    real(kind=8), external :: dnrm2

    if (.not. on_device) then
      kry_norm = dnrm2(n, x, 1)
    else
      sum_sq = 0.d0
#ifdef USE_GPU
      !$omp target teams distribute parallel do reduction(+:sum_sq) map(to: x) map(tofrom: sum_sq)
#else
      !$omp parallel do reduction(+:sum_sq)
#endif
      do i = 1, n
        sum_sq = sum_sq + x(i)*x(i)
      enddo
      kry_norm = sqrt(sum_sq)
    endif

  end function kry_norm


  !> s(j) = V(:,j) . x for the columns j = 1, ..., k
  subroutine kry_dots(on_device, n, k, V, x, s)
    logical,      intent(in)    :: on_device
    integer,      intent(in)    :: n, k
    real(kind=8), intent(in)    :: V(n,k)
    real(kind=8), intent(in)    :: x(n)
    real(kind=8), intent(inout) :: s(k)

    integer      :: i, j
    real(kind=8) :: sum_j

    external :: dgemv

    if (.not. on_device) then
      call dgemv('C', n, k, 1.d0, V, n, x, 1, 0.d0, s, 1)
    else
#ifdef USE_GPU
      !$omp target teams distribute private(i, sum_j) map(to: V, x) map(from: s)
#endif
      do j = 1, k
        sum_j = 0.d0
        !$omp parallel do reduction(+:sum_j)
        do i = 1, n
          sum_j = sum_j + V(i,j)*x(i)
        enddo
        s(j) = sum_j
      enddo
    endif

  end subroutine kry_dots


  !> x = x + alpha * sum_j V(:,j) s(j) for the columns j = 1, ..., k
  subroutine kry_add_columns(on_device, n, k, alpha, V, s, x)
    logical,      intent(in)    :: on_device
    integer,      intent(in)    :: n, k
    real(kind=8), intent(in)    :: alpha
    real(kind=8), intent(in)    :: V(n,k)
    real(kind=8), intent(in)    :: s(k)
    real(kind=8), intent(inout) :: x(n)

    integer      :: i, j
    real(kind=8) :: sum_i

    external :: dgemv

    if (.not. on_device) then
      call dgemv('N', n, k, alpha, V, n, s, 1, 1.d0, x, 1)
    else
#ifdef USE_GPU
      !$omp target teams distribute parallel do private(j, sum_i) map(to: V, s) map(tofrom: x)
#else
      !$omp parallel do private(j, sum_i)
#endif
      do i = 1, n
        sum_i = 0.d0
        do j = 1, k
          sum_i = sum_i + V(i,j)*s(j)
        enddo
        x(i) = x(i) + alpha*sum_i
      enddo
    endif

  end subroutine kry_add_columns

end module mod_krylov_vectors
