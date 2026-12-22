!> Common interface of the sparse direct solver libraries (PaStiX, MUMPS, STRUMPACK, cuDSS).
!!
!! Each library extends type_DIRECT_SOLVER and provides the steps of a solve:
!!   prepare    convert the matrix and pass it to the library (initializes the library on the first call)
!!   analyze    ordering and symbolic factorization (once per matrix structure)
!!   factorize  numerical factorization
!!   solve      in-place solution for a right-hand side on the host
!!   finalize   free the library instance
module mod_direct_solver
  use mod_integer_types
  use data_structure, only: type_SP_MATRIX, type_RHS

  implicit none

  private
  public :: type_DIRECT_SOLVER

  type, abstract :: type_DIRECT_SOLVER
    integer :: comm        = 0          !< communicator over which the matrix is distributed
    logical :: initialized = .false.    !< the library instance exists
    logical :: analyzed    = .false.    !< the analysis of the current matrix structure is available
    logical :: equilibrium = .false.    !< equilibrium system (duplicate matrix entries)
    logical :: projection  = .false.    !< projection system (matrix on rank zero, multiple rhs)
    logical :: refine      = .false.    !< iterative refinement of the solution (if available)
  contains
    procedure(direct_prepare),  deferred :: prepare
    procedure(direct_matrix),   deferred :: analyze
    procedure(direct_matrix),   deferred :: factorize
    procedure(direct_solve),    deferred :: solve
    procedure(direct_self),     deferred :: finalize

    procedure :: release_matrix      => direct_release_matrix_none
    procedure :: release_factors     => direct_release_factors_none
    procedure :: solve_device        => direct_solve_device_on_host
    procedure :: pc_row_distributed  => direct_false
    procedure :: pc_col_distributed  => direct_false
    procedure :: takes_matrix_arrays => direct_false
    procedure :: matrix_on_device    => direct_false

    procedure, non_overridable :: factorize_all => direct_factorize_all
    procedure, non_overridable :: solve_all     => direct_solve_all
  end type type_DIRECT_SOLVER

  abstract interface

    !> Hand the matrix (and the vector that will hold the right-hand side) to the library
    subroutine direct_prepare(self, a_mat, rhs_vec, tag)
      import :: type_DIRECT_SOLVER, type_SP_MATRIX, type_RHS
      class(type_DIRECT_SOLVER), intent(inout) :: self
      type(type_SP_MATRIX),      intent(inout) :: a_mat
      type(type_RHS),            intent(inout) :: rhs_vec
      integer,                   intent(in)    :: tag      !< tag for log file output (no output if negative)
    end subroutine direct_prepare

    subroutine direct_matrix(self, a_mat)
      import :: type_DIRECT_SOLVER, type_SP_MATRIX
      class(type_DIRECT_SOLVER), intent(inout) :: self
      type(type_SP_MATRIX),      intent(inout) :: a_mat
    end subroutine direct_matrix

    !> Solve for the right-hand side in rhs_vec; rhs_vec holds the solution on return
    subroutine direct_solve(self, rhs_vec)
      import :: type_DIRECT_SOLVER, type_RHS
      class(type_DIRECT_SOLVER), intent(inout) :: self
      type(type_RHS),            intent(inout) :: rhs_vec
    end subroutine direct_solve

    subroutine direct_self(self)
      import :: type_DIRECT_SOLVER
      class(type_DIRECT_SOLVER), intent(inout) :: self
    end subroutine direct_self

  end interface

  contains

  !> Pass a_mat to the direct solver and factorize it
  subroutine direct_factorize_all(self, a_mat, rhs_vec, tag)
    use mpi_mod
    use mod_clock

    class(type_DIRECT_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),      intent(inout) :: a_mat
    type(type_RHS),            intent(inout) :: rhs_vec
    integer,                   intent(in)    :: tag        !< tag for log file output (no output if negative)

    type(clcktype) :: t0, t1
    real*8         :: tsecond
    integer        :: my_id, ierr
    logical        :: verbose

    call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
    verbose = (tag .ge. 0) .and. (my_id .eq. 0)

    call self%prepare(a_mat, rhs_vec, tag)

    if (.not. self%analyzed) then
      call clck_time(t0)

      call self%analyze(a_mat)

      call clck_time(t1); call clck_ldiff(t0,t1,tsecond)
      if (verbose) write(*,FMT_TIMING) tag, '## Elapsed time analysis:', tsecond
    endif

    call clck_time(t0)

    call self%factorize(a_mat)

    call clck_time(t1); call clck_ldiff(t0,t1,tsecond)
    if (verbose) write(*,FMT_TIMING) tag, '## Elapsed time factorize:', tsecond

    call self%release_matrix(a_mat)

  end subroutine direct_factorize_all


  !> Solve a_mat x = rhs_vec with a direct solver; rhs_vec holds the solution on return.
  !! With solve_only the existing factorization is used.
  subroutine direct_solve_all(self, a_mat, rhs_vec, solve_only, tag)
    use mpi_mod
    use mod_clock

    class(type_DIRECT_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),      intent(inout) :: a_mat
    type(type_RHS),            intent(inout) :: rhs_vec
    logical,                   intent(in)    :: solve_only
    integer,                   intent(in)    :: tag        !< tag for log file output (no output if negative)

    type(clcktype) :: t0, t1
    real*8         :: tsecond
    integer        :: my_id, ierr
    logical        :: verbose

    call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
    verbose = (tag .ge. 0) .and. (my_id .eq. 0)

    if (.not. solve_only) call self%factorize_all(a_mat, rhs_vec, tag)

    call clck_time(t0)

    call self%solve(rhs_vec)

    call clck_time(t1); call clck_ldiff(t0,t1,tsecond)
    if (verbose) write(*,FMT_TIMING) tag, '## Elapsed time solve:', tsecond

  end subroutine direct_solve_all


  !> Solve for a right-hand side on the device (rhs_vec%val is mapped). Default: solve on the host.
  subroutine direct_solve_device_on_host(self, rhs_vec)
    class(type_DIRECT_SOLVER), intent(inout) :: self
    type(type_RHS),            intent(inout) :: rhs_vec

#ifdef USE_GPU
    !$omp target update from(rhs_vec%val(1:rhs_vec%n))
#endif

    call self%solve(rhs_vec)

#ifdef USE_GPU
    !$omp target update to(rhs_vec%val(1:rhs_vec%n))
#endif

  end subroutine direct_solve_device_on_host


  !> Free matrix data that is not needed after the factorization (default: nothing)
  subroutine direct_release_matrix_none(self, a_mat)
    class(type_DIRECT_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),      intent(inout) :: a_mat
  end subroutine direct_release_matrix_none


  !> Free the factors before the next matrix is built (default: nothing)
  subroutine direct_release_factors_none(self)
    class(type_DIRECT_SOLVER), intent(inout) :: self
  end subroutine direct_release_factors_none


  !> Default of the library properties:
  !!   pc_row_distributed   preconditioner matrix distributed by rows
  !!   pc_col_distributed   preconditioner matrix distributed by columns
  !!   takes_matrix_arrays  the library frees irn, jcn and val of the input matrix
  !!   matrix_on_device     the library reads the matrix values on the device
  logical function direct_false(self)
    class(type_DIRECT_SOLVER), intent(in) :: self
    direct_false = .false.
  end function direct_false

end module mod_direct_solver
