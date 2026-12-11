!> MUMPS direct solver (distributed matrix input; centralized input for the projection system)
module mod_mumps
#ifdef USE_MUMPS
  use mod_direct_solver, only: type_DIRECT_SOLVER

  include "dmumps_struc.h"

  type, extends(type_DIRECT_SOLVER) :: type_MUMPS_SOLVER

    real(kind=8), dimension(:), pointer          :: solution_scaling => Null()    !< matrix column scaling to be applied to solution vector
    logical                                      :: scaled      = .false.

    type(DMUMPS_STRUC)  :: mumps_par
    integer             :: mumps_ordering
    logical             :: use_BLR_compression
    real(kind=8)        :: epsilon_BLR

  contains
    procedure :: prepare   => mumps_prepare
    procedure :: analyze   => mumps_analyze
    procedure :: factorize => mumps_factorize
    procedure :: solve     => mumps_solve
    procedure :: finalize  => mumps_finalize
  end type type_MUMPS_SOLVER

  private
  public :: type_MUMPS_SOLVER

  contains

  !> Scale the matrix by columns and create the MUMPS instance on the first call
  subroutine mumps_prepare(self, a_mat, rhs_vec, tag)
    use mod_integer_types
    use data_structure, only: type_SP_MATRIX, type_RHS
    implicit none

    class(type_MUMPS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat
    type(type_RHS),           intent(inout) :: rhs_vec
    integer,                  intent(in)    :: tag

    integer(kind=int_all)    :: i

    external :: scale_by_cols

    if (.not. self%projection) then
      call scale_by_cols(a_mat)

      if (associated(self%solution_scaling)) then
        deallocate(self%solution_scaling); self%solution_scaling => Null()
      endif
      allocate(self%solution_scaling(a_mat%ng))
      do i = 1, a_mat%ng
        self%solution_scaling(i) = a_mat%column_scaling(i)
      enddo
      self%scaled = .true.
    endif

    if (.not. self%initialized) then
      call mumps_initialize(self, a_mat%comm)
    endif

  end subroutine mumps_prepare

  subroutine mumps_initialize(mmss,comm)
    use phys_module, only: mumps_ordering, epsilon_BLR, use_BLR_compression
    implicit none

    class(type_MUMPS_SOLVER)           :: mmss
    integer :: comm

    mmss%comm = comm ! normal communicator, doesnt work wor MPI_COMM_SELF

    mmss%mumps_ordering      = mumps_ordering
    mmss%use_BLR_compression = use_BLR_compression
    mmss%epsilon_BLR         = epsilon_BLR

    mmss%mumps_par%COMM = mmss%comm                   ! Define a communicator for mumps

    mmss%mumps_par%JOB = -1
    mmss%mumps_par%SYM = 0
    mmss%mumps_par%PAR = 1
    mmss%mumps_par%icntl(13) = -1

    call  DMUMPS(mmss%mumps_par)                        ! Initialize an instance of mumps

    mmss%mumps_par%icntl(2)  = -1                       ! Verbosity levels
    mmss%mumps_par%icntl(3)  = -1
    mmss%mumps_par%icntl(4)  = 6

    if (.not. mmss%projection) then
      mmss%mumps_par%icntl(14) = 80                       ! memory working space increase for projection
    else
      mmss%mumps_par%icntl(14) = 20
    endif
    !mmss%mumps_par%icntl(15) = 0                       ! memory balance only, 1: flops

    mmss%initialized = .true.

  end subroutine mumps_initialize

  subroutine mumps_analyze(self,a_mat)

    use data_structure, only: type_SP_MATRIX
    implicit none

    class(type_MUMPS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat

    self%mumps_par%JOB = 1                                  ! Analysis, only needed when grid has changed

    if (.not. self%projection) then
      self%mumps_par%A_loc   => a_mat%val
      self%mumps_par%irn_loc => a_mat%irn
      self%mumps_par%jcn_loc => a_mat%jcn

      self%mumps_par%n      = a_mat%ng
      self%mumps_par%nz_loc = a_mat%nnz

      self%mumps_par%icntl(7)  = self%mumps_ordering               ! ordering option (7:automatic, 3:Scotch, 4:PORD, 5:METIS), default: 7
      self%mumps_par%icntl(8)  = 7                            ! row and column scaling  7: automatic scaling
      self%mumps_par%icntl(18) = 3
      self%mumps_par%icntl(14) = 50                           ! MAXS

      if (self%use_BLR_compression) then
        self%mumps_par%icntl(35) = 1                          ! Block-low-rank (BLR) compression. 0: off (default), 1: automatic, 2: factorisation and solution, 3: only factorisation
        self%mumps_par%cntl(7)   = self%epsilon_BLR                ! Accuracy of BLR approximation
      endif

    else
      self%mumps_par%A       => a_mat%val
      self%mumps_par%irn     => a_mat%irn
      self%mumps_par%jcn     => a_mat%jcn

      self%mumps_par%n      = a_mat%ng
      self%mumps_par%nz     = a_mat%nnz

      self%mumps_par%icntl(2)  = 6 ! print diagnostics, statistics and warnings to stderr
      self%mumps_par%icntl(4)  = 1 ! print errors(1), debug(2), much(3)
      self%mumps_par%icntl(5)  = 0 ! assembled form
      self%mumps_par%icntl(7)  = 7 ! compute symmetric permutation (PORD or SCOTCH autoselect)
      self%mumps_par%icntl(8)  = 8 ! scaling
      self%mumps_par%icntl(14) = 80 ! memory relaxation parameter
      self%mumps_par%icntl(18) = 0 ! centralized input matrix (i.e. only on cpu 0)
    endif

    call DMUMPS(self%mumps_par)

    self%analyzed = .true.

  end subroutine mumps_analyze

  subroutine mumps_factorize(self,a_mat)

    use data_structure, only: type_SP_MATRIX
    implicit none

    class(type_MUMPS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat

    if (.not. self%projection) then
      self%mumps_par%A_loc   => a_mat%val
      self%mumps_par%irn_loc => a_mat%irn
      self%mumps_par%jcn_loc => a_mat%jcn
    else
      self%mumps_par%A       => a_mat%val
      self%mumps_par%irn     => a_mat%irn
      self%mumps_par%jcn     => a_mat%jcn
    endif

    self%mumps_par%JOB = 2                                   ! factorisation
    call DMUMPS(self%mumps_par)

    self%analyzed = .true.

    return

  end subroutine mumps_factorize

  !> Solve for the right-hand side in rhs_vec (all right-hand sides for the projection system)
  subroutine mumps_solve(self,rhs_vec)
    use mod_integer_types
    use mpi_mod
    use data_structure, only: type_RHS

    implicit none

    class(type_MUMPS_SOLVER), intent(inout) :: self
    type(type_RHS),           intent(inout) :: rhs_vec
    integer(kind=int_all)   :: k
    integer                 :: ierr

    if (self%projection) then
      call mumps_solve_multiple(self, rhs_vec)
      return
    endif

    self%mumps_par%rhs => rhs_vec%val

    self%mumps_par%JOB = 3                                   ! Solve

    call DMUMPS(self%mumps_par)

    call MPI_Bcast(self%mumps_par%rhs,self%mumps_par%n,MPI_DOUBLE_PRECISION,0,self%mumps_par%comm,ierr)

    if (self%scaled) then
      do k=1,self%mumps_par%n
        rhs_vec%val(k) =  self%mumps_par%rhs(k)/self%solution_scaling(k)
      enddo
    endif

    return

  end subroutine mumps_solve

  subroutine mumps_solve_multiple (mmss, rhs_vec)
    use mod_integer_types
    use mpi_mod
    use data_structure, only: type_RHS

    class(type_MUMPS_SOLVER) :: mmss
    type(type_RHS)           :: rhs_vec

    mmss%mumps_par%rhs => rhs_vec%val
    mmss%mumps_par%nrhs = rhs_vec%nrhs
    mmss%mumps_par%lrhs = mmss%mumps_par%n

    ! Compute the solution of Ax=B (B = RHSes)
    mmss%mumps_par%JOB = 3
    mmss%mumps_par%icntl(21) = 0 ! solution is available only on host
    mmss%mumps_par%icntl(4)  = 0 !1 ! print only errors == 1

    ! Disable floating point exceptions in MUMPS
    ! some of the MKL routines make these exceptions on some vectorized
    ! calculations but then don't use the result for a speed increase.
    ! To allow running our code with -fpe0 we need to temporarily disable the
    ! checks, otherwise it'll crash here.
    call DMUMPS(mmss%mumps_par)

  end subroutine mumps_solve_multiple

  subroutine mumps_finalize(self)
    implicit none

    class(type_MUMPS_SOLVER), intent(inout) :: self

    if (.not. self%initialized) return

    self%mumps_par%JOB = -2
    call DMUMPS(self%mumps_par)

    self%comm = 0
    if (associated(self%solution_scaling)) deallocate(self%solution_scaling)
    self%solution_scaling => Null()
    self%initialized = .false.
    self%analyzed    = .false.
    self%equilibrium = .false.
    self%scaled      = .false.
    self%refine      = .false.

    return

  end subroutine mumps_finalize

#endif
end module mod_mumps
