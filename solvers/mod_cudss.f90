!> cuDSS direct solver (NVIDIA GPUs; cuDSS 1.0.0 or newer, which provides the Fortran module cudss)
!!
!! The factorization and the triangular solves run on the device. One MPI rank drives one device:
!! with a single rank in the communicator of the matrix, cuDSS works on that one device; with more
!! ranks it works in its distributed mode (MGMN) on the devices of all ranks. The distributed mode
!! needs the cuDSS communication layer of the MPI library in use (environment variable
!! CUDSS_COMM_LIB) and a GPU-aware MPI library.
!!
!! Matrix input: the local part of the matrix (any set of rows; the row ranges of the ranks must
!! not overlap) is converted from the coordinate format to CSR. The structure is built once; every
!! factorization only moves the values. Right-hand side and solution live on the first rank.
!!
!! Without USE_GPU the vectors and the matrix are host arrays: that is only meaningful with a host
!! implementation of the cuDSS interface (tests of this module without a device).
module mod_cudss
#ifdef USE_CUDSS
  use iso_c_binding
  use mod_integer_types
  use mod_direct_solver, only: type_DIRECT_SOLVER
  use mod_device_arrays
  use data_structure,    only: type_SP_MATRIX, type_RHS
  use cudss

  implicit none

  type, extends(type_DIRECT_SOLVER) :: type_CUDSS_SOLVER

    type(cudssHandle)                            :: handle                        !< cuDSS library handle
    type(cudssConfig)                            :: config                        !< cuDSS solver settings
    type(cudssData)                              :: data                          !< cuDSS solver data (factors)
    type(cudssMatrix)                            :: mat_a, mat_b, mat_x           !< cuDSS matrix, right-hand side and solution objects
    type(c_ptr)                                  :: comm_c = c_null_ptr           !< C communicator passed to cuDSS (distributed mode)

    integer                                      :: my_id = 0                     !< rank in comm
    integer                                      :: n_mpi = 1                     !< number of ranks in comm
    logical                                      :: structured  = .false.         !< the CSR structure and the cuDSS matrix objects exist
    logical                                      :: distributed = .false.         !< the matrix is passed distributed by rows (otherwise from the first rank)
    integer(kind=int_all)                        :: nnz_coo = -1                  !< number of local entries of the matrix the structure was built from

    integer(kind=c_int64_t)                      :: n = 0                         !< matrix total rank
    integer(kind=c_int64_t)                      :: nnz_glob = 0                  !< total number of nonzero entries
    integer(kind=c_int64_t)                      :: nnz_loc = 0                   !< number of local nonzero entries
    integer(kind=c_int64_t)                      :: row_first = 1                 !< first local row (one-based)
    integer(kind=c_int64_t)                      :: row_last = 0                  !< last local row (no local rows if row_last < row_first)

    integer(kind=c_int),     dimension(:), pointer :: row_start4 => Null()        !< CSR row offsets of the local rows (zero-based), 32 bit
    integer(kind=c_int64_t), dimension(:), pointer :: row_start8 => Null()        !< same, 64 bit (used if the local entries exceed the 32 bit range)
    integer(kind=c_int),     dimension(:), pointer :: col_index => Null()         !< CSR column indices (zero-based, sorted within a row)
    real(kind=c_double),     dimension(:), pointer :: csr_val => Null()           !< CSR values
    integer(kind=c_int64_t), dimension(:), pointer :: csr_pos => Null()           !< position in the CSR arrays of every entry of the matrix

    real(kind=c_double),     dimension(:), pointer :: b => Null()                 !< right-hand side (device)
    real(kind=c_double),     dimension(:), pointer :: x => Null()                 !< solution (device)
    real(kind=c_double),     dimension(:), pointer :: solution_scaling => Null()  !< matrix column scaling to be applied to solution vector

  contains
    procedure :: prepare            => cudss_prepare
    procedure :: analyze            => cudss_analyze
    procedure :: factorize          => cudss_factorize
    procedure :: solve              => cudss_solve
    procedure :: solve_device       => cudss_solve_device
    procedure :: finalize           => cudss_finalize
    procedure :: pc_row_distributed => cudss_pc_row_distributed
  end type type_CUDSS_SOLVER

  private
  public :: type_CUDSS_SOLVER, cudss_device_available

  interface

    ! --- CUDA runtime
    integer(c_int) function cudaSetDevice(device) bind(C, name='cudaSetDevice')
      import :: c_int
      integer(c_int), value :: device
    end function cudaSetDevice

    integer(c_int) function cudaDeviceSynchronize() bind(C, name='cudaDeviceSynchronize')
      import :: c_int
    end function cudaDeviceSynchronize

    ! --- Communicator of the distributed mode (cudss_set_comm.c)
    subroutine cudss_set_comm(handle, data, comm_f, comm_c, status) bind(C, name='cudss_set_comm')
      import :: c_ptr, c_int
      type(c_ptr), value          :: handle, data
      integer,        intent(in)  :: comm_f
      type(c_ptr),    intent(out) :: comm_c
      integer(c_int), intent(out) :: status
    end subroutine cudss_set_comm

    subroutine cudss_free_comm(comm_c) bind(C, name='cudss_free_comm')
      import :: c_ptr
      type(c_ptr), intent(inout) :: comm_c
    end subroutine cudss_free_comm

  end interface

  contains

  !> A device for the cuDSS solver is available
  logical function cudss_device_available()
#ifdef USE_GPU
    use omp_lib, only: omp_get_num_devices
    cudss_device_available = (omp_get_num_devices() .gt. 0)
#else
    cudss_device_available = .true.
#endif
  end function cudss_device_available


  !> The preconditioner matrix is passed to cuDSS distributed by rows among the ranks of a mode
  !! family (input cudss_distribute_matrix), or from the first rank of the family
  logical function cudss_pc_row_distributed(self)
    use phys_module, only: cudss_distribute_matrix
    class(type_CUDSS_SOLVER), intent(in) :: self
    cudss_pc_row_distributed = cudss_distribute_matrix
  end function cudss_pc_row_distributed


  !> Scale the matrix by columns, create the cuDSS instance and the CSR structure on the first call,
  !! and move the values of the matrix into the CSR arrays on the device
  subroutine cudss_prepare(self, a_mat, rhs_vec, tag)
    use mpi_mod
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat
    type(type_RHS),           intent(inout) :: rhs_vec
    integer,                  intent(in)    :: tag

    integer(kind=int_all)    :: k
    integer                  :: ierr
    logical                  :: changed, changed_any
    type(cudssStatus)        :: status

    external :: scale_by_cols

    ! --- A matrix on another communicator needs a new cuDSS instance
    if (self%initialized .and. (a_mat%comm .ne. self%comm)) call cudss_finalize(self)

    if (.not. self%initialized) call cudss_initialize(self, a_mat%comm)

    call cudss_select_device()

    ! --- The structure is kept as long as the matrix has the same entries on all ranks
    if (self%structured) then
      changed = (a_mat%nnz .ne. self%nnz_coo) .or. (int(a_mat%ng,c_int64_t) .ne. self%n)
      call MPI_Allreduce(changed, changed_any, 1, MPI_LOGICAL, MPI_LOR, self%comm, ierr)
      if (changed_any) then
        call cudss_free_structure(self)
        self%analyzed = .false.
      endif
    endif

    call scale_by_cols(a_mat)

    if (.not. self%structured) call cudss_set_structure(self, a_mat, tag)

    if (self%my_id .eq. 0) then
      do k = 1, a_mat%ng
        self%solution_scaling(k) = a_mat%column_scaling(k)
      enddo
      call device_update_to(self%solution_scaling, self%n)
    endif

    ! --- Values of the matrix in CSR order
    if (self%nnz_loc .gt. 0) then
      !$omp parallel do private(k)
      do k = 1, a_mat%nnz
        self%csr_val(self%csr_pos(k)) = a_mat%val(k)
      enddo
      !$omp end parallel do
      call device_update_to(self%csr_val, self%nnz_loc)

      status = cudssMatrixSetValues(self%mat_a, device_loc(self%csr_val, self%nnz_loc))
      call cudss_check(status, 'cudssMatrixSetValues')
    endif

  end subroutine cudss_prepare


  !> Create the cuDSS instance (handle, settings, data) for the communicator comm
  subroutine cudss_initialize(self, comm)
    use mpi_mod
    use phys_module, only: cudss_matching, cudss_hybrid_memory
    implicit none

    class(type_CUDSS_SOLVER) :: self
    integer                  :: comm

    integer, parameter       :: MAJOR_VERSION = 0, MINOR_VERSION = 1, PATCH_LEVEL = 2  ! (library property types of the CUDA libraries)
    integer                  :: version(3), ierr, length, env_status
    integer(c_int)           :: status_comm
    character(len=1024)      :: library
    type(cudssStatus)        :: status

    self%comm = comm
    call MPI_COMM_RANK(self%comm, self%my_id, ierr)
    call MPI_COMM_SIZE(self%comm, self%n_mpi, ierr)

    call cudss_select_device()

    status = cudssGetProperty(MAJOR_VERSION, version(1))
    call cudss_check(status, 'cudssGetProperty')
    status = cudssGetProperty(MINOR_VERSION, version(2))
    status = cudssGetProperty(PATCH_LEVEL,   version(3))
    if (self%my_id .eq. 0) write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' Initializing cuDSS solver, version ', version(1), '.', version(2), '.', version(3), &
                                                              ' (', self%n_mpi, ' MPI rank(s))'
    if (version(1) .lt. 1) then
      write(*,*) ' FATAL : the cuDSS solver requires cuDSS version 1.0.0 or newer'
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    endif

    status = cudssCreate(self%handle)
    call cudss_check(status, 'cudssCreate')

    ! --- Threading layer (optional): multi-threaded reordering on the host
    call get_environment_variable('CUDSS_THREADING_LIB', library, length, env_status)
    if ((env_status .eq. 0) .and. (length .gt. 0)) then
      status = cudssSetThreadingLayer(self%handle, library(1:length))
      if ((status /= cudss_status_success) .and. (self%my_id .eq. 0)) then
        write(*,*) 'WARNING: cuDSS threading layer not set (CUDSS_THREADING_LIB): ', library(1:length)
      endif
    endif

    ! --- Communication layer (several ranks): cuDSS works on the devices of all ranks
    if (self%n_mpi .gt. 1) then
      call get_environment_variable('CUDSS_COMM_LIB', library, length, env_status)
      if ((env_status .ne. 0) .or. (length .eq. 0)) then
        write(*,*) ' FATAL : the cuDSS solver on several MPI ranks requires the cuDSS communication layer'
        write(*,*) '         of the MPI library: set the environment variable CUDSS_COMM_LIB to its full path'
        call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
      endif
      status = cudssSetCommLayer(self%handle, library(1:length))
      call cudss_check(status, 'cudssSetCommLayer (CUDSS_COMM_LIB)')
    endif

    status = cudssConfigCreate(self%config)
    call cudss_check(status, 'cudssConfigCreate')
    status = cudssDataCreate(self%handle, self%data)
    call cudss_check(status, 'cudssDataCreate')

    if (self%n_mpi .gt. 1) then
      call cudss_set_comm(self%handle%ptr, self%data%ptr, self%comm, self%comm_c, status_comm)
      status%val = status_comm
      call cudss_check(status, 'cudssDataSet (communicator)')
    endif

    ! --- Settings (the defaults of cuDSS otherwise: nested dissection reordering, matching and
    ! --- scaling, pivoting within the diagonal blocks with perturbation of small pivots)
    if (.not. cudss_matching) then
      status = cudssConfigSet(self%config, CUDSS_CONFIG_MATCHING_ALG, CUDSS_MATCHING_ALG_NONE, c_sizeof(status_comm))
      call cudss_check(status, 'cudssConfigSet (matching)')
    endif

    if (cudss_hybrid_memory) then
      ! (factors in host memory; the device memory limit is chosen by cuDSS)
      status = cudssConfigSet(self%config, CUDSS_CONFIG_HYBRID_MEMORY_MODE, 1_c_int, c_sizeof(status_comm))
      call cudss_check(status, 'cudssConfigSet (hybrid memory mode)')
    endif

    self%initialized = .true.

  end subroutine cudss_initialize


  !> Build the CSR structure of the local part of the matrix, map it to the device and create the
  !! cuDSS matrix, right-hand side and solution objects
  subroutine cudss_set_structure(self, a_mat, tag)
    use mpi_mod
    implicit none

    class(type_CUDSS_SOLVER) :: self
    type(type_SP_MATRIX)     :: a_mat
    integer                  :: tag

    integer(kind=c_int64_t), dimension(:), allocatable :: next, coo_of_csr
    integer(kind=c_int64_t)  :: k, p, row, p0, p1, n_loc, nnz_other, duplicates
    integer(kind=c_int64_t)  :: first_row, last_row, sizes(2), sizes_all(2)
    integer                  :: ierr
    logical                  :: sorted
    type(c_ptr)              :: row_start_d, col_index_d, csr_val_d, b_d, x_d
    integer(c_int)           :: offset_type
    type(cudssStatus)        :: status

    if (a_mat%indexing .ne. 1) then
      write(*,*) ' FATAL : the cuDSS solver expects a matrix with one-based indices'
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    endif

    self%n       = a_mat%ng
    self%nnz_coo = a_mat%nnz
    self%nnz_loc = a_mat%nnz

    if (self%n .ge. huge(1_c_int)) then
      write(*,*) ' FATAL : the matrix rank exceeds the limit of the cuDSS solver (2^31 rows)'
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    endif

    ! --- Row range of this rank
    if (self%nnz_loc .gt. 0) then
      self%row_first = minval(a_mat%irn(1:a_mat%nnz))
      self%row_last  = maxval(a_mat%irn(1:a_mat%nnz))
    else
      self%row_first = 1
      self%row_last  = 0
    endif
    n_loc = self%row_last - self%row_first + 1

    ! --- Total number of entries; the matrix is distributed if a rank other than the first has entries
    sizes(1) = self%nnz_loc
    sizes(2) = 0
    if (self%my_id .ne. 0) sizes(2) = self%nnz_loc
    call MPI_Allreduce(sizes, sizes_all, 2, MPI_INTEGER8, MPI_SUM, self%comm, ierr)
    self%nnz_glob    = sizes_all(1)
    nnz_other        = sizes_all(2)
    self%distributed = (nnz_other .gt. 0)

    if ((tag .ge. 0) .and. (self%my_id .eq. 0)) then
      write(*,'(A,I0,A,I0,A,L1)') ' cuDSS matrix: rank ', self%n, ', nonzero entries ', self%nnz_glob, ', distributed by rows: ', self%distributed
    endif

    ! --- CSR structure of the local rows (zero-based indices)
    if (self%nnz_loc .gt. 0) then

      allocate(self%row_start8(n_loc+1), self%col_index(self%nnz_loc), self%csr_val(self%nnz_loc), self%csr_pos(self%nnz_loc))
      allocate(next(n_loc), coo_of_csr(self%nnz_loc))

      ! (number of entries per row, then the offsets)
      self%row_start8(1:n_loc+1) = 0
      do k = 1, self%nnz_loc
        row = a_mat%irn(k) - self%row_first + 1
        self%row_start8(row+1) = self%row_start8(row+1) + 1
      enddo
      do row = 1, n_loc
        self%row_start8(row+1) = self%row_start8(row+1) + self%row_start8(row)
      enddo

      ! (entries in the order of the matrix)
      next(1:n_loc) = self%row_start8(1:n_loc)
      do k = 1, self%nnz_loc
        row = a_mat%irn(k) - self%row_first + 1
        next(row) = next(row) + 1
        self%col_index(next(row)) = int(a_mat%jcn(k) - 1, c_int)
        coo_of_csr(next(row))     = k
      enddo

      ! (columns sorted within every row; duplicate entries are not allowed)
      duplicates = 0
      !$omp parallel do private(row, p0, p1, p, sorted) reduction(+:duplicates) schedule(dynamic,64)
      do row = 1, n_loc
        p0 = self%row_start8(row) + 1
        p1 = self%row_start8(row+1)
        sorted = .true.
        do p = p0 + 1, p1
          if (self%col_index(p) .lt. self%col_index(p-1)) sorted = .false.
        enddo
        if (.not. sorted) call sort_row(p1-p0+1, self%col_index(p0:p1), coo_of_csr(p0:p1))
        do p = p0 + 1, p1
          if (self%col_index(p) .eq. self%col_index(p-1)) duplicates = duplicates + 1
        enddo
      enddo
      !$omp end parallel do

      if (duplicates .gt. 0) then
        write(*,*) ' FATAL : the matrix passed to the cuDSS solver has duplicate entries:', duplicates
        call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
      endif

      !$omp parallel do private(p)
      do p = 1, self%nnz_loc
        self%csr_pos(coo_of_csr(p)) = p
      enddo
      !$omp end parallel do

      deallocate(next, coo_of_csr)

      ! (32 bit offsets where they suffice)
      if (self%nnz_loc .lt. huge(1_c_int)) then
        allocate(self%row_start4(n_loc+1))
        self%row_start4(1:n_loc+1) = int(self%row_start8(1:n_loc+1), c_int)
        deallocate(self%row_start8); self%row_start8 => Null()
      endif

    endif

    ! --- Arrays on the device: structure (copied once), values, right-hand side and solution.
    ! --- Right-hand side and solution live on the first rank; with a distributed matrix cuDSS
    ! --- takes a solution buffer on every rank.
    row_start_d = c_null_ptr; col_index_d = c_null_ptr; csr_val_d = c_null_ptr
    b_d = c_null_ptr; x_d = c_null_ptr
    offset_type = CUDSS_R_32I

    if (self%nnz_loc .gt. 0) then
      if (associated(self%row_start4)) then
        call device_enter(self%row_start4, n_loc+1, copy=.true.)
        row_start_d = device_loc(self%row_start4, n_loc+1)
      else
        call device_enter(self%row_start8, n_loc+1, copy=.true.)
        row_start_d = device_loc(self%row_start8, n_loc+1)
        offset_type = CUDSS_R_64I
      endif
      call device_enter(self%col_index, self%nnz_loc, copy=.true.)
      call device_enter(self%csr_val,   self%nnz_loc, copy=.false.)
      col_index_d = device_loc(self%col_index, self%nnz_loc)
      csr_val_d   = device_loc(self%csr_val,   self%nnz_loc)
    endif

    if (self%my_id .eq. 0) then
      allocate(self%b(self%n), self%solution_scaling(self%n))
      self%b(1:self%n) = 0.d0
      self%solution_scaling(1:self%n) = 1.d0
      call device_enter(self%b, self%n, copy=.true.)
      call device_enter(self%solution_scaling, self%n, copy=.true.)
      b_d = device_loc(self%b, self%n)
    endif
    if ((self%my_id .eq. 0) .or. self%distributed) then
      allocate(self%x(self%n))
      self%x(1:self%n) = 0.d0
      call device_enter(self%x, self%n, copy=.true.)
      x_d = device_loc(self%x, self%n)
    endif

    ! --- cuDSS objects
    status = cudssMatrixCreateCsr(self%mat_a, self%n, self%n, self%nnz_glob, row_start_d, col_index_d, csr_val_d, &
                                  offset_type, CUDSS_R_32I, CUDSS_R_64F, CUDSS_MTYPE_GENERAL, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO)
    call cudss_check(status, 'cudssMatrixCreateCsr')
    status = cudssMatrixCreateDn(self%mat_b, self%n, 1_c_int64_t, self%n, b_d, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR)
    call cudss_check(status, 'cudssMatrixCreateDn (right-hand side)')
    status = cudssMatrixCreateDn(self%mat_x, self%n, 1_c_int64_t, self%n, x_d, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR)
    call cudss_check(status, 'cudssMatrixCreateDn (solution)')

    ! --- Row ranges (zero-based, inclusive; first row > last row: nothing on this rank)
    if (self%distributed) then
      first_row = self%row_first - 1
      last_row  = self%row_last  - 1
      status = cudssMatrixSetDistributionRow1d(self%mat_a, first_row, last_row)
      call cudss_check(status, 'cudssMatrixSetDistributionRow1d (matrix)')

      first_row = 1; last_row = 0
      if (self%my_id .eq. 0) then
        first_row = 0; last_row = self%n - 1
      endif
      status = cudssMatrixSetDistributionRow1d(self%mat_b, first_row, last_row)
      call cudss_check(status, 'cudssMatrixSetDistributionRow1d (right-hand side)')

      first_row = 0; last_row = self%n - 1
      status = cudssMatrixSetDistributionRow1d(self%mat_x, first_row, last_row)
      call cudss_check(status, 'cudssMatrixSetDistributionRow1d (solution)')
    endif

    self%structured = .true.

  end subroutine cudss_set_structure


  !> Destroy the cuDSS matrix objects and free the CSR structure (host and device)
  subroutine cudss_free_structure(self)
    implicit none

    class(type_CUDSS_SOLVER) :: self
    type(cudssStatus)        :: status

    if (.not. self%structured) return

    status = cudssMatrixDestroy(self%mat_a)
    status = cudssMatrixDestroy(self%mat_b)
    status = cudssMatrixDestroy(self%mat_x)

    if (associated(self%row_start4)) then
      call device_exit(self%row_start4, size(self%row_start4, kind=c_int64_t))
      deallocate(self%row_start4); self%row_start4 => Null()
    endif
    if (associated(self%row_start8)) then
      call device_exit(self%row_start8, size(self%row_start8, kind=c_int64_t))
      deallocate(self%row_start8); self%row_start8 => Null()
    endif
    if (associated(self%col_index)) then
      call device_exit(self%col_index, self%nnz_loc)
      deallocate(self%col_index); self%col_index => Null()
    endif
    if (associated(self%csr_val)) then
      call device_exit(self%csr_val, self%nnz_loc)
      deallocate(self%csr_val); self%csr_val => Null()
    endif
    if (associated(self%csr_pos)) then
      deallocate(self%csr_pos); self%csr_pos => Null()
    endif
    if (associated(self%b)) then
      call device_exit(self%b, self%n)
      deallocate(self%b); self%b => Null()
    endif
    if (associated(self%x)) then
      call device_exit(self%x, self%n)
      deallocate(self%x); self%x => Null()
    endif
    if (associated(self%solution_scaling)) then
      call device_exit(self%solution_scaling, self%n)
      deallocate(self%solution_scaling); self%solution_scaling => Null()
    endif

    self%structured = .false.
    self%nnz_coo    = -1

  end subroutine cudss_free_structure


  !> Reordering and symbolic factorization (on the host and the device)
  subroutine cudss_analyze(self, a_mat)
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat   !< (not used: the matrix was set in cudss_prepare)

    integer(kind=c_int64_t), target :: lu_nnz, memory(16)
    type(cudssStatus)        :: status

    call cudss_select_device()

    status = cudssExecute(self%handle, CUDSS_PHASE_ANALYSIS, self%config, self%data, self%mat_a, self%mat_x, self%mat_b)
    if (status == cudss_status_alloc_failed) call cudss_memory_hint()
    call cudss_check(status, 'analysis')

    self%analyzed = .true.

    ! --- Size of the factors and memory estimates (information only)
    lu_nnz = 0
    status = cudssDataGet(self%handle, self%data, CUDSS_DATA_LU_NNZ, lu_nnz, c_sizeof(lu_nnz))
    if ((status == cudss_status_success) .and. (self%my_id .eq. 0)) write(*,'(A,I0)') ' cuDSS nonzero entries of the factors: ', lu_nnz

    memory(:) = 0
    status = cudssDataGet(self%handle, self%data, CUDSS_DATA_MEMORY_ESTIMATES, c_loc(memory), c_sizeof(memory), c_null_ptr)
    if ((status == cudss_status_success) .and. (self%my_id .eq. 0)) then
      ! (permanent and peak device memory, permanent and peak host memory, in bytes)
      write(*,'(A,2F10.3,A,2F10.3)') ' cuDSS memory estimates (GB), device permanent/peak: ', real(memory(1:2),8)/1024.d0**3, &
                                     ', host permanent/peak: ', real(memory(3:4),8)/1024.d0**3
    endif

  end subroutine cudss_analyze


  !> Numerical factorization (on the device)
  subroutine cudss_factorize(self, a_mat)
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(type_SP_MATRIX),     intent(inout) :: a_mat   !< (not used: the matrix was set in cudss_prepare)

    integer(kind=4)          :: n_pivots
    integer                  :: ierr_sync
    type(cudssStatus)        :: status

    call cudss_select_device()

    status = cudssExecute(self%handle, CUDSS_PHASE_FACTORIZATION, self%config, self%data, self%mat_a, self%mat_x, self%mat_b)
    if (status == cudss_status_alloc_failed) call cudss_memory_hint()
    call cudss_check(status, 'factorization')

    ierr_sync = cudaDeviceSynchronize()

    ! --- Number of pivots that were perturbed (the factorization is then inexact)
    n_pivots = 0
    status = cudssDataGet(self%handle, self%data, CUDSS_DATA_NPIVOTS, n_pivots, c_sizeof(n_pivots))
    if ((status == cudss_status_success) .and. (self%my_id .eq. 0) .and. (n_pivots .gt. 0)) then
      write(*,'(A,I0)') ' cuDSS number of perturbed pivots: ', n_pivots
    endif

  end subroutine cudss_factorize


  !> Solve for the right-hand side in rhs_vec (host); the solution is returned on all ranks
  subroutine cudss_solve(self, rhs_vec)
    use mpi_mod
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(type_RHS),           intent(inout) :: rhs_vec

    integer(kind=c_int64_t)  :: i
    integer                  :: ierr, counts
    type(cudssStatus)        :: status

    call cudss_select_device()

    if (self%my_id .eq. 0) then
      do i = 1, self%n
        self%b(i) = rhs_vec%val(i)
      enddo
      call device_update_to(self%b, self%n)
    endif

    status = cudssExecute(self%handle, CUDSS_PHASE_SOLVE, self%config, self%data, self%mat_a, self%mat_x, self%mat_b)
    call cudss_check(status, 'solve')

    ierr = cudaDeviceSynchronize()

    if (self%my_id .eq. 0) then
      call device_update_from(self%x, self%n)
      do i = 1, self%n
        rhs_vec%val(i) = self%x(i)/self%solution_scaling(i)
      enddo
    endif

    if (self%n_mpi .gt. 1) then
      counts = self%n
      call MPI_Bcast(rhs_vec%val, counts, MPI_DOUBLE_PRECISION, 0, self%comm, ierr)
    endif

  end subroutine cudss_solve


  !> Solve for a right-hand side on the device (rhs_vec%val is mapped). The device copy of the
  !! first rank holds the solution on return: nothing passes through host memory.
  subroutine cudss_solve_device(self, rhs_vec)
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(type_RHS),           intent(inout) :: rhs_vec

    integer                  :: ierr
    type(cudssStatus)        :: status

    call cudss_select_device()

    if (self%my_id .eq. 0) call device_copy(self%n, rhs_vec%val, self%b)

    status = cudssExecute(self%handle, CUDSS_PHASE_SOLVE, self%config, self%data, self%mat_a, self%mat_x, self%mat_b)
    call cudss_check(status, 'solve')

    ierr = cudaDeviceSynchronize()

    if (self%my_id .eq. 0) call device_divide(self%n, self%x, self%solution_scaling, rhs_vec%val)

  end subroutine cudss_solve_device


  !> Finalize the cuDSS solver instance
  subroutine cudss_finalize(self)
    implicit none

    class(type_CUDSS_SOLVER), intent(inout) :: self
    type(cudssStatus)        :: status

    if (.not. self%initialized) return

    call cudss_select_device()

    call cudss_free_structure(self)

    status = cudssDataDestroy(self%handle, self%data)
    status = cudssConfigDestroy(self%config)
    status = cudssDestroy(self%handle)
    call cudss_free_comm(self%comm_c)

    self%comm        = 0
    self%initialized = .false.
    self%analyzed    = .false.
    self%equilibrium = .false.
    self%refine      = .false.

  end subroutine cudss_finalize


  !> cuDSS works on the device that is current in the calling thread: the device of the OpenMP
  !! target regions of this rank
  subroutine cudss_select_device()
#ifdef USE_GPU
    use omp_lib, only: omp_get_default_device
#endif
    implicit none

    integer :: ierr

#ifdef USE_GPU
    ierr = cudaSetDevice(int(omp_get_default_device(), c_int))
#else
    ierr = cudaSetDevice(0_c_int)
#endif

  end subroutine cudss_select_device


  !> Stop with a message if a cuDSS call has failed
  subroutine cudss_check(status, action)
    use mpi_mod
    implicit none

    type(cudssStatus), intent(in) :: status
    character(len=*),  intent(in) :: action
    integer                       :: ierr

    if (status /= cudss_status_success) then
      write(*,'(A,A,A,I0)') ' FATAL : cuDSS ', action, ' failed with status ', status%val
      flush(6)
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
      stop
    endif

  end subroutine cudss_check


  subroutine cudss_memory_hint()
    write(*,*) ' cuDSS could not allocate memory: the factors may not fit on the device.'
    write(*,*) ' Use cudss_hybrid_memory = .t. (factors in host memory), more devices per mode family,'
    write(*,*) ' or the host solver (use_cudss = .f.).'
  end subroutine cudss_memory_hint


  !> Sort the n column indices of a row (and the entry numbers with them); heap sort
  pure subroutine sort_row(n, col, entry)
    integer(kind=c_int64_t), intent(in)    :: n
    integer(kind=c_int),     intent(inout) :: col(n)
    integer(kind=c_int64_t), intent(inout) :: entry(n)

    integer(kind=c_int64_t) :: i, last, entry_tmp
    integer(kind=c_int)     :: col_tmp

    ! (build the heap, then move the largest column to the end n-1 times)
    do i = n/2, 1, -1
      call sift_down(n, col, entry, i, n)
    enddo
    do last = n, 2, -1
      col_tmp = col(1);     col(1) = col(last);     col(last) = col_tmp
      entry_tmp = entry(1); entry(1) = entry(last); entry(last) = entry_tmp
      call sift_down(n, col, entry, 1_c_int64_t, last - 1)
    enddo

  end subroutine sort_row


  !> Restore the heap property below position start (heap in positions 1 to last)
  pure subroutine sift_down(n, col, entry, start, last)
    integer(kind=c_int64_t), intent(in)    :: n, start, last
    integer(kind=c_int),     intent(inout) :: col(n)
    integer(kind=c_int64_t), intent(inout) :: entry(n)

    integer(kind=c_int64_t) :: parent, child, entry_tmp
    integer(kind=c_int)     :: col_tmp

    parent = start
    do
      child = 2*parent
      if (child .gt. last) exit
      if (child .lt. last) then
        if (col(child+1) .gt. col(child)) child = child + 1
      endif
      if (col(parent) .ge. col(child)) exit
      col_tmp = col(parent);     col(parent) = col(child);     col(child) = col_tmp
      entry_tmp = entry(parent); entry(parent) = entry(child); entry(child) = entry_tmp
      parent = child
    enddo

  end subroutine sift_down

#endif
end module mod_cudss
