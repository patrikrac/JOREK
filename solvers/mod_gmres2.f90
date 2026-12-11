module mod_gmres2
!#ifdef USE_GMRES
  use iso_c_binding
  use mpi_mod
  use mod_integer_types
  use mod_matv
  use mod_krylov_vectors
  use mod_device_arrays

  private
  public :: gmres2_driver
contains

!> solve a_mat x=b using iterative GMRES method with left preconditioning
!!
!! Where the vectors live:
!!   - on the host (default). With solver%gpu only the matrix-vector product runs on the device:
!!     the vector is copied to the device and the product back for every product.
!!   - on the device (solver%device_vectors): the Krylov basis, the matrix-vector product, the
!!     orthogonalization and the application of the preconditioner (solve_device of the direct
!!     solver) work on device memory. The vectors only pass through host memory for the MPI
!!     communication between the ranks, and not at all with a GPU-aware MPI library
!!     (USE_GPU_AWARE_MPI).
subroutine gmres2_driver(a_mat,b,x,n,solver)
  use mod_sparse_data, only: type_SP_SOLVER
  use data_structure,  only: type_SP_MATRIX

  implicit none
  type(type_SP_MATRIX)                :: a_mat
  real(kind=8), dimension(:), pointer :: x, b
  integer :: n
  type(type_SP_SOLVER)  :: solver

  real(kind=8) :: atol, rtol, gamma, delta, rho, rho0=0.0
  real(kind=8) :: norm_p
  integer :: totit, maxit, restart, nrit, it, ldh, k, j
  integer :: n_ortho
  logical :: no_conv, GSC=.false., GSM=.false., GSCI=.true., GSMI=.false.
  logical :: on_device
  real(kind=8), dimension(:), allocatable, target :: givens_c, givens_s, hess, V, b_prec, b_, s_
  integer, dimension(:), allocatable :: counts, displs

  integer :: my_id, my_id_n, n_cpu, ierr
  integer :: MPI_GLOB, MPI_COMM_N
  integer :: n_local
  integer(kind=c_int64_t) :: n8, n_pc8

  external :: dtrsv, daxpy

  MPI_GLOB   = a_mat%comm
  MPI_COMM_N = solver%pc%MPI_COMM_N

  call MPI_COMM_RANK(MPI_GLOB, my_id, ierr)
  call MPI_COMM_SIZE(MPI_GLOB, n_cpu, ierr)
  call MPI_COMM_RANK(MPI_COMM_N, my_id_n, ierr)

  on_device = solver%device_vectors

  rtol = solver%iter_tol
  atol = 1.d-36
  maxit = solver%iter_max
  restart = solver%gmres_m
  n_ortho = 3 ! Number of iterations for the orthogonalization methos (in case of iterative methods)
  if (restart > maxit) restart = maxit

  allocate(givens_c(restart),givens_s(restart),b_(restart+1),hess((restart+1)*restart),V(n*(restart+1)),b_prec(n))
  if (GSCI .or. GSMI) allocate(s_(restart))

  givens_c(1:restart) = 0.
  givens_s(1:restart) = 0.

  ldh = restart+1
  call kry_copy(.false., n, b, b_prec)

  if (on_device) then
    ! --- Vectors on the device: solution, right-hand side, Krylov basis, and the right-hand side
    ! --- and row indices of the preconditioner block of this rank
    n8    = n
    n_pc8 = solver%pc%rhs%n
    call device_enter(x,      n8, copy=.true.)
    call device_enter(b_prec, n8, copy=.true.)
    call device_enter(V,      n8*(restart+1), copy=.false.)
    call device_enter(solver%pc%rhs%val,   n_pc8, copy=.false.)
    call device_enter(solver%pc%row_index, n_pc8, copy=.true.)

    ! --- Rows of the ranks in the global vectors
    allocate(counts(n_cpu), displs(n_cpu))
    n_local = (a_mat%my_ind_max - a_mat%my_ind_min + 1)*a_mat%block_size
    call MPI_Allgather(n_local, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, MPI_GLOB, ierr)
    displs(1) = 0
    do k = 2, n_cpu
      displs(k) = displs(k-1) + counts(k-1)
    enddo
    if (displs(my_id+1) .ne. (a_mat%my_ind_min - 1)*a_mat%block_size) then
      write(*,*) ' FATAL : GMRES on the device: the rows of the MPI ranks are not in the order of the ranks'
      call MPI_Abort(MPI_COMM_WORLD, 3, ierr)
    endif
  endif

  ! --- b = M^-1 b ---
  if (on_device) then
    call prec_device(solver, b_prec, n, MPI_GLOB)
  else
    call prec(solver, b_prec, b_prec, n, MPI_GLOB, MPI_COMM_N)
  endif

  no_conv = .true.
  totit = 0;

  do while (no_conv)
    ! --- v_1 = A * x ---
    if (on_device) then
      call bcsr_matv_device(a_mat, n, x, V(1), counts, displs)
    elseif (solver%gpu) then
      call bcsr_matv_gpu(a_mat, x, V(1:n))
    else
      call bcsr_matv(a_mat, x, V(1:n))
    endif

    ! --- v_1 = M^-1 v_1 ---
    if (on_device) then
      call prec_device(solver, V(1), n, MPI_GLOB)
    else
      call prec(solver, V(1:n), V(1:n), n, MPI_GLOB, MPI_COMM_N)
    endif

    ! --- v_1 = b - v_1 (Preconditioned residual) ---
    call kry_residual(on_device, n, b_prec, V(1))

    ! --- rho = ||v_1||_2 ---
    rho = kry_norm(on_device, n, V(1))
    if (totit .eq. 0) rho0 = rho
    if ((rho/rho0 < rtol) .or. (rho < atol)) then
      no_conv = .false.
      exit
    endif
    !--- v_1 = v_1 / rho
    call kry_scale(on_device, n, 1./rho, V(1))
    b_(1) = rho
    b_(2:restart+1) = 0.d0
    nrit = restart-1
    if (my_id.eq.0) then
      write(*, "(A, X, I0, X, A, X, ES14.6, X, A, X, ES14.6)") "[GMRES] iteration", totit, "res =", rho, "rel.res =", rho/rho0
      write(*, "(A)") "[GMRES] --- Restart ---"
    endif

    do it = 1, restart
      totit = totit +1
      ! --- v_j+1 = A * v_j ---
      if (on_device) then
        call bcsr_matv_device(a_mat, n, V((it-1)*n+1), V(it*n+1), counts, displs)
      elseif (solver%gpu) then
        call bcsr_matv_gpu(a_mat, V((it-1)*n+1:it*n), V(it*n+1: (it+1)*n))
      else
        call bcsr_matv(a_mat, V((it-1)*n+1:it*n), V(it*n+1: (it+1)*n))
      endif

      ! --- v_j+1 = M^-1 v_j+1 ---
      if (on_device) then
        call prec_device(solver, V(it*n+1), n, MPI_GLOB)
      else
        call prec(solver, V(it*n+1:it*n+n), V(it*n+1:it*n+n), n, MPI_GLOB, MPI_COMM_N)
      endif

      ! --- Orthogonalization ---
      if (GSC) then ! Gram-Schmidt Classical
        call kry_dots(on_device, n, it, V, V(it*n+1), hess((it-1)*ldh+1))
        call kry_add_columns(on_device, n, it, -1.d0, V, hess((it-1)*ldh+1), V(it*n+1))
      elseif (GSM) then ! Gram-Schmidt Modified
        do k=1,it
          call kry_dots(on_device, n, 1, V((k-1)*n+1), V(it*n+1), hess(k+(it-1)*ldh))
          call kry_add_columns(on_device, n, 1, -1.d0, V((k-1)*n+1), hess(k+(it-1)*ldh), V(it*n+1))
        enddo
      elseif (GSCI) then ! Gram-Schmidt Classical Iterative
        norm_p = kry_norm(on_device, n, V(it*n+1))
        hess((it-1)*ldh+1:(it-1)*ldh+1+it) = 0.d0
        do j=1,n_ortho
          call kry_dots(on_device, n, it, V, V(it*n+1), s_)
          call kry_add_columns(on_device, n, it, -1.d0, V, s_, V(it*n+1))
          call daxpy(it, 1.d0, s_(1), 1, hess((it-1)*ldh+1), 1)
          if (2.d0 * kry_norm(on_device, n, V(it*n+1)) .gt. norm_p) exit ! Stopping criterion for iterative GS methods
        enddo
      elseif (GSMI) then ! Gram-Schmidt Modified Iterative
        norm_p = kry_norm(on_device, n, V(it*n+1))
        hess((it-1)*ldh+1:(it-1)*ldh+1+it) = 0.d0
        do j=1,n_ortho
          do k=1,it
            call kry_dots(on_device, n, 1, V((k-1)*n+1), V(it*n+1), s_(k))
            call kry_add_columns(on_device, n, 1, -1.d0, V((k-1)*n+1), s_(k), V(it*n+1))
          enddo
          call daxpy(it, 1.d0, s_(1), 1, hess((it-1)*ldh+1), 1)
          if (2.d0 * kry_norm(on_device, n, V(it*n+1)) .gt. norm_p) exit ! Stopping criterion for iterative GS methods
        enddo
      endif
      ! --- h_j+1,j = ||v_j+1||_2 ---
      hess(it+(it-1)*ldh+1) = kry_norm(on_device, n, V(it*n+1))
      ! --- v_j+1 = v_j+1 / h_j+1,j ---
      call kry_scale(on_device, n, 1./hess(it+(it-1)*ldh+1), V(it*n+1))
      ! --- Givens Rotation ---
      do k = 1, it-1
        gamma = givens_c(k)*hess(k+(it-1)*ldh) + givens_s(k)*hess(k+(it-1)*ldh+1)
        hess(k+(it-1)*ldh+1) = -givens_s(k)*hess(k+(it-1)*ldh) + givens_c(k)*hess(k+(it-1)*ldh+1)
        hess(k+(it-1)*ldh) = gamma
      enddo
      delta = sqrt(abs(hess(it+(it-1)*ldh))**2 + hess(it+(it-1)*ldh+1)**2);
      givens_c(it) = hess(it+(it-1)*ldh) / delta
      givens_s(it) = hess(it+(it-1)*ldh+1) / delta
      hess(it+(it-1)*ldh) = givens_c(it)*hess(it+(it-1)*ldh) + givens_s(it)*hess(it+(it-1)*ldh+1)
      b_(it+1) = -givens_s(it)*b_(it)
      b_(it) = givens_c(it)*b_(it)
      rho = abs(b_(it+1))
      if (my_id.eq.0) write(*, "(A, X, I0, X, A, X, ES14.6, X, A, X, ES14.6)") "[GMRES] iteration", totit, "res =", rho, "rel.res =", rho/rho0
      if ((rho < atol).or.(rho/rho0 < rtol).or.(totit >= maxit)) then
        no_conv = .false.
        nrit = it-1
        solver%iter_gmres = totit
        exit
      endif

    enddo
    ! --- Solve upper triangular system b_ = H \ b_ ---
    call dtrsv('U', 'N', 'N', nrit+1, hess, ldh, b_, 1)
    ! --- Update the solution x = x + V * b_ ---
    call kry_add_columns(on_device, n, nrit+1, 1.d0, V, b_, x)

  enddo

  if (on_device) then
    ! --- Solution back on the host
    call device_update_from(x, n8)
    call device_exit(solver%pc%row_index, n_pc8)
    call device_exit(solver%pc%rhs%val,   n_pc8)
    call device_exit(V,      n8*(restart+1))
    call device_exit(b_prec, n8)
    call device_exit(x,      n8)
    deallocate(counts, displs)
  endif

  deallocate(givens_c,givens_s,b_,hess,V,b_prec)
  if (GSCI .or. GSMI) deallocate(s_)

end subroutine gmres2_driver


!> apply preconditioner y = M\x
  subroutine prec(solver, x, b, n_glob, MPI_GLOB, MPI_COMM_N)
    use mod_sparse_data, only: type_SP_SOLVER
    implicit none

    type(type_SP_SOLVER)         :: solver

    !real(kind=8), pointer :: x(:), b(:)
    real(kind=8), dimension(:), intent(inout) :: x, b
    integer :: n_glob
    integer :: i
    integer :: ierr, MPI_GLOB, MPI_COMM_N, my_id_n, my_id
    real :: t0, t1, t2
    real(kind=8), external :: dnrm2

    call MPI_COMM_RANK(MPI_COMM_N, my_id_n, ierr)
    call MPI_COMM_RANK(MPI_GLOB, my_id, ierr)

    !t0 = get_time()
    do i = 1, solver%pc%rhs%n
      solver%pc%rhs%val(i) = x(solver%pc%row_index(i))
    enddo

    !t1 = get_time()
    call solver%direct%solve(solver%pc%rhs)

    !if (my_id_n.eq.0) write(*,*) my_id, "gmres pc solve time", get_time() - t1

    b = 0.d0
    if (my_id_n.eq.0) then
      do i = 1, solver%pc%rhs%n
        b(solver%pc%row_index(i)) = solver%pc%rhs%val(i)*solver%pc%row_factor
      enddo
    endif
    !call MPI_BARRIER(MPI_GLOB,ierr)
    call MPI_AllReduce(MPI_IN_PLACE,b,n_glob,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_GLOB,ierr)
    ! now all ranks have the global solution vector

    !if (my_id_n.eq.0) write(*,*) my_id, "gmres pc time", get_time() - t0

  end subroutine prec


!> apply preconditioner x = M\x for a vector on the device (x and the preconditioner arrays of
!! the solver are mapped). Every mode family solves for its rows of x; the first rank of the
!! family holds its solution, which is then made known to all ranks.
  subroutine prec_device(solver, x, n_glob, MPI_GLOB)
    use mod_sparse_data, only: type_SP_SOLVER
    implicit none

    type(type_SP_SOLVER)        :: solver
    integer                     :: n_glob
    real(kind=8), intent(inout) :: x(n_glob)
    integer                     :: MPI_GLOB

    integer :: n_pc
    logical :: family_master

    n_pc = solver%pc%rhs%n
    family_master = (solver%pc%my_id_n .eq. 0)

    call gather_rows_device(n_pc, solver%pc%row_index, n_glob, x, solver%pc%rhs%val)

    call solver%direct%solve_device(solver%pc%rhs)

    call scatter_rows_device(n_pc, solver%pc%row_index, family_master, solver%pc%row_factor, solver%pc%rhs%val, n_glob, x)

    call sum_over_ranks_device(n_glob, x, family_master, MPI_GLOB)
    ! now all ranks have the global solution vector

  end subroutine prec_device


!> y(i) = x(row_index(i)) on the device
  subroutine gather_rows_device(n_pc, row_index, n_glob, x, y)
    implicit none

    integer,               intent(in)    :: n_pc, n_glob
    integer(kind=int_all), intent(in)    :: row_index(n_pc)
    real(kind=8),          intent(in)    :: x(n_glob)
    real(kind=8),          intent(inout) :: y(n_pc)

    integer :: i

#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: row_index, x) map(tofrom: y)
#else
    !$omp parallel do
#endif
    do i = 1, n_pc
      y(i) = x(row_index(i))
    enddo

  end subroutine gather_rows_device


!> x = 0, and x(row_index(i)) = factor*y(i) on the first rank of a mode family (on the device)
  subroutine scatter_rows_device(n_pc, row_index, family_master, factor, y, n_glob, x)
    implicit none

    integer,               intent(in)    :: n_pc, n_glob
    integer(kind=int_all), intent(in)    :: row_index(n_pc)
    logical,               intent(in)    :: family_master
    real(kind=8),          intent(in)    :: factor
    real(kind=8),          intent(in)    :: y(n_pc)
    real(kind=8),          intent(inout) :: x(n_glob)

    integer :: i

#ifdef USE_GPU
    !$omp target teams distribute parallel do map(tofrom: x)
#else
    !$omp parallel do
#endif
    do i = 1, n_glob
      x(i) = 0.d0
    enddo

    if (family_master) then
#ifdef USE_GPU
      !$omp target teams distribute parallel do map(to: row_index, y) map(tofrom: x)
#else
      !$omp parallel do
#endif
      do i = 1, n_pc
        x(row_index(i)) = y(i)*factor
      enddo
    endif

  end subroutine scatter_rows_device


!> Sum of a device vector over the MPI ranks, on all ranks (only the first ranks of the mode
!! families contribute: the vector is zero on the other ranks)
  subroutine sum_over_ranks_device(n, x, contributes, comm)
    implicit none

    integer,      intent(in)    :: n
    real(kind=8), intent(inout) :: x(n)
    logical,      intent(in)    :: contributes
    integer,      intent(in)    :: comm

    integer :: ierr

#if (defined USE_GPU) && (defined USE_GPU_AWARE_MPI)
    ! (the MPI library works on the device memory)
    !$omp target data use_device_addr(x)
    call MPI_AllReduce(MPI_IN_PLACE,x,n,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    !$omp end target data
#else
    ! (through host memory)
    if (contributes) then
      call device_update_from(x, int(n,c_int64_t))
    else
      x(1:n) = 0.d0
    endif
    call MPI_AllReduce(MPI_IN_PLACE,x,n,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    call device_update_to(x, int(n,c_int64_t))
#endif

  end subroutine sum_over_ranks_device


!> Matrix-vector product y = A x for vectors on the device (block CSR matrix, x and y are mapped).
!! The rows of this rank are computed on the device, the rows of the other ranks are received.
  subroutine bcsr_matv_device(a_mat, n_glob, x, y, counts, displs)
    use data_structure,  only: type_SP_MATRIX
    implicit none

    type(type_SP_MATRIX)        :: a_mat
    integer,      intent(in)    :: n_glob
    real(kind=8), intent(in)    :: x(n_glob)
    real(kind=8), intent(inout) :: y(n_glob)
    integer,      intent(in)    :: counts(:), displs(:)   !< number of rows and first row (zero-based) of every rank

    integer                           :: i, j, ir, jc
    integer                           :: ierr, my_id
    integer                           :: iA_start, ix_start, iy
    real(kind=8)                      :: ddum
    integer                           :: blocksize, blocksize2
    integer                           :: index_offset, n_local, n_local_block
    integer                           :: n_before, n_after

    call MPI_COMM_RANK(a_mat%comm, my_id, ierr)

    blocksize = a_mat%block_size
    blocksize2 = blocksize*blocksize

    index_offset = (a_mat%my_ind_min - 1)*blocksize
    n_local_block = a_mat%my_ind_max - a_mat%my_ind_min + 1
    n_local   = n_local_block*a_mat%block_size

#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(2) private(j, iA_start, iy, ix_start, jc, ddum)
#else
    !$omp parallel do collapse(2) private(j, iA_start, iy, ix_start, jc, ddum)
#endif
    do i = 1, n_local_block
      do ir = 1, blocksize

        iy = index_offset + (i-1)*blocksize + ir

        ddum = 0.d0
        do j = a_mat%iblockptr(i), a_mat%iblockptr(i+1)-1
          iA_start = (j-1)*blocksize2 + 1
          ix_start = a_mat%jcn(iA_start)

          !$omp simd reduction(+:ddum)
          do jc = 1, blocksize
            ddum = ddum + a_mat%val(iA_start + (ir-1)*blocksize + (jc-1)) * x(ix_start + jc - 1)
          enddo
        enddo

        y(iy) = ddum
      enddo
    enddo

#if (defined USE_GPU) && (defined USE_GPU_AWARE_MPI)
    ! (the MPI library works on the device memory)
    !$omp target data use_device_addr(y)
    call MPI_Allgatherv(MPI_IN_PLACE,0,MPI_DATATYPE_NULL,y,counts,displs,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
    !$omp end target data
#else
    ! (through host memory: the rows of this rank to the host, the rows of the others to the device)
    n_before = index_offset
    n_after  = n_glob - index_offset - n_local
    if (n_local .gt. 0) call device_update_from(y(index_offset+1:index_offset+n_local), int(n_local,c_int64_t))
    call MPI_Allgatherv(MPI_IN_PLACE,0,MPI_DATATYPE_NULL,y,counts,displs,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
    if (n_before .gt. 0) call device_update_to(y(1:n_before), int(n_before,c_int64_t))
    if (n_after  .gt. 0) call device_update_to(y(index_offset+n_local+1:n_glob), int(n_after,c_int64_t))
#endif

  end subroutine bcsr_matv_device


 subroutine bcsr_matv_gpu(a_mat, x, b)
   use data_structure,  only: type_SP_MATRIX
   implicit none

   type(type_SP_MATRIX)                    :: a_mat
   real(kind=8), dimension(:)              :: x
   real(kind=8), dimension(:)              :: b

   integer                           :: i, j, ir, jc, ii
   integer                           :: ierr, my_id, n_cpu
   integer                           :: iA_start, ix_start, iy_start
   real(kind=8), allocatable         :: b_tmp(:)
   real(kind=8)                     :: ddum
   real(kind=8)                     :: xv

   integer                           :: blocksize, blocksize2
   integer                           :: n_glob, nnz, index_offset, n_local, n_local_block
   integer, allocatable              :: rc(:), rd(:)

   integer                  :: cc, cr
   real                     :: t1,t0

   integer :: block_count

   call system_clock(count=cc, count_rate=cr)
   t0 =  real(cc)/cr

   call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
   call MPI_COMM_SIZE(a_mat%comm, n_cpu, ierr)

   ! set module values
   n_glob = a_mat%ng ! rank of global sparse matrix
   nnz = a_mat%nnz ! number of nonzero entries in the local piece of global sparse matrix

   blocksize = a_mat%block_size
   blocksize2 = blocksize*blocksize

   index_offset = (a_mat%my_ind_min - 1)*blocksize
   n_local_block = a_mat%my_ind_max - a_mat%my_ind_min + 1
   n_local   = n_local_block*a_mat%block_size

   allocate(b_tmp(n_local))

   b_tmp(1:n_local) = 0.d0

#ifdef USE_GPU
!$omp target enter data map(to: x(1:n_glob)) map(alloc: b_tmp(1:n_local))
!$omp target teams distribute parallel do collapse(2) private(j, iA_start, iy_start, ix_start, jc, ddum)
do i = 1, n_local_block
    do ir = 1, blocksize

        iy_start = (i-1)*blocksize + ir

        ddum = 0.d0
        do j = a_mat%iblockptr(i), a_mat%iblockptr(i+1)-1
            iA_start = (j-1)*blocksize2 + 1
            ix_start = a_mat%jcn(iA_start)

            !$omp simd reduction(+:ddum)
            do jc = 1, blocksize
                ddum = ddum + a_mat%val(iA_start + (ir-1)*blocksize + (jc-1)) * x(ix_start + jc - 1)
            enddo
        enddo

        b_tmp(iy_start) = ddum
    enddo
enddo
!$omp end target teams distribute parallel do
!$omp target exit data map(from: b_tmp(1:n_local)) map(delete: x(1:n_glob))
#endif

   allocate(rc(n_cpu),rd(n_cpu))
   call MPI_Allgather(n_local, 1, MPI_INT, rc, 1, MPI_INT, a_mat%comm, ierr)

   rd(1) = 0
   do i = 2, n_cpu
     rd(i) = rd(i-1) + rc(i-1)
   enddo

   call MPI_Allgatherv(b_tmp,n_local,MPI_DOUBLE_PRECISION,b,rc,rd,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
   deallocate(b_tmp)
   deallocate(rc,rd)

   call system_clock(count=cc, count_rate=cr)
   t1 =  real(cc)/cr
   if (my_id.eq.0) write(*,*) "Elapsed time matv (s) = ", t1 - t0
 end subroutine bcsr_matv_gpu

end module mod_gmres2
