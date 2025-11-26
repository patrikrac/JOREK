module mod_gmres2
!#ifdef USE_GMRES
  use iso_c_binding
  use mpi_mod
  use mod_sparse_data, only: pastix, mumps, strumpack
  use mod_integer_types

  private
  public :: gmres2_driver

contains

!> solve a_mat x=b using iterative GMRES method with left preconditioning
!! The code is based on the GMRES algorithm developed at
!! Lawrence Berkeley National Lab, Computational Research Division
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
  real(kind=8), dimension(:), allocatable, target :: givens_c, givens_s, hess, V, b_prec, b_, s_

  integer :: my_id, my_id_n, n_cpu, ierr
  integer :: MPI_GLOB, MPI_COMM_N

  external :: dcopy, daxpby, daxpy, dgemv, dscal, dtrsv
  real(kind=8), external :: dnrm2, ddot

  MPI_GLOB   = a_mat%comm
  MPI_COMM_N = solver%pc%MPI_COMM_N

  call MPI_COMM_RANK(MPI_GLOB, my_id, ierr)
  call MPI_COMM_SIZE(MPI_GLOB, n_cpu, ierr)
  call MPI_COMM_RANK(MPI_COMM_N, my_id_n, ierr)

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
  call dcopy(n, b, 1, b_prec, 1)
  ! --- b = M^-1 b --- 
  call prec(solver, b_prec, b_prec, n, MPI_GLOB, MPI_COMM_N)

  no_conv = .true.
  totit = 0;

  do while (no_conv)
    ! --- v_1 = A * x ---
    if(solver%gpu) then
      call bcsr_matv_gpu(a_mat, x, V(1:n))
      !call bcsr_cusparse_matv_gpu(a_mat, x, V(1:n))
    else
      call bcsr_matv(a_mat, x, V(1:n))
    endif   
    ! --- v_1 = M^-1 v_1 ---
    call prec(solver, V(1:n), V(1:n), n, MPI_GLOB, MPI_COMM_N)

    ! --- v_1 = b - v_1 (Preconditioned residual) ---
    call daxpby(n, 1.d0, b_prec(1:n), 1, -1.d0, V(1:n), 1)

    ! --- rho = ||v_1||_2 ---
    rho = dnrm2(n, V(1:n), 1)
    if (totit .eq. 0) rho0 = rho
    if ((rho/rho0 < rtol) .or. (rho < atol)) then
      no_conv = .false.
      exit
    endif
    !--- v_1 = v_1 / rho
    call dscal(n, 1./rho, V(1:n), 1)
    b_(1) = rho
    b_(2:restart+1) = 0.d0
    nrit = restart-1
    if (my_id.eq.0) write(*,*) "GMRES it. ", totit, "res = ", rho, "rel.res = ", rho/rho0, "restart!"

    do it = 1, restart
      totit = totit +1
      ! --- v_j+1 = A * v_j --- 
      if (solver%gpu) then 
        call bcsr_matv_gpu(a_mat, V((it-1)*n+1:it*n), V(it*n+1: (it+1)*n))
        !call bcsr_cusparse_matv_gpu(a_mat, V((it-1)*n+1:it*n), V(it*n+1: (it+1)*n))
      else
        call bcsr_matv(a_mat, V((it-1)*n+1:it*n), V(it*n+1: (it+1)*n))
      endif
      ! --- v_j+1 = M^-1 v_j+1 --- 
      call prec(solver, V(it*n+1:it*n+n), V(it*n+1:it*n+n), n, MPI_GLOB, MPI_COMM_N)

      ! --- Orthogonalization ---
      if (GSC) then ! Gram-Schmidt Classical
        call dgemv('C', n, it, 1.d0, V(1), n, V(it*n+1), 1, 0.d0, hess((it-1)*ldh+1), 1)
        call dgemv('N', n, it, -1.d0, V(1), n, hess((it-1)*ldh+1), 1, 1.d0, V(it*n+1), 1)
        ! --- h_j+1,j = ||v_j+1||_2 ---
        hess(it+(it-1)*ldh+1) = dnrm2(n, V(it*n+1), 1)
      elseif (GSM) then ! Gram-Schmidt Modified
        do k=1,it
          hess(k+(it-1)*ldh) = ddot(n, V((k-1)*n+1), 1, V(it*n+1), 1)
          ! --- h_j+1,j = ||v_j+1||_2 ---
          call daxpy(n, -hess(k+(it-1)*ldh), V((k-1)*n+1), 1, V(it*n+1), 1)
        enddo
        ! --- h_j+1,j = ||v_j+1||_2 ---
        hess(it+(it-1)*ldh+1) = dnrm2(n, V(it*n+1), 1)
      elseif (GSCI) then ! Gram-Schmidt Classical Iterative 
        norm_p = dnrm2(n, V(it*n+1), 1)
        hess((it-1)*ldh+1:(it-1)*ldh+1+it) = 0.d0
        do j=1,n_ortho
          call dgemv('C', n, it, 1.d0, V(1), n, V(it*n+1), 1, 0.d0, s_(1), 1)
          call dgemv('N', n, it, -1.d0, V(1), n, s_(1), 1, 1.d0, V(it*n+1), 1)
          call daxpy(it, 1.d0, s_(1), 1, hess((it-1)*ldh+1), 1)
          ! --- h_j+1,j = ||v_j+1||_2 ---
          hess(it+(it-1)*ldh+1) = dnrm2(n, V(it*n+1), 1)
          if (2.d0 * hess(it+(it-1)*ldh+1) .gt. norm_p) exit ! Stopping criterion for iterative GS methods
        enddo
      elseif (GSMI) then ! Gram-Schmidt Modified Iterative
        norm_p = dnrm2(n, V(it*n+1), 1)
        hess((it-1)*ldh+1:(it-1)*ldh+1+it) = 0.d0
        do j=1,n_ortho
          do k=1,it
            s_(k) = ddot(n, V((k-1)*n+1), 1, V(it*n+1), 1)
            call daxpy(n, -s_(k), V((k-1)*n+1), 1, V(it*n+1), 1)
          enddo
          call daxpy(it, 1.d0, s_(1), 1, hess((it-1)*ldh+1), 1)
          ! --- h_j+1,j = ||v_j+1||_2 ---
          hess(it+(it-1)*ldh+1) = dnrm2(n, V(it*n+1), 1)
          if (2.d0 * hess(it+(it-1)*ldh+1) .gt. norm_p) exit ! Stopping criterion for iterative GS methods
        enddo
      endif

      ! --- v_j+1 = v_j+1 / h_j+1,j --- 
      call dscal(n, 1./hess(it+(it-1)*ldh+1), V(it*n+1), 1)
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
      if (my_id.eq.0) write(*,"(A8,X,I4,X,A4,X,E14.6,X,A8,X,E14.6)") "GMRES it", totit, "res=", rho, "rel.res=", rho/rho0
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
    call dgemv('N', n, nrit+1, 1.d0, V(1), n, b_(1), 1, 1.d0, x, 1)

  enddo

  deallocate(givens_c,givens_s,b_,hess,V,b_prec)
  if (GSCI .or. GSMI) deallocate(s_) 

end subroutine gmres2_driver


!> apply preconditioner y = M\x
  subroutine prec(solver, x, b, n_glob, MPI_GLOB, MPI_COMM_N)
    use mod_sparse_data, only: type_SP_SOLVER
#ifdef USE_STRUMPACK
    use mod_strumpack, only: strumpack_solve
#endif
#ifdef USE_PASTIX
    use mod_pastix, only: pastix_solve
#endif
#ifdef USE_MUMPS
    use mod_mumps, only: mumps_solve
#endif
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
    if (solver%library.eq.strumpack) then
#ifdef USE_STRUMPACK
      call strumpack_solve(solver%spss, solver%pc%rhs)
#endif
    elseif (solver%library.eq.pastix) then
#ifdef USE_PASTIX
      call pastix_solve(solver%ptss, solver%pc%rhs)
#endif
    elseif (solver%library.eq.mumps) then
#ifdef USE_MUMPS
      call mumps_solve(solver%mmss, solver%pc%rhs)
#endif
    endif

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

!!> get matrix-vector product b=Ax
 subroutine matv(a_mat, x, b)
   use data_structure,  only: type_SP_MATRIX
   implicit none

   type(type_SP_MATRIX)                    :: a_mat
   real(kind=8), dimension(:), intent(in)  :: x
   real(kind=8), dimension(:), intent(inout) :: b

   integer                           :: i, j, ir, jc
   integer                           :: ierr, my_id, n_cpu
   integer                           :: iA_start, ix_start, iy_start
   real(kind=8), allocatable         :: b_tmp_block(:), b_tmp(:)

   integer                           :: blocksize, blocksize2
   integer                           :: n_blocks, n_glob, nnz, index_offset, n_local
   integer, allocatable              :: rc(:), rd(:)
   
   integer                  :: cc, cr
   real                     :: t1,t0

   call system_clock(count=cc, count_rate=cr)
   t0 =  real(cc)/cr

   call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
   call MPI_COMM_SIZE(a_mat%comm, n_cpu, ierr)

   ! set module values
   n_glob = a_mat%ng ! rank of global sparse matrix
   nnz = a_mat%nnz ! number of nonzero entries in the local piece of global sparse matrix

   blocksize = a_mat%block_size

   blocksize2 = blocksize*blocksize
   n_blocks = nnz/blocksize2

   index_offset = (a_mat%my_ind_min - 1)*blocksize
   n_local   = (a_mat%my_ind_max - a_mat%my_ind_min + 1)*a_mat%block_size

   allocate(b_tmp_block(a_mat%block_size))
   allocate(b_tmp(n_local))

   b_tmp(1:n_local) = 0.d0

!$omp parallel                                    &
!$omp private(i,iA_start,ix_start,iy_start,b_tmp_block)           &
!$omp reduction(+:b_tmp)
!$omp do schedule(guided)
   do i = 1, n_blocks

     iA_start = (i - 1)*blocksize2
     ix_start = a_mat%jcn(iA_start + 1)
     iy_start = a_mat%irn(iA_start + 1) - index_offset

     call dgemv('T', blocksize, blocksize, 1.d0, a_mat%val(iA_start + 1), blocksize, x(ix_start), 1, 0.d0, b_tmp_block, 1)

     b_tmp(iy_start:iy_start + blocksize - 1) = b_tmp(iy_start:iy_start + blocksize - 1) + b_tmp_block(1:blocksize)

   enddo
!$omp end do
!$omp end parallel

   allocate(rc(n_cpu),rd(n_cpu))
   call MPI_Allgather(n_local, 1, MPI_INT, rc, 1, MPI_INT, a_mat%comm, ierr)

   rd(1) = 0
   do i = 2, n_cpu
     rd(i) = rd(i-1) + rc(i-1)
   enddo

   call MPI_Allgatherv(b_tmp,n_local,MPI_DOUBLE_PRECISION,b,rc,rd,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
   deallocate(b_tmp, b_tmp_block)
   deallocate(rc,rd)

   call system_clock(count=cc, count_rate=cr)
   t1 =  real(cc)/cr
   if (my_id.eq.0) write(*,*) "Elapsed time matv (s) = ", t1 - t0

 end subroutine matv

 subroutine bcsr_matv(a_mat, x, b)
   use data_structure,  only: type_SP_MATRIX
   implicit none

   type(type_SP_MATRIX)                    :: a_mat
   real(kind=8), dimension(:), intent(in)  :: x
   real(kind=8), dimension(:), intent(inout) :: b

   integer                           :: i, j, ir, jc
   integer                           :: ierr, my_id, n_cpu
   integer                           :: iA_start, ix_start, iy_start
   real(kind=8), allocatable         :: b_tmp_block(:), b_tmp(:)

   integer                           :: blocksize, blocksize2
   integer                           :: n_blocks, n_glob, nnz, index_offset, n_local, n_local_block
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
   n_blocks = nnz/blocksize2

   index_offset = (a_mat%my_ind_min - 1)*blocksize
   n_local_block = a_mat%my_ind_max - a_mat%my_ind_min + 1
   n_local   = n_local_block*a_mat%block_size

   allocate(b_tmp_block(a_mat%block_size))
   allocate(b_tmp(n_local))

   b_tmp(1:n_local) = 0.d0

!$omp parallel                                    &
!$omp private(i, iy_start,j,iA_start,ix_start,b_tmp_block) shared(b_tmp)     
!$omp do schedule(guided)
   do i = 1, n_local_block
      iy_start = (i-1)*blocksize + 1
     ! Iterate over nnz blocks of the current block row
      b_tmp_block = 0.d0
      do j = a_mat%iblockptr(i), a_mat%iblockptr(i+1)-1
        iA_start = (j-1)*blocksize2 + 1
        ix_start = a_mat%jcn(iA_start)
        ! Perform a dense block-vector multiplication
        call dgemv('T', blocksize, blocksize, 1.d0, a_mat%val(iA_start), blocksize, x(ix_start), 1, 1.d0, b_tmp_block, 1)
      enddo   
      b_tmp(iy_start:iy_start + blocksize - 1) = b_tmp(iy_start:iy_start + blocksize - 1) + b_tmp_block(1:blocksize)
   enddo  
!$omp end do
!$omp end parallel


   allocate(rc(n_cpu),rd(n_cpu))
   call MPI_Allgather(n_local, 1, MPI_INT, rc, 1, MPI_INT, a_mat%comm, ierr)
   if (my_id.eq.0) write(*,*) "rc", rc(1:n_cpu)

   rd(1) = 0
   do i = 2, n_cpu
     rd(i) = rd(i-1) + rc(i-1)
   enddo
   if (my_id.eq.0) write(*,*) "rc", rc(1:n_cpu)

   call MPI_Allgatherv(b_tmp,n_local,MPI_DOUBLE_PRECISION,b,rc,rd,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
   deallocate(b_tmp, b_tmp_block)
   deallocate(rc,rd)

   call system_clock(count=cc, count_rate=cr)
   t1 =  real(cc)/cr
   if (my_id.eq.0) write(*,*) "Elapsed time matv (s) = ", t1 - t0

 end subroutine bcsr_matv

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


 subroutine bcsr_cusparse_matv_gpu(a_mat, x, b)
   use data_structure,  only: type_SP_MATRIX
   use iso_c_binding
   use iso_fortran_env, only: real64, int32
#ifdef USE_CUSPARSE
   use cusparse
#endif
   implicit none

   type(type_SP_MATRIX)                    :: a_mat
   real(kind=real64), dimension(:)              :: x
   real(kind=real64), dimension(:)              :: b
#ifdef USE_CUSPARSE
   type(cusparseHandle) :: handle
   integer(4) :: err 
   integer(c_int) :: version

   type(cusparseMatDescr) :: descrA

   real(kind=real64), pointer :: val(:)
   integer(kind=int32), pointer :: iblockptr(:), jcn(:)

   real(kind=real64), allocatable         :: b_tmp(:)

   integer                           :: i, ierr, my_id, n_cpu
   integer(kind=int32) :: n_local_block, n_col_block, blocksize, nnz_blocks
   integer :: n_glob, nnz, blocksize2, index_offset, n_local

   real(kind=real64) :: alpha_r = 1.d0
   real(kind=real64) :: beta_r = 0.d0

   integer, allocatable              :: rc(:), rd(:)

   integer                  :: cc, cr
   real                     :: t1,t0

   call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
   call MPI_COMM_SIZE(a_mat%comm, n_cpu, ierr)

   call system_clock(count=cc, count_rate=cr)
   t0 =  real(cc)/cr

   val => a_mat%val
   iblockptr => a_mat%iblockptr
   jcn => a_mat%jcn_block

   ! set module values
   n_glob = a_mat%ng ! rank of global sparse matrix
   nnz = a_mat%nnz ! number of nonzero entries in the local piece of global sparse matrix

   blocksize = a_mat%block_size
   blocksize2 = blocksize*blocksize

   index_offset = (a_mat%my_ind_min - 1)*blocksize
   n_local_block = a_mat%my_ind_max - a_mat%my_ind_min + 1
   n_local   = n_local_block*a_mat%block_size

   n_col_block = n_glob / blocksize

   nnz_blocks = a_mat%nnz / blocksize2

   allocate(b_tmp(n_local))

  !$omp target data map(to: x, val, iblockptr, jcn) map(from: b_tmp) 

  err = cusparseCreate(handle)
  !err = cusparseGetVersion(handle, version)
  !write(*,*) "cuSPARSE version ", version
  err = cusparseCreateMatDescr(descrA)
  err = cusparseSetMatType(descrA, CUSPARSE_MATRIX_TYPE_GENERAL)
  err = cusparseSetMatIndexBase(descrA, CUSPARSE_INDEX_BASE_ONE)

  !$omp target data use_device_addr(val, iblockptr, jcn, x, b_tmp)
  err = cusparseDbsrmv(handle, CUSPARSE_DIRECTION_ROW, CUSPARSE_OPERATION_NON_TRANSPOSE, &
                                      n_local_block, n_col_block, nnz_blocks, &
                                      alpha_r, descrA, val, iblockptr, jcn, blocksize, &
                                      x, beta_r, b_tmp)
  !$omp end target data

  !$omp end target data

  if (err /= 0) then
    write(*,*) "Matrix-vector multiplication failed"
    stop 1
  endif

  err = cusparseDestroyMatDescr(descrA)
  err = cusparseDestroy(handle)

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
#endif
 end subroutine bcsr_cusparse_matv_gpu

   subroutine bcsr_rocparse_matv_gpu(a_mat, x, b)
    use data_structure,  only: type_SP_MATRIX
    use iso_c_binding
    use iso_fortran_env, only: real64, int32
    use omp_lib
#ifdef USE_ROCSPARSE
    use hipfort
    use hipfort_rocsparse
    use hipfort_rocsparse_enums
#endif
    implicit none

    type(type_SP_MATRIX)                   :: a_mat
    real(kind=8), dimension(:)              :: x
    real(kind=8), dimension(:)              :: b
   ! real(kind=real64), intent(in), target   :: x(a_mat%ng)
   ! real(kind=real64), intent(out)          :: b(a_mat%ng)

#ifdef USE_ROCSPARSE
    type(c_ptr) :: handle
    integer               :: err 

    type(c_ptr) :: descrA

    real(kind=real64), pointer      :: val(:)
    integer(kind=int32), pointer    :: iblockptr(:), jcn(:)

    real(kind=real64), allocatable, target         :: b_tmp(:)

    integer                           :: i, ierr, my_id, n_cpu
    integer(kind=int32) :: n_local_block, n_col_block, blocksize, nnz_blocks
    integer :: n_glob, nnz, blocksize2, index_offset, n_local

    real(kind=real64) :: alpha_r = 1.d0
    real(kind=real64) :: beta_r = 0.d0

    !type(c_ptr) :: d_val, d_iblockptr, d_jcn, d_x, d_btmp
    real(kind=real64),target   :: d_val(a_mat%nnz)
    integer(kind=int32),target :: d_jcn(a_mat%nnz)
    integer(kind=int32),target :: d_iblockptr((a_mat%my_ind_max - a_mat%my_ind_min + 1) + 1)
    real(kind=real64),target   :: d_x(a_mat%ng)
    real(kind=real64),target   :: d_btmp((a_mat%my_ind_max - a_mat%my_ind_min + 1) * a_mat%block_size)

    integer, allocatable              :: rc(:), rd(:)

    integer                  :: cc, cr
    real                     :: t1,t0

    !$omp target data map(alloc: d_val, d_jcn, d_iblockptr, d_x) map(from: d_btmp)

    call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
    call MPI_COMM_SIZE(a_mat%comm, n_cpu, ierr)

    call system_clock(count=cc, count_rate=cr)
    t0 =  real(cc)/cr

    !val => a_mat%val
    !iblockptr => a_mat%iblockptr
    !jcn => a_mat%jcn_block

    ! set module values
    n_glob = a_mat%ng ! rank of global sparse matrix
    nnz = a_mat%nnz ! number of nonzero entries in the local piece of global sparse matrix

    blocksize = a_mat%block_size
    blocksize2 = blocksize*blocksize

    index_offset = (a_mat%my_ind_min - 1)*blocksize
    n_local_block = a_mat%my_ind_max - a_mat%my_ind_min + 1
    n_local   = n_local_block*a_mat%block_size

    n_col_block = n_glob / blocksize

    nnz_blocks = a_mat%nnz / blocksize2

    !allocate(b_tmp(n_local))
    !$omp target teams distribute parallel do map(to: a_mat%val, a_mat%jcn)
    do i = 1,a_mat%nnz
      d_val(i) = a_mat%val(i)
      d_jcn(i) = a_mat%jcn(i)
    enddo
    !$omp end target teams distribute parallel do 

    !$omp target teams distribute parallel do map(to: a_mat%iblockptr)
    do i = 1,n_local_block+1
      d_iblockptr(i) = a_mat%iblockptr(i)
    enddo
    !$omp end target teams distribute parallel do 

    !$omp target teams distribute parallel do map(to: x)
    do i = 1,n_glob
      d_x(i) = x(i)
    enddo
    !$omp end target teams distribute parallel do 

    !!$omp target data map(to: x, val, iblockptr, jcn) map(from: b_tmp) 

    err = rocsparse_create_handle_(handle)

    err = rocsparse_create_mat_descr_(descrA)
    err = rocsparse_set_mat_type_(descrA, rocsparse_matrix_type_general)
    err = rocsparse_set_mat_index_base_(descrA, rocsparse_index_base_one)

    !$omp target data use_device_addr(d_x, d_btmp, d_val, d_iblockptr, d_jcn)
    !d_val       = omp_get_mapped_ptr(c_loc(val),       omp_get_default_device())
    !d_iblockptr = omp_get_mapped_ptr(c_loc(iblockptr), omp_get_default_device())
    !d_jcn       = omp_get_mapped_ptr(c_loc(jcn),       omp_get_default_device())
    !d_x         = omp_get_mapped_ptr(c_loc(x),         omp_get_default_device())
    !d_btmp      = omp_get_mapped_ptr(c_loc(b_tmp),     omp_get_default_device())
    err = rocsparse_dbsrmv_(handle, rocsparse_direction_row, rocsparse_operation_none, &
                                    n_local_block, n_col_block, nnz_blocks, & 
                                    alpha_r, descrA, c_loc(d_val), c_loc(d_iblockptr), c_loc(d_jcn), blocksize, &
                                    c_loc(d_x), beta_r, c_loc(d_btmp))
    err = hipdevicesynchronize_()
    !$omp end target data

    !!$omp end target data

    !$omp end target data

    if (err /= 0) then
      write(*,*) "Matrix-vector multiplication failed"
      stop 1
    endif

    err = rocsparse_destroy_mat_descr_(descrA)
    err = rocsparse_destroy_handle_(handle)

    allocate(rc(n_cpu),rd(n_cpu))
    call MPI_Allgather(n_local, 1, MPI_INT, rc, 1, MPI_INT, a_mat%comm, ierr)

    rd(1) = 0
      do i = 2, n_cpu
      rd(i) = rd(i-1) + rc(i-1)
    enddo

    call MPI_Allgatherv(d_btmp,n_local,MPI_DOUBLE_PRECISION,b,rc,rd,MPI_DOUBLE_PRECISION,a_mat%comm,ierr)
    !deallocate(b_tmp)
    deallocate(rc,rd)

    call system_clock(count=cc, count_rate=cr)
    t1 =  real(cc)/cr
    if (my_id.eq.0) write(*,*) "Elapsed time matv (s) = ", t1 - t0
#endif
  end subroutine bcsr_rocparse_matv_gpu

end module mod_gmres2
