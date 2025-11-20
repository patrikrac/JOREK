!
!   Module for all matrix-vector kernels
!

module mod_matvec
  use iso_c_binding
  use mpi_mod
  implicit none

  private
  public :: matv, bcsr_matv, bcsr_matv_gpu, bcsr_cusparse_matv_gpu

  contains
  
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

end module mod_matvec