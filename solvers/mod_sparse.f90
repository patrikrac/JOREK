module mod_sparse
  use mod_sparse_data

  private
  public :: solve_sparse_system

  contains

!> solve Ax = rhs
!! sol_vec contains the initial guess
!! sol_vec, rhs_vec are broadcasted
!! solve_type - type of system, e.g. GS equilibrium, MHD system with preconditioner, etc.
  subroutine solve_sparse_system(a_mat, rhs_vec, sol_vec, solver, mhd_sim)
    use mod_integer_types
    use mod_clock
    use data_structure, only: type_SP_MATRIX, type_PRECOND, type_RHS
    use mod_simulation_data, only: type_MHD_SIM
    use mod_sparse_data, only: type_SP_SOLVER, library_name
    use mod_preconditioner, only: initialize_preconditioner, reset_preconditioner, update_pc_rhs, gather_solution, map_pc_vectors
#ifdef DIRECT_CONSTRUCTION
    use mod_direct_construction, only: update_pc_mat
#else
    use mod_distribute_preconditioner, only: update_pc_mat
#endif
#ifdef USE_BICGSTAB
    use mod_bicgstab, only: bicgstab_driver
#else
    !use mod_gmres, only: gmres_driver !< Legacy gmres_driver
    use mod_gmres2, only: gmres2_driver, prec_device
#endif
    use matio_module, only: save_mat_h5
    use sorting_module, only : convert_sorting, set_block_csr_permutations
    use mpi_mod
    use mod_device_arrays, only: device_enter, device_exit, device_copy, device_update_from
#ifdef USE_GPU
    use omp_lib, only: omp_target_memcpy, omp_get_initial_device, omp_get_default_device, omp_target_is_present
#endif

    implicit none

    type(type_SP_SOLVER)          :: solver
    type(type_SP_MATRIX)          :: a_mat
    type(type_RHS)                :: rhs_vec, sol_vec
    type(type_MHD_SIM), optional  :: mhd_sim

    integer                  :: my_id, n_mpi, ierr
    type(clcktype)           :: t_itstart, t0, t1, t2, t3

#ifdef USE_ADVANCED_TIMING
    real*8                   ::  t_pc_extract, t_pc_factor, t_solve_tot, t_solve_it
    type(clcktype)           ::  t_pc_extract_0, t_pc_extract_1,  t_pc_factor_0, t_pc_factor_1, t_solve_tot_0, t_solve_tot_1
#endif

    real*8                   :: tsecond
    integer(kind=int_all)    :: i
    logical                  :: verbose = .false.
    logical                  :: on_device                !< the vectors stay on the device
    integer(kind=c_int64_t)  :: n8
    integer                  :: tag = -1   !< tag for log file output
    character(len=13)        :: fname

    integer(kind=c_int), dimension(:), pointer   :: iptr => Null()
    integer(kind=c_int), dimension(:), pointer   :: jcn => Null()
    real(kind=c_double), dimension(:), pointer   :: val => Null()
    
#ifdef USE_GPU
    integer :: device_id
#endif

    integer                  :: cc, cr
    real                     :: tt1,tt0

    call MPI_COMM_SIZE(a_mat%comm, n_mpi, ierr)
    call MPI_COMM_RANK(a_mat%comm, my_id, ierr)

    sol_vec%n = rhs_vec%n

    verbose = solver%verbose.and.(my_id.eq.0)
#ifdef SAVEMATRIX
    write(fname,'(A5,I2.2,A3)') "matA_",my_id,".h5"
    call save_mat_h5(fname=fname, ng=a_mat%ng, nl=a_mat%ng, nnz=a_mat%nnz, &
                     irn=a_mat%irn, jcn=a_mat%jcn, val=a_mat%val, rhs=rhs_vec%val, &
                     block_size=a_mat%block_size)
#endif

#ifdef USE_GPU
      device_id = omp_get_default_device()
#endif

    ! Direct solver for the full system or the preconditioner blocks
    call solver%set_direct_solver()

    if (.not.solver%iterative) then

      if (verbose) tag = 0

      if (verbose) write(*,*) '****************************************'
      if (solver%equilibrium) then
        if (verbose) write(*,*) '*    Solving MHD equilibrium system    *'
      else
        if (verbose) write(*,*) '*Solving MHD system using direct solver*'
      endif
      if (verbose) write(*,*) '****************************************'

#ifdef USE_GPU
      if (solver%gpu) write(*,*) "WARNING: Direct solution on the GPU not supported. Proceeding on CPU..."
      if (a_mat%device_mapped) then
            write(*,*) "WARNING: Solving the system directly leads to large memory transfers."
            ! If we choose to solve directly, we need to make sure that the matrix is on the CPU
            !$omp target update from(a_mat%val(1:a_mat%nnz), a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz))
            !$omp target update from(rhs_vec%val(1:rhs_vec%n))
      endif
#endif

      if (verbose) write(*,*) "Using ", trim(library_name(solver%direct_library)), " solver"

      if (solver%direct%takes_matrix_arrays()) then
#ifdef USE_GPU
        ! STRUMPACK and PaStiX deallocate the matrix arrays: remove the device copies first
        !$omp target exit data map(delete: a_mat%val(1:a_mat%nnz), a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz))
#endif
        ! construct_matrix allocates the arrays again
        a_mat%allocated = .false.
      endif

      solver%direct%refine = .true.
      call solver%direct%solve_all(a_mat, rhs_vec, solver%solve_only, tag)

      do i=1,rhs_vec%n
        sol_vec%val(i) =  rhs_vec%val(i)
      enddo

      solver%step_success = .true.

    elseif (solver%iterative) then

      if (verbose) then
            write(*,*) '*********************************************'
            write(*,*) '* Solving MHD system using iterative solver *'
            write(*,*) '*********************************************'
      endif

      if (solver%verbose) tag = my_id

      ! condition for no PC update
      solver%solve_only = (solver%istep.gt.1) .and. ((solver%iter_gmres + solver%iter_prev <= 2*solver%iter_precon) &
                                              .and.  (solver%n_since_update < solver%max_steps_noUpdate))
      if (solver%newton%it.lt.2) then ! no counter within Newton loop
        if (solver%solve_only) then
          solver%n_since_update = solver%n_since_update + 1
        else
          solver%n_since_update = 0
        endif
      endif
      solver%solve_only = (solver%solve_only).or.(solver%newton%it.gt.1) ! no PC update within Newton loop

      if (.not. a_mat%bcsr_mapped) then
        call set_block_csr_permutations(a_mat)
      endif

      if (.not.solver%pc%initialized) then
        call initialize_preconditioner(solver%pc,a_mat%comm)
        ! set whether to distribute pc matrix when constructing by communication
        if (solver%direct%pc_row_distributed()) solver%pc%mat%row_distributed = .true.
        if (solver%direct%pc_col_distributed()) solver%pc%mat%col_distributed = .true.
        solver%pc%matrix_on_device = solver%direct%matrix_on_device()
      endif

! Finding PC solution
      if (.not.solver%solve_only) then
        ! free the old factors before the new matrix is built
        call solver%direct%release_factors()
#ifdef USE_ADVANCED_TIMING
        call clck_time_barrier(t_pc_extract_0)
#endif 
#ifdef DIRECT_CONSTRUCTION
        call update_pc_mat(solver%pc,mhd_sim)
#else
        call update_pc_mat(solver%pc,a_mat,mhd_sim)
#endif
#ifdef USE_ADVANCED_TIMING
        call clck_time_barrier(t_pc_extract_1); call clck_ldiff(t_pc_extract_0, t_pc_extract_1, t_pc_extract)
#endif 
      endif

#ifdef USE_BICGSTAB
      on_device = .false.
#else
      on_device = solver%device_vectors
#endif

      if (on_device) then
        ! --- rhs_vec is mapped by construct_matrix (rhs_vec%allocated) or here
        n8 = rhs_vec%n
        if (.not. rhs_vec%allocated) call device_enter(rhs_vec%val, n8, copy=.true.)
        call device_enter(sol_vec%val, n8, copy=.false.)
        call map_pc_vectors(solver%pc)
      else
        call update_pc_rhs(solver%pc,rhs_vec)
      endif
#ifdef SAVEMATRIX
      if (.not.solver%solve_only) then
        write(fname,'(A3,I2.2,A3)') "pc_",my_id,".h5"
        call save_mat_h5(fname, a_mat%ng, solver%pc%mat%ng,solver%pc%mat%nnz, &
                                       solver%pc%mat%irn, solver%pc%mat%jcn,solver%pc%mat%val, &
                                       solver%pc%row_index,solver%pc%rhs%val, solver%pc%mat%block_size)
      endif
#endif

#ifdef USE_ADVANCED_TIMING
        call clck_time_barrier(t_pc_factor_0)
#endif
      if (on_device) then
        if (.not. solver%solve_only) call solver%direct%factorize_all(solver%pc%mat, solver%pc%rhs, tag)
        call device_copy(n8, rhs_vec%val, sol_vec%val)
        call prec_device(solver, sol_vec%val, int(sol_vec%n), a_mat%comm)
      else
        call solver%direct%solve_all(solver%pc%mat, solver%pc%rhs, solver%solve_only, tag)
      endif
#ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_pc_factor_1); call clck_ldiff(t_pc_factor_0, t_pc_factor_1, t_pc_factor)
#endif

      call MPI_Barrier(a_mat%comm, ierr)

      if (.not. on_device) call gather_solution(solver%pc,sol_vec)

! iterative part
      solver%iter_prev  = solver%iter_gmres
      solver%iter_gmres = solver%iter_max

      call clck_time_barrier(t0)

#ifdef USE_BICGSTAB
      call bicgstab_driver(a_mat, rhs_vec, sol_vec, solver)
#else
      if (.not.a_mat%bcsr_mapped) then
        call set_block_csr_permutations(a_mat)
      endif

# ifdef USE_GPU
      if (.not. on_device) then
        !$omp target update from(rhs_vec%val)
      endif
# endif

# ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_solve_tot_0)
# endif

       iptr => a_mat%iblockptr
       jcn  => a_mat%jcn
       val  => a_mat%val

# ifdef USE_GPU
      if (solver%gpu .and. .not. a_mat%device_mapped) then
            ! matrix built on the host: copy it to the device for the matrix-vector product
            !$omp target enter data map(to: a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz), a_mat%val(1:a_mat%nnz))
      endif

      !$omp target data use_device_ptr(jcn, val, iptr) if(solver%gpu)
# endif
      call gmres2_driver(a_mat=a_mat,b=rhs_vec%val,x=sol_vec%val,n=sol_vec%n, solver=solver)
      !call gmres_driver(a_mat, rhs_vec, sol_vec, solver)
# ifdef USE_GPU
      !$omp end target data

      if (solver%gpu .and. .not. a_mat%device_mapped) then
            !$omp target exit data map(delete: a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz), a_mat%val(1:a_mat%nnz))
      endif
# endif

      if (on_device) then
        ! --- Copy the solution to the host
        call device_update_from(sol_vec%val, n8)
        call device_exit(sol_vec%val, n8)
        if (.not. rhs_vec%allocated) call device_exit(rhs_vec%val, n8)
      endif

# ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_solve_tot_1); call clck_ldiff(t_solve_tot_0, t_solve_tot_1, t_solve_tot)
# endif

#endif 
 
#ifdef USE_ADVANCED_TIMING
      t_solve_it = t_solve_tot / solver%iter_gmres
      write(1011, '(4F12.6)', ADVANCE='NO') t_pc_extract, t_pc_factor, t_solve_tot, t_solve_it
#endif
      call clck_time_barrier(t1)
      call clck_ldiff(t0,t1,tsecond)
      if (my_id .eq. 0) write(*,FMT_TIMING)  my_id, '#  Elapsed time Solve :',tsecond

      if (verbose) write(*,'(A32,I5)') 'Number of iterations: ', solver%iter_gmres

      solver%step_success = (solver%iter_gmres .lt. solver%iter_max)

    endif

  end subroutine solve_sparse_system


end module mod_sparse
