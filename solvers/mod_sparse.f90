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
    use mod_sparse_data, only: type_SP_SOLVER, mumps, pastix, strumpack
    use mod_preconditioner, only: initialize_preconditioner, reset_preconditioner, update_pc_rhs, gather_solution
#ifdef DIRECT_CONSTRUCTION
    use mod_direct_construction, only: update_pc_mat
#else
    use mod_distribute_preconditioner, only: update_pc_mat
#endif
#ifdef USE_STRUMPACK
    use mod_strumpack, only: spk_delete_factors
#endif
#ifdef USE_BICGSTAB
    use mod_bicgstab, only: bicgstab_driver
#else
    !use mod_gmres, only: gmres_driver
    use mod_gmres2, only: gmres2_driver
#endif
    use matio_module, only: save_mat_h5
    use sorting_module, only : convert_sorting, set_csr_permutations
    use mpi_mod
#ifdef USE_GPU
    use omp_lib, only: omp_target_memcpy, omp_get_initial_device, omp_get_default_device, omp_target_is_present
#endif

    implicit none

    type(type_SP_SOLVER)          :: solver
    type(type_SP_MATRIX)          :: a_mat
    type(type_RHS)                :: rhs_vec, sol_vec
    type(type_MHD_SIM), optional  :: mhd_sim

    integer                  :: my_id, n_cpu, ierr
    type(clcktype)           :: t_itstart, t0, t1, t2, t3

#ifdef USE_ADVANCED_TIMING
    real*8                   ::  t_pc_extract, t_pc_factor, t_solve_tot, t_solve_it
    type(clcktype)           ::  t_pc_extract_0, t_pc_extract_1,  t_pc_factor_0, t_pc_factor_1, t_solve_tot_0, t_solve_tot_1
#endif

    real*8                   :: tsecond
    integer(kind=int_all)    :: i
    logical                  :: verbose = .false.
    integer                  :: tag = -1   !< tag for log file output
    character(len=13)        :: fname
    
    integer :: ib, k
    integer(kind=c_int), dimension(:), pointer   :: idum => Null()

    integer :: nr, n_block
    integer(kind=int_all) nnz
    integer(kind=c_int), dimension(:), pointer   :: iptr => Null()
    integer(kind=c_int), dimension(:), pointer   :: jcn => Null()
    real(kind=c_double), dimension(:), pointer   :: val => Null()
    integer(kind=int_all), dimension(:), pointer :: csr_map => Null()

    real(kind=8), dimension(:), pointer :: rhs_val => Null()

#ifdef USE_GPU
    INTEGER(KIND=C_SIZE_T) :: dst_offset, src_offset
    INTEGER(KIND=C_INT)    :: err
    real(kind=8) :: DUMMY_REAL (1:1)
    integer :: device_id
#endif

    integer                  :: cc, cr
    real                     :: tt1,tt0


    external :: solve_mumps_all, solve_pastix_all, solve_strumpack_all

    call MPI_COMM_SIZE(a_mat%comm, n_cpu, ierr)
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

    if (.not.solver%iterative) then


      if (verbose) tag = 0

      if (solver%equilibrium) then
        if (verbose) write(*,*) "Solving MHD equilibrium system"
      else
        if (verbose) write(*,*) "Solving MHD system using direct solver"
      endif

#ifdef USE_GPU
      if (verbose) write(*,*) "WARNING Solving the system directly on leads to large memory transfers."
      ! If we choose to solve directly, we need to make sure that the matrix is on the CPU
      !$omp target update from(a_mat%val(1:a_mat%nnz), a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz)) device(device_id)
      !$omp target update from(rhs_vec%val(1:rhs_vec%n)) device(device_id)

      ! In the case of STRUMPACK the matrix is deallocated, but since it is renamed this only works here
      !$omp target exit data map(delete: a_mat%val(1:a_mat%nnz), a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz)) device(device_id)
#endif
       print *, "After memcpy a_mat%val: ", omp_target_is_present(c_loc(a_mat%val), device_id)

      if (solver%library.eq.mumps) then
#ifdef USE_MUMPS
        if (verbose) write(*,*) "Using MUMPS solver"
        solver%mmss%equilibrium = solver%equilibrium
        call solve_mumps_all(solver%mmss, a_mat, rhs_vec, solver%solve_only, tag)
#endif
      elseif (solver%library.eq.strumpack) then
#ifdef USE_STRUMPACK
        if (verbose) write(*,*) "Using STRUMPACK solver"
        solver%spss%equilibrium = solver%equilibrium
        call solve_strumpack_all(solver%spss, a_mat, rhs_vec, solver%solve_only, tag)
#endif
      elseif (solver%library.eq.pastix) then
#if (defined USE_PASTIX) || (defined USE_PASTIX6)
        if (verbose) write(*,*) "Using PaStiX solver"
        solver%ptss%equilibrium = solver%equilibrium
        solver%ptss%refine = .true.
        call solve_pastix_all(solver%ptss, a_mat, rhs_vec, solver%solve_only, tag)
#endif
      endif

      do i=1,rhs_vec%n
        sol_vec%val(i) =  rhs_vec%val(i)
      enddo

      solver%step_success = .true.

    elseif (solver%iterative) then

      if (verbose) write(*,*) "Solving MHD system using iterative solver"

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

      if (.not.solver%pc%initialized) then
        call initialize_preconditioner(solver%pc,a_mat%comm)
        ! set whether to distribute pc matrix when constructing by communication
        if (solver%library.eq.strumpack) solver%pc%mat%row_distributed = .true.
#if (defined USE_PASTIX6)
        if (solver%library.eq.pastix) solver%pc%mat%col_distributed = .true.
#endif
      endif

! Finding PC solution
      if (.not.solver%solve_only) then
#ifdef USE_STRUMPACK
        if ((solver%library.eq.strumpack).and.(solver%spss%analyzed)) call spk_delete_factors(solver%spss%sscp)
#endif
#ifdef USE_ADVANCED_TIMING
        call clck_time_barrier(t_pc_extract_0)
#endif 
        call update_pc_mat(solver%pc,a_mat,mhd_sim)
#ifdef USE_ADVANCED_TIMING
        call clck_time_barrier(t_pc_extract_1); call clck_ldiff(t_pc_extract_0, t_pc_extract_1, t_pc_extract)
#endif 
      endif

      call update_pc_rhs(solver%pc,rhs_vec)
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
      if (solver%library.eq.mumps) then
#ifdef USE_MUMPS
        call solve_mumps_all(solver%mmss, solver%pc%mat, solver%pc%rhs, solver%solve_only, tag)
#endif
      elseif (solver%library.eq.strumpack) then
#ifdef USE_STRUMPACK
        call solve_strumpack_all(solver%spss, solver%pc%mat, solver%pc%rhs, solver%solve_only, tag)
#endif
      elseif (solver%library.eq.pastix) then
#if (defined USE_PASTIX) || (defined USE_PASTIX6)
        call solve_pastix_all(solver%ptss, solver%pc%mat, solver%pc%rhs, solver%solve_only, tag)
#endif
      endif
#ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_pc_factor_1); call clck_ldiff(t_pc_factor_0, t_pc_factor_1, t_pc_factor)
#endif

      call MPI_Barrier(a_mat%comm, ierr)

      call gather_solution(solver%pc,sol_vec)

! iterative part
      solver%iter_prev  = solver%iter_gmres
      solver%iter_gmres = solver%iter_max

#ifdef USE_BICGSTAB
      call bicgstab_driver(a_mat, rhs_vec, sol_vec, solver)
#else
      if (.not.a_mat%csr_mapped) then
        call set_csr_permutations(a_mat=a_mat, irn=a_mat%irn)
      endif

! # ifdef USE_GPU
!       nnz = a_mat%nnz
!       nr = a_mat%nr
!       n_block = nnz/a_mat%block_size
!       val => a_mat%val(1:nnz)
!       iptr => a_mat%iptr(1:nr+1)
!       jcn => a_mat%jcn(1:nnz)
!       csr_map => a_mat%coo_to_csr_map(1:n_block)

!       call system_clock(count=cc, count_rate=cr)
!       tt0 =  real(cc)/cr

!       if(.not.a_mat%device_mapped) then
!         call check_omp_default_device
! !$omp target enter data map(to:val(1:nnz),iptr(1:nr+1),jcn(1:nnz),csr_map(1:n_block))
!         a_mat%device_mapped = .true.
!         call system_clock(count=cc, count_rate=cr)
!         tt1 =  real(cc)/cr
!         write(*,*) "Time to offload (s)", tt1 - tt0
!       else
! !$omp target update to(val(1:nnz))
!         call system_clock(count=cc, count_rate=cr)
!         tt1 =  real(cc)/cr
!         write(*,*) "Time to update (s)", tt1 - tt0
!       endif
! # endif

! # ifdef USE_GPU
!       nnz = a_mat%nnz
!       nr = a_mat%nr
!       n_block = nnz/a_mat%block_size
!       iptr => a_mat%iptr(1:nr+1)
!       csr_map => a_mat%coo_to_csr_map(1:n_block)

!       call system_clock(count=cc, count_rate=cr)
!       tt0 =  real(cc)/cr

!       !Transfer the rhs_vec%val array from the device to the host
!       allocate(rhs_val(rhs_vec%n))

!       dst_offset = 0; src_offset = 0

!       !$omp target data use_device_addr(rhs_vec%val)
!       ! Transfer the row index field
!       err = omp_target_memcpy(C_LOC(rhs_val), C_LOC(rhs_vec%val), rhs_vec%n*sizeof(DUMMY_REAL), dst_offset, src_offset, omp_get_initial_device(), omp_get_default_device())
!       if (err  /= 0) then
!             write(*,*) "Memory transfer to host unsuccesfull. rhs_vec%val."
!       endif
!       !$omp end target data

!       tt1 =  real(cc)/cr
!       write(*,*) "Time to offload (s)", tt1 - tt0
! # else
!       rhs_val => rhs_vec%val
! # endif

#ifdef USE_GPU
      !$omp target update from(rhs_vec%val)
#endif


#ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_solve_tot_0)
#endif

# ifdef USE_GPU
      !$omp target data use_device_ptr(a_mat%jcn, a_mat%val, a_mat%iptr, a_mat%coo_to_csr_map)
# endif
      call gmres2_driver(a_mat=a_mat,b=rhs_vec%val,x=sol_vec%val,n=sol_vec%n, solver=solver)
# ifdef USE_GPU
      !$omp end target data
# endif

#ifdef USE_ADVANCED_TIMING
      call clck_time_barrier(t_solve_tot_1); call clck_ldiff(t_solve_tot_0, t_solve_tot_1, t_solve_tot)
#endif

! # ifdef USE_GPU 
!       deallocate(rhs_val)
! # endif
#endif

#ifdef USE_ADVANCED_TIMING
      t_solve_it = t_solve_tot / solver%iter_gmres
      write(1011, '(4F12.6)', ADVANCE='NO') t_pc_extract, t_pc_factor, t_solve_tot, t_solve_it
#endif
      if (verbose) write(*,'(A32,I5)') 'Number of iterations: ', solver%iter_gmres

      solver%step_success = (solver%iter_gmres .lt. solver%iter_max)

    endif

  end subroutine solve_sparse_system


end module mod_sparse
