!> New strumpack module to be used with core version
module mod_strumpack
#ifdef USE_STRUMPACK
  use iso_c_binding
  use mod_integer_types
  use mpi_mod
  use mod_direct_solver, only: type_DIRECT_SOLVER

  implicit none

  type, extends(type_DIRECT_SOLVER) :: type_STRUMPACK_SOLVER
    type(c_ptr) :: sscp ! STRUMPACK sparse solver c pointer
    !type(c_ptr) :: distr
    integer(kind=C_INT_ALL), pointer :: distr(:) => null()
  contains
    procedure :: prepare             => strumpack_prepare
    procedure :: analyze             => strumpack_analyze
    procedure :: factorize           => strumpack_factorize
    procedure :: solve               => strumpack_solve
    procedure :: finalize            => strumpack_finalize
    procedure :: release_factors     => strumpack_release_factors
    procedure :: pc_row_distributed  => strumpack_true
    procedure :: takes_matrix_arrays => strumpack_true
  end type type_STRUMPACK_SOLVER

  private
  public :: type_STRUMPACK_SOLVER

  interface
    subroutine spk() bind(C)
      use iso_c_binding
    end subroutine spk

    subroutine spk_init(sscp,iparm,comm) bind(C)
      use iso_c_binding
      implicit none

      type(c_ptr), intent(inout) :: sscp
      type(c_ptr)         :: iparm
      integer, intent(in) :: comm
    end subroutine spk_init

    subroutine spk_set_mat(n,dist,irn,jcn,val,sscp,comm,upd) bind(C)
      use iso_c_binding
      use mod_integer_types
      implicit none

      integer(kind=C_INT_ALL), intent(in) :: n
      integer, intent(in) :: comm
      type(c_ptr) :: irn, jcn, val
      type(c_ptr) :: dist
      !integer(kind=C_INT_ALL), dimension(:), pointer, intent(in) :: dist
      type(c_ptr), intent(inout) :: sscp
      logical :: upd
    end subroutine spk_set_mat

    subroutine spk_reord(sscp,comm) bind(C)
      use iso_c_binding
      implicit none

      type(c_ptr), intent(inout) :: sscp
      integer, intent(in) :: comm
    end subroutine spk_reord

    subroutine spk_fact(sscp,comm) bind(C)
      use iso_c_binding
      implicit none

      type(c_ptr), intent(inout) :: sscp
      integer, intent(in) :: comm
    end subroutine spk_fact

    subroutine spk_solve(n,dist,rhs,sscp,comm) bind(C)
      use iso_c_binding
      use mod_integer_types
      implicit none

      integer(kind=C_INT_ALL), intent(in) :: n
      type(c_ptr), intent(inout) :: sscp, rhs
      type(c_ptr) :: dist
      !integer(kind=C_INT_ALL), dimension(:), pointer, intent(in) :: dist
      integer, intent(in) :: comm
    end subroutine spk_solve

    subroutine spk_solve_multiple(n,nrhs,dist,rhs,sscp,comm) bind(C)
      use iso_c_binding
      use mod_integer_types
      implicit none

      integer(kind=C_INT_ALL), intent(in) :: n, nrhs
      type(c_ptr), intent(inout) :: sscp, rhs
      type(c_ptr) :: dist
      !integer(kind=C_INT_ALL), dimension(:), pointer, intent(in) :: dist
      integer, intent(in) :: comm
    end subroutine spk_solve_multiple


    subroutine spk_delete_factors(sscp) bind(C)
      use iso_c_binding
      implicit none

      type(c_ptr), intent(inout) :: sscp
    end subroutine spk_delete_factors

    subroutine spk_finalize(sscp,comm) bind(C)
      use iso_c_binding
      implicit none

      type(c_ptr), intent(inout) :: sscp
      integer, intent(in) :: comm
    end subroutine spk_finalize

  end interface

  contains

    !> Centralize the matrix where needed (it is distributed again by rows in strumpack_set_mat),
    !! create the STRUMPACK instance on the first call and pass the matrix to it.
    !! STRUMPACK copies the values into its own permuted matrix: the matrix arrays are freed here.
    subroutine strumpack_prepare(self, a_mat, rhs_vec, tag)
      use tr_module
      use mod_clock
      use data_structure, only: type_SP_MATRIX, type_RHS

      implicit none

      class(type_STRUMPACK_SOLVER), intent(inout) :: self
      type(type_SP_MATRIX),         intent(inout) :: a_mat
      type(type_RHS),               intent(inout) :: rhs_vec
      integer,                      intent(in)    :: tag

      type(type_SP_MATRIX)        :: ac_mat
      type(clcktype)              :: t0, t1
      real*8                      :: tsecond
      integer                     :: my_id, n_mpi, comm, ierr
      logical                     :: centralize

      external matrix_split_reduce

      comm = a_mat%comm

      call MPI_COMM_RANK(comm, my_id, ierr)
      call MPI_COMM_SIZE(comm, n_mpi, ierr)

      ! in projection the matrix is already centralized
      centralize = (n_mpi.gt.1).and.(.not.a_mat%row_distributed).and. .not. self%projection

      if (centralize) then

        call clck_time(t0)

        call matrix_split_reduce(a_mat,ac_mat)

        call clck_time(t1); call clck_ldiff(t0,t1,tsecond)
        if ((tag.ge.0).and.(my_id.eq.0))  write(*,FMT_TIMING) tag, '## Elapsed time mpi_gather :', tsecond

      else
        call a_mat%move_to(ac_mat, with_data=.true.)
      endif

      if (.not. self%initialized) then
        call strumpack_init(self, comm)
        self%initialized = .true.
      endif

      call strumpack_set_mat(self, ac_mat)

      ! strumpack copies matrix values into permuted sparse matrix, thus the original matrix can be deallocated
      if (associated(ac_mat%irn)) call tr_deallocatep(ac_mat%irn,"irn",CAT_DMATRIX)
      if (associated(ac_mat%jcn)) call tr_deallocatep(ac_mat%jcn,"jcn",CAT_DMATRIX)
      if (associated(ac_mat%val)) call tr_deallocatep(ac_mat%val,"val",CAT_DMATRIX)
      if (associated(a_mat%irn)) call tr_deallocatep(a_mat%irn,"irn",CAT_DMATRIX)
      if (associated(a_mat%jcn)) call tr_deallocatep(a_mat%jcn,"jcn",CAT_DMATRIX)
      if (associated(a_mat%val)) call tr_deallocatep(a_mat%val,"val",CAT_DMATRIX)

    end subroutine strumpack_prepare

    !> Free the factors of the previous factorization (before the next matrix is built)
    subroutine strumpack_release_factors(self)
      implicit none

      class(type_STRUMPACK_SOLVER), intent(inout) :: self

      if (self%analyzed) call spk_delete_factors(self%sscp)

    end subroutine strumpack_release_factors

    !> STRUMPACK takes the preconditioner matrix distributed by rows, and frees the matrix arrays
    logical function strumpack_true(self)
      class(type_STRUMPACK_SOLVER), intent(in) :: self
      strumpack_true = .true.
    end function strumpack_true

    subroutine strumpack_init(self,comm)
      use phys_module, only: strumpack_matching
      implicit none

      integer comm, ierr, n_mpi
      class(type_STRUMPACK_SOLVER) self
      type(c_ptr) iparm_c
      integer(kind=C_INT), target :: iparm(5)=0
      
      self%comm = comm
      
      ! set STRUMPACK solver method to direct (1), gmres (2) or refine (3)
      iparm(1) = 1
      ! set STRUMPACK matching strategy
      if (strumpack_matching) then
        iparm(3) = 1
        ! set reordering to Metis (1)
        iparm(2) = 1
      else
        iparm(3) = 0
        ! set reordering to ParMetis (2) or PTScotch (3)
        iparm(2) = 2
      endif

      call spk_init(self%sscp, c_loc(iparm), self%comm)
      
      call MPI_COMM_SIZE(self%comm, n_mpi, ierr)
      allocate(self%distr(n_mpi+1))
      
      call MPI_Barrier(self%comm,ierr)

      return
    end subroutine strumpack_init  
    
    
    subroutine strumpack_set_mat(self,a_mat)
      use, intrinsic :: iso_c_binding
      use sorting_module, only : remove_duplicates, convert2csr, convert_sorting
      use mod_integer_types
      use data_structure, only: type_SP_MATRIX

      implicit none

      type int_buff
        integer(kind=C_INT_ALL), allocatable :: buff(:)
      end type 
    
      type double_buff
        real(kind=C_DOUBLE), allocatable :: buff(:)
      end type 

      
      class(type_STRUMPACK_SOLVER)      :: self
      type(type_SP_MATRIX)              :: a_mat

      integer ierr
      integer(kind=C_INT_ALL), dimension(:), pointer :: irn_d, jcn_d
      real(kind=C_DOUBLE),  dimension(:), pointer :: val_d

      type(int_buff),     dimension(:), allocatable :: buff_irn_d, buff_jcn_d
      type(double_buff),  dimension(:), allocatable :: buff_val_d


      integer(kind=C_INT_ALL), allocatable, target :: distr(:)
      
      integer :: rank, n_mpi
      integer(kind=C_INT_ALL) :: nnz_d, tmp_nnz_d, n_d, i, j, imin, imax, ranks_i, request


      integer(kind=int_all), dimension(:), pointer :: myelm
      logical :: upd, dflag, eql
      type(c_ptr) :: irn_c, jcn_c, val_c, dist_c

      upd = self%analyzed
      dflag = a_mat%row_distributed
      eql = self%equilibrium

      call MPI_COMM_RANK(self%comm, rank, ierr)
      call MPI_COMM_SIZE(self%comm, n_mpi, ierr)
      if (eql .or. self%projection) then
        if (rank.eq.0) call remove_duplicates(a_mat%ng,a_mat%nnz,a_mat%irn,a_mat%jcn,a_mat%val)
        call MPI_Bcast(a_mat%ng,       1, MPI_INTEGER, 0, self%comm, ierr)
        call MPI_Bcast(a_mat%nnz,      1, MPI_INTEGER, 0, self%comm, ierr)
        call MPI_Bcast(a_mat%indexing, 1, MPI_INTEGER, 0, self%comm, ierr)
        call MPI_Bcast(a_mat%block_size, 1, MPI_INTEGER, 0, self%comm, ierr)
        call MPI_Bcast(a_mat%row_distributed, 1, MPI_INTEGER, 0, self%comm, ierr)
      endif
      
      allocate(distr(n_mpi+1))

      if ((.not. dflag).and.(n_mpi.gt.1)) then
        ! distribute rows between n_mpi
        call distribute_rows(a_mat,n_mpi,distr)
        if (rank.eq.0) write(*,*) "Matrix is not row-distributed. Distributing now."

        allocate(buff_irn_d(n_mpi), buff_jcn_d(n_mpi), buff_val_d(n_mpi))

        n_d = distr(rank+2) - distr(rank+1) ! number of local rows

        allocate(myelm(a_mat%nnz))
        if (rank.eq.0) then
          do ranks_i=0, n_mpi-1
            myelm = 0
            j = 1
            do i=1, a_mat%nnz
              if ((a_mat%irn(i) >= distr(ranks_i+1)).and.(a_mat%irn(i) <= (distr(ranks_i+2)-1))) then
                myelm(j) = i
                j = j + 1
              endif
            enddo
            tmp_nnz_d = j - 1
            if (ranks_i.ne.0) then  
              allocate(buff_irn_d(ranks_i+1)%buff(tmp_nnz_d), buff_jcn_d(ranks_i+1)%buff(tmp_nnz_d), buff_val_d(ranks_i+1)%buff(tmp_nnz_d))
              do i = 1, tmp_nnz_d
                buff_irn_d(ranks_i+1)%buff(i) = a_mat%irn(myelm(i)) - distr(ranks_i+1) + a_mat%indexing    ! irn starts from index
                buff_jcn_d(ranks_i+1)%buff(i) = a_mat%jcn(myelm(i))                                        ! jcn remains the same
                buff_val_d(ranks_i+1)%buff(i) = a_mat%val(myelm(i))
              enddo

              call MPI_Send(tmp_nnz_d, 1, MPI_INTEGER, ranks_i, 0, self%comm, ierr)

              call MPI_Send(buff_irn_d(ranks_i+1)%buff, tmp_nnz_d, MPI_INTEGER,          ranks_i, 1, self%comm, ierr)
              call MPI_Send(buff_jcn_d(ranks_i+1)%buff, tmp_nnz_d, MPI_INTEGER,          ranks_i, 2, self%comm, ierr)
              call MPI_Send(buff_val_d(ranks_i+1)%buff, tmp_nnz_d, MPI_DOUBLE_PRECISION, ranks_i, 3, self%comm, ierr)
            else 
              nnz_d = tmp_nnz_d

              allocate(irn_d(nnz_d), jcn_d(nnz_d), val_d(nnz_d))
  
              do i = 1, nnz_d
                irn_d(i) = a_mat%irn(myelm(i)) - distr(ranks_i+1) + a_mat%indexing    ! irn starts from index
                jcn_d(i) = a_mat%jcn(myelm(i))                                        ! jcn remains the same
                val_d(i) = a_mat%val(myelm(i))
              enddo
    
            endif
          enddo
        else 
          call MPI_Recv(nnz_d, 1, MPI_INTEGER, 0, 0, self%comm, MPI_STATUS_IGNORE, ierr)
          allocate(irn_d(nnz_d), jcn_d(nnz_d), val_d(nnz_d))

          call MPI_Recv(irn_d, nnz_d, MPI_INTEGER,          0, 1, self%comm, MPI_STATUS_IGNORE, ierr)
          call MPI_Recv(jcn_d, nnz_d, MPI_INTEGER,          0, 2, self%comm, MPI_STATUS_IGNORE, ierr)
          call MPI_Recv(val_d, nnz_d, MPI_DOUBLE_PRECISION, 0, 3, self%comm, MPI_STATUS_IGNORE, ierr)

        end if

        if (rank .eq. 0) deallocate(a_mat%irn, a_mat%jcn, a_mat%val)

        a_mat%irn => irn_d
        a_mat%jcn => jcn_d
        a_mat%val => val_d
        a_mat%nnz =  nnz_d
        a_mat%ng  =  n_d
        a_mat%row_distributed = .true.

        deallocate(myelm)

      elseif (dflag.and.(n_mpi.gt.1)) then
        ! get row distribution from irn in case of pre-distributed matrix
        if (allocated(distr)) deallocate(distr)
        allocate(distr(n_mpi+1))
        
        distr(1:n_mpi+1) = 0
        imin = minval(a_mat%irn(1:a_mat%nnz))
        imax = maxval(a_mat%irn(1:a_mat%nnz))
                
        distr(rank+1) = imin

        if (rank.eq.(n_mpi-1)) distr(rank+2) = imax + 1
        call MPI_Allreduce(MPI_IN_PLACE,distr,n_mpi+1,MPI_INTEGER_ALL,MPI_SUM,self%comm,ierr)

        ! check for consistency
        ierr = 0
        if ((distr(1).ne.1)) ierr = 1
        do i = 2, n_mpi+1
          if (.not.(distr(i)>distr(i-1))) ierr = 1
        enddo

        if (ierr.ne.0) then
          write(*,*) "Error in harmonic matrix distribution"
          call exit(2)
        endif

        n_d = distr(rank+2) - distr(rank+1)
        nnz_d = a_mat%nnz
        a_mat%irn(1:nnz_d) = a_mat%irn(1:nnz_d) - imin + a_mat%indexing ! irn starts with indx
        
      elseif (n_mpi.eq.1) then
        call distribute_rows(a_mat,1,distr)
        n_d = a_mat%ng
        nnz_d = a_mat%nnz
        write(*,*) "n_d, nnz_d", n_d, nnz_d

      endif
      
      if (eql) then
        call remove_duplicates(a_mat%ng,a_mat%nnz,a_mat%irn,a_mat%jcn,a_mat%val)
        n_d = a_mat%ng
        nnz_d = a_mat%nnz
      endif
      
      if (a_mat%indexing.eq.1) then
        a_mat%irn(1:nnz_d) = a_mat%irn(1:nnz_d) - a_mat%indexing;
        a_mat%jcn(1:nnz_d) = a_mat%jcn(1:nnz_d) - a_mat%indexing;
        distr(1:n_mpi+1) = distr(1:n_mpi+1) - a_mat%indexing
        a_mat%indexing = 0
      endif
      
#if (!defined(USEMKL))
      call convert_sorting(nnz=nnz_d, irn=a_mat%irn, jcn=a_mat%jcn, val=a_mat%val, block_size=a_mat%block_size)
#endif

      irn_c = c_loc(a_mat%irn); jcn_c = c_loc(a_mat%jcn); val_c = c_loc(a_mat%val); dist_c = c_loc(distr)
      
#if (defined(USEMKL))
      call convert2csr(a_mat%indexing, n_d, a_mat%ng, nnz_d, irn_c, jcn_c, val_c)
#endif

      !self%distr = c_loc(distr)
      
      self%distr(1:n_mpi+1) = distr(1:n_mpi+1)
      deallocate(distr)
      dist_c = c_loc(self%distr)
      
      call spk_set_mat(n_d, dist_c, irn_c, jcn_c, val_c, self%sscp, self%comm,upd)

      call MPI_Barrier(self%comm,ierr)


      return
    end subroutine strumpack_set_mat
    
    subroutine strumpack_analyze(self, a_mat)
      use data_structure, only: type_SP_MATRIX

      implicit none

      class(type_STRUMPACK_SOLVER), intent(inout) :: self
      type(type_SP_MATRIX),         intent(inout) :: a_mat   !< (not used: the matrix was set in strumpack_prepare)
      integer ierr

      call spk_reord(self%sscp,self%comm)

      call MPI_Barrier(self%comm,ierr)
      self%analyzed = .true.

      return
    end subroutine strumpack_analyze 
   
    subroutine strumpack_factorize(self, a_mat)
      use data_structure, only: type_SP_MATRIX

      implicit none

      class(type_STRUMPACK_SOLVER), intent(inout) :: self
      type(type_SP_MATRIX),         intent(inout) :: a_mat   !< (not used: the matrix was set in strumpack_prepare)
      integer ierr

      call spk_fact(self%sscp,self%comm)
      call MPI_Barrier(self%comm,ierr)

      return
    end subroutine strumpack_factorize
   
    subroutine strumpack_solve(self, rhs_vec)
      use data_structure, only: type_SP_MATRIX, type_RHS
      use, intrinsic :: iso_c_binding

      implicit none
      
      class(type_STRUMPACK_SOLVER), intent(inout) :: self
      type(type_RHS),               intent(inout) :: rhs_vec
      type(c_ptr)                   :: rhs_c
      type(c_ptr)                   :: dist_c
      integer :: ierr
      integer(kind=C_INT_ALL), allocatable, target :: dist(:)
      integer :: i, n_mpi, rank
      
      call MPI_COMM_SIZE(self%comm, n_mpi, ierr)
      call MPI_COMM_RANK(self%comm, rank, ierr)

      if (self%projection) then
        if (rank.ne.0) then
          if (associated(rhs_vec%val)) deallocate(rhs_vec%val)
          allocate (rhs_vec%val(rhs_vec%n*rhs_vec%nrhs))
        endif
        call MPI_Bcast(rhs_vec%val, rhs_vec%n*rhs_vec%nrhs, MPI_DOUBLE_PRECISION, 0, self%comm, ierr)
      endif

      rhs_c = c_loc(rhs_vec%val);
      dist_c = c_loc(self%distr)

      if (self%projection) then
        call spk_solve_multiple(rhs_vec%n, rhs_vec%nrhs, dist_c, rhs_c, self%sscp, self%comm)
      else
        call spk_solve         (rhs_vec%n, dist_c, rhs_c, self%sscp, self%comm)
      endif

      call MPI_Barrier(self%comm,ierr)

      return
    end subroutine strumpack_solve

!> Finalize strumpack solver instance
    subroutine strumpack_finalize(self)
      implicit none

      class(type_STRUMPACK_SOLVER), intent(inout) :: self

      if (.not. self%initialized) return

      if (associated(self%distr)) then
        deallocate(self%distr); self%distr => null()
      endif

      call spk_finalize(self%sscp, self%comm)

      self%initialized = .false.
      self%analyzed    = .false.
      self%equilibrium = .false.
      self%comm        = 0

      return
    end subroutine strumpack_finalize
   
!> Distribute rows between members of MPI group   
    subroutine distribute_rows(a_mat,n_mpi,distr)
      
      use, intrinsic :: iso_c_binding
      use data_structure, only: type_SP_MATRIX
      use mod_integer_types
      implicit none

      type(type_SP_MATRIX)                 :: a_mat
      integer, intent(in)                  :: n_mpi
      
      integer(kind=C_INT_ALL), allocatable :: nr(:)
      integer(kind=C_INT_ALL), allocatable :: distr(:)
      integer :: ierr, i
    
      
      allocate(nr(n_mpi))

      nr = a_mat%block_size*((a_mat%ng/a_mat%block_size)/n_mpi)
      nr(n_mpi) = nr(n_mpi) + (a_mat%ng - sum(nr))

      distr(1) = 1
      do i=1, n_mpi
        distr(i+1)= distr(i) + nr(i)
      enddo

      deallocate(nr)

      return
    end subroutine distribute_rows

#endif
end module mod_strumpack

