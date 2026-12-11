module construct_matrix_mod

#include "mod_parameters.h"
use mod_parameters, only: n_var, n_eq_var, var_index

implicit none

logical  :: difference_found, rhs_problem(n_var), elm_problem(n_var,n_var)

#ifdef USE_GPU
! --- Sheath boundary terms on the GPU path (open_boundary_terms_gpu), kept between calls:
!  - the host work matrix and right-hand side add_open_boundary_terms adds to; zero outside the call, only
!    the touched entries are reset after use
!  - the packed blocks of the boundary elements of a batch (host and device): bnd_index(:, e) holds for the
!    boundary element e the position in the batch, the block size m, the offset of its values in bnd_values
!    (m x m block, then the m right-hand side entries) and the m element dofs of the block
real*8,  allocatable, private :: bnd_work_elm(:,:), bnd_work_rhs(:)
integer, allocatable, private :: bnd_index(:,:)
real*8,  allocatable, private :: bnd_values(:)
integer, parameter,   private :: bnd_ife = 1, bnd_size = 2, bnd_offset = 3, bnd_dof0 = 3   !< dof r at bnd_dof0 + r
integer, parameter,   private :: bnd_values_max = 2**25   !< values packed before a transfer (256 MB)
#endif

contains

#ifndef USE_GPU
  !> subroutine that will construct elementary matrices
  subroutine elementary_matrix_build(element, nodes, xpoint2, xcase2, R_axis,         &
       &                             Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint,   &
       &                             omp_tid, ife, ielm, n_local_elms, node_list, i_tor_min, i_tor_max, &
                                     aux_nodes, harmonic_matrix)

    ! --- Modules
#include "mod_parameters.h"
    use mod_parameters,           only : unified_element_matrix
    use phys_module,              only : bc_natural_open, keep_n0_const
    USE data_structure,           only : type_element, type_node, type_node_list, thread_struct
    use mod_elt_matrix_fft,   only : element_matrix_fft
    use mpi_mod
	
    ! --- Routine parameters
    type (type_element),              intent(inout)  :: element
    type (type_node),                 intent(inout)  :: nodes(n_vertex_max)
    logical,                          intent(in)     :: xpoint2
    integer,                          intent(in)     :: xcase2
    real*8,                           intent(in)     :: R_axis
    real*8,                           intent(in)     :: Z_axis
    real*8,                           intent(in)     :: psi_axis
    real*8,                           intent(in)     :: psi_bnd
    real*8,                           intent(in)     :: R_xpoint(2)
    real*8,                           intent(in)     :: Z_xpoint(2)
    integer,                          intent(in)     :: omp_tid
    integer,                          intent(in)     :: ife
    integer,                          intent(in)     :: ielm
    integer,                          intent(in)     :: n_local_elms
    integer,                          intent(in)     :: i_tor_min   
    integer,                          intent(in)     :: i_tor_max   
    TYPE (type_node_list),            intent(in)     :: node_list
    type (type_node), optional,       intent(inout)  :: aux_nodes(n_vertex_max)
    logical,                          intent(in)    :: harmonic_matrix

    ! -- internal parameters
    integer :: i
    integer :: i_max   ! for keep_n0_const max index which should be updated
    integer :: n_tor_local

    ! --- Call element_matrix
    !if ( ( (i_tor_min .eq. 1) .and. (i_tor_max .eq. n_tor) .and. (n_tor .ge. n_tor_fft_thresh) )   &
    !.or. (unified_element_matrix) ) then
    ! (use the FFT element matrix construction or the unified one in case it has been combined
    ! for the respective model)
    call element_matrix_fft(null(), 1, 1, 1, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd,   &
      R_xpoint, Z_xpoint, thread_struct(omp_tid)%ELM, thread_struct(omp_tid)%RHS,                &
      thread_struct(omp_tid)%ELM_p, thread_struct(omp_tid)%ELM_n, thread_struct(omp_tid)%ELM_k,  &
      thread_struct(omp_tid)%ELM_kn, thread_struct(omp_tid)%RHS_p, thread_struct(omp_tid)%RHS_k, &
      thread_struct(omp_tid)%eq_g, thread_struct(omp_tid)%eq_s, thread_struct(omp_tid)%eq_t,     &
      thread_struct(omp_tid)%eq_p, thread_struct(omp_tid)%eq_ss, thread_struct(omp_tid)%eq_st,   &
      thread_struct(omp_tid)%eq_tt, thread_struct(omp_tid)%delta_g,                              &
      thread_struct(omp_tid)%delta_s, thread_struct(omp_tid)%delta_t, i_tor_min, i_tor_max,      &
      harmonic_matrix, thread_struct(omp_tid)%ELM_pnn, ielm)
    !else
    ! (use the element matrix by toroidal integration in case of very few harmonics or in case
    ! of direct construction of the harmonic matrices used in preconditioning)
    !call element_matrix(element,nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd,       &
    !  R_xpoint, Z_xpoint, thread_struct(omp_tid)%ELM, thread_struct(omp_tid)%RHS, omp_tid,       &
    !  i_tor_min, i_tor_max, aux_nodes)
    !endif

    ! --- Apply sheath boundary conditions at the targets
    if (bc_natural_open) then
      call add_open_boundary_terms(element, ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
                                   R_xpoint, Z_xpoint, thread_struct(omp_tid)%ELM, thread_struct(omp_tid)%RHS,     &
                                   i_tor_min, i_tor_max)
    endif


    n_tor_local = i_tor_max - i_tor_min + 1
    ! --- If keep_n0_const then the n0 component should be frozen = diagonal entries high
    if ( keep_n0_const ) then
    i_max =  n_degrees*n_vertex_max*n_var*n_tor_local
# ifdef JECCD
    ! n0 component of eccd current should not be frozen when keep_n0_const=.t. (last variable)
    i_max = n_degrees*n_vertex_max*(n_var-1)*n_tor_local
# endif
    do i = 1, i_max, n_tor_local
      thread_struct(omp_tid)%ELM(i,i,1) = 1.d15
    enddo
    endif

  end subroutine elementary_matrix_build
#endif


  !> Add the natural (sheath) boundary terms of one element to its element matrix and right-hand side.
  !! Called for every element by the host path (elementary_matrix_build) and, on the GPU path, on the host
  !! for the elements of a batch (see open_boundary_terms_gpu). boundary_matrix_open only adds, and only to
  !! the rows and columns of the basis functions along a boundary side: direction(1:n_degrees_1d) at its two
  !! vertices. These (degree, vertex) pairs are flagged in touched if present.
  subroutine add_open_boundary_terms(element, ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
                                     R_xpoint, Z_xpoint, ELM, RHS, i_tor_min, i_tor_max, touched)
#include "mod_parameters.h"
    use mod_parameters,           only : n_var
    use phys_module,              only : grid_to_wall, n_wall_blocks
    use data_structure,           only : type_element, type_node, type_node_list, make_deep_copy_node
    use mod_boundary_matrix_open, only : boundary_matrix_open

    type (type_element),   intent(inout) :: element
    integer,               intent(in)    :: ielm
    type (type_node_list), intent(in)    :: node_list
    logical,               intent(in)    :: xpoint2
    integer,               intent(in)    :: xcase2
    real*8,                intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
    real*8,                intent(inout) :: ELM(n_vertex_max*n_var*n_degrees*n_tor, n_vertex_max*n_var*n_degrees*n_tor)
    real*8,                intent(inout) :: RHS(n_vertex_max*n_var*n_degrees*n_tor)
    integer,               intent(in)    :: i_tor_min, i_tor_max
    logical, optional,     intent(inout) :: touched(n_degrees, n_vertex_max)   !< (degree, vertex) pairs with terms

    type (type_node) :: nodes(n_vertex_max)   !< the element nodes, starting at the first node of the side
    integer          :: iv, iv2, iv3, iv4, inode1, inode2, inode3, inode4
    integer          :: vertex(2), direction(n_degrees_1d), bnd1, bnd2, side1, side2

      ! --- Loop over the 4 sides
      do iv = 1, n_vertex_max

        iv2  = mod(iv, n_vertex_max) + 1
        iv3 = mod(iv2, n_vertex_max) + 1
        iv4 = mod(iv3, n_vertex_max) + 1

        inode1 = element%vertex(iv)
        inode2 = element%vertex(iv2)
        inode3 = element%vertex(iv3)
        inode4 = element%vertex(iv4)

        bnd1 = node_list%node(inode1)%boundary
        bnd2 = node_list%node(inode2)%boundary

        ! --- carry on only if on boundary
        if ( (bnd1 .eq. 0) .or. (bnd2 .eq. 0)) cycle

        call make_deep_copy_node(node_list%node(inode1), nodes(1))
        call make_deep_copy_node(node_list%node(inode2), nodes(2))
        call make_deep_copy_node(node_list%node(inode3), nodes(3))
        call make_deep_copy_node(node_list%node(inode4), nodes(4))

        vertex    = (/ iv, iv2 /)

        if ( (grid_to_wall) .and. (n_wall_blocks .gt. 0) ) then
          side1 = 0                  ; side2 = 0
          if (bnd1 .eq. 1) side1 = 2 ; if (bnd2 .eq. 1) side2 = 2
          if (bnd1 .eq.11) side1 = 2 ; if (bnd2 .eq.11) side2 = 2
          if (bnd1 .eq. 5) side1 = 3 ; if (bnd2 .eq. 5) side2 = 3
          if (bnd1 .eq.15) side1 = 3 ; if (bnd2 .eq.15) side2 = 3
          if (bnd1 .eq. 2) side1 = 3 ; if (bnd2 .eq. 2) side2 = 3
          if (bnd1 .eq.12) side1 = 2 ; if (bnd2 .eq.12) side2 = 2
          if (bnd1 .eq. 4) side1 = 2 ; if (bnd2 .eq. 4) side2 = 2
          direction(1) = 1
          if     ( (side1 .eq. 2) .or. (side2 .eq. 2) ) then
            direction(2) = 2
#if (n_order >= 5)
            direction(3) = 5
#endif
          elseif ( (side1 .eq. 3) .or. (side2 .eq. 3) ) then
            direction(2) = 3
#if (n_order >= 5)
            direction(3) = 6
#endif
          endif
          ! --- This should never happen, but just in case...
          if (     ((side1 .eq. 2) .and. (side2 .eq. 3)) &
              .or. ((side1 .eq. 3) .and. (side2 .eq. 2)) ) then
            write(*,'(A,4i8)') 'WARNING: boundary_matrix_open, boundary element incoherent ',&
                               inode1,node_list%node(inode1)%boundary,inode2,node_list%node(inode2)%boundary  
            cycle
          endif
        else
          ! --- The target has boundary 1 or 3
          direction(1) = 1
          if ((bnd1 .eq. 9) .and. (bnd2 .eq. 9)) then ! for removed triangle, we get 9 - 9 boundary, where it could be either s=const or t=const
            ! so we use the fact that the nodes are consistently defining which sides are the s and t sides (identical to that in grids/mod_boundary.f90)
            if ( mod(iv,2) == 1 ) then
              direction(2) = 2
            else
              direction(2) = 3
            end if
              
          elseif ( (  ((bnd1 .eq. 1) .or. (bnd1 .eq. 3)) .and. ((bnd2 .eq. 1) .or. (bnd2 .eq. 3))  ) &
              .or. (  ((bnd1 .eq. 1) .or. (bnd1 .eq. 9)) .and. ((bnd2 .eq. 1) .or. (bnd2 .eq. 9))  ) &
              .or. (  ((bnd1 .eq. 4) .or. (bnd1 .eq. 9)) .and. ((bnd2 .eq. 4) .or. (bnd2 .eq. 9))  ) &
              .or. (  ((bnd1 .eq. 1) .or. (bnd1 .eq. 4)) .and. ((bnd2 .eq. 4) .or. (bnd2 .eq. 1))  ) ) then
            
            direction(2) = 2
#if (n_order >= 5)
            direction(3) = 5
#endif
          elseif (  ((bnd1 .eq. 5) .or. (bnd1 .eq. 9)) .and. ((bnd2 .eq. 5) .or. (bnd2 .eq. 9)) ) then
            
            direction(2) = 3
#if (n_order >= 5)
            direction(3) = 6
#endif 
          elseif (  ((bnd1 .eq. 2) .or. (bnd1 .eq. 3)) .and. ((bnd2 .eq. 2) .or. (bnd2 .eq. 3)) ) then
            
            direction(2) = 3
#if (n_order >= 5) 
            direction(3) = 6
#endif
          else
            write(*,'(A,4i8)') 'WARNING: boundary_matrix_open, boundary element not included ',&
                               inode1,node_list%node(inode1)%boundary,inode2,node_list%node(inode2)%boundary  
            cycle
          endif
        endif

        ! sanity check of the above code: the side between node 1 and 2 (iv=1), and nodes 3 and 4 (iv=3) should have direction(2)=2 (i.e. t=const.), while 
        ! the other two sides between nodes 2 and 3 (iv=2), and 4 and 1 (iv=4) should have direction(2)=3 (i.e. s=cont.)
        if (((direction(2)==2) .and. ( mod(iv,2) /= 1 )) .or. ((direction(2)==3) .and. (mod(iv,2) /= 0))) then
          !$omp critical
          write(*,"(A,3I6)") "ERROR: There seems to be an inconsistency in direction(2) in matrix/construct_matrix_mod.f90, (direction(2) / iv / node)=", direction(2),iv,inode1
          !$omp end critical
        end if

        if (present(touched)) then
          touched(direction, iv)  = .true.
          touched(direction, iv2) = .true.
        end if

        ! --- Build matrix elements for boundary
#if JOREK_MODEL == 183
        call boundary_matrix_open(vertex, direction, element, nodes, & 
                                  xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                                  ELM, RHS, i_tor_min, i_tor_max, ielm)
#else
        call boundary_matrix_open(vertex, direction, element, nodes, &
                                  xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                                  ELM, RHS, i_tor_min, i_tor_max)
#endif

      enddo

  end subroutine add_open_boundary_terms



!> Construct the main matrix from the contributions of the Bezier elements.
!!
!! The element contributions are determined by element_matrix(_fft). Additional
!! contributions from boundary conditions and the free boundary extension are
!! added by external routine calls.
subroutine construct_matrix(mhd_sim, local_elms, n_local_elms, local_elms_grouped, group_start_idx, group_size, n_batch, n_batch_elms_max, a_mat, rhs_vec, harmonic_matrix)
  
  use tr_module 
#include "mod_parameters.h"
  use mod_parameters
  use data_structure
  use phys_module
  use pellet_module
  use nodes_elements
  use vacuum, only: sr
  use vacuum_response, only: vacuum_boundary_integral
  use mod_ch_nod_rhs_elm
  use mod_boundary_matrix_open
  use mod_elt_matrix
  use mod_elt_matrix_fft
  use mpi_mod
  use mod_boundary_conditions, only : boundary_conditions
  use mod_fix_axis_nodes, only : fix_nodes_on_axis
  use mod_locate_irn_jcn
  use mod_integer_types
  use mod_axis_treatment
  use mod_simulation_data, only: type_MHD_SIM
  use global_distributed_matrix, only: global_matrix_structure_vacuum
#if JOREK_MODEL == 183
  use mod_boundary_ndotB, only: init_boundary_ndotB, finalize_boundary_ndotB, check_sbc_settings
#endif
  use omp_lib
  implicit none
  
#include "r3_info.h"

  ! --- Routine parameters
  logical,              intent(in)    :: harmonic_matrix
  type(type_SP_MATRIX), intent(inout) :: a_mat
  type(type_RHS),       intent(inout) :: rhs_vec
  type(type_MHD_SIM),   intent(in)    :: mhd_sim
  integer, dimension(:), pointer      :: local_elms
  integer                             :: n_local_elms 
  integer, dimension(:), pointer                :: local_elms_grouped
  integer, dimension(:), pointer                :: group_start_idx !< Starting index of each group
  integer, dimension(:), pointer                :: group_size !< Detailed batch size per group n_batch_elms_max=max(group_size)
  integer                             :: n_batch !< Number of batches the elements are subdivided in 
  integer                             :: n_batch_elms_max !< Maximum number of elements per batch 
  
  integer  :: my_id
  integer  :: xcase2
  real*8   :: R_axis
  real*8   :: Z_axis
  real*8   :: psi_axis
  real*8   :: psi_bnd
  real*8   :: R_xpoint(2)
  real*8   :: Z_xpoint(2)
  real*8   :: psi_xpoint(2)
  logical  :: xpoint2  
    
  !--- Internal variables
  type (type_element)               :: element
  ! Make it allocatable to fix nvfortran bug when entering in the parallel region
  type (type_node)                  :: nodes(n_vertex_max), aux_nodes(n_vertex_max)
  type (type_element)               :: element_father
  type (type_node)                  :: nodes_father(n_vertex_max)
#ifdef USE_GPU
  real*8,              pointer      :: rhs_local(:)
#else
  real*8,              allocatable  :: rhs_local(:)
#endif 
  integer                           :: i, ib, ife, iv, iv2, inode, inode1, inode2, knode, j, k, l, index_ij, index_kl
  integer                           :: index_node1, index_node2, index_min_loc, index_max_loc
  integer(kind=int_all)             :: ijA_position
  integer(kind=int_all)             :: index_large_i, i_nz
  integer                           :: my_ind_min, my_ind_max
  integer                           :: i_order, k_order, ielm
  integer                           :: vertex(2), direction(2)
  integer                           :: omp_nthreads, omp_tid, n_tor_local
  integer                           :: node_out(n_vertex_max)
#ifdef USE_GPU
  integer                           :: node_out_batch(n_vertex_max,n_batch_elms_max)
  logical                           :: resize_matrix   !< the matrix structure has another number of entries
#else
  logical                           :: keep_arrays     !< the matrix arrays of the previous call are reused
#endif
  integer                           :: i_father, inode_father, ios
  integer                           :: ilarge_vp, in, ivertex, iorder, ivar, itor, jvertex, jorder, jvar, jtor
  integer                           :: random_element, n_var_reduced, v1, v2, im, index_ij_model400_e, index_kl_model400_e
  real*8                            :: tmp_rhs, tmp_elm, tmp_elm_v2_8
  CHARACTER(LEN=128)                :: fname
  integer                           :: i_v(n_var)
  integer, allocatable              :: i_harm(:)
  integer                           :: comm, ierr, counts

  !--- Added internal variables
  double precision                  :: start_time, end_time
  real*8                            :: r8


  real*8, pointer :: xx
  type(c_ptr) :: addr

  ! --- Timing call
  call r3_info_begin (r3_info_index_0, 'construct_matrix')
  
  comm = a_mat%comm
  
  my_id           = mhd_sim%my_id

  ! --- The element kernels read node values/deltas from the SoA copy (node_list_soa);
  ! --- refresh it from the current node list (updated by update_values after each solve).
  if (allocated(node_list_soa%values)) then
    call update_SoA_values_and_deltas(node_list_soa, mhd_sim%node_list)
#ifdef USE_GPU
    !$omp target update to(node_list_soa%values, node_list_soa%deltas)
#endif
  endif
  xpoint2         = mhd_sim%es%xpoint
  xcase2          = mhd_sim%es%xcase
  R_axis          = mhd_sim%es%R_axis
  Z_axis          = mhd_sim%es%Z_axis
  psi_axis        = mhd_sim%es%psi_axis
  psi_bnd         = mhd_sim%es%psi_bnd
  R_xpoint(1:2)   = mhd_sim%es%R_xpoint(1:2)
  Z_xpoint(1:2)   = mhd_sim%es%Z_xpoint(1:2)
  psi_xpoint(1:2) = mhd_sim%es%psi_xpoint(1:2)

  ! --- Printout
  if (my_id .eq. 0) then
    if(.NOT.harmonic_matrix) then
      write(*,*) '****************************************'
      write(*,*) '*       construct global matrix        *'
      write(*,*) '****************************************'
    else
      write(*,*) '****************************************'
      write(*,*) '*        construct PC matrix           *'
      write(*,*) '****************************************'
    endif
  endif

  if (mhd_sim%node_list%n_values < n_eq_var) then
    if (my_id .eq. 0) then
      write(*,*) 'ERROR: Insufficient node values for equilibrium interpolation.'
      write(*,*) ' stored node values = ', mhd_sim%node_list%n_values
      write(*,*) ' required equilibrium values = ', n_eq_var
    endif
    stop
  endif

  if (any(var_index < 1) .or. any(var_index > mhd_sim%node_list%n_values)) then
    if (my_id .eq. 0) then
      write(*,*) 'ERROR: Invalid equation-variable to node-storage mapping.'
      write(*,*) ' stored node values = ', mhd_sim%node_list%n_values
      write(*,*) ' equation variable storage indices = ', var_index
    endif
    stop
  endif

  ! --- Initialise the buffers needed by OpenMP threads or by the GPU teams. The values of n_tor,
  ! --- n_plane, n_var and n_eq_var have to remain the same until the end of the program.
#ifdef USE_GPU
  ! --- (device buffers, kept between calls; reallocated if the batch size changes)
  if (gpu_struct%allocated .and. gpu_struct%n_batch_elms /= n_batch_elms_max) call del_gpu_buffer()
  if (.not. gpu_struct%allocated) call new_gpu_buffer(n_batch_elms_max)
#else
  call new_thread_buffers()
#endif

  my_ind_min = a_mat%index_min(my_id+1)
  my_ind_max = a_mat%index_max(my_id+1)

  ! --- Memory tracking
  call tr_print_memsize("DebConstM")

  if (.not. harmonic_matrix) then
    
    ! --- Local min-max indices for the nodes of our local elements (local in the MPI sense)
    do i = 1, n_local_elms
      ielm = local_elms(i)

      do iv = 1, n_vertex_max
        if (ielm > n_elements_max) then
          write(*,*) "WARNING: ielm, n_elements_max = ", ielm, n_elements_max
        end if

        inode = element_list%element(ielm)%vertex(iv)

        if (i == 1 .and. iv == 1) then
          index_min_loc = minval(node_list%node(iv)%index)
          index_max_loc = maxval(node_list%node(iv)%index)
        else
          index_min_loc = min(index_min_loc, minval(node_list%node(iv)%index))
          index_max_loc = max(index_max_loc, maxval(node_list%node(iv)%index))
        end if
      enddo

    enddo

    ! --- Initialise internal variables
    difference_found = .false.
    rhs_problem(:)   = .false.
    elm_problem(:,:) = .false.

  endif ! (.not. harmonic_matrix)


!================================================================
! Allocation of the global matrix and large buffers
! Allocation is either performed on the CPU or directly on device
!================================================================
#ifdef USE_GPU
  ! --- Not available on the GPU path: stop instead of assembling a matrix without these terms
  if (freeboundary .and. (mhd_sim%sr_n_tor /= 0)) then
    if (my_id == 0) write(*,*) 'ERROR: free-boundary runs (vacuum response) are not supported by the GPU matrix construction'
    stop
  end if
# ifdef WITH_Impurities
  ! The impurity charge states and radiation use the ADAS tables, which are host data
  if (my_id == 0) write(*,*) 'ERROR: impurities (with_impurities) are not supported by the GPU matrix construction'
  stop
# endif
  if (a_mat%i_tor_max - a_mat%i_tor_min + 1 /= n_tor) then
    if (my_id == 0) write(*,*) 'ERROR: the GPU matrix construction supports only the full toroidal matrix (i_tor_min=1, i_tor_max=n_tor)'
    stop
  end if

  ! --- Memory allocation on GPU
  ! --- (reallocated on request, and when the matrix structure was rebuilt with another number of entries:
  ! --- then the assembly tables are rebuilt as well)
  if (a_mat%allocated) then
    resize_matrix = .false.
    if (associated(a_mat%val)) resize_matrix = (size(a_mat%val, kind=int_all) /= a_mat%nnz)
    if (resize_matrix) gpu_assembly%valid = .false.
    if (a_mat%reallocate .or. resize_matrix) then
      !$omp target exit data map(delete: a_mat%irn(:), a_mat%jcn(:), a_mat%val(:))
      if (associated(a_mat%irn)) call tr_deallocatep(a_mat%irn, "irn", CAT_DMATRIX, pgpu=.false.)
      if (associated(a_mat%jcn)) call tr_deallocatep(a_mat%jcn, "jcn", CAT_DMATRIX, pgpu=.false.)
      if (associated(a_mat%val)) call tr_deallocatep(a_mat%val, "val", CAT_DMATRIX, pgpu=.false.)
      a_mat%allocated = .false.
    endif
  endif

  if (.not. a_mat%allocated) then
    call tr_allocatep(a_mat%irn, Int1, a_mat%nnz, "irn", CAT_DMATRIX, pzeroing=.false., pgpu=.false.)
    call tr_allocatep(a_mat%jcn, Int1, a_mat%nnz, "jcn", CAT_DMATRIX, pzeroing=.false., pgpu=.false.)
    call tr_allocatep(a_mat%val, Int1, a_mat%nnz, "val", CAT_DMATRIX, pzeroing=.false., pgpu=.false.)

    !$omp target enter data map(alloc: a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz), a_mat%val(1:a_mat%nnz))
    a_mat%allocated     = .true.
    a_mat%device_mapped = .true.
    a_mat%pattern_valid = .false.
  endif

  ! --- Assembly tables (block positions, matrix rows, axis basis changes): depend on the grid and the matrix
  ! --- structure only, rebuilt when mod_gpu has invalidated them
  if (.not. gpu_assembly%valid .or. gpu_assembly%n_elms /= n_local_elms) then
    call init_gpu_assembly_tables(a_mat, local_elms_grouped, n_local_elms)
    a_mat%pattern_valid = .false.
  end if

  ! --- The row and column indices depend on the matrix structure only: written (host and device) when it
  ! --- or the arrays are new. Every call only resets the values.
  if (.not. a_mat%pattern_valid) then
    call set_matrix_pattern(a_mat)
    !$omp target update to(a_mat%irn(1:a_mat%nnz), a_mat%jcn(1:a_mat%nnz))
    a_mat%pattern_valid = .true.
  end if

  !$omp target teams distribute parallel do map(to: a_mat%val(:))
  do i = 1, a_mat%nnz
    a_mat%val(i) = 0.0d0
  enddo
  !$omp end target teams distribute parallel do

  if (rhs_vec%allocated .and. rhs_vec%reallocate) then
    !$omp target exit data map(delete: rhs_vec%val(1:a_mat%ng))
    if (associated(rhs_vec%val)) call tr_deallocatep(rhs_vec%val,"rhs",CAT_DMATRIX, pgpu=.false.)
    rhs_vec%allocated = .false.
  endif
  
  if (.not. rhs_vec%allocated) then 
    call tr_allocatep(rhs_vec%val, Int1, a_mat%ng, "rhs", CAT_DMATRIX, pzeroing=.false., pgpu=.false.)
    !$omp target enter data map(alloc: rhs_vec%val(1:a_mat%ng))
    rhs_vec%allocated = .true.
  endif

  ! --- (kept on the device between calls, see del_gpu_buffer)
  if (associated(gpu_struct%rhs_local)) then
    if (size(gpu_struct%rhs_local, kind=int_all) /= a_mat%ng) &
      call tr_deallocatep(gpu_struct%rhs_local, "rhs_local", CAT_DMATRIX, pgpu=.true.)
  end if
  if (.not. associated(gpu_struct%rhs_local)) &
    call tr_allocatep(gpu_struct%rhs_local, Int1, a_mat%ng, "rhs_local", CAT_DMATRIX, pzeroing=.false., pgpu=.true.)
  rhs_local => gpu_struct%rhs_local

  !--- Set the rhs_vec and rhs_local values to zero
  !$omp target teams distribute parallel do map(to: rhs_vec%val(:), rhs_local(:))
  do i = 1, a_mat%ng
    rhs_vec%val(i) = 0.0d0
    rhs_local(i)   = 0.0d0
  enddo
  !$omp end target teams distribute parallel do

#else
  ! --- Memory allocation on CPU 
  ! --- (kept between calls; (re)allocated when they are new or have another size (new matrix structure),
  ! --- on request, and when a solver has taken them over: a_mat%allocated reset or the arrays moved away)
  keep_arrays = a_mat%allocated .and. (.not. a_mat%reallocate) .and. associated(a_mat%irn) &
                .and. associated(a_mat%jcn) .and. associated(a_mat%val)
  if (keep_arrays) keep_arrays = (size(a_mat%val, kind=int_all) == a_mat%nnz)
  if (.not. keep_arrays) then
    if (associated(a_mat%irn)) call tr_deallocatep(a_mat%irn, "irn", CAT_DMATRIX)
    if (associated(a_mat%jcn)) call tr_deallocatep(a_mat%jcn, "jcn", CAT_DMATRIX)
    if (associated(a_mat%val)) call tr_deallocatep(a_mat%val, "val", CAT_DMATRIX)
    call tr_allocatep(a_mat%irn, Int1, a_mat%nnz, "irn", CAT_DMATRIX, pzeroing=.false.)
    call tr_allocatep(a_mat%jcn, Int1, a_mat%nnz, "jcn", CAT_DMATRIX, pzeroing=.false.)
    call tr_allocatep(a_mat%val, Int1, a_mat%nnz, "val", CAT_DMATRIX, pzeroing=.false.)
    a_mat%allocated     = .true.
    a_mat%pattern_valid = .false.
  end if

  a_mat%device_mapped = .false.
  
  ! --- The row and column indices depend on the matrix structure only: written when it or the arrays are
  ! --- new (in free-boundary runs, the vacuum blocks by global_matrix_structure_vacuum after the pattern).
  ! --- Every call only resets the values.
  if (.not. a_mat%pattern_valid) then
    call set_matrix_pattern(a_mat)
    if (mhd_sim%freeboundary .and. (mhd_sim%sr_n_tor /= 0)) &
      call global_matrix_structure_vacuum(mhd_sim%node_list, mhd_sim%bnd_node_list, a_mat, i_tor_min=1, i_tor_max=n_tor)
    a_mat%pattern_valid = .true.
  end if

  !$omp parallel do
  do i_nz = 1, a_mat%nnz
    a_mat%val(i_nz) = 0.0d0
  end do
  !$omp end parallel do

  rhs_vec%n  = a_mat%ng
  if (.not.associated(rhs_vec%val)) call tr_allocatep(rhs_vec%val, Int1, rhs_vec%n, "rhs", CAT_DMATRIX)
  rhs_vec%val(1:rhs_vec%n) = 0.0d0 

  call tr_allocate(rhs_local, Int1, a_mat%ng, "rhs_local", CAT_DMATRIX)
  rhs_local  = 0.d0
#endif

#if JOREK_MODEL == 183
  ! One-time consistency check of the sheath BC settings (bcs, bc_natural_open, smoothing, 2T) on the types present
  call check_sbc_settings(my_id, node_list)

  ! Initialize n.B storage for stellarator BC (before OMP region)
  ! Pass n_plane and n_tor for toroidal variation support
  call init_boundary_ndotB(node_list%n_nodes, n_plane, n_tor)   ! storage is indexed by GLOBAL node index
#endif

#ifndef USE_GPU
  ! --- Declare shared and private variables for CPU omp threading
  !$omp parallel default(none) &
  !$omp   shared(n_batch, group_size,group_start_idx, local_elms_grouped,n_local_elms,local_elms,element_list,node_list, aux_node_list,                                &
  !$omp          my_ind_min, my_ind_max,xpoint2,xcase2,R_axis,Z_axis,psi_axis,psi_bnd,Z_xpoint,harmonic_matrix,  &
  !$omp          a_mat, rhs_local, rhs_vec,                                                               &
  !$omp          R_xpoint,my_id,bc_natural_open,bc_natural_flux,refinement,thread_struct,n_tor_fft_thresh,     &
  !$omp          difference_found,rhs_problem,elm_problem, treat_axis) &
  !$omp   private(ife,ielm,iv,inode,element, i,inode1,i_order,index_node1, n_tor_local,   &
  !$omp           index_large_i,j,index_ij,k,knode,k_order,index_node2,ijA_position,                       &
  !$omp           l,index_kl,iv2,vertex,direction,inode2,omp_nthreads,omp_tid,                             &
  !$omp           i_father,element_father, inode_father, node_out, ivertex, iorder,          &
  !$omp           ivar, itor, jvertex, jorder, jvar, jtor, random_element, n_var_reduced, v1, v2, im,      &
  !$omp           index_ij_model400_e, index_kl_model400_e,  tmp_rhs, tmp_elm, tmp_elm_v2_8,    &
  !$omp           i_v, i_harm                                                                              ) &
  !$omp   firstprivate(nodes, aux_nodes, nodes_father)

! --- omp id (not used in case of GPU acceleration)
# ifdef _OPENMP
  omp_nthreads = omp_get_num_threads()
  omp_tid      = 1+omp_get_thread_num()
# else
  omp_nthreads = 1
  omp_tid      = 1
# endif
#endif

  n_tor_local = a_mat%i_tor_max - a_mat%i_tor_min + 1
  if(treat_axis) then
     do i = 1, n_var
       i_v(i) = i
     enddo
     if (.not. allocated(i_harm)) allocate(i_harm(n_tor_local))
     do i = a_mat%i_tor_min, a_mat%i_tor_max
       i_harm(i) = i
     enddo
  endif


!===============================================================
! Memory operations on the GPU
!===============================================================
#ifdef USE_GPU
  !$omp target data map(to: xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint)
#endif

!===============================================================
! Start of the matrix construction routine
! On the CPU we have n_btach = 1
!===============================================================
  do ib = 1, n_batch
    !Only process batch if it contains elements
    if (group_size(ib) == 0) cycle 
  
  ! Loop over all elements in case of CPU 
#ifndef USE_GPU
    !$omp do schedule(runtime)
    do ife = 1, n_local_elms
      ! --- Get element
      ielm = local_elms(ife)
      element = element_list%element(ielm)
      
      ! --- Define nodes (mhd_sim% depends on whether our element has been refined)
      if (refinement .and. .not. harmonic_matrix) then

        i_father = element_list%element(ielm)%father

      if (i_father .ne. 0) then
      element_father = element_list%element(i_father)
      do iv = 1, n_vertex_max
        inode_father = element_father%vertex(iv)
        call make_deep_copy_node(node_list%node(inode_father), nodes_father(iv))
      enddo
     endif

    else
       
      do iv = 1, n_vertex_max
        inode   = element%vertex(iv)
        call make_deep_copy_node(node_list%node(inode), nodes(iv))
        call make_deep_copy_node(aux_node_list%node(inode), aux_nodes(iv))
      enddo

      endif
#endif

  ! First stage ========================================================
  ! Compute the element matrices
#ifdef USE_GPU
    call element_matrix_fft(local_elms_grouped, n_batch_elms_max, group_size(ib), group_start_idx(ib), xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
      gpu_struct%ELM, gpu_struct%RHS, gpu_struct%ELM_p, gpu_struct%ELM_n, gpu_struct%ELM_k, gpu_struct%ELM_kn, gpu_struct%RHS_p, gpu_struct%RHS_k, &
      gpu_struct%eq_g, gpu_struct%eq_s, gpu_struct%eq_t, gpu_struct%eq_p, gpu_struct%eq_ss, gpu_struct%eq_st,   &
      gpu_struct%eq_tt, gpu_struct%delta_g, gpu_struct%delta_s, gpu_struct%delta_t, a_mat%i_tor_min, a_mat%i_tor_max, &
      harmonic_matrix, gpu_struct%ELM_pnn)
    ! (sheath boundary terms and keep_n0_const, as in elementary_matrix_build on the host)
    if (bc_natural_open .or. keep_n0_const) then
      call boundary_and_n0_terms_gpu(gpu_struct%ELM, gpu_struct%RHS, n_batch_elms_max, local_elms_grouped,     &
                                     group_start_idx(ib), group_size(ib), xpoint2, xcase2, R_axis, Z_axis,     &
                                     psi_axis, psi_bnd, R_xpoint, Z_xpoint, a_mat%i_tor_min, a_mat%i_tor_max)
    end if
#else
    call elementary_matrix_build(element, nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis,        &
      psi_bnd, R_xpoint, Z_xpoint, omp_tid, ife, ielm, n_local_elms, node_list, a_mat%i_tor_min, a_mat%i_tor_max, aux_nodes, harmonic_matrix)
#endif

    ! Transform basis functions for the axis nodes. mhd_sim% will solve for new degrees of freedom at the axis.
#ifdef USE_GPU
    if(treat_axis) then
      call transform_basis_for_axis_element_gpu(n_batch_elms_max, group_size(ib), group_start_idx(ib), gpu_struct%ELM, gpu_struct%RHS)
    endif
#else
    if(treat_axis .and. (nodes(1)%axis_node .or. nodes(2)%axis_node .or. nodes(3)%axis_node .or. nodes(4)%axis_node) ) then
      call transform_basis_for_axis_element(nodes, ielm, thread_struct(omp_tid)%ELM(:,:,1), thread_struct(omp_tid)%RHS(:,1), i_v, n_var, i_harm, n_tor_local)
    endif
#endif

#ifdef USE_GPU
    ! (the nodes it returns in node_out_batch are not needed: the assembly tables hold the nodes of the
    ! refined elements, from Ch_node_struct as in global_matrix_structure)
    if (refinement .and. .not. harmonic_matrix) then
      call ch_nod_rhs_elm_gpu(local_elms_grouped, n_batch_elms_max, group_size(ib), group_start_idx(ib), gpu_struct%ELM, gpu_struct%RHS, node_out_batch, harmonic_matrix)
    endif
#else
    ! --- Define element nodes (depends if it's refined)
    if (refinement .and. .not. harmonic_matrix) then   
      call ch_nod_rhs_elm(ielm,element,nodes,element_father,nodes_father, &
              thread_struct(omp_tid)%ELM(:,:,1), thread_struct(omp_tid)%RHS(:,1),node_out)
    else
      do i=1, n_vertex_max
        node_out(i) = element%vertex(i)   
      enddo 
    endif
#endif


  ! Second stage ===============================================
  ! Assembly into the global matrix
#ifdef USE_GPU
    call assemble_batch_gpu(a_mat%val, a_mat%nnz, rhs_local, a_mat%ng, gpu_struct%ELM, gpu_struct%RHS, n_batch_elms_max, &
                            group_start_idx(ib), group_size(ib), n_local_elms, gpu_assembly%block_position,           &
                            gpu_assembly%row_index)
  enddo !< n_batch
#else

      ! --- We only look at non-refined elements
      if ((.not. refinement) .or. (refinement .and. (element%n_sons .eq. 0))) then
        do i=1,n_vertex_max
          do i_order = 1, n_degrees

            inode1 = node_out(i)
            index_node1 = node_list%node(inode1)%index(i_order)
            index_large_i = n_tor_local * n_var * (index_node1 - 1)

            if (index_node1 < my_ind_min .or. index_node1 > my_ind_max) cycle

              do j = 1, n_var * n_tor_local

              index_ij = n_tor_local * n_var * n_degrees * (i-1) + n_tor_local * n_var * (i_order-1) + j   ! index in the ELM matrix

              !$omp atomic
              rhs_local(index_large_i+j) = rhs_local(index_large_i+j) + thread_struct(omp_tid)%RHS(index_ij,1)
              !$omp end atomic
            enddo
          enddo
        enddo ! n_vertex_max

        do i=1,n_vertex_max
          do i_order = 1, n_degrees
              do k=1,n_vertex_max
                do k_order = 1, n_degrees
                  inode1 = node_out(i)
                  knode = node_out(k)

                  index_node1 = node_list%node(inode1)%index(i_order)
                  index_node2 = node_list%node(knode)%index(k_order)

                  if (index_node1 < my_ind_min .or. index_node1 > my_ind_max) cycle

                  ! (the row and column indices of the block were written with the pattern, set_matrix_pattern)
                  call locate_irn_jcn(index_node1, index_node2, my_ind_min, my_ind_max, ijA_position, a_mat)

                  thread_struct(omp_tid)%synch_buff(1:n_var*n_tor_local*n_var*n_tor_local) = 0.d0

                  do j = 1, n_var * n_tor_local

                    do l = 1, n_var * n_tor_local

                      index_ij = n_tor_local * n_var * n_degrees * (i-1) + n_tor_local * n_var * (i_order-1) + j   ! index in the ELM matrix

                      index_kl = n_tor_local * n_var * n_degrees * (k-1) +  n_tor_local * n_var * (k_order-1) + l   ! index in the ELM matrix

                      thread_struct(omp_tid)%synch_buff((j-1)*n_var*n_tor_local+l) = &
                        thread_struct(omp_tid)%synch_buff((j-1)*n_var*n_tor_local+l) + thread_struct(omp_tid)%ELM(index_ij,index_kl,1)
                    enddo ! n_var * n_tor_local

                  enddo ! n_var * n_tor_local

                  !$omp critical
                  a_mat%val(ijA_position : ijA_position + n_var*n_tor_local*n_var*n_tor_local - 1) = &
                    a_mat%val(ijA_position : ijA_position + n_var*n_tor_local*n_var*n_tor_local - 1) +  &
                    thread_struct(omp_tid)%synch_buff(1:n_var*n_tor_local*n_var*n_tor_local)
                  !$omp end critical

                enddo ! n_degrees
              enddo ! n_vertex_max

          enddo ! n_degrees

        enddo ! n_vertex_max

      end if

    end do ! Element loop
    !$omp end do
  enddo !< n_batch

  !$omp end parallel
#endif


#if JOREK_MODEL == 183
  ! Finalize n.B storage (average accumulated values, print stats)
  call finalize_boundary_ndotB()
#endif
 
  ! --- Memory tracking
#ifdef USE_GPU
  !call tr_vnorms_device("cm_A_bef_bc", a_mat%val, a_mat%nnz)
#else
  !call tr_vnorms("cm_A_bef_bc", a_mat%val, a_mat%nnz)
#endif

  ! --- Apply boundary conditions.
  call boundary_conditions(my_id, node_list, element_list, bnd_node_list, local_elms_grouped, n_local_elms, group_start_idx, group_size, n_batch, &
                           my_ind_min, my_ind_max, rhs_local, xpoint2, xcase2, R_axis, Z_axis,        & 
                           psi_axis, psi_bnd, R_xpoint, Z_xpoint, psi_xpoint, a_mat)

  if (fix_axis_nodes) then
    call fix_nodes_on_axis(node_list, element_list, local_elms, n_local_elms, my_ind_min, my_ind_max, a_mat)
  elseif(treat_axis)then
    call penalize_dof_on_axis(node_list, 4, element_list, local_elms, n_local_elms, my_ind_min, my_ind_max, a_mat)
  endif

  ! --- Memory tracking
#ifdef USE_GPU
  !call tr_vnorms_device("cm_A_aft_bc", a_mat%val, a_mat%nnz)
#else
  !call tr_vnorms("cm_A_aft_bc", a_mat%val, a_mat%nnz)
#endif

  ! --- Add vacuum response (boundary integral) for free boundary computations
  !TODO: Currently unsuported by the GPU implementation
#ifndef USE_GPU
  if ( freeboundary .and. ( sr%n_tor_sr /= 0 ) ) then
    call vacuum_boundary_integral(my_id, bnd_node_list, node_list, bnd_elm_list, freeboundary_equil, &
                                  resistive_wall, my_ind_min, my_ind_max, rhs_local, tstep, index_now, a_mat)
  endif

  if ( .not. harmonic_matrix ) then 
    ! --- Summarise element_matrix comparison
# ifdef COMPARE_ELEMENT_MATRIX
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    if ( difference_found ) then
      write(*,*)
      write(*,'(i3,a)') my_id, ' ERROR: DIFFERENCES BETWEEN ELEMENT_MATRIX AND ELEMENT_MATRIX_FFT!'
      do i = 1, n_var
        if ( rhs_problem(i) ) write(*,'(i5," rhs_ij_",i1)') my_id, i
      end do
      write(*,*)
      do i = 1, n_var
        do j = 1, n_var
          if ( elm_problem(i,j) ) write(*,'(i5," amat_",2i1)') my_id, i, j
        end do
      end do
      write(*,*)
      write(*,*)
    else
      write(*,*)
      write(*,'(i3,a)') my_id, ' BOTH ELEMENT_MATRIX ROUTINES SEEM TO BE CONSISTENT.'
      write(*,*)
    end if
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    if ( difference_found ) stop
# endif

# ifdef NORMTRACE
    ! --- For debugging purpose

    call tr_locvnorms("cm_Rhs",rhs_vec%val,a_mat%ng)
    if (my_id .eq. 0) then
      write(fname,'(A,I6.6)')"rhs",index_now
      call tr_vdump(fname,rhs_vec%val,a_mat%ng)
    end if
# endif
  endif
#endif

  counts = a_mat%ng


#ifdef USE_GPU
  !!$omp target data use_device_addr(rhs_local, rhs_vec%val)
  !$omp target update from(rhs_local)
#endif 
  call MPI_AllReduce(RHS_local,rhs_vec%val,counts,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
#ifdef USE_GPU
  !!$omp end target data
  !$omp target update to(rhs_vec%val)
#endif

  rhs_vec%n  = a_mat%ng

#ifdef GPU_DEBUG
  !For debugging write L2 norm of local rhs
  !$omp target update from(rhs_local)
  r8 = 0.d0
  ! --- Compute the L2 norm of the RHS
  do i = 1, a_mat%ng
    r8 = r8 + rhs_local(i)**2
  enddo
  r8 = sqrt(r8)
  write(*,'(i3,1x,"RHS L2 norm local: ",es16.8)') my_id, r8

  ! For debugging, write the RHS L2 norm for all processes
  !$omp target update from(rhs_vec%val)
  r8 = 0.d0
  do i = 1, a_mat%ng
    r8 = r8 + rhs_vec%val(i)**2
  enddo
  r8 = sqrt(r8)
  write(*,'(i3,1x,"RHS L2 norm: ",es16.8)') my_id, r8
#endif

#ifdef USE_GPU
  !$omp end target data
#endif

#ifndef USE_GPU
  call tr_deallocate(RHS_local,"RHS_local",CAT_DMATRIX)
#endif
  
  call check_if_distributed(a_mat)
   
  ! --- Memory tracking
#ifdef USE_GPU
  !call tr_locvnorms_device("cm_BCRhs",rhs_vec%val,a_mat%ng)
#else
  !call tr_locvnorms("cm_BCRhs",rhs_vec%val,a_mat%ng)
#endif

  call tr_debug_write("ndof",a_mat%ng)
  
  ! --- Free the buffers (ELM-RHS etc.); the device buffers (gpu_struct) are kept for the next call
#ifndef USE_GPU
  call del_thread_buffers()
#endif

  ! --- Timing
  call r3_info_end(r3_info_index_0)
  call tr_print_memsize("EndConstM")

end subroutine construct_matrix


#ifdef USE_GPU
!> The parts of elementary_matrix_build that follow element_matrix_fft, for a batch on the device:
!!  - bc_natural_open: the sheath boundary terms (open_boundary_terms_gpu).
!!  - keep_n0_const: the n = 0 diagonal entries are set to 1e15 (on the device).
subroutine boundary_and_n0_terms_gpu(ELM, RHS, max_batch_size, local_elms_grouped, batch_start, n_batch_elms, &
                                     xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint,  &
                                     i_tor_min, i_tor_max)
#include "mod_parameters.h"
  use mod_parameters, only: n_var
  use phys_module,    only: bc_natural_open, keep_n0_const
  implicit none

  integer, parameter :: ndof = n_tor*n_vertex_max*n_degrees*n_var

  integer,                        intent(in)    :: max_batch_size
  real*8,                         intent(inout) :: ELM(ndof, ndof, max_batch_size)
  real*8,                         intent(inout) :: RHS(ndof, max_batch_size)
  integer, dimension(:), pointer                :: local_elms_grouped
  integer,                        intent(in)    :: batch_start, n_batch_elms
  logical,                        intent(in)    :: xpoint2
  integer,                        intent(in)    :: xcase2
  real*8,                         intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
  integer,                        intent(in)    :: i_tor_min, i_tor_max

  integer             :: ife, r, i_max, n_tor_local

  if (bc_natural_open) then
    call open_boundary_terms_gpu(ELM, RHS, max_batch_size, local_elms_grouped, batch_start, n_batch_elms,     &
                                 xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint,      &
                                 i_tor_min, i_tor_max)
  end if

  if (keep_n0_const) then
    n_tor_local = i_tor_max - i_tor_min + 1
    i_max = n_degrees*n_vertex_max*n_var*n_tor_local
# ifdef JECCD
    ! n0 component of eccd current should not be frozen when keep_n0_const=.t. (last variable)
    i_max = n_degrees*n_vertex_max*(n_var-1)*n_tor_local
# endif
    !$omp target teams distribute parallel do collapse(2)
    do ife = 1, n_batch_elms
      do r = 1, i_max, n_tor_local
        ELM(r, r, ife) = 1.d15
      end do
    end do
    !$omp end target teams distribute parallel do
  end if

end subroutine boundary_and_n0_terms_gpu


!> Sheath boundary terms of the elements of a batch. boundary_matrix_open is a host routine, and it adds
!! only to a small block of the element matrix: the rows and columns of the basis functions along the
!! boundary sides (see add_open_boundary_terms). The terms of an element are computed on the host into a
!! work matrix that is zero elsewhere; the touched block (same rows and columns) and the right-hand side
!! entries are packed and reset in the work matrix. The packed blocks of the batch are copied to the device
!! in one transfer and added to ELM and RHS by one kernel (more if bnd_values_max values are exceeded).
subroutine open_boundary_terms_gpu(ELM, RHS, max_batch_size, local_elms_grouped, batch_start, n_batch_elms, &
                                   xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint,  &
                                   i_tor_min, i_tor_max)
  use mod_parameters, only: n_var
  use nodes_elements, only: element_list, node_list
  implicit none

  integer, parameter :: nvt  = n_var*n_tor                 !< unknowns per vertex and degree
  integer, parameter :: ndof = n_vertex_max*n_degrees*nvt   !< size of the element matrix

  integer,                        intent(in)    :: max_batch_size
  real*8,                         intent(inout) :: ELM(ndof, ndof, max_batch_size)
  real*8,                         intent(inout) :: RHS(ndof, max_batch_size)
  integer, dimension(:), pointer                :: local_elms_grouped
  integer,                        intent(in)    :: batch_start, n_batch_elms
  logical,                        intent(in)    :: xpoint2
  integer,                        intent(in)    :: xcase2
  real*8,                         intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
  integer,                        intent(in)    :: i_tor_min, i_tor_max

  logical :: touched(n_degrees, n_vertex_max)
  integer :: dofs(ndof)
  integer :: ife, ielm, iv, io, j, m, r, c, n_bnd, n_values

  call prepare_open_boundary_buffers(ndof, max_batch_size)

  n_bnd    = 0
  n_values = 0
  do ife = 1, n_batch_elms
    ielm = local_elms_grouped(batch_start + ife)

    touched = .false.
    call add_open_boundary_terms(element_list%element(ielm), ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, &
                                 psi_axis, psi_bnd, R_xpoint, Z_xpoint, bnd_work_elm, bnd_work_rhs,           &
                                 i_tor_min, i_tor_max, touched)
    if (.not. any(touched)) cycle   ! no boundary side

    ! --- Element dofs of the touched (vertex, degree) pairs, all unknowns of each
    m = 0
    do iv = 1, n_vertex_max
      do io = 1, n_degrees
        if (.not. touched(io, iv)) cycle
        do j = 1, nvt
          m = m + 1
          dofs(m) = ((iv-1)*n_degrees + io - 1)*nvt + j
        end do
      end do
    end do

    ! --- Pack the block and the right-hand side entries, reset them in the work matrix
    if (n_bnd > 0 .and. n_values + m*(m+1) > bnd_values_max) then
      call add_open_boundary_blocks(ELM, RHS, max_batch_size, n_bnd, n_values)
      n_bnd    = 0
      n_values = 0
    end if
    call reserve_open_boundary_values(n_values + m*(m+1))

    n_bnd = n_bnd + 1
    bnd_index(bnd_ife,    n_bnd) = ife
    bnd_index(bnd_size,   n_bnd) = m
    bnd_index(bnd_offset, n_bnd) = n_values
    bnd_index(bnd_dof0+1:bnd_dof0+m, n_bnd) = dofs(1:m)
    do c = 1, m
      do r = 1, m
        bnd_values(n_values + (c-1)*m + r) = bnd_work_elm(dofs(r), dofs(c))
        bnd_work_elm(dofs(r), dofs(c))     = 0.d0
      end do
    end do
    do r = 1, m
      bnd_values(n_values + m*m + r) = bnd_work_rhs(dofs(r))
      bnd_work_rhs(dofs(r))          = 0.d0
    end do
    n_values = n_values + m*(m+1)

#ifdef GPU_DEBUG
    ! (terms outside the touched block would be lost)
    if (any(bnd_work_elm /= 0.d0) .or. any(bnd_work_rhs /= 0.d0)) then
      write(*,*) 'ERROR: open_boundary_terms_gpu: boundary terms outside the rows/columns of the side, element ', ielm
      stop
    end if
#endif
  end do

  if (n_bnd > 0) call add_open_boundary_blocks(ELM, RHS, max_batch_size, n_bnd, n_values)

end subroutine open_boundary_terms_gpu


!> Buffers of open_boundary_terms_gpu, allocated on first use: the work matrix and right-hand side
!! (zeroed once) and bnd_index for max_batch_size boundary elements (host and device)
subroutine prepare_open_boundary_buffers(ndof, max_batch_size)
  implicit none
  integer, intent(in) :: ndof, max_batch_size

  if (.not. allocated(bnd_work_elm)) then
    allocate(bnd_work_elm(ndof, ndof), bnd_work_rhs(ndof))
    bnd_work_elm = 0.d0
    bnd_work_rhs = 0.d0
  end if

  if (allocated(bnd_index)) then
    if (size(bnd_index, 2) < max_batch_size) then
      !$omp target exit data map(delete: bnd_index)
      deallocate(bnd_index)
    end if
  end if
  if (.not. allocated(bnd_index)) then
    allocate(bnd_index(bnd_dof0 + ndof, max_batch_size))
    !$omp target enter data map(alloc: bnd_index)
  end if

end subroutine prepare_open_boundary_buffers


!> Room for n_values packed values in bnd_values: grown when needed, keeping the values packed so far
!! on the host (the device copy is filled before each kernel)
subroutine reserve_open_boundary_values(n_values)
  implicit none
  integer, intent(in) :: n_values

  real*8, allocatable :: values(:)
  integer             :: n_old

  n_old = 0
  if (allocated(bnd_values)) then
    if (size(bnd_values) >= n_values) return
    n_old = size(bnd_values)
    !$omp target exit data map(delete: bnd_values)
  end if

  allocate(values(max(n_values, min(2*n_old, bnd_values_max))))
  if (n_old > 0) values(1:n_old) = bnd_values(1:n_old)
  call move_alloc(values, bnd_values)
  !$omp target enter data map(alloc: bnd_values)

end subroutine reserve_open_boundary_values


!> Copy the packed boundary blocks of open_boundary_terms_gpu to the device and add them to the batch
subroutine add_open_boundary_blocks(ELM, RHS, max_batch_size, n_bnd, n_values)
  use mod_parameters, only: n_var
  implicit none

  integer, parameter :: ndof = n_vertex_max*n_degrees*n_var*n_tor

  integer, intent(in)    :: max_batch_size, n_bnd, n_values
  real*8,  intent(inout) :: ELM(ndof, ndof, max_batch_size), RHS(ndof, max_batch_size)

  !$omp target update to(bnd_index(:, 1:n_bnd), bnd_values(1:n_values))
  call open_boundary_blocks_kernel(ELM, RHS, max_batch_size, size(bnd_index, 1), n_bnd, bnd_index, n_values, bnd_values, &
                                   maxval(bnd_index(bnd_size, 1:n_bnd)))

end subroutine add_open_boundary_blocks


!> Device kernel of add_open_boundary_blocks: ELM(dofs, dofs, ife) += block and RHS(dofs, ife) += right-hand
!! side for every packed boundary element (layout: see bnd_index). One flat parallel loop over (element,
!! value k): k <= m*m is block entry (r, c) with k = (c-1)*m + r, the next m values are the right-hand side.
!! (Not a nested parallel loop per element: a nested loop whose bounds are per-team values is executed
!! incompletely by ifx 2023, on the device and in host fallback.)
subroutine open_boundary_blocks_kernel(ELM, RHS, max_batch_size, n_index, n_bnd, bnd_idx, n_values, values, m_max)
  use mod_parameters, only: n_var
  implicit none

  integer, parameter :: ndof = n_vertex_max*n_degrees*n_var*n_tor

  integer, intent(in)    :: max_batch_size, n_index, n_bnd, n_values
  real*8,  intent(inout) :: ELM(ndof, ndof, max_batch_size), RHS(ndof, max_batch_size)
  integer, intent(in)    :: bnd_idx(n_index, n_bnd)
  real*8,  intent(in)    :: values(n_values)
  integer, intent(in)    :: m_max                  !< largest block size m of the packed elements

  integer :: e, k, ife, m, offset, r, c

  !$omp target teams distribute parallel do collapse(2) private(ife, m, offset, r, c)
  do e = 1, n_bnd
    do k = 1, m_max*(m_max+1)
      m = bnd_idx(bnd_size, e)
      if (k > m*(m+1)) cycle
      ife    = bnd_idx(bnd_ife, e)
      offset = bnd_idx(bnd_offset, e)
      if (k <= m*m) then
        c = (k-1)/m + 1
        r = k - (c-1)*m
        ELM(bnd_idx(bnd_dof0+r, e), bnd_idx(bnd_dof0+c, e), ife) = &
          ELM(bnd_idx(bnd_dof0+r, e), bnd_idx(bnd_dof0+c, e), ife) + values(offset + k)
      else
        r = k - m*m
        RHS(bnd_idx(bnd_dof0+r, e), ife) = RHS(bnd_idx(bnd_dof0+r, e), ife) + values(offset + k)
      end if
    end do
  end do
  !$omp end target teams distribute parallel do

end subroutine open_boundary_blocks_kernel


!> Add the element matrices and right-hand sides of one batch to the local rows of the global matrix
!! (device). Where each (vertex, degree) block of an element goes is taken from the assembly tables
!! (init_gpu_assembly_tables): its position in val (0: not assembled) and the matrix index of its row
!! (0: not a local row). Only val and rhs_local are written: irn and jcn are set with the matrix structure
!! (set_matrix_pattern). Elements of one batch may share rows (unless the batch is a colour), so the sums
!! are atomic.
subroutine assemble_batch_gpu(val, nnz, rhs_local, ng, ELM, RHS, max_batch_size, batch_start, n_batch_elms, &
                              n_elms, block_position, row_index)
  use mod_parameters,    only: n_var
  use mod_integer_types
  implicit none

  integer, parameter :: nvt  = n_var*n_tor                 !< unknowns per vertex and degree (all harmonics)
  integer, parameter :: n_vd = n_vertex_max*n_degrees      !< (vertex, degree) blocks per element
  integer, parameter :: ndof = n_vd*nvt                    !< size of the element matrix

  integer(kind=int_all), intent(in)    :: nnz, ng
  real*8,                intent(inout) :: val(nnz), rhs_local(ng)
  integer,               intent(in)    :: max_batch_size, batch_start, n_batch_elms, n_elms
  real*8,                intent(in)    :: ELM(ndof, ndof, max_batch_size), RHS(ndof, max_batch_size)
  integer(kind=int_all), intent(in)    :: block_position(n_vd, n_vd, n_elms)
  integer,               intent(in)    :: row_index(n_vd, n_elms)

  integer               :: ife, k, a, b, j, l
  integer(kind=int_all) :: row0, position

  !$omp target teams distribute private(k)
  do ife = 1, n_batch_elms
    k = batch_start + ife

    ! --- Right-hand side
    !$omp parallel do collapse(2) private(row0)
    do a = 1, n_vd
      do j = 1, nvt
        if (row_index(a, k) == 0) cycle
        row0 = int(nvt, int_all) * (row_index(a, k) - 1)
        !$omp atomic update
        rhs_local(row0 + j) = rhs_local(row0 + j) + RHS((a-1)*nvt + j, ife)
      end do
    end do

    ! --- Matrix: one (vertex, degree) x (vertex, degree) block per thread
    !$omp parallel do collapse(2) private(position, j, l)
    do a = 1, n_vd
      do b = 1, n_vd
        position = block_position(b, a, k)
        if (position < 1) cycle
        do j = 1, nvt
          do l = 1, nvt
            !$omp atomic update
            val(position + (j-1)*nvt + l - 1) = val(position + (j-1)*nvt + l - 1) + ELM((a-1)*nvt + j, (b-1)*nvt + l, ife)
          end do
        end do
      end do
    end do

  end do
  !$omp end target teams distribute

end subroutine assemble_batch_gpu


!> Build the assembly tables of the GPU path (type_gpu_assembly_tables) for the local elements, numbered
!! as in local_elms_grouped, and copy them to the device. As on the host path, the nodes of an element are
!! its vertices, on refined grids those of Ch_node_struct (the constrained nodes replaced as by
!! ch_nod_rhs_elm_gpu, and as in global_matrix_structure), and elements with sons are not assembled.
subroutine init_gpu_assembly_tables(a_mat, local_elms_grouped, n_local_elms)
  use data_structure
  use nodes_elements,     only: element_list, node_list
  use phys_module,        only: refinement, treat_axis
  use mod_ch_node_struct, only: Ch_node_struct
  use mod_locate_irn_jcn, only: locate_irn_jcn
  use mod_axis_treatment, only: init_axis_basis_gpu
  implicit none

  integer, parameter :: n_vd = n_vertex_max*n_degrees   !< (vertex, degree) blocks per element

  type(type_SP_MATRIX)                       :: a_mat
  integer, dimension(:), pointer             :: local_elms_grouped
  integer,                        intent(in) :: n_local_elms

  type(type_node)       :: nodes(n_vertex_max)
  integer               :: node_out(n_vertex_max)
  integer               :: k, ielm, iv, io, jv, jo, a, b, index_node1, index_node2
  integer(kind=int_all) :: position

  call del_gpu_assembly_tables(gpu_assembly)
  allocate(gpu_assembly%block_position(n_vd, n_vd, n_local_elms), gpu_assembly%row_index(n_vd, n_local_elms))
  gpu_assembly%block_position = 0
  gpu_assembly%row_index      = 0

  do k = 1, n_local_elms
    ielm = local_elms_grouped(k)
    if (refinement) then
      if (element_list%element(ielm)%n_sons /= 0) cycle
      do iv = 1, n_vertex_max
        call make_deep_copy_node(node_list%node(element_list%element(ielm)%vertex(iv)), nodes(iv))
      end do
      call Ch_node_struct(ielm, element_list%element(ielm), nodes, node_out)
    else
      node_out(:) = element_list%element(ielm)%vertex(:)
    end if

    do iv = 1, n_vertex_max
      do io = 1, n_degrees
        a = (iv-1)*n_degrees + io
        index_node1 = node_list%node(node_out(iv))%index(io)
        if (index_node1 < a_mat%my_ind_min .or. index_node1 > a_mat%my_ind_max) cycle
        gpu_assembly%row_index(a, k) = index_node1
        do jv = 1, n_vertex_max
          do jo = 1, n_degrees
            b = (jv-1)*n_degrees + jo
            index_node2 = node_list%node(node_out(jv))%index(jo)
            ! (position 0 if the block is not in the matrix structure, see locate_irn_jcn)
            call locate_irn_jcn(index_node1, index_node2, a_mat%my_ind_min, a_mat%my_ind_max, position, a_mat)
            gpu_assembly%block_position(b, a, k) = position
          end do
        end do
      end do
    end do
  end do
  !$omp target enter data map(to: gpu_assembly%block_position, gpu_assembly%row_index)

  if (treat_axis) call init_axis_basis_gpu(local_elms_grouped, n_local_elms, gpu_assembly)

  gpu_assembly%n_elms = n_local_elms
  gpu_assembly%valid  = .true.

end subroutine init_gpu_assembly_tables
#endif


!> Row and column indices (irn, jcn) of all entries of the local matrix rows (on the host), from the matrix
!! structure of global_matrix_structure: the block of the node pair (row node, irn_jcn) at ijA_index holds
!! block_size^2 entries, row by row, in the order the assembly adds them. Written once per matrix structure
!! (a_mat%pattern_valid); the assembly of both paths then only adds to val.
subroutine set_matrix_pattern(a_mat)
  use data_structure, only: type_SP_MATRIX
  use mod_integer_types
  implicit none

  type(type_SP_MATRIX), intent(inout) :: a_mat

  integer(kind=int_all) :: position, row0, col0
  integer               :: i_local, jb, j, l, bs

  bs = a_mat%block_size
  !$omp parallel do private(row0, jb, position, col0, j, l)
  do i_local = 1, size(a_mat%ijA_size)
    row0 = int(bs, int_all) * (a_mat%my_ind_min + i_local - 2)   ! (node index - 1) * block_size
    do jb = 1, a_mat%ijA_size(i_local)
      position = a_mat%ijA_index(i_local, jb)
      col0     = int(bs, int_all) * (a_mat%irn_jcn(i_local, jb) - 1)
      do j = 1, bs
        do l = 1, bs
          a_mat%irn(position + (j-1)*bs + l - 1) = row0 + j
          a_mat%jcn(position + (j-1)*bs + l - 1) = col0 + l
        end do
      end do
    end do
  end do
  !$omp end parallel do

end subroutine set_matrix_pattern


!> Helps to interprete an element matrix index
subroutine  decrypt_index(ind, ivertex, iorder, ivar, itor)

#include "mod_parameters.h"
  use mod_parameters, only: n_var

  integer, intent(in)  :: ind     !< Element matrix index
  integer, intent(out) :: ivertex !< Vertex index
  integer, intent(out) :: iorder  !< Degree of freedom
  integer, intent(out) :: ivar    !< Variable index
  integer, intent(out) :: itor    !< Toroidal mode index

  integer :: ind2

  ind2 = ind

  ivertex = ( ind2 - 1 ) / ( n_tor*n_var*n_degrees ) + 1
  ind2 = ind2 - ( ivertex - 1 ) * ( n_tor*n_var*n_degrees )

  iorder = ( ind2 - 1 ) / ( n_tor*n_var ) + 1
  ind2 = ind2 - ( iorder - 1 ) * ( n_tor*n_var )

  ivar = ( ind2 - 1 ) / ( n_tor ) + 1
  ind2 = ind2 - ( ivar - 1 ) * ( n_tor )

  itor = ind2

end subroutine decrypt_index

!> check if matrix is row distributed
subroutine check_if_distributed(a_mat)
  use mpi_mod
  use data_structure, only: type_SP_MATRIX
  use mod_integer_types
  implicit none

  type(type_SP_MATRIX)  :: a_mat
  integer(kind=int_all) :: nloc, nglob
  integer               :: ierr

  integer, pointer :: irn(:), jcn(:)

  irn => a_mat%irn
  jcn => a_mat%jcn

#ifdef USE_GPU
  !$omp target map(from: nloc)
#endif
  nloc = irn(a_mat%nnz) - irn(1) + 1
#ifdef USE_GPU
  !$omp end target
#endif
  call MPI_AllReduce(nloc,nglob,1,MPI_INTEGER_ALL,MPI_SUM,a_mat%comm,ierr)
  a_mat%row_distributed = (nglob.eq.a_mat%ng)

#ifdef USE_GPU
  !$omp target map(from: nloc)
#endif
  nloc = jcn(a_mat%nnz) - jcn(1) + 1
#ifdef USE_GPU
  !$omp end target
#endif
  call MPI_AllReduce(nloc,nglob,1,MPI_INTEGER_ALL,MPI_SUM,a_mat%comm,ierr)
  a_mat%col_distributed = (nglob.eq.a_mat%ng)

end subroutine check_if_distributed


end module construct_matrix_mod
