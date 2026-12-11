module construct_matrix_mod

#include "mod_parameters.h"
use mod_parameters, only: n_var, n_eq_var, var_index

implicit none

logical  :: difference_found, rhs_problem(n_var), elm_problem(n_var,n_var)

#ifdef USE_GPU
! --- Filled blocks of the plane matrices of a batch (see contract_plane), host and device, kept between calls
logical, allocatable, private :: filled_batch(:,:,:,:)

! --- Sheath boundary terms on the GPU path (open_boundary_terms_gpu), kept between calls:
!  - the host work plane matrix and right-hand side add_open_boundary_terms adds to; zero outside the call,
!    only the touched entries are reset after use
!  - the packed blocks of the boundary elements of a batch (host and device): bnd_index(:, e) holds for the
!    boundary element e the position in the batch, the block size m, the offset of its values in bnd_values
!    (the m x m block, then the m right-hand side entries, each as n_plane plane values) and the m rows of
!    the plane matrix the block covers
real*8,  allocatable, private :: bnd_work_elm(:,:,:), bnd_work_rhs(:,:)
integer, allocatable, private :: bnd_index(:,:)
real*8,  allocatable, private :: bnd_values(:)
integer, parameter,   private :: bnd_ife = 1, bnd_size = 2, bnd_offset = 3, bnd_dof0 = 3   !< row r at bnd_dof0 + r
integer, parameter,   private :: bnd_values_max = 2**25   !< values packed before a transfer (256 MB)
#endif

contains

#ifndef USE_GPU
  !> Contribution of the local element ife (= local_elms(ife), the element ielm) to the local rows of the
  !! global matrix and right-hand side (host path; one call per element on each OpenMP thread, with the
  !! buffers of the thread omp_tid). The element matrix itself is never formed:
  !!  - the plane matrices of the model (element_matrix_fft) with their filled blocks,
  !!  - the sheath boundary terms (bc_natural_open), added to the plane matrix of kind p,
  !!  - the axis basis change of the plane matrices (treat_axis; tables of init_assembly_tables),
  !!  - the Fourier transform of the plane series (toroidal_dft),
  !!  - for every (vertex, degree) block of a local row of the element (assembly tables): its harmonic
  !!    entries (plane_entry_block; keep_n0_const: the n = 0 diagonal entries 1e15, after the axis basis
  !!    change) in the block buffer of the thread, added to val in a critical section; the right-hand side
  !!    entries of the row (plane_entry_rhs) are added atomically.
  subroutine add_element_contribution(element, ife, ielm, omp_tid, xpoint2, xcase2, R_axis, Z_axis, psi_axis, &
                                      psi_bnd, R_xpoint, Z_xpoint, val, nnz, rhs_local, ng)
#include "mod_parameters.h"
    use phys_module,             only : bc_natural_open, keep_n0_const, treat_axis
    use data_structure,          only : type_element, thread_struct, assembly_tables
    use nodes_elements,          only : node_list
    use mod_integer_types,       only : int_all
    use mod_elt_matrix_fft,      only : element_matrix_fft
    use mod_elt_matrix_contract, only : n_kind, toroidal_dft, harmonic_mode_numbers, plane_entry_block, &
                                        plane_entry_rhs
    use mod_axis_treatment,      only : axis_basis_change_planes

    integer, parameter :: nvt  = n_var*n_tor                 !< unknowns per vertex and degree (all harmonics)
    integer, parameter :: n_vd = n_vertex_max*n_degrees      !< (vertex, degree) blocks per element

    type (type_element),   intent(inout) :: element
    integer,               intent(in)    :: ife, ielm, omp_tid
    logical,               intent(in)    :: xpoint2
    integer,               intent(in)    :: xcase2
    real*8,                intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
    integer(kind=int_all), intent(in)    :: nnz, ng
    real*8,                intent(inout) :: val(nnz), rhs_local(ng)

    logical               :: filled(n_var, n_var, n_kind, 1)   !< filled blocks of the plane matrices
    logical               :: touched(n_degrees, n_vertex_max)  !< (degree, vertex) pairs with sheath terms
    real*8                :: fmode((n_tor+1)/2), blk(n_tor, n_tor), rhs_h(n_tor)
    integer               :: a, b, r, c, k, m, row, n_frozen
    integer(kind=int_all) :: position, row0

    associate (ts => thread_struct(omp_tid))

    call element_matrix_fft(null(), 1, 1, 1, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                            ts%ELM_p, ts%ELM_n, ts%ELM_k, ts%ELM_kn, ts%ELM_pnn, ts%RHS_p, ts%RHS_k, filled,          &
                            ts%eq_g, ts%eq_s, ts%eq_t, ts%eq_p, ts%eq_ss, ts%eq_st, ts%eq_tt,                        &
                            ts%delta_g, ts%delta_s, ts%delta_t, ielm)

    ! --- Sheath boundary conditions at the targets (no toroidal derivative: plane matrix of kind p)
    if (bc_natural_open) then
      touched = .false.
      call add_open_boundary_terms(element, ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
                                   R_xpoint, Z_xpoint, ts%ELM_p(:,:,:,1), ts%RHS_p(:,:,1), touched)
      if (any(touched)) filled(:,:,1,1) = .true.
    end if

    ! --- Basis change of the degrees of freedom of the axis nodes
    if (treat_axis) &
      call axis_basis_change_planes(1, 1, ife-1, size(assembly_tables%axis_slot), assembly_tables%axis_slot,      &
                                    size(assembly_tables%axis_vertex, 2), assembly_tables%axis_basis,             &
                                    assembly_tables%axis_vertex, filled, ts%ELM_p, ts%ELM_n, ts%ELM_k, ts%ELM_kn, &
                                    ts%ELM_pnn, ts%RHS_p, ts%RHS_k)

    ! --- Fourier transform of the plane series (first step of the projection onto the toroidal harmonics)
    call toroidal_dft(1, 1, filled, ts%ELM_p, ts%ELM_n, ts%ELM_k, ts%ELM_kn, ts%ELM_pnn, ts%RHS_p, ts%RHS_k)

    ! --- Projection and assembly, one (vertex, degree) block of a local row at a time
    call harmonic_mode_numbers(fmode)
    n_frozen = frozen_n0_variables()
    do a = 1, n_vd
      row = assembly_tables%row_index(a, ife)
      if (row == 0) cycle

      ! --- Right-hand side of the row: unknowns (variable r, harmonic k)
      row0 = int(nvt, int_all) * (row - 1)
      do r = 1, n_var
        call plane_entry_rhs(n_var*(a-1) + r, 1, 1, ts%RHS_p, ts%RHS_k, fmode, rhs_h)
        do k = 1, n_tor
          !$omp atomic
          rhs_local(row0 + n_tor*(r-1) + k) = rhs_local(row0 + n_tor*(r-1) + k) + rhs_h(k)
        end do
      end do

      ! --- Matrix blocks of the row: entry ((r, k), (c, m)) of the block at (n_tor*(r-1)+k-1)*nvt + n_tor*(c-1)+m
      do b = 1, n_vd
        position = assembly_tables%block_position(b, a, ife)
        if (position < 1) cycle
        do c = 1, n_var
          do r = 1, n_var
            call plane_entry_block(n_var*(a-1) + r, n_var*(b-1) + c, 1, 1, filled, ts%ELM_p, ts%ELM_n, ts%ELM_k, &
                                   ts%ELM_kn, ts%ELM_pnn, fmode, blk)
            if (a == b .and. r == c .and. r <= n_frozen) blk(1, 1) = 1.d15
            do k = 1, n_tor
              do m = 1, n_tor
                ts%synch_buff((n_tor*(r-1) + k - 1)*nvt + n_tor*(c-1) + m) = blk(k, m)
              end do
            end do
          end do
        end do
        !$omp critical
        val(position : position + nvt*nvt - 1) = val(position : position + nvt*nvt - 1) + ts%synch_buff(1:nvt*nvt)
        !$omp end critical
      end do
    end do

    end associate

  end subroutine add_element_contribution
#endif


  !> keep_n0_const: the number of variables whose n = 0 component is frozen (the diagonal entries of its
  !! rows set to 1e15): all of them, with JECCD all but the last one (the ECCD current); 0 without
  !! keep_n0_const
  integer function frozen_n0_variables()
    use mod_parameters, only: n_var
    use phys_module,    only: keep_n0_const
    implicit none

    frozen_n0_variables = 0
    if (keep_n0_const) then
      frozen_n0_variables = n_var
#ifdef JECCD
      frozen_n0_variables = n_var - 1
#endif
    end if
  end function frozen_n0_variables


  !> Add the natural (sheath) boundary terms of one element to its plane matrix of kind p and right-hand side
  !! RHS_p (the terms have no toroidal derivative). Called for every element by the host path
  !! (add_element_contribution) and, on the GPU path, on the host for the elements of a batch (see
  !! open_boundary_terms_gpu). boundary_matrix_open only adds, and only to the rows and columns of the basis
  !! functions along a boundary side: direction(1:n_degrees_1d) at its two vertices. These (degree, vertex)
  !! pairs are flagged in touched if present.
  subroutine add_open_boundary_terms(element, ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
                                     R_xpoint, Z_xpoint, ELM_p, RHS_p, touched)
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
    real*8,                intent(inout) :: ELM_p(n_plane, n_vertex_max*n_degrees*n_var, n_vertex_max*n_degrees*n_var)
    real*8,                intent(inout) :: RHS_p(n_plane, n_vertex_max*n_degrees*n_var)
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
        call boundary_matrix_open(vertex, direction, element, nodes, &
                                  xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                                  ELM_p, RHS_p)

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
  use mod_boundary_matrix_open
  use mod_elt_matrix
  use mod_elt_matrix_fft
  use mod_elt_matrix_contract, only: n_kind, toroidal_dft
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
#ifdef USE_GPU
  real*8,              pointer      :: rhs_local(:)
#else
  real*8,              allocatable  :: rhs_local(:)
#endif 
  integer                           :: i, j, ib, ife, iv, inode, ielm, omp_tid
  integer                           :: index_min_loc, index_max_loc
  integer(kind=int_all)             :: i_nz
  integer                           :: my_ind_min, my_ind_max
#ifdef USE_GPU
  logical                           :: resize_matrix   !< the matrix structure has another number of entries
#else
  logical                           :: keep_arrays     !< the matrix arrays of the previous call are reused
#endif
  CHARACTER(LEN=128)                :: fname
  integer                           :: comm, ierr, counts
  real*8                            :: r8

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
  ! --- Not available in this matrix construction: stop instead of assembling a wrong matrix
  if (refinement) then
    ! (the constrained nodes of refined grids would need their basis change; refinement is not available)
    if (my_id == 0) write(*,*) 'ERROR: refined grids (refinement) are not supported by the matrix construction'
    stop
  end if
  if (a_mat%i_tor_max - a_mat%i_tor_min + 1 /= n_tor) then
    if (my_id == 0) write(*,*) 'ERROR: the matrix construction supports only the full toroidal matrix (i_tor_min=1, i_tor_max=n_tor)'
    stop
  end if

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

  ! --- Filled blocks of the plane matrices of a batch (kept between calls)
  if (allocated(filled_batch)) then
    if (size(filled_batch, 4) /= n_batch_elms_max) then
      !$omp target exit data map(delete: filled_batch)
      deallocate(filled_batch)
    end if
  end if
  if (.not. allocated(filled_batch)) then
    allocate(filled_batch(n_var, n_var, n_kind, n_batch_elms_max))
    !$omp target enter data map(alloc: filled_batch)
  end if

  ! --- Memory allocation on GPU
  ! --- (reallocated on request, and when the matrix structure was rebuilt with another number of entries:
  ! --- then the assembly tables are rebuilt as well)
  if (a_mat%allocated) then
    resize_matrix = .false.
    if (associated(a_mat%val)) resize_matrix = (size(a_mat%val, kind=int_all) /= a_mat%nnz)
    if (resize_matrix) assembly_tables%valid = .false.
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

  ! --- Assembly tables (block positions, matrix rows, axis basis changes): depend on the grid, the local
  ! --- elements and the matrix structure only; rebuilt when mod_gpu has invalidated them, for other local
  ! --- elements, and with the matrix pattern
  if (.not. assembly_tables%valid .or. assembly_tables%n_elms /= n_local_elms .or. .not. a_mat%pattern_valid) then
    call init_assembly_tables(a_mat, local_elms_grouped, n_local_elms)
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

  ! --- Assembly tables (axis basis changes; block positions, matrix rows): depend on the grid, the local
  ! --- elements and the matrix structure only; rebuilt when invalidated, for other local elements, and with
  ! --- the matrix pattern
  if (.not. assembly_tables%valid .or. assembly_tables%n_elms /= n_local_elms .or. .not. a_mat%pattern_valid) then
    call init_assembly_tables(a_mat, local_elms, n_local_elms)
    a_mat%pattern_valid = .false.
  end if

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

!===============================================================
! Contributions of the local elements to the local rows of the global matrix and right-hand side. The
! element matrices are not formed: their entries go to val and rhs_local directly.
!===============================================================
#ifndef USE_GPU
  ! --- CPU: one element per OpenMP thread at a time (add_element_contribution)
  !$omp parallel default(none) &
  !$omp   shared(n_local_elms, local_elms, element_list, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
  !$omp          R_xpoint, Z_xpoint, a_mat, rhs_local)                                                         &
  !$omp   private(ife, ielm, element, omp_tid)
# ifdef _OPENMP
  omp_tid = 1 + omp_get_thread_num()
# else
  omp_tid = 1
# endif

  !$omp do schedule(runtime)
  do ife = 1, n_local_elms
    ielm    = local_elms(ife)
    element = element_list%element(ielm)
    call add_element_contribution(element, ife, ielm, omp_tid, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, &
                                  R_xpoint, Z_xpoint, a_mat%val, a_mat%nnz, rhs_local, a_mat%ng)
  end do
  !$omp end do
  !$omp end parallel

#else
  ! --- GPU: one batch of elements at a time
  !$omp target data map(to: xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint)

  do ib = 1, n_batch
    if (group_size(ib) == 0) cycle

    ! --- Plane matrices of the model
    call element_matrix_fft(local_elms_grouped, n_batch_elms_max, group_size(ib), group_start_idx(ib), xpoint2, xcase2, &
      R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, gpu_struct%ELM_p, gpu_struct%ELM_n, gpu_struct%ELM_k,     &
      gpu_struct%ELM_kn, gpu_struct%ELM_pnn, gpu_struct%RHS_p, gpu_struct%RHS_k, filled_batch,                         &
      gpu_struct%eq_g, gpu_struct%eq_s, gpu_struct%eq_t, gpu_struct%eq_p, gpu_struct%eq_ss, gpu_struct%eq_st,          &
      gpu_struct%eq_tt, gpu_struct%delta_g, gpu_struct%delta_s, gpu_struct%delta_t)

    ! --- Sheath boundary conditions at the targets (no toroidal derivative: plane matrix of kind p)
    if (bc_natural_open) &
      call open_boundary_terms_gpu(gpu_struct%ELM_p, gpu_struct%RHS_p, filled_batch, n_batch_elms_max,           &
                                   local_elms_grouped, group_start_idx(ib), group_size(ib), xpoint2, xcase2,     &
                                   R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint)

    ! --- Basis change of the degrees of freedom of the axis nodes
    if (treat_axis) &
      call axis_basis_change_planes(group_size(ib), n_batch_elms_max, group_start_idx(ib), size(assembly_tables%axis_slot), &
                                    assembly_tables%axis_slot, size(assembly_tables%axis_vertex, 2),                     &
                                    assembly_tables%axis_basis, assembly_tables%axis_vertex, filled_batch,               &
                                    gpu_struct%ELM_p, gpu_struct%ELM_n, gpu_struct%ELM_k, gpu_struct%ELM_kn,             &
                                    gpu_struct%ELM_pnn, gpu_struct%RHS_p, gpu_struct%RHS_k)

    ! --- Fourier transform of the plane series, projection onto the toroidal harmonics and assembly
    call toroidal_dft(group_size(ib), n_batch_elms_max, filled_batch, gpu_struct%ELM_p, gpu_struct%ELM_n,           &
                      gpu_struct%ELM_k, gpu_struct%ELM_kn, gpu_struct%ELM_pnn, gpu_struct%RHS_p, gpu_struct%RHS_k)
    call assemble_plane_matrices_gpu(a_mat%val, a_mat%nnz, rhs_local, a_mat%ng, gpu_struct%ELM_p, gpu_struct%ELM_n, &
                                     gpu_struct%ELM_k, gpu_struct%ELM_kn, gpu_struct%ELM_pnn, gpu_struct%RHS_p,     &
                                     gpu_struct%RHS_k, filled_batch, n_batch_elms_max, group_start_idx(ib),         &
                                     group_size(ib), n_local_elms, assembly_tables%block_position,                  &
                                     assembly_tables%row_index)
  enddo !< n_batch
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
!> Sheath boundary terms of the elements of a batch, added to the plane matrices of kind p (ELM_p, RHS_p;
!! the terms have no toroidal derivative). boundary_matrix_open is a host routine, and it adds only to a
!! small block of the plane matrix: the rows and columns of the basis functions along the boundary sides
!! (see add_open_boundary_terms). The terms of an element are computed on the host into a work plane matrix
!! that is zero elsewhere; the touched block (same rows and columns, all variables, every plane) and the
!! right-hand side entries are packed and reset in the work matrix. The packed blocks of the batch are
!! copied to the device in one transfer and added by one kernel (more if bnd_values_max values are
!! exceeded), which also marks the blocks of kind p of these elements as filled.
subroutine open_boundary_terms_gpu(ELM_p, RHS_p, filled, max_batch_size, local_elms_grouped, batch_start, &
                                   n_batch_elms, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd,      &
                                   R_xpoint, Z_xpoint)
  use mod_parameters,          only: n_var
  use nodes_elements,          only: element_list, node_list
  use mod_elt_matrix_contract, only: n_kind
  implicit none

  integer, parameter :: nb = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix

  integer,                        intent(in)    :: max_batch_size
  real*8,                         intent(inout) :: ELM_p(n_plane, nb, nb, max_batch_size)
  real*8,                         intent(inout) :: RHS_p(n_plane, nb, max_batch_size)
  logical,                        intent(inout) :: filled(n_var, n_var, n_kind, max_batch_size)
  integer, dimension(:), pointer                :: local_elms_grouped
  integer,                        intent(in)    :: batch_start, n_batch_elms
  logical,                        intent(in)    :: xpoint2
  integer,                        intent(in)    :: xcase2
  real*8,                         intent(in)    :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)

  logical :: touched(n_degrees, n_vertex_max)
  integer :: rows(nb)
  integer :: ife, ielm, iv, io, j, m, r, c, n_bnd, n_values, n_elm_values

  call prepare_open_boundary_buffers(nb, max_batch_size)

  n_bnd    = 0
  n_values = 0
  do ife = 1, n_batch_elms
    ielm = local_elms_grouped(batch_start + ife)

    touched = .false.
    call add_open_boundary_terms(element_list%element(ielm), ielm, node_list, xpoint2, xcase2, R_axis, Z_axis, &
                                 psi_axis, psi_bnd, R_xpoint, Z_xpoint, bnd_work_elm, bnd_work_rhs, touched)
    if (.not. any(touched)) cycle   ! no boundary side

    ! --- Plane-matrix rows of the touched (vertex, degree) pairs, all variables of each
    m = 0
    do iv = 1, n_vertex_max
      do io = 1, n_degrees
        if (.not. touched(io, iv)) cycle
        do j = 1, n_var
          m = m + 1
          rows(m) = n_var*((iv-1)*n_degrees + io - 1) + j
        end do
      end do
    end do

    ! --- Pack the block and the right-hand side entries (n_plane values each), reset them in the work matrix
    n_elm_values = n_plane*m*(m+1)
    if (n_bnd > 0 .and. n_values + n_elm_values > bnd_values_max) then
      call add_open_boundary_blocks(ELM_p, RHS_p, filled, max_batch_size, n_bnd, n_values)
      n_bnd    = 0
      n_values = 0
    end if
    call reserve_open_boundary_values(n_values + n_elm_values)

    n_bnd = n_bnd + 1
    bnd_index(bnd_ife,    n_bnd) = ife
    bnd_index(bnd_size,   n_bnd) = m
    bnd_index(bnd_offset, n_bnd) = n_values
    bnd_index(bnd_dof0+1:bnd_dof0+m, n_bnd) = rows(1:m)
    do c = 1, m
      do r = 1, m
        bnd_values(n_values + n_plane*((c-1)*m + r - 1) + 1 : n_values + n_plane*((c-1)*m + r)) = &
          bnd_work_elm(:, rows(r), rows(c))
        bnd_work_elm(:, rows(r), rows(c)) = 0.d0
      end do
    end do
    do r = 1, m
      bnd_values(n_values + n_plane*(m*m + r - 1) + 1 : n_values + n_plane*(m*m + r)) = bnd_work_rhs(:, rows(r))
      bnd_work_rhs(:, rows(r)) = 0.d0
    end do
    n_values = n_values + n_elm_values

#ifdef GPU_DEBUG
    ! (terms outside the touched block would be lost)
    if (any(bnd_work_elm /= 0.d0) .or. any(bnd_work_rhs /= 0.d0)) then
      write(*,*) 'ERROR: open_boundary_terms_gpu: boundary terms outside the rows/columns of the side, element ', ielm
      stop
    end if
#endif
  end do

  if (n_bnd > 0) call add_open_boundary_blocks(ELM_p, RHS_p, filled, max_batch_size, n_bnd, n_values)

end subroutine open_boundary_terms_gpu


!> Buffers of open_boundary_terms_gpu, allocated on first use: the work plane matrix and right-hand side
!! (zeroed once) and bnd_index for max_batch_size boundary elements (host and device)
subroutine prepare_open_boundary_buffers(nb, max_batch_size)
  implicit none
  integer, intent(in) :: nb, max_batch_size

  if (.not. allocated(bnd_work_elm)) then
    allocate(bnd_work_elm(n_plane, nb, nb), bnd_work_rhs(n_plane, nb))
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
    allocate(bnd_index(bnd_dof0 + nb, max_batch_size))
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
subroutine add_open_boundary_blocks(ELM_p, RHS_p, filled, max_batch_size, n_bnd, n_values)
  use mod_parameters,          only: n_var
  use mod_elt_matrix_contract, only: n_kind
  implicit none

  integer, parameter :: nb = n_vertex_max*n_degrees*n_var

  integer, intent(in)    :: max_batch_size, n_bnd, n_values
  real*8,  intent(inout) :: ELM_p(n_plane, nb, nb, max_batch_size), RHS_p(n_plane, nb, max_batch_size)
  logical, intent(inout) :: filled(n_var, n_var, n_kind, max_batch_size)

  !$omp target update to(bnd_index(:, 1:n_bnd), bnd_values(1:n_values))
  call open_boundary_blocks_kernel(ELM_p, RHS_p, filled, max_batch_size, size(bnd_index, 1), n_bnd, bnd_index, &
                                   n_values, bnd_values, maxval(bnd_index(bnd_size, 1:n_bnd)))

end subroutine add_open_boundary_blocks


!> Device kernel of add_open_boundary_blocks: ELM_p(:, rows, rows, ife) += block and RHS_p(:, rows, ife) +=
!! right-hand side for every packed boundary element (layout: see bnd_index), and the blocks of kind p of
!! these elements are marked filled. One flat parallel loop over (element, value k): k <= m*m is block
!! entry (r, c) with k = (c-1)*m + r, the next m are the right-hand side; each holds n_plane plane values.
!! (Not a nested parallel loop per element: a nested loop whose bounds are per-team values is executed
!! incompletely by ifx 2023, on the device and in host fallback.)
subroutine open_boundary_blocks_kernel(ELM_p, RHS_p, filled, max_batch_size, n_index, n_bnd, bnd_idx, n_values, &
                                       values, m_max)
  use mod_parameters,          only: n_var
  use mod_elt_matrix_contract, only: n_kind
  implicit none

  integer, parameter :: nb = n_vertex_max*n_degrees*n_var

  integer, intent(in)    :: max_batch_size, n_index, n_bnd, n_values
  real*8,  intent(inout) :: ELM_p(n_plane, nb, nb, max_batch_size), RHS_p(n_plane, nb, max_batch_size)
  logical, intent(inout) :: filled(n_var, n_var, n_kind, max_batch_size)
  integer, intent(in)    :: bnd_idx(n_index, n_bnd)
  real*8,  intent(in)    :: values(n_values)
  integer, intent(in)    :: m_max                  !< largest block size m of the packed elements

  integer :: e, k, ife, m, offset, r, c, mp

  !$omp target teams distribute parallel do collapse(2) private(ife, m, offset, r, c, mp)
  do e = 1, n_bnd
    do k = 1, m_max*(m_max+1)
      m = bnd_idx(bnd_size, e)
      if (k > m*(m+1)) cycle
      ife    = bnd_idx(bnd_ife, e)
      offset = bnd_idx(bnd_offset, e) + n_plane*(k-1)
      if (k <= m*m) then
        c = (k-1)/m + 1
        r = k - (c-1)*m
        do mp = 1, n_plane
          ELM_p(mp, bnd_idx(bnd_dof0+r, e), bnd_idx(bnd_dof0+c, e), ife) = &
            ELM_p(mp, bnd_idx(bnd_dof0+r, e), bnd_idx(bnd_dof0+c, e), ife) + values(offset + mp)
        end do
      else
        r = k - m*m
        do mp = 1, n_plane
          RHS_p(mp, bnd_idx(bnd_dof0+r, e), ife) = RHS_p(mp, bnd_idx(bnd_dof0+r, e), ife) + values(offset + mp)
        end do
      end if
    end do
  end do
  !$omp end target teams distribute parallel do

  !$omp target teams distribute parallel do collapse(3)
  do e = 1, n_bnd
    do c = 1, n_var
      do r = 1, n_var
        filled(r, c, 1, bnd_idx(bnd_ife, e)) = .true.
      end do
    end do
  end do
  !$omp end target teams distribute parallel do

end subroutine open_boundary_blocks_kernel


!> Projection onto the toroidal harmonics and assembly of the plane matrices of one batch, after their
!! Fourier transform (toroidal_dft), into the local rows of the global matrix and right-hand side
!! (device). The element matrices are not formed: one thread per entry (i, j) of the plane matrices of an
!! element adds its n_tor x n_tor harmonic block (plane_entry_block; keep_n0_const: the n = 0 diagonal
!! entries 1e15) to the (vertex, degree) block of val given by the assembly tables (position 0: not
!! assembled), one thread per right-hand side entry i its n_tor harmonics (plane_entry_rhs; row index 0:
!! not a local row). Entries without a filled kind add nothing and are skipped. Only val and rhs_local are
!! written (irn and jcn: set_matrix_pattern). Elements of one batch may share rows (unless the batch is a
!! colour), so the sums are atomic.
subroutine assemble_plane_matrices_gpu(val, nnz, rhs_local, ng, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, RHS_p, RHS_k, &
                                       filled, max_batch_size, batch_start, n_batch_elms, n_elms, block_position,  &
                                       row_index)
  use mod_parameters,          only: n_var
  use mod_integer_types
  use mod_elt_matrix_contract, only: n_kind, harmonic_mode_numbers, plane_entry_block, plane_entry_rhs
  implicit none

  integer, parameter :: nvt  = n_var*n_tor                 !< unknowns per vertex and degree (all harmonics)
  integer, parameter :: n_vd = n_vertex_max*n_degrees      !< (vertex, degree) blocks per element
  integer, parameter :: nb   = n_vd*n_var                  !< rows of a plane matrix

  integer(kind=int_all), intent(in)    :: nnz, ng
  real*8,                intent(inout) :: val(nnz), rhs_local(ng)
  integer,               intent(in)    :: max_batch_size, batch_start, n_batch_elms, n_elms
  real*8,                intent(in)    :: ELM_p  (n_plane, nb, nb, max_batch_size)
  real*8,                intent(in)    :: ELM_n  (n_plane, nb, nb, max_batch_size)
  real*8,                intent(in)    :: ELM_k  (n_plane, nb, nb, max_batch_size)
  real*8,                intent(in)    :: ELM_kn (n_plane, nb, nb, max_batch_size)
  real*8,                intent(in)    :: ELM_pnn(n_plane, nb, nb, max_batch_size)
  real*8,                intent(in)    :: RHS_p  (n_plane, nb, max_batch_size)
  real*8,                intent(in)    :: RHS_k  (n_plane, nb, max_batch_size)
  logical,               intent(in)    :: filled (n_var, n_var, n_kind, max_batch_size)
  integer(kind=int_all), intent(in)    :: block_position(n_vd, n_vd, n_elms)
  integer,               intent(in)    :: row_index(n_vd, n_elms)

  real*8                :: fmode((n_tor+1)/2), blk(n_tor, n_tor), rhs_h(n_tor)
  integer               :: ife, i, j, a, b, r, c, k, m, n_frozen
  integer(kind=int_all) :: position, row0

  call harmonic_mode_numbers(fmode)
  n_frozen = frozen_n0_variables()

  !$omp target data map(to: fmode)

  ! --- Matrix: one thread per plane-matrix entry (i, j) = ((a, r), (b, c)) of an element
  !$omp target teams distribute parallel do collapse(3) private(a, b, r, c, k, m, position, blk)
  do ife = 1, n_batch_elms
    do j = 1, nb
      do i = 1, nb
        a = (i-1)/n_var + 1
        r = i - n_var*(a-1)
        b = (j-1)/n_var + 1
        c = j - n_var*(b-1)
        position = block_position(b, a, batch_start + ife)
        if (position < 1) cycle
        if (.not. (filled(r, c, 1, ife) .or. filled(r, c, 2, ife) .or. filled(r, c, 3, ife) .or.      &
                   filled(r, c, 4, ife) .or. filled(r, c, 5, ife) .or. (i == j .and. r <= n_frozen))) cycle
        call plane_entry_block(i, j, ife, max_batch_size, filled, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, fmode, blk)
        if (i == j .and. r <= n_frozen) blk(1, 1) = 1.d15
        do k = 1, n_tor
          do m = 1, n_tor
            !$omp atomic update
            val(position + (n_tor*(r-1) + k - 1)*nvt + n_tor*(c-1) + m - 1) = &
              val(position + (n_tor*(r-1) + k - 1)*nvt + n_tor*(c-1) + m - 1) + blk(k, m)
          end do
        end do
      end do
    end do
  end do
  !$omp end target teams distribute parallel do

  ! --- Right-hand side: one thread per plane right-hand side entry i = (a, r) of an element
  !$omp target teams distribute parallel do collapse(2) private(a, r, k, row0, rhs_h)
  do ife = 1, n_batch_elms
    do i = 1, nb
      a = (i-1)/n_var + 1
      r = i - n_var*(a-1)
      if (row_index(a, batch_start + ife) == 0) cycle
      row0 = int(nvt, int_all) * (row_index(a, batch_start + ife) - 1)
      call plane_entry_rhs(i, ife, max_batch_size, RHS_p, RHS_k, fmode, rhs_h)
      do k = 1, n_tor
        !$omp atomic update
        rhs_local(row0 + n_tor*(r-1) + k) = rhs_local(row0 + n_tor*(r-1) + k) + rhs_h(k)
      end do
    end do
  end do
  !$omp end target teams distribute parallel do

  !$omp end target data

end subroutine assemble_plane_matrices_gpu
#endif


!> Build the assembly tables (type_assembly_tables) for the local elements, numbered as in
!! local_elms_grouped (on the host path local_elms), and on the GPU path copy them to the device: the
!! position in val of every (vertex, degree) block of an element, the matrix index of its rows, and with
!! treat_axis the basis changes of the axis elements (init_axis_basis). The nodes of an element are its
!! vertices (refined grids are not supported, see construct_matrix).
subroutine init_assembly_tables(a_mat, local_elms_grouped, n_local_elms)
  use data_structure
  use nodes_elements,     only: element_list, node_list
  use phys_module,        only: treat_axis
  use mod_locate_irn_jcn, only: locate_irn_jcn
  use mod_axis_treatment, only: init_axis_basis
  implicit none

  integer, parameter :: n_vd = n_vertex_max*n_degrees   !< (vertex, degree) blocks per element

  type(type_SP_MATRIX)                       :: a_mat
  integer, dimension(:), pointer             :: local_elms_grouped
  integer,                        intent(in) :: n_local_elms

  integer               :: node_out(n_vertex_max)
  integer               :: k, ielm, iv, io, jv, jo, a, b, index_node1, index_node2
  integer(kind=int_all) :: position

  call del_assembly_tables(assembly_tables)
  allocate(assembly_tables%block_position(n_vd, n_vd, n_local_elms), assembly_tables%row_index(n_vd, n_local_elms))
  assembly_tables%block_position = 0
  assembly_tables%row_index      = 0

  do k = 1, n_local_elms
    ielm = local_elms_grouped(k)
    node_out(:) = element_list%element(ielm)%vertex(:)

    do iv = 1, n_vertex_max
      do io = 1, n_degrees
        a = (iv-1)*n_degrees + io
        index_node1 = node_list%node(node_out(iv))%index(io)
        if (index_node1 < a_mat%my_ind_min .or. index_node1 > a_mat%my_ind_max) cycle
        assembly_tables%row_index(a, k) = index_node1
        do jv = 1, n_vertex_max
          do jo = 1, n_degrees
            b = (jv-1)*n_degrees + jo
            index_node2 = node_list%node(node_out(jv))%index(jo)
            ! (position 0 if the block is not in the matrix structure, see locate_irn_jcn)
            call locate_irn_jcn(index_node1, index_node2, a_mat%my_ind_min, a_mat%my_ind_max, position, a_mat)
            assembly_tables%block_position(b, a, k) = position
          end do
        end do
      end do
    end do
  end do
#ifdef USE_GPU
  !$omp target enter data map(to: assembly_tables%block_position, assembly_tables%row_index)
#endif

  if (treat_axis) call init_axis_basis(local_elms_grouped, n_local_elms, assembly_tables)

  assembly_tables%n_elms = n_local_elms
  assembly_tables%valid  = .true.

end subroutine init_assembly_tables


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
