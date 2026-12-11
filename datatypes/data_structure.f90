!> Definitions of derived data types for grid nodes and elements, boundary nodes and elements,
!! and flux surface elements, as well as the shattered pellets
module data_structure
#include "mod_parameters.h"
  use mod_parameters
  use mod_integer_types
  use tr_module
  use gauss
  use ISO_C_BINDING, ONLY : C_INT, C_DOUBLE
  use mod_sparse_matrix, only: type_SP_MATRIX
  implicit none

  type type_node                                  !< type definition of a node (i.e. a vertex)
  
  real*8     :: x(n_coord_tor,n_degrees,n_dim)        !< x,y,z coordinates of points and additional nodal geometry
  real*8, dimension(:,:,:), allocatable  :: values   !< Variable values and derivatives
  real*8, dimension(:,:,:), allocatable  :: deltas   !< Change of variable values and derivatives in last timestep
#if STELLARATOR_MODEL
    real*8     :: r_tor_eq(n_degrees)                     !< radial coordinate from GVEC (square root of normalised toroidal flux)
#if JOREK_MODEL == 180
    real*8     :: pressure(n_degrees)                     !< scalar pressure from GVEC
    real*8     :: j_field(n_coord_tor,n_degrees,n_dim+1)  !< current density R, Z, phi components from GVEC
    real*8     :: b_field(n_coord_tor,n_degrees,n_dim+1)  !< magnetic field  R, Z, phi components from GVEC
#endif
#ifndef USE_DOMM
#ifdef USE_EXT_FIELD
    real*8     :: b_vac_field(n_coord_tor,n_degrees,n_dim+1)  !< vacuum magnetic field  R, Z, phi components from gvec2jorek file
#else
    real*8     :: chi_correction(n_coord_tor,n_degrees)       !< correction to the vacuum magnetic field
#endif
#endif 
    real*8     :: j_source(n_tor,n_degrees)               !< Current source in a stellarator
#elif fullmhd
    real*8     :: psi_eq(n_degrees)               !< equilibrium flux at the nodes
    real*8     :: Fprof_eq(n_degrees)             !< equilibrium profile R*B_phi at the nodes
#elif altcs
    real*8     :: psi_eq(n_degrees)               !< equilibrium flux at the nodes
#endif
    integer    :: index(n_degrees)                !< index in the main matrix
    integer    :: boundary                        !< = 1, 2 or 3 for boundary nodes.
                                                !< For wall-aligned grids, check routine update_boundary_types_final
                                                !< in grids/grid_utils/update_boundary_types.f90
    integer    :: boundary_index                  !< index of the boundary node 
    logical    :: axis_node                       !< Flag nodes that are on the axis (and can/need-to-be be stabilised)
    integer    :: axis_dof                        !< which dof to enforce to zero
    integer    :: parents(2)                      !< Parent nodes (used if node is constrained)"refinement"
    integer    :: parent_elem                     !< which element do parent nodes belong to ? "refinement"
    real*8     :: ref_lambda, ref_mu              !< Local coordinates of node inside the parent element. "refinement"
    logical    :: constrained                     !< Constrained node or not..."refinement"
  
  end type type_node

  type type_node_list_SoA !< type definition of a node (i.e. a vertex) in Structure of Arrays format
    integer                                    :: n_nodes  !< number of nodes in the list
    real*8, dimension(:,:,:,:), allocatable    :: x        !< x,y,z coordinates of points and additional nodal geometry
    real*8, dimension(:,:,:,:), allocatable    :: values   !< Variable values and derivatives (contiguous)
    real*8, dimension(:,:,:,:), allocatable    :: deltas   !< Change of variable values and derivatives in last timestep (contiguous)
    integer, dimension(:,:), allocatable       :: index    !< (n_degrees, n_nodes) index in the main matrix
  end type type_node_list_SoA

  type type_node_list                                                        !< type definition of a list of nodes
    integer                                       :: n_nodes                 !< the number of nodes in the list
    integer                                       :: n_dof                   !< the total number of degrees of freedom
    integer                                       :: n_values                !< the number of fields stored at each node
    type (type_node), dimension(:), allocatable   :: node                    !< an allocatable list of nodes
    
  end type type_node_list

  !===
  ! Datatype used for the element coloring routine
  !===
  type type_index_colors
    integer                            :: n_colors = 0
    integer, dimension(:), pointer :: colors => Null()
  end type type_index_colors
   
  type type_element                               !< type definition for one elements
    integer :: vertex(n_vertex_max)               !< nodes of the corners
    integer :: neighbours(n_vertex_max)           !< neighbouring elements
    real*8  :: size(n_vertex_max,n_degrees)       !< size of vectors at each vertex of the element
    integer :: father                             !< index of father element (0 if no father)"refinement"
    integer :: n_sons                             !< Number of sons elements"refinement"
    integer :: n_gen                              !< Generation rank of the element"refinement"
    integer :: sons(4)                            !< Sons of the element (=0 if no son)"refinement"
    integer :: contain_node(5)                    !< nodes belonging to the element"refinement"
    integer :: nref                               !< How the element has been refined (if so)"refinement"
#if STELLARATOR_MODEL
    real*8,dimension(:,:,:,:,:,:),allocatable :: chi       !< Vacuum field potential chi on Gaussian points
#endif
    integer :: color                              !< Color of the element (locally relevant)
  end type type_element

  type type_element_list_SoA !< type definition for one elements in Structure of Arrays format
    integer :: n_elements                         !< number of elements in the list
    integer, dimension(:,:), allocatable :: vertex               !< nodes of the corners
    integer, dimension(:,:), allocatable :: neighbours           !< neighbouring elements
    real*8, dimension(:,:,:), allocatable :: size               !< size of vectors at each vertex of the element
    integer, dimension(:), allocatable :: n_sons                 !< number of son elements ("refinement")
  end type type_element_list_SoA

  type type_element_list                          !< type definition for a list of elements
    integer :: n_elements                         !< number of elements in the list
    type (type_element) :: element(n_elements_max)!< list of elements
  end type type_element_list

  type type_bnd_element                           !< type definition for one boundary element (1D element)
    integer :: vertex(2)                          !< indices of the nodes of the corners in the node list
    integer :: bnd_vertex(2)                      !< indices of the nodes of the corners in the boundary node list
    integer :: direction(2,2)                     !< indicates which direction of the nodes is along the boundary (2 or 3)
    integer :: element                            !< boundary element is part of this element
    integer :: side                               !< boundary element corresponds to this side of the originating element
    real*8  :: size(2,2)                          !< size of vectors at each vertex of the element : size(vertex,order)
  end type type_bnd_element

  type type_bnd_element_list                      !< type definition for a list of boundary elements
    integer :: n_bnd_elements                     !< number of boundary elements in the list
    type (type_bnd_element) :: bnd_element(n_boundary_max) !< list of boundary elements
  end type type_bnd_element_list
  
  type type_bnd_node                              !< type definition for one boundary node
    integer :: index_jorek                        !< index of the node in the node_list
    integer :: index_starwall(2)                  !< index of the node in STARWALL numbering
    integer :: n_dof                              !< total number of degrees of freedom for this boundary node
    integer :: direction(2)                       !< which direction is along the boundary?
  end type type_bnd_node
  
  type type_bnd_node_list                         !< type definition for a list of boundary nodes
    integer :: n_bnd_nodes                        !< number of boundary nodes
    type (type_bnd_node) :: bnd_node(n_boundary_max)    !< list of the boundary nodes
  end type type_bnd_node_list

  type type_surface                               !< type definition for a fluxsurface (in 2D)
    integer :: flag                           	  !< Flag surface if you want (used for wall-grid)
    real*8  :: psi                           	  !< psi-value of the surface
    integer :: n_pieces                           !< total number of pieces (each piece is a 3rd order polynomial)
    integer :: n_parts                            !< number of surface parts (eg. one core surf + on private surf)
    integer :: parts_index(10)                    !< index of the first piece of each surface part (assuming 10 parts max)
    integer :: elm(n_pieces_max)                  !< element containg the current piece
    real*8  :: s(4,n_pieces_max), t(4,n_pieces_max)     !< 4 variables per line piece of the flux surface
   end type type_surface

  type  type_surface_list                         !< type definition for a list of surfaces
    integer                         :: n_psi      !< the number of surfaces
    real*8,allocatable              :: psi_values(:)    !< the values of the poloidal flux at the surfaces
    type (type_surface),allocatable :: flux_surfaces(:) !< the list of surfaces
  end type type_surface_list

  TYPE type_thread_buffer
     real*8, dimension (:,:,:,:), allocatable :: ELM_p
     real*8, dimension (:,:,:,:), allocatable:: ELM_n
     real*8, dimension (:,:,:,:), allocatable:: ELM_k
     real*8, dimension (:,:,:,:), allocatable:: ELM_kn
     real*8, dimension (:,:,:,:), allocatable:: ELM_pnn
     real*8, dimension (:,:,:)  , allocatable:: RHS_p
     real*8, dimension (:,:,:)  , allocatable:: RHS_k
     real*8, dimension (:,:,:)  , allocatable :: ELM
     real*8, dimension (:,:,:)  , allocatable :: ELM2
     real*8, dimension (:,:)    , allocatable :: RHS
     real*8, dimension (:,:)    , allocatable :: RHS2

     real*8, dimension(:,:,:,:,:) , allocatable :: eq_g, eq_s, eq_t
     real*8, dimension(:,:,:,:,:) , allocatable :: eq_p, eq_pp
     real*8, dimension(:,:,:,:,:) , allocatable :: eq_ss, eq_st, eq_tt   
     real*8, dimension(:,:,:,:,:) , allocatable :: delta_g, delta_s, delta_t
     real*8, dimension(:,:,:,:) , allocatable   :: eq_sp, eq_tp !TODO: Warning: Out of date with the current GPU implementation
     real*8, dimension(:,:,:,:) , allocatable   :: delta_p

     real*8, dimension(:), allocatable  :: synch_buff
  END TYPE type_thread_buffer

  TYPE type_gpu_buffer
    logical                              :: allocated = .false.
    integer                              :: n_batch_elms = 0  !< number of elements per batch the buffers hold
    real*8, dimension (:,:,:,:), pointer :: ELM_p
    real*8, dimension (:,:,:,:), pointer:: ELM_n
    real*8, dimension (:,:,:,:), pointer:: ELM_k
    real*8, dimension (:,:,:,:), pointer:: ELM_kn
    real*8, dimension (:,:,:,:), pointer:: ELM_pnn
    real*8, dimension (:,:,:)  , pointer:: RHS_p
    real*8, dimension (:,:,:)  , pointer:: RHS_k
    real*8, dimension (:,:,:)  , pointer :: ELM
    real*8, dimension (:,:,:)  , pointer :: ELM2
    real*8, dimension (:,:)    , pointer :: RHS
    real*8, dimension (:,:)    , pointer :: RHS2

    real*8, dimension(:,:,:,:,:) , pointer :: eq_g, eq_s, eq_t
    real*8, dimension(:,:,:,:,:) , pointer :: eq_p, eq_pp
    real*8, dimension(:,:,:,:,:) , pointer:: eq_ss, eq_st, eq_tt   
    real*8, dimension(:,:,:,:,:) , pointer :: delta_g, delta_s, delta_t

    real*8, dimension(:, :), pointer  :: synch_buff !> Only nessecary when coloring is false

    real*8, dimension(:), pointer :: rhs_local => null()  !< right-hand side of the local matrix rows (construct_matrix)
  END TYPE type_gpu_buffer

  !> Tables of the matrix assembly (construct_matrix) that depend only on the grid, the local elements and
  !! the matrix structure. construct_matrix builds them on the host when they are not valid or the matrix
  !! structure is new, and on the GPU path keeps them on the device; mod_gpu invalidates them whenever the
  !! grid or the matrix structure is (re)initialised on the device. Local elements are numbered by their
  !! position in local_elms_grouped (on the host path the same as local_elms).
  type type_assembly_tables
    logical :: valid  = .false.
    integer :: n_elms = 0          !< number of local elements
    !> Position in a_mat%val of the block (row: vertex and degree, column: vertex and degree) of each local
    !! element, indexed (column, row, element) with (vertex, degree) -> (vertex-1)*n_degrees + degree;
    !! 0 = not assembled (row not local, element refined further, block not in the matrix structure)
    integer(kind=int_all), dimension(:,:,:), allocatable :: block_position
    !> Matrix index (node%index) of the row (vertex, degree) of each local element, 0 = not assembled
    integer,               dimension(:,:),   allocatable :: row_index
    !> treat_axis: slot of each local element in axis_basis, 0 = element without an axis node
    integer,               dimension(:),     allocatable :: axis_slot
    !> treat_axis: (n_degrees, n_degrees, vertex, slot) basis change of the degrees of freedom of the
    !! vertices of the axis elements (Ptrans of transform_basis_for_axis_element)
    real*8,                dimension(:,:,:,:), allocatable :: axis_basis
    !> treat_axis: (vertex, slot) whether the basis change of the vertex differs from the identity
    logical,               dimension(:,:),   allocatable :: axis_vertex
  end type type_assembly_tables


  !> One shard of a shattered pellet (or the complete pellet if unshattered)
  type type_SPI
    real*8  :: spi_R                 !< R coordinate of shard (m)
    real*8  :: spi_Z                 !< Z coordinate of shard (m)
    real*8  :: spi_phi               !< Phi coordinate of shard (radian)
    real*8  :: spi_phi_init          !< The initial phi coordinate of shard (radian) for trajectory calculation.
    real*8  :: spi_Vel_R             !< Velocity in R direction (m/s)
    real*8  :: spi_Vel_Z             !< Velocity in Z direction (m/s)
    real*8  :: spi_Vel_RxZ           !< Velocity in RxZ direction (m/s)
    real*8  :: spi_radius            !< Shard radius (assuming spherical shard) (m)
    real*8  :: spi_abl               !< Shard ablation rate (atom/s)
    real*8  :: spi_species           !< Fraction of impurity atoms relative to the total number of atoms (model501)
                                     !! 0.: pure background species
                                     !! 1.: pure impurity shard
    real*8  :: spi_vol               !< Numerically integrated volume of the gas source at the shard position
    real*8  :: spi_psi               !< Psi value at the shard position
    real*8  :: spi_grad_psi          !< Value of grad(Psi)=sqrt(PSI_R * PSI_R + PSI_Z * PSI_Z) at the shard position

    real*8  :: spi_vol_drift         !< Numerically integrated volume of the gas source depositing at the post-drift position
    real*8  :: spi_psi_drift         !< Psi value at the post-drift deposition position
    real*8  :: spi_grad_psi_drift    !< Value of grad(Psi)=sqrt(PSI_R * PSI_R + PSI_Z * PSI_Z) at the post-drift deposition position
    integer :: plasmoid_in_domain    !< Flag representing whether (post-teleportation) plasmoids are in computational domain
                                     !! this is only relevant if drift_distance /= 0
  end type type_SPI
  
  !> RHS vector type
  type type_RHS
    real(kind=8), dimension(:), pointer :: val => Null()
    integer(kind=int_all)               :: n                    !< vector length
    integer                             :: nrhs = 1             !< number of right hand sides, used only when %.projection. is set to .true. in the associated SP_SOLVER object
    logical                             :: allocated = .false.
    logical                             :: reallocate = .false. !< flag to indicate whether the RHS vector needs to be reallocated at every timestep
  end type type_RHS  
  
  !> Preconditioner type  
  type type_PRECOND
    type(type_SP_MATRIX)                         :: mat                           !< PC matrix structure
    type(type_RHS)                               :: rhs                           !< PC rhs structure
    
    integer                                      :: n_mode_families               !< number of mode families (input)
    integer, dimension(:), pointer               :: modes_per_family => Null()    !< number of toroidal modes per mode family (input)    
    integer, dimension(:), pointer               :: ranks_per_family => Null()    !< number of MPI tasks per mode family (input)
    logical                                      :: autodistribute_modes          !< if true - use single mode par family (input)
    logical                                      :: autodistribute_ranks          !< if true - distribute MPI ranks equally between mode families (input)
    integer(kind=int_all), dimension(:), pointer :: row_index => Null()           !< Row indices of local mode family in global RHS
    real(kind=8)                                 :: row_factor                    !< Multiplying factor of current mode family in global RHS           

    integer                                      :: family_id                     !< family id (MPI private)
    integer                                      :: mode_set_n                    !< number of modes in current mode family    
    integer, dimension(:), pointer               :: mode_set => Null()            !< toroidal modes in current mode family
    integer, dimension(:,:), pointer             :: mode_families_ranks => Null() !< MPI ranks which belong to each mode family
    integer, dimension(:,:), pointer             :: mode_families_modes => Null() !< Toroidal modes which belong to each mode family
    
    integer, dimension(:), pointer               :: rank_range => Null()          !< range of MPI ranks which belong to mode families
    integer                                      :: my_id, n_mpi, comm    
    integer                                      :: my_id_n, n_mpi_n, MPI_COMM_N
    integer                                      :: my_id_master, n_masters, MPI_COMM_MASTER, MPI_COMM_TRANS, MPI_GROUP_WORLD, MPI_GROUP_MASTER
! the following variables are used in PC distribution (they are set only once to save computation time)
    integer, dimension(:,:), pointer             :: send_counts => Null()         !< number of entries sent to each other MPI ranks (PC distribution)
    integer, dimension(:,:), pointer             :: recv_counts => Null()         !< number of entries received from each other MPI ranks (PC distribution)
    integer, dimension(:,:), pointer             :: send_disp => Null()           !< send dispalcements for mpi_alltoallv (PC distribution)
    integer, dimension(:,:), pointer             :: splt_disp => Null()           !< receive displacement for split communication
    integer(kind=int_all), dimension(:,:), pointer :: recv_disp => Null()           !< receive dispalcements for mpi_alltoallv (PC distribution)
    integer(kind=int_all), dimension(:), pointer :: istart => Null()              !< start-index for split communication
    integer(kind=int_all), dimension(:), pointer :: ifinish => Null()             !< end-index for split communication
    integer                                      :: nsplit                        !< number of communication splits
    integer(kind=int_all), dimension(:), pointer :: n_per_rank => Null()          !< min number of rows/cols per MPI rank for each family
! the pattern of the PC matrix is distributed once; while it is valid an update only distributes the values
    integer(kind=int_all), dimension(:), pointer :: send_index => Null()          !< entries of the global matrix sent to the PC matrices, in the order they are sent (PC distribution)
    integer(kind=int_all), dimension(:), pointer :: send_start => Null()          !< position in send_index before the first entry of each communication split
    integer(kind=int_all)                        :: nnz_pattern = -1              !< local entries of the global matrix the pattern was distributed for
    logical                                      :: pattern_valid = .false.       !< irn and jcn of the PC matrix hold its pattern
    logical                                      :: send_index_on_device = .false. !< send_index is mapped to the device

    logical                                      :: initialized = .false.
    logical                                      :: structured = .false.          !< flag indicating the allocation of PC matrix structure
    integer(kind=int_all)                        :: n_glob                        !< global number of unknowns
    
#ifdef DIRECT_CONSTRUCTION
    integer, dimension(:), pointer               :: local_elms => null()
    integer                                      :: n_local_elms
#endif    
  end type type_PRECOND

  integer                                         , public :: nbthreads
  TYPE(type_thread_buffer), dimension(:), pointer  ,public :: thread_struct => NULL()
  TYPE(type_gpu_buffer)                            ,public :: gpu_struct
  type(type_assembly_tables)                       ,public :: assembly_tables

contains

  !> wrapper function for correctly initializing a node object
  subroutine init_node(node, n_values)
    implicit none
    type(type_node), intent(inout)    :: node       !< the node to be initialized
    integer, intent(in)               :: n_values   !< number of values to be stored in node
    
    if (allocated(node%values)) deallocate(node%values)
    if (allocated(node%deltas)) deallocate(node%deltas)

    allocate(node%values(n_tor, n_degrees, n_values), source=0.d0)
    allocate(node%deltas(n_tor, n_degrees, n_values), source=0.d0)

  end subroutine init_node

  !> wrapper function for correct initializing a node_list object
  subroutine init_node_list(node_list, n_nodes, n_dof, n_values)
    implicit none
    type(type_node_list), intent(inout)  :: node_list
    integer, intent(in)                  :: n_nodes
    integer, intent(in)                  :: n_dof
    integer, intent(in)                  :: n_values
    integer                              :: i

    node_list%n_nodes = n_nodes
    node_list%n_dof = n_dof
    node_list%n_values = n_values
    
    if (allocated(node_list%node)) call dealloc_node_list(node_list)
    allocate(node_list%node(n_nodes))

    do i=1, n_nodes
      call init_node(node_list%node(i), n_values)
    enddo

  end subroutine init_node_list


  !> wrapper function for correctly deallocating a node object
  subroutine dealloc_node(node)
    implicit none
    type(type_node), intent(inout)    :: node       !< the node to have its values array deallocated
    
    if (allocated(node%values)) then
      deallocate(node%values)
      deallocate(node%deltas)
    endif

  end subroutine dealloc_node

  !> wrapper function for correct deallocating a node_list object
  subroutine dealloc_node_list(node_list)
    implicit none
    type(type_node_list), intent(inout)  :: node_list

    deallocate(node_list%node)

  end subroutine dealloc_node_list

  !> creates a deep copy of a node
  subroutine make_deep_copy_node(node_to_copy, node_copied_to)
    implicit none
    type(type_node), intent(in)      :: node_to_copy
    type(type_node), intent(inout)   :: node_copied_to

    call init_node(node_copied_to, size(node_to_copy%values, 3))

    node_copied_to = node_to_copy
    node_copied_to%values = node_to_copy%values
    node_copied_to%deltas = node_to_copy%deltas

  end subroutine make_deep_copy_node

  subroutine make_deep_copy_node_list(node_list_to_copy, node_list_copied_to)
    implicit none
    type(type_node_list), intent(in)      :: node_list_to_copy
    type(type_node_list), intent(inout)   :: node_list_copied_to
    integer                               :: i

    node_list_copied_to%n_nodes = node_list_to_copy%n_nodes
    node_list_copied_to%n_dof = node_list_to_copy%n_dof
    node_list_copied_to%n_values = node_list_to_copy%n_values

    do i=1, node_list_to_copy%n_nodes
      call make_deep_copy_node(node_list_to_copy%node(i), node_list_copied_to%node(i))
    enddo

  end subroutine make_deep_copy_node_list

  subroutine init_node_list_SoA(node_list_SoA, node_list,n_var_size)
    implicit none
    type(type_node_list_SoA), intent(inout) :: node_list_SoA
    type(type_node_list), intent(in)        :: node_list 
    integer, intent(in) :: n_var_size
    integer :: j

    node_list_SoA%n_nodes = node_list%n_nodes
    
    ! Clear existing memory
    if (allocated(node_list_SoA%x))      deallocate(node_list_SoA%x)
    if (allocated(node_list_SoA%values)) deallocate(node_list_SoA%values)
    if (allocated(node_list_SoA%deltas)) deallocate(node_list_SoA%deltas)
    if (allocated(node_list_SoA%index))  deallocate(node_list_SoA%index)

    ! ATTENTION: this layout follow the GPU implementation
    allocate(node_list_SoA%x(n_coord_tor, n_degrees, n_dim, node_list%n_nodes))
    allocate(node_list_SoA%values(n_tor, n_degrees, n_var_size, node_list%n_nodes))
    allocate(node_list_SoA%deltas(n_tor, n_degrees, n_var_size, node_list%n_nodes))
    allocate(node_list_SoA%index(n_degrees, node_list%n_nodes))

    node_list_SoA%n_nodes = node_list%n_nodes

    do j = 1, node_list%n_nodes
      node_list_SoA%x(:,:,:,j)      = node_list%node(j)%x(:,:,:)
      node_list_SoA%index(:,j)      = node_list%node(j)%index(:)
    enddo
    call update_SoA_values_and_deltas(node_list_SoA, node_list)

  end subroutine init_node_list_SoA

  !> Copy values and deltas of the node list into the SoA list. The SoA list holds the first
  !! size(node_list_SoA%values,3) fields of every node (the node list may store more).
  subroutine update_SoA_values_and_deltas(node_list_SoA, node_list)
    implicit none
    type(type_node_list_SoA), intent(inout) :: node_list_SoA
    type(type_node_list), intent(in)        :: node_list
    integer :: j, nv

    nv = size(node_list_SoA%values, 3)
    do j = 1, node_list%n_nodes
      node_list_SoA%values(:,:,1:nv,j) = node_list%node(j)%values(:,:,1:nv)
      node_list_SoA%deltas(:,:,1:nv,j) = node_list%node(j)%deltas(:,:,1:nv)
    enddo

  end subroutine update_SoA_values_and_deltas

  subroutine dealloc_node_list_SoA(node_list_SoA)
    implicit none
    type(type_node_list_SoA), intent(inout) :: node_list_SoA

    ! Check each component individually before deallocating
    if (allocated(node_list_SoA%x))      deallocate(node_list_SoA%x)
    if (allocated(node_list_SoA%values)) deallocate(node_list_SoA%values)
    if (allocated(node_list_SoA%deltas)) deallocate(node_list_SoA%deltas)
    if (allocated(node_list_SoA%index))  deallocate(node_list_SoA%index)

    ! Reset the node counter
    node_list_SoA%n_nodes = 0
    
  end subroutine dealloc_node_list_SoA

  subroutine init_element_list_SoA(element_list_SoA, element_list)
    implicit none
    type(type_element_list_SoA), intent(inout) :: element_list_SoA
    type(type_element_list), intent(in)        :: element_list

    integer :: j

    element_list_SoA%n_elements = element_list%n_elements

    ! Deallocate if already allocated
    if (allocated(element_list_SoA%vertex))     deallocate(element_list_SoA%vertex)
    if (allocated(element_list_SoA%neighbours)) deallocate(element_list_SoA%neighbours)
    if (allocated(element_list_SoA%size))       deallocate(element_list_SoA%size)
    if (allocated(element_list_SoA%n_sons))     deallocate(element_list_SoA%n_sons)

    !> ATTENTION: this layout follows the gpu implementation
    allocate(element_list_SoA%vertex(element_list%n_elements, n_vertex_max))
    allocate(element_list_SoA%neighbours(element_list%n_elements, n_vertex_max))
    allocate(element_list_SoA%size(element_list%n_elements, n_vertex_max, n_degrees))
    allocate(element_list_SoA%n_sons(element_list%n_elements))

    element_list_SoA%n_elements = element_list%n_elements

    do j = 1, element_list%n_elements
      element_list_SoA%vertex(j,:)     = element_list%element(j)%vertex(:)
      element_list_SoA%neighbours(j,:) = element_list%element(j)%neighbours(:)
      element_list_SoA%size(j,:,:)     = element_list%element(j)%size(:,:)
      element_list_SoA%n_sons(j)       = element_list%element(j)%n_sons
    enddo

  end subroutine init_element_list_SoA

  subroutine dealloc_element_list_SoA(element_list_SoA)
    implicit none
    type(type_element_list_SoA), intent(inout) :: element_list_SoA

    ! Guard: Check each component individually before deallocating
    if (allocated(element_list_SoA%vertex))     deallocate(element_list_SoA%vertex)
    if (allocated(element_list_SoA%neighbours)) deallocate(element_list_SoA%neighbours)
    if (allocated(element_list_SoA%size))       deallocate(element_list_SoA%size)
    if (allocated(element_list_SoA%n_sons))     deallocate(element_list_SoA%n_sons)

    element_list_SoA%n_elements = 0

  end subroutine dealloc_element_list_SoA

  subroutine init_threads()
#ifdef _OPENMP
    use omp_lib
    !$OMP PARALLEL shared(nbthreads)
    !$OMP master
    call omp_set_dynamic(.false.)
    nbthreads = omp_get_num_threads()
    !$OMP end master
    !$OMP barrier
    !$OMP end PARALLEL
#else
    nbthreads = 1
#endif
  end subroutine init_threads

  subroutine new_thread_buffers()
    integer i
    if (.not. associated(thread_struct)) then
       allocate(thread_struct(nbthreads))
       call tr_register_mem(sizeof(thread_struct),"thread_struct",CAT_MATELEM)
       do i = 1, nbthreads
          call tr_debug_write("Init thread_struct, thread_id=",i)
          call tr_allocate(thread_struct(i)%ELM_p, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees, 1,1, "ELM_p",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%ELM_n, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,1,"ELM_n",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%ELM_k, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,1,"ELM_k",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%ELM_kn,1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,1,"ELM_kn",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%ELM_pnn,1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,1,"ELM_pnn",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%RHS_p, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,1,"RHS_p",CAT_MATELEM)                                     
          call tr_allocate(thread_struct(i)%RHS_k, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,1,"RHS_k",CAT_MATELEM)                                     
          ! (no element matrix ELM, RHS: construct_matrix adds the projected plane matrices to the global matrix
          ! directly, one (vertex, degree) block at a time in synch_buff)
          call tr_allocate(thread_struct(i)%synch_buff, 1,n_tor*n_var*n_tor*n_var,"synch_buff",CAT_MATELEM)
          thread_struct(i)%ELM_p   = 0.d0
          thread_struct(i)%ELM_n   = 0.d0
          thread_struct(i)%ELM_k   = 0.d0
          thread_struct(i)%ELM_kn  = 0.d0
          thread_struct(i)%ELM_pnn = 0.d0
          thread_struct(i)%RHS_p   = 0.d0
          thread_struct(i)%RHS_k   = 0.d0
          thread_struct(i)%synch_buff     = 0.d0
          call tr_allocate(thread_struct(i)%eq_g   ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_g",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_s   ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_s",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_t   ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_t",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_p   ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_p",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_ss  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_ss",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_st  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_st",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_tt  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_tt",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%eq_pp  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"eq_pp",CAT_MATELEM) 
          call tr_allocate(thread_struct(i)%eq_sp  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,"eq_sp",CAT_MATELEM) !TODO: WARNING: Out of date with the current GPU implementation
          call tr_allocate(thread_struct(i)%eq_tp  ,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,"eq_tp",CAT_MATELEM) 
          call tr_allocate(thread_struct(i)%delta_g,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"delta_g",CAT_MATELEM) 
          call tr_allocate(thread_struct(i)%delta_s,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"delta_s",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%delta_t,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,1,1,"delta_t",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%delta_p,1,n_plane,1,n_eq_var,1,n_gauss,1,n_gauss,"delta_p",CAT_MATELEM)
          thread_struct(i)%eq_g    = 0.d0
          thread_struct(i)%eq_s    = 0.d0
          thread_struct(i)%eq_t    = 0.d0
          thread_struct(i)%eq_p    = 0.d0
          thread_struct(i)%eq_ss   = 0.d0
          thread_struct(i)%eq_st   = 0.d0
          thread_struct(i)%eq_tt   = 0.d0
          thread_struct(i)%eq_pp   = 0.d0
          thread_struct(i)%eq_sp   = 0.d0
          thread_struct(i)%eq_tp   = 0.d0
          thread_struct(i)%delta_g = 0.d0
          thread_struct(i)%delta_s = 0.d0
          thread_struct(i)%delta_t = 0.d0
          thread_struct(i)%delta_p = 0.d0
#ifdef COMPARE_ELEMENT_MATRIX
          call tr_allocate(thread_struct(i)%ELM2,  1,n_tor*n_vertex_max*n_degrees*n_var,1,n_tor*n_vertex_max*n_degrees*n_var,1,1,"ELM2",CAT_MATELEM)
          call tr_allocate(thread_struct(i)%RHS2,  1,n_tor*n_vertex_max*n_degrees*n_var,1,1,"RHS2",CAT_MATELEM)
          thread_struct(i)%ELM2    = 0.d0
          thread_struct(i)%RHS2    = 0.d0
#endif
       end do
    end if
  end subroutine new_thread_buffers

#ifdef USE_GPU
  subroutine new_gpu_buffer(n_batch_elms)
    integer, intent(in) :: n_batch_elms
    
    call tr_register_mem(sizeof(gpu_struct),"gpu_struct",CAT_MATELEM)

    !$omp target enter data map(to: gpu_struct)

    call tr_allocatep(gpu_struct%ELM_p, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees, 1, n_batch_elms, "ELM_p",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%ELM_n, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"ELM_n",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%ELM_k, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"ELM_k",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%ELM_kn,1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"ELM_kn",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%ELM_pnn,1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"ELM_pnn",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%RHS_p, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"RHS_p",CAT_MATELEM, pzeroing=.false., pgpu=.true.)                                     
    call tr_allocatep(gpu_struct%RHS_k, 1,n_plane,1,n_vertex_max*n_var*n_degrees,1,n_batch_elms,"RHS_k",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    ! (no element matrices ELM, RHS: construct_matrix adds the projected plane matrices to the global matrix directly)

    call tr_allocatep(gpu_struct%eq_g   ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_g",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_s   ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_s",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_t   ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_t",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_p   ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_p",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_ss  ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_ss",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_st  ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_st",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_tt  ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_tt",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%eq_pp  ,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"eq_pp",CAT_MATELEM, pzeroing=.false., pgpu=.true.) 
    call tr_allocatep(gpu_struct%delta_g,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"delta_g",CAT_MATELEM, pzeroing=.false., pgpu=.true.) 
    call tr_allocatep(gpu_struct%delta_s,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"delta_s",CAT_MATELEM, pzeroing=.false., pgpu=.true.)
    call tr_allocatep(gpu_struct%delta_t,1,n_plane,1,n_var,1,n_gauss,1,n_gauss,1,n_batch_elms,"delta_t",CAT_MATELEM, pzeroing=.false., pgpu=.true.)

    !call tr_allocatep(gpu_struct%synch_buff, 1,n_tor*n_var*n_tor*n_var, 1, n_batch_elms, "synch_buff",CAT_MATELEM, pzeroing=.true., pgpu=.true.)

    gpu_struct%n_batch_elms = n_batch_elms
    gpu_struct%allocated    = .true.
  end subroutine new_gpu_buffer
#endif
  
  subroutine del_thread_buffers()
    integer i
    do i = 1, nbthreads
       call tr_deallocate(thread_struct(i)%ELM_p,"ELM_p",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%ELM_n,"ELM_n",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%ELM_k,"ELM_k",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%ELM_kn,"ELM_kn",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%ELM_pnn,"ELM_pnn",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%RHS_p,"RHS_p",CAT_MATELEM)                                     
       call tr_deallocate(thread_struct(i)%RHS_k,"RHS_k",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%synch_buff,"synch_buff",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_g   ,"eq_g",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_s   ,"eq_s",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_t   ,"eq_t",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_p   ,"eq_p",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_ss  ,"eq_ss",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_st  ,"eq_st",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_tt  ,"eq_tt",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%eq_pp  ,"eq_pp",CAT_MATELEM) 
       call tr_deallocate(thread_struct(i)%eq_sp  ,"eq_sp",CAT_MATELEM) 
       call tr_deallocate(thread_struct(i)%eq_tp  ,"eq_tp",CAT_MATELEM) 
       call tr_deallocate(thread_struct(i)%delta_g,"delta_g",CAT_MATELEM) 
       call tr_deallocate(thread_struct(i)%delta_s,"delta_s",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%delta_t,"delta_t",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%delta_p,"delta_p",CAT_MATELEM)
#ifdef COMPARE_ELEMENT_MATRIX
       call tr_deallocate(thread_struct(i)%ELM2,"ELM2",CAT_MATELEM)
       call tr_deallocate(thread_struct(i)%RHS2,"RHS2",CAT_MATELEM)
#endif
    end do
    call tr_unregister_mem(sizeof(thread_struct),"thread_struct",CAT_MATELEM)
    deallocate(thread_struct)
  end subroutine del_thread_buffers

#ifdef USE_GPU
  subroutine del_gpu_buffer()
    call tr_deallocatep(gpu_struct%ELM_p,"ELM_p",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%ELM_n,"ELM_n",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%ELM_k,"ELM_k",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%ELM_kn,"ELM_kn",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%ELM_pnn,"ELM_pnn",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%RHS_p,"RHS_p",CAT_MATELEM, pgpu=.true.)                                     
    call tr_deallocatep(gpu_struct%RHS_k,"RHS_k",CAT_MATELEM, pgpu=.true.)
    !call tr_deallocatep(gpu_struct%synch_buff,"synch_buff",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_g   ,"eq_g",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_s   ,"eq_s",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_t   ,"eq_t",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_p   ,"eq_p",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_ss  ,"eq_ss",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_st  ,"eq_st",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_tt  ,"eq_tt",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%eq_pp  ,"eq_pp",CAT_MATELEM, pgpu=.true.) 
    call tr_deallocatep(gpu_struct%delta_g,"delta_g",CAT_MATELEM, pgpu=.true.) 
    call tr_deallocatep(gpu_struct%delta_s,"delta_s",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%delta_t,"delta_t",CAT_MATELEM, pgpu=.true.)
    call tr_deallocatep(gpu_struct%rhs_local,"rhs_local",CAT_DMATRIX, pgpu=.true.)

    !$omp target exit data map(delete: gpu_struct)
    call tr_unregister_mem(sizeof(gpu_struct),"gpu_struct",CAT_MATELEM)

    gpu_struct%n_batch_elms = 0
    gpu_struct%allocated    = .false.
  end subroutine del_gpu_buffer
#endif

  !> Free the tables of the matrix assembly (host, and device on the GPU path) and mark them invalid
  subroutine del_assembly_tables(tables)
    type(type_assembly_tables), intent(inout) :: tables

    if (allocated(tables%block_position)) then
#ifdef USE_GPU
      !$omp target exit data map(delete: tables%block_position)
#endif
      deallocate(tables%block_position)
    end if
    if (allocated(tables%row_index)) then
#ifdef USE_GPU
      !$omp target exit data map(delete: tables%row_index)
#endif
      deallocate(tables%row_index)
    end if
    if (allocated(tables%axis_slot)) then
#ifdef USE_GPU
      !$omp target exit data map(delete: tables%axis_slot)
#endif
      deallocate(tables%axis_slot)
    end if
    if (allocated(tables%axis_basis)) then
#ifdef USE_GPU
      !$omp target exit data map(delete: tables%axis_basis)
#endif
      deallocate(tables%axis_basis)
    end if
    if (allocated(tables%axis_vertex)) then
#ifdef USE_GPU
      !$omp target exit data map(delete: tables%axis_vertex)
#endif
      deallocate(tables%axis_vertex)
    end if
    tables%n_elms = 0
    tables%valid  = .false.
  end subroutine del_assembly_tables

end module data_structure
