!> Functionality for improving numerical stability at the grid center.
!! - Switched on by the logical namelist parameter treat_axis.
!! - When used, the dofs of all axis nodes are replaced by the following:
!!   1: value
!!   2: d/dR
!!   3: d/dZ
!!   4: d^2/dRdZ (actually not used, but forced to zero)
!! - For further details, refer to the JOREK wiki at https://www.jorek.eu/wiki/doku.php?id=grid-axis
module mod_axis_treatment
#include "mod_parameters.h"
contains

! Transform basis functions for the axis nodes. This will solve for new degrees of freedom at the axis.
! This is the 2D version of the transform, useful for solving the Grad-Shafranov equation in mod_poiss.
! See the next subroutine, transform_basis_for_axis_element, if multiple Fourier modes need to be treated.
subroutine transform_basis_for_axis_element_poisson(nodes, ELM, RHS, ivar_in, ivar_out, i_harm)
use data_structure
use phys_module
implicit none
type(type_node),       intent(inout) :: nodes(n_vertex_max)
real*8,          intent(inout) :: ELM(1:n_vertex_max*(n_order+1), 1:n_vertex_max*(n_order+1))
real*8,          intent(inout) :: RHS(1:n_vertex_max*(n_order+1))
integer ,        intent(in)    :: ivar_in, ivar_out, i_harm
! --- routine parameters
integer :: axis_vertex1, axis_vertex4, dof1, dof2, dof3, dof4
integer :: iv, io, jv, jo, index_iv_io, index_jv_jo
real*8  :: Ptrans(1:4, 1:4), Pmat(1:4, 1:4), rhs_i(1:4), elm_ij(1:4, 1:4)

axis_vertex1 = 1 ; axis_vertex4 = 4
dof1 = 1 ; dof2 = 2 ; dof3 = 3 ; dof4 = 4

do iv = 1, n_vertex_max

  ! initialize transpose of the transformation matrix to identity
  Ptrans = 0.d0
  do io = 1, n_order+1
    Ptrans(io, io) = 1.d0
  enddo

  ! determine transpose of the transformation matrix
  if(iv==axis_vertex1 .or. iv==axis_vertex4)then
    if(nodes(iv)%axis_dof == dof2) then      
      Ptrans(dof2,dof3) = nodes(iv)%x(1,dof3,1) ; Ptrans(dof2,dof4) = nodes(iv)%x(1,dof4,1)
      Ptrans(dof3,dof3) = nodes(iv)%x(1,dof3,2) ; Ptrans(dof3,dof4) = nodes(iv)%x(1,dof4,2)
      Ptrans(dof2,dof2) = 0.d0
      Ptrans(dof4,dof4) = 0.d0
    elseif(nodes(iv)%axis_dof == dof3)then
      Ptrans(dof2,dof2) = nodes(iv)%x(1,dof2,1) ; Ptrans(dof2,dof4) = nodes(iv)%x(1,dof4,1)
      Ptrans(dof3,dof2) = nodes(iv)%x(1,dof2,2) ; Ptrans(dof3,dof4) = nodes(iv)%x(1,dof4,2)
      Ptrans(dof3,dof3) = 0.d0
      Ptrans(dof4,dof4) = 0.d0
    else
      Ptrans = 0.d0
      do io = 1, n_order+1
        Ptrans(io, io) = 1.d0
      enddo
    endif
  endif

  ! Extract RHS associated with a vertex iv: rhs_iv
  do io = 1, n_order+1
    index_iv_io = (iv-1)*(n_order+1) + io
    rhs_i(io)   = RHS(index_iv_io)
  enddo
  ! transform test functions for rhs_v
  rhs_i = matmul( Ptrans, rhs_i)
  ! fill the updated entries in RHS vector
  do io = 1, n_order+1
    index_iv_io = (iv-1)*(n_order+1) + io    
    RHS(index_iv_io) = rhs_i(io)
  enddo

  do jv = 1, n_vertex_max

    ! initialize the transformation matrix to identity  
    Pmat = 0.d0
    do jo = 1, n_order+1
      Pmat(jo, jo) = 1.d0
    enddo

    ! determine the transformation matrix    
    if(jv==axis_vertex1 .or. jv==axis_vertex4)then
      if(nodes(jv)%axis_dof == dof2)then
        Pmat(dof3,dof2)  = nodes(jv)%x(1,dof3,1) ; Pmat(dof3,dof3) = nodes(jv)%x(1,dof3,2)
        Pmat(dof4,dof2)  = nodes(jv)%x(1,dof4,1) ; Pmat(dof4,dof3) = nodes(jv)%x(1,dof4,2)
        Pmat(dof2,dof2)  = 0.d0
        Pmat(dof4,dof4)  = 0.d0 
      elseif(nodes(jv)%axis_dof == dof3)then
        Pmat(dof2,dof2)  = nodes(jv)%x(1,dof2,1) ; Pmat(dof2,dof3) = nodes(jv)%x(1,dof2,2)
        Pmat(dof4,dof2)  = nodes(jv)%x(1,dof4,1) ; Pmat(dof4,dof3) = nodes(jv)%x(1,dof4,2)
        Pmat(dof3,dof3)  = 0.d0
        Pmat(dof4,dof4)  = 0.d0
      else
        Pmat = 0.d0
        do jo = 1, n_order+1
          Pmat(jo, jo) = 1.d0
        enddo
      endif
    endif

    ! Extract ELM associated with a vertex iv and jv: elm_iv_jv
    do io = 1, n_order+1
       index_iv_io = (iv-1)*(n_order+1) + io
       do jo = 1, n_order+1
          index_jv_jo = (jv-1)*(n_order+1) + jo
          elm_ij(io, jo) =  ELM(index_iv_io, index_jv_jo)
       enddo
    enddo   
    ! transform test and basis functions for elm_iv_jv 
    elm_ij = matmul(matmul(PTrans, elm_ij), Pmat)
    ! fill the updated entries in ELM matrix
    do io = 1, n_order+1
       index_iv_io = (iv-1)*(n_order+1) + io
       do jo = 1, n_order+1
          index_jv_jo = (jv-1)*(n_order+1) + jo
          ELM(index_iv_io, index_jv_jo) = elm_ij(io, jo)
       enddo
    enddo

  enddo ! loop over jv

enddo ! loop over iv

end subroutine transform_basis_for_axis_element_poisson

! Transform basis functions for the axis nodes. This will solve for new degrees of freedom at the axis.
! This subroutine handles 3D transforms, i.e. when multiple Fourier modes are present.
! Parameters:
!   nodes:        An array containing all the nodes of the element whose ELM and RHS are being transformed
!   ielm:         The index in the element list of the element whose ELM and RHS are being transformed
!   ELM:          The element matrix that is being transformed
!   RHS:          The RHS that is being transformed
!   i_v:          An array containing the indices of all variables involved in the transformation, can be a subset of the variables in the matrix
!   n_v:          The total number of variables in the matrix, must be >= size(i_v)
!   i_n:          An array containing the indices of all Fourier modes involved in the transformation, can be a subset of the modes in the matrix
!   n_tor_local:  The total number of Fourier modes in the matrix, must be >= size(i_n)
subroutine transform_basis_for_axis_element(nodes, ielm, ELM, RHS, i_v, n_v, i_n, n_tor_local)
use data_structure
use phys_module
implicit none
type(type_node),       intent(inout) :: nodes(n_vertex_max)
integer, dimension(:), intent(in) :: i_v, i_n
real*8, dimension(n_tor_local*n_vertex_max*(n_order+1)*n_v, n_tor_local*n_vertex_max*(n_order+1)*n_v), intent(inout) :: ELM
real*8, dimension(n_tor_local*n_vertex_max*(n_order+1)*n_v), intent(inout) :: RHS
integer, intent(in) :: ielm, n_v, n_tor_local

! --- routine parameters
integer :: axis_vertex1, axis_vertex4, dof1, dof2, dof3, dof4
integer :: iv, io, jv, jo, index_iv_io, index_jv_jo
integer :: ivar, jvar, im, in
real*8  :: Ptrans(1:4, 1:4), Pmat(1:4, 1:4), rhs_i(1:4), elm_ij(1:4, 1:4), theta

axis_vertex1 = 1 ; axis_vertex4 = 4
dof1 = 1 ; dof2 = 2 ; dof3 = 3 ; dof4 = 4

do iv = 1, n_vertex_max
#if STELLARATOR_MODEL
  if (iv .le. 2) then
    theta = 2.d0*pi*float(mod(ielm-1,n_tht))/float(n_tht)
  else
    theta = 2.d0*pi*float(mod(ielm,n_tht))/float(n_tht)
  end if
#endif
  ! initialize transpose of the transformation matrix to identity
  Ptrans = 0.d0
  do io = 1, n_order+1
    Ptrans(io, io) = 1.d0
  enddo

  ! determine transpose of the transformation matrix
  if (iv==axis_vertex1 .or. iv==axis_vertex4) then
    if (nodes(iv)%axis_dof == dof2) then
#if STELLARATOR_MODEL
      Ptrans(dof2,dof3) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Ptrans(dof2,dof4) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
      Ptrans(dof3,dof3) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor); Ptrans(dof3,dof4) =  2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
      Ptrans(dof2,dof3) = nodes(iv)%x(1,dof3,1) ; Ptrans(dof2,dof4) = nodes(iv)%x(1,dof4,1)
      Ptrans(dof3,dof3) = nodes(iv)%x(1,dof3,2) ; Ptrans(dof3,dof4) = nodes(iv)%x(1,dof4,2)
#endif
      Ptrans(dof2,dof2) = 0.d0
      Ptrans(dof4,dof4) = 0.d0
    else if (nodes(iv)%axis_dof == dof3) then
#if STELLARATOR_MODEL
      Ptrans(dof2,dof2) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Ptrans(dof2,dof4) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
      Ptrans(dof3,dof2) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor); Ptrans(dof3,dof4) =  2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
      Ptrans(dof2,dof2) = nodes(iv)%x(1,dof2,1) ; Ptrans(dof2,dof4) = nodes(iv)%x(1,dof4,1)
      Ptrans(dof3,dof2) = nodes(iv)%x(1,dof2,2) ; Ptrans(dof3,dof4) = nodes(iv)%x(1,dof4,2)
#endif
      Ptrans(dof3,dof3) = 0.d0
      Ptrans(dof4,dof4) = 0.d0
    end if          
  end if

  do ivar = 1, size(i_v)
  do im   = 1, size(i_n)
    ! Extract RHS associated with a vertex iv: rhs_iv
    do io = 1, n_order+1
      index_iv_io = n_tor_local*n_v*(n_order+1)*(iv-1) + n_tor_local*n_v*(io-1) + n_tor_local*(i_v(ivar)-1) + (i_n(im)-i_n(1)+1)
      rhs_i(io)   = RHS(index_iv_io)
    enddo
    ! transform test functions for rhs_v
    rhs_i = matmul( Ptrans, rhs_i)
    ! fill the updated entries in RHS vector
    do io = 1, n_order+1
      index_iv_io = n_tor_local*n_v*(n_order+1)*(iv-1) + n_tor_local*n_v*(io-1) + n_tor_local*(i_v(ivar)-1) + (i_n(im)-i_n(1)+1)
      RHS(index_iv_io) = rhs_i(io)
    enddo
  enddo ! loop over im
  enddo ! loop over ivar

  do jv = 1, n_vertex_max
#if STELLARATOR_MODEL
    if (jv .le. 2) then
      theta = 2.d0*pi*float(mod(ielm-1,n_tht))/float(n_tht)
    else
      theta = 2.d0*pi*float(mod(ielm,n_tht))/float(n_tht)
    end if
#endif
    ! initialize the transformation matrix to identity  
    Pmat = 0.d0
    do jo = 1, n_order+1
      Pmat(jo, jo) = 1.d0
    enddo

    ! determine the transformation matrix    
    if (jv == axis_vertex1 .or. jv == axis_vertex4) then
      if (nodes(jv)%axis_dof == dof2) then
#if STELLARATOR_MODEL
        Pmat(dof3,dof2) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Pmat(dof3,dof3) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor)
        Pmat(dof4,dof2) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor); Pmat(dof4,dof3) = 2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
        Pmat(dof3,dof2)  = nodes(jv)%x(1,dof3,1) ; Pmat(dof3,dof3) = nodes(jv)%x(1,dof3,2)
        Pmat(dof4,dof2)  = nodes(jv)%x(1,dof4,1) ; Pmat(dof4,dof3) = nodes(jv)%x(1,dof4,2)
#endif
        Pmat(dof2,dof2)  = 0.d0
        Pmat(dof4,dof4)  = 0.d0
      else if (nodes(jv)%axis_dof == dof3) then
#if STELLARATOR_MODEL
        Pmat(dof2,dof2) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Pmat(dof2,dof3) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor)
        Pmat(dof4,dof2) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor); Pmat(dof4,dof3) = 2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
        Pmat(dof2,dof2)  = nodes(jv)%x(1,dof2,1) ; Pmat(dof2,dof3) = nodes(jv)%x(1,dof2,2)
        Pmat(dof4,dof2)  = nodes(jv)%x(1,dof4,1) ; Pmat(dof4,dof3) = nodes(jv)%x(1,dof4,2)
#endif
        Pmat(dof3,dof3)  = 0.d0
        Pmat(dof4,dof4)  = 0.d0
      end if            
    end if

    ! Extract ELM associated with a vertex iv and jv: elm_iv_jv
    do ivar = 1, size(i_v)
    do im   = 1, size(i_n)
    
    do jvar = 1, size(i_v)
    do in   = 1, size(i_n)
    
       do io = 1, n_order+1
          index_iv_io = n_tor_local*n_v*(n_order+1)*(iv-1) + n_tor_local*n_v*(io-1) + n_tor_local*(i_v(ivar)-1) + (i_n(im)-i_n(1)+1)
          do jo = 1, n_order+1
             index_jv_jo = n_tor_local*n_v*(n_order+1)*(jv-1) + n_tor_local*n_v*(jo-1) + n_tor_local*(i_v(jvar)-1) + (i_n(in)-i_n(1)+1)
             elm_ij(io, jo) =  ELM(index_iv_io, index_jv_jo)
          enddo
       enddo
       ! transform test and basis functions for elm_iv_jv
       elm_ij = matmul(matmul(PTrans, elm_ij), Pmat)
       ! fill the updated entries in ELM matrix
       do io = 1, n_order+1
          index_iv_io = n_tor_local*n_v*(n_order+1)*(iv-1) + n_tor_local*n_v*(io-1) + n_tor_local*(i_v(ivar)-1) + (i_n(im)-i_n(1)+1)
          do jo = 1, n_order+1
             index_jv_jo = n_tor_local*n_v*(n_order+1)*(jv-1) + n_tor_local*n_v*(jo-1) + n_tor_local*(i_v(jvar)-1) + (i_n(in)-i_n(1)+1)
             ELM(index_iv_io, index_jv_jo) = elm_ij(io, jo)
          enddo
       enddo

    enddo ! loop over in
    enddo ! loop over jvar
       
    enddo ! loop over im
    enddo ! loop over ivar

  enddo ! loop over jv

enddo ! loop over iv

end subroutine transform_basis_for_axis_element

!> Axis treatment of the matrix construction, setup (part of the assembly tables): for each local element
!! with an axis node (any of its vertices), the 4x4 basis change Ptrans that transform_basis_for_axis_element
!! applies to the degrees of freedom of each vertex. The matrices are taken from that routine itself,
!! applied to unit right-hand sides of one variable and one harmonic (column io of Ptrans = Ptrans e_io).
!! The tables depend on the grid only (node coordinates, axis_node, axis_dof); on the GPU path they are
!! copied to the device.
subroutine init_axis_basis(local_elms, n_elms, tables)
  use data_structure
  use nodes_elements, only: node_list, element_list
  implicit none

  integer, parameter :: n_elm_dof = n_vertex_max*n_degrees   !< one variable, one harmonic

  integer, dimension(:), pointer                :: local_elms   !< local elements (local_elms_grouped)
  integer,                        intent(in)    :: n_elms
  type(type_assembly_tables),     intent(inout) :: tables

  type(type_node) :: nodes(n_vertex_max)
  real*8          :: ELM1(n_elm_dof, n_elm_dof), RHS1(n_elm_dof), identity(n_degrees, n_degrees)
  integer         :: k, ielm, iv, io, slot, n_axis

  allocate(tables%axis_slot(n_elms))
  n_axis = 0
  do k = 1, n_elms
    ielm = local_elms(k)
    tables%axis_slot(k) = 0
    if (any( (/ (node_list%node(element_list%element(ielm)%vertex(iv))%axis_node, iv = 1, n_vertex_max) /) )) then
      n_axis = n_axis + 1
      tables%axis_slot(k) = n_axis
    end if
  end do

  allocate(tables%axis_basis(n_degrees, n_degrees, n_vertex_max, max(n_axis, 1)))
  allocate(tables%axis_vertex(n_vertex_max, max(n_axis, 1)))
  tables%axis_basis  = 0.d0
  tables%axis_vertex = .false.

  identity = 0.d0
  do io = 1, n_degrees
    identity(io, io) = 1.d0
  end do

  do k = 1, n_elms
    slot = tables%axis_slot(k)
    if (slot == 0) cycle
    ielm = local_elms(k)
    do iv = 1, n_vertex_max
      call make_deep_copy_node(node_list%node(element_list%element(ielm)%vertex(iv)), nodes(iv))
    end do
    do io = 1, n_degrees
      ELM1 = 0.d0
      RHS1 = 0.d0
      RHS1(io::n_degrees) = 1.d0    ! degree io at every vertex
      call transform_basis_for_axis_element(nodes, ielm, ELM1, RHS1, (/ 1 /), 1, (/ 1 /), 1)
      tables%axis_basis(:, io, :, slot) = reshape(RHS1, (/ n_degrees, n_vertex_max /))
    end do
    do iv = 1, n_vertex_max
      tables%axis_vertex(iv, slot) = any(tables%axis_basis(:, :, iv, slot) /= identity)
    end do
  end do

#ifdef USE_GPU
  !$omp target enter data map(to: tables%axis_slot, tables%axis_basis, tables%axis_vertex)
#endif

end subroutine init_axis_basis


!> Axis treatment of the plane matrices of a batch (host and device path), before their projection onto
!! the toroidal harmonics: for the elements with an axis node, the rows (test functions) and right-hand
!! sides, then the columns (basis functions) of the vertices with a basis change T are transformed,
!! ELM <- T ELM T^T, RHS <- T RHS, on every plane and for every kind (the host routine
!! transform_basis_for_axis_element uses Pmat = Ptrans^T for the columns). T acts on the degrees of a
!! vertex only, the same way for every variable and harmonic, so it commutes with the projection. It keeps
!! every block (r, c) of the plane matrices within itself: only the filled blocks are transformed. Uses
!! the tables of init_axis_basis; the batch is local_elms_grouped(batch_start+1 : batch_start+n_batch_elms).
!! Plane-matrix rows and columns: n_var*(a-1) + variable, a = n_degrees*(vertex-1) + degree.
subroutine axis_basis_change_planes(n_batch_elms, max_batch_size, batch_start, n_elms, axis_slot, n_axis, &
                                    axis_basis, axis_vertex, filled, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, &
                                    RHS_p, RHS_k)
  use mod_parameters,          only: n_var
  use mod_elt_matrix_contract, only: n_kind
  implicit none

  integer, parameter :: nb = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix

  integer, intent(in)    :: n_batch_elms, max_batch_size, batch_start, n_elms, n_axis
  integer, intent(in)    :: axis_slot(n_elms)
  real*8,  intent(in)    :: axis_basis(n_degrees, n_degrees, n_vertex_max, n_axis)
  logical, intent(in)    :: axis_vertex(n_vertex_max, n_axis)
  logical, intent(in)    :: filled (n_var, n_var, n_kind, max_batch_size)
  real*8,  intent(inout) :: ELM_p  (n_plane, nb, nb, max_batch_size)
  real*8,  intent(inout) :: ELM_n  (n_plane, nb, nb, max_batch_size)
  real*8,  intent(inout) :: ELM_k  (n_plane, nb, nb, max_batch_size)
  real*8,  intent(inout) :: ELM_kn (n_plane, nb, nb, max_batch_size)
  real*8,  intent(inout) :: ELM_pnn(n_plane, nb, nb, max_batch_size)
  real*8,  intent(inout) :: RHS_p  (n_plane, nb, max_batch_size)
  real*8,  intent(inout) :: RHS_k  (n_plane, nb, max_batch_size)

  integer :: ife, slot, kind, g, iv, r, c, i, j

  if (.not. any(axis_slot(batch_start+1:batch_start+n_batch_elms) > 0)) return

#ifdef USE_GPU
  !$omp target teams distribute private(slot)
#endif
  do ife = 1, n_batch_elms
    slot = axis_slot(batch_start + ife)
    if (slot == 0) cycle

    ! --- Rows: T x for the degrees x of every (vertex, variable) group g, in each column j
#ifdef USE_GPU
    !$omp parallel do collapse(3) private(iv, r, c)
#endif
    do kind = 1, n_kind
      do j = 1, nb
        do g = 1, n_vertex_max*n_var
          iv = (g - 1)/n_var + 1
          r  = g - n_var*(iv - 1)
          c  = mod(j - 1, n_var) + 1
          if (.not. axis_vertex(iv, slot)) cycle
          if (.not. filled(r, c, kind, ife)) cycle
          select case (kind)
          case (1); call basis_change_rows(ELM_p  (1, 1, j, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
          case (2); call basis_change_rows(ELM_n  (1, 1, j, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
          case (3); call basis_change_rows(ELM_k  (1, 1, j, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
          case (4); call basis_change_rows(ELM_kn (1, 1, j, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
          case (5); call basis_change_rows(ELM_pnn(1, 1, j, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
          end select
        end do
      end do
    end do

    ! --- Right-hand sides: T x
#ifdef USE_GPU
    !$omp parallel do private(iv, r)
#endif
    do g = 1, n_vertex_max*n_var
      iv = (g - 1)/n_var + 1
      r  = g - n_var*(iv - 1)
      if (.not. axis_vertex(iv, slot)) cycle
      call basis_change_rows(RHS_p(1, 1, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
      call basis_change_rows(RHS_k(1, 1, ife), nb, iv, r, axis_basis(1, 1, iv, slot))
    end do

    ! --- Columns: x T^T for the degrees x of every group g, in each row i (after the rows: (T ELM) T^T)
#ifdef USE_GPU
    !$omp parallel do collapse(3) private(iv, r, c)
#endif
    do kind = 1, n_kind
      do i = 1, nb
        do g = 1, n_vertex_max*n_var
          iv = (g - 1)/n_var + 1
          c  = g - n_var*(iv - 1)
          r  = mod(i - 1, n_var) + 1
          if (.not. axis_vertex(iv, slot)) cycle
          if (.not. filled(r, c, kind, ife)) cycle
          select case (kind)
          case (1); call basis_change_columns(ELM_p  (1, i, 1, ife), nb, iv, c, axis_basis(1, 1, iv, slot))
          case (2); call basis_change_columns(ELM_n  (1, i, 1, ife), nb, iv, c, axis_basis(1, 1, iv, slot))
          case (3); call basis_change_columns(ELM_k  (1, i, 1, ife), nb, iv, c, axis_basis(1, 1, iv, slot))
          case (4); call basis_change_columns(ELM_kn (1, i, 1, ife), nb, iv, c, axis_basis(1, 1, iv, slot))
          case (5); call basis_change_columns(ELM_pnn(1, i, 1, ife), nb, iv, c, axis_basis(1, 1, iv, slot))
          end select
        end do
      end do
    end do
  end do
#ifdef USE_GPU
  !$omp end target teams distribute
#endif

end subroutine axis_basis_change_planes


!> T x on every plane for the rows of vertex iv and variable r of one column of a plane matrix (or of a
!! right-hand side): E(mp, n_var*(a-1) + r) with a = n_degrees*(iv-1) + io, io = 1..n_degrees.
subroutine basis_change_rows(E, nb, iv, r, T)
  use mod_parameters, only: n_var
  implicit none
#ifdef USE_GPU
  !$omp declare target
#endif
  integer, intent(in)    :: nb, iv, r
  real*8,  intent(inout) :: E(n_plane, nb)
  real*8,  intent(in)    :: T(n_degrees, n_degrees)

  real*8  :: x(n_degrees), y(n_degrees)
  integer :: mp, io, jo, first

  first = n_var*n_degrees*(iv - 1) + r      ! row of degree 1
  do mp = 1, n_plane
    do io = 1, n_degrees
      x(io) = E(mp, first + n_var*(io-1))
    end do
    do io = 1, n_degrees
      y(io) = 0.d0
      do jo = 1, n_degrees
        y(io) = y(io) + T(io, jo) * x(jo)
      end do
    end do
    do io = 1, n_degrees
      E(mp, first + n_var*(io-1)) = y(io)
    end do
  end do
end subroutine basis_change_rows


!> x T^T on every plane for the columns of vertex iv and variable c of one row of a plane matrix:
!! E(mp, 1, n_var*(a-1) + c) with a = n_degrees*(iv-1) + io (E starts at the row; rows are nb apart).
subroutine basis_change_columns(E, nb, iv, c, T)
  use mod_parameters, only: n_var
  implicit none
#ifdef USE_GPU
  !$omp declare target
#endif
  integer, intent(in)    :: nb, iv, c
  real*8,  intent(inout) :: E(n_plane, nb, *)
  real*8,  intent(in)    :: T(n_degrees, n_degrees)

  real*8  :: x(n_degrees), y(n_degrees)
  integer :: mp, io, jo, first

  first = n_var*n_degrees*(iv - 1) + c      ! column of degree 1
  do mp = 1, n_plane
    do io = 1, n_degrees
      x(io) = E(mp, 1, first + n_var*(io-1))
    end do
    do io = 1, n_degrees
      y(io) = 0.d0
      do jo = 1, n_degrees
        y(io) = y(io) + T(io, jo) * x(jo)
      end do
    end do
    do io = 1, n_degrees
      E(mp, 1, first + n_var*(io-1)) = y(io)
    end do
  end do
end subroutine basis_change_columns

! Since the axis treatment solves for new degrees of freedom, we need to
! transforms degrees of freedom to old ones.
subroutine new_to_old_dofs_on_the_axis(node_list, vg, new_dofs, old_dofs)
use data_structure
use phys_module
implicit none
type(type_node_list),    intent(inout) :: node_list
integer,   intent(in) :: vg
real*8,    intent(in) :: new_dofs(4)
real*8,    intent(out):: old_dofs(4)
integer :: dof1, dof2, dof3, dof4, jo
real*8  :: Pmat(4,4), theta

theta = 2.d0*pi*float(mod(vg-1,n_tht))/float(n_tht)
dof1 = 1 ; dof2 = 2 ; dof3 = 3 ; dof4 = 4
Pmat = 0.d0; Pmat(dof1,dof1) = 1.d0
if (node_list%node(vg)%axis_dof == dof2) then
#if STELLARATOR_MODEL
  Pmat(dof3,dof2) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Pmat(dof3,dof3) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor)
  Pmat(dof4,dof2) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor); Pmat(dof4,dof3) = 2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
  Pmat(dof3,dof2) = node_list%node(vg)%x(1,dof3,1)  ;  Pmat(dof3,dof3) = node_list%node(vg)%x(1,dof3,2)
  Pmat(dof4,dof2) = node_list%node(vg)%x(1,dof4,1)  ;  Pmat(dof4,dof3) = node_list%node(vg)%x(1,dof4,2)
#endif
else if (node_list%node(vg)%axis_dof == dof3) then
#if STELLARATOR_MODEL
  Pmat(dof2,dof2) = cos(theta)/(3.d0*float(n_flux-1)/bloating_factor); Pmat(dof2,dof3) = sin(theta)/(3.d0*float(n_flux-1)/bloating_factor)
  Pmat(dof4,dof2) = -2.d0*pi*sin(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor); Pmat(dof4,dof3) = 2.d0*pi*cos(theta)/(9.d0*float(n_tht*(n_flux-1))/bloating_factor)
#else
  Pmat(dof2,dof2) = node_list%node(vg)%x(1,dof2,1)  ;  Pmat(dof2,dof3) = node_list%node(vg)%x(1,dof2,2)
  Pmat(dof4,dof2) = node_list%node(vg)%x(1,dof4,1)  ;  Pmat(dof4,dof3) = node_list%node(vg)%x(1,dof4,2)
#endif
else
  do jo=2,n_order+1
    Pmat(jo, jo) = 1.d0
  end do
end if

old_dofs = matmul(Pmat, new_dofs)

end subroutine new_to_old_dofs_on_the_axis

!> Add condition for the axis directly in the matrix.
!! - This aims to apply C0 continuity on the grid axis and is used only when treat_aixs=.t.
!! - The fourth dof is penalized (d^2/dRdZ) when the treat_axis option is used.
subroutine penalize_dof_on_axis(node_list, dof, element_list, local_elms, n_local_elms, index_min, index_max, a_mat)

  use mod_assembly, only : boundary_conditions_add_one_entry, boundary_conditions_add_RHS
  use data_structure
  use mod_locate_irn_jcn

  implicit none

  ! Subroutine parameters
  integer,                   intent(in)    :: local_elms(*)         !< List of local elements
  integer,                   intent(in)    :: n_local_elms          !< Number of local elements
  integer,                   intent(in)    :: index_min, index_max  !< Min/max index of local elements
  type (type_node_list),     intent(in)    :: node_list             !< List of nodes
  integer,                   intent(in)    :: dof                   !< which dof to penalize  
  type (type_element_list),  intent(in)    :: element_list          !< List of all elements
  type(type_SP_MATRIX)                     :: a_mat
  ! Internal parameters
  real*8  :: zbig
  integer :: i, in, iv, inode, k
  integer :: index_large_i, index_node, index_node2, ielm
  integer :: ilarge2, n_tor_local
  integer(kind=int_all):: ijA_position,ijA_position2

  n_tor_local = (a_mat%i_tor_max - a_mat%i_tor_min + 1)

  zbig = 1.d12

#ifdef USE_GPU
  !$omp target teams distribute parallel do collapse(2) map(to: zbig, n_tor_local) &
  !$omp                   private(ielm, inode, in, k, index_node, index_large_i, ilarge2)
#endif
  do i=1, n_local_elms

    do iv=1, n_vertex_max

      ielm = local_elms(i)

      inode = element_list%element(ielm)%vertex(iv)

      if (node_list%node(inode)%axis_node) then

        do in=a_mat%i_tor_min, a_mat%i_tor_max
          do k=1, n_var

            index_node = node_list%node(inode)%index(dof)
            if ((index_node .ge. index_min) .and. (index_node .le. index_max)) then
              call locate_irn_jcn(index_node,index_node,index_min,index_max,ijA_position,a_mat)
              index_large_i = n_tor_local * n_var * (index_node - 1)
              ilarge2 = ijA_position - 1 + ((k-1)*n_tor_local + in-a_mat%i_tor_min) * n_var*n_tor_local &
                + (k-1)*n_tor_local + in - a_mat%i_tor_min + 1
              a_mat%irn(ilarge2) =  n_tor_local * n_var * (index_node-1) + (k-1)*n_tor_local + in - a_mat%i_tor_min + 1
              a_mat%jcn(ilarge2) =  n_tor_local * n_var * (index_node-1) + (k-1)*n_tor_local + in - a_mat%i_tor_min + 1
              a_mat%val(ilarge2)   = zbig
            end if

          enddo
        enddo

      endif

    enddo  ! n_vertex
  enddo ! n_elements
#ifdef USE_GPU
  !$omp end target teams distribute parallel do 
#endif
  
  return

end subroutine penalize_dof_on_axis

end module mod_axis_treatment
