module mod_boundary_matrix_open
  implicit none
contains
!> Natural (sheath) boundary terms of one element side: none in this model. Same interface as in model 600:
!! contributions would be added to the plane matrix ELM_p and right-hand side RHS_p of the element.
subroutine boundary_matrix_open(vertex, direction, element, nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis, &
                                psi_bnd, R_xpoint, Z_xpoint, ELM_p, RHS_p)
#include "mod_parameters.h"
use data_structure
use gauss
use basis_at_gaussian
use phys_module

implicit none

type (type_element)   :: element
type (type_node)      :: nodes(n_vertex_max)        ! the two nodes containing the boundary nodes

real*8     :: ELM_p(n_plane, n_vertex_max*n_degrees*n_var, n_vertex_max*n_degrees*n_var)
real*8     :: RHS_p(n_plane, n_vertex_max*n_degrees*n_var)

integer    :: vertex(2), direction(2), xcase2
real*8     :: psi_axis, R_axis, Z_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
logical    :: xpoint2

return
end subroutine boundary_matrix_open
end module mod_boundary_matrix_open
