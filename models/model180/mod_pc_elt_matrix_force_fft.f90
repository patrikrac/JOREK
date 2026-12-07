!> model180 (stellarator equilibrium import) never runs the physics PC: this
!! stub lets a USE_PETSC build link and stops if W or M_rho is ever requested.
module mod_pc_elt_matrix_force_fft

  implicit none
  private

  public :: pc_elt_matrix_force_fft, pc_elt_matrix_mass_rho, pc_elt_matrix_eta, pc_elt_matrix_moments

contains

subroutine pc_elt_matrix_force_fft(element, nodes, ELM, ELM_v)

  use mod_parameters
  use data_structure, only: type_element, type_node

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees), intent(out) :: ELM
  !> v_par's sound-wave Schur terms (model600 only): unused, the common interface
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees, 3), intent(out), optional :: ELM_v

  ELM = 0.d0
  if (present(ELM_v)) ELM_v = 0.d0
  write(*,'(A)') "[Physics PC] FATAL: model180 has no force operator; run the physics PC with model183"
  stop 1

end subroutine pc_elt_matrix_force_fft

subroutine pc_elt_matrix_mass_rho(element, nodes, ELM)

  use mod_parameters
  use data_structure, only: type_element, type_node

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees), intent(out) :: ELM

  ELM = 0.d0
  write(*,'(A)') "[Physics PC] FATAL: model180 has no inertia matrix for the vorticity-space Schur PC"
  stop 1

end subroutine pc_elt_matrix_mass_rho

!> The resistive line bending of vs_lumped (model199 and model600 only): the common interface.
subroutine pc_elt_matrix_eta(element, nodes, ELM_m, ELM_k, ELM_h, ELM_p)

  use mod_parameters
  use data_structure, only: type_element, type_node

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees), intent(out) :: ELM_m, ELM_k
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees), intent(out), optional :: ELM_h
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees, 2), intent(out), optional :: ELM_p

  ELM_m = 0.d0; ELM_k = 0.d0
  if (present(ELM_h)) ELM_h = 0.d0
  if (present(ELM_p)) ELM_p = 0.d0
  write(*,'(A)') "[Physics PC] FATAL: model180 has no resistive line bending for the vorticity-space Schur PC"
  stop 1

end subroutine pc_elt_matrix_eta

!> The moment form of the line bending of vs_lumped (model199 only): the common interface.
subroutine pc_elt_matrix_moments(element, nodes, inner, weight, ELM, damp, ELM_r)

  use mod_parameters
  use data_structure, only: type_element, type_node

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  logical,            intent(in) :: inner
  real*8,             intent(in) :: weight
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees, 3), intent(out) :: ELM
  integer,            intent(in), optional :: damp
  real*8, dimension(n_tor*n_vertex_max*n_degrees, n_tor*n_vertex_max*n_degrees, 2), intent(out), optional :: ELM_r

  ELM = 0.d0
  if (present(ELM_r)) ELM_r = 0.d0
  write(*,'(A)') "[Physics PC] FATAL: model180 has no moment form of the line bending for the vorticity-space Schur PC"
  stop 1

end subroutine pc_elt_matrix_moments

end module mod_pc_elt_matrix_force_fft
