!> Add condition for the axis directly in the matrix.
!> This is aimed at stabilising numerical noise on the axis.
module mod_fix_axis_nodes
contains

subroutine fix_nodes_on_axis(node_list, element_list, local_elms, n_local_elms, index_min, index_max, a_mat)

  use data_structure
#include "mod_parameters.h"
  implicit none

  ! Subroutine parameters
  integer,                            intent(in)    :: local_elms(*)         !< List of local elements
  integer,                            intent(in)    :: n_local_elms          !< Number of local elements
  integer,                            intent(in)    :: index_min, index_max  !< Min/max index of local elements
  type (type_node_list),              intent(in)    :: node_list             !< List of nodes
  type (type_element_list),           intent(in)    :: element_list          !< List of all elements
  type(type_SP_MATRIX)                              :: a_mat

  ! --- t-derivative and cross st-derivative of the axis nodes
  call set_axis_diagonal(node_list, element_list, local_elms, n_local_elms, index_min, index_max, a_mat, &
                         (/ 3, 4 /), 1.d12)

end subroutine fix_nodes_on_axis


!> Sets the diagonal entries of the degrees dofs(:) of the local axis nodes, all variables and harmonics,
!! to zbig. The entry positions are found on the host (node and element lists are host data); with
!! USE_GPU the values are set in the device copy of a_mat%val, where the matrix is being built.
!! (Their row and column indices are the diagonal ones of the matrix pattern.)
subroutine set_axis_diagonal(node_list, element_list, local_elms, n_local_elms, index_min, index_max, a_mat, &
                             dofs, zbig)

  use data_structure
  use mod_locate_irn_jcn
  use mod_integer_types
#include "mod_parameters.h"
  implicit none

  integer,                  intent(in)    :: local_elms(*), n_local_elms, index_min, index_max
  type (type_node_list),    intent(in)    :: node_list
  type (type_element_list), intent(in)    :: element_list
  type(type_SP_MATRIX)                    :: a_mat
  integer,                  intent(in)    :: dofs(:)
  real*8,                   intent(in)    :: zbig

  integer(kind=int_all), allocatable :: pos(:)
  integer(kind=int_all)              :: ijA_position
  integer                            :: i, iv, id, in, k, inode, index_node, n_tor_local, j, n_pos

  n_tor_local = a_mat%i_tor_max - a_mat%i_tor_min + 1
  allocate(pos(max(1, n_local_elms*n_vertex_max*size(dofs)*n_var*n_tor_local)))

  n_pos = 0
  do i = 1, n_local_elms
    do iv = 1, n_vertex_max
      inode = element_list%element(local_elms(i))%vertex(iv)
      if (.not. node_list%node(inode)%axis_node) cycle
      do id = 1, size(dofs)
        index_node = node_list%node(inode)%index(dofs(id))
        if (index_node < index_min .or. index_node > index_max) cycle
        call locate_irn_jcn(index_node, index_node, index_min, index_max, ijA_position, a_mat)
        do in = a_mat%i_tor_min, a_mat%i_tor_max
          do k = 1, n_var
            j = (k-1)*n_tor_local + in - a_mat%i_tor_min + 1          ! row (= column) in the node block
            n_pos = n_pos + 1
            pos(n_pos) = ijA_position - 1 + int(j-1, int_all)*n_var*n_tor_local + j
            a_mat%irn(pos(n_pos)) = n_tor_local*n_var*(index_node-1) + j
            a_mat%jcn(pos(n_pos)) = n_tor_local*n_var*(index_node-1) + j
          end do
        end do
      end do
    end do
  end do

  if (n_pos > 0) then
#ifdef USE_GPU
    !$omp target teams distribute parallel do map(to: pos(1:n_pos), a_mat%val(:))
#endif
    do i = 1, n_pos
      a_mat%val(pos(i)) = zbig
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif
  end if

  deallocate(pos)

end subroutine set_axis_diagonal

end module mod_fix_axis_nodes
