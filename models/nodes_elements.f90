!> Data structures representing the grid elements and nodes.
module nodes_elements
  
  use data_structure
#include "mod_parameters.h"
  use mod_parameters
  
  type (type_node_list),       target :: node_list      !< List of grid nodes.
  type (type_node_list_SoA),   target :: node_list_soa
  type (type_element_list),    target :: element_list   !< List of grid elements.
  type (type_element_list_SoA),target :: element_list_soa
  type (type_bnd_element_list),target :: bnd_elm_list   !< List of boundary elements.
  type (type_bnd_node_list),   target :: bnd_node_list  !< List of boundary nodes.

  type (type_node_list),       pointer :: aux_node_list=>null()  !< List of grid nodes (used for particle moments)
  type (type_node_list_soa),   pointer :: aux_node_list_soa=>null()    
#ifdef IMPORT_PERTURBATIONS
  type (type_node_list)        :: node_list2      !< List of grid nodes.
  type (type_element_list)     :: element_list2   !< List of grid elements.
#endif  
  
end module nodes_elements
