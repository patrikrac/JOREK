module mod_color_elements

    implicit none 

    contains
    
    subroutine color_elements_greedy(node_list, element_list, local_elms, n_local_elms, n_colors, batch_size_max, a_mat)
        use data_structure
        use mod_ch_node_struct
#include "mod_parameters.h"
        implicit none
    
        ! Input arguments
        type (type_node_list)          :: node_list
        type (type_element_list)       :: element_list
    
        integer ::  local_elms(*), n_local_elms
        integer, intent(inout) :: n_colors 
        integer :: batch_size_max
    
        type(type_SP_MATRIX)           :: a_mat
        
    
    
        ! Local variables
        type (type_element)            :: element, nelement
        type (type_node)               :: nodes(n_vertex_max)
        integer, dimension(n_vertex_max)   :: node_out
        integer :: ife
        integer :: ielm, inode, iv, ik, ic
        integer :: index, index_local
        integer :: my_index_max, my_index_min, my_index_size !< Relevant information about the local indices/DOFs
    
        type(type_index_colors), dimension(a_mat%my_ind_size) :: color_index_list !< List that stores all colors already associated to each (local) index/DOF
        integer, dimension(:), allocatable                :: color_count !< Allocatable list to keep count of the number of elements per color (used for balancing the sets)
        integer, dimension(:), allocatable                :: color_count_tmp !< Allocatable list to copy entries back and forth (inefficient but acceptable given the small load)
        logical, dimension(:), allocatable                :: available_colors !< Array that each iteration stores the avaliable colors for each element
    
        integer, dimension(:), allocatable                :: tmp !< Temporary array for memory swaps
    
        integer                            :: my_id, ierr
    
    
        my_index_max = a_mat%my_ind_max
        my_index_min = a_mat%my_ind_min
        my_index_size = a_mat%my_ind_size
    
        call MPI_COMM_RANK(a_mat%comm, my_id, ierr)
    
       
        ! Initialize color count to zero for n+1 colors (+1 to have extra space for one additional color)
        allocate(color_count(n_colors + 1))
        color_count = 0
    
        do ife = 1, n_local_elms
    
            ! Set all avaliable colors to true 
            allocate(available_colors(n_colors + 1))
            available_colors = .true.
    
            ! Get the local element and nodes
            ielm = local_elms(ife)
            element = element_list%element(ielm)
            do iv = 1, n_vertex_max
                inode     = element%vertex(iv)
                nodes(iv) = node_list%node(inode)
            enddo
    
            call Ch_node_struct(ielm, element, nodes, node_out) !  Processing  "constrained nodes"
    
            ! Loop over the DOFs of the element
            do iv = 1, n_vertex_max
                inode = node_out(iv)
    
                do ik = 1, n_degrees
                    index = node_list%node(inode)%index(ik)
                    index_local = index - my_index_min + 1
    
                    ! Check if node is local
                    if ((index .ge. my_index_min) .and. (index .le. my_index_max)) then
                        
                        do ic = 1, color_index_list(index_local)%n_colors
                            available_colors(color_index_list(index_local)%colors(ic)) = .false.
                        enddo ! n_colors
    
                    endif
    
                enddo ! n_degrees
    
            enddo ! n_vertex_max
    
    
            ! Choose the first avaliable color
            do ic = 1, n_colors+1
                if (available_colors(ic) .and. (color_count(ic) .lt. batch_size_max)) then
                    element_list%element(ielm)%color = ic
                    color_count(ic) = color_count(ic) + 1
                    exit
                endif
            enddo
    
            ! Assign the color to all indices of the element
            do iv = 1, n_vertex_max
                inode = node_out(iv)
    
                do ik = 1, n_degrees
                    index = node_list%node(inode)%index(ik)
                    index_local = index - my_index_min + 1
    
                    ! Check if node is local
                    if ((index .ge. my_index_min) .and. (index .le. my_index_max)) then
                        
                        ! Increase the size of the color_list_index
                        allocate(tmp(color_index_list(index_local)%n_colors))
                        do ic = 1, color_index_list(index_local)%n_colors
                            tmp(ic) = color_index_list(index_local)%colors(ic)
                        enddo ! n_colors
                        if(associated(color_index_list(index_local)%colors)) deallocate(color_index_list(index_local)%colors)
    
                        color_index_list(index_local)%n_colors  = color_index_list(index_local)%n_colors + 1
                        
                        allocate(color_index_list(index_local)%colors(color_index_list(index_local)%n_colors))
    
                        do ic = 1, color_index_list(index_local)%n_colors - 1
                            color_index_list(index_local)%colors(ic) = tmp(ic)
                        enddo ! n_colors
    
                        color_index_list(index_local)%colors(color_index_list(index_local)%n_colors) = element_list%element(ielm)%color
                        if(allocated(tmp)) deallocate(tmp)
                    endif
    
                enddo ! n_degrees
    
            enddo ! n_vertex_max
    
            ! Add an additional color if the situation demands it
            if (element_list%element(ielm)%color == n_colors + 1) then
                n_colors = n_colors + 1
                allocate(color_count_tmp(n_colors))
                do ic = 1, n_colors
                    color_count_tmp(ic) = color_count(ic)
                enddo
                if(allocated(color_count)) deallocate(color_count)
    
                allocate(color_count(n_colors + 1))
                do ic = 1, n_colors
                    color_count(ic) = color_count_tmp(ic)
                enddo
                color_count(n_colors + 1) = 0
                if(allocated(color_count_tmp)) deallocate(color_count_tmp)
            endif
    
            deallocate(available_colors)
    
        enddo ! n_local_elms

        deallocate(color_count)

        ! The colour lists are pointer components: free them (an automatic array does not)
        do index_local = 1, my_index_size
            if (associated(color_index_list(index_local)%colors)) deallocate(color_index_list(index_local)%colors)
        enddo

    end subroutine color_elements_greedy


    subroutine group_elements(local_elms_grouped, group_start_idx, group_size, n_groups, max_batch_elms, local_elms, n_local_elms, element_list, use_coloring)
        use data_structure
    
        implicit none
    
        ! Input parameters
        integer ::  group_start_idx(n_groups), group_size(n_groups), n_groups
        integer ::  local_elms_grouped(n_local_elms), n_local_elms
        integer, intent(out) :: max_batch_elms
        integer, dimension(:), pointer :: local_elms
        type (type_element_list)       :: element_list
        logical :: use_coloring
        
        ! Internal variables
        integer :: i, ielm
        integer :: color, icolor
        integer :: batch_start, batch_end

    
        local_elms_grouped(1:n_local_elms) = 0
        group_size(1:n_groups) = 0
        group_start_idx(1:n_groups) = 0
    
        if (use_coloring) then
            ! Compute the batchsizes for each color
            do i = 1,n_local_elms
                ielm = local_elms(i)
                color = element_list%element(ielm)%color
                
                group_size(color) = group_size(color) + 1
            enddo
    
            ! Compute starting indices
            do i = 2,n_groups
                group_start_idx(i) = group_start_idx(i-1) + group_size(i-1)
            enddo
    
            ! Assemble the element list
            do color = 1,n_groups
                icolor = group_start_idx(color) + 1
    
                do i = 1,n_local_elms
                    ielm = local_elms(i)
                    if (color .eq. element_list%element(ielm)%color) then
                        local_elms_grouped(icolor) = ielm
                        icolor = icolor + 1
                    endif
                enddo
            enddo
            max_batch_elms = maxval(group_size)
    
        else

            max_batch_elms = ceiling(real(n_local_elms)/real(n_groups))

            do i = 1,n_local_elms
                local_elms_grouped(i) = local_elms(i)
            enddo
        
            do i = 1,n_groups
                batch_start = (i-1) * max_batch_elms
                batch_end = i * max_batch_elms
                
                if (batch_end .gt. n_local_elms) batch_end = n_local_elms
        
                group_size(i) = max(0, batch_end-batch_start)
                group_start_idx(i) = batch_start
            enddo
            
        endif
    
    
    end subroutine group_elements
    
end module mod_color_elements
