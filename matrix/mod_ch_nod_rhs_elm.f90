!*****************************************************************************
!        Modifications of the stiffness matrix and RHS                       *
!*****************************************************************************
module mod_ch_nod_rhs_elm
  implicit none
contains  
subroutine Ch_nod_rhs_elm(i_element, element,nodes,element_father,nodes_father,ELM,RHS,node_out)
#include "mod_parameters.h"
  use mod_parameters
  use data_structure
  use mod_basisfunctions
  
  implicit none

  type (type_element)   :: element
  type (type_element)   :: element_father
  type (type_node)      :: nodes(n_vertex_max)
  type (type_node)      :: nodes_father(n_vertex_max)

  real*8, dimension (:,:)  :: ELM
  real*8, dimension (:)    :: RHS
  real*8, dimension(n_vertex_max*n_var*n_degrees*n_tor,&
                 n_vertex_max*n_var*n_degrees*n_tor)    :: ELM_bis, ELM_tr, C_matrix

  real*8, dimension(n_vertex_max*n_var*n_degrees*n_tor) :: RHS_bis
  real*8, dimension(4,n_degrees)                :: H, H_s, H_t, H_st
  real*8, dimension(2,4)                        :: c, dc_ds, dc_dt, d2c_dsdt
  real*8                                        :: lambda, mu,h_u,h_v,h_w
                                            
  integer, dimension(n_vertex_max)              :: pr, pos_node_constrained
  integer, dimension(n_vertex_max)              :: node_out
  integer, dimension(2,2)                       :: pos_parent, parent
  integer                                       :: i_element,index_elm,my_id
  integer                                       :: pos1, pos2, prj, n_constrained, i_constrained 
  integer                                       :: i_tor,i_shift,i_var1,i_var,i_shift1,i_order,i_order1
  integer                                       :: i,j,k,l,n,p



  

  do j = 1, n_vertex_max           
       node_out(j)=0
  end do 

  n_constrained = 0
  i_constrained = 0
  pos_node_constrained = 0
 

  do j = 1, n_vertex_max
       
        if (.not. nodes(j)%constrained) then
        
          node_out(j)=element%vertex(j)    
        
        else

           !*****************************************************************************
           ! Processing  "constrained nodes"
           !*****************************************************************************


	  ! write(*,*) '**********************************'
          ! write(*,*) '*chgt nodes "construct": element *',i_element
          ! write(*,*) '**********************************'
        
	    i_constrained = 1
	    n_constrained = n_constrained + 1
	    pos_node_constrained(n_constrained) = j                           ! Position of the constrained node in 'i_element'
	    
	    parent(n_constrained,1) = nodes(j)%parents(1)
	    parent(n_constrained,2) = nodes(j)%parents(2)
 
	    do k = 1, n_vertex_max   
	         
		 if(element%vertex(k) == parent(n_constrained,1)) then
		      pos_parent(n_constrained,1) = k
		      pos_parent(n_constrained,2) = j		      
		   else if (element%vertex(k) == parent(n_constrained,2)) then
	              parent(n_constrained,1) = nodes(j)%parents(2)
	              parent(n_constrained,2) = nodes(j)%parents(1)	
		      pos_parent(n_constrained,1) = k                         !position of the node that belongs to        "i_element"
		      pos_parent(n_constrained,2) = j	                      !position of the node that  not  belongs to  "i_element"   
		 end if    
	    end do    

    
       node_out(j)=parent(n_constrained,2)
      	    
       end if	    
  end do



!*****************************************************************************
!                Connectivity matrix C_matrix
!*****************************************************************************

  if(i_constrained == 1) then

       C_matrix = 0.
	
       do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
	
	    C_matrix(i,i) = 1.
	
       end do
    

       do j = 1, n_constrained 
  	    
	    prj = pr(pos_node_constrained(j))
          
	    
            !******************************************************************
       	    ! Coefficients of the linear relation between the values at       *
            ! constrained node  and those of both parents                     *
	    !******************************************************************
	    
            
            lambda = nodes(pos_node_constrained(j))%ref_lambda
	    mu     = nodes(pos_node_constrained(j))%ref_mu
	    index_elm  = nodes(pos_node_constrained(j))%parent_elem
           
	    call basisfunctions(lambda, mu, H, H_s, H_t, H_st)
	    	    
	           
		

	    h_u = 1.
	    h_v = 1.
	    h_w = h_u*h_v 
            

           
           
            do k = 1, n_vertex_max           
                 
		 pr(k) = element_father%vertex(k)
	 
		 do p = 1, 2
		      if(pr(k)==parent(j,p)) then
	       
        	           do l = 1, n_degrees
	                       
	                        c(p,l) 	 	= (H(k,l)*element_father%size(k,l))
		                dc_ds(p,l) 	= (H_s(k,l)*element_father%size(k,l)) / (3.*h_u)
		                dc_dt(p,l)	= (H_t(k,l)*element_father%size(k,l)) / (3.*h_v)
		                d2c_dsdt(p,l)	= (H_st(k,l)*element_father%size(k,l))/ (9.*h_w)
				
	                   end do 
	              end if 
                    
		 end do
            end do 
             

	    
	    !*****************************************************
	    ! Modification des coefficients de la matrice ELM
	    !*****************************************************
	    	    	    	   
	    
  
	    Pos1 = (pos_parent(j,1)-1)*n_degrees*n_var*n_tor +1 ! Position of parent node that is in element
            Pos2 = (pos_parent(j,2)-1)*n_degrees*n_var*n_tor +1 ! Position of parent node that is outside of element
           
	   ! print*,"pos1",i_element,j,Pos1,Pos2
	      
	   ! stop
                do i_order = 1, n_degrees
	        
                   do i_tor = 1, n_tor
                     
                      C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 0,:) = 0.
		      C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 1,:) = 0.
	              C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 2,:) = 0.
		      C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 3,:) = 0.
                      C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 4,:) = 0.
                      C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 5,:) = 0.
                  
                  
                   enddo 
                enddo

	    do k = 1, n_degrees
	         
                 do i_var = 1, n_var   
	              
                      i_shift1 = n_var*(k-1)*n_tor +n_tor*(i_var-1)
                     
                      
	              do i_tor = 1, n_tor
	             
	    	            C_matrix(Pos2+0*n_tor       +n_tor*(i_var-1)+(i_tor-1), Pos1+ i_shift1 + (i_tor-1)) = c(1,k) 	  
	    	            C_matrix(Pos2+0*n_tor       +n_tor*(i_var-1)+(i_tor-1), Pos2+ i_shift1 + (i_tor-1)) = c(2,k)	
                                          
	    	            C_matrix(Pos2+1*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = dc_ds(1,k)    
	    	            C_matrix(Pos2+1*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = dc_ds(2,k) 	  
	    	  
	    	            C_matrix(Pos2+2*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = dc_dt(1,k)     
	    	            C_matrix(Pos2+2*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = dc_dt(2,k)    

            	            C_matrix(Pos2+3*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = d2c_dsdt(1,k) 
	    	            C_matrix(Pos2+3*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = d2c_dsdt(2,k) 
                          
                      
		      end do 
		 end do  
                
            end do         
         
       end do 
      
      
     
     
       ELM_bis = 0.
       ELM_tr  = 0.  
       RHS_bis = 0.  
       
            !***********************************************************
            !Right multprlication of the stiffness matrix  by C_matrix *
            !***********************************************************

       do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor

            do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor

                 do n = 1, n_var*n_degrees*(n_vertex_max)*n_tor

                      ELM_bis(i,k) = ELM_bis(i,k) + ELM(i,n)*C_matrix(n,k)

                 enddo  
   
            enddo

       enddo

            !************************************************************************
            !Left multprlication of the stiffness matrix by the transposed C_matrix *
            !************************************************************************

       do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor

            do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor

                 do n = 1, n_var*n_degrees*(n_vertex_max)*n_tor

                      ELM_tr(i,k) = ELM_tr(i,k) + C_matrix(n,i)*ELM_bis(n,k)

                 enddo     

            enddo

       enddo

            !*******************************************************************
            !Left multprlication of the load vector by the transposed C_matrix *
            !*******************************************************************


       do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor

            do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor

		    RHS_bis(i) = RHS_bis(i) + C_matrix(k,i)*RHS(k) 
		
	    enddo
          
       enddo	    

       ELM= ELM_tr
       RHS = RHS_bis
      
      
      
  end if
  

  return


end subroutine Ch_nod_rhs_elm

#ifdef USE_GPU
subroutine Ch_nod_rhs_elm_gpu(local_elms, max_batch_size, n_batch_elms, batch_start, ELM, RHS, node_out_batch, harmonic_matrix)
#include "mod_parameters.h"
  use mod_parameters
     use data_structure
     use mod_basisfunctions
     use phys_module
     use nodes_elements
     
     implicit none

     integer, dimension(:), pointer      :: local_elms
     integer                             :: max_batch_size, n_batch_elms
     integer                             :: batch_start 

     real*8   :: ELM(1:n_tor*n_vertex_max*(n_order+1)*n_var, 1:n_tor*n_vertex_max*(n_order+1)*n_var, max_batch_size)
     real*8   :: RHS(1:n_tor*n_vertex_max*(n_order+1)*n_var, max_batch_size)

     integer, dimension(n_vertex_max, max_batch_size)   :: node_out_batch
     logical,            intent(in)     :: harmonic_matrix

     integer :: ife, iv
     integer    :: ielm, i_father, inode, inode_father 

     type (type_element)               :: element
     type (type_node)                  :: nodes(n_vertex_max), aux_nodes(n_vertex_max)
     type (type_element)               :: element_father
     type (type_node)                  :: nodes_father(n_vertex_max)

     real*8, dimension(n_vertex_max*n_var*n_degrees*n_tor,&
     n_vertex_max*n_var*n_degrees*n_tor)    :: ELM_bis, ELM_tr, C_matrix

     real*8, dimension(n_vertex_max*n_var*n_degrees*n_tor) :: RHS_bis
     real*8, dimension(4,n_degrees)                :: H, H_s, H_t, H_st
     real*8, dimension(2,4)                        :: c, dc_ds, dc_dt, d2c_dsdt
     real*8                                        :: lambda, mu,h_u,h_v,h_w
                                   
     integer, dimension(n_vertex_max)              :: pr, pos_node_constrained
     integer, dimension(2,2)                       :: pos_parent, parent
     integer                                       :: i_element,index_elm,my_id
     integer                                       :: pos1, pos2, prj, n_constrained, i_constrained 
     integer                                       :: i_tor,i_shift,i_var1,i_var,i_shift1,i_order,i_order1
     integer                                       :: i,j,k,l,n,p

     do ife = 1, n_batch_elms
    
          ! --- Get element
          ielm = local_elms(batch_start + ife)
          element = element_list%element(ielm)
          
          ! --- Define nodes (mhd_sim% depends on whether our element has been refined)
          if (refinement .and. .not. harmonic_matrix) then
            i_father = element_list%element(ielm)%father
            if (i_father .ne. 0) then
              element_father = element_list%element(i_father)
              do iv = 1, n_vertex_max
                inode_father=element_father%vertex(iv)
                nodes_father(iv) = node_list%node(inode_father)
              enddo
            endif
          else
            do iv = 1, n_vertex_max
             inode   = element%vertex(iv)
             nodes(iv) = node_list%node(inode)
             aux_nodes(iv) = aux_node_list%node(inode)
            enddo
          endif

          do j = 1, n_vertex_max           
               node_out_batch(j,ife)=0
          end do 
        
          n_constrained = 0
          i_constrained = 0
          pos_node_constrained = 0
         
        
          do j = 1, n_vertex_max
               
                if (.not. nodes(j)%constrained) then
                
                  node_out_batch(j,ife)=element%vertex(j)    
                
                else
        
                   !*****************************************************************************
                   ! Processing  "constrained nodes"
                   !*****************************************************************************
        
        
               ! write(*,*) '**********************************'
                  ! write(*,*) '*chgt nodes "construct": element *',i_element
                  ! write(*,*) '**********************************'
                
                 i_constrained = 1
                 n_constrained = n_constrained + 1
                 pos_node_constrained(n_constrained) = j                           ! Position of the constrained node in 'i_element'
                 
                 parent(n_constrained,1) = nodes(j)%parents(1)
                 parent(n_constrained,2) = nodes(j)%parents(2)
         
                 do k = 1, n_vertex_max   
                      
                   if(element%vertex(k) == parent(n_constrained,1)) then
                        pos_parent(n_constrained,1) = k
                        pos_parent(n_constrained,2) = j		      
                     else if (element%vertex(k) == parent(n_constrained,2)) then
                           parent(n_constrained,1) = nodes(j)%parents(2)
                           parent(n_constrained,2) = nodes(j)%parents(1)	
                        pos_parent(n_constrained,1) = k                         !position of the node that belongs to        "i_element"
                        pos_parent(n_constrained,2) = j	                      !position of the node that  not  belongs to  "i_element"   
                   end if    
                 end do    
        
            
               node_out_batch(j,ife)=parent(n_constrained,2)
                       
               end if	    
          end do
        
        
        
        !*****************************************************************************
        !                Connectivity matrix C_matrix
        !*****************************************************************************
        
          if(i_constrained == 1) then
        
               C_matrix = 0.
             
               do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
             
                 C_matrix(i,i) = 1.
             
               end do
            
        
               do j = 1, n_constrained 
                   
                 prj = pr(pos_node_constrained(j))
                  
                 
                    !******************************************************************
                        ! Coefficients of the linear relation between the values at       *
                    ! constrained node  and those of both parents                     *
                 !******************************************************************
                 
                    
                    lambda = nodes(pos_node_constrained(j))%ref_lambda
                 mu     = nodes(pos_node_constrained(j))%ref_mu
                 index_elm  = nodes(pos_node_constrained(j))%parent_elem
                   
                 call basisfunctions(lambda, mu, H, H_s, H_t, H_st)
                          
                        
                  
        
                 h_u = 1.
                 h_v = 1.
                 h_w = h_u*h_v 
                    
        
                   
                   
                    do k = 1, n_vertex_max           
                         
                   pr(k) = element_father%vertex(k)
              
                   do p = 1, 2
                        if(pr(k)==parent(j,p)) then
                    
                                do l = 1, n_degrees
                                    
                                     c(p,l) 	 	= (H(k,l)*element_father%size(k,l))
                                  dc_ds(p,l) 	= (H_s(k,l)*element_father%size(k,l)) / (3.*h_u)
                                  dc_dt(p,l)	= (H_t(k,l)*element_father%size(k,l)) / (3.*h_v)
                                  d2c_dsdt(p,l)	= (H_st(k,l)*element_father%size(k,l))/ (9.*h_w)
                            
                                end do 
                           end if 
                            
                   end do
                    end do 
                     
        
                 
                 !*****************************************************
                 ! Modification des coefficients de la matrice ELM
                 !*****************************************************
                                           
                 
          
                 Pos1 = (pos_parent(j,1)-1)*n_degrees*n_var*n_tor +1 ! Position of parent node that is in element
                    Pos2 = (pos_parent(j,2)-1)*n_degrees*n_var*n_tor +1 ! Position of parent node that is outside of element
                   
                ! print*,"pos1",i_element,j,Pos1,Pos2
                   
                ! stop
                        do i_order = 1, n_degrees
                     
                           do i_tor = 1, n_tor
                             
                              C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 0,:) = 0.
                        C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 1,:) = 0.
                           C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 2,:) = 0.
                        C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 3,:) = 0.
                              C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 4,:) = 0.
                              C_matrix(Pos2 + n_var*(i_order-1)*n_tor +n_var*(i_tor-1)+ 5,:) = 0.
                          
                          
                           enddo 
                        enddo
        
                 do k = 1, n_degrees
                      
                         do i_var = 1, n_var   
                           
                              i_shift1 = n_var*(k-1)*n_tor +n_tor*(i_var-1)
                             
                              
                           do i_tor = 1, n_tor
                          
                                  C_matrix(Pos2+0*n_tor       +n_tor*(i_var-1)+(i_tor-1), Pos1+ i_shift1 + (i_tor-1)) = c(1,k) 	  
                                  C_matrix(Pos2+0*n_tor       +n_tor*(i_var-1)+(i_tor-1), Pos2+ i_shift1 + (i_tor-1)) = c(2,k)	
                                                  
                                  C_matrix(Pos2+1*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = dc_ds(1,k)    
                                  C_matrix(Pos2+1*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = dc_ds(2,k) 	  
                        
                                  C_matrix(Pos2+2*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = dc_dt(1,k)     
                                  C_matrix(Pos2+2*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = dc_dt(2,k)    
        
                                     C_matrix(Pos2+3*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos1 +i_shift1 + (i_tor-1)) = d2c_dsdt(1,k) 
                                  C_matrix(Pos2+3*n_var*n_tor +n_tor*(i_var-1)+(i_tor-1), Pos2 +i_shift1 + (i_tor-1)) = d2c_dsdt(2,k) 
                                  
                              
                        end do 
                   end do  
                        
                    end do         
                 
               end do 
              
              
             
             
               ELM_bis = 0.
               ELM_tr  = 0.  
               RHS_bis = 0. 
               
               !$omp target data map(to: ELM_bis, ELM_tr, RHS_bis, C_matrix)
               
                    !***********************************************************
                    !Right multprlication of the stiffness matrix  by C_matrix *
                    !***********************************************************
               !$omp target teams distribute parallel do collapse(2)
               do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                    do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                         do n = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                              ELM_bis(i,k) = ELM_bis(i,k) + ELM(i,n, ife)*C_matrix(n,k)
        
                         enddo  
           
                    enddo
        
               enddo
               !$omp end target teams distribute parallel do 
        
                    !************************************************************************
                    !Left multprlication of the stiffness matrix by the transposed C_matrix *
                    !************************************************************************
               !$omp target teams distribute parallel do collapse(2)
               do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                    do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                         do n = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                              ELM_tr(i,k) = ELM_tr(i,k) + C_matrix(n,i)*ELM_bis(n,k)
        
                         enddo     
        
                    enddo
        
               enddo
               !$omp end target teams distribute parallel do 
        
                    !*******************************************************************
                    !Left multprlication of the load vector by the transposed C_matrix *
                    !*******************************************************************
        
               !$omp target teams distribute parallel do 
               do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                    do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                      RHS_bis(i) = RHS_bis(i) + C_matrix(k,i)*RHS(k, ife) 
                  
                 enddo
                  
               enddo
               !$omp end target teams distribute parallel do 	    
               
               !$omp target teams distribute parallel do collapse(2)
               do i = 1, n_var*n_degrees*(n_vertex_max)*n_tor
        
                    do k = 1, n_var*n_degrees*(n_vertex_max)*n_tor
                         ELM(i,k,ife) = ELM_tr(i,k)
                         RHS(i, ife) = RHS_bis(i)
                    enddo 
               enddo
               !$omp end target teams distribute parallel do 

              
              !$omp end target data
              
          end if

     enddo ! loop over ife

     !$omp target update to(node_out_batch)

     return
end subroutine Ch_nod_rhs_elm_gpu
#endif 
end module mod_ch_nod_rhs_elm
