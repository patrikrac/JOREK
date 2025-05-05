module mod_elt_matrix_fft_gpu
    implicit none
    contains

    subroutine element_matrix_fft_kern(local_elms, max_batch_size, n_batch_elms, batch_start, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                                  ELM, RHS, ELM_p, ELM_n, ELM_k, ELM_kn, RHS_p, RHS_k, &
                                  eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t, &
                                  i_tor_min, i_tor_max, harmonic_matrix, ELM_pnn, element_opt, nodes_opt, aux_nodes_opt)
    
      use constants
      use mod_parameters
      use data_structure
      use gauss
      use basis_at_gaussian
      use phys_module
      use nodes_elements
      use tr_module
      use diffusivities, only: get_dperp, get_zkperp
      use corr_neg
      use equil_info, only : get_psi_n
      use mod_sources
#ifdef USE_GPU
      use mod_elm_apply_fft_gpu, only: ELM_apply_fft
#else
      use mod_elm_apply_fft, only: ELM_apply_fft
#endif
    
      use omp_lib
    
      implicit none
    
      ! Input parameters
      type (type_element), optional       :: element_opt
      type (type_node), optional          :: nodes_opt(n_vertex_max), aux_nodes_opt(n_vertex_max)
      
      integer, dimension(:), pointer      :: local_elms
      integer                             :: max_batch_size, n_batch_elms
      integer                             :: batch_start 
    
#define DIM0 n_tor*n_vertex_max*n_degrees*n_var
    
      real*8, dimension (DIM0,DIM0, max_batch_size)       :: ELM
      real*8, dimension (DIM0, max_batch_size)            :: RHS
      integer                , intent(in) :: i_tor_min, i_tor_max
      logical                 , intent(in) :: harmonic_matrix
    
      ! Local parameters
      type (type_element)        :: element
      type (type_node)                  :: nodes(n_vertex_max), aux_nodes(n_vertex_max)
      type (type_element)               :: element_father
      type (type_node)                  :: nodes_father(n_vertex_max)
      integer    :: ielm, i_father, inode, inode_father
    
      integer    :: ife, iv, i, j, ms, mt, mp, k, l, index_ij, index_kl, index, index_k, index_m, m, ik, xcase2
      integer    :: in, im, ij1, ij2, ij3, ij4, ij5, ij6, kl1, kl2, kl3, kl4, kl5, kl6
      real*8     :: wst, xjac, xjac_x, xjac_y, xjac_s, xjac_t, BigR, r2, phi, eps_cyl
      real*8     :: current_source(n_gauss,n_gauss, n_batch_elms),particle_source(n_gauss,n_gauss,n_batch_elms),heat_source(n_gauss,n_gauss,n_batch_elms)
      real*8     :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2), dj_dpsi, dj_dz
      real*8     :: Bgrad_rho_star,     Bgrad_rho,     Bgrad_T_star,  Bgrad_T, BB2
      real*8     :: Bgrad_rho_star_psi, Bgrad_rho_psi, Bgrad_rho_rho, Bgrad_T_star_psi, Bgrad_T_psi, Bgrad_T_T, BB2_psi
      real*8     :: Bgrad_rho_rho_n, Bgrad_T_T_n, Bgrad_rho_k_star, Bgrad_T_k_star
      real*8     :: D_prof, ZK_prof, psi_norm
      real*8     :: rhs_ij_1,   rhs_ij_2,   rhs_ij_3,   rhs_ij_4,   rhs_ij_5,   rhs_ij_6
      real*8     :: rhs_ij_5_k, rhs_ij_6_k
      real*8     :: rhs_stab_1, rhs_stab_2, rhs_stab_3, rhs_stab_4, rhs_stab_5, rhs_stab_6
    
      real*8     :: v, v_x, v_y, v_s, v_t, v_p, v_ss, v_st, v_tt, v_xx, v_yy, v_xs, v_ys, v_xt, v_yt, v_xy
      real*8     :: ps0, ps0_x, ps0_y, ps0_p,ps0_s,ps0_t,  zj0, zj0_x, zj0_y, zj0_p, zj0_s, zj0_t
      real*8     :: u0, u0_x, u0_y, u0_p, u0_s, u0_t,  w0, w0_x, w0_y, w0_p, w0_s, w0_t
      real*8     :: r0, r0_x, r0_y, r0_p, r0_s, r0_t,  r0_hat, r0_x_hat, r0_y_hat, T0, T0_x, T0_y, T0_p, T0_s, T0_t
      real*8     :: psi, psi_x, psi_y, psi_p, psi_s, psi_t, psi_ss, psi_st, psi_tt, psi_xs, psi_ys, psi_xt, psi_yt, psi_xx, psi_yy
      real*8     :: zj, zj_x, zj_y, zj_p, zj_s, zj_t
      real*8     :: u, u_x, u_y, u_p, u_s, u_t, w, w_x, w_y, w_p, w_s, w_t, w_xx, w_yy
      real*8     :: rho, rho_x, rho_y, rho_s, rho_t, rho_p, rho_hat, rho_x_hat, rho_y_hat, T, T_x, T_y, T_s, T_t, T_p
      real*8     :: w0_xs, w0_xt, w0_ys, w0_yt, w0_xx, w0_yy, w0_xy, w0_ss, w0_tt, w0_st, P0, P0_s, P0_t, P0_x, P0_y
      real*8     :: BigR_x, vv2, eta_T, visco_T, deta_dT, d2eta_d2T, dvisco_dT
      real*8     :: eta_T_ohm, deta_dT_ohm
      real*8     :: amat_11, amat_12, amat_21, amat_22, amat_23, amat_24, amat_25, amat_26, amat_33, amat_31, amat_44, amat_42
      real*8     :: amat_51, amat_52, amat_55, amat_61, amat_62, amat_63, amat_66, amat_16, amat_13
      real*8     :: amat_12_n, amat_23_n, amat_51_k, amat_55_kn, amat_55_k, amat_55_n, amat_61_k, amat_66_kn, amat_66_k, amat_66_n
      real*8     :: amat_stab_11, amat_stab_12, amat_stab_13, amat_stab_14 ,amat_stab_21,amat_stab_22, amat_stab_23, amat_stab_24
      real*8     :: amat_stab_31, amat_stab_32, amat_stab_33, amat_stab_34 ,amat_stab_41,amat_stab_42, amat_stab_43, amat_stab_44
      real*8     :: theta, zeta, delta_u_x, delta_u_y
      logical    :: xpoint2
    
    
#define DIM1 n_plane
#define DIM2 n_vertex_max*n_var*n_degrees
    
      real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_p
      real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_n
      real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_k
      real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_kn
      real*8, dimension(DIM1, DIM2, max_batch_size)       :: RHS_p
      real*8, dimension(DIM1, DIM2, max_batch_size)       :: RHS_k
      real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_pnn
    
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: x_g, x_s, x_t
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: x_ss, x_st, x_tt
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: y_g, y_s, y_t
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: y_ss, y_st, y_tt
    
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_g, eq_s, eq_t
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_p
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_ss, eq_st, eq_tt
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: delta_g, delta_s, delta_t

      if (present(element_opt)) element = element_opt
      if (present(nodes_opt)) nodes = nodes_opt
      if (present(aux_nodes_opt)) aux_nodes = aux_nodes_opt
    
      gamma = 5.d0 / 3.d0
    
      ! --- Take time evolution parameters from phys_module
      theta = time_evol_theta
      !zeta  = time_evol_zeta
      ! change zeta for variable dt
      zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)
    
      current_source  = 0.d0
      particle_source = 0.d0
      heat_source     = 0.d0

#ifdef USE_GPU
    !$omp target data map(to: current_source(:n_gauss,:n_gauss, :n_batch_elms), particle_source(:n_gauss,:n_gauss, :n_batch_elms), heat_source(:n_gauss,:n_gauss, :n_batch_elms), &
    !$omp                   gamma, theta, zeta) &
    !$omp             map(alloc: x_g, x_s, x_t, x_st, x_ss, x_tt, y_g, y_s, y_st, y_ss, y_tt) 
#endif  

#ifdef USE_GPU  
      !$omp target teams distribute parallel do simd collapse(3)
#endif
      do ife = 1,n_batch_elms
        do i = 1, n_tor*n_vertex_max*n_degrees*n_var
          do j = 1, n_tor*n_vertex_max*n_degrees*n_var
            ELM(i, j, ife) = 0.d0
          enddo
        enddo
      enddo
#ifdef USE_GPU
      !$omp end target teams distribute parallel do simd
#endif
        
#ifdef USE_GPU
      !$omp target teams distribute parallel do simd collapse(3)
#endif 
      do ife = 1,n_batch_elms
        do mp = 1, n_plane
          do i=1,n_vertex_max*n_var*n_degrees
            RHS_p(mp,i,ife) = 0.d0
            RHS_k(mp,i,ife) = 0.d0
            do j=1, n_vertex_max*n_var*n_degrees
              ELM_p(mp,i,j,ife) = 0.d0
              ELM_n(mp,i,j,ife) = 0.d0
              ELM_k(mp,i,j,ife) = 0.d0
              ELM_kn(mp,i,j,ife) = 0.d0
            enddo
          enddo
        enddo
      enddo
#ifdef USE_GPU
      !$omp end target teams distribute parallel do simd
#endif
    
#ifdef USE_GPU
      !$omp target teams distribute parallel do simd collapse(5)
#endif
      do ife = 1,n_batch_elms
        do ms=1, n_gauss
          do mt=1, n_gauss
            do mp=1,n_plane
              do k=1,n_var
                x_g(ms,mt,ife)  = 0.d0; x_s(ms,mt,ife)  = 0.d0; x_t(ms,mt,ife)  = 0.d0; x_st(ms,mt,ife)  = 0.d0; x_ss(ms,mt,ife)  = 0.d0; x_tt(ms,mt,ife)  = 0.d0;
                y_g(ms,mt,ife)  = 0.d0; y_s(ms,mt,ife)  = 0.d0; y_t(ms,mt,ife)  = 0.d0; y_st(ms,mt,ife)  = 0.d0; y_ss(ms,mt,ife)  = 0.d0; y_tt(ms,mt,ife)  = 0.d0;
    
                eq_g(mp,k,ms,mt,ife) = 0.d0; eq_s(mp,k,ms,mt,ife) = 0.d0; eq_t(mp,k,ms,mt,ife) = 0.d0; eq_st(mp,k,ms,mt,ife) = 0.d0; eq_ss(mp,k,ms,mt,ife) = 0.d0; eq_tt(mp,k,ms,mt,ife) = 0.d0; eq_p(mp,k,ms,mt,ife) = 0.d0;
                delta_g(mp,k,ms,mt,ife) = 0.d0; delta_s(mp,k,ms,mt,ife) = 0.d0; delta_t(mp,k,ms,mt,ife) = 0.d0
              enddo
            enddo
          enddo
        enddo
      enddo
#ifdef USE_GPU
      !$omp end target teams distribute parallel do simd
#endif

#ifdef USE_GPU
      !$omp target teams private(ife, iv, ielm, element, i_father, element_father, inode, nodes, aux_nodes, inode_father, nodes_father, i, j, ms, mt, mp, k, in)
      !$omp distribute
#endif
      do ife = 1, n_batch_elms

#ifdef USE_GPU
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
#endif
    
        do i=1,n_vertex_max
          do j=1,n_degrees
#ifdef USE_GPU    
            !$omp parallel do simd collapse(2)
#endif
            do ms=1, n_gauss
              do mt=1, n_gauss
    
                x_g(ms,mt,ife)  = x_g(ms,mt,ife)  + nodes(i)%x(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
                x_s(ms,mt,ife)  = x_s(ms,mt,ife)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
                x_t(ms,mt,ife)  = x_t(ms,mt,ife)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)
                x_ss(ms,mt,ife) = x_ss(ms,mt,ife) + nodes(i)%x(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
                x_st(ms,mt,ife) = x_st(ms,mt,ife) + nodes(i)%x(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
                x_tt(ms,mt,ife) = x_tt(ms,mt,ife) + nodes(i)%x(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)
    
                y_g(ms,mt,ife)  = y_g(ms,mt,ife)  + nodes(i)%x(1,j,2) * element%size(i,j) * H(i,j,ms,mt)
                y_s(ms,mt,ife)  = y_s(ms,mt,ife)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_s(i,j,ms,mt)
                y_t(ms,mt,ife)  = y_t(ms,mt,ife)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_t(i,j,ms,mt)
                y_ss(ms,mt,ife) = y_ss(ms,mt,ife) + nodes(i)%x(1,j,2) * element%size(i,j) * H_ss(i,j,ms,mt)
                y_st(ms,mt,ife) = y_st(ms,mt,ife) + nodes(i)%x(1,j,2) * element%size(i,j) * H_st(i,j,ms,mt)
                y_tt(ms,mt,ife) = y_tt(ms,mt,ife) + nodes(i)%x(1,j,2) * element%size(i,j) * H_tt(i,j,ms,mt)
    
              enddo
            enddo
#ifdef USE_GPU    
            !$omp parallel do simd collapse(4)
#endif
            do ms=1, n_gauss
              do mt=1, n_gauss
    
                do mp=1,n_plane
    
                  do k=1,n_var
    
                    do in=1,n_tor
    
                      eq_g(mp,k,ms,mt, ife) = eq_g(mp,k,ms,mt, ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ(in,mp)
    
                      eq_s(mp,k,ms,mt, ife) = eq_s(mp,k,ms,mt, ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt)* HZ(in,mp)
    
                      eq_t(mp,k,ms,mt, ife) = eq_t(mp,k,ms,mt, ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt)* HZ(in,mp)
    
                      eq_p(mp,k,ms,mt, ife) = eq_p(mp,k,ms,mt, ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ_p(in,mp)
    
                      eq_ss(mp,k,ms,mt,ife) = eq_ss(mp,k,ms,mt,ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H_ss(i,j,ms,mt)* HZ(in,mp)
                      eq_st(mp,k,ms,mt,ife) = eq_st(mp,k,ms,mt,ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H_st(i,j,ms,mt)* HZ(in,mp)
                      eq_tt(mp,k,ms,mt,ife) = eq_tt(mp,k,ms,mt,ife) + nodes(i)%values(in,j,k) * element%size(i,j) * H_tt(i,j,ms,mt)* HZ(in,mp)
    
                      delta_g(mp,k,ms,mt,ife) = delta_g(mp,k,ms,mt,ife) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H(i,j,ms,mt)   * HZ(in,mp)
                      delta_s(mp,k,ms,mt,ife) = delta_s(mp,k,ms,mt,ife) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt) * HZ(in,mp)
                      delta_t(mp,k,ms,mt,ife) = delta_t(mp,k,ms,mt,ife) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt) * HZ(in,mp)
    
                    enddo
    
                  enddo
    
                enddo
    
              enddo
            enddo
#ifdef USE_GPU    
            !$omp parallel do collapse(2)
#endif
            do ms=1, n_gauss
              do mt=1, n_gauss
    
                if (keep_current_prof) &
                  call current(xpoint2, xcase2, x_g(ms,mt, ife),y_g(ms,mt,ife), Z_xpoint, eq_g(1,1,ms,mt, ife),psi_axis,psi_bnd,current_source(ms,mt,ife))

                call sources(xpoint2, xcase2, y_g(ms,mt,ife), Z_xpoint, eq_g(1,1,ms,mt, ife),psi_axis,psi_bnd,particle_source(ms,mt,ife),heat_source(ms,mt,ife))
    
              enddo
            enddo
  
          enddo
        enddo
      enddo
#ifdef USE_GPU    
      !$omp end target teams
#endif
    
      !changes deltas for variable time steps
#ifdef USE_GPU
      !$omp target teams distribute parallel do collapse(5) shared(tstep, tstep_prev)
#endif
      do ife = 1,n_batch_elms
        do i = 1,n_plane
          do j= 1,n_var
            do ms = 1,n_gauss
              do mt = 1,n_gauss
                    delta_g(i,j,ms,mt,ife) = delta_g(i,j,ms,mt,ife) * tstep / tstep_prev
                    delta_s(i,j,ms,mt,ife) = delta_s(i,j,ms,mt,ife) * tstep / tstep_prev
                    delta_t(i,j,ms,mt,ife) = delta_t(i,j,ms,mt,ife) * tstep / tstep_prev
              enddo
            enddo
          enddo
        enddo
      enddo
#ifdef USE_GPU
      !$omp end target teams distribute parallel do
#endif



! #ifdef USE_GPU
!   !$omp target teams distribute parallel do simd collapse(4) private(ielm, element, i_father, element_father, inode, nodes, aux_nodes, inode_father, nodes_father, iv, &
!   !$omp                               wst, xjac, xjac_x, xjac_y, BigR, BigR_x, eps_cyl, &
!   !$omp                               ps0, ps0_x, ps0_y, ps0_p, ps0_s, ps0_t, u0, u0_x, u0_y, u0_p, u0_s, u0_t, &
!   !$omp                               vv2, zj0, zj0_x, zj0_y, zj0_p, zj0_s, zj0_t, w0, w0_x, w0_y, w0_p, w0_s, w0_t, w0_ss, w0_st, w0_tt, &
!   !$omp                               w0_xx, w0_yy, w0_xy, r0, r0_x, r0_y, r0_p, r0_s, r0_t, r0_hat, r0_x_hat, r0_y_hat, &
!   !$omp                               T0, T0_x, T0_y, T0_p, T0_s, T0_t, P0, P0_x, P0_y, P0_s, P0_t, delta_u_x, delta_u_y, &
!   !$omp                               eta_T, deta_dT, d2eta_d2T, eta_T_ohm, deta_dT_ohm, visco_T, dvisco_dT, psi_norm, D_prof, ZK_prof, &
!   !$omp                               index_ij, v, v_x, v_y, v_s, v_t, v_p, v_ss, v_tt, v_st, v_xx, v_yy, v_xy, &
!   !$omp                               Bgrad_rho_star, Bgrad_rho_k_star, Bgrad_rho, Bgrad_T_star, Bgrad_T_k_star, Bgrad_T, &
!   !$omp                               BB2, rhs_ij_1, rhs_ij_2, rhs_ij_4, rhs_ij_5, rhs_ij_5_k, rhs_ij_6, rhs_ij_6_k, &
!   !$omp                               ij1, ij2, ij3, ij4, ij5, ij6)
! #endif
!   do ife = 1,n_batch_elms
!     do mp = 1, n_plane          
!       do i=1,n_vertex_max
!         do j=1,n_degrees
 
! #ifdef USE_GPU
!           ielm = local_elms(batch_start + ife)
!           element = element_list%element(ielm)
         
!           ! --- Define nodes (mhd_sim% depends on whether our element has been refined)
!           if (refinement .and. .not. harmonic_matrix) then
      
!             i_father = element_list%element(ielm)%father
      
!             if (i_father .ne. 0) then
!               element_father = element_list%element(i_father)
!               do iv = 1, n_vertex_max
!                 inode_father=element_father%vertex(iv)
!                 nodes_father(iv) = node_list%node(inode_father)
!               enddo
!             endif
    
!           else
           
!             do iv = 1, n_vertex_max
!             inode   = element%vertex(iv)
!             nodes(iv) = node_list%node(inode)
!             aux_nodes(iv) = aux_node_list%node(inode)
!             enddo
    
!           endif
! #endif
    
!           !--------------------------------------------------- sum over the Gaussian integration points
!           do ms=1, n_gauss
      
!             do mt=1, n_gauss
      
!               wst = Wgauss(ms)*Wgauss(mt)
      
!               xjac    = x_s(ms,mt, ife)*y_t(ms,mt,ife)  - x_t(ms,mt,ife)*y_s(ms,mt,ife)
      
!               xjac_x  = (x_ss(ms,mt,ife)*y_t(ms,mt,ife)**2 - y_ss(ms,mt,ife)*x_t(ms,mt,ife)*y_t(ms,mt,ife) - 2.d0*x_st(ms,mt,ife)*y_s(ms,mt,ife)*y_t(ms,mt,ife)   &
!               + y_st(ms,mt,ife)*(x_s(ms,mt,ife)*y_t(ms,mt,ife) + x_t(ms,mt,ife)*y_s(ms,mt,ife))                                               &
!               + x_tt(ms,mt,ife)*y_s(ms,mt,ife)**2 - y_tt(ms,mt,ife)*x_s(ms,mt,ife)*y_s(ms,mt,ife)) / xjac
      
!               xjac_y  = (y_tt(ms,mt,ife)*x_s(ms,mt,ife)**2 - x_tt(ms,mt,ife)*y_s(ms,mt,ife)*x_s(ms,mt,ife) - 2.d0*y_st(ms,mt,ife)*x_t(ms,mt,ife)*x_s(ms,mt,ife)   &
!               + x_st(ms,mt,ife)*(y_t(ms,mt,ife)*x_s(ms,mt,ife) + y_s(ms,mt,ife)*x_t(ms,mt,ife))                                               &
!               + y_ss(ms,mt,ife)*x_t(ms,mt,ife)**2 - x_ss(ms,mt,ife)*y_t(ms,mt,ife)*x_t(ms,mt,ife)) / xjac
      
!               BigR    = x_g(ms,mt, ife)
!               BigR_x  = 1.d0
      
!               eps_cyl = 1.d0          ! for cylinder geometry : epscyl = eps
      

!               ! === mp = 1,n_plane ===
!               ps0   = eq_g(mp,1,ms,mt, ife)
!               ps0_x = (   y_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,1,ms,mt,ife) ) / xjac
!               ps0_y = ( - x_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) + x_s(ms,mt, ife) * eq_t(mp,1,ms,mt, ife) ) / xjac
!               ps0_p = eq_p(mp,1,ms,mt, ife)
!               ps0_s = eq_s(mp,1,ms,mt, ife)
!               ps0_t = eq_t(mp,1,ms,mt, ife)
    
!               u0    = eq_g(mp,2,ms,mt, ife)
!               u0_x  = (   y_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
!               u0_y  = ( - x_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) + x_s(ms,mt,ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
!               u0_p  = eq_p(mp,2,ms,mt,ife)
!               u0_s  = eq_s(mp,2,ms,mt,ife)
!               u0_t  = eq_t(mp,2,ms,mt,ife)
    
!               vv2   = BigR**2 *  ( u0_x * u0_x + u0_y *u0_y  )
    
!               zj0   = eq_g(mp,3,ms,mt,ife)
!               zj0_x = (   y_t(ms,mt, ife) * eq_s(mp,3,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
!               zj0_y = ( - x_t(ms,mt,ife) * eq_s(mp,3,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
!               zj0_p = eq_p(mp,3,ms,mt,ife)
!               zj0_s = eq_s(mp,3,ms,mt,ife)
!               zj0_t = eq_t(mp,3,ms,mt,ife)
    
!               w0    = eq_g(mp,4,ms,mt,ife)
!               w0_x  = (   y_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
!               w0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
!               w0_p  = eq_p(mp,4,ms,mt,ife)
!               w0_s  = eq_s(mp,4,ms,mt,ife)
!               w0_t  = eq_t(mp,4,ms,mt,ife)
!               w0_ss = eq_ss(mp,4,ms,mt,ife)
!               w0_tt = eq_tt(mp,4,ms,mt,ife)
!               w0_st = eq_st(mp,4,ms,mt,ife)
    
!               w0_xx = (w0_ss * y_t(ms,mt,ife)**2 - 2.d0*w0_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + w0_tt * y_s(ms,mt,ife)**2     &
!               + w0_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                              &
!               + w0_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )     / xjac**2              &
!               - xjac_x * (w0_s* y_t(ms,mt,ife) - w0_t * y_s(ms,mt,ife))  / xjac**2
    
!               w0_yy = (w0_ss * x_t(ms,mt,ife)**2 - 2.d0*w0_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + w0_tt * x_s(ms,mt,ife)**2     &
!               + w0_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                              &
!               + w0_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2              &
!               - xjac_y * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )  / xjac**2
    
!               w0_xy = (- w0_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - w0_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                        &
!               + w0_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                           &
!               - w0_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                           &
!               - w0_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2              &
!               - xjac_x * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )   / xjac**2
    
!               r0    = abs(eq_g(mp,5,ms,mt,ife))
!               r0_x  = (   y_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
!               r0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
!               r0_p  = eq_p(mp,5,ms,mt,ife)
!               r0_s  = eq_s(mp,5,ms,mt,ife)
!               r0_t  = eq_t(mp,5,ms,mt,ife)
    
!               r0_hat   = BigR**2 * r0
!               r0_x_hat = 2.d0 * BigR * BigR_x  * r0 + BigR**2 * r0_x
!               r0_y_hat = BigR**2 * r0_y
    
!               T0    = abs(eq_g(mp,6,ms,mt,ife))
!               T0_x  = (   y_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
!               T0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
!               T0_p  = eq_p(mp,6,ms,mt,ife)
!               T0_s  = eq_s(mp,6,ms,mt,ife)
!               T0_t  = eq_t(mp,6,ms,mt,ife)
    
!               P0    = r0 * T0
!               P0_x  = r0_x * T0 + r0 * T0_x
!               P0_y  = r0_y * T0 + r0 * T0_y
!               P0_s  = r0_s * T0 + r0 * T0_s
!               P0_t  = r0_t * T0 + r0 * T0_t
    
!               delta_u_x = (   y_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) - y_s(ms,mt,ife) * delta_t(mp,2,ms,mt,ife) ) / xjac
!               delta_u_y = ( - x_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) + x_s(ms,mt,ife) * delta_t(mp,2,ms,m,ife) ) / xjac
    
!               ! --- Temperature dependent resistivity
!               if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta) then
!                 eta_T     = eta   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 deta_dT   = - eta   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!                 d2eta_d2T =   eta   * (3.75d0) * corr_neg_temp(T0)**(-3.5d0) * T_0**(1.5d0)
!               else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta) then
!                 eta_T     = eta   * (T_max_eta/T_0)**(-1.5d0)
!                 deta_dT   = 0.d0
!                 d2eta_d2T = 0.d0     
!               else
!                 eta_T     = eta
!                 deta_dT   = 0.d0
!                 d2eta_d2T = 0.d0
!               end if
    
!               ! --- Eta for ohmic heating
!               if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta_ohm) then
!                 eta_T_ohm     = eta_ohmic   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 deta_dT_ohm   = - eta_ohmic   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!               else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta_ohm) then
!                 eta_T_ohm     = eta_ohmic   * (T_max_eta_ohm/T_0)**(-1.5d0)
!                 deta_dT_ohm   = 0.    
!               else
!                 eta_T_ohm     = eta_ohmic
!                 deta_dT_ohm   = 0.d0
!               end if
    
!               ! --- Temperature dependent viscosity
!               if ( visco_T_dependent ) then
!                 visco_T   = visco * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 dvisco_dT = - visco * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!               else
!                 visco_T   = visco
!                 dvisco_dT = 0.d0
!               end if
    
!               psi_norm = get_psi_n(ps0, y_g(ms,mt, ife))
    
!               D_prof  = get_dperp (psi_norm)
!               ZK_prof = get_zkperp(psi_norm)
    
!               ! --- Increase diffusivity if very small density/temperature
!               if (xpoint2) then
!                 if (r0 .lt. D_prof_neg_thresh)  then
!                   D_prof  = D_prof_neg
!                 endif
!                 if (T0 .lt. ZK_prof_neg_thresh) then
!                   ZK_prof = ZK_prof_neg
!                 endif
!               endif
      
!               ! === i=1,n_vertex_max; j=1,n_degrees ===
      
!               index_ij = n_var*n_degrees*(i-1) + n_var * (j-1) + 1   ! index in the ELM matrix

!               v   =  H(i,j,ms,mt) * element%size(i,j)
!               v_x = (  y_t(ms,mt,ife) * h_s(i,j,ms,mt) - y_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac
!               v_y = (- x_t(ms,mt,ife) * h_s(i,j,ms,mt) + x_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac

!               v_s = h_s(i,j,ms,mt) * element%size(i,j)
!               v_t = h_t(i,j,ms,mt) * element%size(i,j)
!               v_p = H(i,j,ms,mt)   * element%size(i,j)

!               v_ss = h_ss(i,j,ms,mt) * element%size(i,j) 
!               v_tt = h_tt(i,j,ms,mt) * element%size(i,j) 
!               v_st = h_st(i,j,ms,mt) * element%size(i,j)

!               v_xx = (v_ss * y_t(ms,mt,ife)**2 - 2.d0*v_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + v_tt * y_s(ms,mt,ife)**2  &
!               + v_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                          &
!               + v_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2             &	
!               - xjac_x * (v_s * y_t(ms,mt,ife) - v_t * y_s(ms,mt,ife)) / xjac**2

!               v_yy = (v_ss * x_t(ms,mt,ife)**2 - 2.d0*v_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + v_tt * x_s(ms,mt,ife)**2  &
!               + v_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                          &
!               + v_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2          &	
!               - xjac_y * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) ) / xjac**2

!               v_xy = (- v_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - v_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                    &
!               + v_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                         &
!               - v_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                         &
!               - v_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) )  )  / xjac**2           &
!               - xjac_x * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) )   / xjac**2

!               Bgrad_rho_star   = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
!               Bgrad_rho_k_star = ( F0 / BigR * v_p )           / BigR                           ! only the part containing d/d(phi)
!               Bgrad_rho        = ( F0 / BigR * r0_p +  r0_x * ps0_y - r0_y * ps0_x ) / BigR
!               Bgrad_T_star     = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
!               Bgrad_T_k_star   = ( F0 / BigR * v_p           ) / BigR                         ! only the part containing d/d(phi)
!               Bgrad_T          = ( F0 / BigR * T0_p +  T0_x * ps0_y - T0_y * ps0_x ) / BigR

!               BB2 = (F0*F0 + ps0_x * ps0_x + ps0_y * ps0_y )/BigR**2

!               rhs_ij_1 =   v * eta_T  * (zj0 - current_source(ms,mt,ife))/ BigR    * xjac * tstep &
!               + v * (ps0_s * u0_t - ps0_t * u0_s)                        * tstep &
!               - v * eps_cyl * F0 / BigR  * u0_p                   * xjac * tstep &          ! F0 due to absence of normalisation
!               + eta_num * (v_x * zj0_x + v_y * zj0_y)             * xjac * tstep &
!               + zeta * v * delta_g(mp,1,ms,mt,ife) / BigR             * xjac 

!               rhs_ij_2 = - 0.5d0 * vv2 * (v_x * r0_y_hat - v_y * r0_x_hat)     * xjac * tstep &
!               - r0_hat * BigR**2 * w0 * (v_s * u0_t - v_t * u0_s)        * tstep &
!               + v * (ps0_s * zj0_t - ps0_t * zj0_s )                     * tstep &
!               - visco_T * BigR * (v_x * w0_x + v_y * w0_y)        * xjac * tstep &
!               - v * eps_cyl * F0 / BigR * zj0_p                   * xjac * tstep &         ! F0 due to absence of normalisation
!               + BigR**2 * (v_s * p0_t - v_t * p0_s)                      * tstep &
!               - visco_num * (v_xx + v_x/Bigr + v_yy)*(w0_xx + w0_x/Bigr + w0_yy) * xjac * tstep &
!               - zeta * BigR * r0_hat * (v_x * delta_u_x + v_y * delta_u_y) * xjac  

!               rhs_ij_3 = - ( v_x * ps0_x  + v_y * ps0_y + v*zj0) / BigR * xjac
!               rhs_ij_4 = - ( v_x * u0_x   + v_y * u0_y  + v*w0)  * BigR * xjac 

!               rhs_ij_5   = v * BigR * particle_source(ms,mt,ife)                                        * xjac * tstep &
!               + v * BigR**2 * ( r0_s * u0_t - r0_t * u0_s)                                      * tstep &
!               + v * 2.d0 * BigR * r0 * u0_y                                              * xjac * tstep &
!               - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_star * Bgrad_rho                 * xjac * tstep &
!               - D_prof * BigR  * (v_x*r0_x + v_y*r0_y                                  ) * xjac * tstep &
!               + zeta * v * delta_g(mp,5,ms,mt,ife) * BigR                                    * xjac 

!               rhs_ij_5_k =  - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rho            * xjac * tstep &
!               - D_prof * BigR  * (                  v_p*r0_p * eps_cyl**2 /BigR**2 )  * xjac * tstep

!               rhs_ij_6 =   v * BigR * heat_source(ms,mt,ife)                               * xjac * tstep &
!               + v * BigR**2 * ( T0_s * u0_t - T0_t * u0_s)                         * tstep &
!               + v * 2.d0* (gamma-1.d0) * BigR * T0 * u0_y                   * xjac * tstep &
!               - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_star * Bgrad_T      * xjac * tstep &
!               - ZK_prof * BigR * (v_x*T0_x + v_y*T0_y                     ) * xjac * tstep &
!               + zeta * v * delta_g(mp,6,ms,mt, ife) * BigR                       * xjac         &
!               + v * (gamma-1.d0) * eta_T_ohm * (zj0 / BigR)**2.d0    * BigR * xjac * tstep

!               rhs_ij_6_k = - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_k_star * Bgrad_T * xjac * tstep &
!               - ZK_prof * BigR * (                + v_p*T0_p /BigR**2 )  * xjac * tstep

!               ij1 = index_ij
!               ij2 = index_ij + 1
!               ij3 = index_ij + 2
!               ij4 = index_ij + 3
!               ij5 = index_ij + 4
!               ij6 = index_ij + 5
              
!               RHS_p(mp,ij1, ife) = RHS_p(mp,ij1, ife) + rhs_ij_1 * wst
!               RHS_p(mp,ij2, ife) = RHS_p(mp,ij2, ife) + rhs_ij_2 * wst
!               RHS_p(mp,ij3, ife) = RHS_p(mp,ij3, ife) + rhs_ij_3 * wst
!               RHS_p(mp,ij4, ife) = RHS_p(mp,ij4, ife) + rhs_ij_4 * wst
!               RHS_p(mp,ij5, ife) = RHS_p(mp,ij5, ife) + rhs_ij_5 * wst
!               RHS_p(mp,ij6, ife) = RHS_p(mp,ij6, ife) + rhs_ij_6 * wst

!               !RHS_k(mp,ij5, ife) = RHS_k(mp,ij5, ife) + rhs_ij_5_k * wst
!               !RHS_k(mp,ij6, ife) = RHS_k(mp,ij6, ife) + rhs_ij_6_k * wst
!             enddo 
!           enddo ! ms,mt
!         enddo ! j
!       enddo ! i
!     enddo ! mp
!   enddo ! ife
! #ifdef USE_GPU
!   !$omp end target teams distribute parallel do simd
! #endif

! #ifdef USE_GPU
!   !$omp target teams distribute parallel do simd collapse(4) private(ielm, element, i_father, element_father, inode, nodes, aux_nodes, inode_father, nodes_father, iv, &
!   !$omp                               wst, xjac, xjac_x, xjac_y, BigR, BigR_x, eps_cyl, &
!   !$omp                               ps0, ps0_x, ps0_y, ps0_p, ps0_s, ps0_t, u0, u0_x, u0_y, u0_p, u0_s, u0_t, &
!   !$omp                               vv2, zj0, zj0_x, zj0_y, zj0_p, zj0_s, zj0_t, w0, w0_x, w0_y, w0_p, w0_s, w0_t, w0_ss, w0_st, w0_tt, &
!   !$omp                               w0_xx, w0_yy, w0_xy, r0, r0_x, r0_y, r0_p, r0_s, r0_t, r0_hat, r0_x_hat, r0_y_hat, &
!   !$omp                               T0, T0_x, T0_y, T0_p, T0_s, T0_t, P0, P0_x, P0_y, P0_s, P0_t, delta_u_x, delta_u_y, &
!   !$omp                               eta_T, deta_dT, d2eta_d2T, eta_T_ohm, deta_dT_ohm, visco_T, dvisco_dT, psi_norm, D_prof, ZK_prof, &
!   !$omp                               index_ij, v, v_x, v_y, v_s, v_t, v_p, v_ss, v_tt, v_st, v_xx, v_yy, v_xy, &
!   !$omp                               Bgrad_rho_star, Bgrad_rho_k_star, Bgrad_rho, Bgrad_T_star, Bgrad_T_k_star, Bgrad_T, &
!   !$omp                               BB2, rhs_ij_1, rhs_ij_2, rhs_ij_4, rhs_ij_5, rhs_ij_5_k, rhs_ij_6, rhs_ij_6_k, &
!   !$omp                               ij1, ij2, ij3, ij4, ij5, ij6)
! #endif
!   do ife = 1,n_batch_elms
!     do mp = 1, n_plane          
!       do i=1,n_vertex_max
!         do j=1,n_degrees
 
! #ifdef USE_GPU
!           ielm = local_elms(batch_start + ife)
!           element = element_list%element(ielm)
         
!           ! --- Define nodes (mhd_sim% depends on whether our element has been refined)
!           if (refinement .and. .not. harmonic_matrix) then
      
!             i_father = element_list%element(ielm)%father
      
!             if (i_father .ne. 0) then
!               element_father = element_list%element(i_father)
!               do iv = 1, n_vertex_max
!                 inode_father=element_father%vertex(iv)
!                 nodes_father(iv) = node_list%node(inode_father)
!               enddo
!             endif
    
!           else
           
!             do iv = 1, n_vertex_max
!             inode   = element%vertex(iv)
!             nodes(iv) = node_list%node(inode)
!             aux_nodes(iv) = aux_node_list%node(inode)
!             enddo
    
!           endif
! #endif
    
!           !--------------------------------------------------- sum over the Gaussian integration points
!           do ms=1, n_gauss
      
!             do mt=1, n_gauss
      
!               wst = Wgauss(ms)*Wgauss(mt)
      
!               xjac    = x_s(ms,mt, ife)*y_t(ms,mt,ife)  - x_t(ms,mt,ife)*y_s(ms,mt,ife)
      
!               xjac_x  = (x_ss(ms,mt,ife)*y_t(ms,mt,ife)**2 - y_ss(ms,mt,ife)*x_t(ms,mt,ife)*y_t(ms,mt,ife) - 2.d0*x_st(ms,mt,ife)*y_s(ms,mt,ife)*y_t(ms,mt,ife)   &
!               + y_st(ms,mt,ife)*(x_s(ms,mt,ife)*y_t(ms,mt,ife) + x_t(ms,mt,ife)*y_s(ms,mt,ife))                                               &
!               + x_tt(ms,mt,ife)*y_s(ms,mt,ife)**2 - y_tt(ms,mt,ife)*x_s(ms,mt,ife)*y_s(ms,mt,ife)) / xjac
      
!               xjac_y  = (y_tt(ms,mt,ife)*x_s(ms,mt,ife)**2 - x_tt(ms,mt,ife)*y_s(ms,mt,ife)*x_s(ms,mt,ife) - 2.d0*y_st(ms,mt,ife)*x_t(ms,mt,ife)*x_s(ms,mt,ife)   &
!               + x_st(ms,mt,ife)*(y_t(ms,mt,ife)*x_s(ms,mt,ife) + y_s(ms,mt,ife)*x_t(ms,mt,ife))                                               &
!               + y_ss(ms,mt,ife)*x_t(ms,mt,ife)**2 - x_ss(ms,mt,ife)*y_t(ms,mt,ife)*x_t(ms,mt,ife)) / xjac
      
!               BigR    = x_g(ms,mt, ife)
!               BigR_x  = 1.d0
      
!               eps_cyl = 1.d0          ! for cylinder geometry : epscyl = eps
      

!               ! === mp = 1,n_plane ===
!               ps0   = eq_g(mp,1,ms,mt, ife)
!               ps0_x = (   y_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,1,ms,mt,ife) ) / xjac
!               ps0_y = ( - x_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) + x_s(ms,mt, ife) * eq_t(mp,1,ms,mt, ife) ) / xjac
!               ps0_p = eq_p(mp,1,ms,mt, ife)
!               ps0_s = eq_s(mp,1,ms,mt, ife)
!               ps0_t = eq_t(mp,1,ms,mt, ife)
    
!               u0    = eq_g(mp,2,ms,mt, ife)
!               u0_x  = (   y_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
!               u0_y  = ( - x_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) + x_s(ms,mt,ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
!               u0_p  = eq_p(mp,2,ms,mt,ife)
!               u0_s  = eq_s(mp,2,ms,mt,ife)
!               u0_t  = eq_t(mp,2,ms,mt,ife)
    
!               vv2   = BigR**2 *  ( u0_x * u0_x + u0_y *u0_y  )
    
!               zj0   = eq_g(mp,3,ms,mt,ife)
!               zj0_x = (   y_t(ms,mt, ife) * eq_s(mp,3,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
!               zj0_y = ( - x_t(ms,mt,ife) * eq_s(mp,3,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
!               zj0_p = eq_p(mp,3,ms,mt,ife)
!               zj0_s = eq_s(mp,3,ms,mt,ife)
!               zj0_t = eq_t(mp,3,ms,mt,ife)
    
!               w0    = eq_g(mp,4,ms,mt,ife)
!               w0_x  = (   y_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
!               w0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
!               w0_p  = eq_p(mp,4,ms,mt,ife)
!               w0_s  = eq_s(mp,4,ms,mt,ife)
!               w0_t  = eq_t(mp,4,ms,mt,ife)
!               w0_ss = eq_ss(mp,4,ms,mt,ife)
!               w0_tt = eq_tt(mp,4,ms,mt,ife)
!               w0_st = eq_st(mp,4,ms,mt,ife)
    
!               w0_xx = (w0_ss * y_t(ms,mt,ife)**2 - 2.d0*w0_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + w0_tt * y_s(ms,mt,ife)**2     &
!               + w0_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                              &
!               + w0_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )     / xjac**2              &
!               - xjac_x * (w0_s* y_t(ms,mt,ife) - w0_t * y_s(ms,mt,ife))  / xjac**2
    
!               w0_yy = (w0_ss * x_t(ms,mt,ife)**2 - 2.d0*w0_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + w0_tt * x_s(ms,mt,ife)**2     &
!               + w0_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                              &
!               + w0_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2              &
!               - xjac_y * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )  / xjac**2
    
!               w0_xy = (- w0_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - w0_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                        &
!               + w0_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                           &
!               - w0_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                           &
!               - w0_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2              &
!               - xjac_x * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )   / xjac**2
    
!               r0    = abs(eq_g(mp,5,ms,mt,ife))
!               r0_x  = (   y_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
!               r0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
!               r0_p  = eq_p(mp,5,ms,mt,ife)
!               r0_s  = eq_s(mp,5,ms,mt,ife)
!               r0_t  = eq_t(mp,5,ms,mt,ife)
    
!               r0_hat   = BigR**2 * r0
!               r0_x_hat = 2.d0 * BigR * BigR_x  * r0 + BigR**2 * r0_x
!               r0_y_hat = BigR**2 * r0_y
    
!               T0    = abs(eq_g(mp,6,ms,mt,ife))
!               T0_x  = (   y_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
!               T0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
!               T0_p  = eq_p(mp,6,ms,mt,ife)
!               T0_s  = eq_s(mp,6,ms,mt,ife)
!               T0_t  = eq_t(mp,6,ms,mt,ife)
    
!               P0    = r0 * T0
!               P0_x  = r0_x * T0 + r0 * T0_x
!               P0_y  = r0_y * T0 + r0 * T0_y
!               P0_s  = r0_s * T0 + r0 * T0_s
!               P0_t  = r0_t * T0 + r0 * T0_t
    
!               delta_u_x = (   y_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) - y_s(ms,mt,ife) * delta_t(mp,2,ms,mt,ife) ) / xjac
!               delta_u_y = ( - x_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) + x_s(ms,mt,ife) * delta_t(mp,2,ms,m,ife) ) / xjac
    
!               ! --- Temperature dependent resistivity
!               if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta) then
!                 eta_T     = eta   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 deta_dT   = - eta   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!                 d2eta_d2T =   eta   * (3.75d0) * corr_neg_temp(T0)**(-3.5d0) * T_0**(1.5d0)
!               else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta) then
!                 eta_T     = eta   * (T_max_eta/T_0)**(-1.5d0)
!                 deta_dT   = 0.d0
!                 d2eta_d2T = 0.d0     
!               else
!                 eta_T     = eta
!                 deta_dT   = 0.d0
!                 d2eta_d2T = 0.d0
!               end if
    
!               ! --- Eta for ohmic heating
!               if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta_ohm) then
!                 eta_T_ohm     = eta_ohmic   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 deta_dT_ohm   = - eta_ohmic   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!               else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta_ohm) then
!                 eta_T_ohm     = eta_ohmic   * (T_max_eta_ohm/T_0)**(-1.5d0)
!                 deta_dT_ohm   = 0.    
!               else
!                 eta_T_ohm     = eta_ohmic
!                 deta_dT_ohm   = 0.d0
!               end if
    
!               ! --- Temperature dependent viscosity
!               if ( visco_T_dependent ) then
!                 visco_T   = visco * (corr_neg_temp(T0)/T_0)**(-1.5d0)
!                 dvisco_dT = - visco * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
!               else
!                 visco_T   = visco
!                 dvisco_dT = 0.d0
!               end if
    
!               psi_norm = get_psi_n(ps0, y_g(ms,mt, ife))
    
!               D_prof  = get_dperp (psi_norm)
!               ZK_prof = get_zkperp(psi_norm)
    
!               ! --- Increase diffusivity if very small density/temperature
!               if (xpoint2) then
!                 if (r0 .lt. D_prof_neg_thresh)  then
!                   D_prof  = D_prof_neg
!                 endif
!                 if (T0 .lt. ZK_prof_neg_thresh) then
!                   ZK_prof = ZK_prof_neg
!                 endif
!               endif
      
!               ! === i=1,n_vertex_max; j=1,n_degrees ===
      
!               index_ij = n_var*n_degrees*(i-1) + n_var * (j-1) + 1   ! index in the ELM matrix

!               v   =  H(i,j,ms,mt) * element%size(i,j)
!               v_x = (  y_t(ms,mt,ife) * h_s(i,j,ms,mt) - y_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac
!               v_y = (- x_t(ms,mt,ife) * h_s(i,j,ms,mt) + x_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac

!               v_s = h_s(i,j,ms,mt) * element%size(i,j)
!               v_t = h_t(i,j,ms,mt) * element%size(i,j)
!               v_p = H(i,j,ms,mt)   * element%size(i,j)

!               v_ss = h_ss(i,j,ms,mt) * element%size(i,j) 
!               v_tt = h_tt(i,j,ms,mt) * element%size(i,j) 
!               v_st = h_st(i,j,ms,mt) * element%size(i,j)

!               v_xx = (v_ss * y_t(ms,mt,ife)**2 - 2.d0*v_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + v_tt * y_s(ms,mt,ife)**2  &
!               + v_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                          &
!               + v_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2             &	
!               - xjac_x * (v_s * y_t(ms,mt,ife) - v_t * y_s(ms,mt,ife)) / xjac**2

!               v_yy = (v_ss * x_t(ms,mt,ife)**2 - 2.d0*v_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + v_tt * x_s(ms,mt,ife)**2  &
!               + v_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                          &
!               + v_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2          &	
!               - xjac_y * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) ) / xjac**2

!               v_xy = (- v_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - v_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                    &
!               + v_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                         &
!               - v_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                         &
!               - v_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) )  )  / xjac**2           &
!               - xjac_x * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) )   / xjac**2

!               Bgrad_rho_star   = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
!               Bgrad_rho_k_star = ( F0 / BigR * v_p )           / BigR                           ! only the part containing d/d(phi)
!               Bgrad_rho        = ( F0 / BigR * r0_p +  r0_x * ps0_y - r0_y * ps0_x ) / BigR
!               Bgrad_T_star     = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
!               Bgrad_T_k_star   = ( F0 / BigR * v_p           ) / BigR                         ! only the part containing d/d(phi)
!               Bgrad_T          = ( F0 / BigR * T0_p +  T0_x * ps0_y - T0_y * ps0_x ) / BigR

!               BB2 = (F0*F0 + ps0_x * ps0_x + ps0_y * ps0_y )/BigR**2

!               rhs_ij_1 =   v * eta_T  * (zj0 - current_source(ms,mt,ife))/ BigR    * xjac * tstep &
!               + v * (ps0_s * u0_t - ps0_t * u0_s)                        * tstep &
!               - v * eps_cyl * F0 / BigR  * u0_p                   * xjac * tstep &          ! F0 due to absence of normalisation
!               + eta_num * (v_x * zj0_x + v_y * zj0_y)             * xjac * tstep &
!               + zeta * v * delta_g(mp,1,ms,mt,ife) / BigR             * xjac 

!               rhs_ij_2 = - 0.5d0 * vv2 * (v_x * r0_y_hat - v_y * r0_x_hat)     * xjac * tstep &
!               - r0_hat * BigR**2 * w0 * (v_s * u0_t - v_t * u0_s)        * tstep &
!               + v * (ps0_s * zj0_t - ps0_t * zj0_s )                     * tstep &
!               - visco_T * BigR * (v_x * w0_x + v_y * w0_y)        * xjac * tstep &
!               - v * eps_cyl * F0 / BigR * zj0_p                   * xjac * tstep &         ! F0 due to absence of normalisation
!               + BigR**2 * (v_s * p0_t - v_t * p0_s)                      * tstep &
!               - visco_num * (v_xx + v_x/Bigr + v_yy)*(w0_xx + w0_x/Bigr + w0_yy) * xjac * tstep &
!               - zeta * BigR * r0_hat * (v_x * delta_u_x + v_y * delta_u_y) * xjac  

!               rhs_ij_3 = - ( v_x * ps0_x  + v_y * ps0_y + v*zj0) / BigR * xjac
!               rhs_ij_4 = - ( v_x * u0_x   + v_y * u0_y  + v*w0)  * BigR * xjac 

!               rhs_ij_5   = v * BigR * particle_source(ms,mt,ife)                                        * xjac * tstep &
!               + v * BigR**2 * ( r0_s * u0_t - r0_t * u0_s)                                      * tstep &
!               + v * 2.d0 * BigR * r0 * u0_y                                              * xjac * tstep &
!               - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_star * Bgrad_rho                 * xjac * tstep &
!               - D_prof * BigR  * (v_x*r0_x + v_y*r0_y                                  ) * xjac * tstep &
!               + zeta * v * delta_g(mp,5,ms,mt,ife) * BigR                                    * xjac 

!               rhs_ij_5_k =  - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rho            * xjac * tstep &
!               - D_prof * BigR  * (                  v_p*r0_p * eps_cyl**2 /BigR**2 )  * xjac * tstep

!               rhs_ij_6 =   v * BigR * heat_source(ms,mt,ife)                               * xjac * tstep &
!               + v * BigR**2 * ( T0_s * u0_t - T0_t * u0_s)                         * tstep &
!               + v * 2.d0* (gamma-1.d0) * BigR * T0 * u0_y                   * xjac * tstep &
!               - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_star * Bgrad_T      * xjac * tstep &
!               - ZK_prof * BigR * (v_x*T0_x + v_y*T0_y                     ) * xjac * tstep &
!               + zeta * v * delta_g(mp,6,ms,mt, ife) * BigR                       * xjac         &
!               + v * (gamma-1.d0) * eta_T_ohm * (zj0 / BigR)**2.d0    * BigR * xjac * tstep

!               rhs_ij_6_k = - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_k_star * Bgrad_T * xjac * tstep &
!               - ZK_prof * BigR * (                + v_p*T0_p /BigR**2 )  * xjac * tstep

!               ij1 = index_ij
!               ij2 = index_ij + 1
!               ij3 = index_ij + 2
!               ij4 = index_ij + 3
!               ij5 = index_ij + 4
!               ij6 = index_ij + 5
              
!               !RHS_p(mp,ij1, ife) = RHS_p(mp,ij1, ife) + rhs_ij_1 * wst
!               !RHS_p(mp,ij2, ife) = RHS_p(mp,ij2, ife) + rhs_ij_2 * wst
!               !RHS_p(mp,ij3, ife) = RHS_p(mp,ij3, ife) + rhs_ij_3 * wst
!               !RHS_p(mp,ij4, ife) = RHS_p(mp,ij4, ife) + rhs_ij_4 * wst
!               !RHS_p(mp,ij5, ife) = RHS_p(mp,ij5, ife) + rhs_ij_5 * wst
!               !RHS_p(mp,ij6, ife) = RHS_p(mp,ij6, ife) + rhs_ij_6 * wst

!               RHS_k(mp,ij5, ife) = RHS_k(mp,ij5, ife) + rhs_ij_5_k * wst
!               RHS_k(mp,ij6, ife) = RHS_k(mp,ij6, ife) + rhs_ij_6_k * wst
!             enddo 
!           enddo ! ms,mt
!         enddo ! j
!       enddo ! i
!     enddo ! mp
!   enddo ! ife
! #ifdef USE_GPU
!   !$omp end target teams distribute parallel do simd
! #endif

    
#ifdef USE_GPU
  !$omp target teams distribute parallel do simd collapse(4) private(ielm, element, i_father, element_father, inode, nodes, aux_nodes, inode_father, nodes_father, iv, &
  !$omp                               wst, xjac, xjac_x, xjac_y, BigR, BigR_x, eps_cyl, &
  !$omp                               ps0, ps0_x, ps0_y, ps0_p, ps0_s, ps0_t, u0, u0_x, u0_y, u0_p, u0_s, u0_t, &
  !$omp                               vv2, zj0, zj0_x, zj0_y, zj0_p, zj0_s, zj0_t, w0, w0_x, w0_y, w0_p, w0_s, w0_t, w0_ss, w0_st, w0_tt, &
  !$omp                               w0_xx, w0_yy, w0_xy, r0, r0_x, r0_y, r0_p, r0_s, r0_t, r0_hat, r0_x_hat, r0_y_hat, &
  !$omp                               T0, T0_x, T0_y, T0_p, T0_s, T0_t, P0, P0_x, P0_y, P0_s, P0_t, delta_u_x, delta_u_y, &
  !$omp                               eta_T, deta_dT, d2eta_d2T, eta_T_ohm, deta_dT_ohm, visco_T, dvisco_dT, psi_norm, D_prof, ZK_prof, &
  !$omp                               index_ij, v, v_x, v_y, v_s, v_t, v_p, v_ss, v_tt, v_st, v_xx, v_yy, v_xy, &
  !$omp                               Bgrad_rho_star, Bgrad_rho_k_star, Bgrad_rho, Bgrad_T_star, Bgrad_T_k_star, Bgrad_T, &
  !$omp                               BB2, rhs_ij_1, rhs_ij_2, rhs_ij_4, rhs_ij_5, rhs_ij_5_k, rhs_ij_6, rhs_ij_6_k, &
  !$omp                               ij1, ij2, ij3, ij4, ij5, ij6, &
  !$omp                               k, l, psi, psi_x, psi_y, psi_p, psi_s, psi_t, psi_ss, psi_tt, psi_st, psi_xx, psi_yy, &
  !$omp                               u, u_x, u_y, u_p, u_s, u_t, w_xx, w_yy, rho_hat, rho_x_hat, rho_y_hat, index_kl, &
  !$omp                               amat_11, amat_12, amat_12_n, amat_13, amat_16, amat_22, amat_21, amat_23, amat_23_n, amat_24, amat_25, amat_26, &
  !$omp                               amat_33, amat_31, amat_44, amat_42, Bgrad_rho_star_psi, Bgrad_rho_psi, Bgrad_rho_rho, Bgrad_rho_rho_n, BB2_psi, &
  !$omp                               amat_51, amat_51_k, amat_52, amat_55, amat_55_k, amat_55_n, amat_55_kn, Bgrad_T_star_psi, Bgrad_T_psi, Bgrad_T_T, Bgrad_T_T_n, &
  !$omp                               amat_61, amat_61_k, amat_62, amat_63, amat_66_k, amat_66_n, amat_66_kn, kl1, kl2, kl3, kl4, kl5, kl6)
#endif
  do ife = 1,n_batch_elms
    do mp = 1, n_plane          
      do i=1,n_vertex_max
        do j=1,n_degrees
 
#ifdef USE_GPU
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
#endif
    
          !--------------------------------------------------- sum over the Gaussian integration points
          do ms=1, n_gauss
      
            do mt=1, n_gauss
      
              wst = Wgauss(ms)*Wgauss(mt)
      
              xjac    = x_s(ms,mt, ife)*y_t(ms,mt,ife)  - x_t(ms,mt,ife)*y_s(ms,mt,ife)
      
              xjac_x  = (x_ss(ms,mt,ife)*y_t(ms,mt,ife)**2 - y_ss(ms,mt,ife)*x_t(ms,mt,ife)*y_t(ms,mt,ife) - 2.d0*x_st(ms,mt,ife)*y_s(ms,mt,ife)*y_t(ms,mt,ife)   &
              + y_st(ms,mt,ife)*(x_s(ms,mt,ife)*y_t(ms,mt,ife) + x_t(ms,mt,ife)*y_s(ms,mt,ife))                                               &
              + x_tt(ms,mt,ife)*y_s(ms,mt,ife)**2 - y_tt(ms,mt,ife)*x_s(ms,mt,ife)*y_s(ms,mt,ife)) / xjac
      
              xjac_y  = (y_tt(ms,mt,ife)*x_s(ms,mt,ife)**2 - x_tt(ms,mt,ife)*y_s(ms,mt,ife)*x_s(ms,mt,ife) - 2.d0*y_st(ms,mt,ife)*x_t(ms,mt,ife)*x_s(ms,mt,ife)   &
              + x_st(ms,mt,ife)*(y_t(ms,mt,ife)*x_s(ms,mt,ife) + y_s(ms,mt,ife)*x_t(ms,mt,ife))                                               &
              + y_ss(ms,mt,ife)*x_t(ms,mt,ife)**2 - x_ss(ms,mt,ife)*y_t(ms,mt,ife)*x_t(ms,mt,ife)) / xjac
      
              BigR    = x_g(ms,mt, ife)
              BigR_x  = 1.d0
      
              eps_cyl = 1.d0          ! for cylinder geometry : epscyl = eps
      

              ! === mp = 1,n_plane ===
              ps0   = eq_g(mp,1,ms,mt, ife)
              ps0_x = (   y_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,1,ms,mt,ife) ) / xjac
              ps0_y = ( - x_t(ms,mt, ife) * eq_s(mp,1,ms,mt, ife) + x_s(ms,mt, ife) * eq_t(mp,1,ms,mt, ife) ) / xjac
              ps0_p = eq_p(mp,1,ms,mt, ife)
              ps0_s = eq_s(mp,1,ms,mt, ife)
              ps0_t = eq_t(mp,1,ms,mt, ife)
    
              u0    = eq_g(mp,2,ms,mt, ife)
              u0_x  = (   y_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) - y_s(ms,mt, ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
              u0_y  = ( - x_t(ms,mt, ife) * eq_s(mp,2,ms,mt, ife) + x_s(ms,mt,ife) * eq_t(mp,2,ms,mt, ife) ) / xjac
              u0_p  = eq_p(mp,2,ms,mt,ife)
              u0_s  = eq_s(mp,2,ms,mt,ife)
              u0_t  = eq_t(mp,2,ms,mt,ife)
    
              vv2   = BigR**2 *  ( u0_x * u0_x + u0_y *u0_y  )
    
              zj0   = eq_g(mp,3,ms,mt,ife)
              zj0_x = (   y_t(ms,mt, ife) * eq_s(mp,3,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
              zj0_y = ( - x_t(ms,mt,ife) * eq_s(mp,3,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,3,ms,mt,ife) ) / xjac
              zj0_p = eq_p(mp,3,ms,mt,ife)
              zj0_s = eq_s(mp,3,ms,mt,ife)
              zj0_t = eq_t(mp,3,ms,mt,ife)
    
              w0    = eq_g(mp,4,ms,mt,ife)
              w0_x  = (   y_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
              w0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,4,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,4,ms,mt,ife) ) / xjac
              w0_p  = eq_p(mp,4,ms,mt,ife)
              w0_s  = eq_s(mp,4,ms,mt,ife)
              w0_t  = eq_t(mp,4,ms,mt,ife)
              w0_ss = eq_ss(mp,4,ms,mt,ife)
              w0_tt = eq_tt(mp,4,ms,mt,ife)
              w0_st = eq_st(mp,4,ms,mt,ife)
    
              w0_xx = (w0_ss * y_t(ms,mt,ife)**2 - 2.d0*w0_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + w0_tt * y_s(ms,mt,ife)**2     &
              + w0_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                              &
              + w0_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )     / xjac**2              &
              - xjac_x * (w0_s* y_t(ms,mt,ife) - w0_t * y_s(ms,mt,ife))  / xjac**2
    
              w0_yy = (w0_ss * x_t(ms,mt,ife)**2 - 2.d0*w0_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + w0_tt * x_s(ms,mt,ife)**2     &
              + w0_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                              &
              + w0_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2              &
              - xjac_y * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )  / xjac**2
    
              w0_xy = (- w0_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - w0_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                        &
              + w0_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                           &
              - w0_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                           &
              - w0_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2              &
              - xjac_x * (- w0_s * x_t(ms,mt,ife) + w0_t * x_s(ms,mt,ife) )   / xjac**2
    
              r0    = abs(eq_g(mp,5,ms,mt,ife))
              r0_x  = (   y_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
              r0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,5,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,5,ms,mt,ife) ) / xjac
              r0_p  = eq_p(mp,5,ms,mt,ife)
              r0_s  = eq_s(mp,5,ms,mt,ife)
              r0_t  = eq_t(mp,5,ms,mt,ife)
    
              r0_hat   = BigR**2 * r0
              r0_x_hat = 2.d0 * BigR * BigR_x  * r0 + BigR**2 * r0_x
              r0_y_hat = BigR**2 * r0_y
    
              T0    = abs(eq_g(mp,6,ms,mt,ife))
              T0_x  = (   y_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) - y_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
              T0_y  = ( - x_t(ms,mt,ife) * eq_s(mp,6,ms,mt,ife) + x_s(ms,mt,ife) * eq_t(mp,6,ms,mt,ife) ) / xjac
              T0_p  = eq_p(mp,6,ms,mt,ife)
              T0_s  = eq_s(mp,6,ms,mt,ife)
              T0_t  = eq_t(mp,6,ms,mt,ife)
    
              P0    = r0 * T0
              P0_x  = r0_x * T0 + r0 * T0_x
              P0_y  = r0_y * T0 + r0 * T0_y
              P0_s  = r0_s * T0 + r0 * T0_s
              P0_t  = r0_t * T0 + r0 * T0_t
    
              delta_u_x = (   y_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) - y_s(ms,mt,ife) * delta_t(mp,2,ms,mt,ife) ) / xjac
              delta_u_y = ( - x_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) + x_s(ms,mt,ife) * delta_t(mp,2,ms,m,ife) ) / xjac
    
              ! --- Temperature dependent resistivity
              if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta) then
                eta_T     = eta   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
                deta_dT   = - eta   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
                d2eta_d2T =   eta   * (3.75d0) * corr_neg_temp(T0)**(-3.5d0) * T_0**(1.5d0)
              else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta) then
                eta_T     = eta   * (T_max_eta/T_0)**(-1.5d0)
                deta_dT   = 0.d0
                d2eta_d2T = 0.d0     
              else
                eta_T     = eta
                deta_dT   = 0.d0
                d2eta_d2T = 0.d0
              end if
    
              ! --- Eta for ohmic heating
              if ( eta_T_dependent .and. corr_neg_temp(T0) <= T_max_eta_ohm) then
                eta_T_ohm     = eta_ohmic   * (corr_neg_temp(T0)/T_0)**(-1.5d0)
                deta_dT_ohm   = - eta_ohmic   * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
              else if ( eta_T_dependent .and. corr_neg_temp(T0) > T_max_eta_ohm) then
                eta_T_ohm     = eta_ohmic   * (T_max_eta_ohm/T_0)**(-1.5d0)
                deta_dT_ohm   = 0.    
              else
                eta_T_ohm     = eta_ohmic
                deta_dT_ohm   = 0.d0
              end if
    
              ! --- Temperature dependent viscosity
              if ( visco_T_dependent ) then
                visco_T   = visco * (corr_neg_temp(T0)/T_0)**(-1.5d0)
                dvisco_dT = - visco * (1.5d0)  * corr_neg_temp(T0)**(-2.5d0) * T_0**(1.5d0)
              else
                visco_T   = visco
                dvisco_dT = 0.d0
              end if
    
              psi_norm = get_psi_n(ps0, y_g(ms,mt, ife))
    
              D_prof  = get_dperp (psi_norm)
              ZK_prof = get_zkperp(psi_norm)
    
              ! --- Increase diffusivity if very small density/temperature
              if (xpoint2) then
                if (r0 .lt. D_prof_neg_thresh)  then
                  D_prof  = D_prof_neg
                endif
                if (T0 .lt. ZK_prof_neg_thresh) then
                  ZK_prof = ZK_prof_neg
                endif
              endif
      
              ! === i=1,n_vertex_max; j=1,n_degrees ===
      
              index_ij = n_var*n_degrees*(i-1) + n_var * (j-1) + 1   ! index in the ELM matrix

              v   =  H(i,j,ms,mt) * element%size(i,j)
              v_x = (  y_t(ms,mt,ife) * h_s(i,j,ms,mt) - y_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac
              v_y = (- x_t(ms,mt,ife) * h_s(i,j,ms,mt) + x_s(ms,mt,ife) * h_t(i,j,ms,mt) ) * element%size(i,j) / xjac

              v_s = h_s(i,j,ms,mt) * element%size(i,j)
              v_t = h_t(i,j,ms,mt) * element%size(i,j)
              v_p = H(i,j,ms,mt)   * element%size(i,j)

              v_ss = h_ss(i,j,ms,mt) * element%size(i,j) 
              v_tt = h_tt(i,j,ms,mt) * element%size(i,j) 
              v_st = h_st(i,j,ms,mt) * element%size(i,j)

              v_xx = (v_ss * y_t(ms,mt,ife)**2 - 2.d0*v_st * y_s(ms,mt,ife)*y_t(ms,mt,ife) + v_tt * y_s(ms,mt,ife)**2  &
              + v_s * (y_st(ms,mt,ife)*y_t(ms,mt,ife) - y_tt(ms,mt,ife)*y_s(ms,mt,ife) )                          &
              + v_t * (y_st(ms,mt,ife)*y_s(ms,mt,ife) - y_ss(ms,mt,ife)*y_t(ms,mt,ife) ) )  / xjac**2             &	
              - xjac_x * (v_s * y_t(ms,mt,ife) - v_t * y_s(ms,mt,ife)) / xjac**2

              v_yy = (v_ss * x_t(ms,mt,ife)**2 - 2.d0*v_st * x_s(ms,mt,ife)*x_t(ms,mt,ife) + v_tt * x_s(ms,mt,ife)**2  &
              + v_s * (x_st(ms,mt,ife)*x_t(ms,mt,ife) - x_tt(ms,mt,ife)*x_s(ms,mt,ife) )                          &
              + v_t * (x_st(ms,mt,ife)*x_s(ms,mt,ife) - x_ss(ms,mt,ife)*x_t(ms,mt,ife) ) )     / xjac**2          &	
              - xjac_y * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) ) / xjac**2

              v_xy = (- v_ss * y_t(ms,mt,ife)*x_t(ms,mt,ife) - v_tt * x_s(ms,mt,ife)*y_s(ms,mt,ife)                    &
              + v_st * (y_s(ms,mt,ife)*x_t(ms,mt,ife)  + y_t(ms,mt,ife)*x_s(ms,mt,ife)  )                         &
              - v_s  * (x_st(ms,mt,ife)*y_t(ms,mt,ife) - x_tt(ms,mt,ife)*y_s(ms,mt,ife) )                         &
              - v_t  * (x_st(ms,mt,ife)*y_s(ms,mt,ife) - x_ss(ms,mt,ife)*y_t(ms,mt,ife) )  )  / xjac**2           &
              - xjac_x * (- v_s * x_t(ms,mt,ife) + v_t * x_s(ms,mt,ife) )   / xjac**2

              Bgrad_rho_star   = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
              Bgrad_rho_k_star = ( F0 / BigR * v_p )           / BigR                           ! only the part containing d/d(phi)
              Bgrad_rho        = ( F0 / BigR * r0_p +  r0_x * ps0_y - r0_y * ps0_x ) / BigR
              Bgrad_T_star     = ( v_x  * ps0_y - v_y  * ps0_x ) / BigR                         ! only the part without    d/d(phi)
              Bgrad_T_k_star   = ( F0 / BigR * v_p           ) / BigR                         ! only the part containing d/d(phi)
              Bgrad_T          = ( F0 / BigR * T0_p +  T0_x * ps0_y - T0_y * ps0_x ) / BigR

              BB2 = (F0*F0 + ps0_x * ps0_x + ps0_y * ps0_y )/BigR**2

              rhs_ij_1 =   v * eta_T  * (zj0 - current_source(ms,mt,ife))/ BigR    * xjac * tstep &
              + v * (ps0_s * u0_t - ps0_t * u0_s)                        * tstep &
              - v * eps_cyl * F0 / BigR  * u0_p                   * xjac * tstep &          ! F0 due to absence of normalisation
              + eta_num * (v_x * zj0_x + v_y * zj0_y)             * xjac * tstep &
              + zeta * v * delta_g(mp,1,ms,mt,ife) / BigR             * xjac 

              rhs_ij_2 = - 0.5d0 * vv2 * (v_x * r0_y_hat - v_y * r0_x_hat)     * xjac * tstep &
              - r0_hat * BigR**2 * w0 * (v_s * u0_t - v_t * u0_s)        * tstep &
              + v * (ps0_s * zj0_t - ps0_t * zj0_s )                     * tstep &
              - visco_T * BigR * (v_x * w0_x + v_y * w0_y)        * xjac * tstep &
              - v * eps_cyl * F0 / BigR * zj0_p                   * xjac * tstep &         ! F0 due to absence of normalisation
              + BigR**2 * (v_s * p0_t - v_t * p0_s)                      * tstep &
              - visco_num * (v_xx + v_x/Bigr + v_yy)*(w0_xx + w0_x/Bigr + w0_yy) * xjac * tstep &
              - zeta * BigR * r0_hat * (v_x * delta_u_x + v_y * delta_u_y) * xjac  

              rhs_ij_3 = - ( v_x * ps0_x  + v_y * ps0_y + v*zj0) / BigR * xjac
              rhs_ij_4 = - ( v_x * u0_x   + v_y * u0_y  + v*w0)  * BigR * xjac 

              rhs_ij_5   = v * BigR * particle_source(ms,mt,ife)                                        * xjac * tstep &
              + v * BigR**2 * ( r0_s * u0_t - r0_t * u0_s)                                      * tstep &
              + v * 2.d0 * BigR * r0 * u0_y                                              * xjac * tstep &
              - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_star * Bgrad_rho                 * xjac * tstep &
              - D_prof * BigR  * (v_x*r0_x + v_y*r0_y                                  ) * xjac * tstep &
              + zeta * v * delta_g(mp,5,ms,mt,ife) * BigR                                    * xjac 

              rhs_ij_5_k =  - (D_par-D_prof) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rho            * xjac * tstep &
              - D_prof * BigR  * (                  v_p*r0_p * eps_cyl**2 /BigR**2 )  * xjac * tstep

              rhs_ij_6 =   v * BigR * heat_source(ms,mt,ife)                               * xjac * tstep &
              + v * BigR**2 * ( T0_s * u0_t - T0_t * u0_s)                         * tstep &
              + v * 2.d0* (gamma-1.d0) * BigR * T0 * u0_y                   * xjac * tstep &
              - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_star * Bgrad_T      * xjac * tstep &
              - ZK_prof * BigR * (v_x*T0_x + v_y*T0_y                     ) * xjac * tstep &
              + zeta * v * delta_g(mp,6,ms,mt, ife) * BigR                       * xjac         &
              + v * (gamma-1.d0) * eta_T_ohm * (zj0 / BigR)**2.d0    * BigR * xjac * tstep

              rhs_ij_6_k = - (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_k_star * Bgrad_T * xjac * tstep &
              - ZK_prof * BigR * (                + v_p*T0_p /BigR**2 )  * xjac * tstep

              ij1 = index_ij
              ij2 = index_ij + 1
              ij3 = index_ij + 2
              ij4 = index_ij + 3
              ij5 = index_ij + 4
              ij6 = index_ij + 5
              
              RHS_p(mp,ij1, ife) = RHS_p(mp,ij1, ife) + rhs_ij_1 * wst
              RHS_p(mp,ij2, ife) = RHS_p(mp,ij2, ife) + rhs_ij_2 * wst
              RHS_p(mp,ij3, ife) = RHS_p(mp,ij3, ife) + rhs_ij_3 * wst
              RHS_p(mp,ij4, ife) = RHS_p(mp,ij4, ife) + rhs_ij_4 * wst
              RHS_p(mp,ij5, ife) = RHS_p(mp,ij5, ife) + rhs_ij_5 * wst
              RHS_p(mp,ij6, ife) = RHS_p(mp,ij6, ife) + rhs_ij_6 * wst

              RHS_k(mp,ij5, ife) = RHS_k(mp,ij5, ife) + rhs_ij_5_k * wst
              RHS_k(mp,ij6, ife) = RHS_k(mp,ij6, ife) + rhs_ij_6_k * wst
                    
              do k=1,n_vertex_max
  
                  do l=1,n_degrees
  
                    psi   = H(k,l,ms,mt) * element%size(k,l)
  
                    psi_x = (   y_t(ms,mt, ife) * h_s(k,l,ms,mt) - y_s(ms,mt, ife) * h_t(k,l,ms,mt) ) / xjac * element%size(k,l)
                    psi_y = ( - x_t(ms,mt,ife) * h_s(k,l,ms,mt) + x_s(ms,mt,ife) * h_t(k,l,ms,mt) ) / xjac * element%size(k,l)
  
                    psi_p = H(k,l,ms,mt)   * element%size(k,l)
                    psi_s = h_s(k,l,ms,mt) * element%size(k,l)
                    psi_t = h_t(k,l,ms,mt) * element%size(k,l)
                    psi_ss = h_ss(k,l,ms,mt) * element%size(k,l) 
                    psi_tt = h_tt(k,l,ms,mt) * element%size(k,l) 
                    psi_st = h_st(k,l,ms,mt) * element%size(k,l) 
  
                    psi_xx = (psi_ss * y_t(ms,mt, ife)**2 - 2.d0*psi_st * y_s(ms,mt, ife)*y_t(ms,mt, ife) + psi_tt * y_s(ms,mt, ife)**2  &
                    + psi_s * (y_st(ms,mt, ife)*y_t(ms,mt, ife) - y_tt(ms,mt, ife)*y_s(ms,mt, ife) )                              &
                    + psi_t * (y_st(ms,mt, ife)*y_s(ms,mt, ife) - y_ss(ms,mt, ife)*y_t(ms,mt, ife) ) )    / xjac**2               &	
                    - xjac_x * (psi_s * y_t(ms,mt, ife) - psi_t * y_s(ms,mt, ife)) / xjac**2
  
                    psi_yy = (psi_ss * x_t(ms,mt, ife)**2 - 2.d0*psi_st * x_s(ms,mt, ife)*x_t(ms,mt, ife) + psi_tt * x_s(ms,mt, ife)**2  &
                    + psi_s * (x_st(ms,mt, ife)*x_t(ms,mt, ife) - x_tt(ms,mt, ife)*x_s(ms,mt, ife) )                              &
                    + psi_t * (x_st(ms,mt, ife)*x_s(ms,mt, ife) - x_ss(ms,mt, ife)*x_t(ms,mt, ife) ) )    / xjac**2               &
                    - xjac_y * (- psi_s * x_t(ms,mt, ife) + psi_t * x_s(ms,mt, ife) ) / xjac**2
  
                    u   = psi   ;    zj   = psi   ;    w   = psi    ;    rho   = psi    ;    T   = psi
                    u_x = psi_x ;    zj_x = psi_x ;    w_x = psi_x  ;    rho_x = psi_x  ;    T_x = psi_x
                    u_y = psi_y ;    zj_y = psi_y ;    w_y = psi_y  ;    rho_y = psi_y  ;    T_y = psi_y
                    u_p = psi_p ;    zj_p = psi_p ;    w_p = psi_p  ;    rho_p = psi_p  ;    T_p = psi_p
                    u_s = psi_s ;    zj_s = psi_s ;    w_s = psi_s  ;    rho_s = psi_s  ;    T_s = psi_s
                    u_t = psi_t ;    zj_t = psi_t ;    w_t = psi_t  ;    rho_t = psi_t  ;    T_t = psi_t
  
                    w_xx = psi_xx
                    w_yy = psi_yy
  
                    rho_hat   = BigR**2 * rho
                    rho_x_hat = 2.d0 * BigR * BigR_x  * rho + BigR**2 * rho_x
                    rho_y_hat = BigR**2 * rho_y
  
                    index_kl = n_var*n_degrees*(k-1) + n_var * (l-1) + 1   ! index in the ELM matrix
  
                    !------------------------------------------------------------ equation 1
                    amat_11 = v * psi / BigR * xjac * (1.d0+zeta)                                             &
                    - v * (psi_s * u0_t - psi_t * u0_s)                              * theta * tstep
  
                    amat_12 = -  v * (ps0_s * u_t - ps0_t * u_s)                             * theta * tstep
  
                    amat_12_n = +  eps_cyl * F0 / BigR * v * u_p * xjac                      * theta * tstep
  
                    amat_13 = - eta_num * (v_x * zj_x + v_y * zj_y)                   * xjac * theta * tstep  &
                    - eta_T * v * zj / BigR                                 * xjac * theta * tstep
  
                    amat_16 = - deta_dT * v * T * (zj0 - current_source(ms,mt,ife))/ BigR * xjac * theta * tstep
  
  
                    !------------------------------------------------------------ equation 2
                    amat_22 = - BigR * r0_hat * (v_x * u_x + v_y * u_y) * xjac * (1.d0+zeta)                                   &
                    + r0_hat * BigR**2 * w0 * (v_s * u_t  - v_t  * u_s)                              * theta * tstep &
                    + BigR**2 * (u_x * u0_x + u_y * u0_y) * (v_x * r0_y_hat - v_y * r0_x_hat) * xjac * theta * tstep
  
                    amat_21 = - v * (psi_s * zj0_t - psi_t * zj0_s )              * theta * tstep
  
                    amat_23 = - v * (ps0_s * zj_t  - ps0_t * zj_s)                * theta * tstep
  
                    amat_23_n = + eps_cyl * F0 / BigR * v * zj_p  * xjac               * theta * tstep
  
                    amat_24 = r0_hat * BigR**2 * w  * ( v_s * u0_t - v_t * u0_s)  * theta * tstep  &
                    + BigR * ( v_x * w_x + v_y * w_y) * visco_T  * xjac   * theta * tstep  &
                    + visco_num * (v_xx + v_x/BigR + v_yy)*(w_xx + w_x/BigR + w_yy) * xjac * theta * tstep
  
                    amat_25 = + 0.5d0 * vv2 * (v_x * rho_y_hat - v_y * rho_x_hat)   * xjac * theta * tstep &
                    + rho_hat * BigR**2 * w0 * (v_s * u0_t - v_t * u0_s)         * theta * tstep &
                    - BigR**2 * (v_s * rho_t * T0   - v_t * rho_s * T0  )        * theta * tstep &
                    - BigR**2 * (v_s * rho   * T0_t - v_t * rho   * T0_s)        * theta * tstep
  
                    amat_26 = - BigR**2 * (v_s * r0_t * T   - v_t * r0_s * T)      * theta * tstep  &
                    - BigR**2 * (v_s * r0   * T_t - v_t * r0   * T_s)    * theta * tstep  &
                    + dvisco_dT * T * ( v_x * w0_x + v_y * w0_y ) * BigR * xjac * theta * tstep
  
                    !------------------------------------------------------------ equation 3
                    amat_33 = v * zj / BigR * xjac                                
                    amat_31 = (v_x * psi_x + v_y * psi_y ) / BigR * xjac          
  
                    !------------------------------------------------------------ equation 4
                    amat_44 =  v * w * BigR * xjac                                
                    amat_42 = (v_x * u_x + v_y * u_y) * BigR * xjac               
  
                    !------------------------------------------------------------ equation 5
                    Bgrad_rho_star_psi = ( v_x  * psi_y - v_y  * psi_x ) / BigR
                    Bgrad_rho_psi      = ( r0_x * psi_y - r0_y * psi_x ) / BigR
                    Bgrad_rho_rho      = ( rho_x * ps0_y - rho_y * ps0_x ) / BigR
                    Bgrad_rho_rho_n    = ( F0 / BigR * rho_p ) / BigR
                    BB2_psi            = 2.d0 * (psi_x * ps0_x + psi_y * ps0_y ) /BigR**2
  
  
                    amat_51 = - (D_par-D_prof) * BigR * BB2_psi/ BB2**2 * Bgrad_rho_star     * Bgrad_rho     * xjac * theta * tstep &
                    + (D_par-D_prof) * BigR / BB2             * Bgrad_rho_star_psi * Bgrad_rho     * xjac * theta * tstep &
                    + (D_par-D_prof) * BigR / BB2             * Bgrad_rho_star     * Bgrad_rho_psi * xjac * theta * tstep
  
                    amat_51_k = - (D_par-D_prof) * BigR * BB2_psi/ BB2**2 * Bgrad_rho_k_star * Bgrad_rho     * xjac * theta * tstep &
                    + (D_par-D_prof) * BigR / BB2             * Bgrad_rho_k_star * Bgrad_rho_psi * xjac * theta * tstep
  
                    amat_52 =  - v * BigR**2 * ( r0_s * u_t - r0_t * u_s)                                        * theta * tstep &
                    - v * 2.d0 * BigR * r0 * u_y                                               * xjac * theta * tstep
  
                    amat_55 = v * rho * BigR * (1.d0 + zeta)                                              * xjac   &
                    - v * BigR**2 * ( rho_s * u0_t - rho_t * u0_s)                                       * theta * tstep &
                    - v * 2.d0 * BigR * rho * u0_y                                                * xjac * theta * tstep &
                    + (D_par-D_prof) * BigR / BB2 * Bgrad_rho_star * Bgrad_rho_rho                * xjac * theta * tstep &
                    + D_prof * BigR  * (v_x*rho_x + v_y*rho_y )                                   * xjac * theta * tstep
  
                    amat_55_k = + (D_par-D_prof) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rho_rho          * xjac * theta * tstep
                    amat_55_n = + (D_par-D_prof) * BigR / BB2 * Bgrad_rho_star   * Bgrad_rho_rho_n        * xjac * theta * tstep
  
                    amat_55_kn = + (D_par-D_prof) * BigR / BB2 * Bgrad_rho_k_star * Bgrad_rho_rho_n       * xjac * theta * tstep &
                    + D_prof * BigR  * ( v_p*rho_p * eps_cyl**2 /BigR**2 )                   * xjac * theta * tstep
  
  
                    !------------------------------------------------------------ equation 6
                    Bgrad_T_star_psi = ( v_x  * psi_y - v_y  * psi_x  ) / BigR
                    Bgrad_T_psi      = ( T0_x * psi_y - T0_y * psi_x )  / BigR
                    Bgrad_T_T        = ( T_x * ps0_y - T_y * ps0_x ) / BigR
                    Bgrad_T_T_n      = ( F0 / BigR * T_p) / BigR
  
                    amat_61 = - (ZK_par-ZK_prof) * BigR * BB2_psi / BB2**2 * Bgrad_T_star     * Bgrad_T     * xjac * theta * tstep &
                    + (ZK_par-ZK_prof) * BigR / BB2              * Bgrad_T_star_psi * Bgrad_T     * xjac * theta * tstep &
                    + (ZK_par-ZK_prof) * BigR / BB2              * Bgrad_T_star     * Bgrad_T_psi * xjac * theta * tstep
  
                    amat_61_k = - (ZK_par-ZK_prof) * BigR * BB2_psi / BB2**2 * Bgrad_T_k_star * Bgrad_T     * xjac * theta * tstep &
                    + (ZK_par-ZK_prof) * BigR / BB2              * Bgrad_T_k_star * Bgrad_T_psi * xjac * theta * tstep
  
                    amat_62 = - v * BigR**2 * ( T0_s * u_t - T0_t * u_s)                    * theta * tstep &
                    - v * 2.d0* (gamma-1.d0) * BigR * T0 * u_y             * xjac * theta * tstep
  
                    amat_63 = - v * (gamma-1.d0) * eta_T_ohm * 2.d0 * zj * zj0/(BigR**2.d0) * BigR * xjac * theta * tstep
  
                    amat_66 =   v * T   * BigR * xjac * (1.d0 + zeta)                                           &
                    - v * BigR**2 * ( T_s * u0_t - T_t * u0_s)                        * theta * tstep &
                    - v * 2.d0* (gamma-1.d0) * BigR * T * u0_y                 * xjac * theta * tstep &
                    + (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_star * Bgrad_T_T * xjac * theta * tstep &
                    + ZK_prof * BigR * ( v_x*T_x + v_y*T_y )                   * xjac * theta * tstep &
                    - v * T * (gamma-1.d0) * deta_dT_ohm * (zj0 / BigR)**2.d0  * BigR * xjac  * theta * tstep
  
                    amat_66_k = + (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_k_star * Bgrad_T_T    * xjac * theta * tstep
                    amat_66_n = + (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_star   * Bgrad_T_T_n  * xjac * theta * tstep
  
                    amat_66_kn = + (ZK_par-ZK_prof) * BigR / BB2 * Bgrad_T_k_star * Bgrad_T_T_n * xjac * theta * tstep &
                    + ZK_prof * BigR   * (v_p*T_p /BigR**2 )                       * xjac * theta * tstep
  
  
                    kl1 = index_kl
                    kl2 = index_kl + 1
                    kl3 = index_kl + 2
                    kl4 = index_kl + 3
                    kl5 = index_kl + 4
                    kl6 = index_kl + 5
  
                    ELM_p(mp,ij1,kl1, ife)  =  ELM_p(mp,ij1,kl1, ife) + wst * amat_11
                    ELM_n(mp,ij1,kl2, ife)  =  ELM_n(mp,ij1,kl2, ife) + wst * amat_12_n
  
                    ELM_p(mp,ij1,kl2, ife)  =  ELM_p(mp,ij1,kl2, ife) + wst * amat_12
                    ELM_p(mp,ij1,kl3, ife)  =  ELM_p(mp,ij1,kl3, ife) + wst * amat_13
                    ELM_p(mp,ij1,kl6, ife)  =  ELM_p(mp,ij1,kl6, ife) + wst * amat_16
  
  
                    ELM_p(mp,ij2,kl1, ife)  =  ELM_p(mp,ij2,kl1, ife) + wst * amat_21
                    ELM_p(mp,ij2,kl2, ife)  =  ELM_p(mp,ij2,kl2, ife) + wst * amat_22
                    ELM_p(mp,ij2,kl3, ife)  =  ELM_p(mp,ij2,kl3, ife) + wst * amat_23
                    ELM_n(mp,ij2,kl3, ife)  =  ELM_n(mp,ij2,kl3, ife) + wst * amat_23_n
  
                    ELM_p(mp,ij2,kl4, ife)  =  ELM_p(mp,ij2,kl4, ife) + wst * amat_24
                    ELM_p(mp,ij2,kl5, ife)  =  ELM_p(mp,ij2,kl5, ife) + wst * amat_25
                    ELM_p(mp,ij2,kl6, ife)  =  ELM_p(mp,ij2,kl6, ife) + wst * amat_26
  
  
                    ELM_p(mp,ij3,kl1, ife)  =  ELM_p(mp,ij3,kl1, ife) + wst * amat_31
                    ELM_p(mp,ij3,kl3, ife)  =  ELM_p(mp,ij3,kl3, ife) + wst * amat_33
  
                    ELM_p(mp,ij4,kl2, ife)  =  ELM_p(mp,ij4,kl2, ife) + wst * amat_42
                    ELM_p(mp,ij4,kl4, ife)  =  ELM_p(mp,ij4,kl4, ife) + wst * amat_44
  
  
                    ELM_p(mp,ij5,kl1, ife)  =  ELM_p(mp,ij5,kl1, ife)  + wst * amat_51
                    ELM_k(mp,ij5,kl1, ife)  =  ELM_k(mp,ij5,kl1, ife)  + wst * amat_51_k
  
                    ELM_p(mp,ij5,kl2, ife)  =  ELM_p(mp,ij5,kl2, ife)  + wst * amat_52
  
                    ELM_p(mp,ij5,kl5, ife)  =  ELM_p(mp,ij5,kl5, ife)  + wst * amat_55
                    ELM_k(mp,ij5,kl5, ife)  =  ELM_k(mp,ij5,kl5, ife)  + wst * amat_55_k
                    ELM_n(mp,ij5,kl5, ife)  =  ELM_n(mp,ij5,kl5, ife)  + wst * amat_55_n
                    ELM_kn(mp,ij5,kl5, ife) =  ELM_kn(mp,ij5,kl5, ife) + wst * amat_55_kn
  
  
                    ELM_p(mp,ij6,kl1, ife)  =  ELM_p(mp,ij6,kl1, ife)  + wst * amat_61
                    ELM_k(mp,ij6,kl1, ife)  =  ELM_k(mp,ij6,kl1, ife)  + wst * amat_61_k
  
                    ELM_p(mp,ij6,kl2, ife)  =  ELM_p(mp,ij6,kl2, ife)  + wst * amat_62
                    ELM_p(mp,ij6,kl3, ife)  =  ELM_p(mp,ij6,kl3, ife)  + wst * amat_63
  
                    ELM_p(mp,ij6,kl6, ife)  =  ELM_p(mp,ij6,kl6, ife)  + wst * amat_66
                    ELM_k(mp,ij6,kl6, ife)  =  ELM_k(mp,ij6,kl6, ife)  + wst * amat_66_k
                    ELM_n(mp,ij6,kl6, ife)  =  ELM_n(mp,ij6,kl6, ife)  + wst * amat_66_n
                    ELM_kn(mp,ij6,kl6, ife) =  ELM_kn(mp,ij6,kl6, ife) + wst * amat_66_kn
  
                  enddo
  
                enddo
              enddo
      
            enddo
          enddo
      
        enddo
      enddo
  enddo 
#ifdef USE_GPU
      !$omp end target teams distribute parallel do simd
#endif
      call ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, n_batch_elms, max_batch_size)

#ifdef USE_GPU
    !$omp end target data
#endif
    
    return
  end subroutine element_matrix_fft_kern
    
end module mod_elt_matrix_fft_gpu
    