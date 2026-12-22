module mod_gpu
#include "mod_parameters.h"
implicit none

public :: gpu_mpi_init
public :: gpu_enter_nodes_elements, gpu_update_nodes_elements
public :: gpu_enter_aux_nodes, gpu_update_aux_nodes
public :: gpu_init_batches
public :: gpu_update_phys_module_kinetic, gpu_update_phys_module

contains
subroutine gpu_mpi_init(my_id, my_gpu_id)
  use mpi_mod, only: MPI_COMM_SPLIT_TYPE, MPI_COMM_RANK, MPI_COMM_SIZE, MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, MPI_INFO_NULL
  use omp_lib, only: omp_get_num_devices, omp_set_default_device

  integer, intent(in) :: my_id
  integer, intent(out) :: my_gpu_id 
  
  !> local variables
  integer :: node_rank, node_size
  integer :: node_comm, ierr

#ifdef USE_GPU
  ! --- Set the default device for OpenMP
  ! --- Determine the 'node local' ID of each MPI proc
  call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0,&
                            MPI_INFO_NULL, node_comm, ierr)
  
  call MPI_COMM_RANK(node_comm, node_rank, ierr)
  call MPI_COMM_SIZE(node_comm, node_size, ierr)
  
  if (my_id .eq. 0) then
    write(*,*) "-------------- GPU initialisation --------------"
    write(*,*) "INFO: Number of GPUs available on the node: ", omp_get_num_devices()
    write(*,*) "INFO: Number of MPI tasks on the node: ", node_size
  end if

  if (my_id .eq. 0) then
    if (node_size .gt. omp_get_num_devices()) then 
      write(*,*)  "Warning: More tasks than GPUs."
      write(*,*)  "Tasks per node: ", node_size
      write(*,*)  "GPUs per node: ", omp_get_num_devices()
      write(*,*)  "Oversubscribing GPUs"
    elseif(node_size .lt. omp_get_num_devices()) then
      write(*,*)  "Warning: More GPUs than tasks."
      write(*,*)  "Tasks per node: ", node_size
      write(*,*)  "GPUs per node: ", omp_get_num_devices()
      write(*,*)  "Not all GPUs will be used"
    endif
    write(*,*) "------------------------------------------------"
  endif

  if (omp_get_num_devices() == 0) then
    ! No device visible (or OMP_TARGET_OFFLOAD=DISABLED): the target regions run on the host
    if (my_id == 0) write(*,*) "WARNING: no offload device found, the GPU code path runs on the host"
    my_gpu_id = 0
    return
  end if

  my_gpu_id = mod(node_rank, omp_get_num_devices())

  ! --- Set the appropriate GPU as device
  call omp_set_default_device(my_gpu_id)
#endif

end subroutine gpu_mpi_init

subroutine gpu_enter_nodes_elements()
    use nodes_elements
    use data_structure, only: assembly_tables

#ifdef USE_GPU
    !!$omp target enter data map(to: element_list, element_list%element, node_list, node_list%node, bnd_node_list, bnd_elm_list)
    !$omp target enter data map(to: node_list_soa, node_list_soa%x, node_list_soa%values, node_list_soa%deltas) &
    !$omp                   map(to: node_list_soa%index, node_list_soa%boundary, node_list_soa%boundary_index)
    !$omp target enter data map(to: element_list_soa, element_list_soa%vertex, element_list_soa%neighbours, element_list_soa%size)
    !$omp target enter data map(to: bnd_node_list, bnd_elm_list)
#endif

    ! --- Rebuild the assembly tables for the new grid
    assembly_tables%valid = .false.

end subroutine gpu_enter_nodes_elements

subroutine gpu_update_nodes_elements()
    use nodes_elements
      
#ifdef USE_GPU
    !!$omp target update to(node_list%node(1:node_list%n_nodes), element_list%element(1:element_list%n_elements))
    !$omp target update to(node_list_soa%values, node_list_soa%deltas)
#endif

end subroutine gpu_update_nodes_elements

subroutine gpu_enter_aux_nodes()
    use nodes_elements

#ifdef USE_GPU
    !!$omp target enter data map(to: aux_node_list)
    !$omp target enter data map(to: aux_node_list_soa, aux_node_list_soa%x, aux_node_list_soa%values, aux_node_list_soa%deltas)
#endif

end subroutine gpu_enter_aux_nodes

subroutine gpu_update_aux_nodes()
    use nodes_elements

#ifdef USE_GPU
    !!$omp target update to(aux_node_list%node(1:aux_node_list%n_nodes))
    !$omp target update to(aux_node_list_soa%values, aux_node_list_soa%deltas)
#endif

end subroutine gpu_update_aux_nodes

subroutine gpu_init_batches(mhd_sim, a_mat)
    use mpi_mod
    use mod_parameters
    use mod_color_elements, only: color_elements_greedy, group_elements
    use tr_module
    use phys_module
    use mod_simulation_data, only: type_MHD_SIM
    use mod_sparse_matrix, only: type_SP_MATRIX
    use data_structure, only: assembly_tables


    type(type_MHD_SIM),     intent(inout)           :: mhd_sim
    type(type_SP_MATRIX),   intent(inout)           :: a_mat

    
    integer, dimension(:), pointer                  :: local_elms_grouped => null()
    integer, dimension(:), pointer                  :: group_start_idx => null()
    integer, dimension(:), pointer                  :: group_size => null()
    integer                                         :: ierr

#ifdef USE_GPU
    if (use_coloring) then 
      call color_elements_greedy(mhd_sim%node_list, mhd_sim%element_list, mhd_sim%local_elms, mhd_sim%n_local_elms, &
      n_color, mhd_sim%n_local_elms, a_mat)

      ! Find the maximum number of colors needed by a local domain (Used to balance overall computation)
      call MPI_ALLReduce(MPI_IN_PLACE, n_color, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD, ierr)

      ! Cecking the elements per color against the number of SMs (NVIDIA A100, but others are similar) to provide performance warning
      if ((mhd_sim%my_id == 0) .and. (ceiling(float(mhd_sim%n_local_elms)/float(n_color)) + 1 .lt. 108)) then
        write(*,*) "WARNING: Balanced group size might be too small!" 
      endif

      ! Call color_elements again for optimal group balancing 
      call color_elements_greedy(mhd_sim%node_list, mhd_sim%element_list, mhd_sim%local_elms, mhd_sim%n_local_elms, &
      n_color, ceiling(float(mhd_sim%n_local_elms)/float(n_color)) + 1, a_mat)
    endif 

    mhd_sim%n_batch = n_color

    call tr_allocatep(local_elms_grouped,1, mhd_sim%n_local_elms, "local_elms_grouped",CAT_FEM)
    call tr_allocatep(group_start_idx, 1, mhd_sim%n_batch, "group_start_idx", CAT_FEM)
    call tr_allocatep(group_size, 1, mhd_sim%n_batch, "group_size", CAT_FEM)
  
    mhd_sim%local_elms_grouped => local_elms_grouped
    mhd_sim%group_start_idx => group_start_idx
    mhd_sim%group_size => group_size

    call group_elements(mhd_sim%local_elms_grouped, mhd_sim%group_start_idx, mhd_sim%group_size, mhd_sim%n_batch, mhd_sim%max_batch_size, mhd_sim%local_elms, mhd_sim%n_local_elms, &
                          mhd_sim%element_list, use_coloring)

    !!$omp target enter data map(to: a_mat%i_tor_min, a_mat%i_tor_max)
    !$omp target enter data map(to: a_mat)
    !$omp target enter data map(to: a_mat%ijA_size(:), a_mat%ijA_index(:,:), a_mat%irn_jcn(:,:))
    !$omp target enter data map(to: mhd_sim)
    !$omp target enter data map(to: mhd_sim%local_elms(:), local_elms_grouped(:), group_start_idx(:), group_size(:))

    ! --- Rebuild the assembly tables in the next matrix construction
    assembly_tables%valid = .false.

    ! Print various metrics about the setup for each process (for debugging and user information) 
    if (mhd_sim%my_id >= 0) then
      write(*,*) '**************************************'
      write(*,*) 'MyID: ', mhd_sim%my_id, ' MyGPU: ', mhd_sim%my_gpu_id 
      write(*,*) 'Number of batches/colors: ', mhd_sim%n_batch
      write(*,*) 'Local elements: ',      mhd_sim%n_local_elms
      write(*,*) 'Global size of batch/group: ', mhd_sim%max_batch_size
      write(*,*) 'Max groupsize: ', maxval(mhd_sim%group_size)
      write(*,*) 'Min groupsize: ', minval(mhd_sim%group_size)
      write(*,*) 'Max start idx: ', maxval(mhd_sim%group_start_idx)
      write(*,*) '**************************************'
    endif
#else
  ! Set default values for CPU execution
    mhd_sim%n_batch = 1
    mhd_sim%local_elms_grouped => mhd_sim%local_elms
    call tr_allocatep(group_start_idx, 1, 1, "group_start_idx", CAT_FEM)
    call tr_allocatep(group_size, 1, 1, "group_size", CAT_FEM)
    mhd_sim%group_start_idx => group_start_idx
    mhd_sim%group_start_idx(1) = 0
    mhd_sim%group_size => group_size
    mhd_sim%group_size(1) = mhd_sim%n_local_elms

    ! --- Rebuild the assembly tables in the next matrix construction
    assembly_tables%valid = .false.
#endif
end subroutine gpu_init_batches


  !> update the target physical module variables
subroutine gpu_update_phys_module_kinetic()
    use phys_module
#ifdef USE_GPU
    !$omp target update to(F0, mode, central_mass, central_density, tstep, mode_coord)
#endif
end subroutine gpu_update_phys_module_kinetic

subroutine gpu_update_phys_module()
    use phys_module
    use pellet_module,         only: total_pellet_volume
    use vacuum,                only: current_FB_fact
    use mod_coupling_settings, only: use_ncs, use_ics, use_rep, use_epf, use_kin_recomb_global
    use coupling_variables
#ifdef USE_GPU
    logical, save :: pellets_mapped = .false.

    ! Every phys_module variable in a declare target list has to be in this update: a map(to:) clause on a
    ! declare target variable never transfers it (the device copy is always present).
    !$omp target update to(gamma, bootstrap_psin_cutoff, mode_coord)
    !$omp target update to(n_wall_blocks, n_tor_fft_thresh,grid_to_wall, bc_natural_open, keep_n0_const, &
    !$omp                   eta, eta_ohmic, eta_T_dependent, T_max_eta, T_max_eta_ohm, visco, visco_t_dependent, &
    !$omp                   F0, mode, keep_current_prof, D_par, ZK_par, D_prof_neg, D_prof_neg_thresh, ZK_prof_neg, ZK_prof_neg_thresh, &
    !$omp                   t_max_visco, eta_coul_log_dep, central_density, central_mass, lna_center, minrad, old_deuterium_atomic, deuterium_adas, &
    !$omp                   deuterium_adas_1e20, &
    !$omp                   num_d_perp, D_perp, num_d_perp_x, num_d_perp_y, num_d_perp_len, & 
    !$omp                   num_zk_perp, num_zk_e_perp, num_zk_i_perp, ZK_perp, ZK_e_perp, &
    !$omp                   ZK_i_perp, num_zk_perp_x, num_zk_perp_y, num_zk_perp_len, &
    !$omp                   num_zk_e_perp_x, num_zk_i_perp_x, num_zk_e_perp_y, num_zk_i_perp_y, num_zk_e_perp_len, num_zk_i_perp_len, &
    !$omp                   xpoint, xcase, &
    !$omp                   D_perp_pri, D_perp_pri_z0, D_perp_pri_width, ZK_perp_pri, ZK_perp_pri_z0, ZK_perp_pri_width, &
    !$omp                   ZK_i_perp_pri, ZK_i_perp_pri_z0, ZK_i_perp_pri_width, ZK_e_perp_pri, ZK_e_perp_pri_z0, ZK_e_perp_pri_width, &
    !$omp                   num_v_pinch, V_pinch_gauss, V_pinch_psin, V_pinch_sig, num_v_pinch_len, &
    !$omp                   num_nimp_bg, num_nimp_bg_len, nimp_bg_profile_type, &
    !$omp                   num_d_perp_imp, num_d_perp_len_imp, &
    !$omp                   T_min_neg, corr_neg_temp_coef, &
    !$omp                   particlesource, particlesource_psin, particlesource_sig, particlesource_gauss, particlesource_gauss_psin, particlesource_gauss_sig, &
    !$omp                   edgeparticlesource, edgeparticlesource_psin, edgeparticlesource_sig, &
    !$omp                   privparticlesource, privparticlesource_z0, privparticlesource_width, &
    !$omp                   keep_current_prof_open, keep_current_psin_cutoff, keep_current_psin_sig, keep_current_z_sig, &
    !$omp                   heatsource, heatsource_psin, heatsource_sig, heatsource_gauss, heatsource_gauss_psin, heatsource_gauss_sig, &
    !$omp                   heatsource_i, heatsource_i_psin, heatsource_i_sig, heatsource_gauss_i, heatsource_gauss_i_psin, heatsource_gauss_i_sig, &
    !$omp                   heatsource_e, heatsource_e_psin, heatsource_e_sig, heatsource_gauss_e, heatsource_gauss_e_psin, heatsource_gauss_e_sig, &
    !$omp                   eta_num, visco_num, &
    !$omp                   eta_num_T_dependent, eta_num_psin_dependent, eta_num_prof, visco_num_t_dependent, add_sources_in_sc, &
    !$omp                   D_perp_sc_num, D_par_sc_num, Dn_pol_sc_num, Dn_p_sc_num, D_perp_imp_sc_num, D_par_imp_sc_num, &
    !$omp                   ZK_perp_sc_num, ZK_par_sc_num, ZK_i_perp_sc_num, ZK_i_par_sc_num, ZK_e_perp_sc_num, ZK_e_par_sc_num, &
    !$omp                   visco_sc_num, visco_par_sc_num, &
    !$omp                   tstep, tstep_prev, time_evol_theta, time_evol_zeta, t_now, & 
    !$omp                   ns_amplitude, ns_R, ns_Z,ns_phi,  drift_distance, ns_delta_minor_rad, use_imp_adas, &
    !$omp                   ns_tor_norm, t_ns, ns_deltaphi, ns_radius, imp_type, &
    !$omp                   JET_MGI, ASDEX_MGI, index_main_imp, nimp_bg, A_Dmv, K_Dmv, V_Dmv, P_Dmv, L_tube, ksi_ion, &
    !$omp                   using_spi, spi_tor_rot, spi_num_vol, n_spi, n_spi_tot, ns_radius_ratio, ns_radius_min, n_inj, n_adas, &
    !$omp                   freeboundary_equil, &
    !$omp                   zkpar_t_dependent, &
    !$omp                   rho_0, rho_1, rho_coef, &
    !$omp                   num_rho, num_rho_len, num_rho_x, num_rho_y0, num_rho_y1, num_rho_y2, num_rho_y3, &
    !$omp                   T_0, T_1, T_coef, Ti_0, Ti_1, Ti_coef, Te_0, Te_1, Te_coef, &
    !$omp                   num_T, num_T_len, num_T_x, num_T_y0, num_T_y1, num_T_y2, num_T_y3, &
    !$omp                   num_Ti, num_Ti_len, num_Ti_x, num_Ti_y0, num_Ti_y1, num_Ti_y2, num_Ti_y3, &
    !$omp                   num_Te, num_Te_len, num_Te_x, num_Te_y0, num_Te_y1, num_Te_y2, num_Te_y3, &
    !$omp                   FF_0, FF_1, FF_coef, &
    !$omp                   num_ffprime, num_ffprime_len, num_ffprime_x, num_ffprime_y0, num_ffprime_y1, num_ffprime_y2, &
    !$omp                   num_neo_len, &
    !$omp                   V_0, V_1, V_coef, &
    !$omp                   num_rot, num_rot_len, &
    !$omp                   T_min, ne_SI_min, Te_eV_min, rho_min_neg, corr_neg_dens_coef, rho_min, rn0_min)
    ! parameters of the weak form, see phys_module
    !$omp target update to(bootstrap, NEO, tauIC, Wdia, thermalization, use_sc, use_pellet, energy_teleported, &
    !$omp                   implicit_heat_source, constant_imp_source, normalized_velocity_profile, delta_n_convection, &
    !$omp                   visco_old_setup, visco_heating, visco_par, visco_par_num, visco_par_par, visco_par_heating, &
    !$omp                   tgnum_u, tgnum_rho, tgnum_T, tgnum_Ti, tgnum_Te, tgnum_vpar, tgnum_rhoimp, &
    !$omp                   D_perp_num, D_perp_num_tanh, D_perp_num_tanh_psin, D_perp_num_tanh_sig, Dn_perp_num, &
    !$omp                   D_prof_tot_neg_thresh, D_prof_imp_neg_thresh, D_par_imp, D_perp_imp, &
    !$omp                   D_neutral_x, D_neutral_y, D_neutral_p, &
    !$omp                   ZK_perp_num, ZK_perp_num_tanh, ZK_perp_num_tanh_psin, ZK_perp_num_tanh_sig, &
    !$omp                   ZK_i_perp_num, ZK_i_perp_num_tanh, ZK_i_perp_num_tanh_psin, ZK_i_perp_num_tanh_sig, &
    !$omp                   ZK_e_perp_num, ZK_e_perp_num_tanh, ZK_e_perp_num_tanh_psin, ZK_e_perp_num_tanh_sig, &
    !$omp                   ZK_par_max, ZK_par_neg, ZK_par_neg_thresh, T_min_ZKpar, Ti_min_ZKpar, Te_min_ZKpar, &
    !$omp                   ZK_i_par, ZK_i_par_neg, ZK_i_par_neg_thresh, ZK_i_prof_neg, ZK_i_prof_neg_thresh, &
    !$omp                   ZK_e_par, ZK_e_par_neg, ZK_e_par_neg_thresh, ZK_e_prof_neg, ZK_e_prof_neg_thresh, &
    !$omp                   use_ZKperp_times_density, ZKperp_density_floor, &
    !$omp                   pellet_amplitude, pellet_R, pellet_Z, pellet_phi, pellet_radius, pellet_sig, pellet_length, &
    !$omp                   pellet_psi, pellet_delta_psi, pellet_theta, pellet_ellipse, pellet_density, pellet_particles)
    if (num_d_perp_imp) then
      !$omp target update to(num_d_perp_x_imp, num_d_perp_y_imp)
    end if
    if (allocated(pellets)) then
      if (.not. pellets_mapped) then
        !$omp target enter data map(always, to: pellets)
        pellets_mapped = .true.
      end if
      !$omp target update to(pellets)
    end if
    !$omp target update to(total_pellet_volume, current_FB_fact)
    !$omp target update to(use_ncs, use_ics, use_rep, use_epf, use_kin_recomb_global)
    !$omp target update to(rho_idx_kin, mom_par_idx_kin, P_par_idx_kin, P_perp_idx_kin, j_Phi_idx_kin, &
    !$omp                   PI_RR_idx_kin, PI_ZZ_idx_kin, PI_PHIPHI_idx_kin, PI_RZ_idx_kin, PI_RPHI_idx_kin, PI_ZPHI_idx_kin)
#ifdef WITH_TiTe
    !$omp target update to(E_Te_idx_kin, E_Ti_idx_kin)
#else
    !$omp target update to(E_idx_kin)
#endif
#endif
  end subroutine gpu_update_phys_module



end module mod_gpu
    
