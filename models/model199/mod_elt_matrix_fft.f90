module mod_elt_matrix_fft
    implicit none
    contains

  !> Element matrices and right-hand sides of model 199, for a batch of elements (device path: one
  !! GPU group, local_elms(batch_start+1 : batch_start+n_batch_elms)) or for one element (host path:
  !! ielm_opt, one call per OpenMP thread):
  !!  1. geometry, fields on all toroidal planes and the source functions at the Gauss points,
  !!  2. for each toroidal plane: the weak-form coefficients at every Gauss point (point_coefficients,
  !!     which holds all the physics of the model) and their contraction with the basis functions into
  !!     the plane matrices ELM_p, ELM_n, ELM_k, ELM_kn and RHS_p, RHS_k (contract_plane),
  !!  3. projection of the plane matrices onto the toroidal harmonics: FFT projection (ELM_apply_fft)
  !!     for the global matrix, direct summation (project_harmonics) for few harmonics and for the
  !!     harmonic matrices of the preconditioner (i_tor_min..i_tor_max).
  !! See mod_elt_matrix_contract for the coefficient form.
  subroutine element_matrix_fft(local_elms, max_batch_size, n_batch_elms, batch_start, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, &
                                ELM, RHS, ELM_p, ELM_n, ELM_k, ELM_kn, RHS_p, RHS_k, &
                                eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t, &
                                i_tor_min, i_tor_max, harmonic_matrix, ELM_pnn, ielm_opt)
#include "mod_parameters.h"
    use mod_parameters,          only: n_var
    use gauss,                   only: n_gauss
    use phys_module,             only: tstep, tstep_prev, time_evol_theta, time_evol_zeta, n_tor_fft_thresh, &
                                       keep_current_prof, gamma
    use mod_sources,             only: sources
    use mod_elt_matrix_contract, only: n_ref, n_kind, n_kind_rhs, gauss_point_data, contract_plane, project_harmonics
#ifdef USE_GPU
    use mod_elm_apply_fft_gpu,   only: ELM_apply_fft
#else
    use mod_elm_apply_fft,       only: ELM_apply_fft
#endif
    implicit none

    integer, parameter :: n_basis   = n_vertex_max*n_degrees   !< basis functions of an element
    integer, parameter :: nb        = n_basis*n_var            !< rows of a plane matrix
    integer, parameter :: kinds_199 = 4                        !< no d2/dphi2 terms: ELM_pnn is not used

    integer, dimension(:), pointer      :: local_elms
    integer,                intent(in)  :: max_batch_size, n_batch_elms, batch_start
    logical,                intent(in)  :: xpoint2
    integer,                intent(in)  :: xcase2
    real*8,                 intent(in)  :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
    real*8, dimension(n_tor*nb, n_tor*nb, max_batch_size) :: ELM
    real*8, dimension(n_tor*nb, max_batch_size)           :: RHS
    real*8, dimension(n_plane, nb, nb, max_batch_size)    :: ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn
    real*8, dimension(n_plane, nb, max_batch_size)        :: RHS_p, RHS_k
    real*8, dimension(n_plane, n_var, n_gauss, n_gauss, max_batch_size) :: eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt
    real*8, dimension(n_plane, n_var, n_gauss, n_gauss, max_batch_size) :: delta_g, delta_s, delta_t
    integer,                intent(in)  :: i_tor_min, i_tor_max
    logical,                intent(in)  :: harmonic_matrix
    integer, optional,      intent(in)  :: ielm_opt

    ! --- Gauss-point data of the batch
    integer :: ielm_batch(n_batch_elms)
    real*8, allocatable, dimension(:,:)       :: basis_size
    real*8, allocatable, dimension(:)         :: h_e
    real*8, allocatable, dimension(:,:,:)     :: x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt
    real*8, allocatable, dimension(:,:,:,:,:) :: eq_spp, eq_tpp, eq_aux_g, eq_aux_s, eq_aux_t, eq_aux_p
    real*8, allocatable, dimension(:,:,:)     :: current_source, particle_source, heat_source
    ! --- Weak-form coefficients of one plane
    real*8, allocatable :: coef(:,:,:,:,:,:,:,:), coef_rhs(:,:,:,:,:,:)

    integer :: ife, ms, mt, mp, ia
    logical :: use_fft
    real*8  :: theta, zeta

#ifdef USE_GPU
    do ife = 1, n_batch_elms
      ielm_batch(ife) = local_elms(batch_start + ife)
    end do
#else
    ielm_batch(1) = ielm_opt
#endif

    gamma = 5.d0 / 3.d0
#ifdef USE_GPU
    ! (gamma is declare target: only an update transfers it)
    !$omp target update to(gamma)
#endif

    ! --- Time integration (theta scheme; zeta corrected for a variable time step)
    theta = time_evol_theta
    zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)

    allocate(basis_size(n_basis, n_batch_elms), h_e(n_batch_elms))
    allocate(x_g (n_gauss, n_gauss, n_batch_elms), x_s (n_gauss, n_gauss, n_batch_elms), x_t (n_gauss, n_gauss, n_batch_elms), &
             x_ss(n_gauss, n_gauss, n_batch_elms), x_st(n_gauss, n_gauss, n_batch_elms), x_tt(n_gauss, n_gauss, n_batch_elms), &
             y_g (n_gauss, n_gauss, n_batch_elms), y_s (n_gauss, n_gauss, n_batch_elms), y_t (n_gauss, n_gauss, n_batch_elms), &
             y_ss(n_gauss, n_gauss, n_batch_elms), y_st(n_gauss, n_gauss, n_batch_elms), y_tt(n_gauss, n_gauss, n_batch_elms))
    allocate(eq_spp(n_plane, n_var, n_gauss, n_gauss, n_batch_elms), eq_tpp(n_plane, n_var, n_gauss, n_gauss, n_batch_elms), &
             eq_aux_g(n_plane, 0, n_gauss, n_gauss, n_batch_elms), eq_aux_s(n_plane, 0, n_gauss, n_gauss, n_batch_elms),   &
             eq_aux_t(n_plane, 0, n_gauss, n_gauss, n_batch_elms), eq_aux_p(n_plane, 0, n_gauss, n_gauss, n_batch_elms))
    allocate(current_source(n_gauss, n_gauss, n_batch_elms), particle_source(n_gauss, n_gauss, n_batch_elms), &
             heat_source   (n_gauss, n_gauss, n_batch_elms))
    allocate(coef    (n_ref, n_ref, n_gauss, n_gauss, n_var, n_var, n_kind, n_batch_elms), &
             coef_rhs(n_ref, n_gauss, n_gauss, n_var, n_kind_rhs, n_batch_elms))

#ifdef USE_GPU
    !$omp target data map(to: ielm_batch) &
    !$omp   map(alloc: basis_size, h_e, x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt,       &
    !$omp              eq_spp, eq_tpp, eq_aux_g, eq_aux_s, eq_aux_t, eq_aux_p,                                    &
    !$omp              current_source, particle_source, heat_source, coef, coef_rhs)
#endif

    ! ------------------------------------------------------------------------------------------------
    ! 1. Gauss-point data: geometry, fields (no auxiliary fields in this model), sources
    ! ------------------------------------------------------------------------------------------------
    call gauss_point_data(n_batch_elms, max_batch_size, 0, ielm_batch, basis_size, h_e,          &
                          x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt,     &
                          eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, eq_spp, eq_tpp,          &
                          delta_g, delta_s, delta_t, eq_aux_g, eq_aux_s, eq_aux_t, eq_aux_p)

#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(3)
#endif
    do ife = 1, n_batch_elms
      do mt = 1, n_gauss
        do ms = 1, n_gauss
          current_source(ms,mt,ife) = 0.d0
          if (keep_current_prof) &
            call current(xpoint2, xcase2, x_g(ms,mt,ife), y_g(ms,mt,ife), Z_xpoint, eq_g(1,1,ms,mt,ife), psi_axis, psi_bnd, &
                         current_source(ms,mt,ife))
          call sources(xpoint2, xcase2, y_g(ms,mt,ife), Z_xpoint, eq_g(1,1,ms,mt,ife), psi_axis, psi_bnd, &
                       particle_source(ms,mt,ife), heat_source(ms,mt,ife))
        end do
      end do
    end do

    ! ------------------------------------------------------------------------------------------------
    ! 2. Plane matrices: weak-form coefficients at the Gauss points, contracted with the basis functions
    ! ------------------------------------------------------------------------------------------------
    do mp = 1, n_plane
#ifdef USE_GPU
      !$omp target teams distribute parallel do collapse(4)
#endif
      do ife = 1, n_batch_elms
        do mt = 1, n_gauss
          do ms = 1, n_gauss
            do ia = 1, n_ref
              call point_coefficients(ife, ms, mt, mp, ia, n_batch_elms, max_batch_size, theta, zeta, xpoint2, &
                                      x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt,        &
                                      eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t,  &
                                      current_source, particle_source, heat_source, coef, coef_rhs)
            end do
          end do
        end do
      end do
#ifdef USE_GPU
      !$omp end target teams distribute parallel do
#endif
      call contract_plane(mp, n_batch_elms, max_batch_size, kinds_199, basis_size, coef, coef_rhs, &
                          ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, RHS_p, RHS_k)
    end do

    ! ------------------------------------------------------------------------------------------------
    ! 3. Projection onto the toroidal harmonics
    ! ------------------------------------------------------------------------------------------------
    use_fft = (i_tor_min == 1) .and. (i_tor_max == n_tor) .and. (n_tor > n_tor_fft_thresh)
    if (use_fft) then
#ifdef USE_GPU
      call ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, n_batch_elms, max_batch_size, &
                         with_pnn=.false.)
#else
      ELM(:,:,1:n_batch_elms) = 0.d0   ! (the host projection adds)
      RHS(:,1:n_batch_elms)   = 0.d0
      call ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, n_batch_elms, max_batch_size)
#endif
    else
      call project_harmonics(n_batch_elms, max_batch_size, i_tor_min, i_tor_max, kinds_199, &
                             ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, RHS_p, RHS_k, ELM, RHS)
    end if

#ifdef USE_GPU
    !$omp end target data
#endif

  end subroutine element_matrix_fft


  !> The physics of model 199: the coefficients of the linearised weak form at the Gauss point (ms, mt)
  !! of batch element ife on toroidal plane mp, for the test reference value ia and all trial reference
  !! values (see mod_elt_matrix_contract):
  !!   coef(ib, ia, ms, mt, r, c, kind, ife)  from amat_<r><c>, amat_<r><c>_n, _k, _kn
  !!   coef_rhs(ia, ms, mt, r, kind, ife)     from rhs_ij_<r>, rhs_ij_<r>_k
  !! The test and trial functions are probed with unit reference values, everything else is the weak
  !! form as written. Shared by the host and the device path.
  subroutine point_coefficients(ife, ms, mt, mp, ia, n_batch_elms, max_batch_size, theta, zeta, xpoint2, &
                                x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt,        &
                                eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t,  &
                                current_source, particle_source, heat_source, coef, coef_rhs)
#include "mod_parameters.h"
      use constants
      use mod_parameters
      use gauss
      use phys_module
      use diffusivities, only: get_dperp, get_zkperp
      use corr_neg
      use equil_info, only : get_psi_n
      use mod_elt_matrix_contract, only: n_ref, n_kind, n_kind_rhs, ref_g, ref_s, ref_t, ref_ss, ref_st, ref_tt
      implicit none
#ifdef USE_GPU
      !$omp declare target
#endif

      ! --- Point, probe and batch layout
      integer, intent(in) :: ife                !< batch entry
      integer, intent(in) :: ms, mt, mp         !< Gauss point and toroidal plane
      integer, intent(in) :: ia                 !< test reference value set to one (see mod_elt_matrix_contract)
      integer, intent(in) :: n_batch_elms, max_batch_size
      real*8,  intent(inout) :: coef    (n_ref, n_ref, n_gauss, n_gauss, n_var, n_var, n_kind, n_batch_elms)
      real*8,  intent(inout) :: coef_rhs(n_ref, n_gauss, n_gauss, n_var, n_kind_rhs, n_batch_elms)

      ! --- Probe values of the test (hv) and trial (hp) function: H, H_s, H_t, H_ss, H_st, H_tt
      real*8     :: hv(n_ref), hp(n_ref)
      integer    :: ib
      real*8     :: xjac, xjac_x, xjac_y, xjac_s, xjac_t, BigR, r2, phi, eps_cyl
      real*8     :: current_source(n_gauss,n_gauss,n_batch_elms),particle_source(n_gauss,n_gauss,n_batch_elms),heat_source(n_gauss,n_gauss,n_batch_elms)
      real*8     :: dj_dpsi, dj_dz
      real*8     :: Bgrad_rho_star,     Bgrad_rho,     Bgrad_T_star,  Bgrad_T, BB2
      real*8     :: Bgrad_rho_star_psi, Bgrad_rho_psi, Bgrad_rho_rho, Bgrad_T_star_psi, Bgrad_T_psi, Bgrad_T_T, BB2_psi
      real*8     :: Bgrad_rho_rho_n, Bgrad_T_T_n, Bgrad_rho_k_star, Bgrad_T_k_star
      real*8     :: D_prof, D_par_local, ZK_prof, psi_norm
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
    
    
      ! --- Gauss-point data of the batch (see element_matrix_fft)
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: x_g, x_s, x_t
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: x_ss, x_st, x_tt
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: y_g, y_s, y_t
      real*8, dimension(n_gauss,n_gauss,n_batch_elms)    :: y_ss, y_st, y_tt
    
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_g, eq_s, eq_t
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_p
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: eq_ss, eq_st, eq_tt
      real*8, dimension(n_plane,n_var,n_gauss,n_gauss,max_batch_size) :: delta_g, delta_s, delta_t


              ! --- Geometry at the Gauss point
              xjac    =x_s(ms,mt, ife)*y_t(ms,mt,ife)  - x_t(ms,mt,ife)*y_s(ms,mt,ife)
      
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
              delta_u_y = ( - x_t(ms,mt,ife) * delta_s(mp,2,ms,mt,ife) + x_s(ms,mt,ife) * delta_t(mp,2,ms,mt,ife) ) / xjac
    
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
              D_par_local = D_par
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
      
              ! --- Test function: reference value ia set to one, the others zero. The toroidal
              ! --- derivative v_p enters through the kind (amat_*_k, amat_*_kn, rhs_ij_*_k).
              hv(:)  = 0.d0
              hv(ia) = 1.d0

              v   = hv(ref_g)
              v_x = (  y_t(ms,mt,ife) * hv(ref_s) - y_s(ms,mt,ife) * hv(ref_t) ) / xjac
              v_y = (- x_t(ms,mt,ife) * hv(ref_s) + x_s(ms,mt,ife) * hv(ref_t) ) / xjac

              v_s = hv(ref_s)
              v_t = hv(ref_t)
              v_p = hv(ref_g)

              v_ss = hv(ref_ss)
              v_tt = hv(ref_tt)
              v_st = hv(ref_st)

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
              - (D_par_local-D_prof) * BigR / BB2 * Bgrad_rho_star * Bgrad_rho                 * xjac * tstep &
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

              ! --- Right-hand side coefficients of test reference value ia
              coef_rhs(ia, ms, mt, :, :, ife) = 0.d0
              coef_rhs(ia, ms, mt, 1, 1, ife) = rhs_ij_1
              coef_rhs(ia, ms, mt, 2, 1, ife) = rhs_ij_2
              coef_rhs(ia, ms, mt, 3, 1, ife) = rhs_ij_3
              coef_rhs(ia, ms, mt, 4, 1, ife) = rhs_ij_4
              coef_rhs(ia, ms, mt, 5, 1, ife) = rhs_ij_5
              coef_rhs(ia, ms, mt, 6, 1, ife) = rhs_ij_6
              coef_rhs(ia, ms, mt, 5, 2, ife) = rhs_ij_5_k
              coef_rhs(ia, ms, mt, 6, 2, ife) = rhs_ij_6_k

              ! --- Trial function: reference value ib set to one, the others zero. The toroidal
              ! --- derivative psi_p enters through the kind (amat_*_n, amat_*_kn).
              do ib = 1, n_ref

                    hp(:)  = 0.d0
                    hp(ib) = 1.d0

                    psi   = hp(ref_g)

                    psi_x = (   y_t(ms,mt,ife) * hp(ref_s) - y_s(ms,mt,ife) * hp(ref_t) ) / xjac
                    psi_y = ( - x_t(ms,mt,ife) * hp(ref_s) + x_s(ms,mt,ife) * hp(ref_t) ) / xjac

                    psi_p  = hp(ref_g)
                    psi_s  = hp(ref_s)
                    psi_t  = hp(ref_t)
                    psi_ss = hp(ref_ss)
                    psi_tt = hp(ref_tt)
                    psi_st = hp(ref_st)
  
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
  
  
                    ! --- Matrix coefficients of test reference value ia and trial reference value ib,
                    ! --- by kind (1 p, 2 n, 3 k, 4 kn; see mod_elt_matrix_contract)
                    coef(ib, ia, ms, mt, :, :, :, ife) = 0.d0
                    coef(ib, ia, ms, mt, 1, 1, 1, ife) = amat_11
                    coef(ib, ia, ms, mt, 1, 2, 1, ife) = amat_12
                    coef(ib, ia, ms, mt, 1, 2, 2, ife) = amat_12_n
                    coef(ib, ia, ms, mt, 1, 3, 1, ife) = amat_13
                    coef(ib, ia, ms, mt, 1, 6, 1, ife) = amat_16

                    coef(ib, ia, ms, mt, 2, 1, 1, ife) = amat_21
                    coef(ib, ia, ms, mt, 2, 2, 1, ife) = amat_22
                    coef(ib, ia, ms, mt, 2, 3, 1, ife) = amat_23
                    coef(ib, ia, ms, mt, 2, 3, 2, ife) = amat_23_n
                    coef(ib, ia, ms, mt, 2, 4, 1, ife) = amat_24
                    coef(ib, ia, ms, mt, 2, 5, 1, ife) = amat_25
                    coef(ib, ia, ms, mt, 2, 6, 1, ife) = amat_26

                    coef(ib, ia, ms, mt, 3, 1, 1, ife) = amat_31
                    coef(ib, ia, ms, mt, 3, 3, 1, ife) = amat_33

                    coef(ib, ia, ms, mt, 4, 2, 1, ife) = amat_42
                    coef(ib, ia, ms, mt, 4, 4, 1, ife) = amat_44

                    coef(ib, ia, ms, mt, 5, 1, 1, ife) = amat_51
                    coef(ib, ia, ms, mt, 5, 1, 3, ife) = amat_51_k
                    coef(ib, ia, ms, mt, 5, 2, 1, ife) = amat_52
                    coef(ib, ia, ms, mt, 5, 5, 1, ife) = amat_55
                    coef(ib, ia, ms, mt, 5, 5, 2, ife) = amat_55_n
                    coef(ib, ia, ms, mt, 5, 5, 3, ife) = amat_55_k
                    coef(ib, ia, ms, mt, 5, 5, 4, ife) = amat_55_kn

                    coef(ib, ia, ms, mt, 6, 1, 1, ife) = amat_61
                    coef(ib, ia, ms, mt, 6, 1, 3, ife) = amat_61_k
                    coef(ib, ia, ms, mt, 6, 2, 1, ife) = amat_62
                    coef(ib, ia, ms, mt, 6, 3, 1, ife) = amat_63
                    coef(ib, ia, ms, mt, 6, 6, 1, ife) = amat_66
                    coef(ib, ia, ms, mt, 6, 6, 2, ife) = amat_66_n
                    coef(ib, ia, ms, mt, 6, 6, 3, ife) = amat_66_k
                    coef(ib, ia, ms, mt, 6, 6, 4, ife) = amat_66_kn

              enddo ! ib: trial reference values

  end subroutine point_coefficients
    
end module mod_elt_matrix_fft
    
