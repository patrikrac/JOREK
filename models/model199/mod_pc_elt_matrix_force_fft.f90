!> The force operator W of the SF preconditioner's pair_w, the matrix ADDED
!! to B_22: the curvature part of the composed momentum Schur complement
!! (Chacon JCP 526 (2025) Eq. (19); the bending and kink parts go through
!! pair_w's explicit (psi, j) rows, mod_petsc_pc_sf). With
!! [a,b] = a_R b_Z - a_Z b_R and p0 = rho0 T0,
!!
!!   W(du,v) = (theta dt)^2/opz int ( - 2 R^2 dZ v [p0,du] - 4 gamma R p0 dZ v dZ du ) dR dZ
!!
!! both halves of -grad(dv.grad p0 + gamma p0 div dv): dp = theta dt/opz
!! (R[du,p0] - 2 gamma p0 dZ du) from the rho and T rows' couplings and
!! masses. The gamma part is symmetric negative semi-definite. Poloidal only:
!! one toroidal channel.
module mod_pc_elt_matrix_force_fft

  use mod_pc_fft_scatter, only: scatter_fft_to_elm, scatter_fft_to_elm_n, scatter_fft_to_elm_k, &
                                scatter_fft_to_elm_kn, pc_my_fft

  implicit none
  private

  public :: pc_elt_matrix_force_fft, pc_elt_matrix_mass_rho, pc_elt_matrix_eta, pc_elt_matrix_moments

contains

subroutine pc_elt_matrix_force_fft(element, nodes, ELM, ELM_v)

  use mod_parameters
  use data_structure, only: type_element, type_node
  use gauss
  use basis_at_gaussian
  use phys_module

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)

#define NFV (n_vertex_max*n_degrees)
#define DFV (n_tor*n_vertex_max*n_degrees)

  real*8, dimension(DFV, DFV), intent(out) :: ELM
  !> v_par's W terms (model600 only): zero here, for the common interface
  real*8, dimension(DFV, DFV, 3), intent(out), optional :: ELM_v

  real*8, dimension(n_plane, NFV, NFV) :: ELM_p
  real*8, dimension(n_gauss, n_gauss) :: x_g, x_s, x_t, y_s, y_t
  !> rho0 (1) and T0 (2) and their s, t derivatives
  real*8, dimension(n_plane, 2, n_gauss, n_gauss) :: eq_g, eq_s, eq_t
  real*8 :: f_x(NFV), f_y(NFV)              !< basis gradients at the Gauss point

  integer :: i, j, k, ms, mt, mp, in, q
  integer :: index_ij, index_kl
  real*8  :: wst, xjac, BigR, theta, zeta_t, pref, GAMMA_l, sz
  real*8  :: r0, r0_x, r0_y, T0, T0_x, T0_y, p0, p0_x, p0_y
  real*8  :: f_s, f_t, v_y, u_x, u_y, a_curv, a_uu
  integer, parameter :: vrt(2) = [var_rho, var_T]
  real*8     :: in_fft(1:n_plane)
  complex*16 :: out_fft(1:n_plane)

  ELM   = 0.d0
  if (present(ELM_v)) ELM_v = 0.d0
  ELM_p = 0.d0

  ! the model's own element routine overrides GAMMA locally
  GAMMA_l = 5.d0 / 3.d0
  theta  = time_evol_theta
  zeta_t = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)
  pref   = (theta * tstep)**2 / (1.d0 + zeta_t)

  x_g = 0.d0; x_s = 0.d0; x_t = 0.d0; y_s = 0.d0; y_t = 0.d0
  eq_g = 0.d0; eq_s = 0.d0; eq_t = 0.d0
  do i = 1, n_vertex_max
    do j = 1, n_degrees
      sz = element%size(i,j)
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          x_g(ms,mt) = x_g(ms,mt) + nodes(i)%x(1,j,1) * sz * H(i,j,ms,mt)
          x_s(ms,mt) = x_s(ms,mt) + nodes(i)%x(1,j,1) * sz * H_s(i,j,ms,mt)
          x_t(ms,mt) = x_t(ms,mt) + nodes(i)%x(1,j,1) * sz * H_t(i,j,ms,mt)
          y_s(ms,mt) = y_s(ms,mt) + nodes(i)%x(1,j,2) * sz * H_s(i,j,ms,mt)
          y_t(ms,mt) = y_t(ms,mt) + nodes(i)%x(1,j,2) * sz * H_t(i,j,ms,mt)
          do mp = 1, n_plane
            do k = 1, 2
              do in = 1, n_tor
                eq_g(mp,k,ms,mt) = eq_g(mp,k,ms,mt) &
                     + nodes(i)%values(in,j,vrt(k)) * sz * H(i,j,ms,mt)   * HZ(in,mp)
                eq_s(mp,k,ms,mt) = eq_s(mp,k,ms,mt) &
                     + nodes(i)%values(in,j,vrt(k)) * sz * H_s(i,j,ms,mt) * HZ(in,mp)
                eq_t(mp,k,ms,mt) = eq_t(mp,k,ms,mt) &
                     + nodes(i)%values(in,j,vrt(k)) * sz * H_t(i,j,ms,mt) * HZ(in,mp)
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo

  do ms = 1, n_gauss
   do mt = 1, n_gauss
    wst  = wgauss(ms)*wgauss(mt)
    xjac = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
    BigR = x_g(ms,mt)
    do q = 1, NFV
      i = (q - 1) / n_degrees + 1; j = mod(q - 1, n_degrees) + 1
      f_s = h_s(i,j,ms,mt) * element%size(i,j)
      f_t = h_t(i,j,ms,mt) * element%size(i,j)
      f_x(q) = (  y_t(ms,mt)*f_s - y_s(ms,mt)*f_t ) / xjac
      f_y(q) = ( -x_t(ms,mt)*f_s + x_s(ms,mt)*f_t ) / xjac
    enddo

    do mp = 1, n_plane
      r0   = abs(eq_g(mp,1,ms,mt))
      r0_x = (  y_t(ms,mt)*eq_s(mp,1,ms,mt) - y_s(ms,mt)*eq_t(mp,1,ms,mt) ) / xjac
      r0_y = ( -x_t(ms,mt)*eq_s(mp,1,ms,mt) + x_s(ms,mt)*eq_t(mp,1,ms,mt) ) / xjac
      T0   = abs(eq_g(mp,2,ms,mt))
      T0_x = (  y_t(ms,mt)*eq_s(mp,2,ms,mt) - y_s(ms,mt)*eq_t(mp,2,ms,mt) ) / xjac
      T0_y = ( -x_t(ms,mt)*eq_s(mp,2,ms,mt) + x_s(ms,mt)*eq_t(mp,2,ms,mt) ) / xjac
      p0_x = r0_x*T0 + r0*T0_x
      p0_y = r0_y*T0 + r0*T0_y
      p0   = r0 * T0

      do index_ij = 1, NFV
        v_y = f_y(index_ij)
        do index_kl = 1, NFV
          u_x = f_x(index_kl); u_y = f_y(index_kl)
          a_curv = - 2.d0 * BigR**2 * v_y * ( p0_x*u_y - p0_y*u_x ) &
                   - 4.d0 * GAMMA_l * BigR * p0 * v_y * u_y
          a_uu = pref * ( a_curv ) * xjac
          ELM_p(mp,index_ij,index_kl) = ELM_p(mp,index_ij,index_kl) + wst * a_uu
        enddo
      enddo
    enddo
   enddo
  enddo

  do i = 1, NFV
    do j = 1, NFV
      if (maxval(abs(ELM_p(1:n_plane,i,j))) == 0.d0) cycle
      in_fft = ELM_p(1:n_plane,i,j)
#ifdef USE_FFTW
      call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
      call pc_my_fft(in_fft, out_fft, n_plane)
#endif
      call scatter_fft_to_elm(out_fft, i, j, ELM, DFV)
    enddo
  enddo
  ! the scatter accumulates each (row, col) pair twice (as mod_elt_matrix_fft)
  ELM = 0.5d0 * ELM

end subroutine pc_elt_matrix_force_fft

!> The inertia of the vorticity-space Schur PC (mod_petsc_pc_vs), one
!! variable: M_rho(v, w) = opz int rho0 R^3 v w dR dZ, with rho0 the full
!! density (all harmonics, through the FFT scatter). With B_44 = (v, w R) and
!! B_42 = (grad v, R grad u), the inertia part of B_22,
!! -opz (grad v, rho0 R^3 grad u), is -M_rho B_44^-1 B_42 up to the
!! gradients of rho0 R^2. With -vs_pressure mass, plus the pressure term as a
!! mass on the vorticity (mod_pc_pressure_mass).
subroutine pc_elt_matrix_mass_rho(element, nodes, ELM)

  use mod_parameters
  use data_structure, only: type_element, type_node
  use gauss
  use basis_at_gaussian
  use phys_module
  use mod_pc_pressure_mass, only: pm_on, pm_element, PM_RHO_ABS

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(DFV, DFV), intent(out) :: ELM

  real*8, dimension(n_plane, NFV, NFV) :: ELM_p
  real*8, dimension(n_gauss, n_gauss) :: x_g, x_s, x_t, y_s, y_t
  real*8, dimension(n_plane, n_gauss, n_gauss) :: r_g     !< rho0 on the planes
  real*8 :: f_v(NFV)                                       !< basis values at the Gauss point
  integer :: i, j, ms, mt, mp, in, q
  real*8  :: wst, xjac, wr, zeta_t, sz
  real*8     :: in_fft(1:n_plane)
  complex*16 :: out_fft(1:n_plane)

  ELM   = 0.d0
  ELM_p = 0.d0
  zeta_t = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)

  x_g = 0.d0; x_s = 0.d0; x_t = 0.d0; y_s = 0.d0; y_t = 0.d0; r_g = 0.d0
  do i = 1, n_vertex_max
    do j = 1, n_degrees
      sz = element%size(i,j)
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          x_g(ms,mt) = x_g(ms,mt) + nodes(i)%x(1,j,1) * sz * H(i,j,ms,mt)
          x_s(ms,mt) = x_s(ms,mt) + nodes(i)%x(1,j,1) * sz * H_s(i,j,ms,mt)
          x_t(ms,mt) = x_t(ms,mt) + nodes(i)%x(1,j,1) * sz * H_t(i,j,ms,mt)
          y_s(ms,mt) = y_s(ms,mt) + nodes(i)%x(1,j,2) * sz * H_s(i,j,ms,mt)
          y_t(ms,mt) = y_t(ms,mt) + nodes(i)%x(1,j,2) * sz * H_t(i,j,ms,mt)
          do mp = 1, n_plane
            do in = 1, n_tor
              r_g(mp,ms,mt) = r_g(mp,ms,mt) + nodes(i)%values(in,j,var_rho) * sz * H(i,j,ms,mt) * HZ(in,mp)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo

  do ms = 1, n_gauss
    do mt = 1, n_gauss
      wst  = wgauss(ms)*wgauss(mt)
      xjac = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
      do q = 1, NFV
        f_v(q) = H((q - 1) / n_degrees + 1, mod(q - 1, n_degrees) + 1, ms, mt) &
                 * element%size((q - 1) / n_degrees + 1, mod(q - 1, n_degrees) + 1)
      enddo
      do mp = 1, n_plane
        ! the model's inertia: r0_hat BigR = rho0 R^3, rho0 = |rho| as in its element matrix
        wr = wst * abs(r_g(mp,ms,mt)) * x_g(ms,mt)**3 * xjac
        do i = 1, NFV
          do j = 1, NFV
            ELM_p(mp,i,j) = ELM_p(mp,i,j) + wr * f_v(i) * f_v(j)
          enddo
        enddo
      enddo
    enddo
  enddo

  do i = 1, NFV
    do j = 1, NFV
      in_fft = ELM_p(1:n_plane,i,j)
#ifdef USE_FFTW
      call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
      call pc_my_fft(in_fft, out_fft, n_plane)
#endif
      call scatter_fft_to_elm(out_fft, i, j, ELM, DFV)
    enddo
  enddo
  ELM = 0.5d0 * (1.d0 + zeta_t) * ELM
  ! -vs_pressure mass: the pressure term on the vorticity (mod_pc_pressure_mass)
  if (pm_on) call pm_element(element, nodes, PM_RHO_ABS, ELM)

end subroutine pc_elt_matrix_mass_rho

!> The resistive line bending of vs_lumped (mod_petsc_pc_vs, -vs_bending
!! resistive), one variable each, with eta_T(T0) the coefficient of amat_13
!! (model_eta_T) on the toroidal planes, T0 = |T| with all harmonics (through
!! the FFT scatter, as M_rho):
!!   ELM_m = M_eta(v, w) = theta dt int eta_T v w / R dR dZ          the eta part of -B_13
!!   ELM_k = K_eta(v, w) = theta dt int eta_T grad v . grad w / R    its self-adjoint form
!!   ELM_h = K_1(v, w)   = theta dt eta_num int grad v . grad w      the hyper-resistive part
!!                                                                    of -B_13 (optional, the
!!                                                                    preconditioner's self-check)
!! The Gauss-point quantities are formed as in mod_elt_matrix_fft, so that
!! M_eta + K_1 is -B_13 to rounding.
!!   ELM_p = K_par(v, w) = int beta(v) beta(w) R / xjac ds dt        (optional) the line bending
!!           as one form, the direct discretisation of B_12' B_33^-1 B_12: beta(u) the
!!           integrand of B_12 without its test function,
!!           beta(u) = theta dt (-(psi0_s u_t - psi0_t u_s) + F0 / R xjac d_phi u),
!!           and xjac / R the weight of B_33. psi0 with all harmonics on the planes.
subroutine pc_elt_matrix_eta(element, nodes, ELM_m, ELM_k, ELM_h, ELM_p)

  use mod_parameters
  use data_structure, only: type_element, type_node
  use gauss
  use basis_at_gaussian
  use phys_module
  use mod_model_resistivity, only: model_eta_T

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(DFV, DFV), intent(out) :: ELM_m, ELM_k
  real*8, dimension(DFV, DFV), intent(out), optional :: ELM_h
  !> the direct forms: (:,:,1) K_par; (:,:,2) N_res, model600 only, zero here
  real*8, dimension(DFV, DFV, 2), intent(out), optional :: ELM_p

  real*8, dimension(n_plane, NFV, NFV) :: Em_p, Ek_p, Eh_p
  real*8, allocatable :: Ep_p(:,:,:,:)                      !< K_par's channels: none, d_phi on w, on v, on both
  real*8, dimension(n_gauss, n_gauss) :: x_g, x_s, x_t, y_s, y_t
  real*8, dimension(n_plane, n_gauss, n_gauss) :: T_g       !< T on the planes
  real*8, dimension(n_plane, n_gauss, n_gauss) :: ps_s, ps_t  !< psi0's s, t derivatives on the planes
  real*8 :: f_v(NFV), f_x(NFV), f_y(NFV)                    !< basis values and gradients at the Gauss point
  real*8 :: f_s(NFV), f_t(NFV), bp(NFV)                     !< basis s, t derivatives; beta's poloidal part
  integer :: i, j, ms, mt, mp, in, q
  real*8  :: wst, xjac, BigR, theta, T0, eta_T, deta_dT, d2eta_d2T, sz, wm, wk, wh, gg, cphi, wpar
  logical :: do_h, do_p
  real*8     :: in_fft(1:n_plane)
  complex*16 :: out_fft(1:n_plane)

  do_h = present(ELM_h)
  do_p = present(ELM_p)
  ps_s = 0.d0; ps_t = 0.d0
  if (do_p) then
    ELM_p = 0.d0
    allocate(Ep_p(n_plane, NFV, NFV, 4))
    Ep_p = 0.d0
  endif
  ELM_m = 0.d0; ELM_k = 0.d0
  Em_p = 0.d0; Ek_p = 0.d0
  if (do_h) then
    ELM_h = 0.d0; Eh_p = 0.d0
  endif
  theta = time_evol_theta

  x_g = 0.d0; x_s = 0.d0; x_t = 0.d0; y_s = 0.d0; y_t = 0.d0; T_g = 0.d0
  do i = 1, n_vertex_max
    do j = 1, n_degrees
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          x_g(ms,mt) = x_g(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
          x_s(ms,mt) = x_s(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
          x_t(ms,mt) = x_t(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)
          y_s(ms,mt) = y_s(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_s(i,j,ms,mt)
          y_t(ms,mt) = y_t(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_t(i,j,ms,mt)
          do mp = 1, n_plane
            do in = 1, n_tor
              T_g(mp,ms,mt) = T_g(mp,ms,mt) + nodes(i)%values(in,j,var_T) * element%size(i,j) * H(i,j,ms,mt) &
                              * HZ(in,mp)
              if (do_p) then
                ps_s(mp,ms,mt) = ps_s(mp,ms,mt) + nodes(i)%values(in,j,var_psi) * element%size(i,j) &
                                 * H_s(i,j,ms,mt) * HZ(in,mp)
                ps_t(mp,ms,mt) = ps_t(mp,ms,mt) + nodes(i)%values(in,j,var_psi) * element%size(i,j) &
                                 * H_t(i,j,ms,mt) * HZ(in,mp)
              endif
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo

  do ms = 1, n_gauss
    do mt = 1, n_gauss
      wst  = wgauss(ms)*wgauss(mt)
      xjac = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
      BigR = x_g(ms,mt)
      ! the basis functions as the model forms v, v_x, v_y
      do q = 1, NFV
        i = (q - 1) / n_degrees + 1; j = mod(q - 1, n_degrees) + 1
        sz = element%size(i,j)
        f_v(q) = H(i,j,ms,mt) * sz
        f_x(q) = (  y_t(ms,mt) * h_s(i,j,ms,mt) - y_s(ms,mt) * h_t(i,j,ms,mt) ) * sz / xjac
        f_y(q) = (- x_t(ms,mt) * h_s(i,j,ms,mt) + x_s(ms,mt) * h_t(i,j,ms,mt) ) * sz / xjac
        f_s(q) = h_s(i,j,ms,mt) * sz
        f_t(q) = h_t(i,j,ms,mt) * sz
      enddo
      do mp = 1, n_plane
        if (do_p) then
          ! beta(u) = theta dt (bp(u) + cphi d_phi u), as amat_12 and amat_12_n; the weight R / xjac
          cphi = F0 / BigR * xjac
          wpar = wst * (theta * tstep)**2 * BigR / xjac
          do q = 1, NFV
            bp(q) = - (ps_s(mp,ms,mt) * f_t(q) - ps_t(mp,ms,mt) * f_s(q))
          enddo
          do i = 1, NFV
            do j = 1, NFV
              Ep_p(mp,i,j,1) = Ep_p(mp,i,j,1) + wpar * bp(i) * bp(j)
              Ep_p(mp,i,j,2) = Ep_p(mp,i,j,2) + wpar * bp(i) * cphi * f_v(j)
              Ep_p(mp,i,j,3) = Ep_p(mp,i,j,3) + wpar * cphi * f_v(i) * bp(j)
              Ep_p(mp,i,j,4) = Ep_p(mp,i,j,4) + wpar * cphi**2 * f_v(i) * f_v(j)
            enddo
          enddo
        endif
        T0 = abs(T_g(mp,ms,mt))
        call model_eta_T(T0, eta_T, deta_dT, d2eta_d2T)
        do i = 1, NFV
          do j = 1, NFV
            gg = f_x(i) * f_x(j) + f_y(i) * f_y(j)
            ! amat_13 = - eta_num (v_x zj_x + v_y zj_y) xjac theta dt - eta_T v zj / R xjac theta dt
            wm = eta_T * f_v(i) * f_v(j) / BigR * xjac * theta * tstep
            wk = eta_T * gg / BigR * xjac * theta * tstep
            Em_p(mp,i,j) = Em_p(mp,i,j) + wst * wm
            Ek_p(mp,i,j) = Ek_p(mp,i,j) + wst * wk
            if (do_h) then
              wh = eta_num * gg * xjac * theta * tstep
              Eh_p(mp,i,j) = Eh_p(mp,i,j) + wst * wh
            endif
          enddo
        enddo
      enddo
    enddo
  enddo

  do i = 1, NFV
    do j = 1, NFV
      in_fft = Em_p(1:n_plane,i,j)
      call fft_plane(in_fft, out_fft)
      call scatter_fft_to_elm(out_fft, i, j, ELM_m, DFV)
      in_fft = Ek_p(1:n_plane,i,j)
      call fft_plane(in_fft, out_fft)
      call scatter_fft_to_elm(out_fft, i, j, ELM_k, DFV)
      if (do_h) then
        in_fft = Eh_p(1:n_plane,i,j)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm(out_fft, i, j, ELM_h, DFV)
      endif
      if (do_p) then
        in_fft = Ep_p(1:n_plane,i,j,1)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm(out_fft, i, j, ELM_p(:,:,1), DFV)
        in_fft = Ep_p(1:n_plane,i,j,2)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_n(out_fft, i, j, ELM_p(:,:,1), DFV)
        in_fft = Ep_p(1:n_plane,i,j,3)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_k(out_fft, i, j, ELM_p(:,:,1), DFV)
        in_fft = Ep_p(1:n_plane,i,j,4)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_kn(out_fft, i, j, ELM_p(:,:,1), DFV)
      endif
    enddo
  enddo
  ! the scatter accumulates each (row, col) pair twice (as mod_elt_matrix_fft)
  ELM_m = 0.5d0 * ELM_m
  ELM_k = 0.5d0 * ELM_k
  if (do_h) ELM_h = 0.5d0 * ELM_h
  if (do_p) then
    ELM_p = 0.5d0 * ELM_p
    deallocate(Ep_p)
  endif

contains

  subroutine fft_plane(a, b)
    real*8, intent(inout)   :: a(1:n_plane)
    complex*16, intent(out) :: b(1:n_plane)
#ifdef USE_FFTW
    call dfftw_execute_dft_r2c(fftw_plan, a, b)
#else
    call pc_my_fft(a, b, n_plane)
#endif
  end subroutine fft_plane

end subroutine pc_elt_matrix_eta

!> The moment form of the ideal line bending of vs_lumped (mod_petsc_pc_vs,
!! -vs_bending moments), one variable each, with beta(u) = theta dt
!! (-(psi0_s u_t - psi0_t u_s) + F0 / R xjac d_phi u) the integrand of K_par
!! (pc_elt_matrix_eta; psi0 with all harmonics on the planes), t the local
!! coordinate along the flux surface and xi = 2 t - 1:
!!   inner = .f.: ELM(:,:,1) = K_mom(v, w) = sum_k g_k (m_0(v) m_0(w) + weight m_1(v) m_1(w)) / h_k
!!     over the Gauss points s_k across the element (weights g_k), with the
!!     moments along t by the Gauss rule along t
!!       m_0(u) = int beta(u)(s_k, t) dt,  m_1(u) = int beta(u)(s_k, t) xi^3 dt,
!!       h_k    = int (xjac / R)(s_k, t) dt;
!!     with the full rule along t in the place of the two moments it is K_par
!!     (weight 7: the L2 projection on 1 and xi^3 where xjac / R is constant
!!     along t). ELM(:,:,2:3) = 0.
!!   inner = .t. (an element of the axis block): ELM(:,:,1) = 0 and
!!     ELM(:,:,2) = G(v, w) = int v beta(w) ds dt          (B_12's integrand)
!!     ELM(:,:,3) = M(v, w) = int v w xjac / R ds dt       (B_33's weight)
!!     so that G' M^-1 G over the inner elements has K_par's normalisation.
!! The toroidal channels through the FFT scatter, as K_par's.
!! With damp (-vs_moment_damp, mod_pc_moment_damp's MD_*; absent: MD_NONE,
!! the form above):
!!   inner and damp /= MD_NONE: also ELM_r(:,:,1) = K(v, w) = int grad v . grad w
!!     xjac / R ds dt (B_31's weight) and ELM_r(:,:,2) = E(v, w) = -B_13 = theta dt
!!     int (eta_T v w / R + eta_num grad v . grad w) xjac ds dt (pc_elt_matrix_eta's
!!     M_eta + K_1), for the resistive axis block G' (M + K M^-1 E / opz)^-1 G
!!   not inner and damp == MD_LIN: ELM(:,:,1) = the damped moments F' W F of
!!     mod_pc_moment_damp (W per toroidal plane from eta_T and eta_num there) in
!!     the place of K_mom
subroutine pc_elt_matrix_moments(element, nodes, inner, weight, ELM, damp, ELM_r)

  use mod_parameters
  use data_structure, only: type_element, type_node
  use gauss
  use basis_at_gaussian
  use phys_module
  use mod_pc_moment_damp, only: MD_NONE, MD_LIN, MD_NY, md_elem_t, md_setup, md_weight

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  logical,            intent(in) :: inner
  real*8,             intent(in) :: weight
  real*8, dimension(DFV, DFV, 3), intent(out) :: ELM
  integer,            intent(in), optional :: damp
  real*8, dimension(DFV, DFV, 2), intent(out), optional :: ELM_r

  !> the channels on the planes: moments: none, d_phi on w, on v, on both;
  !! inner: G without and with d_phi on w, M (and with damp K, E)
  real*8, allocatable :: Ep(:,:,:,:)
  real*8, dimension(n_gauss, n_gauss) :: x_g, x_s, x_t, y_s, y_t, xj, cph
  real*8, dimension(n_plane, n_gauss, n_gauss) :: ps_s, ps_t   !< psi0's s, t derivatives on the planes
  real*8, dimension(NFV, n_gauss, n_gauss) :: f_v, f_s, f_t    !< basis values and s, t derivatives
  real*8 :: bp(NFV)                                            !< beta's poloidal part without theta dt
  real*8 :: am(NFV, 2), cm(NFV, 2)                             !< the moments of beta's two parts
  real*8 :: tf(n_gauss, 2)                                     !< the test functions 1 and xi^3 along t
  integer :: i, j, ms, mt, mp, in, q, nch
  real*8  :: wst, thdt, sz, hk, wfac, xi
  real*8     :: in_fft(1:n_plane)
  complex*16 :: out_fft(1:n_plane)
  !> damp: theta dt eta_T and theta dt eta_num on the planes; the moments F of
  !! beta's two parts against Y (rows) and W F; the element's pieces of S
  integer :: dmp, info
  real*8, allocatable :: ceta(:,:,:), cnum(:,:,:)
  real*8 :: fa(MD_NY, NFV), fc(MD_NY, NFV), wa(MD_NY, NFV), wc(MD_NY, NFV), wd(MD_NY, MD_NY)
  real*8 :: f_x(NFV), f_y(NFV), opz, wk, we
  type(md_elem_t) :: md

  ELM  = 0.d0
  dmp  = MD_NONE
  if (present(damp)) dmp = damp
  if (present(ELM_r)) ELM_r = 0.d0
  thdt = time_evol_theta * tstep
  nch  = merge(3, 4, inner)
  if (inner .and. dmp /= MD_NONE) nch = 5
  allocate(Ep(n_plane, NFV, NFV, nch))
  Ep = 0.d0
  if (dmp /= MD_NONE .and. (inner .or. dmp == MD_LIN)) then
    allocate(ceta(n_plane, n_gauss, n_gauss), cnum(n_plane, n_gauss, n_gauss))
    call md_coefs(element, nodes, ceta, cnum)
  endif

  x_g = 0.d0; x_s = 0.d0; x_t = 0.d0; y_s = 0.d0; y_t = 0.d0; ps_s = 0.d0; ps_t = 0.d0
  do i = 1, n_vertex_max
    do j = 1, n_degrees
      sz = element%size(i,j)
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          x_g(ms,mt) = x_g(ms,mt) + nodes(i)%x(1,j,1) * sz * H(i,j,ms,mt)
          x_s(ms,mt) = x_s(ms,mt) + nodes(i)%x(1,j,1) * sz * H_s(i,j,ms,mt)
          x_t(ms,mt) = x_t(ms,mt) + nodes(i)%x(1,j,1) * sz * H_t(i,j,ms,mt)
          y_s(ms,mt) = y_s(ms,mt) + nodes(i)%x(1,j,2) * sz * H_s(i,j,ms,mt)
          y_t(ms,mt) = y_t(ms,mt) + nodes(i)%x(1,j,2) * sz * H_t(i,j,ms,mt)
          do mp = 1, n_plane
            do in = 1, n_tor
              ps_s(mp,ms,mt) = ps_s(mp,ms,mt) + nodes(i)%values(in,j,var_psi) * sz * H_s(i,j,ms,mt) * HZ(in,mp)
              ps_t(mp,ms,mt) = ps_t(mp,ms,mt) + nodes(i)%values(in,j,var_psi) * sz * H_t(i,j,ms,mt) * HZ(in,mp)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  do ms = 1, n_gauss
    do mt = 1, n_gauss
      xj(ms,mt)  = x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)
      cph(ms,mt) = F0 / x_g(ms,mt) * xj(ms,mt)
      do q = 1, NFV
        i = (q - 1) / n_degrees + 1; j = mod(q - 1, n_degrees) + 1
        sz = element%size(i,j)
        f_v(q,ms,mt) = H(i,j,ms,mt) * sz
        f_s(q,ms,mt) = H_s(i,j,ms,mt) * sz
        f_t(q,ms,mt) = H_t(i,j,ms,mt) * sz
      enddo
    enddo
  enddo
  do mt = 1, n_gauss
    xi = 2.d0 * xgauss(mt) - 1.d0
    tf(mt,1) = 1.d0
    tf(mt,2) = xi**3
  enddo

  if (inner) then
    ! G and M with the full rule, as B_12 and B_33 (theta dt in G, as in beta)
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        wst = wgauss(ms) * wgauss(mt)
        do mp = 1, n_plane
          do q = 1, NFV
            bp(q) = - (ps_s(mp,ms,mt) * f_t(q,ms,mt) - ps_t(mp,ms,mt) * f_s(q,ms,mt))
          enddo
          do j = 1, NFV
            do i = 1, NFV
              Ep(mp,i,j,1) = Ep(mp,i,j,1) + wst * thdt * f_v(i,ms,mt) * bp(j)
              Ep(mp,i,j,2) = Ep(mp,i,j,2) + wst * thdt * f_v(i,ms,mt) * cph(ms,mt) * f_v(j,ms,mt)
              Ep(mp,i,j,3) = Ep(mp,i,j,3) + wst * f_v(i,ms,mt) * f_v(j,ms,mt) * xj(ms,mt) / x_g(ms,mt)
            enddo
          enddo
        enddo
      enddo
    enddo
    if (dmp /= MD_NONE) then
      ! the resistive axis block: K (B_31's form) and E = -B_13 (pc_elt_matrix_eta's M_eta + K_1)
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          wst = wgauss(ms) * wgauss(mt)
          do q = 1, NFV
            f_x(q) = (  y_t(ms,mt) * f_s(q,ms,mt) - y_s(ms,mt) * f_t(q,ms,mt) ) / xj(ms,mt)
            f_y(q) = (- x_t(ms,mt) * f_s(q,ms,mt) + x_s(ms,mt) * f_t(q,ms,mt) ) / xj(ms,mt)
          enddo
          do mp = 1, n_plane
            do j = 1, NFV
              do i = 1, NFV
                wk = (f_x(i) * f_x(j) + f_y(i) * f_y(j)) * xj(ms,mt)
                we = ceta(mp,ms,mt) * f_v(i,ms,mt) * f_v(j,ms,mt) / x_g(ms,mt) * xj(ms,mt) + cnum(mp,ms,mt) * wk
                Ep(mp,i,j,4) = Ep(mp,i,j,4) + wst * wk / x_g(ms,mt)
                Ep(mp,i,j,5) = Ep(mp,i,j,5) + wst * we
              enddo
            enddo
          enddo
        enddo
      enddo
    endif
  else if (dmp == MD_LIN) then
    ! the damped moments: per plane W = T S^-1 T (mod_pc_moment_damp) and F' W F
    opz = 1.d0 + time_evol_zeta * 2.d0 * tstep / (tstep + tstep_prev)
    call md_setup(md, x_g, x_s, x_t, y_s, y_t, f_v, f_s, f_t, any(cnum /= 0.d0), info)
    if (info /= 0) then
      write(*,'(A,I0)') "[Physics PC] FATAL: -vs_moment_damp: the mass matrix of an element outside the axis "// &
        "block is not positive definite (an element at the axis: -vs_moment_axis >= 1), info ", info
      stop 1
    endif
    ! the moments of beta's toroidal part (the same on every plane)
    fc = 0.d0
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        do q = 1, NFV
          fc(2*ms-1,q) = fc(2*ms-1,q) + wgauss(ms) * thdt * wgauss(mt) * tf(mt,1) * cph(ms,mt) * f_v(q,ms,mt)
          fc(2*ms,  q) = fc(2*ms,  q) + wgauss(ms) * thdt * wgauss(mt) * tf(mt,2) * cph(ms,mt) * f_v(q,ms,mt)
        enddo
      enddo
    enddo
    do mp = 1, n_plane
      fa = 0.d0
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          do q = 1, NFV
            bp(q) = - (ps_s(mp,ms,mt) * f_t(q,ms,mt) - ps_t(mp,ms,mt) * f_s(q,ms,mt))
            fa(2*ms-1,q) = fa(2*ms-1,q) + wgauss(ms) * thdt * wgauss(mt) * tf(mt,1) * bp(q)
            fa(2*ms,  q) = fa(2*ms,  q) + wgauss(ms) * thdt * wgauss(mt) * tf(mt,2) * bp(q)
          enddo
        enddo
      enddo
      call md_weight(md, ceta(mp,:,:), cnum(mp,:,:), opz, weight, wd, info)
      if (info /= 0) then
        write(*,'(A,I0)') "[Physics PC] FATAL: -vs_moment_damp: an element's S is singular, dgesv info ", info
        stop 1
      endif
      wa = matmul(wd, fa)
      wc = matmul(wd, fc)
      Ep(mp,:,:,1) = matmul(transpose(fa), wa)
      Ep(mp,:,:,2) = matmul(transpose(fa), wc)
      Ep(mp,:,:,3) = matmul(transpose(fc), wa)
      Ep(mp,:,:,4) = matmul(transpose(fc), wc)
    enddo
  else
    ! at each Gauss point across: the two moments along t of beta's parts
    do ms = 1, n_gauss
      hk = 0.d0
      do mt = 1, n_gauss
        hk = hk + wgauss(mt) * xj(ms,mt) / x_g(ms,mt)
      enddo
      wfac = wgauss(ms) * thdt**2 / hk
      cm = 0.d0
      do mt = 1, n_gauss
        do q = 1, NFV
          cm(q,1) = cm(q,1) + wgauss(mt) * tf(mt,1) * cph(ms,mt) * f_v(q,ms,mt)
          cm(q,2) = cm(q,2) + wgauss(mt) * tf(mt,2) * cph(ms,mt) * f_v(q,ms,mt)
        enddo
      enddo
      do mp = 1, n_plane
        am = 0.d0
        do mt = 1, n_gauss
          do q = 1, NFV
            bp(q) = - (ps_s(mp,ms,mt) * f_t(q,ms,mt) - ps_t(mp,ms,mt) * f_s(q,ms,mt))
            am(q,1) = am(q,1) + wgauss(mt) * tf(mt,1) * bp(q)
            am(q,2) = am(q,2) + wgauss(mt) * tf(mt,2) * bp(q)
          enddo
        enddo
        do j = 1, NFV
          do i = 1, NFV
            Ep(mp,i,j,1) = Ep(mp,i,j,1) + wfac * (am(i,1) * am(j,1) + weight * am(i,2) * am(j,2))
            Ep(mp,i,j,2) = Ep(mp,i,j,2) + wfac * (am(i,1) * cm(j,1) + weight * am(i,2) * cm(j,2))
            Ep(mp,i,j,3) = Ep(mp,i,j,3) + wfac * (cm(i,1) * am(j,1) + weight * cm(i,2) * am(j,2))
            Ep(mp,i,j,4) = Ep(mp,i,j,4) + wfac * (cm(i,1) * cm(j,1) + weight * cm(i,2) * cm(j,2))
          enddo
        enddo
      enddo
    enddo
  endif

  do i = 1, NFV
    do j = 1, NFV
      if (inner) then
        in_fft = Ep(1:n_plane,i,j,1)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm(out_fft, i, j, ELM(:,:,2), DFV)
        in_fft = Ep(1:n_plane,i,j,2)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_n(out_fft, i, j, ELM(:,:,2), DFV)
        in_fft = Ep(1:n_plane,i,j,3)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm(out_fft, i, j, ELM(:,:,3), DFV)
        if (nch == 5 .and. present(ELM_r)) then
          in_fft = Ep(1:n_plane,i,j,4)
          call fft_plane(in_fft, out_fft)
          call scatter_fft_to_elm(out_fft, i, j, ELM_r(:,:,1), DFV)
          in_fft = Ep(1:n_plane,i,j,5)
          call fft_plane(in_fft, out_fft)
          call scatter_fft_to_elm(out_fft, i, j, ELM_r(:,:,2), DFV)
        endif
      else
        in_fft = Ep(1:n_plane,i,j,1)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm(out_fft, i, j, ELM(:,:,1), DFV)
        in_fft = Ep(1:n_plane,i,j,2)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_n(out_fft, i, j, ELM(:,:,1), DFV)
        in_fft = Ep(1:n_plane,i,j,3)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_k(out_fft, i, j, ELM(:,:,1), DFV)
        in_fft = Ep(1:n_plane,i,j,4)
        call fft_plane(in_fft, out_fft)
        call scatter_fft_to_elm_kn(out_fft, i, j, ELM(:,:,1), DFV)
      endif
    enddo
  enddo
  ! the scatter accumulates each (row, col) pair twice (as mod_elt_matrix_fft)
  ELM = 0.5d0 * ELM
  if (nch == 5 .and. present(ELM_r)) ELM_r = 0.5d0 * ELM_r
  deallocate(Ep)
  if (allocated(ceta)) deallocate(ceta, cnum)

contains

  subroutine fft_plane(a, b)
    real*8, intent(inout)   :: a(1:n_plane)
    complex*16, intent(out) :: b(1:n_plane)
#ifdef USE_FFTW
    call dfftw_execute_dft_r2c(fftw_plan, a, b)
#else
    call pc_my_fft(a, b, n_plane)
#endif
  end subroutine fft_plane

end subroutine pc_elt_matrix_moments

!> The coefficients of -B_13 for the resistive damping of the moment form
!! (pc_elt_matrix_moments with damp), at the Gauss points on the toroidal
!! planes: ceta = theta dt eta_T(T0) (model_eta_T, T0 = |T| with all
!! harmonics, as pc_elt_matrix_eta) and cnum = theta dt eta_num.
subroutine md_coefs(element, nodes, ceta, cnum)

  use mod_parameters
  use data_structure, only: type_element, type_node
  use gauss
  use basis_at_gaussian
  use phys_module
  use mod_model_resistivity, only: model_eta_T

  implicit none

  type(type_element), intent(in) :: element
  type(type_node),    intent(in) :: nodes(n_vertex_max)
  real*8, dimension(n_plane, n_gauss, n_gauss), intent(out) :: ceta, cnum

  real*8, dimension(n_plane, n_gauss, n_gauss) :: T_g
  integer :: i, j, ms, mt, mp, in
  real*8  :: thdt, eta_T, deta_dT, d2eta_d2T

  thdt = time_evol_theta * tstep
  T_g = 0.d0
  do i = 1, n_vertex_max
    do j = 1, n_degrees
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          do mp = 1, n_plane
            do in = 1, n_tor
              T_g(mp,ms,mt) = T_g(mp,ms,mt) + nodes(i)%values(in,j,var_T) * element%size(i,j) * H(i,j,ms,mt) &
                              * HZ(in,mp)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  do ms = 1, n_gauss
    do mt = 1, n_gauss
      do mp = 1, n_plane
        call model_eta_T(abs(T_g(mp,ms,mt)), eta_T, deta_dT, d2eta_d2T)
        ceta(mp,ms,mt) = thdt * eta_T
        cnum(mp,ms,mt) = thdt * eta_num
      enddo
    enddo
  enddo

end subroutine md_coefs

end module mod_pc_elt_matrix_force_fft
