module mod_boundary_matrix_open
  implicit none
contains

subroutine boundary_matrix_open(vertex, direction, element, nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis, &
                                psi_bnd, R_xpoint, Z_xpoint, ELM, RHS, i_tor_min, i_tor_max)
!---------------------------------------------------------------------
! calculates the matrix contribution of the boundaries of one element
! implements the natural boundary conditions
!---------------------------------------------------------------------
use constants
use mod_parameters
use data_structure
use gauss
use basis_at_gaussian
use phys_module
use corr_neg
use mod_interp
use diffusivities, only: get_dperp, get_zkperp

implicit none

type (type_element)   :: element
type (type_node)      :: nodes(n_vertex_max)        ! the two nodes containing the boundary nodes
integer, intent(in)   :: i_tor_min   
integer, intent(in)   :: i_tor_max   

real*8     :: x_g(n_gauss), x_s(n_gauss), x_t(n_gauss), x_ss(n_gauss)
real*8     :: y_g(n_gauss), y_s(n_gauss), y_t(n_gauss), y_ss(n_gauss)

real*8     :: eq_g(n_plane,n_var,n_gauss), eq_s(n_plane,n_var,n_gauss), eq_p(n_plane,n_var,n_gauss)
real*8     :: eq_t(n_plane,n_var,n_gauss), eq_ss(n_plane,n_var,n_gauss)
real*8     :: delta_g(n_plane,n_var,n_gauss), delta_s(n_plane,n_var,n_gauss)

real*8     :: ELM(n_vertex_max*n_var*n_degrees*n_tor,n_vertex_max*n_var*n_degrees*n_tor)
real*8     :: RHS(n_vertex_max*n_var*n_degrees*n_tor)
real*8     :: rhs_ij(n_var), amat(n_var,n_var)

integer    :: vertex(2), direction(2), direction_perp(2), bnd_type1, bnd_type2
integer    :: i, j, j2, j3, ms, mt, mp, k, l, l2, l3, index_ij, index_kl, index, xcase2, is
integer    :: in, im, ij1, ij2, ij3, ij4, ij5, ij6, ij7, ij8, kl1, kl2, kl3, kl4, kl5, kl6, kl7, kl8, i_var, k_var
real*8     :: ws, xjac,  dl, BigR, phi, eps_cyl, Btot
real*8     :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2)
real*8     :: rhs_ij_5, rhs_ij_6, rhs_ij_7, rhs_ij_8
real*8     :: theta, zeta, Zbig, BB2, bdotn, gradvpar0dotn, gradvpardotn, factor, psi_ss, vpar_ss
real*8     :: R_inside, Z_inside, R_mid, Z_mid, R_cnt, Z_cnt, normal(2), normal_direction(2)
real*8     :: normal_sign, normal_sign3

real*8     :: v, v_x, v_y, v_s, v_p, v_ss, v_xx, v_yy, v_xs, v_ys
real*8     :: ps0, ps0_s, ps0_t, ps0_x, ps0_y, Vpar0, r0_corr, T0_corr, Ti0_corr, Te0_corr, cs0  
real*8     :: vpar0_s, vpar0_t, vpar0_x, vpar0_y 
real*8     :: vpar_s, vpar_t, vpar_x, vpar_y 
real*8     :: psi, psi_s, psi_t, vpar, T, Ti, Te, cs_T, cs_Ti, cs_Te
real*8     :: T0,   T0_s,  T0_t, T0_p
real*8     :: Ti0, Ti0_s, Ti0_t, Ti0_x, Ti0_y, Ti0_p
real*8     :: Te0, Te0_s, Te0_t, Te0_x, Te0_y, Te0_p
real*8     :: r0, r0_s, r0_t, r0_p, r0_x, r0_y, rho, rho_s, rho_t, rho_x, rho_y
real*8     :: c_1, c_2, c_3, c_angle, neutral_source
real*8     :: element_size_ij, element_size_kl, element_size_perp
real*8     :: grad_t(2), B0_R, B0_Z, factor_cs_bnd_integral
logical    :: xpoint2
integer    :: n_tor_local 
logical    :: apply_natural_bc(0:n_var)

type (type_node)         :: tmp_node

theta = time_evol_theta
!zeta  = time_evol_zeta
! change zeta for variable dt
zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)

Zbig = 1.d12

rhs_ij = 0.d0
amat   = 0.d0

c_angle = min_sheath_angle     * PI / 180.d0 ! --- angle factor for minimum heat and particle fluxes (in radians here)

!--------------------- reorder the nodes to have the same direction as full element (maybe not necesary)
if ((vertex(1) .eq. 3) .and. (vertex(2) .eq. 4)) then
  tmp_node  = nodes(1)
  nodes(1)  = nodes(2)
  nodes(2)  = tmp_node
  vertex(1) = 4
  vertex(2) = 3
endif
if ((vertex(1) .eq. 4) .and. (vertex(2) .eq. 1)) then
  tmp_node  = nodes(1)
  nodes(1)  = nodes(2)
  nodes(2)  = tmp_node
  vertex(1) = 1
  vertex(2) = 4
endif
if ((vertex(1) .eq. 3) .and. (vertex(2) .eq. 2)) then
  tmp_node  = nodes(1)
  nodes(1)  = nodes(2)
  nodes(2)  = tmp_node
  vertex(1) = 2
  vertex(2) = 3
endif
if ((vertex(1) .eq. 2) .and. (vertex(2) .eq. 1)) then
  tmp_node  = nodes(1)
  nodes(1)  = nodes(2)
  nodes(2)  = tmp_node
  vertex(1) = 1
  vertex(2) = 2
endif


!---------------------------------------------------- value of (x,y) and derivatives on Gaussian points
x_g  = 0.d0; x_s  = 0.d0; x_t  = 0.d0; x_ss  = 0.d0; 
y_g  = 0.d0; y_s  = 0.d0; y_t  = 0.d0; y_ss  = 0.d0; 
eq_g = 0.d0; eq_s = 0.d0; eq_t = 0.d0; eq_ss = 0.d0; eq_p = 0.d0;

delta_g = 0.d0; delta_s = 0.d0;

direction_perp(1) = 6 / direction(2)     ! =3 if direction(2)=2, =2 if direction(2)=3
direction_perp(2) = 4

R_mid = sum(nodes(1:2)%x(1,1,1)) / 2.d0     ! mid point on boundary (approx.)
Z_mid = sum(nodes(1:2)%x(1,1,2)) / 2.d0
R_cnt = sum(nodes(1:4)%x(1,1,1)) / 4.d0     ! center point within element (approx.)
Z_cnt = sum(nodes(1:4)%x(1,1,2)) / 4.d0

normal_direction = (/R_mid - R_cnt, Z_mid - Z_cnt /) / norm2((/R_mid - R_cnt, Z_mid - Z_cnt /))

apply_natural_bc(:) = .false.

bnd_type1 = nodes(1)%boundary 
bnd_type2 = nodes(2)%boundary 

! --- If one of the nodes has a boundary type where natural BCs are applied, apply boundary integral for the full bnd element
do i_var=1, n_var
  if ( (i_var==var_rho ) .and. (bcs(bnd_type1)%natural%rho  .or. bcs(bnd_type2)%natural%rho ))  apply_natural_bc(i_var)=.true.
  if ( (i_var==var_T   ) .and. (bcs(bnd_type1)%natural%T    .or. bcs(bnd_type2)%natural%T   ))  apply_natural_bc(i_var)=.true.
  if ( (i_var==var_Ti  ) .and. (bcs(bnd_type1)%natural%Ti   .or. bcs(bnd_type2)%natural%Ti  ))  apply_natural_bc(i_var)=.true.
  if ( (i_var==var_Te  ) .and. (bcs(bnd_type1)%natural%Te   .or. bcs(bnd_type2)%natural%Te  ))  apply_natural_bc(i_var)=.true.
  if ( (i_var==var_rhon) .and. (bcs(bnd_type1)%natural%rhon .or. bcs(bnd_type2)%natural%rhon))  apply_natural_bc(i_var)=.true.
  if ( (i_var==var_vpar) .and. (bcs(bnd_type1)%natural%vpar .or. bcs(bnd_type2)%natural%vpar))  apply_natural_bc(i_var)=.true.
enddo

do i=1,2    ! sum over 2 verices
  
  do j=1,2  ! sum over two basis functions

    j2 = direction(j)
    element_size_ij = element%size(vertex(i),j2)

    j3 = direction_perp(j)
    element_size_perp = - element%size(vertex(i),direction_perp(1)) * 3.d0

    if ((vertex(1)*vertex(2) .eq. 2)) then
      element_size_perp = + element%size(vertex(i),direction_perp(1)) * 3.d0
    endif

    do ms=1, n_gauss

      x_g(ms)  = x_g(ms)  + nodes(i)%x(1,j2,1) * element_size_ij * H1(i,j,ms)
      x_s(ms)  = x_s(ms)  + nodes(i)%x(1,j2,1) * element_size_ij * H1_s(i,j,ms)
      x_t(ms)  = x_t(ms)  + nodes(i)%x(1,j3,1) * element_size_ij * H1(i,j,ms)   * element_size_perp

      y_g(ms)  = y_g(ms)  + nodes(i)%x(1,j2,2) * element_size_ij * H1(i,j,ms)
      y_s(ms)  = y_s(ms)  + nodes(i)%x(1,j2,2) * element_size_ij * H1_s(i,j,ms)
      y_t(ms)  = y_t(ms)  + nodes(i)%x(1,j3,2) * element_size_ij * H1(i,j,ms)   * element_size_perp

      do mp=1,n_plane

        do k=1,n_var

          do in=1,n_tor

            eq_g(mp,k,ms)  = eq_g(mp,k,ms)  + nodes(i)%values(in,j2,k) * element_size_ij * H1(i,j,ms)   * HZ(in,mp)
            eq_s(mp,k,ms)  = eq_s(mp,k,ms)  + nodes(i)%values(in,j2,k) * element_size_ij * H1_s(i,j,ms) * HZ(in,mp)
            eq_t(mp,k,ms)  = eq_t(mp,k,ms)  + nodes(i)%values(in,j3,k) * element_size_ij * H1(i,j,ms)   * HZ(in,mp) * element_size_perp
            eq_p(mp,k,ms)  = eq_p(mp,k,ms)  + nodes(i)%values(in,j2,k) * element_size_ij * H1(i,j,ms)   * HZ_p(in,mp)
            eq_ss(mp,k,ms) = eq_ss(mp,k,ms) + nodes(i)%values(in,j2,k) * element_size_ij * H1_ss(i,j,ms)* HZ(in,mp)

            delta_g(mp,k,ms) = delta_g(mp,k,ms) + nodes(i)%deltas(in,j2,k) * element_size_ij * H1(i,j,ms)   * HZ(in,mp)
            delta_s(mp,k,ms) = delta_s(mp,k,ms) + nodes(i)%deltas(in,j2,k) * element_size_ij * H1_s(i,j,ms) * HZ(in,mp)

          enddo
        enddo
      enddo

    enddo
  enddo
enddo

! changes deltas for variable time steps
delta_g = delta_g * tstep / tstep_prev
delta_s = delta_s * tstep / tstep_prev

n_tor_local = i_tor_max - i_tor_min +1
!--------------------------------------------------- sum over the Gaussian integration points
do ms=1, n_gauss

  ws = wgauss(ms)

  dl   = sqrt(x_s(ms)**2 + y_s(ms)**2) 
  xjac = x_s(ms)*y_t(ms) - x_t(ms)*y_s(ms)
  BigR = x_g(ms)

  grad_t = (/ - y_s(ms),   x_s(ms) /) / xjac

!  normal_direction = (/R_mid - R_cnt, Z_mid - Z_cnt /) / norm2((/R_mid - R_cnt, Z_mid - Z_cnt /))
  normal_direction = (/x_g(ms) - R_cnt, y_g(ms) - Z_cnt /) / norm2((/x_g(ms) - R_cnt, y_g(ms) - Z_cnt /))

  normal = dot_product(grad_t,normal_direction) * grad_t      ! outward pointing normal
  normal = normal / norm2(normal)

  neutral_source = 0.d0

  ! --- Neutral sources at the boundary
  do is = 1, 10
    if     ( ((x_g(ms) - neutral_line_R_start(is))*(x_g(ms) - neutral_line_R_end(is)) .lt. 0.d0) &
       .and. ((y_g(ms) - neutral_line_Z_start(is))*(y_g(ms) - neutral_line_Z_end(is)) .lt. 0.d0) ) then
       neutral_source = neutral_source + neutral_line_source(is)
    endif
  enddo

  do mp = 1, n_plane

    ps0   = eq_g(mp,var_psi,ms)
    ps0_s = eq_s(mp,var_psi,ms) 
    ps0_t = eq_t(mp,var_psi,ms)   
    ps0_x = (   y_t(ms) * ps0_s - y_s(ms) * ps0_t ) / xjac
    ps0_y = ( - x_t(ms) * ps0_s + x_s(ms) * ps0_t ) / xjac

    B0_R =   ps0_y / x_g(ms)
    B0_Z = - ps0_x / x_g(ms)

    r0    = eq_g(mp,var_rho,ms)
    r0_s  = eq_s(mp,var_rho,ms)
    r0_t  = eq_t(mp,var_rho,ms)
    r0_p  = eq_p(mp,var_rho,ms)
    r0_x = (   y_t(ms) * r0_s - y_s(ms) * r0_t ) / xjac
    r0_y = ( - x_t(ms) * r0_s + x_s(ms) * r0_t ) / xjac

    if (with_TiTe) then
      Ti0    = eq_g(mp,var_Ti,ms)
      Ti0_s  = eq_s(mp,var_Ti,ms)
      Ti0_t  = eq_t(mp,var_Ti,ms)
      Ti0_p  = eq_p(mp,var_Ti,ms)
     
      Te0    = eq_g(mp,var_Te,ms)
      Te0_s  = eq_s(mp,var_Te,ms)
      Te0_t  = eq_t(mp,var_Te,ms)
      Te0_p  = eq_p(mp,var_Te,ms)

      T0     = Te0   + Ti0
      T0_s   = Te0_s + Ti0_s
      T0_t   = Te0_t + Ti0_t
      T0_p   = Te0_p + Ti0_p
    else
      T0     = eq_g(mp,var_T,ms)
      T0_s   = eq_s(mp,var_T,ms)
      T0_t   = eq_t(mp,var_T,ms)
      T0_p   = eq_p(mp,var_T,ms)

      Ti0    = T0    * 0.5d0  
      Ti0_s  = T0_s  * 0.5d0 
      Ti0_t  = T0_t  * 0.5d0 
      Ti0_p  = T0_p  * 0.5d0 

      Te0    = Ti0
      Te0_s  = Ti0_s
      Te0_t  = Ti0_t
      Te0_p  = Ti0_p
    endif


    Ti0_x = (   y_t(ms) * Ti0_s - y_s(ms) * Ti0_t ) / xjac
    Ti0_y = ( - x_t(ms) * Ti0_s + x_s(ms) * Ti0_t ) / xjac
    
    Te0_x = (   y_t(ms) * Te0_s - y_s(ms) * Te0_t ) / xjac
    Te0_y = ( - x_t(ms) * Te0_s + x_s(ms) * Te0_t ) / xjac

    if (with_vpar) then
      Vpar0   = eq_g(mp,var_vpar,ms)
      vpar0_s = eq_s(mp,var_vpar,ms) 
      vpar0_t = eq_t(mp,var_vpar,ms)   
      vpar0_x = (   y_t(ms) * vpar0_s - y_s(ms) * vpar0_t ) / xjac
      vpar0_y = ( - x_t(ms) * vpar0_s + x_s(ms) * vpar0_t ) / xjac
    else
      Vpar0   = 0.d0
      vpar0_s = 0.d0 
      vpar0_t = 0.d0 
      vpar0_x = 0.d0 
      vpar0_y = 0.d0 
    endif

    T0_corr  = corr_neg_temp1(T0)
    Ti0_corr = corr_neg_temp1(Ti0)
    Te0_corr = corr_neg_temp1(Te0)
    r0_corr  = corr_neg_dens(r0)

    if (with_TiTe) then
      cs0    = sqrt(gamma*(Ti0_corr+Te0_corr))
    else
      cs0    = sqrt(gamma*T0_corr)
    endif

    Btot = sqrt(F0**2 + ps0_x**2 + ps0_y**2) / BigR

    BB2 = Btot**2

    bdotn = (+ ps0_y * normal(1) - ps0_x * normal(2)) / x_g(ms) / Btot
    gradvpar0dotn = (+ vpar0_x * normal(1) + vpar0_y * normal(2)) 

    normal_sign  = sign(1.d0,bdotn)
    normal_sign3 = sign(1.d0,ps0_s) * normal_sign

    c_1 = vpar_smoothing_coef(1); c_2 = vpar_smoothing_coef(2); c_3 = vpar_smoothing_coef(3)
    if (vpar_smoothing) then
      factor = 0.25d0 * ( 1.d0 + tanh( (abs(bdotn) - c_1) / c_2 ) )**2 - c_3
    else
      factor = 1.d0
    endif

    factor_cs_bnd_integral = 0.d0
    if (mach_one_bnd_integral) factor_cs_bnd_integral = 1.d0

    do i=1,2                ! loop over nodes

      do j=1,2              ! loop over basis functions

        j2 = direction(j)
        element_size_ij = element%size(vertex(i),j2)

        do im=i_tor_min, i_tor_max

          v   =  H1(i,j,ms) * element_size_ij * HZ(im,mp)         ! test function

          ! --- Neutral sources
          if (with_neutrals) then
            rhs_ij(var_rhon) =  v * neutral_source * BigR * dl * tstep     
          endif

          ! --- Most B.C.s need vpar
          if (with_vpar) then

            ! --- Density reflection and minimum particle flux
            rhs_ij(var_rho)   = + v * density_reflection * r0      * vpar0 * ps0_s * normal_sign3 * tstep     &
                                - v * r0      * cs0 * BigR * dl * c_angle * tstep     ! particle flux at 1 degree angle  

            ! --- Sheath heat flux (c_angle for mininum heat fluxes at grazing angles)
            if (with_TiTe) then
              rhs_ij(var_Ti)  = - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * vpar0 * ps0_s * normal_sign3 * tstep &
                                - v * (gamma_sheath_i-1.d0) * r0 * Ti0 * cs0    * BigR * dl * c_angle * tstep & 
                                - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  

              rhs_ij(var_Te)  = - v * (gamma_sheath_e-1.d0) * r0 * Te0 * vpar0 * ps0_s * normal_sign3 * tstep &
                                - v * (gamma_sheath_e-1.d0) * r0 * Te0 * cs0  * BigR * dl * c_angle   * tstep  
            else
              rhs_ij(var_T)   = - v * (gamma_sheath  -1.d0) * r0 * T0  * vpar0 * ps0_s * normal_sign3 * tstep &
                                - v * (gamma_sheath  -1.d0) * r0 * T0  * cs0    * BigR * dl * c_angle * tstep & 
                                - v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl  * tstep  
            endif

            ! --- Mach=1 through boundary integral penalization method
            rhs_ij(var_vpar) = - v * (vpar0 * Btot * normal_sign - cs0 * factor) * dl * Zbig  * factor_cs_bnd_integral 

            ! --- Fluid neutral reflection
            if (with_neutrals) then 
              rhs_ij(var_rhon) = rhs_ij(var_rhon)                                                   &
                               + v * neutral_reflection * r0 * vpar0 * ps0_s * normal_sign3 * tstep &
                               + v * neutral_reflection * r0 * cs0 * BigR * dl * c_angle    * tstep ! particle flux at 1 degree angle  
            endif ! with_neutrals

          endif ! with_vpar
          index_ij = n_tor_local*n_var*n_degrees*(vertex(i)-1) + n_tor_local * n_var * (j2-1) + im - i_tor_min +1  ! index in the ELM matrix

          do i_var = 1, n_var
            if ( .not. apply_natural_bc(i_var) ) cycle
            RHS(index_ij+(i_var-1)*(n_tor_local)) = RHS(index_ij+(i_var-1)*(n_tor_local)) + rhs_ij(i_var) * ws
          enddo


          do k=1,2                                                          ! loop over nodes

            do l=1,2                                                        ! loop over basis functions

              l2 = direction(l)
              element_size_kl = element%size(vertex(k),l2)

              l3 = direction_perp(j)
              element_size_perp = - element%size(vertex(k),direction_perp(1)) * 3.d0

              do in = i_tor_min, i_tor_max                                              ! loop over toroidal harmonics

                psi    = H1(k,l,ms)    * element_size_kl * HZ(in,mp)
                psi_s  = H1_s(k,l,ms)  * element_size_kl * HZ(in,mp)
                psi_ss = H1_ss(k,l,ms) * element_size_kl * HZ(in,mp)
                psi_t  = H1(k,l,ms)    * element_size_kl * HZ(in,mp) * element_size_perp

                rho   = psi
                rho_s = psi_s
                rho_t = psi_t
                rho_x = (   y_t(ms) * rho_s - y_s(ms) * rho_t ) / xjac
                rho_y = ( - x_t(ms) * rho_s + x_s(ms) * rho_t ) / xjac

                T = psi; Ti = psi; Te = psi; vpar = psi; vpar_ss = psi_ss

                vpar_s = psi_s   
                vpar_t = psi_t
                vpar_x = (   y_t(ms) * vpar_s - y_s(ms) * vpar_t ) / xjac
                vpar_y = ( - x_t(ms) * vpar_s + x_s(ms) * vpar_t ) / xjac

                gradvpardotn  = (+ vpar_x * normal(1) + vpar_y * normal(2)) 

                cs_T   = gamma * T  / (2.d0 * cs0)
                cs_Ti  = gamma * Ti / (2.d0 * cs0)
                cs_Te  = gamma * Te / (2.d0 * cs0)

                ! --- Most of natural BCs need vpar
                if (with_vpar) then

                  ! --- Density reflection and minimum particle flux (c_angle)
                  amat(var_rho,var_psi)   = - v * density_reflection * r0  * vpar0 * psi_s * normal_sign3 * theta * tstep 
                  amat(var_rho,var_rho)   = - v * density_reflection * rho * vpar0 * ps0_s * normal_sign3 * theta * tstep &
                                            + v                      * rho * cs0   * BigR * dl * c_angle  * theta * tstep 
                  amat(var_rho,var_vpar)  = - v * density_reflection * r0  * vpar  * ps0_s * normal_sign3 * theta * tstep 

                  ! --- Sheath heat flux
                  if (with_TiTe) then                
                    amat(var_rho,var_Ti)  = + v * r0 * cs_Ti * BigR * dl * c_angle  * theta * tstep
                    amat(var_rho,var_Te)  = + v * r0 * cs_Te * BigR * dl * c_angle  * theta * tstep
                  else
                    amat(var_rho,var_T)   = + v * r0 * cs_T  * BigR * dl * c_angle  * theta * tstep
                  endif

                  ! --- Sheath heat flux
                  if (with_TiTe) then                
                    amat(var_Ti,var_psi)  = + v * (gamma_sheath_i-1.d0) * r0  * Ti0 * vpar0 * psi_s * normal_sign3 * theta * tstep 
                    amat(var_Ti,var_rho)  = + v * (gamma_sheath_i-1.d0) * rho * Ti0 * vpar0 * ps0_s * normal_sign3 * theta * tstep & 
                                            + v * (gamma_sheath_i-1.d0) * rho * Ti0 * cs0   * BigR  * dl * c_angle * theta * tstep 
                    amat(var_Ti,var_Ti)   = + v * (gamma_sheath_i-1.d0) * r0  * Ti  * vpar0 * ps0_s * normal_sign3 * theta * tstep & 
                                            + v * (gamma_sheath_i-1.d0) * r0  * Ti  * cs0   * BigR  * dl * c_angle * theta * tstep &
                                            + v * (gamma_sheath_i-1.d0) * r0  * Ti0 * cs_Ti * BigR  * dl * c_angle * theta * tstep

                    amat(var_Te,var_psi)  = + v * (gamma_sheath_e-1.d0) * r0  * Te0 * vpar0 * psi_s * normal_sign3 * theta * tstep 
                    amat(var_Te,var_rho)  = + v * (gamma_sheath_e-1.d0) * rho * Te0 * vpar0 * ps0_s * normal_sign3 * theta * tstep & 
                                            + v * (gamma_sheath_e-1.d0) * rho * Te0 * cs0   * BigR  * dl * c_angle * theta * tstep 
                    amat(var_Te,var_Te)   = + v * (gamma_sheath_e-1.d0) * r0  * Te  * vpar0 * ps0_s * normal_sign3 * theta * tstep &
                                            + v * (gamma_sheath_e-1.d0) * r0  * Te  * cs0   * BigR  * dl * c_angle * theta * tstep &
                                            + v * (gamma_sheath_e-1.d0) * r0  * Te0 * cs_Te * BigR  * dl * c_angle * theta * tstep

                    amat(var_Ti,var_vpar) = + v * (gamma_sheath_i-1.d0) * r0  * Ti0 * vpar  * ps0_s * normal_sign3 * theta * tstep &
                                            + v * (GAMMA - 1.d0) * vpar * visco_par_heating * gradvpar0dotn * BigR * dl    * theta * tstep &
                                            + v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpardotn * BigR * dl    * theta * tstep
                    amat(var_Te,var_vpar) = + v * (gamma_sheath_e-1.d0) * r0  * Te0 * vpar  * ps0_s * normal_sign3 * theta * tstep 
                  else
                    amat(var_T,var_psi)   = + v * (gamma_sheath  -1.d0) * r0  *  T0 * vpar0 * psi_s * normal_sign3 * theta * tstep 
                    amat(var_T,var_rho)   = + v * (gamma_sheath  -1.d0) * rho *  T0 * vpar0 * ps0_s * normal_sign3 * theta * tstep &
                                            + v * (gamma_sheath  -1.d0) * rho *  T0 * cs0   * BigR  * dl * c_angle * theta * tstep 
                    amat(var_T,var_T)     = + v * (gamma_sheath  -1.d0) * r0  *  T  * vpar0 * ps0_s * normal_sign3 * theta * tstep &
                                            + v * (gamma_sheath  -1.d0) * r0  *  T  * cs0   * BigR  * dl * c_angle * theta * tstep &
                                            + v * (gamma_sheath  -1.d0) * r0  *  T0 * cs_T  * BigR  * dl * c_angle * theta * tstep

                    amat(var_T,var_vpar)  = + v * (gamma_sheath  -1.d0) * r0  * T0  * vpar  * ps0_s * normal_sign3 * theta * tstep & 
                                            + v * (GAMMA - 1.d0) * vpar * visco_par_heating * gradvpar0dotn * BigR * dl    * theta * tstep &
                                            + v * (GAMMA - 1.d0) * vpar0 * visco_par_heating * gradvpardotn * BigR * dl    * theta * tstep
                  endif ! with_TiTe

                  ! --- Mach 1 condition through penalization boundary integral method
                  amat(var_vpar,var_vpar) =   v * (vpar * Btot * normal_sign) * dl * Zbig * factor_cs_bnd_integral

                  if (with_TiTe) then
                    amat(var_vpar,var_Ti) =   v * ( - cs_Ti) * factor         * dl * Zbig * factor_cs_bnd_integral
                    amat(var_vpar,var_Te) =   v * ( - cs_Te) * factor         * dl * Zbig * factor_cs_bnd_integral
                  else
                    amat(var_vpar,var_T)  =   v * ( - cs_T)  * factor         * dl * Zbig * factor_cs_bnd_integral
                  endif

                  ! --- Fluid neutral sources and reflection
                  if (with_neutrals) then
                    amat(var_rhon,var_psi) = - v * neutral_reflection * r0  * vpar0 * psi_s * normal_sign3      * theta * tstep 
  
                    amat(var_rhon,var_rho) = - v * neutral_reflection * rho     * vpar0 * ps0_s * normal_sign3      * theta * tstep &
                                             - v * neutral_reflection * rho     * cs0 * BigR * dl * c_angle * theta * tstep 
 
                    if (with_TiTe) then 
                      amat(var_rhon,var_Ti) = - v * neutral_reflection * r0 * cs_Ti * BigR * dl * c_angle * theta * tstep 
                      amat(var_rhon,var_Te) = - v * neutral_reflection * r0 * cs_Te * BigR * dl * c_angle * theta * tstep 
                    else
                      amat(var_rhon,var_T)  = - v * neutral_reflection * r0 * cs_T  * BigR * dl * c_angle * theta * tstep 
                    endif
  
                    amat(var_rhon,var_vpar) = - v * neutral_reflection * r0 * vpar  * ps0_s * normal_sign3     * theta * tstep 
                  endif ! with neutrals

                endif   ! with_vpar
                index_kl = n_tor_local*n_var*n_degrees*(vertex(k)-1) + n_tor_local * n_var * (l2-1) + in - i_tor_min +1  ! index in the ELM matrix

                ! --- Add contributions to ELM matrix                 
                do k_var = 1, n_var
                  do i_var = 1, n_var

                    if ( .not. apply_natural_bc(i_var) ) cycle

                    ELM(index_ij+(i_var-1)*(n_tor_local),index_kl+(k_var-1)*(n_tor_local)) = &
                    ELM(index_ij+(i_var-1)*(n_tor_local),index_kl+(k_var-1)*(n_tor_local))   &
                      + amat(i_var,k_var) * ws

                  enddo
                enddo


              enddo
            enddo
          enddo

        enddo
      enddo
    enddo

  enddo
enddo

return
end subroutine

subroutine boundary_matrix_open_pfafem(node_list, element_list, ielm, ELM_sp, RHS_u)
  use constants
  use mod_parameters
  use data_structure, only: type_node_list, type_element_list
  use gauss, only: n_gauss, xgauss, wgauss
  use phys_module
  use corr_neg, only: corr_neg_temp1, corr_neg_dens
  use mod_pfafem, only: pfafem_cache, pfafem_ng_tor, pfafem_tau_q, pfafem_dphi, pfafem_w_tor, &
                        get_elem_bnd_side_st, pfafem_eval_elem_geom, pfafem_eval_bnd_basis_1st
  implicit none

  type(type_node_list),    intent(in)    :: node_list
  type(type_element_list), intent(in)    :: element_list
  integer,                 intent(in)    :: ielm
  real*8,                  intent(inout) :: ELM_sp(n_degrees, n_degrees, n_var, n_var, *)
  real*8,                  intent(inout) :: RHS_u(n_var * n_tor, n_degrees, *)

  integer :: n_u, u, iv, iv2, inode, inode1, inode2, bnd1, bnd2, side1, side2, dir2
  integer :: iside, eP, iq, ms, is, i_var, n_raw, n_act, a, b, u_r, io_r, jb_r, iuja, iujb, isp, r_loc
  integer :: raw_u(64), raw_io(64), raw_jb(64), act_u(64), act_io(64), act_jb(64)
  logical :: has_axis_u, side_ok, apply_natural_bc(0:n_var)
  real*8  :: theta, Zbig, c_angle, c_1, c_2, c_3, factor, factor_cs_bnd_integral
  real*8  :: R_cnt, Z_cnt, s_b, t_b, phi_q, BigR, y_g, Rs, Rt, Zs, Zt, tx, ty, dl, ws
  real*8  :: n_perp(2), normal_direction(2), normal(2), neutral_source
  real*8  :: rv(64), rR(64), rZ(64), rP(64), bv(64), bR(64), bZ(64), bP(64)
  real*8  :: val_psi, val_rho, val_T, val_Ti, val_Te, val_vp
  real*8  :: ps0_x, ps0_y, r0, T0, Ti0, Te0, Vpar0, vpar0_x, vpar0_y
  real*8  :: T0_corr, Ti0_corr, Te0_corr, r0_corr, cs0, Btot, bdotn, normal_sign
  real*8  :: ps0_bn_dl, gradvpar0dotn, v, psi, psi_bn_dl, gradvpardotn, cs_T, cs_Ti, cs_Te
  real*8  :: rhs_fac(n_var), amat_psi(n_var), amat_rho(n_var), amat_T(n_var), amat_Ti(n_var), amat_Te(n_var)
  real*8  :: amat_vp_val(n_var), amat_vp_gn(n_var), v_ws, a_val

  if (.not. pfafem_cache(ielm)%has_bnd) return

  theta   = time_evol_theta
  Zbig    = 1.d12
  c_angle = min_sheath_angle * PI / 180.d0
  factor_cs_bnd_integral = merge(1.d0, 0.d0, mach_one_bnd_integral)

  n_u = pfafem_cache(ielm)%n_unodes
  has_axis_u = .false.
  if (treat_axis) then
    do u = 1, n_u
      if (node_list%node(pfafem_cache(ielm)%unodes(u))%axis_node) has_axis_u = .true.
    end do
  end if

  R_cnt = 0.d0; Z_cnt = 0.d0
  do iv = 1, n_vertex_max
    inode = element_list%element(ielm)%vertex(iv)
    R_cnt = R_cnt + node_list%node(inode)%x(1, 1, 1)
    Z_cnt = Z_cnt + node_list%node(inode)%x(1, 1, 2)
  end do
  R_cnt = 0.25d0 * R_cnt
  Z_cnt = 0.25d0 * Z_cnt

  do iside = 1, 4
    if (.not. get_elem_bnd_side_st(node_list, element_list, ielm, iside, xgauss(1), s_b, t_b)) cycle

    iv     = iside
    iv2    = mod(iside, n_vertex_max) + 1
    inode1 = element_list%element(ielm)%vertex(iv)
    inode2 = element_list%element(ielm)%vertex(iv2)
    bnd1   = node_list%node(inode1)%boundary
    bnd2   = node_list%node(inode2)%boundary
    if (bnd1 == 0 .or. bnd2 == 0) cycle

    side_ok = .true.
    dir2    = 0
    if (grid_to_wall .and. (n_wall_blocks > 0)) then
      side1 = 0; side2 = 0
      if (bnd1 == 1 .or. bnd1 == 11 .or. bnd1 == 12 .or. bnd1 == 4) side1 = 2
      if (bnd2 == 1 .or. bnd2 == 11 .or. bnd2 == 12 .or. bnd2 == 4) side2 = 2
      if (bnd1 == 5 .or. bnd1 == 15 .or. bnd1 == 2) side1 = 3
      if (bnd2 == 5 .or. bnd2 == 15 .or. bnd2 == 2) side2 = 3
      if ((side1 == 2 .and. side2 == 3) .or. (side1 == 3 .and. side2 == 2)) then
        side_ok = .false.
      else if (side1 == 2 .or. side2 == 2) then
        dir2 = 2
      else if (side1 == 3 .or. side2 == 3) then
        dir2 = 3
      else
        side_ok = .false.
      end if
    else
      if (bnd1 == 9 .and. bnd2 == 9) then
        dir2 = merge(2, 3, mod(iv, 2) == 1)
      else if ( (((bnd1 == 1) .or. (bnd1 == 3)) .and. ((bnd2 == 1) .or. (bnd2 == 3))) &
           .or. (((bnd1 == 1) .or. (bnd1 == 9)) .and. ((bnd2 == 1) .or. (bnd2 == 9))) &
           .or. (((bnd1 == 4) .or. (bnd1 == 9)) .and. ((bnd2 == 4) .or. (bnd2 == 9))) &
           .or. (((bnd1 == 1) .or. (bnd1 == 4)) .and. ((bnd2 == 4) .or. (bnd2 == 1))) ) then
        dir2 = 2
      else if ( ((bnd1 == 5) .or. (bnd1 == 9)) .and. ((bnd2 == 5) .or. (bnd2 == 9)) ) then
        dir2 = 3
      else if ( ((bnd1 == 2) .or. (bnd1 == 3)) .and. ((bnd2 == 2) .or. (bnd2 == 3)) ) then
        dir2 = 3
      else
        side_ok = .false.
      end if
    end if
    if (.not. side_ok) cycle
    if ((dir2 == 2 .and. mod(iv, 2) /= 1) .or. (dir2 == 3 .and. mod(iv, 2) /= 0)) cycle

    apply_natural_bc(:) = .false.
    do i_var = 1, n_var
      if ((i_var == var_rho ) .and. (bcs(bnd1)%natural%rho  .or. bcs(bnd2)%natural%rho )) apply_natural_bc(i_var) = .true.
      if ((i_var == var_T   ) .and. (bcs(bnd1)%natural%T    .or. bcs(bnd2)%natural%T   )) apply_natural_bc(i_var) = .true.
      if ((i_var == var_Ti  ) .and. (bcs(bnd1)%natural%Ti   .or. bcs(bnd2)%natural%Ti  )) apply_natural_bc(i_var) = .true.
      if ((i_var == var_Te  ) .and. (bcs(bnd1)%natural%Te   .or. bcs(bnd2)%natural%Te  )) apply_natural_bc(i_var) = .true.
      if ((i_var == var_rhon) .and. (bcs(bnd1)%natural%rhon .or. bcs(bnd2)%natural%rhon)) apply_natural_bc(i_var) = .true.
      if ((i_var == var_vpar) .and. (bcs(bnd1)%natural%vpar .or. bcs(bnd2)%natural%vpar)) apply_natural_bc(i_var) = .true.
    end do
    if (.not. any(apply_natural_bc(1:n_var))) cycle

    do eP = 0, n_tor - 1
      do iq = 1, pfafem_ng_tor
        phi_q = (dble(eP) + pfafem_tau_q(iq)) * pfafem_dphi
        do ms = 1, n_gauss
          if (.not. get_elem_bnd_side_st(node_list, element_list, ielm, iside, xgauss(ms), s_b, t_b)) cycle
          call pfafem_eval_elem_geom(node_list, element_list, ielm, s_b, t_b, phi_q, &
                                     BigR, y_g, Rs, Rt, Zs, Zt)
          if (iside == 1 .or. iside == 3) then
            tx = Rs; ty = Zs
          else
            tx = Rt; ty = Zt
          end if
          dl = hypot(tx, ty)
          if (dl <= 1.d-30) cycle

          n_perp           = [-ty, tx] / dl
          normal_direction = [BigR - R_cnt, y_g - Z_cnt]
          normal           = sign(1.d0, dot_product(n_perp, normal_direction)) * n_perp
          ws               = wgauss(ms) * pfafem_w_tor(iq)

          neutral_source = 0.d0
          do is = 1, 10
            if ( ((BigR - neutral_line_R_start(is)) * (BigR - neutral_line_R_end(is)) < 0.d0) .and. &
                 ((y_g  - neutral_line_Z_start(is)) * (y_g  - neutral_line_Z_end(is)) < 0.d0) ) then
              neutral_source = neutral_source + neutral_line_source(is)
            end if
          end do

          call pfafem_eval_bnd_basis_1st(node_list, element_list, ielm, iside, eP, iq, ms, &
                                         BigR, y_g, phi_q, .false., n_raw, raw_u, raw_io, raw_jb, &
                                         rv, rR, rZ, rP)
          if (n_raw <= 0) cycle

          ps0_x = 0.d0; ps0_y = 0.d0; r0 = 0.d0
          T0 = 0.d0; Ti0 = 0.d0; Te0 = 0.d0
          Vpar0 = 0.d0; vpar0_x = 0.d0; vpar0_y = 0.d0

          do a = 1, n_raw
            u_r   = raw_u(a)
            io_r  = raw_io(a)
            jb_r  = raw_jb(a)
            inode = pfafem_cache(ielm)%unodes(u_r)

            val_psi = node_list%node(inode)%values(jb_r, io_r, var_psi)
            ps0_x   = ps0_x + val_psi * rR(a)
            ps0_y   = ps0_y + val_psi * rZ(a)

            val_rho = node_list%node(inode)%values(jb_r, io_r, var_rho)
            r0      = r0 + val_rho * rv(a)

            if (with_TiTe) then
              val_Ti = node_list%node(inode)%values(jb_r, io_r, var_Ti)
              val_Te = node_list%node(inode)%values(jb_r, io_r, var_Te)
              Ti0    = Ti0 + val_Ti * rv(a)
              Te0    = Te0 + val_Te * rv(a)
            else
              val_T  = node_list%node(inode)%values(jb_r, io_r, var_T)
              T0     = T0 + val_T * rv(a)
            end if

            if (with_vpar) then
              val_vp  = node_list%node(inode)%values(jb_r, io_r, var_vpar)
              Vpar0   = Vpar0   + val_vp * rv(a)
              vpar0_x = vpar0_x + val_vp * rR(a)
              vpar0_y = vpar0_y + val_vp * rZ(a)
            end if
          end do

          if (with_TiTe) then
            T0 = Te0 + Ti0
          else
            Ti0 = 0.5d0 * T0
            Te0 = Ti0
          end if

          if (has_axis_u) then
            call pfafem_eval_bnd_basis_1st(node_list, element_list, ielm, iside, eP, iq, ms, &
                                           BigR, y_g, phi_q, .true., n_act, act_u, act_io, act_jb, &
                                           bv, bR, bZ, bP)
          else
            n_act            = n_raw
            act_u(1:n_act)   = raw_u(1:n_raw)
            act_io(1:n_act)  = raw_io(1:n_raw)
            act_jb(1:n_act)  = raw_jb(1:n_raw)
            bv(1:n_act)      = rv(1:n_raw)
            bR(1:n_act)      = rR(1:n_raw)
            bZ(1:n_act)      = rZ(1:n_raw)
          end if
          if (n_act <= 0) cycle

          T0_corr  = corr_neg_temp1(T0)
          Ti0_corr = corr_neg_temp1(Ti0)
          Te0_corr = corr_neg_temp1(Te0)
          r0_corr  = corr_neg_dens(r0)

          if (with_TiTe) then
            cs0 = sqrt(gamma * (Ti0_corr + Te0_corr))
          else
            cs0 = sqrt(gamma * T0_corr)
          end if

          Btot          = sqrt(F0**2 + ps0_x**2 + ps0_y**2) / BigR
          ps0_bn_dl     = (ps0_y * normal(1) - ps0_x * normal(2)) * dl
          bdotn         = ps0_bn_dl / (BigR * Btot * dl)
          gradvpar0dotn = vpar0_x * normal(1) + vpar0_y * normal(2)
          normal_sign   = sign(1.d0, bdotn)

          c_1 = vpar_smoothing_coef(1); c_2 = vpar_smoothing_coef(2); c_3 = vpar_smoothing_coef(3)
          if (vpar_smoothing) then
            factor = 0.25d0 * (1.d0 + tanh((abs(bdotn) - c_1) / c_2))**2 - c_3
          else
            factor = 1.d0
          end if

          rhs_fac      = 0.d0
          amat_psi     = 0.d0
          amat_rho     = 0.d0
          amat_T       = 0.d0
          amat_Ti      = 0.d0
          amat_Te      = 0.d0
          amat_vp_val  = 0.d0
          amat_vp_gn   = 0.d0

          if (with_neutrals) then
            rhs_fac(var_rhon) = neutral_source * BigR * dl * tstep
          end if

          if (with_vpar) then
            rhs_fac(var_rho) = + density_reflection * r0 * Vpar0 * ps0_bn_dl * tstep &
                               - r0 * cs0 * BigR * dl * c_angle * tstep

            if (with_TiTe) then
              rhs_fac(var_Ti) = - (gamma_sheath_i - 1.d0) * r0 * Ti0 * Vpar0 * ps0_bn_dl * tstep &
                                - (gamma_sheath_i - 1.d0) * r0 * Ti0 * cs0   * BigR * dl * c_angle * tstep &
                                - (GAMMA - 1.d0) * Vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl * tstep
              rhs_fac(var_Te) = - (gamma_sheath_e - 1.d0) * r0 * Te0 * Vpar0 * ps0_bn_dl * tstep &
                                - (gamma_sheath_e - 1.d0) * r0 * Te0 * cs0   * BigR * dl * c_angle * tstep
            else
              rhs_fac(var_T)  = - (gamma_sheath - 1.d0) * r0 * T0 * Vpar0 * ps0_bn_dl * tstep &
                                - (gamma_sheath - 1.d0) * r0 * T0 * cs0   * BigR * dl * c_angle * tstep &
                                - (GAMMA - 1.d0) * Vpar0 * visco_par_heating * gradvpar0dotn * BigR * dl * tstep
            end if

            rhs_fac(var_vpar) = - (Vpar0 * Btot * normal_sign - cs0 * factor) * dl * Zbig * factor_cs_bnd_integral

            if (with_neutrals) then
              rhs_fac(var_rhon) = rhs_fac(var_rhon) &
                                + neutral_reflection * r0 * Vpar0 * ps0_bn_dl * tstep &
                                + neutral_reflection * r0 * cs0 * BigR * dl * c_angle * tstep
            end if

            ! Precompute trial-independent scalar coefficients (multiplying psi_bn_dl, psi, or gradvpardotn)
            cs_T  = gamma / (2.d0 * cs0)
            cs_Ti = cs_T
            cs_Te = cs_T

            amat_psi(var_rho)    = - density_reflection * r0 * Vpar0 * theta * tstep
            amat_rho(var_rho)    = (- density_reflection * Vpar0 * ps0_bn_dl &
                                    + cs0 * BigR * dl * c_angle) * theta * tstep
            amat_vp_val(var_rho) = - density_reflection * r0 * ps0_bn_dl * theta * tstep
            if (with_TiTe) then
              amat_Ti(var_rho) = + r0 * cs_Ti * BigR * dl * c_angle * theta * tstep
              amat_Te(var_rho) = + r0 * cs_Te * BigR * dl * c_angle * theta * tstep
            else
              amat_T(var_rho)  = + r0 * cs_T  * BigR * dl * c_angle * theta * tstep
            end if

            if (with_TiTe) then
              amat_psi(var_Ti)    = + (gamma_sheath_i - 1.d0) * r0  * Ti0 * Vpar0 * theta * tstep
              amat_rho(var_Ti)    = + (gamma_sheath_i - 1.d0) * Ti0 * (Vpar0 * ps0_bn_dl + cs0 * BigR * dl * c_angle) * theta * tstep
              amat_Ti(var_Ti)     = + (gamma_sheath_i - 1.d0) * r0  * (Vpar0 * ps0_bn_dl + (cs0 + Ti0 * cs_Ti) * BigR * dl * c_angle) * theta * tstep
              amat_vp_val(var_Ti) = (+ (gamma_sheath_i - 1.d0) * r0 * Ti0 * ps0_bn_dl &
                                     + (GAMMA - 1.d0) * visco_par_heating * gradvpar0dotn * BigR * dl) * theta * tstep
              amat_vp_gn(var_Ti)  = + (GAMMA - 1.d0) * Vpar0 * visco_par_heating * BigR * dl * theta * tstep

              amat_psi(var_Te)    = + (gamma_sheath_e - 1.d0) * r0  * Te0 * Vpar0 * theta * tstep
              amat_rho(var_Te)    = + (gamma_sheath_e - 1.d0) * Te0 * (Vpar0 * ps0_bn_dl + cs0 * BigR * dl * c_angle) * theta * tstep
              amat_Te(var_Te)     = + (gamma_sheath_e - 1.d0) * r0  * (Vpar0 * ps0_bn_dl + (cs0 + Te0 * cs_Te) * BigR * dl * c_angle) * theta * tstep
              amat_vp_val(var_Te) = + (gamma_sheath_e - 1.d0) * r0  * Te0 * ps0_bn_dl * theta * tstep
            else
              amat_psi(var_T)     = + (gamma_sheath - 1.d0) * r0 * T0 * Vpar0 * theta * tstep
              amat_rho(var_T)     = + (gamma_sheath - 1.d0) * T0 * (Vpar0 * ps0_bn_dl + cs0 * BigR * dl * c_angle) * theta * tstep
              amat_T(var_T)       = + (gamma_sheath - 1.d0) * r0 * (Vpar0 * ps0_bn_dl + (cs0 + T0 * cs_T) * BigR * dl * c_angle) * theta * tstep
              amat_vp_val(var_T)  = (+ (gamma_sheath - 1.d0) * r0 * T0 * ps0_bn_dl &
                                     + (GAMMA - 1.d0) * visco_par_heating * gradvpar0dotn * BigR * dl) * theta * tstep
              amat_vp_gn(var_T)   = + (GAMMA - 1.d0) * Vpar0 * visco_par_heating * BigR * dl * theta * tstep
            end if

            amat_vp_val(var_vpar) = Btot * normal_sign * dl * Zbig * factor_cs_bnd_integral
            if (with_TiTe) then
              amat_Ti(var_vpar)   = - cs_Ti * factor * dl * Zbig * factor_cs_bnd_integral
              amat_Te(var_vpar)   = - cs_Te * factor * dl * Zbig * factor_cs_bnd_integral
            else
              amat_T(var_vpar)    = - cs_T  * factor * dl * Zbig * factor_cs_bnd_integral
            end if

            if (with_neutrals) then
              amat_psi(var_rhon)    = - neutral_reflection * r0 * Vpar0 * theta * tstep
              amat_rho(var_rhon)    = - neutral_reflection * (Vpar0 * ps0_bn_dl + cs0 * BigR * dl * c_angle) * theta * tstep
              amat_vp_val(var_rhon) = - neutral_reflection * r0 * ps0_bn_dl * theta * tstep
              if (with_TiTe) then
                amat_Ti(var_rhon)   = - neutral_reflection * r0 * cs_Ti * BigR * dl * c_angle * theta * tstep
                amat_Te(var_rhon)   = - neutral_reflection * r0 * cs_Te * BigR * dl * c_angle * theta * tstep
              else
                amat_T(var_rhon)    = - neutral_reflection * r0 * cs_T  * BigR * dl * c_angle * theta * tstep
              end if
            end if
          end if

          do a = 1, n_act
            v    = bv(a)
            v_ws = v * ws
            iuja = pfafem_cache(ielm)%uj_map(act_u(a), act_jb(a))

            do i_var = 1, n_var
              if (.not. apply_natural_bc(i_var)) cycle
              r_loc = (i_var - 1) * n_tor + act_jb(a)
              RHS_u(r_loc, act_io(a), act_u(a)) = RHS_u(r_loc, act_io(a), act_u(a)) + v_ws * rhs_fac(i_var)
            end do

            if (.not. with_vpar) cycle

            do b = 1, n_act
              iujb         = pfafem_cache(ielm)%uj_map(act_u(b), act_jb(b))
              isp          = pfafem_cache(ielm)%sp_map(iuja, iujb)
              psi          = bv(b)
              psi_bn_dl    = (bZ(b) * normal(1) - bR(b) * normal(2)) * dl
              gradvpardotn = bR(b) * normal(1) + bZ(b) * normal(2)

              do i_var = 1, n_var
                if (.not. apply_natural_bc(i_var)) cycle

                if (amat_psi(i_var) /= 0.d0) then
                  ELM_sp(act_io(a), act_io(b), i_var, var_psi, isp) = &
                    ELM_sp(act_io(a), act_io(b), i_var, var_psi, isp) + v_ws * amat_psi(i_var) * psi_bn_dl
                end if

                if (amat_rho(i_var) /= 0.d0) then
                  ELM_sp(act_io(a), act_io(b), i_var, var_rho, isp) = &
                    ELM_sp(act_io(a), act_io(b), i_var, var_rho, isp) + v_ws * amat_rho(i_var) * psi
                end if

                if (with_TiTe) then
                  if (amat_Ti(i_var) /= 0.d0) then
                    ELM_sp(act_io(a), act_io(b), i_var, var_Ti, isp) = &
                      ELM_sp(act_io(a), act_io(b), i_var, var_Ti, isp) + v_ws * amat_Ti(i_var) * psi
                  end if
                  if (amat_Te(i_var) /= 0.d0) then
                    ELM_sp(act_io(a), act_io(b), i_var, var_Te, isp) = &
                      ELM_sp(act_io(a), act_io(b), i_var, var_Te, isp) + v_ws * amat_Te(i_var) * psi
                  end if
                else
                  if (amat_T(i_var) /= 0.d0) then
                    ELM_sp(act_io(a), act_io(b), i_var, var_T, isp) = &
                      ELM_sp(act_io(a), act_io(b), i_var, var_T, isp) + v_ws * amat_T(i_var) * psi
                  end if
                end if

                a_val = amat_vp_val(i_var) * psi + amat_vp_gn(i_var) * gradvpardotn
                if (a_val /= 0.d0) then
                  ELM_sp(act_io(a), act_io(b), i_var, var_vpar, isp) = &
                    ELM_sp(act_io(a), act_io(b), i_var, var_vpar, isp) + v_ws * a_val
                end if
              end do
            end do
          end do
        end do
      end do
    end do
  end do
end subroutine boundary_matrix_open_pfafem

end module mod_boundary_matrix_open
