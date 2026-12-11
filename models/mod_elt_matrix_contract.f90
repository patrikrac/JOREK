!> Model-independent parts of the element matrices of the fluid models 199 and 600 (host and device path).
!!
!! At a Gauss point and on a toroidal plane, every term of the linearised weak form is linear in the test
!! and in the trial function, which enter the poloidal plane only through their six reference values
!! (ref_g ... ref_tt: H, H_s, H_t, H_ss, H_st, H_tt) and the toroidal direction only through the kind of the
!! term (kind_p ... kind_nn: no toroidal derivative, d/dphi on the trial / test function / both, d2/dphi2 on
!! the trial function; right-hand side: kind_rhs_p, kind_rhs_k). A model evaluates its weak form with unit
!! reference values and returns the coefficients
!!   coef(beta, alpha, ms + n_gauss*(mt-1), r, c, kind, ife)  (trial value beta, test value alpha, equation r,
!!                                       variable c; the Gauss points are one dimension: nvfortran allows 7)
!!   coef_rhs(alpha, ms, mt, r, kind, ife)
!! This module
!!  - contracts them with the basis functions into the plane matrices (contract_plane)
!!      ELM_plane(mp, (a,r), (b,c), kind) = s_a s_b sum_q w_q sum_{alpha,beta} H_alpha(a,q) coef H_beta(b,q),
!!    rows and columns n_var*(a-1) + r for the basis function a = n_degrees*(vertex-1) + degree,
!!  - Fourier transforms their plane series (toroidal_dft) and projects every entry onto the toroidal
!!    harmonics (plane_entry_block, plane_entry_rhs); construct_matrix adds these to the global matrix,
!!  - gives the Gauss-point data (gauss_point_data) and the physical derivatives of a basis function from
!!    its reference values (physical_derivatives).
!! The routines work on a batch of elements: a GPU group on the device, one element per thread on the host.
module mod_elt_matrix_contract
  use mod_parameters, only: n_kind, n_kind_rhs
  implicit none
  private

  integer, parameter, public :: n_ref  = 6   !< reference values of a basis function at a point
  integer, parameter, public :: ref_g  = 1   !< H
  integer, parameter, public :: ref_s  = 2   !< dH/ds
  integer, parameter, public :: ref_t  = 3   !< dH/dt
  integer, parameter, public :: ref_ss = 4   !< d2H/ds2
  integer, parameter, public :: ref_st = 5   !< d2H/dsdt
  integer, parameter, public :: ref_tt = 6   !< d2H/dt2

  integer, parameter, public :: kind_p  = 1   !< no toroidal derivative
  integer, parameter, public :: kind_n  = 2   !< d/dphi on the trial function
  integer, parameter, public :: kind_k  = 3   !< d/dphi on the test function
  integer, parameter, public :: kind_kn = 4   !< d/dphi on both
  integer, parameter, public :: kind_nn = 5   !< d2/dphi2 on the trial function
  integer, parameter, public :: kind_rhs_p = 1   !< right-hand side without toroidal derivative
  integer, parameter, public :: kind_rhs_k = 2   !< right-hand side with d/dphi on the test function

  public :: gauss_point_data, physical_derivatives, contract_plane, toroidal_dft, harmonic_mode_numbers, &
            plane_entry_block, plane_entry_rhs

contains

  !> Reference values (H, H_s, H_t, H_ss, H_st, H_tt) of basis function a at the Gauss point (ms, mt)
  subroutine reference_values(a, ms, mt, href)
#include "mod_parameters.h"
    use basis_at_gaussian, only: H, H_s, H_t, H_ss, H_st, H_tt
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    integer, intent(in)  :: a, ms, mt
    real*8,  intent(out) :: href(n_ref)
    integer :: iv, id

    iv = (a-1)/n_degrees + 1
    id = a - n_degrees*(iv-1)
    href(ref_g)  = H   (iv, id, ms, mt)
    href(ref_s)  = H_s (iv, id, ms, mt)
    href(ref_t)  = H_t (iv, id, ms, mt)
    href(ref_ss) = H_ss(iv, id, ms, mt)
    href(ref_st) = H_st(iv, id, ms, mt)
    href(ref_tt) = H_tt(iv, id, ms, mt)
  end subroutine reference_values


  !> The reference values a coefficient block uses: alphas(1:n_alpha) of the test, betas(1:n_beta) of the
  !! trial function (n_beta = 0: empty block)
  subroutine used_lists(used, n_alpha, alphas, n_beta, betas)
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    logical, intent(in)  :: used(n_ref, 2)
    integer, intent(out) :: n_alpha, alphas(n_ref), n_beta, betas(n_ref)
    integer :: i

    n_alpha = 0
    n_beta  = 0
    do i = 1, n_ref
      if (used(i, 1)) then
        n_alpha = n_alpha + 1
        alphas(n_alpha) = i
      end if
      if (used(i, 2)) then
        n_beta = n_beta + 1
        betas(n_beta) = i
      end if
    end do
  end subroutine used_lists


  !> Gauss-point data of a batch of elements: element size factors of the basis functions, element length
  !! (shock capturing), R and Z with their s, t derivatives, and on every plane the fields with their
  !! derivatives, the time increments (scaled to the current time step) and the n_aux kinetic-coupling fields.
  subroutine gauss_point_data(n_batch_elms, max_batch_size, n_aux, ielm_batch, basis_size, h_e,       &
                              x_g, x_s, x_t, x_ss, x_st, x_tt, y_g, y_s, y_t, y_ss, y_st, y_tt,      &
                              eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, eq_spp, eq_tpp,           &
                              delta_g, delta_s, delta_t, eq_aux_g, eq_aux_s, eq_aux_t, eq_aux_p)
#include "mod_parameters.h"
    use mod_parameters,    only: n_var
    use gauss,             only: n_gauss
    use basis_at_gaussian, only: H, H_s, H_t, H_ss, H_st, H_tt, HZ, HZ_p, HZ_pp
    use phys_module,       only: tstep, tstep_prev
    use nodes_elements,    only: node_list_SoA, element_list_SoA, aux_node_list_SoA
    implicit none

    integer, parameter :: n_basis = n_vertex_max*n_degrees

    integer, intent(in)  :: n_batch_elms, max_batch_size, n_aux
    integer, intent(in)  :: ielm_batch(n_batch_elms)
    real*8,  intent(out) :: basis_size(n_basis, n_batch_elms), h_e(n_batch_elms)
    real*8,  intent(out), dimension(n_gauss, n_gauss, n_batch_elms) :: x_g, x_s, x_t, x_ss, x_st, x_tt
    real*8,  intent(out), dimension(n_gauss, n_gauss, n_batch_elms) :: y_g, y_s, y_t, y_ss, y_st, y_tt
    real*8,  intent(out), dimension(n_plane, n_var, n_gauss, n_gauss, max_batch_size) :: eq_g, eq_s, eq_t, eq_p, &
                                                                                         eq_ss, eq_st, eq_tt
    real*8,  intent(out), dimension(n_plane, n_var, n_gauss, n_gauss, max_batch_size) :: delta_g, delta_s, delta_t
    real*8,  intent(out), dimension(n_plane, n_var, n_gauss, n_gauss, n_batch_elms)   :: eq_spp, eq_tpp
    real*8,  intent(out), dimension(n_plane, max(1,n_aux), n_gauss, n_gauss, n_batch_elms) :: eq_aux_g, eq_aux_s, &
                                                                                         eq_aux_t, eq_aux_p

    integer :: ife, ielm, iv, id, inode, inode2, ms, mt, mp, k, in
    real*8  :: xs, ys, w, gx(6), gy(6), fg(9), fd(3), fa(4), midp(2, n_vertex_max), len1, len2

    ! --- Element size factors of the basis functions, element length
#ifdef USE_GPU
    !$omp target teams distribute parallel do private(ielm, iv, id, inode, inode2, midp, len1, len2)
#endif
    do ife = 1, n_batch_elms
      ielm = ielm_batch(ife)
      do iv = 1, n_vertex_max
        do id = 1, n_degrees
          basis_size(n_degrees*(iv-1) + id, ife) = element_list_SoA%size(ielm, iv, id)
        end do
        ! (midpoints of the element edges)
        inode  = element_list_SoA%vertex(ielm, iv)
        inode2 = element_list_SoA%vertex(ielm, mod(iv, n_vertex_max) + 1)
        midp(:, iv) = 0.5d0 * (node_list_SoA%x(1,1,:,inode) + node_list_SoA%x(1,1,:,inode2))
      end do
      len1 = sqrt( (midp(1,1)-midp(1,3))**2 + (midp(2,1)-midp(2,3))**2 )
      len2 = sqrt( (midp(1,2)-midp(1,4))**2 + (midp(2,2)-midp(2,4))**2 )
      h_e(ife) = dmin1(len1, len2)
    end do

    ! --- Geometry
#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(3) private(ielm, iv, id, inode, xs, ys, gx, gy)
#endif
    do ife = 1, n_batch_elms
      do mt = 1, n_gauss
        do ms = 1, n_gauss
          ielm = ielm_batch(ife)
          gx(:) = 0.d0
          gy(:) = 0.d0
          do iv = 1, n_vertex_max
            inode = element_list_SoA%vertex(ielm, iv)
            do id = 1, n_degrees
              xs = node_list_SoA%x(1,id,1,inode) * element_list_SoA%size(ielm,iv,id)
              ys = node_list_SoA%x(1,id,2,inode) * element_list_SoA%size(ielm,iv,id)
              gx(1) = gx(1) + xs * H   (iv,id,ms,mt);  gy(1) = gy(1) + ys * H   (iv,id,ms,mt)
              gx(2) = gx(2) + xs * H_s (iv,id,ms,mt);  gy(2) = gy(2) + ys * H_s (iv,id,ms,mt)
              gx(3) = gx(3) + xs * H_t (iv,id,ms,mt);  gy(3) = gy(3) + ys * H_t (iv,id,ms,mt)
              gx(4) = gx(4) + xs * H_ss(iv,id,ms,mt);  gy(4) = gy(4) + ys * H_ss(iv,id,ms,mt)
              gx(5) = gx(5) + xs * H_st(iv,id,ms,mt);  gy(5) = gy(5) + ys * H_st(iv,id,ms,mt)
              gx(6) = gx(6) + xs * H_tt(iv,id,ms,mt);  gy(6) = gy(6) + ys * H_tt(iv,id,ms,mt)
            end do
          end do
          x_g (ms,mt,ife) = gx(1);  x_s (ms,mt,ife) = gx(2);  x_t (ms,mt,ife) = gx(3)
          x_ss(ms,mt,ife) = gx(4);  x_st(ms,mt,ife) = gx(5);  x_tt(ms,mt,ife) = gx(6)
          y_g (ms,mt,ife) = gy(1);  y_s (ms,mt,ife) = gy(2);  y_t (ms,mt,ife) = gy(3)
          y_ss(ms,mt,ife) = gy(4);  y_st(ms,mt,ife) = gy(5);  y_tt(ms,mt,ife) = gy(6)
        end do
      end do
    end do

    ! --- Fields on the toroidal planes
#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(4) private(ielm, iv, id, inode, k, in, w, fg, fd, fa)
#endif
    do ife = 1, n_batch_elms
      do mt = 1, n_gauss
        do ms = 1, n_gauss
          do mp = 1, n_plane
            ielm = ielm_batch(ife)
            do k = 1, n_var
              fg(:) = 0.d0
              fd(:) = 0.d0
              do iv = 1, n_vertex_max
                inode = element_list_SoA%vertex(ielm, iv)
                do id = 1, n_degrees
                  do in = 1, n_tor
                    w = node_list_SoA%values(in,id,k,inode) * element_list_SoA%size(ielm,iv,id)
                    fg(1) = fg(1) + w * H   (iv,id,ms,mt) * HZ   (in,mp)
                    fg(2) = fg(2) + w * H_s (iv,id,ms,mt) * HZ   (in,mp)
                    fg(3) = fg(3) + w * H_t (iv,id,ms,mt) * HZ   (in,mp)
                    fg(4) = fg(4) + w * H   (iv,id,ms,mt) * HZ_p (in,mp)
                    fg(5) = fg(5) + w * H_ss(iv,id,ms,mt) * HZ   (in,mp)
                    fg(6) = fg(6) + w * H_st(iv,id,ms,mt) * HZ   (in,mp)
                    fg(7) = fg(7) + w * H_tt(iv,id,ms,mt) * HZ   (in,mp)
                    fg(8) = fg(8) + w * H_s (iv,id,ms,mt) * HZ_pp(in,mp)
                    fg(9) = fg(9) + w * H_t (iv,id,ms,mt) * HZ_pp(in,mp)
                    w = node_list_SoA%deltas(in,id,k,inode) * element_list_SoA%size(ielm,iv,id)
                    fd(1) = fd(1) + w * H   (iv,id,ms,mt) * HZ(in,mp)
                    fd(2) = fd(2) + w * H_s (iv,id,ms,mt) * HZ(in,mp)
                    fd(3) = fd(3) + w * H_t (iv,id,ms,mt) * HZ(in,mp)
                  end do
                end do
              end do
              eq_g (mp,k,ms,mt,ife) = fg(1);  eq_s (mp,k,ms,mt,ife) = fg(2);  eq_t  (mp,k,ms,mt,ife) = fg(3)
              eq_p (mp,k,ms,mt,ife) = fg(4);  eq_ss(mp,k,ms,mt,ife) = fg(5);  eq_st (mp,k,ms,mt,ife) = fg(6)
              eq_tt(mp,k,ms,mt,ife) = fg(7);  eq_spp(mp,k,ms,mt,ife) = fg(8); eq_tpp(mp,k,ms,mt,ife) = fg(9)
              delta_g(mp,k,ms,mt,ife) = fd(1) * tstep / tstep_prev
              delta_s(mp,k,ms,mt,ife) = fd(2) * tstep / tstep_prev
              delta_t(mp,k,ms,mt,ife) = fd(3) * tstep / tstep_prev
            end do
            do k = 1, n_aux
              fa(:) = 0.d0
              do iv = 1, n_vertex_max
                inode = element_list_SoA%vertex(ielm, iv)
                do id = 1, n_degrees
                  do in = 1, n_tor
                    w = aux_node_list_SoA%values(in,id,k,inode) * element_list_SoA%size(ielm,iv,id)
                    fa(1) = fa(1) + w * H  (iv,id,ms,mt) * HZ  (in,mp)
                    fa(2) = fa(2) + w * H_s(iv,id,ms,mt) * HZ  (in,mp)
                    fa(3) = fa(3) + w * H_t(iv,id,ms,mt) * HZ  (in,mp)
                    fa(4) = fa(4) + w * H  (iv,id,ms,mt) * HZ_p(in,mp)
                  end do
                end do
              end do
              eq_aux_g(mp,k,ms,mt,ife) = fa(1);  eq_aux_s(mp,k,ms,mt,ife) = fa(2)
              eq_aux_t(mp,k,ms,mt,ife) = fa(3);  eq_aux_p(mp,k,ms,mt,ife) = fa(4)
            end do
          end do
        end do
      end do
    end do

  end subroutine gauss_point_data


  !> Derivatives with respect to R (x) and Z (y) of a basis function with the reference values h at a Gauss
  !! point, from the geometry there: R, Z derivatives xs ... ytt, the Jacobian xjac and its R, Z derivatives.
  subroutine physical_derivatives(h, xs, xt, ys, yt, xss, xst, xtt, yss, yst, ytt, xjac, xjac_x, xjac_y, &
                                  f_x, f_y, f_xx, f_yy, f_xy)
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    real*8, intent(in)  :: h(n_ref), xs, xt, ys, yt, xss, xst, xtt, yss, yst, ytt, xjac, xjac_x, xjac_y
    real*8, intent(out) :: f_x, f_y, f_xx, f_yy, f_xy

    f_x  = (  yt * h(ref_s) - ys * h(ref_t) ) / xjac
    f_y  = (- xt * h(ref_s) + xs * h(ref_t) ) / xjac

    f_xx = (h(ref_ss) * yt**2 - 2.d0*h(ref_st) * ys*yt + h(ref_tt) * ys**2  &
          + h(ref_s) * (yst*yt - ytt*ys )                                    &
          + h(ref_t) * (yst*ys - yss*yt ) )  / xjac**2                       &
          - xjac_x * (h(ref_s) * yt - h(ref_t) * ys) / xjac**2

    f_yy = (h(ref_ss) * xt**2 - 2.d0*h(ref_st) * xs*xt + h(ref_tt) * xs**2  &
          + h(ref_s) * (xst*xt - xtt*xs )                                    &
          + h(ref_t) * (xst*xs - xss*xt ) )  / xjac**2                       &
          - xjac_y * (- h(ref_s) * xt + h(ref_t) * xs ) / xjac**2

    f_xy = (- h(ref_ss) * yt*xt - h(ref_tt) * xs*ys                          &
          + h(ref_st) * (ys*xt  + yt*xs  )                                   &
          - h(ref_s)  * (xst*yt - xtt*ys )                                   &
          - h(ref_t)  * (xst*ys - xss*yt )  )  / xjac**2                     &
          - xjac_x * (- h(ref_s) * xt + h(ref_t) * xs )   / xjac**2
  end subroutine physical_derivatives


  !> Plane matrices and right-hand sides of the toroidal plane mp from the coefficients (module header).
  !! Writes every entry of plane mp for the kinds 1..n_kind_used and of both right-hand sides.
  !! filled(r, c, kind, ife): the block has a nonzero coefficient on one of the planes 1..mp (.false. for the
  !! kinds > n_kind_used); the later steps skip the blocks that are not filled. The sums run only over the
  !! reference values a block uses. Loop order: one thread per row (a, r) on the device, one block at a time
  !! with the innermost loop over a on the host (the device order is 4-8x slower there).
  subroutine contract_plane(mp, n_batch_elms, max_batch_size, n_kind_used, basis_size, coef, coef_rhs, &
                            ELM_plane, RHS_plane, filled)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    use gauss,          only: n_gauss, wgauss
    implicit none

    integer, parameter :: n_basis = n_vertex_max*n_degrees   !< basis functions of an element
    integer, parameter :: nb      = n_basis*n_var            !< rows of a plane matrix

    integer, intent(in)    :: mp, n_batch_elms, max_batch_size
    integer, intent(in)    :: n_kind_used                    !< 5, or 4 for models without d2/dphi2 terms
    real*8,  intent(in)    :: basis_size(n_basis, n_batch_elms)  !< element size factor of each basis function
  ! (the Gauss points (ms,mt) are one dimension, ms + n_gauss*(mt-1): nvfortran allows at most 7 dimensions)
    real*8,  intent(in)    :: coef    (n_ref, n_ref, n_gauss*n_gauss, n_var, n_var, n_kind, n_batch_elms)
    real*8,  intent(in)    :: coef_rhs(n_ref, n_gauss, n_gauss, n_var, n_kind_rhs, n_batch_elms)
    real*8,  intent(inout) :: ELM_plane(n_plane, nb, nb, n_kind, max_batch_size)
    real*8,  intent(inout) :: RHS_plane(n_plane, nb, n_kind_rhs, max_batch_size)
    logical, intent(inout) :: filled   (n_var, n_var, n_kind, max_batch_size)

    real*8  :: href(n_ref, n_basis, n_gauss, n_gauss)   !< reference values of the basis functions
    real*8  :: wref(n_basis, n_ref, n_gauss, n_gauss)   !< the same times the Gauss weight, basis index first
    logical, allocatable :: used(:,:,:,:,:,:)           !< reference values (test, trial) a block uses
    integer :: ife, kind, r, c, a, b, ms, mt, alpha, beta, ia, ib, row, col
    integer :: n_alpha, n_beta, alphas(n_ref), betas(n_ref)
    real*8  :: t(n_ref), acc(n_basis), sa, val                       ! (device loop order)
    real*8  :: ta(n_basis, n_ref), block_acc(n_basis, n_basis)       ! (host loop order)

    do mt = 1, n_gauss
      do ms = 1, n_gauss
        do a = 1, n_basis
          call reference_values(a, ms, mt, href(:, a, ms, mt))
          wref(a, :, ms, mt) = wgauss(ms) * wgauss(mt) * href(:, a, ms, mt)
        end do
      end do
    end do
    allocate(used(n_ref, 2, n_var, n_var, n_kind, n_batch_elms))

#ifdef USE_GPU
    !$omp target data map(to: href, wref) map(alloc: used)
#endif

    ! --- Used reference values of every block; filled blocks
#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(4) private(ms, mt, alpha, beta)
#endif
    do ife = 1, n_batch_elms
      do kind = 1, n_kind
        do c = 1, n_var
          do r = 1, n_var
            if (kind > n_kind_used) then
              if (mp == 1) filled(r, c, kind, ife) = .false.
              cycle
            end if
            used(:, :, r, c, kind, ife) = .false.
            do mt = 1, n_gauss
              do ms = 1, n_gauss
                do alpha = 1, n_ref
                  do beta = 1, n_ref
                    if (coef(beta, alpha, ms + n_gauss*(mt-1), r, c, kind, ife) /= 0.d0) then
                      used(alpha, 1, r, c, kind, ife) = .true.
                      used(beta,  2, r, c, kind, ife) = .true.
                    end if
                  end do
                end do
              end do
            end do
            if (mp == 1) then
              filled(r, c, kind, ife) = any(used(:, 2, r, c, kind, ife))
            else
              filled(r, c, kind, ife) = filled(r, c, kind, ife) .or. any(used(:, 2, r, c, kind, ife))
            end if
          end do
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif

#ifdef USE_GPU
    ! --- Matrix, device: one thread per row (a, r) of a block, the 16 columns accumulated in registers
    !$omp target teams distribute parallel do collapse(5) &
    !$omp   private(t, acc, sa, val, row, col, ms, mt, alpha, beta, ia, ib, b, n_alpha, n_beta, alphas, betas)
    do ife = 1, n_batch_elms
      do kind = 1, n_kind_used
        do c = 1, n_var
          do r = 1, n_var
            do a = 1, n_basis

              call used_lists(used(:, :, r, c, kind, ife), n_alpha, alphas, n_beta, betas)
              acc(:) = 0.d0
              do mt = 1, n_gauss
                do ms = 1, n_gauss
                  do ib = 1, n_beta
                    beta = betas(ib)
                    t(beta) = 0.d0
                    do ia = 1, n_alpha
                      alpha = alphas(ia)
                      t(beta) = t(beta) + href(alpha, a, ms, mt) * coef(beta, alpha, ms + n_gauss*(mt-1), r, c, kind, ife)
                    end do
                  end do
                  do ib = 1, n_beta
                    beta = betas(ib)
                    do b = 1, n_basis
                      acc(b) = acc(b) + t(beta) * wref(b, beta, ms, mt)
                    end do
                  end do
                end do
              end do

              sa  = basis_size(a, ife)
              row = n_var*(a-1) + r
              do b = 1, n_basis
                col = n_var*(b-1) + c
                val = sa * basis_size(b, ife) * acc(b)
                ELM_plane(mp, row, col, kind, ife) = val
              end do

            end do
          end do
        end do
      end do
    end do
    !$omp end target teams distribute parallel do
#else
    ! --- Matrix, host: one block at a time, the innermost loops over the test functions a (SIMD)
    do ife = 1, n_batch_elms
      do kind = 1, n_kind_used
        do c = 1, n_var
          do r = 1, n_var

            call used_lists(used(:, :, r, c, kind, ife), n_alpha, alphas, n_beta, betas)
            block_acc(:,:) = 0.d0
            do mt = 1, n_gauss
              do ms = 1, n_gauss
                do ib = 1, n_beta
                  beta = betas(ib)
                  ta(:, beta) = 0.d0
                  do ia = 1, n_alpha
                    alpha = alphas(ia)
                    do a = 1, n_basis
                      ta(a, beta) = ta(a, beta) + href(alpha, a, ms, mt) * coef(beta, alpha, ms + n_gauss*(mt-1), r, c, kind, ife)
                    end do
                  end do
                end do
                do b = 1, n_basis
                  do ib = 1, n_beta
                    beta = betas(ib)
                    do a = 1, n_basis
                      block_acc(a, b) = block_acc(a, b) + ta(a, beta) * wref(b, beta, ms, mt)
                    end do
                  end do
                end do
              end do
            end do

            do b = 1, n_basis
              col = n_var*(b-1) + c
              do a = 1, n_basis
                row = n_var*(a-1) + r
                ELM_plane(mp, row, col, kind, ife) = basis_size(a, ife) * basis_size(b, ife) * block_acc(a, b)
              end do
            end do

          end do
        end do
      end do
    end do
#endif

    ! --- Right-hand side
#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(4) private(val, ms, mt, alpha)
#endif
    do ife = 1, n_batch_elms
      do kind = 1, n_kind_rhs
        do r = 1, n_var
          do a = 1, n_basis
            val = 0.d0
            do mt = 1, n_gauss
              do ms = 1, n_gauss
                do alpha = 1, n_ref
                  val = val + wref(a, alpha, ms, mt) * coef_rhs(alpha, ms, mt, r, kind, ife)
                end do
              end do
            end do
            RHS_plane(mp, n_var*(a-1) + r, kind, ife) = basis_size(a, ife) * val
          end do
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif

#ifdef USE_GPU
    !$omp end target data
#endif

  end subroutine contract_plane


  !> In-place discrete Fourier transform of the plane series of the filled blocks and of the right-hand
  !! sides of a batch: X_l = sum_p f(p+1) exp(-2 pi i l p / n_plane), l = 0 .. min(n_tor-1, n_plane/2),
  !! stored half-complex (h(1) = X_0, h(2l) = Re X_l, h(2l+1) = Im X_l); the entries after these are left
  !! undefined.
  subroutine toroidal_dft(n_batch_elms, max_batch_size, filled, ELM_plane, RHS_plane)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    implicit none

    integer, parameter :: nb     = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix
    integer, parameter :: l_max  = min(n_tor-1, n_plane/2)        !< highest frequency used
    integer, parameter :: n_slot = min(n_plane, 2*l_max+1)        !< half-complex entries written
    real*8,  parameter :: two_pi = 6.28318530717958647692528677d0

    integer, intent(in)    :: n_batch_elms, max_batch_size
    logical, intent(in)    :: filled   (n_var, n_var, n_kind, max_batch_size)
    real*8,  intent(inout) :: ELM_plane(n_plane, nb, nb, n_kind, max_batch_size)
    real*8,  intent(inout) :: RHS_plane(n_plane, nb, n_kind_rhs, max_batch_size)

    real*8  :: W(n_plane, n_slot)   !< W(p, s): weight of plane p in the half-complex entry s
    integer :: ife, i, j, r, c, p, l, q, kind

    W(:, 1) = 1.d0
    do l = 1, l_max
      do p = 1, n_plane
        q = mod(l*(p-1), n_plane)
        W(p, 2*l) = cos(two_pi*dble(q)/dble(n_plane))
        if (2*l < n_plane) W(p, 2*l+1) = -sin(two_pi*dble(q)/dble(n_plane))
      end do
    end do

#ifdef USE_GPU
    !$omp target data map(to: W)
    !$omp target teams distribute parallel do collapse(3) private(r, c, kind)
#endif
    do ife = 1, n_batch_elms
      do j = 1, nb
        do i = 1, nb
          r = mod(i-1, n_var) + 1
          c = mod(j-1, n_var) + 1
          do kind = 1, n_kind
            if (filled(r, c, kind, ife)) call dft_series(ELM_plane(1, i, j, kind, ife), W, n_slot)
          end do
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
    !$omp target teams distribute parallel do collapse(2) private(kind)
#endif
    do ife = 1, n_batch_elms
      do i = 1, nb
        do kind = 1, n_kind_rhs
          call dft_series(RHS_plane(1, i, kind, ife), W, n_slot)
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
    !$omp end target data
#endif

  end subroutine toroidal_dft


  !> Half-complex DFT of one series in place (see toroidal_dft): h(s) = sum_p W(p, s) h(p), s = 1..n_slot
  subroutine dft_series(h, W, n_slot)
#include "mod_parameters.h"
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    integer, intent(in)    :: n_slot
    real*8,  intent(inout) :: h(n_plane)
    real*8,  intent(in)    :: W(n_plane, n_slot)

    real*8  :: f(n_plane), x
    integer :: s, p

    f(:) = h(:)
    do s = 1, n_slot
      x = 0.d0
      do p = 1, n_plane
        x = x + W(p, s) * f(p)
      end do
      h(s) = x
    end do
  end subroutine dft_series


  !> Re and Im of the Fourier coefficient X_l, 0 <= l <= n_plane/2, of a half-complex series
  subroutine fourier_coef(h, l, cr, ci)
#include "mod_parameters.h"
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    real*8,  intent(in)  :: h(n_plane)
    integer, intent(in)  :: l
    real*8,  intent(out) :: cr, ci

    if (l == 0) then
      cr = h(1)
      ci = 0.d0
    else
      cr = h(2*l)
      ci = 0.d0
      if (2*l < n_plane) ci = h(2*l+1)
    end if
  end subroutine fourier_coef


  !> Toroidal mode number of every harmonic pair k = 1..(n_tor+1)/2 (n = 0, then the (cos, sin) pairs)
  subroutine harmonic_mode_numbers(fmode)
#include "mod_parameters.h"
    use phys_module, only: mode
    implicit none
    real*8, intent(out) :: fmode((n_tor+1)/2)
    integer :: k

    do k = 1, (n_tor+1)/2
      fmode(k) = dble(mode(max(2*(k-1), 1)))
    end do
  end subroutine harmonic_mode_numbers


  !> Projection onto the toroidal harmonics of the plane-matrix entry (i, j) of batch element ife (after
  !! toroidal_dft): blk(k, m), the element-matrix entry of test harmonic k and trial harmonic m; zero without
  !! a filled kind.
  subroutine plane_entry_block(i, j, ife, max_batch_size, filled, ELM_plane, fmode, blk)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    integer, parameter :: nb = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix

    integer, intent(in)  :: i, j, ife, max_batch_size
    logical, intent(in)  :: filled   (n_var, n_var, n_kind, max_batch_size)
    real*8,  intent(in)  :: ELM_plane(n_plane, nb, nb, n_kind, max_batch_size)
    real*8,  intent(in)  :: fmode((n_tor+1)/2)
    real*8,  intent(out) :: blk(n_tor, n_tor)

    integer :: r, c, kind

    r = mod(i-1, n_var) + 1
    c = mod(j-1, n_var) + 1
    blk(:, :) = 0.d0
    do kind = 1, n_kind
      if (filled(r, c, kind, ife)) call add_harmonic_terms(kind, ELM_plane(1, i, j, kind, ife), fmode, blk)
    end do
    blk(:, :) = 0.5d0 * blk(:, :)
  end subroutine plane_entry_block


  !> Projection onto the toroidal harmonics of the right-hand side entry i of batch element ife (after
  !! toroidal_dft): rhs(k) for the harmonic k
  subroutine plane_entry_rhs(i, ife, max_batch_size, RHS_plane, fmode, rhs)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    integer, parameter :: nb = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix

    integer, intent(in)  :: i, ife, max_batch_size
    real*8,  intent(in)  :: RHS_plane(n_plane, nb, n_kind_rhs, max_batch_size)
    real*8,  intent(in)  :: fmode((n_tor+1)/2)
    real*8,  intent(out) :: rhs(n_tor)

    real*8  :: cr, ci
    integer :: k

    call fourier_coef(RHS_plane(1, i, kind_rhs_p, ife), 0, cr, ci)
    rhs(1) = cr
    do k = 2, (n_tor+1)/2
      rhs(2*(k-1))   = 0.d0
      rhs(2*(k-1)+1) = 0.d0
      if (k-1 > n_plane/2) cycle      ! (not resolved by the planes)
      ! (cos -> Re X, sin -> -Im X; with the test function differentiated: n Im X, n Re X)
      call fourier_coef(RHS_plane(1, i, kind_rhs_p, ife), k-1, cr, ci)
      rhs(2*(k-1))   =   cr
      rhs(2*(k-1)+1) = - ci
      call fourier_coef(RHS_plane(1, i, kind_rhs_k, ife), k-1, cr, ci)
      rhs(2*(k-1))   = rhs(2*(k-1))   + ci * fmode(k)
      rhs(2*(k-1)+1) = rhs(2*(k-1)+1) + cr * fmode(k)
    end do
  end subroutine plane_entry_rhs


  !> Adds twice the terms of one kind of a plane-matrix entry, with the Fourier coefficients h, to its
  !! harmonic block blk(test harmonic, trial harmonic). The test pair k and the trial pair m couple through
  !! X_l+ and X_l- (l+- = (k-1) +- (m-1), X_-l = conj X_l): Im X on the cos-cos and sin-sin entries for the
  !! kinds with one toroidal derivative, Re X for the others, with the signs sgn and the mode-number factors
  !! of the kind. n = 0 has no sine partner; frequencies above n_plane/2 are not resolved and dropped.
  subroutine add_harmonic_terms(kind, h, fmode, blk)
#include "mod_parameters.h"
    implicit none
#ifdef USE_GPU
    !$omp declare target
#endif
    integer, parameter :: kh = (n_tor+1)/2

    integer, intent(in)    :: kind
    real*8,  intent(in)    :: h(n_plane), fmode(kh)
    real*8,  intent(inout) :: blk(n_tor, n_tor)

    ! Sign of every contribution, per kind (column): (cc, sc, cs, ss) for l+, then the same for l-.
    real*8, parameter :: sgn(8, n_kind) = reshape( (/                    &
         1.d0, -1.d0, -1.d0, -1.d0,    1.d0, -1.d0,  1.d0,  1.d0,        &  ! p
         1.d0,  1.d0,  1.d0, -1.d0,   -1.d0, -1.d0,  1.d0, -1.d0,        &  ! n
         1.d0,  1.d0,  1.d0, -1.d0,    1.d0,  1.d0, -1.d0,  1.d0,        &  ! k
        -1.d0,  1.d0,  1.d0,  1.d0,    1.d0, -1.d0,  1.d0,  1.d0,        &  ! kn
        -1.d0,  1.d0,  1.d0,  1.d0,   -1.d0,  1.d0, -1.d0, -1.d0  /),    &  ! nn
         (/ 8, n_kind /) )
    logical, parameter :: odd_kind(n_kind) = (/ .false., .true., .true., .false., .false. /)

    real*8  :: fac, r_p, s_p, r_m, s_m, e_p, o_p, e_m, o_m
    integer :: k, m, rk, cm, l_p, l_m

    do m = 1, kh
      cm = max(2*(m-1), 1)
      do k = 1, kh
        rk = max(2*(k-1), 1)

        select case (kind)
        case (kind_p);  fac = 1.d0
        case (kind_n);  fac = fmode(m)
        case (kind_k);  fac = fmode(k)
        case (kind_kn); fac = fmode(k)*fmode(m)
        case default;   fac = fmode(m)*fmode(m)
        end select
        if (fac == 0.d0) cycle

        ! X_l for l+ >= 0 and l- (Im X carries the sign of l-, + for l- = 0)
        l_p = (k-1) + (m-1)
        l_m = (k-1) - (m-1)
        r_p = 0.d0; s_p = 0.d0; r_m = 0.d0; s_m = 0.d0
        if (l_p <= n_plane/2) call fourier_coef(h, l_p, r_p, s_p)
        if (abs(l_m) <= n_plane/2) then
          call fourier_coef(h, abs(l_m), r_m, s_m)
          s_m = sign(1.d0, dble(l_m)) * s_m
        end if
        if (odd_kind(kind)) then
          e_p = s_p; o_p = r_p; e_m = s_m; o_m = r_m
        else
          e_p = r_p; o_p = s_p; e_m = r_m; o_m = s_m
        end if

        blk(rk, cm) = blk(rk, cm) + fac * (sgn(1,kind)*e_p + sgn(5,kind)*e_m)
        if (k > 1) &
          blk(rk+1, cm  ) = blk(rk+1, cm  ) + fac * (sgn(2,kind)*o_p + sgn(6,kind)*o_m)
        if (m > 1) &
          blk(rk,   cm+1) = blk(rk,   cm+1) + fac * (sgn(3,kind)*o_p + sgn(7,kind)*o_m)
        if (k > 1 .and. m > 1) &
          blk(rk+1, cm+1) = blk(rk+1, cm+1) + fac * (sgn(4,kind)*e_p + sgn(8,kind)*e_m)
      end do
    end do
  end subroutine add_harmonic_terms

end module mod_elt_matrix_contract
