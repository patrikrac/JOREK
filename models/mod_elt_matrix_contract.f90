!> The model-independent parts of the element matrix construction of the fluid models 199 and 600
!! (host and device path): Gauss-point data, element matrices from the weak-form coefficients at the
!! Gauss points, projection onto the toroidal harmonics.
!!
!! At a Gauss point q and on a toroidal plane, every entry of the linearised weak form is linear in the
!! test function and linear in the trial function. In the poloidal plane both enter only through their
!! six reference values (the physical derivatives d/dR, d2/dRdZ, ... are combinations of these with the
!! element geometry at q):
!!   ref_g = 1: H,  ref_s = 2: H_s,  ref_t = 3: H_t,  ref_ss = 4: H_ss,  ref_st = 5: H_st,  ref_tt = 6: H_tt
!! In the toroidal direction they enter only through the kind of the term:
!!   1 (p)  no toroidal derivative                    -> ELM_p
!!   2 (n)  d/dphi on the trial function              -> ELM_n
!!   3 (k)  d/dphi on the test function               -> ELM_k
!!   4 (kn) d/dphi on both                            -> ELM_kn
!!   5 (nn) d2/dphi2 on the trial function            -> ELM_pnn
!! and for the right-hand side 1 (p) -> RHS_p, 2 (k) -> RHS_k.
!!
!! A model therefore only provides, at every Gauss point q of every element and plane, the coefficients
!!   coef(beta, alpha, q, r, c, kind)   trial reference value beta, test reference value alpha,
!!                                      equation r, variable c (the block of (r, c, kind) is contiguous)
!!   coef_rhs(alpha, q, r, kind)
!! It obtains them by evaluating its weak form with unit reference values (6 test x 6 trial evaluations
!! per point, instead of one per pair of the 16 x 16 basis functions of an element). This module
!!  - contracts them with the basis functions into the element matrices of a plane:
!!      ELM_kind(mp, (a,r), (b,c)) = s_a s_b sum_q w_q sum_{alpha,beta} H_alpha(a,q) coef(beta,alpha,q,r,c,kind) H_beta(b,q)
!!    (a, b: basis functions (vertex, degree) of the element, s_a: their element size factors, w_q: Gauss
!!    weights; rows and columns are ordered as in ELM: index n_var*(a-1) + r),
!!  - projects the plane matrices onto a range of toroidal harmonics directly, for the cases without
!!    the FFT projection (few harmonics, or the harmonic matrices of the preconditioner).
!!
!! All routines work on a batch of elements: on the device the batch of a GPU group, on the host one
!! element per OpenMP thread.
module mod_elt_matrix_contract
  implicit none
  private

  integer, parameter, public :: n_ref      = 6   !< reference values of a basis function at a point
  integer, parameter, public :: ref_g      = 1   !< H
  integer, parameter, public :: ref_s      = 2   !< dH/ds
  integer, parameter, public :: ref_t      = 3   !< dH/dt
  integer, parameter, public :: ref_ss     = 4   !< d2H/ds2
  integer, parameter, public :: ref_st     = 5   !< d2H/dsdt
  integer, parameter, public :: ref_tt     = 6   !< d2H/dt2
  integer, parameter, public :: n_kind     = 5   !< toroidal kinds of matrix terms (p, n, k, kn, nn)
  integer, parameter, public :: n_kind_rhs = 2   !< toroidal kinds of right-hand-side terms (p, k)

  public :: gauss_point_data, contract_plane, project_harmonics

contains

  !> Reference values (H, H_s, H_t, H_ss, H_st, H_tt) of basis function a = n_degrees*(vertex-1) + degree
  !! at the Gauss point (ms, mt).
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


  !> The reference values a coefficient block uses (see contract_plane), as lists: alphas(1:n_alpha) of
  !! the test function, betas(1:n_beta) of the trial function. n_beta = 0 for an empty block.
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


  !> Gauss-point data of a batch of elements (device: a GPU group; host: one element):
  !!  - basis_size(a, ife): element size factor of basis function a = n_degrees*(vertex-1) + degree,
  !!  - h_e(ife): element length (for shock capturing),
  !!  - x_*, y_*: R and Z and their derivatives (s, t, ss, st, tt),
  !!  - on every toroidal plane mp, for every variable: eq_g, eq_s, eq_t, eq_p (d/dphi), eq_ss, eq_st,
  !!    eq_tt, eq_spp, eq_tpp (d3/ds dphi2, d3/dt dphi2); the time increments delta_g, delta_s, delta_t
  !!    (scaled to the current time step); the n_aux auxiliary (kinetic coupling) fields eq_aux_g, _s,
  !!    _t, _p.
  !! Every output entry is written once.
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
    real*8,  intent(out), dimension(n_plane, n_aux, n_gauss, n_gauss, n_batch_elms)   :: eq_aux_g, eq_aux_s, &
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


  !> Element matrices and right-hand sides of the toroidal plane mp from the coefficients at the Gauss
  !! points (see the module description). Writes every entry of plane mp of the kinds 1..n_kind_used
  !! (ELM_pnn is not touched for n_kind_used = 4) and of RHS_p, RHS_k.
  !! The coefficients of a block (r, c, kind) are contiguous. A first pass finds the reference values
  !! each block uses; the sums below run over these only (empty blocks cost nothing). Per block and
  !! Gauss point q the test functions are applied first,
  !!   t(a, beta) = sum_alpha H_alpha(a,q) coef(beta, alpha, q),
  !! then w_q t(a, beta) H_beta(b,q) is added to entry (a, b). The loop order differs between the
  !! targets: on the device one thread per row (a, r) with the 16 columns in registers, on the host one
  !! block at a time with the innermost loop over a (vectorised; the device order was 4-8x slower on
  !! the host with ifx -O2 -xHost).
  subroutine contract_plane(mp, n_batch_elms, max_batch_size, n_kind_used, basis_size, coef, coef_rhs, &
                            ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, RHS_p, RHS_k)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    use gauss,          only: n_gauss, wgauss
    implicit none

    integer, parameter :: n_basis = n_vertex_max*n_degrees   !< basis functions of an element
    integer, parameter :: nb      = n_basis*n_var            !< rows of a plane matrix

    integer, intent(in)    :: mp, n_batch_elms, max_batch_size
    integer, intent(in)    :: n_kind_used                    !< 5, or 4 for models without d2/dphi2 terms
    real*8,  intent(in)    :: basis_size(n_basis, n_batch_elms)  !< element size factor of each basis function
    real*8,  intent(in)    :: coef    (n_ref, n_ref, n_gauss, n_gauss, n_var, n_var, n_kind, n_batch_elms)
    real*8,  intent(in)    :: coef_rhs(n_ref, n_gauss, n_gauss, n_var, n_kind_rhs, n_batch_elms)
    real*8,  intent(inout) :: ELM_p  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(inout) :: ELM_n  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(inout) :: ELM_k  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(inout) :: ELM_kn (n_plane, nb, nb, max_batch_size)
    real*8,  intent(inout) :: ELM_pnn(n_plane, nb, nb, max_batch_size)
    real*8,  intent(inout) :: RHS_p  (n_plane, nb, max_batch_size)
    real*8,  intent(inout) :: RHS_k  (n_plane, nb, max_batch_size)

    real*8  :: href(n_ref, n_basis, n_gauss, n_gauss)   !< reference values of the basis functions
    real*8  :: wref(n_basis, n_ref, n_gauss, n_gauss)   !< the same times the Gauss weight, basis index first
    !> Reference values a block (r, c, kind) of an element uses: (alpha, 1) test, (beta, 2) trial function.
    !! A model fills only a minority of the blocks, and most of those only use a few reference values
    !! (a mass term only H with H); the sums run over the used ones.
    logical, allocatable :: used(:,:,:,:,:,:)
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

    ! --- Used reference values of every block
#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(4) private(ms, mt, alpha, beta)
#endif
    do ife = 1, n_batch_elms
      do kind = 1, n_kind_used
        do c = 1, n_var
          do r = 1, n_var
            used(:, :, r, c, kind, ife) = .false.
            do mt = 1, n_gauss
              do ms = 1, n_gauss
                do alpha = 1, n_ref
                  do beta = 1, n_ref
                    if (coef(beta, alpha, ms, mt, r, c, kind, ife) /= 0.d0) then
                      used(alpha, 1, r, c, kind, ife) = .true.
                      used(beta,  2, r, c, kind, ife) = .true.
                    end if
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif

    ! --- Matrix. The same sums, in the loop order that suits the target:
#ifdef USE_GPU
    ! --- device: one thread per row (a, r) of a block, the 16 columns accumulated in registers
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
                      t(beta) = t(beta) + href(alpha, a, ms, mt) * coef(beta, alpha, ms, mt, r, c, kind, ife)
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
                select case (kind)
                case (1); ELM_p  (mp, row, col, ife) = val
                case (2); ELM_n  (mp, row, col, ife) = val
                case (3); ELM_k  (mp, row, col, ife) = val
                case (4); ELM_kn (mp, row, col, ife) = val
                case (5); ELM_pnn(mp, row, col, ife) = val
                end select
              end do

            end do
          end do
        end do
      end do
    end do
    !$omp end target teams distribute parallel do
#else
    ! --- host: one block at a time, the innermost loops over the test functions a (SIMD)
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
                      ta(a, beta) = ta(a, beta) + href(alpha, a, ms, mt) * coef(beta, alpha, ms, mt, r, c, kind, ife)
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
                val = basis_size(a, ife) * basis_size(b, ife) * block_acc(a, b)
                select case (kind)
                case (1); ELM_p  (mp, row, col, ife) = val
                case (2); ELM_n  (mp, row, col, ife) = val
                case (3); ELM_k  (mp, row, col, ife) = val
                case (4); ELM_kn (mp, row, col, ife) = val
                case (5); ELM_pnn(mp, row, col, ife) = val
                end select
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
            val = basis_size(a, ife) * val
            if (kind == 1) then
              RHS_p(mp, n_var*(a-1) + r, ife) = val
            else
              RHS_k(mp, n_var*(a-1) + r, ife) = val
            end if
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


  !> Projection of the plane matrices onto the toroidal harmonics i_tor_min..i_tor_max by summation
  !! over the planes (instead of the FFT projection): with the toroidal basis functions HZ(n, mp) and
  !! their derivatives,
  !!   ELM((row,m), (col,n)) = sum_mp  ELM_p  HZ(m)   HZ(n)   + ELM_n  HZ(m)   HZ_p(n) + ELM_k HZ_p(m) HZ(n)
  !!                                 + ELM_kn HZ_p(m) HZ_p(n) + ELM_pnn HZ(m) HZ_pp(n)
  !!   RHS(row,m)          = sum_mp  RHS_p HZ(m) + RHS_k HZ_p(m)
  !! Rows and columns are ordered as in the element matrix of the harmonic range:
  !! index n_tor_local*(row-1) + m - i_tor_min + 1. Writes every entry of that range.
  subroutine project_harmonics(n_batch_elms, max_batch_size, i_tor_min, i_tor_max, n_kind_used, &
                               ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, RHS_p, RHS_k, ELM, RHS)
#include "mod_parameters.h"
    use mod_parameters,    only: n_var
    use basis_at_gaussian, only: HZ, HZ_p, HZ_pp
    implicit none

    integer, parameter :: nb = n_vertex_max*n_degrees*n_var   !< rows of a plane matrix

    integer, intent(in)    :: n_batch_elms, max_batch_size, i_tor_min, i_tor_max, n_kind_used
    real*8,  intent(in)    :: ELM_p  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(in)    :: ELM_n  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(in)    :: ELM_k  (n_plane, nb, nb, max_batch_size)
    real*8,  intent(in)    :: ELM_kn (n_plane, nb, nb, max_batch_size)
    real*8,  intent(in)    :: ELM_pnn(n_plane, nb, nb, max_batch_size)
    real*8,  intent(in)    :: RHS_p  (n_plane, nb, max_batch_size)
    real*8,  intent(in)    :: RHS_k  (n_plane, nb, max_batch_size)
    real*8,  intent(inout) :: ELM(n_tor*nb, n_tor*nb, max_batch_size)
    real*8,  intent(inout) :: RHS(n_tor*nb, max_batch_size)

    integer :: ife, row, col, m, n, mp, n_tor_local
    real*8  :: val

    n_tor_local = i_tor_max - i_tor_min + 1

#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(3) private(m, n, mp, val)
#endif
    do ife = 1, n_batch_elms
      do col = 1, nb
        do row = 1, nb
          do n = i_tor_min, i_tor_max
            do m = i_tor_min, i_tor_max
              val = 0.d0
              do mp = 1, n_plane
                val = val + ELM_p (mp, row, col, ife) * HZ  (m, mp) * HZ  (n, mp) &
                          + ELM_n (mp, row, col, ife) * HZ  (m, mp) * HZ_p(n, mp) &
                          + ELM_k (mp, row, col, ife) * HZ_p(m, mp) * HZ  (n, mp) &
                          + ELM_kn(mp, row, col, ife) * HZ_p(m, mp) * HZ_p(n, mp)
                if (n_kind_used == 5) val = val + ELM_pnn(mp, row, col, ife) * HZ(m, mp) * HZ_pp(n, mp)
              end do
              ELM(n_tor_local*(row-1) + m-i_tor_min+1, n_tor_local*(col-1) + n-i_tor_min+1, ife) = val
            end do
          end do
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif

#ifdef USE_GPU
    !$omp target teams distribute parallel do collapse(2) private(m, mp, val)
#endif
    do ife = 1, n_batch_elms
      do row = 1, nb
        do m = i_tor_min, i_tor_max
          val = 0.d0
          do mp = 1, n_plane
            val = val + RHS_p(mp, row, ife) * HZ(m, mp) + RHS_k(mp, row, ife) * HZ_p(m, mp)
          end do
          RHS(n_tor_local*(row-1) + m-i_tor_min+1, ife) = val
        end do
      end do
    end do
#ifdef USE_GPU
    !$omp end target teams distribute parallel do
#endif

  end subroutine project_harmonics

end module mod_elt_matrix_contract
