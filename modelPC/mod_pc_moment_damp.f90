!> The resistive damping of the moment form of vs_lumped's line bending
!! (mod_petsc_pc_vs, -vs_bending moments -vs_moment_damp lin; the reference
!! is studies/vs_moment/resistive/rmo.py, form "damp lin k"): the
!! element-local part that the models' element routines pc_elt_matrix_moments
!! (model199, model600) share. They pass the geometry and the basis at the
!! Gauss points and, per toroidal plane, the coefficients of -B_13; the model
!! decides eta_T and eta_num_T.
!!
!! On an element, Y holds the 8 functions y_(k,j) = l_k(s) q_j(t): l_k the
!! cubic Lagrange functions of the 4 Gauss points across the flux surfaces, q
!! = 1 and xi^3 along them (xi = 2 t - 1). The moment form of an element is
!! the pairing of the moments F of beta(w) against Y (row (k, j): g_k
!! int beta(w)(s_k, t) q_j(t) dt) through the 8 x 8 weight
!!   W = T S^-1 T,   S = Gamma + (K + Q) / opz,   T = diag(1, (weight / 7)^1/2) per k,
!! Gamma the Gram matrix of Y with the weight J / R (with xi^3's coupling to
!! 1 and the change of J / R along t), and, with the functions of "lin"
!! (rmo.RCase.local_blocks): y~_(k,1) = l_k(s), y~_(k,2) = c_k l_k(s) xi, c_k^2
!! = int (J / R) xi^6 dt / int (J / R) xi^2 dt at s_k (the norm of y_(k,2)),
!!   K(a, b) = theta dt int eta_T grad y~_a . grad y~_b / R           (K_eta of y~)
!!   Q(a, b) = (K_e M_e^-1 K1_e)(y~_a, y~_b)                           (hyper-resistive)
!! with the element matrices K_e = (grad v, grad w / R), M_e = (v, w / R), K1_e
!! = theta dt (eta_num_T grad v, grad w) of the 16 functions of the element.
!! S is the element-local model of the resistive operator B_33 - B_31 B_11^-1
!! B_13 = M + (K M^-1 (-B_13)) / opz of vs_lumped's notation; without
!! resistivity S = Gamma and W is the L2 projection on Y (weight 7) or its
!! weighted form. The 4 x 4 Gauss rule of the element (n_gauss 4) is the rule
!! of every integral above.
module mod_pc_moment_damp

  use mod_parameters, only: n_vertex_max, n_degrees
  use gauss,          only: n_gauss, xgauss, wgauss

  implicit none
  private

  !> -vs_moment_damp: none (the ideal moment form), axis (the resistive axis
  !! block alone), lin (the axis block and the damped moments)
  integer, parameter, public :: MD_NONE = 0, MD_AXIS = 1, MD_LIN = 2
  integer, parameter :: NF = n_vertex_max * n_degrees
  !> the functions of Y in an element
  integer, parameter, public :: MD_NY = 2 * n_gauss

  !> one element's pieces of S that do not depend on the plane
  type, public :: md_elem_t
    real*8  :: gam(MD_NY, MD_NY)                       !< Gamma
    real*8  :: gx(MD_NY, n_gauss, n_gauss), gy(MD_NY, n_gauss, n_gauss)   !< grad y~ at the Gauss points
    real*8  :: wq(n_gauss, n_gauss)                    !< rule weight times xjac
    real*8  :: rinv(n_gauss, n_gauss)                  !< 1 / R
    logical :: hyp = .false.                           !< with Q
    real*8  :: fx(NF, n_gauss, n_gauss), fy(NF, n_gauss, n_gauss)     !< grad of the element's functions (hyp)
    real*8  :: mch(NF, NF), msc(NF)                    !< Cholesky factor of the scaled M_e and its scale (hyp)
    real*8  :: h(MD_NY, NF)                            !< (grad y~_a, grad v_i / R) (hyp)
  end type md_elem_t

  public :: md_setup, md_weight

contains

  !> The Lagrange functions of the Gauss points and their derivatives at the
  !! points: dl(m, k) = l_k'(s_m).
  subroutine md_lagrange_d(dl)
    real*8, intent(out) :: dl(n_gauss, n_gauss)
    real*8  :: wb(n_gauss)
    integer :: k, l, m
    do k = 1, n_gauss
      wb(k) = 1.d0
      do l = 1, n_gauss
        if (l /= k) wb(k) = wb(k) * (xgauss(k) - xgauss(l))
      enddo
      wb(k) = 1.d0 / wb(k)
    enddo
    dl = 0.d0
    do m = 1, n_gauss
      do k = 1, n_gauss
        if (k /= m) dl(m, k) = wb(k) / wb(m) / (xgauss(m) - xgauss(k))
      enddo
      dl(m, m) = -sum(dl(m, :))
    enddo
  end subroutine md_lagrange_d

  !> The plane-independent pieces of one element: Gamma, the gradients of the
  !! damping functions y~, and with hyp the element's M_e (factorised) and
  !! (grad y~, grad v / R). x_g, x_s, x_t, y_s, y_t: R, R_s, R_t, Z_s, Z_t at the
  !! Gauss points (s, t); f_v, f_s, f_t: the element's 16 functions (with
  !! their size factors) and their s, t derivatives there. info /= 0: M_e is
  !! not positive definite (an element with a collapsed edge).
  subroutine md_setup(md, x_g, x_s, x_t, y_s, y_t, f_v, f_s, f_t, hyp, info)
    type(md_elem_t), intent(out) :: md
    real*8,  intent(in)  :: x_g(n_gauss, n_gauss), x_s(n_gauss, n_gauss), x_t(n_gauss, n_gauss)
    real*8,  intent(in)  :: y_s(n_gauss, n_gauss), y_t(n_gauss, n_gauss)
    real*8,  intent(in)  :: f_v(NF, n_gauss, n_gauss), f_s(NF, n_gauss, n_gauss), f_t(NF, n_gauss, n_gauss)
    logical, intent(in)  :: hyp
    integer, intent(out) :: info
    external :: dpotrf
    real*8  :: dl(n_gauss, n_gauss), xi(n_gauss), c(n_gauss), m_e(NF, NF)
    real*8  :: xj, w, gl, ds, dt
    integer :: k, ms, mt, a, j, i, q

    info = 0
    call md_lagrange_d(dl)
    do mt = 1, n_gauss
      xi(mt) = 2.d0 * xgauss(mt) - 1.d0
    enddo
    ! Gamma: block diagonal in k (l_k(s_m) = delta_km), the 2 x 2 Gram matrix of 1 and xi^3 along t
    md%gam = 0.d0
    do k = 1, n_gauss
      gl = 0.d0
      a = 2 * k - 1
      do mt = 1, n_gauss
        xj = x_s(k,mt) * y_t(k,mt) - x_t(k,mt) * y_s(k,mt)
        w  = wgauss(k) * wgauss(mt) * xj / x_g(k,mt)
        md%gam(a, a)         = md%gam(a, a)         + w
        md%gam(a, a + 1)     = md%gam(a, a + 1)     + w * xi(mt)**3
        md%gam(a + 1, a + 1) = md%gam(a + 1, a + 1) + w * xi(mt)**6
        gl = gl + w * xi(mt)**2
      enddo
      md%gam(a + 1, a) = md%gam(a, a + 1)
      c(k) = sqrt(md%gam(a + 1, a + 1) / gl)
    enddo
    ! grad y~: y~_(k,1) = l_k(s), y~_(k,2) = c_k l_k(s) xi(t)
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        xj = x_s(ms,mt) * y_t(ms,mt) - x_t(ms,mt) * y_s(ms,mt)
        md%wq(ms,mt)   = wgauss(ms) * wgauss(mt) * xj
        md%rinv(ms,mt) = 1.d0 / x_g(ms,mt)
        do k = 1, n_gauss
          do j = 1, 2
            a = 2 * k - 2 + j
            if (j == 1) then
              ds = dl(ms, k)
              dt = 0.d0
            else
              ds = c(k) * dl(ms, k) * xi(mt)
              dt = 0.d0
              if (ms == k) dt = 2.d0 * c(k)
            endif
            md%gx(a,ms,mt) = (  y_t(ms,mt) * ds - y_s(ms,mt) * dt) / xj
            md%gy(a,ms,mt) = (- x_t(ms,mt) * ds + x_s(ms,mt) * dt) / xj
          enddo
        enddo
      enddo
    enddo
    md%hyp = hyp
    if (.not. hyp) return
    ! the element's functions: gradients, M_e = (v, w / R), h = (grad y~, grad v / R)
    m_e = 0.d0; md%h = 0.d0
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        xj = x_s(ms,mt) * y_t(ms,mt) - x_t(ms,mt) * y_s(ms,mt)
        do q = 1, NF
          md%fx(q,ms,mt) = (  y_t(ms,mt) * f_s(q,ms,mt) - y_s(ms,mt) * f_t(q,ms,mt)) / xj
          md%fy(q,ms,mt) = (- x_t(ms,mt) * f_s(q,ms,mt) + x_s(ms,mt) * f_t(q,ms,mt)) / xj
        enddo
        w = md%wq(ms,mt) * md%rinv(ms,mt)
        do j = 1, NF
          do i = 1, NF
            m_e(i, j) = m_e(i, j) + w * f_v(i,ms,mt) * f_v(j,ms,mt)
          enddo
          do a = 1, MD_NY
            md%h(a, j) = md%h(a, j) + w * (md%gx(a,ms,mt) * md%fx(j,ms,mt) + md%gy(a,ms,mt) * md%fy(j,ms,mt))
          enddo
        enddo
      enddo
    enddo
    ! unit diagonal: the DOF kinds of the element have very different sizes
    do i = 1, NF
      if (.not. (m_e(i, i) > 0.d0)) then
        info = -i
        return
      endif
      md%msc(i) = 1.d0 / sqrt(m_e(i, i))
    enddo
    do j = 1, NF
      do i = 1, NF
        md%mch(i, j) = md%msc(i) * m_e(i, j) * md%msc(j)
      enddo
    enddo
    call dpotrf('L', NF, md%mch, NF, info)
  end subroutine md_setup

  !> The weight W = T S^-1 T of one element on one toroidal plane. ceta, cnum:
  !! theta dt eta_T and theta dt eta_num_T at the Gauss points of the plane
  !! (cnum is read with md%hyp only). info /= 0: S is singular.
  subroutine md_weight(md, ceta, cnum, opz, weight, W, info)
    type(md_elem_t), intent(in)  :: md
    real*8,  intent(in)  :: ceta(n_gauss, n_gauss), cnum(n_gauss, n_gauss), opz, weight
    real*8,  intent(out) :: W(MD_NY, MD_NY)
    integer, intent(out) :: info
    external :: dpotrs, dgesv
    real*8  :: s(MD_NY, MD_NY), g(NF, MD_NY), tq(MD_NY), x(MD_NY, MD_NY), c
    integer :: ipiv(MD_NY), a, b, ms, mt, q

    ! K: theta dt (eta_T grad y~_a, grad y~_b / R)
    s = 0.d0
    do ms = 1, n_gauss
      do mt = 1, n_gauss
        c = md%wq(ms,mt) * ceta(ms,mt) * md%rinv(ms,mt)
        do b = 1, MD_NY
          do a = 1, MD_NY
            s(a, b) = s(a, b) + c * (md%gx(a,ms,mt) * md%gx(b,ms,mt) + md%gy(a,ms,mt) * md%gy(b,ms,mt))
          enddo
        enddo
      enddo
    enddo
    if (md%hyp) then
      ! Q = h M_e^-1 g, g = theta dt (eta_num_T grad v, grad y~)
      g = 0.d0
      do ms = 1, n_gauss
        do mt = 1, n_gauss
          c = md%wq(ms,mt) * cnum(ms,mt)
          do b = 1, MD_NY
            do q = 1, NF
              g(q, b) = g(q, b) + c * (md%fx(q,ms,mt) * md%gx(b,ms,mt) + md%fy(q,ms,mt) * md%gy(b,ms,mt))
            enddo
          enddo
        enddo
      enddo
      do b = 1, MD_NY
        g(:, b) = md%msc * g(:, b)
      enddo
      call dpotrs('L', NF, MD_NY, md%mch, NF, g, NF, info)
      do b = 1, MD_NY
        g(:, b) = md%msc * g(:, b)
      enddo
      s = s + matmul(md%h, g)
    endif
    s = md%gam + s / opz
    do a = 1, MD_NY
      tq(a) = 1.d0
      if (mod(a, 2) == 0) tq(a) = sqrt(weight / 7.d0)
    enddo
    x = 0.d0
    do a = 1, MD_NY
      x(a, a) = tq(a)
    enddo
    call dgesv(MD_NY, MD_NY, s, MD_NY, ipiv, x, MD_NY, info)
    do b = 1, MD_NY
      do a = 1, MD_NY
        W(a, b) = tq(a) * x(a, b)
      enddo
    enddo
  end subroutine md_weight

end module mod_pc_moment_damp
