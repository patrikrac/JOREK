!> Toroidal Fourier projection of the element matrices on the device (GPU path of element_matrix_fft).
!!
!! element_matrix_fft integrates, for every element of a batch and every pair (i, j) of poloidal degrees
!! of freedom, the matrix and right-hand-side terms on the n_plane toroidal planes:
!!   ELM_p   - terms without toroidal derivative,
!!   ELM_n   - terms with d/dphi on the unknown (factor n of the trial harmonic),
!!   ELM_k   - terms with d/dphi on the test function (factor n of the test harmonic),
!!   ELM_kn  - terms with d/dphi on both,
!!   ELM_pnn - terms with d2/dphi2 on the unknown (factor n^2 of the trial harmonic),
!!   RHS_p, RHS_k - the same split for the right-hand side.
!! This routine projects them onto the toroidal harmonics (n = 0 and the cos/sin pairs) and writes the
!! (n_tor x n_tor) block of ELM that belongs to (i, j) and the n_tor entries of RHS that belong to j.
!!
!! The coupling rules are those of the host routine mod_elm_apply_fft: for the trial harmonic k and
!! the test harmonic m, the frequencies l = (k-1)+(m-1) and l = (k-1)-(m-1) of the plane series enter,
!! through the discrete Fourier coefficients
!!   X_l = sum_{p=0}^{n_plane-1} f_p exp(-2 pi i l p / n_plane)      (the FFTW r2c convention).
!! Only l <= n_tor-1 is ever needed, so X_l is evaluated directly instead of by an FFT. One thread owns
!! one (element, i, j) block: the transform is fused with the projection, nothing is staged in global
!! memory, no FFT library is involved, and threads never write the same entry.
!!
!! The sine partner of the n = 0 harmonic does not exist; the host routine nevertheless adds terms to
!! the row/column after an n = 0 entry, which cancel exactly. They are skipped here: for n_tor = 1 they
!! would land outside the block.
module mod_elm_apply_fft_gpu

  implicit none

  private
  public :: ELM_apply_fft

contains

#ifdef USE_GPU
  subroutine ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, n_batch_elms, &
                           max_batch_size, with_pnn)
#include "mod_parameters.h"
    use mod_parameters, only: n_var
    use phys_module,    only: mode

    implicit none

    integer, intent(in) :: n_batch_elms     !< elements in this batch
    integer, intent(in) :: max_batch_size   !< leading batch dimension of the buffers
    logical, intent(in) :: with_pnn         !< .false. for models that do not fill ELM_pnn

    integer, parameter :: nb    = n_vertex_max*n_var*n_degrees   !< poloidal dofs of an element
    integer, parameter :: kh    = (n_tor+1)/2                    !< n = 0 plus the (cos, sin) pairs
    integer, parameter :: ldft  = 2*(kh-1)                       !< largest frequency the coupling uses
    integer, parameter :: n_kind = 5

    real*8 :: ELM(n_tor*nb, n_tor*nb, max_batch_size)
    real*8 :: RHS(n_tor*nb, max_batch_size)
    real*8 :: ELM_p  (n_plane, nb, nb, max_batch_size)
    real*8 :: ELM_n  (n_plane, nb, nb, max_batch_size)
    real*8 :: ELM_k  (n_plane, nb, nb, max_batch_size)
    real*8 :: ELM_kn (n_plane, nb, nb, max_batch_size)
    real*8 :: ELM_pnn(n_plane, nb, nb, max_batch_size)
    real*8 :: RHS_p  (n_plane, nb, max_batch_size)
    real*8 :: RHS_k  (n_plane, nb, max_batch_size)

    ! Sign of every contribution, per kind (row) and per entry: (cc, sc, cs, ss) for l = (k-1)+(m-1),
    ! then the same for l = (k-1)-(m-1). c/s = cos/sin component of the test (first) and the trial
    ! (second) harmonic. Kinds with an odd number of toroidal derivatives (n, k) take Im X_l on the
    ! cc/ss entries and Re X_l on the sc/cs entries, the even kinds (p, kn, pnn) the other way round.
    real*8, parameter :: sgn(8, n_kind) = reshape( (/                    &
         1.d0, -1.d0, -1.d0, -1.d0,    1.d0, -1.d0,  1.d0,  1.d0,        &  ! p
         1.d0,  1.d0,  1.d0, -1.d0,   -1.d0, -1.d0,  1.d0, -1.d0,        &  ! n
         1.d0,  1.d0,  1.d0, -1.d0,    1.d0,  1.d0, -1.d0,  1.d0,        &  ! k
        -1.d0,  1.d0,  1.d0,  1.d0,    1.d0, -1.d0,  1.d0,  1.d0,        &  ! kn
        -1.d0,  1.d0,  1.d0,  1.d0,   -1.d0,  1.d0, -1.d0, -1.d0  /),    &  ! pnn
         (/ 8, n_kind /) )
    logical, parameter :: odd_kind(n_kind) = (/ .false., .true., .true., .false., .false. /)

    real*8  :: cos_tab(0:n_plane-1), sin_tab(0:n_plane-1)   !< twiddles cos/sin(2 pi q / n_plane)
    real*8  :: fmode(kh)                                    !< toroidal mode number of harmonic k
    real*8  :: blk(n_tor, n_tor)                            !< (i, j) block, private to the thread
    real*8  :: cr(0:ldft), ci(0:ldft)                       !< Re/Im of X_l of the current series
    real*8  :: fac, r_p, s_p, r_m, s_m, e_p, o_p, e_m, o_m
    integer :: ife, i, j, k, m, l_p, l_m, kind, rk, cm, q, n_kind_used
    logical :: nonzero
    real*8, parameter :: two_pi = 6.28318530717958647692528677d0

    do q = 0, n_plane-1
      cos_tab(q) = cos(two_pi*dble(q)/dble(n_plane))
      sin_tab(q) = sin(two_pi*dble(q)/dble(n_plane))
    end do
    do k = 1, kh
      fmode(k) = dble(mode(max(2*(k-1),1)))
    end do
    n_kind_used = merge(5, 4, with_pnn)

    ! --- Matrix: one thread per (element, i, j)
    !$omp target teams distribute parallel do collapse(3) map(to: cos_tab, sin_tab, fmode) &
    !$omp   private(blk, cr, ci, fac, r_p, s_p, r_m, s_m, e_p, o_p, e_m, o_m, k, m, l_p, l_m, kind, rk, cm, nonzero)
    do ife = 1, n_batch_elms
      do j = 1, nb
        do i = 1, nb

          blk = 0.d0

          do kind = 1, n_kind_used
            select case (kind)
            case (1); call series_dft(ELM_p  (1,i,j,ife), cos_tab, sin_tab, ldft, cr, ci, nonzero)
            case (2); call series_dft(ELM_n  (1,i,j,ife), cos_tab, sin_tab, ldft, cr, ci, nonzero)
            case (3); call series_dft(ELM_k  (1,i,j,ife), cos_tab, sin_tab, ldft, cr, ci, nonzero)
            case (4); call series_dft(ELM_kn (1,i,j,ife), cos_tab, sin_tab, ldft, cr, ci, nonzero)
            case (5); call series_dft(ELM_pnn(1,i,j,ife), cos_tab, sin_tab, ldft, cr, ci, nonzero)
            end select
            if (.not. nonzero) cycle

            do m = 1, kh
              cm = max(2*(m-1),1)
              do k = 1, kh
                rk = max(2*(k-1),1)

                select case (kind)
                case (1); fac = 1.d0
                case (2); fac = fmode(m)
                case (3); fac = fmode(k)
                case (4); fac = fmode(k)*fmode(m)
                case (5); fac = fmode(m)*fmode(m)
                end select
                if (fac == 0.d0) cycle

                ! X_l for l = (k-1)+(m-1) >= 0 and l = (k-1)-(m-1); S carries the sign of l (+ for l = 0)
                l_p = (k-1) + (m-1)
                l_m = (k-1) - (m-1)
                r_p = 0.d0; s_p = 0.d0; r_m = 0.d0; s_m = 0.d0
                if (l_p <= n_plane/2) then
                  r_p = cr(l_p)
                  s_p = ci(l_p)
                end if
                if (abs(l_m) <= n_plane/2) then
                  r_m = cr(abs(l_m))
                  s_m = sign(1.d0, dble(l_m)) * ci(abs(l_m))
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
          end do

          do m = 1, n_tor
            do k = 1, n_tor
              ELM(n_tor*(i-1)+k, n_tor*(j-1)+m, ife) = 0.5d0 * blk(k, m)
            end do
          end do

        end do
      end do
    end do
    !$omp end target teams distribute parallel do

    ! --- Right-hand side: one thread per (element, j)
    !$omp target teams distribute parallel do collapse(2) map(to: cos_tab, sin_tab, fmode) &
    !$omp   private(cr, ci, k, rk, nonzero)
    do ife = 1, n_batch_elms
      do j = 1, nb
        call series_dft(RHS_p(1,j,ife), cos_tab, sin_tab, kh-1, cr, ci, nonzero)
        RHS(n_tor*(j-1)+1, ife) = cr(0)
        do k = 2, kh
          rk = n_tor*(j-1) + 2*(k-1)
          RHS(rk,   ife) =   cr(k-1)
          RHS(rk+1, ife) = - ci(k-1)
        end do
        call series_dft(RHS_k(1,j,ife), cos_tab, sin_tab, kh-1, cr, ci, nonzero)
        if (nonzero) then
          ! (the n = 0 entry gets nothing: its mode number is 0)
          do k = 2, kh
            rk = n_tor*(j-1) + 2*(k-1)
            RHS(rk,   ife) = RHS(rk,   ife) + ci(k-1) * fmode(k)
            RHS(rk+1, ife) = RHS(rk+1, ife) + cr(k-1) * fmode(k)
          end do
        end if
      end do
    end do
    !$omp end target teams distribute parallel do

  end subroutine ELM_apply_fft


  !> Discrete Fourier coefficients X_l, l = 0..lmax, of the n_plane-point series f (FFTW r2c convention).
  !! nonzero is .false. if the series vanishes; cr and ci are then zero.
  subroutine series_dft(f, cos_tab, sin_tab, lmax, cr, ci, nonzero)
#include "mod_parameters.h"
    implicit none
    !$omp declare target
    real*8,  intent(in)  :: f(n_plane)
    real*8,  intent(in)  :: cos_tab(0:n_plane-1), sin_tab(0:n_plane-1)
    integer, intent(in)  :: lmax
    real*8,  intent(out) :: cr(0:lmax), ci(0:lmax)
    logical, intent(out) :: nonzero

    integer :: l, p, q, lm
    real*8  :: sr, si

    nonzero = .false.
    do p = 1, n_plane
      if (f(p) /= 0.d0) nonzero = .true.
    end do
    cr = 0.d0
    ci = 0.d0
    if (.not. nonzero) return

    lm = min(lmax, n_plane/2)
    do l = 0, lm
      sr = 0.d0
      si = 0.d0
      do p = 0, n_plane-1
        q  = mod(l*p, n_plane)
        sr = sr + f(p+1) * cos_tab(q)
        si = si - f(p+1) * sin_tab(q)
      end do
      cr(l) = sr
      ci(l) = si
    end do
  end subroutine series_dft
#endif

end module mod_elm_apply_fft_gpu
