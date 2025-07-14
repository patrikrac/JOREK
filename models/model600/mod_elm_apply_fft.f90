module mod_elm_apply_fft
    implicit none
    contains
    
    subroutine ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, n_batch_elms, max_batch_size)
    
        ! --- Modules
        use phys_module
#include "mod_parameters.h"
  use mod_parameters    
        use data_structure
        use, intrinsic :: iso_c_binding

        integer :: max_batch_size, n_batch_elms

#define DIM0 n_tor*n_vertex_max*n_degrees*n_var

        real*8, dimension (DIM0,DIM0, max_batch_size)       :: ELM
        real*8, dimension (DIM0, max_batch_size)            :: RHS
    
#define DIM1 n_plane
#define DIM2 n_vertex_max*n_var*n_degrees
        
        real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_p
        real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_n
        real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_k
        real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_kn
        real*8, dimension(DIM1, DIM2, max_batch_size)       :: RHS_p
        real*8, dimension(DIM1, DIM2, max_batch_size)       :: RHS_k
        real*8, dimension(DIM1, DIM2, DIM2, max_batch_size) :: ELM_pnn
        
        integer :: i, j, k, m, index_k, index_m, l, ik, im, index

        integer*8  :: plan
        real*8     :: in_fft(1:n_plane)
        complex*16 :: out_fft(1:n_plane)
        INTEGER    :: FFTW_FORWARD,  FFTW_BACKWARD, FFTW_ESTIMATE
        PARAMETER (FFTW_FORWARD=-1,FFTW_BACKWARD=+1, FFTW_ESTIMATE=64)

        do i=1,n_vertex_max*n_var*n_degrees

            do j=1, n_vertex_max*n_var*n_degrees
          
              in_fft =  ELM_p(1:n_plane,i,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
              
              do k=1,(n_tor+1)/2
          
                index_k = n_tor*(i-1) + max(2*(k-1),1)
          
                do m=1,(n_tor+1)/2
          
                  index_m = n_tor*(j-1) + max(2*(m-1),1)
          
                  l = (k-1) + (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,   1) = ELM(index_k,  index_m,  1)   + real(out_fft(l+1))
                    ELM(index_k+1,index_m,   1) = ELM(index_k+1,index_m,  1)   - imag(out_fft(l+1))
                    ELM(index_k,  index_m+1, 1) = ELM(index_k,  index_m+1,1) - imag(out_fft(l+1))
                    ELM(index_k+1,index_m+1, 1) = ELM(index_k+1,index_m+1,1) - real(out_fft(l+1))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,  1) = ELM(index_k,  index_m, 1)   + real(out_fft(abs(l)+1))
                    ELM(index_k+1,index_m,  1) = ELM(index_k+1,index_m, 1)   + imag(out_fft(abs(l)+1))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + imag(out_fft(abs(l)+1))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - real(out_fft(abs(l)+1))
          
                  endif
          
                  l = (k-1) - (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,  1) = ELM(index_k,  index_m,  1)   + real(out_fft(l+1))
                    ELM(index_k+1,index_m,  1) = ELM(index_k+1,index_m,  1)   - imag(out_fft(l+1))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + imag(out_fft(l+1))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(l+1))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,  1) = ELM(index_k,  index_m,  1)   + real(out_fft(abs(l)+1))
                    ELM(index_k+1,index_m,  1) = ELM(index_k+1,index_m,  1)   + imag(out_fft(abs(l)+1))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) - imag(out_fft(abs(l)+1))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(abs(l)+1))
          
                  endif
          
                enddo
          
              enddo
          
            enddo
          
          enddo
          
          do i=1,n_vertex_max*n_var*n_degrees
          
            do j=1, n_vertex_max*n_var*n_degrees
          
            if (maxval(abs(ELM_n(1:n_plane,i,j,1))) .ne. 0.d0) then
          
              in_fft =  ELM_n(1:n_plane,i,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
          
              do k=1,(n_tor+1)/2
          
                index_k = n_tor*(i-1) + max(2*(k-1),1)
          
                do m=1,(n_tor+1)/2
          
                  im = max(2*(m-1),1)
                  index_m = n_tor*(j-1) + max(2*(m-1),1)
          
                  l = (k-1) + (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m, 1) = ELM(index_k,  index_m,1)   + imag(out_fft(l+1)) * float(mode(im))
                    ELM(index_k+1,index_m, 1) = ELM(index_k+1,index_m,1)   + real(out_fft(l+1)) * float(mode(im))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(l+1)) * float(mode(im))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - imag(out_fft(l+1)) * float(mode(im))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - imag(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + real(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + imag(out_fft(abs(l)+1)) * float(mode(im))
          
                  endif
          
                  l = (k-1) - (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - imag(out_fft(l+1)) * float(mode(im))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   - real(out_fft(l+1)) * float(mode(im))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(l+1)) * float(mode(im))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - imag(out_fft(l+1)) * float(mode(im))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   + imag(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   - real(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(abs(l)+1)) * float(mode(im))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + imag(out_fft(abs(l)+1)) * float(mode(im))
          
                  endif
          
                enddo
          
              enddo
          
            endif
            enddo
          
          enddo
          
          do i=1,n_vertex_max*n_var*n_degrees
          
            do j=1, n_vertex_max*n_var*n_degrees
          
            if (maxval(abs(ELM_k(1:n_plane,i,j,1))) .ne. 0.d0) then
          
              in_fft =  ELM_k(1:n_plane,i,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
              
              do k=1,(n_tor+1)/2
          
                ik      = max(2*(k-1),1)
                index_k = n_tor*(i-1) + max(2*(k-1),1)
          
                do m=1,(n_tor+1)/2
          
                  index_m = n_tor*(j-1) + max(2*(m-1),1)
          
                  l = (k-1) + (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   + imag(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + real(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - imag(out_fft(l+1)) * float(mode(ik))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + real(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + real(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + imag(out_fft(abs(l)+1)) * float(mode(ik))
          
                  endif
          
                  l = (k-1) - (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   + imag(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + real(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) - real(out_fft(l+1)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + imag(out_fft(l+1)) * float(mode(ik))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + real(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) - real(out_fft(abs(l)+1)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - imag(out_fft(abs(l)+1)) * float(mode(ik))
          
                  endif
          
                enddo
          
              enddo
          
            endif
            enddo
          
          enddo
          
          
          do i=1,n_vertex_max*n_var*n_degrees
          
            do j=1, n_vertex_max*n_var*n_degrees
          
            if (maxval(abs(ELM_kn(1:n_plane,i,j,1))) .ne. 0.d0) then
          
              in_fft =  ELM_kn(1:n_plane,i,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
              
              do k=1,(n_tor+1)/2
          
                ik      = max(2*(k-1),1)
                index_k = n_tor*(i-1) + max(2*(k-1),1)
          
                do m=1,(n_tor+1)/2
          
                  im      = max(2*(m-1),1)
                  index_m = n_tor*(j-1) + max(2*(m-1),1)
          
                  l = (k-1) + (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                     ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                     ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   - real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                     ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
          
                  endif
          
                  l = (k-1) - (m-1)
          
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   - imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
          
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
          
                    ELM(index_k,  index_m,1  ) = ELM(index_k,  index_m,1)   + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k+1,index_m,1  ) = ELM(index_k+1,index_m,1)   + imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
          
                  endif
          
                enddo
          
              enddo
          
            endif
            enddo
          
          enddo
          

          do i=1,n_vertex_max*n_var*n_degrees
          
            do j=1, n_vertex_max*n_var*n_degrees
          
            if (maxval(abs(ELM_pnn(1:n_plane,i,j,1))) .ne. 0.d0) then
          
              in_fft =  ELM_pnn(1:n_plane,i,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
              
              do k=1,(n_tor+1)/2
          
                index_k = n_tor*(i-1) + max(2*(k-1),1)
          
                do m=1,(n_tor+1)/2
            
                  im = max(2*(m-1),1)
                  index_m = n_tor*(j-1) + max(2*(m-1),1)
  
                  l = (k-1) + (m-1)

                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                    ELM(index_k,  index_m,   1) = ELM(index_k,  index_m,   1)   - real(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m,   1) = ELM(index_k+1,index_m,   1)   + imag(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k,  index_m+1, 1) = ELM(index_k,  index_m+1, 1) + imag(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m+1, 1) = ELM(index_k+1,index_m+1, 1) + real(out_fft(l+1)) * float(mode(im)**2)
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                    ELM(index_k,  index_m, 1) = ELM(index_k,  index_m, 1)   + real(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m, 1) = ELM(index_k+1,index_m, 1)   - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k,  index_m+1, 1) = ELM(index_k,  index_m+1, 1) - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m+1, 1) = ELM(index_k+1,index_m+1, 1) - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                  endif
  
                  l = (k-1) - (m-1)
  
                  if ( (l .ge. 0) .and. (l .le. n_plane/2) ) then
                    ELM(index_k,  index_m, 1) = ELM(index_k,  index_m, 1)   - real(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m, 1) = ELM(index_k+1,index_m, 1)   + imag(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k,  index_m+1, 1) = ELM(index_k,  index_m+1,1) - imag(out_fft(l+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m+1, 1) = ELM(index_k+1,index_m+1, 1) - real(out_fft(l+1)) * float(mode(im)**2)
                  elseif ( (l .lt. 0) .and. (abs(l) .le. n_plane/2) ) then
                    ELM(index_k,  index_m,1) = ELM(index_k,  index_m, 1)   - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m,1) = ELM(index_k+1,index_m, 1)   - imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k,  index_m+1,1) = ELM(index_k,  index_m+1,1) + imag(out_fft(abs(l)+1)) * float(mode(im)**2)
                    ELM(index_k+1,index_m+1,1) = ELM(index_k+1,index_m+1,1) - real(out_fft(abs(l)+1)) * float(mode(im)**2)
                  endif
          
                enddo
          
              enddo
          
            endif
            enddo
          
          enddo
          
          ELM = 0.5d0 * ELM
          
          do j=1, n_vertex_max*n_var*n_degrees
          
            in_fft = RHS_p(1:n_plane,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
            
            index = n_tor*(j-1) + 1
          
            RHS(index,1) = real(out_fft(1))
          
            do k=2,(n_tor+1)/2
          
              index = n_tor*(j-1) + 2*(k-1)
          
              RHS(index,1)   =   real(out_fft(k))
              RHS(index+1,1) = - imag(out_fft(k))
          
            enddo
          
          enddo
          
          do j=1, n_vertex_max*n_var*n_degrees
          
            in_fft = RHS_k(1:n_plane,j,1)
          
#ifdef USE_FFTW
              call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
              call my_fft(in_fft, out_fft, n_plane)
#endif
          
            index = n_tor*(j-1) + 1
            ik    = 1
          
            RHS(index,1) = RHS(index,1) + imag(out_fft(1)) * float(mode(ik))
          
            do k=2,(n_tor+1)/2
          
              ik    = max(2*(k-1),1)
              index = n_tor*(j-1) + 2*(k-1)
          
              RHS(index,1)   = RHS(index,1)   + imag(out_fft(k)) * float(mode(ik))
              RHS(index+1,1) = RHS(index+1,1) + real(out_fft(k)) * float(mode(ik))
          
            enddo
          
          enddo

    end subroutine ELM_apply_fft

    subroutine my_fft(in_fft,out_fft,n)

        implicit none
              
        real*8     :: in_fft(*)
        complex*16 :: out_fft(*)
        integer    :: n
              
        real*8     :: tmp_fft(2*n+2)
        integer    :: i
              
        tmp_fft(1:n) = in_fft(1:n)
              
        call RFT2(tmp_fft,n,1)
              
        do i=1,n
          out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i))
        enddo
              
        return
    end subroutine my_fft
end module mod_elm_apply_fft