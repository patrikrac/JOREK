module mod_elm_apply_fft_gpu
    implicit none
    contains
#ifdef USE_GPU
    subroutine ELM_apply_fft(RHS, RHS_p, RHS_k, ELM, ELM_p, ELM_n, ELM_k, ELM_kn, ELM_pnn, n_batch_elms, max_batch_size)
    
        ! --- Modules
        use phys_module
#include "mod_parameters.h"
  use mod_parameters    
        use data_structure
#ifdef USE_CUFFT
        use cufft
#endif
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

#ifdef USE_CUFFT
        ! CUFFT parameters
        integer(c_int)   :: cufft_error
        real*8    :: in_fft_cufft(n_plane, max_batch_size*n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees)
        complex*16    :: out_fft_cufft(n_plane/2 + 1, max_batch_size*n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees)
      
        real*8    :: in_fft_cufft_rhs(n_plane, max_batch_size*n_vertex_max*n_var*n_degrees)
        complex*16    :: out_fft_cufft_rhs(n_plane/2 + 1, max_batch_size*n_vertex_max*n_var*n_degrees)
      
        integer           :: index_fft !< Dummy variable to store the index in the large batch for the more involved routines
#endif

        integer :: ife, i, j, mp, k, m, ik, im, index_k, index_m, l, index
        logical :: perform_fft
        

        !$omp target data map(alloc: in_fft_cufft, out_fft_cufft, in_fft_cufft_rhs, out_fft_cufft_rhs)

        ! Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(4) defaultmap(none) 
        do ife = 1,n_batch_elms
            do i=1,n_vertex_max*n_var*n_degrees
                do j=1, n_vertex_max*n_var*n_degrees
                    do mp = 1, n_plane
                        in_fft_cufft(mp, (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j) =  ELM_p(mp,i,j,ife)
                    enddo
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd

        ! Experimantal use of cufft 
        !$omp target data use_device_addr(in_fft_cufft, out_fft_cufft) 
        cufft_error = cufftExecD2Z(cufft_plan_elm, in_fft_cufft ,out_fft_cufft)
        !$omp end target data
        
        !$omp target teams
        !$omp distribute defaultmap(none) 
        do ife = 1,n_batch_elms

            !$omp parallel do simd collapse(2) private(index_fft, m, k, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees

                    k  = 1; m = 1
                    index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                    index_k = n_tor*(i-1) + 1
                    index_m = n_tor*(j-1) + 1
        
                    l = (k-1) + (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife ) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k+1,index_m, ife ) = ELM(index_k+1,index_m, ife)   - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft))
                    endif
        
                    l = (k-1) - (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)  - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft))
                    endif
                enddo

            enddo
                    
            !$omp parallel do simd collapse(3) private(index_fft, m, k, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees

                    do k=2,(n_tor+1)/2
                        m = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        index_m = n_tor*(j-1) + 1
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife ) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m, ife ) = ELM(index_k+1,index_m, ife)   - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)  - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft))
                        endif
                    enddo
                enddo
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, m, k, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                
                    do m=2,(n_tor+1)/2
                        k = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + 1
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife ) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m, ife ) = ELM(index_k+1,index_m, ife)   - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)  - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft))
                        endif
                    enddo
                enddo
            enddo

            !$omp parallel do simd collapse(4) private(index_fft, m, k, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                    
                    do k=2,(n_tor+1)/2
            
                        do m=2,(n_tor+1)/2

                            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                            index_k = n_tor*(i-1) + max(2*(k-1),1)
                            index_m = n_tor*(j-1) + max(2*(m-1),1)
                
                            l = (k-1) + (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife ) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k+1,index_m, ife ) = ELM(index_k+1,index_m, ife)   - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft))
                            endif
                
                            l = (k-1) - (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)  - dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0,l) * imag(out_fft_cufft(abs(l)+1, index_fft))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft))
                            endif
                
                        enddo
            
                    enddo
            
                enddo
        
            enddo
        
        enddo
        !$omp end target teams

        
        perform_fft = .false.

        ! Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(4) defaultmap(none) map(tofrom: perform_fft) shared(perform_fft)
        do ife = 1,n_batch_elms
            do i=1,n_vertex_max*n_var*n_degrees
                do j=1, n_vertex_max*n_var*n_degrees
                    do mp = 1, n_plane
                        in_fft_cufft(mp, (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j) =  ELM_n(mp,i,j,ife)
                        if (ELM_n(mp,i,j,ife) /= 0.d0) perform_fft = .true. 
                    enddo
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd 

        if (perform_fft) then
        ! Experimantal use of cufft 
        !$omp target data use_device_addr(in_fft_cufft, out_fft_cufft)
        cufft_error = cufftExecD2Z(cufft_plan_elm,in_fft_cufft ,out_fft_cufft)
        !$omp end target data
        
        !$omp target teams
        !$omp distribute defaultmap(none) 
        do ife = 1,n_batch_elms

            !$omp parallel do simd collapse(2) private(index_fft, k, m, im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                    
                    k = 1; m= 1
                    index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                    index_k = n_tor*(i-1) + max(2*(k-1),1)
                    im = max(2*(m-1),1)
                    index_m = n_tor*(j-1) + max(2*(m-1),1)
        
                    l = (k-1) + (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) -  dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                    endif
        
                    l = (k-1) - (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                    endif
            
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m, im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                    
                    do k=2,(n_tor+1)/2
        
                        m = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        im = max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) -  dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        endif
            
                    enddo
            
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m, im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do m=2,(n_tor+1)/2

                        k = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        im = max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) -  dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                        endif
            
                    enddo
            
                enddo
        
            enddo
            
            !$omp parallel do simd collapse(4) private(index_fft, k, m, im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                    
                    do k=2,(n_tor+1)/2
            
                        do m=2,(n_tor+1)/2

                            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                            index_k = n_tor*(i-1) + max(2*(k-1),1)
                            im = max(2*(m-1),1)
                            index_m = n_tor*(j-1) + max(2*(m-1),1)
                
                            l = (k-1) + (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) -  dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            endif
                
                            l = (k-1) - (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im))
                            endif
                
                        enddo
            
                    enddo
            
                enddo
        
            enddo
        
        enddo
        !$omp end target teams

        endif
        
        perform_fft = .false.

        !Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(4) defaultmap(none) map(tofrom: perform_fft) shared(perform_fft)
        do ife = 1,n_batch_elms
            do i=1,n_vertex_max*n_var*n_degrees
                do j=1, n_vertex_max*n_var*n_degrees
                    do mp =1, n_plane
                        in_fft_cufft(mp, (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j) =  ELM_k(mp,i,j,ife)
                        if (ELM_k(mp,i,j,ife) /= 0.d0) perform_fft = .true. 
                    enddo
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd

        if (perform_fft) then
        ! Experimantal use of cufft 
        !$omp target data use_device_addr(in_fft_cufft, out_fft_cufft)
        cufft_error = cufftExecD2Z(cufft_plan_elm,in_fft_cufft ,out_fft_cufft)
        !$omp end target data
        
        !$omp target teams
        !$omp distribute  defaultmap(none) 
        do ife = 1,n_batch_elms
            
            !$omp parallel do simd collapse(2) private(index_fft, ik, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
                    
                    k = 1; m = 1
                    index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                    index_k = n_tor*(i-1) + max(2*(k-1),1)
                    ik = max(2*(k-1),1)
                    index_m = n_tor*(j-1) + max(2*(m-1),1)
        
                    l = (k-1) + (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                    ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    endif
        
                    l = (k-1) - (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                    ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                    endif
                
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, ik, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do k=2,(n_tor+1)/2
            
                        m = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        ik = max(2*(k-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        endif
            
                    enddo
            
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, ik, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do m=2,(n_tor+1)/2
                        k = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        ik = max(2*(k-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                        endif
            
                    enddo
            
                enddo
        
            enddo

            !$omp parallel do simd collapse(4) private(index_fft, ik, index_k, index_m, l) 
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do k=2,(n_tor+1)/2
            
                        do m=2,(n_tor+1)/2

                            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                            index_k = n_tor*(i-1) + max(2*(k-1),1)
                            ik = max(2*(k-1),1)
                            index_m = n_tor*(j-1) + max(2*(m-1),1)
                
                            l = (k-1) + (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            endif
                
                            l = (k-1) - (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(ik))
                            endif
                
                        enddo
            
                    enddo
            
                enddo
        
            enddo
        
        enddo
        !$omp end target teams 
        endif

        perform_fft = .false.
        
        ! Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(4) defaultmap(none) map(tofrom: perform_fft) shared(perform_fft)
        do ife = 1,n_batch_elms
            do i=1,n_vertex_max*n_var*n_degrees
                do j=1, n_vertex_max*n_var*n_degrees
                    do mp =1,n_plane
                        in_fft_cufft(mp, (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j) =  ELM_kn(mp,i,j,ife)
                        if (ELM_kn(mp,i,j,ife) /= 0.d0) perform_fft = .true. 
                    enddo
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd 

        if (perform_fft) then

        !$omp target data use_device_addr(in_fft_cufft, out_fft_cufft)
        cufft_error = cufftExecD2Z(cufft_plan_elm, in_fft_cufft, out_fft_cufft)
        !$omp end target data
        
        !$omp target teams
        !$omp distribute defaultmap(none) 
        do ife = 1,n_batch_elms

            !$omp parallel do simd collapse(2) private(index_fft, k, m, ik ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
    
                    k = 1; m = 1
                    index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                    ik = max(2*(k-1),1)
                    index_k = n_tor*(i-1) + max(2*(k-1),1)
                    im =  max(2*(m-1),1)
                    index_m = n_tor*(j-1) + max(2*(m-1),1)
        
                    l = (k-1) + (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                    endif
        
                    l = (k-1) - (m-1)
        
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                    endif
        
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m, ik ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
            
                    do k=2,(n_tor+1)/2

                        m = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        ik = max(2*(k-1),1)
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        im =  max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        endif
            
                    enddo
            
                enddo
        
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m, ik ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
            
                    do m=2,(n_tor+1)/2
                        k = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                        ik = max(2*(k-1),1)
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
                        im =  max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                        l = (k-1) + (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        endif
            
                        l = (k-1) - (m-1)
            
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                        endif
            
                    enddo
        
                enddo
        
            enddo

            !$omp parallel do simd collapse(4) private(index_fft, k, m, ik ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
        
                do j=1, n_vertex_max*n_var*n_degrees
            
                    do k=2,(n_tor+1)/2
                    
                        do m=2,(n_tor+1)/2

                            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
                            ik = max(2*(k-1),1)
                            index_k = n_tor*(i-1) + max(2*(k-1),1)
                            im =  max(2*(m-1),1)
                            index_m = n_tor*(j-1) + max(2*(m-1),1)
                
                            l = (k-1) + (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            endif
                
                            l = (k-1) - (m-1)
                
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)) * float(mode(ik))
                            endif
                
                        enddo
            
                    enddo
            
                enddo
        
            enddo
        
        enddo
        !$omp end target teams 
        endif

        perform_fft = .false.

         ! --- ELM_pnn ---
        ! Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(4) defaultmap(none) map(tofrom: perform_fft) shared(perform_fft)
        do ife = 1,n_batch_elms
            do i=1,n_vertex_max*n_var*n_degrees
            do j=1, n_vertex_max*n_var*n_degrees
                do mp =1,n_plane
                in_fft_cufft(mp, (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j) =  ELM_pnn(mp,i,j,ife)
                if (ELM_pnn(mp,i,j,ife) /= 0) perform_fft = .true.
                enddo
            enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd 
        
        if (perform_fft) then
        ! Experimantal use of cufft 
        !$omp target data use_device_addr(in_fft_cufft, out_fft_cufft)
        cufft_error = cufftExecD2Z(cufft_plan_elm, in_fft_cufft, out_fft_cufft)
        !$omp end target data
    
        !$omp target teams 
        !$omp distribute defaultmap(none) 
        do ife = 1,n_batch_elms

            !$omp parallel do simd collapse(2) private(index_fft, k, m ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
    
                do j=1, n_vertex_max*n_var*n_degrees
        
                    k = 1; m = 1
                    index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
    
                    index_k = n_tor*(i-1) + max(2*(k-1),1)
    
                    im = max(2*(m-1),1)
                    index_m = n_tor*(j-1) + max(2*(m-1),1)
    
                    l = (k-1) + (m-1)
    
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                    endif
    
                    l = (k-1) - (m-1)
    
                    if (abs(l) .le. n_plane/2) then
                        ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                    endif
            
                enddo
    
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
    
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do k=2,(n_tor+1)/2
                    
                        m = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
        
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
        
                        im = max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
        
                        l = (k-1) + (m-1)
        
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        endif
        
                        l = (k-1) - (m-1)
        
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        endif
        
                    enddo
    
                enddo
    
            enddo

            !$omp parallel do simd collapse(3) private(index_fft, k, m ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
    
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do m=2,(n_tor+1)/2
                        
                        k = 1
                        index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
        
                        index_k = n_tor*(i-1) + max(2*(k-1),1)
        
                        im = max(2*(m-1),1)
                        index_m = n_tor*(j-1) + max(2*(m-1),1)
        
                        l = (k-1) + (m-1)
        
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        endif
        
                        l = (k-1) - (m-1)
        
                        if (abs(l) .le. n_plane/2) then
                            ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                        endif
        
                    enddo
         
                enddo
    
            enddo

            !$omp parallel do simd collapse(4) private(index_fft, k, m ,im, index_k, index_m, l)
            do i=1,n_vertex_max*n_var*n_degrees
    
                do j=1, n_vertex_max*n_var*n_degrees
        
                    do k=2,(n_tor+1)/2
                    
                        do m=2,(n_tor+1)/2
            
                            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees*n_vertex_max*n_var*n_degrees) + (i-1)*(n_vertex_max*n_var*n_degrees) + j
            
                            index_k = n_tor*(i-1) + max(2*(k-1),1)
            
                            im = max(2*(m-1),1)
                            index_m = n_tor*(j-1) + max(2*(m-1),1)
            
                            l = (k-1) + (m-1)
            
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) + real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            endif
            
                            l = (k-1) - (m-1)
            
                            if (abs(l) .le. n_plane/2) then
                                ELM(index_k,  index_m, ife) = ELM(index_k,  index_m, ife)   - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k+1,index_m, ife) = ELM(index_k+1,index_m, ife)   + dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k,  index_m+1, ife) = ELM(index_k,  index_m+1, ife) - dsign(1.d0, l) * imag(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                                ELM(index_k+1,index_m+1, ife) = ELM(index_k+1,index_m+1, ife) - real(out_fft_cufft(abs(l)+1, index_fft)) * float(mode(im)**2)
                            endif
            
                        enddo
        
                    enddo
    
                enddo
    
            enddo
    
        enddo
        !$omp end target teams 

        endif
        
        !$omp target teams distribute parallel do simd collapse(3) defaultmap(none)
        do ife = 1,n_batch_elms
            do i = 1, n_tor*n_vertex_max*n_degrees*n_var
            do j = 1, n_tor*n_vertex_max*n_degrees*n_var
                ELM(i, j, ife) = 0.5d0 * ELM(i, j, ife)
            enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd
        
        !ELM = 0.5d0 * ELM
        
        !Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(3) defaultmap(none)
        do ife = 1,n_batch_elms
            do j=1, n_vertex_max*n_var*n_degrees
                do mp=1,n_plane
                in_fft_cufft_rhs(mp, (ife-1)*(n_vertex_max*n_var*n_degrees) + j) =  RHS_p(mp,j, ife)
                enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd 
        
        !$omp target data use_device_addr(in_fft_cufft_rhs, out_fft_cufft_rhs)
        cufft_error = cufftExecD2Z(cufft_plan_rhs,in_fft_cufft_rhs , out_fft_cufft_rhs)
        !$omp end target data
        
        !$omp target teams distribute parallel do simd collapse(2) defaultmap(none) private(index_fft, k, index)
        do ife = 1,n_batch_elms
            do j=1, n_vertex_max*n_var*n_degrees
        
            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees) + j
        
            index = n_tor*(j-1) + 1
        
            RHS(index, ife) = real(out_fft_cufft_rhs(1, index_fft))
        
            do k=2,(n_tor+1)/2
        
                index = n_tor*(j-1) + 2*(k-1)
        
                RHS(index, ife)   =   real(out_fft_cufft_rhs(k, index_fft))
                RHS(index+1, ife) = - imag(out_fft_cufft_rhs(k, index_fft))
        
            enddo
        
            enddo
        enddo
        !$omp end target teams distribute parallel do simd
        
    
        
        ! Prepare the input to the cufft routine
        !$omp target teams distribute parallel do simd collapse(3) defaultmap(none)
        do ife = 1,n_batch_elms
            do j=1, n_vertex_max*n_var*n_degrees
            do mp=1,n_plane
                in_fft_cufft_rhs(mp, (ife-1)*(n_vertex_max*n_var*n_degrees) + j) =  RHS_k(mp, j, ife)
            enddo
            enddo
        enddo
        !$omp end target teams distribute parallel do simd 

        !$omp target data use_device_addr(in_fft_cufft_rhs, out_fft_cufft_rhs)
        cufft_error = cufftExecD2Z(cufft_plan_rhs,in_fft_cufft_rhs , out_fft_cufft_rhs)
        !$omp end target data
        
        !$omp target teams distribute parallel do simd collapse(2) defaultmap(none) private(index_fft, k, index)
        do ife = 1,n_batch_elms
        do j=1, n_vertex_max*n_var*n_degrees
        
            index_fft = (ife-1)*(n_vertex_max*n_var*n_degrees) + j
        
            index = n_tor*(j-1) + 1
            ik    = 1
        
            RHS(index, ife) = RHS(index, ife) + imag(out_fft_cufft_rhs(1, index_fft)) * float(mode(ik))
        
            do k=2,(n_tor+1)/2
        
            ik    = max(2*(k-1),1)
            index = n_tor*(j-1) + 2*(k-1)
        
            RHS(index, ife)   = RHS(index, ife)   + imag(out_fft_cufft_rhs(k, index_fft)) * float(mode(ik))
            RHS(index+1, ife) = RHS(index+1, ife) + real(out_fft_cufft_rhs(k, index_fft)) * float(mode(ik))
        
            enddo
        
        enddo
        enddo
        !$omp end target teams distribute parallel do simd

        !$omp end target data

    end subroutine ELM_apply_fft
#endif
end module mod_elm_apply_fft_gpu