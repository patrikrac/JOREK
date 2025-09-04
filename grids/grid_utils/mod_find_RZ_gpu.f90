module mod_find_RZ_gpu
  implicit none
  private
  public :: find_RZ_gpu
  public :: find_RZ_gpu_enhanced

contains

subroutine find_RZ_gpu(node_list,element_list,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
  use data_structure
  !-------------------------------------------------------------------------
  !< Find all elements for which minmax is correct and run find_RZ_single on those.
  !< Return the first result.
  !-------------------------------------------------------------------------
  !#ifdef USE_NO_TREE
  !use mod_no_tree
  !#elif USE_QUADTREE
  !use mod_quadtree
  !#else
  !use mod_element_rtree, only: elements_containing_point  
  !#endif
  implicit none

  #ifdef USE_GPU
  !$omp declare target
  #endif

  type (type_node_list_gpu), intent(in)    :: node_list
  type (type_element_list), intent(in) :: element_list
  real*8, intent(in)     :: R_find, Z_find
  real*8, intent(out)    :: R_out,Z_out,s_out,t_out
  integer, intent(inout) :: ielm_out
  integer, intent(out)   :: ifail

  integer :: k
  integer, dimension(:), allocatable :: i_elms

  ielm_out = 0
  !#ifdef USE_NO_TREE
  !call elements_containing_point_no_tree(R_find, Z_find, i_elms)
  !#elif USE_QUADTREE
  !call elements_containing_point_quadtree(R_find, Z_find, i_elms)
  !#else
  !call elements_containing_point(R_find, Z_find, i_elms)
  !#endif

  ! then loop through all
  !do k=1,size(i_elms)
  do k=1,element_list%n_elements
    !call find_RZ_single(node_list,element_list,i_elms(k),R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
    call find_RZ_single_gpu(node_list,element_list,k,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
    if (ifail .eq. 0) exit
  enddo

  if (ielm_out .eq. 0) ifail = 99
  if (ifail .eq. 999) ielm_out = 0 ! Otherwise testing ielm=0 on output does not
  ! work anymore (and we don't always check ifail)
end subroutine find_RZ_gpu

subroutine find_RZ_single_gpu(node_list,element_list,i_elm,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
  !-------------------------------------------------------------------------
  !< solves two non-linear equations using Newtons method (from numerical recipes)
  !< LU decomposition replaced by explicit solution of 2x2 matrix.
  !<
  !< finds the crossing of two coordinate lines given as a series of cubics in element
  !< i_elm
  !-------------------------------------------------------------------------
  use data_structure
  use mod_interp, only: interp_RZP_1_gpu
  use constants, only: pi
  use mod_parameters, only: n_period, n_plane
  !use phys_module, only: i_plane_rtree
  implicit none

  type (type_node_list_gpu), intent(in)    :: node_list
  type (type_element_list), intent(in) :: element_list
  integer, intent(in)    :: i_elm
  real*8, intent(in)     :: R_find, Z_find
  real*8, intent(out)    :: R_out,Z_out,s_out,t_out
  integer, intent(out)   :: ielm_out
  integer, intent(out)   :: ifail

  integer :: i, ntrial, istart
  real*8  :: RRg1,dRRg1_dr,dRRg1_ds
  real*8  :: ZZg1,dZZg1_dr,dZZg1_ds
  real*8  :: tolx, tolf, errx, errf, temp, dis, dummy
  real*8  :: x(2), FVEC(2), FJAC(2,2), p(2), phi

  #ifdef USE_GPU
  !$omp declare target
  #endif

  ntrial = 20
  tolx = 1.d-8
  tolf = 1.d-15
  phi = 0
  !phi = 2.d0*pi*float(i_plane_rtree - 1)/float(n_period*n_plane)

  ielm_out = i_elm ! Since we only test a single element

  do istart = 1,5

    if (istart .eq. 1) then
      x(1) = 0.5d0
      x(2) = 0.5d0
    elseif (istart .eq. 2) then
      x(1) = 0.75d0
      x(2) = 0.75d0
    elseif (istart .eq. 3) then
      x(1) = 0.75d0
      x(2) = 0.25d0
    elseif (istart .eq. 4) then
      x(1) = 0.25d0
      x(2) = 0.75d0
    elseif (istart .eq. 5) then
      x(1) = 0.25d0
      x(2) = 0.25d0
    endif

    ifail = 999

    do i=1,ntrial
      !call interp_RZP(node_list,element_list,i_elm,x(1),x(2),phi,RRg1,dRRg1_dr,dRRg1_ds,dummy,dummy,dummy,dummy,dummy,dummy,dummy, &
      !                                                           ZZg1,dZZg1_dr,dZZg1_ds,dummy,dummy,dummy,dummy,dummy,dummy,dummy)
      call interp_RZP_1_gpu(node_list,element_list,i_elm,x(1),x(2),phi,RRg1,dRRg1_dr,dRRg1_ds,dummy,ZZg1,dZZg1_dr,dZZg1_ds,dummy)

      FVEC(1)   = RRg1 - R_find
      FVEC(2)   = ZZg1 - Z_find
      FJAC(1,1) = dRRg1_dr
      FJAC(1,2) = dRRg1_ds
      FJAC(2,1) = dZZg1_dr
      FJAC(2,2) = dZZg1_ds

      errf=abs(fvec(1))+abs(fvec(2))

  !      write(*,'(A,i3,8e16.8)') ' newton   : ',i,errf,errx,x,RRg1,R_find,ZZg1,Z_find
  !      write(*,'(A,i3,8e16.8)') ' newton   : ',i,dRRg1_dr,dRRg1_ds,dZZg1_dr,dZZg1_ds

      if (errf .le. tolf) then

        s_out     = x(1)
        t_out     = x(2)

        ielm_out  = i_elm
        R_out     = RRg1
        Z_out     = ZZg1

  !        write(*,'(A,i3,4e16.8)') ' newton (1) : ',i,errf,errx,x

        ifail = 0
        return
      endif

      p = -fvec

      temp = p(1)
      dis  = fjac(2,2)*fjac(1,1)-fjac(1,2)*fjac(2,1)

      if (dis .ne. 0.d0) then
        p(1) = (fjac(2,2)*p(1)-fjac(1,2)*p(2))/dis
        p(2) = (fjac(1,1)*p(2)-fjac(2,1)*temp)/dis
      else
        exit
      endif

      errx=abs(p(1)) + abs(p(2))

      p = min(p,+0.25d0)
      p = max(p,-0.25d0)

      x = x + p

      x = max(x,+0.d0)
      x = min(x,+1.d0)

      if (errx .le. tolx) then

        s_out     = x(1)
        t_out     = x(2)

        ielm_out  = i_elm
        R_out     = RRg1
        Z_out     = ZZg1

  !        write(*,'(A,i3,4e16.8)') ' newton (2) : ',i,errf,errx,x

        ifail = 0
        return
      endif

    enddo
  enddo
end subroutine find_RZ_single_gpu

subroutine find_RZ_gpu_enhanced(nodes_x,elm_vertex,elm_size, n_elements, R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
!-------------------------------------------------------------------------
!< Find all elements for which minmax is correct and run find_RZ_single on those.
!< Return the first result.
!-------------------------------------------------------------------------
use data_structure
!#ifdef USE_NO_TREE
!use mod_no_tree
!#elif USE_QUADTREE
!use mod_quadtree
!#else
!use mod_element_rtree, only: elements_containing_point  
!#endif

#ifdef USE_GPU
!$omp declare target
#endif

implicit none
real*8,  allocatable, intent(in)  :: nodes_x(:,:,:,:)       ! node coordinates (SoA)
integer, allocatable, intent(in)  :: elm_vertex(:,:)        ! element vertices
real*8, allocatable, intent(in)   :: elm_size(:,:,:)        ! element scaling factors
integer, intent(in)    :: n_elements
real*8, intent(in)     :: R_find, Z_find
real*8, intent(out)    :: R_out,Z_out,s_out,t_out
integer, intent(inout) :: ielm_out
integer, intent(out)   :: ifail

integer :: k
integer, dimension(:), allocatable :: i_elms


ielm_out = 0
!#ifdef USE_NO_TREE
!call elements_containing_point_no_tree(R_find, Z_find, i_elms)
!#elif USE_QUADTREE
!call elements_containing_point_quadtree(R_find, Z_find, i_elms)
!#else
!call elements_containing_point(R_find, Z_find, i_elms)
!#endif

! then loop through all
!do k=1,size(i_elms)
do k=1,n_elements
  !call find_RZ_single(node_list,element_list,i_elms(k),R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
  call find_RZ_single_gpu_enhanced(nodes_x,elm_vertex,elm_size,k,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
  if (ifail .eq. 0) exit
enddo

if (ielm_out .eq. 0) ifail = 99
if (ifail .eq. 999) ielm_out = 0 ! Otherwise testing ielm=0 on output does not
! work anymore (and we don't always check ifail)
end subroutine find_RZ_gpu_enhanced

subroutine find_RZ_single_gpu_enhanced(nodes_x,elm_vertex,elm_size,i_elm,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
!-------------------------------------------------------------------------
!< solves two non-linear equations using Newtons method (from numerical recipes)
!< LU decomposition replaced by explicit solution of 2x2 matrix.
!<
!< finds the crossing of two coordinate lines given as a series of cubics in element
!< i_elm
!-------------------------------------------------------------------------
use data_structure
use mod_interp, only: interp_RZP_1_gpu_enhanced
use constants, only: pi
use mod_parameters, only: n_period, n_plane
!use phys_module, only: i_plane_rtree
implicit none

real*8,  allocatable, intent(in)  :: nodes_x(:,:,:,:)       ! node coordinates (SoA)
integer, allocatable, intent(in)  :: elm_vertex(:,:)        ! element vertices
real*8, allocatable, intent(in)   :: elm_size(:,:,:)        ! element scaling factors
integer, intent(in)    :: i_elm
real*8, intent(in)     :: R_find, Z_find
real*8, intent(out)    :: R_out,Z_out,s_out,t_out
integer, intent(out)   :: ielm_out
integer, intent(out)   :: ifail

integer :: i, ntrial, istart
real*8  :: RRg1,dRRg1_dr,dRRg1_ds
real*8  :: ZZg1,dZZg1_dr,dZZg1_ds
real*8  :: tolx, tolf, errx, errf, temp, dis, dummy
real*8  :: x(2), FVEC(2), FJAC(2,2), p(2), phi

#ifdef USE_GPU
!$omp declare target
#endif

ntrial = 20
tolx = 1.d-8
tolf = 1.d-15
phi = 0
!phi = 2.d0*pi*float(i_plane_rtree - 1)/float(n_period*n_plane)

ielm_out = i_elm ! Since we only test a single element

do istart = 1,5

  if (istart .eq. 1) then
    x(1) = 0.5d0
    x(2) = 0.5d0
  elseif (istart .eq. 2) then
    x(1) = 0.75d0
    x(2) = 0.75d0
  elseif (istart .eq. 3) then
    x(1) = 0.75d0
    x(2) = 0.25d0
  elseif (istart .eq. 4) then
    x(1) = 0.25d0
    x(2) = 0.75d0
  elseif (istart .eq. 5) then
    x(1) = 0.25d0
    x(2) = 0.25d0
  endif

  ifail = 999

  do i=1,ntrial
    !call interp_RZP(node_list,element_list,i_elm,x(1),x(2),phi,RRg1,dRRg1_dr,dRRg1_ds,dummy,dummy,dummy,dummy,dummy,dummy,dummy, &
    !                                                           ZZg1,dZZg1_dr,dZZg1_ds,dummy,dummy,dummy,dummy,dummy,dummy,dummy)
    call interp_RZP_1_gpu_enhanced(nodes_x,elm_vertex,elm_size,i_elm,x(1),x(2),phi,RRg1,dRRg1_dr,dRRg1_ds,dummy,ZZg1,dZZg1_dr,dZZg1_ds,dummy)

    FVEC(1)   = RRg1 - R_find
    FVEC(2)   = ZZg1 - Z_find
    FJAC(1,1) = dRRg1_dr
    FJAC(1,2) = dRRg1_ds
    FJAC(2,1) = dZZg1_dr
    FJAC(2,2) = dZZg1_ds

    errf=abs(fvec(1))+abs(fvec(2))

!      write(*,'(A,i3,8e16.8)') ' newton   : ',i,errf,errx,x,RRg1,R_find,ZZg1,Z_find
!      write(*,'(A,i3,8e16.8)') ' newton   : ',i,dRRg1_dr,dRRg1_ds,dZZg1_dr,dZZg1_ds

    if (errf .le. tolf) then

      s_out     = x(1)
      t_out     = x(2)

      ielm_out  = i_elm
      R_out     = RRg1
      Z_out     = ZZg1

!        write(*,'(A,i3,4e16.8)') ' newton (1) : ',i,errf,errx,x

      ifail = 0
      return
    endif

    p = -fvec

    temp = p(1)
    dis  = fjac(2,2)*fjac(1,1)-fjac(1,2)*fjac(2,1)

    if (dis .ne. 0.d0) then
      p(1) = (fjac(2,2)*p(1)-fjac(1,2)*p(2))/dis
      p(2) = (fjac(1,1)*p(2)-fjac(2,1)*temp)/dis
    else
      exit
    endif

    errx=abs(p(1)) + abs(p(2))

    p = min(p,+0.25d0)
    p = max(p,-0.25d0)

    x = x + p

    x = max(x,+0.d0)
    x = min(x,+1.d0)

    if (errx .le. tolx) then

      s_out     = x(1)
      t_out     = x(2)

      ielm_out  = i_elm
      R_out     = RRg1
      Z_out     = ZZg1

!        write(*,'(A,i3,4e16.8)') ' newton (2) : ',i,errf,errx,x

      ifail = 0
      return
    endif

  enddo
enddo
end subroutine find_RZ_single_gpu_enhanced

end module mod_find_RZ_gpu