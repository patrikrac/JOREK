subroutine find_RZ(node_list,element_list,R_find,Z_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
#include "mod_parameters.h"
  use data_structure, only: type_node_list, type_element_list
  use phys_module, only: i_plane_rtree
  use constants, only: PI
  !use mod_parameters, only: n_period, n_plane

  implicit none 

  type (type_node_list),    intent(in)    :: node_list
  type (type_element_list), intent(in)    :: element_list
  real*8,                   intent(in)    :: R_find, Z_find
  real*8,                   intent(out)   :: R_out,Z_out,s_out,t_out
  integer,                  intent(inout) :: ielm_out
  integer,                  intent(out)   :: ifail

  real*8 :: phi
  integer :: checked_elms

  phi = 2.d0*pi*float(i_plane_rtree - 1)/float(n_period*n_plane)

  call find_RZ_general(node_list,element_list,R_find,Z_find,phi,R_out,Z_out,ielm_out,s_out,t_out,ifail,checked_elms)
end subroutine find_RZ


subroutine find_RZP(node_list,element_list,R_find,Z_find,phi_find,R_out,Z_out,ielm_out,s_out,t_out,ifail,checked_elms)
#include "mod_parameters.h"
  use data_structure, only: type_node_list, type_element_list
  use constants, only: PI
  !use mod_parameters, only: n_coord_period
  
  implicit none

  type (type_node_list),    intent(in)    :: node_list
  type (type_element_list), intent(in)    :: element_list
  real*8,                   intent(in)    :: R_find, Z_find, phi_find
  real*8,                   intent(out)   :: R_out,Z_out,s_out,t_out
  integer,                  intent(inout) :: ielm_out
  integer,                  intent(out)   :: ifail, checked_elms

  real*8 :: phi 

  phi = phi_find - (PI * 2.d0 / n_coord_period) * floor(phi_find / (PI * 2.d0 / n_coord_period))

  call find_RZ_general(node_list,element_list,R_find,Z_find,phi,R_out,Z_out,ielm_out,s_out,t_out,ifail,checked_elms)
end subroutine

subroutine find_RZ_general(node_list,element_list,R_find,Z_find,phi_find,R_out,Z_out,ielm_out,s_out,t_out,ifail,checked_elms)
!-------------------------------------------------------------------------
!< Find all elements for which minmax is correct and run find_RZ_single on those.
!< Return the first result.
!-------------------------------------------------------------------------
use data_structure
#ifdef USE_NO_TREE
use mod_no_tree
#elif USE_QUADTREE
use mod_quadtree
#else
use mod_element_rtree, only: elements_containing_point  
#endif

implicit none

type (type_node_list), intent(in)    :: node_list
type (type_element_list), intent(in) :: element_list
real*8, intent(in)     :: R_find, Z_find, phi_find
real*8, intent(out)    :: R_out,Z_out,s_out,t_out
integer, intent(inout) :: ielm_out
integer, intent(out)   :: ifail, checked_elms

integer :: k, nb, i_neighbour
integer, dimension(:), allocatable :: i_elms, neighbours

integer, dimension(:), allocatable :: queue
logical, dimension(:), allocatable :: visited
integer :: queue_head, queue_tail

ielm_out = 0
#ifdef USE_NO_TREE
call elements_containing_point_no_tree(R_find, Z_find, i_elms)
#elif USE_QUADTREE
call elements_containing_point_quadtree(R_find, Z_find, i_elms)
#else
call elements_containing_point(R_find, Z_find, phi_find, i_elms)
#endif

! then loop through all
do k=1,size(i_elms)
  call find_RZ_single(node_list,element_list,i_elms(k),R_find,Z_find,phi_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
  if (ifail == 0) then 
    checked_elms = k
    return
  endif
enddo

checked_elms = size(i_elms)

#if !STELLARATOR_MODEL 
if (ielm_out .eq. 0) ifail = 99
if (ifail .eq. 999) ielm_out = 0 ! Otherwise testing ielm=0 on output does not work anymore (and we don't always check ifail)
return
#endif

allocate(neighbours(element_list%n_elements))

allocate(queue(element_list%n_elements), visited(element_list%n_elements))

! Initialize visited array and queue
visited = .false.
queue = 0
queue_head = 1
queue_tail = 1

! Add initial elements to the queue and mark as visited
do k = 1, size(i_elms)
    if (.not. visited(i_elms(k))) then
        visited(i_elms(k)) = .true.
        queue(queue_tail) = i_elms(k)
        queue_tail = queue_tail + 1
    endif
enddo

! Start the Breadth-First Search
search_loop: do while (queue_head < queue_tail)
  ! Get the current element from the front of the queue
  k = queue(queue_head)
  queue_head = queue_head + 1

  ! Check all neighbors of the current element
  do nb = 1, size(element_list%element(k)%neighbours)
    i_neighbour = element_list%element(k)%neighbours(nb)

    ! If neighbor is valid and not visited yet
    if (i_neighbour > 0) then
      if (.not. visited(i_neighbour)) then
        
        ! Mark as visited and add to the back of the queue
        visited(i_neighbour) = .true.
        queue(queue_tail) = i_neighbour
        queue_tail = queue_tail + 1

        checked_elms = checked_elms + 1
        
        ! Now, try to find the point in this new neighbor element
        call find_RZ_single(node_list,element_list,i_neighbour,R_find,Z_find,phi_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
        
        ! If found, exit everything
        if (ifail == 0) then
          deallocate(queue, visited)
          exit search_loop
        end if
      end if
    end if
  end do
end do search_loop

if (allocated(queue)) deallocate(queue, visited)

if (ielm_out .eq. 0) ifail = 99
if (ifail .eq. 999) ielm_out = 0 ! Otherwise testing ielm=0 on output does not
! work anymore (and we don't always check ifail)

end subroutine find_RZ_general

subroutine find_RZ_single(node_list,element_list,i_elm,R_find,Z_find,phi_find,R_out,Z_out,ielm_out,s_out,t_out,ifail)
!-------------------------------------------------------------------------
!< solves two non-linear equations using Newtons method (from numerical recipes)
!< LU decomposition replaced by explicit solution of 2x2 matrix.
!<
!< finds the crossing of two coordinate lines given as a series of cubics in element
!< i_elm
!-------------------------------------------------------------------------
use data_structure
use mod_interp, only: interp_RZP
use constants, only: pi
#include "mod_parameters.h"
implicit none

type (type_node_list), intent(in)    :: node_list
type (type_element_list), intent(in) :: element_list
integer, intent(in)    :: i_elm
real*8, intent(in)     :: R_find, Z_find, phi_find

real*8, intent(out)    :: R_out,Z_out,s_out,t_out
integer, intent(out)   :: ielm_out
integer, intent(out)   :: ifail

integer :: i, ntrial, istart
real*8  :: RRg1,dRRg1_dr,dRRg1_ds
real*8  :: ZZg1,dZZg1_dr,dZZg1_ds
real*8  :: tolx, tolf, errx, errf, temp, dis, dummy
real*8  :: x(2), FVEC(2), FJAC(2,2), p(2)

ntrial = 20
tolx = 1.d-8
tolf = 1.d-15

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
    call interp_RZP (node_list,element_list,i_elm,x(1),x(2),phi_find,RRg1,dRRg1_dr,dRRg1_ds,dummy,ZZg1,dZZg1_dr,dZZg1_ds,dummy)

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
end subroutine find_RZ_single
