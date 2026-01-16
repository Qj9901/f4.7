!!****if* source/Simulation/SimulationMain/VortexRings/Simulation_defineDomain
!!
!! NAME
!!
!!  Simulation_defineDomain
!!
!! SYNOPSIS
!!
!!  Simulation_defineDomain(integer(MDIM), intent(in) :: nblks,
!!                          logical(:,:,:),intent(out) :: initialDomain,
!!                          integer(:,:,:,:)intent(out) ::boundaries)
!!                          
!!
!! DESCRIPTION
!!
!!  This routine provides a hook for defining domains that are not 
!!  shaped like boxes. The stub implementation returns a domain that is
!!  shaped like a  box. The users wishing to define a non-box like domain
!!  should have a custom implementation of this routine in their 
!!  Simulations directory.
!!  The way to define a domain is to divide it into
!!  equal sized blocks as needed. For the blocks that belong in the domain
!!  the corresponding entry in the output array initialDomain is true, and
!!  the corresponding entries for all faces in the boundaries array are 
!!  "NOT_BOUNDARY". For the blocks that do not belong in the domain, the 
!!  the corresponding initialDomain entries are false. The boundaries entries 
!!  on faces that are adjacent to physical boundaries, or to other blocks 
!!  not in the domain are redundant. However, those boundaries entries that 
!!  correspond to faces adjacent to the valid blocks in the domain, the 
!!  appropriate boundary value is given. The example included illustrates how
!!  to define a domain. 
!!
!! ARGUMENTS
!!
!!   nblks - Integer Array of size MDIM, contains number of blocks along
!!           each dimension
!!   initialDomain - Logical 3D array of size nblks(IAXIS),nblks(JAXIS),
!!                                            nblks(KAXIS)
!!                   If the block i,j,k is in the domain then
!!                   initialDomain(i,j,k)=.true. otherwise .false.
!!   boundaries  - integer array of size 2*MDIM,nblks(IAXIS),nblks(JAXIS),
!!                                       nblks(KAXIS)
!!                   If the block i,j,k is in the domain, the values
!!                   in this array have no meaning. If the block is not in 
!!                   domain, but is adjacent to one or more blocks that are 
!!                   in the domain, then the entries corresponding to
!!                   the common faces get initialized with appropriate
!!                   boundary values
!!
!! Example  
!!    Consider a domain with the following shape with reflecing boundaries
!!        
!!        **** **** ****
!!       *              *
!!       *              *
!!       *               ****
!!       *                   *
!!       *                   *
!!       *                   *
!!       *                   *  
!!       *                   *  
!!       *                   *  
!!        ****               *  
!!            *              *        
!!            *              *        
!!             **** **** ****
!!
!!     It can be divided into 4x4 blocks as follows
!!        **** **** **** ****
!!       * T  * T  * T  * F  *
!!       *    *    *    *    *
!!        **** **** **** ****
!!       * T  * T  * T  * T  *
!!       *    *    *    *    *
!!        **** **** **** ****
!!       * T  * T  * T  * T  *
!!       *    *    *    *    *
!!        **** **** **** ****
!!       * F  * T  * T  * T  *
!!       *    *    *    *    *
!!        **** **** **** ****
!!
!! This domain can be initialize through the following sequence of
!!  instructions
!! 
!!   initialDomain = .true.
!!   boundaries = NOT_BOUNDARY
!!   initialDomain(1,1,1)=.false.
!!   boundaries(IHI_FACE,1,1,1)=REFLECTING
!!   boundaries(JHI_FACE,1,1,1)=REFLECTING
!!   initialDomain(4,4)=.false.
!!   boundaries(ILO_FACE,4,4,1)=REFLECTING
!!   boundaries(JLO_FACE,4,4,1)=REFLECTING
!! 
!! NOTES
!!  For user's convenience, the constants defining the low 
!!  and high faces along the dimensions are defined in "constants.h".
!!  They can be used to specify the first index of the boundaries
!!  array. They are {I,J,K}LO_FACE and {I,J,K}HI_FACE, respectively.
!!
!!***

subroutine Simulation_defineDomain(initialDomain,boundaries,nblks)
#include "constants.h"
  implicit none
  integer,dimension(MDIM),intent(IN) :: nblks
  integer,dimension(2*MDIM,nblks(IAXIS),nblks(JAXIS),nblks(KAXIS)),&
       intent(OUT)::boundaries
  logical,dimension(nblks(IAXIS),nblks(JAXIS),nblks(KAXIS)),&
       intent(OUT)::initialDomain

  integer :: x_sweep

  initialDomain =.true.
  boundaries=NOT_BOUNDARY

  do x_sweep = 1, 8
     initialDomain(x_sweep, 1, 1) = .false.
     initialDomain(x_sweep, 4, 1) = .false.
     boundaries(:,x_sweep,1,1)=REFLECTING
     boundaries(:,x_sweep,4,1)=REFLECTING
  end do

  initialDomain(6, 1, 1) = .false.
  initialDomain(6, 4, 1) = .false.

end subroutine Simulation_defineDomain
