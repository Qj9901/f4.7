!!****if* source/Simulation/SimulationMain/magnetoHD/Torus/Grid_bcApplyToRegionSpecialized
!!
!!
!! NAME
!!  Grid_bcApplyToRegionSpecialized
!!
!! SYNOPSIS
!!
!!  call Grid_bcApplyToRegionSpecialized(integer(IN)  :: bcType,
!!                                       integer(IN)  :: gridDataStruct,
!!                                       integer(IN)  :: guard,
!!                                       integer(IN)  :: axis,
!!                                       integer(IN)  :: face,
!!                                       real(INOUT)  :: regionData(:,:,:,:),
!!                                       integer(IN)  :: regionSize(:),
!!                                       logical(IN)  :: mask(:),
!!                                       logical(OUT) :: applied,
!!                                       integer(IN)  :: blockHandle,
!!                                       integer(IN)  :: secondDir,
!!                                       integer(IN)  :: thirdDir,
!!                                       integer(IN)  :: endPoints(LOW:HIGH,MDIM),
!!                                       integer(IN)  :: blkLimitsGC(LOW:HIGH,MDIM),
!!                              OPTIONAL,integer(IN)  :: idest )
!!                    
!!  
!! DESCRIPTION 
!!  
!!  Applies the boundary conditions to the specified data structure.
!!  The routine is handed a region that has been extracted from the
!!  data structure, on which it should apply the boundary conditions. 
!!  The direction along which the BC are to be applied is always the first
!!  dimension in the given region, and the last dimension contains the
!!  the variables in the data structure. The middle two dimension contain
!!  the size of the region along the two dimensions of the physical grid
!!  that are not having the BC applied.
!!
!!  This routine applies the boundary conditions on a given face (lowerface
!!  or upperface) along a given axis, by using and setting values
!!  for all variables in the gridDataStruct that are not masked out. The 
!!  argument "mask" has the information about the masked variables.
!! 
!!     If (face=LOW)  
!!       regionData(1:guard,:,:,masked(variables) =  boundary values
!!     If (face=HIGH) 
!!       regionData(regionSize(BC_DIR)-guard+1:regionSize(BC_DIR),:,:,masked(variables) =  boundary values
!!
!!
!!   This interface serves two purposes. One it provides a mechanism by which users can
!!   supply their own custom boundary conditions, and two it allows FLASH to implement
!!   more complex boundary conditions such as those with hydrostatic equilibrium in
!!   isolation from the machinery of setting up the region etc. This interface has
!!   several extra arguments over Grid_bcApplyToRegion. One is the blockHandle, which allows
!!   access to the coordinates information.
!!   This routine is always called first when handling boundary conditions, and if it
!!   finds a match with one of bcTypes that it implements, it sets "applied" to .true., otherwise
!!   "applied" is set to .false. If applied is false, then Grid_bcApplyToRegion is called.
!!   If that routine does not handle the given bcType either, Driver_abortFlash is called.
!!
!!
!! ARGUMENTS 
!!
!! 1. ARGUMENTS SHARED WITH Grid_bcApplyToRegion
!!
!!    bcType - the type of boundary condition being applied.
!!    gridDataStruct - the Grid dataStructure, should be given as
!!                     one of the contants CENTER, FACEX, FACEY, FACEZ.
!!    guard -    number of guardcells
!!    axis  - the dimension along which to apply boundary conditions,
!!            can take values of IAXIS, JAXIS and KAXIS
!!    face    -  can take values LOW and HIGH, defined in constants.h,
!!               to indicate whether to apply boundary on lowerface or 
!!               upperface
!!    regionData     : the extracted region from a block of permanent storage of the 
!!                     specified data structure. Its size is given by regionSize.
!!    regionSize     : regionSize(BC_DIR) contains the size of the each row and
!!                     regionSize(SECOND_DIR) contains the number of along the second
!!                     direction, and regionSize(THIRD_DIR) has the number of rows
!!                     along the third direction. regionSize(GRID_DATASTRUCT) contains the
!!                     number of variables in the data structure.
!!    mask - if present applies boundary conditions to only selected variables.
!!           However, an implementation of this interface may ignore a mask argument;
!!           a mask should be understood as a possible opportunity for optimization which
!!           an implementation may ignore.
!!    applied - is set true if this routine has handled the given bcType, otherwise it is 
!!              set to false.
!!
!!  idest - Only meaningful with PARAMESH 3 or later.  The argument indicates which slot
!!          in its one-block storage space buffers ("data_1blk.fh") PARAMESH is in the
!!          process of filling.
!!          The following applies when guard cells are filled as part of regular
!!          Grid_fillGuardCells processing (or, in NO_PERMANENT_GUARDCELLS mode,
!!          in order to satisfy a Grid_getBlkPtr request): The value is 1 if guard cells
!!          are being filled in the buffer slot in UNK1 and/or FACEVAR{X,Y,Z}1 or WORK1
!!          that will end up being copied to permanent block data storage (UNK and/or
!!          FACEVAR{X,Y,Z} or WORK, respectively) and/or returned to the user.
!!          The value is 2 if guard cells are being filled in the alternate slot in
!!          the course of assembling data to serve as input for coarse-to-fine
!!          interpolation.
!!          When guard cells are being filled in order to provide input data for
!!          coarse-to-fine interpolation as part of amr_prolong processing (which
!!          is what happens when Grid_updateRefinement is called for an AMR Grid),
!!          the value is always 1.
!!
!!          In other words, you can nearly always ignore this optional
!!          argument.  As of FLASH 3.0, it is only used internally within the
!!          Grid unit and is handled by the GridBoundaryConditions/Grid_bcApplyToRegion
!!          implementation. The argument has been added to the
!!          Grid_bcApplyToRegionSpecialized interface for consistency with
!!          Grid_bcApplyToRegion.
!!
!!
!! 2. ADDITIONAL ARGUMENTS
!!
!!  blockHandle - the local block number
!!
!!  NOTES 
!!
!!            This routine is common to all the mesh packages supported.
!!            The mesh packages extract the small vectors relevant to
!!            boundary conditions calculations from their Grid data 
!!            structures. 
!!
!! SEE ALSO
!!
!!   Grid_bcApplyToRegion            
!!
!!***


subroutine Grid_bcApplyToRegionSpecialized(bcType,gridDataStruct,&
     guard,axis,face,regionData,regionSize,mask,&
     applied,blockHandle,secondDir,thirdDir,endPoints,blkLimitsGC, idest)

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
#include "Multispecies.h"


  use Simulation_data
  use Grid_data, ONLY : gr_meshMe,gr_domainBC
  use Driver_interface, ONLY : Driver_abortFlash
  use Driver_data, ONLY      : dr_simTime
  use Eos_interface, ONLY : Eos
  use Eos_interface, ONLY: Eos_getAbarZbar
  use Circuit_data, ONLY : circ_IloadNew
  use Grid_interface,  ONLY : Grid_getDeltas
  
  implicit none

  integer, intent(IN) :: bcType,axis,face,guard,gridDataStruct
  integer,intent(IN) :: secondDir,thirdDir
  integer,dimension(REGION_DIM),intent(IN) :: regionSize
  real,dimension(regionSize(BC_DIR),&
       regionSize(SECOND_DIR),&
       regionSize(THIRD_DIR),&
       regionSize(STRUCTSIZE)),intent(INOUT)::regionData
  logical,intent(IN),dimension(regionSize(STRUCTSIZE)):: mask
  integer,intent(IN) :: blockHandle
  integer,intent(IN),dimension(LOW:HIGH,MDIM) :: endPoints, blkLimitsGC
  logical, intent(OUT) :: applied
  integer,intent(IN),OPTIONAL:: idest
  real, dimension(EOS_NUM) :: eosData
  logical, dimension(EOS_VARS+1:EOS_NUM) :: eosMask
  real, dimension(SPECIES_BEGIN:SPECIES_END) ::  massFraction 
  
  logical,dimension(regionSize(STRUCTSIZE)) :: localMask
  integer :: i,j, k,ivar,ind,je,ke,n,varCount
  logical :: isFace
  real    :: sign
  real :: tnow, curr_now, bphi, xdens, xtemp, kinE
  integer :: jj, kk
  logical, save :: firstCall = .true.
  integer, save :: npoints, nstart = 1
  real, save :: tprev = -1.

  real :: del(MDIM), dx, dy, dz
  real :: abar, zbar


  !! Calculate drive current
  tnow = dr_simTime
  curr_now = circ_IloadNew
  call Grid_getDeltas(blockHandle, del)
  dx = del(1)
  dy = del(2)
  dz = del(3)

  !! Calculate bphi from Ampere's Law [r in cm, curr_now in A, bphi in G normalized]
  !!bphi = 0.2*curr_now/sqrt(4.*PI)/sim_xmax  !! value on domain boundary
  !!bphi = 0.2*curr_now/sqrt(4.*PI)/(sim_xmax+0.5*dx)  !! value in ghost cell
  bphi = 0.2*curr_now/sqrt(4.*PI) !! 1/r dependence included later

  !!if (gr_meshMe == MASTER_PE) then
  !!   if (tprev /= tnow) then
  !!      PRINT*, "bphi at boundary (T) = ", bphi*sqrt(4.*PI)/1.e4
  !!      tprev = tnow
  !!   endif
  !!endif


  !! Set this true if user boundary condition is needed
  applied=.false.
  
  if (bcType == USER_DEFINED) then
     applied = .true.
  endif

  if (.NOT. applied) RETURN     ! Nothing left to do *here*!

  je=regionSize(SECOND_DIR)
  ke=regionSize(THIRD_DIR)

  varCount=regionSize(STRUCTSIZE)
  isFace = (gridDataStruct==FACEX).and.(axis==IAXIS)
  isFace = isFace.or.((gridDataStruct==FACEY).and.(axis==JAXIS))
  isFace = isFace.or.((gridDataStruct==FACEZ).and.(axis==KAXIS))

   do ivar = 1,varCount
      if(mask(ivar)) then
         sign = 1

           if (gridDataStruct==CENTER) then
#ifdef VELX_VAR
              if (ivar==VELX_VAR)sign=-1.
#endif
#ifdef VELY_VAR
              if (ivar==VELY_VAR)sign=-1.
#endif
#ifdef VELZ_VAR
              if (ivar==VELZ_VAR)sign=-1.
#endif
           endif

        if(face==LOW) then ! apply BC on the bottom boundary at x=0

           select case (bcType)
           case(REFLECTING)
              k = 2*guard+1
              if(isFace)k=k+1
              do i = 1,guard
                 regionData(i,1:je,1:ke,ivar)= regionData(k-i,1:je,1:ke,ivar)*sign
              end do

           case(OUTFLOW)
              do i = 1,guard
                 regionData(i,1:je,1:ke,ivar)= regionData(guard+1,1:je,1:ke,ivar)
              end do

           case(DIODE)
              do i = 1,guard
                 regionData(i,1:je,1:ke,ivar)= regionData(guard+1,1:je,1:ke,ivar)
                 if (sign == -1) then
                    do n=1,ke
                       do j=1,je
                          regionData(i,j,n,ivar) = min(regionData(i,j,n,ivar),0.0)
                       end do
                    end do
                 end if
              end do

	      case(AXISYMMETRIC)
		k = 2*guard+1
              	if(isFace)k=k+1
                do i = 1,guard
                   regionData(i,1:je,1:ke,ivar)= regionData(k-i,1:je,1:ke,ivar)*real(sign)
              	end do

           case(USER_DEFINED)
              do i = 1,guard
                 regionData(i,1:je,1:ke,ivar)= regionData(guard+1,1:je,1:ke,ivar)
              end do
        
           case default
              print*,'boundary is',bcType
              call Driver_abortFlash("unsupported boundary condition on Lower Face")
           end select

        else !apply BC on the top boundary at x=xmax

           select case (bcType)
           case(REFLECTING)
              k = 2*guard+1
              if(isFace)k=k+1
              do i = 1,guard
                 regionData(k-i,1:je,1:ke,ivar)= regionData(i,1:je,1:ke,ivar)*sign
              end do

           case(OUTFLOW)
              k=guard
              if(isFace)k=k+1
              do i = 1,guard
                 regionData(k+i,1:je,1:ke,ivar)= regionData(k,1:je,1:ke,ivar)
              end do

           case(DIODE)
              k=guard
              if(isFace)k=k+1
              do i = 1,guard
                 regionData(k+i,1:je,1:ke,ivar)= regionData(k,1:je,1:ke,ivar)
                 if (sign == -1) then
                    do n = 1,ke
                       do j = 1,je
                          regionData(k+i,j,n,ivar) = max(regionData(k+i,j,n,ivar),0.0)
                       end do
                    end do
                 end if
              end do

           case(USER_DEFINED)
              k = 2*guard+1
              if(isFace)k=k+1
              do i = 1,guard
                 regionData(k-i,1:je,1:ke,ivar)= regionData(i,1:je,1:ke,ivar)*sign
              end do

           case default
              print*,'boundary is',bcType
              call Driver_abortFlash("unsupported boundary condition on Upper Face")
           end select
        end if
     end if
  end do

  if(face==HIGH .and. bcType == USER_DEFINED) then
!!$     k = 2*guard+1
!!$     if(isFace)k=k+1
!!$     do i = 1,guard
!!$        regionData(k-i,1:je,1:ke,:)= regionData(i,1:je,1:ke,:)*sign
!!$     end do

     k =guard
     if(isFace)k=k+1
     do i = 1,guard !x-direction
        
        if (gridDataStruct==CENTER) then
           !! default is OUTFLOW, B-field is adjusted below
           regionData(k+i,1:je,1:ke,:)= regionData(k,1:je,1:ke,:)

           !! default is REFLECTING, B-field adjusted below
           !!regionData(k+i,1:je,1:ke,:)= regionData(k-i+1,1:je,1:ke,:)
           !!regionData(k+i,1:je,1:ke,VELX_VAR)= -1.*regionData(k-i+1,1:je,1:ke,VELX_VAR)
           
           !! B-field
           regionData(k+i,1:je,1:ke,MAGX_VAR)=  0.0
           regionData(k+i,1:je,1:ke,MAGY_VAR)=  0.0
           !! Original approach
           !!regionData(k+i,1:je,1:ke,MAGZ_VAR)=  2.0*bphi - regionData(k+1-i,1:je,1:ke,MAGZ_VAR)
           !!regionData(k+i,1:je,1:ke,MAGP_VAR)=  bphi**2 - regionData(k+1-i,1:je,1:ke,MAGP_VAR)

           !! From Ampere's law using guard cell radius
           !!regionData(k+i,1:je,1:ke,MAGZ_VAR)=  bphi/(sim_xmax + (real(i)-0.5)*dx)
           !!regionData(k+i,1:je,1:ke,MAGP_VAR)=  0.5*(bphi/(sim_xmax + (real(i)-0.5)*dx))**2

           !! no-current condition
           regionData(k+i,1:je,1:ke,MAGZ_VAR)= -2.*dx*regionData(k+i-1,1:je,1:ke,MAGZ_VAR)/&
                                               (sim_xmax+(real(i)-1.5)*dx) + &
                                               regionData(k+i-2,1:je,1:ke,MAGZ_VAR)
           do jj=1, je
              do kk=1, ke
                 regionData(k+i,jj,kk,MAGP_VAR)=  0.5*(regionData(k+i,jj,kk,MAGZ_VAR))**2
              end do
           end do

        elseif (gridDataStruct == FACEX) then
           regionData(k+i,1:je,1:ke,:) = 0.0
        elseif (gridDataStruct == FACEY) then
           regionData(k+i,1:je,1:ke,:) = 0.0
        endif
     end do        
  end if

end subroutine Grid_bcApplyToRegionSpecialized
  
