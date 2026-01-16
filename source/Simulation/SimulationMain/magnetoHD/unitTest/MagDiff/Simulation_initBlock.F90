!!****if* source/Simulation/SimulationMain/magnetoHD/MagDiff/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!!
!! SYNOPSIS
!!
!!  Simulation_initBlock(integer(in) :: blockID) 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!!  
!!  Initializes fluid data for a specified block.
!!  This version sets up a 2D version of magnetic diffusion test problem.
!! 
!! ARGUMENTS
!!
!!  blockID -          the number of the block to update
!!
!! 
!!
!!***


subroutine Simulation_initBlock(blockID)

   use Simulation_data
 
   use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                              Grid_getCellCoords, &
                              Grid_getBlkPtr,     &
                              Grid_releaseBlkPtr, &
                              Grid_getDeltas
   use RadTrans_interface, ONLY: RadTrans_mgdEFromT
 
   implicit none
 
#include "constants.h"
#include "Flash.h"
 
 
   !!$ Arguments -------------------
   integer, intent(in) :: blockID
   !!$------------------------------
 
   integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ
   integer :: axis(MDIM)
   integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
   real :: xx, yy, zz, rr, tradActual
   real, allocatable, dimension(:) :: xCoord,yCoord,zCoord
   real :: tempinit, bxinit, byinit, bzinit
   real :: enerZone, ekinZone, eintZone
   real, pointer, dimension(:,:,:,:) :: solnData, facexData,faceyData,facezData
   real :: delta(3), dx, dy, dz
 
 
   ! dump some output to stdout listing the paramters
 !!$   if (sim_meshMe == MASTER_PE) then
 !!$1    format (1X, 1P, 4(A7, E13.7, :, 1X))
 !!$2    format (1X, 1P, 2(A7, E13.7, 1X), A7, I13)
 !!$  endif
 
   call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
 

   sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
   sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
   sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1
 
   allocate(xCoord(sizeX), stat=istat)
   allocate(yCoord(sizeY), stat=istat)
   allocate(zCoord(sizeZ), stat=istat)
 
   xCoord  = 0.0
   yCoord  = 0.0
   zCoord  = 0.0

 
   if (NDIM == 3) call Grid_getCellCoords(KAXIS, blockID, CENTER,sim_gCell, zCoord, sizeZ)
   if (NDIM >= 2) call Grid_getCellCoords(JAXIS, blockID, CENTER,sim_gCell, yCoord, sizeY)
   call Grid_getCellCoords(IAXIS, blockID, CENTER,     sim_gCell, xCoord,  sizeX)
 
   call Grid_getDeltas(blockID, delta)
   dx = delta(IAXIS)
   dy = delta(JAXIS)
   dz = delta(KAXIS)
 !------------------------------------------------------------------------------
 
   call Grid_getBlkPtr(blockID,solnData,CENTER)
 
#if NFACE_VARS > 0
   if (sim_killdivb) then
      call Grid_getBlkPtr(blockID,facexData,FACEX)
      call Grid_getBlkPtr(blockID,faceyData,FACEY)
      if (NDIM == 3) call Grid_getBlkPtr(blockID,facezData,FACEZ)
   endif
#endif
 
   ! Convert units
   tempinit = sim_tempinit*1.e3*11605.   ! keV --> K
   bxinit = 1.!sim_bxinit*1.e4/sqrt(4*PI)   ! T --> G
   byinit = sim_byinit*1.e4/sqrt(4*PI)   ! T --> G
   bzinit = sim_bzinit*1.e4/sqrt(4*PI)   ! T --> G
 
   ! Loop over cells in the block.
   do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
      zz = zCoord(k)
      
      do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
         yy = yCoord(j)
 
         do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
            xx  = xCoord(i)
 
            axis(IAXIS) = i
            axis(JAXIS) = j
            axis(KAXIS) = k
 
            if (NDIM == 1) rr = xx
            if (NDIM == 2) rr = sqrt(xx**2. + yy**2.)
            if (NDIM == 3) rr = sqrt(xx**2. + yy**2. + zz**2.)
 
            solnData(DENS_VAR,i,j,k)  = sim_rhoinit
            solnData(VELX_VAR,i,j,k)  = 0.0
            solnData(VELY_VAR,i,j,k)  = 0.0
            solnData(VELZ_VAR,i,j,k)  = 0.0
            solnData(TEMP_VAR,i,j,k)  = tempinit
 
#ifdef FLASH_UHD_3T
            solnData(TELE_VAR,i,j,k)  = tempinit
            solnData(TION_VAR,i,j,k)  = tempinit
            call RadTrans_mgdEFromT(blockID, axis, tempinit, tradActual)
            solnData(TRAD_VAR,i,j,k)  = tradActual
#endif
 
            select case (sim_gaussComp)
            case (0)
               solnData(MAGX_VAR,i,j,k)  = bxinit*exp(-yy**2./(0.01*sim_ymax))
               solnData(MAGY_VAR,i,j,k)  = byinit
               solnData(MAGZ_VAR,i,j,k)  = bzinit
            case (1)
               solnData(MAGX_VAR,i,j,k)  = bxinit
               solnData(MAGY_VAR,i,j,k)  = byinit*exp(-xx**2./(0.01*sim_xmax))
               solnData(MAGZ_VAR,i,j,k)  = bzinit
            case (2)
               solnData(MAGX_VAR,i,j,k)  = bxinit
               solnData(MAGY_VAR,i,j,k)  = byinit
               if (sim_geometry == CYLINDRICAL) then
                  !! Need to multiply by xx for a Bphi profile to make sense with BC
                  solnData(MAGZ_VAR,i,j,k)  = bzinit*xx*exp(-(xx-0.5*sim_xmax)**2./(0.01*sim_xmax))
               else
                  solnData(MAGZ_VAR,i,j,k)  = bzinit*exp(-xx**2./(0.01*sim_xmax))
               endif
            end select
 
#if NFACE_VARS > 0
            !! Only have face-valued fields when NDIM >= 2
            if (sim_killdivb) then
               select case (sim_gaussComp)
               case (0)
                  facexData(MAG_FACE_VAR,i,j,k) = byinit
                  faceyData(MAG_FACE_VAR,i,j,k) = (1/(4 * PI * res_constantPerpendicular * toffset)) * &
                  exp(-((xx-5)**2.)/(4*res_constantPerpendicular*toffset)) * bxinit
                  if (NDIM == 3) facezData(MAG_FACE_VAR,i,j,k) = bzinit
               case (1)
                  facexData(MAG_FACE_VAR,i,j,k) = bxinit
                  faceyData(MAG_FACE_VAR,i,j,k) = byinit*exp(-xx**2./(0.1*sim_xmax))
                  if (NDIM == 3) facezData(MAG_FACE_VAR,i,j,k) = bzinit
               case (2)
                  facexData(MAG_FACE_VAR,i,j,k) = bxinit
                  faceyData(MAG_FACE_VAR,i,j,k) = byinit
                  if (NDIM == 3) facezData(MAG_FACE_VAR,i,j,k) = bzinit*exp(-xx**2./(0.1*sim_xmax))
               end select
#ifdef MAGI_FACE_VAR
               facexData(MAGI_FACE_VAR,i,j,k) = 0.
               faceyData(MAGI_FACE_VAR,i,j,k) = 0.
               if (NDIM == 3) facezData(MAGI_FACE_VAR,i,j,k) = 0.
#endif
            endif
#endif
 
            solnData(MAGP_VAR,i,j,k)  = 0.5*(solnData(MAGX_VAR,i,j,k) **2 &
                                           + solnData(MAGY_VAR,i,j,k) **2 &
                                           + solnData(MAGZ_VAR,i,j,k) **2)
 
            solnData(DUMY_SPEC,i,j,k) = 1.
            solnData(GAME_VAR,i,j,k) = sim_gamma
            solnData(GAMC_VAR,i,j,k) = sim_gamma
 
 
         enddo
      enddo
   enddo
   do k=blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
      i=blkLimitsGC(HIGH,IAXIS)+1
      do j=blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
         facexData(MAG_FACE_VAR,i,j,k)= byinit
      enddo

      j=blkLimitsGC(HIGH,JAXIS)+1
      do i=blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
         xx  = xCoord(i)
         faceyData(MAG_FACE_VAR,i,j,k)=(1/(4 * PI * res_constantPerpendicular * toffset)) * &
         exp(-((xx-5)**2.)/(4*res_constantPerpendicular*toffset)) * bxinit
      enddo
   enddo

   do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
      k = blkLimitsGC(HIGH,KAXIS)+1
      do i=blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
         facezData(MAG_FACE_VAR,i,j,k)=bzinit
      enddo
   enddo

   !! Calculate DIVB
   do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
      do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
         do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
            
#if NDIM == 1
            solnData(DIVB_VAR,i,j,k) = 0.
#elif NDIM >= 2
            solnData(DIVB_VAR,i,j,k)= &
                      (facexData(MAG_FACE_VAR,i+1,j,  k  ) - facexData(MAG_FACE_VAR,i,j,k))/dx &
                    + (faceyData(MAG_FACE_VAR,i,  j+1,k  ) - faceyData(MAG_FACE_VAR,i,j,k))/dy
#if NDIM == 3
            solnData(DIVB_VAR,i,j,k)= solnData(DIVB_VAR,i,j,k) &
                    + (facezData(MAG_FACE_VAR,i,  j,  k+1) - facezData(MAG_FACE_VAR,i,j,k))/dz
            solnData(MAGX_VAR,i,j,k) = 0.5*(facexData(MAG_FACE_VAR,i+1,j,k)+facexData(MAG_FACE_VAR,i,j,k))
            solnData(MAGY_VAR,i,j,k) = 0.5*(faceyData(MAG_FACE_VAR,i,j+1,k)+faceyData(MAG_FACE_VAR,i,j,k))
            solnData(MAGZ_VAR,i,j,k) = 0.5*(facezData(MAG_FACE_VAR,i,j,k+1)+facezData(MAG_FACE_VAR,i,j,k))
#endif
#endif
         enddo
      enddo
   enddo
 
 
   ! Release pointer
   call Grid_releaseBlkPtr(blockID,solnData,CENTER)
 
#if NFACE_VARS > 0
   if (sim_killdivb) then
      call Grid_releaseBlkPtr(blockID,facexData,FACEX)
      call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
      if (NDIM == 3) call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
   endif
#endif
 
 
   deallocate(xCoord)
   deallocate(yCoord)
   deallocate(zCoord)
   
 end subroutine Simulation_initBlock
 