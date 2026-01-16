!!****if* source/Simulation/SimulationMain/magnetoHD/SZP/Simulation_restrictTemps
!!
!! NAME
!!  Simulation_restrictTemps
!!
!!
!! SYNOPSIS
!!  Simulation_restrictTemps( integer(IN) :: blkcnt,
!!                              integer(IN) :: blklst(blkcnt))
!!
!! DESCRIPTION
!!  This routine is called to set temperature floors and ceilings
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!
!!***
subroutine Simulation_restrictTemps(blkcnt, blklst)
  use Simulation_data, ONLY: sim_vacu_maxTemp, sim_vacu_minTemp

  use MagneticResistivity_data, ONLY: res_vacFrac, res_vacDens

  use Grid_interface,  ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, Grid_releaseBlkPtr
  use Eos_interface, ONLY : Eos_wrapped, Eos
  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)

  integer :: blkLimitsGC(LOW:HIGH,MDIM)
  integer :: blkLimits(LOW:HIGH,MDIM)
  integer :: i, j, k, lb, blockID
  real, pointer, dimension(:,:,:,:) :: solnVec
  logical :: tempChanged
  real :: oldTemp
  integer :: EosMode


     !! Custom temperature floor and ceiling from MACH2 setup
     do lb = 1, blkcnt
        blockID = blklst(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)

        tempChanged = .false.
        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)
                 if (solnVec(DENS_VAR,i,j,k) < res_vacDens) then
                    oldTemp = solnVec(TEMP_VAR,i,j,k)
                    solnVec(TEMP_VAR,i,j,k) = min(solnVec(TEMP_VAR,i,j,k),sim_vacu_maxTemp)
                    solnVec(TEMP_VAR,i,j,k) = max(solnVec(TEMP_VAR,i,j,k),sim_vacu_minTemp)
                    if (oldTemp /= solnVec(TEMP_VAR,i,j,k)) tempChanged = .true.
                 end if
              enddo
           enddo
        enddo

        call Grid_releaseBlkPtr(blockID, solnVec)
        !! Call Eos again if the temperature has been changed by floor or ceiling
        !! This ensures that the pressures are consistent with the changed temperature
        if (tempChanged) then
           EosMode = MODE_DENS_TEMP  
           call Eos_wrapped(EosMode, blkLimits, blklst(lb))         
        endif
     enddo

  return

end subroutine Simulation_restrictTemps

