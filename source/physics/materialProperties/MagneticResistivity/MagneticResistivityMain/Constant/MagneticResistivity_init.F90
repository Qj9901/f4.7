!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/MagneticResistivity_init
!!
!! NAME
!!  MagneticResistivity_init
!!
!! SYNOPSIS
!!  MagneticResistivity_init()
!!
!! DESCRIPTION
!!  Initialize constant magnetic resistivity.
!!
!! ARGUMENTS
!!
!!***

subroutine MagneticResistivity_init()

  use MagneticResistivity_data
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use Simulation_interface, ONLY : Simulation_mapIntToStr, Simulation_mapStrToInt

  implicit none

#include "constants.h"
  
  character (len=20)                :: spec_str
  character (len=MAX_STRING_LENGTH) :: rtpar
  integer :: i

  ! Everybody should know these
  

  call RuntimeParameters_get("resistivity", mResistivity)
  call RuntimeParameters_get("UnitSystem",  mUnit)
  call RuntimeParameters_get("res_constantParallel", res_constantParallel)
  call RuntimeParameters_get("res_constantPerpendicular", res_constantPerpendicular)
  call RuntimeParameters_get("res_constantCross", res_constantCross)

  call RuntimeParameters_get("res_vacSpec", res_vacSpec)
  call RuntimeParameters_get("res_vacDens", res_vacDens)
  call RuntimeParameters_get("res_vacFrac", res_vacFrac)
  call RuntimeParameters_get("res_vacRes", res_vacRes)
#ifdef FLASH_MULTISPECIES
  call Simulation_mapStrToInt(res_vacSpec,res_vacSpecVar,MAPBLOCK_UNK)     
#else
  res_vacSpecVar = NONEXISTENT
#endif

  return
end subroutine MagneticResistivity_init
