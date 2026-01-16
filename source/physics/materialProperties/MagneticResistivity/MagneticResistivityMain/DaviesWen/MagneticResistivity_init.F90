!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/MagneticResistivity_init
!!
!! NAME
!!
!!  MagneticResistivity_init
!!
!! SYNOPSIS
!!
!!  MagneticResistivity_init()
!!
!! DESCRIPTION
!!
!!
!! ARGUMENTS
!!
!!
!!
!!
!!***
subroutine MagneticResistivity_init
  use MagneticResistivity_data, ONLY: res_mele, res_qele, res_navo, &
                                      res_boltz, res_speedlt, res_meshMe
  use MagneticResistivity_data, ONLY: res_ieTimeCoef, res_mUnit, &
                                      res_coef, res_maxRes
  use MagneticResistivity_data, ONLY: res_addAnomRes, res_anomCoef, &
                                      res_vacSpec, res_vacSpecVar, &
                                      res_vacDens, res_vacRes, res_vacFrac, res_maxZ

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Simulation_interface, ONLY : Simulation_mapIntToStr, Simulation_mapStrToInt

  implicit none

#include "Flash.h"
#include "constants.h"

  integer                           :: i
  character (len=20)                :: spec_str
  character (len=MAX_STRING_LENGTH) :: rtpar

  ! Everybody should know this
  call Driver_getMype(MESH_COMM,res_meshMe)

  call RuntimeParameters_get("res_ieTimeCoef", res_ieTimeCoef)
  call RuntimeParameters_get("UnitSystem", res_mUnit)
  call RuntimeParameters_get("res_coef", res_coef)
  call RuntimeParameters_get("res_maxRes", res_maxRes)
  if (res_maxRes < 0.0) then
     res_maxRes = HUGE(res_maxRes) ! Disable ceiling if RP res_maxRes is given as a negative number
  end if
  call RuntimeParameters_get("res_addAnomRes", res_addAnomRes)
  call RuntimeParameters_get("res_anomCoef", res_anomCoef)
  call RuntimeParameters_get("res_vacSpec", res_vacSpec)
  call RuntimeParameters_get("res_vacDens", res_vacDens)
  call RuntimeParameters_get("res_vacRes", res_vacRes)
  call RuntimeParameters_get("res_vacFrac", res_vacFrac)

#ifdef FLASH_MULTISPECIES
  call Simulation_mapStrToInt(res_vacSpec,res_vacSpecVar,MAPBLOCK_UNK)     
#else
  call RuntimeParameters_get("eos_singleSpeciesZ", res_maxZ)
  res_vacSpecVar = NONEXISTENT
#endif

  ! Set physical constants:
  call PhysicalConstants_get("electron mass",res_mele)
  call PhysicalConstants_get("electron charge",res_qele)
  call PhysicalConstants_get("speed of light",res_speedlt)
  call PhysicalConstants_get("Avogadro", res_navo)
  call PhysicalConstants_get("Boltzmann",res_boltz)

end subroutine MagneticResistivity_init

