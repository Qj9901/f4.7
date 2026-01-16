!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/SpitzerHighZ/MagneticResistivity_init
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
  use MagneticResistivity_data, ONLY: res_meshMe
  use MagneticResistivity_data, ONLY: res_mele
  use MagneticResistivity_data, ONLY: res_qele
  use MagneticResistivity_data, ONLY: res_navo
  use MagneticResistivity_data, ONLY: res_boltz
  use MagneticResistivity_data, ONLY: res_speedlt
  use MagneticResistivity_data, ONLY: res_ieTimeCoef
  use MagneticResistivity_data, ONLY: res_mUnit
  use MagneticResistivity_data, ONLY: res_coef
  use MagneticResistivity_data, ONLY: res_maxRes
  use MagneticResistivity_data, ONLY: res_vacSpec, res_vacSpecVar, &
                                      res_vacDens, res_vacFrac, res_vacRes


  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Simulation_interface, ONLY : Simulation_mapIntToStr, Simulation_mapStrToInt
  use Driver_interface, ONLY : Driver_getMype

  implicit none

#include "Flash.h"
#include "constants.h"

  character (len=MAX_STRING_LENGTH) :: spec_str
  character (len=MAX_STRING_LENGTH) :: rtpar
  integer :: i

  ! Everybody should know this
  call Driver_getMype(MESH_COMM,res_meshMe)

  call RuntimeParameters_get("res_ieTimeCoef", res_ieTimeCoef)
  call RuntimeParameters_get("UnitSystem", res_mUnit)
  call RuntimeParameters_get("res_coef", res_coef)
  call RuntimeParameters_get("res_maxRes", res_maxRes)
  if (res_maxRes < 0.0) then
     res_maxRes = HUGE(res_maxRes) ! Disable ceiling if RP res_maxRes is given as a negative number
  end if

  call RuntimeParameters_get("res_vacSpec", res_vacSpec)
  call RuntimeParameters_get("res_vacDens", res_vacDens)
  call RuntimeParameters_get("res_vacFrac", res_vacFrac)
  call RuntimeParameters_get("res_vacRes", res_vacRes)
#ifdef SPECIES_SETUPVAR
  call Simulation_mapStrToInt(trim(res_vacSpec),res_vacSpecVar,MAPBLOCK_UNK)     
#else
  res_vacSpecVar = NONEXISTENT
#endif


  ! Set physical constants:
  call PhysicalConstants_get("electron mass",res_mele)
  call PhysicalConstants_get("electron charge",res_qele)
  call PhysicalConstants_get("speed of light",res_speedlt)
  call PhysicalConstants_get("Avogadro", res_navo)
  call PhysicalConstants_get("Boltzmann",res_boltz)

end subroutine MagneticResistivity_init

