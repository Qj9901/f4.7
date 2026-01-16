!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/SpitzerHighZ/MagneticResistivity_data
!!
!! NAME
!!
!!  MagneticResistivity_data
!!
!! SYNOPSIS
!!
!!  use MagneticResistivity_data
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Spitzer MagneticResistivity implementation.
!!
!!
!!***

Module MagneticResistivity_data

  implicit none

#include "constants.h"

  integer, save::  res_meshMe
  
  ! Storage for some physical constants:
  real, save :: res_mele       ! Electron mass (grams)
  real, save :: res_qele       ! Proton charge (esu)
  real, save :: res_navo       ! Avogadros number
  real, save :: res_speedlt    ! Speed of light (cm/s)
  real, save :: res_boltz      ! Boltzmann's constant (ergs/K)
  real, save :: res_ieTimeCoef ! Ion/electron equilibration time coefficient
  real, save :: res_coef       ! Resistivity scaling coefficient
  real, save :: res_maxRes     ! Ceiling value
  character(len=MAX_STRING_LENGTH), save :: res_vacSpec    ! species for which cells are treated as vacuum
  integer, save :: res_vacSpecVar          ! species index in UNK array for which cells are treated as vacuum
  real, save :: res_vacDens    ! density at which cells are treated as vacuum
  real, save :: res_vacFrac    ! mass fraction at which cells are treated as vacuum
  real, save :: res_vacRes     ! anomalous vacuum resistivity added to total
                               ! resistivity for vacuum cells

  character(4), save :: res_mUnit ! Unit system

end Module MagneticResistivity_data
