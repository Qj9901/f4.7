!!****if* source/Simulation/SimulationMain/magnetoHD/NohCylindrical/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  Simulation_data()
!!
!!  Stores the local data for Simulation setup: Cylindrical Noh
!!  
!!  Reference: Velikovich et al. Phys. Plasmas 19 (2012), 012707
!!
!!***

module Simulation_data

  implicit none
#include "constants.h"
  
  !! *** Runtime Parameters *** !!
  character (len = MAX_STRING_LENGTH), save :: sim_in_filename
  character (len = MAX_STRING_LENGTH), save :: sim_solnFile

  real, save    :: sim_gamma
  real, save    :: sim_smallP
  real, save    :: sim_xMin, sim_xMax, sim_yMin, sim_yMax, sim_zMin, sim_zMax
  real, save    :: sim_UnitDensity
  real, save    :: sim_UnitVelocity
  real, save    :: sim_UnitLength

  logical, save :: sim_gCell, sim_killdivb

  integer, save :: sim_meshM

  real, save    :: in_RMult, in_ZMult, in_DensMult, in_TeleMult, in_MagzMult
  real, save    :: sim_DeltaM0, sim_KM0
  real, save    :: in_DensFloor, in_TeleFloor, in_AfFloor

  real, save    :: sim_vacu_maxTemp, sim_vacu_minTemp
  real, save    :: sim_vaccond
  
end module Simulation_data
