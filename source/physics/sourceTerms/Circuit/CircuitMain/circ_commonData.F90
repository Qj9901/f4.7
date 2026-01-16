!!****if* source/physics/sourceTerms/Circuit/CircuitMain/circ_commonData
!!
!! NAME
!!
!!  circ_commonData
!!
!! SYNOPSIS
!!
!!  use circ_commonData
!!
!! DESCRIPTION
!!
!!  Private local data that is common to all Circuit implementations
!!
!!
!!***

Module circ_commonData

  implicit none

  logical, save::  circ_useCircuit
  
  integer, save::  circ_meshMe
  integer, save::  circ_globalComm

  !! The current that other units may want to know
  real, save :: circ_IloadOld
  real, save :: circ_IloadNew

  logical, save :: circ_restart

end Module circ_commonData
