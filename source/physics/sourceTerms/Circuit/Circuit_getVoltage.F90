!!****if* source/physics/sourceTerms/Circuit/Circuit_getVoltage
!!
!! NAME
!!  Circuit_getVoltage
!!
!!
!! SYNOPSIS
!!  Circuit_getVoltage(integer(IN) :: time,
!!                     integer(OUT) :: voltage)
!!
!! DESCRIPTION
!! Calculates voltage based on requested time
!!
!! This is a stub.
!!  
!! ARGUMENTS
!!  time - simulation time
!!  voltage - return voltage
!!
!!***

subroutine Circuit_getVoltage(time, voltage)
  implicit none

  real, intent(in) :: time
  real, intent(out) :: voltage

  voltage = 0.
  return
end subroutine Circuit_getVoltage  
