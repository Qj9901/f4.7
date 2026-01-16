!!****if* source/physics/sourceTerms/Circuit/CircuitMain/Constant/Circuit
!!
!! NAME
!!
!!  Circuit
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(real(IN) :: dt, dtOld,  
!!                real(IN) :: stime) 
!!
!! DESCRIPTION
!!  Returns load current as the runtime parameter circ_currConstant
!!
!!  
!!
!! ARGUMENTS
!!
!!   dt -- current time step
!!   stime -- current time
!!
!!
!!***

subroutine Circuit(dt, dtOld, stime)
  use Circuit_data

  implicit none
#include "Flash_mpi.h"
#include "constants.h"
#include "Flash.h"
  real, intent(in) :: dt, dtOld,  stime

  real :: current

  if (.not. circ_useCircuit) return

  current = circ_currConstant

  !! Store current in globally-accessible variable
  circ_IloadOld = current
  circ_IloadNew = current

  return

end subroutine Circuit 
