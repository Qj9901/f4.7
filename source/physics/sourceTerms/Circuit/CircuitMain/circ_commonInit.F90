!!****if* source/physics/sourceTerms/Circuit/CircuitMain/circ_commonInit
!!
!! NAME
!!
!!  circ_commonInit
!!
!! SYNOPSIS
!!
!!  call circ_commonInit()
!!
!! DESCRIPTION
!!
!!  Initialize shared data that can be used by all Circuit implementations
!!
!! ARGUMENTS
!!
!!  none
!!
!!
!!***
subroutine circ_commonInit
  use circ_commonData
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use Driver_interface, ONLY : Driver_getMype, Driver_getComm
  use IO_interface, ONLY : IO_getScalar

  implicit none

#include "constants.h"
#include "Flash.h"

  call RuntimeParameters_get("useCircuit", circ_useCircuit)

  !! Everybody should know these
  call Driver_getMype(MESH_COMM,circ_meshMe)
  call Driver_getComm(GLOBAL_COMM,circ_globalComm)

  call RuntimeParameters_get("restart", circ_restart)

  if (circ_restart) then
     call IO_getScalar("circ_Iload", circ_IloadOld)
     circ_IloadNew = circ_IloadOld
  else
     !! The current that other units may want to know (initialized to zero)
     circ_IloadOld = 0.
     circ_IloadNew = 0.
  endif

end subroutine circ_commonInit
