!!****if* source/physics/sourceTerms/Circuit/Circuit_fluxCalc
!!
!! NAME
!!  Circuit_fluxCalc
!!
!!
!! SYNOPSIS
!!  Circuit_fluxCalc(integer(IN) :: blkcnt,
!!                   integer(IN) :: blklst(blkcnt),
!!                   integer(INOUT) :: fluxNew)
!!
!! DESCRIPTION
!!  Calculates magnetic flux for circuit model.
!!  Used to determine induced voltage.
!!
!! This is a stub.
!!  
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  fluxNew - new magnetic flux 
!!
!!***

subroutine Circuit_fluxCalc(blkcnt, blklst, fluxNew)

  implicit none
#include "Flash_mpi.h"
#include "constants.h"
#include "Flash.h"
  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(inout) :: fluxNew

  return
end subroutine Circuit_fluxCalc
