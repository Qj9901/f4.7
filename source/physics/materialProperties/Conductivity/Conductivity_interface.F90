!!****h* source/physics/materialProperties/Conductivity/Conductivity_interface
!! NAME
!!  Conductivity_interface
!!
!! SYNOPSIS
!!  USE Conductivity_interface, ONLY: Conductivity, Conductivity_anisoFullState
!!
!! DESCRIPTION
!!  This is the interface module for the Conductivity Unit that defines its
!!  public interfaces.
!!***

#include "Flash.h"

module Conductivity_interface
  interface

     subroutine Conductivity_init()
     
     end subroutine Conductivity_init
  end interface

  interface
     subroutine Conductivity_finalize()
     end subroutine Conductivity_finalize
  end interface
  
  interface Conductivity

     subroutine Conductivity(xtemp,xden,massfrac,isochoricCond,diff_coeff,component)

       real, intent(IN)   :: xtemp
       real, intent(IN)   :: xden
       real, intent(OUT)  :: diff_coeff
       real, intent(OUT)  :: isochoricCond
       real, intent(IN) :: massfrac(NSPECIES)
       integer, intent(IN) :: component

     end subroutine Conductivity

     subroutine Conductivity_fullState(solnVec,isochoricCond,diffCoeff,component)

       real,    target,   intent(IN) :: solnVec(NUNK_VARS)
       real,    OPTIONAL, intent(OUT)  :: diffCoeff
       real,    OPTIONAL, intent(OUT)  :: isochoricCond
       integer, OPTIONAL, intent(IN) :: component

     end subroutine Conductivity_fullState

  end interface

  interface
     subroutine Conductivity_anisoFullState(solnVec,isochoricCond,diffCoeff,component)

       real,    target,   intent(IN) :: solnVec(NUNK_VARS)
       real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
       real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
       integer, OPTIONAL, intent(IN) :: component

     end subroutine Conductivity_anisoFullState
  end interface

  interface
     subroutine Cond_unitTest(fileUnit, perfect)
      integer, intent(in)         :: fileUnit
      logical, intent(inout)      :: perfect
     end subroutine Cond_unitTest
  end interface


end module Conductivity_interface
