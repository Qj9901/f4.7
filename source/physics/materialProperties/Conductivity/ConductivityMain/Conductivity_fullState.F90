!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Conductivity_fullState
!!
!! NAME
!!  Conductivity_fullState
!!
!! SYNOPSIS
!!  call Conductivity_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                     OPTIONAL,real(out)   :: isochoricCond,
!!                     OPTIONAL,real(out)   :: diffCoeff,
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!  Returns thermal conductivity and/or diffusivity coefficients.
!!
!!  This version of Conductivity_fullState is only called when an anisotropic
!!  Conductivity implementation is being used, but the user wants to do isotropic
!!  conduction.  Therefore, it will only return the parallel component.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   isochoricCond  :   isochoric conductivity
!!   diffCoeff :   diffusion coefficient ( = isochoricCond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!
!!
!!***

#include "Flash.h"

subroutine Conductivity_fullState(solnVec,isochoricCond,diffCoeff,component)
  use Conductivity_interface, ONLY: Conductivity_anisoFullState

  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: diffCoeff
  real,    OPTIONAL, intent(OUT)  :: isochoricCond
  integer, OPTIONAL, intent(IN) :: component

  real, pointer, dimension(:) :: solnVecLoc
  real :: isochoricCondLoc(3), diffCoeffLoc(3)
  integer :: componentLoc
  integer :: tempToUse

  solnVecLoc => solnVec
  isochoricCondLoc(:) = 0.0
  diffCoeffLoc(:) = 0.0
  tempToUse = TEMP_VAR
  
#if defined(DENS_VAR) && defined(TEMP_VAR)
  if (present(component)) then
     componentLoc = component
  else
     componentLoc = 0
  end if

  select case (componentLoc)
     case(1)
#ifdef TION_VAR
        tempToUse = TION_VAR
#endif
     case(2)
#ifdef TELE_VAR
        tempToUse = TELE_VAR
#endif
     case(3)
#ifdef TRAD_VAR
        tempToUse = TRAD_VAR
#endif
     end select

  !! get conductivity
  call Conductivity_anisoFullState(solnVecLoc,isochoricCondLoc,diffCoeffLoc,componentLoc)

#endif

  !! only use parallel component to do isotropic conduction with an anisotropic implementation
  !if(present(isochoricCond)) isochoricCond = isochoricCondLoc(1)
  !if(present(diffCoeff)) diffCoeff = diffCoeffLoc(1)

  !! Use perpendicular component because of presence of B-field
  if(present(isochoricCond)) isochoricCond = isochoricCondLoc(2)
  if(present(diffCoeff)) diffCoeff = diffCoeffLoc(2)

end subroutine Conductivity_fullState

