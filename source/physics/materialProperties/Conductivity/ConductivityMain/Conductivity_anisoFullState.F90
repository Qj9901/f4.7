!!****f* source/physics/materialProperties/Conductivity/ConductivityMain/Conductivity_anisoFullState
!!
!! NAME
!!  Conductivity_anisoFullState
!!
!! SYNOPSIS
!!  call Conductivity_anisoFullState(real(in)    :: solnVec(NUNK_VARS),
!!                     OPTIONAL,real(out)   :: isochoricCond(3),
!!                     OPTIONAL,real(out)   :: diffCoeff(3),
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!  Returns thermal conductivity and/or diffusivity coefficients.
!!
!!  This version of Conductivity_anisoFullState is only called when an isotropic
!!  Conductivity implementation is being used, but the user has turned on anisotropic
!!  conductivity. Therefore, it will return the same conductivity for parallel
!!  and perpendicular components, and zero for the cross component.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   isochoricCond  :   isochoric conductivities (parallel, perpendicular, cross)
!!   diffCoeff :   diffusion coefficients ( = isochoricCond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine Conductivity_anisoFullState(solnVec,isochoricCond,diffCoeff,component)
  use Conductivity_interface, ONLY: Conductivity_fullState
  use cond_commonData, ONLY: cond_useConductivity, cond_meshMe

  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
  real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
  integer, OPTIONAL, intent(IN) :: component

  !! "local" variables are used to pass to/from Conductivity_fullState
  real :: isochoricCondLoc(3), diffCoeffLoc(3)
  real :: condLoc, diffLoc
  integer :: componentLoc, tempToUse
  logical :: useTion, useTele
  real, pointer, dimension(:) :: solnVecLoc
  logical, save :: firstCallEle = .true.
  logical, save :: firstCallIon = .true.

  solnVecLoc => solnVec
  isochoricCondLoc(:) = 0.0
  diffCoeffLoc(:) = 0.0

  if (present(component)) then
     componentLoc = component
  else
     componentLoc = 0
  end if

  tempToUse = TEMP_VAR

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
     call Driver_abortFlash("[Conductivity_anisoFullState] Anisotropic conductivity does not work with radiation")
#endif
  end select

#ifdef TION_VAR
  useTion = (tempToUse == TION_VAR)
#else
  useTion = .FALSE.
#endif
#ifdef TELE_VAR
  useTele = (tempToUse == TELE_VAR)
#else
  useTele = .FALSE.
#endif

  !! output warning messages
  if (cond_useConductivity) then
     if(useTele .or. tempToUse == TEMP_VAR) then
        if (cond_meshMe == MASTER_PE .and. firstCallEle) then
           write(6,*) 'WARNING: [Conductivity_anisoFullState] Conductivity implementation is not'
           write(6,*) '  intended for anisotropic electron conductivity (or anisotropic 1T conductivity).'
           write(6,*) '  Consider setting diff_anisoCondForEle to false, or using a different implementation.'
           firstCallEle = .false.
        end if
     elseif(useTion) then
        if (cond_meshMe == MASTER_PE .and. firstCallIon) then
           write(6,*) 'WARNING: [Conductivity_anisoFullState] Conductivity implementation is not'
           write(6,*) '  intended for anisotropic ion conductivity.'
           write(6,*) '  Consider setting diff_anisoCondForIon to false, or using a different implementation.'
           firstCallIon = .false.
        end if
     end if
  end if

  !! get conductivity
  call Conductivity_fullState(solnVecLoc,condLoc,diffLoc,componentLoc)

  !! set parallel and perpendicular components equal, cross component to zero
  if(present(isochoricCond)) isochoricCond(:) = (/ condLoc, condLoc, 0.0 /)
  if(present(diffCoeff)) diffCoeff(:) = (/ diffLoc, diffLoc, 0.0 /)

end subroutine Conductivity_anisoFullState
