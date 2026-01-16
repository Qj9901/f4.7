!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Spitzer/Conductivity_fullState
!!
!! NAME
!!
!!  Conductivity_fullState
!!
!! SYNOPSIS
!!  call Conductivity_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                     OPTIONAL,real(out)   :: cond,
!!                     OPTIONAL,real(out)   :: diff_coeff,
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!   Thermal conductivity and diffusion coefficient given by
!!   Spitzer (1962)
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   cond       :   conductivity
!!   diff_coeff :   diffusion coefficient ( = cond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are reqested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!  NOTES
!!   See: Spitzer L. 1962, In: `Physics of fully ionized gases', 
!!   (New York: Wiley Interscience)
!!
!!  MODIFICATION HISTORY
!!   Written by: S. ORLANDO October 2001
!!   Modified for FLASH3: K. Weide March 2008
!!                        K. Weide Feb   2019 - simplified, use cond_getCv
!!                        E. Hansen July 2020 - new fullState version
!!***



subroutine Conductivity_fullState(solnVec,cond,diff_coeff,component)
  use Conductivity_data, ONLY: cond_useConductivity
  use cond_interface,ONLY: cond_getCv
  implicit none
  
#include "Flash.h"
  
  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(OUT) ::  diff_coeff, cond
  integer, OPTIONAL, intent(IN) :: component

  real :: xtemp, xden, condLoc, diff_coeffLoc
  integer :: componentLoc, tempToUse

  real, parameter :: ck = 9.2e-7
  real, parameter :: cexp = 2.5

  
#if defined(DENS_VAR) && defined(TEMP_VAR)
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
     call Driver_abortFlash("[Conductivity_fullState] Spitzer conductivity does not work with radiation")
#endif
  end select

  if (cond_useConductivity) then
     xden = solnVec(DENS_VAR)
     xtemp = solnVec(tempToUse)

     condLoc       = ck*xtemp**cexp

     diff_coeffLoc = condLoc/(xden*cond_getCv(component=component,solnVec=solnVec))
  
  else
     condLoc = 0.0
     diff_coeffLoc = 0.0
  end if

#endif

  if(present(cond)) cond = condLoc
  if(present(diff_coeff)) diff_coeff = diff_coeffLoc

end subroutine Conductivity_fullState

