!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/JiHeld/Conductivity
!!
!! NAME
!!  Conductivity
!!
!! SYNOPSIS
!!  call Conductivity(real, intent(IN)  :: xtemp,
!!                    real, intent(IN)  :: xden,
!!                    real, dimension(NSPECIES), intent(IN)  :: massfrac,
!!                     OPTIONAL,real(out)   :: isochoricCond,
!!                     OPTIONAL,real(out)   :: diffCoeff,
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!! Computes the Ji-Held electron and ion conductivities for all materials,
!! with arbitrary Z. The specific equations used here all
!! come from Ji & Held, Phys. Plasmas 20, 042144, 2013.
!!
!!  Returns isotropic thermal conductivity and/or diffusivity coefficient,
!!  which is equivalent to the parallel component in the anisotropic implementation.
!!
!! ARGUMENTS
!!
!!   xtemp      :   temperature (in K)
!!   xden       :   density (in g/cm**3)
!!   massfrac   :   mass fractions of the composition
!!   isochoricCond  :   isochoric conductivities (parallel only)
!!   diffCoeff :   diffusion coefficients ( = isochoricCond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine Conductivity(xtemp,xden,massfrac,isochoricCond,diffCoeff,component)
  use cond_commonData, ONLY: cond_useConductivity, &
       cond_mele, cond_boltz, cond_qele
  use cond_commonData, ONLY: cond_navo
  use Eos_interface, ONLY: Eos_getAbarZbar
  use cond_interface,ONLY: cond_getCv
  use PlasmaState_interface, ONLY: PlasmaState_logLambda
#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif

  implicit none

  real, intent(IN) :: xtemp, xden
  real, dimension(NSPECIES), intent(IN) :: massfrac
  real, intent(OUT)  :: isochoricCond
  real, intent(OUT)  :: diffCoeff
  integer, intent(IN) :: component

  real :: parCondLoc

  real :: nele, mion, ll
  real :: abar, zbar
  real :: cv
  real :: tau
  real :: zfullFrac, zfull

  real :: mu, theta, zeta, deltapar, kappar

  if (cond_useConductivity) then
     call Eos_getAbarZbar(abar=abar,zbar=zbar,massFrac=massfrac)
     nele = zbar * xden * cond_navo / abar
     mion = abar / cond_navo

     call PlasmaState_logLambda(ELE_ELE, xtemp, xtemp, nele, mion, zbar, ll)

#ifdef FLASH_MULTISPECIES
     !! These are "full" values (i.e., average atomic number, not ionization state)
     call Multispecies_getSumFrac(Z,zfullFrac,massfrac)
     zfull = abar*zfullFrac
#else
     zfull = eos_singleSpeciesZ 
#endif

     !! tau here is equivalent to Braginskii, except multiplied by zbar          
     tau = (3*sqrt(cond_mele)*(cond_boltz*xtemp)**1.5) / &
           (4*sqrt(2*PI) * ll * cond_qele**4 * nele)

     kappar = (13.5*zfull**2 + 54.4*zfull + 25.2) / &
                 (zfull**3 + 8.35*zfull**2 + 15.2*zfull + 4.51) 

     parCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * kappar

     isochoricCond = parCondLoc

     cv = cond_getCv(xden,xtemp,component,massFrac)
     diffCoeff = isochoricCond/(xden*cv)

  else
     isochoricCond = 0.0
     diffCoeff = 0.0
  end if

end subroutine Conductivity

