!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/EppHain/Conductivity
!!
!! NAME
!!  Conductivity
!!
!! SYNOPSIS
!!  call Conductivity(real, intent(IN)  :: xtemp,
!!                    real, intent(IN)  :: xden,
!!                    real, dimension(NSPECIES), intent(IN)  :: massfrac,
!!                    OPTIONAL,real(out)   :: isochoricCond,
!!                    OPTIONAL,real(out)   :: diffCoeff,
!!                    OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!! Computes the Epperlein-Haines electron conductivity for all materials,
!! including those with Z > 1. The specific equations used here all
!! come from Epperlein & Haines, Phys. Fluids 29, 1029, 1986.
!! For ion conductivity, Braginskii's approximation is used, which does
!! not work as well for all values of Z (especially very small Z).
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

  real :: nele, mion, llee, llei
  real :: abar, zbar
  real :: cv
  real :: tau
  real :: zfullFrac, z2fullFrac, zfull, z2full, zeff

  real :: g0, g0p, g1p, c0p, c1p, c2p, g0pp, g1pp, c0pp, c1pp, c2pp


  if (cond_useConductivity) then
     call Eos_getAbarZbar(abar=abar,zbar=zbar,massFrac=massfrac)
     nele = zbar * xden * cond_navo / abar
     mion = abar / cond_navo

     call PlasmaState_logLambda(ELE_ELE, xtemp, xtemp, nele, mion, zbar, llee)
     call PlasmaState_logLambda(ELE_ION, xtemp, xtemp, nele, mion, zbar, llei)

#ifdef FLASH_MULTISPECIES
     !! These are "full" values (i.e., average atomic number, not ionization state)
     call Multispecies_getSumFrac(Z,zfullFrac,solnVec(SPECIES_BEGIN:SPECIES_END))
     zfull = abar*zfullFrac
     call Multispecies_getSumFrac(Z2,z2fullFrac,solnVec(SPECIES_BEGIN:SPECIES_END))
     z2full = abar*z2fullFrac
#else
     zfull = eos_singleSpeciesZ 
     z2full = zfull**2
#endif
     zeff = (z2full*llei) / (zfull*llee) 

     call cond_getEppHainCoeffs(zeff,g0,g0p,g1p,c0p,c1p,c2p,&
                                g0pp,g1pp,c0pp,c1pp,c2pp)

     !! tau here is equivalent to Braginskii
     tau = (3*sqrt(cond_mele)*(cond_boltz*xtemp)**1.5) / &
           (4*sqrt(2*PI) * llei * cond_qele**4 * zfull * nele)

     parCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * g0

     isochoricCond = parCondLoc

     cv = cond_getCv(xden,xtemp,component,massFrac)
     diffCoeff = isochoricCond/(xden*cv)

  else
     isochoricCond = 0.0
     diffCoeff = 0.0
  end if

end subroutine Conductivity

