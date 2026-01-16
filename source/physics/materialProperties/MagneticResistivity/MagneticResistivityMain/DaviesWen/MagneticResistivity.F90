!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/MagneticResistivity
!!
!! NAME
!!  MagneticResistivity
!!
!! SYNOPSIS
!!  call MagneticResistivity  (real(in)  :: dens,
!!                            real(in)   :: temp,
!!                            real (in)  :: xn(NSPECIES) ,
!!                            real(out)  :: magResist)
!!
!! DESCRIPTION
!!
!! Computes the DaviesWen electron Magnetic Resistivities for all materials,
!! including those with Z > 1. The expressions used here comes from
!! Davies, Wen, Ji & Held, 2020.
!!
!!  Returns Magnetic Resistivity resPar in magResist.
!!
!! ARGUMENTS
!!
!! ARGUMENTS
!!  temp      - Plasma temperature
!!  dens      - Plasma density
!!  xn        - Species
!!  magResist - Magnetic resistivity
!!
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine MagneticResistivity(temp,dens,xn,magResist)
  use MagneticResistivity_data, ONLY: res_mele, res_qele, res_navo, res_speedlt, res_boltz
  use MagneticResistivity_data, ONLY: res_mUnit
  use MagneticResistivity_data, ONLY: res_coef
  use MagneticResistivity_data, ONLY: res_maxRes
  use Eos_interface, ONLY: Eos_getAbarZbar
  use PlasmaState_interface, ONLY: PlasmaState_logLambda

#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif

  implicit none

  real, intent(IN) :: temp, dens
  real, intent(IN), dimension(NSPECIES) :: xn
  real, intent(OUT):: magResist

  real :: resPar
  real :: tele, tion, nele, mion, nion
  real :: abar, zbar, llee, llei, tau
  real :: zfullFrac, z2fullFrac, zfull, z2full, zeff

  call Eos_getAbarZbar(massFrac=xn,abar=abar,zbar=zbar)

  nion = dens * res_navo / abar
  nele = zbar * nion
  mion = abar / res_navo

  tele = temp
  tion = temp

  call PlasmaState_logLambda(ELE_ELE, tele, tion, nele, mion, zbar, llee)
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, llei)

  !! "effective" Z as defined by DaviesWen
#ifdef FLASH_MULTISPECIES
  !! These are "full" values (i.e., average atomic number, not ionization state)
  call Multispecies_getSumFrac(Z,zfullFrac,xn(1:NSPECIES))
  zfull = abar*zfullFrac
  call Multispecies_getSumFrac(Z2,z2fullFrac,xn(1:NSPECIES))
  z2full = abar*z2fullFrac
#else
  zfull = eos_singleSpeciesZ 
  z2full = zfull**2
#endif
  zeff = (z2full*llei)/(zfull*llee)

  !! tau here is equivalent to Braginskii
  tau = (3*sqrt(res_mele)*(res_boltz*tele)**1.5) / &
        (4*sqrt(2*PI) * llei * res_qele**4 * zfull * nele)

  resPar = 1. - zeff/(1.42*zeff - 0.065*zeff**(2./3.) + 0.352*zeff**(1./3.) + 0.32)

  resPar = resPar*res_mele*res_speedlt**2/(4*PI*res_qele**2*nele*tau)

  !! FOR CGS--> SI unit conversion
  if (res_mUnit == "SI" .or. res_mUnit == "si" ) then
     resPar  = resPar *1.0e-4
  end if

  !! cap resPar and resPerp to avoid unphysically cold regions
  resPar = min(resPar, res_maxRes)
  
  magResist = resPar

end subroutine MagneticResistivity
