!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/SpitzerHighZ/MagneticResistivity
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
!! Computes the Spitzer electron Magnetic Resistivity for all materials,
!! including those with Z > 1. The expressions used here comes from NRL plasma form.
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

subroutine MagneticResistivity(temp,dens,xn,magResist)
  use MagneticResistivity_data, ONLY: res_mele, res_qele, res_navo, res_speedlt, res_boltz
  use MagneticResistivity_data, ONLY: res_mUnit
  use MagneticResistivity_data, ONLY: res_coef
  use MagneticResistivity_data, ONLY: res_maxRes
  use Eos_interface, ONLY: Eos_getAbarZbar
  use PlasmaState_interface, ONLY: PlasmaState_logLambda

  implicit none

  real, intent(IN) :: temp, dens
  real, intent(IN), dimension(NSPECIES) :: xn
  real, intent(OUT):: magResist

  real :: resPar
  real :: tele, tele_eV
  real :: tion
  real :: nele
  real :: nion
  real :: mion
  real :: abar
  real :: zbar
  real :: eqtime
  real :: resPerpLoc
  real :: ll

  call Eos_getAbarZbar(massFrac=xn,abar=abar,zbar=zbar)

  nion = dens * res_navo / abar
  nele = zbar * nion
  mion = abar / res_navo

  tele = temp
  tion = temp

  tele_eV = tele/11604.5221
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, ll)

  resPerpLoc = 8.196e5*zbar*ll/tele_eV**1.5  !! In CGS -- Here tele has to be in eV

  ! This formula is only valid when the magnetic field is strong (and
  ! only for hydrogen):
  resPar = resPerpLoc/1.96

  !! FOR CGS--> SI unit conversion
  if (res_mUnit == "SI" .or. res_mUnit == "si" ) then
     resPerpLoc = resPerpLoc*1.0e-4
     resPar  = resPar *1.0e-4
  end if

  !! cap resPar and resPerp to avoid unphysically cold regions
  resPar = min(resPar, res_maxRes)
  
  magResist = resPar

end subroutine MagneticResistivity
