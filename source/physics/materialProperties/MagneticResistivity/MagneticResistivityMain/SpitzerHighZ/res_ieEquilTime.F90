!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/SpitzerHighZ/res_ieEquilTime
!!
!! NAME
!!
!!  res_ieEquilTime
!!
!! SYNOPSIS
!!
!!  call res_ieEquilTime(real, intent(in )  :: zbar,
!!                      real, intent(in )  :: abar,
!!                      real, intent(in )  :: tele,
!!                      real, intent(in )  :: tion,
!!                      real, intent(in )  :: nion,
!!                      real(out) :: eqtime)
!!
!! DESCRIPTION
!!
!! Compute the Coulomb Logarithm using the form presented in:
!!     H. Brysk, P.M. Campbell, P. Hammerling, 
!!     "Thermal Conduction in Laser Fusion", 
!!     Plasma Physics, vol. 17, pp. 473, (1974). 
!!
!! ARGUMENTS
!!
!!   zbar : Average ionization
!!   abar : Average atomic mass
!!   tele : electron temperature
!!   tion : ion temperature
!!   nion : electron number density
!!   eqtime : ion/electron equilibration time
!!
!!
!!***

subroutine res_ieEquilTime(zbar, abar, tele, tion, nion, eqtime)
  use MagneticResistivity_data,ONLY: res_ieTimeCoef, res_boltz, res_qele, &
       res_navo, res_mele
  use PlasmaState_interface, ONLY: PlasmaState_logLambda
  implicit none

#include "constants.h"

  ! Arguments:
  real, intent(in ) :: zbar
  real, intent(in ) :: abar
  real, intent(in ) :: tele
  real, intent(in ) :: tion
  real, intent(in ) :: nion
  real, intent(out) :: eqtime

  ! Local variables:
  real :: ll
  real :: mion
  real :: nele

  nele = zbar*nion
  mion = abar / res_navo
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, ll)

  eqtime = res_ieTimeCoef * &
       3.0 * res_boltz**1.5 / (8.0 * sqrt(2*PI) * res_qele**4) * &
       (mion * tele + res_mele * tion)**1.5 / &
       ( sqrt(mion*res_mele) * zbar**2 * nion * ll)

end subroutine res_ieEquilTime
