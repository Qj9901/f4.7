!!****if* source/physics/utilities/PlasmaState/PlasmaStateMain/PlasmaState_logLambda
!!
!! NAME
!!
!!  PlasmaState_logLambda
!!
!! SYNOPSIS
!!
!!  call PlasmaState_logLambda(integer(IN)  :: comp,
!!                                real(IN)  :: tele,
!!                                real(IN)  :: tion,
!!                                real(IN)  :: nele,
!!                                real(IN)  :: mion,
!!                                real(IN)  :: zbar,
!!                                real(OUT) :: ll,
!!                    logical(IN), optional :: ionscrn)
!!
!! DESCRIPTION
!!
!! Computes the log of Lambda (Coulomb logarithm) for 
!! electron-electron (ee), electron-ion (ei), or ion-ion (ii) collisions.
!!
!!
!! ARGUMENTS
!!
!!   comp      :   logLambda component (ee, ei, or ii)
!!   tele      :   electron temperature
!!   tion      :   ion temperature
!!   nele      :   electron number density
!!   mion      :   ion mass
!!   zbar      :   Zbar (average ionization state)
!!   ll        :   log of Lambda
!!   ionscrn   :   optional logical to include ion screening in bmax
!!
!!***

#include "constants.h"

subroutine PlasmaState_logLambda(comp, tele, tion, nele, mion, zbar, ll, ionscrn)

  use PlasmaState_data, ONLY: pls_mele, pls_boltz, pls_hbar, pls_qele
  implicit none

  integer, intent(in) :: comp ! logLambda component (ee, ei, or ii)
  real, intent(in)  :: tele   ! electron temperature [K]
  real, intent(in)  :: tion   ! ion temperature [K]
  real, intent(in)  :: nele   ! electron number density [cm^-3]
  real, intent(in)  :: mion   ! ion mass (g)
  real, intent(in)  :: zbar   ! the average ionization state [unitless]
  real, intent(out) :: ll     ! the coulomb logarithm [unitless]
  logical, optional, intent(in) :: ionscrn  ! include ion screening in debye length

  real :: mu     !! reduced mass
  real :: vtherm !! a thermal velocity
  real :: q2     !! charge of particle 1 * charge of particle 2
  real :: bmax, bmin, bmin_classic, bmin_quantum
  real :: debye_len, nion, R0, Tf
  real, parameter :: ll_floor = 1.0   !! LM84 uses 2.0. In the past, we have used
                                      !! 1.0. Mathematically, we shouldn't need a floor,
                                      !! but physically, it might be better to have one
  logical :: ionscrnLoc
  real :: tele_eV

  if (present(ionscrn)) then
     ionscrnLoc = ionscrn
  else
     ionscrnLoc = .false.
  endif

  !! bmax is the same in all cases and comes from Lee & More 1984
  !! Calculate interatomic distance
  nion = nele/zbar
  R0 = (4.*PI*nion/3.)**(-1./3.)

  !! Fermi temperature in Kelvin
  Tf = pls_hbar**2 / (2.*pls_mele) * (3.*PI**2*nele)**(2./3.) / pls_boltz 

  !! According to Jonathan Davies, debye length should only be determined by
  !! electron screening, so we usually leave out tion contribution
  !! Force ion screenign on anyways
  ionscrnLoc = .true.

  !! LM84 Eq. 19
  if (ionscrnLoc) then
     debye_len = 1./sqrt((4.*PI*pls_qele**2*nele)/(pls_boltz*sqrt(tele**2 + Tf**2)) + &
         4.*PI*nion*zbar**2*pls_qele**2 / (pls_boltz*tion))
  else
     debye_len = 1./sqrt((4.*PI*pls_qele**2*nele)/(pls_boltz*sqrt(tele**2 + Tf**2)))
  endif
  bmax = max(debye_len,R0)

  !! old bmax approximation: leaves out Tf correction and ion screening
  !! contribution in debye length, and ignores interatomic distance R0
  !!bmax = sqrt(pls_boltz*tele / (4.*PI*pls_qele**2*nele))

  !! the chosen vtherm = sqrt(3kT/m) is the RMS velocity over a Maxwell-Boltzmann
  !! distribution. Other values could be chosen: sqrt(2kT/m) is most probable
  !! velocity, and sqrt(8kT/(pi*m)) is the average velocity
  select case (comp)
  case (ELE_ELE)
     mu = 0.5*pls_mele
     vtherm = sqrt(3*pls_boltz*tele/pls_mele)
     q2 = pls_qele*pls_qele
  case (ELE_ION)
     mu = (pls_mele*mion) / (pls_mele + mion)
     vtherm = sqrt(3*pls_boltz*tele/pls_mele)
     q2 = zbar*pls_qele*pls_qele
  case (ION_ION)
     mu = 0.5*mion
     vtherm = sqrt(3*pls_boltz*tion/mion)
     q2 = zbar**2*pls_qele*pls_qele
  end select

  bmin_classic = q2 / (mu*vtherm**2)
  bmin_quantum = pls_hbar / (2.*mu*vtherm)

  !! According to Jonathan Davies, we should only use bmin_quantum
  !!bmin = bmin_quantum
  bmin = max(bmin_classic, bmin_quantum)

  !! Mathematically, this form for ll does not need a floor. It is
  !! always >= 0, but physically, it might be better to have a floor
  ll = max(0.5*log(1.+(bmax/bmin)**2), ll_floor)

  !! Try without a floor
  !!ll = 0.5*log(1.+(bmax/bmin)**2)

  !! old ll approximation does not do as well for low bmax/bmin
  !! It will go to zero faster, then go negative if bmax < bmin
  !!ll = max(log(bmax/bmin), ll_floor)

  !! part of the NRL formula (ele-ion):
  !tele_eV = tele/11604.5221
  !if (tele_eV < 10.*zbar**2) then
  !   ll = 23. - log(sqrt(nele)*zbar/tele_eV**(1.5))
  !else
  !   ll = 24. - log(sqrt(nele)/tele_eV)
  !endif
  !ll = max(ll,1.0)

end subroutine PlasmaState_logLambda

