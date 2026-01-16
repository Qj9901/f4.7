!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/MagneticResistivity_fullState
!!
!! NAME
!!  MagneticResistivity_fullState
!!
!! SYNOPSIS
!!  call MagneticResistivity_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                                     real(out)   :: resPar,
!!                            OPTIONAL,real(out) :: resPerp,
!!                            OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Constant resistivity, each component can be a different constant 
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine MagneticResistivity_fullState(solnVec,resPar, resPerp, resCross)

  use MagneticResistivity_data  
  use MagneticResistivity_interface, ONLY: MagneticResistivity
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross
  
  resPar = res_constantParallel
  if (present(resPerp)) resPerp = res_constantPerpendicular
  if (present(resCross)) resCross = res_constantCross

  !! If mResistivity has been defined, use it for all resistivities
  if (mResistivity /= 0.) then
     resPar = mResistivity
     if (present(resPerp)) resPerp = mResistivity
     if (present(resCross)) resCross = mResistivity
  endif

  if (mUnit == "SI" .or. mUnit == "si" ) then
     resPar = resPar*1.e7/(4.*PI)
     if (present(resPerp)) resPerp = resPerp*1.e7/(4.*PI)
     if (present(resCross)) resCross = resCross*1.e7/(4.*PI)
  elseif (mUnit == "CGS" .or. mUnit == "cgs" ) then
     resPar = resPar*c*c/(4.*PI)
     if (present(resPerp)) resPerp = resPerp*c*c/(4.*PI)
     if (present(resCross)) resCross = resCross*c*c/(4.*PI)
  end if
  
end subroutine MagneticResistivity_fullState

