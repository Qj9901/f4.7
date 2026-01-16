!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/MagneticResistivity_data
!!
!! NAME
!!  MagneticResistivity_data
!!
!! SYNOPSIS
!!  MagneticResistivity_data()
!!
!! DESCRIPTION
!!  A placeholder for the magnetic resistivity data
!!
!! ARGUMENTS
!!  No arguments
!!
!!***

module MagneticResistivity_data

  implicit none

  real,         save :: mResistivity
  real,         save :: res_constantParallel
  real,         save :: res_constantPerpendicular
  real,         save :: res_constantCross
  real,    PARAMETER :: c = 29979245800. ! CGS units
  character(4), save :: mUnit

  character(len=4), save :: res_vacSpec    ! species for which cells are treated as vacuum
  integer, save :: res_vacSpecVar          ! species index in UNK array for which cells are treated as vacuum
  real, save :: res_vacDens                ! density at which cells are treated as vacuum
  real, save :: res_vacFrac                ! mass fraction at which cells are treated as vacuum
  real, save :: res_vacRes                 ! resistivity for vacuum cells

end module MagneticResistivity_data
