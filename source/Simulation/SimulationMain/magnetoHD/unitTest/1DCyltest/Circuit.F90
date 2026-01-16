!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/Circuit
!!
!! NAME
!!
!!  Circuit
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(real(IN) :: dt, 
!!                real(IN) :: stime) 
!!
!! DESCRIPTION
!!  Calculates the current that is actually delivered to a load
!! in a Zpinch experiment with an open circuit input voltage
!!
!!  
!!
!! ARGUMENTS
!!
!!   dt -- current time step
!!   stime -- current time
!!
!!
!! NOTES
!!  Equations that we will be solving: 
!!  dIload/dt = (Vc-Vt)/L0
!!  dIstack/dt = (Voc - Vc - Z0*Istack)/L
!!  dVc/dt = (Istack - Iload)/C
!!
!!  Changes to time-discretized form:
!!  IloadNew = dt(Vc-Vt)/L0 + IloadOld
!!  IstackNew = dt(Voc - Vc - Z0*Istack)/L + IstackOld
!!  VcNew = dt(Istack - Iload)/C +VcOld
!!
!!  And to solve the equations
!!  at t=0, all old is zero, and Vt is zero
!!  Iload = (dt/L0)* Vc
!!  IstackNew = (dt/L) *( Voc - IloadNew * (L0/dt) - Z0*IstackNew)
!!  IloadNew = dt^2/(1-dt^2/(L*C)) IstackNew
!!
!!  Inputs needed that are static (McBride et al, 2010):
!!  Z0 (drive impedance)
!!  C (Capacitor value)
!!  L (outer MITL inductance)
!!  L0 (inner MITL inductance)
!!
!!  Input(s) that are time-dependent:
!!  Voc (input voltage) 
!!
!!  Input(s) that were previously calculated:
!!  IloadOld, IstackOld, VcOld
!!
!!  Input(s) that will be newly calculated:
!!  Vt
!!
!!***

subroutine Circuit(dt,stime)
  use Circuit_data
  use Grid_interface, ONLY : Grid_getListOfBlocks
  implicit none 
#include "Flash_mpi.h"
#include "constants.h"
#include "Flash.h"

  real, intent(in) :: dt, stime
  integer :: blockCount, step1
  integer :: blockList(MAXBLOCKS)
  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit, j
  integer :: ut_getFreeFileUnit
  logical, save :: firstCall = .true.

  !! Static inputs
  real :: Z0, C, L, L0

  !! Will be calculated
  real :: Vt, fluxNew, Vopen
  real :: VcNew, IloadNew, Istacknew

  !! Temporary values
  real :: dtclz, dtcl, bot, dtzl
  real, dimension(200) :: temp1

  if (.not. circ_useCircuit) return

  call Grid_getListOfBlocks(LEAF,blockList,blockCount)

  !!Z0 = 0.18  !! original value from paper
  Z0 = 0.19  !! value used by Paul Ney (MIFTI)
  C = 8.41e-9
  L = 6.64e-9
  L0 = 6.e-9  !! paper says value is between 4-6 nH
  Vopen = 0.0

  dtclz = dt / (C * (L + (Z0 * dt)))
  dtcl = dt / (C * L0)
  bot = 1. + dtclz * dt + dtcl * dt


  circ_IloadOld = circ_IloadNew
!! Commented out to stop the input voltage and replace with a constant for unit test
  !call Circuit_getVoltage(stime, Vopen)
  Vopen = 1e7  !Constant unittest value

!!!!!!!!!! Commented out for Unit test !!!!!!!!!!!!!!!
!   call Circuit_fluxCalc(blockCount, blockList,fluxNew)
!   if (stime==0.) then
!      circ_fluxOld = fluxNew
!   end if

!   Vt = (fluxNew - circ_fluxOld)/dt
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
!Loads in the fake data to run the unit test !!!!!!!!!  
  OPEN(UNIT = 7, FILE = "fake_data.txt")
  do j = 0, 199
     READ(7,*) temp1(j)
  end do 
  CLOSE(7)

  step1 = int(stime/dt)

  Vt = temp1(step1)
  !!!!!!!!!! Above line sets the new "fake" target voltage drop !!!!!


  !! Calculate the new capacitor voltage 
  VcNew = (Vopen * (dt * dtclz) + Vt * (dtcl * dt) + circ_IstackOld * (dt / (C * (1. + (Z0 * dt ) / L))) &
          - circ_IloadOld * dt / C + circ_VcOld) / bot

  !! Calculate the new stack current
  !!  dIstack/dt = (Voc - Vc - Z0*Istack)/L
  IstackNew = (dtclz*C)*(Vopen - VcNew) + circ_IstackOld/(1. + (Z0*dt)/L)

  !! Calculate the new load current
  !!  dIload/dt = (Vc-Vt)/L0
  IloadNew = dt*(VcNew - Vt)/L0 + circ_IloadOld



  !! Update old values, circ_IloadOld/New in particular are used outside this unit
  circ_IloadNew = IloadNew
  circ_IstackOld = IstackNew
  circ_VcOld = VcNew
  circ_fluxOld = fluxNew





  if (circ_meshMe == MASTER_PE) then
     fName = "current.dat"
     inquire(file=fName, exist=fExists)
     fUnit = ut_getFreeFileUnit()
     open(unit=fUnit,file=fName,position='APPEND')
     if (firstCall) then
        write(fUnit,*) "# time (ns)               current (MA)"     
        firstCall = .false.
     else
        write(fUnit,*) stime*1.e9, circ_IloadOld/1.e6
     end if
     close(fUnit)
  end if

  return

end subroutine Circuit
