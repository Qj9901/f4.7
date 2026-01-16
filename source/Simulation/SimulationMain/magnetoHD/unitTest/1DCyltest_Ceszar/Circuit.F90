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
!!   Equations that we will be solving: 
!!     dIs/dt = [Vc - Is*(Zs+R) + Il*R]/Ls
!!     dIl/dt = [Is*R - Il*(Zl+R) - Vt]/Ll
!!     dVc/dt = -Is/C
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
  integer :: blockCount
  integer :: blockList(MAXBLOCKS)
  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit
  integer :: ut_getFreeFileUnit
  logical, save :: firstCall = .true.

  !! Static inputs
  real :: Zs,Ls, Zl,Ll, R,C,V0

  !! unit test values
  real, dimension(200) :: temp1
  integer :: step1, j


  !! Will be calculated
  real :: Vt, fluxNew
  real :: VcNew, IloadNew, IstackNew

  !! Matrix components
  real :: M00, M01, M10, M11, det, X0, X1, Y0, Y1


  if (.not. circ_useCircuit) return

  call Grid_getListOfBlocks(LEAF,blockList,blockCount)

  Zs = 15.e-3
  Ls = 9.e-9
  Zl = 6.e-3
  Ll = 10.e-9
  V0 = circ_CESZAR_V0 !115.e3
  R = 1.9
  C = 580.e-9

  circ_IstackOld = circ_IstackNew
  circ_IloadOld  = circ_IloadNew
  call Circuit_fluxCalc(blockCount, blockList,fluxNew)

  if (firstCall) then
    circ_fluxOld = fluxNew
    circ_VcOld = V0
    if( circ_meshMe == MASTER_PE ) then
      print *, "Initialized circ_VcOld = ", circ_VcOld
    endif
  end if

  ! Vt = (fluxNew - circ_fluxOld)/dt

  OPEN(UNIT = 7, FILE = "fake_data.txt")
  do j = 0, 199
     READ(7,*) temp1(j)
  end do 
  CLOSE(7)

  step1 = int(stime/dt)

  Vt = temp1(step1)
  !! Solve Matrix system for currents (0/1 = Istack/Iload)
  !!   dIs/dt = [Vc - Is*(Zs+R) + Il*R]/Ls
  !!   dIl/dt = [Is*R - Il*(Zl+R) - Vt]/Ll
  
  ! print *, "Istack Old and New", circ_IstackOld, circ_IstackNew
  ! print *, "Iload Old and  New", circ_IloadOld, circ_IloadNew


  M00 = 1 + (dt/Ls)*( Zs+R + (dt/C) )
  M01 = -(dt/Ls)*( R )
  M10 = -(dt/Ll)*( R )
  M11 = 1 + (dt/Ll)*( Zl+R )
  Y0 = circ_IstackOld + (dt/Ls)*( circ_VcOld )
  Y1 = circ_IloadOld  - (dt/Ll)*( Vt )
  det = M00*M11 - M01*M10

  if( det==0 ) then
    call Driver_abortFlash('[Circuit] ERROR: Determinant of currents matrix is zero')
  end if
  ! print *, "Y0", Y0, "M11", M11
  ! print *, "M01", M01, "M00", M00
  ! print *, "M10", M10, "det", det
  ! print *, "V0", V0, circ_VcOld
  !! Cramer's rule
  IstackNew = ( Y0*M11 - M01*Y1 )/det
  IloadNew  = ( M00*Y1 - Y0*M10 )/det

  !! Calculate potential of discharging capacitor
  !!   dVc/dt = -Is/C
  VcNew = circ_VcOld - (dt/C)*( IstackNew )

  !! Update old values, circ_IloadOld/New in particular are used outside this unit
  circ_IstackNew = IstackNew
  circ_IloadNew  = IloadNew

  if (circ_meshMe == MASTER_PE) then
    fUnit = ut_getFreeFileUnit()

    fName = "current.dat"
    open(unit=fUnit,file=fName,position='APPEND')
    if (firstCall) then
      write(fUnit,*) "# time (ns)               current (MA)"
    endif
    write(fUnit,*) stime*1.e9, circ_IloadOld/1.e6
    close(fUnit)

    fName = "current_debug.dat"
    open(unit=fUnit,file=fName,position='APPEND')
    if (firstCall) then
      write(fUnit,'(11(a25,1x))') "# time(ns)", "IloadOld(MA)", "IloadNew", "IstackOld", "IstackNew",&
       "VcOld", "VcNew", "fluxOld", "fluxNew", "Vt", "det"
    endif
    write(fUnit,'(11(es25.15,1x))') stime*1.e9, circ_IloadOld/1.e6, circ_IloadNew/1.e6, circ_IstackOld/1.e6,&
     circ_IstackNew/1.e6, circ_VcOld, VcNew, circ_fluxOld, fluxNew, Vt, det
    close(fUnit)
  end if

  circ_VcOld   = VcNew
  circ_fluxOld = fluxNew

  ! print *, "Istack Old and New", circ_IstackOld, circ_IstackNew
  ! print *, "Iload Old and  New", circ_IloadOld, circ_IloadNew

  firstCall = .false.
  return

end subroutine Circuit
