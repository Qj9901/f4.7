!!****if* source/Simulation/SimulationMain/magnetoHD/1DCyltest
!!
!! NAME
!!
!!  Driver_evolveFlash
!!
!! SYNOPSIS
!!
!!  Driver_evolveFlash ()
!!
!! DESCRIPTION
!!
!! Taken from proton imaging but this is the McBride Circuit model unitTest driver
!!
!! NOTES
!!
!!***

subroutine Driver_evolveFlash ()

  use Driver_data,       ONLY : dr_nstep, dr_dt, dr_simTime, dr_globalMe
  use Simulation_data,   ONLY : sim_printBlockVariables
  use Circuit_data, ONLY : circ_istackold, circ_iloadold, circ_vcold
  use Grid_interface,    ONLY : Grid_fillGuardCells, &
                                      Grid_getBlkData
  use IO_interface,      ONLY : IO_output,IO_outputFinal
  use Timers_interface,  ONLY : Timers_getSummary
  use Logfile_interface,   ONLY : Logfile_stamp, Logfile_close
  use Simulation_interface, ONLY: Simulation_adjustEvolution
  !use Checking

  implicit none
#include "Flash_mpi.h"
#include "constants.h"
#include "Flash.h"
  
  integer :: blockCount, i, n, unit, j
  integer :: blockList(MAXBLOCKS)
  real, dimension(802) :: ydat, xdat
  real, dimension(802) :: temp1, temp2
  real :: temp3, rdata, fdata
  integer                           :: temp
  integer,dimension(4)              :: prNum
  character(len=20)                 :: fileName
  logical endrun



  open(1, file = 'data1.dat', status = 'replace')  !!!! File that saves unit test data
  dr_simTime = 0   !sets fake start time
      do i = 1, 200
         call Circuit(5e-10, dr_simTime)   !Calls the circuit model with our sudo timestep and time
         write(1,*) circ_iloadold, circ_istackold, dr_simTime   !writes load and stack currents with time
         dr_simTime = dr_simTime+5e-10      !steps the time up
      end do
  close(1)

  OPEN(UNIT = 7, FILE = "data1.dat")
  do j = 0, 198
     READ(7,*) 
  end do 

  READ(7,*) fdata

  CLOSE(7)

  OPEN(UNIT = 8, FILE = "perfection.txt")
  do j = 0, 198
     READ(8,*) 
  end do 

  READ(8,*) rdata

  Close(8)

  temp3 = abs((rdata-fdata)/(rdata))*100


  temp = dr_globalMe
  do i = 1,4
      prNum(i)= mod(temp,10)
      temp = temp/10
  end do
  filename = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                  char(48+prNum(2))//char(48+prNum(1))
  
  open(2,file=fileName)
  write(2,'("P",I0)') dr_globalMe


  if (temp3 .LT. 1) then 
    write(2,'("McBride unitTest PASSED!  all results conformed with expected values.")')
    write(*,'("McBride unitTest PASSED!  all results conformed with expected values.")')
    call Logfile_stamp( "McBride unitTest PASSED!")
    write(2,*) '"Percent error" for this process: ', temp3
    if (dr_globalMe==MASTER_PE) &
         print *, '"Percent error" for the master process: ', temp3
  else 
    write(2,'("McBride unitTest FAILED!")')
    write(*,'("McBride unitTest FAILED!")')
    call Logfile_stamp( "McBride unitTest FAILED!")
    write(2,*) '"Percent error" for this process: ', temp3
    print *,   '"Percent error" for process',dr_globalMe,': ', temp3
  end if

  return
end subroutine Driver_evolveFlash





 
