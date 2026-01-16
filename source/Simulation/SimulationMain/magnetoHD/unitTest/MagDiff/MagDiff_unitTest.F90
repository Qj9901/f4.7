!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/MagDiffCylindricalRagelike/MagDiff_unitTest
!!
!! NAME
!!
!!  MagDiff_unitTest
!!
!! SYNOPSIS
!!
!!  use MagDiff_unitTest, ONLY: MagDiff_compareMagZ
!!
!!  call MagDiff_unitTest(real(IN)::time, LOGICAL(INOUT)::checkedMagZ)
!!
!! DESCRIPTION
!!
!!  This routine compares the output of the MHD MagDiff
!!  test in cylindrical coordinates to the analytic
!!  solution with a linearly interpolated goodness 
!!  of fit
!!
!! NOTES
!!
!!
!!
!!***

module MagDiff_unitTest

  contains

    Subroutine MagDiff_compareMagZ(time,checkedMagZ)
           use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                                      Grid_getCellCoords, &
                                      Grid_getBlkPtr, &
                                      Grid_getBlkData, &
                                      Grid_getListOfBlocks, &
                                      Grid_releaseBlkPtr
          use Driver_data, ONLY: dr_globalMe
          use Logfile_interface,   ONLY : Logfile_stamp, Logfile_close
          use Simulation_data, ONLY : sim_solnFile
          
#include "constants.h"
#include "Flash.h"

    implicit none
        
    real, intent(IN)                  :: time
    logical, intent(INOUT)            :: checkedMagZ
    integer                           :: blockCount
    integer                           :: temp
    real                              :: ChiSquare, interp_slope, interp_b
    real                              :: expect_magz, Vtot, rw, current, rCentroid
    integer, dimension(MAXBLOCKS)     :: blockList
    integer, dimension(LOW:HIGH,MDIM) :: blkLimits
    integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGC
    integer                           :: i,n,m,blockID
    integer                           :: ix,iy,iz
    integer, dimension(MDIM)             :: dataSize
    real, pointer, dimension(:,:,:,:) :: U
    real, allocatable                 :: xcent(:), xL(:), xR(:)
    integer,  parameter                          ::  Npts=999
    real, dimension(0:Npts)             :: an_magz, an_x
    character(len=20)                 :: fileName
    integer,dimension(4)              :: prNum
    real, allocatable :: cellVolumes(:,:,:)

    !double check that we are indeed at 100us
    ! if (abs(time - 100.e-6) < 1.e-4) then
!    if ((time .gt. .29) .and. (.not. checkedMagZ)) then
    rw = 0.343
    current = .2*1.e6/sqrt(4*PI)
    if (.true.) then

    !     Open file of expected values and read to array
    OPEN (1, FILE = sim_solnFile, STATUS="OLD") 
    do i=0,Npts
        read(1,*,err=99) an_x(i),an_magz(i)          
    enddo
    !     Create file names for test result per proc
    temp = dr_globalMe
    do i = 1,4
        prNum(i)= mod(temp,10)
        temp = temp/10
    end do
    filename = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                    char(48+prNum(2))//char(48+prNum(1))
    
    open(2,file=fileName)
    write(2,'("P",I0)') dr_globalMe
    
    call Grid_getListOfBlocks(LEAF,blockList,blockCount)


    ChiSquare = 0.0
    Vtot = 0.
    !     Begin loop through blocks
    do i=1,blockCount
    
        blockID = blockList(i)
        !     Get block data from current block 
        call Grid_getBlkPtr(blockID,U,CENTER)  
        call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
        datasize(1:MDIM) = blkLimits(HIGH,1:MDIM) - blkLimits(LOW,1:MDIM)+1         
        allocate(xcent(blkLimits(LOW, IAXIS) : blkLimits(HIGH, IAXIS)))
        allocate(xR(blkLimits(LOW, IAXIS) : blkLimits(HIGH, IAXIS)))
        allocate(xL(blkLimits(LOW, IAXIS) : blkLimits(HIGH, IAXIS)))
        call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                    xcent, blkLimits(HIGH, IAXIS)-blkLimits(LOW, IAXIS)+1)
        call Grid_getCellCoords(IAXIS, blockID, LEFT_EDGE, .FALSE., &
                    xL, blkLimits(HIGH, IAXIS)-blkLimits(LOW, IAXIS)+1)
        call Grid_getCellCoords(IAXIS, blockID, RIGHT_EDGE, .FALSE., &
                    xR, blkLimits(HIGH, IAXIS)-blkLimits(LOW, IAXIS)+1)
        !     Begin loops through axis to retrieve magzities
        allocate(cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)))
        call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
             blkLimits(LOW,:), cellVolumes,datasize)      
        do ix = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
          do iy = blkLimits(LOW,JAXIS),blkLimits(LOW,JAXIS)
            do iz = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
            
            m=0
            !     Test for cutoff at a distance of .6
            rCentroid  = xcent(ix)!+(xR(ix)-xL(ix))**2/(12.*xcent(ix))
            if (rCentroid > 0.) then
            !no cut off distance for our problem?
            ! if (.true.) then
            
                !     Sort the data into the expected array to find closest data
                !     point.  m = index of x value in expected array <= numerical x
                ! rCentroid  = 2./(3.*PI)*(xR(ix)**3-xL(ix)**3)/(xR(ix)**2-xL(ix)**2)
                ! rCentroid = xcent(ix)
                do n = 0,Npts-1
                    if ((rCentroid.ge.an_x(n).and.rCentroid.lt.an_x(n+1))) m=n
                enddo
                if (rCentroid.ge.an_x(Npts)) m=Npts-1 


                ! find interpolated slope of interval around xcent
                interp_slope = (an_magz(m)-an_magz(m+1))/(an_x(m)-an_x(m+1))
                
                ! find y-intercept of linear interpolation of interval
                interp_b = an_magz(m) - an_x(m)*interp_slope 
                
                ! calculate expected magz from linear interpolation
                expect_magz = xcent(ix)*interp_slope + interp_b

                U(MAGA_VAR,ix,iy,iz) = expect_magz

                ! if (U(DENS_VAR,i,j,k) > 1.) then
                !     expect_magz = current*xcent(i)
                ! endif
                
                ! add error to ChiSquare
                Vtot = Vtot + cellVolumes(ix,iy,iz)
                ! print *, "flash", U(MAGY_VAR, ix, iy, iz)
                ! print *, "analytic", expect_magz
                ! print *, (U(MAGY_VAR, ix, iy, iz)-expect_magz)/expect_magz, xcent(ix)
                ChiSquare = ChiSquare + abs((U(MAGY_VAR, ix, iy, iz) + 1.0 &
                    - expect_magz - 1.0)/(expect_magz + 1.0))*cellVolumes(ix,iy,iz)
                
  
                !  print *,(U(MAGY_VAR,ix,iy,iz)-expect_magz)/expect_magz, &
                !     ChiSquare   , U(MAGY_VAR,ix,iy,iz), expect_magz, m
            endif
            enddo    
          enddo
        enddo
        !     End axis loop
        deallocate(xcent)
        deallocate(xR)
        deallocate(xL)
        deallocate(cellVolumes)
        call Grid_releaseBlkPtr(blockID,U,CENTER)
    
        
    enddo
    ChiSquare = ChiSquare/Vtot
    print *, ChiSquare
    !     Output to unitTest_#### files whether pass or fail
    if (ChiSquare .le. .16) then
        write(2,'("MagDiff unitTest PASSED!  all results conformed with expected values.")')
        write(*,'("MagDiff unitTest PASSED!  all results conformed with expected values.")')
        call Logfile_stamp( "MagDiff unitTest PASSED!")
        write(2,*) '"ChiSquare" for this process: ', ChiSquare
        if (dr_globalMe==MASTER_PE) &
             print *, '"ChiSquare" for the master process: ', ChiSquare
    else
        write(2,'("MagDiff unitTest FAILED!")')
        write(*,'("MagDiff unitTest FAILED!")')
        call Logfile_stamp( "MagDiff unitTest FAILED!")
        write(2,*) '"ChiSquare" for this process: ', ChiSquare
        print *,   '"ChiSquare" for process',dr_globalMe,': ', ChiSquare
    endif
    ! Claim that this test was already performed
    checkedMagZ = .true.
   endif
   goto 98
99 print *, "Reference file magnoh-analytic.txt does not exist"
   close(1)
   close(2)
   call Logfile_close()
98 return
end subroutine MagDiff_compareMagZ
end module
