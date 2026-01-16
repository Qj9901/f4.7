!!!
!
! Simulation_initBlock for vortex rings setup.
!
! GCJIV
!!!

subroutine Simulation_initBlock(blockId)

  use Simulation_data
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
      Grid_getCellCoords, Grid_getDeltas, Grid_putPointData, &
      Grid_putRowData
  use Eos_interface, ONLY: Eos 

  implicit none


#include "constants.h"
#include "Flash.h"
#include "Eos.h"

  integer,intent(IN) ::  blockId
  

  integer :: i, j, k, numXn, istat

  real, dimension(MDIM) :: delta

  real, allocatable,dimension(:)    :: xCoord, yCoord, zCoord
  real, allocatable,dimension(:)    :: dx, dy, dz
  real, allocatable,dimension(:)    :: rho, p,  vx, e
  real, allocatable,dimension(:)    :: vy, vz, game, gamc

  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer, dimension(MDIM) :: pos
  integer :: szx, szy, szz
  integer :: vecLen = 1
  integer :: dataSize

  real    :: eint, gp1, gm1, g1, g2, delp, gamma

!#############################
!
! get integer index sizes of the block
! blkLimits holds the interior block limits,
! blkLimitsGC holds entire block indices including guard cells.
!
!#############################

   call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)
   szx=blkLimitsGC(HIGH,IAXIS)
   szy=blkLimitsGC(HIGH,JAXIS)
   szz=blkLimitsGC(HIGH,KAXIS)

   numXn = max(szx,szy)
   numXn = max(numXn,szz)
  

   allocate(rho(numXn),stat=istat)
   allocate(p(numXn),stat=istat)
   allocate(vx(numXn),stat=istat)
   allocate(vy(numXn),stat=istat)
   allocate(vz(numXn),stat=istat)
   allocate(e(numXn),stat=istat)
   allocate(game(numXn),stat=istat)
   allocate(gamc(numXn),stat=istat)

   allocate(xCoord(szx),stat=istat)
   allocate(dx(szx),stat=istat)
   allocate(yCoord(szy),stat=istat)
   allocate(dy(szy),stat=istat)
   allocate(zCoord(szz),stat=istat)
   allocate(dz(szz),stat=istat)

   call Grid_getCellCoords(IAXIS,blockID,CENTER,gcell,xCoord,szx)
   call Grid_getCellCoords(JAXIS,blockID,CENTER,gcell,yCoord,szy)
   call Grid_getCellCoords(KAXIS,blockID,CENTER,gcell,zCoord,szz)

   gcell = .true.

   call Grid_getDeltas(blockID,delta)
   dx = delta(IAXIS)
   dy = delta(JAXIS)
   dz = delta(KAXIS)

!#####
!
! Get flow field values for pre- and post-shock regions.
!
!#####

  mode = MODE_DENS_PRES 
  
  eos_arr(EOS_PRES)=p_amb
  eos_arr(EOS_DENS)=rho_amb

  call Eos(mode, vecLen, eos_arr)
  eint = eos_arr(EOS_EINT)
  gp1 = eos_arr(EOS_GAMC) + 1.0e0
  gm1 = eos_arr(EOS_GAMC) - 1.0e0
  g1  = gp1/gm1
  g2  = 2.0e0*eos_arr(EOS_GAMC)/gp1
  delp= 1.0e0 +g2*(mach**2 - 1.0e0)

!  p_ps   = p_amb * delp
!  rho_ps = rho_amb * (1.e0 + g1*delp)/(g1+delp)
!  vx_ps  = (sqrt(eos_arr(EOS_GAMC)*p_amb/rho_amb)/eos_arr(EOS_GAMC))*(delp -1.e0)
!  vx_ps  = vx_ps * sqrt(g2/(delp + 1.e0/g1))


   p_ps   = 10.0*p_amb
   rho_ps    = 10.0*rho_amb

   vx_ps = 0.0e0

  ! Loop over all cells

   do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)

      do j = blkLimits(LOW, JAXIS), blkLimits(HIGH,JAXIS)

         do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)

            if (xCoord(i) < sim_xShock) then    ! post-shock region

	       rho(i) = rho_ps
	       p(i)   = p_ps
	       vx(i)  = vx_ps
	       vy(i)  = 0.0e0
	       vz(i)  = 0.0e0

	    else                                ! ambient medium

	       rho(i) = rho_amb
	       p(i)   = p_amb
	       vx(i)  = 0.0e0
	       vy(i)  = 0.0e0
	       vz(i)  = 0.0e0

	    end if

            eint=eos_arr(EOS_EINT)
	    gamma = eos_arr(EOS_GAMC)
	    e(i) = eint + 0.5e0*(vx(i)**2 + vy(i)**2 + vz(i)**2)
	    game(i) = p(i)/(eint*rho(i)) + 1.e0
	    gamc(i) = gamma
  

	 end do

         pos(IAXIS) = 1
         pos(JAXIS) = j
         pos(KAXIS) = k
 
         dataSize=blkLimitsGC(HIGH,IAXIS)

         call Grid_putRowData(blockID, CENTER, DENS_VAR, EXTERIOR, IAXIS, pos, rho, dataSize)
	 call Grid_putRowData(blockID, CENTER, PRES_VAR, EXTERIOR, IAXIS, pos, p, dataSize)
         call Grid_putRowData(blockID, CENTER, ENER_VAR, EXTERIOR, IAXIS, pos, e, dataSize)
	 call Grid_putRowData(blockID, CENTER, GAME_VAR, EXTERIOR, IAXIS, pos, gamc, dataSize)
	 call Grid_putRowData(blockID, CENTER, GAMC_VAR, EXTERIOR, IAXIS, pos, game, dataSize)
	 call Grid_putRowData(blockID, CENTER, VELX_VAR, EXTERIOR, IAXIS, pos, vx, dataSize)
	 call Grid_putRowData(blockID, CENTER, VELY_VAR, EXTERIOR, IAXIS, pos, vy, dataSize)
	 call Grid_putRowData(blockID, CENTER, VELZ_VAR, EXTERIOR, IAXIS, pos, vz, dataSize)


      end do

   end do

   deallocate(rho)
   deallocate(p)
   deallocate(vx)
   deallocate(vy)
   deallocate(vz)
   deallocate(game)
   deallocate(gamc)

   deallocate(xCoord)
   deallocate(dx)
   deallocate(yCoord)
   deallocate(dy)
   deallocate(zCoord)
   deallocate(dz)

   return

end subroutine Simulation_initBlock


