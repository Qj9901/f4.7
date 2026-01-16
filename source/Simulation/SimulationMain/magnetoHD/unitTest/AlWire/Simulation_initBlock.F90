!!****if* source/Simulation/SimulationMain/magnetoHD/NohCylindrical/Simulation_initBlock
!
!!
!!  Simulation_initBlock(integer(in) :: blockID) 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!!  Initializes fluid data (density, pressure, velocity, etc.) for
!!  a specified block.
!!
!!  Sirion Master Template version
!!  Lee Ellison
!!  09.12.22
!!
!!  Parameters:  blockID      The number of the block to initialize
!!
!! 
!! ARGUMENTS
!!
!!  blockID -          the number of the block to update
!!
!! 
!!
!!***

subroutine Simulation_initBlock(blockID)

  use Simulation_data

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords,     &
                             Grid_getDeltas, &
                             Grid_getBlkPtr, &
                             Grid_releaseBlkPtr
  
  implicit none

#include "constants.h"
#include "Flash.h"

  !! Arguments ------------------------
  integer, intent(in) :: blockID
  !! ----------------------------------
    
  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real :: rZone, zZone, dx, dy, dz
  real, allocatable,dimension(:) :: xCoord,xCoordL,xCoordR,&
                                    yCoord,yCoordL,yCoordR,&
                                    zCoord,zCoordL,zCoordR
  real :: densZone, teleZone, tionZone, velxZone, velyZone, magzZone
  real :: enerZone, ekinZone, eintZone
  real, dimension(MDIM) :: del
  real, pointer, dimension(:,:,:,:) :: solnData, facexData,faceyData,facezData
  real :: x1,x2,x3
  real :: xx,yy,zz

  real :: kevtoK, kevtoerg, mi, kb_cgs

  real :: r_out, rho_al, rho_vac
  
  kb_cgs = 1.38e-16
  mi = 1.67e-24

  ! Hard-coded problem definition parameters
  r_out = 0.343      ! Wire radius in cm
  r_out =  sim_xmax/2.
  rho_al = 2.7       ! Wire density in g/cc
  rho_vac = 1.e-6    ! Vacuum density g/cc
  
  
!* *********************************** *
!*  Get block limits to create grid    *
!* *********************************** *
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)

  sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  allocate(xCoord(sizeX), stat=istat)
  allocate(xCoordL(sizeX),stat=istat)
  allocate(xCoordR(sizeX),stat=istat)

  allocate(yCoord(sizeY), stat=istat)
  allocate(yCoordL(sizeY),stat=istat)
  allocate(yCoordR(sizeY),stat=istat)

  allocate(zCoord(sizeZ), stat=istat)
  allocate(zCoordL(sizeZ),stat=istat)
  allocate(zCoordR(sizeZ),stat=istat)

  xCoord  = 0.0
  xCoordL = 0.0
  xCoordR = 0.0

  yCoord  = 0.0
  yCoordL = 0.0
  yCoordR = 0.0

  zCoord  = 0.0
  zCoordL = 0.0
  zCoordR = 0.0

!* ******************************************* *
!*  get coordinates for cells (center/edges)   *
!* ******************************************* *

  call Grid_getCellCoords(JAXIS,blockId,CENTER,    sim_gCell,yCoord, sizeY)
  call Grid_getCellCoords(JAXIS,blockId,LEFT_EDGE, sim_gCell,yCoordL,sizeY)
  call Grid_getCellCoords(JAXIS,blockId,RIGHT_EDGE,sim_gCell,yCoordR,sizeY)

  call Grid_getCellCoords(IAXIS,blockId,CENTER,    sim_gCell,xCoord, sizeX)
  call Grid_getCellCoords(IAXIS,blockId,LEFT_EDGE, sim_gCell,xCoordL,sizeX)
  call Grid_getCellCoords(IAXIS,blockId,RIGHT_EDGE,sim_gCell,xCoordR,sizeX)

  call Grid_getDeltas(blockID,del)
  dx = del(1)
  dy = del(2)
  dz = del(3)

!* ******************************************* *
!*  get solution data struct                   *
!* ******************************************* *

  call Grid_getBlkPtr(blockID, solnData, CENTER)
  
!* ************************** *
!* Set analytic background    *
!* ************************** *

  k = 1
  do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
     do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

        ! x Coord at cell center
        if (i <=blkLimitsGC(HIGH,IAXIS)) then
           x1 = xCoord(i)
        else
           x1 = xCoord(i-1) + dx
        endif

        ! y Coord at cell center
        if (j <=blkLimitsGC(HIGH,JAXIS)) then
           x2 = yCoord(j)
        else
           x2 = yCoord(j-1) + dy
        endif

        ! define radius with respect to center
        rZone = xCoordR(i)
        zZone = x2
    
        if (rZone .le. r_out) then

           densZone = rho_al
           ! Initialize equilibrium magnetic profile (in EMU; convert later)
           !magzZone = 2. * i_tot * rZone / r_out**2.
       
        else

           densZone = rho_vac *r_out / rZone
           !magzZone = 2. * i_tot  / rZone
       
        endif

        magzZone = 0.0 ! Initializing no magnetic field

        teleZone = 293.
        velxZone = 0.0
        velyZone = 0.0

        solnData(DENS_VAR,i,j,k) = densZone
#ifndef FLASH_3T
        solnData(TEMP_VAR,i,j,k) = teleZone
#else
        solnData(TELE_VAR,i,j,k) = teleZone
        solnData(TION_VAR,i,j,k) = tionZone
#endif
        solnData(VELX_VAR,i,j,k) = velxZone
        solnData(VELY_VAR,i,j,k) = velyZone
        solnData(MAGZ_VAR,i,j,k) = magzZone

     enddo
  enddo
  
!* ************************** *
!* Convert Units, apply mults *
!* ************************** *
  solnData(DENS_VAR, :, :, :) = solnData(DENS_VAR, :, :, :) / sim_UnitDensity
  
  solnData(VELX_VAR, :, :, :) = solnData(VELX_VAR, :, :, :) / sim_UnitVelocity
  solnData(VELY_VAR, :, :, :) = solnData(VELY_VAR, :, :, :) / sim_UnitVelocity
  solnData(VELZ_VAR, :, :, :) = solnData(VELZ_VAR, :, :, :) / sim_UnitVelocity

#ifndef FLASH_3T
  solnData(TEMP_VAR, :, :, :) = solnData(TEMP_VAR, :, :, :)
#else
  solnData(TELE_VAR, :, :, :) = solnData(TELE_VAR, :, :, :)
  solnData(TION_VAR, :, :, :) = solnData(TION_VAR, :, :, :)
#endif

  ! B initialized in MGauss earlier
  solnData(MAGX_VAR, :, :, :) = 0.!1e6 * solnData(MAGX_VAR, :, :, :) / sim_UnitVelocity
  solnData(MAGY_VAR, :, :, :) = 0.!1e6 * solnData(MAGY_VAR, :, :, :) / sim_UnitVelocity
  solnData(MAGZ_VAR, :, :, :) = 0.!1e6 * in_MagzMult * solnData(MAGZ_VAR, :, :, :) / sim_UnitVelocity / (4.*PI)**0.5
  

!* ************************** *
!* Set Derived Quantities     *
!* ************************** *
  k = 1
  do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
     do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
           !
           !   P = (rho / mi) * kB * T = n_i * kB * T
           ! Default EOS settings calculate P from rho, T; overwrite this
           solnData(PRES_VAR,i,j,k) = solnData(DENS_VAR, i, j, k) * &
                kb_cgs * solnData(TEMP_VAR, i, j, k) / mi / sim_UnitVelocity**2.
           
           !! From NOH
           solnData(MAGP_VAR,i,j,k) = 0.5*dot_product(solnData(MAGX_VAR:MAGZ_VAR,i,j,k),&
                solnData(MAGX_VAR:MAGZ_VAR,i,j,k))
           solnData(DIVB_VAR,i,j,k) = 0.

           ! Compute the gas energy and set the gamma-values needed for the EOS
           ekinZone = 0.5 * dot_product(solnData(VELX_VAR:VELZ_VAR,i,j,k),&
                                        solnData(VELX_VAR:VELZ_VAR,i,j,k))

           ! specific internal energy
           eintZone = solnData(PRES_VAR,i,j,k)/(sim_gamma-1.)/solnData(DENS_VAR,i,j,k)

           ! total specific gas energy
           enerZone = eintZone + ekinZone

           ! Take a limit value
           enerZone = max(enerZone, sim_smallP)

           solnData(ENER_VAR,i,j,k)=enerZone
           solnData(EINT_VAR,i,j,k)=eintZone
           solnData(GAMC_VAR,i,j,k)=sim_gamma
           solnData(GAME_VAR,i,j,k)=sim_gamma

     enddo
  enddo
  
  ! Release pointer
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)

  deallocate(xCoord)
  deallocate(xCoordL)
  deallocate(xCoordR)

  deallocate(yCoord)
  deallocate(yCoordL)
  deallocate(yCoordR)

  deallocate(zCoord)
  deallocate(zCoordL)
  deallocate(zCoordR)
#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_getBlkPtr(blockID,facexData,FACEX)
     call Grid_getBlkPtr(blockID,faceyData,FACEY)
  endif
#endif
facexData = 0.
faceyData = 0.
call Grid_releaseBlkPtr(blockID,facexData,FACEX)
call Grid_releaseBlkPtr(blockID,faceyData,FACEY)

contains

  subroutine interp_field_1d(interp_idx, interp_frac, field, field_val)
    implicit none

    integer, intent(in) :: interp_idx
    real, intent(in) :: interp_frac
    real, dimension(:), intent(in) :: field
    real, intent(out) :: field_val
    
    field_val = field(interp_idx) + (field(interp_idx+1) - field(interp_idx))*interp_frac
  
  end subroutine interp_field_1d

  subroutine interp_field_2d(nz, j, k, r_frac, z_frac, field, field_val)
    implicit none

    integer, intent(in) :: nz, j, k
    real, intent(in) :: r_frac, z_frac
    real, dimension(:), intent(in) :: field
    real, intent(out) :: field_val

    real :: y1, y2, y3, y4 ! Values at the corner of the rectangle

    ! Field values at the corners of the grid
    !   Following numerical recipes convension; CCW from bottom left
    y1 = field( (j-1) * nz + k)
    y2 = field( (j)*nz + k)
    y3 = field( (j)*nz + k + 1)
    y4 = field( (j-1) * nz + k + 1)

    ! print *, y1, y2, y3, y4
    
    field_val = (1.-r_frac)*(1.-z_frac)*y1 + r_frac*(1.-z_frac)*y2 + &
         r_frac*z_frac*y3 + (1.-r_frac)*z_frac*y4
  
  end subroutine interp_field_2d

  subroutine parse_header(ufile, nr, nz, n_interp_vars, interp_vars_list)
    implicit none

    integer, intent(in) :: ufile
    integer, intent(out) :: nr, nz, n_interp_vars
    integer, dimension(:), allocatable, intent(out) :: interp_vars_list

    integer :: last_nonempty_idx, n_spaces, n_items, field_idx, i
    character(len=300) :: line
    character(len=4) :: key
    character(len=20) :: varname
    character(len=4), dimension(:), allocatable:: header_list
#include "Flash.h"

    ! Default values
    nz = 1
    
    ! skip any comment lines
    ReadComments: do
       read (ufile, '(A)') line
       if (line (1:1) /= "#") exit ReadComments
    end do ReadComments

    ! Parse header strings into header_list
    !! Count how many spaces there are
    last_nonempty_idx = verify(line, " ", .true.)
    n_spaces = 0
    do i=1,last_nonempty_idx
       if (line(i:i) == " ") n_spaces=n_spaces+1
    end do

    n_items = n_spaces + 1
    allocate( header_list(n_spaces + 1 ) )
  
    read(line, *) header_list

    field_idx = 1
    key = ''
    do while (field_idx < n_items)
       key = header_list(field_idx)
       field_idx = field_idx + 1
       select case (key)
       case ("NR")
          read(header_list(field_idx), *) nr
          field_idx = field_idx + 1
       case ("NZ")
          read(header_list(field_idx), *) nz
          field_idx = field_idx + 1
       case ("VARS")
          n_interp_vars = n_items - field_idx + 1
          allocate ( interp_vars_list (n_interp_vars) )
          do i=1, n_interp_vars
             varname = header_list(field_idx + i - 1)
             interp_vars_list(i) = -1 ! Default value
             select case (varname)
             case ("dens")
                interp_vars_list(i) = DENS_VAR
             case ("temp")
                interp_vars_list(i) = TEMP_VAR
             case ("tele")
#ifdef FLASH_3T
                interp_vars_list(i) = TELE_VAR
#else
                interp_vars_list(i) = TEMP_VAR
#endif
             case ("tion")
#ifdef FLASH_3T
                interp_vars_list(i) = TION_VAR
#endif
             case ("trad")
#ifdef FLASH_3T
                interp_vars_list(i) = TRAD_VAR
#endif
             case ("magx")
                interp_vars_list(i) = MAGX_VAR
             case ("magy")
                interp_vars_list(i) = MAGY_VAR
             case ("magz")
                interp_vars_list(i) = MAGZ_VAR
             case ("pres")
                interp_vars_list(i) = PRES_VAR
             case ("velx")
                interp_vars_list(i) = VELX_VAR
             case ("vely")
                interp_vars_list(i) = VELY_VAR
             case ("velz")
                interp_vars_list(i) = VELZ_VAR
             end select
          end do
          field_idx = n_items
       end select
    end do
  
    deallocate( header_list )

  end subroutine parse_header

end subroutine Simulation_initBlock

