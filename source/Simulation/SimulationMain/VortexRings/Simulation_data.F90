!!!
!
! Simulation_data for vortex rings setup.
!
! GCJIV4
!!!

module Simulation_data

  implicit none

#include "constants.h"
#include "Eos.h"

   !! *** Runtime Parameters *** !!

   real, save	:: p_amb, rho_amb
   real, save   :: sim_xShock, mach
   real, save   :: sim_gamma, sim_smallX, sim_smallRho, sim_smallP
   real, save   :: sim_xMin, sim_xMax, sim_yMin, sim_yMax, sim_zMin, sim_zMax
   real, save   :: rho_ps, p_ps, vx_ps

   real, save, dimension(EOS_NUM) :: eos_arr

   integer, save :: mode
 
   logical, save:: gcell=.true.

integer, save :: sim_meshMe
end module Simulation_data
