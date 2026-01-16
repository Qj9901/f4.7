!!****h* source/physics/sourceTerms/Circuit/Circuit_interface
!!
!! NAME
!!  Circuit_interface
!!
!! SYNOPSIS
!!   use Circuit_interface,ONLY: Circuit, Circuit_fluxCalc, Circuit_init, Circuit_getVoltage
!!
!! DESCRIPTION
!! This is the header file for the circuit module that defines its
!! public interfaces.
!!
!!***

Module Circuit_interface

  interface
    subroutine Circuit(dt,dtOld,stime)
      real, INTENT(in) :: dt, dtOld, stime
    end subroutine Circuit
  end interface


  interface
    subroutine Circuit_fluxCalc(blkcnt, blklst, fluxNew)
      integer, intent(in) :: blkcnt
      integer, intent(in) :: blklst(blkcnt)
      real, intent(inout) :: fluxNew
    end subroutine Circuit_fluxCalc
  end interface


  interface
    subroutine Circuit_init()
    end subroutine Circuit_init
  end interface


  interface 
    subroutine Circuit_getVoltage(time,voltage)
      real, intent(in) :: time
      real, intent(out) :: voltage
    end subroutine Circuit_getVoltage  
  end interface


  interface
     subroutine Circuit_sendOutputData()
       implicit none
     end subroutine Circuit_sendOutputData
  end interface

end Module Circuit_interface
