! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!***********************************************************************
!
!  mpas_constants
!
!> \brief   MPAS Constant Module
!> \author  Michael Duda
!> \date    03/27/13
!> \details 
!> This module provides various constants that can be used in different 
!> They may or may not be a physical quantity.
!
!-----------------------------------------------------------------------

module mpas_constants

   use mpas_kind_types
   use shr_const_mod, only: SHR_CONST_PI, SHR_CONST_OMEGA, SHR_CONST_G

   private :: SHR_CONST_PI, SHR_CONST_OMEGA, SHR_CONST_G

   ! Physical reference values come from E3SM's shared constants, which 
   ! them from the PhysicalConstantsDictionary (PCD).
   real (kind=RKIND), parameter :: pii     = real(SHR_CONST_PI, RKIND)  
   real (kind=RKIND), parameter :: omega   = real(SHR_CONST_OMEGA, RKIND
   real (kind=RKIND), parameter :: gravity = real(SHR_CONST_G, RKIND)   

   contains


!***********************************************************************
!
!  routine dummy
!
!> \brief   MPAS Dummy Routine
!> \author  Michael Duda
!> \date    03/27/13
!> \details 
!> This is a dummy routine that doesn't do anything.
!
!-----------------------------------------------------------------------
   subroutine dummy()

   end subroutine dummy

end module mpas_constants
