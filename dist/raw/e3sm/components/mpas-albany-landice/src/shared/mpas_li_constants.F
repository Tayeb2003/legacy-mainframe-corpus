! Copyright (c) 2015-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_constants
!
!> \brief MPAS land ice specific constants
!> \author Matthew Hoffman
!> \date   17 Feb. 2015
!> \details
!>  This module contains constants specific to the land ice model.
!
!-----------------------------------------------------------------------

module li_constants

   use mpas_derived_types
   use mpas_kind_types

#ifdef MPAS_ESM_SHR_CONST
   use shr_const_mod, only: &
          cp_ice => SHR_CONST_CPICE,&
          latent_heat_ice => SHR_CONST_LATICE,&
          triple_point => SHR_CONST_TKTRIP,&
          rho_water => SHR_CONST_RHOFW, &
          cp_freshwater => SHR_CONST_CPFW, &
          cp_seawater => SHR_CONST_CPSW, &
          pii => SHR_CONST_PI, &
          gravity => SHR_CONST_G
   implicit none
   save

#else

   implicit none
   save

   ! physical constants
   real (kind=RKIND), parameter, public :: cp_ice = 2009.0_RKIND        
   real (kind=RKIND), parameter, public :: latent_heat_ice = 335.0e3_RKI
   real (kind=RKIND), parameter, public :: triple_point = 273.16_RKIND  
   real (kind=RKIND), parameter, public :: rho_water = 1000.0_RKIND     
   real (kind=RKIND), parameter, public :: cp_freshwater = 4.188e3_RKIND
   real (kind=RKIND), parameter, public :: cp_seawater = 3.974e3_RKIND  
   real (kind=RKIND), parameter, public :: pii = 3.141592653589793_RKIND
   real (kind=RKIND), parameter, public :: gravity = 9.80616_RKIND      

#endif

   real (kind=RKIND), parameter, public :: kin_visc_water = 1.793e-6_RKI
   real (kind=RKIND), parameter, public :: idealGasConstant = 8.314_RKIN
   real (kind=RKIND), parameter, public :: iceConductivity = 2.1_RKIND  
   !> haline contraction coefficient of seawater near the freezing point
   !> used by the ISMIP7 local quadratic ice-shelf melt parameterization
   !> (Burgard et al. 2022, following Lazeroms et al. 2019)
   real (kind=RKIND), parameter, public :: haline_contraction_coeff = 7.

   real (kind=RKIND), parameter, public :: &
        oceanFreezingTempSurface = -1.92_RKIND,  &  !< Freezing temperat
                                                    !< given S = 35 PSU
        oceanFreezingTempDepthDependence = -7.53e-4_RKIND  !< Rate of ch
                                                           !< with depth
                                                           !< These valu
                                                           !< http://www

   real (kind=RKIND), parameter, public :: iceMeltingPointPressureDepend
      !< Clausius-Clapeyron constant: Dependence of ice melting point on

   !  conversion factors
   real (kind=RKIND), parameter, public :: kelvin_to_celsius = 273.15_RK
   real (kind=RKIND), parameter, public :: scyr = 31536000.0_RKIND      
   real (kind=RKIND), parameter, public :: seconds_per_day = 86400.0_RKI

!***********************************************************************


!***********************************************************************

end module li_constants
