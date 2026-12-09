!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_unit_conversion
!
!> \brief MPAS sea ice analysis mode member: unit_conversion
!> \author Adrian K. Turner
!> \date   19th February 2016
!> \details
!>
!-----------------------------------------------------------------------

module seaice_unit_conversion

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: seaice_bootstrap_unit_conversion, &
             seaice_init_unit_conversion, &
             seaice_precompute_unit_conversion, &
             seaice_compute_unit_conversion, &
             seaice_restart_unit_conversion, &
             seaice_finalize_unit_conversion

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine seaice_bootstrap_unit_conversion
!
!> \brief   Bootstrap MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts all bootstraps required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_bootstrap_unit_conversion(domain, instance, err)!{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine seaice_bootstrap_unit_conversion!}}}

!***********************************************************************
!
!  routine seaice_init_unit_conversion
!
!> \brief   Initialize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_init_unit_conversion(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine seaice_init_unit_conversion!}}}

!***********************************************************************
!
!  routine seaice_precompute_unit_conversion
!
!> \brief   Precompute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts all pre-computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_precompute_unit_conversion(domain, instance, timeLe

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      integer, intent(in) :: timeLevel

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine seaice_precompute_unit_conversion!}}}

!***********************************************************************
!
!  routine seaice_compute_unit_conversion
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_compute_unit_conversion(domain, instance, timeLevel

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      integer, intent(in) :: timeLevel

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meltGrowthRatesPool

      real(kind=RKIND), dimension(:), pointer :: &
           surfaceIceMelt, &
           basalIceMelt, &
           lateralIceMelt, &
           snowMelt, &
           congelation, &
           snowiceFormation, &
           snowThicknessChange, &
           frazilFormation

      real(kind=RKIND), dimension(:,:), pointer :: &
           surfaceIceMeltCategory, &
           basalIceMeltCategory, &
           snowMeltCategory, &
           congelationCategory, &
           snowiceFormationCategory, &
           snowThicknessChangeCategory

      integer :: &
           iCell

      integer, pointer :: &
           nCellsSolve

      real(kind=RKIND), pointer :: &
           config_dt

      real(kind=RKIND) :: &
           meltGrowthRateConversionFactor

      err = 0

      block => domain % blocklist
      do while(associated(block))

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "melt_growth_rates"

         call MPAS_pool_get_array(meltGrowthRatesPool, "surfaceIceMelt",
         call MPAS_pool_get_array(meltGrowthRatesPool, "surfaceIceMeltCa
         call MPAS_pool_get_array(meltGrowthRatesPool, "basalIceMelt", b
         call MPAS_pool_get_array(meltGrowthRatesPool, "basalIceMeltCate
         call MPAS_pool_get_array(meltGrowthRatesPool, "lateralIceMelt",
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowMelt", snowM
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowMeltCategory
         call MPAS_pool_get_array(meltGrowthRatesPool, "congelation", co
         call MPAS_pool_get_array(meltGrowthRatesPool, "congelationCateg
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowiceFormation
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowiceFormation
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowThicknessCha
         call MPAS_pool_get_array(meltGrowthRatesPool, "snowThicknessCha
         call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation"

         call MPAS_pool_get_config(block % configs, "config_dt", config_

         ! convert growth/melt rates from m/timestep to m/s
         meltGrowthRateConversionFactor = 1.0_RKIND / config_dt

         do iCell = 1, nCellsSolve

            surfaceIceMelt(iCell)                = surfaceIceMelt(iCell)
            surfaceIceMeltCategory(:,iCell)      = surfaceIceMeltCategor
            basalIceMelt(iCell)                  = basalIceMelt(iCell)  
            basalIceMeltCategory(:,iCell)        = basalIceMeltCategory(
            lateralIceMelt(iCell)                = lateralIceMelt(iCell)
            snowMelt(iCell)                      = snowMelt(iCell)      
            snowMeltCategory(:,iCell)            = snowMeltCategory(:,iC
            congelation(iCell)                   = congelation(iCell)   
            congelationCategory(:,iCell)         = congelationCategory(:
            snowiceFormation(iCell)              = snowiceFormation(iCel
            snowiceFormationCategory(:,iCell)    = snowiceFormationCateg
            snowThicknessChange(iCell)           = snowThicknessChange(i
            snowThicknessChangeCategory(:,iCell) = snowThicknessChangeCa
            frazilFormation(iCell)               = frazilFormation(iCell

         enddo ! iCell

         block => block % next
      enddo

   end subroutine seaice_compute_unit_conversion!}}}

!***********************************************************************
!
!  routine seaice_restart_unit_conversion
!
!> \brief   Save restart for MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_restart_unit_conversion(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine seaice_restart_unit_conversion!}}}

!***********************************************************************
!
!  routine seaice_finalize_unit_conversion
!
!> \brief   Finalize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    19th February 2016
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_finalize_unit_conversion(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine seaice_finalize_unit_conversion!}}}

!-----------------------------------------------------------------------

end module seaice_unit_conversion

! vim: foldmethod=marker
