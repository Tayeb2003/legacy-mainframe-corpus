!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_area_variables
!
!> \brief MPAS sea ice analysis mode member: area_variables
!> \author Adrian K. Turner
!> \date   5th January 2016
!> \details
!>  MPAS sea ice analysis mode member: area_variables
!>
!-----------------------------------------------------------------------

module seaice_area_variables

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

   public :: seaice_bootstrap_area_variables, &
             seaice_init_area_variables, &
             seaice_precompute_area_variables, &
             seaice_compute_area_variables, &
             seaice_restart_area_variables, &
             seaice_finalize_area_variables

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine seaice_bootstrap_area_variables
!
!> \brief   Bootstrap MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts all bootstraps required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_bootstrap_area_variables(domain, instance, err)!{{{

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

   end subroutine seaice_bootstrap_area_variables!}}}

!***********************************************************************
!
!  routine seaice_init_area_variables
!
!> \brief   Initialize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_init_area_variables(domain, instance, err)!{{{

      use seaice_deactivate_unneeded_fields, only: &
          seaice_deactivate_unneeded_stream_fields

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

      call seaice_deactivate_unneeded_stream_fields(domain, "areaVariabl

   end subroutine seaice_init_area_variables!}}}

!***********************************************************************
!
!  routine seaice_precompute_area_variables
!
!> \brief   Precompute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts all pre-computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_precompute_area_variables(domain, instance, timeLev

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

   end subroutine seaice_precompute_area_variables!}}}

!***********************************************************************
!
!  routine seaice_compute_area_variables
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_compute_area_variables(domain, instance, timeLevel,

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
           areaVariablesAMPool, &
           icestatePool, &
           atmosCouplingPool, &
           shortwavePool, &
           atmosFluxesPool

      type(field1DReal), pointer :: &
           snowfallRateInitialArea, &
           rainfallRateInitialArea, &
           absorbedShortwaveFluxInitialArea, &
           latentHeatFluxInitialArea, &
           sensibleHeatFluxInitialArea, &
           longwaveUpInitialArea, &
           evaporativeWaterFluxInitialArea, &
           surfaceHeatFluxInitialArea, &
           surfaceConductiveFluxInitialArea

      type(field2DReal), pointer :: &
           surfaceHeatFluxCategoryInitialArea, &
           surfaceConductiveFluxCategoryInitialArea, &
           latentHeatFluxCategoryInitialArea, &
           sensibleHeatFluxCategoryInitialArea

      real(kind=RKIND), dimension(:), pointer :: &
           iceAreaCellInitial, &
           snowfallRate, &
           rainfallRate, &
           absorbedShortwaveFlux, &
           latentHeatFlux, &
           sensibleHeatFlux, &
           longwaveUp, &
           evaporativeWaterFlux, &
           surfaceHeatFlux, &
           surfaceConductiveFlux

      real(kind=RKIND), dimension(:,:), pointer :: &
           iceAreaCategoryInitial, &
           surfaceHeatFluxCategory, &
           surfaceConductiveFluxCategory, &
           latentHeatFluxCategory, &
           sensibleHeatFluxCategory

      integer, pointer :: &
           nCellsSolve

      integer :: &
           iCell

      err = 0

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_subpool(block % structs, "areaVariablesAM", 
         call MPAS_pool_get_subpool(block % structs, "icestate", icestat

         call MPAS_pool_get_array(icestatePool, "iceAreaCellInitial", ic
         call MPAS_pool_get_array(icestatePool, "iceAreaCategoryInitial"

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "atmos_coupling", a
         call MPAS_pool_get_subpool(block % structs, "shortwave", shortw
         call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", atm

         ! snowfallRate - fsnow
         call MPAS_pool_get_field(areaVariablesAMPool, "snowfallRateInit
         if (snowfallRateInitialArea % isActive) then
            call MPAS_pool_get_array(atmosCouplingPool, "snowfallRate", 
            do iCell = 1, nCellsSolve
               snowfallRateInitialArea % array(iCell) = snowfallRate(iCe
            enddo ! iCell
         endif

         ! rainfallRate - frain
         call MPAS_pool_get_field(areaVariablesAMPool, "rainfallRateInit
         if (rainfallRateInitialArea % isActive) then
            call MPAS_pool_get_array(atmosCouplingPool, "rainfallRate", 
            do iCell = 1, nCellsSolve
               rainfallRateInitialArea % array(iCell) = rainfallRate(iCe
            enddo ! iCell
         endif

         ! absorbedShortwaveFlux - fswabs
         call MPAS_pool_get_field(areaVariablesAMPool, "absorbedShortwav
         if (absorbedShortwaveFluxInitialArea % isActive) then
            call MPAS_pool_get_array(shortwavePool, "absorbedShortwaveFl
            do iCell = 1, nCellsSolve
               absorbedShortwaveFluxInitialArea % array(iCell) = absorbe
            enddo ! iCell
         endif

         ! latentHeatFlux - flat
         call MPAS_pool_get_field(areaVariablesAMPool, "latentHeatFluxIn
         if (latentHeatFluxInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "latentHeatFlux", 
            do iCell = 1, nCellsSolve
               latentHeatFluxInitialArea % array(iCell) = latentHeatFlux
            enddo ! iCell
         endif

         ! latentHeatFluxCategory - flatn
         call MPAS_pool_get_field(areaVariablesAMPool, "latentHeatFluxCa
         if (latentHeatFluxCategoryInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "latentHeatFluxCat
            do iCell = 1, nCellsSolve
               latentHeatFluxCategoryInitialArea % array(:,iCell) = &
                    latentHeatFluxCategory(:,iCell) * iceAreaCategoryIni
            enddo ! iCell
         endif

         ! sensibleHeatFlux - fsens
         call MPAS_pool_get_field(areaVariablesAMPool, "sensibleHeatFlux
         if (sensibleHeatFluxInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "sensibleHeatFlux"
            do iCell = 1, nCellsSolve
               sensibleHeatFluxInitialArea % array(iCell) = sensibleHeat
            enddo ! iCell
         endif

         ! sensibleHeatFluxCategory - fsensn
         call MPAS_pool_get_field(areaVariablesAMPool, "sensibleHeatFlux
         if (sensibleHeatFluxCategoryInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "sensibleHeatFluxC
            do iCell = 1, nCellsSolve
               sensibleHeatFluxCategoryInitialArea % array(:,iCell) = &
                    sensibleHeatFluxCategory(:,iCell) * iceAreaCategoryI
            enddo ! iCell
         endif

         ! longwaveUp - flwout
         call MPAS_pool_get_field(areaVariablesAMPool, "longwaveUpInitia
         if (longwaveUpInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "longwaveUp", long
            do iCell = 1, nCellsSolve
               longwaveUpInitialArea % array(iCell) = longwaveUp(iCell) 
            enddo ! iCell
         endif

         ! evaporativeWaterFlux - evap
         call MPAS_pool_get_field(areaVariablesAMPool, "evaporativeWater
         if (evaporativeWaterFluxInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "evaporativeWaterF
            do iCell = 1, nCellsSolve
               evaporativeWaterFluxInitialArea % array(iCell) = evaporat
            enddo ! iCell
         endif

         ! surfaceHeatFlux - fsurf
         call MPAS_pool_get_field(areaVariablesAMPool, "surfaceHeatFluxI
         if (surfaceHeatFluxInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "surfaceHeatFlux",
            do iCell = 1, nCellsSolve
               surfaceHeatFluxInitialArea % array(iCell) = surfaceHeatFl
            enddo ! iCell
         endif

         ! surfaceHeatFluxCategory - fsurfn
         call MPAS_pool_get_field(areaVariablesAMPool, "surfaceHeatFluxC
         if (surfaceHeatFluxCategoryInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "surfaceHeatFluxCa
            do iCell = 1, nCellsSolve
               surfaceHeatFluxCategoryInitialArea % array(:,iCell) = &
                    surfaceHeatFluxCategory(:,iCell) * iceAreaCategoryIn
            enddo ! iCell
         endif

         ! surfaceConductiveFlux - fcondtop
         call MPAS_pool_get_field(areaVariablesAMPool, "surfaceConductiv
         if (surfaceConductiveFluxInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "surfaceConductive
            do iCell = 1, nCellsSolve
               surfaceConductiveFluxInitialArea % array(iCell) = surface
            enddo ! iCell
         endif

         ! surfaceConductiveFluxCategory - fcondtopn
         call MPAS_pool_get_field(areaVariablesAMPool, "surfaceConductiv
                                                        surfaceConductiv
         if (surfaceConductiveFluxCategoryInitialArea % isActive) then
            call MPAS_pool_get_array(atmosFluxesPool, "surfaceConductive
            do iCell = 1, nCellsSolve
               surfaceConductiveFluxCategoryInitialArea % array(:,iCell)
                    surfaceConductiveFluxCategory(:,iCell) * iceAreaCate
            enddo ! iCell
         endif

         block => block % next
      enddo

   end subroutine seaice_compute_area_variables!}}}

!***********************************************************************
!
!  routine seaice_restart_area_variables
!
!> \brief   Save restart for MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_restart_area_variables(domain, instance, err)!{{{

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

   end subroutine seaice_restart_area_variables!}}}

!***********************************************************************
!
!  routine seaice_finalize_area_variables
!
!> \brief   Finalize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    5th January 2016
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_finalize_area_variables(domain, instance, err)!{{{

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

   end subroutine seaice_finalize_area_variables!}}}

!-----------------------------------------------------------------------

end module seaice_area_variables

! vim: foldmethod=marker
