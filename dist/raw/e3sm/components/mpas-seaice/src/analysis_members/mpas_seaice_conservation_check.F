!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_conservation_check
!
!> \brief MPAS sea ice analysis mode member: conservation_check
!> \author Adrian K. Turner
!> \date   9th September 2015
!> \details
!>  MPAS sea ice analysis mode member: conservation_check
!>
!-----------------------------------------------------------------------

module seaice_conservation_check

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager
   use mpas_log, only: mpas_log_write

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

   public :: seaice_bootstrap_conservation_check, &
             seaice_init_conservation_check, &
             seaice_precompute_conservation_check, &
             seaice_compute_conservation_check, &
             seaice_restart_conservation_check, &
             seaice_finalize_conservation_check

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine seaice_bootstrap_conservation_check
!
!> \brief   Bootstrap MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    10th November 2015
!> \details
!>  This routine conducts all boostraps required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_bootstrap_conservation_check(domain, instance, err)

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

   end subroutine seaice_bootstrap_conservation_check!}}}

!***********************************************************************
!
!  routine seaice_init_conservation_check
!
!> \brief   Initialize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_init_conservation_check(domain, instance, err)!{{{

     use seaice_constants, only: &
          pii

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

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool, &
           meshPool

      real(kind=RKIND), dimension(:), pointer :: &
           latCell, &
           areaCell

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           earthRadius, &
           earthArea

      real(kind=RKIND), dimension(:), pointer :: &
           domainArea

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres

      integer :: &
           iCell, &
           iHemisphere

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      integer, parameter :: &
           nVars = 1

      integer :: &
           nSums

      err = 0

      call MPAS_pool_get_config(domain % configs, "config_earth_radius",

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe
      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe
         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool

         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "domainAr
         call MPAS_pool_get_array(meshPool, "latCell", latCell)
         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)

         earthArea = 4.0_RKIND * pii * earthRadius**2

         do iCell = 1, nCellsSolve

            ! global
            cellInHemisphere(1,iCell) = 1

            ! northern hemisphere
            if (latCell(iCell) >= 0.0) then
               cellInHemisphere(2,iCell) = 1
            else
               cellInHemisphere(2,iCell) = 0
            endif

            ! southern hemisphere
            if (latCell(iCell) < 0.0) then
               cellInHemisphere(3,iCell) = 1
            else
               cellInHemisphere(3,iCell) = 0
            endif

            ! domain area
            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iHemisphere) = sumArray(iHemisphere) + areaCe
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckAreaAMPool, "domainArea"

      do iHemisphere = 1, nHemispheres
         domainArea(iHemisphere) = sumArrayOut(iHemisphere)
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

   end subroutine seaice_init_conservation_check!}}}

!***********************************************************************
!
!  routine seaice_precompute_conservation_check
!
!> \brief   Precompute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts all pre-computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_precompute_conservation_check(domain, instance, tim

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

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool, &
           conservationCheckEnergyAMPool, &
           conservationCheckMassAMPool, &
           conservationCheckSaltAMPool, &
           conservationCheckCarbonAMPool, &
           conservationCheckBlackCarbonAMPool

      integer, pointer :: &
           performConservationPrecompute

      logical, pointer :: &
           config_use_column_biogeochemistry, &
           config_use_zaerosols

      real(kind=RKIND), dimension(:), pointer :: &
           initialEnergy, &
           initialEnergyOcean, &
           initialMass, &
           initialMassOcean, &
           initialSalt, &
           initialSaltOcean, &
           initialCarbon, &
           initialBlackCarbon

      err = 0

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckAMPool, "performConserva

      if (performConservationPrecompute == 1) then

         ! zero the accumulated fluxes
         call reset_accumulated_variables(domain)

         ! initial total energy
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia

         call compute_total_energy(domain, initialEnergy, initialEnergyO

         ! initial total mass
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM

         call compute_total_mass(domain, initialMass, initialMassOcean)

         ! initial total salt
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS

         call compute_total_salt(domain, initialSalt, initialSaltOcean)

         ! initial total carbon
         call MPAS_pool_get_config(domain % configs, "config_use_column_

         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "initia

         if (config_use_column_biogeochemistry) then
            call compute_total_carbon(domain, initialCarbon)
         else
            initialCarbon = 0.0_RKIND
         endif

         ! initial total black carbon
         call MPAS_pool_get_config(domain % configs, "config_use_zaeroso
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "i

         if (config_use_zaerosols) then
            call compute_total_black_carbon(domain, initialBlackCarbon)
         else
            initialBlackCarbon = 0.0_RKIND
         endif

         performConservationPrecompute = 0

      endif

   end subroutine seaice_precompute_conservation_check!}}}

!***********************************************************************
!
!  routine seaice_compute_conservation_check
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_compute_conservation_check(domain, instance, timeLe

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

      logical, pointer :: &
           config_AM_conservationCheck_write_to_logfile

      integer :: &
           ierr

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool

      integer, pointer :: &
           nAccumulate, &
           performConservationPrecompute

      logical, pointer :: &
           config_use_column_biogeochemistry, &
           config_use_zaerosols

      type(MPAS_Time_type) :: &
           currentTime

      character(len=strKIND) :: &
           timeStr

      err = 0

      ! number of accumulations
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate", n
      nAccumulate = nAccumulate + 1

      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio

      if (config_AM_conservationCheck_write_to_logfile .and. &
          MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser
         call mpas_log_write('==========================================
         currentTime = MPAS_get_clock_time(domain % clock, MPAS_NOW, ier
         call MPAS_get_time(currentTime, dateTimeString=timeStr, ierr=ie
         call mpas_log_write(' Conservation checks: '//trim(timeStr))
      endif

      ! area analysis
      call area_analysis(domain, err)

      ! energy conservation check
      call energy_conservation(domain, err)

      ! mass conservation check
      call mass_conservation(domain, err)

      ! salt conservation check
      call salt_conservation(domain, err)

      ! initial total carbon
      call MPAS_pool_get_config(domain % configs, "config_use_column_bio
      if (config_use_column_biogeochemistry) call carbon_conservation(do

      if (config_AM_conservationCheck_write_to_logfile .and. &
         MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conserv
         call mpas_log_write('==========================================
      endif

      ! initial total black carbon
      call MPAS_pool_get_config(domain % configs, "config_use_zaerosols"
      if (config_use_zaerosols) call black_carbon_conservation(domain, e

      if (config_AM_conservationCheck_write_to_logfile .and. &
         MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conserv
         call mpas_log_write('==========================================
      endif

      ! set precompute to happen next timestep after output
      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "performConse
         performConservationPrecompute = 1
      endif

   end subroutine seaice_compute_conservation_check!}}}

!***********************************************************************
!
!  routine area_analysis
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    1st April 2021
!> \details
!>  Analyses areas used in the model.
!
!-----------------------------------------------------------------------

   subroutine area_analysis(domain, err)

      type(domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool, &
           meshPool, &
           tracersAggregatePool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           latCell, &
           iceAreaCell

      real(kind=RKIND), pointer :: &
           earthRadius, &
           earthArea

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      real(kind=RKIND), dimension(:), pointer :: &
           domainArea, &
           accumulatedSeaIceArea

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND) :: &
           seaiceAreaCell

      logical, pointer :: &
           config_AM_conservationCheck_write_to_logfile

      integer, pointer :: &
           nCellsSolve,   &
           nHemispheres,  &
           nAccumulate

      integer :: &
           iCell, &
           iHemisphere, &
           ierr

      integer, parameter :: &
           nVars = 1

      integer :: &
           nSums

      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe
      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv
         call MPAS_pool_get_dimension(blockPtr % dimensions, "nHemispher

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(meshPool, "latCell", latCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            seaiceAreaCell = areaCell(iCell) * iceAreaCell(iCell)

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iHemisphere) = sumArray(iHemisphere) + seaice
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckAreaAMPool, "accumulated

      do iHemisphere = 1, nHemispheres
         accumulatedSeaIceArea(iHemisphere) = accumulatedSeaIceArea(iHem
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Area analysis
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"

         accumulatedSeaIceArea(:) = accumulatedSeaIceArea(:)/nAccumulate

         call MPAS_pool_get_config(domain % configs, "config_earth_radiu

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "domainAr


         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Area analysis                         
            call mpas_log_write(' ')
            call mpas_log_write(' Earth radius                   (m) = '
            call mpas_log_write(' Earth area                    (m2) = '
            call mpas_log_write(' Domain area                   (m2) = '
            call mpas_log_write(' Sea-ice area                  (m2) = '

         endif

      endif

    end subroutine area_analysis

!***********************************************************************
!
!  routine energy_conservation
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine energy_conservation(domain, err)

      use seaice_constants, only: &
           seaiceLatentHeatMelting, &
           seaiceLatentHeatVaporization

      type(domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckEnergyAMPool, &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool

      real(kind=RKIND), dimension(:), pointer :: &
           initialEnergy, &
           initialEnergyOcean, &
           finalEnergy, &
           finalEnergyOcean, &
           energyChange, &
           energyChangeFlux, &
           netEnergyFlux, &
           absoluteEnergyError, &
           relativeEnergyError

      real(kind=RKIND), dimension(:), pointer :: &
           energyConsSurfaceHeatFlux, &
           energyConsAbsorbedShortwaveFlux, &
           energyConsOceanShortwaveFlux, &
           energyConsSensibleHeatFlux, &
           energyConsLongwaveUp, &
           energyConsLongwaveDown, &
           energyConsOceanHeatFlux, &
           energyConsFreezingPotential, &
           energyConsSnowfallHeat, &
           energyConsLatentHeat

      real(kind=RKIND) :: &
           surfaceHeatCell, &
           surfaceHeatFluxCell, &
           absorbedShortwaveFluxCell, &
           oceanShortwaveFluxCell, &
           sensibleHeatFluxCell, &
           longwaveUpCell, &
           longwaveDownCell, &
           oceanHeatCell, &
           freezingPotentialCell, &
           snowfallHeatCell, &
           latentHeatCell

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool, &
           icestatePool, &
           shortwavePool, &
           oceanFluxesPool, &
           atmosFluxesPool, &
           atmosCouplingPool, &
           diagnosticsPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceAreaCell, &
           iceAreaCellInitial, &
           absorbedShortwaveFlux, &
           oceanShortwaveFlux, &
           sensibleHeatFlux, &
           longwaveUp, &
           longwaveDown, &
           surfaceHeatFlux, &
           latentHeatFlux, &
           evaporativeWaterFlux, &
           oceanHeatFluxArea, &
           freezingMeltingPotentialInitial, &
           snowfallRate

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           dt, &
           earthArea

      logical, pointer :: &
           config_calc_surface_temperature, &
           config_AM_conservationCheck_write_to_logfile, &
           config_AM_conservationCheck_include_ocean

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres, &
           nAccumulate

      integer :: &
           iCell, &
           iHemisphere, &
           iSumPrev, &
           ierr

      integer :: &
           nVars

      integer :: &
           nSums

      real(kind=RKIND) :: &
           fluxScale

      logical, parameter :: &
           defaultLatentHeatFormulation = .true.

      err = 0

      call MPAS_pool_get_config(domain % blocklist % configs, "config_ca
      if (config_calc_surface_temperature) then
         nVars = 9
      else
         nVars = 5
      endif

      call MPAS_pool_get_config(domain % configs, "config_dt", dt)
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio

      !-------------------------------------------------------------
      ! Net heat flux to ice
      !-------------------------------------------------------------

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe
      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "icestate", ices
         call MPAS_pool_get_subpool(blockPtr % structs, "shortwave", sho
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_fluxes", 
         call MPAS_pool_get_subpool(blockPtr % structs, "atmos_fluxes", 
         call MPAS_pool_get_subpool(blockPtr % structs, "atmos_coupling"
         call MPAS_pool_get_subpool(blockPtr % structs, "diagnostics", d
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(icestatePool, "iceAreaCellInitial", ic
         call MPAS_pool_get_array(shortwavePool, "absorbedShortwaveFlux"
         call MPAS_pool_get_array(oceanFluxesPool, "oceanShortwaveFlux",
         call MPAS_pool_get_array(oceanFluxesPool, "oceanHeatFluxArea", 
         call MPAS_pool_get_array(atmosFluxesPool, "sensibleHeatFlux", s
         call MPAS_pool_get_array(atmosFluxesPool, "longwaveUp", longwav
         call MPAS_pool_get_array(atmosFluxesPool, "surfaceHeatFlux", su
         call MPAS_pool_get_array(atmosFluxesPool, "latentHeatFlux", lat
         call MPAS_pool_get_array(atmosFluxesPool, "evaporativeWaterFlux
         call MPAS_pool_get_array(atmosCouplingPool, "longwaveDown", lon
         call MPAS_pool_get_array(atmosCouplingPool, "snowfallRate", sno
         call MPAS_pool_get_array(diagnosticsPool, "freezingMeltingPoten
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            oceanHeatCell         = -oceanHeatFluxArea(iCell) * areaCell
            freezingPotentialCell = -max(0.0_RKIND, freezingMeltingPoten
            snowfallHeatCell      = -snowfallRate(iCell) * iceAreaCellIn

            do iHemisphere = 1, nHemispheres
               iSumPrev = (iHemisphere-1) * nVars
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iSumPrev+1) = sumArray(iSumPrev+1) + oceanHea
                  sumArray(iSumPrev+2) = sumArray(iSumPrev+2) + freezing
                  sumArray(iSumPrev+3) = sumArray(iSumPrev+3) + snowfall
               endif
            enddo ! iHemisphere

         enddo ! iCell

         if (defaultLatentHeatFormulation) then

            do iCell = 1, nCellsSolve

               latentHeatCell = latentHeatFlux(iCell) * iceAreaCell(iCel

               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+4) = sumArray(iSumPrev+4) + laten
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         else

            do iCell = 1, nCellsSolve

               latentHeatCell = evaporativeWaterFlux(iCell) * iceAreaCel

               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+4) = sumArray(iSumPrev+4) + laten
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         ! surface heat flux
         if (config_calc_surface_temperature) then

            do iCell = 1, nCellsSolve

               absorbedShortwaveFluxCell = absorbedShortwaveFlux(iCell) 
               oceanShortwaveFluxCell    = -oceanShortwaveFlux(iCell)   
               sensibleHeatFluxCell      = sensibleHeatFlux(iCell)      
               longwaveUpCell            = longwaveUp(iCell)            
               longwaveDownCell          = longwaveDown(iCell)          

               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+5) = sumArray(iSumPrev+5) + absor
                     sumArray(iSumPrev+6) = sumArray(iSumPrev+6) + ocean
                     sumArray(iSumPrev+7) = sumArray(iSumPrev+7) + sensi
                     sumArray(iSumPrev+8) = sumArray(iSumPrev+8) + longw
                     sumArray(iSumPrev+9) = sumArray(iSumPrev+9) + longw
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         else

            do iCell = 1, nCellsSolve

               surfaceHeatFluxCell = (surfaceHeatFlux(iCell) - latentHea

               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+5) = sumArray(iSumPrev+5) + surfa
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      do iHemisphere = 1, nHemispheres
         iSumPrev = (iHemisphere-1) * nVars
         energyConsOceanHeatFlux    (iHemisphere) = energyConsOceanHeatF
         energyConsFreezingPotential(iHemisphere) = energyConsFreezingPo
         energyConsSnowfallHeat     (iHemisphere) = energyConsSnowfallHe
         energyConsLatentHeat       (iHemisphere) = energyConsLatentHeat
      enddo ! iHemisphere

      if (config_calc_surface_temperature) then
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         do iHemisphere = 1, nHemispheres
            iSumPrev = (iHemisphere-1) * nVars
            energyConsAbsorbedShortwaveFlux(iHemisphere) = energyConsAbs
            energyConsOceanShortwaveFlux   (iHemisphere) = energyConsOce
            energyConsSensibleHeatFlux     (iHemisphere) = energyConsSen
            energyConsLongwaveUp           (iHemisphere) = energyConsLon
            energyConsLongwaveDown         (iHemisphere) = energyConsLon
         enddo ! iHemisphere
      else
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         do iHemisphere = 1, nHemispheres
            iSumPrev = (iHemisphere-1) * nVars
            energyConsSurfaceHeatFlux(iHemisphere) = energyConsSurfaceHe
         enddo ! iHemisphere
      endif

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Energy conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! convert fluxes to fluxes per m2 of whole earth and per second
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         fluxScale = 1.0_RKIND / (earthArea * real(nAccumulate))

         ! get initial energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia

         ! get final energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "finalE
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "finalE
         call compute_total_energy(domain, finalEnergy, finalEnergyOcean

         ! compute the energy change
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         energyChange(:) = finalEnergy(:) + finalEnergyOcean(:) - initia
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         energyChangeFlux(:) = energyChange(:) * (fluxScale / dt)

         ! surface heat flux
         if (config_calc_surface_temperature) then
            call MPAS_pool_get_array(conservationCheckEnergyAMPool, "ene
            energyConsSurfaceHeatFlux(:) = &
                 energyConsAbsorbedShortwaveFlux(:) + &
                 energyConsOceanShortwaveFlux(:) + &
                 energyConsSensibleHeatFlux(:) + &
                 energyConsLongwaveUp(:) + &
                 energyConsLongwaveDown(:)
         endif

         ! calculate the final net energy flux to the ice
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "netEne
         netEnergyFlux(:) = &
               energyConsSurfaceHeatFlux(:) &
             + energyConsSnowfallHeat(:) &
             + energyConsLatentHeat(:)

         if (.not. config_AM_conservationCheck_include_ocean) then
            netEnergyFlux(:) = netEnergyFlux(:) &
                 + energyConsOceanHeatFlux(:) &
                 + energyConsFreezingPotential(:)
         endif

         ! absolute error
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "absolu
         absoluteEnergyError(:) = netEnergyFlux(:) * dt - energyChange(:

         ! rescale fluxes
         energyConsSurfaceHeatFlux(:)       = energyConsSurfaceHeatFlux(
         energyConsAbsorbedShortwaveFlux(:) = energyConsAbsorbedShortwav
         energyConsOceanShortwaveFlux(:)    = energyConsOceanShortwaveFl
         energyConsSensibleHeatFlux(:)      = energyConsSensibleHeatFlux
         energyConsLongwaveUp(:)            = energyConsLongwaveUp(:)   
         energyConsLongwaveDown(:)          = energyConsLongwaveDown(:) 
         energyConsSnowfallHeat(:)          = energyConsSnowfallHeat(:) 
         energyConsLatentHeat(:)            = energyConsLatentHeat(:)   
         energyConsOceanHeatFlux(:)         = energyConsOceanHeatFlux(:)
         energyConsFreezingPotential(:)     = energyConsFreezingPotentia
         netEnergyFlux(:)                   = netEnergyFlux(:)          

         ! relative flux error
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "relati
         do iHemisphere = 1, nHemispheres
            if (abs(finalEnergy(iHemisphere)) > 0.0) then
               relativeEnergyError(iHemisphere) = absoluteEnergyError(iH
            else
               relativeEnergyError(iHemisphere) = 0.0_RKIND
            endif
         enddo ! iHemisphere

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Energy conservation check')
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' **Not included in net change.')
            endif
            call mpas_log_write(' ')
            call mpas_log_write(' Initial energy ice             (J) = '
            call mpas_log_write(' Final energy ice               (J) = '
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Initial energy ocean           (J) 
               call mpas_log_write(' Final energy ocean             (J) 
            endif
            call mpas_log_write(' Energy change                  (J) = '
            call mpas_log_write(' Energy change flux          (W/m2) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Surface heat flux           (W/m2) = '
            call mpas_log_write('    Absorbed shortwave flux  (W/m2) = '
            call mpas_log_write('    Ocean Shortwave flux     (W/m2) = '
            call mpas_log_write('    Sensible heat flux       (W/m2) = '
            call mpas_log_write('    Longwave up              (W/m2) = '
            call mpas_log_write('    Longwave down            (W/m2) = '
            if (.not. config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Ocean heat flux             (W/m2) 
               call mpas_log_write(' Freezing heat flux          (W/m2) 
            else
               call mpas_log_write(' Ocean heat flux**           (W/m2) 
               call mpas_log_write(' Freezing heat flux**        (W/m2) 
            endif
            call mpas_log_write(' Snowfall heat flux          (W/m2) = '
            call mpas_log_write(' Latent heat flux            (W/m2) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Net energy change              (J) = '
            call mpas_log_write(' Net energy flux             (W/m2) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute energy error          (J) = '
            call mpas_log_write(' Absolute energy error       (W/m2) = '
            call mpas_log_write(' Relative energy error              = '

         endif

      endif

    end subroutine energy_conservation

!***********************************************************************
!
!  routine mass_conservation
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    11th September 2015
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine mass_conservation(domain, err)

      use seaice_constants, only: &
           seaiceDensityIce

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckMassAMPool, &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool

      real(kind=RKIND), dimension(:), pointer :: &
           initialMass, &
           initialMassOcean, &
           finalMass, &
           finalMassOcean, &
           iceMassChange, &
           iceMassChangeFlux, &
           oceanMassChange, &
           oceanMassChangeFlux, &
           massChange, &
           massChangeFlux, &
           netMassFlux, &
           absoluteMassError, &
           relativeMassError

      real(kind=RKIND), dimension(:), pointer :: &
           massConsRainfallRate, &
           massConsSnowfallRate, &
           massConsEvaporation, &
           massConsFreshWater, &
           massConsFrazilWater

      real(kind=RKIND) :: &
           rainfallCell, &
           snowfallCell, &
           evaporativeWaterCell, &
           oceanFreshWaterCell, &
           frazilCell

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool, &
           icestatePool, &
           atmosCouplingPool, &
           atmosFluxesPool, &
           oceanFluxesPool, &
           meltGrowthRatesPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceAreaCell, &
           iceAreaCellInitial, &
           rainfallRate, &
           snowfallRate, &
           evaporativeWaterFlux, &
           oceanFreshWaterFluxArea, &
           frazilFormation

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           dt, &
           earthArea

      logical, pointer :: &
           config_update_ocean_fluxes, &
           config_AM_conservationCheck_write_to_logfile, &
           config_AM_conservationCheck_include_ocean

      character(len=strKIND), pointer :: &
           config_thermodynamics_type

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres, &
           nAccumulate

      integer :: &
           iCell, &
           iHemisphere, &
           iSumPrev, &
           ierr

      integer, parameter :: &
           nVars = 5

      integer :: &
           nSums

      real(kind=RKIND) :: &
           fluxScale

      err = 0

      call MPAS_pool_get_config(domain % configs, "config_dt", dt)
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio

      !-------------------------------------------------------------
      ! Net mass flux to ice
      !-------------------------------------------------------------

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe
      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_config(blockPtr % configs, "config_update_oc
         call MPAS_pool_get_config(blockPtr % configs, "config_thermodyn

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "icestate", ices
         call MPAS_pool_get_subpool(blockPtr % structs, "atmos_coupling"
         call MPAS_pool_get_subpool(blockPtr % structs, "atmos_fluxes", 
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_fluxes", 
         call MPAS_pool_get_subpool(blockPtr % structs, "melt_growth_rat
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(icestatePool, "iceAreaCellInitial", ic
         call MPAS_pool_get_array(atmosCouplingPool, "rainfallRate", rai
         call MPAS_pool_get_array(atmosCouplingPool, "snowfallRate", sno
         call MPAS_pool_get_array(atmosFluxesPool, "evaporativeWaterFlux
         call MPAS_pool_get_array(oceanFluxesPool, "oceanFreshWaterFluxA
         call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation"
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            rainfallCell         = rainfallRate(iCell) * iceAreaCellInit
            snowfallCell         = snowfallRate(iCell) * iceAreaCellInit
            evaporativeWaterCell = evaporativeWaterFlux(iCell) * iceArea
            oceanFreshWaterCell  = -oceanFreshWaterFluxArea(iCell) * are

            do iHemisphere = 1, nHemispheres
               iSumPrev = (iHemisphere-1) * nVars
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iSumPrev+1) = sumArray(iSumPrev+1) + rainfall
                  sumArray(iSumPrev+2) = sumArray(iSumPrev+2) + snowfall
                  sumArray(iSumPrev+3) = sumArray(iSumPrev+3) + evaporat
                  sumArray(iSumPrev+4) = sumArray(iSumPrev+4) + oceanFre
               endif
            enddo ! iHemisphere

         enddo ! iCell

         ! frazil ice
         if (config_update_ocean_fluxes .and. trim(config_thermodynamics

            do iCell = 1, nCellsSolve

               frazilCell = (frazilFormation(iCell) * areaCell(iCell) * 
               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+5) = sumArray(iSumPrev+5) + frazi
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsRai
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsSno
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsEva
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsFre
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsFra

      do iHemisphere = 1, nHemispheres
         iSumPrev = (iHemisphere-1) * nVars
         massConsRainfallRate(iHemisphere) = massConsRainfallRate(iHemis
         massConsSnowfallRate(iHemisphere) = massConsSnowfallRate(iHemis
         massConsEvaporation (iHemisphere) = massConsEvaporation (iHemis
         massConsFreshWater  (iHemisphere) = massConsFreshWater  (iHemis
         massConsFrazilWater (iHemisphere) = massConsFrazilWater (iHemis
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Mass conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! convert to fluxes per m2 of whole earth and per second
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         fluxScale = 1.0_RKIND / (earthArea * real(nAccumulate))

         ! get initial mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM

         ! get final mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "finalMas
         call MPAS_pool_get_array(conservationCheckMassAMPool, "finalMas
         call compute_total_mass(domain, finalMass, finalMassOcean)

         ! compute the mass change
         call MPAS_pool_get_array(conservationCheckMassAMPool, "massChan
         massChange(:) = finalMass(:) + finalMassOcean(:) - initialMass(
         call MPAS_pool_get_array(conservationCheckMassAMPool, "massChan
         massChangeFlux(:) = massChange(:) * (fluxScale / dt)

         call MPAS_pool_get_array(conservationCheckMassAMPool, "iceMassC
         iceMassChange(:) = finalMass(:) - initialMass(:)
         call MPAS_pool_get_array(conservationCheckMassAMPool, "iceMassC
         iceMassChangeFlux(:) = iceMassChange(:) * (fluxScale / dt)

         call MPAS_pool_get_array(conservationCheckMassAMPool, "oceanMas
         oceanMassChange(:) = finalMassOcean(:) - initialMassOcean(:)
         call MPAS_pool_get_array(conservationCheckMassAMPool, "oceanMas
         oceanMassChangeFlux(:) = oceanMassChange(:) * (fluxScale / dt)

         ! calculate the final net mass flux to the ice
         call MPAS_pool_get_array(conservationCheckMassAMPool, "netMassF
         netMassFlux(:) = &
                massConsRainfallRate(:) &
              + massConsSnowfallRate(:) &
              + massConsEvaporation(:)

         if (.not. config_AM_conservationCheck_include_ocean) then
            netMassFlux(:) = netMassFlux(:) &
                 + massConsFreshWater(:) &
                 + massConsFrazilWater(:)
         endif

         ! absolute error
         call MPAS_pool_get_array(conservationCheckMassAMPool, "absolute
         absoluteMassError(:) = netMassFlux(:) * dt - massChange(:)

         ! rescale fluxes
         massConsRainfallRate(:) = massConsRainfallRate(:) * fluxScale
         massConsSnowfallRate(:) = massConsSnowfallRate(:) * fluxScale
         massConsEvaporation(:)  = massConsEvaporation(:)  * fluxScale
         massConsFreshWater(:)   = massConsFreshWater(:)   * fluxScale
         massConsFrazilWater(:)  = massConsFrazilWater(:)  * fluxScale
         netMassFlux(:)          = netMassFlux(:)          * fluxScale

         ! compute the final energy error
         call MPAS_pool_get_array(conservationCheckMassAMPool, "relative
         do iHemisphere = 1, nHemispheres
            if (abs(finalMass(iHemisphere)) > 0.0) then
               relativeMassError(iHemisphere) = absoluteMassError(iHemis
            else
               relativeMassError(iHemisphere) = 0.0_RKIND
            endif
         enddo ! iHemisphere

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Mass conservation check')
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' **Not included in net change.')
            endif
            call mpas_log_write(' ')
            call mpas_log_write(' Initial mass ice              (kg) = '
            call mpas_log_write(' Final mass ice                (kg) = '
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Initial mass ocean            (kg) 
               call mpas_log_write(' Final mass ocean              (kg) 
            endif
            call mpas_log_write(' Ice mass change               (kg) = '
            call mpas_log_write(' Ice mass change flux      (kg/m2s) = '
            call mpas_log_write(' Ocean mass change             (kg) = '
            call mpas_log_write(' Ocean mass change flux    (kg/m2s) = '
            call mpas_log_write(' Mass change                   (kg) = '
            call mpas_log_write(' Mass change flux          (kg/m2s) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Rainfall mass flux        (kg/m2s) = '
            call mpas_log_write(' Snowfall mass flux        (kg/m2s) = '
            call mpas_log_write(' Evaporative mass flux     (kg/m2s) = '
            if (.not. config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Fresh water mass flux     (kg/m2s) 
               call mpas_log_write(' Frazil water flux         (kg/m2s) 
            else
               call mpas_log_write(' Fresh water mass flux**   (kg/m2s) 
               call mpas_log_write(' Frazil water flux**       (kg/m2s) 
            endif
            call mpas_log_write(' ')
            call mpas_log_write(' Net mass change               (kg) = '
            call mpas_log_write(' Net mass flux             (kg/m2s) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute mass error           (kg) = '
            call mpas_log_write(' Absolute mass error       (kg/m2s) = '
            call mpas_log_write(' Relative mass error                = '

         endif

      endif

    end subroutine mass_conservation

!***********************************************************************
!
!  routine salt_conservation
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    11th September 2015
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine salt_conservation(domain, err)

      use seaice_constants, only: &
           seaiceDensityIce, &
           seaiceReferenceSalinity

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckSaltAMPool, &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool

      real(kind=RKIND), dimension(:), pointer :: &
           initialSalt, &
           initialSaltOcean, &
           finalSalt, &
           finalSaltOcean, &
           saltChange, &
           saltChangeFlux, &
           netSaltFlux, &
           absoluteSaltError, &
           relativeSaltError

      real(kind=RKIND), dimension(:), pointer :: &
           saltConsOceanSaltFlux, &
           saltConsFrazilSaltFlux

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           oceanFluxesPool, &
           meltGrowthRatesPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           oceanSaltFluxArea, &
           frazilFormation

      real(kind=RKIND) :: &
           frazilCell, &
           oceanSaltCell

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           dt, &
           earthArea

      logical, pointer :: &
           config_update_ocean_fluxes, &
           config_AM_conservationCheck_write_to_logfile, &
           config_AM_conservationCheck_include_ocean

      character(len=strKIND), pointer :: &
           config_thermodynamics_type

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres, &
           nAccumulate

      integer :: &
           iCell, &
           iHemisphere, &
           iSumPrev, &
           ierr

      integer, parameter :: &
           nVars = 2

      integer :: &
           nSums

      real(kind=RKIND) :: &
           fluxScale

      err = 0

      call MPAS_pool_get_config(domain % configs, "config_dt", dt)
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio

      !-------------------------------------------------------------
      ! Net salt flux to ice
      !-------------------------------------------------------------

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe
      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_config(blockPtr % configs, "config_update_oc
         call MPAS_pool_get_config(blockPtr % configs, "config_thermodyn

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_fluxes", 
         call MPAS_pool_get_subpool(blockPtr % structs, "melt_growth_rat
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(oceanFluxesPool, "oceanSaltFluxArea", 
         call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation"
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            oceanSaltCell = -oceanSaltFluxArea(iCell) * areaCell(iCell)

            do iHemisphere = 1, nHemispheres
               iSumPrev = (iHemisphere-1) * nVars
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iSumPrev+1) = sumArray(iSumPrev+1) + oceanSal
               endif
            enddo ! iHemisphere

         enddo ! iCell

         ! frazil
         if (config_update_ocean_fluxes .and. trim(config_thermodynamics

            do iCell = 1, nCellsSolve

               frazilCell = (frazilFormation(iCell) * areaCell(iCell) * 
               do iHemisphere = 1, nHemispheres
                  iSumPrev = (iHemisphere-1) * nVars
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     sumArray(iSumPrev+2) = sumArray(iSumPrev+2) + frazi
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltConsOce
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltConsFra

      do iHemisphere = 1, nHemispheres
         iSumPrev = (iHemisphere-1) * nVars
         saltConsOceanSaltFlux (iHemisphere) = saltConsOceanSaltFlux (iH
         saltConsFrazilSaltFlux(iHemisphere) = saltConsFrazilSaltFlux(iH
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Salt conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! convert fluxes to fluxes per m2 of whole earth and per second
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         fluxScale = 1.0_RKIND / (earthArea * real(nAccumulate))

         ! get initial salt content
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS

         ! get final salt content
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "finalSal
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "finalSal
         call compute_total_salt(domain, finalSalt, finalSaltOcean)

         ! compute the salt content change
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltChan
         saltChange(:) = finalSalt(:) + finalSaltOcean(:) - initialSalt(
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltChan
         saltChangeFlux(:) = saltChange(:) * (fluxScale / dt)

         ! calculate the final net salt flux to the ice
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "netSaltF
         if (.not. config_AM_conservationCheck_include_ocean) then
            netSaltFlux(:) = &
                 + saltConsOceanSaltFlux(:) &
                 + saltConsFrazilSaltFlux(:)
         endif

         ! absolute error
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "absolute
         absoluteSaltError(:) = netSaltFlux(:) * dt - saltChange(:)

         ! rescale fluxes
         saltConsOceanSaltFlux(:)  = saltConsOceanSaltFlux(:)  * fluxSca
         saltConsFrazilSaltFlux(:) = saltConsFrazilSaltFlux(:) * fluxSca
         netSaltFlux(:)            = netSaltFlux(:)            * fluxSca

         ! compute the final salt error
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "relative
         do iHemisphere = 1, nHemispheres
            if (abs(finalSalt(iHemisphere)) > 0.0) then
               relativeSaltError(iHemisphere) = absoluteSaltError(iHemis
            else
               relativeSaltError(iHemisphere) = 0.0_RKIND
            endif
         enddo ! iHemisphere

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Salt conservation check')
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' **Not included in net change.')
            endif
            call mpas_log_write(' ')
            call mpas_log_write(' Initial salt ice              (kg) = '
            call mpas_log_write(' Final salt ice                (kg) = '
            if (config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Initial salt ocean            (kg) 
               call mpas_log_write(' Final salt ocean              (kg) 
            endif
            call mpas_log_write(' Salt change                   (kg) = '
            call mpas_log_write(' Salt change flux          (kg/m2s) = '
            call mpas_log_write(' ')
            if (.not. config_AM_conservationCheck_include_ocean) then
               call mpas_log_write(' Ocean salt flux           (kg/m2s) 
               call mpas_log_write(' Frazil salt flux          (kg/m2s) 
            else
               call mpas_log_write(' Ocean salt flux**         (kg/m2s) 
               call mpas_log_write(' Frazil salt flux**        (kg/m2s) 
            endif
            call mpas_log_write(' ')
            call mpas_log_write(' Net salt change               (kg) = '
            call mpas_log_write(' Net salt flux             (kg/m2s) = '
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute salt error           (kg) = '
            call mpas_log_write(' Absolute salt error       (kg/m2s) = '
            call mpas_log_write(' Relative salt error                = '

         endif

      endif

    end subroutine salt_conservation

!***********************************************************************
!
!  routine carbon_conservation
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Nicole Jeffery
!> \date    27 May 2020
!> \details
!>  This routine conducts all computations to verify carbon conservation
!>  in seaice.
!
!-----------------------------------------------------------------------

   subroutine carbon_conservation(domain, err)

      use seaice_constants, only: &
           gramsCarbonPerMolCarbon

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      integer, pointer :: &
           maxAlgaeType, &
           maxDOCType, &
           maxDICType, &
           maxDONType, &
           maxIronType

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckCarbonAMPool, &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool

      real(kind=RKIND), dimension(:), pointer :: &
           initialCarbon, &
           finalCarbon, &
           carbonChange, &
           carbonChangeFlux, &
           netCarbonFlux, &
           checkCarbonFlux, &
           absoluteCarbonError, &
           relativeCarbonError, &
           iceAreaCell, &
           accumAbsoluteCarbonError, &
           accumRelativeCarbonError

      real(kind=RKIND), dimension(:), pointer :: &
           carbonConsOceanCarbonFlux, &
           carbonConsOceanCarbonFluxCheck, &
           carbonConsDiatomFlux, &
           carbonConsSmallAlgaeFlux, &
           carbonConsDOC1Flux, &
           carbonConsDOC2Flux, &
           carbonConsDICFlux, &
           carbonConsTOCFlux, &
           carbonConsDONCarbonFlux, &
           carbonConsHumicsFlux, &
           carbonConsSemiLabileDOCFlux

      real(kind=RKIND), pointer :: &
           config_ratio_C_to_N_diatoms, &
           config_ratio_C_to_N_small_plankton, &
           config_ratio_C_to_N_phaeocystis, &
           config_ratio_C_to_N_proteins

      real(kind=RKIND) :: &
           totalOceanCarbonCell, &
           totalOceanCarbonCellCheck, &
           totalOceanDiatomCell, &
           totalOceanSmallAlgaeCell, &
           totalOceanDOC1Cell, &
           totalOceanDOC2Cell, &
           totalOceanDONCarbonCell, &
           totalOceanDICCell, &
           totalOceanHumicsCell, &
           totalOceanSemiLabileDOCCell

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool, &
           biogeochemistryPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           totalOceanCarbonFlux, &  ! weighted by sea ice area fraction
           oceanHumicsFluxArea

      real(kind=RKIND), dimension(:,:), pointer :: &
           oceanBioFluxes, &
           oceanAlgaeFluxArea, &
           oceanDOCFluxArea, &
           oceanDICFluxArea, &
           oceanDONFluxArea

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           dt, &
           earthArea, &
           relativeErrorBounds

      logical, pointer :: &
           config_AM_conservationCheck_write_to_logfile, &
           config_AM_conservationCheck_carbon_failure_abort

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres, &
           nAccumulate

      type (MPAS_Time_Type) :: &
           currTime, &
           startTime

      integer :: &
           iCell, &
           iHemisphere, &
           iSumPrev, &
           ierr

      integer :: &
           nVars, &
           nZBGC, &
           nSums

      real(kind=RKIND) :: &
           checkFluxTotal

      real(kind=RKIND) :: &
           fluxScale, &
           relativeErrorStepBound

      character(len=strKIND) :: &
           timeStr, &
           timeStrStart

      character(len=16) :: &
           valStr

      err = 0
      relativeErrorStepBound = 1.0E-7 ! mass conservation relative error

      call MPAS_pool_get_config(domain % configs, "config_dt", dt)
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio

      !-------------------------------------------------------------
      ! Net carbon flux to ice
      !-------------------------------------------------------------

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      nVars = 10

      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_t
         call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_t
         call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_t
         call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_t
         call MPAS_pool_get_dimension(blockPtr % dimensions, "maxAlgaeTy
         call MPAS_pool_get_dimension(blockPtr % dimensions, "maxDOCType
         call MPAS_pool_get_dimension(blockPtr % dimensions, "maxDICType
         call MPAS_pool_get_dimension(blockPtr % dimensions, "maxDONType
         call MPAS_pool_get_dimension(blockPtr % dimensions, "maxIronTyp


         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(biogeochemistryPool, "totalOceanCarbon
         call MPAS_pool_get_array(biogeochemistryPool, "oceanBioFluxes",
         call MPAS_pool_get_array(biogeochemistryPool, "oceanAlgaeFluxAr
         call MPAS_pool_get_array(biogeochemistryPool, "oceanDOCFluxArea
         call MPAS_pool_get_array(biogeochemistryPool, "oceanDICFluxArea
         call MPAS_pool_get_array(biogeochemistryPool, "oceanDONFluxArea
         call MPAS_pool_get_array(biogeochemistryPool, "oceanHumicsFluxA
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            ! compute total carbon flux to ocean from individual fluxes

            nZBGC = 1
            totalOceanDiatomCell = oceanAlgaeFluxArea(nZBGC,iCell) * are
               config_ratio_C_to_N_diatoms * gramsCarbonPerMolCarbon * 1
            nZBGC = nZBGC+1
            totalOceanSmallAlgaeCell = oceanAlgaeFluxArea(nZBGC,iCell) *
               config_ratio_C_to_N_small_plankton * gramsCarbonPerMolCar
            nZBGC = 1
            totalOceanDOC1Cell = oceanDOCFluxArea(nZBGC,iCell) * areaCel
               gramsCarbonPerMolCarbon * 1.0e-6_RKIND
            nZBGC = nZBGC+1
            totalOceanDOC2Cell = oceanDOCFluxArea(nZBGC,iCell) * areaCel
               gramsCarbonPerMolCarbon * 1.0e-6_RKIND

            nZBGC = 1
            totalOceanDICCell = oceanDICFluxArea(nZBGC,iCell) * areaCell
               gramsCarbonPerMolCarbon * 1.0e-6_RKIND

            nZBGC = 1
            totalOceanDONCarbonCell = oceanDONFluxArea(nZBGC,iCell) * ar
               config_ratio_C_to_N_proteins * gramsCarbonPerMolCarbon * 

            totalOceanSemiLabileDOCCell = totalOceanDONCarbonCell + tota
               totalOceanDOC2Cell

            totalOceanHumicsCell = oceanHumicsFluxArea(iCell) * areaCell
               gramsCarbonPerMolCarbon * 1.0e-6_RKIND

            totalOceanCarbonCellCheck = totalOceanHumicsCell + totalOcea
               totalOceanDOC2Cell + totalOceanDOC1Cell + totalOceanDiato
               totalOceanDICCell

            ! carbon flux to ocean computed in code
            totalOceanCarbonCell = totalOceanCarbonFlux(iCell) * areaCel
               gramsCarbonPerMolCarbon * 1.0e-6_RKIND

            do iHemisphere = 1, nHemispheres
               iSumPrev = (iHemisphere-1) * nVars
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iSumPrev+1) = sumArray(iSumPrev+1) + totalOce
                  sumArray(iSumPrev+2) = sumArray(iSumPrev+2) + totalOce
                  sumArray(iSumPrev+3) = sumArray(iSumPrev+3) + totalOce
                  sumArray(iSumPrev+4) = sumArray(iSumPrev+4) + totalOce
                  sumArray(iSumPrev+5) = sumArray(iSumPrev+5) + totalOce
                  sumArray(iSumPrev+6) = sumArray(iSumPrev+6) + totalOce
                  sumArray(iSumPrev+7) = sumArray(iSumPrev+7) + totalOce
                  sumArray(iSumPrev+8) = sumArray(iSumPrev+8) + totalOce
                  sumArray(iSumPrev+9) = sumArray(iSumPrev+9) + totalOce
                  sumArray(iSumPrev+10)= sumArray(iSumPrev+10) + totalOc
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon

      do iHemisphere = 1, nHemispheres
         iSumPrev = (iHemisphere-1) * nVars
         carbonConsOceanCarbonFlux(iHemisphere) = carbonConsOceanCarbonF
         carbonConsOceanCarbonFluxCheck(iHemisphere) = carbonConsOceanCa
         carbonConsDiatomFlux(iHemisphere) = carbonConsDiatomFlux(iHemis
         carbonConsSmallAlgaeFlux(iHemisphere) = carbonConsSmallAlgaeFlu
         carbonConsDOC1Flux(iHemisphere) = carbonConsDOC1Flux(iHemispher
         carbonConsDOC2Flux(iHemisphere) = carbonConsDOC2Flux(iHemispher
         carbonConsDICFlux(iHemisphere) = carbonConsDICFlux(iHemisphere)
         carbonConsDONCarbonFlux(iHemisphere) = carbonConsDONCarbonFlux(
         carbonConsHumicsFlux(iHemisphere) = carbonConsHumicsFlux(iHemis
         carbonConsSemiLabileDOCFlux(iHemisphere) = carbonConsSemiLabile
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Carbon conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! convert fluxes to fluxes per m2 of whole earth and per second
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         fluxScale = 1.0_RKIND / (earthArea * real(nAccumulate))

         ! get initial carbon content
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "initia

         ! get final carbon content
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "finalC
         call compute_total_carbon(domain, finalCarbon)

         ! compute the carbon content change
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbon
         carbonChange(:) = finalCarbon(:) - initialCarbon(:)
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbon
         carbonChangeFlux(:) = carbonChange(:) * (fluxScale / dt)

         ! calculate the final net carbon flux to the ice
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "netCar
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "checkC
         !netCarbonFlux(:) = &
         !     - carbonConsOceanCarbonFlux(:)
         netCarbonFlux(:) = &
              - carbonConsOceanCarbonFluxCheck(:)
         checkCarbonFlux(:) = carbonConsOceanCarbonFlux(:) &
              - carbonConsOceanCarbonFluxCheck(:)

         ! absolute error
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "absolu
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumA
         absoluteCarbonError(:) = netCarbonFlux(:) * dt - carbonChange(:

         ! rescale fluxes
         carbonConsOceanCarbonFlux(:) = carbonConsOceanCarbonFlux(:) * f
         carbonConsDiatomFlux(:) = carbonConsDiatomFlux(:) * fluxScale
         carbonConsSmallAlgaeFlux(:) = carbonConsSmallAlgaeFlux(:) * flu
         carbonConsDOC1Flux(:) = carbonConsDOC1Flux(:) * fluxScale
         carbonConsDOC2Flux(:) = carbonConsDOC2Flux(:) * fluxScale
         carbonConsDONCarbonFlux(:) = carbonConsDONCarbonFlux(:) * fluxS
         carbonConsDICFlux(:) = carbonConsDICFlux(:) * fluxScale
         carbonConsHumicsFlux(:) = carbonConsHumicsFlux(:) * fluxScale
         carbonConsSemiLabileDOCFlux(:) = carbonConsSemiLabileDOCFlux(:)
         carbonConsOceanCarbonFluxCheck(:) = carbonConsOceanCarbonFluxCh
         netCarbonFlux(:)             = netCarbonFlux(:)             * f
         checkCarbonFlux(:)           = checkCarbonFlux(:)           * f
         carbonConsTOCFlux(:) = carbonConsDiatomFlux(:) + carbonConsSmal
            carbonConsDOC1Flux(:) + carbonConsDOC2Flux(:) + carbonConsDO
            carbonConsHumicsFlux(:)

         ! compute the final carbon error
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "relati
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumR
         do iHemisphere = 1, nHemispheres
            if (abs(finalCarbon(iHemisphere)) > 0.0) then
               relativeCarbonError(iHemisphere) = absoluteCarbonError(iH
            else
               relativeCarbonError(iHemisphere) = 0.0_RKIND
            endif
         enddo ! iHemisphere

         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "relati
         relativeErrorBounds = relativeErrorBounds + relativeErrorStepBo

         startTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME
         currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr=i

         call MPAS_get_time(currTime, dateTimeString=timeStr, ierr=ierr)
         call MPAS_get_time(startTime, dateTimeString=timeStrStart, ierr

         if (trim(timeStr) /= trim(timeStrStart)) then
            accumRelativeCarbonError(:) = accumRelativeCarbonError(:) + 
            accumAbsoluteCarbonError(:) = accumAbsoluteCarbonError(:) + 
            !-----------------------------------------------------------
            ! Output to log file
            !-----------------------------------------------------------

            if (config_AM_conservationCheck_write_to_logfile) then

               call mpas_log_write('------------------------------------
               call mpas_log_write(' Carbon conservation check')
               call mpas_log_write(' ')
               call mpas_log_write(' Initial carbon              (kg) = 
               call mpas_log_write(' Final carbon                (kg) = 
               call mpas_log_write(' Carbon change               (kg) = 
               call mpas_log_write(' Carbon change flux      (kg/m2s) = 
               call mpas_log_write(' ')
               call mpas_log_write(' Ocean carbon flux       (kg/m2s) = 
               call mpas_log_write(' ')
               call mpas_log_write(' Individual ocean carbon fluxes     
               call mpas_log_write(' Ocean diatom flux       (kg/m2s) = 
               call mpas_log_write(' Ocean small algae flux  (kg/m2s) = 
               call mpas_log_write(' Ocean polysaccharid flux(kg/m2s) = 
               call mpas_log_write(' Ocean lipid flux        (kg/m2s) = 
               call mpas_log_write(' Ocean DIC flux          (kg/m2s) = 
               call mpas_log_write(' Ocean DON flux          (kg/m2s) = 
               call mpas_log_write(' Ocean humics flux       (kg/m2s) = 
               call mpas_log_write(' Sum of ocean fluxes     (kg/m2s) = 
               call mpas_log_write(' ')

               call mpas_log_write(' Total semilabile DOCflux(kg/m2s) = 
               call mpas_log_write(' Total inorganic C flux  (kg/m2s) = 
               call mpas_log_write(' Total organic C flux    (kg/m2s) = 
               call mpas_log_write(' ')
               call mpas_log_write(' Net carbon change           (kg) = 
               call mpas_log_write(' Net carbon flux         (kg/m2s) = 
               !call mpas_log_write(' ocean carbon flux - Sum (kg/m2s) =
               call mpas_log_write(' ')
               call mpas_log_write(' Absolute carbon error       (kg) = 
               call mpas_log_write(' Absolute carbon error/s (kg/m2s) = 
               call mpas_log_write(' Relative carbon error            = 

               call mpas_log_write(' ')
               call mpas_log_write(' Total run accumulated error ')
               call mpas_log_write(' Accum. absolute carbon error (kg)= 
               call mpas_log_write(' Accum. relative carbon error     = 
               write(valStr,fmt=' (es15.6)') relativeErrorBounds

               call mpas_log_write(' Accum. relative error bounds     = 
            endif
            if ((MAXVAL(abs(accumRelativeCarbonError(:))) > relativeErro
                (MAXVAL(abs(relativeCarbonError(:))) > relativeErrorStep
               if (config_AM_conservationCheck_carbon_failure_abort) the
                  call mpas_log_write('maximum accumulated relative $r c
                     realArgs=(/MAXVAL(abs(accumRelativeCarbonError(:)))
               else
                  call mpas_log_write('WARNING: accumulated relative car
               endif
            endif
         endif
      endif

    end subroutine carbon_conservation

!***********************************************************************
!
!  routine black_carbon_conservation
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Nicole Jeffery
!> \date    11 Mar 2024
!> \details
!>  This routine conducts all computations to verify black carbon conser
!
!-----------------------------------------------------------------------

   subroutine black_carbon_conservation(domain, err)

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           conservationCheckBlackCarbonAMPool, &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool

      real(kind=RKIND), dimension(:), pointer :: &
           initialBlackCarbon, &
           finalBlackCarbon, &
           blackCarbonChange, &
           blackCarbonChangeFlux, &
           netBlackCarbonFlux, &
           absoluteBlackCarbonError, &
           relativeBlackCarbonError, &
           iceAreaCell, &
           iceAreaCellInitial, &
           accumAbsoluteBlackCarbonError, &
           accumRelativeBlackCarbonError

      real(kind=RKIND), dimension(:), pointer :: &
           blackCarbonConsAtmBlackCarbonFlux, &
           blackCarbonConsOceanBlackCarbonFlux, &
           blackCarbonConsAtmBC1Flux, &
           blackCarbonConsAtmBC2Flux

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool, &
           biogeochemistryPool, &
           icestatePool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           totalAtmBlackCarbonFlux, &
           totalOceanBlackCarbonFlux, &
           oceanBlackCarbonFluxArea

      real(kind=RKIND), dimension(:,:), pointer :: &
           atmosBlackCarbonFlux

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND), pointer :: &
           dt, &
           earthArea

      logical, pointer :: &
           config_AM_conservationCheck_write_to_logfile

      real(kind=RKIND) :: &
           totalAtmBlackCarbonCell, &
           totalAtmBC1Cell, &
           totalAtmBC2Cell, &
           totalOceanBlackCarbonCell

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres, &
           nAccumulate

      type (MPAS_Time_Type) :: &
           currTime, &
           startTime

      integer :: &
           iCell, &
           iHemisphere, &
           iSumPrev, &
           ierr

      integer :: &
           nVars, &
           nZBGC, &
           nSums

      real(kind=RKIND) :: &
           fluxScale

      character(len=strKIND) :: &
           timeStr, &
           timeStrStart

      character(len=16) :: &
           valStr

      err = 0

      call MPAS_pool_get_config(domain % configs, "config_dt", dt)
      call MPAS_pool_get_config(domain % configs, "config_AM_conservatio
                                                   config_AM_conservatio

      !-------------------------------------------------------------
      ! Net carbon flux to ice
      !-------------------------------------------------------------

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      nVars = 4

      nSums = nHemispheres * nVars

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_dimension(blockPtr % dimensions, "nCellsSolv

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "icestate", ices
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe


         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(icestatePool, "iceAreaCellInitial", ic
         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(biogeochemistryPool, "totalAtmBlackCar
         call MPAS_pool_get_array(biogeochemistryPool, "totalOceanBlackC
         call MPAS_pool_get_array(biogeochemistryPool, "atmosBlackCarbon
         call MPAS_pool_get_array(biogeochemistryPool, "oceanBlackCarbon
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            ! compute total black carbon flux to ocean from individual f

            nZBGC = 1
            totalAtmBC1Cell = atmosBlackCarbonFlux(nZBGC,iCell) * areaCe
               iceAreaCellInitial(iCell)
            nZBGC = nZBGC+1
            totalAtmBC2Cell = atmosBlackCarbonFlux(nZBGC,iCell) * areaCe
               iceAreaCellInitial(iCell)
            totalOceanBlackCarbonCell = oceanBlackCarbonFluxArea(iCell) 
            totalAtmBlackCarbonCell = totalAtmBC1Cell + totalAtmBC2Cell

            do iHemisphere = 1, nHemispheres
               iSumPrev = (iHemisphere-1) * nVars
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  sumArray(iSumPrev+1) = sumArray(iSumPrev+1) + totalAtm
                  sumArray(iSumPrev+2) = sumArray(iSumPrev+2) + totalAtm
                  sumArray(iSumPrev+3) = sumArray(iSumPrev+3) + totalAtm
                  sumArray(iSumPrev+4) = sumArray(iSumPrev+4) + totalOce
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac

      do iHemisphere = 1, nHemispheres
         iSumPrev = (iHemisphere-1) * nVars
         blackCarbonConsAtmBlackCarbonFlux(iHemisphere) = blackCarbonCon
         blackCarbonConsAtmBC1Flux(iHemisphere) = blackCarbonConsAtmBC1F
         blackCarbonConsAtmBC2Flux(iHemisphere) = blackCarbonConsAtmBC2F
         blackCarbonConsOceanBlackCarbonFlux(iHemisphere) = blackCarbonC
      enddo ! iHemisphere

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Black carbon conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! convert fluxes to fluxes per m2 of whole earth and per second
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate"
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAreaAMPool, "earthAre
         fluxScale = 1.0_RKIND / (earthArea * real(nAccumulate))

         ! get initial black carbon content
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "i

         ! get final black carbon content
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "f
         call compute_total_black_carbon(domain, finalBlackCarbon)

         ! compute the black carbon content change
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "b
         blackCarbonChange(:) = finalBlackCarbon(:) - initialBlackCarbon
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "b
         blackCarbonChangeFlux(:) = blackCarbonChange(:) * (fluxScale / 

         ! calculate the final net black carbon flux to the ice
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "n
         netBlackCarbonFlux(:) = blackCarbonConsAtmBlackCarbonFlux(:) &
              - blackCarbonConsOceanBlackCarbonFlux(:)

         ! absolute error
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "a
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "a
         absoluteBlackCarbonError(:) = netBlackCarbonFlux(:) * dt - blac

         ! rescale fluxes
         blackCarbonConsOceanBlackCarbonFlux(:) = blackCarbonConsOceanBl
         blackCarbonConsAtmBlackCarbonFlux(:) = blackCarbonConsAtmBlackC
         blackCarbonConsAtmBC1Flux(:) = blackCarbonConsAtmBC1Flux(:) * f
         blackCarbonConsAtmBC2Flux(:) = blackCarbonConsAtmBC2Flux(:) * f
         netBlackCarbonFlux(:) = netBlackCarbonFlux(:) * fluxScale

         ! compute the final black carbon error
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "r
         call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "a
         do iHemisphere = 1, nHemispheres
            if (abs(finalBlackCarbon(iHemisphere)) > 0.0) then
               relativeBlackCarbonError(iHemisphere) = absoluteBlackCarb
            else
               relativeBlackCarbonError(iHemisphere) = 0.0_RKIND
            endif
         enddo ! iHemisphere

         startTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME
         currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr=i

         call MPAS_get_time(currTime, dateTimeString=timeStr, ierr=ierr)
         call MPAS_get_time(startTime, dateTimeString=timeStrStart, ierr

         if (trim(timeStr) /= trim(timeStrStart)) then
            accumRelativeBlackCarbonError(:) = accumRelativeBlackCarbonE
            accumAbsoluteBlackCarbonError(:) = accumAbsoluteBlackCarbonE
            !-----------------------------------------------------------
            ! Output to log file
            !-----------------------------------------------------------

            if (config_AM_conservationCheck_write_to_logfile) then

               call mpas_log_write('------------------------------------
               call mpas_log_write(' Black carbon conservation check')
               call mpas_log_write(' ')
               call mpas_log_write(' Initial black carbon         (kg) =
               call mpas_log_write(' Final black carbon           (kg) =
               call mpas_log_write(' Black carbon change          (kg) =
               call mpas_log_write(' Black carbon change flux (kg/m2s) =
               call mpas_log_write(' ')
               call mpas_log_write(' Ocean black carbon flux  (kg/m2s) =
               call mpas_log_write(' Atmos black carbon flux  (kg/m2s) =
               call mpas_log_write(' Net black carbon flux    (kg/m2s) =
               call mpas_log_write(' ')
               call mpas_log_write(' Individual atmosphere black carbon 
               call mpas_log_write(' Atmos BC1 flux           (kg/m2s) =
               call mpas_log_write(' Atmos BC2 flux           (kg/m2s) =
               call mpas_log_write(' ')

               call mpas_log_write(' Net black carbon change      (kg) =
               call mpas_log_write(' Net black carbon flux    (kg/m2s) =
               call mpas_log_write(' ')
               call mpas_log_write(' Absolute black carbon error  (kg) =
               call mpas_log_write(' Absolute BC error/s   (kg/m2s)    =
               call mpas_log_write(' Relative black carbon error       =

               call mpas_log_write(' ')
               call mpas_log_write(' Total run accumulated error ')
               call mpas_log_write(' Accum. abs black carbon error(kg) =
               call mpas_log_write(' Accum. rel black carbon error     =
            endif
         endif
      endif

    end subroutine black_carbon_conservation

!***********************************************************************
!
!  routine compute_total_energy
!
!> \brief   Compute total energy of sea-ice system
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  Calculate the total energy of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_energy(&
         domain, &
         totalEnergy, &
         totalEnergyOcean)

      use seaice_constants, only: &
           seaiceDensitySeaWater, &
           seaiceSeaWaterSpecificHeat

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), dimension(:), intent(out) :: &
           totalEnergy, &
           totalEnergyOcean

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersPool, &
           oceanCouplingPool, &
           conservationCheckAMPool

      integer, pointer :: &
           nCellsSolve, &
           nCategories, &
           nIceLayers, &
           nSnowLayers, &
           nHemispheres

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           seaSurfaceTemperature, &
           oceanMixedLayerDepth

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceEnthalpy, &
           snowEnthalpy, &
           iceVolumeCategory, &
           snowVolumeCategory

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      real(kind=RKIND) :: &
           nIceLayersInverse, &
           nSnowLayersInverse

      logical, pointer :: &
           config_AM_conservationCheck_include_ocean

      integer :: &
           iCell, &
           iCategory, &
           iIceLayer, &
           iSnowLayer, &
           iHemisphere

      real(kind=RKIND) :: &
           energyCell, &
           energyCellOcean

      real(kind=RKIND), dimension(:), allocatable :: &
           energy, &
           energyOcean

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      allocate(energy(nHemispheres))
      energy(:) = 0.0_RKIND
      allocate(energyOcean(nHemispheres))
      energyOcean(:) = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_config(blockPtr % configs, "config_AM_conser

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers", trace
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_coupling"
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCellsSolv
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCategorie
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nIceLayers
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nSnowLayer

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersPool, "iceEnthalpy", iceEnthalp
         call MPAS_pool_get_array(tracersPool, "snowEnthalpy", snowEntha
         call MPAS_pool_get_array(tracersPool, "iceVolumeCategory", iceV
         call MPAS_pool_get_array(tracersPool, "snowVolumeCategory", sno
         call MPAS_pool_get_array(oceanCouplingPool, "seaSurfaceTemperat
         call MPAS_pool_get_array(oceanCouplingPool, "oceanMixedLayerDep
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         nIceLayersInverse  = 1.0_RKIND / real(nIceLayers,RKIND)
         nSnowLayersInverse = 1.0_RKIND / real(nSnowLayers,RKIND)

         do iCell = 1, nCellsSolve

            energyCell = 0.0;

            do iCategory = 1, nCategories

               do iIceLayer = 1, nIceLayers

                  energyCell = energyCell + &
                       iceEnthalpy(iIceLayer,iCategory,iCell) * &
                       iceVolumeCategory(1,iCategory,iCell) * &
                       nIceLayersInverse * &
                       areaCell(iCell)

               enddo ! iIceLayer

               do iSnowLayer = 1, nSnowLayers

                  energyCell = energyCell + &
                       snowEnthalpy(iSnowLayer,iCategory,iCell) * &
                       snowVolumeCategory(1,iCategory,iCell) * &
                       nSnowLayersInverse * &
                       areaCell(iCell)

               enddo ! iIceLayer

            enddo ! iCategory

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  energy(iHemisphere) = energy(iHemisphere) + energyCell
               endif
            enddo ! iHemisphere

         enddo ! iCell

         ! include mass content of slab ocean
         if (config_AM_conservationCheck_include_ocean) then

            do iCell = 1, nCellsSolve

               energyCellOcean = &
                    oceanMixedLayerDepth(iCell) * areaCell(iCell) * &
                    seaiceDensitySeaWater * seaiceSeaWaterSpecificHeat *
                    seaSurfaceTemperature(iCell)

               do iHemisphere = 1, nHemispheres
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     energyOcean(iHemisphere) = energyOcean(iHemisphere)
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, ener
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, ener

      ! clean up
      deallocate(energy)
      deallocate(energyOcean)

    end subroutine compute_total_energy

!***********************************************************************
!
!  routine compute_total_mass
!
!> \brief   Compute total mass of sea-ice system
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  Calculate the total mass of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_mass(&
         domain, &
         totalMass, &
         totalMassOcean)

      use seaice_constants, only: &
           seaiceDensityIce, &
           seaiceDensitySnow, &
           seaiceDensitySeaWater

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), dimension(:), intent(out) :: &
           totalMass, &
           totalMassOcean

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersPool, &
           tracersAggregatePool, &
           oceanCouplingPool, &
           conservationCheckAMPool

      integer, pointer :: &
           nCellsSolve, &
           nCategories, &
           nHemispheres

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceVolumeCell, &
           snowVolumeCell, &
           oceanMixedLayerDepth

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceAreaCategory, &
           iceVolumeCategory, &
           snowVolumeCategory, &
           levelIceArea, &
           levelIceVolume

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      logical, pointer :: &
           config_use_topo_meltponds

      logical, pointer :: &
           config_AM_conservationCheck_include_ocean

      integer :: &
           iCell, &
           iCategory, &
           iHemisphere

      real(kind=RKIND) :: &
           massCell, &
           massCellOcean

      real(kind=RKIND), dimension(:), allocatable :: &
           mass, &
           massOcean

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      allocate(mass(nHemispheres))
      mass(:) = 0.0_RKIND
      allocate(massOcean(nHemispheres))
      massOcean(:) = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_config(blockPtr % configs, "config_use_topo_
         call MPAS_pool_get_config(blockPtr % configs, "config_AM_conser

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers", trace
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_coupling"
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCellsSolv
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCategorie

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell",
         call MPAS_pool_get_array(tracersAggregatePool, "snowVolumeCell"
         call MPAS_pool_get_array(tracersPool, "iceAreaCategory", iceAre
         call MPAS_pool_get_array(tracersPool, "levelIceArea", levelIceA
         call MPAS_pool_get_array(tracersPool, "levelIceVolume", levelIc
         call MPAS_pool_get_array(oceanCouplingPool, "oceanMixedLayerDep
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            ! ice and snow mass
            massCell = &
                 (iceVolumeCell(iCell)  * seaiceDensityIce + &
                  snowVolumeCell(iCell) * seaiceDensitySnow) * areaCell(

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  mass(iHemisphere) = mass(iHemisphere) + massCell
               endif
            enddo ! iHemisphere

         enddo ! iCell

         if (config_use_topo_meltponds) then

            do iCell = 1, nCellsSolve

               massCell = 0.0;

               do iCategory = 1, nCategories

                  ! pond mass
                  massCell = massCell + &
                       iceAreaCategory(1,icategory,iCell) * levelIceArea
                       levelIceVolume(1,icategory,iCell)  * areaCell(iCe

               enddo ! iCategory

               do iHemisphere = 1, nHemispheres
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     mass(iHemisphere) = mass(iHemisphere) + massCell
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         ! include mass content of slab ocean
         if (config_AM_conservationCheck_include_ocean) then

            do iCell = 1, nCellsSolve

               massCellOcean = oceanMixedLayerDepth(iCell) * seaiceDensi

               do iHemisphere = 1, nHemispheres
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     massOcean(iHemisphere) = massOcean(iHemisphere) + m
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, mass
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, mass

      ! clean up
      deallocate(mass)
      deallocate(massOcean)

    end subroutine compute_total_mass

!***********************************************************************
!
!  routine compute_total_salt
!
!> \brief   Compute total salt of sea-ice system
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  Calculate the total salt of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_salt(&
         domain, &
         totalSalt, &
         totalSaltOcean)

      use seaice_constants, only: &
           seaiceDensityIce, &
           seaiceDensitySeaWater, &
           seaiceReferenceSalinity

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), dimension(:), intent(out) :: &
           totalSalt, &
           totalSaltOcean

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool, &
           oceanCouplingPool, &
           conservationCheckAMPool

      logical, pointer :: &
           config_AM_conservationCheck_include_ocean

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceVolumeCell, &
           oceanMixedLayerDepth, &
           seaSurfaceSalinity

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceVolumeCategory

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      integer :: &
           iCell, &
           iCategory, &
           iHemisphere

      real(kind=RKIND) :: &
           saltCell, &
           saltCellOcean

      real(kind=RKIND), dimension(:), allocatable :: &
           salt, &
           saltOcean

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      allocate(salt(nHemispheres))
      salt(:) = 0.0_RKIND
      allocate(saltOcean(nHemispheres))
      saltOcean(:) = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_config(blockPtr % configs, "config_AM_conser

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggrega
         call MPAS_pool_get_subpool(blockPtr % structs, "ocean_coupling"
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCellsSolv

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell",
         call MPAS_pool_get_array(oceanCouplingPool, "seaSurfaceSalinity
         call MPAS_pool_get_array(oceanCouplingPool, "oceanMixedLayerDep
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         do iCell = 1, nCellsSolve

            ! ice and snow mass
            saltCell = &
                 iceVolumeCell(iCell) * areaCell(iCell) * seaiceDensityI

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  salt(iHemisphere) = salt(iHemisphere) + saltCell
               endif
            enddo ! iHemisphere

         enddo ! iCell

         ! include salt content of slab ocean
         if (config_AM_conservationCheck_include_ocean) then

            do iCell = 1, nCellsSolve

               saltCellOcean = &
                    oceanMixedLayerDepth(iCell) * areaCell(iCell) * seai

               do iHemisphere = 1, nHemispheres
                  if (cellInHemisphere(iHemisphere,iCell) == 1) then
                     saltOcean(iHemisphere) = saltOcean(iHemisphere) + s
                  endif
               enddo ! iHemisphere

            enddo ! iCell

         endif

         blockPtr => blockPtr % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, salt
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, salt

      ! clean up
      deallocate(salt)
      deallocate(saltOcean)

    end subroutine compute_total_salt

!***********************************************************************
!
!  routine compute_total_carbon
!
!> \brief   Compute total carbon of sea ice system
!> \author  Nicole Jeffery
!> \date    27 May 2020
!> \details
!>  Calculate the total carbon of the sea ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_carbon(domain, totalCarbon)

      use seaice_constants, only: &
           gramsCarbonPerMolCarbon

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), dimension(:), intent(out) :: &
           totalCarbon

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           biogeochemistryPool, &
           conservationCheckAMPool

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres

      real(kind=RKIND), dimension(:), pointer :: &
           totalCarbonContentCell, &
           areaCell

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      integer :: &
           iCell, &
           iHemisphere

      real(kind=RKIND) :: &
           carbonCell

      real(kind=RKIND), dimension(:), allocatable :: &
           carbon

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      allocate(carbon(nHemispheres))
      carbon(:) = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCellsSolv
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nHemispher

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(biogeochemistryPool, "totalCarbonConte
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         call compute_carbon_cell(blockPtr,totalCarbonContentCell)

         do iCell = 1, nCellsSolve

            ! ice carbon mass (mmols)
            carbonCell = totalCarbonContentCell(iCell) * areaCell(iCell)
                         gramsCarbonPerMolCarbon * 1.0e-6_RKIND

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  carbon(iHemisphere) = carbon(iHemisphere) + carbonCell
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, carb

      ! clean up
      deallocate(carbon)

    end subroutine compute_total_carbon

!***********************************************************************
!
!  routine compute_total_black_carbon
!
!> \brief   Compute total black carbon
!> \author  Nicole Jeffery
!> \date    11 Mar 2024
!> \details
!>  Calculate the total black carbon
!
!-----------------------------------------------------------------------

    subroutine compute_total_black_carbon(domain, totalBlackCarbon)

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), dimension(:), intent(out) :: &
           totalBlackCarbon

      type(block_type), pointer :: &
           blockPtr

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           biogeochemistryPool, &
           conservationCheckAMPool

      integer, pointer :: &
           nCellsSolve, &
           nHemispheres

      real(kind=RKIND), dimension(:), pointer :: &
           totalBlackCarbonContentCell, &
           areaCell

      integer, dimension(:,:), pointer :: &
           cellInHemisphere

      integer :: &
           iCell, &
           iHemisphere

      real(kind=RKIND) :: &
           blackCarbonCell

      real(kind=RKIND), dimension(:), allocatable :: &
           blackCarbon

      call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nHe

      allocate(blackCarbon(nHemispheres))
      blackCarbon(:) = 0.0_RKIND

      blockPtr => domain % blocklist
      do while (associated(blockPtr))

         call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool
         call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry
         call MPAS_pool_get_subpool(blockPtr % structs, "conservationChe

         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nCellsSolv
         call MPAS_pool_get_dimension(blockPtr % dimensions, 'nHemispher

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(biogeochemistryPool, "totalBlackCarbon
         call MPAS_pool_get_array(conservationCheckAMPool, "cellInHemisp

         call compute_black_carbon_cell(blockPtr,totalBlackCarbonContent

         do iCell = 1, nCellsSolve

            ! black carbon mass (kg)
            blackCarbonCell = totalBlackCarbonContentCell(iCell) * areaC

            do iHemisphere = 1, nHemispheres
               if (cellInHemisphere(iHemisphere,iCell) == 1) then
                  blackCarbon(iHemisphere) = blackCarbon(iHemisphere) + 
               endif
            enddo ! iHemisphere

         enddo ! iCell

         blockPtr => blockPtr % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nHemispheres, blac

      ! clean up
      deallocate(blackCarbon)

    end subroutine compute_total_black_carbon

!***********************************************************************
!
!  compute_carbon_cell
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 26 May 2020
!> \details Calculate the total carbon concentration in the sea ice cell
!> by summing the appropriate biogeochemical tracers in units of mmol C
!>
!>      Total carbon = algal nitrogen groups * (C to N ratios) + dissolv
!>                   + dissolved inorganic carbon + dissolved organic ni
!>                   + humic material
!
!-----------------------------------------------------------------------

  subroutine compute_carbon_cell(blockPtr,totalCarbonContentCell)

    use seaice_constants, only: &
         skeletalLayerThickness

    real(kind=RKIND), dimension(:), intent(out) :: &
         totalCarbonContentCell

    type(block_type), intent(in) :: &
         blockPtr

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_tracers, &
         config_use_carbon, &
         config_use_DON, &
         config_use_humics

    integer, pointer :: &
         nBioLayersP1, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry, &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         brineFractionCell, &
         iceVolumeCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         skeletalAlgaeConcCell, &
         skeletalDOCConcCell, &
         skeletalDICConcCell, &
         skeletalDONConcCell, &
         skeletalHumicsConcCell, &
         verticalAlgaeConcCell, &
         verticalDOCConcCell, &
         verticalDICConcCell, &
         verticalDONConcCell, &
         verticalHumicsConcCell

    real(kind=RKIND), pointer :: &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_C_to_N_proteins

    integer, pointer :: &
         nCellsSolve, &
         nCategories

    real(kind=RKIND), dimension(:), allocatable :: &
         ratio_C_to_N, &
         verticalGridSpace

    real(kind=RKIND) :: &
         totalOceanCarbonCell

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers, &
         iCell

    call MPAS_pool_get_config(blockPtr % configs, "config_use_skeletal_b
    call MPAS_pool_get_config(blockPtr % configs, "config_use_vertical_b
    call MPAS_pool_get_config(blockPtr % configs, "config_use_vertical_t
    call MPAS_pool_get_config(blockPtr % configs, "config_use_carbon", c
    call MPAS_pool_get_config(blockPtr % configs, "config_use_DON", conf
    call MPAS_pool_get_config(blockPtr % configs, "config_use_humics",co
    call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_to_N_d
    call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_to_N_s
    call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_to_N_p
    call MPAS_pool_get_config(blockPtr % configs, "config_ratio_C_to_N_p

    call MPAS_pool_get_dimension(blockPtr % dimensions, "nBioLayers", nB
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nBioLayersP1", 
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nAlgae", nAlgae
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nDON", nDON)

    call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggregate", 
    call MPAS_pool_get_subpool(blockPtr % structs, "mesh", mesh)
    call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry", bi

    call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)

    call MPAS_pool_get_array(tracers_aggregate, "skeletalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDOCConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDICConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDONConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDICConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDONConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri
    call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceVolu

    allocate(ratio_C_to_N(3))
    allocate(verticalGridSpace(nBioLayersP1))

    ratio_C_to_N(1) = config_ratio_C_to_N_diatoms
    ratio_C_to_N(2) = config_ratio_C_to_N_small_plankton
    ratio_C_to_N(3) = config_ratio_C_to_N_phaeocystis

    verticalGridSpace(:) = 1.0_RKIND/real(nBioLayers,kind=RKIND)
    verticalGridSpace(1) = verticalGridSpace(1)/2.0_RKIND
    verticalGridSpace(nBioLayersP1) = verticalGridSpace(1)

    totalCarbonContentCell(:) = 0.0_RKIND

    if (config_use_skeletal_biochemistry) then
       do iCell = 1, nCellsSolve

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             totalCarbonContentCell(iCell) = totalCarbonContentCell(iCel
                   skeletalLayerThickness * ratio_C_to_N(iBioTracers)
          enddo

          if (config_use_carbon) then

             ! DOC
             do iBioTracers = 1, nDOC
                totalCarbonContentCell(iCell) = totalCarbonContentCell(i
                   skeletalLayerThickness
             enddo

             ! DIC
             do iBioTracers = 1, nDIC
                totalCarbonContentCell(iCell) = totalCarbonContentCell(i
                   skeletalLayerThickness
             enddo
          endif

          ! DON
          if (config_use_DON) then
             do iBioTracers = 1, nDON
                totalCarbonContentCell(iCell) = totalCarbonContentCell(i
                   config_ratio_C_to_N_proteins * skeletalLayerThickness
             enddo
          endif

          ! humic material
          if (config_use_humics) &
             totalCarbonContentCell(iCell) = totalCarbonContentCell(iCel
                skeletalLayerThickness

       enddo ! iCell

    elseif (config_use_vertical_tracers) then

       do iCell = 1, nCellsSolve

          if (config_use_vertical_biochemistry) then
             iBioCount = 0

             ! algal nitrogen
             do iBioTracers = 1, nAlgae

                do iLayers = 1,nBioLayersP1
                   iBiocount = iBiocount + 1
                   totalCarbonContentCell(iCell) = totalCarbonContentCel
                      verticalAlgaeConcCell(iBioCount,iCell) * ratio_C_t
                      verticalGridSpace(iLayers) * iceVolumeCell(iCell) 
                enddo
                iBiocount = iBioCount + 2
             enddo
          endif

          if (config_use_carbon) then
             iBioCount = 0

             ! DOC
             do iBioTracers = 1, nDOC

                do iLayers = 1,nBioLayersP1
                   iBioCount = iBioCount + 1
                   totalCarbonContentCell(iCell) = totalCarbonContentCel
                      verticalDOCConcCell(iBioCount,iCell) * verticalGri
                      iceVolumeCell(iCell) * brineFractionCell(iCell)
                enddo
                iBiocount = iBioCount + 2
             enddo
             iBioCount = 0

             ! DIC
             do iBioTracers = 1, nDIC

                do iLayers = 1,nBioLayersP1
                   iBioCount = iBioCount + 1
                   totalCarbonContentCell(iCell) = totalCarbonContentCel
                      verticalDICConcCell(iBioCount,iCell) * verticalGri
                      iceVolumeCell(iCell) * brineFractionCell(iCell)
                enddo
                iBiocount = iBioCount + 2
             enddo
          endif

          if (config_use_DON) then
             iBioCount = 0

             ! dissolve organic nitrogen
             do iBioTracers = 1, nDON

                do iLayers = 1,nBioLayersP1
                   iBiocount = iBiocount + 1
                   totalCarbonContentCell(iCell) = totalCarbonContentCel
                      verticalDONConcCell(iBioCount,iCell) * config_rati
                      verticalGridSpace(iLayers) * iceVolumeCell(iCell) 
                enddo
                iBiocount = iBioCount + 2
             enddo
          endif

          ! humic material
          if (config_use_humics) then
             do iLayers = 1, nBioLayersP1
                totalCarbonContentCell(iCell) = totalCarbonContentCell(i
                   verticalHumicsConcCell(iLayers,iCell) * verticalGridS
                   iceVolumeCell(iCell) * brineFractionCell(iCell)
             enddo
           endif


        enddo ! iCell
     endif

     deallocate(ratio_C_to_N)
     deallocate(verticalGridSpace)

  end subroutine compute_carbon_cell

!***********************************************************************
!
!  compute_black_carbon_cell
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 11 Mar 2024
!> \details Calculate the total carbon concentration in the sea ice cell
!> by summing the appropriate biogeochemical tracers in units of kg C
!>
!>      Total black carbon = black carbon 1 + black carbon 2
!
!-----------------------------------------------------------------------

  subroutine compute_black_carbon_cell(blockPtr,totalBlackCarbonContentC

    real(kind=RKIND), dimension(:), intent(out) :: &
         totalBlackCarbonContentCell

    type(block_type), intent(in) :: &
         blockPtr

    logical, pointer :: &
         config_use_zaerosols

    integer, pointer :: &
         nBioLayersP1, &
         nBioLayersP3, &
         nBioLayers, &
         nzAerosols, &
         maxBCType, &
         TWO

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry, &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         brineFractionCell, &
         iceVolumeCell, &
         snowVolumeCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         verticalAerosolsConcCell

    integer, pointer :: &
         nCellsSolve, &
         nSnowLayers

    real(kind=RKIND), dimension(:), allocatable :: &
         verticalGridSpace

    real(kind=RKIND) :: &
         snowleveltop, &
         snowlevelint

    integer :: &
         iBioTracers, &
         iBioCount, &
         iBioData, &
         iCell, &
         nBC

    call MPAS_pool_get_config(blockPtr % configs, "config_use_zaerosols"

    call MPAS_pool_get_dimension(blockPtr % dimensions, "nBioLayers", nB
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nBioLayersP1", 
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nBioLayersP3", 
    call MPAS_pool_get_dimension(blockPtr % dimensions, "nzAerosols", nz
    call MPAS_pool_get_dimension(blockPtr % dimensions, "maxBCType", max
    call MPAS_pool_get_dimension(blockPtr % dimensions, "TWO", TWO)

    call MPAS_pool_get_subpool(blockPtr % structs, "tracers_aggregate", 
    call MPAS_pool_get_subpool(blockPtr % structs, "mesh", mesh)
    call MPAS_pool_get_subpool(blockPtr % structs, "biogeochemistry", bi

    call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
    call MPAS_pool_get_dimension(mesh, 'nSnowLayers', nSnowLayers)

    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsConcCel
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri
    call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceVolu
    call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", snowVo

    allocate(verticalGridSpace(nBioLayersP1))

    verticalGridSpace(:) = 1.0_RKIND/real(nBioLayers,kind=RKIND)
    verticalGridSpace(1) = verticalGridSpace(1)/2.0_RKIND
    verticalGridSpace(nBioLayersP1) = verticalGridSpace(1)

    totalBlackCarbonContentCell(:) = 0.0_RKIND

    if (config_use_zaerosols) then
         nBC = min(nzAerosols,maxBCType)
         do iCell = 1, nCellsSolve
            iBioCount = 0

            ! BC
            snowleveltop = snowVolumeCell(iCell)/real(nSnowLayers,kind=R
            snowlevelint = snowVolumeCell(iCell) - snowleveltop
            do iBioTracers = 1, nBC
               iBioData   = (iBioTracers-1)*nBioLayersP3
               ! ice BC
               do iBioCount = 1, nBioLayersP1
                  totalBlackCarbonContentCell(iCell) = totalBlackCarbonC
                     verticalAerosolsConcCell(iBioData + iBioCount,iCell
                     iceVolumeCell(iCell) * brineFractionCell(iCell)
               end do
               ! snow BC
               totalBlackCarbonContentCell(iCell) = totalBlackCarbonCont
                  verticalAerosolsConcCell(iBioData+nBioLayersP1+1,iCell
                  verticalAerosolsConcCell(iBioData+nBioLayersP1+2,iCell
            enddo
         enddo
       endif

     deallocate(verticalGridSpace)

  end subroutine compute_black_carbon_cell

!***********************************************************************
!
!  routine reset_accumulated_variables
!
!> \brief   Reset the accumulated fluxes
!> \author  Adrian K. Turner
!> \date    7th September 2015
!> \details This routine resets accumulated fluxes after the
!> conservation calculation has been performed
!
!-----------------------------------------------------------------------

    subroutine reset_accumulated_variables(domain)

      type(domain_type), intent(inout) :: &
           domain

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool, &
           conservationCheckAreaAMPool, &
           conservationCheckEnergyAMPool, &
           conservationCheckMassAMPool, &
           conservationCheckSaltAMPool, &
           conservationCheckCarbonAMPool, &
           conservationCheckBlackCarbonAMPool

      integer, pointer :: &
           nAccumulate

      real(kind=RKIND), dimension(:), pointer :: &
           accumulatedSeaIceArea

      real(kind=RKIND), dimension(:), pointer :: &
           energyConsSurfaceHeatFlux, &
           energyConsAbsorbedShortwaveFlux, &
           energyConsOceanShortwaveFlux, &
           energyConsSensibleHeatFlux, &
           energyConsLongwaveUp, &
           energyConsLongwaveDown, &
           energyConsOceanHeatFlux, &
           energyConsFreezingPotential, &
           energyConsSnowfallHeat, &
           energyConsLatentHeat

      real(kind=RKIND), dimension(:), pointer :: &
           massConsRainfallRate, &
           massConsSnowfallRate, &
           massConsEvaporation, &
           massConsFreshWater, &
           massConsFrazilWater

      real(kind=RKIND), dimension(:), pointer :: &
           saltConsOceanSaltFlux, &
           saltConsFrazilSaltFlux

      real(kind=RKIND), dimension(:), pointer :: &
           carbonConsOceanCarbonFlux, &
           carbonConsOceanCarbonFluxCheck, &
           carbonConsDiatomFlux, &
           carbonConsSmallAlgaeFlux, &
           carbonConsDOC1Flux, &
           carbonConsDOC2Flux, &
           carbonConsDICFlux, &
           carbonConsDONCarbonFlux, &
           carbonConsHumicsFlux, &
           carbonConsSemiLabileDOCFlux

      real(kind=RKIND), dimension(:), pointer :: &
           blackCarbonConsOceanBlackCarbonFlux, &
           blackCarbonConsAtmBlackCarbonFlux, &
           blackCarbonConsAtmBC1Flux, &
           blackCarbonConsAtmBC2Flux

      ! number of accumulations
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckAMPool, "nAccumulate", n
      nAccumulate = 0

      ! area
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckAreaAMPool, "accumulated
      accumulatedSeaIceArea(:) = 0.0_RKIND

      ! heat
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energyCon

      energyConsSurfaceHeatFlux(:)       = 0.0_RKIND
      energyConsAbsorbedShortwaveFlux(:) = 0.0_RKIND
      energyConsOceanShortwaveFlux(:)    = 0.0_RKIND
      energyConsSensibleHeatFlux(:)      = 0.0_RKIND
      energyConsLongwaveUp(:)            = 0.0_RKIND
      energyConsLongwaveDown(:)          = 0.0_RKIND
      energyConsOceanHeatFlux(:)         = 0.0_RKIND
      energyConsFreezingPotential(:)     = 0.0_RKIND
      energyConsSnowfallHeat(:)          = 0.0_RKIND
      energyConsLatentHeat(:)            = 0.0_RKIND

      ! mass
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsRai
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsSno
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsEva
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsFre
      call MPAS_pool_get_array(conservationCheckMassAMPool, "massConsFra

      massConsRainfallRate(:) = 0.0_RKIND
      massConsSnowfallRate(:) = 0.0_RKIND
      massConsEvaporation(:)  = 0.0_RKIND
      massConsFreshWater(:)   = 0.0_RKIND
      massConsFrazilWater(:)  = 0.0_RKIND

      ! salt
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltConsOce
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltConsFra

      saltConsOceanSaltFlux(:)  = 0.0_RKIND
      saltConsFrazilSaltFlux(:) = 0.0_RKIND

      ! carbon
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbonCon

      carbonConsOceanCarbonFlux(:)  = 0.0_RKIND
      carbonConsOceanCarbonFluxCheck(:)  = 0.0_RKIND
      carbonConsDiatomFlux(:)  = 0.0_RKIND
      carbonConsSmallAlgaeFlux(:)  = 0.0_RKIND
      carbonConsDOC1Flux(:)  = 0.0_RKIND
      carbonConsDOC2Flux(:)  = 0.0_RKIND
      carbonConsDICFlux(:)  = 0.0_RKIND
      carbonConsDONCarbonFlux(:)  = 0.0_RKIND
      carbonConsHumicsFlux(:)  = 0.0_RKIND
      carbonConsSemiLabileDOCFlux(:)  = 0.0_RKIND

      ! black carbon

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac
      call MPAS_pool_get_array(conservationCheckBlackCarbonAMPool, "blac

      blackCarbonConsOceanBlackCarbonFlux(:) = 0.0_RKIND
      blackCarbonConsAtmBlackCarbonFlux(:)   = 0.0_RKIND
      blackCarbonConsAtmBC1Flux(:)           = 0.0_RKIND
      blackCarbonConsAtmBC2Flux(:)           = 0.0_RKIND

    end subroutine reset_accumulated_variables

!***********************************************************************
!
!  routine seaice_restart_conservation_check
!
!> \brief   Save restart for MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_restart_conservation_check(domain, instance, err)!{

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

   end subroutine seaice_restart_conservation_check!}}}

!***********************************************************************
!
!  routine seaice_finalize_conservation_check
!
!> \brief   Finalize MPAS-Seaice analysis member
!> \author  Adrian K. Turner
!> \date    9th September 2015
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_finalize_conservation_check(domain, instance, err)!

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

   end subroutine seaice_finalize_conservation_check!}}}

!***********************************************************************
!
!  routine hemisphere_format
!
!> \brief   Format output string
!> \author  Adrian K. Turner
!> \date    13th April 2021
!> \details
!>  Formats output string for hemispheric values
!
!-----------------------------------------------------------------------

   function hemisphere_format(arrayIn) result(outStr)

     real(kind=RKIND), dimension(:), intent(in) :: &
          arrayIn

     character(len=strKIND) :: &
          outStr

     character(len=16) :: &
     !character(len=21) :: &
          valStr

     integer :: &
          i

     outStr = ""

     do i = 1, size(arrayIn)

        write(valStr,fmt=' (es15.6)') arrayIn(i)
        !write(valStr,fmt=' (es20.11)') arrayIn(i)
        outStr = trim(outStr)//valStr

     enddo ! i

   end function hemisphere_format

!-----------------------------------------------------------------------

end module seaice_conservation_check

! vim: foldmethod=marker
