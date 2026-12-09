! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_conservation_check
!
!> \brief MPAS sea ice analysis mode member: conservation_check
!> \author Mark Petersen, Adrian K. Turner
!> \date   August 2021
!> \details
!>  MPAS sea ice analysis mode member: conservation_check
!>
!-----------------------------------------------------------------------

module ocn_conservation_check

   use shr_kind_mod, only: SHR_KIND_R8
   use shr_const_mod

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager
   use mpas_log, only: mpas_log_write

   use ocn_constants
   use ocn_config
   use ocn_mesh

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

   public :: ocn_bootstrap_conservation_check, &
             ocn_init_conservation_check, &
             ocn_precompute_conservation_check, &
             ocn_compute_conservation_check, &
             ocn_restart_conservation_check, &
             ocn_finalize_conservation_check

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: landIceFreshwaterFluxesOn
   real (kind=RKIND) :: earthAreaE3SM ! surface area of earth in coupler
   integer :: accumulatedFluxCounter

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_bootstrap_conservation_check
!
!> \brief   Bootstrap MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all bootstraps required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_bootstrap_conservation_check(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

   end subroutine ocn_bootstrap_conservation_check!}}}

!***********************************************************************
!
!  routine ocn_init_conservation_check
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_conservation_check(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

      ! taking PI from SHR_CONST_PI in share/util/shr_const_mod.F90 to m
      real (kind=RKIND), parameter :: piE3SM = SHR_CONST_PI
      ! taking earth radius from SHR_CONST_REARTH in share/util/shr_cons
      real (kind=RKIND), parameter :: earthRadiusE3SM = SHR_CONST_REARTH

      err = 0

      earthAreaE3SM = 4.0_RKIND * piE3SM * earthRadiusE3SM*earthRadiusE3

   end subroutine ocn_init_conservation_check!}}}

!***********************************************************************
!
!  routine ocn_precompute_conservation_check
!
!> \brief   Precompute MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all pre-computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_precompute_conservation_check(domain, timeLevel, err)!

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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
           conservationCheckCarbonAMPool

      integer, pointer :: &
           performConservationPrecompute

      real(kind=RKIND), pointer :: &
           initialEnergy, &
           initialMass, &
           initialSalt, &
           initialCarbon

      err = 0

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva
      call MPAS_pool_get_array(conservationCheckAMPool, "performConserva

      if (performConservationPrecompute == 1) then

         ! zero the accumulated fluxes
         call reset_accumulated_variables(domain)

         ! initial total energy
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia

         call compute_total_energy(domain, initialEnergy)

         ! initial total mass
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM

         call compute_total_mass(domain, initialMass)

         ! initial total salt
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS

         call compute_total_salt(domain, initialSalt)

         if (config_use_ecosystracers) then
         ! initial total carbon
           call MPAS_pool_get_subpool(domain % blocklist % structs, &
             "conservationCheckCarbonAM", conservationCheckCarbonAMPool)
           call MPAS_pool_get_array(conservationCheckCarbonAMPool, &
             "initialCarbon", initialCarbon)

           call compute_total_carbon(domain, initialCarbon)
         endif

         performConservationPrecompute = 0

      endif

   end subroutine ocn_precompute_conservation_check!}}}

!***********************************************************************
!
!  routine ocn_compute_conservation_check
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_conservation_check(domain, timeLevel, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

      integer :: &
           ierr

      type(MPAS_pool_type), pointer :: &
           conservationCheckAMPool

      integer, pointer :: &
           performConservationPrecompute

      type(MPAS_Time_type) :: &
           currentTime

      character(len=strKIND) :: &
           timeStr

      err = 0

      if (config_AM_conservationCheck_write_to_logfile .and. &
          MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser
         call mpas_log_write('==========================================
         currentTime = MPAS_get_clock_time(domain % clock, MPAS_NOW, ier
         call MPAS_get_time(currentTime, dateTimeString=timeStr, ierr=ie
         call mpas_log_write('CONSERVATION CHECKS')
         call mpas_log_write('date: '//trim(timeStr))
      endif

      accumulatedFluxCounter = accumulatedFluxCounter + 1

      ! energy conservation check
      call energy_conservation(domain, err)

      ! mass conservation check
      call mass_conservation(domain, err)

      ! salt conservation check
      call salt_conservation(domain, err)

      ! carbon conservation check
      if (config_use_ecosystracers) call carbon_conservation(domain, err

      if (config_AM_conservationCheck_write_to_logfile .and. &
         MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conserv
         call mpas_log_write('==========================================

         ! set precompute to happen next timestep
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "performConse
         performConservationPrecompute = 1

      endif

   end subroutine ocn_compute_conservation_check!}}}

!***********************************************************************
!
!  routine energy_conservation
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine energy_conservation(domain, err)

     use ocn_constants, only: &
          latent_heat_fusion_mks

      type(domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           conservationCheckEnergyAMPool

      real(kind=RKIND), pointer :: &
           initialEnergy, &
           finalEnergy, &
           energyChange, &
           netEnergyFlux, &
           absoluteEnergyError, &
           relativeEnergyError

      real(kind=RKIND), pointer :: &
           accumulatedLatentHeatFlux, &
           accumulatedSensibleHeatFlux, &
           accumulatedLongWaveHeatFluxUp, &
           accumulatedLongWaveHeatFluxDown, &
           accumulatedShortWaveHeatFlux, &
           accumulatedSeaIceHeatFlux, &
           accumulatedMeltingSnowHeatFlux, &
           accumulatedMeltingIceRunoffHeatFlux, &
           accumulatedRemovedIceRunoffHeatFlux, &
           accumulatedIcebergHeatFlux, &
           accumulatedFrazilHeatFlux, &
           accumulatedLandIceHeatFlux, &
           accumulatedLandIceFrazilHeatFlux, &
           accumulatedRainTemperatureFlux, &
           accumulatedEvapTemperatureFlux, &
           accumulatedSeaIceTemperatureFlux, &
           accumulatedRiverRunoffTemperatureFlux, &
           accumulatedSubglacialRunoffTemperatureFlux, &
           accumulatedIcebergTemperatureFlux

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           forcingPool, &
           statePool, &
           tracersSurfaceFluxPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           latentHeatFlux, &
           sensibleHeatFlux, &
           longWaveHeatFluxUp, &
           longWaveHeatFluxDown, &
           seaIceHeatFlux, &
           shortWaveHeatFlux, &
           snowFlux, &
           iceRunoffFlux, &
           removedIceRunoffFlux, &
           icebergHeatFlux, &
           landIceHeatFlux, &
           rainTemperatureFlux, &
           evapTemperatureFlux, &
           seaIceTemperatureFlux, &
           icebergTemperatureFlux, &
           accumulatedFrazilIceEnergyNew, &
           accumulatedFrazilIceEnergyOld, &
           accumulatedLandIceFrazilEnergyNew, &
           accumulatedLandIceFrazilEnergyOld

      real(kind=RKIND), dimension(:,:), pointer :: &
           activeTracersSurfaceFluxRunoff, &
           activeTracersSurfaceFluxSubglacialRunoff

      type (MPAS_timeInterval_type) :: &
           timeStepESMF

      real(kind=RKIND) :: &
           dt, dtAvg, v, A, s, c, explicitHeatFluxSum

      integer, pointer :: &
           nCellsSolve, &
           index_temperature_flux

      integer :: &
           iCell, &
           ierr

      integer, parameter :: &
           nSums = 20

      character(len=160) :: &
           m

      logical, pointer :: &
           activeTracersBulkRestoringPKG

      call mpas_pool_get_package(ocnPackages, 'activeTracersBulkRestorin

      call mpas_set_timeInterval(timeStepESMF, timeString=config_dt, ier
      call mpas_get_timeInterval(timeStepESMF, dt=dt)
      dtAvg = dt * accumulatedFluxCounter

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat

      !-------------------------------------------------------------
      ! Net heat flux to ice
      !-------------------------------------------------------------

      if (activeTracersBulkRestoringPKG) then

         allocate(sumArray(nSums))
         allocate(sumArrayOut(nSums))

         sumArray = 0.0_RKIND

         block => domain % blocklist
         do while (associated(block))

            call MPAS_pool_get_dimension(block % dimensions, "nCellsSolv

            call MPAS_pool_get_subpool(block % structs, "mesh", meshPool
            call MPAS_pool_get_subpool(block % structs, "forcing", forci
            call MPAS_pool_get_subpool(block % structs, "state", statePo

            call MPAS_pool_get_array(meshPool, "areaCell", areaCell)

            call mpas_pool_get_array(forcingPool, 'latentHeatFlux', late
            call mpas_pool_get_array(forcingPool, 'sensibleHeatFlux', se
            call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxUp', 
            call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxDown'
            call mpas_pool_get_array(forcingPool, 'seaIceHeatFlux', seaI
            call mpas_pool_get_array(forcingPool, 'shortWaveHeatFlux', s
            call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
            call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRu
            call mpas_pool_get_array(forcingPool, 'removedIceRunoffFlux'
            call mpas_pool_get_array(forcingPool, 'icebergHeatFlux', ice
            call mpas_pool_get_array(forcingPool, 'landIceHeatFlux', lan

            call mpas_pool_get_array(forcingPool, 'rainTemperatureFlux',
            call mpas_pool_get_array(forcingPool, 'evapTemperatureFlux',
            call mpas_pool_get_array(forcingPool, 'seaIceTemperatureFlux
            call mpas_pool_get_array(forcingPool, 'icebergTemperatureFlu
            call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux'
            call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_
            call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTrac
            call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTrac
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEne
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEne

            do iCell = 1, nCellsSolve

               sumArray(1) = sumArray(1) + areaCell(iCell) * latentHeatF
               sumArray(2) = sumArray(2) + areaCell(iCell) * sensibleHea
               sumArray(3) = sumArray(3) + areaCell(iCell) * longWaveHea
               sumArray(4) = sumArray(4) + areaCell(iCell) * longWaveHea
               sumArray(5) = sumArray(5) + areaCell(iCell) * seaIceHeatF
               sumArray(6) = sumArray(6) + areaCell(iCell) * shortWaveHe

               ! Snow and ice melt are a negative heat flux, because the
               sumArray(7) = sumArray(7) - areaCell(iCell) * snowFlux(iC
               sumArray(8) = sumArray(8) - areaCell(iCell) * iceRunoffFl
               sumArray(19) = sumArray(19) - areaCell(iCell) * removedIc

               sumArray(9) = sumArray(9) + areaCell(iCell) * icebergHeat
               sumArray(11) = sumArray(11) + areaCell(iCell) * rainTempe
               sumArray(12) = sumArray(12) + areaCell(iCell) * evapTempe
               sumArray(13) = sumArray(13) + areaCell(iCell) * seaIceTem
               ! river runoff temperature flux
               sumArray(14) = sumArray(14) + areaCell(iCell) * activeTra
               sumArray(15) = sumArray(15) + areaCell(iCell) * icebergTe

               ! subglacial river runoff temperature flux
               if (trim(config_subglacial_runoff_mode) == 'data') then
                  sumArray(20) = sumArray(20) + areaCell(iCell) * active
               end if

            enddo ! iCell

            if (config_use_frazil_ice_formation) then
               do iCell = 1, nCellsSolve
                  sumArray(10) = sumArray(10) - areaCell(iCell) &
                                 * (accumulatedFrazilIceEnergyNew(iCell)
               enddo
            end if

            if (landIceFreshwaterFluxesOn) then
               do iCell = 1, nCellsSolve
                  sumArray(17) = sumArray(17) + areaCell(iCell) * landIc
               enddo
            end if

            if (config_use_frazil_ice_formation .and. config_frazil_unde
               call mpas_pool_get_array(statePool, 'accumulatedLandIceFr
               call mpas_pool_get_array(statePool, 'accumulatedLandIceFr
               do iCell = 1, nCellsSolve
                  sumArray(18) = sumArray(18) - areaCell(iCell) &
                                 * (accumulatedLandIceFrazilEnergyNew(iC
               enddo
            end if

            block => block % next
         enddo

         ! perform the sums over processors
         call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray

         ! accumulate fluxes
         accumulatedLatentHeatFlux                 = accumulatedLatentHe
         accumulatedSensibleHeatFlux               = accumulatedSensible
         accumulatedLongWaveHeatFluxUp             = accumulatedLongWave
         accumulatedLongWaveHeatFluxDown           = accumulatedLongWave
         accumulatedSeaIceHeatFlux                 = accumulatedSeaIceHe
         accumulatedShortWaveHeatFlux              = accumulatedShortWav
         accumulatedMeltingSnowHeatFlux            = accumulatedMeltingS
         accumulatedMeltingIceRunoffHeatFlux       = accumulatedMeltingI
         accumulatedIcebergHeatFlux                = accumulatedIcebergH
         accumulatedFrazilHeatFlux                 = accumulatedFrazilHe
         accumulatedRainTemperatureFlux            = accumulatedRainTemp
         accumulatedEvapTemperatureFlux            = accumulatedEvapTemp
         accumulatedSeaIceTemperatureFlux          = accumulatedSeaIceTe
         accumulatedRiverRunoffTemperatureFlux     = accumulatedRiverRun
         accumulatedIcebergTemperatureFlux         = accumulatedIcebergT
         accumulatedLandIceHeatFlux                = accumulatedLandIceH
         accumulatedLandIceFrazilHeatFlux          = accumulatedLandIceF
         accumulatedRemovedIceRunoffHeatFlux       = accumulatedRemovedI
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffTemperatureFlux = accumulatedSubg
         end if

         ! cleanup
         deallocate(sumArray)
         deallocate(sumArrayOut)

      endif ! activeTracersBulkRestoringPKG

      !-------------------------------------------------------------
      ! Energy conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! Average the fluxes
         accumulatedLatentHeatFlux                 = accumulatedLatentHe
         accumulatedSensibleHeatFlux               = accumulatedSensible
         accumulatedLongWaveHeatFluxUp             = accumulatedLongWave
         accumulatedLongWaveHeatFluxDown           = accumulatedLongWave
         accumulatedSeaIceHeatFlux                 = accumulatedSeaIceHe
         accumulatedShortWaveHeatFlux              = accumulatedShortWav
         accumulatedMeltingSnowHeatFlux            = accumulatedMeltingS
         accumulatedMeltingIceRunoffHeatFlux       = accumulatedMeltingI
         accumulatedIcebergHeatFlux                = accumulatedIcebergH
         accumulatedFrazilHeatFlux                 = accumulatedFrazilHe
         accumulatedLandIceHeatFlux                = accumulatedLandIceH
         accumulatedRainTemperatureFlux            = accumulatedRainTemp
         accumulatedEvapTemperatureFlux            = accumulatedEvapTemp
         accumulatedSeaIceTemperatureFlux          = accumulatedSeaIceTe
         accumulatedRiverRunoffTemperatureFlux     = accumulatedRiverRun
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffTemperatureFlux = accumulatedSubg
         end if
         accumulatedIcebergTemperatureFlux         = accumulatedIcebergT
         accumulatedLandIceFrazilHeatFlux          = accumulatedLandIceF
         accumulatedRemovedIceRunoffHeatFlux       = accumulatedRemovedI

         ! get initial energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "initia

         ! get final energy
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "finalE
         call compute_total_energy(domain, finalEnergy)

         ! compute the energy change
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "energy
         energyChange = finalEnergy - initialEnergy

         ! calculate the final net energy flux to the ice
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "netEne

         netEnergyFlux = &
                accumulatedSeaIceHeatFlux           &
              + accumulatedShortWaveHeatFlux        &
              + accumulatedLongWaveHeatFluxUp       &
              + accumulatedLongWaveHeatFluxDown     &
              + accumulatedLatentHeatFlux           &
              + accumulatedSensibleHeatFlux         &
              + accumulatedMeltingSnowHeatFlux      &
              + accumulatedMeltingIceRunoffHeatFlux &
              + accumulatedIcebergHeatFlux          &
              + accumulatedFrazilHeatFlux           &
              + accumulatedLandIceHeatFlux          &
              + accumulatedRainTemperatureFlux   *rho_sw*cp_sw &
              + accumulatedEvapTemperatureFlux   *rho_sw*cp_sw &
              + accumulatedSeaIceTemperatureFlux *rho_sw*cp_sw &
              + accumulatedRiverRunoffTemperatureFlux   *rho_sw*cp_sw &
              + accumulatedIcebergTemperatureFlux*rho_sw*cp_sw
              ! note, accumulatedLandIceFrazilHeatFlux not added because
         if (trim(config_subglacial_runoff_mode) == 'data') then
            netEnergyFlux = netEnergyFlux + accumulatedSubglacialRunoffT
         end if

         ! compute the final energy error
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "absolu
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "relati

         absoluteEnergyError = netEnergyFlux * dtAvg - energyChange
         relativeEnergyError = absoluteEnergyError / (finalEnergy - 1.0_

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            A = earthAreaE3SM
            call mpas_log_write('Conversion factors:')
            write(m,"('Earth area in E3SM:          A = ',es24.16,' m^2'
            write(m,"('Averaging time interval:    dt = ',f12.4,' s, ',f
            write(m,"('Number of time steps         N = ',i12)") accumul
            write(m,"('density salt water      rho_sw = ',f12.4,' kg/m^3
            write(m,"('specific heat salt water cp_sw = ',f12.4,' J/kg/K
            write(m,"('latent heat of fusion      LHF = ',f12.4,' J/kg/K
            call mpas_log_write('')
            call mpas_log_write('---------------------------------------
            call mpas_log_write('ENERGY CONSERVATION CHECK')
            call mpas_log_write('')
            s = 0.0_RKIND
            call mpas_log_write('HEAT FLUXES: explicit')
            call mpas_log_write('MPAS-Ocean name            W (raw sum) 
v=accumulatedFrazilHeatFlux          ; write(m,"('frazilEnergy /dt      
v=accumulatedSeaIceHeatFlux          ; write(m,"('seaIceHeatFlux        
v=accumulatedShortWaveHeatFlux       ; write(m,"('shortWaveHeatFlux     
v=accumulatedLongWaveHeatFluxDown    ; write(m,"('longWaveHeatFluxDown  
v=accumulatedLongWaveHeatFluxUp      ; write(m,"('longWaveHeatFluxUp    
v=accumulatedLatentHeatFlux          ; write(m,"('latentHeatFlux        
v=accumulatedMeltingSnowHeatFlux     ; write(m,"('snowFlux * LHF        
v=accumulatedMeltingIceRunoffHeatFlux; write(m,"('iceRunoffFlux * LHF   
            if (landIceFreshwaterFluxesOn) then
v=accumulatedRemovedIceRunoffHeatFlux; write(m,"('removedIceRunoffFlux *
v=accumulatedMeltingIceRunoffHeatFlux+accumulatedRemovedIceRunoffHeatFlu
                                       write(m,"('      SUM: ice runoff*
            endif
v=accumulatedSensibleHeatFlux        ; write(m,"('sensibleHeatFlux      
v=accumulatedIcebergHeatFlux         ; write(m,"('icebergHeatFlux       
            if (landIceFreshwaterFluxesOn) then
v=accumulatedLandIceHeatFlux         ; write(m,"('landIceHeatFlux       
            end if
            if (config_use_frazil_ice_formation .and. config_frazil_unde
v=accumulatedLandIceFrazilHeatFlux   ; write(m,"('   landIceFrazilHeatFl
            end if
                                       write(m,"('SUM EXPLICIT HEAT FLUX
            explicitHeatFluxSum = s

            s = 0.0_RKIND
            call mpas_log_write('')
            call mpas_log_write('HEAT FLUXES: implicit through temperatu
            call mpas_log_write('MPAS-Ocean name            W (sum*rho*c
v=accumulatedRainTemperatureFlux   *rho_sw*cp_sw; write(m,"('RainTempera
v=accumulatedEvapTemperatureFlux   *rho_sw*cp_sw; write(m,"('EvapTempera
v=accumulatedSeaIceTemperatureFlux *rho_sw*cp_sw; write(m,"('SeaIceTempe
v=accumulatedRiverRunoffTemperatureFlux*rho_sw*cp_sw; write(m,"('RiverRu
if (trim(config_subglacial_runoff_mode) == 'data') then
    v=accumulatedSubglacialRunoffTemperatureFlux*rho_sw*cp_sw; write(m,"
end if
v=accumulatedIcebergTemperatureFlux*rho_sw*cp_sw; write(m,"('IcebergTemp
            write(m,"('SUM IMPLICIT HEAT FLUXES ',es16.8,'              
            s = s + explicitHeatFluxSum
            write(m,"('SUM IMP+EXP  HEAT FLUXES ',es16.8,'              

            call mpas_log_write(' ')
            call mpas_log_write('CHANGE IN HEAT CONTENT: computed from o
            call mpas_log_write('                         J ')
            write(m,"('Initial energy         ',es16.8)") initialEnergy;
            write(m,"('Final energy           ',es16.8)") finalEnergy; c
            write(m,"('Energy change          ',es16.8)") energyChange; 
            call mpas_log_write(' ')
            call mpas_log_write('ENERGY CONSERVATION SUMMARY')
            call mpas_log_write('                         J             
            write(m,"('Energy change          ', 2es16.8,f16.8)")  energ
            write(m,"('Net energy flux        ', 2es16.8,f16.8)")  netEn
            write(m,"('Absolute energy error  ', 2es16.8,f16.8)")  absol
            call mpas_log_write(' ')
            write(m,"('RELATIVE ENERGY ERROR =', es16.8)")  relativeEner
            call mpas_log_write(' ')

         endif

      endif

    end subroutine energy_conservation

!***********************************************************************
!
!  routine mass_conservation
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine mass_conservation(domain, err)

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           conservationCheckMassAMPool

      real(kind=RKIND), pointer :: &
           initialMass, &
           finalMass, &
           massChange, &
           netMassFlux, &
           absoluteMassError, &
           relativeMassError

      real(kind=RKIND), pointer :: &
           accumulatedRainFlux, &
           accumulatedSnowFlux, &
           accumulatedEvaporationFlux, &
           accumulatedSeaIceFlux, &
           accumulatedRiverRunoffFlux, &
           accumulatedSubglacialRunoffFlux, &
           accumulatedIceRunoffFlux, &
           accumulatedRemovedRiverRunoffFlux, &
           accumulatedRemovedIceRunoffFlux, &
           accumulatedIcebergFlux, &
           accumulatedFrazilFlux, &
           accumulatedLandIceFlux, &
           accumulatedLandIceFrazilFlux

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           statePool, &
           forcingPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           rainFlux, &
           snowFlux, &
           evaporationFlux, &
           seaIceFreshwaterFlux, &
           riverRunoffFlux, &
           subglacialRunoffFlux, &
           iceRunoffFlux, &
           removedRiverRunoffFlux, &
           removedIceRunoffFlux, &
           icebergFreshwaterFlux, &
           accumulatedFrazilIceMassNew, &
           accumulatedFrazilIceMassOld, &
           accumulatedLandIceFrazilMassNew, &
           accumulatedLandIceFrazilMassOld, &
           landIceFreshwaterFlux

      real (kind=RKIND), dimension(:,:), pointer :: frazilLayerThickness

      type (MPAS_timeInterval_type) :: &
           timeStepESMF

      real(kind=RKIND) :: &
           dt, dtAvg, v, A, s, c

      integer, pointer :: &
           nCellsSolve

      integer :: &
           iCell, ierr, k

      integer, parameter :: &
           nSums = 13

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      character(len=160) :: &
           m

      logical, pointer :: &
           thicknessBulkPKGActive

      call mpas_pool_get_package(ocnPackages, 'thicknessBulkPKGActive', 

      call mpas_set_timeInterval(timeStepESMF, timeString=config_dt, ier
      call mpas_get_timeInterval(timeStepESMF, dt=dt)
      dtAvg = dt * accumulatedFluxCounter

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated

      !-------------------------------------------------------------
      ! Net mass flux to ocean
      !-------------------------------------------------------------

      if (thicknessBulkPKGActive) then

         allocate(sumArray(nSums))
         allocate(sumArrayOut(nSums))

         sumArray = 0.0_RKIND

         block => domain % blocklist
         do while (associated(block))

            call MPAS_pool_get_dimension(block % dimensions, "nCellsSolv

            call MPAS_pool_get_subpool(block % structs, "mesh", meshPool
            call MPAS_pool_get_subpool(block % structs, "forcing", forci
            call MPAS_pool_get_subpool(block % structs, "state", statePo

            call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
            call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelC
            call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelC

            call mpas_pool_get_array(forcingPool, 'rainFlux',           
            call mpas_pool_get_array(forcingPool, 'snowFlux',           
            call mpas_pool_get_array(forcingPool, 'evaporationFlux',    
            call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux'
            call mpas_pool_get_array(forcingPool, 'riverRunoffFlux',    
            call mpas_pool_get_array(forcingPool, 'subglacialRunoffFlux'
            call mpas_pool_get_array(forcingPool, 'iceRunoffFlux',      
            call mpas_pool_get_array(forcingPool, 'removedRiverRunoffFlu
            call mpas_pool_get_array(forcingPool, 'removedIceRunoffFlux'
            call mpas_pool_get_array(forcingPool, 'icebergFreshWaterFlux
            call mpas_pool_get_array(forcingPool, 'landIceFreshwaterFlux
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMas
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMas
            call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessT

            do iCell = 1, nCellsSolve
                sumArray( 1) = sumArray( 1) + areaCell(iCell) * rainFlux
                sumArray( 2) = sumArray( 2) + areaCell(iCell) * snowFlux
                sumArray( 3) = sumArray( 3) + areaCell(iCell) * evaporat
                sumArray( 4) = sumArray( 4) + areaCell(iCell) * seaIceFr
                sumArray( 5) = sumArray( 5) + areaCell(iCell) * riverRun
                sumArray( 6) = sumArray( 6) + areaCell(iCell) * iceRunof
                sumArray( 7) = sumArray( 7) + areaCell(iCell) * removedR
                sumArray( 8) = sumArray( 8) + areaCell(iCell) * removedI
                sumArray( 9) = sumArray( 9) + areaCell(iCell) * icebergF
                if (trim(config_subglacial_runoff_mode) == 'data') then
                    sumArray(13) = sumArray(13) + areaCell(iCell) * subg
                end if
            enddo

            if (config_use_frazil_ice_formation) then
               do iCell = 1, nCellsSolve
                     sumArray(10) = sumArray(10) + areaCell(iCell) &
                                    * (accumulatedFrazilIceMassNew(iCell
               enddo
            end if

            if (landIceFreshwaterFluxesOn) then
               do iCell = 1, nCellsSolve
                  sumArray(11) = sumArray(11) + areaCell(iCell) * landIc
               enddo
            end if

            if (config_use_frazil_ice_formation .and. config_frazil_unde
               call mpas_pool_get_array(statePool, 'accumulatedLandIceFr
               call mpas_pool_get_array(statePool, 'accumulatedLandIceFr
               do iCell = 1, nCellsSolve
                  ! Frazil ice mass is negative. Negative coefficient ma
                  ! flux positive, because freezing ice releases heat.
                  sumArray(12) = sumArray(12) + areaCell(iCell) * &
                                 (accumulatedLandIceFrazilMassNew(iCell)
               enddo
            end if

            block => block % next
         enddo

         ! perform the sums over processors
         call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray

         ! accumulate fluxes
         accumulatedRainFlux               = accumulatedRainFlux        
         accumulatedSnowFlux               = accumulatedSnowFlux        
         accumulatedEvaporationFlux        = accumulatedEvaporationFlux 
         accumulatedSeaIceFlux             = accumulatedSeaIceFlux      
         accumulatedRiverRunoffFlux        = accumulatedRiverRunoffFlux 
         accumulatedIceRunoffFlux          = accumulatedIceRunoffFlux   
         accumulatedRemovedRiverRunoffFlux = accumulatedRemovedRiverRuno
         accumulatedRemovedIceRunoffFlux   = accumulatedRemovedIceRunoff
         accumulatedIcebergFlux            = accumulatedIcebergFlux     
         accumulatedFrazilFlux             = accumulatedFrazilFlux      
         accumulatedLandIceFlux            = accumulatedLandIceFlux     
         accumulatedLandIceFrazilFlux      = accumulatedLandIceFrazilFlu
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffFlux   = accumulatedSubglacialRun
         end if

         ! cleanup
         deallocate(sumArray)
         deallocate(sumArrayOut)

      endif ! thicknessBulkPKGActive

      !-------------------------------------------------------------
      ! Mass conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! Average the fluxes
         accumulatedRainFlux               = accumulatedRainFlux        
         accumulatedSnowFlux               = accumulatedSnowFlux        
         accumulatedEvaporationFlux        = accumulatedEvaporationFlux 
         accumulatedSeaIceFlux             = accumulatedSeaIceFlux      
         accumulatedRiverRunoffFlux        = accumulatedRiverRunoffFlux 
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffFlux   = accumulatedSubglacialRun
         end if
         accumulatedIceRunoffFlux          = accumulatedIceRunoffFlux   
         accumulatedRemovedRiverRunoffFlux = accumulatedRemovedRiverRuno
         accumulatedRemovedIceRunoffFlux   = accumulatedRemovedIceRunoff
         accumulatedIcebergFlux            = accumulatedIcebergFlux     
         accumulatedFrazilFlux             = accumulatedFrazilFlux      
         accumulatedLandIceFlux            = accumulatedLandIceFlux     
         accumulatedLandIceFrazilFlux      = accumulatedLandIceFrazilFlu

         ! get initial mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM

         ! get final mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "finalMas
         call compute_total_mass(domain, finalMass)

         ! compute the mass change
         call MPAS_pool_get_array(conservationCheckMassAMPool, "massChan
         massChange = finalMass - initialMass

         ! calculate the final net mass flux to the ice
         call MPAS_pool_get_array(conservationCheckMassAMPool, "netMassF

         netMassFlux = &
              + accumulatedRainFlux &
              + accumulatedSnowFlux &
              + accumulatedEvaporationFlux &
              + accumulatedSeaIceFlux &
              + accumulatedRiverRunoffFlux &
              + accumulatedIceRunoffFlux &
              + accumulatedIcebergFlux &
              + accumulatedFrazilFlux &
              + accumulatedLandIceFlux
              ! note, accumulatedLandIceFrazilFlux not added because alr
         if (trim(config_subglacial_runoff_mode) == 'data') then
              netMassFlux = netMassFlux + accumulatedSubglacialRunoffFlu
         end if

         ! compute the final mass error
         call MPAS_pool_get_array(conservationCheckMassAMPool, "absolute
         call MPAS_pool_get_array(conservationCheckMassAMPool, "relative

         absoluteMassError = netMassFlux * dtAvg - massChange
         relativeMassError = absoluteMassError / (finalmass + 1.0_RKIND)

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write('MASS CONSERVATION CHECK')
            call mpas_log_write(' ')
            s = 0.0_RKIND
            A = earthAreaE3SM
            c = 1.0e6_RKIND/A
            call mpas_log_write('MASS FLUXES')
            call mpas_log_write('MPAS-Ocean name          kg/s (F)      
v=accumulatedFrazilFlux            ; write(m,"('frazilFreshwaterFlux   '
v=accumulatedSeaIceFlux            ; write(m,"('seaIceFreshwaterFlux   '
v=accumulatedRainFlux              ; write(m,"('rainFlux               '
v=accumulatedSnowFlux              ; write(m,"('snowFlux               '
v=accumulatedIcebergFlux           ; write(m,"('icebergFreshwaterFlux  '
v=accumulatedEvaporationFlux       ; write(m,"('evaporationFlux        '
v=accumulatedRiverRunoffFlux       ; write(m,"('riverRunoffFlux        '
if (trim(config_subglacial_runoff_mode) == 'data') then
    v=accumulatedSubglacialRunoffFlux  ; write(m,"('subglacialRunoffFlux
end if

            if (landIceFreshwaterFluxesOn) then
v=accumulatedRemovedRiverRunoffFlux; write(m,"('removedRiverRunoffFlux '
v=accumulatedRiverRunoffFlux+accumulatedRemovedRiverRunoffFlux;
                                     write(m,"('      SUM: river runoff'
            endif
v=accumulatedIceRunoffFlux         ; write(m,"('iceRunoffFlux          '
            if (landIceFreshwaterFluxesOn) then
v=accumulatedRemovedIceRunoffFlux  ; write(m,"('removedIceRunoffFlux   '
v=accumulatedIceRunoffFlux+accumulatedRemovedIceRunoffFlux;
                                     write(m,"('      SUM: ice runoff  '
v=accumulatedLandIceFlux           ; write(m,"('landIceFreshwaterFlux  '
            endif
            if (config_use_frazil_ice_formation .and. config_frazil_unde
v=accumulatedLandIceFrazilFlux     ; write(m,"('  landIceFrazilFlux    '
            endif
                                     write(m,"('SUM VOLUME FLUXES      '

            call mpas_log_write(' ')
            call mpas_log_write('CHANGE IN MASS: computed from ocean dom
            call mpas_log_write('                       kg ')
            write(m,"('Initial mass         ',es16.8)") initialMass; cal
            write(m,"('Final mass           ',es16.8)") finalMass; call 
            write(m,"('Mass change          ',es16.8)") massChange; call
            call mpas_log_write(' ')
            call mpas_log_write('MASS CONSERVATION SUMMARY')
            call mpas_log_write('                       kg              
            write(m,"('Mass change          ', 2es16.8, f16.8)")  massCh
            write(m,"('Net mass flux        ', 2es16.8, f16.8)")  netMas
            write(m,"('Absolute mass error  ', 2es16.8, f16.8)")  absolu
            call mpas_log_write(' ')
            write(m,"('RELATIVE MASS ERROR =', es16.8)")  relativeMassEr
            call mpas_log_write(' ')

         endif

      endif

    end subroutine mass_conservation

!***********************************************************************
!
!  routine salt_conservation
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine salt_conservation(domain, err)

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           conservationCheckSaltAMPool, &
           meshPool, &
           statePool, &
           forcingPool, &
           tracersSurfaceFluxPool

      real(kind=RKIND), pointer :: &
           initialSalt, &
           finalSalt, &
           saltChange, &
           netSaltFlux, &
           absoluteSaltError, &
           relativeSaltError

      real(kind=RKIND), dimension(:,:), pointer :: &
           activeTracersSurfaceFluxSubglacialRunoff

      real(kind=RKIND), pointer :: &
           accumulatedSeaIceSalinityFlux, &
           accumulatedFrazilSalinityFlux, &
           accumulatedSubglacialRunoffSalinityFlux
           ! accumulatedLandIceFrazilSalinityFlux is not present because

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           accumulatedFrazilIceSalinityNew, &
           accumulatedFrazilIceSalinityOld, &
           accumulatedLandIceFrazilMassNew, &
           accumulatedLandIceFrazilMassOld, &
           seaIceSalinityFlux

      type (MPAS_timeInterval_type) :: &
           timeStepESMF

      real(kind=RKIND) :: &
           dt, dtAvg, v, A, s, c

      integer, pointer :: &
           nCellsSolve, &
           index_salinity_flux

      integer :: &
           iCell, &
           ierr

      integer, parameter :: &
           nSums = 4

      logical, pointer :: &
           activeTracersBulkRestoringPKG

      character(len=160) :: &
           m

      call mpas_pool_get_package(ocnPackages, 'activeTracersBulkRestorin

      call mpas_set_timeInterval(timeStepESMF, timeString=config_dt, ier
      call mpas_get_timeInterval(timeStepESMF, dt=dt)
      dtAvg = dt * accumulatedFluxCounter

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated

      !-------------------------------------------------------------
      ! Net salt flux to ice
      !-------------------------------------------------------------

      if (activeTracersBulkRestoringPKG) then

         allocate(sumArray(nSums))
         allocate(sumArrayOut(nSums))

         sumArray = 0.0_RKIND

         block => domain % blocklist
         do while (associated(block))

            call MPAS_pool_get_dimension(block % dimensions, "nCellsSolv

            call MPAS_pool_get_subpool(block % structs, "mesh", meshPool
            call MPAS_pool_get_subpool(block % structs, "forcing", forci
            call MPAS_pool_get_subpool(block % structs, "state", statePo

            call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
            call mpas_pool_get_array(forcingPool, 'seaIceSalinityFlux', 
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSal
            call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSal
            call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux'
            call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTrac
            call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_



            do iCell = 1, nCellsSolve

               ! salt flux to ocean
               sumArray(1) = sumArray(1) + areaCell(iCell) * seaIceSalin
            enddo ! iCell
            ! subglacial runoff
            if (trim(config_subglacial_runoff_mode) == 'data') then
                do iCell = 1, nCellsSolve
                   sumArray(4) = sumArray(4) + areaCell(iCell) * activeT
                enddo ! iCell
            end if

            if (config_use_frazil_ice_formation) then
               do iCell = 1, nCellsSolve
                  ! units: accumulatedFrazilIceSalinity is in kg/m^2, so
                  sumArray(2) = sumArray(2) + areaCell(iCell) &
                                    * (accumulatedFrazilIceSalinityNew(i
               enddo
            end if

            if (config_use_frazil_ice_formation .and. config_frazil_unde
               ! Land ice frazil salinity is always 0
               do iCell = 1, nCellsSolve
                  sumArray(3) = sumArray(3) + 0.0_RKIND
               enddo
            end if

            block => block % next
         enddo

         ! perform the sums over processors
         call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray

         ! accumulate fluxes
         accumulatedSeaIceSalinityFlux = accumulatedSeaIceSalinityFlux +
         accumulatedFrazilSalinityFlux = accumulatedFrazilSalinityFlux +
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffSalinityFlux = accumulatedSubglac
         end if

         ! cleanup
         deallocate(sumArray)
         deallocate(sumArrayOut)

      endif ! activeTracersBulkRestoringPKG

      !-------------------------------------------------------------
      ! Salt conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! Average the fluxes
         accumulatedSeaIceSalinityFlux = accumulatedSeaIceSalinityFlux /
         accumulatedFrazilSalinityFlux = accumulatedFrazilSalinityFlux /
         if (trim(config_subglacial_runoff_mode) == 'data') then
            accumulatedSubglacialRunoffSalinityFlux = accumulatedSubglac
         end if

         ! get initial salt content
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "initialS

         ! get final salt content
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "finalSal
         call compute_total_salt(domain, finalSalt)

         ! compute the salt content change
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "saltChan
         saltChange = finalSalt - initialSalt

         ! calculate the final net salt flux to the ice
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "netSaltF

         netSaltFlux = accumulatedSeaIceSalinityFlux &
                     + accumulatedFrazilSalinityFlux

         if (trim(config_subglacial_runoff_mode) == 'data') then
            netSaltFlux = netSaltFlux + accumulatedSubglacialRunoffSalin
         end if

         ! compute the final salt error
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "absolute
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "relative

         absoluteSaltError = netSaltFlux * dtAvg - saltChange
         relativeSaltError = absoluteSaltError / (finalSalt - 1.0_RKIND)

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('---------------------------------------
            call mpas_log_write('SALT CONSERVATION CHECK')
            call mpas_log_write(' ')
            A = earthAreaE3SM
            c = 1.0e6_RKIND/A
            s = 0.0_RKIND
            call mpas_log_write('SALT FLUXES')
            call mpas_log_write('MPAS-Ocean name          kg/s (F)      
v=accumulatedFrazilSalinityFlux    ; write(m,"('frazilSalinityFlux     '
v=accumulatedSeaIceSalinityFlux    ; write(m,"('seaIceSalinityFlux     '
            if (landIceFreshwaterFluxesOn &
               .and.config_use_frazil_ice_formation &
               .and.config_frazil_under_land_ice) then
v=0; write(m,"('LandIceFrazilSalinityFlux',es16.8,' (already in wmelt, d
            end if
if (trim(config_subglacial_runoff_mode) == 'data') then
    v=accumulatedSubglacialRunoffSalinityFlux    ; write(m,"('Subglacial
end if


                                     write(m,"('SUM VOLUME FLUXES      '
            call mpas_log_write(' ')

            call mpas_log_write('CHANGE IN SALT: computed from ocean dom
            call mpas_log_write('                       kg ')
            write(m,"('Initial salt         ',es16.8)") initialSalt; cal
            write(m,"('Final salt           ',es16.8)") finalSalt; call 
            write(m,"('Salt change          ',es16.8)") saltChange; call
            call mpas_log_write(' ')
            call mpas_log_write('SALT CONSERVATION SUMMARY')
            call mpas_log_write('                       kg              
            write(m,"('Salt change          ', 3es16.8)")  saltChange, s
            write(m,"('Net salt flux        ', 3es16.8)")  netSaltFlux *
            write(m,"('Absolute salt error  ', 3es16.8)")  absoluteSaltE
            call mpas_log_write(' ')
            write(m,"('RELATIVE SALT ERROR =', es16.8)")  relativeSaltEr
            call mpas_log_write(' ')

         endif

      endif

    end subroutine salt_conservation

!***********************************************************************
!
!  routine carbon_conservation
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Kat Smith, Mathew Maltrud
!> \date    August 2022
!> \details
!>  This routine calculates carbon conservation terms
!
!-----------------------------------------------------------------------

   subroutine carbon_conservation(domain, err)

      type(domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           conservationCheckCarbonAMPool

      real(kind=RKIND), pointer :: &
           initialCarbon, &
           finalCarbon, &
           carbonChange, &
           netCarbonFlux, &
           absoluteCarbonError, &
           relativeCarbonError

      real(kind=RKIND), pointer :: &
           accumulatedCarbonSourceSink, &
           accumulatedCarbonSedimentFlux, &
           accumulatedCarbonSurfaceFlux, &
           accumulatedCarbonTend, &
           accumulatedCO2gasFlux, &
           accumulatedIceOceanOrganicCarbonFlux, &
           accumulatedIceOceanInorganicCarbonFlux, &
           accumulatedAbsoluteCarbonError, &
           accumulatedRelativeCarbonError

      real(kind=RKIND), dimension(:), allocatable :: &
           sumArray, &
           sumArrayOut

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           forcingPool, &
           statePool, &
           tendPool, &
           diagnosticsPool, &
           tracersSurfaceFluxPool, &
           tracersTendPool, &
           ecosysDiagFieldsLevel1, &
           ecosysAuxiliary,  &
           ecosysSeaIceCoupling

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      integer, dimension(:), pointer :: &
           maxLevelCell

      type (MPAS_timeInterval_type) :: &
           timeStepESMF

      real(kind=RKIND) :: &
           dt, dtAvg, v, A, s, c

      integer ::  &
           totalTimeSteps

      real (kind=RKIND), pointer :: &
           daysSinceStartOfSim

      real(kind=RKIND) :: &
           relativeCarbonErrorStepBounds,  &
           relativeCarbonErrorBounds,     &
           relativeCarbonErrorPerTimeStep,     &
           relativeCarbonErrorBoundsFac

      logical ::  &
           conservationCheck_carbon_failure_abort = .true.

      integer, pointer :: &
           nCellsSolve, &
           index_DICTend, index_DOCTend, &
           index_DOCrTend, index_zooCTend, &
           index_spCTend, index_diatCTend, &
           index_diazCTend, index_spCaCO3Tend, &
           index_DICFlux, index_DOCFlux, &
           index_DOCrFlux, index_zooCFlux, &
           index_spCFlux, index_diatCFlux, &
           index_diazCFlux

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           ecosysTracersTend

      real(kind=RKIND), dimension(:,:), pointer :: &
           ecosysTracersSurfaceFlux

      real(kind=RKIND), dimension(:), pointer :: &
           ecosys_diag_calcToSed, &
           ecosys_diag_pocToSed, &
           CO2_gas_flux

      real(kind=RKIND), dimension(:), pointer :: &
           ecosys_diag_Jint_Ctot

      real(kind=RKIND), dimension(:), pointer :: &
           iceFluxDIC,           &
           iceFluxDOCr

      real (kind=RKIND), dimension(:,:), pointer :: &
           iceFluxPhytoC, &
           iceFluxDOC

      integer :: &
           iCell, &
           k, &
           ierr

      integer, parameter :: &
           nSums = 7

      character(len=160) :: &
           m

      call mpas_set_timeInterval(timeStepESMF, timeString=config_dt, ier
      call mpas_get_timeInterval(timeStepESMF, dt=dt)
      dtAvg = dt * accumulatedFluxCounter

      call mpas_pool_get_subpool(domain % blocklist % structs,  &
                                'diagnostics', diagnosticsPool)
      call mpas_pool_get_array(diagnosticsPool, &
                                "daysSinceStartOfSim", daysSinceStartOfS
      totalTimeSteps = int((daysSinceStartOfSim*seconds_per_day + 1.e-6)

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSourceSink)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSedimentFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSurfaceFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonTend)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCO2gasFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedIceOceanOrganicCarbonFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedIceOceanInorganicCarbonFlux)

      !-------------------------------------------------------------
      ! Net carbon flux to ocean
      !-------------------------------------------------------------

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))
         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "forcing", forcingP
         call MPAS_pool_get_subpool(block % structs, "state", statePool)

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call mpas_pool_get_array(meshPool,  'maxLevelCell',   maxLevelC

         call mpas_pool_get_subpool(block % structs, 'tend',            
         call mpas_pool_get_subpool(tendPool,    'tracersTend',         

         call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',  
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel1
         call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecos

         call mpas_pool_get_array(tracersTendPool,        'ecosysTracers
         call mpas_pool_get_array(tracersSurfaceFluxPool, 'ecosysTracers
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_c
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J
         call mpas_pool_get_array(ecosysAuxiliary, 'CO2_gas_flux', CO2_g

         call mpas_pool_get_dimension(tracersTendPool, 'index_DICTend', 
         call mpas_pool_get_dimension(tracersTendPool, 'index_DOCTend', 
         call mpas_pool_get_dimension(tracersTendPool, 'index_DOCrTend',
         call mpas_pool_get_dimension(tracersTendPool, 'index_zooCTend',
         call mpas_pool_get_dimension(tracersTendPool, 'index_spCTend', 
         call mpas_pool_get_dimension(tracersTendPool, 'index_diatCTend'
         call mpas_pool_get_dimension(tracersTendPool, 'index_diazCTend'
         call mpas_pool_get_dimension(tracersTendPool, 'index_spCaCO3Ten

         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_DIC
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_DOC
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_DOC
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_zoo
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_spC
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_dia
         call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_dia

         if (config_use_ecosysTracers_sea_ice_coupling) then

           call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling
                                      ecosysSeaIceCoupling)

           call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxPhytoC
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDIC', 
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDOCr',
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDOC', 

         endif

         do iCell = 1, nCellsSolve

! convert from mmol/m3 cm/s to mmol/m3 m/s
! NOTE Jint_Ctot includes the losses to sediment, so it is an internal M
!  conservation check and should be very small
            sumArray(1) = sumArray(1) + areaCell(iCell) * ecosys_diag_Ji

! convert from nmol/cm2/s to mmol/m2/s
            sumArray(2) = sumArray(2) + areaCell(iCell) * (         &
                    ecosys_diag_calcToSed(iCell)                    &
                  + ecosys_diag_pocToSed(iCell))*0.01_RKIND

            sumArray(3) = sumArray(3) + areaCell(iCell) * (             
                       ecosysTracersSurfaceFlux(index_DICFlux,    iCell)
                     + ecosysTracersSurfaceFlux(index_DOCFlux,    iCell)
                     + ecosysTracersSurfaceFlux(index_DOCrFlux,    iCell
                     + ecosysTracersSurfaceFlux(index_zooCFlux,   iCell)
                     + ecosysTracersSurfaceFlux(index_spCFlux,    iCell)
                     + ecosysTracersSurfaceFlux(index_diatCFlux,  iCell)
                     + ecosysTracersSurfaceFlux(index_diazCFlux,  iCell)

            do k = 1, maxLevelCell(iCell)
               sumArray(4) = sumArray(4) + areaCell(iCell) * (         &
                       ecosysTracersTend(index_DICTend,     k, iCell)  &
                     + ecosysTracersTend(index_DOCTend,     k, iCell)  &
                     + ecosysTracersTend(index_DOCrTend,    k, iCell)  &
                     + ecosysTracersTend(index_zooCTend,    k, iCell)  &
                     + ecosysTracersTend(index_spCTend,     k, iCell)  &
                     + ecosysTracersTend(index_diatCTend,   k, iCell)  &
                     + ecosysTracersTend(index_diazCTend,   k, iCell)  &
                     + ecosysTracersTend(index_spCaCO3Tend, k, iCell))
            enddo ! k

            sumArray(5) = sumArray(5) + areaCell(iCell) * CO2_gas_flux(i

            if (config_use_ecosysTracers_sea_ice_coupling) then
              sumArray(6) = sumArray(6) + areaCell(iCell) * (iceFluxDOC(
                + iceFluxDOC(2,iCell) + iceFluxDOC(3,iCell) + iceFluxDOC
                + iceFluxPhytoC(1,iCell) + iceFluxPhytoC(2,iCell))

              sumArray(7) = sumArray(7) + areaCell(iCell) * iceFluxDIC(i
            else
              sumArray(6) = 0.0_RKIND
              sumArray(7) = 0.0_RKIND
            endif

         enddo ! iCell

         block => block % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      accumulatedCarbonSourceSink = accumulatedCarbonSourceSink + sumArr
      accumulatedCarbonSedimentFlux = accumulatedCarbonSedimentFlux + su
      accumulatedCarbonSurfaceFlux = accumulatedCarbonSurfaceFlux + sumA
      accumulatedCarbonTend = accumulatedCarbonTend + sumArrayOut(4)
      accumulatedCO2gasFlux = accumulatedCO2gasFlux + sumArrayOut(5)
      accumulatedIceOceanOrganicCarbonFlux = accumulatedIceOceanOrganicC
      accumulatedIceOceanInorganicCarbonFlux = accumulatedIceOceanInorga

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Carbon conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! Average the fluxes
         accumulatedCarbonSourceSink = accumulatedCarbonSourceSink /accu
         accumulatedCarbonSedimentFlux = accumulatedCarbonSedimentFlux /
         accumulatedCarbonSurfaceFlux = accumulatedCarbonSurfaceFlux /ac
         accumulatedCarbonTend = accumulatedCarbonTend /accumulatedFluxC
         accumulatedCO2gasFlux = accumulatedCO2gasFlux /accumulatedFluxC
         accumulatedIceOceanOrganicCarbonFlux = accumulatedIceOceanOrgan
         accumulatedIceOceanInorganicCarbonFlux = accumulatedIceOceanIno

         ! get initial carbon
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "initia

         ! get final carbon
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "finalC
         call compute_total_carbon(domain, finalCarbon)

         ! compute carbon change
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "carbon
         carbonChange = finalCarbon - initialCarbon

         ! calculate the final net carbon flux to ocean
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "netCar

! sediment flux is positive OUT of ocean, so subtract it
         netCarbonFlux = &
                accumulatedCarbonSurfaceFlux  &
                - accumulatedCarbonSedimentFlux

         ! compute the final carbon error
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "absolu
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumu
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "relati
         call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumu

         absoluteCarbonError = netCarbonFlux * dtAvg - carbonChange
!        relativeCarbonError = absoluteCarbonError / (finalCarbon - 1.0_
         relativeCarbonError = absoluteCarbonError / finalCarbon

         accumulatedAbsoluteCarbonError = accumulatedAbsoluteCarbonError
                                          absoluteCarbonError
         accumulatedRelativeCarbonError = accumulatedRelativeCarbonError
                                          relativeCarbonError

         relativeCarbonErrorStepBounds = 1.0e-8
         relativeCarbonErrorBoundsFac = 1.e-2
         relativeCarbonErrorBounds =  &
           relativeCarbonErrorStepBounds*relativeCarbonErrorBoundsFac*to
         relativeCarbonErrorPerTimeStep = relativeCarbonError/accumulate

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            call mpas_log_write('')
            call mpas_log_write('---------------------------------------
            call mpas_log_write('CARBON CONSERVATION CHECK')
            call mpas_log_write('')
            A = earthAreaE3SM
            c = 1.0e10_RKIND/A
            s = 0.0_RKIND
            call mpas_log_write('CARBON FLUXES')
            call mpas_log_write(' ')
            call mpas_log_write('MPAS-Ocean name             kg/s (raw s
              v=accumulatedCarbonSourceSink*mmol_to_kg_C
              write(m,"('MarBL SrcSink+sedFlux     ',es16.8,'           
              call mpas_log_write(m)
              v=accumulatedCarbonSedimentFlux*mmol_to_kg_C
              write(m,"('sedimentFlux              ',es16.8,'           
              call mpas_log_write(m)
              s=s+v
              v=accumulatedCarbonSurfaceFlux*mmol_to_kg_C
              write(m,"('surfaceFlux               ',es16.8,'           
              call mpas_log_write(m)
              s=s+v
              v=accumulatedCO2gasFlux*mmol_to_kg_C
              write(m,"('CO2 gas Flux              ',es16.8,'           
              call mpas_log_write(m)
              v=accumulatedIceOceanOrganicCarbonFlux*mmol_to_kg_C
              write(m,"('Ice-Ocean Organic Flux    ',es16.8,'           
              call mpas_log_write(m)
              v=accumulatedIceOceanInorganicCarbonFlux*mmol_to_kg_C
              write(m,"('Ice-Ocean Inorganic Flux  ',es16.8,'           
              call mpas_log_write(m)
              write(m,"('SUM FLUXES (surf + sed)   ',es16.8,'           
              call mpas_log_write(m)
            call mpas_log_write(' ')

            call mpas_log_write('CHANGE IN CARBON: computed from ocean d
            call mpas_log_write('                            kg ')
            write(m,"('Initial carbon            ',es16.8)") initialCarb
            call mpas_log_write(m)
            write(m,"('Final carbon              ',es16.8)") finalCarbon
            call mpas_log_write(m)
            write(m,"('Carbon change (Fin-Init)  ',es16.8)") carbonChang
            call mpas_log_write(m)
            write(m,"('Carbon change (Tend)      ',es16.8)") accumulated
            call mpas_log_write(m)
            call mpas_log_write(' ')
            call mpas_log_write('CARBON CONSERVATION SUMMARY')
            call mpas_log_write('                            kg         
            write(m,"('Carbon change             ', 3es16.8)")  &
                       carbonChange*mmol_to_kg_C, &
                       carbonChange*mmol_to_kg_C/dtAvg, &
                       carbonChange*mmol_to_kg_C/dtAvg*c
            call mpas_log_write(m)
            write(m,"('Net carbon flux           ', 3es16.8)")  &
                       netCarbonFlux*mmol_to_kg_C*dtAvg,  &
                       netCarbonFlux*mmol_to_kg_C, &
                       netCarbonFlux*mmol_to_kg_C*c
            call mpas_log_write(m)
            write(m,"('Absolute carbon error     ', 3es16.8)")  &
                       absoluteCarbonError*mmol_to_kg_C, &
                       absoluteCarbonError*mmol_to_kg_C/dtAvg, &
                       absoluteCarbonError*mmol_to_kg_C/dtAvg*c
            call mpas_log_write(m)
            call mpas_log_write(' ')
            write(m,"('RELATIVE CARBON ERROR =', es16.8)")  &
                       relativeCarbonError
            call mpas_log_write(m)
            call mpas_log_write(' ')

            write(m,"('Relative carbon error per timestep =    ', es16.8
                       relativeCarbonErrorPerTimeStep
            call mpas_log_write(m)
            write(m,"('Relative carbon error per timestep bounds =    ',
                       relativeCarbonErrorStepBounds
            call mpas_log_write(m)
            call mpas_log_write(' ')

            write(m,"('Accumulated absolute carbon error (kg) ', es16.8)
                       accumulatedAbsoluteCarbonError*mmol_to_kg_C
            call mpas_log_write(m)
            call mpas_log_write(' ')
            write(m,"('Accumulated relative carbon error =    ', es16.8)
                       accumulatedRelativeCarbonError
            call mpas_log_write(m)
            write(m,"('Accumulated relative carbon error bounds =    ', 
                       relativeCarbonErrorBounds
            call mpas_log_write(m)
            call mpas_log_write(' ')

            if (abs(relativeCarbonErrorPerTimeStep) > relativeCarbonErro
              if (conservationCheck_carbon_failure_abort) then
                call mpas_log_write(  &
                   'WARNING: relative carbon error exceeds bounds ', MPA
              else
                call mpas_log_write(  &
                   'WARNING: relative carbon error exceeds bounds ')
              endif
            endif

            if (abs(accumulatedRelativeCarbonError) > relativeCarbonErro
              if (conservationCheck_carbon_failure_abort) then
                call mpas_log_write(  &
                   'WARNING: accumulated relative carbon error exceeds b
                    MPAS_LOG_CRIT)
              else
                call mpas_log_write(  &
                   'WARNING: accumulated relative carbon error exceeds b
              endif
            endif

         endif
      endif

    end subroutine carbon_conservation

!***********************************************************************
!
!  routine compute_total_energy
!
!> \brief   Compute total energy of sea-ice system
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  Calculate the total energy of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_energy(domain, totalEnergy)

      use ocn_constants, only: &
           rho_sw, &
           cp_sw

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalEnergy

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           statePool, &
           tracersPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      real(kind=RKIND), dimension(:,:), pointer :: &
           layerThickness

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           activeTracers

      real(kind=RKIND) :: &
           energy

      integer, pointer :: &
           nCellsSolve, &
           nVertLevels, &
           indexTemperature

      integer :: &
           iCell, &
           k

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      energy = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",
         call MPAS_pool_get_dimension(block % dimensions, "nVertLevels",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "state", statePool)

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call MPAS_pool_get_array(statePool, "layerThickness", layerThic

         ! temperature
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_dimension(tracersPool, 'index_temperature', 
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr

         do iCell = 1, nCellsSolve

            do k = minLevelCell(iCell), maxLevelCell(iCell)

               energy = energy + &
                    areaCell(iCell) * layerThickness(k,iCell) * & ! cell
                    activeTracers(indexTemperature,k,iCell) * &  ! cell 
                    rho_sw * cp_sw                                ! heat

            enddo ! k

         enddo ! iCell

         block => block % next
      end do

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, energy, totalEnergy)

    end subroutine compute_total_energy

!***********************************************************************
!
!  routine compute_total_mass
!
!> \brief   Compute total mass of sea-ice system
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  Calculate the total mass of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_mass(domain, totalMass)

      use ocn_constants, only: &
           rho_sw

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalMass

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           statePool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      real(kind=RKIND), dimension(:,:), pointer :: &
           layerThickness

      real(kind=RKIND) :: &
           mass

      integer, pointer :: &
           nCellsSolve, &
           nVertLevels

      integer :: &
           iCell, &
           k

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      mass = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",
         call MPAS_pool_get_dimension(block % dimensions, "nVertLevels",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "state", statePool)

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call MPAS_pool_get_array(statePool, "layerThickness", layerThic

         do iCell = 1, nCellsSolve

            do k = minLevelCell(iCell), maxLevelCell(iCell)

               mass = mass + &
                    areaCell(iCell) * layerThickness(k,iCell) * & ! cell
                    rho_sw                                        ! dens

            enddo ! k

         enddo ! iCell

         block => block % next
      end do

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, mass, totalMass)

    end subroutine compute_total_mass

!***********************************************************************
!
!  routine compute_total_salt
!
!> \brief   Compute total salt of sea-ice system
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  Calculate the total salt of the sea-ice system
!
!-----------------------------------------------------------------------

    subroutine compute_total_salt(domain, totalSalt)

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalSalt

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           statePool, &
           tracersPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      real(kind=RKIND), dimension(:,:), pointer :: &
           layerThickness

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           activeTracers

      real(kind=RKIND) :: &
           salt

      integer, pointer :: &
           nCellsSolve, &
           nVertLevels, &
           indexSalinity

      integer :: &
           iCell, &
           k

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      salt = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",
         call MPAS_pool_get_dimension(block % dimensions, "nVertLevels",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "state", statePool)

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call MPAS_pool_get_array(statePool, "layerThickness", layerThic

         ! temperature
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_dimension(tracersPool, 'index_salinity', ind
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr

         do iCell = 1, nCellsSolve

            do k = minLevelCell(iCell), maxLevelCell(iCell)

               salt = salt + &
                    areaCell(iCell) * layerThickness(k,iCell) * & ! cell
                    activeTracers(indexSalinity,k,iCell)! * ! cell tempe
                    !?? ! salt capacity??

            enddo ! k

         enddo ! iCell

         block => block % next
      end do

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, salt, totalSalt)

    end subroutine compute_total_salt

!***********************************************************************
!
!  routine compute_total_carbon
!
!-----------------------------------------------------------------------

    subroutine compute_total_carbon(domain, totalCarbon)

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalCarbon

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           statePool, &
           tracersPool

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      real(kind=RKIND), dimension(:,:), pointer :: &
           layerThickness

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           ecosysTracers

      real(kind=RKIND) :: &
           carbon

      integer, pointer :: &
           nCellsSolve, &
           nVertLevels, &
           indexDIC, &
           indexDOC, &
           indexDOCr, &
           indexZooC, &
           indexSpC, &
           indexDiatC, &
           indexDiazC, &
           indexSpCaCO3

      integer :: &
           iCell, &
           k

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      carbon = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",
         call MPAS_pool_get_dimension(block % dimensions, "nVertLevels",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "state", statePool)

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call MPAS_pool_get_array(statePool, "layerThickness", layerThic

         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_dimension(tracersPool, 'index_DIC', indexDIC
         call mpas_pool_get_dimension(tracersPool, 'index_DOC', indexDOC
         call mpas_pool_get_dimension(tracersPool, 'index_DOCr', indexDO
         call mpas_pool_get_dimension(tracersPool, 'index_zooC', indexZo
         call mpas_pool_get_dimension(tracersPool, 'index_spC', indexSpC
         call mpas_pool_get_dimension(tracersPool, 'index_diatC', indexD
         call mpas_pool_get_dimension(tracersPool, 'index_diazC', indexD
         call mpas_pool_get_dimension(tracersPool, 'index_spCaCO3', inde
         call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTr

         do iCell = 1, nCellsSolve
            do k = minLevelCell(iCell), maxLevelCell(iCell)
               carbon = carbon + &
                    areaCell(iCell) * layerThickness(k,iCell) * ( &
                    ecosysTracers(indexDIC,k,iCell) +             &
                    ecosysTracers(indexDOC,k,iCell) +             &
                    ecosysTracers(indexDOCr,k,iCell) +            &
                    ecosysTracers(indexZooC,k,iCell) +            &
                    ecosysTracers(indexSpC,k,iCell) +             &
                    ecosysTracers(indexDiatC,k,iCell) +           &
                    ecosysTracers(indexDiazC,k,iCell) +           &
                    ecosysTracers(indexSpCaCO3,k,iCell))
            enddo
         enddo
         block => block % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, carbon, totalCarbon)

    end subroutine compute_total_carbon

!***********************************************************************
!
!  routine reset_accumulated_variables
!
!> \brief   Reset the accumulated fluxes
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details This routine resets accumulated fluxes after the
!> conservation calculation has been performed
!
!-----------------------------------------------------------------------

    subroutine reset_accumulated_variables(domain)

      type(domain_type), intent(inout) :: &
           domain

      type(MPAS_pool_type), pointer :: &
           conservationCheckEnergyAMPool, &
           conservationCheckMassAMPool, &
           conservationCheckSaltAMPool, &
           conservationCheckCarbonAMPool

      real(kind=RKIND), pointer :: &
           accumulatedLatentHeatFlux, &
           accumulatedSensibleHeatFlux, &
           accumulatedLongWaveHeatFluxUp, &
           accumulatedLongWaveHeatFluxDown, &
           accumulatedShortWaveHeatFlux, &
           accumulatedSeaIceHeatFlux, &
           accumulatedMeltingSnowHeatFlux, &
           accumulatedMeltingIceRunoffHeatFlux, &
           accumulatedRemovedIceRunoffHeatFlux, &
           accumulatedIcebergHeatFlux, &
           accumulatedFrazilHeatFlux, &
           accumulatedLandIceHeatFlux, &
           accumulatedLandIceFrazilHeatFlux, &
           accumulatedRainTemperatureFlux, &
           accumulatedEvapTemperatureFlux, &
           accumulatedSeaIceTemperatureFlux, &
           accumulatedRiverRunoffTemperatureFlux, &
           accumulatedSubglacialRunoffTemperatureFlux, &
           accumulatedIcebergTemperatureFlux

      real(kind=RKIND), pointer :: &
           accumulatedRainFlux, &
           accumulatedSnowFlux, &
           accumulatedEvaporationFlux, &
           accumulatedSeaIceFlux, &
           accumulatedRiverRunoffFlux, &
           accumulatedSubglacialRunoffFlux, &
           accumulatedIceRunoffFlux, &
           accumulatedRemovedRiverRunoffFlux, &
           accumulatedRemovedIceRunoffFlux, &
           accumulatedIcebergFlux, &
           accumulatedFrazilFlux, &
           accumulatedLandIceFlux, &
           accumulatedLandIceFrazilFlux

      real(kind=RKIND), pointer :: &
           accumulatedSeaIceSalinityFlux, &
           accumulatedFrazilSalinityFlux, &
           accumulatedSubglacialRunoffSalinityFlux

      real(kind=RKIND), pointer :: &
           accumulatedCarbonSourceSink, &
           accumulatedCarbonSedimentFlux, &
           accumulatedCarbonSurfaceFlux, &
           accumulatedCarbonTend, &
           accumulatedCO2gasFlux, &
           accumulatedIceOceanOrganicCarbonFlux, &
           accumulatedIceOceanInorganicCarbonFlux

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat

      accumulatedFluxCounter = 0
      accumulatedLatentHeatFlux                = 0.0_RKIND
      accumulatedSensibleHeatFlux              = 0.0_RKIND
      accumulatedLongWaveHeatFluxUp            = 0.0_RKIND
      accumulatedLongWaveHeatFluxDown          = 0.0_RKIND
      accumulatedSeaIceHeatFlux                = 0.0_RKIND
      accumulatedShortWaveHeatFlux             = 0.0_RKIND
      accumulatedMeltingSnowHeatFlux           = 0.0_RKIND
      accumulatedMeltingIceRunoffHeatFlux      = 0.0_RKIND
      accumulatedIcebergHeatFlux               = 0.0_RKIND
      accumulatedFrazilHeatFlux                = 0.0_RKIND
      accumulatedLandIceHeatFlux               = 0.0_RKIND
      accumulatedRainTemperatureFlux           = 0.0_RKIND
      accumulatedEvapTemperatureFlux           = 0.0_RKIND
      accumulatedSeaIceTemperatureFlux         = 0.0_RKIND
      accumulatedRiverRunoffTemperatureFlux    = 0.0_RKIND
      if (trim(config_subglacial_runoff_mode) == 'data') then
        accumulatedSubglacialRunoffTemperatureFlux = 0.0_RKIND
      end if
      accumulatedIcebergTemperatureFlux        = 0.0_RKIND
      accumulatedLandIceFrazilHeatFlux         = 0.0_RKIND
      accumulatedRemovedIceRunoffHeatFlux      = 0.0_RKIND

      ! mass
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate
       call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulate

       accumulatedRainFlux               = 0.0_RKIND
       accumulatedSnowFlux               = 0.0_RKIND
       accumulatedEvaporationFlux        = 0.0_RKIND
       accumulatedSeaIceFlux             = 0.0_RKIND
       accumulatedRiverRunoffFlux        = 0.0_RKIND
       if (trim(config_subglacial_runoff_mode) == 'data') then
          accumulatedSubglacialRunoffFlux   = 0.0_RKIND
       end if
       accumulatedIceRunoffFlux          = 0.0_RKIND
       accumulatedRemovedRiverRunoffFlux = 0.0_RKIND
       accumulatedRemovedIceRunoffFlux   = 0.0_RKIND
       accumulatedIcebergFlux            = 0.0_RKIND
       accumulatedFrazilFlux             = 0.0_RKIND
       accumulatedLandIceFlux            = 0.0_RKIND
       accumulatedLandIceFrazilFlux      = 0.0_RKIND

      ! salt
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated

      accumulatedSeaIceSalinityFlux = 0.0_RKIND
      accumulatedFrazilSalinityFlux = 0.0_RKIND
      if (trim(config_subglacial_runoff_mode) == 'data') then
          accumulatedSubglacialRunoffSalinityFlux = 0.0_RKIND
      end if

      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSourceSink)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSedimentFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonSurfaceFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCarbonTend)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedCO2gasFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedIceOceanOrganicCarbonFlux)
      call MPAS_pool_get_array(conservationCheckCarbonAMPool, "accumulat
                               accumulatedIceOceanInorganicCarbonFlux)

      accumulatedCarbonSourceSink = 0.0_RKIND
      accumulatedCarbonSedimentFlux = 0.0_RKIND
      accumulatedCarbonSurfaceFlux = 0.0_RKIND
      accumulatedCarbonTend = 0.0_RKIND
      accumulatedCO2gasFlux = 0.0_RKIND
      accumulatedIceOceanOrganicCarbonFlux = 0.0_RKIND
      accumulatedIceOceanInorganicCarbonFlux = 0.0_RKIND

    end subroutine reset_accumulated_variables

!***********************************************************************
!
!  routine ocn_restart_conservation_check
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_conservation_check(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

      if ( trim(config_land_ice_flux_mode) == 'active' .or. &
           trim(config_land_ice_flux_mode) == 'data' ) then
         landIceFreshwaterFluxesOn = .true.
      end if

   end subroutine ocn_restart_conservation_check!}}}

!***********************************************************************
!
!  routine ocn_finalize_conservation_check
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Mark Petersen, Adrian K. Turner
!> \date    August 2021
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_conservation_check(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

   end subroutine ocn_finalize_conservation_check!}}}

!-----------------------------------------------------------------------

end module ocn_conservation_check

! vim: foldmethod=marker

