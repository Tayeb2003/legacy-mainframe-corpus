! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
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
           conservationCheckSaltAMPool

      integer, pointer :: &
           performConservationPrecompute

      real(kind=RKIND), pointer :: &
           initialEnergy, &
           initialMass, &
           initialSalt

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
           performConservationPrecompute

      type(MPAS_Time_type) :: &
           currentTime

      character(len=strKIND) :: &
           timeStr

      err = 0

      call MPAS_pool_get_config(domain % blocklist % configs, "config_AM
                                                               config_AM

      if (config_AM_conservationCheck_write_to_logfile .and. &
          MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser
         call mpas_log_write('==========================================
         currentTime = MPAS_get_clock_time(domain % clock, MPAS_NOW, ier
         call MPAS_get_time(currentTime, dateTimeString=timeStr, ierr=ie
         call mpas_log_write(' Conservation checks: '//trim(timeStr))
      endif

      ! energy conservation check
      call energy_conservation(domain, err)

      ! mass conservation check
      call mass_conservation(domain, err)

      ! salt conservation check
      call salt_conservation(domain, err)

      if (config_AM_conservationCheck_write_to_logfile .and. &
         MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conserv
         call mpas_log_write('==========================================

         ! set precompute to happen next timestep
         call MPAS_pool_get_subpool(domain % blocklist % structs, "conse
         call MPAS_pool_get_array(conservationCheckAMPool, "performConse
         performConservationPrecompute = 1

      endif

   end subroutine seaice_compute_conservation_check!}}}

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

      use ice_constants_colpkg, only: &
           Lfresh, &
           Lvap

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
           accumulatedSurfaceHeatFlux, &
           accumulatedOceanHeatFlux, &
           accumulatedFreezingPotential, &
           accumulatedSnowfallHeat, &
           accumulatedLatentHeat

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

      real(kind=RKIND), pointer :: &
           dt

      logical, pointer :: &
           config_calc_surface_temperature, &
           config_AM_conservationCheck_write_to_logfile

      integer, pointer :: &
           nCellsSolve

      integer :: &
           iCell, &
           ierr

      integer, parameter :: &
           nSums = 5

      character(len=17) :: &
           formatString

      err = 0

      call MPAS_pool_get_config(domain % blocklist % configs, "config_dt
      call MPAS_pool_get_config(domain % blocklist % configs, "config_AM
                                                               config_AM

      !-------------------------------------------------------------
      ! Net heat flux to ice
      !-------------------------------------------------------------

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_config(block % configs, "config_calc_surface

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "tracers_aggregate"
         call MPAS_pool_get_subpool(block % structs, "icestate", icestat
         call MPAS_pool_get_subpool(block % structs, "shortwave", shortw
         call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", oce
         call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", atm
         call MPAS_pool_get_subpool(block % structs, "atmos_coupling", a
         call MPAS_pool_get_subpool(block % structs, "diagnostics", diag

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

         ! surface heat flux
         if (config_calc_surface_temperature) then

            do iCell = 1, nCellsSolve

               sumArray(1) = sumArray(1) + &
                    (absorbedShortwaveFlux(iCell) - oceanShortwaveFlux(i
                     sensibleHeatFlux(iCell) + longwaveUp(iCell)) * iceA
                    longwaveDown(iCell) * iceAreaCellInitial(iCell) * ar

            enddo ! iCell

         else

            do iCell = 1, nCellsSolve

               sumArray(1) = sumArray(1) + &
                    (surfaceHeatFlux(iCell) - latentHeatFlux(iCell)) * i

            enddo ! iCell

         endif

         do iCell = 1, nCellsSolve

            ! ocean heat flux
            sumArray(2) = sumArray(2) + oceanHeatFluxArea(iCell) * areaC

            ! freezing potential
            sumArray(3) = sumArray(3) + max(0.0_RKIND, freezingMeltingPo

            ! snowfall heat input
            sumArray(4) = sumArray(4) - snowfallRate(iCell) * iceAreaCel

            ! latent heat
            sumArray(5) = sumArray(5) + evaporativeWaterFlux(iCell) * ic

         enddo ! iCell

         block => block % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat

      accumulatedSurfaceHeatFlux   = accumulatedSurfaceHeatFlux   + sumA
      accumulatedOceanHeatFlux     = accumulatedOceanHeatFlux     + sumA
      accumulatedFreezingPotential = accumulatedFreezingPotential + sumA
      accumulatedSnowfallHeat      = accumulatedSnowfallHeat      + sumA
      accumulatedLatentHeat        = accumulatedLatentHeat        + sumA

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Energy conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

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
               accumulatedSurfaceHeatFlux &
             + accumulatedSnowfallHeat &
             + accumulatedLatentHeat &
             - accumulatedOceanHeatFlux &
             - accumulatedFreezingPotential

         ! compute the final energy error
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "absolu
         call MPAS_pool_get_array(conservationCheckEnergyAMPool, "relati

         absoluteEnergyError = netEnergyFlux * dt - energyChange
         relativeEnergyError = absoluteEnergyError / (finalEnergy - 1.0_

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            formatString = "(a32,2x,1pe24.17)"

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Energy conservation check')
            call mpas_log_write(' ')
            call mpas_log_write(' Initial energy           (J) = $r', re
            call mpas_log_write(' Final energy             (J) = $r', re
            call mpas_log_write(' Energy change            (J) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Surface heat flux        (W) = $r', re
            call mpas_log_write(' Ocean heat flux          (W) = $r', re
            call mpas_log_write(' Freezing heat flux       (W) = $r', re
            call mpas_log_write(' Snowfall heat flux       (W) = $r', re
            call mpas_log_write(' Latent heat flux         (W) = $r', re
            call mpas_log_write(' Net energy flux          (W) = $r', re
            call mpas_log_write(' Net energy flux          (J) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute energy error    (J) = $r', re
            call mpas_log_write(' Absolute energy error    (W) = $r', re
            call mpas_log_write(' Relative energy error        = $r', re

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

      use ice_constants_colpkg, only: &
           rhoi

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
           accumulatedRainfallRate, &
           accumulatedSnowfallRate, &
           accumulatedEvaporation, &
           accumulatedFreshWater, &
           accumulatedFrazilWater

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

      real(kind=RKIND), pointer :: &
           dt

      logical, pointer :: &
           config_update_ocean_fluxes, &
           config_AM_conservationCheck_write_to_logfile

      character(len=strKIND), pointer :: &
           config_thermodynamics_type

      integer, pointer :: &
           nCellsSolve

      integer :: &
           iCell, &
           ierr

      integer, parameter :: &
           nSums = 5

      character(len=17) :: &
           formatString

      err = 0

      call MPAS_pool_get_config(domain % blocklist % configs, "config_dt
      call MPAS_pool_get_config(domain % blocklist % configs, "config_AM
                                                               config_AM

      !-------------------------------------------------------------
      ! Net mass flux to ice
      !-------------------------------------------------------------

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_config(block % configs, "config_update_ocean
         call MPAS_pool_get_config(block % configs, "config_thermodynami

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "tracers_aggregate"
         call MPAS_pool_get_subpool(block % structs, "icestate", icestat
         call MPAS_pool_get_subpool(block % structs, "atmos_coupling", a
         call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", atm
         call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", oce
         call MPAS_pool_get_subpool(block % structs, "melt_growth_rates"

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", i
         call MPAS_pool_get_array(icestatePool, "iceAreaCellInitial", ic
         call MPAS_pool_get_array(atmosCouplingPool, "rainfallRate", rai
         call MPAS_pool_get_array(atmosCouplingPool, "snowfallRate", sno
         call MPAS_pool_get_array(atmosFluxesPool, "evaporativeWaterFlux
         call MPAS_pool_get_array(oceanFluxesPool, "oceanFreshWaterFluxA
         call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation"

         do iCell = 1, nCellsSolve

            ! rainfall
            sumArray(1) = sumArray(1) + &
                 rainfallRate(iCell) * iceAreaCellInitial(iCell) * areaC

            ! snowfall
            sumArray(2) = sumArray(2) + &
                 snowfallRate(iCell) * iceAreaCellInitial(iCell) * areaC

            ! evaporation
            sumArray(3) = sumArray(3) + &
                 evaporativeWaterFlux(iCell) * iceAreaCell(iCell) * area

            ! fresh water flux to ocean
            sumArray(4) = sumArray(4) + &
                 oceanFreshWaterFluxArea(iCell) * areaCell(iCell)

         enddo ! iCell

         if (config_update_ocean_fluxes .and. trim(config_thermodynamics

            do iCell = 1, nCellsSolve

               ! frazil ice
               sumArray(5) = sumArray(5) + &
                    (frazilFormation(iCell) * areaCell(iCell) * rhoi) / 

            enddo ! iCell

         endif

         block => block % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated

      accumulatedRainfallRate = accumulatedRainfallRate + sumArrayOut(1)
      accumulatedSnowfallRate = accumulatedSnowfallRate + sumArrayOut(2)
      accumulatedEvaporation  = accumulatedEvaporation  + sumArrayOut(3)
      accumulatedFreshWater   = accumulatedFreshWater   + sumArrayOut(4)
      accumulatedFrazilWater  = accumulatedFrazilWater  + sumArrayOut(5)

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Mass conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

         ! get initial mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "initialM

         ! get final mass
         call MPAS_pool_get_array(conservationCheckMassAMPool, "finalMas
         call compute_total_mass(domain, finalMass)

         ! compute the energy change
         call MPAS_pool_get_array(conservationCheckMassAMPool, "massChan
         massChange = finalMass - initialMass

         ! calculate the final net energy flux to the ice
         call MPAS_pool_get_array(conservationCheckMassAMPool, "netMassF

         netMassFlux = &
                accumulatedRainfallRate &
              + accumulatedSnowfallRate &
              + accumulatedEvaporation &
              - accumulatedFreshWater &
              + accumulatedFrazilWater

         ! compute the final energy error
         call MPAS_pool_get_array(conservationCheckMassAMPool, "absolute
         call MPAS_pool_get_array(conservationCheckMassAMPool, "relative

         absoluteMassError = netMassFlux * dt - massChange
         relativeMassError = absoluteMassError / (finalmass + 1.0_RKIND)

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            formatString = "(a32,2x,1pe24.17)"

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Mass conservation check')
            call mpas_log_write(' ')
            call mpas_log_write(' Initial mass            (kg) = $r', re
            call mpas_log_write(' Final mass              (kg) = $r', re
            call mpas_log_write(' Mass change             (kg) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Rainfall mass flux    (kg/s) = $r', re
            call mpas_log_write(' Snowfall mass flux    (kg/s) = $r', re
            call mpas_log_write(' Evaporative mass flux (kg/s) = $r', re
            call mpas_log_write(' Fresh water mass flux (kg/s) = $r', re
            call mpas_log_write(' Frazil water flux     (kg/s) = $r', re
            call mpas_log_write(' Net mass flux         (kg/s) = $r', re
            call mpas_log_write(' Net mass flux           (kg) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute mass error     (kg) = $r', re
            call mpas_log_write(' Absolute mass error   (kg/s) = $r', re
            call mpas_log_write(' Relative mass error          = $r', re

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

      use ice_constants_colpkg, only: &
           rhoi, &
           ice_ref_salinity

      type (domain_type), intent(inout) :: &
           domain

      integer, intent(out) :: &
           err !< Output: error flag

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           conservationCheckSaltAMPool

      real(kind=RKIND), pointer :: &
           initialSalt, &
           finalSalt, &
           saltChange, &
           netSaltFlux, &
           absoluteSaltError, &
           relativeSaltError

      real(kind=RKIND), pointer :: &
           accumulatedOceanSaltFlux, &
           accumulatedFrazilSaltFlux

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

      real(kind=RKIND), pointer :: &
           dt

      logical, pointer :: &
           config_update_ocean_fluxes, &
           config_AM_conservationCheck_write_to_logfile

      character(len=strKIND), pointer :: &
           config_thermodynamics_type

      integer, pointer :: &
           nCellsSolve

      integer :: &
           iCell, &
           ierr

      integer, parameter :: &
           nSums = 2

      character(len=17) :: &
           formatString

      err = 0

      call MPAS_pool_get_config(domain % blocklist % configs, "config_dt
      call MPAS_pool_get_config(domain % blocklist % configs, "config_AM
                                                               config_AM

      !-------------------------------------------------------------
      ! Net salt flux to ice
      !-------------------------------------------------------------

      allocate(sumArray(nSums))
      allocate(sumArrayOut(nSums))

      sumArray = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_config(block % configs, "config_update_ocean
         call MPAS_pool_get_config(block % configs, "config_thermodynami

         call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve",

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", oce
         call MPAS_pool_get_subpool(block % structs, "melt_growth_rates"

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(oceanFluxesPool, "oceanSaltFluxArea", 
         call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation"

         do iCell = 1, nCellsSolve

            ! salt flux to ocean
            sumArray(1) = sumArray(1) + &
                 oceanSaltFluxArea(iCell) * areaCell(iCell)

         enddo ! iCell

         if (config_update_ocean_fluxes .and. trim(config_thermodynamics

            do iCell = 1, nCellsSolve

               ! frazil ice
               sumArray(2) = sumArray(2) + &
                    (frazilFormation(iCell) * areaCell(iCell) * rhoi * i

            enddo ! iCell

         endif

         block => block % next
      enddo

      ! perform the sums over processors
      call MPAS_dmpar_sum_real_array(domain % dminfo, nSums, sumArray, s

      ! accumulate fluxes
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated

      accumulatedOceanSaltFlux  = accumulatedOceanSaltFlux  + sumArrayOu
      accumulatedFrazilSaltFlux = accumulatedFrazilSaltFlux + sumArrayOu

      ! cleanup
      deallocate(sumArray)
      deallocate(sumArrayOut)

      !-------------------------------------------------------------
      ! Salt conservation error
      !-------------------------------------------------------------

      if (MPAS_stream_mgr_ringing_alarms(domain % streamManager, "conser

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

         netSaltFlux = &
              - accumulatedOceanSaltFlux &
              + accumulatedFrazilSaltFlux

         ! compute the final salt error
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "absolute
         call MPAS_pool_get_array(conservationCheckSaltAMPool, "relative

         absoluteSaltError = netSaltFlux * dt - saltChange
         relativeSaltError = absoluteSaltError / (finalSalt - 1.0_RKIND)

         !-------------------------------------------------------------
         ! Output to log file
         !-------------------------------------------------------------

         if (config_AM_conservationCheck_write_to_logfile) then

            formatString = "(a32,2x,1pe24.17)"

            call mpas_log_write('---------------------------------------
            call mpas_log_write(' Salt conservation check')
            call mpas_log_write(' ')
            call mpas_log_write(' Initial salt            (kg) = $r', re
            call mpas_log_write(' Final salt              (kg) = $r', re
            call mpas_log_write(' Salt change             (kg) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Ocean salt flux       (kg/s) = $r', re
            call mpas_log_write(' Frazil salt flux      (kg/s) = $r', re
            call mpas_log_write(' Net salt flux         (kg/s) = $r', re
            call mpas_log_write(' Net salt flux           (kg) = $r', re
            call mpas_log_write(' ')
            call mpas_log_write(' Absolute mass error     (kg) = $r', re
            call mpas_log_write(' Absolute mass error   (kg/s) = $r', re
            call mpas_log_write(' Relative salt error          = $r', re

         endif

      endif

    end subroutine salt_conservation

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

    subroutine compute_total_energy(domain, totalEnergy)

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalEnergy

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersPool

      integer, pointer :: &
           nCellsSolve, &
           nCategories, &
           nIceLayers, &
           nSnowLayers

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceEnthalpy, &
           snowEnthalpy, &
           iceVolumeCategory, &
           snowVolumeCategory

      real(kind=RKIND) :: &
           nIceLayersInverse, &
           nSnowLayersInverse

      integer :: &
           iCell, &
           iCategory, &
           iIceLayer, &
           iSnowLayer

      real(kind=RKIND) :: &
           energy

      energy = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "tracers", tracersP

         call MPAS_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call MPAS_pool_get_dimension(block % dimensions, 'nCategories',
         call MPAS_pool_get_dimension(block % dimensions, 'nIceLayers', 
         call MPAS_pool_get_dimension(block % dimensions, 'nSnowLayers',

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersPool, "iceEnthalpy", iceEnthalp
         call MPAS_pool_get_array(tracersPool, "snowEnthalpy", snowEntha
         call MPAS_pool_get_array(tracersPool, "iceVolumeCategory", iceV
         call MPAS_pool_get_array(tracersPool, "snowVolumeCategory", sno

         nIceLayersInverse  = 1.0_RKIND / real(nIceLayers,RKIND)
         nSnowLayersInverse = 1.0_RKIND / real(nSnowLayers,RKIND)

         do iCell = 1, nCellsSolve
            do iCategory = 1, nCategories

               do iIceLayer = 1, nIceLayers

                  energy = energy + &
                       iceEnthalpy(iIceLayer,iCategory,iCell) * &
                       iceVolumeCategory(1,iCategory,iCell) * &
                       nIceLayersInverse * &
                       areaCell(iCell)

               enddo ! iIceLayer

               do iSnowLayer = 1, nSnowLayers

                  energy = energy + &
                       snowEnthalpy(iSnowLayer,iCategory,iCell) * &
                       snowVolumeCategory(1,iCategory,iCell) * &
                       nSnowLayersInverse * &
                       areaCell(iCell)

               enddo ! iIceLayer

            enddo ! iCategory
         enddo ! iCell

         block => block % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, energy, totalEnergy)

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

    subroutine compute_total_mass(domain, totalMass)

      use ice_constants_colpkg, only: &
           rhoi, &
           rhos

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalMass

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersPool, &
           tracersAggregatePool

      integer, pointer :: &
           nCellsSolve, &
           nCategories

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceVolumeCell, &
           snowVolumeCell

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceAreaCategory, &
           iceVolumeCategory, &
           snowVolumeCategory, &
           levelIceArea, &
           levelIceVolume

      logical, pointer :: &
           config_use_topo_meltponds

      integer :: &
           iCell, &
           iCategory

      real(kind=RKIND) :: &
           mass

      mass = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_config(block % configs, "config_use_topo_mel

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "tracers", tracersP
         call MPAS_pool_get_subpool(block % structs, "tracers_aggregate"

         call MPAS_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call MPAS_pool_get_dimension(block % dimensions, 'nCategories',

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell",
         call MPAS_pool_get_array(tracersAggregatePool, "snowVolumeCell"
         call MPAS_pool_get_array(tracersPool, "iceAreaCategory", iceAre
         call MPAS_pool_get_array(tracersPool, "levelIceArea", levelIceA
         call MPAS_pool_get_array(tracersPool, "levelIceVolume", levelIc

         do iCell = 1, nCellsSolve

            ! ice and snow mass
            mass = mass + &
                 (iceVolumeCell(iCell)  * rhoi + &
                  snowVolumeCell(iCell) * rhos) * areaCell(iCell)

         enddo ! iCell

         if (config_use_topo_meltponds) then

            do iCell = 1, nCellsSolve

               do iCategory = 1, nCategories

                  ! pond mass
                  mass = mass + &
                       iceAreaCategory(1,icategory,iCell) * levelIceArea
                       levelIceVolume(1,icategory,iCell)  * areaCell(iCe

               enddo ! iCategory

            enddo ! iCell

         endif

         block => block % next
      enddo

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, mass, totalMass)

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

    subroutine compute_total_salt(domain, totalSalt)

      use ice_constants_colpkg, only: &
           ice_ref_salinity, &
           rhoi, &
           rhos

      type (domain_type), intent(inout) :: &
           domain

      real(kind=RKIND), intent(out) :: &
           totalSalt

      type(block_type), pointer :: &
           block

      type(MPAS_pool_type), pointer :: &
           meshPool, &
           tracersAggregatePool

      integer, pointer :: &
           nCellsSolve

      real(kind=RKIND), dimension(:), pointer :: &
           areaCell, &
           iceVolumeCell

      real(kind=RKIND), dimension(:,:,:), pointer :: &
           iceVolumeCategory

      integer :: &
           iCell, &
           iCategory

      real(kind=RKIND) :: &
           salt

      salt = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

         call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
         call MPAS_pool_get_subpool(block % structs, "tracers_aggregate"

         call MPAS_pool_get_dimension(block % dimensions, 'nCellsSolve',

         call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
         call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell",

         do iCell = 1, nCellsSolve

            ! ice and snow mass
            salt = salt + &
                 iceVolumeCell(iCell) * areaCell(iCell)

         enddo ! iCell

         block => block % next
      enddo

      salt = salt * rhoi * ice_ref_salinity * 0.001_RKIND

      ! sum across processors
      call MPAS_dmpar_sum_real(domain % dminfo, salt, totalSalt)

    end subroutine compute_total_salt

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
           conservationCheckEnergyAMPool, &
           conservationCheckMassAMPool, &
           conservationCheckSaltAMPool

      real(kind=RKIND), pointer :: &
           accumulatedSurfaceHeatFlux, &
           accumulatedOceanHeatFlux, &
           accumulatedFreezingPotential, &
           accumulatedSnowfallHeat, &
           accumulatedLatentHeat, &
           accumulatedRainfallRate, &
           accumulatedSnowfallRate, &
           accumulatedEvaporation, &
           accumulatedFreshWater, &
           accumulatedFrazilWater, &
           accumulatedOceanSaltFlux, &
           accumulatedFrazilSaltFlux

      ! heat
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat
      call MPAS_pool_get_array(conservationCheckEnergyAMPool, "accumulat

      accumulatedSurfaceHeatFlux   = 0.0_RKIND
      accumulatedOceanHeatFlux     = 0.0_RKIND
      accumulatedFreezingPotential = 0.0_RKIND
      accumulatedSnowfallHeat      = 0.0_RKIND
      accumulatedLatentHeat        = 0.0_RKIND

      ! mass
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckMassAMPool, "accumulated

      accumulatedRainfallRate = 0.0_RKIND
      accumulatedSnowfallRate = 0.0_RKIND
      accumulatedEvaporation  = 0.0_RKIND
      accumulatedFreshWater   = 0.0_RKIND
      accumulatedFrazilWater  = 0.0_RKIND

      ! salt
      call MPAS_pool_get_subpool(domain % blocklist % structs, "conserva

      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated
      call MPAS_pool_get_array(conservationCheckSaltAMPool, "accumulated

      accumulatedOceanSaltFlux  = 0.0_RKIND
      accumulatedFrazilSaltFlux = 0.0_RKIND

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

!-----------------------------------------------------------------------

end module seaice_conservation_check

! vim: foldmethod=marker
