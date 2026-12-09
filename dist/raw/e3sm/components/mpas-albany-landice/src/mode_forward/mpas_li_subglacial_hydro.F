! Copyright (c) 2016-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_SGH_driver
!
!> \brief MPAS land ice SGH primary routines
!> \author Matt Hoffman
!> \date   27 June 2016
!> \details
!>  This module contains the main driver routines for
!>  for subglacial hydro.
!
!-----------------------------------------------------------------------

module li_subglacial_hydro

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_timer
   use mpas_log

   use li_setup
   use li_constants
   use li_mask

   implicit none
   private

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

   public :: li_SGH_init, &
             li_SGH_solve, &
             li_SGH_finalize

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------
   ! Minimum gradMagPhiBaseEdge and gradMagPhiEdge allowed before all de
   real(kind=RKIND), parameter :: SMALL_GRADPHI = 1.0e-6_RKIND

   !Minimum outflowing hydropotential slope applied at grounding line
   real(kind=RKIND), parameter :: MIN_PHISLOPE_GL = 1e-10_RKIND

!***********************************************************************
   contains


!***********************************************************************
!
!  routine li_SGH_init
!
!> \brief   Initialize SGH
!> \author  Matt Hoffman
!> \date    27 June 2016
!> \details
!>  This routine initializes the subglacial hydro model
!-----------------------------------------------------------------------
   subroutine li_SGH_init(domain, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      logical, pointer :: config_SGH
      logical, pointer :: config_ocean_connection_N
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: tillWaterThickness
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: iceThicknessHydro
      real (kind=RKIND), dimension(:), pointer :: hydropotential
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: tillMax
      real (kind=RKIND), pointer :: rhoi, rhoo
      logical, pointer :: config_do_restart
      real (kind=RKIND), pointer :: config_sea_level
      integer, pointer :: config_num_halos
      integer, pointer :: nCells
      integer :: iCell
      integer :: err_tmp


      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      if (.not. config_SGH) then
         call mpas_pool_get_config(liConfigs, 'config_ocean_connection_N
         if (config_ocean_connection_N) then
            call ocean_connection_N(domain)
         endif
         ! If SGH is not active, skip everything
         return
      endif


      call mpas_timer_start("hydro init")

      call mpas_log_write('Beginning subglacial hydro init.')

      ! Check number of halos
      call mpas_pool_get_config(liConfigs, 'config_num_halos', config_nu
      if (config_num_halos < 1) then
         call mpas_log_write("Subglacial hydrology requires config_num_h
         err = ior(err, 1)
      endif

      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_d
      call mpas_pool_get_config(liConfigs, 'config_SGH_till_max', tillMa
      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit

         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)

         if (.not. config_do_restart) then
            ! On cold start, set initial timestep to a small value.
            ! On a restart we will use the value from the last subcycle 
            ! master timestep to make restarts BFB.
            ! Note the value here is only used for the first update of t
            ! the sheet and channel models calculate the adaptive timest
            ! available for the till model as the code is currently orga
            ! TODO: Move till update until after adaptive timestep has b
            deltatSGH = 1.0e-4_RKIND ! in seconds
         endif

         ! Mask needs to be initialized for pressure calcs to be correct
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         call calc_hydro_mask(domain)

         ! remove invalid values - not necessary on restart, but shouldn
         call mpas_pool_get_array(hydroPool, 'waterThickness', waterThic
         waterThickness = max(0.0_RKIND, waterThickness)

         call mpas_pool_get_array(hydroPool, 'tillWaterThickness', tillW
         tillWaterThickness = max(0.0_RKIND, tillWaterThickness)
         tillWaterThickness = min(tillMax, tillWaterThickness)

         call calc_iceThicknessHydro(block, err_tmp) !adjust ice thickne
         err = ior(err,err_tmp)
         block => block % next
      end do

      !update halo for iceThicknessHydro
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'iceThicknessHydro')
      call mpas_timer_stop("halo updates")
      
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr

         call mpas_pool_get_dimension(hydroPool, 'nCells', nCells)
         call mpas_pool_get_array(hydroPool, 'waterPressure', waterPress
         call mpas_pool_get_array(hydroPool, 'hydropotential', hydropote
         call mpas_pool_get_array(hydroPool, 'iceThicknessHydro', iceThi
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         
         waterPressure = max(0.0_RKIND, waterPressure)
         do iCell = 1, nCells
            if (li_mask_is_grounded_ice(cellMask(iCell))) then
               waterPressure(iCell) = min(waterPressure(iCell), rhoi * g
            else
               ! set pressure and hydropotential correctly on ice-free l
               if (bedTopography(iCell) > config_sea_level) then
                  waterPressure(iCell) = 0.0_RKIND
                  hydropotential(iCell) = rho_water * gravity * bedTopog
               else
                  waterPressure(iCell) = gravity * rhoo * (config_sea_le
                  hydropotential(iCell) = 0.0_RKIND
               endif
            endif
         enddo
        
         ! Initialize diagnostic pressure variables
         call calc_pressure_diag_vars(block, err_tmp)
         err = ior(err, err_tmp)

         !smooth water pressure for calculation of waterPressureSlopeNor
         call calc_waterPressureSmooth(block, err_tmp) 
         err = ior(err,err_tmp)

         block => block % next
      end do

      !updates halos for waterPressureSmooth
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'waterPressureSmooth')
      call mpas_timer_stop("halo updates")
     
      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_SGH_init.", M
      endif

      call mpas_timer_stop("hydro init")

   !--------------------------------------------------------------------
   end subroutine li_SGH_init



!***********************************************************************
!
!  routine li_SGH_solve
!
!> \brief   Solve and update SGH for current time step
!> \author  Matt Hoffman
!> \date    27 June 2016
!> \details
!>  This routine solves and updates the subglacial hydro model
!>  for the current ISM time step.
!-----------------------------------------------------------------------
   subroutine li_SGH_solve(domain, err)
      use mpas_vector_reconstruction
      use li_diagnostic_vars

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      logical, pointer :: config_SGH
      logical, pointer :: config_ocean_connection_N
      logical, pointer :: config_SGH_chnl_active
      character (len=StrKIND), pointer :: config_SGH_basal_melt
      character (len=StrKIND), pointer :: config_SGH_flowA_source
      real(kind=RKIND), pointer :: config_SGH_flowA_value
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: velocityPool
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:,:), pointer :: temperature, flowPar
      real (kind=RKIND), dimension(:), pointer :: flowAHydro
      real (kind=RKIND), dimension(:), pointer :: Wtill, WtillOld
      real (kind=RKIND), dimension(:), pointer :: basalMeltInput
      real (kind=RKIND), dimension(:), pointer :: groundedBasalMassBal
      real (kind=RKIND), dimension(:), pointer :: basalHeatFlux
      real (kind=RKIND), dimension(:), pointer :: basalFrictionFlux
      real (kind=RKIND), dimension(:), pointer :: externalWaterInput
      real (kind=RKIND), dimension(:), pointer :: divergence
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: waterThicknessOld
      real (kind=RKIND), dimension(:), pointer :: waterThicknessTendency
      real (kind=RKIND), dimension(:), pointer :: divergenceChannel
      real (kind=RKIND), dimension(:), pointer :: channelAreaChangeCell
      real (kind=RKIND), dimension(:), pointer :: channelMeltInputCell
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), pointer :: waterVelocity
      real (kind=RKIND), dimension(:), pointer :: waterVelocityCellX
      real (kind=RKIND), dimension(:), pointer :: waterVelocityCellY
      real (kind=RKIND), dimension(:), pointer :: effectivePressureSGH
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), allocatable :: cellJunk
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: edgeSignOnCell
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), pointer :: masterDeltat
      real (kind=RKIND), pointer :: Cd
      real (kind=RKIND), pointer :: tillMax
      integer, pointer :: nCellsSolve
      integer, pointer :: nCells
      integer, pointer :: nVertLevels
      integer :: iCell, iEdge, iEdgeOnCell
      real (kind=RKIND) :: timeLeft ! subcycling time remaining until ma
      real (kind=RKIND) :: deltatSGHaccumulated
      integer :: numSubCycles ! number of subcycles
      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      if (.not. config_SGH) then
         call mpas_pool_get_config(liConfigs, 'config_ocean_connection_N
         if (config_ocean_connection_N) then
            call ocean_connection_N(domain)
         endif
         ! If SGH is not active, skip everything
         return
      endif

      call calc_hydro_mask(domain)

      call mpas_log_write('Beginning subglacial hydro solve.')
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_active', con
      call mpas_pool_get_config(liConfigs, 'config_SGH_till_drainage', C
      call mpas_pool_get_config(liConfigs, 'config_SGH_till_max', tillMa
      call mpas_pool_get_config(liConfigs, 'config_SGH_basal_melt', conf
      call mpas_pool_get_config(liConfigs, 'config_SGH_flowA_source', co

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)

         call calc_iceThicknessHydro(block, err_tmp)
         err = ior(err, err_tmp)

         call mpas_pool_get_array(hydroPool, 'flowAHydro', flowAHydro)
         if (trim(config_SGH_flowA_source) == 'constant') then
            call mpas_pool_get_config(liConfigs, 'config_SGH_flowA_value
            flowAHydro(:) = config_SGH_flowA_value
         elseif (trim(config_SGH_flowA_source) == 'data') then
            ! do nothing - use value already in flowAHydro
         elseif (trim(config_SGH_flowA_source) == 'flowParamA') then
            call mpas_pool_get_array(thermalPool, 'temperature', tempera
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            call mpas_pool_get_array(velocityPool, 'flowParamA', flowPar
            call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertL
            call li_calculate_flowParamA(meshPool, temperature, thicknes
            err = ior(err, err_tmp)
            flowAHydro(:) = flowParamA(nVertLevels, :)
         else
            err = ior(err, 1)
            call mpas_log_write("Unknown value for 'config_SGH_flowA_sou
         endif

         block => block % next
      end do

      !update halo for iceThicknessHydro
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'iceThicknessHydro')
      call mpas_timer_stop("halo updates")

      ! initialize while loop
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_array(meshPool, 'deltat', masterDeltat)
      timeLeft = masterDeltat  ! in seconds
      numSubCycles = 0

      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_array(hydroPool, 'effectivePressure', effect
         effectivePressure = 0.0_RKIND
         deltatSGHaccumulated = 0.0_RKIND

         block => block % next
      end do

      ! =============
      ! Calculate time-varying forcing, as needed
      ! =============
      block => domain % blocklist
      do while (associated(block))

         ! Decide where the basal melt input comes from
         ! Either prescribed, from the temperature model, or calculated 
         if (trim(config_SGH_basal_melt) == 'file') then
             ! do nothing
         elseif (trim(config_SGH_basal_melt) == 'thermal') then
             call mpas_pool_get_subpool(block % structs, 'geometry', geo
             call mpas_pool_get_subpool(block % structs, 'hydro', hydroP
             call mpas_pool_get_array(hydroPool, 'basalMeltInput', basal
             call mpas_pool_get_array(geometryPool,'groundedBasalMassBal
             basalMeltInput = -1.0_RKIND * groundedBasalMassBal ! TODO: 
         elseif (trim(config_SGH_basal_melt) == 'basal_heat') then
             call mpas_pool_get_subpool(block % structs, 'hydro', hydroP
             call mpas_pool_get_subpool(block % structs, 'thermal', ther
             call mpas_pool_get_array(hydroPool, 'basalMeltInput', basal
             call mpas_pool_get_array(thermalPool, 'basalHeatFlux', basa
             call mpas_pool_get_array(thermalPool, 'basalFrictionFlux', 
             basalMeltInput = (basalHeatFlux + basalFrictionFlux) / late
         else
            call mpas_log_write("Unknown value provided for config_SGH_b
            err = ior(err, 1)
         endif

         block => block % next
      end do

      ! Perform halo update, if needed
      if ((trim(config_SGH_basal_melt) == 'thermal') .or. (trim(config_S
         call mpas_timer_start("halo updates")
         ! (groundedBasalMassBal will not have had a halo update,
         !  because a halo update for it is unneeded except for the SGH 
         call mpas_dmpar_field_halo_exch(domain, 'basalMeltInput')
         call mpas_timer_stop("halo updates")
      endif



      ! =============
      ! =============
      ! =============
      ! subcycle hydro model until master dt is reached
      ! =============
      ! =============
      ! =============
      timecycling: do while (timeLeft > 0.0_RKIND)
      numSubCycles = numSubCycles + 1


      ! apply shmip forcing if needed
      block => domain % blocklist
      do while (associated(block))
         ! SHMIP forcing will override basalMeltInput from above
         call shmip_timevarying_forcing(block, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do


      ! =============
      ! Update till water layer thickness
      ! =============
      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)

         call mpas_pool_get_array(hydroPool, 'tillWaterThickness', Wtill
         call mpas_pool_get_array(hydroPool, 'tillWaterThicknessOld', Wt
         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
         call mpas_pool_get_array(hydroPool, 'basalMeltInput', basalMelt
         call mpas_pool_get_array(hydroPool, 'externalWaterInput', exter
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         WtillOld = Wtill
         Wtill = Wtill + deltatSGH * ( (basalMeltInput + externalWaterIn
         Wtill = Wtill * li_mask_is_grounded_ice_int(cellMask)  ! zero W
         Wtill = min(Wtill, tillmax)
         Wtill = max(0.0_RKIND, Wtill)

         block => block % next
      end do


      ! =============
      ! Calculate edge quantities and advective fluxes
      ! =============
      call mpas_timer_start("calc edge quantities")
      block => domain % blocklist
      do while (associated(block))

         call calc_edge_quantities(block, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do
      ! Update halos on edge quantities
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'waterFlux')
      ! intermediate fields will be out of date, but will be correct in 
      ! waterVelocity needs to be updated in order to get waterVelocityC
      call mpas_dmpar_field_halo_exch(domain, 'waterVelocity')
      call mpas_timer_stop("halo updates")

      ! Calculate reconstructed velocities on cell centers for viz
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(hydroPool, 'waterVelocity', waterVeloc
         call mpas_pool_get_array(hydroPool, 'waterVelocityCellX', water
         call mpas_pool_get_array(hydroPool, 'waterVelocityCellY', water
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         allocate(cellJunk(nCells+1))
         call mpas_reconstruct(meshPool, waterVelocity, waterVelocityCel
              cellJunk, cellJunk, cellJunk)
         deallocate(cellJunk)
         waterVelocityCellX = waterVelocityCellX * li_mask_is_grounded_i
         waterVelocityCellY = waterVelocityCellY * li_mask_is_grounded_i

         block => block % next
      end do
      call mpas_timer_stop("calc edge quantities")


      ! =============
      ! Update Channel fields
      ! =============
      if (config_SGH_chnl_active) then
         call mpas_timer_start("update channel")
         block => domain % blocklist
         do while (associated(block))

            call update_channel(block, err_tmp)
            err = ior(err, err_tmp)

            block => block % next
         end do
         ! Update halos on channel
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'channelChangeRate')
         call mpas_dmpar_field_halo_exch(domain, 'channelDischarge')
         call mpas_dmpar_field_halo_exch(domain, 'channelMelt')
         call mpas_dmpar_field_halo_exch(domain, 'channelPressureFreeze'
         call mpas_timer_stop("halo updates")
         call mpas_timer_stop("update channel")
      endif


      ! =============
      ! Calculate adaptive time step
      ! =============
      call mpas_timer_start("calc SGH dt")
      call check_timestep(domain, timeLeft, numSubCycles, err_tmp)
      call mpas_timer_stop("calc SGH dt")
      err = ior(err, err_tmp)
      if (err > 0) then
         exit timecycling
      endif


      ! =============
      ! Compute flux divergence
      ! =============
      call mpas_timer_start("compute flux div")
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(hydroPool, 'divergence', divergence)
         call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOn
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         divergence(:) = 0.0_RKIND  ! zero div before starting
         ! loop over locally owned cells
         do iCell = 1, nCellsSolve
            if (li_mask_is_grounded_ice(cellMask(iCell))) then  ! can sk
               ! compute fluxes for each edge of the cell
               do iEdgeOnCell = 1, nEdgesOnCell(iCell)
                  iEdge = edgesOnCell(iEdgeOnCell, iCell)
                  ! add on advective & diffusive fluxes
                  divergence(iCell) = divergence(iCell) - waterFlux(iEdg
               end do ! edges
            end if
         end do ! cells
         divergence(1:nCellsSolve) = divergence(1:nCellsSolve) / areaCel

         block => block % next
      end do
      ! Update halos on divergence
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'divergence')
      call mpas_timer_stop("halo updates")
      call mpas_timer_stop("compute flux div")


      ! =============
      ! Update channel area now that we have time step
      ! =============
      if (config_SGH_chnl_active) then
         call mpas_timer_start("evolve channel")
         block => domain % blocklist
         do while (associated(block))

            call evolve_channel(block, err_tmp)
            err = ior(err, err_tmp)

            block => block % next
         end do
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'divergenceChannel')
         call mpas_dmpar_field_halo_exch(domain, 'channelAreaChangeCell'
         call mpas_dmpar_field_halo_exch(domain, 'channelMeltInputCell')
         call mpas_dmpar_field_halo_exch(domain, 'channelArea')
         call mpas_timer_stop("halo updates")
         call mpas_timer_stop("evolve channel")
      endif

      ! =============
      ! Calculate total grounding line discharges
      ! =============
      call mpas_timer_start("calc SGH GL flux")
      block => domain % blocklist
      do while (associated(block))

         call calc_gl_totals(block, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do
      call mpas_timer_stop("calc SGH GL flux")

      ! =============
      ! Update water layer thickness
      ! =============
      call mpas_timer_start("update water layer thickness")
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_array(hydroPool, 'waterThickness', waterThic
         call mpas_pool_get_array(hydroPool, 'waterThicknessOld', waterT
         call mpas_pool_get_array(hydroPool, 'waterThicknessTendency', w
         call mpas_pool_get_array(hydroPool, 'tillWaterThickness', Wtill
         call mpas_pool_get_array(hydroPool, 'tillWaterThicknessOld', Wt
         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
         call mpas_pool_get_array(hydroPool, 'basalMeltInput', basalMelt
         call mpas_pool_get_array(hydroPool, 'externalWaterInput', exter
         call mpas_pool_get_array(hydroPool, 'divergence', divergence)
         call mpas_pool_get_array(hydroPool, 'divergenceChannel', diverg
         call mpas_pool_get_array(hydroPool, 'channelAreaChangeCell', ch
         call mpas_pool_get_array(hydroPool, 'channelMeltInputCell', cha
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         waterThicknessOld = waterThickness
         waterThickness = waterThicknessOld + deltatSGH * ( &
             (basalMeltInput + externalWaterInput) / rho_water &
             + channelMeltInputCell &
             - divergence  &
             - divergenceChannel - channelAreaChangeCell  &
             - (Wtill - WtillOld) / deltatSGH )
         waterThickness = waterThickness * li_mask_is_grounded_ice_int(c
         waterThickness = max(0.0_RKIND, waterThickness)
         divergence = divergence * li_mask_is_grounded_ice_int(cellMask)
         waterThicknessTendency = (waterThickness - waterThicknessOld) /

         block => block % next
      end do
      call mpas_timer_stop("update water layer thickness")

      ! =============
      ! Calculate pressure field
      ! =============
      ! Note: In Bueler and van Pelt, pressure is updated before waterTh
      ! (step vii on page 1625).  It does not matter which order they ar
      ! because the update calculations are formulated on intermediate v
      ! such that neither depend directly on the other in the actual upd
      ! However, calc_pressure also calculates the full hydropotential (
      ! the water thickness elevation head) which *is* a direct function
      ! making the ordering of that calculation important.
      ! Because the pressure variables calculated here are meant to be u
      ! following timestep (forward Euler), the full hydropotential shou
      ! the updated waterThickness, not the old one.  To achieve that, c
      ! is called here, after waterThickness has been updated.
      ! Note that the full hydropotential is only used by the channel mo
      ! ordering choice is only needed to support channels.  Without it,
      ! channels would use an out of date waterThickness in the hydropot
      ! do not restart correctly due to the order of operations mismatch
      call mpas_timer_start("calc pressure")
      block => domain % blocklist
      do while (associated(block))

         call calc_pressure(block, err_tmp)
         err = ior(err, err_tmp)
        
         call calc_waterPressureSmooth(block, err_tmp) !compute smoothed
         err = ior(err,err_tmp)

         block => block % next
      end do

      !updates halos for waterPressure
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'waterPressureSmooth')
      call mpas_timer_stop("halo updates")

      !Average effectivePressureSGH over coupling interval for use in dy
      block => domain % blocklist
      do while (associated(block))
        
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_array(hydroPool, 'effectivePressureSGH', eff
         call mpas_pool_get_array(hydroPool, 'effectivePressure', effect
         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)

         effectivePressure = (effectivePressure * deltatSGHaccumulated +
   
         block => block % next
      end do
      call mpas_timer_stop("calc pressure")

      deltatSGHaccumulated = deltatSGHaccumulated + deltatSGH
      
      ! =============
      ! =============
      ! =============
      end do timecycling ! while timeLeft>0
      ! =============
      ! =============
      ! =============

      call mpas_log_write("Hydro model subcycled $i times.", intArgs=(/n


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_SGH_solve.", 
      endif

   !--------------------------------------------------------------------
   end subroutine li_SGH_solve



!***********************************************************************
!
!  routine li_SGH_finalize
!
!> \brief   Finalize SGH
!> \author  Matt Hoffman
!> \date    27 June 2016
!> \details
!>  This routine finalizes the subglacial hydro model
!-----------------------------------------------------------------------
   subroutine li_SGH_finalize(domain, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      logical, pointer :: config_SGH
      type (block_type), pointer :: block
      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      if (.not. config_SGH) then
         return
      endif

      block => domain % blocklist
      do while (associated(block))

         block => block % next
      end do

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_SGH_finalize.
      endif

   !--------------------------------------------------------------------
   end subroutine li_SGH_finalize



   !--------------------------------------------------------------------
   !--------------------------------------------------------------------
   ! Local routines
   !--------------------------------------------------------------------
   !--------------------------------------------------------------------



!***********************************************************************
!
!  routine calc_edge_quantities
!
!> \brief   Calculate SGH fields on edges
!> \author  Matt Hoffman
!> \date    27 June 2016
!> \details
!>  This routine calculates needed SGH fields on edges
!-----------------------------------------------------------------------
   subroutine calc_edge_quantities(block, err)

      use mpas_geometry_utils, only: mpas_cells_to_points_using_baryweig
      use mpas_vector_operations, only: mpas_tangential_vector_1d
      use li_setup, only: li_cells_to_vertices_1dfield_using_kiteAreas

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBase
      real (kind=RKIND), dimension(:), pointer :: hydropotential
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseVert
      real (kind=RKIND), dimension(:), pointer :: hydropotentialVertex
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: waterThicknessEdge
      real (kind=RKIND), dimension(:), pointer :: waterThicknessEdgeUpwi
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseSlop
      real (kind=RKIND), dimension(:), pointer :: hydropotentialSlopeNor
      real (kind=RKIND), dimension(:), pointer :: waterPressureSlopeNorm
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseSlop
      real (kind=RKIND), dimension(:), pointer :: hydropotentialSlopeTan
      real (kind=RKIND), dimension(:), pointer :: gradMagPhiBaseEdge
      real (kind=RKIND), dimension(:), pointer :: gradMagPhiEdge
      real (kind=RKIND), dimension(:), pointer :: effectiveConducEdge
      real (kind=RKIND), dimension(:), pointer :: diffusivity
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: waterVelocity
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: waterFluxAdvec
      real (kind=RKIND), dimension(:), pointer :: waterFluxDiffu
      real (kind=RKIND), dimension(:), pointer :: waterPressureSmooth
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: hydroTerrestrialMarginMask
      integer, dimension(:), pointer :: waterFluxMask
      integer, dimension(:,:), pointer :: edgeSignOnCell
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: edgeMask
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:,:), pointer :: verticesOnEdge
      integer, dimension(:,:), pointer :: baryCellsOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: baryWeightsOnVertex
      real (kind=RKIND), pointer :: alpha, beta
      real (kind=RKIND), pointer :: conduc_coeff
      real (kind=RKIND), pointer :: conduc_coeff_drowned
      real (kind=RKIND), pointer :: flow_transition_param
      real (kind=RKIND), pointer :: bedRoughMax
      real (kind=RKIND), dimension(:), allocatable :: conduc_coeff_wtd
      character (len=StrKIND), pointer :: config_SGH_tangent_slope_calcu
      logical, pointer :: config_SGH_allow_terrestrial_outflow
      logical, pointer :: config_SGH_transition_flow
      real (kind=RKIND), pointer :: config_sea_level
      real (kind=RKIND), pointer :: rhoo
      integer, pointer :: nEdges
      integer, pointer :: nCells
      integer, pointer :: nVertices
      integer :: iEdge, cell1, cell2
      integer :: i, j, iVertex, iCell
      integer :: numGroundedCells
      real(kind=RKIND), parameter :: SMALL_CONDUC = 1.0e-30_RKIND
      real(kind=RKIND), parameter :: SMALL_VELOCITY = 1.0e-20_RKIND
      integer :: err_tmp
      
      err = 0
      err_tmp = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)

      call mpas_pool_get_config(liConfigs, 'config_SGH_alpha', alpha)
      call mpas_pool_get_config(liConfigs, 'config_SGH_beta', beta)
      call mpas_pool_get_config(liConfigs, 'config_SGH_conduc_coeff', co
      call mpas_pool_get_config(liConfigs, 'config_SGH_conduc_coeff_drow
      call mpas_pool_get_config(liConfigs, 'config_SGH_transition_flow',
      call mpas_pool_get_config(liConfigs, 'config_SGH_flow_transition_p
      call mpas_pool_get_config(liConfigs, 'config_SGH_bed_roughness_max
      call mpas_pool_get_config(liConfigs, 'config_SGH_tangent_slope_cal
      call mpas_pool_get_config(liConfigs, 'config_SGH_allow_terrestrial
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)

      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(hydroPool, 'hydropotentialBase', hydropot
      call mpas_pool_get_array(hydroPool, 'hydropotential', hydropotenti
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(hydroPool, 'waterThicknessEdge', waterThi
      call mpas_pool_get_array(hydroPool, 'waterThicknessEdgeUpwind', wa
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseSlopeNormal
      call mpas_pool_get_array(hydroPool, 'hydropotentialSlopeNormal', h
      call mpas_pool_get_array(hydroPool, 'waterPressureSlopeNormal', wa
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseSlopeTangen
      call mpas_pool_get_array(hydroPool, 'hydropotentialSlopeTangent', 
      call mpas_pool_get_array(hydroPool, 'gradMagPhiBaseEdge', gradMagP
      call mpas_pool_get_array(hydroPool, 'gradMagPhiEdge', gradMagPhiEd
      call mpas_pool_get_array(hydroPool, 'effectiveConducEdge', effecti
      call mpas_pool_get_array(hydroPool, 'diffusivity', diffusivity)
      call mpas_pool_get_array(hydroPool, 'waterVelocity', waterVelocity
      call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
      call mpas_pool_get_array(hydroPool, 'waterFluxAdvec', waterFluxAdv
      call mpas_pool_get_array(hydroPool, 'waterFluxDiffu', waterFluxDif
      call mpas_pool_get_array(hydroPool, 'waterFluxMask', waterFluxMask
      call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask', hydro
      call mpas_pool_get_array(hydroPool, 'hydroTerrestrialMarginMask', 
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(hydroPool, 'waterPressureSmooth', waterPr
      
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)

         !waterThicknessEdge(iEdge) = 0.5_RKIND * ( waterThickness(cell1
         ! This version ignores the thickness where there is no grounded
         numGroundedCells = li_mask_is_grounded_ice_int(cellMask(cell1))
         if (numGroundedCells > 0) then
            ! Assuming here that waterThickness has been zeroed in non-g
            waterThicknessEdge(iEdge) = ( waterThickness(cell1) + waterT
         else
            waterThicknessEdge(iEdge) = 0.0_RKIND
         endif

         hydropotentialBaseSlopeNormal(iEdge) = (hydropotentialBase(cell
         hydropotentialSlopeNormal(iEdge) = (hydropotential(cell2) - hyd

         waterPressureSlopeNormal(iEdge) = (waterPressureSmooth(cell2) -
      end do

      ! At terrestrial margin, ignore the downslope bed topography gradi
      ! hydropotential gradients and unstable channel growth.
      ! The hydropotential at the terrestrial margin should be determine
      ! at the edge of the cell in a 1-sided sense. For hydropotentialBa
      ! at the terrestrial margin is equal to Pw/dcEdge. 
      ! This one-sided implementation also creates outflowing conditions
      do iEdge = 1, nEdges
         if (hydroTerrestrialMarginMask(iEdge) == 1) then
            if (config_SGH_allow_terrestrial_outflow) then
               cell1 = cellsOnEdge(1, iEdge)
               cell2 = cellsOnEdge(2, iEdge)
               if (li_mask_is_grounded_ice(cellMask(cell1))) then ! cell
                  if (bedTopography(cell2) < bedTopography(cell1)) then
                     hydropotentialBaseSlopeNormal(iEdge) = - waterPress
                     hydropotentialSlopeNormal(iEdge) = - (rho_water * g
                  else
                     ! If bare ground elevation is higher than elevation
                     hydropotentialBaseSlopeNormal(iEdge) = 0.0_RKIND
                     hydropotentialSlopeNormal(iEdge) = 0.0_RKIND
                     waterPressureSlopeNormal(iEdge) = 0.0_RKIND
                  endif
               else ! cell1 is the icefree cell - replace phi there with
                  if (bedTopography(cell1) < bedTopography(cell2)) then
                     hydropotentialBaseSlopeNormal(iEdge) = waterPressur
                     hydropotentialSlopeNormal(iEdge) = (rho_water * gra
                  else
                     ! If bare ground elevation is higher than elevation
                     hydropotentialBaseSlopeNormal(iEdge) = 0.0_RKIND
                     hydropotentialSlopeNormal(iEdge) = 0.0_RKIND
                     waterPressureSlopeNormal(iEdge) = 0.0_RKIND
                  endif
               endif ! which cell is icefree
            else ! if disallow terrestrial outflow
               hydropotentialBaseSlopeNormal(iEdge) = 0.0_RKIND
               hydropotentialSlopeNormal(iEdge) = 0.0_RKIND
               waterPressureSlopeNormal(iEdge) = 0.0_RKIND
            endif ! if allow terrestrial outflow
         endif ! if edge of grounded ice
      end do

      ! Disallow inflow from the marine margin by imposing a minimum out
      do iEdge = 1, nEdges
         if ( hydroMarineMarginMask(iEdge) == 1) then
            cell1 = cellsOnEdge(1, iEdge)
            cell2 = cellsOnEdge(2, iEdge)
            if (li_mask_is_grounded_ice(cellMask(cell1))) then ! cell2 i
               
               if (hydropotentialBaseSlopeNormal(iEdge) > -MIN_PHISLOPE_
                  hydropotentialBaseSlopeNormal(iEdge) = -MIN_PHISLOPE_G
               endif
               if (hydropotentialSlopeNormal(iEdge) > -MIN_PHISLOPE_GL) 
                  hydropotentialSlopeNormal(iEdge) = -MIN_PHISLOPE_GL
               endif

            else ! cell1 is the cell outside the hydro domain

               if (hydropotentialBaseSlopeNormal(iEdge) < MIN_PHISLOPE_G
                  hydropotentialBaseSlopeNormal(iEdge) = MIN_PHISLOPE_GL
               endif
               if (hydropotentialSlopeNormal(iEdge) < MIN_PHISLOPE_GL) t
                  hydropotentialSlopeNormal(iEdge) = MIN_PHISLOPE_GL
               endif

            endif ! which cell is icefree
         endif ! if edge of grounded ice
      end do

      ! zero gradients along zero flux boundaries
      do iEdge = 1, nEdges
         if (waterFluxMask(iEdge) == 2) then
            hydropotentialBaseSlopeNormal(iEdge) = 0.0_RKIND
            hydropotentialSlopeNormal(iEdge) = 0.0_RKIND
            waterPressureSlopeNormal(iEdge) = 0.0_RKIND
         endif
      end do

      ! Calculate tangent slope of hydropotential and hydropotentialBase

      ! Calculate hydropotentialBaseVertex if needed
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseVertex', hy
         ! < this array could be protected by logic if desired
      ! calculate hydropotentialVertex if needed
      call mpas_pool_get_array(hydroPool, 'hydropotentialVertex', hydrop
         ! < this array could be protected by logic if desired
      select case (trim(config_SGH_tangent_slope_calculation))
      case ('from_vertex_barycentric')
         call mpas_pool_get_array(meshPool, 'baryCellsOnVertex', baryCel
         call mpas_pool_get_array(meshPool, 'baryWeightsOnVertex', baryW
         call mpas_cells_to_points_using_baryweights(meshPool, baryCells
              baryWeightsOnVertex(:, 1:nVertices), hydropotentialBase, h
              err = ior(err, err_tmp)
         call mpas_cells_to_points_using_baryweights(meshPool, baryCells
              baryWeightsOnVertex(:, 1:nVertices), hydropotential, hydro
      case ('from_vertex_barycentric_kiteareas')
         call li_cells_to_vertices_1dfield_using_kiteAreas(meshPool, hyd
         call li_cells_to_vertices_1dfield_using_kiteAreas(meshPool, hyd
      end select

      ! Now perform tangent slope calculation based on method chosen
      ! For the two vertex based methods, edges with vertices on the bou
      ! For the normal slope method, any edges on cells that are at the 
      ! contaminated values.
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg
      select case (trim(config_SGH_tangent_slope_calculation))
      case ('from_vertex_barycentric', 'from_vertex_barycentric_kitearea
         do iEdge = 1, nEdges
            ! Only calculate slope for edges that have ice on at least o
            if ( li_mask_is_ice(edgeMask(iEdge)) ) then
               hydropotentialBaseSlopeTangent(iEdge) = ( hydropotentialB
                     hydropotentialBaseVertex(verticesOnEdge(2,iEdge)) )
               hydropotentialSlopeTangent(iEdge) = ( hydropotentialVerte
                     hydropotentialVertex(verticesOnEdge(2,iEdge)) ) / d
            else
               hydropotentialBaseSlopeTangent(iEdge) = 0.0_RKIND
               hydropotentialSlopeTangent(iEdge) = 0.0_RKIND
            endif
            ! zero tangent slope at waterFluxMask==2
            if (waterFluxMask(iEdge) == 2) then
                hydropotentialBaseSlopeTangent(iEdge) = 0.0_RKIND
                hydropotentialSlopeTangent(iEdge) = 0.0_RKIND
             endif
         end do  ! edges
      case ('from_normal_slope')
         ! Do first with hydropotentialBase
         call mpas_tangential_vector_1d(hydropotentialBaseSlopeNormal, m
         includeHalo=.false., tangentialVector=hydropotentialBaseSlopeTa
         ! Repeat for full hydropotential
         call mpas_tangential_vector_1d(hydropotentialSlopeNormal, meshP
         includeHalo=.false., tangentialVector=hydropotentialSlopeTangen
         ! ensure that edges that don't have ice on at least one side ha
         do iEdge = 1, nEdges
            if ( .not. li_mask_is_ice(edgeMask(iEdge)) ) then
               hydropotentialBaseSlopeTangent(iEdge) = 0.0_RKIND
               hydropotentialSlopeTangent(iEdge) = 0.0_RKIND
            endif
            if (waterFluxMask(iEdge) == 2) then
               hydropotentialBaseSlopeTangent(iEdge) = 0.0_RKIND
               hydropotentialSlopeTangent(iEdge) = 0.0_RKIND
            endif

         end do  ! edges
      case default
         call mpas_log_write('Invalid value for config_SGH_tangent_slope
         err = 1
      end select

      ! calculate magnitude of gradient of Phi
      gradMagPhiEdge = sqrt(hydropotentialSlopeNormal**2 + hydropotentia

      ! calculate magnitude of gradient of hydropotentialBase
      gradMagPhiBaseEdge = sqrt(hydropotentialBaseSlopeNormal**2 + hydro

      ! calculate effective conductivity on edges
      allocate(conduc_coeff_wtd(nEdges + 1))
      if (conduc_coeff_drowned > 0.0_RKIND) then
         ! Use a thickness weighted conductivity coeff. when water thick
         do iEdge = 1, nEdges
            conduc_coeff_wtd(iEdge) = (conduc_coeff * min(waterThickness
               conduc_coeff_drowned * max(waterThicknessEdge(iEdge) - be
               (waterThicknessEdge(iEdge) + 1.0e-16_RKIND)  ! Regulariza
         enddo
      else
         conduc_coeff_wtd(:) = conduc_coeff  ! constant value irrespecti
      endif

      ! Calculate effectiveConducEdge now that we have determined the co
      if (config_sgh_transition_flow) then
         ! Transition flow law from Hill et al. (2024), https://doi.org/
         do iEdge = 1, nEdges
            if ((gradMagPhiBaseEdge(iEdge) < SMALL_GRADPHI) .or. (waterT
               effectiveConducEdge(iEdge) = 0.0_RKIND
            else
               effectiveConducEdge(iEdge) = kin_visc_water / (2.0_RKIND 
                  bedRoughMax ** (3.0_RKIND - 2.0_RKIND * alpha) / &
                  waterThicknessEdge(iEdge) ** (4.0_RKIND - 2.0_RKIND * 
                  (-1.0_RKIND + sqrt(1.0_RKIND + 4.0_RKIND * (flow_trans
                  (waterThicknessEdge(iEdge) / bedRoughMax)**(3.0_RKIND 
                  conduc_coeff_wtd(iEdge) * waterThicknessEdge(iEdge)**3
                  gradMagPhiBaseEdge(iEdge)
            endif
         end do
      else
         ! Traditional flow law (laminar or turbulent)
         do iEdge = 1, nEdges
            if (gradMagPhiBaseEdge(iEdge) < SMALL_GRADPHI) then
               effectiveConducEdge(iEdge) = 0.0_RKIND
            else
               effectiveConducEdge(iEdge) = conduc_coeff_wtd(iEdge) * wa
                  gradMagPhiBaseEdge(iEdge)**(beta - 2.0_RKIND)
            endif
         end do
      endif
      deallocate(conduc_coeff_wtd)

      ! Apply some thresholding of small values
      do iEdge = 1, nEdges
         if (effectiveConducEdge(iEdge) < SMALL_CONDUC) then
              effectiveConducEdge(iEdge) = 0.0_RKIND
         endif
      enddo

      ! calculate diffusivity on edges
      diffusivity(:) = rho_water * gravity * effectiveConducEdge(:) * wa

      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)
         waterVelocity(iEdge) = -1.0_RKIND * effectiveConducEdge(iEdge) 


         if (waterVelocity(iEdge) > SMALL_VELOCITY) then
            waterThicknessEdgeUpwind(iEdge) = waterThickness(cell1)
         elseif (waterVelocity(iEdge) < -SMALL_VELOCITY) then
            waterThicknessEdgeUpwind(iEdge) = waterThickness(cell2)
         else
            waterThicknessEdgeUpwind(iEdge) = max(waterThickness(cell1),
         endif


         ! advective flux
         waterFluxAdvec(iEdge) = waterVelocity(iEdge) * waterThicknessEd

         ! diffusive flux
         ! Note: Water thickness at the GL is undefined.  I don't think 
         ! we also don't want to assume it's the ocean water column heig
         ! a diffusive flux inward, which is undesirable. So disabling d
         if (hydroMarineMarginMask(iEdge) == 1) then
            diffusivity(iEdge) = 0.0_RKIND
            waterFluxDiffu(iEdge) = 0.0_RKIND
         else
            waterFluxDiffu(iEdge) = -1.0_RKIND * diffusivity(iEdge) * (w
               / dcEdge(iEdge)
         endif
      end do
      where (waterFluxMask == 2)
         diffusivity = 0.0_RKIND
         waterFluxAdvec = 0.0_RKIND
         waterFluxDiffu = 0.0_RKIND
         waterVelocity = 0.0_RKIND
      end where
      where (waterThicknessEdgeUpwind == 0.0_RKIND)  ! if no water to gi
         waterFluxAdvec = 0.0_RKIND ! Should already be 0
         waterFluxDiffu = 0.0_RKIND ! Might not be 0
         waterVelocity = 0.0_RKIND
      end where

      waterFlux(:) = waterFluxAdvec(:) + waterFluxDiffu(:)

   !--------------------------------------------------------------------
   end subroutine calc_edge_quantities




!***********************************************************************
!
!  routine check_timestep
!
!> \brief   Calculate SGH timesteps and check current timestep
!> \author  Matt Hoffman
!> \date    7 July 2016
!> \details
!>  This routine calculates the three timesteps associated with the
!>  SGH solver and compares them to the current model timestep.
!-----------------------------------------------------------------------
   subroutine check_timestep(domain, timeLeft, numSubCycles, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, intent(in) :: numSubCycles  !< Input: number of subcycles

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain    !< Input/Output: do
      real (kind=RKIND), intent(inout) :: timeLeft  !< Input/Output: tim

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: hydroPool
      real (kind=RKIND), dimension(:), pointer :: waterVelocity
      real (kind=RKIND), dimension(:), pointer :: channelVelocity
      real (kind=RKIND), dimension(:), pointer :: diffusivity
      real (kind=RKIND), dimension(:), pointer :: channelDiffusivity
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      integer, dimension(:), pointer :: indexToEdgeID
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), pointer :: deltatSGHadvec
      real (kind=RKIND), pointer :: deltatSGHdiffu
      real (kind=RKIND), pointer :: deltatSGHpressure
      real (kind=RKIND), pointer :: deltatSGHadvecChannel
      real (kind=RKIND), pointer :: deltatSGHdiffuChannel
      real (kind=RKIND), pointer :: porosity
      type (block_type), pointer :: block
      real (kind=RKIND), pointer :: deltat
      integer, pointer :: nEdgesSolve
      logical, pointer :: config_SGH_chnl_active, config_SGH_chnl_includ
      ! in the following variables, "Proc" indicates the value on the cu
      ! and "Block" indicates value on current block
      real (kind=RKIND) :: dtSGHadvecBlock, dtSGHadvecProc
      real (kind=RKIND) :: dtSGHdiffuBlock, dtSGHdiffuProc
      real (kind=RKIND) :: dtSGHpressureBlock, dtSGHpressureProc
      real (kind=RKIND) :: dtSGHadvecChanBlock, dtSGHadvecChanProc
      real (kind=RKIND) :: dtSGHdiffuChanBlock, dtSGHdiffuChanProc
      integer :: err_tmp
      real(kind=RKIND), parameter :: bigNumber = 1.0e36_RKIND
      real(kind=RKIND), pointer :: CFLfraction
      real(kind=RKIND), pointer :: maxDt
      real(kind=RKIND) :: proposedDt
      real(kind=RKIND) :: masterDt
      real(kind=RKIND), dimension(5) :: localMinValues, reducedMinValues
      integer, dimension(5) :: localLocValues, reducedLocValues
      integer :: iEdge
      real(kind=RKIND), save :: minDtSoFar
      integer, save :: numDtLess1
      logical :: printDtInfo


      err = 0
      err_tmp = 0

      printDtInfo = .false.
      if (numSubCycles == 1) then
         minDtSoFar = 1.0e36_RKIND
         numDtLess1 = 0
      endif

      call mpas_pool_get_config(liConfigs, 'config_SGH_englacial_porosit
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_active', con

      dtSGHadvecProc = bigNumber
      dtSGHdiffuProc = bigNumber
      dtSGHpressureProc = bigNumber
      dtSGHadvecChanProc = bigNumber
      dtSGHdiffuChanProc = bigNumber

      ! ---
      ! Find local (block) limiting dt for various CFL conditions
      ! ---
      block => domain % blocklist
      do while (associated(block))

         ! Get pools things
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)

         call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSol

         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
         call mpas_pool_get_array(hydroPool, 'deltatSGHadvec', deltatSGH
         call mpas_pool_get_array(hydroPool, 'deltatSGHdiffu', deltatSGH
         call mpas_pool_get_array(hydroPool, 'deltatSGHpressure', deltat
         call mpas_pool_get_array(hydroPool, 'deltatSGHadvecChannel', de
         call mpas_pool_get_array(hydroPool, 'deltatSGHdiffuChannel', de
         call mpas_pool_get_array(hydroPool, 'waterVelocity', waterVeloc
         call mpas_pool_get_array(hydroPool, 'channelVelocity', channelV
         call mpas_pool_get_array(hydroPool, 'diffusivity', diffusivity)
         call mpas_pool_get_array(hydroPool, 'channelDiffusivity', chann
         call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
         call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdge

         dtSGHadvecBlock = bigNumber
         dtSGHdiffuBlock = bigNumber
         dtSGHpressureBlock = bigNumber
         dtSGHadvecChanBlock = bigNumber
         dtSGHdiffuChanBlock = bigNumber

         do iEdge = 1, nEdgesSolve
            ! Calculate advective CFL-limited time step
            if (abs(waterVelocity(iEdge)) > 0.0) then
               dtSGHadvecBlock = min(dtSGHadvecBlock, 0.5_RKIND * dcEdge
            endif

            if (diffusivity(iEdge) > 0.0) then
               ! Calculate diffusive CFL-limited time step
               dtSGHdiffuBlock = min(dtSGHdiffuBlock, 0.25_RKIND * dcEdg
               ! Calculate pressure limited time step
               dtSGHpressureBlock = min(dtSGHpressureBlock, 1.0_RKIND * 
                      / (2.0_RKIND * diffusivity(iEdge)))
            endif

            if (config_SGH_chnl_active) then
               if (abs(channelVelocity(iEdge)) > 0.0) then
                  ! Calculate channel advection limited time step
                  dtSGHadvecChanBlock = min(dtSGHadvecChanBlock, 0.5_RKI
               endif
               ! Calculate channel diffusion limited time step
               if (channelDiffusivity(iEdge) > 0.0) then
                  dtSGHdiffuChanBlock = min(dtSGHdiffuChanBlock, 0.25_RK
               endif
            endif
         enddo

         dtSGHadvecProc = min(dtSGHadvecProc, dtSGHadvecBlock)
         dtSGHdiffuProc = min(dtSGHdiffuProc, dtSGHdiffuBlock)
         dtSGHpressureProc = min(dtSGHpressureProc, dtSGHpressureBlock)
         dtSGHadvecChanProc = min(dtSGHadvecChanProc, dtSGHadvecChanBloc
         dtSGHdiffuChanProc = min(dtSGHdiffuChanProc, dtSGHdiffuChanBloc

         ! Master deltat is needed below, so grab it in this block loop
         call mpas_pool_get_array(meshPool, 'deltat', deltat)

         block => block % next
      end do


      ! ---
      ! reduce across procs
      ! ---
      localMinValues(1) = dtSGHadvecProc
      localMinValues(2) = dtSGHdiffuProc
      localMinValues(3) = dtSGHpressureProc
      if (config_SGH_chnl_active) then
         localMinValues(4) = dtSGHadvecChanProc
         localMinValues(5) = dtSGHdiffuChanProc
         call mpas_timer_start("global reduce")
         call mpas_dmpar_min_real_array(domain % dminfo, 5, localMinValu
         call mpas_timer_stop("global reduce")
         deltatSGHadvecChannel = reducedMinValues(4)
         deltatSGHdiffuChannel = reducedMinValues(5)
      else
         call mpas_timer_start("global reduce")
         call mpas_dmpar_min_real_array(domain % dminfo, 3, localMinValu
         call mpas_timer_stop("global reduce")
      endif
      deltatSGHadvec = reducedMinValues(1)
      deltatSGHdiffu = reducedMinValues(2)
      deltatSGHpressure = reducedMinValues(3)


      ! ---
      ! Find and set the new hydro subcycling dt
      ! ---
      call mpas_pool_get_config(liConfigs, 'config_SGH_adaptive_timestep
      call mpas_pool_get_config(liConfigs, 'config_SGH_max_adaptive_time
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_include_DCFL

      ! Find smallest of 3 or 5 limiting time steps
      proposedDt = min(deltatSGHadvec, deltatSGHdiffu, deltatSGHpressure
      if (config_SGH_chnl_active) then
         proposedDt = min(proposedDt, deltatSGHadvecChannel)
         if (config_SGH_chnl_include_DCFL) then
            proposedDt = min(proposedDt, deltatSGHdiffuChannel)
         endif
      endif
      proposedDt = proposedDt * CFLfraction

      if (proposedDt < 1.0_RKIND) then
         numDtLess1 = numDtLess1 + 1
      endif
      minDtSoFar = min(minDtSoFar, proposedDt)

      ! Write out dt stats every now and then
      if (mod(numSubCycles, 2000)==0) then
         call mpas_log_write("SGH subcycle #$i. Time left=$r s.", intArg
         printDtInfo=.true.
      endif

      ! Write out dt info on the final subcycle
      if (proposedDt >= timeLeft) then
         call mpas_log_write("SGH completed subcycling with $i timesteps
         printDtInfo=.true.
      endif

      if (proposedDt < 1.0E-2_RKIND) then
         call mpas_log_write("CFL conditions are limiting subglacial hyd
                 MPAS_LOG_WARN, realArgs=(/proposedDt/), intArgs=(/numSu
         printDtInfo=.true.
      endif

      if (proposedDt < 1.0E-4_RKIND) then
         call mpas_log_write("CFL conditions are limiting subglacial hyd
         printDtInfo=.true.
         err = ior(err, 1)
      endif

      if (printDtInfo) then
         ! Determine location of limiting Dt
         ! NOTE: ignoring multiple blocks here.
         if (localMinValues(1) == reducedMinValues(1)) then ! limiting e
            localLocValues(1) = indexToEdgeID(minloc(dcEdge(1:nEdgesSolv
               + 1.0e-12_RKIND), dim=1))
         else
            localLocValues(1) = -1
         endif

         if (localMinValues(2) == reducedMinValues(2)) then ! limiting e
            localLocValues(2) = indexToEdgeID(minloc(dcEdge(1:nEdgesSolv
                    dim=1))
         else
            localLocValues(2) = -1
         endif

         if (localMinValues(3) == reducedMinValues(3)) then ! limiting e
            localLocValues(3) = indexToEdgeID(minloc(porosity * dcEdge(1
                      / (2.0_RKIND * diffusivity(1:nEdgesSolve) + 1.0e-1
         else
            localLocValues(3) = -1
         endif

         if (config_SGH_chnl_active) then
            if (localMinValues(4) == reducedMinValues(4)) then ! limitin
               localLocValues(4) = indexToEdgeID(minloc(dcEdge(1:nEdgesS
                  + 1.0e-12_RKIND), dim=1))
            else
               localLocValues(4) = -1
            endif

            if (localMinValues(5) == reducedMinValues(5)) then ! limitin
               localLocValues(5) = indexToEdgeID(minloc(dcEdge(1:nEdgesS
                  1.0e-12_RKIND), dim=1))
            else
               localLocValues(5) = -1
            endif

            ! global reduce of locations
            call mpas_timer_start("global reduce")
            call mpas_dmpar_max_int_array(domain % dminfo, 5, localLocVa
            call mpas_timer_stop("global reduce")
         else
            call mpas_timer_start("global reduce")
            call mpas_dmpar_max_int_array(domain % dminfo, 3, localLocVa
            call mpas_timer_stop("global reduce")
         endif


         if (config_SGH_chnl_active) then
            call mpas_log_write("deltatSGH: used=$r, prev=$r, advec=$r, 
              realArgs=(/proposedDt, deltatSGH, deltatSGHadvec, deltatSG
                         deltatSGHdiffuChannel/))
            call mpas_log_write("Limiting edge IDs: advec=$i, diffu=$i, 
               intArgs=reducedLocValues(1:5))
         else
            call mpas_log_write("deltatSGH: used=$r, previous=$r, advec=
              realArgs=(/proposedDt, deltatSGH, deltatSGHadvec, deltatSG
            call mpas_log_write("Limiting edge IDs: advec=$i, diffu=$i, 
               intArgs=reducedLocValues(1:3))
         endif
         call mpas_log_write("  min hydro dt used=$r; There were $i subc
                 realArgs=(/minDtSoFar/), intArgs=(/numDtLess1/))
      endif

      ! Don't exceed the maximum allowed hydro time step
      proposedDt = min(proposedDt, maxDt)
      ! Don't let SGH time step exceed time left in the master model dt
      proposedDt = min(proposedDt, timeLeft)

      !call mpas_log_write('  Setting SGH time step to: $r seconds', rea

      timeLeft = timeLeft - proposedDt
      !call mpas_log_write("dt=$r, new TIMELEFT=$r", realArgs=(/proposed


      ! ---
      ! Assign new time step to all blocks
      ! ---
      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
         deltatSGH = proposedDt

         block => block % next
      end do


      ! compare timesteps
      if (deltatSGH > deltatSGHadvec) then
         call mpas_log_write("deltatSGH > deltatSGHadvec  $r > $r", MPAS
      endif
      if (deltatSGH > deltatSGHdiffu) then
         call mpas_log_write("deltatSGH > deltatSGHdiffu  $r > $r", MPAS
      endif
      if (deltatSGH > deltatSGHpressure) then
         call mpas_log_write("deltatSGH > deltatSGHpressure  $r > $r", M
      endif
      if (config_SGH_chnl_active .and. (deltatSGH > deltatSGHadvecChanne
         call mpas_log_write("deltatSGH > deltatSGHadvecChannel  $r > $r
            realArgs=(/deltatSGH, deltatSGHadvecChannel/))
      endif
      if (config_SGH_chnl_active .and. config_SGH_chnl_include_DCFL .and
         call mpas_log_write("deltatSGH > deltatSGHdiffuChannel  $r > $r
            realArgs=(/deltatSGH, deltatSGHdiffuChannel/))
      endif


   !--------------------------------------------------------------------
   end subroutine check_timestep




!***********************************************************************
!
!  routine calc_pressure
!
!> \brief   Calculate SGH water pressure
!> \author  Matt Hoffman
!> \date    5 July 2016
!> \details
!>  This routine calculates SGH water pressure
!-----------------------------------------------------------------------
   subroutine calc_pressure(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: velocityPool
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: waterPressureOld
      real (kind=RKIND), dimension(:), pointer :: waterPressureTendency
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: effectivePressureSGH
      real (kind=RKIND), dimension(:), pointer :: zeroOrderSum
      real (kind=RKIND), dimension(:), pointer :: closingRate
      real (kind=RKIND), dimension(:), pointer :: openingRate
      real (kind=RKIND), dimension(:), pointer :: basalMeltInput
      real (kind=RKIND), dimension(:), pointer :: externalWaterInput
      real (kind=RKIND), dimension(:), pointer :: Wtill, WtillOld
      real (kind=RKIND), dimension(:), pointer :: divergence
      real (kind=RKIND), dimension(:), pointer :: basalSpeed
      real (kind=RKIND), dimension(:), pointer :: flowAHydro
      real (kind=RKIND), dimension(:), pointer :: divergenceChannel
      real (kind=RKIND), dimension(:), pointer :: channelAreaChangeCell
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: iceThicknessHydro
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), pointer :: bedRough, bedRoughMax
      real (kind=RKIND), pointer :: rhoi
      real (kind=RKIND), pointer :: creepCoeff
      real (kind=RKIND), pointer :: porosity
      integer, pointer :: nVertLevels
      integer, pointer :: nCells
      character (len=StrKIND), pointer :: config_SGH_pressure_calc
      real (kind=RKIND), pointer :: config_sea_level
      real (kind=RKIND), pointer :: rhoo
      integer :: err_tmp
      integer :: iCell
      integer :: iEdge
      logical :: onMarineMargin

      err = 0
      err_tmp = 0


      ! Get pools things
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'velocity', velocityPo

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_SGH_bed_roughness', b
      call mpas_pool_get_config(liConfigs, 'config_SGH_bed_roughness_max
      call mpas_pool_get_config(liConfigs, 'config_SGH_creep_coefficient
      call mpas_pool_get_config(liConfigs, 'config_SGH_englacial_porosit
      call mpas_pool_get_config(liConfigs, 'config_SGH_pressure_calc', c

      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)

      call mpas_pool_get_array(hydroPool, 'effectivePressureSGH', effect
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(hydroPool, 'waterPressureOld', waterPress
      call mpas_pool_get_array(hydroPool, 'waterPressureTendency', water
      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(hydroPool, 'zeroOrderSum', zeroOrderSum)
      call mpas_pool_get_array(hydroPool, 'closingRate', closingRate)
      call mpas_pool_get_array(hydroPool, 'openingRate', openingRate)
      call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
      call mpas_pool_get_array(hydroPool, 'basalMeltInput', basalMeltInp
      call mpas_pool_get_array(hydroPool, 'externalWaterInput', external
      call mpas_pool_get_array(hydroPool, 'tillWaterThickness', Wtill)
      call mpas_pool_get_array(hydroPool, 'tillWaterThicknessOld', Wtill
      call mpas_pool_get_array(hydroPool, 'divergence', divergence)
      call mpas_pool_get_array(hydroPool, 'divergenceChannel', divergenc
      call mpas_pool_get_array(hydroPool, 'channelAreaChangeCell', chann
      call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask', hydro
      call mpas_pool_get_array(velocityPool, 'basalSpeed', basalSpeed)
      call mpas_pool_get_array(hydroPool, 'flowAHydro', flowAHydro)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(hydroPool, 'iceThicknessHydro', iceThickn

      openingRate(:) = bedRough * basalSpeed(:) * (bedRoughMax - waterTh
      !openingRate(:) = bedRough * basalSpeed(:) * (bedRoughMax - waterT
      !   basalMeltInput(:) / rhoi  ! Hewitt 2011 opening
      openingRate = max(0.0_RKIND, openingRate)

      closingRate(:) = creepCoeff * flowAHydro(:) * &
              effectivePressureSGH(:)**3 * waterThickness(:)
!      closingRate(:) = waterThickness(:) * effectivePressureSGH(:) / 1.
!          ! Hewitt 2011 creep closure form.  Denominator is ice viscosi

      zeroOrderSum = closingRate - openingRate + (basalMeltInput + exter
         (Wtill - WtillOld) / deltatSGH

      waterPressureOld = waterPressure

      select case (trim(config_SGH_pressure_calc))
      case ('cavity')

         where (li_mask_is_grounded_ice(cellMask))
            waterPressure = (zeroOrderSum - divergence - divergenceChann
                   rho_water * gravity * deltatSGH / porosity + waterPre
         elsewhere ((.not. (li_mask_is_grounded_ice(cellMask))) .and. (b
            waterPressure = 0.0_RKIND
         elsewhere ! should evaluate to ((.not. (li_mask_is_grounded_ice
            waterPressure = gravity * rhoo * (config_sea_level - bedTopo
         end where

      case ('overburden')

         where (li_mask_is_grounded_ice(cellMask))         
            waterPressure = rhoi * gravity * iceThicknessHydro
         elsewhere ((.not. (li_mask_is_grounded_ice(cellMask))) .and. (b
            waterPressure = 0.0_RKIND
         elsewhere ! should evaluate to ((.not. (li_mask_is_grounded_ice
            waterPressure = gravity * rhoo * (config_sea_level - bedTopo
         end where

      case default
         call mpas_log_write("Invalid option specified for config_SGH_pr
         err = ior(err, 1)
      end select

      waterPressure = max(0.0_RKIND, waterPressure)
      where (li_mask_is_grounded_ice(cellMask))
         waterPressure = min(waterPressure, rhoi * gravity * iceThicknes
      end where
      
      do iCell = 1, nCells
        onMarineMargin = .false.
        do iEdge = 1, nEdgesOnCell(iCell)
           if (hydroMarineMarginMask(edgesOnCell(iEdge, iCell)) == 1) th
              onMarineMargin = .true.
              exit
           endif
        enddo
        if (onMarineMargin) then
           ! At marine margin, don't let water pressure fall below ocean
           ! TODO: Not sure if this should include the water layer thick
           if (waterPressure(iCell) < rho_water * gravity * (config_sea_
               waterPressure(iCell) = rho_water * gravity * (config_sea_
           endif
        endif
      enddo

      waterPressureTendency = (waterPressure - waterPressureOld) / delta

      call calc_pressure_diag_vars(block, err_tmp)
      err = ior(err, err_tmp)

   !--------------------------------------------------------------------
   end subroutine calc_pressure


!***********************************************************************
!
!  routine calc_pressure_diag_vars
!
!> \brief   Calculate SGH diagnostic variables related to  pressure
!> \author  Matt Hoffman
!> \date    5 July 2016
!> \details
!>  This routine calculates variables related to water pressure
!-----------------------------------------------------------------------
   subroutine calc_pressure_diag_vars(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      real (kind=RKIND), pointer :: rhoi, rhoo
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBase
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: hydropotential
      real (kind=RKIND), dimension(:), pointer :: effectivePressureSGH
      real (kind=RKIND), dimension(:), pointer :: iceThicknessHydro
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: config_sea_level
      integer, pointer :: nCells
      integer :: iCell

      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)

      call mpas_pool_get_dimension(hydroPool, 'nCells', nCells)
      call mpas_pool_get_array(hydroPool, 'effectivePressureSGH', effect
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(hydroPool, 'hydropotentialBase', hydropot
      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(hydroPool, 'hydropotential', hydropotenti
      call mpas_pool_get_array(hydroPool, 'iceThicknessHydro', iceThickn
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      effectivePressureSGH = rhoi * gravity * iceThicknessHydro - waterP
         ! < this should evalute to 0 for floating ice if Pw set correct
      where (.not. (li_mask_is_grounded_ice(cellMask)))
         effectivePressureSGH = 0.0_RKIND  ! zero effective pressure whe
      end where
    
      hydropotentialBase = rho_water * gravity * bedTopography + waterPr
      do iCell = 1, nCells
         if (.not. li_mask_is_grounded_ice(cellMask(iCell))) then
            if (bedTopography(iCell) <= config_sea_level) then
               hydropotentialBase(iCell) = 0.0_RKIND !zero hydropotentia
            else
               hydropotentialBase(iCell) = rho_water * gravity * bedTopo
               ! for completeness, but won't matter with one-side slope 
            endif
         endif
      enddo

      ! hydropotential with water thickness
      hydropotential = hydropotentialBase + rho_water * gravity * waterT

   !--------------------------------------------------------------------
   end subroutine calc_pressure_diag_vars



!***********************************************************************
!
!  routine update_channel
!
!> \brief   Calculate SGH channel area
!> \author  Matt Hoffman
!> \date    28 July 2016
!> \details
!>  This routine updates the channel area in the subglacial hydrology mo
!>  It uses the conduit space evolution equation.
!-----------------------------------------------------------------------
   subroutine update_channel(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: geometryPool
      real (kind=RKIND), pointer :: Kc
      real (kind=RKIND), pointer :: alpha_c
      real (kind=RKIND), pointer :: beta_c
      real (kind=RKIND), pointer :: creep_coeff
      real (kind=RKIND), pointer :: rhoi
      real (kind=RKIND), pointer :: config_SGH_incipient_channel_width
      real (kind=RKIND), pointer :: bedRoughMax
      logical, pointer :: config_SGH_include_pressure_melt
      real (kind=RKIND), pointer :: config_SGH_chnl_area_shutoff
      real (kind=RKIND), dimension(:), pointer :: channelArea
      real (kind=RKIND), dimension(:), pointer :: channelMelt
      real (kind=RKIND), dimension(:), pointer :: channelPressureFreeze
      real (kind=RKIND), dimension(:), pointer :: channelDischarge
      real (kind=RKIND), dimension(:), pointer :: channelVelocity
      real (kind=RKIND), dimension(:), pointer :: gradMagPhiEdge
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: hydropotentialSlopeNor
      real (kind=RKIND), dimension(:), pointer :: waterPressureSlopeNorm
      real (kind=RKIND), dimension(:), pointer :: channelOpeningRate
      real (kind=RKIND), dimension(:), pointer :: channelClosingRate
      real (kind=RKIND), dimension(:), pointer :: channelChangeRate
      real (kind=RKIND), dimension(:), pointer :: flowParamAChannel
      real (kind=RKIND), dimension(:), pointer :: channelEffectivePressu
      real (kind=RKIND), dimension(:), pointer :: effectivePressureSGH
      real (kind=RKIND), dimension(:), pointer :: channelDiffusivity
      real (kind=RKIND), dimension(:), pointer :: waterThicknessEdgeUpwi
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      integer, dimension(:), pointer :: waterFluxMask
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: edgeMask
      real (kind=RKIND), dimension(:), pointer :: flowAHydro
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: nVertLevels
      integer, pointer :: nEdgesSolve
      integer :: iEdge, cell1, cell2

      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'velocity', velocityPo
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_conduc_coeff
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_alpha', alph
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_beta', beta_
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_creep_coeffi
      call mpas_pool_get_config(liConfigs, 'config_SGH_incipient_channel
      call mpas_pool_get_config(liConfigs, 'config_SGH_include_pressure_
      call mpas_pool_get_config(liConfigs, 'config_SGH_bed_roughness_max
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_area_shutoff
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_array(hydroPool, 'channelArea', channelArea)
      call mpas_pool_get_array(hydroPool, 'channelMelt', channelMelt)
      call mpas_pool_get_array(hydroPool, 'channelPressureFreeze', chann
      call mpas_pool_get_array(hydroPool, 'channelDischarge', channelDis
      call mpas_pool_get_array(hydroPool, 'channelVelocity', channelVelo
      call mpas_pool_get_array(hydroPool, 'gradMagPhiEdge', gradMagPhiEd
      call mpas_pool_get_array(hydroPool, 'hydropotentialSlopeNormal', h
      call mpas_pool_get_array(hydroPool, 'waterPressureSlopeNormal', wa
      call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
      call mpas_pool_get_array(hydroPool, 'channelOpeningRate', channelO
      call mpas_pool_get_array(hydroPool, 'channelClosingRate', channelC
      call mpas_pool_get_array(hydroPool, 'channelChangeRate', channelCh
      call mpas_pool_get_array(hydroPool, 'flowParamAChannel', flowParam
      call mpas_pool_get_array(hydroPool, 'channelEffectivePressure', ch
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(hydroPool, 'flowAHydro', flowAHydro)
      call mpas_pool_get_array(hydroPool, 'effectivePressureSGH', effect
      call mpas_pool_get_array(hydroPool, 'waterFluxMask', waterFluxMask
      call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask', hydro
      call mpas_pool_get_array(hydroPool, 'channelDiffusivity', channelD
      call mpas_pool_get_array(hydroPool, 'waterThicknessEdgeUpwind', wa
      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      ! Calculate terms needed for opening (melt) rate

      where(gradMagPhiEdge < SMALL_GRADPHI)
         channelDischarge(:) = 0.0_RKIND
      elsewhere
         channelDischarge = -1.0_RKIND * Kc * channelArea**alpha_c * gra
            hydropotentialSlopeNormal
      end where

      where (waterFluxMask == 2)
         channelDischarge = 0.0_RKIND
         channelArea = 0.0_RKIND
      end where

      ! Note: an edge with only one grounded cell neighbor is called flo
      ! on those edges to allow channel discharge across GL
      where (.not. ( (li_mask_is_grounded_ice(edgeMask)) .or. (hydroMari
         channelArea = 0.0_RKIND
         channelDischarge = 0.0_RKIND
      end where

      ! Similar to waterFlux, shut off channelDischarge if no water upst
      where (waterThicknessEdgeUpwind == 0.0_RKIND)
         channelArea = 0.0_RKIND
         channelDischarge = 0.0_RKIND
      end where

      channelVelocity = channelDischarge / (channelArea + 1.0e-12_RKIND)

      ! diffusivity used only to limit channel dt right now
      where(gradMagPhiEdge < SMALL_GRADPHI)
         channelDiffusivity = 0.0_RKIND
      elsewhere
         channelDiffusivity = abs(rho_water * gravity * channelArea *  &
            Kc * channelArea**(alpha_c - 1.0_RKIND) * gradMagPhiEdge**(b
      end where

      channelMelt = (abs(channelDischarge * hydropotentialSlopeNormal) &
                  +  abs(waterFlux * hydropotentialSlopeNormal * config_
                  ) / latent_heat_ice
      ! disable channel melting above area limit
      do iEdge = 1, nEdgesSolve
         if (channelArea(iEdge) > config_SGH_chnl_area_shutoff) then
            channelMelt(iEdge) = 0.0_RKIND
         endif
      enddo
      channelPressureFreeze = -1.0_RKIND * iceMeltingPointPressureDepend
         (channelDischarge + waterFlux * config_SGH_incipient_channel_wi
         * waterPressureSlopeNormal / latent_heat_ice

      if (config_SGH_include_pressure_melt) then
         channelOpeningRate = (channelMelt - channelPressureFreeze) / rh
      else
         channelOpeningRate = channelMelt / rhoi
      endif

      ! Calculate terms needed for closing (creep) rate
      ! Need cell center quantities on edges
      do iEdge = 1, nEdgesSolve
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)

         ! Not sure if these ought to be upwind average, but using cente
         flowParamAChannel(iEdge) = 0.5_RKIND * (flowAHydro(cell1) + flo
         channelEffectivePressure(iEdge) = 0.5_RKIND * (effectivePressur
      end do
      channelClosingRate(:) = creep_coeff * channelArea(:) * flowParamAC

      where (waterFluxMask == 2)
         channelOpeningRate = 0.0_RKIND
         channelClosingRate = 0.0_RKIND
      end where

      channelChangeRate = channelOpeningRate - channelClosingRate

   !--------------------------------------------------------------------
   end subroutine update_channel


!***********************************************************************
!
!  routine evolve_channel
!
!> \brief   Evolve SGH channel area, calculate changes on cells
!> \author  Matt Hoffman
!> \date    28 July 2016
!> \details
!>  This routine updates the channel area in the subglacial hydrology mo
!>  It uses the conduit space evolution equation.
!-----------------------------------------------------------------------
   subroutine evolve_channel(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: meshPool
      real (kind=RKIND), dimension(:), pointer :: channelArea
      real (kind=RKIND), dimension(:), pointer :: channelDischarge
      real (kind=RKIND), dimension(:), pointer :: channelMelt, channelPr
      real (kind=RKIND), dimension(:), pointer :: channelChangeRate
      real (kind=RKIND), dimension(:), pointer :: divergenceChannel
      real (kind=RKIND), dimension(:), pointer :: channelAreaChangeCell
      real (kind=RKIND), dimension(:), pointer :: channelMeltInputCell
      real (kind=RKIND), pointer :: deltatSGH
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: edgeSignOnCell
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      integer, pointer :: nCellsSolve
      integer :: iCell, iEdgeOnCell, iEdge

      err = 0

      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
      call mpas_pool_get_array(hydroPool, 'channelArea', channelArea)
      call mpas_pool_get_array(hydroPool, 'channelDischarge', channelDis
      call mpas_pool_get_array(hydroPool, 'channelMelt', channelMelt)
      call mpas_pool_get_array(hydroPool, 'channelPressureFreeze', chann
      call mpas_pool_get_array(hydroPool, 'channelChangeRate', channelCh
      call mpas_pool_get_array(hydroPool, 'divergenceChannel', divergenc
      call mpas_pool_get_array(hydroPool, 'channelAreaChangeCell', chann
      call mpas_pool_get_array(hydroPool, 'channelMeltInputCell', channe
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

      ! Calculate flux divergence on cells and channel area change on ce
      divergenceChannel(:) = 0.0_RKIND  ! zero div before accumulating
      channelAreaChangeCell(:) = 0.0_RKIND  ! zero before accumulating
      channelMeltInputCell(:) = 0.0_RKIND  ! zero before accumulating
      ! loop over locally owned cells
      do iCell = 1, nCellsSolve
         ! TODO: could limit to grounded cells only
         ! compute fluxes for each edge of the cell
         do iEdgeOnCell = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(iEdgeOnCell, iCell)
            ! add on advective & diffusive fluxes
            divergenceChannel(iCell) = divergenceChannel(iCell) - channe
            channelAreaChangeCell(iCell) = channelChangeRate(iEdge) * dc
               ! < only half of channel is in this cell
            channelMeltInputCell(iCell) = 0.5_RKIND * (channelMelt(iEdge
         end do ! edges

      end do ! cells
      divergenceChannel(1:nCellsSolve) = divergenceChannel(1:nCellsSolve
      channelAreaChangeCell(1:nCellsSolve) = channelAreaChangeCell(1:nCe
      channelMeltInputCell(1:nCellsSolve) = channelMeltInputCell(1:nCell

      ! Now update channel area
      channelArea = channelChangeRate * deltatSGH + channelArea
      ! If sheet dissipation contributes to channel, there should be no 
      channelArea = max(1.0e-8_RKIND, channelArea)  ! make some tiny val

   !--------------------------------------------------------------------
   end subroutine evolve_channel


!***********************************************************************
!
!  routine shmip_timevarying_forcing
!
!> \brief   Calculate time-varying forcings for SHMIP experiments
!> \author  Matt Hoffman
!> \date    18 January 2017
!> \details
!>  This routine calculates time-varying forcings for the Subglacial
!>  Hydrology Model Intercomparison Project's Experiments C and D.
!>  I chose to include these in model source code rather than through
!>  a forcing module because 1) this allows the SHMIP analytic forcing
!>  functions to be reproduced exactly and 2) with the short hydro model
!>  time steps, using a forcing i/o module would require a lot of file
!>  reading during each run.
!-----------------------------------------------------------------------
   subroutine shmip_timevarying_forcing(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: meshPool
      character (len=StrKIND), pointer :: config_SGH_shmip_forcing
      real(kind=RKIND), pointer :: daysSinceStart
      real (kind=RKIND), dimension(:), pointer :: externalWaterInput
      real (kind=RKIND), dimension(:), pointer :: basalMeltInput
      real (kind=RKIND), dimension(:), pointer :: upperSurface
      real (kind=RKIND), dimension(:), pointer :: areaCell
      ! Test case specific variables
      real(kind=RKIND) :: ra ! relative amplitude for versions of C expe
      real(kind=RKIND) :: temperature0  ! temperature at 0m elevation fo
      real(kind=RKIND) :: DT ! temperature offset for versions of D expe

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH_shmip_forcing', c

      if (config_SGH_shmip_forcing=='none') then
         ! Default is to do nothing and skip rest of routine
         return
      endif

      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_array(meshPool, 'daysSinceStart', daysSinceStar
      call mpas_pool_get_array(hydroPool, 'externalWaterInput', external

      select case (config_SGH_shmip_forcing(1:1))  ! Check on first char
      case ('C')
         ! Note: Case C assumes that moulin locations are input via exte
         ! and have a very small value that will not affect the sum of
         ! externalWaterInput+basalMeltInput.
         ! The actual forcing is stored in basalMeltInput.  Note this is
         ! and the basal contributions combined, unlike in the other tes
         ! where I keep those separate.

         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(hydroPool, 'basalMeltInput', basalMelt

         select case (config_SGH_shmip_forcing(2:2)) ! get experiment nu
         case ('1')
            ra = 0.25_RKIND
         case ('2')
            ra = 0.5_RKIND
         case ('3')
            ra = 1.0_RKIND
         case ('4')
            ra = 2.0_RKIND
         case default
            call mpas_log_write("Unknown value for config_SGH_shmip_forc
            err = ior(err, 1)
         end select

         ! basalMeltInput calculated in SHMIP m/s units here
         where (externalWaterInput > 0.0_RKIND)
            ! 0.9/areaCell is the value being input into each moulin in 
            basalMeltInput = 0.9_RKIND / areaCell * (1.0_RKIND - ra * si
         elsewhere
            ! where the input file does not identify a moulin, set sourc
            basalMeltInput = 0.0_RKIND
         end where
         ! instructions say to zero negative values
         where (basalMeltInput < 0.0_RKIND)
            basalMeltInput = 0.0_RKIND
         end where
         ! Add in basal melting contribution specified by instructions A
         basalMeltInput = (basalMeltInput + 7.93e-11_RKIND) * 1000.0_RKI

      case ('D')
         select case (config_SGH_shmip_forcing(2:2)) ! get experiment nu
         case ('1')
            DT = -4.0_RKIND
         case ('2')
            DT = -2.0_RKIND
         case ('3')
            DT = 0.0_RKIND
         case ('4')
            DT = 2.0_RKIND
         case ('5')
            DT = 4.0_RKIND
         case default
            call mpas_log_write("Unknown value for config_SGH_shmip_forc
            err = ior(err, 1)
         end select

         call mpas_pool_get_array(geometryPool, 'upperSurface', upperSur
         temperature0 = -16.0_RKIND * cos(2.0_RKIND * pii / 365.0 * days
         externalWaterInput(:) = (upperSurface(:) * (-0.0075_RKIND) + te
           ! < the 1000 factor converts from m/s to kg/m2/s
         where (externalWaterInput < 0.0_RKIND)
            externalWaterInput = 0.0_RKIND
         end where

      case default
         call mpas_log_write("Unknown value for config_SGH_shmip_forcing
         err = ior(err, 1)
      end select


   !--------------------------------------------------------------------
   end subroutine shmip_timevarying_forcing



!***********************************************************************
!
!  routine ocean_connection_N
!
!> \brief   Calculate effective pressure assuming perfect ocean connecti
!> \author  Matt Hoffman
!> \date    02 June 2020
!> \details
!>  This routine calculates effective pressure assuming a perfect hydrol
!>  connection with the ocean.  It can be used as a simple alternative t
!>  full subglacial hydrology.
!-----------------------------------------------------------------------
   subroutine ocean_connection_N(domain)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), pointer :: rhoi, rhoo

      ! Calculate N assuming perfect ocean connection
      call mpas_log_write('Calculating N assuming perfect ocean connecti

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(hydroPool, 'effectivePressure', effect
         call mpas_pool_get_array(hydroPool, 'thickness', thickness)
         
         effectivePressure = rhoi * gravity * thickness - rhoi * gravity
         effectivePressure = max(effectivePressure, 0.0_RKIND) ! This is

         block => block % next
      end do

   !--------------------------------------------------------------------
   end subroutine ocean_connection_N


!***********************************************************************
!
!  routine calc_hydro_mask
!
!> \brief   Calculate the boundaries of the active hydrology domain
!> \author  Matt Hoffman
!> \date    24 October 2022
!> \details
!>  This routine calculates a mask of the boundaries of the active hydro
!>  If there is no waterFluxMask set around domain boundaries, then calc
!-----------------------------------------------------------------------
   subroutine calc_hydro_mask(domain)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: meshPool
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: hydroTerrestrialMarginMask
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: waterFluxMask
      integer, pointer :: nEdgesSolve
      integer, pointer :: nCells
      integer :: cell1, cell2, iEdge
      real (kind=RKIND), pointer :: config_sea_level
      integer :: wfmWarning

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask', hy
         call mpas_pool_get_array(hydroPool, 'hydroTerrestrialMarginMask
         call mpas_pool_get_array(hydroPool, 'waterFluxMask', waterFluxM
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSol
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         hydroMarineMarginMask(:) = 0
         hydroTerrestrialMarginMask(:) = 0
         wfmWarning = 0

         do iEdge = 1, nEdgesSolve
            cell1 = cellsOnEdge(1, iEdge)
            cell2 = cellsOnEdge(2, iEdge)

            !ensure no-flow conditions on edges of domain if not set up
            !in input file
            if ( ((cell1 == nCells + 1) .or. (cell2 == nCells +1 )) &
               .and. (waterFluxMask(iEdge) .ne. 2)) then
                 waterFluxMask(iEdge) = 2
                 wfmWarning = 1
            endif

            ! hydroMarineMarginMask: We are looking for edges with 1 edg
            ! Exclude no-flow boundaries
            if ( (li_mask_is_grounded_ice(cellMask(cell1))) .and. &
                 (li_mask_is_floating_ice(cellMask(cell2)) .or. &
                 ((bedTopography(cell2) < config_sea_level) .and. (.not.
                  .and. (waterFluxMask(iEdge) .ne. 2) ) then
               hydroMarineMarginMask(iEdge) = 1
            elseif ( (li_mask_is_grounded_ice(cellMask(cell2))) .and. &
                     (li_mask_is_floating_ice(cellMask(cell1)) .or. &
                     ((bedTopography(cell1) < config_sea_level) .and. (.
                     .and. (waterFluxMask(iEdge) .ne. 2) ) then
               hydroMarineMarginMask(iEdge) = 1
            endif

            ! hydroTerrestrialMarginMask: Look for edges with 1 cell on 
            ! Exclude no-flow boundaries
            if ((li_mask_is_grounded_ice(cellMask(cell1))) .and. ( .not.
               .and. (bedTopography(cell2) >= config_sea_level) &
               .and. (waterFluxMask(iEdge) .ne. 2) ) then
               hydroTerrestrialMarginMask(iEdge) = 1
            elseif ((li_mask_is_grounded_ice(cellMask(cell2))) .and. ( .
               .and. (bedTopography(cell1) >= config_sea_level) &
               .and. (waterFluxMask(iEdge) .ne. 2) ) then
               hydroTerrestrialMarginMask(iEdge) = 1
            endif
         enddo

         block => block % next
      end do

      if (wfmWarning == 1) then
         call mpas_log_write('Changing waterFluxMask to enforce no-flow 
      endif
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'hydroMarineMarginMask')
      call mpas_dmpar_field_halo_exch(domain, 'hydroTerrestrialMarginMas
      call mpas_dmpar_field_halo_exch(domain, 'waterFluxMask')
      call mpas_timer_stop("halo updates")

   !--------------------------------------------------------------------
   end subroutine calc_hydro_mask
   

!***********************************************************************
!
!  routine calc_iceThicknessHydro
!
!> \brief   Calculate version of ice thickness used by hydrology model
!> \author  Alex Hager
!> \date    7 June 2023
!> \details
!> This routine calculates a modified ice thickness that is altered to 
!> avoid local minima in hydropotential
!-----------------------------------------------------------------------
   subroutine calc_iceThicknessHydro(block, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pools pointers
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: meshPool
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: iceThicknessHydro
      real (kind=RKIND), dimension(:), pointer :: upperSurface
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, pointer :: nCells
      integer, dimension(:), pointer :: nEdgesOnCell
      integer :: iCell
      integer :: jCell
      integer :: iNeighbor
      real (kind=RKIND) :: maxNeighborHeight
      real (kind=RKIND) :: minNeighborHeight
      real (kind=RKIND) :: meanNeighborHeight
      real (kind=RKIND) :: totalNeighborHeight
      real (kind=RKIND) :: totalArea
      real (kind=RKIND), parameter :: bigValue = 1.0e6_RKIND
      real (kind=RKIND), parameter :: bigNegativeValue = -1.0e6_RKIND
      logical, pointer :: config_SGH_use_iceThicknessHydro
      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(hydroPool, 'iceThicknessHydro', iceThickn
      call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurfac
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_config(liConfigs, 'config_SGH_use_iceThicknessH

      iceThicknessHydro = thickness 

      !iceThicknessHydro is equivalent to thickness if
      !config_SGH_use_iceThicknessHydro is false. Default is to alter
      !ice thickness

      if (config_SGH_use_iceThicknessHydro) then
         do iCell = 1, nCells

            if (li_mask_is_grounded_ice(cellMask(iCell))) then !identify
               
                  maxNeighborHeight = bigNegativeValue !initialize
                  minNeighborHeight = bigValue
                  
                  totalNeighborHeight = 0.0_RKIND
                  totalArea = 0.0_RKIND

                  do jCell = 1, nEdgesOnCell(iCell)
                  
                     iNeighbor = cellsOnCell(jCell,iCell)

                     !Only include neighbor cell in averaging if it cont
                     if ((li_mask_is_grounded_ice(cellMask(iNeighbor))))

                         minNeighborHeight = min(minNeighborHeight, uppe

                         maxNeighborHeight = max(maxNeighborHeight, uppe

                         totalNeighborHeight = totalNeighborHeight + upp

                         totalArea = totalArea + areaCell(iNeighbor)
                         
                     endif
                  end do
                  
                  if ((totalNeighborHeight == 0.0_RKIND) .or. (totalArea
                     meanNeighborHeight = upperSurface(iCell) !no smooth
                  else
                     meanNeighborHeight = totalNeighborHeight / totalAre
                  endif

                  !only adjust surface elevation if cell is local minimu
                  !maximum
                  if ((upperSurface(iCell) < minNeighborHeight) &
                          .and. (minNeighborHeight < bigValue)) then

                     iceThicknessHydro(iCell) = meanNeighborHeight - bed

                  elseif ((upperSurface(iCell) > maxNeighborHeight) &
                          .and. (maxNeighborHeight > bigNegativeValue)) 

                     iceThicknessHydro(iCell) = meanNeighborHeight - bed

                  endif

                  !avoid negatives, default to original thickness
                  if (iceThicknessHydro(iCell) < 0.0_RKIND) then
                     iceThicknessHydro(iCell) = thickness(iCell)
                  endif
            endif
         enddo
      endif

   end subroutine calc_iceThicknessHydro

!***********************************************************************
!
!  routine calc_gl_total
!
!> \brief   Calculate total grounding line discharge on
!           adjacent ocean cell
!> \author  Alex Hager
!> \date    27 March 2024
!> \details Find the total amount of freshwater entering the first ocean
!-----------------------------------------------------------------------
   subroutine calc_gl_totals(block, err)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: meshPool

      real (kind=RKIND), dimension(:), pointer :: distGroundingLineDisch
      real (kind=RKIND), dimension(:), pointer :: chnlGroundingLineDisch
      real (kind=RKIND), dimension(:), pointer :: totalGroundingLineDisc
      real (kind=RKIND), dimension(:), pointer :: channelDischarge
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer iEdge, cell1, cell2
      integer, pointer :: nEdgesSolve
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND) :: distGroundingLineDischargeEdge
      real (kind=RKIND) :: chnlGroundingLineDischargeEdge
      real (kind=RKIND) :: totalGroundingLineDischargeEdge

      err = 0

      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_array(hydroPool, 'distGroundingLineDischargeCel
      call mpas_pool_get_array(hydroPool, 'chnlGroundingLineDischargeCel
      call mpas_pool_get_array(hydroPool, 'totalGroundingLineDischargeCe
      call mpas_pool_get_array(hydroPool, 'channelDischarge', channelDis
      call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask', hydro
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      distGroundingLineDischargeCell(:) = 0.0_RKIND
      chnlGroundingLineDischargeCell(:) = 0.0_RKIND
      totalGroundingLineDischargeCell(:) = 0.0_RKIND

      do iEdge = 1, nEdgesSolve

         if (hydroMarineMarginMask(iEdge) == 1) then

            cell1 = cellsOnEdge(1, iEdge)
            cell2 = cellsOnEdge(2, iEdge)

            !calculate totals at each grounding line edge
            distGroundingLineDischargeEdge = abs(waterFlux(iEdge) * dvEd
            chnlGroundingLineDischargeEdge = abs(channelDischarge(iEdge)
            totalGroundingLineDischargeEdge = distGroundingLineDischarge

            !Assign sum of edge totals to adjacent ungrounded cell
            if (li_mask_is_grounded_ice(cellMask(cell1))) then
               distGroundingLineDischargeCell(cell2) = distGroundingLine
               chnlGroundingLineDischargeCell(cell2) = chnlGroundingLine
               totalGroundingLineDischargeCell(cell2) = totalGroundingLi
            elseif (li_mask_is_grounded_ice(cellMask(cell2))) then
               distGroundingLineDischargeCell(cell1) = distGroundingLine
               chnlGroundingLineDischargeCell(cell1) = chnlGroundingLine
               totalGroundingLineDischargeCell(cell1) = totalGroundingLi
            endif
         endif
      enddo
   end subroutine calc_gl_totals

!***********************************************************************
!
!  routine calc_waterPressureSmooth
!
!> \brief   Calculate smoothed version of waterPressure used for calcula
!>          of waterPressureSlopeNormal
!> \author  Alex Hager
!> \date    29 February 2024
!> \details Creates a smoothed version of waterPressure, called waterPre
!>          that is used for calculation of waterPressureSlopeNormal.
!>          This is necessary to increase stability with channelPressure
!>          with spatially variable bedTopography and upperSurface. wate
!>          an area-weighted average of the current cells and its neighb
!>          perform multiple iterations of smoothing by adjusting
!>          config_SGH_iter_smooth_waterPressureSlopeNormal
!-----------------------------------------------------------------------
   subroutine calc_waterPressureSmooth(block,err)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block    !< Input/Output: bloc

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: waterPressureSmooth
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), allocatable :: pressureField
      real(kind=RKIND) :: totalPressure
      real(kind=RKIND) :: totalArea
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, pointer :: nTimesSmooth
      integer, pointer :: nCells
      integer :: iCell, jEdge
      integer :: iNeighbor 
      integer :: iter

      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_config(liConfigs, 'config_SGH_iter_smooth_water
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(hydroPool, 'waterPressureSmooth', waterPr
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      allocate(pressureField(nCells+1))

      waterPressureSmooth = waterPressure
      pressureField = waterPressure

      do iter = 1, nTimesSmooth !May need to iterate to smooth properly

         do iCell = 1, nCells
            if (li_mask_is_grounded_ice(cellMask(iCell))) then !smooth o

               totalPressure = pressureField(iCell)*areaCell(iCell) 
               totalArea = areaCell(iCell)
          
               do jEdge = 1, nEdgesOnCell(iCell)
                  iNeighbor = cellsOnCell(jEdge,iCell)

                  if ((li_mask_is_grounded_ice(cellMask(iNeighbor)))) th

                     totalPressure = totalPressure + pressureField(iNeig

                     totalArea = totalArea + areaCell(iNeighbor)
                  endif
               end do
          
               waterPressureSmooth(iCell) = totalPressure / totalArea !a
            endif
         end do
         pressureField = waterPressureSmooth
      end do
      
      deallocate(pressureField)
   end subroutine calc_waterPressureSmooth

end module li_subglacial_hydro
