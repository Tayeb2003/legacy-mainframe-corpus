! Copyright (c) 2016-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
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
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: tillWaterThickness
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: tillMax
      real (kind=RKIND), pointer :: rhoi, rhoo
      real (kind=RKIND), pointer :: config_sea_level
      integer, pointer :: config_num_halos
      integer :: err_tmp


      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      if (.not. config_SGH) then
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

         ! Until init is done properly, make this tiny.  It will be upda
         ! TODO: Set time step appropriately on first subcycle of init
         deltatSGH = 1.0e-4_RKIND ! in seconds

         ! remove invalid values - not necessary on restart, but shouldn
         call mpas_pool_get_array(hydroPool, 'waterThickness', waterThic
         waterThickness = max(0.0_RKIND, waterThickness)

         call mpas_pool_get_array(hydroPool, 'tillWaterThickness', tillW
         tillWaterThickness = max(0.0_RKIND, tillWaterThickness)
         tillWaterThickness = min(tillMax, tillWaterThickness)

         call mpas_pool_get_array(hydroPool, 'waterPressure', waterPress
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         waterPressure = max(0.0_RKIND, waterPressure)
         waterPressure = min(waterPressure, rhoi * gravity * thickness)
         ! set pressure correctly under floating ice and open ocean
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         where ( (li_mask_is_floating_ice(cellMask)) .or. &
                 ( (.not. li_mask_is_ice(cellMask)) .and. (bedTopography
            waterPressure = rhoo * gravity * (config_sea_level - bedTopo
         end where

         ! Mask needs to be initialized for pressure calcs to be correct
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)
         ! Initialize diagnostic pressure variables
         call calc_pressure_diag_vars(block, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do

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
      logical, pointer :: config_SGH_chnl_active
      character (len=StrKIND), pointer :: config_SGH_basal_melt
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: velocityPool
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:,:), pointer :: temperature, flowPar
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
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), pointer :: waterVelocity
      real (kind=RKIND), dimension(:), pointer :: waterVelocityCellX
      real (kind=RKIND), dimension(:), pointer :: waterVelocityCellY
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
      integer :: iCell, iEdge, iEdgeOnCell
      real (kind=RKIND) :: timeLeft ! subcycling time remaining until ma
      integer :: numSubCycles ! number of subcycles
      integer :: err_tmp



      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      if (.not. config_SGH) then
         ! If SGH is not active, skip everything
         return
      endif

      call mpas_log_write('Beginning subglacial hydro solve.')
      call mpas_pool_get_config(liConfigs, 'config_SGH_chnl_active', con
      call mpas_pool_get_config(liConfigs, 'config_SGH_till_drainage', C
      call mpas_pool_get_config(liConfigs, 'config_SGH_till_max', tillMa
      call mpas_pool_get_config(liConfigs, 'config_SGH_basal_melt', conf

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(thermalPool, 'temperature', temperatur
         call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)

         call li_calculate_flowParamA(meshPool, temperature, thickness, 
         err = ior(err, err_tmp)

         block => block % next
      end do

      ! initialize while loop
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_array(meshPool, 'deltat', masterDeltat)
      timeLeft = masterDeltat  ! in seconds
      numSubCycles = 0
      ! =============
      ! =============
      ! =============
      ! subcycle hydro model until master dt is reached
      ! =============
      ! =============
      ! =============
      do while (timeLeft > 0.0_RKIND)
      numSubCycles = numSubCycles + 1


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
             basalMeltInput = -1.0 * groundedBasalMassBal ! TODO: Ensure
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

         ! SHMIP forcing will override basalMeltInput.
         call shmip_timevarying_forcing(block, err_tmp)
         err = ior(err, err_tmp)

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


      ! =============
      ! Update Channel fields
      ! =============
      if (config_SGH_chnl_active) then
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
         call mpas_timer_stop("halo updates")
      endif


      ! =============
      ! Calculate adaptive time step
      ! =============
      call check_timestep(domain, timeLeft, err_tmp)
      err = ior(err, err_tmp)


      ! =============
      ! Compute flux divergence
      ! =============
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


      ! =============
      ! Update channel area now that we have time step
      ! =============
      if (config_SGH_chnl_active) then
         block => domain % blocklist
         do while (associated(block))

            call evolve_channel(block, err_tmp)
            err = ior(err, err_tmp)

            block => block % next
         end do
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'divergenceChannel')
         call mpas_dmpar_field_halo_exch(domain, 'channelAreaChangeCell'
         call mpas_dmpar_field_halo_exch(domain, 'channelArea')
         call mpas_timer_stop("halo updates")
      endif


      ! =============
      ! Calculate pressure field
      ! =============
      block => domain % blocklist
      do while (associated(block))

         call calc_pressure(block, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do


      ! =============
      ! Update water layer thickness
      ! =============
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
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         waterThicknessOld = waterThickness
         waterThickness = waterThicknessOld + deltatSGH * ( (basalMeltIn
             - divergenceChannel - channelAreaChangeCell  &
             - (Wtill - WtillOld) / deltatSGH)
         waterThickness = waterThickness * li_mask_is_grounded_ice_int(c
         waterThickness = max(0.0_RKIND, waterThickness)
         divergence = divergence * li_mask_is_grounded_ice_int(cellMask)
         waterThicknessTendency = (waterThickness - waterThicknessOld) /

         block => block % next
      end do


      ! =============
      ! =============
      ! =============
      end do  ! while timeLeft>0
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
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseVert
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: waterThicknessEdge
      real (kind=RKIND), dimension(:), pointer :: waterThicknessEdgeUpwi
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseSlop
      real (kind=RKIND), dimension(:), pointer :: waterPressureSlopeNorm
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseSlop
      real (kind=RKIND), dimension(:), pointer :: gradMagPhiEdge
      real (kind=RKIND), dimension(:), pointer :: effectiveConducEdge
      real (kind=RKIND), dimension(:), pointer :: diffusivity
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: waterVelocity
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: waterFluxAdvec
      real (kind=RKIND), dimension(:), pointer :: waterFluxDiffu
      integer, dimension(:), pointer :: waterFluxMask
      integer, dimension(:,:), pointer :: edgeSignOnCell
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: edgeMask
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: verticesOnEdge
      integer, dimension(:,:), pointer :: baryCellsOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: baryWeightsOnVertex
      real (kind=RKIND), pointer :: alpha, beta
      real (kind=RKIND), pointer :: conduc_coeff
      character (len=StrKIND), pointer :: config_SGH_tangent_slope_calcu
      integer, pointer :: nEdges
      integer, pointer :: nCells
      integer, pointer :: nVertices
      integer :: iEdge, cell1, cell2
      real (kind=RKIND) :: velSign
      integer :: numGroundedCells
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
      call mpas_pool_get_config(liConfigs, 'config_SGH_tangent_slope_cal

      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(hydroPool, 'hydropotentialBase', hydropot
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(hydroPool, 'waterThicknessEdge', waterThi
      call mpas_pool_get_array(hydroPool, 'waterThicknessEdgeUpwind', wa
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseSlopeNormal
      call mpas_pool_get_array(hydroPool, 'waterPressureSlopeNormal', wa
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseSlopeTangen
      call mpas_pool_get_array(hydroPool, 'gradMagPhiEdge', gradMagPhiEd
      call mpas_pool_get_array(hydroPool, 'effectiveConducEdge', effecti
      call mpas_pool_get_array(hydroPool, 'diffusivity', diffusivity)
      call mpas_pool_get_array(hydroPool, 'waterVelocity', waterVelocity
      call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
      call mpas_pool_get_array(hydroPool, 'waterFluxAdvec', waterFluxAdv
      call mpas_pool_get_array(hydroPool, 'waterFluxDiffu', waterFluxDif
      call mpas_pool_get_array(hydroPool, 'waterFluxMask', waterFluxMask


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
         waterPressureSlopeNormal(iEdge) = (waterPressure(cell2) - water
      end do


      ! Calculate tangent slope of hydropotentialBase - three possible m

      ! Calculate hydropotentialBaseVertex if needed
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseVertex', hy
      select case (trim(config_SGH_tangent_slope_calculation))
      case ('from_vertex_barycentric')
         call mpas_pool_get_array(meshPool, 'baryCellsOnVertex', baryCel
         call mpas_pool_get_array(meshPool, 'baryWeightsOnVertex', baryW
         call mpas_cells_to_points_using_baryweights(meshPool, baryCells
              baryWeightsOnVertex(:, 1:nVertices), hydropotentialBase, h
              err = ior(err, err_tmp)
      case ('from_vertex_barycentric_kiteareas')
         call li_cells_to_vertices_1dfield_using_kiteAreas(meshPool, hyd
      end select

      ! Now perform tangent slope calculation based on method chosen
      select case (trim(config_SGH_tangent_slope_calculation))
      case ('from_vertex_barycentric', 'from_vertex_barycentric_kitearea
         call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOn
         do iEdge = 1, nEdges
            ! Only calculate slope for edges that have ice on at least o
            if ( li_mask_is_ice(edgeMask(iEdge)) ) then
               hydropotentialBaseSlopeTangent(iEdge) = ( hydropotentialB
                     hydropotentialBaseVertex(verticesOnEdge(2,iEdge)) )
            else
               hydropotentialBaseSlopeTangent(iEdge) = 0.0_RKIND
            endif
         end do  ! edges
      case ('from_normal_slope')
         call mpas_tangential_vector_1d(hydropotentialBaseSlopeNormal, m
                  includeHalo=.false., tangentialVector=hydropotentialBa
      case default
         call mpas_log_write('Invalid value for config_SGH_tangent_slope
         err = 1
      end select

      ! calculate magnitude of gradient of Phi
      gradMagPhiEdge = sqrt(hydropotentialBaseSlopeNormal**2 + hydropote

      ! calculate effective conductivity on edges
      ! OLD: USE REGULARIZATION:  effectiveConducEdge(:) = conduc_coeff 
      ! Do not calculate the conductivity where it is tiny to avoid blow
      where(gradMagPhiEdge < 0.01_RKIND)
         effectiveConducEdge(:) = 0.0_RKIND
      elsewhere
         effectiveConducEdge(:) = conduc_coeff * waterThicknessEdge(:)**
      end where

      ! calculate diffusivity on edges
      diffusivity(:) = rho_water * gravity * effectiveConducEdge(:) * wa

      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)
         waterVelocity(iEdge) = -1.0_RKIND * effectiveConducEdge(iEdge) 
         velSign = sign(1.0_RKIND, waterVelocity(iEdge))
         waterThicknessEdgeUpwind(iEdge) = max(velSign * waterThickness(
                     velSign * (-1.0_RKIND) * waterThickness(cell2))

         ! advective flux
         waterFluxAdvec(iEdge) = waterVelocity(iEdge) * waterThicknessEd

         ! diffusive flux
         numGroundedCells = li_mask_is_grounded_ice_int(cellMask(cell1))
         if (numGroundedCells < 2) then
            waterFluxDiffu(iEdge) = 0.0_RKIND
         else
            waterFluxDiffu(iEdge) = -1.0_RKIND * diffusivity(iEdge) * (w
               / dcEdge(iEdge)
         endif
      end do
      where (waterFluxMask == 2)
         waterFluxAdvec = 0.0_RKIND
         waterFluxDiffu = 0.0_RKIND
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
   subroutine check_timestep(domain, timeLeft, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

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
      logical, pointer :: config_SGH_chnl_active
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


      err = 0
      err_tmp = 0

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

         ! Calculate advective CFL-limited time step
         dtSGHadvecBlock = 0.5_RKIND * minval(dcEdge(1:nEdgesSolve) / (a
            + 1.0e-12_RKIND))  ! regularize
         dtSGHadvecProc = min(dtSGHadvecProc, dtSGHadvecBlock)

         ! Calculate diffusive CFL-limited time step
         dtSGHdiffuBlock = 0.25_RKIND * minval(dcEdge(1:nEdgesSolve)**2 
         dtSGHdiffuProc = min(dtSGHdiffuProc, dtSGHdiffuBlock)

         ! Calculate pressure limited time step
         dtSGHpressureBlock = 1.0_RKIND * minval(porosity * dcEdge(1:nEd
                   / (2.0_RKIND * diffusivity(1:nEdgesSolve) + 1.0e-12_R
         dtSGHpressureProc = min(dtSGHpressureProc, dtSGHpressureBlock)

         if (config_SGH_chnl_active) then
            ! Calculate channel advection limited time step
            dtSGHadvecChanBlock = 0.5_RKIND * minval(dcEdge(1:nEdgesSolv
            dtSGHadvecChanProc = min(dtSGHadvecChanProc, dtSGHadvecChanB
            ! Calculate channel diffusion limited time step
            dtSGHdiffuChanBlock = 0.25_RKIND * minval(dcEdge(1:nEdgesSol
            dtSGHdiffuChanProc = min(dtSGHdiffuChanProc, dtSGHdiffuChanB
         endif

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

      ! Find smallest of 3 or 5 limiting time steps
      proposedDt = min(deltatSGHadvec, deltatSGHdiffu, deltatSGHpressure
      if (config_SGH_chnl_active) then
         proposedDt = min(proposedDt, deltatSGHadvecChannel, deltatSGHdi
      endif
      proposedDt = proposedDt * CFLfraction


      ! Write out dt info on the final subcycle
      if (proposedDt >= timeLeft) then
         if (config_SGH_chnl_active) then
            call mpas_log_write("deltatSGH: used=$r, advec=$r, diffu=$r,
              realArgs=(/deltatSGH, deltatSGHadvec, deltatSGHdiffu, delt
         else
            call mpas_log_write("deltatSGH: used=$r, advec=$r, diffu=$r,
              realArgs=(/deltatSGH, deltatSGHadvec, deltatSGHdiffu, delt
         endif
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
      endif
      if (config_SGH_chnl_active .and. (deltatSGH > deltatSGHdiffuChanne
         call mpas_log_write("deltatSGH > deltatSGHdiffuChannel  $r > $r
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
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: zeroOrderSum
      real (kind=RKIND), dimension(:), pointer :: closingRate
      real (kind=RKIND), dimension(:), pointer :: openingRate
      real (kind=RKIND), dimension(:), pointer :: basalMeltInput
      real (kind=RKIND), dimension(:), pointer :: externalWaterInput
      real (kind=RKIND), dimension(:), pointer :: Wtill, WtillOld
      real (kind=RKIND), dimension(:), pointer :: divergence
      real (kind=RKIND), dimension(:), pointer :: basalSpeed
      real (kind=RKIND), dimension(:,:), pointer :: flowParamA
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: divergenceChannel
      real (kind=RKIND), dimension(:), pointer :: channelAreaChangeCell
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltatSGH
      real (kind=RKIND), pointer :: bedRough, bedRoughMax
      real (kind=RKIND), pointer :: rhoi
      real (kind=RKIND), pointer :: creepCoeff
      real (kind=RKIND), pointer :: porosity
      integer, pointer :: nVertLevels
      character (len=StrKIND), pointer :: config_SGH_pressure_calc
      real (kind=RKIND), pointer :: config_sea_level
      real (kind=RKIND), pointer :: rhoo
      integer :: err_tmp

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

      call mpas_pool_get_array(hydroPool, 'effectivePressure', effective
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
      call mpas_pool_get_array(velocityPool, 'basalSpeed', basalSpeed)
      call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra

      openingRate(:) = bedRough * basalSpeed(:) * (bedRoughMax - waterTh
      !openingRate(:) = bedRough * basalSpeed(:) * (bedRoughMax - waterT
      !   basalMeltInput(:) / rhoi  ! Hewitt 2011 opening
      openingRate = max(0.0_RKIND, openingRate)

      closingRate(:) = creepCoeff * flowParamA(nVertLevels, :) * effecti
!      closingRate(:) = waterThickness(:) * effectivePressure(:) / 1.0e1
!          ! Hewitt 2011 creep closure form.  Denominator is ice viscosi

      zeroOrderSum = closingRate - openingRate + (basalMeltInput + exter
         (Wtill - WtillOld) / deltatSGH

      waterPressureOld = waterPressure

      select case (trim(config_SGH_pressure_calc))
      case ('cavity')

         where (li_mask_is_floating_ice(cellMask))
            waterPressure = rhoi * gravity * thickness
         elsewhere (.not. li_mask_is_ice(cellMask))
            waterPressure = 0.0_RKIND
         elsewhere
            waterPressure = (zeroOrderSum - divergence - divergenceChann
         end where

      case ('overburden')
         where (li_mask_is_floating_ice(cellMask))
            waterPressure = rhoi * gravity * thickness
         elsewhere (.not. li_mask_is_ice(cellMask))
            waterPressure = 0.0_RKIND
         elsewhere
            waterPressure = rhoi * gravity * thickness
         end where

      case default
         call mpas_log_write("Invalid option specified for config_SGH_pr
         err = ior(err, 1)
      end select

      waterPressure = max(0.0_RKIND, waterPressure)
      waterPressure = min(waterPressure, rhoi * gravity * thickness)
      ! set pressure correctly under floating ice and open ocean
      where ( (li_mask_is_floating_ice(cellMask)) .or. &
              ((.not. li_mask_is_ice(cellMask)) .and. (bedTopography < c
         waterPressure = rhoo * gravity * (config_sea_level - bedTopogra
      end where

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
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: waterPressure
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBase
      real (kind=RKIND), dimension(:), pointer :: waterThickness
      real (kind=RKIND), dimension(:), pointer :: hydropotential
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: config_sea_level

      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhoo)

      call mpas_pool_get_array(hydroPool, 'effectivePressure', effective
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(hydroPool, 'waterPressure', waterPressure
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(hydroPool, 'hydropotentialBase', hydropot
      call mpas_pool_get_array(hydroPool, 'waterThickness', waterThickne
      call mpas_pool_get_array(hydroPool, 'hydropotential', hydropotenti
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      effectivePressure = rhoi * gravity * thickness - waterPressure  ! 
      where (.not. li_mask_is_ice(cellmask))
         effectivePressure = 0.0_RKIND  ! zero effective pressure where 
      end where

      hydropotentialBase = rho_water * gravity * bedTopography + waterPr
      ! This is still correct under ice shelves/open ocean because water
      ! Note this leads to a nonuniform hydropotential at sea level that
      ! That is what we want because we use this as a boundary condition
      ! and we want the subglacial system to feel the pressure of the oc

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
!!      type (mpas_pool_type), pointer :: geometryPool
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
      logical, pointer :: config_SGH_include_pressure_melt

      real (kind=RKIND), dimension(:), pointer :: channelArea
      real (kind=RKIND), dimension(:), pointer :: channelMelt
      real (kind=RKIND), dimension(:), pointer :: channelPressureFreeze
      real (kind=RKIND), dimension(:), pointer :: channelDischarge
      real (kind=RKIND), dimension(:), pointer :: channelVelocity
      real (kind=RKIND), dimension(:), pointer :: gradMagPhiEdge
      real (kind=RKIND), dimension(:), pointer :: waterFlux
      real (kind=RKIND), dimension(:), pointer :: hydropotentialBaseSlop
      real (kind=RKIND), dimension(:), pointer :: waterPressureSlopeNorm
      real (kind=RKIND), dimension(:), pointer :: channelOpeningRate
      real (kind=RKIND), dimension(:), pointer :: channelClosingRate
      real (kind=RKIND), dimension(:), pointer :: channelChangeRate
      real (kind=RKIND), dimension(:), pointer :: flowParamAChannel
      real (kind=RKIND), dimension(:), pointer :: channelEffectivePressu
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: channelDiffusivity
      integer, dimension(:), pointer :: waterFluxMask
      integer, dimension(:), pointer :: edgeMask
      real (kind=RKIND), dimension(:,:), pointer :: flowParamA
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: nVertLevels

      integer, pointer :: nEdgesSolve
      integer :: iEdge, cell1, cell2


      err = 0

      ! Get pools things
      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
!      call mpas_pool_get_subpool(block % structs, 'geometry', geometryP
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

      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      call mpas_pool_get_array(hydroPool, 'channelArea', channelArea)
      call mpas_pool_get_array(hydroPool, 'channelMelt', channelMelt)
      call mpas_pool_get_array(hydroPool, 'channelPressureFreeze', chann
      call mpas_pool_get_array(hydroPool, 'channelDischarge', channelDis
      call mpas_pool_get_array(hydroPool, 'channelVelocity', channelVelo
      call mpas_pool_get_array(hydroPool, 'gradMagPhiEdge', gradMagPhiEd
      call mpas_pool_get_array(hydroPool, 'hydropotentialBaseSlopeNormal
      call mpas_pool_get_array(hydroPool, 'waterPressureSlopeNormal', wa
      call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
      call mpas_pool_get_array(hydroPool, 'channelOpeningRate', channelO
      call mpas_pool_get_array(hydroPool, 'channelClosingRate', channelC
      call mpas_pool_get_array(hydroPool, 'channelChangeRate', channelCh
      call mpas_pool_get_array(hydroPool, 'flowParamAChannel', flowParam
      call mpas_pool_get_array(hydroPool, 'channelEffectivePressure', ch
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA)
      call mpas_pool_get_array(hydroPool, 'effectivePressure', effective
      call mpas_pool_get_array(hydroPool, 'waterFluxMask', waterFluxMask
      call mpas_pool_get_array(hydroPool, 'channelDiffusivity', channelD
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)

      ! Calculate terms needed for opening (melt) rate

      where(gradMagPhiEdge < 0.01_RKIND)
         channelDischarge(:) = 0.0_RKIND
      elsewhere
         channelDischarge = -1.0_RKIND * Kc * channelArea**alpha_c * gra
      end where

      where (waterFluxMask == 2)
         channelDischarge = 0.0_RKIND
         channelArea = 0.0_RKIND
      end where

      ! Note: an edge with only one grounded cell neighbor is called flo
      where (.not. ( (li_mask_is_grounded_ice(edgeMask)) .or. (li_mask_i
         channelArea = 0.0_RKIND
         channelDischarge = 0.0_RKIND
      end where

      channelVelocity = channelDischarge / (channelArea + 1.0e-12_RKIND)

      ! diffusivity used only to limit channel dt right now
      where(gradMagPhiEdge < 0.01_RKIND)
         channelDiffusivity = 0.0_RKIND
      elsewhere
         channelDiffusivity = abs(rho_water * gravity * channelArea *  &
            Kc * channelArea**(alpha_c - 1.0_RKIND) * gradMagPhiEdge**(b
      end where

      channelMelt = (abs(channelDischarge * hydropotentialBaseSlopeNorma
                  +  abs(waterFlux * hydropotentialBaseSlopeNormal * con
                  ) / latent_heat_ice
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
         flowParamAChannel(iEdge) = 0.5_RKIND * ( flowParamA(nVertLevels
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
      real (kind=RKIND), dimension(:), pointer :: channelChangeRate
      real (kind=RKIND), dimension(:), pointer :: divergenceChannel
      real (kind=RKIND), dimension(:), pointer :: channelAreaChangeCell
      real (kind=RKIND), pointer :: deltatSGH
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: edgeSignOnCell
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      integer, pointer :: nCellsSolve
      integer :: iCell, iEdgeOnCell, iEdge

      call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_array(hydroPool, 'deltatSGH', deltatSGH)
      call mpas_pool_get_array(hydroPool, 'channelArea', channelArea)
      call mpas_pool_get_array(hydroPool, 'channelDischarge', channelDis
      call mpas_pool_get_array(hydroPool, 'channelChangeRate', channelCh
      call mpas_pool_get_array(hydroPool, 'divergenceChannel', divergenc
      call mpas_pool_get_array(hydroPool, 'channelAreaChangeCell', chann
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
      ! loop over locally owned cells
      do iCell = 1, nCellsSolve
         ! TODO: could limit to grounded cells only
         ! compute fluxes for each edge of the cell
         do iEdgeOnCell = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(iEdgeOnCell, iCell)
            ! add on advective & diffusive fluxes
            divergenceChannel(iCell) = divergenceChannel(iCell) - channe
            channelAreaChangeCell(iCell) = channelChangeRate(iEdge) * dc
         end do ! edges
      end do ! cells
      divergenceChannel(1:nCellsSolve) = divergenceChannel(1:nCellsSolve
      channelAreaChangeCell(1:nCellsSolve) = channelAreaChangeCell(1:nCe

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
         where (externalWaterInput < 0.0_RKIND)
            externalWaterInput = 0.0_RKIND
         end where

      case default
         call mpas_log_write("Unknown value for config_SGH_shmip_forcing
         err = ior(err, 1)
      end select


   !--------------------------------------------------------------------
   end subroutine shmip_timevarying_forcing


end module li_subglacial_hydro
