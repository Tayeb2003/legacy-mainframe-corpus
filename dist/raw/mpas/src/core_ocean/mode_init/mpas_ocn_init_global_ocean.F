! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_global_ocean
!
!> \brief MPAS ocean initialize case -- Global Ocean
!> \author Doug Jacobsen
!> \date   03/04/2014
!> \details
!>  This module contains the routines for initializing the
!>  the global ocean test case
!
!-----------------------------------------------------------------------

module ocn_init_global_ocean

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_io
   use mpas_io_streams
   use mpas_stream_manager
   use mpas_timekeeping
   use mpas_dmpar

   use ocn_constants
   use ocn_equation_of_state
   use ocn_init_cell_markers
   use ocn_init_vertical_grids
   use ocn_init_interpolation
   use ocn_init_ssh_and_landIcePressure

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

   public :: ocn_init_setup_global_ocean, &
             ocn_init_validate_global_ocean

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! 2D input variables.
   ! Note Tracer and ecosys variables may have different original grids.
   integer :: nLatTracer, nLonTracer, nDepthTracer
   integer :: nLonEcosys, nLatEcosys, nDepthEcosys
   integer :: nDepthOutput, nTimes

   ! 3D input variables
   integer :: nLatWind, nLonWind
   integer :: nLatTopo, nLonTopo
   integer :: nLonSW, nLatSW
   integer :: nLatLandIceThk, nLonLandIceThk

   type (field1DReal) :: depthOutput
   type (field1DReal) :: tracerLat, tracerLon, tracerDepth
   type (field1DReal) :: windLat, windLon
   type (field1DReal) :: topoLat, topoLon
   type (field1DReal) :: swDataLat, swDataLon
   type (field1DReal) :: landIceThkLat, landIceThkLon

   type (field2DReal) :: topoIC, zonalWindIC, meridionalWindIC, chloroph
   type (field2DReal) :: landIceThkIC, landIceDraftIC
   type (field2DReal) :: oceanFracIC, landIceFracIC, groundedFracIC

   type (field3DReal) :: tracerIC, ecosysForcingIC

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean
!
!> \brief   Setup for global ocean test case
!> \author  Mark Petersen, Doug Jacobsen, Xylar Asay-Davis
!> \date    12/29/2016
!> \details
!>  This routine sets up the initial conditions for the global ocean tes
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_global_ocean(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      type (mpas_pool_type), pointer :: meshPool, forcingPool, statePool
      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration, con
                                          config_global_ocean_ecosys_fil

      character (len=StrKIND) :: interpTracerName

      type (block_type), pointer :: block_ptr

      logical, pointer :: config_global_ocean_cull_inland_seas
      logical, pointer :: config_global_ocean_depress_by_land_ice

      logical, pointer :: on_a_sphere

      type (mpas_pool_type), pointer :: ecosysAuxiliary  ! additional ec

      real (kind=RKIND), dimension(:), pointer :: PH_PREV, PH_PREV_ALT_C
      real (kind=RKIND), dimension(:, :), pointer :: PH_PREV_3D, PH_PREV
      real (kind=RKIND), dimension(:, :), pointer :: FESEDFLUX

      integer, dimension(:), pointer :: maxLevelCell

      real (kind=RKIND), dimension(:, :, :), pointer :: ecosysTracers, a
           DMSTracers, MacroMoleculesTracers
      integer, pointer :: nVertLevels, nCellsSolve, tracerIndex
      integer :: iCell, k, iTracer
      integer, dimension(3) :: indexField

      type (field2DReal), pointer :: interpActiveTracerField, interpEcos
           interpActiveTracerSmoothField, interpEcosysTracerSmoothField

      type (field3DReal), pointer :: ecosysTracersField

      character (len=StrKIND) :: fieldName, poolName

      iErr = 0

      call mpas_pool_get_config(domain % configs, 'config_init_configura
      call mpas_pool_get_config(domain % configs, 'config_sw_absorption_
      call mpas_pool_get_config(domain % configs, 'config_global_ocean_e
      call mpas_pool_get_config(domain % configs, 'config_global_ocean_e
                                                   config_global_ocean_e

      if (trim(config_init_configuration) /= "global_ocean") return

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(domain % blocklist % structs, 'forcing'
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

      ! the following are to test if each is associated before calling i
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(tracersPool, 'debugTracers', debugTracers
      call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTrace
      call mpas_pool_get_array(tracersPool, 'DMSTracers', DMSTracers, 1)
      call mpas_pool_get_array(tracersPool, 'MacroMoleculesTracers', Mac

      if ( .not. on_a_sphere ) call mpas_log_write('The global ocean con
           // 'only be applied to a spherical mesh. Exiting...', MPAS_LO

      call mpas_pool_get_config(domain % configs, 'config_global_ocean_c
            config_global_ocean_cull_inland_seas)
      call mpas_pool_get_config(domain % configs, 'config_global_ocean_d
            config_global_ocean_depress_by_land_ice)


      !*****************************************************************
      !
      !  Topography
      !
      !*****************************************************************

      call mpas_log_write( 'Reading depth levels.')
      call ocn_init_setup_global_ocean_read_depth_levels(domain, iErr)

      call mpas_log_write( 'Reading topography data.')
      call ocn_init_setup_global_ocean_read_topo(domain, iErr)
      call mpas_log_write( 'Interpolating topography data.')
      call ocn_init_setup_global_ocean_create_model_topo(domain, iErr)
      call mpas_log_write( 'Cleaning up topography IC fields')
      call ocn_init_global_ocean_destroy_topo_fields()

      !*****************************************************************
      !
      !  Land ice depression
      !
      !*****************************************************************

      if (config_global_ocean_depress_by_land_ice) then
         call mpas_log_write( 'Reading land ice topography data.')
         call ocn_init_setup_global_ocean_read_land_ice_topography(domai
         call mpas_log_write( 'Interpolating land ice topography data.')
         call ocn_init_setup_global_ocean_interpolate_land_ice_topograph
      end if

      call mpas_log_write( 'Initializing vertical coordinate with ssh = 
      ! compute the vertical grid (layerThickness, restingThickness, max
      ! based on bottomDepth and refBottomDepth and apply PBCS if reques
      call ocn_init_ssh_and_landIcePressure_vertical_grid(domain, iErr)

      if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_vertical_
        call mpas_dmpar_finalize(domain % dminfo)
      end if

      !*****************************************************************
      !
      !  Shortwave data
      !
      !*****************************************************************

      if(trim(config_sw_absorption_type) == 'ohlmann00') then

         call mpas_log_write( 'Reading penetrating shortwave lat/lon dat
         call ocn_init_setup_global_ocean_read_swData_lat_lon(domain,iEr
         call mpas_log_write( 'Interpolating penetrating shortwave data'
         call ocn_init_setup_global_ocean_interpolate_swData(domain,iErr
         call mpas_log_write( 'Cleaning penetrating shortwave data')
         call ocn_init_global_ocean_destroy_swData_fields()

      endif

      !*****************************************************************
      !
      !  Active tracers (temperature and salinity)
      !
      !*****************************************************************

      call mpas_log_write( 'Reading tracer Lat/Lon coordinates')
      call ocn_init_setup_global_ocean_read_tracer_lat_lon(domain, iErr)

      allocate(tracerIC % attLists(1))
      allocate(tracerIC % array(nLonTracer, nLatTracer, nDepthTracer))

      call mpas_pool_get_field(scratchPool, 'interpActiveTracer', interp
      call mpas_allocate_scratch_field(interpActiveTracerField, .false.)
      call mpas_pool_get_field(scratchPool, 'interpActiveTracerSmooth', 
      call mpas_allocate_scratch_field(interpActiveTracerSmoothField, .f

      interpTracerName = 'interpActiveTracer'

      fieldName = 'temperature'
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', tra
      call ocn_init_setup_global_ocean_read_temperature(domain, iErr)
      call ocn_init_setup_global_ocean_interpolate_tracers(domain, activ

      fieldName = 'salinity'
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', tracer
      call ocn_init_setup_global_ocean_read_salinity(domain, iErr)
      call ocn_init_setup_global_ocean_interpolate_tracers(domain, activ

      deallocate(tracerIC % array)
      deallocate(tracerIC % attLists)
      call mpas_deallocate_scratch_field(interpActiveTracerField, .false
      call mpas_deallocate_scratch_field(interpActiveTracerSmoothField, 
      call ocn_init_global_ocean_destroy_tracer_fields()

      !*****************************************************************
      !
      !  Debug tracers
      !
      !*****************************************************************

      call mpas_pool_get_dimension(tracersPool, 'index_tracer1', tracerI
      if(associated(debugTracers)) then
         debugTracers(tracerIndex,:,:) = 1.0_RKIND
      end if

      !*****************************************************************
      !
      !  Ecosystem tracers
      !
      !*****************************************************************

      if ( associated(ecosysTracers) ) then

         call mpas_log_write( 'Reading ecosys lat/lon data')
         call ocn_init_setup_global_ocean_read_ecosys_lat_lon(domain,iEr

         call mpas_log_write( 'Reading ecosys IC.')
         allocate(tracerIC % attLists(1))
         allocate(tracerIC % array(nLonEcosys, nLatEcosys, nDepthEcosys)

         call mpas_pool_get_field(scratchPool, 'interpEcosysTracer', int
         call mpas_allocate_scratch_field(interpEcosysTracerField, .fals
         call mpas_pool_get_field(scratchPool, 'interpEcosysTracerSmooth
         call mpas_allocate_scratch_field(interpEcosysTracerSmoothField,

         interpTracerName = 'interpEcosysTracer'

         call mpas_pool_get_field(tracersPool, 'ecosysTracers', ecosysTr
         do iTracer = 1, size( ecosysTracersField % constituentNames)
            call ocn_init_setup_global_ocean_read_ecosys(domain, ecosysT
                 config_global_ocean_ecosys_file, iErr)
            call ocn_init_setup_global_ocean_interpolate_tracers(domain,
         end do

         deallocate(tracerIC % array)
         call mpas_deallocate_scratch_field(interpEcosysTracerField, .fa
         call mpas_deallocate_scratch_field(interpEcosysTracerSmoothFiel

         !**************************************************************
         !
         !  Ecosystem forcing tracers
         !
         !**************************************************************

         call mpas_log_write( 'Reading ecosys forcing.')
         allocate(ecosysForcingIC % attLists(1))
         allocate(ecosysForcingIC % array(nLonEcosys, nLatEcosys, 1))

         fieldName = 'dust_FLUX_IN'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'IRON_FLUX_IN'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'depositionFluxNO3'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'depositionFluxNH4'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'pocToSed'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxNO3'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxPO4'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxSiO3'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxFe'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxDOC'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxDON'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxDOP'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxDIC'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'riverFluxALK'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'atmosphericCO2'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'atmosphericCO2_ALT_CO2'; poolName = 'ecosysAuxilia
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'windSpeedSquared10m'; poolName = 'ecosysAuxiliary'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom

         fieldName = 'iceFraction'; poolName = 'forcing'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'atmosphericPressure'; poolName = 'forcing'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom
         fieldName = 'shortWaveHeatFlux'; poolName = 'forcing'
         call ocn_init_setup_global_ocean_read_ecosys_forcing(domain, fi
              config_global_ocean_ecosys_forcing_file, iErr)
         call ocn_init_setup_global_ocean_interpolate_ecosys_forcing(dom

         call mpas_log_write( 'Cleaning up ecosys IC fields')
         deallocate(ecosysForcingIC % array)
         call ocn_init_global_ocean_destroy_ecosys_fields()

         !**************************************************************
         !
         !  Ecosystem pH arrays
         !
         !**************************************************************
         block_ptr => domain % blocklist
         do while(associated(block_ptr))
            call mpas_pool_get_subpool(block_ptr % structs, 'forcing', f
            call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', e

            call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV', PH_PREV
            call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2',
            call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_3D', PH_P
            call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2_3
            call mpas_pool_get_array(ecosysAuxiliary, 'FESEDFLUX', FESED
            call mpas_pool_get_array(ecosysAuxiliary, 'pocToSed', pocToS

            do iCell = 1, nCellsSolve
               PH_PREV(iCell) = 8.0_RKIND
               PH_PREV_ALT_CO2(iCell) = 8.0_RKIND
               do k = 1, nVertLevels
                  PH_PREV_3D(k, iCell) = 8.0_RKIND
                  PH_PREV_ALT_CO2_3D(k, iCell) = 8.0_RKIND

                  if(maxLevelCell(iCell) == k) then
                     FESEDFLUX(k, iCell) = pocToSed(iCell)*6.8e-4_RKIND
                  else
                     FESEDFLUX(k, iCell) = 0.0_RKIND
                  end if
               end do
            end do

            block_ptr => block_ptr % next
         end do

      end if

      if ( associated(DMSTracers) ) then
         block_ptr => domain % blocklist
         do while(associated(block_ptr))
            call mpas_pool_get_subpool(domain % blocklist % structs, 'st
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool

            call mpas_pool_get_dimension(tracersPool, 'index_DMS', trace
            indexField(1) = tracerIndex
            call mpas_pool_get_dimension(tracersPool, 'index_DMSP', trac
            indexField(2) = tracerIndex
            do iCell = 1, nCellsSolve
               do k = 1, nVertLevels
                  DMSTracers(indexField(1), k, iCell) = 0.0_RKIND
                  DMSTracers(indexField(2), k, iCell) = 0.0_RKIND
               end do
            end do
            block_ptr => block_ptr % next
         end do
      end if

      if ( associated(MacroMoleculesTracers) ) then
         block_ptr => domain % blocklist
         do while(associated(block_ptr))
            call mpas_pool_get_subpool(domain % blocklist % structs, 'st
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool

            call mpas_pool_get_dimension(tracersPool, 'index_PROT', trac
            indexField(1) = tracerIndex
            call mpas_pool_get_dimension(tracersPool, 'index_POLY', trac
            indexField(2) = tracerIndex
            call mpas_pool_get_dimension(tracersPool, 'index_LIP', trace
            indexField(3) = tracerIndex
            do iCell = 1, nCellsSolve
               do k = 1, nVertLevels
                  MacroMoleculesTracers(indexField(1), k, iCell) = 0.0_R
                  MacroMoleculesTracers(indexField(2), k, iCell) = 0.0_R
                  MacroMoleculesTracers(indexField(3), k, iCell) = 0.0_R
               end do
            end do
            block_ptr => block_ptr % next
         end do
      end if

      call mpas_log_write( 'Reading windstress IC.')
      call ocn_init_setup_global_ocean_read_windstress(domain, iErr)
      call mpas_log_write( 'Interpolating windstress.')
      call ocn_init_setup_global_ocean_interpolate_windstress(domain, iE
      call mpas_log_write( 'Destroying windstress fields')
      call ocn_init_global_ocean_destroy_windstress_fields()

      if (config_global_ocean_depress_by_land_ice) then
         call mpas_log_write('Modifying temperature and surface restorin
         call ocn_init_setup_global_ocean_modify_temp_under_land_ice(dom

         call mpas_log_write( 'Recalculating ocean layer topography due 
         ! compute or update the land-ice pressure (or possibly SSH), al
         ! If this is the initial guess, the vertical grid and activeTra
         call ocn_init_ssh_and_landIcePressure_balance(domain, iErr)

         if(iErr .ne. 0) then
            call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_balan
            call mpas_dmpar_finalize(domain % dminfo)
         end if

         call mpas_log_write( 'Cleaning up land ice topography IC fields
         call ocn_init_global_ocean_destroy_land_ice_topography_fields()
      end if

      call mpas_log_write( 'Copying restoring fields')
      ! this occurs after ocn_init_ssh_and_landIcePressure_balance becau
      ! to a new vertical coordinate
      call ocn_init_setup_global_ocean_interpolate_restoring(domain, iEr

      call mpas_log_write( 'Compute Haney number')
      call ocn_compute_Haney_number(domain, iErr)
      if(iErr .ne. 0) then
         call mpas_log_write( 'ocn_compute_Haney_number failed.', MPAS_L
         call mpas_dmpar_finalize(domain % dminfo)
      end if

      if (config_global_ocean_cull_inland_seas) then
         call mpas_log_write( 'Removing inland seas.')
         call ocn_init_setup_global_ocean_cull_inland_seas(domain, iErr)
      end if

      block_ptr => domain % blocklist
      do while (associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo

         call ocn_mark_maxlevelcell(meshPool, iErr)
         block_ptr => block_ptr % next
      end do

      !-----------------------------------------------------------------

    end subroutine ocn_init_setup_global_ocean!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_topo
!
!> \brief   Read the topography IC file
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the topography IC file, including latitude and lo
!>   information for topography data.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_topo(domain, iErr)!{{{
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: topographyStream

       character (len=StrKIND), pointer :: config_global_ocean_topograph
                                           config_global_ocean_topograph
                                           config_global_ocean_topograph
                                           config_global_ocean_topograph
                                           config_global_ocean_topograph
                                           config_global_ocean_topograph
                                           config_global_ocean_topograph

       logical, pointer :: config_global_ocean_topography_latlon_degrees

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_file)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_lat_varn
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_nlat_dim
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_lon_varn
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_nlon_dim
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_latlon_d
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_ocean_fr
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_has_ocea

       ! Define stream for depth levels
       call MPAS_createStream(topographyStream, domain % iocontext, conf
                              MPAS_IO_READ, ierr=iErr)

       ! Setup topoLat, topoLon, and topoIC fields for stream to be read
       topoLat % fieldName = trim(config_global_ocean_topography_lat_var
       topoLat % dimSizes(1) = nLatTopo
       topoLat % dimNames(1) = trim(config_global_ocean_topography_nlat_
       topoLat % isVarArray = .false.
       topoLat % isPersistent = .true.
       topoLat % isActive = .true.
       topoLat % hasTimeDimension = .false.
       topoLat % block => domain % blocklist
       allocate(topoLat % attLists(1))
       allocate(topoLat % array(nLatTopo))

       topoLon % fieldName = trim(config_global_ocean_topography_lon_var
       topoLon % dimSizes(1) = nLonTopo
       topoLon % dimNames(1) = trim(config_global_ocean_topography_nlon_
       topoLon % isVarArray = .false.
       topoLon % isPersistent = .true.
       topoLon % isActive = .true.
       topoLon % hasTimeDimension = .false.
       topoLon % block => domain % blocklist
       allocate(topoLon % attLists(1))
       allocate(topoLon % array(nLonTopo))

       topoIC % fieldName = trim(config_global_ocean_topography_varname)
       topoIC % dimSizes(1) = nLonTopo
       topoIC % dimSizes(2) = nLatTopo
       topoIC % dimNames(1) = trim(config_global_ocean_topography_nlon_d
       topoIC % dimNames(2) = trim(config_global_ocean_topography_nlat_d
       topoIC % isVarArray = .false.
       topoIC % isPersistent = .true.
       topoIC % isActive = .true.
       topoIC % hasTimeDimension = .false.
       topoIC % block => domain % blocklist
       allocate(topoIC % attLists(1))
       allocate(topoIC % array(nLonTopo, nLatTopo))

       ! Add topoLat, topoLon, and topoIC fields to stream
       call MPAS_streamAddField(topographyStream, topoLat, iErr)
       call MPAS_streamAddField(topographyStream, topoLon, iErr)
       call MPAS_streamAddField(topographyStream, topoIC, iErr)

       if(config_global_ocean_topography_has_ocean_frac) then
          oceanFracIC % fieldName = trim(config_global_ocean_topography_
          oceanFracIC % dimSizes(1) = nLonTopo
          oceanFracIC % dimSizes(2) = nLatTopo
          oceanFracIC % dimNames(1) = trim(config_global_ocean_topograph
          oceanFracIC % dimNames(2) = trim(config_global_ocean_topograph
          oceanFracIC % isVarArray = .false.
          oceanFracIC % isPersistent = .true.
          oceanFracIC % isActive = .true.
          oceanFracIC % hasTimeDimension = .false.
          oceanFracIC % block => domain % blocklist
          allocate(oceanFracIC % attLists(1))
          allocate(oceanFracIC % array(nLonTopo, nLatTopo))

          call MPAS_streamAddField(topographyStream, oceanFracIC, iErr)
       end if

       ! Read stream
       call MPAS_readStream(topographyStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(topographyStream)

       if (config_global_ocean_topography_latlon_degrees) then
          topoLat % array(:) = topoLat % array(:) * pii / 180.0_RKIND
          topoLon % array(:) = topoLon % array(:) * pii / 180.0_RKIND
       end if

    end subroutine ocn_init_setup_global_ocean_read_topo!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_land_ice_topography
!
!> \brief   Read the ice sheet thickness IC file
!> \author  Jeremy Fyke, Xylar Asay-Davis, Mark Petersen (modified from 
!> \date    06/15/2015
!> \details
!>  This routine reads the ice sheet topography IC file, including latit
!>   information for ice sheet topography data.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_land_ice_topography(doma
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: landIceThicknessStream

       character (len=StrKIND), pointer :: config_global_ocean_land_ice_
            config_global_ocean_land_ice_topo_draft_varname, &
            config_global_ocean_land_ice_topo_ice_frac_varname, &
            config_global_ocean_land_ice_topo_grounded_frac_varname, &
            config_global_ocean_land_ice_topo_nlat_dimname, config_globa
            config_global_ocean_land_ice_topo_nlon_dimname, config_globa

       logical, pointer :: config_global_ocean_land_ice_topo_latlon_degr

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_file)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_lat_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_nlat_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_lon_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_nlon_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_thickness_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_draft_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_ice_frac_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_grounded_frac_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_land_ice_topo_latlon_degrees)

       ! Define stream for depth levels
       call MPAS_createStream(landIceThicknessStream, domain % iocontext
            MPAS_IO_NETCDF, MPAS_IO_READ, ierr=iErr)

       ! Setup landIceThkLat, landIceThkLon, and landIceThkIC fields for
       landIceThkLat % fieldName = trim(config_global_ocean_land_ice_top
       landIceThkLat % dimSizes(1) = nLatLandIceThk
       landIceThkLat % dimNames(1) = trim(config_global_ocean_land_ice_t
       landIceThkLat % isVarArray = .false.
       landIceThkLat % isPersistent = .true.
       landIceThkLat % isActive = .true.
       landIceThkLat % hasTimeDimension = .false.
       landIceThkLat % block => domain % blocklist
       allocate(landIceThkLat % attLists(1))
       allocate(landIceThkLat % array(nLatLandIceThk))

       landIceThkLon % fieldName = trim(config_global_ocean_land_ice_top
       landIceThkLon % dimSizes(1) = nLonLandIceThk
       landIceThkLon % dimNames(1) = trim(config_global_ocean_land_ice_t
       landIceThkLon % isVarArray = .false.
       landIceThkLon % isPersistent = .true.
       landIceThkLon % isActive = .true.
       landIceThkLon % hasTimeDimension = .false.
       landIceThkLon % block => domain % blocklist
       allocate(landIceThkLon % attLists(1))
       allocate(landIceThkLon % array(nLonLandIceThk))

       landIceThkIC % fieldName = trim(config_global_ocean_land_ice_topo
       landIceThkIC % dimSizes(1) = nLonLandIceThk
       landIceThkIC % dimSizes(2) = nLatLandIceThk
       landIceThkIC % dimNames(1) = trim(config_global_ocean_land_ice_to
       landIceThkIC % dimNames(2) = trim(config_global_ocean_land_ice_to
       landIceThkIC % isVarArray = .false.
       landIceThkIC % isPersistent = .true.
       landIceThkIC % isActive = .true.
       landIceThkIC % hasTimeDimension = .false.
       landIceThkIC % block => domain % blocklist
       allocate(landIceThkIC % attLists(1))
       allocate(landIceThkIC % array(nLonLandIceThk, nLatLandIceThk))

       landIceDraftIC % fieldName = trim(config_global_ocean_land_ice_to
       landIceDraftIC % dimSizes(1) = nLonLandIceThk
       landIceDraftIC % dimSizes(2) = nLatLandIceThk
       landIceDraftIC % dimNames(1) = trim(config_global_ocean_land_ice_
       landIceDraftIC % dimNames(2) = trim(config_global_ocean_land_ice_
       landIceDraftIC % isVarArray = .false.
       landIceDraftIC % isPersistent = .true.
       landIceDraftIC % isActive = .true.
       landIceDraftIC % hasTimeDimension = .false.
       landIceDraftIC % block => domain % blocklist
       allocate(landIceDraftIC % attLists(1))
       allocate(landIceDraftIC % array(nLonLandIceThk, nLatLandIceThk))

       landIceFracIC % fieldName = trim(config_global_ocean_land_ice_top
       landIceFracIC % dimSizes(1) = nLonLandIceThk
       landIceFracIC % dimSizes(2) = nLatLandIceThk
       landIceFracIC % dimNames(1) = trim(config_global_ocean_land_ice_t
       landIceFracIC % dimNames(2) = trim(config_global_ocean_land_ice_t
       landIceFracIC % isVarArray = .false.
       landIceFracIC % isPersistent = .true.
       landIceFracIC % isActive = .true.
       landIceFracIC % hasTimeDimension = .false.
       landIceFracIC % block => domain % blocklist
       allocate(landIceFracIC % attLists(1))
       allocate(landIceFracIC % array(nLonLandIceThk, nLatLandIceThk))

       groundedFracIC % fieldName = trim(config_global_ocean_land_ice_to
       groundedFracIC % dimSizes(1) = nLonLandIceThk
       groundedFracIC % dimSizes(2) = nLatLandIceThk
       groundedFracIC % dimNames(1) = trim(config_global_ocean_land_ice_
       groundedFracIC % dimNames(2) = trim(config_global_ocean_land_ice_
       groundedFracIC % isVarArray = .false.
       groundedFracIC % isPersistent = .true.
       groundedFracIC % isActive = .true.
       groundedFracIC % hasTimeDimension = .false.
       groundedFracIC % block => domain % blocklist
       allocate(groundedFracIC % attLists(1))
       allocate(groundedFracIC % array(nLonLandIceThk, nLatLandIceThk))

       ! Add landIceThkLat, landIceThkLon, and landIceThkIC fields to st
       call MPAS_streamAddField(landIceThicknessStream, landIceThkLat, i
       call MPAS_streamAddField(landIceThicknessStream, landIceThkLon, i
       call MPAS_streamAddField(landIceThicknessStream, landIceThkIC, iE
       call MPAS_streamAddField(landIceThicknessStream, landIceDraftIC, 
       call MPAS_streamAddField(landIceThicknessStream, landIceFracIC, i
       call MPAS_streamAddField(landIceThicknessStream, groundedFracIC, 

       ! Read stream
       call MPAS_readStream(landIceThicknessStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(landIceThicknessStream)

       if (config_global_ocean_land_ice_topo_latlon_degrees) then
          landIceThkLat % array(:) = landIceThkLat % array(:) * pii / 18
          landIceThkLon % array(:) = landIceThkLon % array(:) * pii / 18
       end if

    end subroutine ocn_init_setup_global_ocean_read_land_ice_topography!

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_create_model_topo
!
!> \brief   Interpolate the topography IC to MPAS mesh
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine interpolates topography data to the MPAS mesh.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_create_model_topo(domain, iEr
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: meshPool, scratchPool, vertical

       real (kind=RKIND), dimension(:), pointer :: latCell, lonCell, bot
            refBottomDepth, refLayerThickness, refZMid, oceanFracObserve

       integer, pointer :: nCells, nCellsSolve, nVertLevels

       type (field1DInteger), pointer :: maxLevelCellField, smoothedLeve
       integer, dimension(:), pointer :: maxLevelCell, nEdgesOnCell
       integer, dimension(:, :), pointer :: cellsOnCell

       integer :: iCell, coc, j, k, maxLevel
       integer :: minimum_levels

       character (len=StrKIND), pointer :: config_global_ocean_topograph
       logical, pointer :: config_global_ocean_smooth_topography, config
                           config_global_ocean_deepen_critical_passages
       real (kind=RKIND), pointer :: config_global_ocean_minimum_depth

       logical :: isOcean

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_deepen_critical_pas
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_has_ocea

       call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
          call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSo
          call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLev

          call mpas_pool_get_array(meshPool, 'latCell', latCell)
          call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
          call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
          call mpas_pool_get_array(meshPool, 'bottomDepthObserved', bott
          call mpas_pool_get_array(meshPool, 'oceanFracObserved', oceanF
          call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottom
          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel


          do k = 1, nVertLevels
             if (refBottomDepth(k).gt.config_global_ocean_minimum_depth)
                minimum_levels = k
                print '(a,f8.2,2a,i5,a,f8.2,a)', 'config_global_ocean_mi
                   config_global_ocean_minimum_depth,' m.  ', 'Setting m
                   minimum_levels, ' with a bottom depth of ', refBottom
                exit
             end if
          end do

          ! Record depth of the bottom of the ocean, before any alterati
          if (config_global_ocean_topography_method .eq. "nearest_neighb

             call ocn_init_interpolation_nearest_horiz(topoLon % array, 
                                                       topoIC % array, n
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             if (config_global_ocean_topography_has_ocean_frac) then
                call ocn_init_interpolation_nearest_horiz(topoLon % arra
                                                          oceanFracIC % 
                                                          lonCell, latCe
                                                          inXPeriod = 2.
             end if

          elseif (config_global_ocean_topography_method .eq. "bilinear_i
             call ocn_init_interpolation_bilinear_horiz(topoLon % array,
                                                        topoIC % array, 
                                                        lonCell, latCell
                                                        inXPeriod = 2.0_

             if (config_global_ocean_topography_has_ocean_frac) then
                call ocn_init_interpolation_bilinear_horiz(topoLon % arr
                                                           oceanFracIC %
                                                           lonCell, latC
                                                           inXPeriod = 2
             end if

          else
             call mpas_log_write( 'Invalid choice of config_global_ocean
             iErr = 1
             call mpas_dmpar_finalize(domain % dminfo)
          endif

          do iCell = 1, nCells
             ! Record depth of the bottom of the ocean, before any alter
             ! Flip the sign to positive down.
             bottomDepthObserved(iCell) = -bottomDepthObserved(iCell)
             !isOcean = bottomDepthObserved(iCell) > 0.0_RKIND
             isOcean = .true.
             if (config_global_ocean_topography_has_ocean_frac) then
                ! if there is an ocean-fraction field, mark cells that a
                isOcean = isOcean .and. (oceanFracObserved(iCell) >= 0.5
             end if
             if (isOcean) then
                ! Enforce minimum depth
                bottomDepth(iCell) = max(bottomDepthObserved(iCell), ref

                maxLevelCell(iCell) = -1
                do k = 1, nVertLevels
                   if (refBottomDepth(k) >= bottomDepth(iCell)) then
                      maxLevelCell(iCell) = k
                      exit
                   end if
                end do

                if (maxLevelCell(iCell) == -1) then
                   maxLevelCell(iCell) = nVertLevels
                   bottomDepth(iCell) = refBottomDepth( nVertLevels )
                end if

             else
                bottomDepth(iCell) = 0.0_RKIND
                maxLevelCell(iCell) = -1
             end if
          end do

          if (config_global_ocean_deepen_critical_passages) then
             call mpas_pool_get_subpool(block_ptr % structs, 'criticalPa
             call ocn_init_setup_global_ocean_deepen_critical_passages(m
          end if

          ! Smooth depth levels. Enforce different in maxLevelCell to on
          ! of 1 vertical level between two neighboring cells.
          if (config_global_ocean_smooth_topography) then
             call mpas_pool_get_subpool(block_ptr % structs, 'scratch', 

             call mpas_pool_get_field(scratchPool, 'smoothedLevels', smo

             call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOn
             call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCe

             call mpas_allocate_scratch_field(smoothedLevelsField, .true

             maxLevelCell(nCells+1) = -1
             smoothedLevelsField % array = maxLevelCell

             do iCell = 1, nCellsSolve
                maxLevel = 0
                do j = 1, nEdgesOnCell(iCell)
                   coc = cellsOnCell(j, iCell)
                   maxLevel = max(maxLevel, maxLevelCell(coc))
                end do

                if (maxLevel < maxLevelCell(iCell) ) then
                   smoothedLevelsField % array(iCell) = maxLevel + 1
                   bottomDepth(iCell) = refBottomDepth(maxLevel + 1)
                end if
             end do

             maxLevelCell(:) = smoothedLevelsField % array(:)

             call mpas_deallocate_scratch_field(smoothedLevelsField, .tr
          end if

          block_ptr => block_ptr % next
       end do

       call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', 
       call mpas_pool_get_field(meshPool, 'maxLevelCell', maxLevelCellFi
       call mpas_dmpar_exch_halo_field(maxLevelCellField)

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh'
          call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scr

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

          call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottom

          call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness'
          call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)

          ! Compute refLayerThickness and refZMid
          call ocn_compute_layerThickness_zMid_from_bottomDepth(refLayer
               refBottomDepth,refBottomDepth(nVertLevels), &
               nVertLevels,nVertLevels,iErr)

          block_ptr => block_ptr % next
       end do

     end subroutine ocn_init_setup_global_ocean_create_model_topo!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_deepen_critical_passages
!
!> \brief   Deepen critical passages in model grid so that relevant seas
!> \author  Xylar Asay-Davis
!> \date    5 April 2016
!> \details
!>   Deepen cirtical passages in model grid so that relevant seas are in
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_deepen_critical_passages(mesh
       type (mpas_pool_type), intent(inout) :: meshPool, criticalPassage
       integer, intent(out) :: iErr

       integer, pointer :: nCells, nTransects, nVertLevels

       real(kind=RKIND), dimension(:), pointer :: bottomDepth, criticalP
                                                  refBottomDepth
       integer, dimension(:,:), pointer :: criticalPassageMasks
       integer, dimension(:), pointer :: maxLevelCell

       integer, dimension(:), pointer :: criticalPassageLevel

       integer :: iCell, iTransect, k

       iErr = 0

       call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
       call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels

       call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
       call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
       call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDep

       call mpas_pool_get_dimension(criticalPassagesPool, 'nTransects', 

       call mpas_pool_get_array(criticalPassagesPool, 'transectCellMasks
       call mpas_pool_get_array(criticalPassagesPool, 'depthTransects', 
       call mpas_pool_get_array(criticalPassagesPool, 'criticalPassageLe

       do iTransect = 1,nTransects
          do k=1,nVertLevels
             criticalPassageLevel(iTransect) = nVertLevels
             if(refBottomDepth(k) > criticalPassageDepths(iTransect)) th
                criticalPassageLevel(iTransect) = k
                exit
             end if
          end do
       end do

       do iCell = 1,nCells
          do iTransect = 1,nTransects
             if(criticalPassageMasks(iTransect, iCell) == 0) cycle
             k = criticalPassageLevel(iTransect)
             if(bottomDepth(iCell) < refBottomDepth(k)) then
                bottomDepth(iCell) = refBottomDepth(k)
                maxLevelCell(iCell) = k
             end if
          end do
       end do

    end subroutine ocn_init_setup_global_ocean_deepen_critical_passages!

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_land_ice_topography
!
!> \brief   Interpolate the topography IC to MPAS mesh
!> \author  Jeremy Fyke, Xylar Asay-Davis, Mark Petersen
!> \date    06/25/2014
!> \details
!>  This routine interpolates ice sheet thickness data to the MPAS mesh.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_interpolate_land_ice_topograp
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: meshPool, forcingPool, landIceI
                                         statePool

       real (kind=RKIND), dimension(:), pointer :: latCell, lonCell
       real (kind=RKIND), dimension(:), pointer :: landIceThkObserved, l
                                                   landIceFracObserved, 

       real (kind=RKIND), dimension(:), pointer :: landIcePressure, land
                                                   bottomDepth

       integer, pointer :: nCells
       integer, dimension(:), pointer :: maxLevelCell, landIceMask, modi
       real (kind=RKIND), pointer :: config_land_ice_flux_rho_ice
       character (len=StrKIND), pointer :: config_global_ocean_topograph

       integer :: iCell

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_topography_method)
       call mpas_pool_get_config(domain % configs, 'config_land_ice_flux
       call mpas_pool_get_config(domain % configs, 'config_iterative_ini

       block_ptr => domain % blocklist
       do while(associated(block_ptr))

          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'landIceInit',
          call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics',
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state
          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

          call mpas_pool_get_array(meshPool, 'latCell', latCell)
          call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel
          call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
          call mpas_pool_get_array(landIceInitPool, 'landIceDraftObserve
          call mpas_pool_get_array(landIceInitPool, 'landIceThkObserved'
          call mpas_pool_get_array(landIceInitPool, 'landIceFracObserved
          call mpas_pool_get_array(landIceInitPool, 'landIceGroundedFrac
          call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
          call mpas_pool_get_array(diagnosticsPool, 'modifySSHMask', mod
          call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMa
          call mpas_pool_get_array(forcingPool, 'landIcePressure', landI
          call mpas_pool_get_array(forcingPool, 'landIceFraction', landI

          if (config_global_ocean_topography_method .eq. "nearest_neighb

             call ocn_init_interpolation_nearest_horiz(landIceThkLon % a
                                                       landIceThkIC % ar
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             call ocn_init_interpolation_nearest_horiz(landIceThkLon % a
                                                       landIceDraftIC % 
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             call ocn_init_interpolation_nearest_horiz(landIceThkLon % a
                                                       landIceFracIC % a
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             call ocn_init_interpolation_nearest_horiz(landIceThkLon % a
                                                       groundedFracIC % 
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

          elseif (config_global_ocean_topography_method .eq. "bilinear_i
             call ocn_init_interpolation_bilinear_horiz(landIceThkLon % 
                                                        landIceThkIC % a
                                                        lonCell, latCell
                                                        inXPeriod = 2.0_

             call ocn_init_interpolation_bilinear_horiz(landIceThkLon % 
                                                        landIceDraftIC %
                                                        lonCell, latCell
                                                        inXPeriod = 2.0_

             call ocn_init_interpolation_bilinear_horiz(landIceThkLon % 
                                                        landIceFracIC % 
                                                        lonCell, latCell
                                                        inXPeriod = 2.0_

             call ocn_init_interpolation_bilinear_horiz(landIceThkLon % 
                                                        groundedFracIC %
                                                        lonCell, latCell
                                                        inXPeriod = 2.0_

          else
             call mpas_log_write( 'Invalid choice of config_global_ocean
             iErr = 1
             call mpas_dmpar_finalize(domain % dminfo)
          endif

          ssh(:) = 0.0_RKIND
          landIceFraction(:) = 0.0_RKIND
          landIceMask(:) = 0
          modifySSHMask(:) = 0
          landIcePressure(:) = 0.0_RKIND
          do iCell = 1, nCells

             if(landIceFracObserved(iCell) > 0.5_RKIND) then
                landIceFraction(iCell) = landIceFracObserved(iCell)
                landIceMask(iCell) = 1
             end if

             ! nothing to do here if the cell is land
             if (maxLevelCell(iCell) <= 0) cycle

             if(config_iterative_init_variable == 'ssh') then
                ! we compute the land-ice pressure first and find out th
                landIcePressure(iCell) = max(0.0_RKIND, config_land_ice_
                   * gravity * landIceThkObserved(iCell))
                if(landIcePressure(iCell) > 0.0_RKIND) then
                   modifySSHMask(iCell) = 1
                end if
             else if(config_iterative_init_variable == 'landIcePressure'
                .or. config_iterative_init_variable == 'landIcePressure_
                ! we compute the SSH first and find out the land-ice pre
                ssh(iCell) = min(0.0_RKIND,landIceDraftObserved(iCell))
                if(ssh(iCell) < 0.0_RKIND) then
                   modifySSHMask(iCell) = 1
                end if
             else
                call mpas_log_write( 'Invalid choice of config_iterative
                iErr = 1
                call mpas_dmpar_finalize(domain % dminfo)
             end if
          end do

          block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_global_ocean_interpolate_land_ice_topo

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_modify_temp_under_land_ice
!
!> \brief   Modify temperature and restoring under land ice
!> \author  Xylar Asay-Davis
!> \date    12/29/2016
!> \details
!>  This routine will set the temperature under land ice to a constant v
!>  appropriate flag (config_global_ocean_use_constant_land_ice_cavity_t
!>  set.  The routine also turns off surface restoring under land ice by
!>  the piston velocities.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_modify_temp_under_land_ice(do
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       logical, pointer :: config_global_ocean_use_constant_land_ice_cav
       real (kind=RKIND), pointer :: config_global_ocean_constant_land_i

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: meshPool, forcingPool, tracersP
                                         statePool, tracersSurfaceRestor

       integer, pointer :: nCells, tracerIndex
       integer, dimension(:), pointer :: maxLevelCell, landIceMask
       real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
       real (kind=RKIND), dimension(:, :), pointer ::    activeTracersPi

       integer :: iCell

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
             config_global_ocean_use_constant_land_ice_cavity_temperatur

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
             config_global_ocean_constant_land_ice_cavity_temperature)

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel

          call mpas_pool_get_array(tracersPool, 'activeTracers', activeT
          call mpas_pool_get_dimension(tracersPool, 'index_temperature',

          call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestori
          call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'a
                                   activeTracersPistonVelocity, 1)

          call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMa

          if (config_global_ocean_use_constant_land_ice_cavity_temperatu
                .and. associated(activeTracers) .and. associated(landIce
             do iCell = 1, nCells
                if((maxLevelCell(iCell) < 1) .or. (landIceMask(iCell) ==

                activeTracers(tracerIndex, 1:maxLevelCell(iCell), iCell)
                   config_global_ocean_constant_land_ice_cavity_temperat

             end do
          end if

          if ( associated(activeTracersPistonVelocity) .and. associated(
             do iCell = 1, nCells
                if(landIceMask(iCell) == 1) then
                   activeTracersPistonVelocity(:, iCell) = 0.0_RKIND
                end if
             end do
          end if

          block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_global_ocean_modify_temp_under_land_ic

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_cull_inland_seas
!
!> \brief   Read the topography IC file
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine removes all inland seas. These are defined as isolated 
!>   It uses a parallel version of an advancing front algorithm which mi
!>   optimal for this purpose.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_cull_inland_seas(domain, iErr
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: scratchPool, meshPool

       type (field1DInteger), pointer :: cullStackField, touchedCellFiel

       real (kind=RKIND), dimension(:), pointer :: latCell, lonCell, bot
       integer, dimension(:), pointer :: stack, oceanMask, touchMask
       integer, pointer :: stackSize

       integer :: iCell
       integer :: localStackSize, globalStackSize
       integer :: j, coc
       integer :: touched

       integer, pointer :: nCells, nCellsSolve, nVertLevels
       integer, dimension(:), pointer :: maxLevelCell, nEdgesOnCell
       integer, dimension(:, :), pointer :: cellsOnCell

       iErr = 0

       call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch

       call mpas_pool_get_field(scratchPool, 'cullStack', cullStackField
       call mpas_pool_get_field(scratchPool, 'touchedCell', touchedCellF
       call mpas_pool_get_field(scratchPool, 'oceanCell', oceanCellField

       call mpas_allocate_scratch_field(cullStackField, .false.)
       call mpas_allocate_scratch_field(touchedCellField, .false.)
       call mpas_allocate_scratch_field(oceanCellField, .false.)

       ! Seed all deepest points for advancing front algorithm
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scr

          call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSo
          call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLev

          call mpas_pool_get_array(meshPool, 'latCell', latCell)
          call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel

          call mpas_pool_get_array(scratchPool, 'cullStack', stack)
          call mpas_pool_get_array(scratchPool, 'oceanCell', oceanMask)
          call mpas_pool_get_array(scratchPool, 'touchedCell', touchMask
          call mpas_pool_get_array(scratchPool, 'cullStackSize', stackSi

          stack(:) = 0
          oceanMask(:) = 0
          touchMask(:) = 0
          stackSize = 0

          ! Add all cells that have maxLevelCell == nVertLevels to stack
          do iCell = 1, nCellsSolve
             if (maxLevelCell(iCell) == nVertLevels) then
                stackSize = stackSize + 1
                stack(stackSize) = iCell
                touchMask(iCell) = 1
                oceanMask(iCell) = 1
             end if
          end do

          block_ptr => block_ptr % next
       end do

       ! Advancing front algorithm continues until all stacks on all pro
       globalStackSize = 1
       do while(globalStackSize /= 0)
          ! Advance front on each block with a non-zero stack until stac
          block_ptr => domain % blocklist
          do while(associated(block_ptr))
             call mpas_pool_get_subpool(block_ptr % structs, 'mesh', mes
             call mpas_pool_get_subpool(block_ptr % structs, 'scratch', 

             call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOn
             call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCe
             call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDep

             call mpas_pool_get_array(scratchPool, 'cullStack', stack)
             call mpas_pool_get_array(scratchPool, 'oceanCell', oceanMas
             call mpas_pool_get_array(scratchPool, 'touchedCell', touchM
             call mpas_pool_get_array(scratchPool, 'cullStackSize', stac

             touched = 0
             do while(stackSize > 0)
                iCell = stack(stackSize)
                stackSize = stackSize - 1
                do j = 1, nEdgesOnCell(iCell)
                   coc = cellsOnCell(j, iCell)
                   if (touchMask(coc) == 0 .and. bottomDepth(coc) > 0.0_
                      oceanMask(coc) = 1
                      stackSize = stackSize + 1
                      stack(stackSize) = coc
                   end if
                   touchMask(coc) = 1
                   touched = touched + 1
                end do
             end do

             block_ptr => block_ptr % next
          end do

          ! Perform a halo exchange on oceanMask
          call mpas_pool_get_subpool(domain % blocklist % structs, 'scra
          call mpas_pool_get_field(scratchPool, 'oceanCell', oceanCellFi
          call mpas_dmpar_exch_halo_field(oceanCellField)

          ! Check to see if any cells have been masked as ocean in the h
          ! If there are any, add them to the stack. Also, compute globa
          localStackSize = 0
          block_ptr => domain % blocklist
          do while(associated(block_ptr))
             call mpas_pool_get_subpool(block_ptr % structs, 'mesh', mes
             call mpas_pool_get_subpool(block_ptr % structs, 'scratch', 

             call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCell
             call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

             call mpas_pool_get_array(scratchPool, 'cullStack', stack)
             call mpas_pool_get_array(scratchPool, 'oceanCell', oceanMas
             call mpas_pool_get_array(scratchPool, 'touchedCell', touchM
             call mpas_pool_get_array(scratchPool, 'cullStackSize', stac

             do iCell = nCellsSolve, nCells
                if (oceanMask(iCell) == 1 .and. touchMask(iCell) == 0) t
                   stackSize = stackSize + 1
                   stack(stackSize) = iCell
                   touchMask(iCell) = 1
                end if
             end do

             localStackSize = localStackSize + stackSize
             block_ptr => block_ptr % next
          end do

          call mpas_dmpar_sum_int(domain % dminfo, localStackSize, globa
       end do

       ! Mark all cells that aren't ocean cells for removal
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scr

          call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSo

          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel

          call mpas_pool_get_array(scratchPool, 'oceanCell', oceanMask)

          do iCell = 1, nCellsSolve
             if (oceanMask(iCell) == 0) then
                maxLevelCell(iCell) = -1
             end if
          end do
          block_ptr => block_ptr % next
       end do

       call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch

       call mpas_pool_get_field(scratchPool, 'cullStack', cullStackField
       call mpas_pool_get_field(scratchPool, 'touchedCell', touchedCellF
       call mpas_pool_get_field(scratchPool, 'oceanCell', oceanCellField

       call mpas_deallocate_scratch_field(cullStackField, .false.)
       call mpas_deallocate_scratch_field(touchedCellField, .false.)
       call mpas_deallocate_scratch_field(oceanCellField, .false.)

    end subroutine ocn_init_setup_global_ocean_cull_inland_seas!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_depth_levels
!
!> \brief   Read depth levels for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the depth levels from the temperature IC file and
!>  refBottomDepth accordingly
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_depth_levels(domain, iEr
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (MPAS_Stream_type) :: depthStream

       type (mpas_pool_type), pointer :: meshPool

       character (len=StrKIND), pointer :: config_global_ocean_depth_fil
                                           config_global_ocean_depth_dim

       integer :: k

       real (kind=RKIND), pointer :: config_global_ocean_depth_conversio

       real (kind=RKIND), dimension(:), pointer :: refBottomDepth

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_depth_conversion_fa

       ! Define stream for depth levels
       call MPAS_createStream(depthStream, domain % iocontext, config_gl
                              MPAS_IO_READ, ierr=iErr)

       ! Setup depth field for stream to be read in
       depthOutput % fieldName = trim(config_global_ocean_depth_varname)
       depthOutput % dimSizes(1) = nDepthOutput
       depthOutput % dimNames(1) = trim(config_global_ocean_depth_dimnam
       depthOutput % isVarArray = .false.
       depthOutput % isPersistent = .true.
       depthOutput % isActive = .true.
       depthOutput % hasTimeDimension = .false.
       depthOutput % block => domain % blocklist
       allocate(depthOutput % attLists(1))
       allocate(depthOutput % array(nDepthOutput))

       ! Add depth field to stream
       call MPAS_streamAddField(depthStream, depthOutput, iErr)

       ! Read stream
       call MPAS_readStream(depthStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(depthStream)
       depthOutput % array(:) = depthOutput % array(:) * config_global_o

       ! Set refBottomDepth depending on depth levels. And convert appro
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo

         call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomD
         ! depthOutput is the mid-depth of each layer.  Convert to botto
         refBottomDepth(1) = 2.0_RKIND * depthOutput % array(1)
         do k=2,nDepthOutput
            refBottomDepth(k) = refBottomDepth(k-1) + 2*(depthOutput % a
         enddo

         block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_global_ocean_read_depth_levels!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_tracer_lat_lon
!
!> \brief   Read Lat/Lon for tracers in global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the latitude and longitude coordinats for tracers
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_tracer_lat_lon(domain, i
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: tracerStream

       character (len=StrKIND), pointer :: config_global_ocean_temperatu
            config_global_ocean_tracer_lat_varname, config_global_ocean_
            config_global_ocean_tracer_lon_varname, config_global_ocean_
            config_global_ocean_tracer_depth_varname, config_global_ocea

       real (kind=RKIND), pointer :: config_global_ocean_tracer_depth_co

       logical, pointer :: config_global_ocean_tracer_latlon_degrees

       integer :: iLat, iLon

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_lat_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlat_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_lon_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_depth_varnam
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_ndepth_dimna
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_latlon_degre
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_depth_conver

       ! Define stream for depth levels
       call MPAS_createStream(tracerStream, domain % iocontext, config_g
                              MPAS_IO_READ, ierr=iErr)

       ! Setup tracerLat and tracerLon fields for stream to be read in
       tracerLat % fieldName = trim(config_global_ocean_tracer_lat_varna
       tracerLat % dimSizes(1) = nLatTracer
       tracerLat % dimNames(1) = trim(config_global_ocean_tracer_nlat_di
       tracerLat % isVarArray = .false.
       tracerLat % isPersistent = .true.
       tracerLat % isActive = .true.
       tracerLat % hasTimeDimension = .false.
       tracerLat % block => domain % blocklist
       allocate(tracerLat % attLists(1))
       allocate(tracerLat % array(nLatTracer))

       tracerLon % fieldName = trim(config_global_ocean_tracer_lon_varna
       tracerLon % dimSizes(1) = nLonTracer
       tracerLon % dimNames(1) = trim(config_global_ocean_tracer_nlon_di
       tracerLon % isVarArray = .false.
       tracerLon % isPersistent = .true.
       tracerLon % isActive = .true.
       tracerLon % hasTimeDimension = .false.
       tracerLon % block => domain % blocklist
       allocate(tracerLon % attLists(1))
       allocate(tracerLon % array(nLonTracer))

       tracerDepth % fieldName = trim(config_global_ocean_tracer_depth_v
       tracerDepth % dimSizes(1) = nDepthTracer
       tracerDepth % dimNames(1) = trim(config_global_ocean_tracer_ndept
       tracerDepth % isVarArray = .false.
       tracerDepth % isPersistent = .true.
       tracerDepth % isActive = .true.
       tracerDepth % hasTimeDimension = .false.
       tracerDepth % block => domain % blocklist
       allocate(tracerDepth % attLists(1))
       allocate(tracerDepth % array(nDepthTracer))

       ! Add tracerLat and tracerLon fields to stream
       call MPAS_streamAddField(tracerStream, tracerLat, iErr)
       call MPAS_streamAddField(tracerStream, tracerLon, iErr)
       call MPAS_streamAddField(tracerStream, tracerDepth, iErr)

       ! Read stream
       call MPAS_readStream(tracerStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(tracerStream)

       ! note IC tracer depth is in z coordinates, so negative
       tracerDepth % array(:) = - tracerDepth % array(:) * config_global

       if (config_global_ocean_tracer_latlon_degrees) then
          do iLat = 1, nLatTracer
             tracerLat % array(iLat) = tracerLat % array(iLat) * pii / 1
          end do

          do iLon = 1, nLonTracer
             tracerLon % array(iLon) = tracerLon % array(iLon) * pii / 1
          end do
       end if

    end subroutine ocn_init_setup_global_ocean_read_tracer_lat_lon!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_swData_lat_lon
!
!> \brief   Read Lat/Lon for swData in global ocean test case
!> \author  Luke Van Roekel
!> \date    11/16/2015
!> \details
!>  This routine reads the latitude and longitude coordinats for swData 
!           clearSkyRadiation, zenithangle) from the swData IC file.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_swData_lat_lon(domain, i
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: SWStream

       character (len=StrKIND), pointer :: config_global_ocean_swData_fi
                                           config_global_ocean_swData_nl
                                           config_global_ocean_swData_nl

       logical, pointer :: config_global_ocean_swData_latlon_degrees

       integer :: iLat, iLon

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_swData_lat_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_swData_nlat_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_swData_lon_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_swData_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_swData_latlon_degre

       ! Define stream for depth levels
       call MPAS_createStream(SWStream, domain % iocontext, config_globa
                              MPAS_IO_READ, ierr=iErr)

       ! Setup tracerLat and tracerLon fields for stream to be read in
       swDataLat % fieldName = trim(config_global_ocean_swData_lat_varna
       swDataLat % dimSizes(1) = nLatSW
       swDataLat % dimNames(1) = trim(config_global_ocean_swData_nlat_di
       swDataLat % isVarArray = .false.
       swDataLat % isPersistent = .true.
       swDataLat % isActive = .true.
       swDataLat % hasTimeDimension = .false.
       swDataLat % block => domain % blocklist
       allocate(swDataLat % attLists(1))
       allocate(swDataLat % array(nLatSW))

       swDataLon % fieldName = trim(config_global_ocean_swData_lon_varna
       swDataLon % dimSizes(1) = nLonSW
       swDataLon % dimNames(1) = trim(config_global_ocean_swData_nlon_di
       swDataLon % isVarArray = .false.
       swDataLon % isPersistent = .true.
       swDataLon % isActive = .true.
       swDataLon % hasTimeDimension = .false.
       swDataLon % block => domain % blocklist
       allocate(swDataLon % attLists(1))
       allocate(swDataLon % array(nLonSW))

       ! Add tracerLat and tracerLon fields to stream
       call MPAS_streamAddField(SWStream, swDataLat, iErr)
       call MPAS_streamAddField(SWStream, swDataLon, iErr)

       ! Read stream
       call MPAS_readStream(SWStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(SWStream)

       if (config_global_ocean_swData_latlon_degrees) then
          do iLat = 1, nLatSW
             swDataLat % array(iLat) = swDataLat % array(iLat) * pii / 1
          end do

          do iLon = 1, nLonSW
             swDataLon % array(iLon) = swDataLon % array(iLon) * pii / 1
          end do
       end if

    end subroutine ocn_init_setup_global_ocean_read_swData_lat_lon!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_ecosys_lat_lon
!
!> \brief   Read Lat/Lon for ecosys in global ocean test case
!> \author  Mark Petersen
!> \date    Aug 19 2016
!> \details
!>  This routine reads the latitude and longitude coordinats for ecosys
!>  from the ecosys IC file.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_ecosys_lat_lon(domain, i
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: tracerStream

       character (len=StrKIND), pointer :: config_global_ocean_ecosys_fi
            config_global_ocean_ecosys_lat_varname, config_global_ocean_
            config_global_ocean_ecosys_lon_varname, config_global_ocean_
            config_global_ocean_ecosys_depth_varname, config_global_ocea

       real (kind=RKIND), pointer :: config_global_ocean_ecosys_depth_co

       logical, pointer :: config_global_ocean_ecosys_latlon_degrees

       integer :: iLat, iLon

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_lat_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_nlat_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_lon_varname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_depth_varnam
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_ndepth_dimna
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_latlon_degre
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_ecosys_depth_conver

       ! Define stream for depth levels
       call MPAS_createStream(tracerStream, domain % iocontext, config_g
                              MPAS_IO_READ, ierr=iErr)

       ! Setup tracerLat and tracerLon fields for stream to be read in
       tracerLat % fieldName = trim(config_global_ocean_ecosys_lat_varna
       tracerLat % dimSizes(1) = nLatEcosys
       tracerLat % dimNames(1) = trim(config_global_ocean_ecosys_nlat_di
       tracerLat % isVarArray = .false.
       tracerLat % isPersistent = .true.
       tracerLat % isActive = .true.
       tracerLat % hasTimeDimension = .false.
       tracerLat % block => domain % blocklist
       allocate(tracerLat % attLists(1))
       allocate(tracerLat % array(nLatEcosys))

       tracerLon % fieldName = trim(config_global_ocean_ecosys_lon_varna
       tracerLon % dimSizes(1) = nLonEcosys
       tracerLon % dimNames(1) = trim(config_global_ocean_ecosys_nlon_di
       tracerLon % isVarArray = .false.
       tracerLon % isPersistent = .true.
       tracerLon % isActive = .true.
       tracerLon % hasTimeDimension = .false.
       tracerLon % block => domain % blocklist
       allocate(tracerLon % attLists(1))
       allocate(tracerLon % array(nLonEcosys))

       tracerDepth % fieldName = trim(config_global_ocean_ecosys_depth_v
       tracerDepth % dimSizes(1) = nDepthEcosys
       tracerDepth % dimNames(1) = trim(config_global_ocean_ecosys_ndept
       tracerDepth % isVarArray = .false.
       tracerDepth % isPersistent = .true.
       tracerDepth % isActive = .true.
       tracerDepth % hasTimeDimension = .false.
       tracerDepth % block => domain % blocklist
       allocate(tracerDepth % attLists(1))
       allocate(tracerDepth % array(nDepthEcosys))

       ! Add ecosys Lat, Lon and Depth fields to stream
       call MPAS_streamAddField(tracerStream, tracerLat, iErr)
       call MPAS_streamAddField(tracerStream, tracerLon, iErr)
       call MPAS_streamAddField(tracerStream, tracerDepth, iErr)

       ! Read stream
       call MPAS_readStream(tracerStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(tracerStream)

       ! note IC tracer depth is in z coordinates, so negative
       tracerDepth % array(:) = - tracerDepth % array(:) * config_global

       if (config_global_ocean_ecosys_latlon_degrees) then
          do iLat = 1, nLatEcosys
             tracerLat % array(iLat) = tracerLat % array(iLat) * pii / 1
          end do

          do iLon = 1, nLonEcosys
             tracerLon % array(iLon) = tracerLon % array(iLon) * pii / 1
          end do
       end if

    end subroutine ocn_init_setup_global_ocean_read_ecosys_lat_lon!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_temperature
!
!> \brief   Read temperature ICs for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the temperature field from the temperature IC fil
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_temperature(domain, iErr
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: tracerStream

       character (len=StrKIND), pointer :: config_global_ocean_temperatu
                                           config_global_ocean_tracer_nl
                                           config_global_ocean_depth_dim

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_temperature_varname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlat_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_

       ! Define stream for temperature IC
       call MPAS_createStream(tracerStream, domain % iocontext, config_g
                              MPAS_IO_READ, ierr=iErr)

       ! Setup temperature field for stream to be read in
       tracerIC % fieldName = trim(config_global_ocean_temperature_varna
       tracerIC % dimSizes(1) = nLonTracer
       tracerIC % dimSizes(2) = nLatTracer
       tracerIC % dimSizes(3) = nDepthTracer
       tracerIC % dimNames(1) = trim(config_global_ocean_tracer_nlon_dim
       tracerIC % dimNames(2) = trim(config_global_ocean_tracer_nlat_dim
       tracerIC % dimNames(3) = trim(config_global_ocean_depth_dimname)
       tracerIC % isVarArray = .false.
       tracerIC % isPersistent = .true.
       tracerIC % isActive = .true.
       tracerIC % hasTimeDimension = .false.
       tracerIC % block => domain % blocklist

       ! Add temperature field to stream
       call MPAS_streamAddField(tracerStream, tracerIC, iErr)

       ! Read stream
       call MPAS_readStream(tracerStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(tracerStream)

    end subroutine ocn_init_setup_global_ocean_read_temperature!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_salinity
!
!> \brief   Read salinity ICs for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the salinity field from the salinity IC file.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_salinity(domain, iErr)!{
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: tracerStream

       character (len=StrKIND), pointer :: config_global_ocean_salinity_
                                           config_global_ocean_tracer_nl
                                           config_global_ocean_depth_dim

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlat_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_

       ! Define stream for salinity IC
       call MPAS_createStream(tracerStream, domain % iocontext, config_g
                              MPAS_IO_READ, ierr=iErr)

       ! Setup salinity field for stream to be read in
       tracerIC % fieldName = trim(config_global_ocean_salinity_varname)
       tracerIC % dimSizes(1) = nLonTracer
       tracerIC % dimSizes(2) = nLatTracer
       tracerIC % dimSizes(3) = nDepthTracer
       tracerIC % dimNames(1) = trim(config_global_ocean_tracer_nlon_dim
       tracerIC % dimNames(2) = trim(config_global_ocean_tracer_nlat_dim
       tracerIC % dimNames(3) = trim(config_global_ocean_depth_dimname)
       tracerIC % isVarArray = .false.
       tracerIC % isPersistent = .true.
       tracerIC % isActive = .true.
       tracerIC % hasTimeDimension = .false.
       tracerIC % block => domain % blocklist
       allocate(tracerIC % attLists(1))
       allocate(tracerIC % array(nLonTracer, nLatTracer, nDepthTracer))

       ! Add salinity field to stream
       call MPAS_streamAddField(tracerStream, tracerIC, iErr)

       ! Read stream
       call MPAS_readStream(tracerStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(tracerStream)

    end subroutine ocn_init_setup_global_ocean_read_salinity!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_ecosys
!
!> \brief   Read ecosys ICs for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the ecosys fields from the ecosys IC file.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_ecosys(domain, fieldName

       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       character (len=StrKIND), intent(in) :: fieldName, fileName

       type (MPAS_Stream_type) :: tracerStream

       character (len=StrKIND), pointer :: config_global_ocean_ecosys_nl
                                           config_global_ocean_ecosys_nl
                                           config_global_ocean_depth_dim

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_nlon_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_nlat_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_depth_dimname)

       ! Define stream for ecosys IC
       call MPAS_createStream(tracerStream, domain % iocontext, fileName

       ! Setup ecosys field for stream to be read in
       tracerIC % fieldName = trim(fieldName)
       tracerIC % dimSizes(1) = nLonEcosys
       tracerIC % dimSizes(2) = nLatEcosys
       tracerIC % dimSizes(3) = nDepthEcosys
       tracerIC % dimNames(1) = trim(config_global_ocean_ecosys_nlon_dim
       tracerIC % dimNames(2) = trim(config_global_ocean_ecosys_nlat_dim
       tracerIC % dimNames(3) = trim(config_global_ocean_depth_dimname)
       tracerIC % isVarArray = .false.
       tracerIC % isPersistent = .true.
       tracerIC % isActive = .true.
       tracerIC % hasTimeDimension = .false.
       tracerIC % block => domain % blocklist

       ! Add ecosys field to stream
       call MPAS_streamAddField(tracerStream, tracerIC, iErr)

       ! Read stream
       call MPAS_readStream(tracerStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(tracerStream)

    end subroutine ocn_init_setup_global_ocean_read_ecosys!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_ecosys_forcing
!
!> \brief   Read ecosys forcing for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine reads the ecosys forcing fields from the ecosys forcing
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_ecosys_forcing(domain, f

       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       character (len=StrKIND), intent(in) :: fieldName, fileName

       type (MPAS_Stream_type) :: ecosysForcingStream

       character (len=StrKIND), pointer :: config_global_ocean_ecosys_nl
                                           config_global_ocean_ecosys_nl
                                           config_global_ocean_ecosys_fo

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_nlon_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_nlat_dimname)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_forcing_time_dimname)

       ! Define stream for ecosys forcing
       call MPAS_createStream(ecosysForcingStream, domain % iocontext, f

       ! Setup ecosys field for stream to be read in
       ecosysForcingIC % fieldName = trim(fieldName)
       ecosysForcingIC % dimSizes(1) = nLonEcosys
       ecosysForcingIC % dimSizes(2) = nLatEcosys
       nTimes = 1
       ecosysForcingIC % dimSizes(3) = nTimes
       ecosysForcingIC % dimNames(1) = trim(config_global_ocean_ecosys_n
       ecosysForcingIC % dimNames(2) = trim(config_global_ocean_ecosys_n
       ecosysForcingIC % dimNames(3) = trim(config_global_ocean_ecosys_f
       ecosysForcingIC % isVarArray = .false.
       ecosysForcingIC % isPersistent = .true.
       ecosysForcingIC % isActive = .true.
       ecosysForcingIC % hasTimeDimension = .false.
       ecosysForcingIC % block => domain % blocklist

       ! Add ecosys field to stream
       call MPAS_streamAddField(ecosysForcingStream, ecosysForcingIC, iE

       ! Read stream
       call MPAS_readStream(ecosysForcingStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(ecosysForcingStream)

    end subroutine ocn_init_setup_global_ocean_read_ecosys_forcing!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_tracers
!
!> \brief   Interpolate tracer quantities to MPAS grid
!> \author  Mark Petersen, Doug Jacobsen, Xylar Asay-Davis
!> \date    08/23/2016
!> \details
!>  This routine interpolates the temperature/salinity data read in from
!>  initial condition file to the MPAS grid.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_interpolate_tracers(domain, t

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), dimension(:, :, :), intent(inout) :: tracerArra
      integer, intent(in) :: tracerIndex
      integer, intent(out) :: iErr
      character (len=StrKIND), intent(in) :: interpTracerName

      type (block_type), pointer :: block_ptr
      type (mpas_pool_type), pointer :: meshPool, scratchPool, diagnosti

      real (kind=RKIND) :: counter
      integer :: iSmooth, j, coc, iCell, k, nDepth
      integer, pointer :: nCells, nVertLevels

      integer, dimension(:), pointer :: maxLevelCell, nEdgesOnCell
      integer, dimension(:, :), pointer :: cellsOnCell

      real (kind=RKIND), dimension(:), pointer :: latCell, lonCell
      real (kind=RKIND), dimension(:, :), pointer :: smoothedTracer

      character (len=StrKIND), pointer :: config_global_ocean_tracer_met
      integer, pointer ::  config_global_ocean_smooth_TS_iterations

      real (kind=RKIND), dimension(:), pointer :: outTracerColumn
      real (kind=RKIND), dimension(:,:), pointer :: zMid
      integer :: inKMax, outKMax

      type (field2DReal), pointer :: interpTracerField
      real (kind=RKIND), dimension(:,:), pointer :: interpTracer

      iErr = 0

      call mpas_pool_get_config(domain % configs, 'config_global_ocean_t
           config_global_ocean_tracer_method)
      call mpas_pool_get_config(domain % configs, 'config_global_ocean_s
           config_global_ocean_smooth_TS_iterations)

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo
         call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scra

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         call mpas_pool_get_array(meshPool, 'latCell', latCell)
         call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

         call mpas_pool_get_array(scratchPool, trim(interpTracerName), i

         if (config_global_ocean_tracer_method .eq. "nearest_neighbor") 
            call ocn_init_interpolation_nearest_horiz(tracerLon % array,
                 tracerIC % array, nLonTracer, nLatTracer, &
                 lonCell, latCell, interpTracer, nCells, &
                 inXPeriod = 2.0_RKIND * pii)

         elseif (config_global_ocean_tracer_method .eq. "bilinear_interp

            call ocn_init_interpolation_bilinear_horiz(tracerLon % array
                 tracerIC % array, nLonTracer, nLatTracer, &
                 lonCell, latCell, interpTracer, nCells, &
                 inXPeriod = 2.0_RKIND * pii)

         else
            call mpas_log_write( 'Invalid choice of config_global_ocean_
            iErr = 1
            call mpas_dmpar_finalize(domain % dminfo)
         endif

         block_ptr => block_ptr % next
      end do

      ! Smooth the tracer
      if (config_global_ocean_smooth_TS_iterations .gt. 0) then
         call mpas_pool_get_subpool(domain % blocklist % structs, 'scrat

         do iSmooth = 1,config_global_ocean_smooth_TS_iterations

            block_ptr => domain % blocklist
            do while(associated(block_ptr))
               call mpas_pool_get_subpool(block_ptr % structs, 'mesh', m
               call mpas_pool_get_subpool(block_ptr % structs, 'scratch'

               call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

               call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdges
               call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOn

               call mpas_pool_get_array(scratchPool, trim(interpTracerNa
               call mpas_pool_get_array(scratchPool, trim(interpTracerNa

               nDepth = size(smoothedTracer, 1)

               ! initialize smoothed tracer with original values
               smoothedTracer = interpTracer

               do iCell = 1, nCells

                  do k = 1, nDepth
                     ! Initialize counter to 1 because of central cell i
                     counter = 1

                     do j = 1, nEdgesOnCell(iCell)
                        coc = cellsOnCell(j, iCell)
                        if (coc<nCells+1) then
                           smoothedTracer(k, iCell) = smoothedTracer(k, 
                           counter = counter + 1
                        end if

                     end do ! edgesOnCell

                     smoothedTracer(k, iCell) = smoothedTracer(k, iCell)

                  end do ! k level

               end do ! iCell

               interpTracer = smoothedTracer

               block_ptr => block_ptr % next
            end do

            call mpas_pool_get_field(scratchPool, trim(interpTracerName)
            call mpas_dmpar_exch_halo_field(interpTracerField)

         end do ! iSmooth

      endif

      ! reinterpolate tracers from original depths to zMid for PBCs or o

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo
         call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', 
         call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scra

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLeve

         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
         call mpas_pool_get_array(scratchPool, trim(interpTracerName), i

         allocate(outTracerColumn(nVertLevels))

         inKMax = size(interpTracer, 1)
         do iCell = 1, nCells
            outKMax = maxLevelCell(iCell)
            if(outKMax < 1) cycle ! nothing to interpolate

            outTracerColumn(:) = 9.969209968386869e+36_RKIND
            call ocn_init_interpolation_linear_vert(tracerDepth % array(
                 interpTracer(1:inKMax,iCell), &
                 inKMax, &
                 zMid(1:outKMax,iCell), &
                 outTracerColumn(1:outKMax), &
                 outKMax, &
                 extrapolate=.false.)
            tracerArray(tracerIndex,1:outKMax,iCell) = outTracerColumn(1

         end do

         deallocate(outTracerColumn)

         block_ptr => block_ptr % next
      end do

    end subroutine ocn_init_setup_global_ocean_interpolate_tracers!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_ecosys_forcing
!
!> \brief   Interpolate ecosys forcing quantities to MPAS grid
!> \author  Doug Jacobsen
!> \date    03/05/2014
!> \details
!>  This routine interpolates the ecosys forcing data read in from the
!>  forcing file to the MPAS grid.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_interpolate_ecosys_forcing(do

       type (domain_type), intent(inout) :: domain
       character (len=StrKIND), intent(in) :: fieldName, poolName
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr
       type (mpas_pool_type), pointer :: meshPool, forcingPool, ecosysAu

       integer :: timeCounter
       integer, pointer :: nCells, nCellsSolve

       real (kind=RKIND), dimension(:), pointer :: latCell, lonCell
       real (kind=RKIND), dimension(:), pointer :: ecosysForcingField

       character (len=StrKIND), pointer :: config_global_ocean_ecosys_me
       integer, pointer ::  config_global_ocean_smooth_ecosys_iterations

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_ecosys_method)
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
            config_global_ocean_smooth_ecosys_iterations)

       timeCounter = 1

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', eco

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
          call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSo

          call mpas_pool_get_array(meshPool, 'latCell', latCell)
          call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

          if (trim(poolName) == 'ecosysAuxiliary') then
             call mpas_pool_get_array(ecosysAuxiliary, trim(fieldName), 
          else if (trim(poolName) == 'forcing') then
             call mpas_pool_get_array(forcingPool, trim(fieldName), ecos
          end if

          if (config_global_ocean_ecosys_method .eq. "nearest_neighbor")
             call ocn_init_interpolation_nearest_horiz(tracerLon % array
                  ecosysForcingIC % array(:,:,timeCounter), nLonEcosys, 
                  lonCell, latCell, ecosysForcingField, nCells, &
                  inXPeriod = 2.0_RKIND * pii)

          elseif (config_global_ocean_ecosys_method .eq. "bilinear_inter
             call ocn_init_interpolation_bilinear_horiz(tracerLon % arra
                  ecosysForcingIC % array(:,:,timeCounter), nLonEcosys, 
                  lonCell, latCell, ecosysForcingField, nCells, &
                  inXPeriod = 2.0_RKIND * pii)
          else
             call mpas_log_write( 'Invalid choice of config_global_ocean
             iErr = 1
             call mpas_dmpar_finalize(domain % dminfo)
          endif

          block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_global_ocean_interpolate_ecosys_forcin

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_restoring
!
!> \brief   Copy tracer quantities for restoring
!> \author  Doug Jacobsen, Xylar Asay-Davis
!> \date    03/05/2014
!> \details
!>  This routine copies temperature/salinity into surface and interior r
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_interpolate_restoring(domain,
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr
       type (mpas_pool_type), pointer :: meshPool, statePool, tracersPoo
       type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsPo

       real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
       real (kind=RKIND), dimension(:, :), pointer ::    activeTracersPi
       real (kind=RKIND), dimension(:, :, :), pointer :: activeTracersIn

       real (kind=RKIND), pointer :: config_global_ocean_piston_velocity
       real (kind=RKIND), pointer :: config_global_ocean_interior_restor

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
          config_global_ocean_interior_restore_rate)

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for

          call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
          call mpas_pool_get_array(tracersPool, 'activeTracers', activeT

          call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestori
          call mpas_pool_get_subpool(forcingPool, 'tracersInteriorRestor
          call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'a
                                   activeTracersSurfaceRestoringValue, 1
          call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'a
                                   activeTracersPistonVelocity, 1)
          call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, '
                                   activeTracersInteriorRestoringValue, 
          call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, '
                                   activeTracersInteriorRestoringRate, 1

          ! set interior restoring values and rate
          if ( associated(activeTracersInteriorRestoringValue) .and. ass
             activeTracersInteriorRestoringValue(:, :, :) = activeTracer
          end if

          if ( associated(activeTracersInteriorRestoringRate) ) then
             activeTracersInteriorRestoringRate(:, :, :) = config_global
          end if

           ! set surface restoring values and rate
          if ( associated(activeTracersSurfaceRestoringValue) .and. asso
             activeTracersSurfaceRestoringValue(:, :) = activeTracers(:,
          end if

          if ( associated(activeTracersPistonVelocity) ) then
             activeTracersPistonVelocity(:, :) = config_global_ocean_pis
          end if

          block_ptr => block_ptr % next
       end do


    end subroutine ocn_init_setup_global_ocean_interpolate_restoring!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_swData
!
!> \brief   Interpolate penetrating shortwave radiation quantities to MP
!> \author  Luke Van Roekel, Xylar Asay-Davis
!> \date    11/11/2015
!> \details
!>  This routine interpolates the penetrating swData data read in from t
!>  initial condition file to the MPAS grid.
!
!-----------------------------------------------------------------------

subroutine ocn_init_setup_global_ocean_interpolate_swData(domain, iErr)!
   type (domain_type), intent(inout) :: domain
   integer, intent(out) :: iErr

   type (block_type), pointer :: block_ptr
   type (MPAS_Stream_type) :: zenithStream, chlorophyllStream, clearSkyS
   type (mpas_pool_type), pointer :: meshPool, statePool, shortwavePool,

   type(MPAS_TimeInterval_type) :: timeStep ! time step interval
   type(MPAS_Time_Type) :: currentTime
   character(len=STRKIND) :: currentTimeStamp

   integer :: monIndex
   integer, pointer :: nCells, nCellsSolve, maxLevelCell

   integer, dimension(12), parameter :: daysInMonth     = (/31,28,31,30,

   real (kind=RKIND), dimension(:), pointer :: chlorophyllData, zenithAn
   real (kind=RKIND), dimension(:), pointer :: latCell, lonCell

   character (len=StrKIND), pointer :: config_global_ocean_swData_method
   character (len=StrKIND), pointer :: config_global_ocean_swData_file, 
                                       config_global_ocean_swData_nlon_d
                                       config_global_ocean_chlorophyll_v

   iErr = 0

   call mpas_pool_get_config(domain % configs, 'config_global_ocean_swDa
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_swDa
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_zeni
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_chlo
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_clea
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_swDa
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_swDa
   call mpas_pool_get_config(domain % configs, 'config_global_ocean_swDa
   ! Define stream for zenithAngle IC
   call MPAS_createStream(zenithStream, domain % iocontext, config_globa
                          ierr=iErr)
   call MPAS_createStream(chlorophyllStream, domain % iocontext, config_
                          ierr=iErr)
   call MPAS_createStream(clearSkyStream, domain % iocontext, config_glo
                          ierr=iErr)


   ! Setup zenithAngle field for stream to be read in

   zenithAngleIC % fieldName = trim(config_global_ocean_zenithAngle_varn
   zenithAngleIC % dimSizes(1) = nLonSW
   zenithAngleIC % dimSizes(2) = nLatSW
   zenithAngleIC % dimNames(1) = trim(config_global_ocean_swData_nlon_di
   zenithAngleIC % dimNames(2) = trim(config_global_ocean_swData_nlat_di

   zenithAngleIC % isVarArray = .false.
   zenithAngleIC % isPersistent = .true.
   zenithAngleIC % isActive = .true.
   zenithAngleIC % hasTimeDimension = .false.
   zenithAngleIC % block => domain % blocklist
   allocate(zenithAngleIC % attLists(1))
   allocate(zenithAngleIC % array(nLonSW, nLatSW))

   ! Setup zenithAngle field for stream to be read in
   chlorophyllIC % fieldName = trim(config_global_ocean_chlorophyll_varn
   chlorophyllIC % dimSizes(1) = nLonSW
   chlorophyllIC % dimSizes(2) = nLatSW
   chlorophyllIC % dimNames(1) = trim(config_global_ocean_swData_nlon_di
   chlorophyllIC % dimNames(2) = trim(config_global_ocean_swData_nlat_di
   chlorophyllIC % isVarArray = .false.
   chlorophyllIC % isPersistent = .true.
   chlorophyllIC % isActive = .true.
   chlorophyllIC % hasTimeDimension = .false.
   chlorophyllIC % block => domain % blocklist
   allocate(chlorophyllIC % attLists(1))
   allocate(chlorophyllIC % array(nLonSW, nLatSW))

   ! Setup zenithAngle field for stream to be read in
   clearSKYIC % fieldName = trim(config_global_ocean_clearSky_varname)
   clearSKYIC % dimSizes(1) = nLonSW
   clearSKYIC % dimSizes(2) = nLatSW
   clearSKYIC % dimNames(1) = trim(config_global_ocean_swData_nlon_dimna
   clearSKYIC % dimNames(2) = trim(config_global_ocean_swData_nlat_dimna
   clearSKYIC % isVarArray = .false.
   clearSKYIC % isPersistent = .true.
   clearSKYIC % isActive = .true.
   clearSKYIC % hasTimeDimension = .false.
   clearSKYIC % block => domain % blocklist
   allocate(clearSKYIC % attLists(1))
   allocate(clearSKYIC % array(nLonSW, nLatSW))
   ! Add chlorophyll field to stream

   call MPAS_streamAddField(zenithStream, zenithAngleIC, iErr)
   call MPAS_streamAddField(chlorophyllStream, chlorophyllIC, iErr)
   call MPAS_streamAddField(clearSkyStream, clearSKYIC, iErr)

   do monIndex=1,12
   block_ptr => domain % blocklist
   do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block_ptr % structs, 'state', statePool
      call mpas_pool_get_subpool(block_ptr % structs, 'shortwave', short
      call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', dia

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(diagnosticsPool, 'xtime', xtime)
      call mpas_pool_get_array(meshPool, 'latCell', latCell)
      call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      call mpas_pool_get_array(shortwavePool, 'chlorophyllData', chlorop
      call mpas_pool_get_array(shortWavePool, 'zenithAngle', zenithAngle
      call mpas_pool_get_array(shortWavePool, 'clearSkyRadiation', clear

   ! Read stream

      call MPAS_readStream(zenithStream, monIndex, iErr)
      call MPAS_readStream(chlorophyllStream, monIndex, iErr)
      call MPAS_readStream(clearSkyStream, monIndex, iErr)


      if (config_global_ocean_swData_method .eq. "nearest_neighbor") the
         call ocn_init_interpolation_nearest_horiz(swDataLon % array, sw
                                                   chlorophyllIC % array
                                                   lonCell, latCell, chl
                                                   inXPeriod = 2.0_RKIND

         call ocn_init_interpolation_nearest_horiz(swDataLon % array, sw
                                                   zenithAngleIC % array
                                                   lonCell, latCell, zen
                                                   inXPeriod = 2.0_RKIND

         call ocn_init_interpolation_nearest_horiz(swDataLon % array, sw
                                                   clearSKYIC % array, n
                                                   lonCell, latCell, cle
                                                   inXPeriod = 2.0_RKIND

      elseif (config_global_ocean_swData_method .eq. "bilinear_interpola
         call ocn_init_interpolation_bilinear_horiz(swDataLon % array, s
                                                    chlorophyllIC % arra
                                                    lonCell, latCell, ch
                                                    inXPeriod = 2.0_RKIN

         call ocn_init_interpolation_bilinear_horiz(swDataLon % array, s
                                                    zenithAngleIC % arra
                                                    lonCell, latCell, ze
                                                    inXPeriod = 2.0_RKIN

         call ocn_init_interpolation_bilinear_horiz(swDataLon % array, s
                                                    clearSKYIC % array, 
                                                    lonCell, latCell, cl
                                                    inXPeriod = 2.0_RKIN
     else
         call mpas_log_write( 'Invalid choice of config_global_ocean_swD
         iErr = 1
         call mpas_dmpar_finalize(domain % dminfo)
      endif

      block_ptr => block_ptr % next
   end do !loop on blocks

  ! increment clock with month string

   currentTime = mpas_get_clock_time(domain % clock, MPAS_NOW, iErr)
   call mpas_get_time(currentTime, dateTimeString=currentTimeStamp)

   xtime=currentTimeStamp
   call mpas_stream_mgr_write(domain % streamManager, streamID='shortwav
                              forceWriteNow=.true., ierr=ierr)
   call mpas_set_timeInterval(timeStep, dt=real(daysInMonth(monIndex),RK
   call mpas_advance_clock(domain % clock, timeStep)

   enddo  !ends loop over months

   ! Close stream
   call MPAS_closeStream(zenithStream)
   call MPAS_closeStream(chlorophyllStream)
   call MPAS_closeStream(clearSkyStream)

   ! reset mpas clock for other streams and final write

   currentTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME, iE
   call mpas_set_clock_time(domain%clock, currentTime  , MPAS_NOW,iErr)
   currentTime = mpas_get_clock_time(domain % clock, MPAS_NOW, iErr)
   call mpas_get_time(currentTime, dateTimeString=currentTimeStamp)

   xtime=currentTimeStamp
   call mpas_stream_mgr_reset_alarms(domain%streamManager, streamID='sho
                                     direction=MPAS_STREAM_OUTPUT, ierr=

end subroutine ocn_init_setup_global_ocean_interpolate_swData!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_read_windstress
!
!> \brief   Read the windstress IC file
!> \author  Doug Jacobsen
!> \date    03/07/2014
!> \details
!>  This routine reads the windstress IC file, including latitude and lo
!>   information for windstress data.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_read_windstress(domain, iErr)
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (MPAS_Stream_type) :: windstressStream

       character (len=StrKIND), pointer :: config_global_ocean_windstres
                                           config_global_ocean_windstres
                                           config_global_ocean_windstres
                                           config_global_ocean_windstres
                                           config_global_ocean_windstres
                                           config_global_ocean_windstres

       logical, pointer :: config_global_ocean_windstress_latlon_degrees

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_lat_varn
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_nlat_dim
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_lon_varn
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_nlon_dim
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_zonal_va
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_meridion
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_latlon_d

       ! Define stream for depth levels
       call MPAS_createStream(windstressStream, domain % iocontext, conf
                              MPAS_IO_READ, ierr=iErr)

       ! Setup windLat, windLon, and windIC fields for stream to be read
       windLat % fieldName = trim(config_global_ocean_windstress_lat_var
       windLat % dimSizes(1) = nLatWind
       windLat % dimNames(1) = trim(config_global_ocean_windstress_nlat_
       windLat % isVarArray = .false.
       windLat % isPersistent = .true.
       windLat % isActive = .true.
       windLat % hasTimeDimension = .false.
       windLat % block => domain % blocklist
       allocate(windLat % attLists(1))
       allocate(windLat % array(nLatWind))

       windLon % fieldName = trim(config_global_ocean_windstress_lon_var
       windLon % dimSizes(1) = nLonWind
       windLon % dimNames(1) = trim(config_global_ocean_windstress_nlon_
       windLon % isVarArray = .false.
       windLon % isPersistent = .true.
       windLon % isActive = .true.
       windLon % hasTimeDimension = .false.
       windLon % block => domain % blocklist
       allocate(windLon % attLists(1))
       allocate(windLon % array(nLonWind))

       zonalWindIC % fieldName = trim(config_global_ocean_windstress_zon
       zonalWindIC % dimSizes(1) = nLonWind
       zonalWindIC % dimSizes(2) = nLatWind
       zonalWindIC % dimNames(1) = trim(config_global_ocean_windstress_n
       zonalWindIC % dimNames(2) = trim(config_global_ocean_windstress_n
       zonalWindIC % isVarArray = .false.
       zonalWindIC % isPersistent = .true.
       zonalWindIC % isActive = .true.
       zonalWindIC % hasTimeDimension = .false.
       zonalWindIC % block => domain % blocklist
       allocate(zonalWindIC % attLists(1))
       allocate(zonalWindIC % array(nLonWind, nLatWind))

       meridionalWindIC % fieldName = trim(config_global_ocean_windstres
       meridionalWindIC % dimSizes(1) = nLonWind
       meridionalWindIC % dimSizes(2) = nLatWind
       meridionalWindIC % dimNames(1) = trim(config_global_ocean_windstr
       meridionalWindIC % dimNames(2) = trim(config_global_ocean_windstr
       meridionalWindIC % isVarArray = .false.
       meridionalWindIC % isPersistent = .true.
       meridionalWindIC % isActive = .true.
       meridionalWindIC % hasTimeDimension = .false.
       meridionalWindIC % block => domain % blocklist
       allocate(meridionalWindIC % attLists(1))
       allocate(meridionalWindIC % array(nLonWind, nLatWind))

       ! Add windLat, windLon, and windIC fields to stream
       call MPAS_streamAddField(windstressStream, windLat, iErr)
       call MPAS_streamAddField(windstressStream, windLon, iErr)
       call MPAS_streamAddField(windstressStream, zonalWindIC, iErr)
       call MPAS_streamAddField(windstressStream, meridionalWindIC, iErr

       ! Read stream
       call MPAS_readStream(windstressStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(windstressStream)

       if (config_global_ocean_windstress_latlon_degrees) then
          windLat % array(:) = windLat % array(:) * pii / 180.0_RKIND
          windLon % array(:) = windLon % array(:) * pii / 180.0_RKIND
       end if

    end subroutine ocn_init_setup_global_ocean_read_windstress!}}}

!***********************************************************************
!
!  routine ocn_init_setup_global_ocean_interpolate_windstress
!
!> \brief   Interpolate the windstress IC to MPAS mesh
!> \author  Doug Jacobsen
!> \date    03/07/2014
!> \details
!>  This routine interpolates windstress data to the MPAS mesh.
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_global_ocean_interpolate_windstress(domain
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: meshPool, forcingPool

       real (kind=RKIND), dimension(:), pointer :: latCell, lonCell, win

       integer, pointer :: nCells

       logical, pointer :: config_use_bulk_wind_stress
       character (len=StrKIND), pointer :: config_global_ocean_windstres
       real (kind=RKIND), pointer :: config_global_ocean_windstress_conv

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_use_bulk_wind
       if (.not.config_use_bulk_wind_stress) then
          call mpas_log_write( ' WARNING: wind stress not initialized be
          return
       endif

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_windstress_conversi

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

          call mpas_pool_get_array(meshPool, 'latCell', latCell)
          call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

          call mpas_pool_get_array(forcingPool, 'windStressZonal', windS
          call mpas_pool_get_array(forcingPool, 'windStressMeridional', 

          if (config_global_ocean_windstress_method .eq. "nearest_neighb
             call ocn_init_interpolation_nearest_horiz(windLon % array, 
                                                       zonalWindIC % arr
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             call ocn_init_interpolation_nearest_horiz(windLon % array, 
                                                       meridionalWindIC 
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

          elseif (config_global_ocean_windstress_method .eq. "bilinear_i
             call ocn_init_interpolation_bilinear_horiz(windLon % array,
                                                       zonalWindIC % arr
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

             call ocn_init_interpolation_bilinear_horiz(windLon % array,
                                                       meridionalWindIC 
                                                       lonCell, latCell,
                                                       inXPeriod = 2.0_R

          else
             call mpas_log_write( 'Invalid choice of config_global_ocean
             iErr = 1
             call mpas_dmpar_finalize(domain % dminfo)
          endif

          windStressZonal(:) = windStressZonal(:) * config_global_ocean_
          windStressMeridional(:) = windStressMeridional(:) * config_glo

          block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_global_ocean_interpolate_windstress!}}

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_tracer_fields
!
!> \brief   Tracer field cleanup routine
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine destroys the fields that were created to hold tracer
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_tracer_fields()!{{{
        deallocate(tracerLat % array)
        deallocate(tracerLon % array)
    end subroutine ocn_init_global_ocean_destroy_tracer_fields!}}}

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_topo_fields
!
!> \brief   Topography field cleanup routine
!> \author  Doug Jacobsen
!> \date    03/07/2014
!> \details
!>  This routine destroys the fields that were created to hold topograph
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_topo_fields()!{{{
        deallocate(topoIC % array)
        if(associated(oceanFracIC % array)) deallocate(oceanFracIC % arr
        deallocate(topoLat % array)
        deallocate(topoLon % array)
    end subroutine ocn_init_global_ocean_destroy_topo_fields!}}}

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_land_ice_topography_fields
!
!> \brief   Topography field cleanup routine
!> \author  Jeremy Fyke, Xylar Asay-Davis, Mark Petersen
!> \date    06/23/2015
!> \details
!>  This routine destroys the fields created to hold land ice topography
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_land_ice_topography_fields(
        deallocate(landIceThkIC % array)
        deallocate(landIceDraftIC % array)
        deallocate(landIceThkLat % array)
        deallocate(landIceThkLon % array)
    end subroutine ocn_init_global_ocean_destroy_land_ice_topography_fie

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_windstress_fields
!
!> \brief   Windstress field cleanup routine
!> \author  Doug Jacobsen
!> \date    03/07/2014
!> \details
!>  This routine destroys the fields that were created to hold windstres
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_windstress_fields()!{{{
        deallocate(zonalWindIC % array)
        deallocate(meridionalWindIC % array)
        deallocate(windLat % array)
        deallocate(windLon % array)
    end subroutine ocn_init_global_ocean_destroy_windstress_fields!}}}

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_swData_fields
!
!> \brief   penetrating shortwave data fields cleanup routine
!> \author  Luke Van Roekel
!> \date    11/11/2015
!> \details
!>  This routine destroys the fields that were created to hold penetrati
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_swData_fields()!{{{
        deallocate(chlorophyllIC % array)
        deallocate(zenithAngleIC % array)
        deallocate(clearSKYIC % array)
    end subroutine ocn_init_global_ocean_destroy_swData_fields!}}}

!***********************************************************************
!
!  routine ocn_init_global_ocean_destroy_ecosys_fields
!
!> \brief   Ecosys field cleanup routine
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine destroys the fields that were created to hold ecosys
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_global_ocean_destroy_ecosys_fields()!{{{
        deallocate(tracerLat % array)
        deallocate(tracerLon % array)
    end subroutine ocn_init_global_ocean_destroy_ecosys_fields!}}}

!***********************************************************************
!
!  routine ocn_init_validate_global_ocean
!
!> \brief   Validation for global ocean test case
!> \author  Doug Jacobsen
!> \date    03/04/2014
!> \details
!>  This routine validates the configuration options for the global ocea
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_global_ocean(configPool, packagePool, io

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool, packagePool
      type (mpas_io_context_type), intent(inout), target :: iocontext
      integer, intent(out) :: iErr

      type (mpas_io_context_type), pointer :: iocontext_ptr
      type (MPAS_IO_Handle_type) :: inputFile
      character (len=StrKIND), pointer :: config_init_configuration, &
                                          config_global_ocean_depth_file
                                          config_global_ocean_depth_dimn
                                          config_global_ocean_temperatur
                                          config_global_ocean_salinity_f
                                          config_global_ocean_tracer_nla
                                          config_global_ocean_tracer_nlo
                                          config_global_ocean_tracer_nde
                                          config_global_ocean_topography
                                          config_global_ocean_topography
                                          config_global_ocean_topography
                                          config_global_ocean_windstress
                                          config_global_ocean_windstress
                                          config_global_ocean_windstress
                                          config_global_ocean_land_ice_t
                                          config_global_ocean_land_ice_t
                                          config_global_ocean_land_ice_t
                                          config_global_ocean_swData_fil
                                          config_global_ocean_swData_nlo
                                          config_global_ocean_swData_nla
                                          config_global_ocean_ecosys_fil
                                          config_global_ocean_ecosys_nla
                                          config_global_ocean_ecosys_nlo
                                          config_global_ocean_ecosys_nde

      integer, pointer :: config_vert_levels, config_global_ocean_tracer
                                          config_global_ocean_ecosys_ver
      logical, pointer :: config_use_ecosysTracers
      logical, pointer :: landIceInitActive, config_global_ocean_depress
      logical, pointer :: criticalPassagesActive, config_global_ocean_de

      iocontext_ptr => iocontext
      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('global_ocean')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config

      call mpas_pool_get_config(configPool, 'config_global_ocean_depth_f
                                config_global_ocean_depth_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_depth_d
                                config_global_ocean_depth_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_tempera
                                config_global_ocean_temperature_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_salinit
                                config_global_ocean_salinity_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_tracer_
                                config_global_ocean_tracer_nlat_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_tracer_
                                config_global_ocean_tracer_nlon_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_tracer_
                                config_global_ocean_tracer_ndepth_dimnam
      call mpas_pool_get_config(configPool, 'config_global_ocean_tracer_
                                config_global_ocean_tracer_vert_levels)
      call mpas_pool_get_config(configPool, 'config_global_ocean_topogra
                                config_global_ocean_topography_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_topogra
                                config_global_ocean_topography_nlat_dimn
      call mpas_pool_get_config(configPool, 'config_global_ocean_topogra
                                config_global_ocean_topography_nlon_dimn
      call mpas_pool_get_config(configPool, 'config_global_ocean_depress
                                config_global_ocean_depress_by_land_ice)
      call mpas_pool_get_config(configPool, 'config_use_ecosysTracers', 
                                config_use_ecosysTracers)
      call mpas_pool_get_config(configPool, 'config_global_ocean_land_ic
                                config_global_ocean_land_ice_topo_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_land_ic
                                config_global_ocean_land_ice_topo_nlat_d
      call mpas_pool_get_config(configPool, 'config_global_ocean_land_ic
                                config_global_ocean_land_ice_topo_nlon_d
      call mpas_pool_get_config(configPool, 'config_global_ocean_deepen_
                                config_global_ocean_deepen_critical_pass
      call mpas_pool_get_config(configPool, 'config_global_ocean_windstr
                                config_global_ocean_windstress_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_windstr
                                config_global_ocean_windstress_nlat_dimn
      call mpas_pool_get_config(configPool, 'config_global_ocean_windstr
                                config_global_ocean_windstress_nlon_dimn
      call mpas_pool_get_config(configPool, 'config_global_ocean_swData_
                                config_global_ocean_swData_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_swData_
                                config_global_ocean_swData_nlat_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_swData_
                                config_global_ocean_swData_nlon_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_ecosys_
                                config_global_ocean_ecosys_file)
      call mpas_pool_get_config(configPool, 'config_global_ocean_ecosys_
                                config_global_ocean_ecosys_nlat_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_ecosys_
                                config_global_ocean_ecosys_nlon_dimname)
      call mpas_pool_get_config(configPool, 'config_global_ocean_ecosys_
                                config_global_ocean_ecosys_ndepth_dimnam
      call mpas_pool_get_config(configPool, 'config_global_ocean_ecosys_
                                config_global_ocean_ecosys_vert_levels)

      call mpas_pool_get_package(packagePool, 'landIceInitActive', landI
      if ( config_global_ocean_depress_by_land_ice) then
         landIceInitActive = .true.
      end if

      call mpas_pool_get_package(packagePool, 'criticalPassagesActive', 
      if ( config_global_ocean_deepen_critical_passages) then
         criticalPassagesActive = .true.
      end if

      if (trim(config_global_ocean_depth_file) == 'none') then
         call mpas_log_write( 'Validation failed for global ocean. ' &
             // 'Invalid filename for config_global_ocean_depth_file', M
         iErr = 1
         return
      end if

      inputFile = MPAS_io_open(config_global_ocean_depth_file, MPAS_IO_R
      if (iErr .ne. 0) then
         call mpas_log_write( 'could not open file '// trim(config_globa
         return
      end if

      call MPAS_io_inq_dim(inputFile, config_global_ocean_depth_dimname,

      call MPAS_io_close(inputFile, iErr)

      if (trim(config_global_ocean_temperature_file) == 'none') then
         call mpas_log_write( 'Validation failed for global ocean. ' &
             // 'Invalid filename for config_global_ocean_temperature_fi
         iErr = 1
         return
      end if

      if (trim(config_global_ocean_salinity_file) == 'none') then
         call mpas_log_write( 'Validation failed for global ocean. ' &
             // 'Invalid filename for config_global_ocean_salinity_file'
         iErr = 1
         return
      end if

      inputFile = MPAS_io_open(config_global_ocean_temperature_file, MPA
      if (iErr .ne. 0) then
         call mpas_log_write( 'could not open file '// trim(config_globa
         return
      end if

      call MPAS_io_inq_dim(inputFile, config_global_ocean_tracer_nlat_di
      call MPAS_io_inq_dim(inputFile, config_global_ocean_tracer_nlon_di
      call MPAS_io_inq_dim(inputFile, config_global_ocean_tracer_ndepth_

      call MPAS_io_close(inputFile, iErr)

      if (config_global_ocean_tracer_vert_levels <= 0 .and. nDepthTracer
         config_global_ocean_tracer_vert_levels = nDepthTracer
      else if(config_global_ocean_tracer_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for global ocean. ' &
              // 'Value of config_global_ocean_tracer_vert_levels=-1 ' &
              // 'but nDepthTracer was not correctly read from input fil
         iErr = 1
      end if

      if (trim(config_global_ocean_windstress_file) == 'none') then
         call mpas_log_write( 'Validation failed for global ocean. ' &
             // 'Invalid filename for config_global_ocean_windstress_fil
         iErr = 1
         return
      end if

      inputFile = MPAS_io_open(config_global_ocean_swData_file, MPAS_IO_

      call MPAS_io_inq_dim(inputFile, config_global_ocean_swData_nlat_di
      call MPAS_io_inq_dim(inputFile, config_global_ocean_swData_nlon_di

      call MPAS_io_close(inputFile, iErr)

      if (trim(config_global_ocean_topography_file) == 'none') then
         call mpas_log_write( 'Validation failed for global ocean. ' &
             // 'Invalid filename for config_global_ocean_topography_fil
         iErr = 1
         return
      end if

      inputFile = MPAS_io_open(config_global_ocean_topography_file, MPAS
      if (iErr .ne. 0) then
         call mpas_log_write( 'could not open file '// trim(config_globa
         return
      end if

      call MPAS_io_inq_dim(inputFile, config_global_ocean_topography_nla
      call MPAS_io_inq_dim(inputFile, config_global_ocean_topography_nlo

      call MPAS_io_close(inputFile, iErr)

      inputFile = MPAS_io_open(config_global_ocean_windstress_file, MPAS
      if (iErr .ne. 0) then
         call mpas_log_write( 'could not open file '// trim(config_globa
         return
      end if

      call MPAS_io_inq_dim(inputFile, config_global_ocean_windstress_nla
      call MPAS_io_inq_dim(inputFile, config_global_ocean_windstress_nlo

      call MPAS_io_close(inputFile, iErr)

      if (config_vert_levels <= 0 .and. nDepthOutput > 0) then
         config_vert_levels = nDepthOutput
      else if(config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for global ocean. Not g
         iErr = 1
      end if

      if ( config_use_ecosysTracers ) then
         if (trim(config_global_ocean_ecosys_file) == 'none') then
            call mpas_log_write( &
              'Validation failed for global ocean. Invalid filename for 
            iErr = 1
            return
         end if

         inputFile = MPAS_io_open(config_global_ocean_ecosys_file, MPAS_

         call MPAS_io_inq_dim(inputFile, config_global_ocean_ecosys_nlat
         call MPAS_io_inq_dim(inputFile, config_global_ocean_ecosys_nlon
         call MPAS_io_inq_dim(inputFile, config_global_ocean_ecosys_ndep

         call MPAS_io_close(inputFile, iErr)

         if (config_global_ocean_ecosys_vert_levels <= 0 .and. nDepthEco
            config_global_ocean_ecosys_vert_levels = nDepthEcosys
         else if(config_global_ocean_ecosys_vert_levels <= 0) then
            call mpas_log_write( 'Validation failed for global ocean. ' 
                 // 'Value of config_global_ocean_ecosys_vert_levels=-1,
                 // 'but nDepthEcosys was not correctly read from input 
            iErr = 1
         end if

      end if

      if ( config_global_ocean_depress_by_land_ice) then
         if (trim(config_global_ocean_land_ice_topo_file) == 'none') the
            call mpas_log_write( 'Validation failed for global ocean. '/
               'Invalid filename for config_global_ocean_land_ice_topo_f
            iErr = 1
            return
         end if

         inputFile = MPAS_io_open(config_global_ocean_land_ice_topo_file
         if (iErr .ne. 0) then
            call mpas_log_write( 'could not open file '// trim(config_gl
            return
         end if

         call MPAS_io_inq_dim(inputFile, config_global_ocean_land_ice_to
         call MPAS_io_inq_dim(inputFile, config_global_ocean_land_ice_to

         call MPAS_io_close(inputFile, iErr)
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_global_ocean!}}}

!***********************************************************************

end module ocn_init_global_ocean

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
