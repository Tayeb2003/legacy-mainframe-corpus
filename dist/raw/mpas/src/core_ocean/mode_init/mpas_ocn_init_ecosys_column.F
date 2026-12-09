! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_ecosys_column
!
!> \brief MPAS ocean initialize case -- BGC (ecosys + DMS + MacroMolecul
!> \author Mathew Maltrud
!> \date   11/01/2015
!> \details
!>  This module contains the routines for initializing the
!>  the ecosys column test configuration. This in a
!>  single column configuration.
!
!-----------------------------------------------------------------------

module ocn_init_ecosys_column

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_io_streams

   use ocn_init_cell_markers
   use ocn_init_vertical_grids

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

   public :: ocn_init_setup_ecosys_column, &
             ocn_init_setup_ecosys_read_column, &
             ocn_init_validate_ecosys_column

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   type (field2DReal) :: columnIC

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_ecosys_column
!
!> \brief   Setup for ecosys column test configuration
!> \author  Mathew Maltrud
!> \date    11/01/2015
!> \details
!>  This routine sets up the initial conditions for the ecosys column te
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_ecosys_column(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool, stat
      type (mpas_pool_type), pointer :: diagnosticsPool, forcingPool
      type (mpas_pool_type), pointer :: ecosysAuxiliary  ! additional fo

      type (mpas_pool_type), pointer :: tracersPool

      integer, pointer :: nVertLevels, nVertLevelsP1, nCellsSolve, index

      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:), pointer :: refBottomDepth, refZMi
      real (kind=RKIND), dimension(:), pointer :: bottomDepth
      real (kind=RKIND), dimension(:, :), pointer :: layerThickness, res
      real (kind=RKIND), dimension(:), pointer :: PH_PREV, PH_PREV_ALT_C
      real (kind=RKIND), dimension(:, :), pointer :: PH_PREV_3D, PH_PREV
      real (kind=RKIND), dimension(:, :, :), pointer :: activeTracers, e
         MacroMoleculesTracers

      real (kind=RKIND), dimension(:), pointer :: interfaceLocations

      real (kind=RKIND), allocatable, dimension(:,:) :: ecoFieldColumn

      integer :: iCell, iEdge, iVertex, iField, k, numTracersTotal, nVer

      integer, allocatable, dimension(:) :: indexField

      character (len=StrKIND) :: fieldName

      character (len=StrKIND), pointer :: config_init_configuration, &
                                          config_ecosys_column_TS_filena
                                          config_ecosys_column_ecosys_fi
                                          config_ecosys_column_vertical_

      integer, pointer ::                 config_ecosys_column_vert_leve

      real (kind=RKIND), pointer ::       config_ecosys_column_bottom_de

      ! assume no error
      iErr = 0

      ! get and test if this is the configuration specified
      call mpas_pool_get_config(domain % configs, 'config_init_configura
      if(config_init_configuration .ne. trim('ecosys_column')) return

      ! build the vertical grid
      ! intent(out) is interfaceLocations. An array ranging from 0 to 1
      call mpas_pool_get_config(domain % configs, 'config_ecosys_column_
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe
      allocate(interfaceLocations(nVertLevelsP1))
      call ocn_generate_vertical_grid(config_ecosys_column_vertical_grid

      ! load the remaining configuration parameters
      call mpas_pool_get_config(domain % configs, 'config_ecosys_column_
      call mpas_pool_get_config(domain % configs, 'config_ecosys_column_
      call mpas_pool_get_config(domain % configs, 'config_ecosys_column_
      call mpas_pool_get_config(domain % configs, 'config_ecosys_column_

      nVertLevelsInputColumn = config_ecosys_column_vert_levels

      ! load data that required to initialize the ocean simulation
      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci

        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv

        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', v
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)

        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
        call mpas_pool_get_array(verticalMeshPool, 'restingThickness', r

        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTra
        call mpas_pool_get_array(tracersPool, 'DMSTracers', DMSTracers, 
        call mpas_pool_get_array(tracersPool, 'MacroMoleculesTracers', M
        call mpas_pool_get_array(statePool, 'layerThickness', layerThick

        call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosy

        call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV', PH_PREV)
        call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2', PH_
        call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_3D', PH_PREV_
        call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2_3D', 

        ! Set refBottomDepth and refBottomDepthTopOfCell
        do k = 1, nVertLevels
           refBottomDepth(k) = config_ecosys_column_bottom_depth * inter
           refZMid(k) = - 0.5_RKIND * config_ecosys_column_bottom_depth 
        end do

        ! Set vertCoordMovementWeights
        vertCoordMovementWeights(:) = 1.0_RKIND

        if (nVertLevelsInputColumn /= nVertLevels) return

        numTracersTotal = 32  ! T,S + 30 eco
        allocate(ecoFieldColumn(nVertLevelsInputColumn, numTracersTotal)
        allocate(indexField(numTracersTotal))

        if ( associated(activeTracers) ) then
           fieldName = 'temperature'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 1, ecoFieldColumn, iErr)

           fieldName = 'salinity'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 2, ecoFieldColumn, iErr)

           call mpas_pool_get_dimension(tracersPool, 'index_temperature'
           indexField(1) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_salinity', i
           indexField(2) = index_dummy
           do iCell = 1, nCellsSolve
              do k = 1, nVertLevels
                 activeTracers(indexField(1), k, iCell) = ecoFieldColumn
                 activeTracers(indexField(2), k, iCell) = ecoFieldColumn
              end do
           end do
        end if

        if ( associated(ecosysTracers) ) then

           fieldName = 'PO4'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 3, ecoFieldColumn, iErr)
           fieldName = 'NO3'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 4, ecoFieldColumn, iErr)
           fieldName = 'SiO3'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 5, ecoFieldColumn, iErr)
           fieldName = 'NH4'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 6, ecoFieldColumn, iErr)
           fieldName = 'Fe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 7, ecoFieldColumn, iErr)
           fieldName = 'O2'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 8, ecoFieldColumn, iErr)
           fieldName = 'DIC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 9, ecoFieldColumn, iErr)
           fieldName = 'DIC_ALT_CO2'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 10, ecoFieldColumn, iErr)
           fieldName = 'ALK'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 11, ecoFieldColumn, iErr)
           fieldName = 'DOC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 12, ecoFieldColumn, iErr)
           fieldName = 'DON'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 13, ecoFieldColumn, iErr)
           fieldName = 'DOFe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 14, ecoFieldColumn, iErr)
           fieldName = 'DOP'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 15, ecoFieldColumn, iErr)
           fieldName = 'DOPr'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 16, ecoFieldColumn, iErr)
           fieldName = 'DONr'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 17, ecoFieldColumn, iErr)
           fieldName = 'zooC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 18, ecoFieldColumn, iErr)
           fieldName = 'spChl'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 19, ecoFieldColumn, iErr)
           fieldName = 'spC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 20, ecoFieldColumn, iErr)
           fieldName = 'spFe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 21, ecoFieldColumn, iErr)
           fieldName = 'spCaCO3'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 22, ecoFieldColumn, iErr)
           fieldName = 'diatChl'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 23, ecoFieldColumn, iErr)
           fieldName = 'diatC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 24, ecoFieldColumn, iErr)
           fieldName = 'diatFe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 25, ecoFieldColumn, iErr)
           fieldName = 'diatSi'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 26, ecoFieldColumn, iErr)
           fieldName = 'diazChl'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 27, ecoFieldColumn, iErr)
           fieldName = 'diazC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 28, ecoFieldColumn, iErr)
           fieldName = 'diazFe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 29, ecoFieldColumn, iErr)
           fieldName = 'phaeoChl'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 30, ecoFieldColumn, iErr)
           fieldName = 'phaeoC'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 31, ecoFieldColumn, iErr)
           fieldName = 'phaeoFe'
           call ocn_init_setup_ecosys_read_column(domain, fieldName, con
                nVertLevelsInputColumn, 32, ecoFieldColumn, iErr)

           call mpas_pool_get_dimension(tracersPool, 'index_PO4',      i
           indexField(3) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_NO3',      i
           indexField(4) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_SiO3',     i
           indexField(5) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_NH4',      i
           indexField(6) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_Fe',       i
           indexField(7) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_O2',       i
           indexField(8) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DIC',      i
           indexField(9) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DIC_ALT_CO2'
           indexField(10) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_ALK',      i
           indexField(11) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DOC',      i
           indexField(12) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DON',      i
           indexField(13) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DOFe',     i
           indexField(14) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DOP',      i
           indexField(15) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DOPr',     i
           indexField(16) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DONr',     i
           indexField(17) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_zooC',     i
           indexField(18) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_spChl',    i
           indexField(19) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_spC',      i
           indexField(20) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_spFe',     i
           indexField(21) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_spCaCO3',  i
           indexField(22) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diatChl',  i
           indexField(23) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diatC',    i
           indexField(24) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diatFe',   i
           indexField(25) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diatSi',   i
           indexField(26) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diazChl',  i
           indexField(27) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diazC',    i
           indexField(28) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_diazFe',   i
           indexField(29) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_phaeoChl', i
           indexField(30) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_phaeoC',   i
           indexField(31) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_phaeoFe',  i
           indexField(32) = index_dummy

           do iField = 3, numTracersTotal
              do iCell = 1, nCellsSolve
                 do k = 1, nVertLevels
                    ecosysTracers(indexField(iField), k, iCell) = ecoFie
                 end do
              end do
           end do

           do iCell = 1, nCellsSolve
              PH_PREV(iCell) = 8.0_RKIND
              PH_PREV_ALT_CO2(iCell) = 8.0_RKIND
              do k = 1, nVertLevels
                 PH_PREV_3D(k, iCell) = 8.0_RKIND
                 PH_PREV_ALT_CO2_3D(k, iCell) = 8.0_RKIND
              end do
           end do

        end if  !  associated(ecosysTracers)

        if ( associated(DMSTracers) ) then
           call mpas_pool_get_dimension(tracersPool, 'index_DMS', index_
           indexField(1) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_DMSP', index
           indexField(2) = index_dummy
           do iCell = 1, nCellsSolve
              do k = 1, nVertLevels
                 DMSTracers(indexField(1), k, iCell) = 0.0_RKIND
                 DMSTracers(indexField(2), k, iCell) = 0.0_RKIND
              end do
           end do
        end if  !  associated(DMSTracers)

        if ( associated(MacroMoleculesTracers) ) then
           call mpas_pool_get_dimension(tracersPool, 'index_PROT', index
           indexField(1) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_POLY', index
           indexField(2) = index_dummy
           call mpas_pool_get_dimension(tracersPool, 'index_LIP', index_
           indexField(3) = index_dummy
           do iCell = 1, nCellsSolve
              do k = 1, nVertLevels
                 MacroMoleculesTracers(indexField(1), k, iCell) = 0.0_RK
                 MacroMoleculesTracers(indexField(2), k, iCell) = 0.0_RK
                 MacroMoleculesTracers(indexField(3), k, iCell) = 0.0_RK
              end do
           end do
        end if  !  associated(MacroMoleculesTracers)

        do iCell = 1, nCellsSolve
           ! Set layerThickness
           do k = 1, nVertLevels
              layerThickness(k, iCell) = config_ecosys_column_bottom_dep
              restingThickness(k, iCell) = layerThickness(k, iCell)
           end do

           ! Set bottomDepth
           bottomDepth(iCell) = config_ecosys_column_bottom_depth

           ! Set maxLevelCell
           maxLevelCell(iCell) = nVertLevels
        end do

        block_ptr => block_ptr % next
      end do

      deallocate(interfaceLocations)
      deallocate(ecoFieldColumn, indexField)

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_ecosys_column!}}}

!***********************************************************************
!
!  routine ocn_init_validate_ecosys_column
!
!> \brief   Validation for ecosys column test case
!> \author  Mathew Maltrud
!> \date    11/01/2015
!> \details
!>  This routine validates the configuration options for the ecosys colu
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_ecosys_column(configPool, packagePool, i

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration
      integer, pointer :: config_vert_levels, config_ecosys_column_vert_

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('ecosys_column')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_ecosys_column_vert_l

      if(config_vert_levels <= 0 .and. config_ecosys_column_vert_levels 
         config_vert_levels = config_ecosys_column_vert_levels
      else if(config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for ecosys column test 
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_ecosys_column!}}}

!***********************************************************************

!
!  routine ocn_init_setup_ecosys_read_column
!
!> \brief   Read a column of a specified field from a given file
!> \author  Mathew Maltrud
!> \date    11/01/2014
!> \details
!>  This routine reads a column of a specified field from a given file
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_ecosys_read_column(domain, fieldName, fileN
              nVertLevelsInputColumn, iField, ecoFieldColumn, iErr)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr
      integer, intent(in) :: nVertLevelsInputColumn, iField
      character (len=StrKIND), intent(in) :: fieldName, fileName
      real (kind=RKIND), dimension(:,:), intent(inout) :: ecoFieldColumn

       type (block_type), pointer :: block_ptr

       type (MPAS_Stream_type) :: columnStream

       character (len=StrKIND), pointer :: config_global_ocean_temperatu
                                           config_global_ocean_tracer_nl
                                           config_global_ocean_depth_dim

       integer :: k

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_global_ocean_
                                 config_global_ocean_tracer_nlon_dimname
       call mpas_pool_get_config(domain % configs, 'config_global_ocean_

       ! Define stream for reading a column
!      call MPAS_createStream(columnStream, domain % iocontext, fileName
       call MPAS_createStream(columnStream, domain % iocontext, fileName

       ! Setup field for stream to be read in
       columnIC % fieldName = trim(fieldName)
       columnIC % dimSizes(1) = nVertLevelsInputColumn
       columnIC % dimSizes(2) = 1
       columnIC % dimNames(1) = 'nVertLevels'
       columnIC % dimNames(2) = 'nCells'
       columnIC % isVarArray = .false.
       columnIC % isPersistent = .true.
       columnIC % isActive = .true.
       columnIC % hasTimeDimension = .false.
       columnIC % block => domain % blocklist
       allocate(columnIC % array(nVertLevelsInputColumn, 1))

       ! Add column field to stream
       call MPAS_streamAddField(columnStream, columnIC, iErr)

       ! Read stream
       call MPAS_readStream(columnStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(columnStream)

       do k = 1, nVertLevelsInputColumn
          ecoFieldColumn(k,iField) = columnIC % array(k,1)
       end do

    end subroutine ocn_init_setup_ecosys_read_column

!***********************************************************************

end module ocn_init_ecosys_column

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
