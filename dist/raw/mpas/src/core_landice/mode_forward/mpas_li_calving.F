! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_calving
!
!> \brief MPAS land ice calving scheme
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  This module contains several options for calving ice.
!
!-----------------------------------------------------------------------

module li_calving

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_log

   use li_setup
   use li_mask
   use li_constants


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

   public :: li_calve_ice, li_restore_calving_front

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************
   contains
!***********************************************************************


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine li_calve_ice
!
!> \brief MPAS land ice calving scheme
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  This routine contains several options for calving ice:
!> (0) Do nothing
!> (1) Calve all floating ice
!> (2) Calve ice based on a topographic threshold
!> (3) Calve ice based on an ice thickness threshold
!-----------------------------------------------------------------------

   subroutine li_calve_ice(domain, err)

      use li_advection

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: scratchPool

      ! calving-relevant config options
      character (len=StrKIND), pointer :: config_calving
      logical, pointer :: config_print_calving_info, config_data_calving
      real(kind=RKIND), pointer :: config_calving_timescale

      integer, pointer :: nCells

      real (kind=RKIND), pointer :: deltat  !< time step (s)

      integer, dimension(:), pointer :: &
           indexToCellID       ! list of global cell IDs

      real (kind=RKIND) ::  &
           calvingFraction ! fraction of ice that calves in each column;

      real (kind=RKIND), dimension(:), pointer :: &
           thickness,        & ! ice thickness
           bedTopography       ! bed topography (negative below sea leve

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThickness    ! thickness of ice that calves (computed 
                               ! typically the entire ice thickness, but
                               ! if calving_timescale > dt

      type (field1dReal), pointer :: originalThicknessField

      real (kind=RKIND), dimension(:), pointer :: originalThickness

      integer :: iCell

      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_calving', config_calv
      call mpas_pool_get_config(liConfigs, 'config_calving_timescale', c
      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_data_calving', config

      if (trim(config_calving) == 'none') then
         return ! do nothing
      endif

      ! Get deltat from first block (same on all blocks)
      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)

      ! based on the calving timescale, set the fraction of ice that cal
      if (config_calving_timescale > 0.0_RKIND) then
         calvingFraction = min(deltat/config_calving_timescale, 1.0_RKIN
         !WHL - debug
         if (config_print_calving_info) then
            call mpas_log_write('Calving a fraction of the ice thickness
            call mpas_log_write('deltat (yr) = $r, calvingFraction = $r'
         endif
      else
         calvingFraction = 1.0_RKIND   ! calve the entire thickness in e
      endif

      if (config_print_calving_info) then
         call mpas_log_write('Do ice calving, option = ' // trim(config_
         call mpas_log_write('Calving timscale (yr) = $r', realArgs=(/co
      endif

      ! In data calving mode we need to calculate calving flux but not h
      ! However, the eigencalving method requires multiple applications 
      ! to the thickness.  So the simplest method to apply data calving 
      ! thickness and then set it back when we are done.
      if (config_data_calving) then
         call mpas_pool_get_subpool(domain % blocklist % structs, 'scrat
         call mpas_pool_get_field(scratchPool, 'workCell2',  originalThi
         call mpas_allocate_scratch_field(originalThicknessField, single
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            call mpas_pool_get_array(scratchPool, 'workCell2', originalT

            ! Store old thickness here
            originalThickness(:) = thickness(:)

            block => block % next
         end do
      endif

      ! compute calvingThickness based on the calving_config option
      ! the calvingThickness field gets applied to the thickness state f
      ! after this if-construct
      if (trim(config_calving) == 'thickness_threshold') then

         call thickness_calving(domain, calvingFraction, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'floating') then

         call floating_calving(domain, calvingFraction, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'topographic_threshold') then

         call topographic_calving(domain, calvingFraction, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'eigencalving') then

         call eigencalving(domain, err_tmp)
         err = ior(err, err_tmp)

      else

         call mpas_log_write("Invalid option for config_calving specifie
         err = 1

      endif


      ! Final operations after calving has been applied.
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         ! In data calving mode we just calculate what should be calved 
         ! So set thickness back to original value.
         if (config_data_calving) then
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat
            call mpas_pool_get_array(scratchPool, 'workCell2', originalT
            thickness(:) = originalThickness(:)
         endif

         ! Optionally, print a list of cells with calving
         if (config_print_calving_info) then
            call mpas_pool_get_array(meshPool, 'indexToCellID', indexToC
            call mpas_pool_get_array(geometryPool, 'bedTopography', bedT

            call mpas_log_write(' ')
            call mpas_log_write('Global cell ID, bedTopography, calvingT
            do iCell = 1, nCells
               if (calvingThickness(iCell) > 0.0_RKIND) then
                  call mpas_log_write("$i $r $r", intArgs=(/indexToCellI
               endif
            enddo
         endif   ! config_print_calving_info

         ! Update mask and geometry
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      if (config_data_calving) then
         call mpas_deallocate_scratch_field(originalThicknessField, sing
      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_calve_ice.", 
      endif

   !--------------------------------------------------------------------
    end subroutine li_calve_ice


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine li_restore_calving_front
!
!> \brief MPAS land ice restore the calving front
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  This routine restores the calving front to its initial position:
!> (1) It removes any floating ice that has advanced beyond the initial 
!> (2) It adds back a thin layer of ice wherever the ice has retreated f
!>     the initial front.
!-----------------------------------------------------------------------

   subroutine li_restore_calving_front(domain, err)

      use li_thermal, only: li_init_linear_temperature_in_column
      use li_advection

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: velocityPool

      integer, pointer :: nCellsSolve, nVertLevels

      logical, pointer :: &
           config_print_calving_info

      real (kind=RKIND), pointer ::   &
           config_sea_level,          &
           config_dynamic_thickness

      integer, dimension(:), pointer :: &
           cellMask            ! bit mask describing whether ice is floa

      real(kind=RKIND), dimension(:), pointer :: &
           layerCenterSigma    ! vertical sigma coordinate at layer midp

      ! geometry and calving fields
      real (kind=RKIND), dimension(:), pointer :: &
           thickness,        & ! ice thickness
           bedTopography,    & ! elevation of the bed
           calvingThickness, & ! thickness of ice that calves
                               ! > 0 for cells below sea level that were
           restoreThickness    ! thickness of ice that is added to resto
                               ! > 0 for cells below sea level that were

      real (kind=RKIND) ::  &
           restoreThicknessMin  ! small thickness to which ice is restor

      ! thermal fields
      ! These are needed to initialize the temperature profile in restor
      real (kind=RKIND), dimension(:,:), pointer :: &
           temperature,           &   ! interior ice temperature
           waterfrac                  ! interior water fraction

      real (kind=RKIND), dimension(:), pointer :: &
           surfaceAirTemperature, &   ! surface air temperature
           surfaceTemperature,    &   ! surface ice temperature
           basalTemperature           ! basal ice temperature

      integer :: iCell, err_tmp

      !WHL - debug
      logical, parameter :: circular_shelf = .false.
      integer, parameter :: ncellsPerRow = 40
      integer, parameter :: nRows = 46
      integer :: i, iRow
      integer :: k

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! get dimensions
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLeve

         ! get required fields from the mesh pool
         call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCen

         ! get required fields from the geometry pool
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'restoreThickness', rest
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         ! get required fields from the thermal pool
         call mpas_pool_get_array(thermalPool, 'temperature', temperatur
         call mpas_pool_get_array(thermalPool, 'waterfrac', waterfrac)
         call mpas_pool_get_array(thermalPool, 'surfaceAirTemperature', 
         call mpas_pool_get_array(thermalPool, 'surfaceTemperature', sur
         call mpas_pool_get_array(thermalPool, 'basalTemperature', basal

         ! get config variables
         call mpas_pool_get_config(liConfigs, 'config_print_calving_info
         call mpas_pool_get_config(liConfigs, 'config_sea_level', config
         call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness'

         if (config_print_calving_info) then
            call mpas_log_write('Restore calving front')
            call mpas_log_write('max thickness (m) = $r', realArgs=(/max

            !WHL - debug - for circular shelf test case
!            if (circular_shelf) then
!               call mpas_log_write('Initial ice thickness'
!               do iRow = nRows, 1, -1
!                  if (mod(iRow,2) == 0) then  ! indent for even-numbere
!                     write(stdoutUnit,'(a3)',advance='no') '    '
!                  endif
!!!                 do i = 1, nCellsPerRow
!                  do i = nCellsPerRow/2 - 2, nCellsPerRow
!                     iCell = (iRow-1)*nCellsPerRow + i
!!!                    write(stdoutUnit,'(i5)',advance='no') iCell
!                     write(stdoutUnit,'(f8.2)',advance='no') thickness(
!                  enddo
!                  write(stdoutUnit,*) ' '
!               enddo
!            endif   ! circular_shelf

         endif

         ! set restoreThicknessMin
         ! It should be less than config_dynamic_thickness so that the r
         !  even with a certain amount of natural variability.
         ! It should also be large enough to permit stable thermal calcu
         ! For now, setting it to 1/10 of config_dynamic_thickness

         restoreThicknessMin = 0.1_RKIND * config_dynamic_thickness

         ! calculate masks - so we know where the calving front was loca
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! initialize
         calvingThickness = 0.0_RKIND
         restoreThickness = 0.0_RKIND

         ! loop over locally owned cells
         do iCell = 1, nCellsSolve

            if (bedTopography(iCell) < config_sea_level) then

               ! The bed is below sea level; test for calving-front adva

               if (li_mask_is_initial_ice(cellMask(iCell)) .and. thickne

                  ! Ice was present in this cell initially, but now is e
                  !  reset the thickness to restoreThicknessMin.
                  ! Note: Mass is not conserved.
                  !       Save the difference (restoreThicknessMin - thi

                  if (config_print_calving_info) then
                     call mpas_log_write('Restore ice: iCell=$i, thickne
                  endif

                  restoreThickness(iCell) = restoreThicknessMin - thickn
                  thickness(iCell) = restoreThicknessMin

                  ! Initial a linear temperature profile in the column
                  ! Note: Energy is not conserved.

                  call li_init_linear_temperature_in_column(&
                       nVertLevels,                   &
                       layerCenterSigma,              &
                       thickness(iCell),              &
                       surfaceAirTemperature(iCell),  &
                       temperature(:,iCell),          &
                       waterfrac(:,iCell),            &
                       surfaceTemperature(iCell),     &
                       basalTemperature(iCell))

               elseif (.not.li_mask_is_initial_ice(cellMask(iCell)) .and

                  ! This cell was initially ice-free but now has ice.
                  ! Remove the ice and add it to calvingThickness.

                  if (config_print_calving_info) then
                     call mpas_log_write('Remove ice:  iCell=$i, thickne
                  endif

                  calvingThickness(iCell) = thickness(iCell)
                  thickness(iCell) = 0.0_RKIND

               endif   ! li_mask_is_initial_ice

            endif    ! bedTopography < config_sea_level

         enddo   ! iCell

         block => block % next
      enddo

      ! Update mask and geometry
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr

         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      if (config_print_calving_info) then
         call mpas_log_write('Restored the initial calving front')

         !WHL - debug - for circular shelf test case
!         if (circular_shelf) then
!            write(stdoutUnit,*) 'Final ice thickness'
!            do iRow = nRows, 1, -1
!               if (mod(iRow,2) == 0) then  ! indent for even-numbered r
!                  write(stdoutUnit,'(a3)',advance='no') '    '
!               endif
!!!               do i = 1, nCellsPerRow
!               do i = nCellsPerRow/2 - 2, nCellsPerRow
!                  iCell = (iRow-1)*nCellsPerRow + i
!!!                  write(stdoutUnit,'(i5)',advance='no') iCell
!                  write(stdoutUnit,'(f8.2)',advance='no') thickness(iCe
!               enddo
!               write(stdoutUnit,*) ' '
!            enddo
!         endif  ! circular shelf

      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_restore_calvi
      endif


    end subroutine li_restore_calving_front

!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine thickness_calving
!
!> \brief Calve ice based on thickness threshold
!> \author William Lipscomb, moved to separate subroutine by Matt Hoffma
!> \date   September 2015
!> \details  calve ice thinner than a thickness threshold
!> Note: The thickness-threshold option is different from the others.
!>       For the other options, we look at each cell and determine wheth
!>        (e.g., ice is floating, or the topography lies below a given l
!>        If a cell meets the criteria and lies in the calving domain (e
!>       For the thickness-threshold option, ice thinner than config_cal
!>        but only if it lies beyond a protected ring of thin ice at the
!>       The reason for this more complicated approach is that we do not
!>         thinner than the calving thickness, because then we would rem
!>         been advected from active cells at the margin, and the calvin
!>       By protecting a ring of inactive ice (thickness < config_calvin
!>        we allow ice in these cells to thicken and become active, thus
!>       The calving front retreats when active floating ice thins to be
!>        from previously protected cells.
!>
!>      Specifically, the rules are as follows:
!>      - Mark cells as active-for-calving if either (1) grounded, with 
!>        or (2) floating, with thickness > config_calving_thickness.
!>      - Mark cells as ocean if not land and not active.
!>      - Mark cells as lying on the inactive margin if not active, but 
!>      - Calve ice in ocean cells that are not on the inactive margin.

!-----------------------------------------------------------------------
   subroutine thickness_calving(domain, calvingFraction, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(in) :: calvingFraction !< fraction of po

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block

      real(kind=RKIND), pointer ::  &
                                   config_calving_thickness, &
                                   config_sea_level, &
                                   config_dynamic_thickness,  &
                                   config_ice_density,  &
                                   config_ocean_density

      logical, pointer :: config_print_calving_info

      type (field1dInteger), pointer :: activeForCalvingMaskField
      integer, dimension(:), pointer :: activeForCalvingMask   ! = 1 for
                                                               ! = 1 for
                                                               ! = 0 els

      type (field1dInteger), pointer :: inactiveMarginMaskField
      integer, dimension(:), pointer :: inactiveMarginMask
      ! = 1 for inactive cells (thin or no ice) that have 1 or more acti

      type (field1dInteger), pointer :: oceanMaskField
      integer, dimension(:), pointer :: oceanMask   ! = 1 for cells that
                                                    ! includes floating 

      type (mpas_pool_type), pointer :: meshPool, geometryPool, velocity

      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t

      integer, dimension(:,:), pointer :: &
           cellsOnCell         ! list of cells that neighbor each cell

      real (kind=RKIND), dimension(:), pointer :: &
           thickness,        & ! ice thickness
           bedTopography       ! bed topography (negative below sea leve

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThickness    ! thickness of ice that calves (computed 

      integer, pointer :: nCells
      integer :: iCell, iCellOnCell, iCellNeighbor
      real (kind=RKIND) :: flotationThickness  ! thickness at which mari


      err = 0

      call mpas_pool_get_config(liConfigs, 'config_calving_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi
      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 


      if (config_print_calving_info) then
         call mpas_log_write('Calving thickness (m) = $r', realArgs=(/co
         call mpas_log_write('Dynamic thickness (m) = $r', realArgs=(/co
      endif

      ! Make sure config_calving_thickness > config_dynamic_thickness.
      ! Otherwise the algorithm will not work.
      if (config_calving_thickness < config_dynamic_thickness) then
         call mpas_log_write('config_calving_thickness (m) = $r', realAr
         call mpas_log_write('config_dynamic_thickness (m) = $r', realAr
         call mpas_log_write('Must have config_calving_thickness > confi
         err = 1
      endif

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         ! get required fields from the mesh pool
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)

         ! get required fields from the geometry pool
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv

         ! get scratch fields for calving
         ! 'true' flag means to allocate the field for a single block
         call mpas_pool_get_field(scratchPool, 'iceCellMask', activeForC
         call mpas_allocate_scratch_field(activeForCalvingMaskField, .tr
         activeForCalvingMask => activeForCalvingMaskField % array

         call mpas_pool_get_field(scratchPool, 'iceCellMask2',  inactive
         call mpas_allocate_scratch_field(inactiveMarginMaskField, .true
         inactiveMarginMask => inactiveMarginMaskField % array

         call mpas_pool_get_field(scratchPool, 'iceCellMask3', oceanMask
         call mpas_allocate_scratch_field(oceanMaskField, .true.)
         oceanMask => oceanMaskField % array

         ! Initialize
         calvingThickness = 0.0_RKIND

         ! Identify cells that are active-for-calving:
         ! (1) Grounded ice with thickness > config_dynamic_thickness
         ! (2) Floating ice with thickness > config_calving_thickness

         activeForCalvingMask(:) = 0

         do iCell = 1, nCells

            if (bedTopography(iCell) >= config_sea_level) then   ! land 
               if (thickness(iCell) > config_dynamic_thickness) then    
                  activeForCalvingMask(iCell) = 1
               endif
            else    ! marine cell, topography below sea level
               flotationThickness = (config_ocean_density/config_ice_den
               if (thickness(iCell) < flotationThickness) then   ! float
                  if (thickness(iCell) > config_calving_thickness) then
                     activeForCalvingMask(iCell) = 1
                  endif
               else   ! grounded marine ice
                  if (thickness(iCell) > config_dynamic_thickness) then 
                     activeForCalvingMask(iCell) = 1
                  endif
               endif   ! floating or grounded
            endif   ! land or marine

         enddo   ! iCell

         ! Identify cells that are inactive but border active-for-calvin

         inactiveMarginMask(:) = 0

         do iCell = 1, nCells
            if (activeForCalvingMask(iCell) == 0) then   ! inactive

               ! check whether any neighbor cells are active
               do iCellOnCell = 1, nEdgesOnCell(iCell)
                  iCellNeighbor = cellsOnCell(iCellOnCell,iCell)
                  if (activeForCalvingMask(iCellNeighbor) == 1) then  ! 
                     inactiveMarginMask(iCell) = 1
                     exit
                  endif
               enddo   ! iCellOnCell

            endif   ! inactive
         enddo    ! iCell

         ! Identify ocean cells (not land and not active ice, but includ

         where (bedTopography < config_sea_level .and. activeForCalvingM
            oceanMask = 1
         elsewhere
            oceanMask = 0
         endwhere

!         if (config_print_calving_info) then
!
!            write(stdoutUnit,*) 'Active-for-calving mask'
!            do iRow = nRows, 1, -1
!               if (mod(iRow,2) == 0) then  ! indent for even-numbered r
!                  write(stdoutUnit,'(a3)',advance='no') '    '
!               endif
!!            do i = 1, nCellsPerRow
!               do i = nCellsPerRow/2 - 2, nCellsPerRow
!                  iCell = (iRow-1)*nCellsPerRow + i
!!               write(stdoutUnit,'(i5)',advance='no') iCell
!                  write(stdoutUnit,'(i8)',advance='no') activeForCalvin
!               enddo
!               write(stdoutUnit,*) ' '
!            enddo
!
!            write(stdoutUnit,*) 'Inactive margin mask'
!            do iRow = nRows, 1, -1
!               if (mod(iRow,2) == 0) then  ! indent for even-numbered r
!                  write(stdoutUnit,'(a3)',advance='no') '    '
!               endif
!!            do i = 1, nCellsPerRow
!               do i = nCellsPerRow/2 - 2, nCellsPerRow
!                  iCell = (iRow-1)*nCellsPerRow + i
!!               write(stdoutUnit,'(i5)',advance='no') iCell
!                  write(stdoutUnit,'(i8)',advance='no') inactiveMarginM
!               enddo
!               write(stdoutUnit,*) ' '
!            enddo
!
!         endif  ! config_print_calving_info

         ! Calve ice in ocean cells that are not on the protected inacti

         where (oceanMask == 1 .and. inactiveMarginMask == 0 .and. thick
            calvingThickness = thickness * calvingFraction
         endwhere

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         block => block % next
      enddo

      ! clean up
      call mpas_deallocate_scratch_field(activeForCalvingMaskField, .tru
      call mpas_deallocate_scratch_field(inactiveMarginMaskField, .true.
      call mpas_deallocate_scratch_field(oceanMaskField, .true.)

   end subroutine thickness_calving


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine floating_calving
!
!> \brief Calve any ice that is floating
!> \author William Lipscomb, moved to separate subroutine by Matt Hoffma
!> \date   September 2015
!> \details 
!-----------------------------------------------------------------------
   subroutine floating_calving(domain, calvingFraction, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(in) :: calvingFraction !< fraction of po

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool
      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real (kind=RKIND), dimension(:), pointer :: thickness
      integer, dimension(:), pointer :: cellMask

      err = 0

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         calvingThickness = 0.0_RKIND

         ! Note: The floating_ice mask includes all floating ice, both i
         where (li_mask_is_floating_ice(cellMask))
            calvingThickness = thickness * calvingFraction
         endwhere

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         block => block % next
      enddo

   end subroutine floating_calving


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine topographic_calving
!
!> \brief Calve any floating ice existing where ocean bathymetry is deep
!> \author William Lipscomb, moved to separate subroutine by Matt Hoffma
!> \date   September 2015
!> \details calve ice where the bed topography lies below a threshold de
!-----------------------------------------------------------------------
   subroutine topographic_calving(domain, calvingFraction, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(in) :: calvingFraction !< fraction of po

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool
      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real(kind=RKIND), pointer :: config_calving_topography
      real(kind=RKIND), pointer :: config_sea_level
      logical, pointer :: config_print_calving_info
      real (kind=RKIND), dimension(:), pointer :: bedTopography, thickne
      integer, dimension(:), pointer :: cellMask

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_calving_topography', 
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se

      if (config_print_calving_info) then
         call mpas_log_write('Calving topographic threshold (m) = $r', r
      endif

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)

         calvingThickness = 0.0_RKIND

         where ( (li_mask_is_floating_ice(cellMask)) .and. (bedTopograph
            calvingThickness = thickness * calvingFraction
         endwhere

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         block => block % next
      enddo

   end subroutine topographic_calving


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine eigencalving
!
!> \brief Calve ice from the calving front based on a strain rate thresh
!> \author Matthew Hoffman
!> \date   Feb. 2018
!> \details Calve using eigencalving scheme in which calving rate is tak
!>  proportional to the product of principle strain rates, if both exten
!>  and zero otherwise. Described in detail in:
!>  Levermann, A., T. Albrecht, R. Winkelmann, M. A. Martin, M. Haseloff
!>  I. Joughin (2012), Kinematic first-order calving law implies potenti
!>  abrupt ice-shelf retreat, Cryosph., 6(2), 273–286, doi:10.5194/tc-6-
!-----------------------------------------------------------------------
   subroutine eigencalving(domain, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: scratchPool
      real(kind=RKIND), pointer :: config_calving_eigencalving_parameter
      character (len=StrKIND), pointer :: config_calving_eigencalving_pa
      logical, pointer :: config_print_calving_info
      real (kind=RKIND), pointer :: config_sea_level
      real(kind=RKIND), pointer :: config_calving_thickness
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: eigencalvingParameter
      real (kind=RKIND), dimension(:), pointer :: calvingThickness
      real (kind=RKIND), dimension(:), pointer :: requiredCalvingVolumeR
      real (kind=RKIND), dimension(:), pointer :: calvingVelocity
      real (kind=RKIND), dimension(:), pointer :: eMax, eMin
      integer, dimension(:), pointer :: cellMask
      type (field1dInteger), pointer :: calvingFrontMaskField
      integer, dimension(:), pointer :: calvingFrontMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:,:), pointer :: edgesOnCell
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor
      real(kind=RKIND) :: cellCalvingFrontLength, cellCalvingFrontHeight
      logical :: dynamicNeighbor
      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_calving_eigencalving_
               config_calving_eigencalving_parameter_scalar_value)
      call mpas_pool_get_config(liConfigs, 'config_calving_eigencalving_
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_calving_thickness', c

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! get fields
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'eigencalvingParameter',
         call mpas_pool_get_array(geometryPool, 'requiredCalvingVolumeRa
         call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvi
         call mpas_pool_get_array(velocityPool, 'eMax', eMax)
         call mpas_pool_get_array(velocityPool, 'eMin', eMin)

         call mpas_pool_get_field(scratchPool, 'iceCellMask2',  calvingF
         call mpas_allocate_scratch_field(calvingFrontMaskField, .true.)
         calvingFrontMask => calvingFrontMaskField % array

         ! get parameter value
         if (trim(config_calving_eigencalving_parameter_source) == 'scal
            eigencalvingParameter = config_calving_eigencalving_paramete
         elseif (trim(config_calving_eigencalving_parameter_source) == '
            ! do nothing - use value from input file
         else
            err = 1
            call mpas_log_write("Invalid value specified for option conf
                  config_calving_eigencalving_parameter_source, MPAS_LOG
         endif

         if (config_print_calving_info) then
            call mpas_log_write("eigencalvingParameter (m s) value range
                    realArgs=(/minval(eigencalvingParameter), maxval(eig
         endif

         ! make mask for effective calving front.
         ! This is last dynamic cell, but also make sure it has a neighb
         call calculate_calving_front_mask(meshPool, geometryPool, calvi

         calvingVelocity(:) = 0.0_RKIND
         requiredCalvingVolumeRate(:) = 0.0_RKIND
         ! First calculate the front retreat rate (Levermann eq. 1)
         calvingVelocity(:) = eigencalvingParameter(:) * max(0.0_RKIND, 
               * real(li_mask_is_floating_ice_int(cellMask(:)), kind=RKI
         do iCell = 1, nCells
            if (calvingFrontMask(iCell) == 1) then

               ! convert to a volume flux per cell masking some assumpti
               ! get front length from edge lengths abutting ocean or th
               ! get front height from max thickness of neighbors (since
               cellCalvingFrontLength = 0.0_RKIND
               cellCalvingFrontHeight = 0.0_RKIND
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if ( (li_mask_is_floating_ice(cellMask(jCell)) .and. .
                       (.not. li_mask_is_ice(cellMask(jCell)) .and. bedT
                       cellCalvingFrontLength = cellCalvingFrontLength +
                  endif
                  cellCalvingFrontHeight = max(cellCalvingFrontHeight, t
               enddo

               requiredCalvingVolumeRate(iCell) = calvingVelocity(iCell)
            endif
         enddo

         call distribute_calving_flux(meshPool, geometryPool, scratchPoo
         err = ior(err, err_tmp)

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)
         call calculate_calving_front_mask(meshPool, geometryPool, calvi


         ! Now also remove thin floating, dynamic ice (based on chosen t

         !where ((li_mask_is_floating_ice(cellMask) .and. li_mask_is_dyn
         ! The above commented version removed thin ice anywhere on the 
         ! but in practice it has the tendency to create 'holes' in rela
         ! the grounding line.  Once these holes developed they would gr

         ! This criteria below only remove too-thin ice at the new calvi
         ! meaning just one 'row' of cells per timestep.  This could be 
         ! removing ice backward until all connected too-thin ice has be
         ! Tests of the current implementation show reasonable behavior.
         where (calvingFrontMask == 1 .and. thickness<config_calving_thi
             calvingThickness = calvingThickness + thickness
             thickness = 0.0_RKIND
         end where

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! remove abandoned floating ice (i.e. icebergs) and add it to t
         ! Defined as: floating ice (dynamic or non-dynamic) that is not
         ! This won't necessarily find all abandoned ice, but in practic
         do iCell = 1, nCells
            if (li_mask_is_floating_ice(cellMask(iCell))) then
               ! check neighbors for dynamic ice (floating or grounded)
               dynamicNeighbor = .false.
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if (li_mask_is_dynamic_ice(cellMask(jCell))) dynamicNe
               enddo
               if (.not. dynamicNeighbor) then  ! calve this ice
                  calvingThickness(iCell) = calvingThickness(iCell) + th
                  thickness(iCell) = 0.0_RKIND
               endif
            endif
         enddo

         call mpas_deallocate_scratch_field(calvingFrontMaskField, .true

         block => block % next
      enddo

   end subroutine eigencalving


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine distribute_calving_flux
!
!> \brief Apply a specified calving flux along the calving front
!> \author Matthew Hoffman
!> \date   Feb. 2018
!> \details Applies a specified calving flux along the calving front.
!> The calving volume needs to be distributed in three ways:
!> 1. We need to first remove any "thin" ice in front of this cell
!> 2. Then we remove ice from this cell
!> 3. If there is still additional ice to be removed, we have to recursi
!>    remove ice "inland" of this cell until the total required mass is 
!-----------------------------------------------------------------------
   subroutine distribute_calving_flux(meshPool, geometryPool, scratchPoo

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer, intent(in) :: meshPool !< Input: M
      type (mpas_pool_type), pointer, intent(in) :: scratchPool !< Input
      integer, dimension(:), intent(in) :: calvingFrontMask

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer, intent(inout) :: geometryPool !< I

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
!      logical, pointer :: config_print_calving_info
      real (kind=RKIND), dimension(:), pointer :: requiredCalvingVolumeR
      real (kind=RKIND), dimension(:), pointer :: calvingThickness !< Ou
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      integer, pointer :: nCells
      integer :: iCell, iNeighbor, jCell
      real(kind=RKIND) :: volumeLeft
      real(kind=RKIND) :: removeVolumeHere
      type (field1dReal), pointer :: cellVolumeField
      real(kind=RKIND), dimension(:), pointer :: cellVolume
      real(kind=RKIND), dimension(:), pointer :: uncalvedVolume
      integer :: inwardNeighbors
      integer :: uncalvedCount
      real(kind=RKIND) :: uncalvedTotal

      err = 0

      ! get fields
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'requiredCalvingVolumeRate'
      call mpas_pool_get_array(geometryPool, 'uncalvedVolume', uncalvedV
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

      call mpas_pool_get_field(scratchPool, 'workCell',  cellVolumeField
      call mpas_allocate_scratch_field(cellVolumeField, .true.)
      cellVolume => cellVolumeField % array

      calvingThickness(:) = 0.0_RKIND
      uncalvedVolume(:) = 0.0_RKIND

      cellVolume(:) = areaCell(:) * thickness(:)

      ! The calving volume needs to be distributed in three ways:
      ! 1. We need to first remove any "thin" ice in front of this cell
      ! 2. Then we remove ice from this cell
      ! 3. If there is still additional ice to be removed, we have to re
      !    remove ice "inland" of this cell until the total required mas
      do iCell = 1, nCells
         if (calvingFrontMask(iCell) == 1) then
            volumeLeft = requiredCalvingVolumeRate(iCell) * deltat  ! un

            ! First remove ice from "thin" neighbors
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (li_mask_is_floating_ice(cellMask(jCell)) .and. .not. 
                  ! this is a thin neighbor - remove as much ice from he
                  removeVolumeHere = min(volumeLeft, cellVolume(jCell)) 
                  calvingThickness(jCell) = calvingThickness(jCell) + re
                  cellVolume(jCell) = cellVolume(jCell) - removeVolumeHe
                  volumeLeft = volumeLeft - removeVolumeHere ! update ac
               endif
            enddo

            if (volumeLeft > 0.0_RKIND) then
               ! Now remove ice from iCell
               removeVolumeHere = min(volumeLeft, cellVolume(iCell))
               calvingThickness(iCell) = calvingThickness(iCell) + remov
               cellVolume(iCell) = cellVolume(iCell) - removeVolumeHere 
               volumeLeft = volumeLeft - removeVolumeHere ! update accou
            endif

            if (volumeLeft > 0.0_RKIND) then
               ! Now remove ice from neighbors inward on shelf
               ! first count up how many there are
               inwardNeighbors = 0
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if (li_mask_is_floating_ice(cellMask(jCell)) .and. li_
                          .and. (.not. li_mask_is_dynamic_margin(jCell))
                     inwardNeighbors = inwardNeighbors + 1
                  endif
               enddo
               ! Now distribute the flux evenly amongst the neighbors
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if (li_mask_is_floating_ice(cellMask(jCell)) .and. li_
                          .and. (.not. li_mask_is_dynamic_margin(jCell))
                     ! this is thick neighbor that is not itself a margi
                     removeVolumeHere = min(volumeLeft / real(inwardNeig
                     calvingThickness(jCell) = calvingThickness(jCell) +
                     cellVolume(jCell) = cellVolume(jCell) - removeVolum
                     volumeLeft = volumeLeft - removeVolumeHere ! update
                  endif
               enddo
               !TODO: need to recursively distribute across neighbors un
            endif

            ! If we didn't calve enough ice, record that to allow assess
            if (volumeLeft > 0.0_RKIND) then
               uncalvedVolume(iCell) = 0.0_RKIND
            endif

         endif ! if cell is calving margin
      enddo ! cell loop

      if (maxval(uncalvedVolume) > 0.0_RKIND) then

         uncalvedTotal = sum(uncalvedVolume)
         uncalvedCount = count(uncalvedVolume > 0.0_RKIND)

         call mpas_log_write("distribute_calving_flux failed to distribu
                 // "  Search needs to be expanded to neighbors' neighbo
         call mpas_log_write("   On this processor: $i cells contain unc
                 MPAS_LOG_WARN, intArgs=(/uncalvedCount/), &
                 realArgs=(/uncalvedTotal, 100.0_RKIND * uncalvedTotal/(
      endif

      call mpas_deallocate_scratch_field(cellVolumeField, .true.)

   end subroutine distribute_calving_flux


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine calculate_calving_front_mask
!
!> \brief  Calculate mask indicating position of effective calving front
!> \author Matthew Hoffman
!> \date   Feb. 2018
!> \details Mmake mask for effective calving front.
!> This is last dynamic floating cell, but also make sure it has a neigh
!-----------------------------------------------------------------------
   subroutine calculate_calving_front_mask(meshPool, geometryPool, calvi

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh pool
      type (mpas_pool_type), intent(in) :: geometryPool !< Input: geomet

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, dimension(:) :: calvingFrontMask !< Output: calving front

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer, pointer :: nCells
      integer :: iCell, iNeighbor, jCell, jNeighbor, kCell
      logical :: oceanNeighbor
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), pointer :: config_sea_level

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se

      ! get fields
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra

      calvingFrontMask = 0 !initialize

      do iCell = 1, nCells
         if ( (li_mask_is_floating_ice(cellMask(iCell))) .and. (li_mask_
            oceanNeighbor = .false.
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (li_mask_is_floating_ice(cellMask(jCell)) .and. .not. 
                  ! make sure this neighbor is adjacent to open ocean (a
                  do jNeighbor = 1, nEdgesOnCell(jCell)
                     kCell = cellsOnCell(jNeighbor, jCell)
                     if (.not. li_mask_is_ice(cellMask(kCell)) .and. bed
                        oceanNeighbor = .true. ! iCell neighbors thin ic
                     endif
                  enddo
               endif
               if (.not. li_mask_is_ice(cellMask(jCell)) .and. bedTopogr
                  oceanNeighbor = .true. ! this is an open ocean neighbo
               endif
            enddo
            if (oceanNeighbor) then
               calvingFrontMask(iCell) = 1
            endif
         endif
      enddo

   end subroutine calculate_calving_front_mask


end module li_calving


