! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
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
   use li_mesh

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

   public :: li_calve_ice, li_restore_calving_front, li_apply_front_abla
             li_calculate_damage, li_finalize_damage_after_advection, li
             li_remove_icebergs

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! interface for updating calvingThicknessGrounded, which can be calle
   ! either a single cell (scalar arguments) or with whole arrays
   interface li_update_calving_thickness_grounded
      module procedure li_update_calving_thickness_grounded_0d
      module procedure li_update_calving_thickness_grounded_1d
   end interface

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

   subroutine li_calve_ice(domain, err, solveVeloAfterCalving)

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
      logical, intent(out), optional :: solveVeloAfterCalving
      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: scratchPool

      ! calving-relevant config options
      character (len=StrKIND), pointer :: config_calving, &
                                          config_front_mass_bal_grounded
      logical, pointer :: config_print_calving_info, config_data_calving
      logical, pointer :: config_apply_calving_mask
      real(kind=RKIND), pointer :: config_calving_timescale

      integer, pointer :: nCells, nCellsSolve
      integer, pointer :: config_number_of_blocks

      real (kind=RKIND), pointer :: deltat  !< time step (s)

      integer, dimension(:), pointer :: &
           indexToCellID, &       ! list of global cell IDs
           cellMask

      real (kind=RKIND) ::  &
           calvingFraction ! fraction of ice that calves in each column;

      real (kind=RKIND), dimension(:), pointer :: &
           thickness,        & ! ice thickness
           bedTopography       ! bed topography (negative below sea leve

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThickness    ! thickness of ice that calves (computed 
                               ! typically the entire ice thickness, but
                               ! if calving_timescale > dt

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThicknessFromThreshold   ! thickness of ice that calve

      real (kind=RKIND), dimension(:), pointer :: calvingVelocity
      real (kind=RKIND), dimension(:), pointer :: faceMeltSpeed
      real (kind=RKIND), dimension(:), pointer :: faceMeltingThickness
      real (kind=RKIND), dimension(:), pointer :: strainRateEnhancementF
                                                  calvingStrainRateScali

      real (kind=RKIND), dimension(:), pointer :: areaCell

      type (field1dReal), pointer :: originalThicknessField

      real (kind=RKIND), dimension(:), pointer :: originalThickness

      type (field1dInteger), pointer :: cellMaskTemporaryField

      integer :: iCell

      real (kind=RKIND), parameter :: smallNumber = 1.0e-6_RKIND

      integer :: err_tmp

      real (kind=RKIND), dimension(1) :: calvingSumLocal, calvingSumGlob

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_calving', config_calv
      call mpas_pool_get_config(liConfigs, 'config_apply_calving_mask', 
      call mpas_pool_get_config(liConfigs, 'config_front_mass_bal_ground
      call mpas_pool_get_config(liConfigs, 'config_calving_timescale', c
      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_data_calving', config
      call mpas_pool_get_config(liConfigs, 'config_number_of_blocks', co

      if (present(solveVeloAfterCalving)) then
         call mpas_pool_get_subpool(domain % blocklist % structs, 'geome
         call mpas_pool_get_field(geometryPool, 'cellMaskTemporary', cel
         call mpas_allocate_scratch_field(cellMaskTemporaryField, .true.
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         ! Store cellMask prior to calving
         cellMaskTemporaryField % array(:) = cellMask(:)
      endif

      ! calvingThickness is zeroed at the beginning of the time step in
      ! li_time_integrator_forwardeuler_rungekutta for accuracy of accum
      ! This is necessary when using damage threshold calving with other
      ! routines. Some individual routines still set calvingThickness to
      ! this is redundant. li_apply_front_ablation_velocity will zero
      ! calvingThickness, so any routines that use that should not be ap
      ! after other calving routines.
      block => domain % blocklist
      do while (associated(block))
         ! Calculate strainRateEnhancementForCalving if requested.
         ! Do here to avoid each calving method needing to
         ! call it.  Do here instead of when melt rate is
         ! calculated to keep this calculation modular with calving code
         ! (e.g. if order of operations is changed or data melt rates ar
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(geometryPool, 'faceMeltSpeed', faceMel
         call mpas_pool_get_array(geometryPool, 'faceMeltingThickness', 
         call mpas_pool_get_array(geometryPool, 'strainRateEnhancementFo
         call mpas_pool_get_array(geometryPool, 'calvingStrainRateScalin
         call calculate_facemelt_strainrate_enhancement(calvingStrainRat
                                                        strainRateEnhanc

         block => block % next
      end do

      ! Get deltat from first block (same on all blocks)
      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)

      ! Update mask and geometry before calling any calving routines.  M
      call mpas_pool_get_subpool(block % structs, 'velocity', velocityPo
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t
      err = ior(err, err_tmp)
      call li_update_geometry(geometryPool)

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
      if ( config_data_calving .or. present(solveVeloAfterCalving) ) the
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
      if (trim(config_calving) == 'none') then

         ! Do nothing, but continue through rest of routine

      elseif (trim(config_calving) == 'thickness_threshold') then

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

      elseif (trim(config_calving) == 'damagecalving') then
         ! Does not currently support multiple blocks per processor.
         if (config_number_of_blocks /= 0) then
            call mpas_log_write("damagecalving requires that config_numb
            err_tmp = 1
         endif
         err = ior(err,err_tmp)
         call damage_calving(domain, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'von_Mises_stress') then

         call von_Mises_calving(domain, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'crevasse_depth') then

         call crevasse_depth_calving(domain, err_tmp)
         err = ior(err, err_tmp)

      elseif ((trim(config_calving) == 'specified_calving_velocity') .or
              (trim(config_calving) == 'specified_retreat_velocity')) th

         call specified_calving_velocity(domain, err_tmp)
         err = ior(err, err_tmp)

      elseif (trim(config_calving) == 'ismip6_retreat') then

         if (trim(config_front_mass_bal_grounded) .ne. 'none') then
            call mpas_log_write("config_front_mass_bal_grounded must be 
                                'when config_calving = 'ismip6_retreat'.
            err = 1
         else
            call ismip6_retreat(domain, err_tmp)
            err = ior(err, err_tmp)
         end if

      else

         call mpas_log_write("Invalid option for config_calving specifie
         err = 1

      endif

      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t

      ! Consider mask calving as a possible additional step
      ! Mask calving can occur by itself or in conjunction with a physic
      if (config_apply_calving_mask) then
         call mask_calving(domain, err_tmp)
         err = ior(err, err_tmp)
      endif

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t

      call remove_small_islands(domain, err_tmp)

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t

      ! now also remove any icebergs
      call li_remove_icebergs(domain)

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t

      ! Final operations after calving has been applied, including remov
      ! of small islands
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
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
                     realArgs=(/bedTopography(iCell), calvingThickness(i
               endif
            enddo
         endif   ! config_print_calving_info

         ! Update mask and geometry
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)
         call li_update_geometry(geometryPool)

         block => block % next
      end do
      if (present(solveVeloAfterCalving)) then
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         calvingSumLocal(1) = sum(calvingThickness(1:nCellsSolve) * area
                               real(li_mask_is_dynamic_ice_int(cellMaskT
         call mpas_dmpar_sum_real_array(domain % dminfo, 1, calvingSumLo
         if (calvingSumGlobal(1) > smallNumber) then
            solveVeloAfterCalving = .true.
         else
            solveVeloAfterCalving = .false.
         endif
         call mpas_deallocate_scratch_field(cellMaskTemporaryField, .tru
      endif

      if ( config_data_calving .or. present(solveVeloAfterCalving) ) the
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

      integer, pointer :: nCells, nVertLevels

      logical, pointer :: &
           config_print_calving_info, &
           config_restore_calving_front_prevent_retreat

      real (kind=RKIND), pointer ::   &
           config_sea_level,          &
           config_dynamic_thickness

      integer, dimension(:), pointer :: &
           cellMask, &            ! bit mask describing whether ice is f
           indexToCellID

      real(kind=RKIND), dimension(:), pointer :: &
           layerCenterSigma    ! vertical sigma coordinate at layer midp

      ! geometry and calving fields
      real (kind=RKIND), dimension(:), pointer :: &
           thickness,        & ! ice thickness
           bedTopography,    & ! elevation of the bed
           calvingVelocity,  &
           calvingThickness, & ! thickness of ice that calves
                               ! > 0 for cells below sea level that were
           calvingThicknessGrounded, & ! subset of calvingThickness orig
           restoreThickness    ! thickness of ice that is added to resto
                               ! > 0 for cells below sea level that were

      real (kind=RKIND) ::  &
           restoreThicknessMin  ! small thickness to which ice is restor

      ! thermal fields
      ! These are needed to initialize the temperature profile in restor
      real (kind=RKIND), dimension(:,:), pointer :: &
           temperature,           &   ! interior ice temperature
           waterFrac                  ! interior water fraction

      real (kind=RKIND), dimension(:), pointer :: &
           surfaceAirTemperature, &   ! surface air temperature
           surfaceTemperature,    &   ! surface ice temperature
           basalTemperature           ! basal ice temperature

      real (kind=RKIND), dimension(:), pointer :: surfaceSpeed

      integer :: iCell, err_tmp

      !WHL - debug
      logical, parameter :: circular_shelf = .false.
      integer, parameter :: ncellsPerRow = 40
      integer, parameter :: nRows = 46
      integer :: i, iRow
      integer :: k


      ! No longer a need to remove icebergs here, because li_calve_ice i
      ! and remove_icebergs is always called from calving routine.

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
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLeve

         ! get required fields from the mesh pool
         call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCen
         call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCell

         ! get required fields from the geometry pool
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'restoreThickness', rest
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvi

         ! get required fields from the thermal pool
         call mpas_pool_get_array(thermalPool, 'temperature', temperatur
         call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac)
         call mpas_pool_get_array(thermalPool, 'surfaceAirTemperatureApp
         call mpas_pool_get_array(thermalPool, 'surfaceTemperature', sur
         call mpas_pool_get_array(thermalPool, 'basalTemperature', basal

         call mpas_pool_get_array(velocityPool, 'surfaceSpeed', surfaceS

         ! get config variables
         call mpas_pool_get_config(liConfigs, 'config_print_calving_info
         call mpas_pool_get_config(liConfigs, 'config_sea_level', config
         call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness'
         call mpas_pool_get_config(liConfigs, 'config_restore_calving_fr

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
         restoreThickness = 0.0_RKIND

         if (config_restore_calving_front_prevent_retreat) then
            do iCell = 1, nCells
               if (bedTopography(iCell) < config_sea_level) then
                  ! The bed is below sea level; test for calving-front a
                  if (li_mask_is_initial_ice(cellMask(iCell)) .and. thic
                     ! Ice was present in this cell initially, but now i
                     !  reset the thickness to restoreThicknessMin.
                     ! Note: Mass is not conserved.
                     !       Save the difference (restoreThicknessMin - 

                     if (config_print_calving_info) then
                        call mpas_log_write('Restore ice: indexToCellID=
                     endif

                     restoreThickness(iCell) = restoreThicknessMin - thi
                     thickness(iCell) = restoreThicknessMin

                     ! Initialize a linear temperature profile in the co
                     ! Note: Energy is not conserved.

                     call li_init_linear_temperature_in_column(&
                          nVertLevels,                   &
                          layerCenterSigma,              &
                          thickness(iCell),              &
                          surfaceAirTemperature(iCell),  &
                          temperature(:,iCell),          &
                          waterFrac(:,iCell),            &
                          surfaceTemperature(iCell),     &
                          basalTemperature(iCell))
                  endif ! retreated
               endif ! bed below sea level
            enddo ! nCells
         endif ! if preventing retreat

         ! Now check for marine regions that have advanced
         do iCell = 1, nCells
            if (bedTopography(iCell) < config_sea_level) then
               ! The bed is below sea level; test for calving-front adva
               if (.not.li_mask_is_initial_ice(cellMask(iCell)) .and. th

                  ! This cell was initially ice-free but now has ice.
                  ! Remove the ice and add it to calvingThickness.

                  if (config_print_calving_info) then
                     call mpas_log_write('Remove ice:  indexToCellID=$i,
                  endif

                  calvingThickness(iCell) = calvingThickness(iCell) + th
                  call li_update_calving_thickness_grounded(cellMask(iCe
                                                             calvingThic
                  thickness(iCell) = 0.0_RKIND
                  ! Assign flow speed to calving speed - this allows cal
                  calvingVelocity(iCell) = surfaceSpeed(iCell)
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

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThicknessGrounded    ! subset of calvingThickness orig

      real (kind=RKIND), dimension(:), pointer :: &
           calvingThicknessFromThreshold    ! thickness of ice that calv

      integer, dimension(:), pointer :: cellMask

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
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThr
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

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
         calvingThicknessGrounded = 0.0_RKIND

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
         call li_update_calving_thickness_grounded(cellMask, calvingThic
         calvingThicknessFromThreshold = calvingThickness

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
      type (mpas_pool_type), pointer :: meshPool
      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
      real (kind=RKIND), dimension(:), pointer :: thickness
      integer, dimension(:), pointer :: cellMask

      err = 0

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThr
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         calvingThickness = 0.0_RKIND
         calvingThicknessGrounded = 0.0_RKIND

         ! Note: The floating_ice mask includes all floating ice, both i
         where (li_mask_is_floating_ice(cellMask))
            calvingThickness = thickness * calvingFraction
         endwhere
         call li_update_calving_thickness_grounded(cellMask, calvingThic
         calvingThicknessFromThreshold = calvingThickness

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         block => block % next
      enddo

   end subroutine floating_calving

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine remove_small_islands
!
!> \brief Remove very small islands that lead to velocity solver problem
!> \author Matthew Hoffman, Trevor Hillebrand
!> \date   Summer 2018, re-written Apr 2024
!> \details This routine finds and eliminates very small islands that le
!> unrealistic velocities in the Albany velocity solver.  Specifically, 
!> finds one- and two-cell masses of grounded ice that are surrounded by
!> floating ice ice shelves ≥1 cell wide. It eliminates the dynamic cell
!> (both grounded and floating) in these islands by sending them to the 
!> flux and then cleans up stranded non-dynamic cells using a flood-fill
!-----------------------------------------------------------------------

   subroutine remove_small_islands(domain, err)
      type (domain_type), intent(inout) :: domain !< Input/Output: domai
      integer, intent(inout) :: err
      type (mpas_pool_type), pointer :: scratchPool, meshPool, geometryP
      logical, pointer :: config_remove_small_islands
      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, pointer :: nCells, maxEdges
      logical :: removeIsland
      integer :: iCell, jCell, kCell, m, n, count
      integer :: nIslandCellsLocal, nIslandCellsGlobal
      integer :: nGroundedNeighbors, nGroundedNeighborsJCell
      integer, dimension(:), allocatable :: connectedCellsList
      integer, dimension(:), allocatable :: islandMask
      type (field1dInteger), pointer :: seedMaskField
      type (field1dInteger), pointer :: growMaskField
      integer, dimension(:), pointer :: seedMask, growMask !masks to pas

      call mpas_pool_get_config(liConfigs, 'config_remove_small_islands'
      if (.not. config_remove_small_islands) then
         return  ! skip this entire routine if disabled
      endif

      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounded',
      call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThresh
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      allocate(connectedCellsList((maxEdges+1)**2), &
               islandMask(nCells+1))

      islandMask(:) = 0
      nIslandCellsLocal = 0
      nIslandCellsGlobal = 0
      ! Allocate scratch fields for flood-fill
      call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField)
      call mpas_allocate_scratch_field(seedMaskField, single_block_in = 
      seedMask => seedMaskField % array
      seedMask(:) = 0

      call mpas_pool_get_field(scratchPool, 'growMask', growMaskField)
      call mpas_allocate_scratch_field(growMaskField, single_block_in = 
      growMask => growMaskField % array
      growMask(:) = 0

      ! Phase 1: Loop over cells to find one- and two-cell regions of
      ! grounded ice that are not dynamically connected to other grounde
      ! regions, which are "islands" that potentially need to be removed
      ! In this first phase we identify islands that meet these
      ! criteria. In phase 2 below we check if islands are dynamically
      ! connected to more extensive floating ice, which will disqualify
      ! them for removal to avoid removing pinning points from ice
      ! shelves, for example.
      do iCell = 1, nCells
         if (li_mask_is_grounded_ice(cellMask(iCell))) then
            islandMask(iCell) = 1 ! Potentially an island. Further evalu
            nGroundedNeighbors = 0
            ! Count grounded neighbors
            do n = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(n, iCell)
               if (li_mask_is_grounded_ice(cellMask(jCell))) then
                  nGroundedNeighbors = nGroundedNeighbors + 1
               endif
               nGroundedNeighborsJCell = 0
               ! If the neighbor contains dynamic ice, check whether
               ! it has other grounded neighbors. If it does, then we
               ! will not consider this an island.
               if (li_mask_is_dynamic_ice(cellMask(jCell))) then
                  do m = 1, nEdgesOnCell(jCell)
                     kCell = cellsOnCell(m, jCell)
                     if (li_mask_is_grounded_ice(cellMask(kCell))) then
                        nGroundedNeighborsJCell = nGroundedNeighborsJCel
                     endif
                  enddo
               endif
               ! Two checks that a grounded cell is NOT a 1 or 2 cell is
               ! 1. If a grounded cell has more than 1 grounded neighbor
               ! This is the nGroundedNeighbors criterion.  It gets re-e
               ! neighbor each time through the loop.  It may not trigge
               ! but it will trigger eventually if this cell has more th
               ! 2. If its dynamic neighbors have other grounded neighbo
               ! consider it an island.  This is the nGroundedNeighborsJ
               ! Any grounded cells that survive these two checks are co
               ! and are further evaluated in the next phase.
               if ( (nGroundedNeighborsJCell > 1) .or. &
                    (nGroundedNeighbors > 1) ) then
                  islandMask(iCell) = 0
                  exit
               endif
            enddo
         endif
      enddo

      ! Phase 2: Determine whether to remove each island based on if it 
      ! dynamically connected to other regions.  For each cell in island
      ! first make a list of its dynamic neighbors. If the grounded isla
      ! cell has a grounded neighbor, add that neighbor's dynamic neighb
      ! to the list. Then, check that all the dynamic neighbors of the c
      ! in the list are also in the list. If so, then this is considered
      ! isolated island and is removed. If not, then it is dynamically c
      ! to other regions, so we leave it alone.
      do iCell = 1, nCells
         connectedCellsList(:) = -1
         if (islandMask(iCell) == 1) then
            removeIsland = .true.  ! evalulated and updated below
            ! Make a list of the grounded island cell and its
            ! dynamic neighbors.
            count = 1
            connectedCellsList(count) = iCell
            do n = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(n, iCell)
               if (li_mask_is_dynamic_ice(cellMask(jCell))) then
                  count = count + 1
                  connectedCellsList(count) = jCell
               endif
               ! If there is a grounded neighbor, list its dynamic neigh
               if (li_mask_is_grounded_ice(cellMask(jCell))) then
                  do m = 1, nEdgesOnCell(jCell)
                     kCell = cellsOnCell(m, jCell)
                     if (li_mask_is_dynamic_ice(cellMask(kCell))) then
                        count = count + 1
                        connectedCellsList(count) = kCell
                     endif
                  enddo
               endif
            enddo
            ! Check that all the dynamic neighbors of neighbors are
            ! in the list. If not, then do not remove the island.
            do n = 1, (maxEdges+1)**2
               if (connectedCellsList(n) == -1) then
                  exit  ! We've reached the end of the list.
               endif
               jCell = connectedCellsList(n)
               do m = 1, nEdgesOnCell(jCell)
                  kCell = cellsOnCell(m, jCell)
                  if ( li_mask_is_dynamic_ice(cellMask(kCell)) .and. &
                       (.not. any(connectedCellsList == kCell)) ) then
                        removeIsland = .false.
                        exit
                  endif
               enddo
            enddo
            ! Actually remove island
            if ( removeIsland ) then
               nIslandCellsLocal = nIslandCellsLocal + count
               ! Note: nIslandCellsLocal may be inaccurate as neighbors 
               ! may get tallied multiple times from different members o
               ! to know if nIslandCells>0, so this is ok.  If we ever n
               ! some additional steps must be taken to avoid potential 
               do n = 1, count
                  calvingThickness(connectedCellsList(n)) = calvingThick
                                                            thickness(co
                  call li_update_calving_thickness_grounded(cellMask(con
                                                             calvingThic
                                                             calvingThic
                  calvingThicknessFromThreshold(connectedCellsList(n)) =
                     calvingThicknessFromThreshold(connectedCellsList(n)
                  thickness(connectedCellsList(n)) = 0.0_RKIND
                  ! No need to evaluate any cells in this list again.
                  if (islandMask(connectedCellsList(n)) == 1) islandMask
               enddo
            endif
         endif
      enddo

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'thickness')
      call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
      call mpas_timer_stop("halo updates")
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err)

      call mpas_dmpar_sum_int(domain % dminfo, nIslandCellsLocal, nIslan

      if ( nIslandCellsGlobal > 0 ) then
         ! Clean up by removing non-dynamic ice that may have been left 
         ! after islands where removed.
         where (li_mask_is_grounded_ice(cellMask))
            seedMask = 1
         end where

         where (li_mask_is_ice(cellMask))
            growMask = 1
         end where

         call mpas_log_write("***Cleaning up stranded cells after removi
         call li_flood_fill(domain)
         do iCell = 1, nCells
            if (li_mask_is_floating_ice(cellMask(iCell)) .and. seedMask(
                  calvingThickness(iCell) = calvingThickness(iCell) + th
                  call li_update_calving_thickness_grounded(cellMask(iCe
                                                             calvingThic
                  calvingThicknessFromThreshold(iCell) = calvingThicknes
                  thickness(iCell) = 0.0_RKIND
            endif
         enddo
         call mpas_log_write("***Finished cleaning up after removing sma
      endif
      deallocate(connectedCellsList, &
                 islandMask)
      call mpas_deallocate_scratch_field(seedMaskField, single_block_in=
      call mpas_deallocate_scratch_field(growMaskField, single_block_in=

   end subroutine remove_small_islands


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
      type (mpas_pool_type), pointer :: geometryPool, meshPool
      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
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
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThr
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)

         calvingThickness = 0.0_RKIND
         calvingThicknessGrounded = 0.0_RKIND

         where ( (li_mask_is_floating_ice(cellMask)) .and. (bedTopograph
            calvingThickness = thickness * calvingFraction
         endwhere
         call li_update_calving_thickness_grounded(cellMask, calvingThic
         calvingThicknessFromThreshold = calvingThickness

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
      character (len=StrKIND), pointer :: config_damage_calving_method
      real(kind=RKIND), pointer :: config_damage_calving_threshold
      character (len=StrKIND), pointer :: config_damage_calving_threshol
      logical, pointer :: config_print_calving_info
      real(kind=RKIND), pointer :: config_calving_thickness
      real (kind=RKIND), dimension(:), pointer :: eigencalvingParameter
      real (kind=RKIND), dimension(:), pointer :: calvingVelocity
      real (kind=RKIND), dimension(:), pointer :: eMax, eMin
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: calvingThickness
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), pointer :: calvingCFLdt
      real (kind=RKIND), pointer :: dtCalvingCFLratio
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: calvingFrontMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor
      logical :: dynamicNeighbor
      real(kind=RKIND) :: calvingSubtotal
      integer :: err_tmp
      logical :: applyToGrounded, applyToFloating, applyToGroundingLine
      real (kind=RKIND), pointer :: totalRatebasedCalvedVolume, totalRat

      err = 0

      ! Logical arrays needed for apply_ablation_velocity
      applyToGrounded = .true.
      applyToFloating = .true.
      applyToGroundingLine = .false.

      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_calving_eigencalving_
               config_calving_eigencalving_parameter_scalar_value)
      call mpas_pool_get_config(liConfigs, 'config_calving_eigencalving_
              config_calving_eigencalving_parameter_source)
      call mpas_pool_get_config(liConfigs, 'config_calving_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! get dimensions
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         ! get fields
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'calvingFrontMask', calv
         call mpas_pool_get_array(geometryPool, 'eigencalvingParameter',
         call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvi
         call mpas_pool_get_array(velocityPool, 'eMax', eMax)
         call mpas_pool_get_array(velocityPool, 'eMin', eMin)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calvingC
         call mpas_pool_get_array(geometryPool, 'dtCalvingCFLratio', dtC
         call mpas_pool_get_array(geometryPool, 'totalRatebasedCalvedVol
         call mpas_pool_get_array(geometryPool, 'totalRatebasedUncalvedV
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)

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

         calvingVelocity(:) = 0.0_RKIND
         ! First calculate the front retreat rate (Levermann eq. 1)
         calvingVelocity(:) = eigencalvingParameter(:) * max(0.0_RKIND, 

         call mpas_log_write("calling li_apply_front_ablation_velocity f
         ! Convert calvingVelocity to calvingThickness
         call li_apply_front_ablation_velocity(meshPool, geometryPool, v
                                              calvingThickness, calvingV
                                              applyToFloating, applyToGr
                                              totalRatebasedCalvedVolume
         err = ior(err, err_tmp)
         call li_update_calving_thickness_grounded(cellMask, calvingThic

         if ( trim(config_damage_calving_method) == 'none' ) then
            ! do nothing
         elseif ( trim(config_damage_calving_method) == 'threshold' ) th
            ! remove ice exceeding damage threshold
            if (trim(config_damage_calving_threshold_source) == "scalar"
               call mpas_log_write('config_damage_calving_method == thre
                                    removing ice with damage > $r', real
            else
               call mpas_log_write('config_damage_calving_method == thre
                                    removing ice with spatially varying 
            endif

            call apply_calving_damage_threshold(meshPool, geometryPool, 
            err = ior(err, err_tmp)
         elseif ( trim(config_damage_calving_method) == 'calving_rate' )
             call mpas_log_write('config_damage_calving_method == calvin
                                  is not supported with config_calving =
             err = 1
             return
         else
             call mpas_log_write('Invalid setting for config_damage_calv
             err = 1
             return
         endif
         ! Update halos on calvingThickness or faceMeltingThickness befo
         ! applying it.
         ! Testing seemed to indicate this is not necessary, but I don't
         ! understand
         ! why not, so leaving it.
         ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
         call mpas_timer_stop("halo updates")
         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! Now also remove thin floating, dynamic ice (based on chosen t

         !where ((li_mask_is_floating_ice(cellMask) .and. li_mask_is_dyn
         ! thickness<config_calving_thickness))
         ! The above commented version removed thin ice anywhere on the 
         ! but in practice it has the tendency to create 'holes' in rela
         ! the grounding line.  Once these holes developed they would gr

         ! This criteria below only remove too-thin ice at the new calvi
         ! meaning just one 'row' of cells per timestep.  This could be 
         ! removing ice backward until all connected too-thin ice has be
         ! Tests of the current implementation show reasonable behavior.
         do iCell = 1, nCells
            if (calvingFrontMask(iCell) == 1 .and. thickness(iCell) < co
               calvingThickness(iCell) = calvingThickness(iCell) + thick
               call li_update_calving_thickness_grounded(cellMask(iCell)
                                                          calvingThickne
               thickness(iCell) = 0.0_RKIND
            endif
         enddo
         ! TODO: global reduce & reporting on amount of calving generate

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! remove abandoned floating ice (i.e. icebergs) and add it to t
         ! Defined as: floating ice (dynamic or non-dynamic) that is not
         ! This won't necessarily find all abandoned ice, but in practic
         calvingSubtotal = 0.0_RKIND
         do iCell = 1, nCells
           if (li_mask_is_floating_ice(cellMask(iCell))) then
              ! check neighbors for dynamic ice (floating or grounded)
              dynamicNeighbor = .false.
              do iNeighbor = 1, nEdgesOnCell(iCell)
                 jCell = cellsOnCell(iNeighbor, iCell)
                 if (li_mask_is_dynamic_ice(cellMask(jCell))) dynamicNei
              enddo
              if (.not. dynamicNeighbor) then  ! calve this ice
                 calvingThickness(iCell) = calvingThickness(iCell) + thi
                 call li_update_calving_thickness_grounded(cellMask(iCel
                                                            calvingThick
                 thickness(iCell) = 0.0_RKIND
                 calvingSubtotal = calvingSubtotal + calvingThickness(iC
              endif
           endif
         enddo
         ! TODO: global reduce & reporting on amount of calving generate

         block => block % next
      enddo

   end subroutine eigencalving


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine specified_calving_velocity
!
!> \brief use a specified calving or retreat velocity given by input dat
!> \author Matthew Hoffman
!> \date   Feb. 2018
!> \details we can specify the calving velocity by i) a constant value
!> given by config_calving_velocity_const in namelist and ii) source dat
!> specified by calvingVelocityData
!> This subroutine handles both the specified_calving_velocity and
!> specified_retreat_velocity options.  In the latter case, the flow spe
!> is added to the specified retreat rate to obtain a calving rate that 
!> yield the desired retreat rate.
!-----------------------------------------------------------------------
   subroutine specified_calving_velocity(domain, err)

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
      logical, pointer :: config_print_calving_info
      character (len=StrKIND), pointer :: config_calving
      real(kind=RKIND), pointer :: config_calving_thickness
      real(kind=RKIND), pointer :: config_calving_velocity_const
      character (len=StrKIND), pointer :: config_calving_specified_sourc
      real (kind=RKIND), dimension(:), pointer :: calvingVelocity
      real (kind=RKIND), dimension(:), pointer :: calvingVelocityData
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: calvingThickness
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: xvelmean, yvelmean
      real (kind=RKIND), pointer :: calvingCFLdt
      real (kind=RKIND), pointer :: dtCalvingCFLratio
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: calvingFrontMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor
      logical :: dynamicNeighbor
      real(kind=RKIND) :: calvingSubtotal
      real (kind=RKIND), pointer :: totalRatebasedCalvedVolume, totalRat
      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_calving', config_calv
      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_calving_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_calving_velocity_cons
      call mpas_pool_get_config(liConfigs, 'config_calving_specified_sou

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! get dimensions
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         ! get fields
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'calvingFrontMask', calv
         call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvi
         call mpas_pool_get_array(geometryPool, 'calvingVelocityData', c
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calvingC
         call mpas_pool_get_array(geometryPool, 'dtCalvingCFLratio', dtC
         call mpas_pool_get_array(geometryPool, 'totalRatebasedCalvedVol
         call mpas_pool_get_array(geometryPool, 'totalRatebasedUncalvedV
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)


         ! get parameter value
         if (trim(config_calving_specified_source) == 'const') then
             calvingVelocity = config_calving_velocity_const
         elseif (trim(config_calving_specified_source) == 'data') then
             calvingVelocity = calvingVelocityData
         else
            err = ior(err, 1)
            call mpas_log_write("Invalid value specified for option conf
                  config_calving_specified_source, MPAS_LOG_ERR)
         endif

         if (config_print_calving_info) then
            call mpas_log_write("calvingVelocity(m s) value range on thi
                    realArgs=(/minval(calvingVelocity), maxval(calvingVe
         endif

         if (trim(config_calving) == 'specified_retreat_velocity') then
            call mpas_pool_get_array(velocityPool, 'xvelmean', xvelmean)
            call mpas_pool_get_array(velocityPool, 'yvelmean', yvelmean)
            calvingVelocity = calvingVelocity + sqrt(xvelmean**2.0_RKIND
         endif

         ! Convert calvingVelocity to calvingThickness
         call li_apply_front_ablation_velocity(meshPool, geometryPool, v
                                              applyToGrounded=.true., ap
                                              domain=domain, maxDt=calvi
                                              totalAblatedVolume=totalRa
                                              totalUnablatedVolume=total
                                              err=err_tmp)
         err = ior(err, err_tmp)
         call li_update_calving_thickness_grounded(cellMask, calvingThic

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! Now also remove thin floating, dynamic ice (based on chosen t

         !where ((li_mask_is_floating_ice(cellMask) .and. li_mask_is_dyn
         ! thickness<config_calving_thickness))
         ! The above commented version removed thin ice anywhere on the 
         ! but in practice it has the tendency to create 'holes' in rela
         ! the grounding line.  Once these holes developed they would gr

         ! This criteria below only remove too-thin ice at the new calvi
         ! meaning just one 'row' of cells per timestep.  This could be 
         ! removing ice backward until all connected too-thin ice has be
         ! Tests of the current implementation show reasonable behavior.
         do iCell = 1, nCells
            if (calvingFrontMask(iCell) == 1 .and. thickness(iCell) < co
               calvingThickness(iCell) = calvingThickness(iCell) + thick
               call li_update_calving_thickness_grounded(cellMask(iCell)
                                                          calvingThickne
               thickness(iCell) = 0.0_RKIND
            endif
         enddo
         ! TODO: global reduce & reporting on amount of calving generate

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! remove abandoned floating ice (i.e. icebergs) and add it to t
         ! Defined as: floating ice (dynamic or non-dynamic) that is not
         ! This won't necessarily find all abandoned ice, but in practic
         calvingSubtotal = 0.0_RKIND
         do iCell = 1, nCells
           if (li_mask_is_floating_ice(cellMask(iCell))) then
              ! check neighbors for dynamic ice (floating or grounded)
              dynamicNeighbor = .false.
              do iNeighbor = 1, nEdgesOnCell(iCell)
                 jCell = cellsOnCell(iNeighbor, iCell)
                 if (li_mask_is_dynamic_ice(cellMask(jCell))) dynamicNei
              enddo
              if (.not. dynamicNeighbor) then  ! calve this ice
                 calvingThickness(iCell) = calvingThickness(iCell) + thi
                 call li_update_calving_thickness_grounded(cellMask(iCel
                                                            calvingThick
                 thickness(iCell) = 0.0_RKIND
                 calvingSubtotal = calvingSubtotal + calvingThickness(iC
              endif
           endif
         enddo
         ! TODO: global reduce & reporting on amount of calving generate

         block => block % next
      enddo

   end subroutine specified_calving_velocity


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine von_Mises_calving
!
!> \brief Apply calving law based on von Mises stress to grounded marine
!> \author Trevor Hillebrand
!> \date   April 2020
!> \details Uses the calving law described by Morlighem et al. (2016):
!> "Modeling of Store Gletscher’s calving dynamics, West Greenland, in r
!> to ocean thermal forcing" to calculate calvingVelocity at grounded ti
!glacier margins
!-----------------------------------------------------------------------
   subroutine von_Mises_calving(domain, err)

      use li_diagnostic_vars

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
      integer :: iCell, jCell, iNeighbor, nGroundedNeighbors, err_tmp
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnCell
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, &
                                        velocityPool, scratchPool, therm
      real (kind=RKIND), pointer :: config_grounded_von_Mises_threshold_
                                    config_floating_von_Mises_threshold_
                                    config_flowLawExponent, config_calvi
                                    config_damage_calving_threshold
      character (len=StrKIND), pointer :: config_grounded_von_Mises_thre
                                          config_floating_von_Mises_thre
      character (len=StrKIND), pointer :: config_flowParamA_calculation
      character (len=StrKIND), pointer :: config_damage_calving_method
      character (len=StrKIND), pointer :: config_damage_calving_threshol
      logical, pointer :: config_use_Albany_flowA_eqn_for_vM
      real (kind=RKIND), dimension(:), pointer :: eMax, eMin, &
                                        calvingVelocity, thickness, &
                                        xvelmean, yvelmean, calvingThick
                                        calvingThicknessGrounded, &
                                        floatingVonMisesThresholdStress,
                                        groundedVonMisesThresholdStress,
                                        surfaceSpeed
      real (kind=RKIND), dimension(:,:), pointer :: flowParamA, &
                                        temperature, layerThickness
      real (kind=RKIND), pointer :: config_default_flowParamA
      real (kind=RKIND), pointer :: calvingCFLdt
      real (kind=RKIND), pointer :: dtCalvingCFLratio
      integer, pointer :: nCells
      integer, dimension(:), pointer :: nCellsArray  ! array giving inde
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: indexToCellID
      real (kind=RKIND), dimension(:), pointer :: vonMisesStress, damage
      real (kind=RKIND), pointer :: totalRatebasedCalvedVolume, totalRat
      logical :: applyToGrounded, applyToFloating, applyToGroundingLine
      logical :: badCell, badNeighbor
      integer :: kCell, jNeighbor, nGoodNeighbors
      real (kind=RKIND) :: vMsum
      real(kind=RKIND), dimension(:), allocatable :: vonMisesStressOld

      err = 0

      ! Logical arrays needed for li_apply_front_ablation_velocity
      applyToGrounded = .true.
      applyToFloating = .true.
      applyToGroundingLine = .false.

      call mpas_pool_get_config(liConfigs, 'config_grounded_von_Mises_th
      call mpas_pool_get_config(liConfigs, 'config_floating_von_Mises_th
      call mpas_pool_get_config(liConfigs, 'config_grounded_von_Mises_th
      call mpas_pool_get_config(liConfigs, 'config_floating_von_Mises_th
      call mpas_pool_get_config(liConfigs, 'config_calving_speed_limit',
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method
      call mpas_pool_get_config(liConfigs, 'config_flowParamA_calculatio

      !call mpas_pool_get_config(liConfigs, 'config_default_flowParamA',
      !config_default_flowParamA) ! REMOVE THIS ONCE YOU CAN GET A FROM
      !ALBANY!!!!!
      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', con
      call mpas_pool_get_config(liConfigs, 'config_use_Albany_flowA_eqn_

      block => domain % blocklist

      do while (associated(block))
         ! get pools
          call mpas_pool_get_subpool(block % structs, 'geometry', geomet
          call mpas_pool_get_subpool(block % structs, 'velocity', veloci
          call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
          call mpas_pool_get_subpool(block % structs, 'scratch', scratch
          call mpas_pool_get_subpool(block % structs, 'thermal', thermal
         ! get fields
          call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
          call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCel
          call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCel
          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
          call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsAr
          call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
          call mpas_pool_get_array(geometryPool, 'layerThickness', layer
          call mpas_pool_get_array(velocityPool, 'eMax', eMax)
          call mpas_pool_get_array(velocityPool, 'eMin', eMin)
          call mpas_pool_get_array(velocityPool, 'vonMisesStress', vonMi
          call mpas_pool_get_array(velocityPool, 'flowParamA', flowParam
          call mpas_pool_get_array(velocityPool, 'xvelmean', xvelmean)
          call mpas_pool_get_array(velocityPool, 'yvelmean', yvelmean)
          call mpas_pool_get_array(velocityPool, 'surfaceSpeed', surface
          call mpas_pool_get_array(geometryPool, 'calvingThickness', cal
          call mpas_pool_get_array(geometryPool, 'calvingThicknessGround
          call mpas_pool_get_array(geometryPool, 'calvingVelocity', calv
          call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calving
          call mpas_pool_get_array(geometryPool, 'dtCalvingCFLratio', dt
          call mpas_pool_get_array(geometryPool, 'thickness', thickness)
          call mpas_pool_get_array(geometryPool, 'groundedVonMisesThresh
          call mpas_pool_get_array(geometryPool, 'floatingVonMisesThresh
          call mpas_pool_get_array(geometryPool, 'totalRatebasedCalvedVo
          call mpas_pool_get_array(geometryPool, 'totalRatebasedUncalved
          call mpas_pool_get_array(thermalPool, 'temperature', temperatu

          ! get parameter value and check that values are valid
          if (trim(config_grounded_von_Mises_threshold_stress_source) ==
                groundedVonMisesThresholdStress(:) = config_grounded_von
          elseif (trim(config_grounded_von_Mises_threshold_stress_source
                ! do nothing - use value from input file
          else
                err = 1
                call mpas_log_write("Invalid value specified for option 
                      config_grounded_von_Mises_threshold_stress_source,
          endif

          if ( minval(groundedVonMisesThresholdStress(1:nCells)) <= 0.0_
                err = 1
                call mpas_log_write("groundedVonMisesThresholdStress mus
          endif

          if (trim(config_floating_von_Mises_threshold_stress_source) ==
                floatingVonMisesThresholdStress(:) = config_floating_von
          elseif (trim(config_floating_von_Mises_threshold_stress_source
                ! do nothing - use value from input file
          else
                err = 1
                call mpas_log_write("Invalid value specified for option 
                      config_floating_von_Mises_threshold_stress_source,
          endif

          if ( minval(floatingVonMisesThresholdStress(:)) < 0.0_RKIND ) 
                err = 1
                call mpas_log_write("floatingVonMisesThresholdStress mus
          endif

          ! If von Mises threshold stresses contain invalid values, do n
          ! continue.
          if ( err == 1 ) then
             return
          endif

          vonMisesStress(:) = 0.0_RKIND
          
          ! get flowParamA from MPAS or use Albany-like equation
          if ( config_use_Albany_flowA_eqn_for_vM ) then
          !calculate Albany-type flowParamA
             call mpas_log_write("config_use_Albany_flowA_eqn_for_vM not
             err = 1
          else
             if (.not. (trim(config_flowParamA_calculation) == "PB1982" 
                        trim(config_flowParamA_calculation) == "Fan2025"
                call mpas_log_write("If using von Mises calving, config_
                err = 1
                return
             endif
             call li_calculate_flowParamA(meshPool, temperature, thickne
          endif

          !Using a depth-averaged ice viscosity parameter B_depthAvg
          !=sum(layerThickness(:,iCell) *
          !flowParamA(:,iCell)**(-1.0_RKIND/config_flowLawExponent), dim
          !thickness(iCell)
          ! Calculate effective von  Mises stress.
          calvingVelocity(:) = 0.0_RKIND

          do iCell = 1,nCells
             if ( thickness(iCell) > 0.0_RKIND ) then
                vonMisesStress(iCell) = sqrt(3.0_RKIND) * sum(layerThick
                              flowParamA(:,iCell)**(-1.0_RKIND/config_fl
                              thickness(iCell) * ( 0.5_RKIND * ( (max(0.
                              (max(0.0_RKIND, eMin(iCell)))**2.0_RKIND) 
             endif
          enddo

          ! halo update on vonMisesStress before extrap
          call mpas_timer_start("halo updates")
          call mpas_dmpar_field_halo_exch(domain, 'vonMisesStress')
          call mpas_timer_stop("halo updates")

          ! the row of cells that are adjacent to invalid velocity will 
          ! so extrapolate into those cells from their valid neighbors
          do iCell = 1, nCellsArray(2)  ! this is owned cells plus first
             if (surfaceSpeed(iCell) == 0.0_RKIND) then
                vonMisesStress(iCell) = 0.0_RKIND  ! remove the vM calcu
             else
                ! only clean up cells that have a valid velocity - cells
                badCell = .false.
                do iNeighbor = 1, nEdgesOnCell(iCell)
                   jCell = cellsOnCell(iNeighbor, iCell)
                   if ((jCell < nCells + 1) .and. surfaceSpeed(jCell) ==
                      ! if one neighbor has a 0 velo, the stress here is
                      ! Ignore nonexistent neighbors (nCells+1)
                      badCell = .true.
                      exit ! no need to keep looping over neighbors
                   endif
                enddo
                if (badCell) then
                   vMsum = 0.0_RKIND
                   nGoodNeighbors = 0
                   do iNeighbor = 1, nEdgesOnCell(iCell)
                      jCell = cellsOnCell(iNeighbor, iCell)
                      if (jCell < nCells + 1) then  ! don't check nonexi
                         badNeighbor = .false.
                         do jNeighbor = 1, nEdgesOnCell(jCell)
                            kCell = cellsOnCell(jNeighbor, jCell)
                            if ((kCell < nCells + 1) .and. (surfaceSpeed
                               ! if one neighbor of this neighbor has a 
                               ! Ignore nonexistent neighbors
                               badNeighbor = .true.
                               exit
                            endif
                         enddo
                         if (.not. badNeighbor) then
                            ! if this neighbor has a usable stress, accu
                            vMsum = vMsum + vonMisesStress(jCell)
                            nGoodNeighbors = nGoodNeighbors + 1
                         endif
                      endif
                   enddo
                   if (nGoodNeighbors > 0) then
                      vonMisesStress(iCell) = vMsum / real(nGoodNeighbor
                   else
                      call mpas_log_write('Extrapolation failed for von 
                   endif
                endif ! if badCell
             endif ! if velo>0
          enddo ! loop over nCells

          ! no halo update needed yet because we included the first halo

          ! Now extrapolate one additional row forward for good measure
          allocate(vonMisesStressOld(nCells+1)) ! temp var for extrap
          vonMisesStressOld(:) = vonMisesStress(:)
          do iCell = 1, nCellsArray(1)  ! just owned cells (equivalent t
             ! Find cells needing extrap
             if (vonMisesStressOld(iCell) == 0.0) then
                vMsum = 0.0_RKIND
                nGoodNeighbors = 0
                do iNeighbor = 1, nEdgesOnCell(iCell)
                   jCell = cellsOnCell(iNeighbor, iCell)
                   ! Use this neighbor if it has a nonzero vM value
                   if ((jCell < nCells + 1) .and. vonMisesStressOld(jCel
                      vMsum = vMsum + vonMisesStressOld(jCell)
                      nGoodNeighbors = nGoodNeighbors + 1
                   endif
                enddo
                if (nGoodNeighbors > 0) then
                   vonMisesStress(iCell) = vMsum / real(nGoodNeighbors, 
                endif
             endif ! if vMOld=0
          enddo ! loop over nCells
          deallocate(vonMisesStressOld)

          ! another halo update on vonMisesStress after extrap
          call mpas_timer_start("halo updates")
          call mpas_dmpar_field_halo_exch(domain, 'vonMisesStress')
          call mpas_timer_stop("halo updates")

          do iCell = 1,nCells
             ! Calculate calving velocity for grounded cells at marine m
             if ( .not. li_mask_is_floating_ice(cellMask(iCell)) ) then
                calvingVelocity(iCell) = min(sqrt(xvelmean(iCell)**2.0_R
                                         vonMisesStress(iCell) / grounde
             ! If config_floating_von_Mises_threshold_stress is not 0.0,
             ! calvingVelocity. If config_floating_von_Mises_threshold_s
             ! 0.0, remove floating ice in loop below.
             elseif ( li_mask_is_floating_ice(cellMask(iCell)) .and. con
                calvingVelocity(iCell) = min(sqrt(xvelmean(iCell)**2 + y
                                         vonMisesStress(iCell) / floatin
             endif
          enddo

          call mpas_timer_start("halo updates")
          call mpas_dmpar_field_halo_exch(domain, 'calvingVelocity')
          call mpas_timer_stop("halo updates")

          call mpas_log_write("calling li_apply_front_ablation_velocity 
         ! Convert calvingVelocity to calvingThickness
          call li_apply_front_ablation_velocity(meshPool, geometryPool,v
                                              calvingThickness, calvingV
                                              applyToFloating, applyToGr
                                              calvingCFLdt, dtCalvingCFL
                                              totalRatebasedCalvedVolume
          err = ior(err, err_tmp)
          call li_update_calving_thickness_grounded(cellMask, calvingThi
         ! Update halos on calvingThickness or faceMeltingThickness befo
         ! applying it.
         ! Testing seemed to indicate this is not necessary, but I don't
         ! understand
         ! why not, so leaving it.
         ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
         call mpas_timer_stop("halo updates")

          ! If floating VM threshold is zero, remove floating ice. Remov
          ! non-dynamic cells adjacent to floating ice, but leave
          ! non-dynamic cells adjacent to grounded ice.
          ! TODO: Make an exception for the case of floating ice surroun
          ! (i.e., floating on a subglacial lake) using a flood fill rou
          if ( config_floating_von_Mises_threshold_stress .eq. 0.0_RKIND
             do iCell = 1,nCells
                if ( li_mask_is_floating_ice(cellMask(iCell)) .and. &
                     li_mask_is_dynamic_ice(cellMask(iCell)) ) then
                     calvingThickness(iCell) = thickness(iCell)
                     call li_update_calving_thickness_grounded(cellMask(
                                                                calvingT
                elseif ( li_mask_is_floating_ice(cellMask(icell)) .and. 
                    (.not. li_mask_is_dynamic_ice(cellMask(iCell))) ) th
                    nGroundedNeighbors = 0
                    do iNeighbor = 1, nEdgesOnCell(iCell)
                       jCell = cellsOnCell(iNeighbor, iCell)
                       if ( li_mask_is_grounded_ice(cellMask(jCell)) ) t
                           nGroundedNeighbors = nGroundedNeighbors + 1
                       endif
                    enddo
                    if ( nGroundedNeighbors == 0 ) then
                       calvingThickness(iCell) = thickness(iCell)
                       call li_update_calving_thickness_grounded(cellMas
                                                                  calvin
                    endif
                endif
             enddo
          endif

          if ( trim(config_damage_calving_method) == 'none' ) then
             ! do nothing
          elseif ( trim(config_damage_calving_method) == 'threshold' ) t
             ! remove ice exceeding damage threshold
             if (trim(config_damage_calving_threshold_source) == "scalar
                call mpas_log_write('config_damage_calving_method == thr
                                     removing ice with damage > $r', rea
             else
                call mpas_log_write('config_damage_calving_method == thr
                                     removing ice with spatially varying
             endif

             call apply_calving_damage_threshold(meshPool, geometryPool,
             err = ior(err, err_tmp)
          elseif ( trim(config_damage_calving_method) == 'calving_rate' 
              call mpas_log_write('config_damage_calving_method == calvi
                                   is not supported with config_calving 
              err = 1
              return
          else
              call mpas_log_write('Invalid setting for config_damage_cal
              err = 1
              return
          endif

          ! Update halos on calvingThickness or faceMeltingThickness bef
          ! applying it.
          ! Testing seemed to indicate this is not necessary, but I don'
          ! understand
          ! why not, so leaving it.
          ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
          call mpas_timer_start("halo updates")
          call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
          call mpas_timer_stop("halo updates")

          ! === apply calving ===
          thickness(:) = thickness(:) - calvingThickness(:)

          ! update mask
          call li_calculate_mask(meshPool, velocityPool, geometryPool, e
          err = ior(err, err_tmp)

          block => block % next

      enddo ! associated(block)

   end subroutine von_Mises_calving

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine ismip6_retreat
!
!> /brief Use ISMIP6 retreat parameterization for Greenland (Slater et a
!> /author Trevor Hillebrand
!> /date November 2021
!> /details This routine applies the ISMIP6 glacier retreat parateteriza
!> based on ocean thermal forcing and subglacial discharge. This routine
!> time-levels fields provided by ISMIP6. Once we use E3SM fields, this 
!> The routine searches for an input stream named 'ismip6-gis', from whi
!> ismip6_2dThermalForcing fields from the previous forcing time wheneve
!> attribute of the ismip6-gis stream is updated. It then calculates cal
!> the change in ismip6Runoff and ismip6_2dThermalForcing between the tw
!> calls apply_front_ablation_velocity to calculate a calvingThickness. 
!> must be set to 'none' when using this routine.
!> Slater, D. A., Straneo, F., Felikson, D., Little, C. M., Goelzer, H.,
!> Fettweis, X., & Holte, J. (2019).
!> Estimating Greenland tidewater glacier retreat driven by submarine me
!> The Cryosphere, 13(9), 2489-2509.
!> https://doi.org/10.5194/tc-13-2489-2019
!> Slater, D. A., Felikson, D., Straneo, F., Goelzer, H., Little, C. M.,
!> Morlighem, M., et al. (2020).
!> Twenty-first century ocean forcing of the Greenland ice sheet for mod
!> of sea level contribution.
!> The Cryosphere, 14(3), 985-1008. https://doi.org/10.5194/tc-14-985-20
   subroutine ismip6_retreat(domain, err) 

      use li_diagnostic_vars
      use mpas_timekeeping
      use mpas_stream_manager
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
      integer :: iCell, jCell, iEdge, iNeighbor, err_tmp
      type (block_type), pointer :: block
      integer, dimension(:,:), pointer :: cellsOnCell
      type (mpas_pool_type), pointer :: geometryPool, meshPool, &
                                        velocityPool
      real (kind=RKIND), pointer :: config_ismip6_retreat_k, seaLevel
      logical, pointer :: config_do_restart
      real (kind=RKIND), dimension(:), pointer ::  &
                                        calvingVelocity, thickness, &
                                        xvelmean, yvelmean, calvingThick
                                        calvingThicknessGrounded, &
                                        bedTopography
      real (kind=RKIND), pointer :: calvingCFLdt
      real (kind=RKIND), pointer :: dtCalvingCFLratio
      integer, pointer :: nCells, timestepNumber
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: cellMask, nEdgesOnCell
      real (kind=RKIND) :: waterDepth
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: TFocean, ismip6Runoff
      real (kind=RKIND), dimension(:), pointer :: TFoceanPrevious, ismip
      real (kind=RKIND), dimension(:), pointer :: TFoceanCurrent, ismip6
      real (kind=RKIND), dimension(:), allocatable :: submergedArea
      real (kind=RKIND) :: deltatForcing ! time between forcing updates
      type (MPAS_Time_Type), save :: forcingTime, forcingTimeOld
      character (len=StrKIND), pointer :: forcingTimeStamp
      character(len=StrKIND) :: forcingTimeOldStamp
      type (MPAS_stream_list_type), pointer :: stream_cursor
      logical :: streamFound ! used to throw an error if required stream
      real (kind=RKIND), pointer :: totalRatebasedCalvedVolume, totalRat

      call mpas_pool_get_config(liConfigs, 'config_ismip6_retreat_k', co
      call mpas_pool_get_config(liConfigs, 'config_sea_level', seaLevel)
      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_d

      if (config_ismip6_retreat_k .ge. 0.0) then
         call mpas_log_write('Error: config_ismip6_retreat_k should be n
         err = 1
      endif

      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'velocity', velocityPo
      ! get fields
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'forcingTimeStamp', forcingTime
      call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNumbe
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounded',
      call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvingV
      call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calvingCFLd
      call mpas_pool_get_array(geometryPool, 'dtCalvingCFLratio', dtCalv
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(velocityPool, 'xvelmean', xvelmean)
      call mpas_pool_get_array(velocityPool, 'yvelmean', yvelmean)
      call mpas_pool_get_array(geometryPool, 'ismip6_2dThermalForcing', 
      call mpas_pool_get_array(geometryPool, 'ismip6Runoff', ismip6Runof
      call mpas_pool_get_array(geometryPool, 'ismip6_2dThermalForcingPre
      call mpas_pool_get_array(geometryPool, 'ismip6RunoffPrevious', ism
      call mpas_pool_get_array(geometryPool, 'ismip6_2dThermalForcingCur
      call mpas_pool_get_array(geometryPool, 'ismip6RunoffCurrent', ismi
      call mpas_pool_get_array(geometryPool, 'totalRatebasedCalvedVolume
      call mpas_pool_get_array(geometryPool, 'totalRatebasedUncalvedVolu
      
      ! submergedArea used in runoff unit conversion 
      allocate(submergedArea(nCells+1))

      streamFound = .false. ! Changed to true if ismip6-gis stream is fo
      stream_cursor => domain % streamManager % streams % head
      do while (associated(stream_cursor))
         ! Input stream with forcings must be called 'ismip6-gis', or th
         if ( trim(stream_cursor % name) == 'ismip6-gis' .and. (stream_c
            streamFound = .true.
            if ( (timestepNumber == 0) .or. (config_do_restart .and. (ti
               ! On the first timestep of a cold start OR restart initia
               ! the previous forcing data on the first timestep.  This 
               ! initial time of a restart run, but that is a small cost
               ! cold starts and restarts behave the same.  The potentia

               ! Use forcing fields and time from most recent time in fi
               call mpas_get_time(stream_cursor%mostRecentAccessTime, da
               err = ior(err, err_tmp)

               TFoceanCurrent = TFocean
               ismip6RunoffCurrent = ismip6Runoff

               ! Force a read of this stream, and use the second most re
               call mpas_stream_mgr_read(domain % streamManager, streamI
                                when = forcingTimeStamp, whence = MPAS_S
               err = ior(err, err_tmp)

               call mpas_get_time(stream_cursor%mostRecentAccessTime, da
               err = ior(err, err_tmp)

               TFoceanPrevious = TFocean
               ismip6RunoffPrevious = ismip6Runoff

               call mpas_log_write("  * Forced a read of input stream 'i
                                         " from time: " // trim(forcingT

               call mpas_set_time(forcingTime, dateTimeString=forcingTim
               err = ior(err, err_tmp)
               call mpas_set_time(forcingTimeOld, dateTimeString=forcing
               err = ior(err, err_tmp)

               ! Do not overwrite forcing fields with values from previo
               ismip6Runoff = ismip6RunoffCurrent
               TFocean = TFoceanCurrent
            elseif (forcingTime < stream_cursor % mostRecentAccessTime) 
               TFoceanPrevious = TFoceanCurrent
               ismip6RunoffPrevious = ismip6RunoffCurrent
               TFoceanCurrent = TFocean
               ismip6RunoffCurrent = ismip6Runoff

               forcingTimeOld = forcingTime
               forcingTime = stream_cursor % mostRecentAccessTime
               call mpas_get_time(forcingTime, dateTimeString=forcingTim
               err = ior(err, err_tmp)
               call mpas_get_time(forcingTimeOld, dateTimeString=forcing
               err = ior(err, err_tmp)
               call mpas_log_write("  * ismip6 retreat forcings have bee
                                " forcingTime: " // trim(forcingTimeStam
                                "; forcingTimeOld: " // trim(forcingTime
            else
               call mpas_log_write(" * No new forcing times for ismip6 r
            endif
            exit ! We have processed the stream we wanted.
         endif
         stream_cursor => stream_cursor % next
      enddo ! end loop over stream_cursors

      ! check that the ismip6-gis stream was found
      if (.not. streamFound) then
         call mpas_log_write('Input stream ismip6-gis is required for co
                             'but was not found.', MPAS_LOG_ERR)
         err = 1
      endif
      ! Get submerged area of each cell to convert from kg m^{-2} s^{-1}
      ! TODO: ensure that this unit conversion is still appropriate when
      ! eventually use this subroutine with fields passed from the E3SM 
      ! rather than external ISMIP6 forcings.
      submergedArea(:) = 0.0_RKIND
      do iCell = 1, nCells
         if ( li_mask_is_dynamic_margin(cellMask(iCell)) .and. bedTopogr
            waterDepth = max(0.0_RKIND, seaLevel - bedTopography(iCell))
            do iNeighbor = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(iNeighbor, iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               ! sum up length of edges adjacent to open ocean or non-dy
               if ( (.not. li_mask_is_dynamic_ice(cellMask(jCell))) &
                       .and. (bedTopography(jCell) < seaLevel) ) then
                  submergedArea(iCell) = submergedArea(iCell) + dvEdge(i
               endif
            enddo
         endif
      enddo

      ! Get the time between forcings to calculate retreat rate.
      call mpas_get_timeInterval(forcingTime - forcingTimeOld, dt=deltat
      call mpas_log_write("ismip6 retreat deltatForcing = $r", realArgs 

      ! This if-statement is probably unnecessary, but this ensures ther
      ! if somehow deltatForcing = 0.0.
      if (forcingTime .ne. forcingTimeOld) then
         do iCell=1, nCells
            ! For now, hard-coding factor of 4.0 to roughly convert mean
            ! Factor of 1000.0 is freshwater density.
            ! TODO: ensure that this scaling factor is still appropriate
            ! eventually use this subroutine with fields passed from the
            ! rather than external ISMIP6 forcings.
            calvingVelocity(iCell) = max(-1.0_RKIND * config_ismip6_retr
                                         * ismip6Runoff(iCell) / 1000.0_
                                         ( (4.0_RKIND * submergedArea(iC
                                         * TFoceanPrevious(iCell) ) ) / 
                                         sqrt(xvelmean(iCell)**2.0_RKIND
         enddo
      else ! throw an error if the forcing times are the same
          call mpas_log_write("Forcings used in ismip6_retreat have the 
          err = 1
      endif

      ! Testing indicates this halo update is necessary before calling l
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'calvingVelocity')
      call mpas_timer_stop("halo updates")

      call mpas_log_write("calling li_apply_front_ablation_velocity from
      ! Convert calvingVelocity to calvingThickness
      call li_apply_front_ablation_velocity(meshPool, geometryPool,veloc
                                              calvingThickness, calvingV
                                              applyToFloating=.true., ap
                                              domain=domain, maxDt=calvi
                                              totalAblatedVolume=totalRa
                                              totalUnablatedVolume=total
                                              err=err_tmp)
      err = ior(err, err_tmp)
      call li_update_calving_thickness_grounded(cellMask, calvingThickne

      ! Update halos on calvingThickness before applying it.
      ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
      call mpas_timer_stop("halo updates")

      ! === apply calving ===
      thickness(:) = thickness(:) - calvingThickness(:)

      ! update mask
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t
      err = ior(err, err_tmp)

      deallocate(submergedArea)

   end subroutine ismip6_retreat
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine li_apply_front_ablation_velocity
!
!> \brief Convert a calving or melting velocity to an ice thickness remo
!> \author Matthew Hoffman and Trevor Hillebrand
!> \date   March 2020
!> \details This routine takes a calving or front melting velocity and c
!> thickness removal.  The basic idea is to multiply the calving velocit
!> by the edge length and height to get a volume flux.  However, the det
!> are complicated by the unstructured Voronoi mesh and the use of parti
!> non-dynamic floating grid cells.
!> The algorithm calculates the required calving volume flux based on ed
!> applies the volume removal to grid cells, converting that to a thickn
!> This process occurs in phases.
!>
!> The first phase handles non-dynamic floating cells. This is done by c
!> at the edges between those non-dynamic floating cells and the open oc
!> The calving velocity and ice thickness are copied from the upstream d
!> floating cells, because these quantities do not have valid values on 
!> After calculating the calving flux determined at each of these edges,
!> are looped over, and volume is marked for removal based on the calvin
!>
!> The final phase handles dynamic floating cells that are eligible for 
!> There are two ways this can happen - either they are adjacent to the 
!> non-dynamic cells present), or they are adjacent to non-dynamic float
!> entire volume removed by calving, but there still is calving demand r
!> The first case is handled easily by calculating calving flux on edges
!> and open ocean using the calving velocity and ice thickness of the dy
!> In the second case, "leftover" required calving flux is distributed f
!> has been completely "drained" to any edges between that non-dynamic c
!> This is done by weighting the flux to be distrbuted by the length of 
!> perpendicular to the calving flux.
!>
!> The location at which ablation is controlled by applyToGrounded, appl
!> which are set by the calling routine.
!> If applyToGrounded = .true., ablation is applied to grounded marine m
!> If applyToGroundingLine = .true., ablation is applied to grounding li
!> If there in dynamic floating ice, ablation is applied to the floating
!> otherwise it is applied to the last grounded cell.
!> If applyToFloating = .true., ablation is applied to dynamic floating 
!> The output of this routine is calvingThickness or faceMeltingThicknes
!> by the calling routine.

!> IMPORTANT: The calling routine may need to perform a halo update on c
!> before the call. Testing shows this is necessary for von Mises calvin
!> The calling routine should always perform a halo update on calving or
!-----------------------------------------------------------------------

   subroutine li_apply_front_ablation_velocity(meshPool, geometryPool, v
                   applyToGrounded, applyToFloating, applyToGroundingLin
                   totalAblatedVolume, totalUnablatedVolume, err)

      use ieee_arithmetic, only : ieee_is_nan

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer, intent(in) :: meshPool !< Input: M
      type (mpas_pool_type), pointer, intent(in) :: velocityPool !< Inpu
      logical, intent(in) :: applyToFloating, applyToGrounded, &
                             applyToGroundingLine
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain          !< Input: dom
      type (mpas_pool_type), pointer, intent(inout) :: geometryPool !< I
      real (kind=RKIND), dimension(:), intent(inout) :: ablationVelocity
      real (kind=RKIND), dimension(:), intent(out) :: ablationThickness
      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), optional :: maxDt
          !< Output: an approximation of the max allowable dt based on a
      real (kind=RKIND), optional :: CFLratio
          !< Output: the ratio of the actual timestep being applied to t
      real (kind=RKIND), optional :: totalAblatedVolume
          !< Output: the total ablated volume
      real (kind=RKIND), optional :: totalUnablatedVolume
          !< Output: the total unablated volume
      integer, intent(out) :: err !< Output: error flag

      integer, pointer :: nEdges, nEdgesSolve, nCells, nCellsSolve, maxE
      integer :: iEdge, iCell, jCell, kCell, iNeighbor, jNeighbor
      integer :: nEmptyNeighbors, nGroundedNeighbors, counter, nTwoCells
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: lowerSurface
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:), pointer :: cellMask, edgeMask
      integer, dimension(:), pointer :: frontAblationMask
      integer, dimension(:), pointer :: openOceanMask
      real (kind=RKIND), dimension(:), pointer :: calvingThickness, face
      real (kind=RKIND), pointer :: config_sea_level
      real (kind=RKIND), pointer :: config_calving_error_threshold
      logical, pointer :: config_distribute_unablatedVolumeDynCell
      real (kind=RKIND), dimension(:), pointer :: dvEdge, dcEdge
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: calvingVelocity, faceM
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:,:), pointer :: uReconstructX
      real (kind=RKIND), dimension(:,:), pointer :: uReconstructY
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      real (kind=RKIND), dimension(:), allocatable :: thicknessForAblati
      real (kind=RKIND), dimension(:), allocatable :: uvelForAblation, v
      integer, dimension(:), allocatable :: oneCellBackList, twoCellsBac
      real (kind=RKIND), dimension(:), pointer :: requiredAblationVolume
      real (kind=RKIND), dimension(:), pointer :: requiredAblationVolume
      real (kind=RKIND), dimension(:), pointer :: ablatedVolumeNonDynCel
      real (kind=RKIND), dimension(:), pointer :: unablatedVolumeNonDynC
      real (kind=RKIND), dimension(:), allocatable :: cellVolume
      real(kind=RKIND) :: ablationSubtotal1, ablationSubtotal2, ablation
      real(kind=RKIND) :: thkSum, ablationVelSum, uvelSum, vvelSum
      integer :: thkCount
      real(kind=RKIND) :: removeVolumeHere
      real(kind=RKIND) :: volumeAvailableToPass !< a temp. var. for acco
                          !< to be calved is 'leftover' after trying to 
                          !< neighboring dynamic cells
      real(kind=RKIND) :: ablateLengthCell, ablateLengthEdge
      real(kind=RKIND), dimension(6) :: localInfo, globalInfo
      real(kind=RKIND) :: edgeLengthScaling
      real(kind=RKIND), parameter :: ablationSmallThk = 1.0e-8_RKIND ! i
      real(kind=RKIND) :: minOfMaxAllowableDt
      integer :: err_tmp, nDynNeighbors

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_calving_error_thresho
      call mpas_pool_get_config(liConfigs, 'config_distribute_unablatedV

      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(velocityPool, 'uReconstructX', uReconstru
      call mpas_pool_get_array(velocityPool, 'uReconstructY', uReconstru
      call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvingV
      call mpas_pool_get_array(geometryPool, 'faceMeltSpeed', faceMeltSp
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurfac
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'faceMeltingThickness', fac
      call mpas_pool_get_array(geometryPool, 'unablatedVolumeNonDynCell'
      call mpas_pool_get_array(geometryPool, 'unablatedVolumeDynCell', u
      call mpas_pool_get_array(geometryPool, 'ablatedVolumeNonDynCell', 
      call mpas_pool_get_array(geometryPool, 'ablatedVolumeDynCell', abl
      call mpas_pool_get_array(geometryPool, 'frontAblationMask', frontA
      call mpas_pool_get_array(geometryPool, 'openOceanMask', openOceanM
      call mpas_pool_get_array(geometryPool, 'requiredAblationVolumeNonD
      call mpas_pool_get_array(geometryPool, 'requiredAblationVolumeDynE
      call mpas_pool_get_array(geometryPool, 'requiredAblationVolumeNonD
      call mpas_pool_get_array(geometryPool, 'requiredAblationVolumeDynC
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)


      ! Step 0: Define the frontAblationMask that will be used to determ
      ! This mask can be for 1. a floating calving front, 2. a grounded 
      ! 3. along the grounding line (whether or not there is floating ic
      ! The mask includes both the dynamic AND non-dynamic cells along t
      frontAblationMask(:) = 0

      ! Calculate open ocean mask for use below
      call find_open_ocean(domain, openOceanMask, err_tmp)
      err = ior(err, err_tmp)

      ! First identify the dynamic cells for each mask type.

      if ( applyToGrounded .or. applyToGroundingLine ) then
         do iCell = 1, nCells
         ! If applyToGrounded: Define marine marginal cells as those tha
         ! margin, (2) have at least one neighboring cell without ice, (
         ! grounded ice, and (4) have bed topography below sea level.
         ! OR is adjacent to an inactive floating margin cell
            if (li_mask_is_grounded_ice(cellMask(iCell)) &
               ! GL here means cell is grounded but has a neighbor that 
               ! Note that as of Oct 2022, this is no longer the general
               ! definition of the grounding line throughout the code.
               .and. bedTopography(iCell) < config_sea_level &
               .and. li_mask_is_dynamic_ice(cellMask(iCell)) ) then

               ! Check if neighboring cells contain ice and have bed top
               nEmptyNeighbors = 0
               do iEdge = 1, nEdgesOnCell(iCell)
                  iNeighbor = cellsOnCell(iEdge, iCell)
                  if ( (((thickness(iNeighbor) == 0.0_RKIND) .and. bedTo
                          .and. (openOceanMask(iNeighbor) == 1)) &
                     !< these previous conditions are open ocean
                     .or. &
                     !> these following conditions are inactive floating
                     ((li_mask_is_floating_ice(cellMask(iNeighbor)) &
                     .and. (openOceanMask(iNeighbor) == 1) &
                     .and. li_mask_is_margin(cellMask(iNeighbor)) &
                     .and. (.not. li_mask_is_dynamic_ice(cellMask(iNeigh
                     nEmptyNeighbors = nEmptyNeighbors + 1
                  endif
               enddo
               if (nEmptyNeighbors > 0) then
                  frontAblationMask(iCell) = 1
               endif ! nEmptyNeighbors
            endif ! cell is GL etc.
         enddo ! nCells loop
      endif ! applyToGrounded

      if ( applyToGroundingLine ) then
         ! If applyToGroundingLine: Define marine marginal cells as thos
         ! are at the margin (defined by li_mask_is_grounding_line) if n
         ! floating ice or are the first floating cell if there is float
         ! The case of no floating ice was handled above already, so onl
         ! GL locations with floating ice here.
         do iCell = 1,nCells
            if ( li_mask_is_grounding_line(cellMask(iCell)) ) then
               do iEdge = 1, nEdgesOnCell(iCell)
                  iNeighbor = cellsOnCell(iEdge, iCell)
                  if (li_mask_is_floating_ice(cellMask(iNeighbor)) .and.
                     frontAblationMask(iNeighbor) = 1
                  endif
               enddo
            endif
         enddo
      endif

      if ( applyToFloating ) then
         do iCell = 1,nCells
            ! If applyToFloating: marine marginal cells are dynamic floa
            if ( li_mask_is_floating_ice(cellMask(iCell)) .and. &
               li_mask_is_dynamic_margin(cellMask(iCell)) ) then
               do iEdge = 1, nEdgesOnCell(iCell)
                  iNeighbor = cellsOnCell(iEdge, iCell)
                  ! only mark this cell if it neighbors the open ocean (
                  if (openOceanMask(iNeighbor) == 1) then
                     frontAblationMask(iCell) = 1
                     exit ! no need to keep searching for neighbors
                  endif
               enddo
            endif
         enddo
      endif

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'frontAblationMask')
      call mpas_timer_stop("halo updates")

      ! Now extend the mask forward to include non-dynamic floating neig
      ! Use value 2 to indicate the non-dynamic cells
      do iCell = 1,nCells
         if (frontAblationMask(iCell) == 1) then
            do iEdge = 1, nEdgesOnCell(iCell)
               iNeighbor = cellsOnCell(iEdge, iCell)
               if ( li_mask_is_floating_ice(cellMask(iNeighbor)) .and. &
                  .not. li_mask_is_dynamic_ice(cellMask(iNeighbor)) ) th
                  frontAblationMask(iNeighbor) = 2 ! Use 2 for these non
               endif
            enddo
         endif
      enddo
      ! Make a second pass to include potentially 'stranded' nondynamic 
      do iCell = 1, nCells
         if (frontAblationMask(iCell) == 2) then
            ! Check if this non-dynamic masked cell has any non-dynamic,
            do iEdge = 1, nEdgesOnCell(iCell)
               iNeighbor = cellsOnCell(iEdge, iCell)
               if ((.not. li_mask_is_dynamic_ice(cellMask(iNeighbor))) .
                  .and. frontAblationMask(iNeighbor) == 0) then
                  frontAblationMask(iNeighbor) = 3 ! Use 3 for these ext
               endif
            enddo
         endif
      enddo

      ! Calculate an approximate ablation CFL limiting dt
      if (present(maxDt)) then
         minOfMaxAllowableDt = 1.0e16_RKIND ! Initialize to large number
         do iEdge = 1, nEdgesSolve
            if ((frontAblationMask(cellsOnEdge(1,iEdge)) > 0) .or. (fron
               minOfMaxAllowableDt = min(minOfMaxAllowableDt, &
                    0.5_RKIND * dcEdge(iEdge) / &
                    (max(ablationVelocity(cellsOnEdge(1,iEdge)), ablatio
            endif
         enddo
      endif

      ! Init fields for accounting
      ablationThickness(:) = 0.0_RKIND
      ablatedVolumeNonDynCell(:) = 0.0_RKIND
      ablatedVolumeDynCell(:) = 0.0_RKIND
      unablatedVolumeNonDynCell(:) = 0.0_RKIND
      unablatedVolumeDynCell(:) = 0.0_RKIND
      allocate(cellVolume(nCells+1))
      cellVolume(:) = areaCell(:) * thickness(:)
      requiredAblationVolumeNonDynEdge(:) = 0.0_RKIND
      requiredAblationVolumeNonDynCell(:) = 0.0_RKIND
      requiredAblationVolumeDynEdge(:) = 0.0_RKIND
      requiredAblationVolumeDynCell(:) = 0.0_RKIND
      allocate(thicknessForAblation(nCells+1))
      thicknessForAblation = thickness
      allocate(uvelForAblation(nCells+1))
      uvelForAblation(:) = uReconstructX(1,:)
      allocate(vvelForAblation(nCells+1))
      vvelForAblation(:) = uReconstructY(1,:)
      allocate(oneCellBackList(maxEdges+1))
      oneCellBackList(:) = 0
      allocate(twoCellsBackList((maxEdges+1)**2))
      twoCellsBackList(:) = 0

      ! 1. Calculate ablation rate for all non-dynamic cells by working 
      ablationSubtotal1 = 0.0_RKIND
      do iCell = 1, nCells
         if ((frontAblationMask(iCell)>0) .and. (.not. li_mask_is_dynami
            ! a1. Translate the calving front height based on dynamic ce
            ! find mean (or min?) of thickness in dynamic neighbors
            ablationVelSum = 0.0_RKIND
            thkSum = 0.0_RKIND
            uvelSum = 0.0_RKIND
            vvelSum = 0.0_RKIND
            thkCount = 0
            nGroundedNeighbors = 0
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if ( li_mask_is_dynamic_ice(cellMask(jCell)) .and. li_mas
                  thkSum = thkSum + thicknessForAblation(jCell)
                  uvelSum = uvelSum + uvelForAblation(jCell)
                  vvelSum = vvelSum + vvelforAblation(jCell)
                  ablationVelSum = ablationVelSum + ablationVelocity(jCe
                  thkCount = thkCount + 1
               else if ( li_mask_is_grounding_line(cellMask(jCell)) .or.
                  nGroundedNeighbors = nGroundedNeighbors + 1
               endif
            enddo

            ! if floating non-dynamic cell has *any* grounded neighbors,
            ! velocity from two cells back instead of the one-cell-back 
            ! Note the two-cell back averaging is independent of whether
            ! are floating are grounded.
            ! The method implemented here gives good results for Humbold
            ! but as of 3/16/21 it has not been tested at a realistic ca
            ! margins (e.g. an ice shelf in an embayment with grounded i
            ! behavior occurs in such a case in the future, an alternati
            ! Use 2-back values to populate 1-back locations that are gr
            ! the value at each primary cell location.  This would be a 
            ! and the corresponding 2-back values at grounded cells.
            if ( nGroundedNeighbors > 0 ) then
               thkSum = 0.0_RKIND
               uvelSum = 0.0_RKIND
               vvelSum = 0.0_RKIND
               ablationVelSum = 0.0_RKIND
               thkCount = 0
               nOneCellBack = 0
               oneCellBackList(:) = 0
               twoCellsBackList(:) = 0
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if ( li_mask_is_ice(cellMask(jCell)) ) then
                        nOneCellBack = nOneCellBack + 1
                        oneCellBackList(nOneCellBack) = jCell
                  endif
               enddo
               if ( nOneCellBack > 0 ) then
               ! loop over oneCellBackList and add neighbors
                  counter = 0
                  do iNeighbor = 1, nOneCellBack
                     jCell = oneCellBackList(iNeighbor)
                     ! create twoCellsBackList so we don't add one cell 
                     ! times
                     nTwoCellsBack = 0
                     do jNeighbor = 1, nEdgesOnCell(jCell)
                        kCell = cellsOnCell(jNeighbor, jCell)
                        if ( li_mask_is_dynamic_ice(cellMask(kCell)) .an
                           (.not. any(oneCellBackList==kCell) ) .and. &
                           (.not. any(twoCellsBackList==kCell) ) ) then
                             counter = counter+1
                             twoCellsBackList(counter) = kCell
                        endif
                     enddo
                     nTwoCellsBack = nTwoCellsBack + counter
                  enddo
                  ! loop through twoCellsBackList and average thickness 
                  ! velocities
                  do kCell = 1, nTwoCellsBack
                     thkSum = thkSum + thicknessForAblation(twoCellsBack
                     uvelSum = uvelSum + uvelForAblation(twoCellsBackLis
                     vvelSum = vvelSum + vvelforAblation(twoCellsBackLis
                     ablationVelSum = ablationVelSum + ablationVelocity(
                     thkCount = thkCount + 1
                  enddo
               endif
            endif
            if (thkCount == 0) then
               !call mpas_log_write("Found a stranded non-dynamic floati
               !cell: cell $i with thickness=$r m.", MPAS_LOG_WARN, &
               !   intArgs=(/iCell/), realArgs=(/thickness(iCell)/))
            else
               thicknessForAblation(iCell) = thkSum / real(thkCount, kin
               ablationVelocity(iCell) = ablationVelSum / real(thkCount,
               uvelForAblation(iCell) = uvelSum / real(thkCount, kind=RK
               vvelForAblation(iCell) = vvelSum / real(thkCount, kind=RK
            endif
         endif
      enddo


          ! a2.Set thicknessForAblation and ablationVelocity of stranded
          ! average of non-dynamic neighbors. Stranded non-dynamic cells
          ! identified as those with frontAblationMask == 3
      do iCell = 1, nCells
         if ( frontAblationMask(iCell) == 3 ) then
            ablationVelSum = 0.0_RKIND
            thkSum = 0.0_RKIND
            uvelSum = 0.0_RKIND
            vvelSum = 0.0_RKIND
            thkCount = 0
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if ( li_mask_is_floating_ice(cellMask(jCell)) &
                    .and. (.not. li_mask_is_dynamic_ice(cellMask(jCell))
                  thkSum = thkSum + thicknessForAblation(jCell)
                  uvelSum = uvelSum + uvelForAblation(jCell)
                  vvelSum = vvelSum + vvelForAblation(jCell)
                  ablationVelSum = ablationVelSum + ablationVelocity(jCe
                  thkCount = thkCount + 1
               endif
            enddo
            if (thkCount == 0) then
                !call mpas_log_write("Found a stranded non-dynamic float
               !   intArgs=(/iCell/), realArgs=(/thickness(iCell)/))
            else
                thicknessForAblation(iCell) = thkSum / real(thkCount, ki
                ablationVelocity(iCell) = ablationVelSum / real(thkCount
                uvelForAblation(iCell) = uvelSum / real(thkCount, kind=R
                vvelForAblation(iCell) = vvelSum / real(thkCount, kind=R
            endif
         endif
      enddo

            ! b. Translate the ablationVelocity and thickness from non-d
            !    to calculate the calving volume on those edges and this
      do iCell = 1, nCells
         if (frontAblationMask(iCell)>0 .and. (.not. li_mask_is_dynamic_

            do iNeighbor = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(iNeighbor, iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (li_mask_is_margin(edgeMask(iEdge)) .and. & !< edge is
                   .not. li_mask_is_ice(cellMask(jCell)) .and. bedTopogr
                   ) then
                  edgeLengthScaling = scale_edge_length(angleEdge(iEdge)
                  requiredAblationVolumeNonDynEdge(iEdge) = ablationVelo
                          edgeLengthScaling * dvEdge(iEdge) * thicknessF
                  requiredAblationVolumeNonDynCell(iCell) = requiredAbla
                          requiredAblationVolumeNonDynEdge(iEdge) ! Keep
               endif
            enddo

            ! c. Apply ablationThickness here
            removeVolumeHere = min(cellVolume(iCell), requiredAblationVo
            ablationThickness(iCell) = removeVolumeHere / areaCell(iCell
            ablatedVolumeNonDynCell(iCell) = removeVolumeHere
            unablatedVolumeNonDynCell(iCell) = requiredAblationVolumeNon
            if (bedTopography(iCell) >= config_sea_level) then
               unablatedVolumeNonDynCell(iCell) = 0.0_RKIND ! Ignore lef
            endif
            cellVolume(iCell) = cellVolume(iCell) - removeVolumeHere
            if (iCell <= nCellsSolve) ablationSubtotal1 = ablationSubtot
         endif
      enddo
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'unablatedVolumeNonDynCell
      call mpas_timer_stop("halo updates")
      !call mpas_log_write("Done calculating calving for nondynamic floa



      ! 2. Calculate calving for dynamic cells
      ablationSubtotal2 = 0.0_RKIND

      ! 2a1. for grounded dynamic margins, don't use the thickness there
      ! from previous time steps.  Instead copy forward the thickness fr
      do iCell = 1, nCells
         if (frontAblationMask(iCell)>0 .and. li_mask_is_margin(cellMask
                 li_mask_is_grounded_ice(cellMask(iCell))) then
            thkSum = 0.0_RKIND
            thkCount = 0
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (li_mask_is_dynamic_ice(cellMask(jCell)) .and. li_mask
                       .not. li_mask_is_margin(cellMask(jCell))) then
                  thkSum = thkSum + thicknessForAblation(jCell)
                  thkCount = thkCount + 1
               endif
            enddo
            if (thkCount == 0) then
               !call mpas_log_write("Found a stranded non-dynamic floati
               !   intArgs=(/iCell/), realArgs=(/thickness(iCell)/))
            else
               thicknessForAblation(iCell) = thkSum / real(thkCount, kin
            endif
         endif
      enddo

      ! a. Calculate calving on dynamic margin edges
      do iCell = 1, nCells
         if ( frontAblationMask(iCell)>0 .and. li_mask_is_dynamic_ice(ce
            .and. li_mask_is_margin(cellMask(iCell)) ) then             
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if ((.not. li_mask_is_ice(cellMask(jCell))) .and. (bedTop
                  iEdge = edgesOnCell(iNeighbor, iCell)
                  edgeLengthScaling = scale_edge_length(angleEdge(iEdge)
                  requiredAblationVolumeDynEdge(iEdge) = ablationVelocit
                          edgeLengthScaling * dvEdge(iEdge) * thicknessF
               endif
            enddo
         endif
      enddo
      ! b. copy ablation remaining in non-dynamic cells to dynamic edges
      ! Assume height and velocity are uniform, but edge length is not.
      do iCell = 1, nCells
         if ( (.not. li_mask_is_dynamic_ice(cellMask(iCell))) .and. &
                 unablatedVolumeNonDynCell(iCell) > 0.0_RKIND) then
            ! This is a non-dynamic location that still has calving to o

            !call mpas_log_write("Passing calving from non-dynamic cell 
            !        realArgs=(/unablatedVolumeNonDynCell(iCell)/), intA

            volumeAvailableToPass = unablatedVolumeNonDynCell(iCell)

            ! Find total length of interface with dynamic cells at this 
            ablateLengthCell = 0.0_RKIND
            do iNeighbor = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(iNeighbor, iCell)
               if (li_mask_is_dynamic_ice(edgeMask(iEdge))) then
                  edgeLengthScaling = scale_edge_length(angleEdge(iEdge)
                  ablateLengthEdge = edgeLengthScaling * dvEdge(iEdge)
                  ablateLengthCell = ablateLengthCell + ablateLengthEdge
               endif
            enddo

            ! Now that we know ablateLengthCell, pass along the required
            if ( ablateLengthCell > 0.0_RKIND ) then
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  iEdge = edgesOnCell(iNeighbor, iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if (li_mask_is_dynamic_ice(edgeMask(iEdge))) then
                     edgeLengthScaling = scale_edge_length(angleEdge(iEd
                     ablateLengthEdge = edgeLengthScaling * dvEdge(iEdge
                     if (requiredAblationVolumeDynEdge(iEdge) > 0.0_RKIN
                        call mpas_log_write("Unexpectedly found a dynami
                              "  There is a flaw in li_apply_front_ablat
                        err_tmp = 1
                        err = ior(err, err_tmp)
                     endif
                     requiredAblationVolumeDynEdge(iEdge) = ablateLength
                     unablatedVolumeNonDynCell(iCell) = unablatedVolumeN
                     !call mpas_log_write("   Passed calving $r from non
                     !   realArgs=(/requiredAblationVolumeDynEdge(iEdge)
                     if (bedTopography(jCell) >= config_sea_level) then
                        requiredAblationVolumeDynEdge(iEdge) = 0.0_RKIND
                     endif
                  endif
               enddo
            endif
         endif
      enddo
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'requiredAblationVolumeDyn
      call mpas_timer_stop("halo updates")

      ! c. Now apply ablation to each cell
      do iCell = 1, nCells
         if ((li_mask_is_dynamic_ice(cellMask(iCell))) .and. (bedTopogra
            ! Can loop over all dyn cells - only ones with calving on th
            ! Note, we ignore any leftover calving/melting if it would b
            do iNeighbor = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(iNeighbor, iCell)
               ! No need to check what type of edge this is - only requi
               requiredAblationVolumeDynCell(iCell) = requiredAblationVo
                          requiredAblationVolumeDynEdge(iEdge) ! Keep ru
            enddo
            ! c. Apply calving here
            removeVolumeHere = min(cellVolume(iCell), requiredAblationVo
            ablationThickness(iCell) = removeVolumeHere / areaCell(iCell
            ablatedVolumeDynCell(iCell) = removeVolumeHere
            unablatedVolumeDynCell(iCell) = requiredAblationVolumeDynCel
            cellVolume(iCell) = cellVolume(iCell) - removeVolumeHere
            if (iCell <= nCellsSolve) ablationSubtotal2 = ablationSubtot
         endif
      enddo

      ! Clean up to account for roundoff level errors that can occur
      do iCell = 1, nCells
         if (abs(ablationThickness(iCell) - thickness(iCell)) < ablation
            ablationThickness(iCell) = thickness(iCell)
         endif
      enddo

      if ( config_distribute_unablatedVolumeDynCell ) then
         ! 3. Distribute unablatedVolumeDynCell among neighboring cells.
         ! necesssary when a cell is fully depleted but still has not ab
         ! much ice as required by the ablation parameterization. This s
         ! result in large error for very high ablation rates, which sho
         ! prevented by limiting the timestep based on the ablation velo

         ! a. Calculate volume to be distributed evenly among neighborin
         do iCell = 1, nCells
            if ( (unablatedVolumeDynCell(iCell) > 0.0_RKIND) ) then
               nDynNeighbors = 0
               ! Count neighbors between which to evenly distribute
               ! unablatedVolumeDynCell
               do iEdge = 1, nEdgesOnCell(iCell)
                  iNeighbor = cellsOnCell(iEdge, iCell)
                  if ((li_mask_is_dynamic_ice(cellMask(iNeighbor))) .and
                       .and. ( cellVolume(iNeighbor) > (ablationSmallThk
                     nDynNeighbors = nDynNeighbors + 1
                  endif
               enddo
               if ( nDynNeighbors > 0 ) then
                  ! Now distribute unablatedVolumeDynCell between those 
                  do iEdge = 1, nEdgesOnCell(iCell)
                     iNeighbor = cellsOnCell(iEdge, iCell)
                     if ((li_mask_is_dynamic_ice(cellMask(iNeighbor))) .
                       .and. ( cellVolume(iNeighbor) > (ablationSmallThk
                        unablatedVolumeDynCell(iNeighbor) = unablatedVol
                                                                unablate
                     endif
                  enddo
                  ! This cell now has no more unablatedVolume
                  unablatedVolumeDynCell(iCell) = 0.0_RKIND
               endif
            endif
         enddo

         ! b. Apply ablation
         do iCell = 1, nCells
             if ((li_mask_is_dynamic_ice(cellMask(iCell))) .and. (bedTop
                  .and. ( cellVolume(iCell) > (ablationSmallThk * areaCe
                  .and. (unablatedVolumeDynCell(iCell) > 0.0_RKIND) ) th
                  removeVolumeHere = min(cellVolume(iCell), unablatedVol
                  ablationThickness(iCell) = ablationThickness(iCell) + 
                  ablatedVolumeDynCell(iCell) = ablatedVolumeDynCell(iCe
                  unablatedVolumeDynCell(iCell) = unablatedVolumeDynCell
                  cellVolume(iCell) = cellVolume(iCell) - removeVolumeHe
                  ! For debugging it may be helpful to add a separate me
                  ! this step.
                  if (iCell <= nCellsSolve) ablationSubtotal2 = ablation
              endif
         enddo
         !call mpas_log_write("Done calculating ablation for dynamic flo

         ! c. Clean up to account for roundoff level errors that can occ
         do iCell = 1, nCells
            if (abs(ablationThickness(iCell) - thickness(iCell)) < ablat
               ablationThickness(iCell) = thickness(iCell)
            endif
         enddo
      endif ! config_distribute_unablatedVolumeDynCell

      ! 4. Clean up after applying ablation velocity from parameterizati
      ! a. Zap any stranded ice.  This only needs to be considered for f
      ablationSubtotal3 = 0.0_RKIND
      if ( applyToFloating ) then
         ! Only do this cleanup step if ablation is being applied to flo
         do iCell = 1, nCells
            if (li_mask_is_floating_ice(cellMask(iCell)) .and. (.not. li
               thkCount = 0
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  if (li_mask_is_dynamic_ice(cellMask(jCell))) then
                     thkCount = thkCount + 1
                  endif
               enddo
               if (thkCount == 0) then
                  ablationThickness(iCell) = thickness(iCell)
                  if (iCell <= nCellsSolve) ablationSubtotal3 = ablation
               endif
            endif
            if (ieee_is_nan(calvingThickness(iCell))) then
               call mpas_log_write("NaN detected in calvingThickness at 
               err_tmp = 1
               err = ior(err, err_tmp)
            endif
         enddo
      endif

      ! b. Clean up to account for roundoff level errors that can occur
      do iCell = 1, nCells
         if (abs(ablationThickness(iCell) - thickness(iCell)) < ablation
            ablationThickness(iCell) = thickness(iCell)
         endif
      enddo

      ! Clean up to unablated volume arrays before checking for errors
      do iCell = 1, nCells
         ! Eliminate leftover potental calving from cells above sea leve
         if (bedTopography(iCell) >= config_sea_level) then
            unablatedVolumeNonDynCell(iCell) = 0.0_RKIND
            unablatedVolumeDynCell(iCell) = 0.0_RKIND
         endif
         ! Clean up round off.  Because this is volume, threshold can be
         if (unablatedVolumeNonDynCell(iCell) < (ablationSmallThk * area
            unablatedVolumeNonDynCell(iCell) = 0.0_RKIND
         endif
         if (unablatedVolumeDynCell(iCell) < (ablationSmallThk * areaCel
            unablatedVolumeDynCell(iCell) = 0.0_RKIND
         endif
      enddo

      ! End of routine accounting/reporting
      localInfo(1) = ablationSubtotal1
      localInfo(2) = ablationSubtotal2
      localInfo(3) = ablationSubtotal3
      localInfo(4) = sum(ablationThickness(1:nCellsSolve) * areaCell(1:n
      localInfo(5) = sum(unablatedVolumeNonDynCell(1:nCellsSolve))
      localInfo(6) = sum(unablatedVolumeDynCell(1:nCellsSolve))
      ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
      call mpas_dmpar_sum_real_array(domain % dminfo, 6, localInfo, glob
      if (present(maxDt)) then
         ! Do this global reduce at the same time as the previous for ef
         call mpas_dmpar_min_real(domain % dminfo, minOfMaxAllowableDt, 
         if (present(CFLratio)) then
            CFLratio = deltat / maxDt
            if (CFLratio > 1.0_RKIND) then
               call mpas_log_write("Ratio of dt to calving CFL dt exceed
            endif
         endif
      endif
      call mpas_log_write("== Ablation complete. Total calved           
      call mpas_log_write("==                   Ablated from non-dynamic
      call mpas_log_write("==                   Ablated from dynamic cel
      call mpas_log_write("==                   Stranded floating cells 
      call mpas_log_write("== Unablated volumes: Non-dynamic cells=$r; D
      if (((globalInfo(5) + globalInfo(6)) / (globalInfo(4) + 1.0e-30_RK
          (globalInfo(4) > 1000.0_RKIND**2)) then ! Include some small a
         call mpas_log_write("Failed to ablate $r m^3. ($r% of total abl
                 realArgs=(/globalInfo(5) + globalInfo(6), &
                 100.0_RKIND * (globalInfo(5) + globalInfo(6)) / (global
      endif
      if (((globalInfo(5) + globalInfo(6)) / (globalInfo(4) + 1.0e-30_RK
          (globalInfo(4) > 1000.0_RKIND**2)) then ! Include some small a
         call mpas_log_write("Failed to ablate an amount greater than $r
                 "Try reducing time step or li_apply_front_ablation_velo
                 MPAS_LOG_ERR, realArgs=(/config_calving_error_threshold
         err_tmp = 1
         err = ior(err, err_tmp)
      endif
      if (globalInfo(3) / (globalInfo(4) + 1.0e-30_RKIND) > 0.01_RKIND) 
         ! If stranded ice deletion results in more than a small amount 
         ! be accurate.  If this error gets triggered, either try using 
         call mpas_log_write("Deleting stranded floating cells accounts 
                 "  Try using a smaller timestep or li_apply_front_ablat
         err_tmp = 1
         err = ior(err, err_tmp)
      endif

      if (present(totalAblatedVolume)) then
         totalAblatedVolume = globalInfo(4)
      endif
      if (present(totalUnablatedVolume)) then
         totalUnablatedVolume = globalInfo(5) + globalInfo(6)
      endif

      deallocate(cellVolume)
      deallocate(thicknessForAblation)
      deallocate(uvelForAblation)
      deallocate(vvelForAblation)
      deallocate(oneCellBackList)
      deallocate(twoCellsBackList)
      call mpas_log_write("Finished with li_apply_front_ablation_velocit

    end subroutine li_apply_front_ablation_velocity


    ! Helper function for subroutine li_apply_front_ablation_velocity
    ! Calculates the amount to scale an edge length based on the orienta
    function scale_edge_length(angleEdgeHere, u, v)
       real(kind=RKIND), intent(in) :: angleEdgeHere
       real(kind=RKIND), intent(in) :: u
       real(kind=RKIND), intent(in) :: v
       real(kind=RKIND) :: scale_edge_length

       real(kind=RKIND) :: mag

       mag = sqrt(u**2 + v**2)
       if (mag == 0.0_RKIND) mag = 1.0_RKIND
       scale_edge_length =  abs(u/mag * cos(angleEdgeHere) + v/mag * sin
       !scale_edge_length = abs(cos(angleEdgeHere - atan2(v, u)))
    end function scale_edge_length


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine find_open_ocean
!
!> \brief Generate a mask of open ocean (i.e. ignore 'holes' in ice shel
!-----------------------------------------------------------------------
   subroutine find_open_ocean(domain, openOceanMask, err)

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
      integer, dimension(:), intent(out) :: openOceanMask
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, scratchP
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell
      type (field1dInteger), pointer :: seedMaskField, growMaskField
      integer, dimension(:), pointer :: seedMask, growMask, cellMask
      real (kind=RKIND), dimension(:), pointer :: bedTopography, thickne
      real (kind=RKIND), pointer :: config_sea_level
      integer, pointer :: nCells
      integer :: iCell, iNeighbor, jCell

      err = 0

      block => domain % blocklist

      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField)
      call mpas_allocate_scratch_field(seedMaskField, single_block_in = 
      seedMask => seedMaskField % array
      call mpas_pool_get_field(scratchPool, 'growMask', growMaskField)
      call mpas_allocate_scratch_field(growMaskField, single_block_in = 
      growMask => growMaskField % array

      seedMask(:) = 0
      growMask(:) = 0
      do iCell = 1, nCells
         if ((bedTopography(iCell) < config_sea_level) .and. ( .not. li_
            growMask(iCell) = 1  ! includes floating non-dynamic cells
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (jCell == nCells + 1) then
                  seedMask(iCell) = 1  ! this is the seed locations - op
                  exit
               endif
            enddo
         endif
      enddo

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'seedMask')
      call mpas_timer_stop("halo updates")

      call li_flood_fill(domain)
      openOceanMask = seedMask

      call mpas_deallocate_scratch_field(seedMaskField, single_block_in=
      call mpas_deallocate_scratch_field(growMaskField, single_block_in=
   end subroutine find_open_ocean


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine damagecalving
!
!> \brief Calve ice from the calving front based on the Bassis-Ma (2015)
!> We can use two options: "calving_rate" or "threshold".
!> If we use "calving_rate", the calving front retreats by removing ice 
!> where k is a calving parameter. If we use "threshold", the ice at the
!> gone if the damage is above the threshold.
!> \author Tong Zhang
!> \date   May. 2019
!> \details Connect calving with the damage model
!> Bassis, Jeremy N., and Y. Ma. "Evolution of basal crevasses links ice
!> Earth and Planetary Science Letters 409 (2015): 203-211.

!-----------------------------------------------------------------------
   subroutine damage_calving(domain, err)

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
      logical, pointer :: config_print_calving_info
      real (kind=RKIND), pointer :: config_sea_level
      real(kind=RKIND), pointer :: config_calving_thickness
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: calvingThickness
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingVelocity
      real (kind=RKIND), pointer :: calvingCFLdt
      real (kind=RKIND), pointer :: dtCalvingCFLratio
      real (kind=RKIND), dimension(:), pointer :: eMax, eMin
      real (kind=RKIND), dimension(:), pointer :: damage
      integer, dimension(:), pointer :: calvingFrontMask
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:,:), pointer :: edgesOnCell
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor
      real(kind=RKIND) :: cellCalvingFrontLength, cellCalvingFrontHeight
      integer :: err_tmp
      logical :: dynamicNeighbor
      real(kind=RKIND), pointer :: config_damagecalvingParameter
      real(kind=RKIND) :: calvingSubtotal
      character (len=StrKIND), pointer :: config_damage_calving_method
      real(kind=RKIND), pointer :: config_damage_calving_threshold
      character (len=StrKIND), pointer :: config_damage_calving_threshol
      real (kind=RKIND), dimension(:), pointer :: damageCalvingThreshold
      real (kind=RKIND), pointer :: totalRatebasedCalvedVolume, totalRat

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_calving_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_damagecalvingParamete
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh

      if (trim(config_damage_calving_method) /= 'calving_rate' .and. &
          trim(config_damage_calving_method) /= 'threshold') then
         call mpas_log_write("config_damage_calving_method must be 'thre
         err = 1
         return
      endif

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
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'damage', damage)
         call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvi
         call mpas_pool_get_array(geometryPool, 'calvingFrontMask', calv
         call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calvingC
         call mpas_pool_get_array(geometryPool, 'dtCalvingCFLratio', dtC
         call mpas_pool_get_array(geometryPool, 'totalRatebasedCalvedVol
         call mpas_pool_get_array(geometryPool, 'totalRatebasedUncalvedV
         call mpas_pool_get_array(geometryPool, 'damageCalvingThreshold'

         ! Initialize damageCalvingThreshold based on source
         if (trim(config_damage_calving_threshold_source) == "scalar") t
            ! Populate damageCalvingThreshold with scalar value
            damageCalvingThreshold(:) = config_damage_calving_threshold
         elseif (trim(config_damage_calving_threshold_source) == "data")
            ! Use values from input file - already loaded
         else
            call mpas_log_write("config_damage_calving_threshold_source 
            err = 1
            return
         endif

         call calculate_calving_front_mask(meshPool, geometryPool, calvi

         if (trim(config_damage_calving_method) == 'calving_rate') then
             ! Validate threshold values for calving_rate
             if (minval(damageCalvingThreshold(1:nCells)) < 0.0_RKIND .o
                 maxval(damageCalvingThreshold(1:nCells)) >= 1.0_RKIND) 
                call mpas_log_write("Invalid value of damageCalvingThres
                        "Valid values are in the range [0,1). Min value 
                        realArgs=(/minval(damageCalvingThreshold(1:nCell
                                   maxval(damageCalvingThreshold(1:nCell
                err = 1
                return
             endif
             ! Calculate the front retreat rate (m/s) using damageCalvin
             calvingVelocity(:) = config_damagecalvingParameter * &
                max(0.0_RKIND, (damage(:) - damageCalvingThreshold(:)) /
                * real(li_mask_is_floating_ice_int(cellMask(:)), kind=RK
             call li_apply_front_ablation_velocity(meshPool, geometryPoo
                                              applyToGrounded=.false., a
                                              domain=domain, maxDt=calvi
                                              totalAblatedVolume=totalRa
                                              totalUnablatedVolume=total
                                              err=err_tmp)
             err = ior(err, err_tmp)
             call li_update_calving_thickness_grounded(cellMask, calving
         elseif (trim(config_damage_calving_method) == 'threshold') then
             call apply_calving_damage_threshold(meshPool, geometryPool,
             err = ior(err, err_tmp)
         else
             call mpas_log_write("Unknown value for config_damage_calvin
         endif

         ! === apply calving ===
         thickness(:) = thickness(:) - calvingThickness(:)

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! Now also remove thin floating, dynamic ice (based on chosen t
         ! This criteria below only remove too-thin ice at the new calvi
         ! meaning just one 'row' of cells per timestep.  This could be 
         ! removing ice backward until all connected too-thin ice has be
         ! Tests of the current implementation show reasonable behavior.
         do iCell = 1, nCells
            if (calvingFrontMask(iCell) == 1 .and. thickness(iCell) < co
               calvingThickness(iCell) = calvingThickness(iCell) + thick
               call li_update_calving_thickness_grounded(cellMask(iCell)
                                                          calvingThickne
               thickness(iCell) = 0.0_RKIND
            endif
         enddo

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! remove abandoned floating ice (i.e. icebergs) and add it to t
         ! Defined as: floating ice (dynamic or non-dynamic) that is not
         ! This won't necessarily find all abandoned ice, but in practic
         calvingSubtotal = 0.0_RKIND
         do iCell = 1, nCells
           if (li_mask_is_floating_ice(cellMask(iCell))) then
              ! check neighbors for dynamic ice (floating or grounded)
              dynamicNeighbor = .false.
              do iNeighbor = 1, nEdgesOnCell(iCell)
                 jCell = cellsOnCell(iNeighbor, iCell)
                 if (li_mask_is_dynamic_ice(cellMask(jCell))) dynamicNei
              enddo
              if (.not. dynamicNeighbor) then  ! calve this ice
                 calvingThickness(iCell) = calvingThickness(iCell) + thi
                 call li_update_calving_thickness_grounded(cellMask(iCel
                                                            calvingThick
                 thickness(iCell) = 0.0_RKIND
                 calvingSubtotal = calvingSubtotal + calvingThickness(iC
              endif
           endif
         enddo
         ! TODO: global reduce & reporting on amount of calving generate

         block => block % next

      enddo

   end subroutine damage_calving

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine li_calculate_damage
!
!> \author Tong Zhang
!> \date   May. 2019
!> \details calulate the damage tracer for floating ice shelves (damage 
!> Bassis, Jeremy N., and Y. Ma. "Evolution of basal crevasses links ice
!> Earth and Planetary Science Letters 409 (2015): 203-211.

!-----------------------------------------------------------------------

   subroutine li_calculate_damage(domain, err)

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
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: scratchPool

      real(kind=RKIND), pointer :: config_damage_preserve_threshold
      character (len=StrKIND), pointer :: config_damage_gl_setting
      real(kind=RKIND), pointer :: config_default_flowParamA
      real(kind=RKIND), pointer :: config_flowLawExponent
      logical, pointer :: config_print_calving_info

      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: eMax
      real (kind=RKIND), dimension(:), pointer :: tauMax, tauMin
      real (kind=RKIND), dimension(:), pointer :: floatingBasalMassBal
      real (kind=RKIND), dimension(:), pointer :: damage
      real (kind=RKIND), dimension(:), pointer :: ddamagedt
      real (kind=RKIND), dimension(:), pointer :: s0, nstar
      real (kind=RKIND), dimension(:), pointer :: damageSource
      real (kind=RKIND), dimension(:), pointer :: damageNye
      real (kind=RKIND), dimension(:), pointer :: damageMax
      real (kind=RKIND), pointer ::  &
           config_ice_density,            & ! ice density
           config_ocean_density             ! ocean density

      real (kind=RKIND), dimension(:), pointer :: principalStrainRateRat

      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltat !< time step (s)
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor, n_damage_downstream
      real(kind=RKIND) :: damage_downstream
      real(kind=RKIND), parameter :: eps = 1.0e-10_RKIND  ! small thresh
      real(kind=RKIND), dimension(:,:), pointer :: uReconstructX, uRecon
      real(kind=RKIND), dimension(6) :: localMinInfo, localMaxInfo, glob

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', con
      call mpas_pool_get_config(liConfigs, 'config_print_calving_info', 
      call mpas_pool_get_config(liConfigs, 'config_damage_preserve_thres
      call mpas_pool_get_config(liConfigs, 'config_damage_gl_setting', c
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! get fields
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'damage', damage)
         call mpas_pool_get_array(geometryPool, 'ddamagedt', ddamagedt)
         call mpas_pool_get_array(geometryPool, 's0', s0)
         call mpas_pool_get_array(geometryPool, 'nstar', nstar)
         call mpas_pool_get_array(geometryPool, 'damageSource', damageSo
         call mpas_pool_get_array(geometryPool, 'damageNye', damageNye)
         call mpas_pool_get_array(geometryPool, 'damageMax', damageMax)
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', 

         call mpas_pool_get_array(velocityPool, 'eMax', eMax)
         call mpas_pool_get_array(velocityPool, 'tauMax', tauMax)
         call mpas_pool_get_array(velocityPool, 'tauMin', tauMin)
         call mpas_pool_get_array(velocityPool, 'principalStrainRateRati

         where ( thickness <= eps .or. abs(tauMax) <= eps )
             principalStrainRateRatio = 0.0_RKIND
             s0 = 0.0_RKIND
             nstar = 0.0_RKIND
         elsewhere
             ! Compute the hydrostatic to tensile stress ratio (equation
             ! In Bassis & Ma this is beta, defined as ratio of principa
             ! deviatoric stresses, which is equivalent.
             principalStrainRateRatio = tauMin / tauMax

             s0 = &
             config_ice_density*(config_ocean_density-config_ice_density

             ! Compute the effective flow law exponent (equation 11 from
             nstar(:) = 4.0_RKIND * config_flowLawExponent * &
                     (1.0_RKIND + principalStrainRateRatio(:) + principa
                     (4.0_RKIND * (1.0_RKIND + principalStrainRateRatio(
                      3.0_RKIND * (config_flowLawExponent - 1.0_RKIND )*
         endwhere


         do iCell = 1, nCells
         if (thickness(iCell) <= eps) then
             damageSource(iCell) = 0.0_RKIND
         else
             damageSource(iCell) = nstar(iCell) * (1.0_RKIND - s0(iCell)
                     / config_ice_density / thickness(iCell)
             ! RHS of equation 26 from Bassis and Ma (2015, EPSL, 409, C
             ! mdot / rho_i / H, differs from the mdot/H in the paper be
             ! back to the right units (1/sec) you need to multiply by a
         endif
         enddo

         !! Commented out lines immediately below here are for use with 
         !ddamagedt(:) = damageSource(:)*damage(:) - 0.44/2.0 * (uRecons
         ! exp(-uReconstructX(1,:)*seconds/1000.0) + damageSource(:) * (
         !ddamagedt(:) = damageSource(:)*damage(:) - 0.44/2.0 * (uRecons
         !    damageSource(:) * (1+exp(-uReconstructX(1,:)*seconds/1000.

         ddamagedt(:) = damageSource(:) * damage(:)

         damage(:) = damage(:) + ddamagedt(:) * deltat

         do iCell = 1, nCells
             if (thickness(iCell) <= eps) then
                 damageNye(iCell) = 0.0_RKIND
             else
                 damageNye(iCell) = (2.0_RKIND + principalStrainRateRati
                         (gravity * (config_ocean_density - config_ice_d
             endif
         enddo

         do iCell = 1, nCells
            if (damage(iCell) > config_damage_preserve_threshold) then
                damageMax(iCell) = damage(iCell)
            end if
         end do
         ! save the damageMax value for restoring later if that option i

         do iCell = 1, nCells
            if (damage(iCell) < 0.0_RKIND) then
                damage(iCell) = 0.0_RKIND
            end if
            if (damage(iCell) < damageNye(iCell)) then
                damage(iCell) = damageNye(iCell)
            end if
            if (damage(iCell) > 1.0_RKIND) then
                damage(iCell) = 1.0_RKIND
            end if
         end do
         ! damage is always larger than the Nye value for initialization

         do iCell = 1, nCells
            if ((li_mask_is_grounded_ice(cellMask(iCell))) .or. (thickne
                damage(iCell) = 0.0_RKIND
            end if
         end do
         ! the damage of grounded ice is kept as 0, as the strain rate c

        ! Options for initializing damage where ice goes afloat:
        if (trim(config_damage_gl_setting) == 'extrapolate') then
           ! set the damage for a cell at the GL to the average damage v
           do iCell = 1, nCells
              if (li_mask_is_grounding_line(cellMask(iCell))) then

                  damage_downstream = 0.0_RKIND
                  n_damage_downstream = 0
                  do iNeighbor = 1, nEdgesOnCell(iCell)
                      jCell = cellsOnCell(iNeighbor, iCell)
                      if (li_mask_is_floating_ice(cellMask(jCell))) then

                          damage_downstream = damage_downstream + damage
                          n_damage_downstream =  n_damage_downstream + 1
                      end if
                  end do

                  if (n_damage_downstream == 0) then
                      damage(iCell) = 0.0_RKIND
                  else
                      damage(iCell) = damage_downstream / n_damage_downs
                  end if

              end if
           end do
        elseif (trim(config_damage_gl_setting) == "nye") then
            ! set the damage at the first floating cells to the Nye valu
            do iCell = 1, nCells
                if (li_mask_is_grounding_line(cellMask(iCell))) then
                    do iNeighbor = 1, nEdgesOnCell(iCell)
                        jCell = cellsOnCell(iNeighbor, iCell)
                        if (li_mask_is_floating_ice(cellMask(jCell))) th
                            damage(jCell) = damageNye(jCell)
                        end if
                    end do
                end if
            end do
        else
            call mpas_log_write("Unknown value specified for config_dama
            err = ior(err, 1)
        endif

        if (config_print_calving_info) then
           ! End of routine accounting/reporting
           localMinInfo(1) = minval(damageSource)
           localMaxInfo(1) = maxval(damageSource)
           localMinInfo(2) = minval(s0)
           localMaxInfo(2) = maxval(s0)
           localMinInfo(3) = minval(nstar)
           localMaxInfo(3) = maxval(nstar)
           localMinInfo(4) = minval(principalStrainRateRatio)
           localMaxInfo(4) = maxval(principalStrainRateRatio)
           localMinInfo(5) = minval(tauMax)
           localMaxInfo(5) = maxval(tauMax)
           localMinInfo(6) = minval(damage)
           localMaxInfo(6) = maxval(damage)
           ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
           call mpas_dmpar_min_real_array(domain % dminfo, 6, localMinIn
           call mpas_dmpar_max_real_array(domain % dminfo, 6, localMaxIn

           call mpas_log_write("damageSource value range: Min=$r, Max=$r
                        realArgs=(/globalMinInfo(1), globalMaxInfo(1)/))
           call mpas_log_write("s0 value range: Min=$r, Max=$r", &
                        realArgs=(/globalMinInfo(2), globalMaxInfo(2)/))
           call mpas_log_write("nstar value range: Min=$r, Max=$r", &
                        realArgs=(/globalMinInfo(3), globalMaxInfo(3)/))
           call mpas_log_write("principalStrainRateRatio value range: Mi
                        realArgs=(/globalMinInfo(4), globalMaxInfo(4)/))
           call mpas_log_write("tauMax value range: Min=$r, Max=$r", &
                        realArgs=(/globalMinInfo(5), globalMaxInfo(5)/))
           call mpas_log_write("damage value range: Min=$r, Max=$r", &
                        realArgs=(/globalMinInfo(6), globalMaxInfo(6)/))
        end if
        ! temporary message output in the log file


         block => block % next

      enddo

   end subroutine li_calculate_damage

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine li_finalize_damage_after_advection
!
!> \author Tong Zhang
!> \date   Oct. 2019
!> \details This routine finalizes the damage calculation after advectio
!>          using an extrapolation method or an Nye method.
!>          2) preserve the damage to the original value before advectio
!>          (config_damage_preserve_threshold). For example, if config_d
!>          then the localtions with damage > 0.5 on the ice shelf will 
!>          Thus, if we turn on this function, we do not allow the damag
!>           3) coupling rheology to damage if the option config_damage_
!-----------------------------------------------------------------------

   subroutine li_finalize_damage_after_advection(domain, err)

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
      real(kind=RKIND), pointer :: config_damage_stiffness_min
      logical, pointer :: config_damage_rheology_coupling
      logical, pointer :: config_preserve_damage
      logical, pointer :: config_print_calving_info
      character (len=StrKIND), pointer :: config_damage_gl_setting
      real (kind=RKIND), dimension(:), pointer :: damage
      real (kind=RKIND), dimension(:), pointer :: damageMax
      real (kind=RKIND), dimension(:), pointer :: damageNye
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor


      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, pointer :: nCells
      integer :: iCell, jCell, iNeighbor, n_damage_downstream
      real(kind=RKIND) :: damage_downstream
      integer :: err_tmp

      err = 0


      call mpas_pool_get_config(liConfigs, 'config_damage_stiffness_min'
      call mpas_pool_get_config(liConfigs, 'config_damage_rheology_coupl
      call mpas_pool_get_config(liConfigs, 'config_damage_gl_setting', c
      call mpas_pool_get_config(liConfigs, 'config_preserve_damage', con

      ! block loop
      block => domain % blocklist
      do while (associated(block))

         ! get pools
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         ! get fields
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'damage', damage)
         call mpas_pool_get_array(geometryPool, 'damageMax', damageMax)
         call mpas_pool_get_array(geometryPool, 'damageNye', damageNye)
         call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiff

         ! Note: In order to preserve accuracy of time integration,
         ! we do not update masks before finalizing damage.

         if (config_preserve_damage) then
             do iCell = 1, nCells
                if (damage(iCell) < damageMax(iCell)) then
                    damage(iCell) = damageMax(iCell)
                end if
             end do
         endif
         ! put the damageMax value back to preserve the damage value (no

         where (damage < 0.0_RKIND)
             damage = 0.0_RKIND
         end where

         where (damage > 1.0_RKIND)
             damage = 1.0_RKIND
         end where


         do iCell = 1, nCells
            if (li_mask_is_grounded_ice(cellMask(iCell)) .or. .not. li_m
                damage(iCell) = 0.0_RKIND
            end if
         end do

         if (trim(config_damage_gl_setting) == 'extrapolate') then
             do iCell = 1, nCells
                if (li_mask_is_grounding_line(cellMask(iCell))) then
                    damage_downstream = 0.0_RKIND
                    n_damage_downstream = 0
                    do iNeighbor = 1, nEdgesOnCell(iCell)
                        jCell = cellsOnCell(iNeighbor, iCell)
                        if (li_mask_is_floating_ice(cellMask(jCell))) th

                            damage_downstream = damage_downstream + dama
                            n_damage_downstream =  n_damage_downstream +
                        end if
                    end do

                    damage(iCell) = damage_downstream

                    if (n_damage_downstream == 0) then
                        damage(iCell) = 0.0_RKIND
                    else
                        damage(iCell) = damage_downstream / n_damage_dow
                    end if

                end if
            end do
            !set the damage at GL to the mean damage value for its neigh

        elseif (trim(config_damage_gl_setting) == 'nye') then
             do iCell = 1, nCells
                if (li_mask_is_grounding_line(cellMask(iCell))) then
                    do iNeighbor = 1, nEdgesOnCell(iCell)
                        jCell = cellsOnCell(iNeighbor, iCell)
                        if (li_mask_is_floating_ice(cellMask(jCell))) th
                            damage(jCell) = damageNye(jCell)
                        end if
                    end do
                end if
            end do
            ! always set the damage at the first floating cells to the N
        endif

        ! Limit range of values again after doing extrapolation
        where (damage < 0.0_RKIND)
            damage = 0.0_RKIND
        end where

        where (damage > 1.0_RKIND)
            damage = 1.0_RKIND
        end where

        if (config_damage_rheology_coupling) then
            do iCell = 1, nCells
                if (li_mask_is_floating_ice(cellMask(iCell))) then
                    stiffnessFactor(iCell) = 1.0_RKIND - damage(iCell)
                    if (stiffnessFactor(iCell) < config_damage_stiffness
                        stiffnessFactor(iCell) = config_damage_stiffness
                    end if
                end if
            end do
        end if


        block => block % next

      enddo

   end subroutine li_finalize_damage_after_advection

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine crevasse_depth_calving
!
!> \brief Calculate calving front position using a crevasse depth criter
!> \author Trevor Hillebrand
!> \date   Jan. 2025
!> \details This routine calculates a calving front position following t
!> crevasse depth model of Nick et al. (2010)
!> 
!-----------------------------------------------------------------------
   subroutine crevasse_depth_calving(domain, err)
      use li_diagnostic_vars
      use li_constants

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
      type (mpas_pool_type), pointer :: meshPool, geometryPool, &
                                        velocityPool, scratchPool, &
                                        thermalPool
      character (len=StrKIND), pointer :: config_flowParamA_calculation,
                                          config_crevasse_water_depth_so
      character (len=StrKIND), pointer :: config_damage_calving_method
      logical, pointer :: config_calculate_damage
      integer :: iCell, err_tmp
      integer, pointer :: nCells
      real (kind=RKIND), pointer :: config_ice_density, config_ocean_den
      real (kind=RKIND), dimension(:,:), pointer :: flowParamA, &
                                                    temperature, &
                                                    layerThickness
      real (kind=RKIND), dimension(:), pointer :: thickness, &
                                                  surfaceCrevasseDepth, 
                                                  crevasseWaterDepth, &
                                                  basalCrevasseDepth, &
                                                  eMin, eMax, damage, &
                                                  bedTopography, &
                                                  calvingThickness, &
                                                  strainRateEnhancementF
                                                  sfcMassBalApplied, &
                                                  stiffnessFactor
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), pointer :: deltat  !< time step (s)
      real (kind=RKIND), pointer :: config_flowLawExponent, &
                                    config_crevasse_water_depth, &
                                    config_smb_fraction_to_water_depth
      real (kind=RKIND) :: dryCrevasseDepth, waterAvailable, eEff, &
                           tauMaxForCalving, meanA

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_crevasse_water_depth'
      call mpas_pool_get_config(liConfigs, 'config_crevasse_water_depth_
      call mpas_pool_get_config(liConfigs, 'config_smb_fraction_to_water
      call mpas_pool_get_config(liConfigs, 'config_flowParamA_calculatio
      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', con
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method
      call mpas_pool_get_config(liConfigs, 'config_calculate_damage', co

      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'
      call mpas_pool_get_subpool(domain % blocklist % structs, 'thermal'

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'deltat', deltat)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'surfaceCrevasseDepth', sur
      call mpas_pool_get_array(geometryPool, 'crevasseWaterDepth', creva
      call mpas_pool_get_array(geometryPool, 'basalCrevasseDepth', basal
      call mpas_pool_get_array(geometryPool, 'strainRateEnhancementForCa
      call mpas_pool_get_array(geometryPool, 'sfcMassBalApplied', sfcMas
      call mpas_pool_get_array(geometryPool, 'damage', damage)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA)
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnes
      call mpas_pool_get_array(velocityPool, 'eMax', eMax)
      call mpas_pool_get_array(velocityPool, 'eMin', eMin)
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)

      if (trim(config_damage_calving_method) /= "none") then
         call mpas_log_write("When using crevasse depth calving, config_
         err = 1
         return
      endif

      if (config_calculate_damage) then
         call mpas_log_write("When using crevasse depth calving, config_
         err = 1
         return
      endif

      if (.not. (trim(config_flowParamA_calculation) == "PB1982" .or. &
                 trim(config_flowParamA_calculation) == "Fan2025")) then
         call mpas_log_write("When using crevasse depth calving, config_
         err = 1
         return
      endif
      call li_calculate_flowParamA(meshPool, temperature, thickness, flo
      err = ior(err, err_tmp)

      damage(:) = 0.0_RKIND

      if (trim(config_crevasse_water_depth_source) == "scalar") then
         crevasseWaterDepth(:) = config_crevasse_water_depth
      elseif (trim(config_crevasse_water_depth_source) == "data") then
         ! Do nothing. This was already retrieved above.
      elseif (trim(config_crevasse_water_depth_source) == "scaled_smb") 
         where (sfcMassBalApplied < 0.0_RKIND)
             crevasseWaterDepth = crevasseWaterDepth + &
                 (-1.0_RKIND * config_smb_fraction_to_water_depth * &
                 sfcMassBalApplied / config_ice_density * deltat)
         elsewhere
             crevasseWaterDepth = 0.0_RKIND
         endwhere
      else
         call mpas_log_write("config_crevasse_water_depth_source must be
         err = 1
         return
      endif


      do iCell = 1, nCells
         ! use effective strain rate to determine crevasse depths. Apply
         ! to first principal strain rate eMax, as this is likely to dom
         eEff = sqrt(0.5_RKIND * ( (strainRateEnhancementForCalving(iCel
         ! avoid divide-by-zero and only calculate crevasses where eEff 
         if ( (thickness(iCell) > 1.0e-6_RKIND) .and. &
              (eEff > 1.0e-12_RKIND) .and. &
              (sum(layerThickness(:,iCell) * flowParamA(:,iCell), dim=1)
            ! Calculate dry crevasse depth using first principal deviato
            ! Calculate first principal deviatoric stress following Cuff
            meanA = sum(layerThickness(:,iCell) * flowParamA(:,iCell), d
            tauMaxForCalving = stiffnessFactor(iCell) * meanA**(-1.0_RKI
                eEff**((1.0_RKIND - config_flowLawExponent) / config_flo
                strainRateEnhancementForCalving(iCell) * eMax(iCell)
            dryCrevasseDepth = max(0.0_RKIND, tauMaxForCalving) / (confi
            ! Crevasses can only be water-filled if SMB is negative
            if (sfcMassBalApplied(iCell) < 0.0_RKIND) then
               waterAvailable = 1.0_RKIND
            else
               waterAvailable = 0.0_RKIND
            endif
            ! Account for water depth in crevasses, Nick et al. (2010) e
            surfaceCrevasseDepth(iCell) = dryCrevasseDepth + waterAvaila
                crevasseWaterDepth(iCell) * rho_water / config_ice_densi
            ! Use dry crevasse depth to calculate basal crevasse depth,
            ! after Nick et al. (2010) eq 6
            basalCrevasseDepth(iCell) = &
                max(0.0_RKIND, (dryCrevasseDepth - max(0.0_RKIND, thickn
                 config_ocean_density / config_ice_density * bedTopograp
                config_ice_density / (config_ocean_density - config_ice_
            if (li_mask_is_dynamic_ice(cellMask(iCell))) then
               ! do not assign damage to non-dynamic cells.  It will not
               ! but it pollutes the damage field where the thickness is
               ! very small.  This change is to improve visualization of
               damage(iCell) = min(1.0_RKIND, (surfaceCrevasseDepth(iCel
                                            basalCrevasseDepth(iCell)) /
            endif
         else
            surfaceCrevasseDepth(iCell) = 0.0_RKIND
            basalCrevasseDepth(iCell) = 0.0_RKIND
            damage(iCell) = 0.0_RKIND
         endif
      enddo

      call apply_calving_damage_threshold(meshPool, geometryPool, scratc
      err = ior(err, err_tmp)

      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'calvingThickness')
      call mpas_timer_stop("halo updates")
      ! === apply calving ===
      thickness(:) = thickness(:) - calvingThickness(:)
      ! update mask
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t
      err = ior(err, err_tmp)

   end subroutine crevasse_depth_calving
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine apply_calving_damage_threshold
!
!> \brief Calve any ice that is damaged beyond a specified threshold
!> \author Tong Zhang, Matt Hoffman, Trevor Hillebrand
!> \date   Nov. 2020, March 2021, April 2021
!> \details This routine specified floating ice to be calved wherever th
!> value exceeds a specified threshold, assuming the ice is connected to
!> front.
!-----------------------------------------------------------------------
   subroutine apply_calving_damage_threshold(meshPool, geometryPool, scr
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer, intent(in) :: meshPool !< Input: M
      type (mpas_pool_type), pointer, intent(in) :: scratchPool !< Input

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain          !< Input/Outp
      type (mpas_pool_type), pointer, intent(inout) :: geometryPool !< I

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (field1dInteger), pointer :: seedMaskField
      type (field1dInteger), pointer :: growMaskField
      integer, dimension(:), pointer :: seedMask, growMask !masks to pas
      real (kind=RKIND), dimension(:), pointer :: calvingThickness !< Ou
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
      real (kind=RKIND), dimension(:), pointer :: thickness, damage, bed
      integer, dimension(:), pointer :: openOceanMask
      real (kind=RKIND), dimension(:), pointer :: damageCalvingThreshold
      real(kind=RKIND), pointer :: config_damage_calving_threshold
      character (len=StrKIND), pointer :: config_damage_calving_threshol
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: cellMask
      integer, pointer :: nCells
      integer :: iCell, iNeighbor, jCell, iNeighbor2, kCell
      logical, dimension(:), allocatable :: marineDynMarginMask
      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_thresh

      ! get fields
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounded',
      call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThresh
      call mpas_pool_get_array(geometryPool, 'damage', damage)
      call mpas_pool_get_array(geometryPool, 'damageCalvingThreshold', d
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(geometryPool, 'openOceanMask', openOceanM


      ! First calculate open ocean mask for current geometry
      ! note this should happen before allocating the scratch mask field
      ! they are also used in find_open_ocean
      call find_open_ocean(domain, openOceanMask, err_tmp)
      err = ior(err, err_tmp)

      ! Initialize damageCalvingThreshold based on source
      if (trim(config_damage_calving_threshold_source) == "scalar") then
         ! Populate damageCalvingThreshold with scalar value
         damageCalvingThreshold(:) = config_damage_calving_threshold
      elseif (trim(config_damage_calving_threshold_source) == "data") th
         ! Use values from input file - validate them
         if (minval(damageCalvingThreshold(1:nCells)) < 0.0_RKIND .or. &
             maxval(damageCalvingThreshold(1:nCells)) > 1.0_RKIND) then
            call mpas_log_write("damageCalvingThreshold contains invalid
                                "Min value = $r, Max value = $r", MPAS_L
                                realArgs=(/minval(damageCalvingThreshold
                                           maxval(damageCalvingThreshold
            err = 1
            return
         endif
      else
         call mpas_log_write("config_damage_calving_threshold_source mus
         err = 1
         return
      endif

      ! Allocate scratch fields for flood-fill
      call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField)
      call mpas_allocate_scratch_field(seedMaskField, single_block_in = 
      seedMask => seedMaskField % array
      seedMask(:) = 0

      call mpas_pool_get_field(scratchPool, 'growMask', growMaskField)
      call mpas_allocate_scratch_field(growMaskField, single_block_in = 
      growMask => growMaskField % array
      growMask(:) = 0

      ! create mask of cells that are on the dynamic **marine** margin
      ! (can't use just li_mask_is_dynamic_margin because it can pick up
      allocate(marineDynMarginMask(nCells + 1))
      marineDynMarginMask(:) = .false.
      do iCell = 1, nCells
         if (li_mask_is_dynamic_margin(cellMask(iCell))) then
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               ! check if neighbor is open ocean
               if (openOceanMask(jCell) == 1) then
                  marineDynMarginMask(iCell) = .true.
                  exit ! no need to check more neighbors
               endif
               ! check if neighbor is nondynamic floating adjacent to op
               if (li_mask_is_floating_ice(cellMask(jCell)) .and. (.not.
                  do iNeighbor2 = 1, nEdgesOnCell(jCell)
                     kCell = cellsOnCell(iNeighbor2, jCell)
                     if (openOceanMask(kCell) == 1) then
                        marineDynMarginMask(iCell) = .true.
                        exit ! no need to check more neighbors
                     endif
                  enddo
               endif
            enddo ! neighbor loop
         endif ! if dynamic margin here
      enddo ! cell loop

      ! define seed and grow masks for flood fill.
      where ( marineDynMarginMask .and. &
              bedTopography < 0.0 .and. &
              (damage .ge. damageCalvingThreshold) )
              seedMask = 1
      end where
      deallocate(marineDynMarginMask)

      where ( seedMask == 0 .and. &
              bedTopography < 0.0 .and. &
              (damage .ge. damageCalvingThreshold) )
              growMask = 1
      end where

      call li_flood_fill(domain)

      ! Remove ice from flood-filled mask, and any neighboring non-dynam
      do iCell = 1, nCells
         if ( seedMask(iCell) == 1 ) then
            ! First remove ice from "thin" neighbors
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               if (li_mask_is_floating_ice(cellMask(jCell)) .and. .not. 
                  ! this is a thin neighbor - remove the whole cell volu
                  calvingThickness(jCell) = thickness(jCell)
                  call li_update_calving_thickness_grounded(cellMask(jCe
                                                             calvingThic
                  calvingThicknessFromThreshold(jCell) = calvingThicknes
               endif
            enddo

            calvingThickness(iCell) = thickness(iCell)
            call li_update_calving_thickness_grounded(cellMask(iCell), c
                                                       calvingThicknessG
            calvingThicknessFromThreshold(iCell) = calvingThicknessFromT
         endif ! if cell is calving margin

      enddo ! cell loop
      ! deallocate scratch fields used for flood fill
      call mpas_deallocate_scratch_field(seedMaskField, single_block_in=
      call mpas_deallocate_scratch_field(growMaskField, single_block_in=

   end subroutine apply_calving_damage_threshold


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine mask_calving
!
!> \brief Calve ice based on a mask that is input
!> \author Matthew Hoffman
!> \date   July 2019
!> \details  This routine uses the field calvingMask to eliminate floati
!> ice.  Locations marked with 0 will not be calved.  Locations with all
!> all other values will be calved.  Note that time-varying values
!> can be input.
!-----------------------------------------------------------------------
   subroutine mask_calving(domain, err)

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
      type (field1dInteger), pointer :: seedMaskField
      type (field1dInteger), pointer :: growMaskField
      integer, dimension(:), pointer :: seedMask, growMask !masks to pas
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: calvingThickness
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
      real (kind=RKIND), dimension(:), pointer :: tauMax, tauMin
      integer, dimension(:), pointer :: calvingMask
      integer, dimension(:), pointer :: hydrofractureVulnerabilityMask
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: openOceanMask
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, pointer :: nCells, nCellsSolve
      logical, pointer :: config_require_extensional_stresses_for_mask_c
      real (kind=RKIND), pointer :: config_calving_fracture_toughness
      real (kind=RKIND), pointer :: config_ice_density
      real (kind=RKIND) :: vulnerabilityStressThreshold, resistiveStress
      integer :: iCell, iNeighbor, jCell, iNeighbor2, kCell
      integer :: localMaskCellCount, globalMaskCellCount
      integer :: err_tmp
      logical, dimension(:), allocatable :: marineDynMarginMask

      ! LEFM functions for shallow crevasses (Lai et al., 2020; Reynolds
      real (kind=RKIND), parameter :: lefmFactor1 = 1.068_RKIND
      real (kind=RKIND), parameter :: lefmFactor2 = 1.122_RKIND

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_require_extensional_s
                                config_require_extensional_stresses_for_
      call mpas_pool_get_config(liConfigs, 'config_calving_fracture_toug
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_

      ! Threshold resistive stress for hydrofracture vulnerability, eq. 
      vulnerabilityStressThreshold = 3.0_RKIND / (2.0_RKIND**(1.0_RKIND/
                                   * lefmFactor1**(1.0_RKIND/3.0_RKIND) 
                                   * (config_ice_density * gravity)**(1.
                                   * config_calving_fracture_toughness**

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
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThr
         call mpas_pool_get_array(geometryPool, 'calvingMask', calvingMa
         call mpas_pool_get_array(geometryPool, 'hydrofractureVulnerabil
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(velocityPool, 'tauMax', tauMax)
         call mpas_pool_get_array(velocityPool, 'tauMin', tauMin)
         call mpas_pool_get_array(geometryPool, 'openOceanMask', openOce
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! Calculate open ocean mask for current geometry
         ! note this should happen before allocating the scratch mask fi
         ! they are also used in find_open_ocean
         call find_open_ocean(domain, openOceanMask, err_tmp)
         err = ior(err, err_tmp)

         ! Allocate scratch fields for flood-fill
         call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField
         call mpas_allocate_scratch_field(seedMaskField, single_block_in
         seedMask => seedMaskField % array
         seedMask(:) = 0

         call mpas_pool_get_field(scratchPool, 'growMask', growMaskField
         call mpas_allocate_scratch_field(growMaskField, single_block_in
         growMask => growMaskField % array
         growMask(:) = 0

         localMaskCellCount = 0

         ! === Calculate hydrofracture vulnerability ===
         do iCell = 1, nCells
            if (li_mask_is_floating_ice(cellMask(iCell))) then
               ! resistive stress from principal deviatoric stresses (eq
               resistiveStress = 2.0_RKIND * tauMax(iCell) + tauMin(iCel
               if (resistiveStress > vulnerabilityStressThreshold) then
                  hydrofractureVulnerabilityMask(iCell) = 1
               else
                  hydrofractureVulnerabilityMask(iCell) = 0
               endif
            else
               hydrofractureVulnerabilityMask(iCell) = 0
            endif
         enddo

         ! create mask of cells that are on the dynamic **marine** margi
         ! (can't use just li_mask_is_dynamic_margin because it can pick
         allocate(marineDynMarginMask(nCells + 1))
         marineDynMarginMask(:) = .false.
         do iCell = 1, nCells
            if (li_mask_is_dynamic_margin(cellMask(iCell))) then
               do iNeighbor = 1, nEdgesOnCell(iCell)
                  jCell = cellsOnCell(iNeighbor, iCell)
                  ! check if neighbor is open ocean
                  if (openOceanMask(jCell) == 1) then
                     marineDynMarginMask(iCell) = .true.
                     exit ! no need to check more neighbors
                  endif
                  ! check if neighbor is nondynamic floating adjacent to
                  if (li_mask_is_floating_ice(cellMask(jCell)) .and. (.n
                     do iNeighbor2 = 1, nEdgesOnCell(jCell)
                        kCell = cellsOnCell(iNeighbor2, jCell)
                        if (openOceanMask(kCell) == 1) then
                           marineDynMarginMask(iCell) = .true.
                           exit ! no need to check more neighbors
                        endif
                     enddo
                  endif
               enddo ! neighbor loop
            endif ! if dynamic margin here
         enddo ! cell loop

         ! define seed and grow masks for flood fill
         ! seed with marine margin cells that meet calving criteria
         do iCell = 1, nCells
            if (marineDynMarginMask(iCell) .and. &
                li_mask_is_floating_ice(cellMask(iCell)) .and. &
                (calvingMask(iCell) >= 1)) then
               if ( (.not. config_require_extensional_stresses_for_mask_
                    (hydrofractureVulnerabilityMask(iCell) == 1) ) then
                  seedMask(iCell) = 1
               endif
            endif
         enddo
         deallocate(marineDynMarginMask)

         ! grow mask includes floating ice cells that meet calving crite
         do iCell = 1, nCells
            if (seedMask(iCell) == 0 .and. &
                li_mask_is_floating_ice(cellMask(iCell)) .and. &
                (calvingMask(iCell) >= 1)) then
               if ( (.not. config_require_extensional_stresses_for_mask_
                    (hydrofractureVulnerabilityMask(iCell) == 1) ) then
                  growMask(iCell) = 1
               endif
            endif
         enddo

         ! flood fill to ensure only vulnerable cells connected to marin
         call li_flood_fill(domain)

         ! === apply calving to flood-filled cells ===
         do iCell = 1, nCells
            if (seedMask(iCell) == 1) then
               calvingThickness(iCell) = calvingThickness(iCell) + thick
               call li_update_calving_thickness_grounded(cellMask(iCell)
                                                          calvingThickne
               calvingThicknessFromThreshold(iCell) = calvingThicknessFr
               thickness(iCell) = 0.0_RKIND
               if (iCell <= nCellsSolve) localMaskCellCount = localMaskC
            endif
         enddo

         ! deallocate scratch fields used for flood fill
         call mpas_deallocate_scratch_field(seedMaskField, single_block_
         call mpas_deallocate_scratch_field(growMaskField, single_block_

         call mpas_dmpar_sum_int(domain % dminfo, localMaskCellCount, gl
         call mpas_log_write("Mask calving applied.  Removed $i floating

         ! update mask
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         block => block % next
      enddo

   end subroutine mask_calving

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
      integer, dimension(:), intent(out) :: calvingFrontMask !< Output: 

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer, pointer :: nCells
      integer :: iCell, iNeighbor, jCell, jNeighbor, kCell
      logical :: oceanNeighborCell, oceanNeighborEdge
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:,:), pointer :: edgesOnCell ! list of edges th
      integer, dimension(:), pointer :: cellMask
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), pointer :: config_sea_level

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se

      ! get fields
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra

      !calvingFrontMaskEdge = 0 !initialize
      calvingFrontMask = 0 !initialize

      do iCell = 1, nCells
         if ( (li_mask_is_floating_ice(cellMask(iCell))) .and. (li_mask_
            oceanNeighborCell = .false.
            do iNeighbor = 1, nEdgesOnCell(iCell)
               jCell = cellsOnCell(iNeighbor, iCell)
               oceanNeighborEdge = .false.
               if (li_mask_is_floating_ice(cellMask(jCell)) .and. .not. 
                  ! make sure this neighbor is adjacent to open ocean (a
                  do jNeighbor = 1, nEdgesOnCell(jCell)
                     kCell = cellsOnCell(jNeighbor, jCell)
                     if (.not. li_mask_is_ice(cellMask(kCell)) .and. bed
                        oceanNeighborEdge = .true. ! iCell neighbors thi
                     endif
                  enddo
               endif
               if (.not. li_mask_is_ice(cellMask(jCell)) .and. bedTopogr
                  oceanNeighborEdge = .true. ! this is an open ocean nei
               endif
               !if (oceanNeighborEdge) then
               !   calvingFrontMaskEdge(edgesOnCell(iNeighbor, iCell)) =
               !endif
               oceanNeighborCell = (oceanNeighborCell .or. oceanNeighbor
            enddo
            if (oceanNeighborCell) then
               calvingFrontMask(iCell) = 1
            endif
         endif
      enddo

   end subroutine calculate_calving_front_mask


   subroutine li_remove_icebergs(domain)
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain !< Input/Output: domai


      ! Local variables
      logical, pointer :: config_remove_icebergs
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: scratchPool

      type (field1dInteger), pointer :: seedMaskField
      type (field1dInteger), pointer :: growMaskField
      integer, dimension(:), pointer :: seedMask, growMask !masks to pas
      !integer, dimension(:), allocatable :: seedMaskOld !mask of where 

      real (kind=RKIND), dimension(:), pointer :: calvingThickness    ! 
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessGround
      real (kind=RKIND), dimension(:), pointer :: calvingThicknessFromTh
      real (kind=RKIND), dimension(:), pointer :: thickness
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t

      integer, pointer :: nCells, nCellsSolve
      integer :: iCell, jCell, n
      integer :: newMaskCountLocal, newMaskCountLocalAccum, newMaskCount
      integer :: err_tmp, err
      integer :: globalLoopCount, localLoopCount
      integer :: localIcebergCellCount, globalIcebergCellCount

      err = 0


      call mpas_pool_get_config(liConfigs, 'config_remove_icebergs', con
      if (.not. config_remove_icebergs) then
              return  ! skip this entire routine if disabled
      endif

      call mpas_timer_start("iceberg detection")
      call mpas_log_write("Iceberg-detection flood-fill begin.")
      
      ! Allocate needed scratch fields
      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField)
      call mpas_allocate_scratch_field(seedMaskField, single_block_in = 
      seedMask => seedMaskField % array

      call mpas_pool_get_field(scratchPool, 'growMask', growMaskField)
      call mpas_allocate_scratch_field(growMaskField, single_block_in = 
      growMask => growMaskField % array

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      
      seedMask(:) = 0
      growMask(:) = 0

      call mpas_log_write("Iceberg-detection flood-fill: allocated.")
      ! First mark grounded ice to initialize flood fill mask
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_dimension(geometryPool, 'nCellsSolve', nCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell

         ! make sure masks are up to date.  May not be necessary, but sa
         ! do anyway.
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         call mpas_log_write("Iceberg-detection flood-fill: updated mask
         newMaskCountLocal = 0
         do iCell = 1, nCellsSolve
            if (li_mask_is_grounded_ice(cellMask(iCell)) .and. li_mask_i
               seedMask(iCell) = 1
               newMaskCountLocal = newMaskCountLocal + 1
            endif
         enddo
         call mpas_log_write("Initialized $i cells to local mask", intAr

         block => block % next
      end do

      call mpas_log_write("Iceberg-detection flood-fill initialization c
      
      where ( (seedMask == 0) .and. li_mask_is_floating_ice(cellMask(:))
             growMask = 1
      endwhere
      call li_flood_fill(domain)

      ! Add floating non-dynamic fringe, but exclude dynamic ice isolate
      ! non-dynamic ice, which can cause velocity solver to fail to conv
      ! This is a bit of an expensive solution to this problem
      ! that may only occur once in a while, so we might need to revisit
      
      where ( li_mask_is_floating_ice(cellMask(:)) .and. .not. li_mask_i
             growMask = 1
      elsewhere
             growMask = 0
      endwhere
      call li_flood_fill(domain)
      
      ! Now remove any ice that was not flood-filled - these are iceberg
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThr
         call mpas_pool_get_dimension(geometryPool, 'nCells', nCells)
         call mpas_pool_get_dimension(geometryPool, 'nCellsSolve', nCell
         !allocate(seedMaskOld(nCells+1)) ! debug: make this a mask of w
         !seedMaskOld(:) = 0

         localIcebergCellCount = 0
         do iCell = 1, nCellsSolve
            if (seedMask(iCell) == 0 .and. li_mask_is_floating_ice(cellM
               calvingThickness(iCell) = calvingThickness(iCell) + thick
               call li_update_calving_thickness_grounded(cellMask(iCell)
                                                          calvingThickne
               calvingThicknessFromThreshold(iCell) = calvingThicknessFr
               thickness(iCell) = 0.0_RKIND
               localIcebergCellCount = localIcebergCellCount + 1
               !seedMaskOld(iCell) = 1 ! debug: make this a mask of wher
            endif
         enddo

         block => block % next
      end do

      ! Calculate total iceberg cells removed (not needed but useful for
      call mpas_dmpar_sum_int(domain % dminfo, localIcebergCellCount, gl

      ! update halo - probably not needed?
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'thickness')
      call mpas_timer_stop("halo updates")

      ! clean up
      !deallocate(seedMaskOld) !un-comment for debugging
      call mpas_deallocate_scratch_field(seedMaskField, single_block_in=
      call mpas_deallocate_scratch_field(growMaskField, single_block_in=
      call mpas_log_write("Iceberg-detection flood-fill complete. Remove
      call mpas_timer_stop("iceberg detection")
   end subroutine li_remove_icebergs

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine li_flood_fill
!
!> \brief  Flood fill for MPAS meshes
!> \author Trevor Hillebrand and Matthew Hoffman
!> \date   March 2021
!> \details
!> Flood fill routine to differentiate ice sheet from icebergs, critical
!> The calling routine defines the seedMask to specify the initial maske
!> to specify the potential region to be filled by the flood-fill routin
!> then adds the contiguous areas of the growMask to the seedMask, which
!> calling routine for application.
!> The calling routine must use the fields seedMask and growMask in the 
!> This is because the halo updates in this routine are hard-coded to us
!> Because those two fields are scratch variables, the calling routine n
!> for allocating (and populating) those fields prior to calling this ro
!> them afterwards.
!> This routine currently retrieves mesh and scratch pools only from dom
!> block) and therefore assumes one block per MPI task. Configurations w
!> greater than the number of MPI tasks (multiple blocks per task) are n
!-----------------------------------------------------------------------
   subroutine li_flood_fill(domain)
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain !< Input/Output: domai

      ! Local variables
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool

      integer, dimension(:), pointer :: seedMask
      integer, dimension(:), pointer :: growMask
      integer, dimension(:,:), pointer :: cellsOnCell ! list of cells th
      integer, dimension(:), pointer :: nEdgesOnCell ! number of cells t
      integer, dimension(:), allocatable :: seedMaskOld

      integer, pointer :: nCells, nCellsSolve
      integer :: iCell, jCell, n
      integer :: newMaskCountLocal, newMaskCountLocalAccum, newMaskCount
      integer :: err_tmp, err
      integer :: globalLoopCount, localLoopCount

      err = 0

      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(scratchPool, 'seedMask', seedMask)
      call mpas_pool_get_array(scratchPool, 'growMask', growMask)

      allocate(seedMaskOld(nCells+1))
      seedMaskOld(:) = 0

      newMaskCountLocal = sum(seedMask(1:nCellsSolve))

      ! Outer loop over processors; Inner loop over cells on that proces

      ! Initialize global mask count
      call mpas_dmpar_sum_int(domain % dminfo, newMaskCountLocal, newMas
      globalLoopCount = 0

      call mpas_log_write("Flood fill initialized $i cells to global see

      do while (newMaskCountGlobal > 0)
         globalLoopCount = globalLoopCount + 1
         !call mpas_log_write("  Starting global processor loop $i", int
         ! First Update halos
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'growMask')
         call mpas_dmpar_field_halo_exch(domain, 'seedMask')
         call mpas_timer_stop("halo updates")

         ! initialize counter of cells locally updated during this outer
         newMaskCountLocalAccum = 0

         ! Now update (advance) mask locally

         ! initialize local loop
         localLoopCount = 0
         newMaskCountLocal = 1  ! need to make sure we enter the loop
         do while (newMaskCountLocal > 0)
            localLoopCount = localLoopCount + 1
            !call mpas_log_write("    Starting local cell loop $i", intA

            ! initialize
            newMaskCountLocal = 0
            seedMaskOld(:) = seedMask(:)

            do iCell = 1, nCellsSolve ! this gives owned cells only
               if (growMask(iCell) > 0) then
                  ! If it has a marked neighbor, then add it to the mask
                  do n = 1, nEdgesOnCell(iCell)
                     jCell = cellsOnCell(n, iCell)
                     if ( (seedMaskOld(jCell) == 1) .and. (seedMask(iCel
                        seedMask(iCell) = 1
                        newMaskCountLocal = newMaskCountLocal + 1
                        exit ! skip the rest of this do-loop - no need t
                     endif
                  enddo
               endif ! if not already marked
            enddo ! loop over cells

            ! Accumulate cells added locally until we do the next global
            ! reduce
            newMaskCountLocalAccum = newMaskCountLocalAccum + newMaskCou
            !call mpas_log_write("    Added $i new cells to local mask",
         enddo ! local mask loop

         ! update count of cells added to mask globally
         call mpas_dmpar_sum_int(domain % dminfo, newMaskCountLocalAccum
         !call mpas_log_write("  Added $i new cells to global mask", int

         if (globalLoopCount>200) then
            call mpas_log_write("Too many global loops!", MPAS_LOG_ERR)
         endif
      end do ! global loop
      deallocate(seedMaskOld)

      call mpas_log_write("Flood fill complete in $i iterations", intArg

   end subroutine li_flood_fill


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!    routine calculate_facemelt_strainrate_enhancement
!
!> \brief  Calculates a strain-rate enhancement factor from faceMeltSpee
!> \author Matthew Hoffman, Trevor Hillebrand
!> \date   January 2024, June 2025
!> \details Calculates a multiplicative factor to be applied to strain r
!> in calving calculations as a function of faceMeltSpeed.
!> This is a simple parameterization of the effect of melt undercutting 
!> It was inspired by
!> Slater, D. A., Benn, D. I., Cowton, T. R., Bassis, J. N., & Todd, J. 
!> Calving multiplier effect controlled by melt undercut geometry.
!> Journal of Geophysical Research: Earth Surface
!> and
!> Ma, Y., & Bassis, J. N. (2019). The effect of submarine melting on ca
!> from marine terminating glaciers. Journal of Geophysical Research: Ea
!-----------------------------------------------------------------------

   subroutine calculate_facemelt_strainrate_enhancement(calvingStrainRat
                                                        strainRateEnhanc
      real(kind=RKIND), dimension(:), intent(in) :: faceMeltSpeed
      real(kind=RKIND), dimension(:), intent(in) :: faceMeltingThickness
      real(kind=RKIND), dimension(:), intent(out) :: strainRateEnhanceme
      real(kind=RKIND), dimension(:), intent(inout) :: calvingStrainRate

      ! local variables
      logical, pointer :: config_apply_facemelt_strainrate_enhancement
      real(kind=RKIND), pointer :: config_calving_strainrate_scaling
      character (len=StrKIND), pointer :: config_calving_strainrate_scal

      call mpas_pool_get_config(liConfigs, 'config_apply_facemelt_strain
      call mpas_pool_get_config(liConfigs, 'config_calving_strainrate_sc
      call mpas_pool_get_config(liConfigs, 'config_calving_strainrate_sc

      if (config_apply_facemelt_strainrate_enhancement) then
         if (trim(config_calving_strainrate_scaling_source) == 'scalar')
            calvingStrainRateScaling(:) = config_calving_strainrate_scal
         else
            ! do nothing
         endif
         ! faceMeltSpeed is calculated as a potential facemelt speed and
         ! facemelting does not actually occur.  Use faceMeltingThicknes
         ! enhancement should be applied.
         where (faceMeltingThickness(:) > 0.0_RKIND)
            strainRateEnhancementForCalving(:) = 1.0_RKIND + faceMeltSpe
         elsewhere
            strainRateEnhancementForCalving(:) = 1.0_RKIND
         end where
         ! Don't allow negative multiplier
         strainRateEnhancementForCalving(:) = max(0.0_RKIND, strainRateE
      else
         strainRateEnhancementForCalving(:) = 1.0_RKIND
      endif

   end subroutine calculate_facemelt_strainrate_enhancement


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine li_update_calving_thickness_grounded
!
!> \brief Update calvingThicknessGrounded wherever calvingThickness is a
!> \author Matthew Hoffman
!> \date   September 2026
!> \details
!>  calvingThicknessGrounded tracks the portion of calvingThickness that
!>  originated from grounded ice, including the nondynamic floating frin
!>  attached to dynamic grounded ice.  This routine should be called
!>  immediately after every assignment to calvingThickness, using the
!>  cellMask value(s) applicable at that point, so that
!>  calvingThicknessGrounded always reflects the current value of
!>  calvingThickness for cells originating from a grounded margin.
!-----------------------------------------------------------------------

   subroutine li_update_calving_thickness_grounded_0d(cellMask, calvingT

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, intent(in) :: cellMask
      real (kind=RKIND), intent(in) :: calvingThickness
      logical, intent(in) :: do_augment ! If true, perform augment-assig

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(inout) :: calvingThicknessGrounded

      if (calvingThickness > 0.0_RKIND) then
         if (li_mask_is_grounded_ice(cellMask) .or. li_mask_is_grounded_
            if (do_augment) then
               calvingThicknessGrounded = calvingThicknessGrounded + cal
            else
               calvingThicknessGrounded = calvingThickness
            endif
         endif
      endif

   !--------------------------------------------------------------------
   end subroutine li_update_calving_thickness_grounded_0d


   subroutine li_update_calving_thickness_grounded_1d(cellMask, calvingT

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, dimension(:), intent(in) :: cellMask
      real (kind=RKIND), dimension(:), intent(in) :: calvingThickness
      logical, intent(in) :: do_augment ! If true, perform augment-assig

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(inout) :: calvingThickness

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: iCell

      do iCell = 1, size(calvingThickness)
         call li_update_calving_thickness_grounded_0d(cellMask(iCell), c
      enddo

   !--------------------------------------------------------------------
   end subroutine li_update_calving_thickness_grounded_1d


end module li_calving
