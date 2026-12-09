! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_iceshelf_melt
!
!> \brief MPAS land ice vertical temperature/enthalpy solver
!> \author William Lipscomb
!> \date   October 2015
!> \details
!>  This module contains solvers for the vertical temperature
!>  and/or enthalpy profile.
!
!-----------------------------------------------------------------------

module li_iceshelf_melt

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use mpas_abort
   use mpas_log

   use li_setup
   use li_mask
   use li_constants
   use li_ocean_extrap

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

   public :: li_basal_melt_floating_ice, li_face_melt_grounded_ice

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
!  !  routine li_face_melt_grounded_ice
!
!> \brief MPAS land ice solver for face melt of grounded ice
!> \author Trevor Hillebrand
!> \date   February 2021
!> \details
!>  This routine computes face melting for floating ice.
!>  The following options are supported:
!>  (1) Do nothing (config_front_mass_bal_grounded = 'none')
!>  (2) Prescribed uniform face melt speed (config_front_mass_bal_ground
!>  (3) Face melt speed as in ISMIP6 (config_front_mass_bal_grounded = '

!-----------------------------------------------------------------------

   subroutine li_face_melt_grounded_ice(domain, err)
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

      type (mpas_pool_type), pointer :: geometryPool, velocityPool, mesh
      character(len=StrKIND), pointer :: &
           config_front_mass_bal_grounded, & ! option for submarine mass
           config_basal_mass_bal_float      ! option for mass balance un
      real (kind=RKIND), dimension(:), pointer :: &
              faceMeltSpeed, &
              faceMeltingThickness, &
              thickness
      integer, dimension(:), pointer :: cellMask
      integer :: err_tmp
      logical :: applyToFloating, applyToGrounded, applyToGroundingLine

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_front_mass_bal_ground
      call mpas_pool_get_config(liConfigs, 'config_basal_mass_bal_float'

      ! Determine where to apply melt. This avoids redundant melting at 
      ! if both face-melting and ice shelf melting are active.
      applyToFloating = .false. ! As of 06/2021 there are no face-melt r
      if (trim(config_basal_mass_bal_float) .eq. 'none') then
         applyToGrounded = .false.
         applyToGroundingLine = .true.
      else
         applyToGrounded = .true.
         applyToGroundingLine = .false.
      endif


      if ( trim(config_front_mass_bal_grounded) == 'ismip6' &
          .or. trim(config_front_mass_bal_grounded) == 'uniform' ) then
         call grounded_face_melt_ismip6(domain, applyToGrounded, &
                    applyToFloating, applyToGroundingLine, err_tmp)
         err = ior(err, err_tmp)
         
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_subpool(block % structs, 'velocity', velo
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_array(geometryPool, 'faceMeltingThickness
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes

            ! Update halos on calvingThickness or faceMeltingThickness b
            ! Testing seemed to indicate this is not necessary, but I do
            ! why not, so leaving it.
            ! NOTE: THIS WILL NOT WORK ON MULTIPLE BLOCKS PER PROCESSOR
            call mpas_timer_start("halo updates")
            call mpas_dmpar_field_halo_exch(domain, 'faceMeltingThicknes
            call mpas_timer_stop("halo updates")

            ! Apply facemelt: open the Ark
            thickness(:) = thickness(:) - faceMeltingThickness(:)

            ! update mask
            call li_calculate_mask(meshPool, velocityPool, geometryPool,
            err = ior(err, err_tmp)

            block => block % next
         enddo   ! associated(block) 
   
      elseif ( trim(config_front_mass_bal_grounded) == 'none' ) then
         ! Zero entire field

         ! block loop
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_array(geometryPool, 'faceMeltSpeed', face
            call mpas_pool_get_array(geometryPool, 'faceMeltingThickness

            faceMeltSpeed(:) = 0.0_RKIND
            faceMeltingThickness(:) = 0.0_RKIND

            block => block % next
         enddo   ! associated(block)
      else
         call mpas_log_write('Unknown option selected for config_front_m
                             trim(config_front_mass_bal_grounded), MPAS_
         err = ior(err, 1)
      endif

   end subroutine li_face_melt_grounded_ice
!-----------------------------------------------------------------------
!||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||r
!
!  !  routine li_basal_melt_floating_ice
!
!> \brief MPAS land ice solver for basal melt of floating ice
!> \author William Lipscomb
!> \date   November 2015
!> \details
!>  This routine computes basal melting for floating ice.
!>  The following options are supported:
!>  (1) Do nothing (config_basal_mass_bal_float = 'none')
!>  (2) Read melt rate from a file (config_basal_mass_bal_float = 'file'
!>  (2) Prescribed constant basal melt rate (config_basal_mass_bal_float
!>  (3) Basal melt rate as in MISMIP+ (config_basal_mass_bal_float = 'mi

!-----------------------------------------------------------------------

   subroutine li_basal_melt_floating_ice(domain, err)
      use li_calving, only: li_flood_fill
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
      type (mpas_pool_type), pointer :: velocityPool   ! needed for mask
      type (mpas_pool_type), pointer :: scratchPool

      type (field1dInteger), pointer :: seedMaskField
      type (field1dInteger), pointer :: growMaskField
      integer, dimension(:), pointer :: seedMask, growMask !masks to pas

      integer, pointer :: &
           nCellsSolve, nCells         ! number of locally owned cells &

      logical, pointer :: &
           config_print_thermal_info   ! if true, print debug info

      character(len=StrKIND), pointer :: &
           config_basal_mass_bal_float ! option for basal mass balance o

      character(len=StrKIND), pointer :: &
           config_front_mass_bal_grounded ! option for submarine mass ba
                                          ! at grounded glacier front

      real(kind=RKIND), pointer :: &
           config_thermal_thickness, & ! minimum thickness (m) for tempe
           config_sea_level,         & ! sea level (m) relative to z = 0
           config_bmlt_float_flux,   & ! constant heat flux (W/m^2) appl
           config_bmlt_float_xlimit    ! x value (m) defining region whe
                                       !   melt only where abs(x) > xlim
      real (kind=RKIND), pointer :: config_ice_density !< ice density

      integer, dimension(:), pointer :: &
           cellMask, &                    ! bit mask describing whether 
           nEdgesOnCell, &
           edgeMask

      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnCell

      type (field1dInteger), pointer :: thermalCellMaskField

      integer, dimension(:), pointer :: &
           thermalCellMask             ! mask for thermal calculations
                                       ! = 1 where thickness > config_th

      real (kind=RKIND), dimension(:), pointer :: &
           xCell                       ! x coordinate for each cell (m)

      real (kind=RKIND), dimension(:), pointer :: &
           floatingBasalMassBal,     & ! basal mass balance for floating
           thickness,                & ! ice thickness (m)
           lowerSurface,             & ! lower surface elevation (m)
           bedTopography               ! bed topography (m; negative bel

      integer, dimension(:), pointer :: connectedOceanMask

      real(kind=RKIND), pointer :: daysSinceStart

      integer :: iCell, jCell, iEdge, iNeighbor, err_tmp

      ! Local variables for some melt methods

      real(kind=RKIND) :: &
           bmlt_float_rate                          ! constant basal mel
                                                    ! = config_bmlt_floa
      real(kind=RKIND) :: hCavity               ! depth of ice cavity be
      real(kind=RKIND) :: zDraft                ! draft of floating ice 

      ! basal melting parameters for MISMIP+ experiment
      ! Note: These could be made user-configurable, but are hardwired f
      !       to run MISMIP+ with different values
      real(kind=RKIND), parameter :: &
           bmlt_float_omega = 0.20_RKIND / scyr,  & ! time scale for bas
                                                    ! MISMIP+ default va
           bmlt_float_h0 = 75._RKIND,             & ! scale for sub-shel
                                                    ! MISMIP+ default va
           bmlt_float_z0 = -100._RKIND              ! scale for ice draf
                                                    ! MISMIP+ default va

      real(kind=RKIND) :: GLdepth, CFdepth ! ice shelf draft stats neede
                                           ! characteristic grounding li


      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_basal_mass_bal_float'
      call mpas_pool_get_config(liConfigs, 'config_front_mass_bal_ground
      call mpas_pool_get_config(liConfigs, 'config_print_thermal_info', 

      if (config_print_thermal_info) then
         call mpas_log_write('Solving for basal melting of floating ice,
              trim(config_basal_mass_bal_float) )
      endif

      ! Simple options handled here
      if (trim(config_basal_mass_bal_float) == 'none') then

         ! Zero entire field

         ! block loop
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal

            floatingBasalMassBal = 0.0_RKIND

            block => block % next
         enddo   ! associated(block)

         return ! skip the rest of this routine

      elseif (trim(config_basal_mass_bal_float) == 'file') then

         return   ! already set; nothing to do

      endif

      ! get rest of config variables
      call mpas_pool_get_config(liConfigs, 'config_thermal_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_bmlt_float_flux', con
      call mpas_pool_get_config(liConfigs, 'config_bmlt_float_xlimit', c
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_

      ! The temp-profile method needs a global reduction before it can o
      ! before the main option block
      if (trim(config_basal_mass_bal_float) == 'temperature_profile') th
         call calc_iceshelf_draft_info(domain, GLdepth, CFdepth, err_tmp
         err = ior(err, err_tmp)
         if (config_print_thermal_info) then
            call mpas_log_write('GLdepth=$r, CFdepth=$r', realArgs=(/GLd
         endif
      endif

      ! Allocate scratch fields for flood-fill
      ! Note: This only supports one block per processor
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'
      call mpas_pool_get_field(scratchPool, 'seedMask', seedMaskField)
      call mpas_allocate_scratch_field(seedMaskField, single_block_in = 
      seedMask => seedMaskField % array
      seedMask(:) = 0
      call mpas_pool_get_field(scratchPool, 'growMask', growMaskField)
      call mpas_allocate_scratch_field(growMaskField, single_block_in = 
      growMask => growMaskField % array
      growMask(:) = 0

      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', flo
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'connectedOceanMask', conne
      do iCell = 1, nCells
         if ( (.not. li_mask_is_ice(cellMask(iCell))) .and. (bedTopograp
              seedMask(iCell) = 1
         else if ( li_mask_is_floating_ice(cellMask(iCell)) ) then
              growMask(iCell) = 1
         end if
      end do
      call li_flood_fill(domain)
      connectedOceanMask = seedMask
      ! deallocate scratch fields used for flood fill
      call mpas_deallocate_scratch_field(seedMaskField, single_block_in=
      call mpas_deallocate_scratch_field(growMaskField, single_block_in=

      if (trim(config_basal_mass_bal_float) == 'ismip6') then
         call iceshelf_melt_ismip6(domain, err_tmp)
         err = ior(err, err_tmp)
      elseif (trim(config_basal_mass_bal_float) == 'ismip7') then
         call iceshelf_melt_ismip7(domain, err_tmp)
         err = ior(err, err_tmp)
      else
         ! block loop
         block => domain % blocklist
         do while (associated(block))

            ! get pools
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_subpool(block % structs, 'velocity', velo
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat

            ! get dimensions
            call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCells

            ! get fields from the mesh pool
            call mpas_pool_get_array(meshPool, 'xCell', xCell)
            call mpas_pool_get_array(meshPool, 'daysSinceStart',daysSinc

            ! get fields from the geometry pool
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            call mpas_pool_get_array(geometryPool, 'lowerSurface', lower
            call mpas_pool_get_array(geometryPool, 'bedTopography', bedT
            call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
            call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal

            ! get fields from the scratch pool
            call mpas_pool_get_field(scratchPool, 'iceCellMask', thermal
            call mpas_allocate_scratch_field(thermalCellMaskField, .true
            thermalCellMask => thermalCellMaskField % array

            ! calculate masks - so we know where the ice is floating
            call li_calculate_mask(meshPool, velocityPool, geometryPool,
            err = ior(err, err_tmp)

            ! calculate a mask to identify ice that is thick enough to b
            do iCell = 1, nCellsSolve
               if (thickness(iCell) > config_thermal_thickness) then
                  thermalCellMask(iCell) = 1
               else
                  thermalCellMask(iCell) = 0
               endif
            enddo

            ! -----------------
            ! Compute basal melting for floating ice.
            ! -----------------

            ! initialize to zero melt
            floatingBasalMassBal(:) = 0.0_RKIND
            if (trim(config_basal_mass_bal_float) == 'none') then
               ! Do nothing, handled above

            elseif (trim(config_basal_mass_bal_float) == 'file') then
               ! Do nothing, handled above

            elseif (trim(config_basal_mass_bal_float) == 'constant') the

               ! set melt rate to a constant value for floating ice
               ! allow basal melt in ice-free ocean cells, in case ice i

               bmlt_float_rate = config_bmlt_float_flux / (config_ice_de

               floatingBasalMassBal(:) = 0.0_RKIND

               do iCell = 1, nCellsSolve
                  if ( (li_mask_is_floating_ice(cellMask(iCell))) .or.  
                       (bedTopography(iCell) < config_sea_level .and. th
                     ! ice is present and floating, or ice-free ocean

                     ! Provided xCell > bmlt_float_xlimit, prescribe a u
                     ! The default is 0.0, but for MISMIP+ the prescribe
                     if (abs(xCell(iCell)) >= config_bmlt_float_xlimit) 
                        floatingBasalMassBal(iCell) = -bmlt_float_rate
                     endif

                  endif   ! ice is present and floating

               enddo   ! iCell

               ! change units from m/s to kg/m2/s
               floatingBasalMassBal(:) = floatingBasalMassBal(:) * confi

            elseif (trim(config_basal_mass_bal_float) == 'mismip') then

               ! compute melt rate (m/s) based on bed depth and cavity t
               ! The MISMIP+ formula is as follows:
               !
               ! bmlt_float = omega * tanh(H_c/H_0) * max(z_0 - z_d, 0)
               !
               ! where H_c = lsrf - topg is the cavity thickness
               !       z_d = lsrf - eus is the ice draft
               !       omega = a time scale = 0.2 yr^{-1} by default
               !       H_0 = 75 m by default
               !       z_0 = -100 m by default

               ! allow basal melt in ice-free ocean cells, in case ice i

               floatingBasalMassBal(:) = 0.0_RKIND

               do iCell = 1, nCellsSolve

                  if ( (li_mask_is_floating_ice(cellMask(iCell))) .or.  
                       (bedTopography(iCell) < config_sea_level .and. th
                       ! ice is present and floating, or ice-free ocean

                     hCavity = lowerSurface(iCell) - bedTopography(iCell
                     zDraft = lowerSurface(iCell) - config_sea_level
                     floatingBasalMassBal(iCell) = -bmlt_float_omega * t
                        zDraft, 0.0_RKIND)

                  endif   ! ice is present and floating
               enddo   ! iCell

               ! change units from m/s to kg/m2/s
               floatingBasalMassBal(:) = floatingBasalMassBal(:) * confi

            elseif (trim(config_basal_mass_bal_float) == 'seroussi') the

               call basal_melt_thwaites_seroussi(floatingBasalMassBal, d
                       config_sea_level, config_ice_density, nCellsSolve
               err = ior(err, err_tmp)

            elseif (trim(config_basal_mass_bal_float) == 'temperature_pr

               call iceshelf_melt_param_from_temp_profile(nCellsSolve, l
                       config_sea_level, config_ice_density, config_prin
                       GLdepth, CFdepth, daysSinceStart, floatingBasalMa
               err = ior(err, err_tmp)

            else

               call mpas_log_write('Unknown option selected for config_b
                  trim(config_basal_mass_bal_float), MPAS_LOG_ERR)
               err = ior(err, 1)

            endif   ! config_basal_mass_bal_float


            ! clean up
            call mpas_deallocate_scratch_field(thermalCellMaskField, .tr

            block => block % next
         enddo   ! associated(block)

      endif

      ! Prevent sub-shelf melt in subglacial lakes
      floatingBasalMassBal(:) = floatingBasalMassBal(:) * connectedOcean

      if (trim(config_front_mass_bal_grounded) .ne. 'none') then
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCells
            call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnC
            call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCel
            call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCel
            call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal
            call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
            call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)

            ! If config_front_mass_bal_grounded is not none, only apply 
            ! and stranded non-dynamic cells. i.e., if a floating non-dy
            ! cell has a grounded neighbor, do not apply ice shelf melt 
            do iCell = 1, nCellsSolve
               if ( li_mask_is_floating_ice(cellMask(iCell)) .and. (.not
                  do iNeighbor = 1, nEdgesOnCell(iCell)
                     jCell = cellsOnCell(iNeighbor, iCell)
                     if ( li_mask_is_grounded_ice(cellMask(jCell)) ) the
                         floatingBasalMassBal(iCell) = 0.0_RKIND
                         exit ! No need to look over other neighbors
                      endif
                  enddo
                endif
            enddo

            block => block % next
         enddo   ! associated(block)
      endif

    end subroutine li_basal_melt_floating_ice
!-----------------------------------------------------------------------


!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************



!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine basal_melt_thwaites_seroussi
!
!> \brief Calculate ice shelf melt rate from depth param.
!> \author William Lipscomb
!> \date   November 2015
!> \details
!>  Melt rate parameterization from:
!> Seroussi, H., Y. Nakayama, E. Larour, D. Menemenlis, M. Morlighem, E.
!> Continued retreat of Thwaites Glacier, West Antarctica, controlled by
!> Geophys. Res. Lett., 1-9, doi:10.1002/2017GL072910.
!> for Thwaites Glacier.
!> Specifically, this is a linear fit of melt with shelf draft from the 
!> The linear relation is modified by a:
!>   * depth above which there is no melt (Antarctic Surface Water satur
!>   * a maximum melt rate (Circumpolar Deep Water saturation)
!>   * a depth below which melt stops increasing (minimum sill height)

!-----------------------------------------------------------------------

    subroutine basal_melt_thwaites_seroussi(floatingBasalMassBal, daysSi
                    config_sea_level, config_ice_density, nCellsSolve, e

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      real(kind=RKIND), pointer, intent(in) :: daysSinceStart
      real (kind=RKIND), dimension(:), pointer, intent(in) :: lowerSurfa
      integer, dimension(:), pointer, intent(in) :: &
           cellMask                    !< bit mask describing whether ic
      real(kind=RKIND), pointer, intent(in) :: &
           config_sea_level !< sea level (m) relative to z = 0
      real (kind=RKIND), pointer, intent(in) :: config_ice_density !< ic
      integer, pointer :: &
           nCellsSolve                 !< number of locally owned cells

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), pointer, intent(out) :: &
           floatingBasalMassBal      !< basal mass balance for floating 
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      real (kind=RKIND) :: slopeSer  ! slope of relation between depth a
      real (kind=RKIND) :: interceptSer  ! depth at which melting goes t
      real (kind=RKIND) :: maxMeltSer  ! maximum allowable melt rate
      real (kind=RKIND) :: sillDepth  ! depth below which melt rate no l
      real (kind=RKIND), pointer :: config_basal_mass_bal_seroussi_ampli
      real (kind=RKIND), pointer :: config_basal_mass_bal_seroussi_perio
      real (kind=RKIND), pointer :: config_basal_mass_bal_seroussi_phase
      real(kind=RKIND) :: hCavity               ! depth of ice cavity be
      real(kind=RKIND) :: zDraft                ! draft of floating ice 
      integer :: iCell


      err = 0

      call mpas_pool_get_config(liConfigs, 'config_basal_mass_bal_serous
         config_basal_mass_bal_seroussi_amplitude) ! meters
      call mpas_pool_get_config(liConfigs, 'config_basal_mass_bal_serous
         config_basal_mass_bal_seroussi_period) ! years
      call mpas_pool_get_config(liConfigs, 'config_basal_mass_bal_serous
         config_basal_mass_bal_seroussi_phase) ! cycles

      slopeSer = 0.088_RKIND ! slope of relation between depth and melt 
      interceptSer = -100.0_RKIND  ! depth (m) at which melting goes to 
      maxMeltSer = 50.0_RKIND ! maximum allowable melt rate (m/yr) (posi
      sillDepth = -650.0_RKIND ! depth below which melt stops increasing

      if (config_basal_mass_bal_seroussi_period <= 0.0_RKIND) then
         call mpas_log_write("Value for config_basal_mass_bal_seroussi_p
         err = ior(err, 1)
      endif

      ! Modify intercept height for variability parameters
      interceptSer = interceptSer + config_basal_mass_bal_seroussi_ampli
              sin( (2.0_RKIND * pii / config_basal_mass_bal_seroussi_per
                  + 2.0_RKIND * pii * config_basal_mass_bal_seroussi_pha

      ! Initialize before computing
      floatingBasalMassBal(:) = 0.0_RKIND

      do iCell = 1, nCellsSolve

         ! Shut off melt at an arbitrary shallow depth to discourage ice
         if ( (li_mask_is_floating_ice(cellMask(iCell))) .and. (lowerSur
            ! ice is present and floating

            zDraft = lowerSurface(iCell) - config_sea_level
            ! Coefficients for m/yr melt rate (in units of Seroussi figu
            floatingBasalMassBal(iCell) = max(-1.0_RKIND * maxMeltSer, m
               (max(zDraft, sillDepth) - interceptSer)))

         endif   ! ice is present
      enddo   ! iCell

      ! change units from m/yr to kg/m2/s
      floatingBasalMassBal(:) = floatingBasalMassBal(:) * config_ice_den


    end subroutine basal_melt_thwaites_seroussi
!-----------------------------------------------------------------------


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine iceshelf_melt_param_from_temp_profile
!
!> \brief Calculate ice shelf melt rate using parameterization based on 
!> \author Matthew Hoffman, based on parameterization developed by Xylar
!> \date   October 2018
!> \details  Melt rate parameterization by Xylar Asay-Davis used in Thwa
!> in prep. by Hoffman et al.
!> Parameterization takes a ocean temperature profile and sill depth as 
!> The temp. profile is adjusted for cavity temperature behind the sill,
!> assuming constant temp. below the sill depth.
!> Then a local temp profile in the boundary layer is estimated assuming
!> decay from the cavity profile to a plume profile at infinite distance
!> from the grounding line, accounting for the pressure-melt temperature
!> The melt rate is calculated as proportional to the  product of the bo
!> temperature profile and the mean cavity temperature.
!-----------------------------------------------------------------------

    subroutine iceshelf_melt_param_from_temp_profile(nCellsSolve, lowerS
                    config_sea_level, config_ice_density, print_debug, z

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, intent(in) :: nCellsSolve !< number of locally owned cell
      real (kind=RKIND), dimension(:), intent(in) :: lowerSurface !< ice
      integer, dimension(:), intent(in) :: cellMask !< bitmask on cells
      real (kind=RKIND), intent(in) :: config_sea_level, config_ice_dens
      logical, intent(in) :: print_debug
      real(kind=RKIND), intent(in) :: zGL, &  !< mean grounding line ele
                                              !< it's a scalar now, but 
                                      zCavityMax !< depth below which me
      real(kind=RKIND), pointer, intent(in) :: daysSinceStart

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(out) :: floatingBasalMassB
      integer, intent(out) :: err


      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      ! parameters for param.
      real(kind=RKIND), pointer :: slopeDraft !< characteristic slope of
      real(kind=RKIND), pointer :: plumeThickness !< characteristic plum
      real(kind=RKIND), parameter :: E0 = 0.036_RKIND !< entrainment par
      real(kind=RKIND), parameter :: Stanton = 5.9e-4_RKIND !< Stanton n

      ! All depths are written as elevation relative to sea level (negat
      ! variables describing regional profile
      real(kind=RKIND), pointer :: zThermoclineTopBase
         !< depth at top of thermocline (temp assumed constant above thi
      real(kind=RKIND), pointer :: zThermoclineBotBase
         !< depth at bottom of thermocline (temp assumed constant below 
      real(kind=RKIND) :: zThermoclineTop
         !< depth at top of thermocline (temp assumed constant above thi
      real(kind=RKIND) :: zThermoclineBot
         !< depth at bottom of thermocline (temp assumed constant below 
      real(kind=RKIND), pointer :: TThermoclineTop !< temperature at top
      real(kind=RKIND), pointer :: TThermoclineBot !< temperature at bot

      real(kind=RKIND), pointer :: variabilityAmplitude !< amplitude in 
      real(kind=RKIND), pointer :: variabilityPeriod !< period in option
      real(kind=RKIND), pointer :: variabilityPhase !< phase in optional
      real(kind=RKIND) :: depthOffset !< depth offset in thermocline dep

      ! variables that are general to any depth
      real(kind=RKIND), pointer :: zSill !< sill depth
      real(kind=RKIND) :: TSill !< temperature at the sill depth
      real(kind=RKIND) :: TGL !< temperature at grounding line depth
      real(kind=RKIND) :: TFmean !< mean thermal forcing within the cavi
      real(kind=RKIND), pointer :: kappa !< constant for non-local, quad
      ! variables specific to a given depth
      real(kind=RKIND) :: draft !< elevation of ice shelf draft (m)
      real(kind=RKIND) :: Tregional !< regional temperature at given dep
      real(kind=RKIND) :: Tcavity !< temperature in cavity at given dept
      real(kind=RKIND) :: Tfreeze !< freezing temperature at given depth
      real(kind=RKIND) :: Tinfinity !< limit of exponential decay of T a
      real(kind=RKIND) :: Tplume !< temperature in plume at a given dept
      real(kind=RKIND) :: zeta !< length scale of decay of plume tempera

      ! other
      integer :: nLevels
      integer :: iCell, z
      real(kind=RKIND) :: zr

      err = 0

      ! get namelist options
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_m
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_s
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_p
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_d
      ! Get temp. profile parameters
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_t
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_t
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_t
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_t
      ! Get variability parameters
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_v
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_v
      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_v


      ! Account for variability in thermocline depth
      if (variabilityPeriod <= 0.0_RKIND) then
         call mpas_log_write("Value for config_temperature_profile_varia
                 MPAS_LOG_ERR)
         err = ior(err, 1)
      endif
      depthOffset = variabilityAmplitude * sin( (2.0_RKIND * pii / varia
                    + 2.0_RKIND * pii * variabilityPhase)
      zThermoclineTop = zThermoclineTopBase + depthOffset
      zThermoclineBot = zThermoclineBotBase + depthOffset

      ! Calculate variables independent of depth
      zeta = slopeDraft * plumeThickness / (E0 * slopeDraft + Stanton)

      ! calculate temperature at sill
      if (zSill >= zThermoclineTop) then
         TSill = TThermoclineTop
      elseif (zSill <= zThermoclineBot) then
         TSill = TThermoclineBot
      else
         TSill = (TThermoclineTop - TThermoclineBot) * &
                 (zSill - zThermoclineBot) / (zThermoclineTop - zThermoc
      endif
      if (print_debug) then
         call mpas_log_write("kappa=$r, plumeThickness=$r, slopeDraft=$r
                 slopeDraft, zeta/))
         call mpas_log_write("TSill=$r at zSill=$r", realArgs=(/TSill, z
      endif

      ! calculate temperature at GL (allowing for no sill - sill deeper 
      if (zGL < zSill) then
         TGL = TSill
      elseif (zGL >= zThermoclineTop) then
         TGL = TThermoclineTop
      elseif (zGL <= zThermoclineBot) then
         TGL = TThermoclineBot
      else
         TGL = (TThermoclineTop - TThermoclineBot) * &
                 (zGL - zThermoclineBot) / (zThermoclineTop - zThermocli
      endif
      if (print_debug) then
         call mpas_log_write("TGL=$r at zGL=$r", realArgs=(/TGL, zGL/))
      endif

      ! Need to calculate a mean thermal forcing within the plume
      ! Ideally this would be a function of the ice shelf hypsometry,
      ! but for simplicity calculate assuming a linear (ramp) ice shelf 
      ! Average between the GL depth and an arbitrary ice shelf thicknes
      ! (We think that is better than averaging all the way to surface, 
      !  shelf thickness does not match that of the modeled ice shelf.)
      TFmean = 0.0_RKIND
      nLevels = 0
      do z = ceiling(zGL), floor(zCavityMax), 1 ! Discretize in 1 m incr
         zr = real(z, kind=RKIND) ! convert once to real data type
         nLevels = nLevels + 1
         ! calculate Tcavity for this depth (allowing for no sill - sill
         if (zr < zSill) then
            Tcavity = TSill
         elseif (zr >= zThermoclineTop) then
            Tcavity = TThermoclineTop
         elseif (zr <= zThermoclineBot) then
            Tcavity = TThermoclineBot
         else
            Tcavity = (TThermoclineTop - TThermoclineBot) * &
                 (zr - zThermoclineBot) / (zThermoclineTop - zThermoclin
         endif
         ! calculate Tfreeze for this depth
         Tfreeze = ocean_freezing_temperature(zr)
         ! calculate Tinfinity for this depth
         Tinfinity = (E0 * slopeDraft * Tcavity + Stanton * Tfreeze) / (
         ! calculate Tplume for this depth
         Tplume = Tinfinity + (TGL - Tinfinity) * exp(min(-1.0_RKIND * (
         ! now add to sum of TFmean
         TFmean = TFmean + (Tplume - Tfreeze)
      enddo
      ! now find the average
      if (nLevels > 0) then
         TFmean = TFmean / real(nLevels, kind=RKIND)
      else
         call mpas_log_write("iceshelf_melt_param_from_temp_profile foun
               MPAS_LOG_ERR)
         err = ior(err, 1)
      endif
      if (print_debug) then
         call mpas_log_write("TFmean=$r", realArgs=(/TFmean/))
      endif

      ! Now calculate melt rate at each grid cell
      do iCell = 1, nCellsSolve
         if (li_mask_is_floating_ice(cellMask(iCell))) then
            if (lowerSurface(iCell) > -20.0_RKIND) then
               ! Shut off melt at an arbitrary shallow depth to prevent 
               floatingBasalMassBal(iCell) = 0.0_RKIND
            else
               ! Calculate melt rate here
               draft = lowerSurface(iCell) - config_sea_level
               ! calculate Tcavity for this depth (allowing for no sill 
               if (draft < zSill) then
                  Tcavity = TSill
               elseif (draft >= zThermoclineTop) then
                  Tcavity = TThermoclineTop
               elseif (draft <= zThermoclineBot) then
                  Tcavity = TThermoclineBot
               else
                  Tcavity = (TThermoclineTop - TThermoclineBot) * &
                       (draft - zThermoclineBot) / (zThermoclineTop - zT
               endif
               ! calculate Tfreeze for this depth
               Tfreeze = ocean_freezing_temperature(draft)
               ! calculate Tinfinity for this depth
               Tinfinity = (E0 * slopeDraft * Tcavity + Stanton * Tfreez
               ! calculate Tplume for this depth
               Tplume = Tinfinity + (TGL - Tinfinity) * exp(min(-1.0_RKI
               ! now add to sum of TFmean
               floatingBasalMassBal(iCell) = kappa * TFmean * (Tplume - 
               !floatingBasalMassBal(iCell) = Tplume
            endif
         else ! not floating
            floatingBasalMassBal(iCell) = 0.0_RKIND
         endif
      enddo
      floatingBasalMassBal(:) = floatingBasalMassBal(:) * (-1.0_RKIND) *

    end subroutine iceshelf_melt_param_from_temp_profile
!-----------------------------------------------------------------------


    function ocean_freezing_temperature(depth) result(temp)
      real(kind=RKIND), intent(in) :: depth
      real(kind=RKIND), parameter :: Sref = 34.4_RKIND  !< Reference sal
      real(kind=RKIND) :: temp

      ! function to calculate freezing temperature from Jenkins (1991)
      temp = 0.0901_RKIND - 0.0575_RKIND * SRef + 7.61e-4_RKIND * depth

    end function ocean_freezing_temperature
!-----------------------------------------------------------------------


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine calc_iceshelf_draft_info
!
!> \brief Calculate characteristic grounding line and calving front dept
!> \author Matthew Hoffman
!> \date   October 2018
!> \details Grounding line and calving front depths are used by the
!> temperature_profile iceshelf melt method, but must be calculated befo
!> method is called because they require a global reduce.
!> Different options for how to calculated these depths could be impleme
!> For the GL depth, an approximation of the mean depth of deepest speci
!> grounding line is used.  For the CF depth, the mean of the calving fr
!> is used.
!-----------------------------------------------------------------------

    subroutine calc_iceshelf_draft_info(domain, GLdepth, CFdepth, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(out) :: GLdepth !< mean grounding line d
      real (kind=RKIND), intent(out) :: CFdepth !< mean calving front de
      integer, intent(out) :: err

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool

      integer, pointer :: &
           nCellsSolve                 ! number of locally owned cells

      logical, pointer :: &
           config_print_thermal_info   ! if true, print debug info

      real(kind=RKIND), pointer :: &
           config_sea_level ! sea level (m) relative to z = 0

      integer, dimension(:), pointer :: &
           cellMask                    ! bit mask describing whether ice

      real (kind=RKIND), dimension(:), pointer :: lowerSurface ! lower s

      real (kind=RKIND), dimension(:), pointer :: areaCell ! cell area (
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnCell

      real(kind=RKIND) :: sumCFdepth, sumCFarea
      integer :: iCell, jCell
      real(kind=RKIND), dimension(2) :: localCFSums, globalCFSums ! Vars

      real(kind=RKIND), parameter :: binWidth = 10.0_RKIND !< width of d
      real(kind=RKIND), parameter :: binMinimum = -4000.0_RKIND !< depth
      integer, parameter :: nBinsMax = 500 !< Maximum possible number of
                                        !< defined by the previous two v
      integer :: nBins !< number of bins - calculated below
      real(kind=RKIND), dimension(nBinsMax) :: binDepth !< depth in m at
      real(kind=RKIND), dimension(nBinsMax) :: binWeightSum !< sum of ce
      real(kind=RKIND), dimension(nBinsMax) :: binWeightedDepthSum !< we
      real(kind=RKIND), dimension(2*nBinsMax) :: localGLSums, globalGLSu
      real(kind=RKIND) :: cumBinWeightedDepthSum, cumBinWeightSum !< cum
      real(kind=RKIND) :: totalBinWeight !< sum of weights in all bins
      real(kind=RKIND), pointer :: weightThreshold !< fraction of deepes

      integer :: indexBin


      err = 0

      call mpas_pool_get_config(liConfigs, 'config_temperature_profile_G

      ! need to first determine bin info (could happen on init, but chea
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      nBins = ceiling((config_sea_level - binMinimum) / binWidth)  ! rou
      do indexBin = 1, nBins
         binDepth = binMinimum + real(indexBin-1, kind=RKIND) * binWidth
      enddo

      ! Calculate average GL and CF depths on this processor, looping ov
      ! Note that these are somewhat approximate calculations.
      ! Note that the GL in cellMask includes grounded cells next to ope
      ! which we do NOT want included, so instead we here identify the G
      ! cells that are floating and have a grounded neighbor.
      ! (Also, the GL cell mask identifies the last grounded cell, not t
      ! which also isn't what we want.)
      ! Also, ideally the weighted average for GL and CF depths would be
      ! based on GL and CF lengths.  That is substantially more work for
      ! expected improvement (and we would have to make a decision about
      ! assign to edges), so I instead use cell area weighted averages.
      ! The GL and CF depths do not need to be highly accurate, so these
      ! are assumed to be fine.
      binWeightSum(:) = 0.0_RKIND
      binWeightedDepthSum(:) = 0.0_RKIND
      sumCFdepth = 0.0_RKIND
      sumCFarea = 0.0_RKIND
      ! init bins for GL calcs
      ! block loop
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSur
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol

         do iCell = 1, nCellsSolve
            ! First calc. GL stat
            if (li_mask_is_floating_ice(cellMask(iCell)) .and. li_mask_i
               ! See if a neighbor is grounded ice
               do jCell = 1, nEdgesOnCell(iCell)
                  if (li_mask_is_grounded_ice(cellMask(cellsOnCell(jCell
                     ! check for reasonable values first
                     if (lowerSurface(iCell) < binMinimum) then
                        call mpas_log_write("calc_iceshelf_draft_info fo
                              "depth of $r.  Adjust binMinimum and relat
                              MPAS_LOG_ERR, realArgs = (/binMinimum/))
                        err = ior(err, 1)
                        return
                     elseif (lowerSurface(iCell) > config_sea_level) the
                        call mpas_log_write("calc_iceshelf_draft_info fo
                                // "  Adjust hard-coded parameters and r
                        err = ior(err, 1)
                        return
                     endif
                     ! Find which bin this location falls in
                     indexBin = floor((lowerSurface(iCell) - binMinimum)


                     ! Use the sqrt of cell area as the weighting functi
                     binWeightedDepthSum(indexBin) = binWeightedDepthSum
                     binWeightSum(indexBin) = binWeightSum(indexBin) + s
                     !call mpas_log_write("GL cell: $i, $r, $r", intArgs
                     !realArgs=(/lowerSurface(iCell), areaCell(iCell)/))
                     exit  ! skip the rest of the loop around neighbors
                  endif
               enddo
            endif
            ! Now calc. CF stat
            if (li_mask_is_floating_ice(cellMask(iCell)) .and. li_mask_i
               ! accumulate area-weighted CF depth and area
               sumCFdepth = sumCFdepth + lowerSurface(iCell) * areaCell(
               sumCFarea = sumCFarea + areaCell(iCell)
            endif
         enddo

         block => block % next
      enddo   ! associated(block)

      ! --- Global reduction for GL stat ---
      ! pack communication array
      localGLSums(1:nBins) = binWeightedDepthSum(1:nBins)
      localGLSums(nBins+1:2*nBins) = binWeightSum(1:nBins)
      ! global reduction
      call mpas_dmpar_sum_real_array(domain % dminfo, 2*nBins, localGLSu
      ! unpack communication array
      binWeightedDepthSum(1:nBins) = globalGLSums(1:nBins)
      binWeightSum(1:nBins) = globalGLSums(nBins+1:2*nBins)
      ! sum up through bins until threshold is reached
      totalBinWeight = sum(binWeightSum(1:nBins))
      if (totalBinweight > 0.0_RKIND) then
         cumBinWeightedDepthSum = 0.0_RKIND
         cumBinWeightSum = 0.0_RKIND
         do indexBin = 1, nBins
            cumBinWeightedDepthSum = cumBinWeightedDepthSum + binWeighte
            cumBinWeightSum = cumBinWeightSum + binWeightSum(indexBin)
            ! check if we've reached threshold
            if (cumBinWeightSum / totalBinweight > weightThreshold) then
               ! We reached the desired threshold of deepest samples.  M
               GLdepth = cumBinWeightedDepthSum / cumBinWeightSum
               exit  ! skip the rest of the loop over bins
            endif
         enddo
      else
              ! Most likely situation: no GL!  So do nothing.
      endif

      ! --- Global reduction for CF stat ---
      localCFSums = (/sumCFdepth, sumCFarea/)
      ! sum up over all procs
      call mpas_dmpar_sum_real_array(domain % dminfo, 2, localCFSums(:),
      if (globalCFSums(2) > 0.0_RKIND) then
         CFdepth = globalCFSums(1) / globalCFSums(2)
      else
         CFdepth = 0.0_RKIND
      endif

    end subroutine calc_iceshelf_draft_info
!-----------------------------------------------------------------------


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine iceshelf_melt_ismip6
!
!> \brief Calculate ice shelf melt rate using parameterization from ISMI
!> \author Matthew Hoffman
!> \date   July 2019
!> \details
!> http://www.climate-cryosphere.org/wiki/index.php?title=ISMIP6-Project
!> It is a quadratic method of the form:
!> melt = gamma * physicalconstant * (TF(x,z,y_draft) + deltaT_basin) * 
!> where TF is local thermal forcing at each grid cell and <TF> is the m
!> thermal forcing for all of the ice shelf grid cells in an entire basi
!-----------------------------------------------------------------------

    subroutine iceshelf_melt_ismip6(domain, err)

      use li_constants, only: oceanFreezingTempDepthDependence

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err


      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: iCell
      integer, pointer :: nOceanLayers
      integer :: ksup, kk, kinf
      integer, pointer :: nCellsSolve
      real(kind=RKIND), pointer :: rhoi, rhosw
      real (kind=RKIND), pointer :: invalid_value_TF
      real(kind=RKIND) :: cste
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool
      real (kind=RKIND), dimension(:,:), pointer :: TFocean3d
      real (kind=RKIND), dimension(:), pointer :: zOcean
      real (kind=RKIND), dimension(:), pointer :: TFdraft
      real (kind=RKIND), dimension(:), pointer :: deltaT
      real (kind=RKIND), dimension(:), pointer :: ismip6shelfMelt_offset
      integer, dimension(:), pointer :: basinNumber
      real (kind=RKIND), dimension(:), pointer :: lowerSurface
      real (kind=RKIND), dimension(:), pointer :: areaCell
      real (kind=RKIND), dimension(:), allocatable :: mean_TF, IS_area
      integer, parameter :: maxNumBasins = 32
      integer, dimension(:), pointer :: cellMask, indexToCellID
      real(kind=RKIND), dimension(maxNumBasins*2) :: localSums, globalSu
      real (kind=RKIND), pointer :: gamma0
      real (kind=RKIND), dimension(:), pointer :: floatingBasalMassBal
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      integer, dimension(:), pointer :: connectedOceanMask
      real (kind=RKIND) :: coef
      integer :: i

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhosw
      call mpas_pool_get_config(liConfigs, 'config_invalid_value_TF', in
      cste = (rhosw*cp_seawater/(rhoi*latent_heat_ice))**2  ! in K^(-2)

      allocate(mean_TF(maxNumBasins))
      allocate(IS_area(maxNumBasins))

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         
         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nISMIP6OceanLayers', nO
         call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCell

         ! Get 3d thermal forcing (had to be read-in)
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_3dTherm
         
         ! Get bed topography
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         
         ! Get z-coords for ocean data
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zOcean'

         ! Get basin numbers
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_basin',

! NOTE: Would need to do a global max for this check to work
!         if (maxval(basinNumber)+1 > maxNumBasins) then
!            call mpas_log_write("Field ismip6shelfMelt_basin contains a
!               "for maxNumBasins in iceshelf_melt_ismip6.  Please adjus
!               MPAS_LOG_ERR)
!         end if

         ! Get shelf draft and mask
         call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSur
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(geometryPool, 'connectedOceanMask', co

         ! Get TFdraft field that we will calculate
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_TFdraft

         mean_TF(:) = 0.d0
         IS_area(:) = 0.d0

         ! Check zOcean for valid values
         if (minval(zOcean) >= 0.0_RKIND) then
            call mpas_log_write("Invalid value for zOcean. It should hav
                                MPAS_LOG_ERR)
            err = ior(err, 1)
         endif
         if (maxval(zOcean) > 0.0_RKIND) then
            call mpas_log_write("Invalid value for zOcean. It should hav
                                MPAS_LOG_ERR)
            err = ior(err, 1)
         endif

         do iCell = 1, nCellsSolve

            if ( li_mask_is_floating_ice(cellMask(iCell)) .and. (connect
               ! 1 -  Linear interpolation of the thermal forcing on the
               ksup=0
               do kk=1,nOceanLayers
                  if ( zOcean(kk) >= lowerSurface(iCell) )  ksup = kk
               enddo

               kinf = ksup + 1
                
               !call mpas_log_write("kinf=$i, zOcean(kinf)=$r, TFocean3d
               !        intArgs=(/kinf/))
               !call mpas_log_write("ksup=$i, zOcean(ksup)=$r, TFocean3d
               !        intArgs=(/ksup/))

               ! check if any invalid TFocean3d value is used for calcul
               if (ksup >= 1) then
                  if (li_is_tf_invalid(TFocean3d(ksup, iCell))) then
                     call mpas_log_write("iceshelf_melt_ismip6: Invalid 
                        "ksup=$i TFocean3d(ksup, iCell)=$r indexToCellID
                        intArgs=(/ksup,  indexToCellID(iCell)/), &
                        realArgs=(/TFocean3d(ksup, iCell) /) )
                     err = ior(err, 1)
                  endif
               endif

               if (ksup == 0) then
                  ! For depths shallower than shallowest layer center, u
                  TFdraft(iCell) = TFocean3d(1, iCell)
               elseif (ksup == nOceanLayers) then
                  ! Use deepest layer corrected for Tfreeze for depths b
                  TFdraft(iCell) = TFocean3d(nOceanLayers, iCell) - &
                     (zOcean(nOceanLayers) - lowerSurface(iCell)) * ocea
               else
                  if (zOcean(kinf) < bedTopography(iCell)) then
                     ! Use deepest ocean cell corrected for Tfreeze wher
                     ! lowerSurface is below that cell center
                     TFdraft(iCell) = TFocean3d(ksup, iCell) - &
                        (zOcean(ksup) - lowerSurface(iCell)) * oceanFree
                  else
                     ! for depths between the first and last layer cente
                     TFdraft(iCell) = ( (zOcean(ksup)-lowerSurface(iCell
                        + (lowerSurface(iCell)-zOcean(kinf)) * TFocean3d
                  endif
               endif

               ! 2 -  Mean Thermal forcing in individual basins (NB: for
               mean_TF(basinNumber(iCell)+1) = mean_TF(basinNumber(iCell
               IS_area(basinNumber(iCell)+1) = IS_area(basinNumber(iCell

            else
               TFdraft(iCell) = 0.d0
            endif
         enddo

         block => block % next
      enddo   ! associated(block)

      ! global sum mean_TF and IS_area
      localSums(1:maxNumBasins) = mean_TF(:)
      localSums(maxNumBasins+1:2*maxNumBasins) = IS_area(:)
      call mpas_dmpar_sum_real_array(domain % dminfo, 2*maxNumBasins, lo
      mean_TF(:) = globalSums(1:maxNumBasins)
      IS_area(:) = globalSums(maxNumBasins+1:2*maxNumBasins)
      do i = 1, maxNumBasins
         if (IS_area(i) > 0.0_RKIND) then
            mean_TF(i) = mean_TF(i) / IS_area(i) ! actual mean TF per ba
            call mpas_log_write("basin=$i, mean_TF=$r", intArgs=(/i-1/),
         else ! avoid divide by zero for invalid indices
            mean_TF(i) = 0.0_RKIND
         endif
      enddo


      ! Now calculate melt rate
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol

         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_gamma0'
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_basin',
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_TFdraft
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_deltaT'
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_offset'
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', 
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

         call mpas_log_write("iceshelf_melt_ismip6: gamma0=$r", realArgs
         floatingBasalMassBal(:) = 0.0_RKIND
         coef = gamma0 * cste / scyr * rhoi
         do iCell = 1, nCellsSolve
            if ( li_mask_is_floating_ice(cellMask(iCell)) .and. (connect
               floatingBasalMassBal(iCell) = -1.0_RKIND * coef * (TFdraf
                  abs(mean_TF(basinNumber(iCell)+1) + deltaT(iCell)) + i
            endif
         enddo

         block => block % next
      enddo   ! associated(block)

      deallocate(mean_TF)
      deallocate(IS_area)

    end subroutine iceshelf_melt_ismip6
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine iceshelf_melt_ismip7
!
!> \brief Calculate ice shelf melt rate with the ISMIP7 local quadratic 
!> \author Xylar Asay-Davis
!> \date   September 2026
!> \details
!> The "quadratic, local" melt parameterization recommended for ISMIP7,
!> revised by Burgard et al. (2022) from the ISMIP6 form of Jourdain et 
!> (2020), following the velocity scale of Jenkins et al. (2018):
!>
!>   m = K sin(theta) (rho_o/rho_i) (c_o/L_i)^2 beta_S S_loc
!>       (g / (2 |f|)) |TF_loc| TF_loc
!>
!> where m is the melt rate in m of ice per second, TF_loc is the therma
!> forcing at the ice draft, S_loc the salinity there, theta the ice-dra
!> slope, and K the calibration parameter.
!>
!> The algorithm is taken from the ISMIP7 protocol, but the physical con
!> are MALI's own -- cp_seawater, latent_heat_ice, gravity and the ice a
!> ocean densities come from li_constants and the namelist, not from the
!> protocol's reference implementation.  Those differ slightly (that
!> implementation uses L_i = 334 kJ/kg against MALI's 335, and g = 9.81
!> against 9.80616), so melt here differs from it by a few tenths of a p
!> at the same K.  That is well inside the parametric spread the calibra
!> explores, and K absorbs any constant offset in any case; agreement wi
!> reference implementation is a sanity check, not a requirement.
!>
!> Only the *local* form, Eq. (1), is provided: the salinity and the |TF
!> amplitude are local values, so no global reduction is needed.
!>
!> The protocol also permits the semi-local form of Eq. (2), which repla
!> both with shelf- or basin-wide averages.  That is deliberately not
!> implemented, and should not be added without reading this.  With the
!> salinity held constant it is *algebraically identical* to the ISMIP6
!> non-local method already in this module: both are
!> C * (TF_loc + dT) * |<TF> + dT|, differing only in how the constant C
!> decomposed, so every K has an exactly equivalent gamma0.  With a basi
!> salinity the two differ by under 1% per basin, which the per-basin dT
!> absorbs.  Implementing it would add a second code path, and a global
!> reduction, to compute what iceshelf_melt_ismip6 already computes; use
!> config_basal_mass_bal_float = 'ismip6' for that behaviour.
!>
!> The local form is the one that genuinely differs: replacing |<TF>| wi
!> |TF_loc| changes the spatial pattern of melt in a way no per-basin co
!> can reproduce.
!>
!> The basin-wide temperature correction ismip6shelfMelt_deltaT is appli
!> wherever the thermal forcing appears, as protocol Sect. 4.2.1 prescri
!> exactly as in iceshelf_melt_ismip6.  It defaults to zero, which is wh
!> calibration uses -- fitting dT_b before K leaves the parameter bounds
!> unconstrained -- but production runs are expected to use non-zero val
!>
!> Melt is exactly linear in K, since dT_b does not depend on it.  That 
!> lets dT_b be fitted after K rather than jointly with it.
!>
!> The slope and the Coriolis parameter are taken as constants, matching
!> reference implementation the ISMIP7 protocol calibrated against.  Wit
!> constant slope, sin(theta) is simply a dimensionless coefficient
!> multiplying K -- only the product affects the melt -- and it is kept
!> separate only so that K stays comparable with published values.  A
!> *locally varying* slope, which Eq. (1) also permits, is deliberately 
!> implemented: MALI-Dev/E3SM PR #48 tried that on the ISMIP6 method and
!> a feedback between basal slope and melt rate that melted holes in ice
!> shelves as thermal forcing rose.  K also absorbs the slope and the Co
!> parameter, so a K calibrated with one convention must be used with th
!> same convention.
!>
!> Melt is exactly linear in K for a fixed geometry, which is what allow
!> calibration ensemble to use one model run per ocean state rather than
!> per parameter value.
!
!-----------------------------------------------------------------------

    subroutine iceshelf_melt_ismip7(domain, err)

      use li_constants, only: oceanFreezingTempDepthDependence

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: iCell, ksup, kinf, kk
      integer, pointer :: nOceanLayers, nCellsSolve
      real (kind=RKIND), pointer :: rhoi, rhosw
      real (kind=RKIND), pointer :: sinSlope, coriolis
      real (kind=RKIND), pointer :: meltK
      real (kind=RKIND), pointer :: constSalinity
      character (len=StrKIND), pointer :: salinitySource
      logical :: useDataSalinity
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool
      real (kind=RKIND), dimension(:,:), pointer :: TFocean3d, Socean3d
      real (kind=RKIND), dimension(:), pointer :: zOcean
      real (kind=RKIND), dimension(:), pointer :: TFdraft, Sdraft
      real (kind=RKIND), dimension(:), pointer :: deltaT
      real (kind=RKIND), dimension(:), pointer :: lowerSurface
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: floatingBasalMassBal
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, dimension(:), pointer :: cellMask, indexToCellID
      integer, dimension(:), pointer :: connectedOceanMask
      real (kind=RKIND) :: coef, wDeep, wShallow, TF_local

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhosw
      call mpas_pool_get_config(liConfigs, 'config_ismip7_melt_sin_slope
      call mpas_pool_get_config(liConfigs, 'config_ismip7_melt_coriolis'
      call mpas_pool_get_config(liConfigs, 'config_ismip7_melt_salinity'
      call mpas_pool_get_config(liConfigs, 'config_ismip7_melt_salinity_

      if (coriolis <= 0.0_RKIND) then
         call mpas_log_write("iceshelf_melt_ismip7: config_ismip7_melt_c
         err = ior(err, 1)
         return
      endif

      if (trim(salinitySource) == 'data') then
         useDataSalinity = .true.
      elseif (trim(salinitySource) == 'constant') then
         useDataSalinity = .false.
         if (constSalinity <= 0.0_RKIND) then
            call mpas_log_write("iceshelf_melt_ismip7: config_ismip7_mel
            err = ior(err, 1)
            return
         endif
      else
         call mpas_log_write("iceshelf_melt_ismip7: config_ismip7_melt_s
            "'constant' or 'data', but is '" // trim(salinitySource) // 
         err = ior(err, 1)
         return
      endif

      call mpas_log_write("iceshelf_melt_ismip7: local form, Eq. (1)")
      if (useDataSalinity) then
         call mpas_log_write("iceshelf_melt_ismip7: salinity from ismip7
            "interpolated to the ice draft")
      else
         call mpas_log_write("iceshelf_melt_ismip7: constant salinity S=
      endif

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nISMIP6OceanLayers', nO
         call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCell

         ! K is read from the parameter input stream, like gamma0 for th
         ! ISMIP6 method, so that one parameter file carries a complete
         ! calibration.  Its Registry default is zero, which would silen
         ! zero the melt field, so a missing value is an error here.
         call mpas_pool_get_array(geometryPool, 'ismip7shelfMelt_K', mel
         if (meltK <= 0.0_RKIND) then
            call mpas_log_write("iceshelf_melt_ismip7: ismip7shelfMelt_K
               "supplied through an input stream, as ismip6shelfMelt_gam
               MPAS_LOG_ERR, realArgs=(/meltK/))
            err = ior(err, 1)
            return
         endif

         ! coef collects every factor in the melt expression except the
         ! salinity and the two thermal-forcing factors, grouped as in
         ! protocol Eq. (1):
         !   K sin(theta) (rho_o/rho_i) (c_o/L_i)^2 beta_S (g / (2 |f|))
         ! Multiplying coef by S * |TF| * TF gives the melt rate in m of
         ! per second; the trailing factor of rho_i then converts that t
         ! kg m^-2 s^-1 that MALI uses.
         !
         ! The two rho_i therefore cancel and the melt is independent of
         ! ice density.  Both are kept explicit so the expression can be
         ! against Eq. (1); do not "simplify" by dropping one of them.  
         ! protocol's own worked example takes 917 in the formula and 91
         ! the conversion, so they do not quite cancel there.)
         coef = meltK * sinSlope * (rhosw / rhoi) &
              * (cp_seawater / latent_heat_ice)**2 &
              * haline_contraction_coeff &
              * gravity / (2.0_RKIND * abs(coriolis)) &
              * rhoi

         call mpas_log_write("iceshelf_melt_ismip7: K=$r, sin(slope)=$r,
            realArgs=(/meltK, sinSlope, coriolis/))

         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_3dTherm
         call mpas_pool_get_array(geometryPool, 'ismip7shelfMelt_3dSalin
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zOcean'
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_TFdraft
         call mpas_pool_get_array(geometryPool, 'ismip7shelfMelt_Sdraft'
         call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSur
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', 
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'connectedOceanMask', co
         call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_deltaT'

         floatingBasalMassBal(:) = 0.0_RKIND

         ! Check zOcean for valid values
         if (minval(zOcean) >= 0.0_RKIND) then
            call mpas_log_write("iceshelf_melt_ismip7: Invalid zOcean.  
               "but min value >= 0.0 was found", MPAS_LOG_ERR)
            err = ior(err, 1)
         endif

         do iCell = 1, nCellsSolve

            if ( li_mask_is_floating_ice(cellMask(iCell)) .and. (connect

               ! Locate the ocean layer centres bracketing the ice draft
               ! scheme matches iceshelf_melt_ismip6 so that the two met
               ! sample the same forcing at the same depths.
               ksup = 0
               do kk = 1, nOceanLayers
                  if ( zOcean(kk) >= lowerSurface(iCell) )  ksup = kk
               enddo
               kinf = ksup + 1

               if (ksup >= 1) then
                  if (li_is_tf_invalid(TFocean3d(ksup, iCell))) then
                     call mpas_log_write("iceshelf_melt_ismip7: Invalid 
                        "ksup=$i TFocean3d(ksup, iCell)=$r indexToCellID
                        intArgs=(/ksup, indexToCellID(iCell)/), &
                        realArgs=(/TFocean3d(ksup, iCell)/) )
                     err = ior(err, 1)
                  endif
               endif

               if (ksup == 0) then
                  ! Above the shallowest layer centre, use the shallowes
                  TFdraft(iCell) = TFocean3d(1, iCell)
                  Sdraft(iCell) = Socean3d(1, iCell)
               elseif (ksup == nOceanLayers) then
                  ! Below the deepest layer centre, use the deepest laye
                  ! the freezing point corrected for depth.  Salinity is
                  ! as the deepest value, with no depth correction.
                  TFdraft(iCell) = TFocean3d(nOceanLayers, iCell) - &
                     (zOcean(nOceanLayers) - lowerSurface(iCell)) * ocea
                  Sdraft(iCell) = Socean3d(nOceanLayers, iCell)
               else
                  if (zOcean(kinf) < bedTopography(iCell)) then
                     ! The layer below the draft is beneath the bed, so 
                     ! deepest ocean layer corrected for the freezing po
                     TFdraft(iCell) = TFocean3d(ksup, iCell) - &
                        (zOcean(ksup) - lowerSurface(iCell)) * oceanFree
                     Sdraft(iCell) = Socean3d(ksup, iCell)
                  else
                     ! Between layer centres, interpolate linearly in de
                     ! The further the draft is below the shallower cent
                     ! more weight the deeper layer gets.
                     wDeep = (zOcean(ksup) - lowerSurface(iCell)) / (zOc
                     wShallow = (lowerSurface(iCell) - zOcean(kinf)) / (
                     TFdraft(iCell) = wDeep * TFocean3d(kinf, iCell) + w
                     Sdraft(iCell) = wDeep * Socean3d(kinf, iCell) + wSh
                  endif
               endif

               ! With a constant salinity the interpolated value is disc
               ! The interpolation above is deliberately left alone rath
               ! than made conditional, so that its four code paths stay
               ! exactly as they were verified against the protocol's
               ! reference implementation.
               if (.not. useDataSalinity) then
                  Sdraft(iCell) = constSalinity
               endif

               ! The basin-wide temperature correction is applied wherev
               ! thermal forcing appears, as protocol Sect. 4.2.1 prescr
               ! melt rates are calculated using TF_loc + dT_b instead o
               ! TF_loc.  This matches iceshelf_melt_ismip6.
               TF_local = TFdraft(iCell) + deltaT(iCell)

               ! Protocol Eq. (1).  Negative floatingBasalMassBal is mel
               ! so the sign is flipped relative to the melt rate m.  Me
               ! where TF > 0 and refreezing where TF < 0 follows from t
               ! |TF| TF factor keeping the sign of the local TF.
               floatingBasalMassBal(iCell) = -1.0_RKIND * coef * Sdraft(
                  * abs(TF_local) * TF_local

            else
               TFdraft(iCell) = 0.0_RKIND
               Sdraft(iCell) = 0.0_RKIND
            endif
         enddo

         block => block % next
      enddo   ! associated(block)

    end subroutine iceshelf_melt_ismip7
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  !  routine grounded_face_melt_ismip6
!
!> \brief Calculate grounded glacier submarine melt rate using parameter
!> \author Trevor Hillebrand
!> \date   April 2020
!> \details
!> http://www.climate-cryosphere.org/wiki/index.php?title=ISMIP6-Project
!> https://www.the-cryosphere.net/14/985/2020/tc-14-985-2020.pdf
!> https://agupubs-onlinelibrary-wiley-com.lanl.idm.oclc.org/doi/full/10
!> Melt parameterization of the form:
!> melt_rate = (A * h * q_sg^alpha + B) * TF^beta
!> where TF is local thermal forcing at each grid cell, h is water depth
!> q_sg is subglacial water glux in m/day. Default values A = 3e-4, alph
!> beta=1.18
!-----------------------------------------------------------------------


    subroutine grounded_face_melt_ismip6(domain, applyToGrounded, &
                    applyToFloating, applyToGroundingLine, err)

      use li_calving
      use li_constants, only: oceanFreezingTempDepthDependence

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object
      logical, intent(in) :: applyToFloating, applyToGrounded, applyToGr
      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: iCell, iNeighbor, iEdge, nEmptyNeighbors
      real (kind=RKIND), pointer :: rhoi
      integer, pointer :: nCells, nISMIP6OceanLayers
      integer, dimension(:,:), pointer :: cellsOnCell, edgesOnCell
      real (kind=RKIND) :: waterDepth
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, velocity
      real (kind=RKIND), pointer :: seaLevel
      real (kind=RKIND), pointer :: faceMeltingCFLdt
      real (kind=RKIND), pointer :: dtFaceMeltingCFLratio
      real (kind=RKIND), dimension(:), pointer :: thickness, faceMelting
      real (kind=RKIND), dimension(:), pointer :: bedTopography
      real (kind=RKIND), dimension(:), pointer :: lowerSurface
      real (kind=RKIND), dimension(:), pointer :: TFocean, ismip6Runoff
      real (kind=RKIND), dimension(:,:), pointer :: ismip6shelfMelt_3dTh
      real (kind=RKIND), dimension(:), pointer :: ismip6shelfMelt_deltaT
      real (kind=RKIND), dimension(:), pointer :: zOcean
      real (kind=RKIND), dimension(:,:), pointer :: zBndsOcean
      real (kind=RKIND), dimension(:), pointer :: areaCell
      integer, dimension(:), pointer :: cellMask, edgeMask, nEdgesOnCell
      real (kind=RKIND), pointer :: aSubglacial ! param A
      real (kind=RKIND), pointer :: alphaSubglacial ! param alpha
      real (kind=RKIND), pointer :: B ! param B
      real (kind=RKIND), pointer :: betaTF ! param beta
      real (kind=RKIND), pointer :: addTFocean ! adjust ocean thermal fo
      real (kind=RKIND), pointer :: config_uniform_face_melt_rate
      character(len=StrKIND), pointer :: config_front_mass_bal_grounded
      logical, pointer :: config_use_3d_thermal_forcing_for_face_melt
      real (kind=RKIND), parameter :: secPerDay = 86400.0_RKIND
      real (kind=RKIND), parameter :: rhow = 1000.0_RKIND ! subglacial r
      real (kind=RKIND), dimension(:), pointer :: faceMeltSpeed
      real (kind=RKIND), dimension(:), allocatable :: faceMeltSpeedVertA
                                                                !to pass
                                                                !because
      character(len=StrKIND), pointer :: config_TF_vertical_calc
      real (kind=RKIND), pointer :: invalid_value_TF
      logical :: validTF
      logical, pointer :: config_calculate_thermal_forcing
      logical, pointer :: config_ocean_data_extrapolation
      integer, pointer :: config_ocean_data_extrap_ncells_extra
      real (kind=RKIND) :: dzAccumulated, dz
      integer :: err_tmp, kk, iLayer

      err = 0
      call mpas_log_write('Starting face melt routine')

      ! Get sea level, bedTopography, ice density
      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_sea_level', seaLevel)

      ! Get melt parameters
      call mpas_pool_get_config(liConfigs, 'config_beta_ocean_thermal_fo
      call mpas_pool_get_config(liConfigs, 'config_alpha_subglacial_disc
      call mpas_pool_get_config(liConfigs, 'config_subglacial_discharge_
      call mpas_pool_get_config(liConfigs, 'config_subglacial_discharge_
      call mpas_pool_get_config(liConfigs, 'config_add_ocean_thermal_for
      call mpas_pool_get_config(liConfigs, 'config_uniform_face_melt_rat
      call mpas_pool_get_config(liConfigs, 'config_front_mass_bal_ground
      call mpas_pool_get_config(liConfigs, 'config_use_3d_thermal_forcin
      call mpas_pool_get_config(liConfigs, 'config_invalid_value_TF', in
      call mpas_pool_get_config(liConfigs, 'config_calculate_thermal_for
      call mpas_pool_get_config(liConfigs, 'config_TF_vertical_calc', co

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(geometryPool, 'ismip6_2dThermalForcing
         call mpas_pool_get_array(geometryPool, 'ismip6Runoff', ismip6Ru

         ! Get mesh and geometry arrays
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
         call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSur
         call mpas_pool_get_array(geometryPool, 'faceMeltingThickness', 
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'faceMeltSpeed', faceMel
         call mpas_pool_get_array(geometryPool, 'faceMeltingCFLdt', face
         call mpas_pool_get_array(geometryPool, 'dtFaceMeltingCFLratio',

         if ( config_use_3d_thermal_forcing_for_face_melt ) then
            call mpas_pool_get_dimension(meshPool, 'nISMIP6OceanLayers',
            call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_3dTh
            call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zOce
            call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_delt
            call mpas_pool_get_array(geometryPool, 'ismip6shelfMelt_zBnd

            ! Check for option incompatibility - apply_ablation routine 
            call mpas_pool_get_config(liConfigs, 'config_ocean_data_extr
            call mpas_pool_get_config(liConfigs, 'config_ocean_data_extr
            if (config_ocean_data_extrapolation .and. (config_ocean_data
               call mpas_log_write("If config_front_mass_bal_grounded='i
                                   "and config_ocean_data_extrapolation=
                                   "then config_ocean_data_extrap_ncells
               err = ior(err, 1)
               return
            endif


               !Consolidate 3d profile to 2d depending on parameterizati
               if (config_TF_vertical_calc == 'average' ) then
                  
                  ! Depth weighted average
                  TFocean(:) = 0.0_RKIND
                  do iCell = 1, nCells
                     if (bedTopography(iCell) < 0.0_RKIND) then
                        kk = 1
                        ! Find deepest zOcean above ocean floor
                        do while ( (zOcean(kk) >= bedTopography(iCell)) 
                           kk = kk + 1
                        enddo
                        ! If bed is shallower than first layer, use TF f
                        if (kk == 1) then
                           TFocean(iCell) = ismip6shelfMelt_3dThermalFor
                          
                        ! For all other bed depths, average between surf
                        ! layer just above bed depth. All cells above ba
                        ! are already defined as valid.
                        else
                           dzAccumulated = 0.0_RKIND
                           do iLayer = 1, kk
                              if (zOcean(iLayer) >= bedTopography(iCell)
                                dz = zBndsOcean(2,iLayer) - zBndsOcean(1
                                TFocean(iCell) = (TFocean(iCell) * dzAcc
                                        / (dzAccumulated + dz)
                                dzAccumulated = dzAccumulated + dz
                              endif
                           enddo
                        endif
                     endif
                  enddo

               elseif (config_TF_vertical_calc == '200-500') then
                  ! Depth-weighted average of valid cells between 200-50
                  TFocean(:) = 0.0_RKIND
                  do iCell = 1, nCells
                     if (bedTopography(iCell) < 0.0_RKIND) then 
                        dzAccumulated = 0.0_RKIND
                        validTF = .false.
                        do iLayer = 1, nISMIP6OceanLayers
                           if ( (zOcean(iLayer) <= -200.0_RKIND) .and. (
                                 .and. (.not. li_is_tf_invalid(ismip6she
                              
                              dz = zBndsOcean(2,iLayer) - zBndsOcean(1,i
                              TFocean(iCell) = (TFocean(iCell) * dzAccum
                                   / (dzAccumulated + dz)
                              dzAccumulated = dzAccumulated + dz
                              validTF = .true.
                        
                           endif
                        enddo
                        if (.not. validTF) then
                           TFocean(iCell) = invalid_value_TF
                        endif
                     endif
                  enddo

               elseif (config_TF_vertical_calc == 'seafloor') then
                  ! Define 2d TF at seafloor
                  TFocean(:) = 0.0_RKIND
                  do iCell = 1, nCells
                     if (bedTopography(iCell) < 0.0_RKIND) then
                        kk = 1
                        ! Find deepest zOcean above ocean floor
                        do while ( (zOcean(kk) >= bedTopography(iCell)) 
                           kk = kk + 1
                        enddo
                        ! If bed is shallower than first layer, use TF f
                        if (kk == 1) then
                           TFocean(iCell) = ismip6shelfMelt_3dThermalFor
                        
                        elseif (kk == nISMIP6OceanLayers) then
                           ! If bed is deeper than the bottom ocean laye
                           ! TF from the bottom layer adjusted for depth
                           ! dependence
                           TFocean(iCell) = ismip6shelfMelt_3dThermalFor
                                   ((zOcean(kk) - bedTopography(iCell)) 
                        else
                           ! For all other bed depths, use layer TF adju
                           ! depth dependence
                           TFocean(iCell) = ismip6shelfMelt_3dThermalFor
                                   ((zOcean(kk-1) - bedTopography(iCell)
                        endif
                     endif
                  enddo
               else
                  call mpas_log_write("Unknown config_TF_vertical_calc s
                  err = ior(err, 1)
               endif
         
               TFocean = TFocean + ismip6shelfMelt_deltaT !apply dT corr
         endif

         faceMeltSpeed(:) = 0.0_RKIND
         allocate(faceMeltSpeedVertAvg(nCells+1))
         faceMeltSpeedVertAvg(:) = 0.0_RKIND

       ! Calculate face melting for each cell
         do iCell = 1, nCells

            if ( bedTopography(iCell) < 0.0_RKIND ) then
                waterDepth = seaLevel - bedTopography(iCell)
            else
                waterDepth = 0.0_RKIND
            endif

            if (trim(config_front_mass_bal_grounded) == 'ismip6') then
                ! Calculate ice front melt rate at each cell
               faceMeltSpeed(iCell) = (aSubglacial * waterDepth * & ! m 
                         (ismip6Runoff(iCell) / rhow * secPerDay)**alpha
                         + B) *  max(0.0_RKIND, TFocean(iCell) + addTFoc
            elseif (trim(config_front_mass_bal_grounded) == 'uniform') t
                   faceMeltSpeed(iCell) = config_uniform_face_melt_rate
            endif

         enddo

         where ( (thickness > 0.0_RKIND) .and. (lowerSurface < 0.0_RKIND
               faceMeltSpeedVertAvg(:) = faceMeltSpeed(:) * abs(lowerSur
         end where

         call mpas_log_write("calling li_apply_front_ablation_velocity f
         ! Distribute melt among neighbors
         call li_apply_front_ablation_velocity(meshPool, geometryPool, v
                                            faceMeltingThickness, faceMe
                                            applyToFloating, applyToGrou
                                            maxDt=faceMeltingCFLdt, CFLr
         err = ior(err, err_tmp)


         block => block % next
      enddo    ! associated(block)

    deallocate(faceMeltSpeedVertAvg)

    end subroutine grounded_face_melt_ismip6
!-----------------------------------------------------------------------


  !*********************************************************************
  end module li_iceshelf_melt

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||


