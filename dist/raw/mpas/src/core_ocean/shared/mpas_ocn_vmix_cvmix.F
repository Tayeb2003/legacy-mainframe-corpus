!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vmix_cvmix
!
!> \brief MPAS ocean vertical mixing interface to CVMix
!> \author Todd Ringler
!> \date   04 February 2013
!> \details
!>  This module contains the routines for calls into CVMix
!>
!
!-----------------------------------------------------------------------

module ocn_vmix_cvmix

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use mpas_constants
   use mpas_log

   use ocn_constants

   use cvmix_kinds_and_types
   use cvmix_put_get
   use cvmix_background
   use cvmix_ddiff
   use cvmix_convection
   use cvmix_shear
   use cvmix_tidal
   use cvmix_kpp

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

   public :: ocn_vmix_coefs_cvmix_build, &
             ocn_vmix_cvmix_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   type(cvmix_global_params_type) :: cvmix_global_params
   type(cvmix_bkgnd_params_type)  :: cvmix_background_params
   type(cvmix_shear_params_type)  :: cvmix_shear_params
   type(cvmix_tidal_params_type)  :: cvmix_tidal_params

   logical :: cvmixOn, cvmixBackgroundOn, cvmixConvectionOn, cvmixKPPOn
   real (kind=RKIND) :: backgroundVisc, backgroundDiff


!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_vmix_coefs_cmvix_build
!
!> \brief   Computes mixing coefficients using CVMix
!> \author  Todd Ringler
!> \date    04 February 2013
!> \details
!>  This routine computes the vertical mixing coefficients for momentum
!>  and tracers by calling CVMix routines.
!
!-----------------------------------------------------------------------

   subroutine ocn_vmix_coefs_cvmix_build(meshPool, statePool, forcingPoo

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      integer, intent(in), optional :: timeLevelIn !< Input: time level 

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
         statePool         !< Input/Output: state information

      type (mpas_pool_type), intent(inout) :: &
         diagnosticsPool   !< Input/Output: diagnostic information

      type (mpas_pool_type), intent(inout) :: &
         forcingPool   !< Input/Output: forcing information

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

      type(cvmix_data_type) :: cvmix_variables

      integer, dimension(:), pointer :: &
        maxLevelCell, nEdgesOnCell

      real (kind=RKIND), dimension(:), pointer :: &
        latCell, lonCell, bottomDepth, surfaceBuoyancyForcing, surfaceFr
        boundaryLayerDepth, ssh, indexBoundaryLayerDepth, dcEdge, dvEdge
        boundaryLayerDepthSmooth

      real (kind=RKIND), dimension(:,:), pointer :: &
        vertViscTopOfCell, vertDiffTopOfCell, layerThickness, &
        zMid, zTop, density, displacedDensity, potentialDensity, &
        bulkRichardsonNumber, RiTopOfCell, BruntVaisalaFreqTop, &
        bulkRichardsonNumberBuoy, bulkRichardsonNumberShear, unresolvedS

      real (kind=RKIND), dimension(:,:,:), pointer :: vertNonLocalFlux
      integer, pointer :: index_vertNonLocalFluxTemp, config_cvmix_num_r
      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnCell, cell

      logical, pointer :: config_use_cvmix_shear, config_use_cvmix_conve
      logical, pointer :: config_use_cvmix_fixed_boundary_layer, config_
      real (kind=RKIND), pointer :: config_cvmix_kpp_stop_OBL_search, co
      real (kind=RKIND), pointer :: config_cvmix_kpp_boundary_layer_dept
      real (kind=RKIND), pointer :: configure_cvmix_kpp_minimum_OBL_unde
      character (len=StrKIND), pointer :: config_cvmix_shear_mixing_sche

      integer :: k, i, iCell, jCell, iNeighbor, iter, timeLevel, kIndexO
      integer :: edgeCount, nEdges, topIndex, nsmooth, kpp_stage
      integer, pointer :: nVertLevels, nVertLevelsP1
      integer, dimension(:), pointer :: nCellsArray
      integer, dimension(:), allocatable :: surfaceAverageIndex

      real (kind=RKIND) :: r, layerSum, bulkRichardsonNumberStop, sfc_la
      real (kind=RKIND) :: normalVelocityAv, factor, delU2, areaSum, blT
      real (kind=RKIND) :: sigma, turbulentScalarVelocityScalePoint
      real (kind=RKIND), dimension(:), allocatable :: Nsqr_iface, turbul
                                                      deltaVelocitySquar
                                                      potentialDensitySu
      real (kind=RKIND), dimension(:), allocatable, target :: RiSmoothed
      logical :: bulkRichardsonFlag

      real (kind=RKIND), pointer :: config_cvmix_background_viscosity, c

      !-----------------------------------------------------------------
      !
      ! call relevant routines for computing mixing-related fields
      ! note that the user can choose multiple options and the
      !   mixing fields have to be added/merged together
      !
      !-----------------------------------------------------------------

      !
      ! assume no errors during initialization and set to 1 when error i
      !
      err=0

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      !
      ! only build up viscosity/diffusivity if CVMix is turned on
      !
      if ( .not. cvmixOn ) return

      !
      ! set parameters
      !
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_background_vis
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_background_dif
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_stop_OBL_s
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_criticalBu
                                config_cvmix_kpp_criticalBulkRichardsonN
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_shear', co
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_convection
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_kpp', conf
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_mixing_s
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_matching',
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_fixed_boun
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_boundary_l
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_surface_la
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_num_ri_smooth_
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_use_BLD_smooth
      call mpas_pool_get_config(ocnConfigs, 'configure_cvmix_kpp_minimum
                                configure_cvmix_kpp_minimum_OBL_under_se
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevel
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'cellMask', cellMask)

      !
      ! set pointers for fields related to position on sphere
      !
      call mpas_pool_get_array(meshPool, 'latCell', latCell)
      call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
      call mpas_pool_get_array(meshPool, 'fCell', fCell)

      !
      ! set pointers for fields related to vertical mesh
      !
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'ssh', ssh, timeLevel)

      call mpas_pool_get_array(diagnosticsPool, 'zTop', zTop)
      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)

      !
      ! set pointers for fields related ocean state
      !
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'displacedDensity', disp
      call mpas_pool_get_array(diagnosticsPool, 'potentialDensity', pote
      call mpas_pool_get_array(diagnosticsPool, 'bulkRichardsonNumber', 
      call mpas_pool_get_array(diagnosticsPool, 'unresolvedShear', unres
      call mpas_pool_get_array(diagnosticsPool, 'boundaryLayerDepth', bo
      call mpas_pool_get_array(diagnosticsPool, 'boundaryLayerDepthSmoot
      call mpas_pool_get_array(diagnosticsPool, 'RiTopOfCell', RiTopOfCe
      call mpas_pool_get_array(diagnosticsPool, 'BruntVaisalaFreqTop',Br
      call mpas_pool_get_array(diagnosticsPool, 'bulkRichardsonNumberBuo
      call mpas_pool_get_array(diagnosticsPool, 'bulkRichardsonNumberShe
      call mpas_pool_get_array(diagnosticsPool, 'indexBoundaryLayerDepth

      !
      ! set pointers for fields related to ocean forcing state
      !
      call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction)

      !
      ! set pointers for fields related forcing at ocean surface
      !
      call mpas_pool_get_array(diagnosticsPool, 'surfaceFrictionVelocity
      call mpas_pool_get_array(diagnosticsPool, 'surfaceBuoyancyForcing'

      !
      ! set pointers for viscosity/diffusivity and intialize to zero
      !
      call mpas_pool_get_array(diagnosticsPool, 'vertViscTopOfCell', ver
      call mpas_pool_get_array(diagnosticsPool, 'vertDiffTopOfCell', ver


      !
      ! set pointers for nonlocal flux and intialize to zero
      !
      call mpas_pool_get_array(diagnosticsPool, 'vertNonLocalFlux', vert
      call mpas_pool_get_dimension(diagnosticsPool, 'index_vertNonLocalF

      nCells = nCellsArray( size(nCellsArray) )

      !$omp do schedule(runtime)
      do iCell = 1, nCells
         vertViscTopOfCell(:, iCell) = 0.0_RKIND
         vertDiffTopOfCell(:, iCell) = 0.0_RKIND
         vertNonLocalFlux(:, :, iCell) = 0.0_RKIND
      end do
      !$omp end do

      nCells = nCellsArray( 3 )

      !
      ! start by adding the mininum background values to the visocity/di
      !
      if (cvmixBackgroundOn) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            do k = 1, nVertLevelsP1
               vertViscTopOfCell(k, iCell) = vertViscTopOfCell(k, iCell)
               vertDiffTopOfCell(k, iCell) = vertDiffTopOfCell(k, iCell)
            end do
         end do
         !$omp end do
      endif

      !
      ! allocate selected cvmix variables and loop over columns
      !
      cvmix_variables % max_nlev = nVertLevels
      allocate(cvmix_variables % Mdiff_iface(nVertLevels+1))
      allocate(cvmix_variables % Tdiff_iface(nVertLevels+1))
      allocate(cvmix_variables % Sdiff_iface(nVertLevels+1))
      allocate(cvmix_variables % zw_iface(nVertLevels+1))
      allocate(cvmix_variables % dzw(nVertLevels+1))
      allocate(cvmix_variables % zt_cntr(nVertLevels))
      allocate(cvmix_variables % dzt(nVertLevels))
      allocate(cvmix_variables % kpp_Tnonlocal_iface(nVertLevels+1))
      allocate(cvmix_variables % kpp_Snonlocal_iface(nVertLevels+1))

      ! Initialize some of the cvmix variables that are not set later.
      cvmix_variables % Mdiff_iface(1:nVertLevels+1) = 0.0_RKIND
      cvmix_variables % Tdiff_iface(1:nVertLevels+1) = 0.0_RKIND
      cvmix_variables % Sdiff_iface(1:nVertLevels+1) = 0.0_RKIND

      allocate(OBLDepths(nVertLevels))
      allocate(interfaceForcings(nVertLevels))

      allocate(Nsqr_iface(nVertLevels+1))
      allocate(turbulentScalarVelocityScale(nVertLevels))
      allocate(RiSmoothed(nVertLevels+1))
      allocate(BVFSmoothed(nVertLevels+1))
      allocate(RiTemp(nVertLevels+1))

      allocate(normalVelocitySum(nVertLevels))
      allocate(potentialDensitySum(nVertLevels))
      allocate(surfaceAverageIndex(nVertLevels))
      allocate(deltaVelocitySquared(nVertLevels))

      do k = 1, nVertLevels
         Nsqr_iface(k) = 0.0_RKIND
         turbulentScalarVelocityScale(k) = 0.0_RKIND
      end do
      Nsqr_iface(nVertLevelsP1) = 0.0_RKIND

      call mpas_timer_start('cvmix cell loop', .false.)
      do kpp_stage = 1,2
      !$omp do schedule(runtime) private(k, bulkRichardsonNumberStop, kI
      do iCell = 1, nCells
         invAreaCell = 1.0_RKIND / areaCell(iCell)

         ! specify geometry/location
         cvmix_variables % SeaSurfaceHeight = ssh(iCell)
         cvmix_variables % Coriolis = fCell(iCell)
         cvmix_variables % lat = latCell(iCell) * 180.0_RKIND / 3.14_RKI
         cvmix_variables % lon = lonCell(iCell) * 180.0_RKIND / 3.14_RKI

         ! fill vertical position of column
         ! CVMix assume top of ocean is at z=0, so building all z-coordi
         cvmix_variables % zw_iface(1) = 0.0_RKIND
         cvmix_variables % dzw(1) = layerThickness(1,iCell)/2.0_RKIND
         cvmix_variables % zt_cntr(1) = -layerThickness(1,iCell)/2.0_RKI
         do k=2,maxLevelCell(iCell)
            cvmix_variables % zw_iface(k) = cvmix_variables % zw_iface(k
            cvmix_variables % zt_cntr(k) = cvmix_variables %  zw_iface(k
            cvmix_variables % dzw(k) = cvmix_variables % zt_cntr(k-1) - 
            cvmix_variables % dzt(k) = layerThickness(k,iCell)
         enddo
         k = maxLevelCell(iCell)+1
         cvmix_variables % zw_iface(k) = cvmix_variables % zw_iface(k-1)
         cvmix_variables % dzw(k) = cvmix_variables % zt_cntr(k-1) - cvm
         do k = maxLevelCell(iCell) + 1, nVertLevels
            cvmix_variables % zw_iface(k+1) = cvmix_variables % zw_iface
            cvmix_variables % zt_cntr(k) = cvmix_variables % zw_iface(ma
            cvmix_variables % dzw(k+1) = 0.0_RKIND
            cvmix_variables % dzt(k) = 0.0_RKIND
         enddo

         ! fill the intent(in) convective adjustment
         cvmix_variables % nlev = maxLevelCell(iCell)
         cvmix_variables % OceanDepth = bottomDepth(iCell)
         cvmix_variables % WaterDensity_cntr => density(1:maxLevelCell(i
         cvmix_variables % AdiabWaterDensity_cntr => displacedDensity(1:

         ! fill Ri
         if (kpp_stage == 2) then
         RiSmoothed(1:maxLevelCell(iCell)) = RiTopOfCell(1:maxLevelCell(
         RiSmoothed(maxLevelCell(iCell)+1) = RiSmoothed(maxLevelCell(iCe
         RiTemp(1:maxLevelCell(iCell)+1) = RiSmoothed(1:maxLevelCell(iCe

         ! Use a 1-2-1 filter to remove 2 dz noise in RiTopOfCell
         do nsmooth=1,config_cvmix_num_ri_smooth_loops
            do k=2,maxLevelCell(iCell)
                 RiSmoothed(k) = (RiTemp(k-1) + 2.0_RKIND*RiTemp(k) + Ri
            enddo
            RiTemp(1:maxLevelCell(iCell)) = RiSmoothed(1:maxLevelCell(iC
         enddo

         cvmix_variables%ShearRichardson_iface => RiSmoothed(1:maxLevelC

         endif

         ! fill BVF
         BVFSmoothed(1:maxLevelCell(iCell)) = max(0.0_RKIND,BruntVaisala
         BVFSmoothed(maxLevelCell(iCell)+1) = max(0.0_RKIND,BVFSmoothed(
         cvmix_variables%SqrBuoyancyFreq_iface => BVFSmoothed(1:maxLevel

         ! fill the intent(in) KPP
         cvmix_variables % SurfaceFriction = surfaceFrictionVelocity(iCe
         cvmix_variables % SurfaceBuoyancyForcing = surfaceBuoyancyForci
         cvmix_variables % BulkRichardson_cntr => bulkRichardsonNumber(1

         if (kpp_stage == 2) then
         if (config_use_cvmix_shear) then

            do k = 1, maxLevelCell(iCell) + 1
               cvmix_variables % Mdiff_iface(k) = 0.0_RKIND
               cvmix_variables % Tdiff_iface(k) = 0.0_RKIND
            end do
            call cvmix_coeffs_shear( &
                 cvmix_variables, &
                 cvmix_shear_params)
            ! add shear mixing to vertical viscosity/diffusivity
            ! at present, shear mixing adds in background values when us
            ! accounted for seperately. so remove bac    kground from sh

            if(config_cvmix_shear_mixing_scheme=='PP') then
               do k = 1, maxLevelCell(iCell) + 1
                  cvmix_variables % Mdiff_iface(k) = cvmix_variables % M
                  cvmix_variables % Tdiff_iface(k) = cvmix_variables % T
               end do
            endif

            do k = 1, maxLevelCell(iCell)
               vertViscTopOfCell(k, iCell) = vertViscTopOfCell(k, iCell)
               vertDiffTopOfCell(k, iCell) = vertDiffTopOfCell(k, iCell)
            end do

         endif ! if (config_use_cvmix_shear)
          endif ! stage 2 shear compute
         ! call kpp ocean mixed layer scheme
         if (cvmixKPPOn) then

          if (kpp_stage==1) then
            if (config_use_cvmix_fixed_boundary_layer) then
               cvmix_variables % BoundaryLayerDepth = config_cvmix_kpp_b
               cvmix_variables % kOBL_depth = cvmix_kpp_compute_kOBL_dep
                          zw_iface = cvmix_variables%zw_iface(1:maxLevel
                          zt_cntr = cvmix_variables%zt_cntr(1:maxLevelCe
                          OBL_depth = cvmix_variables % BoundaryLayerDep

            else

              ! set stratification
              do k=1,maxLevelCell(iCell)
                  Nsqr_iface(k) = BVFSmoothed(k)
              enddo
              k=min(maxLevelCell(iCell)+1,nVertLevels)
              Nsqr_iface(k:maxLevelCell(iCell)+1) = Nsqr_iface(k-1)

              ! compute bulk Richardson number
              ! assume boundary layer depth is at bottom of every kIndex
              bulkRichardsonNumberStop = config_cvmix_kpp_stop_OBL_searc
              bulkRichardsonFlag = .false.
              topIndex = 1
!             call mpas_timer_start('Bulk Richardson kIndexOBL loops')
              ! compute the index of the last cell in the KPP defined su
              ! this index is used for the necessary surface layer avera
              do kIndexOBL = 1, maxLevelCell(iCell)

                 ! Reset deltaVelocitySquared and bulkRichardsonNumber a
                 deltaVelocitySquared(kIndexOBL) = 0.0_RKIND
                 bulkRichardsonNumber(kIndexOBL, iCell) = bulkRichardson

                 ! set OBL at bottom of kIndexOBL cell for computation o
                 cvmix_variables % BoundaryLayerDepth = abs(cvmix_variab
                 sigma = -cvmix_variables % zt_cntr(kIndexOBL) / cvmix_v

                 OBLDepths(kIndexOBL) = abs(cvmix_variables % zw_iface(k
                 interfaceForcings(kIndexOBL) = cvmix_variables % Surfac

                 ! initialize the surfaceAverageIndex for cases when the
                 surfaceAverageIndex(kIndexOBL) = 1
                 ! move progressively downward to find the bottom most l
                 sfc_layer_depth = cvmix_variables % BoundaryLayerDepth 
                 do kav=topIndex,kIndexOBL
                    if(cvmix_variables%zw_iface(kav+1) < -sfc_layer_dept
                       surfaceAverageIndex(kIndexOBL) = kav
                       exit
                    end if
                 enddo
                 topIndex = max(1, surfaceAverageIndex(kIndexOBL) - 1)
              end do

              ! compute the turbulent scales in order to compute the bul
              call cvmix_kpp_compute_turbulent_scales( &
                   sigma_coord = config_cvmix_kpp_surface_layer_extent, 
                   OBL_depth = OBLDepths(1:maxLevelCell(iCell)), &
                   surf_buoy_force = interfaceForcings(1:maxLevelCell(iC
                   surf_fric_vel = cvmix_variables % SurfaceFriction, &
                   w_s = turbulentScalarVelocityScale(1:maxLevelCell(iCe

              ! averaging over a surface layer assuming that BLdepth is 
              ! Build deltaVelocitySquared
              do i = 1, nEdgesOnCell(iCell)
                 iEdge = edgesOnCell(i, iCell)
                 factor = 0.5_RKIND * dcEdge(iEdge) * dvEdge(iEdge) * in

                 deltaVelocitySquared(1) = 0.0_RKIND

                 normalVelocitySum(1) = normalVelocity(1, iEdge)

                 do kIndexOBL = 2, maxLevelCell(iCell)
                    normalVelocitySum(kIndexOBL) = normalVelocitySum(kIn
                 end do

                 do kIndexOBL = 1, maxLevelCell(iCell)
                    normalVelocityAv = normalVelocitySum(surfaceAverageI
                        real( surfaceAverageIndex(kIndexOBL), kind=RKIND
                    delU2 = ( normalVelocityAv - normalVelocity(kIndexOB
                    deltaVelocitySquared(kIndexOBL) = deltaVelocitySquar
                 end do
              end do

              potentialDensitySum(1) = potentialDensity(1, iCell)
              do kIndexOBL = 2, maxLevelCell(iCell)
                potentialDensitySum(kIndexOBL) = potentialDensitySum(kIn
              end do

              do kIndexOBL = 1, maxLevelCell(iCell)
                ! !compute shear contribution assuming BLdepth is cell b
                bulkRichardsonNumberShear(kIndexOBL,iCell) = max(deltaVe

                bulkRichardsonNumberBuoy(kIndexOBL,iCell) = gravity * (p
                                  - potentialDensitySum(surfaceAverageIn
                                  / real(surfaceAverageIndex(kIndexOBL),
              end do ! do kIndexOBL
!             call mpas_timer_stop('Bulk Richardson kIndexOBL loops')

              cvmix_variables % bulkRichardson_cntr(:) = cvmix_kpp_compu
                   zt_cntr = cvmix_variables % zt_cntr(1:maxLevelCell(iC
                   delta_buoy_cntr = bulkRichardsonNumberBuoy(1:maxLevel
                   delta_Vsqr_cntr = bulkRichardsonNumberShear(1:maxLeve
                   ws_cntr = turbulentScalarVelocityScale(:), &
                   Nsqr_iface = Nsqr_iface(1:maxLevelCell(iCell)+1) )

              ! each level of bulk Richardson is computed as if OBL resi

              call cvmix_kpp_compute_OBL_depth(  &
                   Ri_bulk = bulkRichardsonNumber(1:maxLevelCell(iCell),
                   zw_iface = cvmix_variables % zw_iface(1:maxLevelCell(
                   OBL_depth = cvmix_variables % BoundaryLayerDepth, &
                   kOBL_depth = cvmix_variables % kOBL_depth, &
                   zt_cntr = cvmix_variables % zt_cntr(1:maxLevelCell(iC
                   surf_fric = cvmix_variables % SurfaceFriction, &
                   surf_buoy = cvmix_variables % SurfaceBuoyancyForcing,
                   Coriolis = cvmix_variables % Coriolis)

             endif  ! if (config_use_cvmix_fixed_boundary_layer) then

             ! apply minimum limit to OBL
             if(cvmix_variables % BoundaryLayerDepth .lt. layerThickness
                cvmix_variables % BoundaryLayerDepth = layerThickness(1,
                cvmix_variables % kOBL_depth = cvmix_kpp_compute_kOBL_de
                          zw_iface = cvmix_variables%zw_iface(1:maxLevel
                          zt_cntr = cvmix_variables%zt_cntr(1:maxLevelCe
                          OBL_depth = cvmix_variables % BoundaryLayerDep
             endif

             ! apply minimum limit to OBL under sea-ice
             if(iceFraction(iCell).gt.0.15_RKIND) then
             if(cvmix_variables % BoundaryLayerDepth .lt. configure_cvmi
                cvmix_variables % BoundaryLayerDepth = configure_cvmix_k
                cvmix_variables % kOBL_depth = cvmix_kpp_compute_kOBL_de
                          zw_iface = cvmix_variables%zw_iface(1:maxLevel
                          zt_cntr = cvmix_variables%zt_cntr(1:maxLevelCe
                          OBL_depth = cvmix_variables % BoundaryLayerDep
             endif
             endif

             ! apply maximum limit to OBL
             if(cvmix_variables % BoundaryLayerDepth .gt. abs(cvmix_vari
                cvmix_variables % BoundaryLayerDepth = abs(cvmix_variabl
                cvmix_variables % kOBL_depth = cvmix_kpp_compute_kOBL_de
                          zw_iface = cvmix_variables%zw_iface(1:maxLevel
                          zt_cntr = cvmix_variables%zt_cntr(1:maxLevelCe
                          OBL_depth = cvmix_variables % BoundaryLayerDep

             endif

             boundaryLayerDepth(iCell) = cvmix_variables % BoundaryLayer
     endif !kpp stage 1 -- boundary layer compute

     if (kpp_stage == 2) then
            ! copy data into cvmix_variables
            do k = 1, maxLevelCell(iCell) + 1
              cvmix_variables % Mdiff_iface(k) = vertViscTopOfCell(k, iC
              cvmix_variables % Tdiff_iface(k) = vertDiffTopOfCell(k, iC
            end do

            !must reapply max and min limits to boundaryLayerDepth
            blTemp = max(boundaryLayerDepth(iCell), layerThickness(1,iCe
            boundaryLayerDepth(iCell) = min(blTemp, abs(cvmix_variables%

            cvmix_variables % kOBL_depth = cvmix_kpp_compute_kOBL_depth(
                          zw_iface = cvmix_variables%zw_iface(1:maxLevel
                          zt_cntr = cvmix_variables%zt_cntr(1:maxLevelCe
                          OBL_depth = boundaryLayerDepth(iCell) )


             !           call mpas_timer_start('cvmix coeffs kpp', .fals
            call cvmix_coeffs_kpp(                                      
                          Mdiff_out = cvmix_variables % Mdiff_iface(1:ma
                          Tdiff_out = cvmix_variables % Tdiff_iface(1:ma
                          Sdiff_out = cvmix_variables % Sdiff_iface(1:ma
                          zw = cvmix_variables%zw_iface(1:maxLevelCell(i
                          zt = cvmix_variables%zt_cntr(1:maxLevelCell(iC
                          old_Mdiff = cvmix_variables%Mdiff_iface(1:maxL
                          old_Tdiff = cvmix_variables%Tdiff_iface(1:maxL
                          old_Sdiff = cvmix_variables%Sdiff_iface(1:maxL
                          OBL_depth = boundaryLayerDepth(iCell),        
                          kOBL_depth = cvmix_variables%kOBL_depth,      
                          Tnonlocal = cvmix_variables%kpp_Tnonlocal_ifac
                          Snonlocal = cvmix_variables%kpp_Snonlocal_ifac
                          surf_fric = cvmix_variables%SurfaceFriction,  
                          surf_buoy = cvmix_variables%SurfaceBuoyancyFor
                          nlev = maxLevelCell(iCell),                   
                          max_nlev = nVertLevels)
!           call mpas_timer_stop('cvmix coeffs kpp')

            ! intent out of BoundaryLayerDepth is boundary layer depth m
            indexBoundaryLayerDepth(iCell) = cvmix_variables % kOBL_dept



            if(config_cvmix_kpp_matching .eq. 'SimpleShapes') then
                do k = 1, int(indexBoundaryLayerDepth(iCell))
                   vertViscTopOfCell(k,iCell) = vertViscTopOfCell(k,iCel
                   vertDiffTopOfCell(k,iCell) = vertDiffTopOfCell(k,iCel
                end do
                do k = int(indexBoundaryLayerDepth(iCell))+1, maxLevelCe
                   vertViscTopOfCell(k,iCell) = cvmix_variables % Mdiff_
                   vertDiffTopOfCell(k,iCell) = cvmix_variables % Tdiff_
                enddo
            else
                do k = 1, maxLevelCell(iCell) + 1
                   vertViscTopOfCell(k, iCell) = cvmix_variables % Mdiff
                   vertDiffTopOfCell(k, iCell) = cvmix_variables % Tdiff
                end do
            endif

            ! store non-local flux terms
            ! these flux terms must be multiplied by the surfaceTracerFl
            ! the tracer tendency is then the vertical divergence of ver
            ! both of these operations are done in ocn_tracer_nonlocalfl
            vertNonLocalFlux(index_vertNonLocalFluxTemp,:,iCell) = cvmix

    endif ! kpp stage 2
         endif !if (config_use_cvmix_kpp)

         if ( kpp_stage == 2) then
         ! call convective mixing scheme
         if (config_use_cvmix_convection) then
            do k = 1, maxLevelCell(iCell) + 1
               cvmix_variables % Mdiff_iface(k) = 0.0_RKIND
               cvmix_variables % Tdiff_iface(k) = 0.0_RKIND
            end do
            call cvmix_coeffs_conv( CVmix_vars = cvmix_variables )

            ! add convective mixing to vertical viscosity/diffusivity
            ! if using KPP, then do not apply convective mixing within t
            if(config_use_cvmix_kpp) then
               do k = int(indexBoundaryLayerDepth(iCell)) + 1, maxLevelC
                  vertViscTopOfCell(k,iCell) = vertViscTopOfCell(k,iCell
                  vertDiffTopOfCell(k,iCell) = vertDiffTopOfCell(k,iCell
               enddo
            else
               do k = 1, maxLevelCell(iCell) + 1
                  vertViscTopOfCell(k, iCell) = vertViscTopOfCell(k, iCe
                  vertDiffTopOfCell(k, iCell) = vertDiffTopOfCell(k, iCe
               end do
            endif
         endif  ! if (config_use_cvmix_convection)

         !
         ! put tidal mixing here
         !

         !
         ! put double diffusion mxing here
         !


         ! computation of viscosity/diffusivity complete
         ! impose no-flux boundary conditions at top and bottom by zero 
         vertViscTopOfCell(1, iCell) = 0.0_RKIND
         vertDiffTopOfCell(1, iCell) = 0.0_RKIND
         do k = maxLevelCell(iCell)+1, nVertLevelsP1
            vertViscTopOfCell(k, iCell)=0.0_RKIND
            vertDiffTopOfCell(k, iCell)=0.0_RKIND
         end do

 endif ! kpp stage 2 convection calc
      end do  ! do iCell=1,mesh%nCells
      !$omp end do
      if (kpp_stage == 1 .and. config_cvmix_use_BLD_smoothing) then ! sm
         nCells = nCellsArray(2)

         !$omp do schedule(runtime) private(nEdges, areaSum, edgeCount, 
         do iCell=1,nCells
            nEdges = nEdgesOnCell(iCell)
            boundaryLayerDepthSmooth(iCell) = 0.0_RKIND
            areaSum = 0.0_RKIND
            edgeCount = 0

            do iEdge = 1,nEdges
               iNeighbor = cellsOnCell(iEdge,iCell)
               boundaryLayerDepthSmooth(iCell) = boundaryLayerDepthSmoot
                             2.0_RKIND * cellMask(1,iNeighbor) * areaCel
                             * boundaryLayerDepth(iNeighbor)
               areaSum = areaSum + 2.0_RKIND * areaCell(iNeighbor) * cel
               edgeCount = edgeCount + cellMask(1,iNeighbor)
            end do
            areaSum = areaSum + edgeCount * areaCell(iCell)
            boundaryLayerDepthSmooth(iCell) = boundaryLayerDepthSmooth(i
                         boundaryLayerDepth(iCell) * edgeCount * areaCel
            boundaryLayerDepthSmooth(iCell) = boundaryLayerDepthSmooth(i
         end do
         !$omp end do

         !$omp do schedule(runtime)
          do iCell=1, nCells
             boundaryLayerDepth(iCell) = boundaryLayerDepthSmooth(iCell)
          enddo
         !$omp end do
     
       endif !stage 1 BLD smoothing
      end do ! kpp_stage
      call mpas_timer_stop('cvmix cell loop')

      ! dellocate cmvix variables
      deallocate(cvmix_variables % Mdiff_iface)
      deallocate(cvmix_variables % Tdiff_iface)
      deallocate(cvmix_variables % Sdiff_iface)
      deallocate(cvmix_variables % zw_iface)
      deallocate(cvmix_variables % dzw)
      deallocate(cvmix_variables % zt_cntr)
      deallocate(cvmix_variables % dzt)
      deallocate(cvmix_variables % kpp_Tnonlocal_iface)
      deallocate(cvmix_variables % kpp_Snonlocal_iface)

      deallocate(Nsqr_iface)
      deallocate(turbulentScalarVelocityScale)
      deallocate(RiSmoothed)
      deallocate(BVFSmoothed)
      deallocate(normalVelocitySum)
      deallocate(potentialDensitySum)
      deallocate(surfaceAverageIndex)
      deallocate(deltaVelocitySquared)

      deallocate(OBLDepths)
      deallocate(interfaceForcings)

   !--------------------------------------------------------------------

   end subroutine ocn_vmix_coefs_cvmix_build!}}}

!***********************************************************************
!
!  routine ocn_vmix_cvmix_init
!
!> \brief   Initializes ocean vertical mixing quantities by using
!> \ get and puts into CVMix
!> \author  Todd Ringler
!> \date    04 February 2013
!> \details
!>  This routine initializes a variety of quantities related to
!>  vertical mixing in the ocean. Parameters are set by calling into CVM
!
!-----------------------------------------------------------------------


   subroutine ocn_vmix_cvmix_init(domain,err)!{{{

   !--------------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! call individual init routines for each parameterization
      !
      !-----------------------------------------------------------------

      implicit none

      type (domain_type), intent(inout) :: domain !< Input/Output: domai

      integer, intent(out) :: err !< Output: error flag

      integer, pointer :: nVertLevels
      type (block_type), pointer :: block

      ! CVMix
      logical, pointer :: config_use_cvmix

      ! background
      logical, pointer :: config_use_cvmix_background
      real (kind=RKIND), pointer :: config_cvmix_background_viscosity, c
      real (kind=RKIND), pointer :: config_cvmix_prandtl_number

      ! Shear configs
      logical, pointer :: config_use_cvmix_shear
      character (len=StrKIND), pointer :: config_cvmix_shear_mixing_sche
      real (kind=RKIND), pointer :: config_cvmix_shear_PP_nu_zero, confi
                                    config_cvmix_shear_KPP_nu_zero, conf

      ! Convection configs
      logical, pointer ::  config_use_cvmix_convection
      real (kind=RKIND), pointer :: config_cvmix_convective_diffusion, c
                                    config_cvmix_convective_triggerBVF
      logical, pointer :: config_cvmix_convective_basedOnBVF, config_cvm

      ! Tidal mixing
      logical, pointer :: config_use_cvmix_tidal_mixing

      ! Double diffusion
      logical, pointer :: config_use_cvmix_double_diffusion

      ! KPP configs
      logical, pointer :: config_use_cvmix_kpp
      character (len=StrKIND), pointer :: config_cvmix_kpp_matching, con
      logical, pointer :: config_cvmix_kpp_EkmanOBL, config_cvmix_kpp_Mo
      real (kind=RKIND), pointer :: config_cvmix_kpp_criticalBulkRichard
                                    config_cvmix_kpp_surface_layer_exten
                                    config_cvmix_kpp_stop_OBL_search
      !
      ! assume no errors during initialization and set to 1 when error i
      !
      err=0

      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix', config_u
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_background
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_background_vis
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_background_dif
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_shear', co
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_mixing_s
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_PP_nu_ze
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_PP_alpha
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_PP_exp',
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_KPP_nu_z
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_KPP_Ri_z
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_shear_KPP_exp'
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_convection
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_convective_bas
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_convective_tri
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_tidal_mixi
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_double_dif
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_kpp', conf
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_criticalBu
                                config_cvmix_kpp_criticalBulkRichardsonN
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_stop_OBL_s
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_interpolat
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_interpolat
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_EkmanOBL',
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_MonObOBL',
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_matching',
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_surface_la
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_prandtl_number
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_convective_dif
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_convective_vis
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_use_enhanc
      cvmixOn = config_use_cvmix
      cvmixBackgroundOn = config_use_cvmix_background
      backgroundVisc = config_cvmix_background_viscosity
      backgroundDiff = config_cvmix_background_diffusion
      cvmixConvectionOn = config_use_cvmix_convection
      cvmixKPPOn = config_use_cvmix_kpp

      !
      ! only initialize if CVMix is turned on
      !
      if (.not.config_use_cvmix) return

      !
      ! When CVMix is turned on, all other vertical mixing schemes shoul
      ! Test to make sure this is the case.
      !
      ! test here, err=1 if a problem

      !
      ! pull nVertLevels out of the mesh structure
      !
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe

      !
      ! put global parameters into CVMix
      !
      call cvmix_put(cvmix_global_params,  'max_nlev', nVertLevels)
      call cvmix_put(cvmix_global_params,  'prandtl',  config_cvmix_pran

      !
      ! initialize background mixing
      !
      if (config_use_cvmix_background .or. config_use_cvmix_shear) then
        call cvmix_init_bkgnd( &
               bkgnd_Tdiff = config_cvmix_background_diffusion, &
               bkgnd_Mdiff = config_cvmix_background_viscosity, &
               CVmix_bkgnd_params_user = cvmix_background_params)
      endif

      !
      ! initialize shear-based mixing
      !
      if (config_use_cvmix_shear) then
        if (.not. config_use_cvmix_background .and. trim(config_cvmix_sh
            call mpas_log_write("config_use_cvmix_shear cannot be used w
                 // "       without config_use_cvmix_background = .true.
            err = 1
            return
        end if
        call cvmix_init_shear( &
               cvmix_shear_params, &
               mix_scheme = config_cvmix_shear_mixing_scheme, &
               PP_nu_zero = config_cvmix_shear_PP_nu_zero, &
               PP_alpha = config_cvmix_shear_PP_alpha, &
               PP_exp = config_cvmix_shear_PP_exp, &
               KPP_nu_zero = config_cvmix_shear_KPP_nu_zero, &
               KPP_Ri_zero = config_cvmix_shear_KPP_Ri_zero, &
               KPP_exp = config_cvmix_shear_KPP_exp)
      endif

      !
      ! initialize convective mixing
      !
      if (config_use_cvmix_convection) then

        ! config_cvmix_convective_basedOnBVF is not supported at this ti
        if (.not.config_cvmix_convective_basedOnBVF) then
            call mpas_log_write("config_cvmix_convective_basedOnBVF = .f
            err = 1
            return
        endif

        call cvmix_init_conv( &
               convect_diff = config_cvmix_convective_diffusion,  &
               convect_visc = config_cvmix_convective_viscosity,  &
               lBruntVaisala = config_cvmix_convective_basedOnBVF, &
               BVsqr_convect = config_cvmix_convective_triggerBVF )
      endif

      !
      ! initialize tidal mixing
      !  (at present, tidal mixing can only use CVMix default parameter 
      !
      if (config_use_cvmix_tidal_mixing) then
        call cvmix_init_tidal(cvmix_tidal_params,'Simmons')
      endif

      !
      ! initialize double diffusion
      !  (at present, double diffusion can only use CVMix default parame
      !
      if (config_use_cvmix_double_diffusion) then
        call cvmix_init_ddiff( )
      endif

      !
      ! initialize KPP boundary layer scheme
      !
      if (config_use_cvmix_kpp) then
        if(config_cvmix_kpp_matching.eq."MatchBoth") then
           call mpas_log_write( &
              "Use of option MatchBoth is discouraged, use SimpleShapes 
               MPAS_LOG_WARN)
        elseif(.not. config_cvmix_kpp_matching.eq."SimpleShapes") then
           call mpas_log_write( &
              "Unknown value for config_cvmix_kpp_matching., supported v
              "         SimpleShapes or MatchBoth", &
              MPAS_LOG_CRIT)
           err = 1
           return
        endif

        call cvmix_init_kpp ( &
               ri_crit = config_cvmix_kpp_criticalBulkRichardsonNumber, 
               interp_type = config_cvmix_kpp_interpolationOMLType, &
               interp_type2 = config_cvmix_kpp_interpolationOMLType, &
               lEkman = config_cvmix_kpp_EkmanOBL, &
               lMonOb = config_cvmix_kpp_MonObOBL, &
               MatchTechnique = config_cvmix_kpp_matching, &
               surf_layer_ext = config_cvmix_kpp_surface_layer_extent, &
               lenhanced_diff = config_cvmix_kpp_use_enhanced_diff)
      endif


   !--------------------------------------------------------------------

   end subroutine ocn_vmix_cvmix_init!}}}

!***********************************************************************

end module ocn_vmix_cvmix

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
