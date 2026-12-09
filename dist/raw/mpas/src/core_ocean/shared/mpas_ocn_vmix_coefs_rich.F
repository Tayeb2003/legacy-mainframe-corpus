! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vmix_coefs_rich
!
!> \brief MPAS ocean vertical mixing coefficients
!> \author Mark Petersen
!> \date   September 2011
!> \details
!>  This module contains the routines for computing
!>  richardson vertical mixing coefficients.
!>
!
!-----------------------------------------------------------------------

module ocn_vmix_coefs_rich

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_timer
   use mpas_threading

   use ocn_constants
   use ocn_equation_of_state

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

   public :: ocn_vmix_coefs_rich_build, &
             ocn_vmix_coefs_rich_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: richViscOn, richDiffOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_vmix_coefs_rich_build
!
!> \brief   Computes coefficients for vertical mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the vertical mixing coefficients for momentum
!>  and activeTracers based user choices of mixing parameterization.
!
!-----------------------------------------------------------------------
   subroutine ocn_vmix_coefs_rich_build(meshPool, statePool, diagnostics

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      type (mpas_pool_type), intent(in) :: scratchPool !< Input/Output: 

      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
         statePool             !< Input/Output: state information

      type (mpas_pool_type), intent(inout) :: &
         diagnosticsPool             !< Input/Output: diagnostic informa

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

      integer :: err1, err2, err3, timeLevel, nCells
      integer, pointer :: indexTemperature, indexSalinity, nCellsSolve

      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:,:), pointer :: &
        vertViscTopOfEdge, vertDiffTopOfCell, normalVelocity, layerThick

      real (kind=RKIND), dimension(:,:), pointer :: RiTopOfEdge, RiTopOf

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      !-----------------------------------------------------------------
      !
      ! call relevant routines for computing tendencies
      ! note that the user can choose multiple options and the
      !   tendencies will be added together
      !
      !-----------------------------------------------------------------

      err = 0

      if ( .not. richViscOn .and. .not. richDiffOn ) then
         return
      end if

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(diagnosticsPool, 'vertViscTopOfEdge', ver
      call mpas_pool_get_array(diagnosticsPool, 'vertDiffTopOfCell', ver
      call mpas_pool_get_array(diagnosticsPool, 'RiTopOfEdge', RiTopOfEd
      call mpas_pool_get_array(diagnosticsPool, 'RiTopOfCell', RiTopOfCe
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'displacedDensity', disp
      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace

      nCells = nCellsSolve

      ! compute in-place density
      call ocn_equation_of_state_density(statePool, diagnosticsPool, mes
                                         timeLevelIn=timeLevel)

      ! compute displacedDensity, density displaced adiabatically to the
      ! That is, layer k has been displaced to the depth of layer k+1.
      call ocn_equation_of_state_density(statePool, diagnosticsPool, mes
         displacedDensity, err, timeLevelIn=timeLevel)

      call ocn_vmix_get_rich_numbers(meshPool, scratchPool, indexTempera
                                     layerThicknessEdge, density, displa

      call ocn_vel_vmix_coefs_rich(meshPool, RiTopOfEdge, layerThickness
      call ocn_tracer_vmix_coefs_rich(meshPool, RiTopOfCell, layerThickn

      err = ior(err1, ior(err2, err3))

   !--------------------------------------------------------------------

   end subroutine ocn_vmix_coefs_rich_build!}}}

!***********************************************************************
!
!  routine ocn_vel_vmix_coefs_rich
!
!> \brief   Computes coefficients for vertical momentum mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the richardson vertical mixing coefficients fo
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_vmix_coefs_rich(meshPool, RiTopOfEdge, layerThickn

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessEdge        !< Input: thickness at edge

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         RiTopOfEdge   !< Richardson number at top of edge

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(out) :: vertViscTopOfEdg

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iEdge, k, nEdges
      integer, pointer :: nEdgesSolve

      integer, dimension(:), pointer :: maxLevelEdgeTop

      real (kind=RKIND), pointer :: config_rich_mix, config_bkrd_vert_vi

      err = 0

      if(.not.richViscOn) return

      call mpas_timer_start('vel rich coef')

      call mpas_pool_get_config(ocnConfigs, 'config_rich_mix', config_ri
      call mpas_pool_get_config(ocnConfigs, 'config_bkrd_vert_visc', con
      call mpas_pool_get_config(ocnConfigs, 'config_convective_visc', co

      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)

      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge

      nEdges = nEdgesSolve

      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdges
         do k = 2, maxLevelEdgeTop(iEdge)
            ! efficiency note: these if statements are inside iEdge and 
            ! Perhaps there is a more efficient way to do this.
            if (RiTopOfEdge(k,iEdge)>0.0_RKIND) then
               vertViscTopOfEdge(k,iEdge) = vertViscTopOfEdge(k, iEdge) 
                  + config_rich_mix / (1.0_RKIND + 5.0_RKIND*RiTopOfEdge
               if (vertViscTopOfEdge(k,iEdge) > config_convective_visc) 
                  vertViscTopOfEdge(k,iEdge) = config_convective_visc
               end if
            else
               ! for Ri<0 use the convective value for the viscosity
               vertViscTopOfEdge(k,iEdge) = config_convective_visc
            end if
         end do
      end do
      !$omp end do

      call mpas_timer_stop('vel rich coef')


   !--------------------------------------------------------------------

   end subroutine ocn_vel_vmix_coefs_rich!}}}

!***********************************************************************
!
!  routine ocn_tracer_vmix_coefs_rich
!
!> \brief   Computes coefficients for vertical tracer mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the richardson vertical mixing coefficients fo
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_vmix_coefs_rich(meshPool, RiTopOfCell, layerThi

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThickness             !< Input: thickness at cell center

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         RiTopOfCell   !< Input: Richardson number at top of cell

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(out) :: vertDiffTopOfCel

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell, k, nCells
      integer, pointer :: nCellsSolve

      integer, dimension(:), pointer :: maxLevelCell

      real (kind=RKIND) :: coef
      real (kind=RKIND), pointer :: config_bkrd_vert_diff, config_bkrd_v

      err = 0

      if(.not.richDiffOn) return

      call mpas_timer_start('tracer rich coef')

      call mpas_pool_get_config(ocnConfigs, 'config_bkrd_vert_diff', con
      call mpas_pool_get_config(ocnConfigs, 'config_bkrd_vert_visc', con
      call mpas_pool_get_config(ocnConfigs, 'config_rich_mix', config_ri
      call mpas_pool_get_config(ocnConfigs, 'config_convective_diff', co

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      nCells = nCellsSolve

      coef = -gravity / rho_sw / 2.0_RKIND
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         do k = 2, maxLevelCell(iCell)
            ! efficiency note: these if statements are inside iEdge and 
            ! Perhaps there is a more efficient way to do this.
            if (RiTopOfCell(k,iCell)>0.0_RKIND) then
               vertDiffTopOfCell(k,iCell) = vertDiffTopOfCell(k, iCell) 
                  + (config_bkrd_vert_visc &
                     + config_rich_mix / (1.0_RKIND + 5.0_RKIND*RiTopOfC
                  / (1.0_RKIND + 5.0_RKIND*RiTopOfCell(k,iCell))
               if (vertDiffTopOfCell(k,iCell) > config_convective_diff) 
                  vertDiffTopOfCell(k,iCell) = config_convective_diff
               end if
             else
               ! for Ri<0 use the convective value for the diffusion
               vertDiffTopOfCell(k,iCell) = config_convective_diff
            end if
         end do
      end do
      !$omp end do

      call mpas_timer_stop('tracer rich coef')

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_vmix_coefs_rich!}}}

!***********************************************************************
!
!  routine ocn_vmix_get_rich_numbers
!
!> \brief   Build richardson numbers for vertical mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine builds the arrays needed for richardson number vertical
!>  mixing coefficients.
!
!-----------------------------------------------------------------------

   subroutine ocn_vmix_get_rich_numbers(meshPool, scratchPool, indexTemp
                                        layerThickness, layerThicknessEd
                                        RiTopOfEdge, RiTopOfCell, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch

      integer, intent(in) :: indexTemperature !< Input: index for temper
      integer, intent(in) :: indexSalinity !< Input: index for salinity

      real (kind=RKIND), dimension(:,:), intent(in) :: normalVelocity   
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThickness   
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThicknessEdg

      real (kind=RKIND), dimension(:,:,:), intent(in) :: activeTracers !

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: density    !< 
      real (kind=RKIND), dimension(:,:), intent(inout) :: displacedDensi
      real (kind=RKIND), dimension(:,:), intent(inout) :: RiTopOfEdge   
      real (kind=RKIND), dimension(:,:), intent(inout) :: RiTopOfCell   

      integer, intent(inout) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell, iEdge, k, i
      integer :: cell1, cell2, nCells, nEdges
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nCellsArray, nEdgesArray

      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop, m
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOncell, edge

      real (kind=RKIND) :: coef, invAreaCell
      real (kind=RKIND), dimension(:), pointer :: dcEdge, dvEdge, areaCe
      real (kind=RKIND), dimension(:,:), pointer :: ddensityTopOfCell, d
                                                    ddensityTopOfEdge, d
      type (field2DReal), pointer :: ddensityTopOfCellField, du2TopOfCel
                                      ddensityTopOfEdgeField, du2TopOfEd

      err = 0

      if ( ( .not. richViscOn ) .and. ( .not. richDiffOn ) ) return

      call mpas_timer_start('get rich nums')

      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nEdgesArray', nEdgesArray)

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel

      call mpas_pool_get_field(scratchPool, 'ddensityTopOfCell', ddensit
      call mpas_pool_get_field(scratchPool, 'ddensityTopOfEdge', ddensit
      call mpas_pool_get_field(scratchPool, 'du2TopOfCell', du2TopOfCell
      call mpas_pool_get_field(scratchPool, 'du2TopOfEdge', du2TopOfEdge
      call mpas_allocate_scratch_field(ddensityTopOfCellField, .true., .
      call mpas_allocate_scratch_field(ddensityTopOfEdgeField, .true., .
      call mpas_allocate_scratch_field(du2TopOfCellField, .true., .false
      call mpas_allocate_scratch_field(du2TopOfEdgeField, .true., .false
      call mpas_threading_barrier()

      ddensityTopOfCell => ddensityTopOfCellField % array
      ddensityTopOfEdge => ddensityTopOfEdgeField % array
      du2TopOfCell => du2TopOfCellField % array
      du2TopOfEdge => du2TopOfEdgeField % array

      nCells = nCellsArray( size(nCellsArray) )

      ! ddensityTopOfCell(k) = $\rho^*_{k-1}-\rho_k$, where $\rho^*$ has
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         ddensityTopOfCell(:, iCell) = 0.0_RKIND
         du2TopOfCell(:, iCell) = 0.0_RKIND
         RiTopOfCell(:, iCell) = 0.0_RKIND
      end do
      !$omp end do

      nEdges = nEdgesArray( size(nEdgesArray) )

      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         ddensityTopOfEdge(:, iEdge) = 0.0_RKIND
         du2TopOfEdge(:, iEdge) = 0.0_RKIND
         RiTopOfEdge(:, iEdge) = 0.0_RKIND
      end do
      !$omp end do

      nCells = nCellsArray( 2 )

      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         do k = 2, maxLevelCell(iCell)
            ddensityTopOfCell(k,iCell) = displacedDensity(k-1,iCell) - d
          end do
      end do
      !$omp end do

      nEdges = nEdgesArray( 2 )

      !$omp do schedule(runtime) private(cell1, cell2, k)
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         do k = 2, maxLevelEdgeTop(iEdge)
            ! interpolate ddensityTopOfCell to ddensityTopOfEdge
            ddensityTopOfEdge(k,iEdge) = &
               (ddensityTopOfCell(k,cell1) + &
                ddensityTopOfCell(k,cell2))/2

            ! du2TopOfEdge(k) = $u_{k-1}-u_k$
            du2TopOfEdge(k,iEdge) = (normalVelocity(k-1,iEdge) - normalV
         end do
       end do
       !$omp end do

       nCells = nCellsArray( 1 )

      ! interpolate du2TopOfEdge to du2TopOfCell
      !$omp do schedule(runtime) private(invAreaCell, i, iEdge, k)
      do iCell = 1, nCells
        invAreaCell = 1.0_RKIND / areaCell(iCell)
        do i = 1, nEdgesOnCell(iCell)
          iEdge = edgesOnCell(i, iCell)

          do k = 2, maxLevelEdgeBot(iEdge)
            du2TopOfCell(k, iCell) = du2TopOfCell(k, iCell) + 0.5_RKIND 
                                   * du2TopOfEdge(k, iEdge) * invAreaCel
          end do
        end do
      end do
      !$omp end do

      ! compute RiTopOfEdge using ddensityTopOfEdge and du2TopOfEdge
      ! coef = -g/density_0/2
      coef = -gravity / rho_sw / 2.0_RKIND

      nEdges = nEdgesArray( 2 )

      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdges
         do k = 2, maxLevelEdgeTop(iEdge)
            RiTopOfEdge(k,iEdge) = coef * ddensityTopOfEdge(k,iEdge) &
               * ( layerThicknessEdge(k-1,iEdge) + layerThicknessEdge(k,
               / ( du2TopOfEdge(k,iEdge) + 1e-20_RKIND )
         end do
      end do
      !$omp end do

      nCells = nCellsArray( 1 )

      ! compute RiTopOfCell using ddensityTopOfCell and du2TopOfCell
      ! coef = -g/density_0/2
      !$omp do schedule(runtime) private(k)
      do iCell = 1,nCells
         do k = 2,maxLevelCell(iCell)
            RiTopOfCell(k,iCell) = coef * ddensityTopOfCell(k,iCell) &
               * (layerThickness(k-1,iCell) + layerThickness(k,iCell)) &
               / (du2TopOfCell(k,iCell) + 1e-20_RKIND)
         end do
      end do
      !$omp end do

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(ddensityTopOfCellField, .true.)
      call mpas_deallocate_scratch_field(ddensityTopOfEdgeField, .true.)
      call mpas_deallocate_scratch_field(du2TopOfCellField, .true.)
      call mpas_deallocate_scratch_field(du2TopOfEdgeField, .true.)

      call mpas_timer_stop('get rich nums')

   !--------------------------------------------------------------------

   end subroutine ocn_vmix_get_rich_numbers!}}}

!***********************************************************************
!
!  routine ocn_vmix_coefs_rich_init
!
!> \brief   Initializes ocean momentum vertical mixing quantities
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine initializes a variety of quantities related to
!>  vertical velocity mixing in the ocean. Since a variety of
!>  parameterizations are available, this routine primarily calls the
!>  individual init routines for each parameterization.
!
!-----------------------------------------------------------------------


   subroutine ocn_vmix_coefs_rich_init(err)!{{{

   !--------------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! call individual init routines for each parameterization
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      logical, pointer :: config_use_rich_visc, config_use_rich_diff

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_rich_visc', conf
      call mpas_pool_get_config(ocnConfigs, 'config_use_rich_diff', conf

      richViscOn = config_use_rich_visc
      richDiffOn = config_use_rich_diff

!     if (config_vert_visc_type.eq.'rich') then
!         richViscOn = .true.
!     endif

!     if (config_vert_diff_type.eq.'rich') then
!         richDiffOn = .true.
!     endif


   !--------------------------------------------------------------------

   end subroutine ocn_vmix_coefs_rich_init!}}}

!***********************************************************************

end module ocn_vmix_coefs_rich

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

! vim: foldmethod=marker
