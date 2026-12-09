! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_eddy_product_variables
!
!> \brief MPAS ocean analysis mode member: eddy_product_variables
!> \author Mark Petersen; Alice Barthel
!> \date   Apr 2023
!> \details
!>  MPAS ocean analysis mode member: eddy_product_variables
!> computes:
!> SSH^2 SSHSquared
!> u^2 velocityZonalSquared
!> v^2  velocityMeridionalSquared
!> uT velocityZonalTimesTemperature
!> vT  velocityMeridionalTimesTemperature
!> uS velocityZonalTimesSalinity
!> vS  velocityMeridionalTimesSalinity
!> normalGMBolusVelocityTimesSalinity
!> normalMLEBolusVelocityTimesSalinity
!> normalMLEBolusVelocityTimesTemperature
!>
!> In future, could additionally compute:
!> uw velocityZonalTimesVertVel
!> vw  velocityMeridionalTimesVerVel
!> normalMLEVelocitySquared
!>
!> They you just stick these in the time-average AM.  We already time av
!> Then compute <v'T'> etc as a post processing step, same as POP, as fo
!>
!> <v'T'> = <vT> - <v><T>
!> <(u')^2> = <u^2> - <u>^2
!>
!-----------------------------------------------------------------------

module ocn_eddy_product_variables

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use ocn_constants
   use ocn_config
   use ocn_diagnostics_variables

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

   public :: ocn_init_eddy_product_variables, &
             ocn_compute_eddy_product_variables, &
             ocn_restart_eddy_product_variables, &
             ocn_finalize_eddy_product_variables

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_eddy_product_variables
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    Oct 2016
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_eddy_product_variables(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

   end subroutine ocn_init_eddy_product_variables!}}}

!***********************************************************************
!
!  routine ocn_compute_eddy_product_variables
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    Oct 2016
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_eddy_product_variables(domain, timeLevel, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

      type (mpas_pool_type), pointer :: eddyProductVariablesAMPool
      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool

      integer, pointer :: nEdges, nVertLevels, nCellsSolve
      integer :: iTracer, k, iCell, iEdge, cell1, cell2
      integer, pointer :: index_temperature, index_salinity
      integer, dimension(:), pointer :: maxLevelEdgeTop, maxLevelCell
      integer, dimension(:,:), pointer :: cellsOnEdge

      real (kind=RKIND), dimension(:), pointer :: ssh, SSHSquared
      real (kind=RKIND), dimension(:,:), pointer :: &
           velocityZonalSquared, velocityMeridionalSquared, velocityZona
           velocityZonalTimesSalinity, velocityMeridionalTimesSalinity, 
           velocityZonalTimesTemperature_GM, velocityMeridionalTimesTemp
           normalVelocityTimesTemperature, normalGMBolusVelocityTimesTem
           velocityZonalTimesSalinity_GM, velocityMeridionalTimesSalinit
           normalMLEVelocityTimesTemperature, normalMLEVelocityTimesSali
           velocityZonalTimesTemperature_MLE, velocityMeridionalTimesTem
           velocityZonalTimesSalinity_MLE, velocityMeridionalTimesSalini
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      err = 0

      dminfo = domain % dminfo

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'eddyProductVariabl

         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdg

         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr
         call mpas_pool_get_dimension(tracersPool, 'index_temperature', 
         call mpas_pool_get_dimension(tracersPool, 'index_salinity', ind

         call mpas_pool_get_array(statePool, 'ssh',ssh, 1)
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelE

         call mpas_pool_get_array(eddyProductVariablesAMPool, 'SSHSquare
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityZ
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityM
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityZ
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityM
            velocityMeridionalTimesTemperature)
         call mpas_pool_get_array(eddyProductVariablesAMPool,'normalVelo
         call mpas_pool_get_array(eddyProductVariablesAMPool,'normalVelo
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityZ
         call mpas_pool_get_array(eddyProductVariablesAMPool, 'velocityM
            velocityMeridionalTimesSalinity)
         call mpas_pool_get_array(eddyProductVariablesAMPool,'normalVelo

         ! if GM is active, include the GM variables.
         ! I repeated the block of code here for better performance, rat
         ! split the GM and non-GM variables into separate loops.
         if (config_use_GM) then
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
               velocityMeridionalTimesTemperature_GM)
            call mpas_pool_get_array(eddyProductVariablesAMPool,'normalG
            call mpas_pool_get_array(eddyProductVariablesAMPool,'normalG
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
               velocityMeridionalTimesSalinity_GM)
            call mpas_pool_get_array(eddyProductVariablesAMPool,'normalG

            !$omp parallel
            !$omp do schedule(runtime) private(cell1, cell2, k)
            do iEdge = 1,nEdges
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)

               do k = 1, maxLevelEdgeTop(iEdge)
                  normalGMBolusVelocityTimesTemperature(k,iEdge) = 0.5_R
                               activeTracers(index_temperature,k,cell2))
                  normalGMBolusVelocitySquared(k,iEdge) = normalGMBolusV
                  normalGMBolusVelocityTimesSalinity(k,iEdge) = 0.5_RKIN
                               activeTracers(index_salinity,k,cell2)) * 
               end do
            end do
            !$omp end do
            !$omp end parallel
            
            !$omp parallel
            !$omp do schedule(runtime) private(k)
            do iCell = 1,nCellsSolve
               do k = 1, maxLevelCell(iCell)
                  velocityZonalTimesTemperature_GM(k,iCell) = GMBolusVel
                  velocityMeridionalTimesTemperature_GM(k,iCell) = GMBol
                  velocityZonalTimesSalinity_GM(k,iCell) = GMBolusVeloci
                  velocityMeridionalTimesSalinity_GM(k,iCell) = GMBolusV
                end do
            end do
            !$omp end do
            !$omp end parallel
         endif

         ! if submeso is active, include the MLE variables.
         ! I split the MLE, GM and non-GM variables into separate loops 
         ! improved readability. 
         if (config_submesoscale_enable) then
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
               velocityMeridionalTimesTemperature_MLE)
            call mpas_pool_get_array(eddyProductVariablesAMPool,'normalM
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
            call mpas_pool_get_array(eddyProductVariablesAMPool,'velocit
               velocityMeridionalTimesSalinity_MLE)
            call mpas_pool_get_array(eddyProductVariablesAMPool,'normalM

            !$omp parallel
            !$omp do schedule(runtime) private(cell1, cell2, k)
            do iEdge = 1,nEdges
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)

               do k = 1, maxLevelEdgeTop(iEdge)
                  normalMLEVelocityTimesTemperature(k,iEdge) = 0.5_RKIND
                               activeTracers(index_temperature,k,cell2))
                  normalMLEVelocityTimesSalinity(k,iEdge) = 0.5_RKIND*(a
                               activeTracers(index_salinity,k,cell2)) * 
               end do
            end do
            !$omp end do

            !$omp do schedule(runtime) private(k)
            do iCell = 1,nCellsSolve
               do k = 1, maxLevelCell(iCell)
                  velocityZonalTimesTemperature_MLE(k,iCell) = MLEVeloci
                  velocityMeridionalTimesTemperature_MLE(k,iCell) = MLEV
                  velocityZonalTimesSalinity_MLE(k,iCell) = MLEVelocityZ
                  velocityMeridionalTimesSalinity_MLE(k,iCell) = MLEVelo
                end do
            end do
            !$omp end do
            !$omp end parallel
         endif

         ! in any case, do the computation on resolved velocities
         !$omp parallel
         !$omp do schedule(runtime) private(cell1, cell2, k)
         do iEdge = 1,nEdges
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            do k = 1, maxLevelEdgeTop(iEdge)
               normalVelocityTimesTemperature(k,iEdge) = 0.5_RKIND*(acti
                            activeTracers(index_temperature,k,cell2)) * 
               normalVelocitySquared(k,iEdge) = normalVelocity(k,iEdge)*
               normalVelocityTimesSalinity(k,iEdge) = 0.5_RKIND*(activeT
                            activeTracers(index_salinity,k,cell2)) * nor
            end do
         end do
         !$omp end do
         !$omp end parallel

         !$omp parallel
         !$omp do schedule(runtime) private(k)
         do iCell = 1,nCellsSolve
            SSHSquared(iCell) = ssh(iCell)**2
            do k = 1, maxLevelCell(iCell)
               velocityZonalSquared(k,iCell) = velocityZonal(k,iCell)**2
               velocityMeridionalSquared(k,iCell) = velocityMeridional(k
               velocityZonalTimesTemperature(k,iCell) = velocityZonal(k,
               velocityMeridionalTimesTemperature(k,iCell) = velocityMer
               velocityZonalTimesSalinity(k,iCell) = velocityZonal(k,iCe
               velocityMeridionalTimesSalinity(k,iCell) = velocityMeridi
             end do
         end do
         !$omp end do
         !$omp end parallel

         block => block % next
      end do

   end subroutine ocn_compute_eddy_product_variables!}}}

!***********************************************************************
!
!  routine ocn_restart_eddy_product_variables
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    Oct 2016
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_eddy_product_variables(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

   end subroutine ocn_restart_eddy_product_variables!}}}

!***********************************************************************
!
!  routine ocn_finalize_eddy_product_variables
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    Oct 2016
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_eddy_product_variables(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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

   end subroutine ocn_finalize_eddy_product_variables!}}}

end module ocn_eddy_product_variables

! vim: foldmethod=marker
