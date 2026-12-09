! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_zonal_mean
!
!> \brief MPAS ocean analysis core member: zonal_mean
!> \author Mark Petersen
!> \date   March 2014
!> \details
!>  MPAS ocean analysis core member: zonal_mean
!>  Compute zonal means of selected variables
!
!-----------------------------------------------------------------------

module ocn_zonal_mean

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use ocn_constants
   use ocn_diagnostics_routines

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

   public :: ocn_init_zonal_mean, &
             ocn_compute_zonal_mean, &
             ocn_restart_zonal_mean, &
             ocn_finalize_zonal_mean

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_zonal_mean
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    March 2014
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_zonal_mean(domain, err)!{{{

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: zonalMeanAMPool
      type (mpas_pool_type), pointer :: meshPool

      integer ::  iBin
      integer, pointer ::  nZonalMeanBins

      real (kind=RKIND) :: binWidth
      ! These are array size 1 because mpas_dmpar_min_real_array calls r
      real (kind=RKIND), dimension(1) :: minBin, maxBin, minBinDomain, m
      real (kind=RKIND), dimension(:), pointer ::  binCenterZonalMean, b

      real (kind=RKIND), pointer :: config_AM_zonalMean_min_bin, config_

      logical, pointer :: on_a_sphere

      dminfo = domain % dminfo

      err = 0

      minBin =  1.0e34_RKIND
      maxBin = -1.0e34_RKIND

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nZo
      call mpas_pool_get_subpool(domain % blocklist % structs, 'zonalMea

      call mpas_pool_get_config(domain % configs, 'config_AM_zonalMean_m
      call mpas_pool_get_config(domain % configs, 'config_AM_zonalMean_m

      call mpas_pool_get_array(zonalMeanAMPool, 'binCenterZonalMean', bi
      call mpas_pool_get_array(zonalMeanAMPool, 'binBoundaryZonalMean', 

      ! Find min and max values of binning variable.
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

         ! Bin by latitude on a sphere, by yCell otherwise.
         if (on_a_sphere) then
            call mpas_pool_get_array(meshPool, 'latCell', binVariable)
         else
            call mpas_pool_get_array(meshPool, 'yCell', binVariable)
         end if

         minBin = min(minBin, minval(binVariable) )
         maxBin = max(maxBin, maxval(binVariable) )

         block => block % next
      end do

      call mpas_dmpar_min_real_array(dminfo, 1, minBin, minBinDomain)
      call mpas_dmpar_max_real_array(dminfo, 1, maxBin, maxBinDomain)

      ! Set up bins.
      binBoundaryZonalMean = -1.0e34_RKIND
      binCenterZonalMean = -1.0e34_RKIND

      ! Change min and max bin bounds to configuration settings, if appl
      if (config_AM_zonalMean_min_bin > -1.0e33_RKIND) then
         minBinDomain(1) = config_AM_zonalMean_min_bin
      else
         ! use measured min value, but decrease slightly to include leas
         minBinDomain(1) = minBinDomain(1) - 1.0e-10_RKIND * abs(minBinD
      end if

      if (config_AM_zonalMean_max_bin > -1.0e33_RKIND) then
         maxBinDomain(1) = config_AM_zonalMean_max_bin
      else
         ! use measured max value, but increase slightly to include max 
         maxBinDomain(1) = maxBinDomain(1) + 1.0e-10_RKIND * abs(maxBinD
      end if

      binBoundaryZonalMean(1) = minBinDomain(1)
      binWidth = (maxBinDomain(1) - minBinDomain(1)) / nZonalMeanBins

      binCenterZonalMean(1) = minBinDomain(1) + binWidth/2.0_RKIND
      do iBin = 2, nZonalMeanBins
         binBoundaryZonalMean(iBin) = binBoundaryZonalMean(iBin-1) + bin
         binCenterZonalMean(iBin) = binCenterZonalMean(iBin-1) + binWidt
      end do
      binBoundaryZonalMean(nZonalMeanBins+1) = binBoundaryZonalMean(nZon

   end subroutine ocn_init_zonal_mean!}}}

!***********************************************************************
!
!  routine ocn_compute_zonal_mean
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    March 2014
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_zonal_mean(domain, timeLevel, err)!{{{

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: zonalMeanAMPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: tracersPool

      integer :: iTracer, k, iCell, kMax
      integer :: iBin, iField, nZonalMeanVariables
      integer, pointer :: num_activeTracers, nCellsSolve, nVertLevels, n
      integer, dimension(:), pointer :: maxLevelCell

      real (kind=RKIND), dimension(:), pointer ::  areaCell, binVariable
      real (kind=RKIND), dimension(:,:), pointer :: velocityZonal, veloc
      real (kind=RKIND), dimension(:,:), pointer :: velocityZonalZonalMe
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
      real (kind=RKIND), dimension(:,:,:), allocatable :: sumZonalMean, 
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersZonalMean

      logical, pointer :: on_a_sphere

      err = 0
      dminfo = domain % dminfo

      call mpas_pool_get_subpool(domain % blocklist % structs, 'zonalMea
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_dimension(tracersPool, 'num_activeTracers', num
      nZonalMeanVariables = num_activeTracers + 3

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nZo
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe

      call mpas_pool_get_array(zonalMeanAMPool, 'binBoundaryZonalMean', 

      allocate(sumZonalMean(nZonalMeanVariables,nVertLevels,nZonalMeanBi
         totalSumZonalMean(nZonalMeanVariables,nVertLevels,nZonalMeanBin
         normZonalMean(nZonalMeanVariables,nVertLevels,nZonalMeanBins))

      sumZonalMean = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)


         !state => block % state % time_levs(timeLevel) % state
         !mesh => block % mesh
         !scratch => block % scratch
         !diagnostics => block % diagnostics

         call mpas_pool_get_dimension(tracersPool, 'num_activeTracers', 

         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',

         call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr
         call mpas_pool_get_array(diagnosticsPool, 'velocityZonal', velo
         call mpas_pool_get_array(diagnosticsPool, 'velocityMeridional',

         ! Bin by latitude on a sphere, by yCell otherwise.
         if (on_a_sphere) then
            call mpas_pool_get_array(meshPool, 'latCell', binVariable)
         else
            call mpas_pool_get_array(meshPool, 'yCell', binVariable)
         end if

         ! note that sum is for each vertical index, which is a little w
         do iCell = 1, nCellsSolve
            kMax = maxLevelCell(iCell)

            if (binVariable(iCell) .lt. binBoundaryZonalMean(1)) cycle

            do iBin = 1, nZonalMeanBins
               if (binVariable(iCell) .lt. binBoundaryZonalMean(iBin+1) 

                  do k = 1, kMax

                     ! Field 1 is the total area in this bin, which can 
                     sumZonalMean(1,k,iBin) = sumZonalMean(1,k,iBin) + a

                     do iField = 1,num_activeTracers
                        sumZonalMean(iField+1,k,iBin) = sumZonalMean(iFi
                                                      * areaCell(iCell)
                     enddo

                     iField = num_activeTracers+2
                     sumZonalMean(iField,k,iBin) = sumZonalMean(iField,k
                     iField = iField+1
                     sumZonalMean(iField,k,iBin) = sumZonalMean(iField,k

                  end do
                  exit

               endif
            end do

         end do

         block => block % next
      end do

      ! mpi summation over all processors
      call mpas_dmpar_sum_real_array(dminfo, nVertLevels*nZonalMeanBins*

      ! normalize by area
      do iBin = 1, nZonalMeanBins
         do k = 1, nVertLevels
            ! Check if there is any area accumulated.  If so, normalize 
            if (totalSumZonalMean(1,k,iBin) > 1.0e-12_RKIND) then
               normZonalMean(:,k,iBin) = totalSumZonalMean(:,k,iBin) / t
            else
               normZonalMean(:,k,iBin) = -1.0e34_RKIND
            end if
         end do
      end do
      do iBin = nZonalMeanBins + 1, nZonalMeanBins
         normZonalMean(:,:,iBin) = -1.0e34_RKIND
      end do

      ! Even though these variables do not include an index that is deco
      ! domain partitions, we assign them within a block loop so that al
      ! correct values for writing output.
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_dimension(block % dimensions, 'nZonalMeanBin
         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',

         call mpas_pool_get_subpool(block % structs, 'zonalMeanAM', zona
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

         call mpas_pool_get_dimension(tracersPool, 'num_activeTracers', 

         call mpas_pool_get_array(zonalMeanAMPool, 'tracersZonalMean', t
         call mpas_pool_get_array(zonalMeanAMPool, 'velocityZonalZonalMe
         call mpas_pool_get_array(zonalMeanAMPool, 'velocityMeridionalZo

         do iBin = 1, nZonalMeanBins
            do k = 1, nVertLevels

               do iField = 1, num_activeTracers
                  tracersZonalMean(iField,k,iBin) = normZonalMean(iField
               enddo

               iField = num_activeTracers + 2
               velocityZonalZonalMean(k,iBin) = normZonalMean(iField,k,i
               iField = iField+1
               velocityMeridionalZonalMean(k,iBin) = normZonalMean(iFiel

            end do
         end do

         block => block % next
      end do

      deallocate(sumZonalMean,totalSumZonalMean,normZonalMean)

   end subroutine ocn_compute_zonal_mean!}}}

!***********************************************************************
!
!  routine ocn_restart_zonal_mean
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    March 2014
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_zonal_mean(domain, err)!{{{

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

   end subroutine ocn_restart_zonal_mean!}}}

!***********************************************************************
!
!  routine ocn_finalize_zonal_mean
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    March 2014
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_zonal_mean(domain, err)!{{{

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

   end subroutine ocn_finalize_zonal_mean!}}}

end module ocn_zonal_mean

! vim: foldmethod=marker
