! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_tracer_advection
!
!> \brief MPAS ocean tracer advection driver
!> \author Mark Petersen, David Lee, Doug Jacobsen
!> \date   October 2017
!> \details
!>  This module contains driver routine for tracer advection tendencys
!>  as well as the routines for setting up advection coefficients and
!>  initialization of the advection routines.
!
!-----------------------------------------------------------------------

module ocn_tracer_advection

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_sort
   use mpas_hash
   use mpas_timer

   use ocn_tracer_advection_std
   use ocn_tracer_advection_mono

   use ocn_constants

   implicit none
   private
   save

   public :: ocn_tracer_advection_init,         &
             ocn_tracer_advection_tend

   logical :: tracerAdvOn
   logical :: monotonicOn

   contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine ocn_tracer_advection_tend
!
!> \brief MPAS ocean tracer advection tendency
!> \author Mark Petersen, David Lee, Doug Jacobsen
!> \date   October 2017
!> \details
!>  This routine is the driver routine for computing the tendency for
!>  advection of tracers.
!
!-----------------------------------------------------------------------
   subroutine ocn_tracer_advection_tend(tracers, normalThicknessFlux, w,
                                        scratchPool, diagnosticsPool, te

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tend !< Inpu
      real (kind=RKIND), dimension(:,:,:), intent(in) :: tracers !< Inpu
      real (kind=RKIND), dimension(:,:), intent(in) :: normalThicknessFl
      real (kind=RKIND), dimension(:,:), intent(in) :: w  !< Input: Vert
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThickness  !
      real (kind=RKIND), intent(in) :: dt !< Input: Time step
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: poo

      real (kind=RKIND), dimension(:,:), pointer :: advCoefs, advCoefs3r

      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop, n
      integer, dimension(:,:), pointer :: highOrderAdvectionMask, edgeSi

      character (len=*), intent(in) :: tracerGroupName ! variable to che
      if(.not. tracerAdvOn) return

      call mpas_timer_start("tracer adv")

      call mpas_pool_get_array(meshPool, 'advCoefs', advCoefs)
      call mpas_pool_get_array(meshPool, 'advCoefs3rd', advCoefs3rd)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'highOrderAdvectionMask', highO
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'nAdvCellsForEdge', nAdvCellsFo
      call mpas_pool_get_array(meshPool, 'advCellsForEdge', advCellsForE

      if(monotonicOn) then
         call ocn_tracer_advection_mono_tend(tracers, advCoefs, advCoefs
            nAdvCellsForEdge, advCellsForEdge, normalThicknessFlux, w, l
            dt, meshPool, scratchPool, diagnosticsPool, tend, maxLevelCe
            highOrderAdvectionMask, edgeSignOnCell, tracerGroupName)
      else
         call ocn_tracer_advection_std_tend(tracers, advCoefs, advCoefs3
            nAdvCellsForEdge, advCellsForEdge, normalThicknessFlux, w, l
            layerThickness, dt, meshPool, scratchPool, tend, maxLevelCel
            highOrderAdvectionMask, edgeSignOnCell)
      endif

      call mpas_timer_stop("tracer adv")
   end subroutine ocn_tracer_advection_tend!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine ocn_tracer_advection_init
!
!> \brief MPAS ocean tracer advection tendency
!> \author Mark Petersen, David Lee, Doug Jacobsen
!> \date   October 2017
!> \details
!>  This routine is the driver routine for initialization of
!>  the tracer advection routines.
!
!-----------------------------------------------------------------------
   subroutine ocn_tracer_advection_init(err)!{{{

      integer, intent(inout) :: err !< Input/Output: Error flag

      integer :: err_tmp

      logical, pointer :: config_disable_tr_adv, config_dzdk_positive, c
      integer, pointer :: config_horiz_tracer_adv_order, config_vert_tra
      real (kind=RKIND), pointer :: config_coef_3rd_order

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_num_halos', config_n
      call mpas_pool_get_config(ocnConfigs, 'config_disable_tr_adv', con
      call mpas_pool_get_config(ocnConfigs, 'config_dzdk_positive', conf
      call mpas_pool_get_config(ocnConfigs, 'config_check_tracer_monoton
      call mpas_pool_get_config(ocnConfigs, 'config_horiz_tracer_adv_ord
      call mpas_pool_get_config(ocnConfigs, 'config_vert_tracer_adv_orde
      call mpas_pool_get_config(ocnConfigs, 'config_coef_3rd_order', con
      call mpas_pool_get_config(ocnConfigs, 'config_monotonic', config_m

      tracerAdvOn = .true.

      if(config_disable_tr_adv) tracerAdvOn = .false.

      call ocn_tracer_advection_std_init(config_horiz_tracer_adv_order, 
                                         config_dzdk_positive, config_ch
      call ocn_tracer_advection_mono_init(config_num_halos, config_horiz
                                          config_coef_3rd_order, config_

      err = ior(err, err_tmp)

      monotonicOn = .false.

      if(config_monotonic) then
         monotonicOn = .true.
      endif

   end subroutine ocn_tracer_advection_init!}}}

end module ocn_tracer_advection
