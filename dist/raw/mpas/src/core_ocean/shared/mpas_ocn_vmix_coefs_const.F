! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vmix_coefs_const
!
!> \brief MPAS ocean vertical mixing coefficients
!> \author Mark Petersen
!> \date   September 2011
!> \details
!>  This module contains the routines for computing
!>  constant vertical mixing coefficients.
!>
!
!-----------------------------------------------------------------------

module ocn_vmix_coefs_const

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use ocn_constants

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

   private :: ocn_vel_vmix_coefs_const, &
              ocn_tracer_vmix_coefs_const

   public :: ocn_vmix_coefs_const_build, &
             ocn_vmix_coefs_const_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: constViscOn, constDiffOn

   real (kind=RKIND) :: constVisc, constDiff


!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_vmix_coefs_const_build
!
!> \brief   Computes coefficients for vertical mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the vertical mixing coefficients for momentum
!>  and tracers based user choices of mixing parameterization.
!
!-----------------------------------------------------------------------

   subroutine ocn_vmix_coefs_const_build(meshPool, statePool, diagnostic

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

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

      integer :: err1, err2

      real (kind=RKIND), dimension(:,:), pointer :: &
        vertViscTopOfEdge, vertDiffTopOfCell

      integer :: timeLevel

      !-----------------------------------------------------------------
      !
      ! call relevant routines for computing tendencies
      ! note that the user can choose multiple options and the
      !   tendencies will be added together
      !
      !-----------------------------------------------------------------

      err = 0

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_array(diagnosticsPool, 'vertViscTopOfEdge', ver
      call mpas_pool_get_array(diagnosticsPool, 'vertDiffTopOfCell', ver

      call ocn_vel_vmix_coefs_const(meshPool, vertViscTopOfEdge, err1)
      call ocn_tracer_vmix_coefs_const(meshPool, vertDiffTopOfCell, err2

      err = ior(err1, err2)

   !--------------------------------------------------------------------

   end subroutine ocn_vmix_coefs_const_build!}}}

!***********************************************************************
!
!  routine ocn_vel_vmix_coefs_const
!
!> \brief   Computes coefficients for vertical momentum mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the constant vertical mixing coefficients for 
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_vmix_coefs_const(meshPool, vertViscTopOfEdge, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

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

      integer :: iEdge, nEdges
      integer, pointer :: nEdgesSolve

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

      if ( .not. constViscOn ) return

      call mpas_timer_start('vel const coef')
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)

      nEdges = nEdgesSolve

      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         vertViscTopOfEdge(:, iEdge) = vertViscTopOfEdge(:, iEdge) + con
      end do
      !$omp end do

      call mpas_timer_stop('vel const coef')

   !--------------------------------------------------------------------

   end subroutine ocn_vel_vmix_coefs_const!}}}

!***********************************************************************
!
!  routine ocn_tracer_vmix_coefs_const
!
!> \brief   Computes coefficients for vertical tracer mixing
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine computes the constant vertical mixing coefficients for 
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_vmix_coefs_const(meshPool, vertDiffTopOfCell, e

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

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

      integer :: iCell, nCells
      integer, pointer :: nCellsSolve

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

      if ( .not. constDiffOn ) return

      call mpas_timer_start('tracer const coef')

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      nCells = nCellsSolve

      !$omp do schedule(runtime)
      do iCell = 1, nCells
         vertDiffTopOfCell(:, iCell) = vertDiffTopOfCell(:, iCell) + con
      end do
      !$omp end do

      call mpas_timer_stop('tracer const coef')

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_vmix_coefs_const!}}}

!***********************************************************************
!
!  routine ocn_vmix_coefs_const_init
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

   subroutine ocn_vmix_coefs_const_init(err)!{{{

   !--------------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! call individual init routines for each parameterization
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      real (kind=RKIND), pointer :: config_vert_visc, config_vert_diff
      logical, pointer :: config_use_const_visc, config_use_const_diff

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_const_visc', con
      call mpas_pool_get_config(ocnConfigs, 'config_use_const_diff', con
      call mpas_pool_get_config(ocnConfigs, 'config_vert_visc', config_v
      call mpas_pool_get_config(ocnConfigs, 'config_vert_diff', config_v

      constViscOn = config_use_const_visc
      constDiffOn = config_use_const_diff
      constVisc = config_vert_visc
      constDiff = config_vert_diff

!     if (config_vert_visc_type.eq.'const') then
!         constViscOn = .true.
!         constVisc = config_vert_visc
!     endif

!     if (config_vert_diff_type.eq.'const') then
!         constDiffOn = .true.
!         constDiff = config_vert_diff
!     endif


   !--------------------------------------------------------------------

   end subroutine ocn_vmix_coefs_const_init!}}}

!***********************************************************************

end module ocn_vmix_coefs_const

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

! vim: foldmethod=marker
