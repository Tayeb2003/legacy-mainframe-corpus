! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!

#ifdef MPAS_OPENACC
#define MPAS_ACC_TIMER_START(X) call mpas_timer_start(X)
#define MPAS_ACC_TIMER_STOP(X) call mpas_timer_stop(X)
#else
#define MPAS_ACC_TIMER_START(X)
#define MPAS_ACC_TIMER_STOP(X)
#endif

module atm_time_integration

   use mpas_pool_routines
   use mpas_kind_types
   use mpas_constants
   use mpas_dmpar
   use mpas_vector_reconstruction
   ! Added only clause to keep xlf90 from getting confused from the over
   use mpas_derived_types, only : MPAS_Time_type, MPAS_TimeInterval_type
   use mpas_timekeeping, only: mpas_set_time, mpas_set_timeInterval, mpa
   use mpas_timer, only: mpas_timer_start, mpas_timer_stop

#ifdef DO_PHYSICS
   use mpas_atmphys_driver_microphysics
   use mpas_atmphys_interface, only: pre_microphysics, post_microphysics
   use mpas_atmphys_todynamics
   use mpas_atmphys_utilities
#endif

   use mpas_atm_boundaries, only : nSpecZone, nRelaxZone, nBdyZone, mpas
   
   use mpas_atm_iau  
   use mpas_atm_dissipation_models

   ! Provides definition of halo_exchange_routine
#include "mpas_halo_interface.inc"

   integer :: timerid, secs, u_secs

   ! Used to store physics tendencies for dynamics variables
   real (kind=RKIND), dimension(:,:), pointer :: tend_ru_physics, tend_r
   
   ! Used in compute_dyn_tend
   real (kind=RKIND), allocatable, dimension(:,:) :: qtot 
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_theta, delsq_
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_u
!   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_circulation 
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_vorticity
   real (kind=RKIND), allocatable, dimension(:,:) :: dpdz
   !$acc declare create(qtot)
   !$acc declare create(delsq_theta, delsq_w, delsq_divergence)
   !$acc declare create(delsq_u, delsq_vorticity, dpdz)

   ! Used in atm_advance_scalars
   real (kind=RKIND), dimension(:,:,:), allocatable :: horiz_flux_array
   !$acc declare create(horiz_flux_array)

   ! Used in atm_advance_scalars_mono
   real (kind=RKIND), dimension(:,:), allocatable :: scalar_old_arr, sca
   real (kind=RKIND), dimension(:,:), allocatable :: s_max_arr, s_min_ar
   real (kind=RKIND), dimension(:,:), allocatable :: flux_array
   real (kind=RKIND), dimension(:,:), allocatable :: flux_upwind_tmp_arr
   real (kind=RKIND), dimension(:,:), allocatable :: flux_tmp_arr
   real (kind=RKIND), dimension(:,:), allocatable :: wdtn_arr
   real (kind=RKIND), dimension(:,:), allocatable :: rho_zz_int
   !$acc declare create(scalar_old_arr, scalar_new_arr)
   !$acc declare create(s_max_arr, s_min_arr)
   !$acc declare create(flux_array, flux_upwind_tmp_arr)
   !$acc declare create(flux_tmp_arr, wdtn_arr)
   !$acc declare create(rho_zz_int)

   real (kind=RKIND), dimension(:,:), allocatable :: ru_driving_tend ! r
   real (kind=RKIND), dimension(:,:), allocatable :: rt_driving_tend ! r
   real (kind=RKIND), dimension(:,:), allocatable :: rho_driving_tend ! 
   !$acc declare create(ru_driving_tend)
   !$acc declare create(rt_driving_tend)
   !$acc declare create(rho_driving_tend)

   real (kind=RKIND), dimension(:,:,:), allocatable :: scalars_driving !
   real (kind=RKIND), dimension(:,:), allocatable :: ru_driving_values !
   real (kind=RKIND), dimension(:,:), allocatable :: rt_driving_values !
   real (kind=RKIND), dimension(:,:), allocatable :: rho_driving_values 
   !$acc declare create(scalars_driving)
   !$acc declare create(ru_driving_values)
   !$acc declare create(rt_driving_values)
   !$acc declare create(rho_driving_values)

   integer, dimension(:), pointer :: bdyMaskEdge ! regional_MPAS additio
   logical :: config_apply_lbcs
   
   ! Used in compute_solve_diagnostics
   real (kind=RKIND), allocatable, dimension(:,:) :: ke_vertex
   real (kind=RKIND), allocatable, dimension(:,:) :: ke_edge
   !$acc declare create(ke_vertex, ke_edge)

   type (MPAS_Clock_type), pointer, private :: clock
   type (block_type), pointer, private :: block


   ! Used for Rayleigh damping on u
   ! NB: We do not necessarily want this to vary with calendar, as it is
   ! a timescale in seconds given a timescale in days, and it could be r
   ! if damping in the model changed with the simulation calendar
   real (kind=RKIND), parameter, private :: seconds_per_day = 86400.0_RK


   contains


   !********************************************************************
   !
   !  routine mpas_atm_dynamics_checks
   !
   !> \brief   Checks compatibility of dynamics settings
   !> \author  Michael Duda
   !> \date    14 June 2023
   !> \details
   !>  This routine checks that dynamics settings are valid.
   !>  Specifically,the following are checked by this routine:
   !>
   !>  1) config_positive_definite == .false.
   !>
   !>  At present only a warning is printed in the case of a failed chec
   !>  and a value of 0 is always returned by the ierr argument. However
   !>  warnings may be escalated to errors in future.
   !
   !--------------------------------------------------------------------
   subroutine mpas_atm_dynamics_checks(dminfo, blockList, streamManager,

       use mpas_log, only : mpas_log_write
       use mpas_derived_types, only : dm_info, block_type, MPAS_LOG_WARN
       use mpas_pool_routines, only : mpas_pool_get_config

       implicit none

       type (dm_info), pointer :: dminfo
       type (block_type), pointer :: blockList
       type (MPAS_streamManager_type), pointer :: streamManager
       integer, intent(out) :: ierr

       logical, pointer :: config_positive_definite
       real (kind=RKIND), pointer :: config_epssm


       call mpas_log_write('')
       call mpas_log_write('Checking consistency of dynamics settings...

       !
       ! Check that config_positive_definite == .false., since the posit
       ! option is currently unimplemented.
       !
       nullify(config_positive_definite)
       call mpas_pool_get_config(blocklist % configs, 'config_positive_d

       if (config_positive_definite) then
           call mpas_log_write('The positive definite advection option i
                               messageType=MPAS_LOG_WARN)
           call mpas_log_write('setting config_positive_definite = true 
                               messageType=MPAS_LOG_WARN)
           call mpas_log_write('Please remove the specification of confi
                               messageType=MPAS_LOG_WARN)
           call mpas_log_write('&nhyd_model namelist group.', &
                               messageType=MPAS_LOG_WARN)
           call mpas_log_write('')
       end if

       !
       ! Check whether old config_epssm namelist option has been specifi
       !
       nullify(config_epssm)
       call mpas_pool_get_config(blocklist % configs, 'config_epssm', co

       if (associated(config_epssm)) then
           if (config_epssm /= 0.0_RKIND) then
               call mpas_log_write('The specification of the off-centeri
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('acoustic integration using config_ep
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('no longer supported.', &
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('Please use the namelist options', &
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('  config_epssm_minimum', &
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('  config_epssm_maximum', &
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('  config_epssm_transition_bottom_z',
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('  config_epssm_transition_top_z', &
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('in the &damping namelist group to sp
                                   messageType=MPAS_LOG_WARN)
               call mpas_log_write('')
           end if
       end if

       call mpas_log_write(' ----- done checking dynamics settings -----
       call mpas_log_write('')

       ierr = 0

   end subroutine mpas_atm_dynamics_checks


   !--------------------------------------------------------------------
   !  routine MPAS_atm_dynamics_init
   !
   !> \brief Initialize the dynamics
   !> \date  28 July 2021
   !> \details
   !>  Prepare the dynamics component of MPAS-Atmosphere for time integr
   !>  This may involve, for example, allocating dynamics-local storage 
   !>  initializing data structures used throughout the dynamics. Since 
   !>  routine is called once before the first integration step, the wor
   !>  by this routine is generally persistent across all calls to the d
   !>  core, in contrast to work that is performed at the beginning of e
   !>  to the dynamical core.
   !
   !--------------------------------------------------------------------
   subroutine mpas_atm_dynamics_init(domain)

      implicit none

      type (domain_type), intent(inout) :: domain

#ifdef MPAS_CAM_DYCORE
      ! Used in allocating scratch fields for physics tendencies
      type (mpas_pool_type), pointer :: tend_physics
      type (field2DReal), pointer :: tend_ru_physicsField, tend_rtheta_p
#endif

#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh

      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs_3rd
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      integer, dimension(:), pointer :: bdyMaskCell
      integer, dimension(:), pointer :: bdyMaskEdge
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge
      real (kind=RKIND), dimension(:), pointer :: invDvEdge
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: invDcEdge
      integer, dimension(:,:), pointer :: edgesOnEdge
      integer, dimension(:,:), pointer :: edgesOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign
      integer, dimension(:), pointer :: nEdgesOnEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: invAreaTriangle
      integer, dimension(:,:), pointer :: kiteForCell
      real (kind=RKIND), dimension(:,:), pointer :: kiteAreasOnVertex
      real (kind=RKIND), dimension(:), pointer :: fEdge
      real (kind=RKIND), dimension(:), pointer :: fVertex
      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:), pointer :: rdzw
      real (kind=RKIND), dimension(:), pointer :: rdzu
      real (kind=RKIND), dimension(:,:,:), pointer :: zb_cell
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3_cell
      real (kind=RKIND), dimension(:), pointer :: fzm
      real (kind=RKIND), dimension(:), pointer :: fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3
      integer, dimension(:), pointer :: nearestRelaxationCell
      real (kind=RKIND), dimension(:,:), pointer :: zgrid
      real (kind=RKIND), dimension(:,:), pointer :: zxu
      real (kind=RKIND), dimension(:,:), pointer :: dss
      real (kind=RKIND), dimension(:), pointer :: etp
      real (kind=RKIND), dimension(:), pointer :: etm
      real (kind=RKIND), dimension(:), pointer :: ewp
      real (kind=RKIND), dimension(:), pointer :: ewm
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskCell
      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalCel
      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalEdg
      real (kind=RKIND), dimension(:), pointer :: latCell
      real (kind=RKIND), dimension(:), pointer :: lonCell
      real (kind=RKIND), dimension(:,:,:), pointer :: coeffs_reconstruct
      real (kind=RKIND), dimension(:), pointer :: latEdge
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: meshScalingDel2
      real (kind=RKIND), dimension(:), pointer :: meshScalingDel4
      real (kind=RKIND), dimension(:), pointer :: u_init, v_init, qv_ini
      real (kind=RKIND), dimension(:,:), pointer :: t_init
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c2
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_s2
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_cs
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_s
#endif

#ifdef MPAS_CAM_DYCORE
      nullify(tend_physics)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend_phy

      call mpas_pool_get_field(tend_physics, 'tend_rtheta_physics', tend
      call mpas_allocate_scratch_field(tend_rtheta_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_rho_physics', tend_rh
      call mpas_allocate_scratch_field(tend_rho_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_ru_physics', tend_ru_
      call mpas_allocate_scratch_field(tend_ru_physicsField)
#endif

#ifdef MPAS_OPENACC
      nullify(mesh)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m

      MPAS_ACC_TIMER_START('mpas_dynamics_init [ACC_data_xfer]')

      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      !$acc enter data copyin(dvEdge)

      call mpas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      !$acc enter data copyin(cellsOnCell)

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      !$acc enter data copyin(cellsOnEdge)

      call mpas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      !$acc enter data copyin(advCellsForEdge)

      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      !$acc enter data copyin(edgesOnCell)

      call mpas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdg
      !$acc enter data copyin(nAdvCellsForEdge)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      !$acc enter data copyin(nEdgesOnCell)

      call mpas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      !$acc enter data copyin(adv_coefs)

      call mpas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)
      !$acc enter data copyin(adv_coefs_3rd)

      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      !$acc enter data copyin(edgesOnCell_sign)

      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      !$acc enter data copyin(invAreaCell)

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      !$acc enter data copyin(bdyMaskCell)

      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)
      !$acc enter data copyin(bdyMaskEdge)

      call mpas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdg
      !$acc enter data copyin(specZoneMaskEdge)

      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      !$acc enter data copyin(invDvEdge)

      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      !$acc enter data copyin(dcEdge)

      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      !$acc enter data copyin(invDcEdge)

      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      !$acc enter data copyin(edgesOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      !$acc enter data copyin(edgesOnVertex)

      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      !$acc enter data copyin(edgesOnVertex_sign)

      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      !$acc enter data copyin(nEdgesOnEdge)

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      !$acc enter data copyin(weightsOnEdge)

      call mpas_pool_get_array(mesh, 'cellsOnVertex', cellsOnVertex)
      !$acc enter data copyin(cellsOnVertex)

      call mpas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      !$acc enter data copyin(verticesOnCell)

      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      !$acc enter data copyin(verticesOnEdge)

      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      !$acc enter data copyin(invAreaTriangle)

      call mpas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      !$acc enter data copyin(kiteForCell)

      call mpas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVer
      !$acc enter data copyin(kiteAreasOnVertex)

      call mpas_pool_get_array(mesh, 'fVertex', fVertex)
      !$acc enter data copyin(fVertex)

      call mpas_pool_get_array(mesh, 'fEdge', fEdge)
      !$acc enter data copyin(fEdge)

      call mpas_pool_get_array(mesh, 'zz', zz)
      !$acc enter data copyin(zz)

      call mpas_pool_get_array(mesh, 'rdzw', rdzw)
      !$acc enter data copyin(rdzw)

      call mpas_pool_get_array(mesh, 'rdzu', rdzu)
      !$acc enter data copyin(rdzu)

      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      !$acc enter data copyin(zb_cell)

      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      !$acc enter data copyin(zb3_cell)

      call mpas_pool_get_array(mesh, 'fzm', fzm)
      !$acc enter data copyin(fzm)

      call mpas_pool_get_array(mesh, 'fzp', fzp)
      !$acc enter data copyin(fzp)

      call mpas_pool_get_array(mesh, 'zb', zb)
      !$acc enter data copyin(zb)

      call mpas_pool_get_array(mesh, 'zb3', zb3)
      !$acc enter data copyin(zb3)

      call mpas_pool_get_array(mesh, 'nearestRelaxationCell', nearestRel
      !$acc enter data copyin(nearestRelaxationCell)

      call mpas_pool_get_array(mesh, 'zgrid', zgrid)
      !$acc enter data copyin(zgrid)

      call mpas_pool_get_array(mesh, 'zxu', zxu)
      !$acc enter data copyin(zxu)

      call mpas_pool_get_array(mesh, 'dss', dss)
      !$acc enter data copyin(dss)

      call mpas_pool_get_array(mesh, 'etp', etp)
      !$acc enter data copyin(etp)

      call mpas_pool_get_array(mesh, 'etm', etm)
      !$acc enter data copyin(etm)

      call mpas_pool_get_array(mesh, 'ewp', ewp)
      !$acc enter data copyin(ewp)

      call mpas_pool_get_array(mesh, 'ewm', ewm)
      !$acc enter data copyin(ewm)

      call mpas_pool_get_array(mesh, 'specZoneMaskCell', specZoneMaskCel
      !$acc enter data copyin(specZoneMaskCell)

      call mpas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScal
      !$acc enter data copyin(meshScalingRegionalCell)

      call mpas_pool_get_array(mesh, 'meshScalingRegionalEdge', meshScal
      !$acc enter data copyin(meshScalingRegionalEdge)

      call mpas_pool_get_array(mesh, 'latCell', latCell)
      !$acc enter data copyin(latCell)

      call mpas_pool_get_array(mesh, 'lonCell', lonCell)
      !$acc enter data copyin(lonCell)

      call mpas_pool_get_array(mesh, 'coeffs_reconstruct', coeffs_recons
      !$acc enter data copyin(coeffs_reconstruct)

      call mpas_pool_get_array(mesh, 'latEdge', latEdge)
      !$acc enter data copyin(latEdge)

      call mpas_pool_get_array(mesh, 'angleEdge', angleEdge)
      !$acc enter data copyin(angleEdge)

      call mpas_pool_get_array(mesh, 'meshScalingDel2', meshScalingDel2)
      !$acc enter data copyin(meshScalingDel2)

      call mpas_pool_get_array(mesh, 'meshScalingDel4', meshScalingDel4)
      !$acc enter data copyin(meshScalingDel4)

      call mpas_pool_get_array(mesh, 'u_init', u_init)
      !$acc enter data copyin(u_init)

      call mpas_pool_get_array(mesh, 'v_init', v_init)
      !$acc enter data copyin(v_init)

      call mpas_pool_get_array(mesh, 't_init', t_init)
      !$acc enter data copyin(t_init)

      call mpas_pool_get_array(mesh, 'qv_init', qv_init)
      !$acc enter data copyin(qv_init)

      call mpas_pool_get_array(mesh, 'deformation_coef_c2', deformation_
      !$acc enter data copyin(deformation_coef_c2)

      call mpas_pool_get_array(mesh, 'deformation_coef_s2', deformation_
      !$acc enter data copyin(deformation_coef_s2)

      call mpas_pool_get_array(mesh, 'deformation_coef_cs', deformation_
      !$acc enter data copyin(deformation_coef_cs)

      call mpas_pool_get_array(mesh, 'deformation_coef_c', deformation_c
      !$acc enter data copyin(deformation_coef_c)

      call mpas_pool_get_array(mesh, 'deformation_coef_s', deformation_c
      !$acc enter data copyin(deformation_coef_s)

      MPAS_ACC_TIMER_STOP('mpas_dynamics_init [ACC_data_xfer]')
#endif

   end subroutine mpas_atm_dynamics_init

   subroutine mpas_atm_pre_compute_solve_diagnostics(block)

      implicit none

      type (block_type), intent(inout) :: block

#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: tend_physics
      real (kind=RKIND), dimension(:,:), pointer :: rthdynten

      real (kind=RKIND), dimension(:,:), pointer :: h_edge, v, vorticity
                                                   pv_vertex, pv_cell, g
      real (kind=RKIND), dimension(:,:), pointer :: u, h

      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:,:,:), pointer :: zb_cell
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3_cell
      real (kind=RKIND), dimension(:), pointer :: fzm
      real (kind=RKIND), dimension(:), pointer :: fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3


      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs_3rd
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      integer, dimension(:), pointer :: bdyMaskCell
      integer, dimension(:), pointer :: bdyMaskEdge
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge
      real (kind=RKIND), dimension(:), pointer :: invDvEdge
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: invDcEdge
      integer, dimension(:,:), pointer :: edgesOnEdge
      integer, dimension(:,:), pointer :: edgesOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign
      integer, dimension(:), pointer :: nEdgesOnEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: invAreaTriangle
      integer, dimension(:,:), pointer :: kiteForCell
      real (kind=RKIND), dimension(:,:), pointer :: kiteAreasOnVertex
      real (kind=RKIND), dimension(:), pointer :: fEdge
      real (kind=RKIND), dimension(:), pointer :: fVertex

      nullify(mesh)
      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      nullify(state)
      call mpas_pool_get_subpool(block % structs, 'state', state)
      nullify(diag)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)

      MPAS_ACC_TIMER_START('first_compute_solve_diagnostics [ACC_data_xf

      call mpas_pool_get_array(state, 'rho_zz', h, 1)
      !$acc enter data copyin(h)

      call mpas_pool_get_array(state, 'u', u, 1)
      !$acc enter data copyin(u)

      call mpas_pool_get_array(diag, 'v', v)
      !$acc enter data copyin(v)

      call mpas_pool_get_array(diag, 'rho_edge', h_edge)
      !$acc enter data copyin(h_edge)

      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      !$acc enter data copyin(vorticity)

      call mpas_pool_get_array(diag, 'divergence', divergence)
      !$acc enter data copyin(divergence)

      call mpas_pool_get_array(diag, 'ke', ke)
      !$acc enter data copyin(ke)

      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      !$acc enter data copyin(pv_edge)

      call mpas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      !$acc enter data copyin(pv_vertex)

      call mpas_pool_get_array(diag, 'pv_cell', pv_cell)
      !$acc enter data copyin(pv_cell)

      call mpas_pool_get_array(diag, 'gradPVn', gradPVn)
      !$acc enter data copyin(gradPVn)

      call mpas_pool_get_array(diag, 'gradPVt', gradPVt)
      !$acc enter data copyin(gradPVt)

      ! Required by atm_init_coupled_diagnostics
      call mpas_pool_get_array(mesh, 'zz', zz)
      !$acc enter data copyin(zz)

      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      !$acc enter data copyin(zb_cell)

      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      !$acc enter data copyin(zb3_cell)

      call mpas_pool_get_array(mesh, 'fzm', fzm)
      !$acc enter data copyin(fzm)

      call mpas_pool_get_array(mesh, 'fzp', fzp)
      !$acc enter data copyin(fzp)

      call mpas_pool_get_array(mesh, 'zb', zb)
      !$acc enter data copyin(zb)

      call mpas_pool_get_array(mesh, 'zb3', zb3)
      !$acc enter data copyin(zb3)

      ! Required by atm_compute_solve_diagnostics
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      !$acc enter data copyin(dvEdge)

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      !$acc enter data copyin(cellsOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      !$acc enter data copyin(edgesOnCell)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      !$acc enter data copyin(nEdgesOnCell)

      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      !$acc enter data copyin(edgesOnCell_sign)

      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      !$acc enter data copyin(invAreaCell)

      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      !$acc enter data copyin(invDvEdge)

      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      !$acc enter data copyin(dcEdge)

      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      !$acc enter data copyin(invDcEdge)

      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      !$acc enter data copyin(edgesOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      !$acc enter data copyin(edgesOnVertex)

      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      !$acc enter data copyin(edgesOnVertex_sign)

      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      !$acc enter data copyin(nEdgesOnEdge)

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      !$acc enter data copyin(weightsOnEdge)

      call mpas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      !$acc enter data copyin(verticesOnCell)

      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      !$acc enter data copyin(verticesOnEdge)

      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      !$acc enter data copyin(invAreaTriangle)

      call mpas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      !$acc enter data copyin(kiteForCell)

      call mpas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVer
      !$acc enter data copyin(kiteAreasOnVertex)

      call mpas_pool_get_array(mesh, 'fVertex', fVertex)
      !$acc enter data copyin(fVertex)

      MPAS_ACC_TIMER_STOP('first_compute_solve_diagnostics [ACC_data_xfe
#endif

   end subroutine mpas_atm_pre_compute_solve_diagnostics


   subroutine mpas_atm_post_compute_solve_diagnostics(block)

      implicit none

      type (block_type), intent(inout) :: block

#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: tend_physics
      real (kind=RKIND), dimension(:,:), pointer :: rthdynten

      real (kind=RKIND), dimension(:,:), pointer :: h_edge, v, vorticity
                                                   pv_vertex, pv_cell, g
      real (kind=RKIND), dimension(:,:), pointer :: u, h

      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:,:,:), pointer :: zb_cell
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3_cell
      real (kind=RKIND), dimension(:), pointer :: fzm
      real (kind=RKIND), dimension(:), pointer :: fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3


      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs_3rd
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      integer, dimension(:), pointer :: bdyMaskCell
      integer, dimension(:), pointer :: bdyMaskEdge
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge
      real (kind=RKIND), dimension(:), pointer :: invDvEdge
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: invDcEdge
      integer, dimension(:,:), pointer :: edgesOnEdge
      integer, dimension(:,:), pointer :: edgesOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign
      integer, dimension(:), pointer :: nEdgesOnEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: invAreaTriangle
      integer, dimension(:,:), pointer :: kiteForCell
      real (kind=RKIND), dimension(:,:), pointer :: kiteAreasOnVertex
      real (kind=RKIND), dimension(:), pointer :: fEdge
      real (kind=RKIND), dimension(:), pointer :: fVertex

      nullify(mesh)
      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      nullify(state)
      call mpas_pool_get_subpool(block % structs, 'state', state)
      nullify(diag)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)

      MPAS_ACC_TIMER_START('first_compute_solve_diagnostics [ACC_data_xf

      call mpas_pool_get_array(state, 'rho_zz', h, 1)
      !$acc exit data copyout(h)
      call mpas_pool_get_array(state, 'u', u, 1)
      !$acc exit data copyout(u)

      call mpas_pool_get_array(diag, 'v', v)
      !$acc exit data copyout(v)
      call mpas_pool_get_array(diag, 'rho_edge', h_edge)
      !$acc exit data copyout(h_edge)
      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      !$acc exit data copyout(vorticity)
      call mpas_pool_get_array(diag, 'divergence', divergence)
      !$acc exit data copyout(divergence)
      call mpas_pool_get_array(diag, 'ke', ke)
      !$acc exit data copyout(ke)
      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      !$acc exit data copyout(pv_edge)
      call mpas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      !$acc exit data copyout(pv_vertex)
      call mpas_pool_get_array(diag, 'pv_cell', pv_cell)
      !$acc exit data copyout(pv_cell)
      call mpas_pool_get_array(diag, 'gradPVn', gradPVn)
      !$acc exit data copyout(gradPVn)
      call mpas_pool_get_array(diag, 'gradPVt', gradPVt)
      !$acc exit data copyout(gradPVt)

      ! Required by atm_init_coupled_diagnostics
      call mpas_pool_get_array(mesh, 'zz', zz)
      !$acc exit data delete(zz)

      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      !$acc exit data delete(zb_cell)

      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      !$acc exit data delete(zb3_cell)

      call mpas_pool_get_array(mesh, 'fzm', fzm)
      !$acc exit data delete(fzm)

      call mpas_pool_get_array(mesh, 'fzp', fzp)
      !$acc exit data delete(fzp)

      call mpas_pool_get_array(mesh, 'zb', zb)
      !$acc exit data delete(zb)

      call mpas_pool_get_array(mesh, 'zb3', zb3)
      !$acc exit data delete(zb3)


      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      !$acc exit data delete(dvEdge)

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      !$acc exit data delete(cellsOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      !$acc exit data delete(edgesOnCell)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      !$acc exit data delete(nEdgesOnCell)

      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      !$acc exit data delete(edgesOnCell_sign)

      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      !$acc exit data delete(invAreaCell)

      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      !$acc exit data delete(invDvEdge)

      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      !$acc exit data delete(dcEdge)

      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      !$acc exit data delete(invDcEdge)

      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      !$acc exit data delete(edgesOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      !$acc exit data delete(edgesOnVertex)

      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      !$acc exit data delete(edgesOnVertex_sign)

      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      !$acc exit data delete(nEdgesOnEdge)

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      !$acc exit data delete(weightsOnEdge)

      call mpas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      !$acc exit data delete(verticesOnCell)

      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      !$acc exit data delete(verticesOnEdge)

      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      !$acc exit data delete(invAreaTriangle)

      call mpas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      !$acc exit data delete(kiteForCell)

      call mpas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVer
      !$acc exit data delete(kiteAreasOnVertex)

      call mpas_pool_get_array(mesh, 'fVertex', fVertex)
      !$acc exit data delete(fVertex)

      MPAS_ACC_TIMER_STOP('first_compute_solve_diagnostics [ACC_data_xfe
#endif

   end subroutine mpas_atm_post_compute_solve_diagnostics

   subroutine mpas_atm_pre_dynamics(domain)

      implicit none

      type (domain_type), intent(inout) :: domain


#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: tend
      type (mpas_pool_type), pointer :: tend_physics
      type (mpas_pool_type), pointer :: lbc

      logical, pointer :: config_apply_lbcs_ptr
      logical :: config_apply_lbcs

      real (kind=RKIND), dimension(:,:), pointer :: ru, ru_p
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw, rw_p
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: exner, exner_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_base, rho_bas
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p, rho_pp, rho, 
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_old_split
      real (kind=RKIND), dimension(:,:), pointer :: cqw, rtheta_pp_old, 
      real (kind=RKIND), dimension(:,:), pointer :: cqu, pressure_base, 
      real (kind=RKIND), dimension(:,:), pointer :: kdiff, pv_edge, pv_v
      real (kind=RKIND), dimension(:,:), pointer :: cofwr, cofwz, coftz,
      real (kind=RKIND), dimension(:), pointer :: cofrz
      real (kind=RKIND), dimension(:,:), pointer :: gradPVn, gradPVt


      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_1, scalars
      real (kind=RKIND), dimension(:,:), pointer :: ruAvg, wwAvg, ruAvg_

      integer, pointer :: nCells_ptr
      integer :: nCells
      real (kind=RKIND), dimension(:,:), pointer :: uReconstructZonal, u

      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, te
      real (kind=RKIND), dimension(:,:), pointer :: tend_u_euler, tend_w
      real(kind=RKIND), dimension(:,:), pointer :: tend_w_pgf, tend_w_bu
      real(kind=RKIND), dimension(:,:,:), pointer :: scalar_tend_save

      real (kind=RKIND), dimension(:,:), pointer :: rthdynten, divergenc

      real (kind=RKIND), dimension(:,:), pointer :: lbc_u, lbc_w, lbc_ru
      real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_u, lbc_tend
      real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rtheta_m, l

      real (kind=RKIND), dimension(:,:,:), pointer :: lbc_scalars, lbc_t

      nullify(mesh)
      nullify(state)
      nullify(diag)
      nullify(tend)
      nullify(tend_physics)
      nullify(lbc)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(domain % blocklist % structs, 'diag', d
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend', t
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend_phy
      call mpas_pool_get_subpool(domain % blocklist % structs, 'lbc', lb

      call mpas_pool_get_config(domain % blocklist % configs, 'config_ap
      config_apply_lbcs = config_apply_lbcs_ptr

      MPAS_ACC_TIMER_START('atm_srk3 [ACC_data_xfer]')
      call mpas_pool_get_array(diag, 'ru', ru)
      !$acc enter data copyin(ru) ! use values from atm_init_coupled_dia
      call mpas_pool_get_array(diag, 'ru_p', ru_p)
      !$acc enter data copyin(ru_p)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      !$acc enter data copyin(ru_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      !$acc enter data copyin(rw) ! use values from atm_init_coupled_dia
      call mpas_pool_get_array(diag, 'rw_p', rw_p)
      !$acc enter data copyin(rw_p)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      !$acc enter data copyin(rw_save)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      !$acc enter data copyin(rtheta_p) ! use values from atm_init_coupl
      call mpas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      !$acc enter data copyin(rtheta_p_save)
      call mpas_pool_get_array(diag, 'exner', exner)
      !$acc enter data copyin(exner) ! use values from atm_init_coupled_
      call mpas_pool_get_array(diag, 'exner_base', exner_base)
      !$acc enter data copyin(exner_base) ! use values from atm_init_cou
      call mpas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      !$acc enter data copyin(rtheta_base) ! use values from atm_init_co
      call mpas_pool_get_array(diag, 'rho_base', rho_base)
      !$acc enter data copyin(rho_base)
      call mpas_pool_get_array(diag, 'rho', rho)
      !$acc enter data copyin(rho)
      call mpas_pool_get_array(diag, 'theta', theta)
      !$acc enter data copyin(theta)
      call mpas_pool_get_array(diag, 'theta_base', theta_base)
      !$acc enter data copyin(theta_base)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      !$acc enter data copyin(rho_p) ! use values from atm_init_coupled_
      call mpas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      !$acc enter data copyin(rho_p_save)
      call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
      !$acc enter data copyin(rho_pp)
      call mpas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_spli
      !$acc enter data copyin(rho_zz_old_split)
      call mpas_pool_get_array(diag, 'cqw', cqw)
      !$acc enter data copyin(cqw)
      call mpas_pool_get_array(diag, 'cqu', cqu)
      !$acc enter data copyin(cqu)
      call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
      !$acc enter data copyin(pressure_p) ! use values from atm_init_cou
      call mpas_pool_get_array(diag, 'pressure_base', pressure_base)
      !$acc enter data copyin(pressure_base) ! use values from atm_init_
      call mpas_pool_get_array(diag, 'pressure', pressure)
      !$acc enter data copyin(pressure)
      call mpas_pool_get_array(diag, 'v', v)
      !$acc enter data copyin(v) ! use values from atm_compute_solve_dia
      call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      !$acc enter data copyin(rtheta_pp)
      call mpas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      !$acc enter data copyin(rtheta_pp_old)
      call mpas_pool_get_array(diag, 'kdiff', kdiff)
      !$acc enter data copyin(kdiff)
      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      !$acc enter data copyin(pv_edge) ! use values from atm_compute_sol
      call mpas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      !$acc enter data copyin(pv_vertex)
      call mpas_pool_get_array(diag, 'pv_cell', pv_cell)
      !$acc enter data copyin(pv_cell)
      call mpas_pool_get_array(diag, 'rho_edge', rho_edge)
      !$acc enter data copyin(rho_edge) ! use values from atm_compute_so
      call mpas_pool_get_array(diag, 'h_divergence', h_divergence)
      !$acc enter data copyin(h_divergence)
      call mpas_pool_get_array(diag, 'ke', ke)
      !$acc enter data copyin(ke) ! use values from atm_compute_solve_di
      call mpas_pool_get_array(diag, 'gradPVn', gradPVn)
      !$acc enter data copyin(gradPVn)
      call mpas_pool_get_array(diag, 'gradPVt', gradPVt)
      !$acc enter data copyin(gradPVt)

      call mpas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      !$acc enter data copyin(alpha_tri)
      call mpas_pool_get_array(diag, 'gamma_tri', gamma_tri)
      !$acc enter data copyin(gamma_tri)
      call mpas_pool_get_array(diag, 'a_tri', a_tri)
      !$acc enter data copyin(a_tri)
      call mpas_pool_get_array(diag, 'cofwr', cofwr)
      !$acc enter data copyin(cofwr)
      call mpas_pool_get_array(diag, 'cofwz', cofwz)
      !$acc enter data copyin(cofwz)
      call mpas_pool_get_array(diag, 'coftz', coftz)
      !$acc enter data copyin(coftz)
      call mpas_pool_get_array(diag, 'cofwt', cofwt)
      !$acc enter data copyin(cofwt)
      call mpas_pool_get_array(diag, 'cofrz', cofrz)
      !$acc enter data copyin(cofrz)
      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      !$acc enter data copyin(vorticity)
      call mpas_pool_get_array(diag, 'divergence', divergence)
      !$acc enter data copyin(divergence)
      call mpas_pool_get_array(diag, 'ruAvg', ruAvg)
      !$acc enter data copyin(ruAvg)
      call mpas_pool_get_array(diag, 'ruAvg_split', ruAvg_split)
      !$acc enter data copyin(ruAvg_split)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)
      !$acc enter data copyin(wwAvg)
      call mpas_pool_get_array(diag, 'wwAvg_split', wwAvg_split)
      !$acc enter data copyin(wwAvg_split)

      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCells_ptr)
      nCells = nCells_ptr
      call mpas_pool_get_array(diag, 'uReconstructX', uReconstructX)
      !$acc enter data create(uReconstructX)
      call mpas_pool_get_array(diag, 'uReconstructY', uReconstructY)
      !$acc enter data create(uReconstructY)
      call mpas_pool_get_array(diag, 'uReconstructZ', uReconstructZ)
      !$acc enter data create(uReconstructZ)
      call mpas_pool_get_array(diag, 'uReconstructZonal', uReconstructZo
      !$acc enter data copyin(uReconstructZonal)
      call mpas_pool_get_array(diag, 'uReconstructMeridional', uReconstr
      !$acc enter data copyin(uReconstructMeridional)

      call mpas_pool_get_array(state, 'u', u_1, 1)
      !$acc enter data copyin(u_1)
      call mpas_pool_get_array(state, 'u', u_2, 2)
      !$acc enter data copyin(u_2)
      call mpas_pool_get_array(state, 'w', w_1, 1)
      !$acc enter data copyin(w_1)
      call mpas_pool_get_array(state, 'w', w_2, 2)
      !$acc enter data copyin(w_2)
      call mpas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      !$acc enter data copyin(theta_m_1)   ! use values from atm_init_co
      call mpas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      !$acc enter data copyin(theta_m_2)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      !$acc enter data copyin(rho_zz_1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)
      !$acc enter data copyin(rho_zz_2)
      call mpas_pool_get_array(state, 'scalars', scalars_1, 1)
      !$acc enter data copyin(scalars_1)
      call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
      !$acc enter data copyin(scalars_2)

      call mpas_pool_get_array(tend, 'u', tend_ru)
      !$acc enter data copyin(tend_ru)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      !$acc enter data copyin(tend_rho)
      call mpas_pool_get_array(tend, 'theta_m', tend_rt)
      !$acc enter data copyin(tend_rt)
      call mpas_pool_get_array(tend, 'w', tend_rw)
      !$acc enter data copyin(tend_rw)
      call mpas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_ten
      !$acc enter data copyin(rt_diabatic_tend)
      call mpas_pool_get_array(tend, 'u_euler', tend_u_euler)
      !$acc enter data copyin(tend_u_euler)
      call mpas_pool_get_array(tend, 'theta_euler', tend_theta_euler)
      !$acc enter data copyin(tend_theta_euler)
      call mpas_pool_get_array(tend, 'w_euler', tend_w_euler)
      !$acc enter data copyin(tend_w_euler)
      call mpas_pool_get_array(tend, 'w_pgf', tend_w_pgf)
      !$acc enter data copyin(tend_w_pgf)
      call mpas_pool_get_array(tend, 'w_buoy', tend_w_buoy)
      !$acc enter data copyin(tend_w_buoy)
      call mpas_pool_get_array(tend, 'scalars_tend', scalar_tend_save)
      !$acc enter data copyin(scalar_tend_save)


      if(config_apply_lbcs) then
         call mpas_pool_get_array(lbc, 'lbc_u', lbc_u, 2)
         !$acc enter data copyin(lbc_u)
         call mpas_pool_get_array(lbc, 'lbc_w', lbc_w, 2)
         !$acc enter data copyin(lbc_w)
         call mpas_pool_get_array(lbc, 'lbc_ru', lbc_ru, 2)
         !$acc enter data copyin(lbc_ru)
         call mpas_pool_get_array(lbc, 'lbc_rho_edge', lbc_rho_edge, 2)
         !$acc enter data copyin(lbc_rho_edge)
         call mpas_pool_get_array(lbc, 'lbc_theta', lbc_theta, 2)
         !$acc enter data copyin(lbc_theta)
         call mpas_pool_get_array(lbc, 'lbc_rtheta_m', lbc_rtheta_m, 2)
         !$acc enter data copyin(lbc_rtheta_m)
         call mpas_pool_get_array(lbc, 'lbc_rho_zz', lbc_rho_zz, 2)
         !$acc enter data copyin(lbc_rho_zz)
         call mpas_pool_get_array(lbc, 'lbc_rho', lbc_rho, 2)
         !$acc enter data copyin(lbc_rho)
         call mpas_pool_get_array(lbc, 'lbc_scalars', lbc_scalars, 2)
         !$acc enter data copyin(lbc_scalars)

         call mpas_pool_get_array(lbc, 'lbc_u', lbc_tend_u, 1)
         !$acc enter data copyin(lbc_tend_u)
         call mpas_pool_get_array(lbc, 'lbc_ru', lbc_tend_ru, 1)
         !$acc enter data copyin(lbc_tend_ru)
         call mpas_pool_get_array(lbc, 'lbc_rho_edge', lbc_tend_rho_edge
         !$acc enter data copyin(lbc_tend_rho_edge)
         call mpas_pool_get_array(lbc, 'lbc_w', lbc_tend_w, 1)
         !$acc enter data copyin(lbc_tend_w)
         call mpas_pool_get_array(lbc, 'lbc_theta', lbc_tend_theta, 1)
         !$acc enter data copyin(lbc_tend_theta)
         call mpas_pool_get_array(lbc, 'lbc_rtheta_m', lbc_tend_rtheta_m
         !$acc enter data copyin(lbc_tend_rtheta_m)
         call mpas_pool_get_array(lbc, 'lbc_rho_zz', lbc_tend_rho_zz, 1)
         !$acc enter data copyin(lbc_tend_rho_zz)
         call mpas_pool_get_array(lbc, 'lbc_rho', lbc_tend_rho, 1)
         !$acc enter data copyin(lbc_tend_rho)
         call mpas_pool_get_array(lbc, 'lbc_scalars', lbc_tend_scalars, 
         !$acc enter data copyin(lbc_tend_scalars)
      end if

      call mpas_pool_get_array(tend_physics, 'rthdynten', rthdynten)
      !$acc enter data copyin(rthdynten)

      MPAS_ACC_TIMER_STOP('atm_srk3 [ACC_data_xfer]')
#endif

   end subroutine mpas_atm_pre_dynamics


   subroutine mpas_atm_post_dynamics(domain)

      implicit none

      type (domain_type), intent(inout) :: domain


#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: tend
      type (mpas_pool_type), pointer :: tend_physics
      type (mpas_pool_type), pointer :: lbc

      logical, pointer :: config_apply_lbcs_ptr
      logical :: config_apply_lbcs

      real (kind=RKIND), dimension(:,:), pointer :: ru, ru_p
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw, rw_p
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: exner, exner_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_base, rho_bas
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p, rho_pp, rho, 
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_old_split
      real (kind=RKIND), dimension(:,:), pointer :: cqw, rtheta_pp_old, 
      real (kind=RKIND), dimension(:,:), pointer :: cqu, pressure_base, 
      real (kind=RKIND), dimension(:,:), pointer :: kdiff, pv_edge, pv_v
      real (kind=RKIND), dimension(:,:), pointer :: cofwr, cofwz, coftz,
      real (kind=RKIND), dimension(:), pointer :: cofrz
      real (kind=RKIND), dimension(:,:), pointer :: gradPVn, gradPVt

      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_1, scalars
      real (kind=RKIND), dimension(:,:), pointer :: ruAvg, wwAvg, ruAvg_

      integer, pointer :: nCells_ptr
      integer :: nCells
      real (kind=RKIND), dimension(:,:), pointer :: uReconstructZonal, u

      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, te
      real (kind=RKIND), dimension(:,:), pointer :: tend_u_euler, tend_w
      real(kind=RKIND), dimension(:,:), pointer :: tend_w_pgf, tend_w_bu
      real(kind=RKIND), dimension(:,:,:), pointer :: scalar_tend_save

      real (kind=RKIND), dimension(:,:), pointer :: rthdynten, divergenc

      real (kind=RKIND), dimension(:,:), pointer :: lbc_u, lbc_w, lbc_ru
      real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_u, lbc_tend
      real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rtheta_m, l

      real (kind=RKIND), dimension(:,:,:), pointer :: lbc_scalars, lbc_t

      nullify(mesh)
      nullify(state)
      nullify(diag)
      nullify(tend)
      nullify(tend_physics)
      nullify(lbc)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(domain % blocklist % structs, 'diag', d
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend', t
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend_phy
      call mpas_pool_get_subpool(domain % blocklist % structs, 'lbc', lb

      call mpas_pool_get_config(domain % blocklist % configs, 'config_ap
      config_apply_lbcs = config_apply_lbcs_ptr

      MPAS_ACC_TIMER_START('atm_srk3 [ACC_data_xfer]')
      call mpas_pool_get_array(diag, 'ru', ru)
      !$acc exit data copyout(ru) ! use values from atm_init_coupled_dia
      call mpas_pool_get_array(diag, 'ru_p', ru_p)
      !$acc exit data copyout(ru_p)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      !$acc exit data delete(ru_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      !$acc exit data copyout(rw) ! use values from atm_init_coupled_dia
      call mpas_pool_get_array(diag, 'rw_p', rw_p)
      !$acc exit data copyout(rw_p)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      !$acc exit data delete(rw_save)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      !$acc exit data copyout(rtheta_p) ! use values from atm_init_coupl
      call mpas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      !$acc exit data delete(rtheta_p_save)
      call mpas_pool_get_array(diag, 'exner', exner)
      !$acc exit data copyout(exner) ! use values from atm_init_coupled_
      call mpas_pool_get_array(diag, 'exner_base', exner_base)
      !$acc exit data copyout(exner_base) ! use values from atm_init_cou
      call mpas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      !$acc exit data copyout(rtheta_base) ! use values from atm_init_co
      call mpas_pool_get_array(diag, 'rho_base', rho_base)
      !$acc exit data copyout(rho_base)
      call mpas_pool_get_array(diag, 'rho', rho)
      !$acc exit data copyout(rho)
      call mpas_pool_get_array(diag, 'theta', theta)
      !$acc exit data copyout(theta)
      call mpas_pool_get_array(diag, 'theta_base', theta_base)
      !$acc exit data copyout(theta_base)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      !$acc exit data copyout(rho_p) ! use values from atm_init_coupled_
      call mpas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      !$acc exit data delete(rho_p_save)
      call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
      !$acc exit data copyout(rho_pp)
      call mpas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_spli
      !$acc exit data delete(rho_zz_old_split)
      call mpas_pool_get_array(diag, 'cqw', cqw)
      !$acc exit data delete(cqw)
      call mpas_pool_get_array(diag, 'cqu', cqu)
      !$acc exit data copyout(cqu)
      call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
      !$acc exit data copyout(pressure_p) ! use values from atm_init_cou
      call mpas_pool_get_array(diag, 'pressure_base', pressure_base)
      !$acc exit data copyout(pressure_base) ! use values from atm_init_
      call mpas_pool_get_array(diag, 'pressure', pressure)
      !$acc exit data copyout(pressure)
      call mpas_pool_get_array(diag, 'v', v)
      !$acc exit data copyout(v) ! use values from atm_compute_solve_dia
      call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      !$acc exit data copyout(rtheta_pp)
      call mpas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      !$acc exit data copyout(rtheta_pp_old)
      call mpas_pool_get_array(diag, 'kdiff', kdiff)
      !$acc exit data copyout(kdiff)
      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      !$acc exit data copyout(pv_edge) ! use values from atm_compute_sol
      call mpas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      !$acc exit data copyout(pv_vertex)
      call mpas_pool_get_array(diag, 'pv_cell', pv_cell)
      !$acc exit data delete(pv_cell)
      call mpas_pool_get_array(diag, 'rho_edge', rho_edge)
      !$acc exit data copyout(rho_edge) ! use values from atm_compute_so
      call mpas_pool_get_array(diag, 'h_divergence', h_divergence)
      !$acc exit data copyout(h_divergence)
      call mpas_pool_get_array(diag, 'ke', ke)
      !$acc exit data copyout(ke) ! use values from atm_compute_solve_di
      call mpas_pool_get_array(diag, 'gradPVn', gradPVn)
      !$acc exit data delete(gradPVn)
      call mpas_pool_get_array(diag, 'gradPVt', gradPVt)
      !$acc exit data delete(gradPVt)

      call mpas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      !$acc exit data delete(alpha_tri)
      call mpas_pool_get_array(diag, 'gamma_tri', gamma_tri)
      !$acc exit data delete(gamma_tri)
      call mpas_pool_get_array(diag, 'a_tri', a_tri)
      !$acc exit data delete(a_tri)
      call mpas_pool_get_array(diag, 'cofwr', cofwr)
      !$acc exit data delete(cofwr)
      call mpas_pool_get_array(diag, 'cofwz', cofwz)
      !$acc exit data delete(cofwz)
      call mpas_pool_get_array(diag, 'coftz', coftz)
      !$acc exit data delete(coftz)
      call mpas_pool_get_array(diag, 'cofwt', cofwt)
      !$acc exit data delete(cofwt)
      call mpas_pool_get_array(diag, 'cofrz', cofrz)
      !$acc exit data delete(cofrz)
      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      !$acc exit data copyout(vorticity)
      call mpas_pool_get_array(diag, 'divergence', divergence)
      !$acc exit data copyout(divergence)
      call mpas_pool_get_array(diag, 'ruAvg', ruAvg)
      !$acc exit data copyout(ruAvg)
      call mpas_pool_get_array(diag, 'ruAvg_split', ruAvg_split)
      !$acc exit data copyout(ruAvg_split)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)
      !$acc exit data copyout(wwAvg)
      call mpas_pool_get_array(diag, 'wwAvg_split', wwAvg_split)
      !$acc exit data copyout(wwAvg_split)

      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCells_ptr)
      nCells = nCells_ptr
      call mpas_pool_get_array(diag, 'uReconstructX', uReconstructX)
      !$acc exit data copyout(uReconstructX)
      call mpas_pool_get_array(diag, 'uReconstructY', uReconstructY)
      !$acc exit data copyout(uReconstructY)
      call mpas_pool_get_array(diag, 'uReconstructZ', uReconstructZ)
      !$acc exit data copyout(uReconstructZ)
      call mpas_pool_get_array(diag, 'uReconstructZonal', uReconstructZo
      !$acc exit data copyout(uReconstructZonal)
      call mpas_pool_get_array(diag, 'uReconstructMeridional', uReconstr
      !$acc exit data copyout(uReconstructMeridional)

      call mpas_pool_get_array(state, 'u', u_1, 1)
      !$acc exit data copyout(u_1)
      call mpas_pool_get_array(state, 'u', u_2, 2)
      !$acc exit data copyout(u_2)
      call mpas_pool_get_array(state, 'w', w_1, 1)
      !$acc exit data copyout(w_1)
      call mpas_pool_get_array(state, 'w', w_2, 2)
      !$acc exit data copyout(w_2)
      call mpas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      !$acc exit data copyout(theta_m_1)   ! use values from atm_init_co
      call mpas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      !$acc exit data copyout(theta_m_2)   ! Delete gives incorrect resu
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      !$acc exit data copyout(rho_zz_1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)
      !$acc exit data copyout(rho_zz_2)
      call mpas_pool_get_array(state, 'scalars', scalars_1, 1)
      !$acc exit data copyout(scalars_1)
      call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
      !$acc exit data copyout(scalars_2)   ! Delete gives incorrect resu


      call mpas_pool_get_array(tend, 'u', tend_ru)
      !$acc exit data copyout(tend_ru)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      !$acc exit data copyout(tend_rho)
      call mpas_pool_get_array(tend, 'theta_m', tend_rt)
      !$acc exit data copyout(tend_rt)
      call mpas_pool_get_array(tend, 'w', tend_rw)
      !$acc exit data copyout(tend_rw)
      call mpas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_ten
      !$acc exit data copyout(rt_diabatic_tend)
      call mpas_pool_get_array(tend, 'u_euler', tend_u_euler)
      !$acc exit data copyout(tend_u_euler)
      call mpas_pool_get_array(tend, 'theta_euler', tend_theta_euler)
      !$acc exit data copyout(tend_theta_euler)
      call mpas_pool_get_array(tend, 'w_euler', tend_w_euler)
      !$acc exit data copyout(tend_w_euler)
      call mpas_pool_get_array(tend, 'w_pgf', tend_w_pgf)
      !$acc exit data copyout(tend_w_pgf)
      call mpas_pool_get_array(tend, 'w_buoy', tend_w_buoy)
      !$acc exit data copyout(tend_w_buoy)
      call mpas_pool_get_array(tend, 'scalars_tend', scalar_tend_save)
      !$acc exit data copyout(scalar_tend_save)

      if(config_apply_lbcs) then
         call mpas_pool_get_array(lbc, 'lbc_u', lbc_u, 2)
         !$acc exit data delete(lbc_u)
         call mpas_pool_get_array(lbc, 'lbc_w', lbc_w, 2)
         !$acc exit data delete(lbc_w)
         call mpas_pool_get_array(lbc, 'lbc_ru', lbc_ru, 2)
         !$acc exit data delete(lbc_ru)
         call mpas_pool_get_array(lbc, 'lbc_rho_edge', lbc_rho_edge, 2)
         !$acc exit data delete(lbc_rho_edge)
         call mpas_pool_get_array(lbc, 'lbc_theta', lbc_theta, 2)
         !$acc exit data delete(lbc_theta)
         call mpas_pool_get_array(lbc, 'lbc_rtheta_m', lbc_rtheta_m, 2)
         !$acc exit data delete(lbc_rtheta_m)
         call mpas_pool_get_array(lbc, 'lbc_rho_zz', lbc_rho_zz, 2)
         !$acc exit data delete(lbc_rho_zz)
         call mpas_pool_get_array(lbc, 'lbc_rho', lbc_rho, 2)
         !$acc exit data delete(lbc_rho)
         call mpas_pool_get_array(lbc, 'lbc_scalars', lbc_scalars, 2)
         !$acc exit data delete(lbc_scalars)
         call mpas_pool_get_array(lbc, 'lbc_u', lbc_tend_u, 1)
         !$acc exit data delete(lbc_tend_u)
         call mpas_pool_get_array(lbc, 'lbc_ru', lbc_tend_ru, 1)
         !$acc exit data delete(lbc_tend_ru)
         call mpas_pool_get_array(lbc, 'lbc_rho_edge', lbc_tend_rho_edge
         !$acc exit data delete(lbc_tend_rho_edge)
         call mpas_pool_get_array(lbc, 'lbc_w', lbc_tend_w, 1)
         !$acc exit data delete(lbc_tend_w)
         call mpas_pool_get_array(lbc, 'lbc_theta', lbc_tend_theta, 1)
         !$acc exit data delete(lbc_tend_theta)
         call mpas_pool_get_array(lbc, 'lbc_rtheta_m', lbc_tend_rtheta_m
         !$acc exit data delete(lbc_tend_rtheta_m)
         call mpas_pool_get_array(lbc, 'lbc_rho_zz', lbc_tend_rho_zz, 1)
         !$acc exit data delete(lbc_tend_rho_zz)
         call mpas_pool_get_array(lbc, 'lbc_rho', lbc_tend_rho, 1)
         !$acc exit data delete(lbc_tend_rho)
         call mpas_pool_get_array(lbc, 'lbc_scalars', lbc_tend_scalars, 
         !$acc exit data delete(lbc_tend_scalars)
      end if

      call mpas_pool_get_array(tend_physics, 'rthdynten', rthdynten)
      !$acc exit data copyout(rthdynten)
      MPAS_ACC_TIMER_STOP('atm_srk3 [ACC_data_xfer]')
#endif

   end subroutine mpas_atm_post_dynamics


   !--------------------------------------------------------------------
   !  routine MPAS_atm_dynamics_finalize
   !
   !> \brief Finalize the dynamics
   !> \author Michael Duda
   !> \date   28 July 2021
   !> \details
   !>  Finalizes the dynamics component of MPAS-Atmosphere by, for examp
   !>  freeing up dynamics-local memory and shut down infrastructure use
   !>  in the dynamics component of MPAS-Atmosphere. This routine is cal
   !>  after the last integration step, and the work done here is usuall
   !>  inverse of that done in the mpas_atm_dynamics_init routine (e.g.,
   !>  deallocating memory that was allocated by mpas_atm_dynamics_init)
   !
   !--------------------------------------------------------------------
   subroutine mpas_atm_dynamics_finalize(domain)

      implicit none

      type (domain_type), intent(inout) :: domain

#ifdef MPAS_CAM_DYCORE
      ! Used in allocating scratch fields for physics tendencies
      type (mpas_pool_type), pointer :: tend_physics
      type (field2DReal), pointer :: tend_ru_physicsField, tend_rtheta_p
#endif

#ifdef MPAS_OPENACC
      type (mpas_pool_type), pointer :: mesh

      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs_3rd
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      integer, dimension(:), pointer :: bdyMaskCell
      integer, dimension(:), pointer :: bdyMaskEdge
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge
      real (kind=RKIND), dimension(:), pointer :: invDvEdge
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: invDcEdge
      integer, dimension(:,:), pointer :: edgesOnEdge
      integer, dimension(:,:), pointer :: edgesOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign
      integer, dimension(:), pointer :: nEdgesOnEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: invAreaTriangle
      integer, dimension(:,:), pointer :: kiteForCell
      real (kind=RKIND), dimension(:,:), pointer :: kiteAreasOnVertex
      real (kind=RKIND), dimension(:), pointer :: fEdge
      real (kind=RKIND), dimension(:), pointer :: fVertex
      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:), pointer :: rdzw
      real (kind=RKIND), dimension(:), pointer :: rdzu
      real (kind=RKIND), dimension(:,:,:), pointer :: zb_cell
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3_cell
      real (kind=RKIND), dimension(:), pointer :: fzm
      real (kind=RKIND), dimension(:), pointer :: fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb
      real (kind=RKIND), dimension(:,:,:), pointer :: zb3
      integer, dimension(:), pointer :: nearestRelaxationCell
      real (kind=RKIND), dimension(:,:), pointer :: zgrid
      real (kind=RKIND), dimension(:,:), pointer :: zxu
      real (kind=RKIND), dimension(:,:), pointer :: dss
      real (kind=RKIND), dimension(:), pointer :: etp
      real (kind=RKIND), dimension(:), pointer :: etm
      real (kind=RKIND), dimension(:), pointer :: ewp
      real (kind=RKIND), dimension(:), pointer :: ewm
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskCell
      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalCel
      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalEdg
      real (kind=RKIND), dimension(:), pointer :: latCell
      real (kind=RKIND), dimension(:), pointer :: lonCell
      real (kind=RKIND), dimension(:,:,:), pointer :: coeffs_reconstruct
      real (kind=RKIND), dimension(:), pointer :: latEdge
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: meshScalingDel2
      real (kind=RKIND), dimension(:), pointer :: meshScalingDel4
      real (kind=RKIND), dimension(:), pointer :: u_init, v_init, qv_ini
      real (kind=RKIND), dimension(:,:), pointer :: t_init
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c2
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_s2
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_cs
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_s
#endif


#ifdef MPAS_CAM_DYCORE
      nullify(tend_physics)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'tend_phy

      call mpas_pool_get_field(tend_physics, 'tend_rtheta_physics', tend
      call mpas_deallocate_scratch_field(tend_rtheta_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_rho_physics', tend_rh
      call mpas_deallocate_scratch_field(tend_rho_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_ru_physics', tend_ru_
      call mpas_deallocate_scratch_field(tend_ru_physicsField)
#endif

#ifdef MPAS_OPENACC
      nullify(mesh)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m

      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      !$acc exit data delete(dvEdge)

      call mpas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      !$acc exit data delete(cellsOnCell)

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      !$acc exit data delete(cellsOnEdge)

      call mpas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      !$acc exit data delete(advCellsForEdge)

      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      !$acc exit data delete(edgesOnCell)

      call mpas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdg
      !$acc exit data delete(nAdvCellsForEdge)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      !$acc exit data delete(nEdgesOnCell)

      call mpas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      !$acc exit data delete(adv_coefs)

      call mpas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)
      !$acc exit data delete(adv_coefs_3rd)

      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      !$acc exit data delete(edgesOnCell_sign)

      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      !$acc exit data delete(invAreaCell)

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      !$acc exit data delete(bdyMaskCell)

      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)
      !$acc exit data delete(bdyMaskEdge)

      call mpas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdg
      !$acc exit data delete(specZoneMaskEdge)

      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      !$acc exit data delete(invDvEdge)

      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      !$acc exit data delete(dcEdge)

      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      !$acc exit data delete(invDcEdge)

      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      !$acc exit data delete(edgesOnEdge)

      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      !$acc exit data delete(edgesOnVertex)

      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      !$acc exit data delete(edgesOnVertex_sign)

      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      !$acc exit data delete(nEdgesOnEdge)

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      !$acc exit data delete(weightsOnEdge)

      call mpas_pool_get_array(mesh, 'cellsOnVertex', cellsOnVertex)
      !$acc exit data delete(cellsOnVertex)

      call mpas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      !$acc exit data delete(verticesOnCell)

      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      !$acc exit data delete(verticesOnEdge)

      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      !$acc exit data delete(invAreaTriangle)

      call mpas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      !$acc exit data delete(kiteForCell)

      call mpas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVer
      !$acc exit data delete(kiteAreasOnVertex)

      call mpas_pool_get_array(mesh, 'fVertex', fVertex)
      !$acc exit data delete(fVertex)

      call mpas_pool_get_array(mesh, 'fEdge', fEdge)
      !$acc exit data delete(fEdge)

      call mpas_pool_get_array(mesh, 'zz', zz)
      !$acc exit data delete(zz)

      call mpas_pool_get_array(mesh, 'rdzw', rdzw)
      !$acc exit data delete(rdzw)

      call mpas_pool_get_array(mesh, 'rdzu', rdzu)
      !$acc exit data delete(rdzu)

      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      !$acc exit data delete(zb_cell)

      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      !$acc exit data delete(zb3_cell)

      call mpas_pool_get_array(mesh, 'fzm', fzm)
      !$acc exit data delete(fzm)

      call mpas_pool_get_array(mesh, 'fzp', fzp)
      !$acc exit data delete(fzp)

      call mpas_pool_get_array(mesh, 'zb', zb)
      !$acc exit data delete(zb)

      call mpas_pool_get_array(mesh, 'zb3', zb3)
      !$acc exit data delete(zb3)

      call mpas_pool_get_array(mesh, 'nearestRelaxationCell', nearestRel
      !$acc exit data delete(nearestRelaxationCell)

      call mpas_pool_get_array(mesh, 'zgrid', zgrid)
      !$acc exit data delete(zgrid)

      call mpas_pool_get_array(mesh, 'zxu', zxu)
      !$acc exit data delete(zxu)

      call mpas_pool_get_array(mesh, 'dss', dss)
      !$acc exit data delete(dss)

      call mpas_pool_get_array(mesh, 'etp', etp)
      !$acc exit data delete(etp)

      call mpas_pool_get_array(mesh, 'etm', etm)
      !$acc exit data delete(etm)

      call mpas_pool_get_array(mesh, 'ewp', ewp)
      !$acc exit data delete(ewp)

      call mpas_pool_get_array(mesh, 'ewm', ewm)
      !$acc exit data delete(ewm)

      call mpas_pool_get_array(mesh, 'specZoneMaskCell', specZoneMaskCel
      !$acc exit data delete(specZoneMaskCell)
      
      call mpas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScal
      !$acc exit data delete(meshScalingRegionalCell)

      call mpas_pool_get_array(mesh, 'meshScalingRegionalEdge', meshScal
      !$acc exit data delete(meshScalingRegionalEdge)

      call mpas_pool_get_array(mesh, 'latCell', latCell)
      !$acc exit data delete(latCell)

      call mpas_pool_get_array(mesh, 'lonCell', lonCell)
      !$acc exit data delete(lonCell)

      call mpas_pool_get_array(mesh, 'coeffs_reconstruct', coeffs_recons
      !$acc exit data delete(coeffs_reconstruct)

      call mpas_pool_get_array(mesh, 'latEdge', latEdge)
      !$acc exit data delete(latEdge)

      call mpas_pool_get_array(mesh, 'angleEdge', angleEdge)
      !$acc exit data delete(angleEdge)

      call mpas_pool_get_array(mesh, 'meshScalingDel2', meshScalingDel2)
      !$acc exit data delete(meshScalingDel2)

      call mpas_pool_get_array(mesh, 'meshScalingDel4', meshScalingDel4)
      !$acc exit data delete(meshScalingDel4)

      call mpas_pool_get_array(mesh, 'u_init', u_init)
      !$acc exit data delete(u_init)

      call mpas_pool_get_array(mesh, 'v_init', v_init)
      !$acc exit data delete(v_init)

      call mpas_pool_get_array(mesh, 't_init', t_init)
      !$acc exit data delete(t_init)

      call mpas_pool_get_array(mesh, 'qv_init', qv_init)
      !$acc exit data delete(qv_init)

      call mpas_pool_get_array(mesh, 'deformation_coef_c2', deformation_
      !$acc exit data delete(deformation_coef_c2)

      call mpas_pool_get_array(mesh, 'deformation_coef_s2', deformation_
      !$acc exit data delete(deformation_coef_s2)

      call mpas_pool_get_array(mesh, 'deformation_coef_cs', deformation_
      !$acc exit data delete(deformation_coef_cs)

      call mpas_pool_get_array(mesh, 'deformation_coef_c', deformation_c
      !$acc exit data delete(deformation_coef_c)

      call mpas_pool_get_array(mesh, 'deformation_coef_s', deformation_c
      !$acc exit data delete(deformation_coef_s)
#endif

   end subroutine mpas_atm_dynamics_finalize


   subroutine atm_timestep(domain, dt, nowTime, itimestep, exchange_halo
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Advance model state forward in time by the specified time step
   !
   ! Input: domain - current model state in time level 1 (e.g., time_lev
   !                 plus grid meta-data
   ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state%
   !                  model state advanced forward in time by dt seconds
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), intent(in) :: dt
      type (MPAS_Time_type), intent(in) :: nowTime
      integer, intent(in) :: itimestep
      procedure (halo_exchange_routine) :: exchange_halo_group


      type (MPAS_Time_type) :: currTime
      type (MPAS_TimeInterval_type) :: dtInterval
      character (len=StrKIND), pointer :: xtime
      character (len=StrKIND) :: xtime_new
      real (kind=RKIND), pointer :: Time
      real (kind=RKIND) :: Time_new
      type (mpas_pool_type), pointer :: state
      character (len=StrKIND), pointer :: config_time_integration
      logical, pointer :: config_apply_lbcs_ptr


      clock => domain % clock
      block => domain % blocklist

      call mpas_pool_get_config(block % configs, 'config_time_integratio
      call mpas_pool_get_config(block % configs, 'config_apply_lbcs', co

      config_apply_lbcs = config_apply_lbcs_ptr

      call mpas_atm_pre_dynamics(domain)
      if (trim(config_time_integration) == 'SRK3') then
         call atm_srk3(domain, dt, itimestep, exchange_halo_group)
      else
         call mpas_log_write('Unknown time integration option '//trim(co
         call mpas_log_write('Currently, only ''SRK3'' is supported.', m
      end if
      call mpas_atm_post_dynamics(domain)

      call mpas_set_timeInterval(dtInterval, dt=dt)
      currTime = nowTime + dtInterval
      call mpas_get_time(currTime, dateTimeString=xtime_new)

      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_array(state, 'xtime', xtime, 2)
      xtime = xtime_new

      ! Get CF-compliant time at current timestep
      call mpas_pool_get_array(state, 'Time', Time, 1)
      Time_new = Time + dt

      ! Write CF-compliant time for advanced timestep
      call mpas_pool_get_array(state, 'Time', Time, 2)
      Time = Time_new

   end subroutine atm_timestep


   subroutine atm_srk3(domain, dt, itimestep, exchange_halo_group)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Advance model state forward in time by the specified time step usin
   !   time-split RK3 scheme
   !
   ! Nonhydrostatic atmospheric solver
   !
   ! Input: domain - current model state in time level 1 (e.g., time_lev
   !                 plus grid meta-data and some diagnostics of state.
   ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state%
   !                  model state advanced forward in time by dt seconds
   !                  and some diagnostics in diag 
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: itimestep
      procedure (halo_exchange_routine) :: exchange_halo_group

      integer :: thread
      integer :: iCell, k, iEdge

      integer, pointer :: nThreads
      integer, dimension(:), pointer :: cellThreadStart, cellThreadEnd
      integer, dimension(:), pointer :: cellSolveThreadStart, cellSolveT
      integer, dimension(:), pointer :: edgeThreadStart, edgeThreadEnd
      integer, dimension(:), pointer :: edgeSolveThreadStart, edgeSolveT
      integer, dimension(:), pointer :: vertexThreadStart, vertexThreadE
      integer, dimension(:), pointer :: vertexSolveThreadStart, vertexSo

      integer :: rk_step, number_of_sub_steps
      integer :: iScalar

      real (kind=RKIND), dimension(3) :: rk_timestep, rk_sub_timestep
      integer, dimension(3) :: number_sub_steps
      integer :: small_step

      !  additions for splitting scalar transport from dynamics, WCS 18 
      logical, pointer :: config_split_dynamics_transport
      integer, pointer :: config_dynamics_split
      integer :: dynamics_substep, dynamics_split
      real (kind=RKIND) :: dt_dynamics

      integer, pointer :: config_number_of_sub_steps
      integer, pointer :: config_time_integration_order
      logical, pointer :: config_scalar_advection
      logical, pointer :: config_positive_definite
      logical, pointer :: config_monotonic
      logical, pointer :: config_gpu_aware_mpi
      character (len=StrKIND), pointer :: config_microp_scheme
      character (len=StrKIND), pointer :: config_convection_scheme

      integer, pointer :: index_qv, nCellsSolve, nVertices_ptr, nVertice
      integer, pointer :: nCells_ptr, nEdges_ptr, nEdgesSolve_ptr
      integer, pointer :: nVertLevels_ptr, num_scalars_ptr
      integer :: nCells, nEdges, nVertices, nEdgesSolve, nVertLevels, nu

      character(len=StrKIND), pointer :: config_IAU_option

      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: diag_physics
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: tend
      type (mpas_pool_type), pointer :: tend_physics
      type (mpas_pool_type), pointer :: lbc  ! regional_MPAS addition

      real (kind=RKIND), dimension(:,:), pointer :: w
      real (kind=RKIND), dimension(:,:), pointer :: u, uReconstructZonal
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars, scalars_1

      real (kind=RKIND), dimension(:,:), pointer :: rqvdynten, rthdynten
      real (kind=RKIND), dimension(:,:), pointer :: pressure_p, rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_pp, rtheta_pp, r
      real (kind=RKIND) :: theta_local, fac_m

#ifndef MPAS_CAM_DYCORE
      ! Used in allocating scratch fields for physics tendencies
      type (field2DReal), pointer :: tend_ru_physicsField, tend_rtheta_p
#endif

      real (kind=RKIND)  :: time_dyn_step
      logical, parameter :: debug = .false.


      !
      ! Retrieve configuration options
      !
      call mpas_pool_get_config(block % configs, 'config_number_of_sub_s
      call mpas_pool_get_config(block % configs, 'config_time_integratio
      call mpas_pool_get_config(block % configs, 'config_scalar_advectio
      call mpas_pool_get_config(block % configs, 'config_positive_defini
      call mpas_pool_get_config(block % configs, 'config_monotonic', con
      call mpas_pool_get_config(block % configs, 'config_gpu_aware_mpi',
      call mpas_pool_get_config(block % configs, 'config_IAU_option', co
      !  config variables for dynamics-transport splitting, WCS 18 Novem
      call mpas_pool_get_config(block % configs, 'config_split_dynamics_
      call mpas_pool_get_config(block % configs, 'config_dynamics_split_
      !  config variables for cloud microphysics
#ifdef DO_PHYSICS
      call mpas_pool_get_config(block % configs, 'config_microp_scheme',
      call mpas_pool_get_config(block % configs, 'config_convection_sche
#endif

      !
      ! Retrieve field structures
      !
      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)
      call mpas_pool_get_subpool(block % structs, 'tend', tend)
      call mpas_pool_get_subpool(block % structs, 'tend_physics', tend_p
#ifdef DO_PHYSICS
      call mpas_pool_get_subpool(block % structs, 'diag_physics', diag_p
#endif

      !
      ! Retrieve dimensions
      ! Note: nCellsSolve and nVerticesSolve are not currently used in t
      !
      call mpas_pool_get_dimension(mesh, 'nCells', nCells_ptr)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges_ptr)
      call mpas_pool_get_dimension(mesh, 'nVertices', nVertices_ptr)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels_ptr)

      !call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve_ptr)
      !call mpas_pool_get_dimension(mesh, 'nVerticesSolve', nVerticesSol

      ! For OpenACC parallel regions, use regular scalar integers for lo
      ! bounds rather than pointers to integers, as the former are impli
      ! copied to the device
      nEdges = nEdges_ptr
      nCells = nCells_ptr
      nVertices = nVertices_ptr
      nEdgesSolve = nEdgesSolve_ptr
      nVertLevels = nVertLevels_ptr

      call mpas_pool_get_dimension(block % dimensions, 'nThreads', nThre

      call mpas_pool_get_dimension(block % dimensions, 'cellThreadStart'
      call mpas_pool_get_dimension(block % dimensions, 'cellThreadEnd', 
      call mpas_pool_get_dimension(block % dimensions, 'cellSolveThreadS
      call mpas_pool_get_dimension(block % dimensions, 'cellSolveThreadE

      call mpas_pool_get_dimension(block % dimensions, 'vertexThreadStar
      call mpas_pool_get_dimension(block % dimensions, 'vertexThreadEnd'
      call mpas_pool_get_dimension(block % dimensions, 'vertexSolveThrea
      call mpas_pool_get_dimension(block % dimensions, 'vertexSolveThrea

      call mpas_pool_get_dimension(block % dimensions, 'edgeThreadStart'
      call mpas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', 
      call mpas_pool_get_dimension(block % dimensions, 'edgeSolveThreadS
      call mpas_pool_get_dimension(block % dimensions, 'edgeSolveThreadE


#ifdef DO_PHYSICS
      call mpas_pool_get_dimension(state, 'index_qv', index_qv)
#endif
      call mpas_pool_get_dimension(state, 'num_scalars', num_scalars_ptr
      num_scalars = num_scalars_ptr

      !
      ! allocate storage for physics tendency save
      !
      allocate(qtot(nVertLevels,nCells+1))
      !$acc parallel default(present)
      !$acc loop vector
      do k = 1, nVertLevels
         qtot(k,nCells+1) = 0.0_RKIND
      end do
      !$acc end parallel

#ifndef MPAS_CAM_DYCORE
      call mpas_pool_get_field(tend_physics, 'tend_rtheta_physics', tend
      call mpas_allocate_scratch_field(tend_rtheta_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_rho_physics', tend_rh
      call mpas_allocate_scratch_field(tend_rho_physicsField)

      call mpas_pool_get_field(tend_physics, 'tend_ru_physics', tend_ru_
      call mpas_allocate_scratch_field(tend_ru_physicsField)
#endif

      call mpas_pool_get_array(tend_physics, 'tend_rtheta_physics', tend
      tend_rtheta_physics(:,nCells+1) = 0.0_RKIND
      call mpas_pool_get_array(tend_physics, 'tend_rho_physics', tend_rh
      tend_rho_physics(:,nCells+1) = 0.0_RKIND
      call mpas_pool_get_array(tend_physics, 'tend_ru_physics', tend_ru_
      tend_ru_physics(:,nEdges+1) = 0.0_RKIND

      !
      ! Initialize RK weights
      !

      dynamics_split = config_dynamics_split
      if (config_split_dynamics_transport) then
        dt_dynamics = dt/real(dynamics_split)
        call mpas_log_write(' split dynamics-transport integration $i', 
      else
        dynamics_split = 1
        dt_dynamics = dt
        call mpas_log_write(' coupled RK3 dynamics-transport integration
      end if
      if (.not. config_scalar_advection ) call mpas_log_write(' scalar a

      number_of_sub_steps = config_number_of_sub_steps

      if(config_time_integration_order == 3) then

        rk_timestep(1) = dt_dynamics/3.
        rk_timestep(2) = dt_dynamics/2.
        rk_timestep(3) = dt_dynamics

        rk_sub_timestep(1) = dt_dynamics/3.
        rk_sub_timestep(2) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(3) = dt_dynamics/real(number_of_sub_steps)

        number_sub_steps(1) = 1
        number_sub_steps(2) = max(1,number_of_sub_steps/2)
        number_sub_steps(3) = number_of_sub_steps

      else if (config_time_integration_order == 2) then

        rk_timestep(1) = dt_dynamics/2.
        rk_timestep(2) = dt_dynamics/2.
        rk_timestep(3) = dt_dynamics

        rk_sub_timestep(1) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(2) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(3) = dt_dynamics/real(number_of_sub_steps)

        number_sub_steps(1) = max(1,number_of_sub_steps/2)
        number_sub_steps(2) = max(1,number_of_sub_steps/2)
        number_sub_steps(3) = number_of_sub_steps

      end if

      !
      ! Communicate halos for theta_m, scalars, pressure_p, and rtheta_p
      !
      MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xfer')
      call mpas_pool_get_array(state, 'theta_m', theta_m, 1)
      call mpas_pool_get_array(state, 'scalars', scalars_1, 1)
      call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      !$acc update self(theta_m,scalars_1,pressure_p,rtheta_p) if (.not.
      call exchange_halo_group(domain, 'dynamics:theta_m,scalars,pressur
      !$acc update device(theta_m,scalars_1,pressure_p,rtheta_p) if (.no
      MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfer')

      call mpas_timer_start('atm_rk_integration_setup')

!$OMP PARALLEL DO
      do thread=1,nThreads
         call atm_rk_integration_setup(state, diag, nVertLevels, num_sca
                                       cellThreadStart(thread), cellThre
                                       vertexThreadStart(thread), vertex
                                       edgeThreadStart(thread), edgeThre
                                       cellSolveThreadStart(thread), cel
                                       vertexSolveThreadStart(thread), v
                                       edgeSolveThreadStart(thread), edg
      end do
!$OMP END PARALLEL DO

      call mpas_timer_stop('atm_rk_integration_setup')

      call mpas_timer_start('atm_compute_moist_coefficients')

!$OMP PARALLEL DO
      do thread=1,nThreads
         call atm_compute_moist_coefficients( block % dimensions, state,
                                              cellThreadStart(thread), c
                                              vertexThreadStart(thread),
                                              edgeThreadStart(thread), e
                                              cellSolveThreadStart(threa
                                              vertexSolveThreadStart(thr
                                              edgeSolveThreadStart(threa
      end do
!$OMP END PARALLEL DO

      call mpas_timer_stop('atm_compute_moist_coefficients')

#ifdef DO_PHYSICS
      call pre_physics_get_tend(block % configs, state, diag, tend)
      call mpas_timer_start('physics_get_tend')
      rk_step = 1
      dynamics_substep = 1
      call physics_get_tend( block, mesh, state, diag, tend, tend_physic
                             block % configs, rk_step, dynamics_substep,
                             tend_ru_physics, tend_rtheta_physics, tend_
                             exchange_halo_group )
      call mpas_timer_stop('physics_get_tend')
      call post_physics_get_tend(block % configs, state, diag, tend)
#else
#ifndef MPAS_CAM_DYCORE
      !
      ! If no physics are being used, simply zero-out the physics tenden
      !
      tend_ru_physics(:,:) = 0.0_RKIND
      tend_rtheta_physics(:,:) = 0.0_RKIND
      tend_rho_physics(:,:) = 0.0_RKIND
#endif
#endif

      !$acc enter data copyin(tend_rtheta_physics,tend_rho_physics,tend_

      !
      ! IAU - Incremental Analysis Update
      !
      if (trim(config_IAU_option) /= 'off') then
         call pre_add_tend_anal_incr(block % configs, block % structs)
         call atm_add_tend_anal_incr(block % configs, block % structs, i
                                     tend_ru_physics, tend_rtheta_physic
         call post_add_tend_anal_incr(block % configs, block % structs, 
                                      tend_rtheta_physics, tend_rho_phys
      end if



      DYNAMICS_SUBSTEPS : do dynamics_substep = 1, dynamics_split

         !  Compute the coefficients for the vertically implicit solve i
         !  These coefficients will work for the first acoustic step in 
         call mpas_timer_start('atm_compute_vert_imp_coefs')

         rk_step = 1
!$OMP PARALLEL DO
         do thread=1,nThreads
            call atm_compute_vert_imp_coefs( state, mesh, diag, block % 
                                       cellThreadStart(thread), cellThre
                                       edgeThreadStart(thread), edgeThre
                                       cellSolveThreadStart(thread), cel
                                       edgeSolveThreadStart(thread), edg
         end do
!$OMP END PARALLEL DO
         call mpas_timer_stop('atm_compute_vert_imp_coefs')

         MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xfer'
         call mpas_pool_get_array(diag, 'exner', exner)
         !$acc update self(exner) if (.not. config_gpu_aware_mpi)
         call exchange_halo_group(domain, 'dynamics:exner', config_gpu_a
         !$acc update device(exner) if (.not. config_gpu_aware_mpi)
         MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfer')

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! BEGIN Runge-Kutta loop 
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         RK3_DYNAMICS : do rk_step = 1, 3  ! Runge-Kutta loop

            ! recompute vertically implicit coefficients if necessary
            if( (config_time_integration_order == 3) .and. (rk_step == 2

              !  Compute the coefficients for the vertically implicit so
              !  These coefficients will work for the 2nd and 3rd acoust
!$OMP PARALLEL DO
              do thread=1,nThreads
                 call atm_compute_vert_imp_coefs( state, mesh, diag, blo
                                                  cellThreadStart(thread
                                                  edgeThreadStart(thread
                                                  cellSolveThreadStart(t
                                                  edgeSolveThreadStart(t
              end do
!$OMP END PARALLEL DO
            end if  

            call mpas_timer_start('atm_compute_dyn_tend')
   
            allocate(delsq_theta(nVertLevels,nCells+1))
            allocate(delsq_w(nVertLevels,nCells+1))
            !!  allocate(qtot(nVertLevels,nCells+1))  ! initializing thi
            allocate(delsq_divergence(nVertLevels,nCells+1))
            allocate(delsq_u(nVertLevels,nEdges+1))
            !!  allocate(delsq_circulation(nVertLevels,nVertices+1))  ! 
            allocate(delsq_vorticity(nVertLevels,nVertices+1))
            allocate(dpdz(nVertLevels,nCells+1))

            !$acc parallel default(present)
            !$acc loop vector
            do k = 1, nVertLevels
               delsq_theta(k,nCells+1) = 0.0_RKIND
               delsq_w(k,nCells+1) = 0.0_RKIND
               delsq_divergence(k,nCells+1) = 0.0_RKIND
               delsq_u(k,nEdges+1) = 0.0_RKIND
               delsq_vorticity(k,nVertices+1) = 0.0_RKIND
               dpdz(k,nCells+1) = 0.0_RKIND
            end do
            !$acc end parallel

!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_compute_dyn_tend( tend, tend_physics, state, dia
                                          block % configs, nVertLevels, 
                                          cellThreadStart(thread), cellT
                                          vertexThreadStart(thread), ver
                                          edgeThreadStart(thread), edgeT
                                          cellSolveThreadStart(thread), 
                                          vertexSolveThreadStart(thread)
                                          edgeSolveThreadStart(thread), 
            end do
!$OMP END PARALLEL DO

            deallocate(delsq_theta)
            deallocate(delsq_w)
!!            deallocate(qtot)  ! deallocation after dynamics step compl
            deallocate(delsq_divergence)
            deallocate(delsq_u)
!!            deallocate(delsq_circulation)    ! no longer used -> remov
            deallocate(delsq_vorticity)
            deallocate(dpdz)
   
            call mpas_timer_stop('atm_compute_dyn_tend')


            !***********************************
            !  need tendencies at all edges of owned cells -
            !  we are solving for all edges of owned cells to minimize c
            !  during the acoustic substeps
            !***********************************

! tend_u
            MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xf
            call mpas_pool_get_array(tend, 'u', tend_u)
            !$acc update self(tend_u) if (.not. config_gpu_aware_mpi)
            call exchange_halo_group(domain, 'dynamics:tend_u', config_g
            !$acc update device(tend_u) if (.not. config_gpu_aware_mpi)
            MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfe
   
            call mpas_timer_start('small_step_prep')
   
!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_set_smlstep_pert_variables( tend, mesh, &
                                          cellSolveThreadStart(thread), 
            end do
!$OMP END PARALLEL DO
            call mpas_timer_stop('small_step_prep')

          
!-----------------------------------------------------------------------

            if (config_apply_lbcs) then  ! adjust boundary tendencies fo
   
               allocate(ru_driving_tend(nVertLevels,nEdges+1))
               allocate(rt_driving_tend(nVertLevels,nCells+1))
               allocate(rho_driving_tend(nVertLevels,nCells+1))
               call mpas_atm_get_bdy_tend( clock, block, nVertLevels, nE
               call mpas_atm_get_bdy_tend( clock, block, nVertLevels, nC
               call mpas_atm_get_bdy_tend( clock, block, nVertLevels, nC
!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_bdy_adjust_dynamics_speczone_tend( tend, mesh
                                                              ru_driving
                                                              cellThread
                                                              edgeThread
                                                              cellSolveT
                                                              edgeSolveT
               end do
!$OMP END PARALLEL DO

               deallocate(ru_driving_tend)
               deallocate(rt_driving_tend)
               deallocate(rho_driving_tend)

! -------- next, add in the tendencies for the horizontal filters and Ra

               allocate(ru_driving_values(nVertLevels,nEdges+1))
               allocate(rt_driving_values(nVertLevels,nCells+1))
               allocate(rho_driving_values(nVertLevels,nCells+1))

               time_dyn_step = dt_dynamics*real(dynamics_substep-1) + rk
               call mpas_atm_get_bdy_state(clock, block, nVertLevels, nE
               call mpas_atm_get_bdy_state(clock, block, nVertLevels, nC
               call mpas_atm_get_bdy_state(clock, block, nVertLevels, nC

               call mpas_timer_start('atm_bdy_adjust_dynamics_relaxzone_
!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_bdy_adjust_dynamics_relaxzone_tend( block % c
                                                               ru_drivin
                                                               cellThrea
                                                               edgeThrea
                                                               cellSolve
                                                               edgeSolve
               end do
!$OMP END PARALLEL DO
               call mpas_timer_stop('atm_bdy_adjust_dynamics_relaxzone_t

               deallocate(ru_driving_values)
               deallocate(rt_driving_values)
               deallocate(rho_driving_values)

            end if  ! regional_MPAS addition

!-----------------------------------------------------------------------

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! begin acoustic steps loop
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            do small_step = 1, number_sub_steps(rk_step)

               MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data
               call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
               !$acc update self(rho_pp) if (.not. config_gpu_aware_mpi)
               call exchange_halo_group(domain, 'dynamics:rho_pp', confi
               !$acc update device(rho_pp) if (.not. config_gpu_aware_mp
               MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_

               call mpas_timer_start('atm_advance_acoustic_step')

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_advance_acoustic_step( state, diag, tend,  me
                                          rk_sub_timestep(rk_step), smal
                                          cellThreadStart(thread), cellT
                                          vertexThreadStart(thread), ver
                                          edgeThreadStart(thread), edgeT
                                          cellSolveThreadStart(thread), 
                                          vertexSolveThreadStart(thread)
                                          edgeSolveThreadStart(thread), 
               end do
!$OMP END PARALLEL DO

               call mpas_timer_stop('atm_advance_acoustic_step')

  
! rtheta_pp
! This is the only communications needed during the acoustic steps becau
               MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data
               call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
               !$acc update self(rtheta_pp) if (.not. config_gpu_aware_m
               call exchange_halo_group(domain, 'dynamics:rtheta_pp', co
               !$acc update device(rtheta_pp) if (.not. config_gpu_aware
               MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_

!  complete update of horizontal momentum by including 3d divergence dam

               call mpas_timer_start('atm_divergence_damping_3d')

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_divergence_damping_3d( state, diag, mesh, blo
                                                  edgeThreadStart(thread
               end do
!$OMP END PARALLEL DO

               call mpas_timer_stop('atm_divergence_damping_3d')

            end do  ! end of acoustic steps loop

            !
            ! Communicate halos for rw_p[1,2], ru_p[1,2], rho_pp[1,2], r
            !
            MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xf
            call mpas_pool_get_array(diag, 'ru_p', ru_p)
            call mpas_pool_get_array(diag, 'rw_p', rw_p)
            call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
            call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
            !$acc update self(rw_p,ru_p,rho_pp,rtheta_pp) if (.not. conf
            call exchange_halo_group(domain, 'dynamics:rw_p,ru_p,rho_pp,
            !$acc update device(rw_p,ru_p,rho_pp,rtheta_pp) if (.not. co
            MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfe

            call mpas_timer_start('atm_recover_large_step_variables')

!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_recover_large_step_variables( state, diag, tend,
                                          number_sub_steps(rk_step), rk_
                                          cellThreadStart(thread), cellT
                                          vertexThreadStart(thread), ver
                                          edgeThreadStart(thread), edgeT
                                          cellSolveThreadStart(thread), 
                                          vertexSolveThreadStart(thread)
                                          edgeSolveThreadStart(thread), 
            end do
!$OMP END PARALLEL DO

            call mpas_timer_stop('atm_recover_large_step_variables')

!-------------------------------------------------------------------

            if (config_apply_lbcs) then

               ! First, (re)set the value of u and ru in the specified z
               ! atm_recover_large_step_variables will not have set oute
               call mpas_pool_get_array(state, 'u', u, 2)
               call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge

               allocate(ru_driving_values(nVertLevels,nEdges+1))

               time_dyn_step = dt_dynamics*real(dynamics_substep-1) + rk

               call mpas_atm_get_bdy_state(clock, block, nVertLevels, nE

               ! do this inline at present - it is simple enough
               !$acc parallel default(present)
               !$acc loop gang worker
               do iEdge = 1, nEdgesSolve
                  if(bdyMaskEdge(iEdge) > nRelaxZone) then
                     !$acc loop vector
                     do k = 1, nVertLevels
                        u(k,iEdge) = ru_driving_values(k,iEdge)
                     end do
                  end if
               end do
               !$acc end parallel

               call mpas_atm_get_bdy_state(clock, block, nVertLevels, nE
               call mpas_pool_get_array(diag, 'ru', u)
               ! do this inline at present - it is simple enough
               !$acc parallel default(present)
               !$acc loop gang worker
               do iEdge = 1, nEdges
                  if(bdyMaskEdge(iEdge) > nRelaxZone) then
                     !$acc loop vector
                     do k = 1, nVertLevels
                        u(k,iEdge) = ru_driving_values(k,iEdge)
                     end do
                  end if
               end do
               !$acc end parallel

               deallocate(ru_driving_values)

            end if  ! regional_MPAS addition

!-------------------------------------------------------------------
            
            MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xf
            call mpas_pool_get_array(state, 'u', u, 2)
            !$acc update self(u) if (.not. config_gpu_aware_mpi)
            ! u
            if (config_apply_lbcs) then
               call exchange_halo_group(domain, 'dynamics:u_123', config
            else
               call exchange_halo_group(domain, 'dynamics:u_3', config_g
            end if
            !$acc update device(u) if (.not. config_gpu_aware_mpi)
            MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfe

            ! scalar advection: RK3 scheme of Skamarock and Gassmann (20
            ! PD or monotonicity constraints applied only on the final R

            if (config_scalar_advection .and. (.not. config_split_dynami

               call advance_scalars('scalars', domain, rk_step, rk_times
                                    config_time_integration_order, confi

               if (config_apply_lbcs) then  ! adjust boundary tendencies

                  MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_d
                  call mpas_pool_get_array(state, 'scalars', scalars_2, 
                  !$acc update self(scalars_2) if (.not. config_gpu_awar
                  call exchange_halo_group(domain, 'dynamics:scalars', c
                  !$acc update device(scalars_2) if (.not. config_gpu_aw
                  MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_da

                  allocate(scalars_driving(num_scalars,nVertLevels,nCell

                  !
                  ! get the scalar values driving the regional boundary 
                  !
                  call mpas_atm_get_bdy_state(clock, block, num_scalars,
                                              'scalars', rk_timestep(rk_

                  !$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_bdy_adjust_scalars( state, diag, mesh, blo
                                                  cellThreadStart(thread
                                                  cellSolveThreadStart(t
                  end do
                  !$OMP END PARALLEL DO

                  deallocate(scalars_driving)


               end if  ! regional_MPAS addition

            end if

            call mpas_timer_start('atm_compute_solve_diagnostics')

            allocate(ke_vertex(nVertLevels,nVertices+1))
            allocate(ke_edge(nVertLevels,nEdges+1))

            !$acc parallel default(present)
            !$acc loop vector
            do k = 1, nVertLevels
               ke_vertex(k,nVertices+1) = 0.0_RKIND
               ke_edge(k,nEdges+1) = 0.0_RKIND
            end do
            !$acc end parallel
   
!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_compute_solve_diagnostics(dt, state, 2, diag, me
                                                  cellThreadStart(thread
                                                  vertexThreadStart(thre
                                                  edgeThreadStart(thread
            end do
!$OMP END PARALLEL DO

            deallocate(ke_vertex)
            deallocate(ke_edge)

            call mpas_timer_stop('atm_compute_solve_diagnostics')

            MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xf
            call mpas_pool_get_array(state, 'w', w, 2)
            call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
            call mpas_pool_get_array(diag, 'rho_edge', rho_edge)        
            !$acc update self(w,pv_edge,rho_edge) if (.not. config_gpu_a
            if (config_scalar_advection .and. (.not. config_split_dynami
               !
               ! Communicate halos for w[1,2], pv_edge[1,2], rho_edge[1,
               !
               call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
               !$acc update self(scalars_2) if (.not. config_gpu_aware_m
               call exchange_halo_group(domain, 'dynamics:w,pv_edge,rho_
               !$acc update device(scalars_2) if (.not. config_gpu_aware
            else
               !
               ! Communicate halos for w[1,2], pv_edge[1,2], rho_edge[1,
               !
               call exchange_halo_group(domain, 'dynamics:w,pv_edge,rho_
            end if
            !$acc update device(w,pv_edge,rho_edge) if (.not. config_gpu
            MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfe

            ! set the zero-gradient condition on w for regional_MPAS
            
            if ( config_apply_lbcs ) then  ! regional_MPAS addition

!$OMP PARALLEL DO
              do thread=1,nThreads
                 call atm_zero_gradient_w_bdy( state, mesh, &
                                               cellSolveThreadStart(thre
              end do
!$OMP END PARALLEL DO

              MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_
              ! w halo values needs resetting after regional boundary up
              call mpas_pool_get_array(state, 'w', w, 2)
              !$acc update self(w) if (.not. config_gpu_aware_mpi)
              call exchange_halo_group(domain, 'dynamics:w', config_gpu_
              !$acc update device(w) if (.not. config_gpu_aware_mpi)
              MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_x

            end if ! end of regional_MPAS addition 

         end do RK3_DYNAMICS

         if (dynamics_substep < dynamics_split) then

            !
            ! Communicate halos for theta_m[1,2], pressure_p[1,2], and r
            !
            MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xf
            call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
            call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
            call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
            !$acc update self(theta_m,pressure_p,rtheta_p) if (.not. con
            call exchange_halo_group(domain, 'dynamics:theta_m,pressure_
            !$acc update device(theta_m,pressure_p,rtheta_p) if (.not. c
            MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfe

            !
            ! Note: A halo exchange for 'exner' here as well as after th
            ! to driver_microphysics() can substitute for the exchange a
            ! the beginning of each dynamics subcycle. Placing halo exch
            ! here and after microphysics may in future allow for aggreg
            ! the 'exner' exchange with other exchanges.
            !
         end if

         !  dynamics-transport split, WCS 18 November 2014
         !  (1) time level 1 needs to be set to time level 2
         !  (2) need to accumulate ruAvg and wwAvg over the dynamics sub
         !  Notes:  physics tendencies for scalars should be OK coming o

         call mpas_timer_start('atm_rk_dynamics_substep_finish')

!$OMP PARALLEL DO
         do thread=1,nThreads
            call atm_rk_dynamics_substep_finish(state, diag, nVertLevels
                                             cellThreadStart(thread), ce
                                             vertexThreadStart(thread), 
                                             edgeThreadStart(thread), ed
                                             cellSolveThreadStart(thread
                                             vertexSolveThreadStart(thre
                                             edgeSolveThreadStart(thread
         end do
!$OMP END PARALLEL DO

         call mpas_timer_stop('atm_rk_dynamics_substep_finish')

      end do DYNAMICS_SUBSTEPS


      deallocate(qtot)  !  we are finished with these now

      !$acc exit data delete(tend_rtheta_physics,tend_rho_physics,tend_r
#ifndef MPAS_CAM_DYCORE
      call mpas_deallocate_scratch_field(tend_rtheta_physicsField)
      call mpas_deallocate_scratch_field(tend_rho_physicsField)
      call mpas_deallocate_scratch_field(tend_ru_physicsField)
#endif


      !
      !  split transport, at present RK3
      !

      if (config_scalar_advection .and. config_split_dynamics_transport)

         rk_timestep(1) = dt/3.
         rk_timestep(2) = dt/2.
         rk_timestep(3) = dt
         !  switch for 2nd order time integration for scalar transport
         if(config_time_integration_order == 2) rk_timestep(1) = dt/2.

         RK3_SPLIT_TRANSPORT : do rk_step = 1, 3  ! Runge-Kutta loop


            call advance_scalars('scalars', domain, rk_step, rk_timestep
                                 config_time_integration_order, config_s

            if (config_apply_lbcs) then  ! adjust boundary tendencies fo

               MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data
               ! need to fill halo for horizontal filter
               call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
               !$acc update self(scalars_2) if (.not. config_gpu_aware_m
               call exchange_halo_group(domain, 'dynamics:scalars', conf
               !$acc update device(scalars_2) if (.not. config_gpu_aware
               MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_
   
               allocate(scalars_driving(num_scalars,nVertLevels,nCells+1

               !
               ! get the scalar values driving the regional boundary con
               !
               call mpas_atm_get_bdy_state(clock, block, num_scalars, nV
                                           'scalars', rk_timestep(rk_ste

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_bdy_adjust_scalars( state, diag, mesh, block 
                                               cellThreadStart(thread), 
                                               cellSolveThreadStart(thre
               end do
!$OMP END PARALLEL DO

               deallocate(scalars_driving)


            end if  ! regional_MPAS addition

!-----------------------------------------------------------------------

            if (rk_step < 3) then
               MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data
               call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
               !$acc update self(scalars_2) if (.not. config_gpu_aware_m
               call exchange_halo_group(domain, 'dynamics:scalars', conf
               !$acc update device(scalars_2) if (.not. config_gpu_aware
               MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_
            end if

         end do RK3_SPLIT_TRANSPORT

      end if

      !
      ! reconstruct full velocity vectors at cell centers:
      !
      call mpas_pool_get_array(state, 'u', u, 2)
      call mpas_pool_get_array(diag, 'uReconstructX', uReconstructX)
      call mpas_pool_get_array(diag, 'uReconstructY', uReconstructY)
      call mpas_pool_get_array(diag, 'uReconstructZ', uReconstructZ)
      call mpas_pool_get_array(diag, 'uReconstructZonal', uReconstructZo
      call mpas_pool_get_array(diag, 'uReconstructMeridional', uReconstr

      call mpas_reconstruct(mesh, u,                &
                            uReconstructX,          &
                            uReconstructY,          &
                            uReconstructZ,          &
                            uReconstructZonal,      &
                            uReconstructMeridional, &
                            lACC = .true.           &
                           )


      !
      ! call to parameterizations of cloud microphysics. calculation of 
      ! vertical advection needed for the Tiedtke parameterization of co
      !

#ifdef DO_PHYSICS
      MPAS_ACC_TIMER_START('atm_srk3: physics ACC_data_xfer')
      call mpas_pool_get_array(state, 'scalars', scalars_1, 1)
      !$acc update self(scalars_1)
      call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
      !$acc update self(scalars_2)
      MPAS_ACC_TIMER_STOP('atm_srk3: physics ACC_data_xfer')

      if(config_convection_scheme == 'cu_grell_freitas' .or. &
         config_convection_scheme == 'cu_ntiedtke') then

         MPAS_ACC_TIMER_START('atm_srk3: physics ACC_data_xfer')
         call mpas_pool_get_array(tend_physics, 'rqvdynten', rqvdynten)
         call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
         !$acc update self(theta_m)

         call mpas_pool_get_array(tend_physics, 'rthdynten', rthdynten)
         !$acc update self(rthdynten)
         MPAS_ACC_TIMER_STOP('atm_srk3: physics ACC_data_xfer')

         !NOTE: The calculation of the tendency due to horizontal and ve
         !requires that the subroutine atm_advance_scalars_mono was call
         !update for the scalars at time_levs(1) is applied. A halo upda
         if (config_monotonic) then
            rqvdynten(:,:) = ( scalars_2(index_qv,:,:) - scalars_1(index
         else
            rqvdynten(:,:) = 0._RKIND
         end if

         do k = 1, nVertLevels
            do iCell = 1, nCellsSolve
               fac_m = 1._RKIND/(1._RKIND + rv/rgas*scalars_2(index_qv,k
               theta_local = theta_m(k,iCell)*fac_m
               rthdynten(k,iCell) = fac_m*(rthdynten(k,iCell)-theta_loca
            end do
         end do

      end if

      !simply set to zero negative mixing ratios of different water spec
      where ( scalars_2(:,:,:) < 0.0)  &
         scalars_2(:,:,:) = 0.0

      MPAS_ACC_TIMER_START('atm_srk3: physics ACC_data_xfer')
      !$acc update device(scalars_2, rthdynten)
      MPAS_ACC_TIMER_STOP('atm_srk3: physics ACC_data_xfer')
      !call microphysics schemes:
      if (trim(config_microp_scheme) /= 'off')  then
        call pre_microphysics( block % configs, state, diag, 2)
        call mpas_timer_start('microphysics')
!$OMP PARALLEL DO
        do thread=1,nThreads
           call driver_microphysics ( block % configs, mesh, state, 2, d
                                      cellSolveThreadStart(thread), cell
        end do
!$OMP END PARALLEL DO
        call mpas_timer_stop('microphysics')
        call post_microphysics( block % configs, state, diag, tend, 2)
      end if

      !
      ! Note: A halo exchange for 'exner' here as well as at the end of
      ! the first (n-1) dynamics subcycles can substitute for the exchan
      ! the beginning of each dynamics subcycle. Placing halo exchanges 
      ! and at the end of dynamics subcycles may in future allow for agg
      ! of the 'exner' exchange with other exchanges.
      !
#endif

      if (config_apply_lbcs) then  ! reset boundary values of rtheta in 

        allocate(rt_driving_values(nVertLevels,nCells+1))
        allocate(rho_driving_values(nVertLevels,nCells+1))
        time_dyn_step = dt  ! end of full timestep values

        call mpas_atm_get_bdy_state(clock, block, nVertLevels, nCells, '
        call mpas_atm_get_bdy_state(clock, block, nVertLevels, nCells, '

!$OMP PARALLEL DO
        do thread=1,nThreads
           call atm_bdy_reset_speczone_values( state, diag, mesh, nVertL
                                               rt_driving_values, rho_dr
                                               cellThreadStart(thread), 
                                               cellSolveThreadStart(thre
        end do
!$OMP END PARALLEL DO

        deallocate(rt_driving_values)
        deallocate(rho_driving_values)

      end if  ! regional_MPAS addition


      if (config_apply_lbcs) then  ! adjust boundary values for regional

         MPAS_ACC_TIMER_START('atm_srk3: halo_exchanges + ACC_data_xfer'
         call mpas_pool_get_array(state, 'scalars', scalars_2, 2)
         !$acc update self(scalars_2) if (.not. config_gpu_aware_mpi)
         call exchange_halo_group(domain, 'dynamics:scalars', config_gpu
         !$acc update device(scalars_2) if (.not. config_gpu_aware_mpi)
         MPAS_ACC_TIMER_STOP('atm_srk3: halo_exchanges + ACC_data_xfer')

         allocate(scalars_driving(num_scalars,nVertLevels,nCells+1))

         !
         ! get the scalar values driving the regional boundary condition
         !
         call mpas_atm_get_bdy_state(clock, block, num_scalars, nVertLev

!$OMP PARALLEL DO
         do thread=1,nThreads
            call atm_bdy_set_scalars( state, mesh, scalars_driving, nVer
                                      cellThreadStart(thread), cellThrea
                                      cellSolveThreadStart(thread), cell
         end do
!$OMP END PARALLEL DO

         deallocate(scalars_driving)

      end if  ! regional_MPAS addition

      call summarize_timestep(domain)

   end subroutine atm_srk3


   !--------------------------------------------------------------------
   !  routine advance_scalars
   !
   !> \brief Advance the scalar fields
   !> \date 10 February 2020
   !> \details
   !>  Manages the advance of the model scalar fields, taking into accou
   !>  runtime selection of monotonicity and scalar transport splitting.
   !>
   !>  The first argument, field_name, indicates the base name for the a
   !>  of scalars to be advected. It is assumed that, if the name of
   !>  the array is XYZ, then there will exist:
   !>
   !>  (1) An array in the 'state' pool named XYZ with dimensions
   !>      (num_XYZ, nVertLevels, nCells) and two time levels
   !>
   !>  (2) A dimension, num_XYZ, in the 'state' pool
   !>
   !>  (3) An array in the 'tend' pool named XYZ_tend with dimensions
   !>      (num_XYZ, nVertLevels, nCells) and one time level
   !>
   !>  The scalars arrays can either be var_arrays formed from multiple
   !>  constituents, each with dimensions (nVertLevels, nCells), or they
   !>  simply be vars with dimensions (num_???, nVertLevels, nCells).
   !
   !--------------------------------------------------------------------
   subroutine advance_scalars(field_name, domain, rk_step, rk_timestep, 
                              config_time_integration_order, config_spli

      implicit none

      ! Arguments
      character(len=*), intent(in) :: field_name
      type (domain_type), intent(inout) :: domain
      integer, intent(in) :: rk_step
      real(kind=RKIND), dimension(:), intent(in) :: rk_timestep
      logical, intent(in) :: config_monotonic
      logical, intent(in) :: config_positive_definite
      integer, intent(in) :: config_time_integration_order
      logical, intent(in) :: config_split_dynamics_transport
      logical, intent(in) :: config_gpu_aware_mpi
      procedure (halo_exchange_routine) :: exchange_halo_group

      ! Local variables
      integer :: thread

      type (mpas_pool_type), pointer :: tend
      type (mpas_pool_type), pointer :: state
      type (mpas_pool_type), pointer :: diag
      type (mpas_pool_type), pointer :: mesh
      type (mpas_pool_type), pointer :: halo_scratch

      integer, pointer :: nCells_ptr
      integer, pointer :: nEdges_ptr
      integer, pointer :: nVertLevels_ptr
      integer, pointer :: num_scalars_ptr
      integer :: nCells, nEdges, nVertLevels, num_scalars
      integer :: iScalar, k

      integer, pointer :: nThreads
      integer, dimension(:), pointer :: cellThreadStart
      integer, dimension(:), pointer :: cellThreadEnd
      integer, dimension(:), pointer :: cellSolveThreadStart
      integer, dimension(:), pointer :: cellSolveThreadEnd
      integer, dimension(:), pointer :: edgeThreadStart
      integer, dimension(:), pointer :: edgeThreadEnd


      if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_po
         call mpas_timer_start('atm_advance_scalars')
      else
         call mpas_timer_start('atm_advance_scalars_mono')
      end if

      call mpas_pool_get_subpool(block % structs, 'tend', tend)
      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)
      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block % structs, 'halo_scratch', halo_s

      call mpas_pool_get_dimension(mesh, 'nCells', nCells_ptr)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges_ptr)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels_ptr)
      call mpas_pool_get_dimension(state, 'num_'//trim(field_name), num_

      call mpas_pool_get_dimension(block % dimensions, 'nThreads', nThre

      call mpas_pool_get_dimension(block % dimensions, 'cellThreadStart'
      call mpas_pool_get_dimension(block % dimensions, 'cellThreadEnd', 
      call mpas_pool_get_dimension(block % dimensions, 'cellSolveThreadS
      call mpas_pool_get_dimension(block % dimensions, 'cellSolveThreadE

      call mpas_pool_get_dimension(block % dimensions, 'edgeThreadStart'
      call mpas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', 

      nCells = nCells_ptr
      nEdges = nEdges_ptr
      nVertLevels = nVertLevels_ptr
      num_scalars = num_scalars_ptr

      allocate(scalar_old_arr(nVertLevels,nCells+1))
      allocate(scalar_new_arr(nVertLevels,nCells+1))
      allocate(s_max_arr(nVertLevels,nCells+1))
      allocate(s_min_arr(nVertLevels,nCells+1))
      allocate(flux_array(nVertLevels,nEdges+1))
      !$acc parallel default(present)
      !$acc loop vector
      do k = 1, nVertLevels
         scalar_old_arr(k,nCells+1) = 0.0_RKIND
         scalar_new_arr(k,nCells+1) = 0.0_RKIND
         s_max_arr(k,nCells+1) = 0.0_RKIND
         s_min_arr(k,nCells+1) = 0.0_RKIND
         flux_array(k,nEdges+1) = 0.0_RKIND
      end do
      !$acc end parallel

      allocate(wdtn_arr(nVertLevels+1,nCells+1))
      !$acc parallel default(present)
      !$acc loop vector
      do k = 1, nVertLevels+1
         wdtn_arr(k,nCells+1) = 0.0_RKIND
      end do
      !$acc end parallel

      if (config_split_dynamics_transport) then
         allocate(rho_zz_int(nVertLevels,nCells+1))
         rho_zz_int(:,nCells+1) = 0.0_RKIND
      else
         allocate(rho_zz_int(1,1))
      end if
      if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_po
         allocate(horiz_flux_array(num_scalars,nVertLevels,nEdges+1))
         !$acc parallel default(present)
         !$acc loop gang vector collapse(2)
         do k = 1, nVertLevels
            do iScalar = 1, num_scalars
               horiz_flux_array(iScalar,k,nEdges+1) = 0.0_RKIND
            end do
         end do
         !$acc end parallel
      else
         allocate(flux_upwind_tmp_arr(nVertLevels,nEdges+1))
         allocate(flux_tmp_arr(nVertLevels,nEdges+1))
         !$acc parallel default(present)
         !$acc loop vector
         do k = 1, nVertLevels
            flux_upwind_tmp_arr(k,nEdges+1) = 0.0_RKIND
            flux_tmp_arr(k,nEdges+1) = 0.0_RKIND
         end do
         !$acc end parallel
      end if

      !
      ! Note: The advance_scalars_mono routine can be used without limit
      !       the functionality of the advance_scalars routine; however,
      !       so we use the advance_scalars routine for the first two RK
      !
      !$OMP PARALLEL DO
      do thread=1,nThreads
         if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config
            call atm_advance_scalars(field_name, tend, state, diag, mesh
                                     edgeThreadStart(thread), edgeThread
                                     cellSolveThreadStart(thread), cellS
                                     horiz_flux_array, rk_step, config_t
                                     advance_density=config_split_dynami
         else
            call atm_advance_scalars_mono(field_name, block, tend, state
                                          block % configs, rk_timestep(r
                                          cellThreadStart(thread), cellT
                                          edgeThreadStart(thread), edgeT
                                          cellSolveThreadStart(thread), 
                                          scalar_old_arr, scalar_new_arr
                                          flux_array, flux_upwind_tmp_ar
                                          exchange_halo_group, &
                                          advance_density=config_split_d
         end if
      end do
      !$OMP END PARALLEL DO

      deallocate(scalar_old_arr)
      deallocate(scalar_new_arr)
      deallocate(s_max_arr)
      deallocate(s_min_arr)
      deallocate(flux_array)
      deallocate(wdtn_arr)
      deallocate(rho_zz_int)

      if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_po
         deallocate(horiz_flux_array)
      else
         deallocate(flux_upwind_tmp_arr)
         deallocate(flux_tmp_arr)
      end if

      if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_po
         call mpas_timer_stop('atm_advance_scalars')
      else
         call mpas_timer_stop('atm_advance_scalars_mono')
      end if

   end subroutine advance_scalars


   subroutine atm_rk_integration_setup( state, diag, nVertLevels, num_sc
                                   cellStart, cellEnd, vertexStart, vert
                                   cellSolveStart, cellSolveEnd, vertexS

      implicit none

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      integer, intent(in) :: nVertLevels, num_scalars, cellStart, cellEn
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt
      integer :: iCell, iEdge, j, k

      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_old_split

      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_1, scalars

      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call mpas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      call mpas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call mpas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_spli

      call mpas_pool_get_array(state, 'u', u_1, 1)
      call mpas_pool_get_array(state, 'u', u_2, 2)
      call mpas_pool_get_array(state, 'w', w_1, 1)
      call mpas_pool_get_array(state, 'w', w_2, 2)
      call mpas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      call mpas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)
      call mpas_pool_get_array(state, 'scalars', scalars_1, 1)
      call mpas_pool_get_array(state, 'scalars', scalars_2, 2)


      !$acc kernels
      theta_m_2(:,cellEnd+1) = 0.0_RKIND
      !$acc end kernels

      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge = edgeStart,edgeEnd
         !$acc loop vector
         do k = 1,nVertLevels
            ru_save(k,iEdge) = ru(k,iEdge)
            u_2(k,iEdge) = u_1(k,iEdge)
         end do
      end do

      !$acc loop gang worker
      do iCell = cellStart,cellEnd
         !$acc loop vector
         do k = 1,nVertLevels
            rtheta_p_save(k,iCell) = rtheta_p(k,iCell)
            rho_p_save(k,iCell) = rho_p(k,iCell)
            theta_m_2(k,iCell) = theta_m_1(k,iCell)
            rho_zz_2(k,iCell) = rho_zz_1(k,iCell)
            rho_zz_old_split(k,iCell) =  rho_zz_1(k,iCell)
         end do
      end do

      !$acc loop gang worker
      do iCell = cellStart,cellEnd
         !$acc loop vector
         do k = 1,nVertLevels+1
            rw_save(k,iCell) = rw(k,iCell)
            w_2(k,iCell) = w_1(k,iCell)
         end do
      end do

      !$acc loop gang worker
      do iCell = cellStart,cellEnd
         !$acc loop vector collapse(2)
         do k = 1,nVertLevels
            do j = 1,num_scalars
               scalars_2(j,k,iCell) = scalars_1(j,k,iCell)
            end do
         end do
      end do
      !$acc end parallel


   end subroutine atm_rk_integration_setup


   subroutine atm_compute_moist_coefficients( dims, state, diag, mesh, &
                                   cellStart, cellEnd, vertexStart, vert
                                   cellSolveStart, cellSolveEnd, vertexS

      ! the moist coefficients cqu and cqw serve to transform the invers
      ! into the inverse full (moist) density (1/rho_m).

      implicit none

      type (mpas_pool_type), intent(in) :: dims
      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(inout) :: mesh
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt

      integer :: iEdge, iCell, k, cell1, cell2, iq
      integer, pointer :: nCells_ptr, nEdges_ptr, nVertLevels_ptr, nCell
      integer :: nCells, nEdges, nVertLevels, nCellsSolve
      real (kind=RKIND) :: qtotal
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: moist_start_ptr, moist_end_ptr
      integer :: moist_start, moist_end
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:,:), pointer :: cqw
      real (kind=RKIND), dimension(:,:), pointer :: cqu

      call mpas_pool_get_dimension(dims, 'nCells', nCells_ptr)
      call mpas_pool_get_dimension(dims, 'nEdges', nEdges_ptr)
      call mpas_pool_get_dimension(dims, 'nVertLevels', nVertLevels_ptr)
      call mpas_pool_get_dimension(dims, 'nCellsSolve', nCellsSolve_ptr)
      call mpas_pool_get_dimension(state, 'moist_start', moist_start_ptr
      call mpas_pool_get_dimension(state, 'moist_end', moist_end_ptr)

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(state, 'scalars', scalars, 2)
      call mpas_pool_get_array(diag, 'cqw', cqw)
      call mpas_pool_get_array(diag, 'cqu', cqu)

      nCells = nCells_ptr
      nEdges = nEdges_ptr
      nVertLevels = nVertLevels_ptr
      nCellsSolve = nCellsSolve_ptr
      moist_start = moist_start_ptr
      moist_end = moist_end_ptr

      !$acc parallel default(present)
      !$acc loop gang worker
!      do iCell = cellSolveStart,cellSolveEnd
      do iCell = cellStart,cellEnd
         !$acc loop vector
         do k = 1,nVertLevels
            qtot(k,iCell) = 0.0
            !$acc loop seq
            do iq = moist_start, moist_end
               qtot(k,iCell) = qtot(k,iCell) + scalars(iq, k, iCell)
            end do
         end do
      end do    
      !$acc end parallel

!      do iCell = cellSolveStart,cellSolveEnd
      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellStart,cellEnd
        !$acc loop vector
         do k = 2, nVertLevels
            qtotal = 0.5*(qtot(k,iCell)+qtot(k-1,iCell))
            cqw(k,iCell) = 1.0 / (1.0 + qtotal)
         end do
      end do
      !$acc end parallel

!  would need to compute qtot for all cells and an openmp barrier to use

      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge = edgeStart,edgeEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then
            !$acc loop vector
            do k = 1, nVertLevels         
               qtotal = 0.0
               !$acc loop seq
               do iq = moist_start, moist_end
                  qtotal = qtotal + 0.5 * ( scalars(iq, k, cell1) + scal
               end do
               cqu(k,iEdge) = 1.0 / (1.0 + qtotal)
            end do
         end if
      end do
      !$acc end parallel


   end subroutine atm_compute_moist_coefficients


   subroutine atm_compute_vert_imp_coefs(state, mesh, diag, configs, nVe
                                   cellStart, cellEnd, edgeStart, edgeEn
                                   cellSolveStart, cellSolveEnd, edgeSol
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Compute coefficients for vertically implicit gravity-wave/acoustic 
   !
   ! Input: state - current model state
   !        mesh - grid metadata
   !
   ! Output: diag - cofrz, cofwr, cofwz, coftz, cofwt, a, alpha and gamm
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (mpas_pool_type), intent(in)    :: state
      type (mpas_pool_type), intent(in)    :: mesh
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(in)    :: configs
      integer, intent(in)                  :: nVertLevels          ! for
      real (kind=RKIND), intent(in)        :: dts
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStar


      real (kind=RKIND), dimension(:,:), pointer :: zz, cqw, p, t, rb, r
      real (kind=RKIND), dimension(:,:), pointer :: cofwr, cofwz, coftz,
      real (kind=RKIND), dimension(:), pointer :: cofrz, rdzw, fzm, fzp,
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars

      ! variable epssm arrays
      real (kind=RKIND), dimension(:), pointer :: etp, etm, ewp, ewm

      integer, pointer :: nCells, moist_start, moist_end

      call mpas_pool_get_array(mesh, 'etp', etp)
      call mpas_pool_get_array(mesh, 'etm', etm)
      call mpas_pool_get_array(mesh, 'ewp', ewp)
      call mpas_pool_get_array(mesh, 'ewm', ewm)

      call mpas_pool_get_array(mesh, 'rdzu', rdzu)
      call mpas_pool_get_array(mesh, 'rdzw', rdzw)
      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'zz', zz)

      call mpas_pool_get_array(diag, 'cqw', cqw)
      call mpas_pool_get_array(diag, 'exner', p)
      call mpas_pool_get_array(diag, 'exner_base', pb)
      call mpas_pool_get_array(diag, 'rtheta_p', rt)
      call mpas_pool_get_array(diag, 'rtheta_base', rtb)
      call mpas_pool_get_array(diag, 'rho_base', rb)

      call mpas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      call mpas_pool_get_array(diag, 'gamma_tri', gamma_tri)
      call mpas_pool_get_array(diag, 'a_tri', a_tri)
      call mpas_pool_get_array(diag, 'cofwr', cofwr)
      call mpas_pool_get_array(diag, 'cofwz', cofwz)
      call mpas_pool_get_array(diag, 'coftz', coftz)
      call mpas_pool_get_array(diag, 'cofwt', cofwt)
      call mpas_pool_get_array(diag, 'cofrz', cofrz)

      call mpas_pool_get_array(state, 'theta_m', t, 2)
      call mpas_pool_get_array(state, 'scalars', scalars, 2)

      call mpas_pool_get_dimension(state, 'nCells', nCells)
      call mpas_pool_get_dimension(state, 'moist_start', moist_start)
      call mpas_pool_get_dimension(state, 'moist_end', moist_end)


      call atm_compute_vert_imp_coefs_work(nCells, moist_start, moist_en
                                   zz, cqw, p, t, rb, rtb, pb, rt, cofwr
                                   a_tri, alpha_tri, gamma_tri, cofrz, r
                                   etp, etm, ewp, ewm, &
                                   cellStart, cellEnd, edgeStart, edgeEn
                                   cellSolveStart, cellSolveEnd, edgeSol


   end subroutine atm_compute_vert_imp_coefs


   subroutine atm_compute_vert_imp_coefs_work(nCells, moist_start, moist
                                   zz, cqw, p, t, rb, rtb, pb, rt, cofwr
                                   a_tri, alpha_tri, gamma_tri, cofrz, r
                                   etp, etm, ewp, ewm, &
                                   cellStart, cellEnd, edgeStart, edgeEn
                                   cellSolveStart, cellSolveEnd, edgeSol

      use mpas_atm_dimensions
 
      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, moist_start, moist_end
      real (kind=RKIND), intent(in) :: dts

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cqw
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: t
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rt
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwr
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwz
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: coftz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwt
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: a_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: alpha_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: gamma_tri
      real (kind=RKIND), dimension(nVertLevels) :: cofrz
      real (kind=RKIND), dimension(nVertLevels) :: rdzw
      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels) :: rdzu
      real (kind=RKIND), dimension(nVertLevels  ) :: etp,etm
      real (kind=RKIND), dimension(nVertLevels+1) :: ewp,ewm
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1) :: 

      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStar


      !
      ! Local variables
      !
      integer :: iCell, k, iq
      real (kind=RKIND) :: dtseps, c2, qtotal, rcv
      real (kind=RKIND), dimension( nVertLevels ) :: b_tri, c_tri

      !$acc enter data create(b_tri, c_tri)

      !  set coefficients
      rcv = rgas/(cp-rgas)
      c2 = cp*rcv

      !$acc parallel default(present)
      !$acc loop gang worker
! MGD bad to have all threads setting this variable?
      do k=1,nVertLevels
         cofrz(k) = rdzw(k)
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop gang worker private(b_tri,c_tri)
      do iCell = cellSolveStart,cellSolveEnd  !  we only need to do cell

!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            cofwr(k,iCell) =.5*gravity*(fzm(k)*zz(k,iCell)+fzp(k)*zz(k-1
         end do
         coftz(1,iCell) = 0.0
!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            cofwz(k,iCell) = c2*(fzm(k)*zz(k,iCell)+fzp(k)*zz(k-1,iCell)
                 *rdzu(k)*cqw(k,iCell)*(fzm(k)*p (k,iCell)+fzp(k)*p (k-1
            coftz(k,iCell) =  (fzm(k)*t (k,iCell)+fzp(k)*t (k-1,iCell))
         end do
         coftz(nVertLevels+1,iCell) = 0.0
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels

!            qtotal = 0.
!            do iq = moist_start, moist_end
!               qtotal = qtotal + scalars(iq, k, iCell)
!            end do
            qtotal = qtot(k,iCell)

            cofwt(k,iCell) = .5*rcv*zz(k,iCell)*gravity*rb(k,iCell)/(1.+
                                *p(k,iCell)/((rtb(k,iCell)+rt(k,iCell))*
            ! cofwt(k,iCell) = .5*rcv*zz(k,iCell)*gravity/t(k,iCell) ! z
            ! cofwt(k,iCell) = 0.
         end do

         a_tri(1,iCell) = 0.  ! note, this value is never used
         b_tri(1) = 1.    ! note, this value is never used
         c_tri(1) = 0.    ! note, this value is never used
         gamma_tri(1,iCell) = 0.
         alpha_tri(1,iCell) = 0.  ! note, this value is never used

!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            a_tri(k,iCell) = -cofwz(k  ,iCell)* coftz(k-1,iCell)*rdzw(k-
                         +cofwr(k  ,iCell)* cofrz(k-1  )                
                         -cofwt(k-1,iCell)* coftz(k-1,iCell)*rdzw(k-1)
            a_tri(k,iCell) = a_tri(k,iCell)*etp(k-1)*ewp(k-1)

            b_tri(k) =   +cofwz(k  ,iCell)*coftz(k,iCell)*              
                             ( etp(k  )*rdzw(k  )*zz(k  ,iCell)         
                              +etp(k-1)*rdzw(k-1)*zz(k-1,iCell))        
                         -coftz(k  ,iCell)*( etp(k  )*cofwt(k  ,iCell)*r
                                            -etp(k-1)*cofwt(k-1,iCell)*r
                         +cofwr(k,  iCell)*(etp(k)*cofrz(k    )-etp(k-1)
            b_tri(k) =   b_tri(k)*ewp(k)

            c_tri(k) =   -cofwz(k  ,iCell)* coftz(k+1,iCell)*rdzw(k  )*z
                         -cofwr(k  ,iCell)* cofrz(k    )                
                         +cofwt(k  ,iCell)* coftz(k+1,iCell)*rdzw(k  )
            c_tri(k) =   c_tri(k)*etp(k)*ewp(k+1)
         end do
         c_tri(nVertLevels) = 0.0
!MGD VECTOR DEPENDENCE
         !$acc loop seq
         do k=2,nVertLevels
            alpha_tri(k,iCell) = 1./(1.0+(dts**2)*(b_tri(k)-a_tri(k,iCel
            gamma_tri(k,iCell) = (dts**2)*c_tri(k)*alpha_tri(k,iCell)
         end do

      end do ! loop over cells
      !$acc end parallel

      !$acc exit data delete(b_tri, c_tri)

   end subroutine atm_compute_vert_imp_coefs_work


   subroutine atm_set_smlstep_pert_variables( tend, mesh, cellSolveStart

      ! following Klemp et al MWR 2007, we use preturbation variables
      ! in the acoustic-step integration.  This routine computes those 
      ! perturbation variables.  state variables are reconstituted after
      ! the acousstic steps in subroutine atm_recover_large_step_variabl


      implicit none

      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), intent(inout) :: mesh
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      integer, pointer :: nCells, nEdges

      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      integer, dimension(:), pointer :: bdyMaskCell  ! regional_MPAS

      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, 
      real (kind=RKIND), dimension(:,:), pointer :: zz

      real (kind=RKIND), dimension(:,:), pointer :: w_tend, u_tend

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
! regional_MPAS: get specified zone cell mask
      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)

      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'zb', zb)
      call mpas_pool_get_array(mesh, 'zb3', zb3)
      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      call mpas_pool_get_array(mesh, 'zz', zz)

      call mpas_pool_get_array(tend, 'w', w_tend)
      call mpas_pool_get_array(tend, 'u', u_tend)

      call atm_set_smlstep_pert_variables_work(nCells, nEdges, &
                                   nEdgesOnCell, cellsOnEdge, edgesOnCel
                                   fzm, fzp, zb, zb3, zb_cell, zb3_cell,
                                   w_tend, u_tend, &
                                   cellSolveStart, cellSolveEnd)


   end subroutine atm_set_smlstep_pert_variables


   subroutine atm_set_smlstep_pert_variables_work(nCells, nEdges, &
                                   nEdgesOnCell, cellsOnEdge, edgesOnCel
                                   fzm, fzp, zb, zb3, zb_cell, zb3_cell,
                                   w_tend, u_tend, &
                                   cellSolveStart, cellSolveEnd)

      use mpas_atm_dimensions

      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, nEdges
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sig
      integer, dimension(nCells+1), intent(in) :: bdyMaskCell  !  added 

      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb3
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: z
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: z
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz

      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: w_tend
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: u_tend


      !
      ! Local variables
      !
      integer :: iCell, iEdge, i, k
      real (kind=RKIND) :: flux


      ! we solve for omega instead of w (see Klemp et al MWR 2007),
      ! so here we change the w_p tendency to an omega_p tendency

      ! here we need to compute the omega tendency in a manner consisten
      ! this requires us to use the same flux divergence as is used in t

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell=cellSolveStart,cellSolveEnd

         if (bdyMaskCell(iCell) <= nRelaxZone) then  !  no conversion in
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
!DIR$ IVDEP
               !$acc loop vector
               do k = 2, nVertLevels
                  flux = edgesOnCell_sign(i,iCell) * (fzm(k) * u_tend(k,
                  w_tend(k,iCell) = w_tend(k,iCell)   &
                           - (zb_cell(k,i,iCell) + sign(1.0_RKIND, u_ten
               end do
            end do
!DIR$ IVDEP
            !$acc loop vector
            do k = 2, nVertLevels
               w_tend(k,iCell) = ( fzm(k) * zz(k,iCell) + fzp(k) * zz(k-
            end do
         end if ! no conversion in specified zone
      end do
      !$acc end parallel


   end subroutine atm_set_smlstep_pert_variables_work


   subroutine atm_advance_acoustic_step( state, diag, tend, mesh, config
                                   cellStart, cellEnd, vertexStart, vert
                                   cellSolveStart, cellSolveEnd, vertexS

      !  This subroutine performs the entire acoustic step update, follo
      !  using forward-backward vertically implicit integration.
      !  The gravity-waves are included in the acoustic-step integration
      !  The input state variables that are updated are ru_p, rw_p (note
      !  rtheta_p, and rho_pp.  The time averaged mass flux is accumulat

      implicit none

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), intent(inout) :: mesh
      type (mpas_pool_type), intent(in)    :: configs
      integer, intent(in) :: small_step              ! acoustic step num
      integer, intent(in) :: nCells                  ! for allocating st
      integer, intent(in) :: nVertLevels             ! for allocating st
      real (kind=RKIND), intent(in) :: dts
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt


      real (kind=RKIND), dimension(nVertLevels) :: du
      real (kind=RKIND), dimension(nVertLevels+1) :: dpzx

      real (kind=RKIND), dimension(:,:), pointer :: rho_zz, theta_m, ru_
                                                    rtheta_pp_old, zz, e
                                                    wwAvg, rho_pp, cofwt
                                                    a_tri, alpha_tri, ga
                                                    tend_ru, tend_rho, t
                                                    zgrid, cofwr, cofwz,

! redefine ru_p to be perturbation from time t, change 3a  ! temporary
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
! redefine rw_p to be perturbation from time t, change 3a  ! temporary
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save

      real (kind=RKIND), dimension(:), pointer :: fzm, fzp, rdzw, dcEdge

      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskCell, spec
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      real (kind=RKIND), pointer :: cf1, cf2, cf3

      real (kind=RKIND), dimension(:), pointer :: etp, etm, ewp, ewm

      integer, pointer :: nEdges, nCellsSolve

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdg
      call mpas_pool_get_array(mesh, 'specZoneMaskCell', specZoneMaskCel

      call mpas_pool_get_array(mesh, 'etp', etp)
      call mpas_pool_get_array(mesh, 'etm', etm)
      call mpas_pool_get_array(mesh, 'ewp', ewp)
      call mpas_pool_get_array(mesh, 'ewm', ewm)

      call mpas_pool_get_array(state, 'rho_zz', rho_zz, 2)
!      call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 1)
!  change needed for rw_p, change 6 (see rayleigh damping)
      call mpas_pool_get_array(state, 'w', w, 2)
!      call mpas_pool_get_array(state, 'w', w, 1)

      call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call mpas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      call mpas_pool_get_array(diag, 'ru_p', ru_p)
      call mpas_pool_get_array(diag, 'rw_p', rw_p)
      call mpas_pool_get_array(diag, 'exner', exner)
      call mpas_pool_get_array(diag, 'cqu', cqu)
      call mpas_pool_get_array(diag, 'ruAvg', ruAvg)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)
      call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
      call mpas_pool_get_array(diag, 'cofwt', cofwt)
      call mpas_pool_get_array(diag, 'coftz', coftz)
      call mpas_pool_get_array(diag, 'cofrz', cofrz)
      call mpas_pool_get_array(diag, 'cofwr', cofwr)
      call mpas_pool_get_array(diag, 'cofwz', cofwz)
      call mpas_pool_get_array(diag, 'a_tri', a_tri)
      call mpas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      call mpas_pool_get_array(diag, 'gamma_tri', gamma_tri)

      call mpas_pool_get_array(mesh, 'dss', dss)

      call mpas_pool_get_array(tend, 'u', tend_ru)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      call mpas_pool_get_array(tend, 'theta_m', tend_rt)
      call mpas_pool_get_array(tend, 'w', tend_rw)

      call mpas_pool_get_array(mesh, 'zz', zz)
      call mpas_pool_get_array(mesh, 'zxu', zxu)
      call mpas_pool_get_array(mesh, 'zgrid', zgrid)
      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'rdzw', rdzw)
      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)

      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(mesh, 'cf1', cf1)
      call mpas_pool_get_array(mesh, 'cf2', cf2)
      call mpas_pool_get_array(mesh, 'cf3', cf3)

! redefine ru_p to be perturbation from time t, change 3b ! temporary
      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
! redefine rw_p to be perturbation from time t, change 3b ! temporary
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)

      call atm_advance_acoustic_step_work(nCells, nEdges, nCellsSolve, c
                                   cellSolveStart, cellSolveEnd, vertexS
                                   rho_zz, theta_m, ru_p, rw_p, rtheta_p
                                   rho_pp, cofwt, coftz, zxu, a_tri, alp
                                   tend_rw, zgrid, cofwr, cofwz, w, ru, 
                                   invAreaCell, cofrz, dvEdge, nEdgesOnC
                                   dts, small_step, cf1, cf2, cf3, &
                                   etp, etm, ewp, ewm,    &
                                   specZoneMaskEdge, specZoneMaskCell &
                                   )

   end subroutine atm_advance_acoustic_step


   subroutine atm_advance_acoustic_step_work(nCells, nEdges, nCellsSolve
                                   cellSolveStart, cellSolveEnd, vertexS
                                   rho_zz, theta_m, ru_p, rw_p, rtheta_p
                                   rho_pp, cofwt, coftz, zxu, a_tri, alp
                                   tend_rw, zgrid, cofwr, cofwz, w, ru, 
                                   invAreaCell, cofrz, dvEdge, nEdgesOnC
                                   dts, small_step, cf1, cf2, cf3, &
                                   etp, etm, ewp, ewm,    &
                                   specZoneMaskEdge, specZoneMaskCell &
                                   )

      use mpas_atm_dimensions

      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, nEdges, nCellsSolve
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: theta_m
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_p
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_pp

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_pp_ol
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: exner
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: cqu
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ruAvg
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: wwAvg
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwt
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: coftz
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: zxu

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: a_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: alpha_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: gamma_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: dss
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: tend_ru
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: tend_rho
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: tend_rt
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: tend_rw
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: zgrid
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwr
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwz

      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: w
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_save
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_save

      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels) :: rdzw
      real (kind=RKIND), dimension(nVertLevels  ) :: etp
      real (kind=RKIND), dimension(nVertLevels  ) :: etm
      real (kind=RKIND), dimension(nVertLevels+1) :: ewp
      real (kind=RKIND), dimension(nVertLevels+1) :: ewm
      real (kind=RKIND), dimension(nEdges+1) :: dcEdge
      real (kind=RKIND), dimension(nEdges+1) :: invDcEdge
      real (kind=RKIND), dimension(nCells+1) :: invAreaCell
      real (kind=RKIND), dimension(nVertLevels) :: cofrz
      real (kind=RKIND), dimension(nEdges+1) :: dvEdge

      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sig

      real (kind=RKIND), dimension(nCells+1) :: specZoneMaskCell
      real (kind=RKIND), dimension(nEdges+1) :: specZoneMaskEdge


      integer, intent(in) :: small_step
      real (kind=RKIND), intent(in) :: dts, cf1, cf2, cf3
      real (kind=RKIND), dimension(nVertLevels) :: ts, rs


      !
      ! Local variables
      !
      integer :: cell1, cell2, iEdge, iCell, i, k
      real (kind=RKIND) :: c2, rcv, rtheta_pp_tmp
      real (kind=RKIND) :: pgrad, flux, rdts


      rcv = rgas / (cp - rgas)
      c2 = cp * rcv
      rdts = 1./dts


      if(small_step /= 1) then  !  not needed on first small step

        ! forward-backward acoustic step integration.
        ! begin by updating the horizontal velocity u,
        ! and accumulating the contribution from the updated u to the ot

        ! we are looping over all edges, but only computing on edges of 
        ! all owned edges plus some edges that are owned by other blocks
        ! so that we do not have to communicate updates of u to update t

        !MGD this loop will not be very load balanced with if-test below

        !$acc parallel default(present)
        !$acc loop gang worker
        do iEdge=edgeStart,edgeEnd ! MGD do we really just need edges to

           cell1 = cellsOnEdge(1,iEdge)
           cell2 = cellsOnEdge(2,iEdge)

           ! update edges for block-owned cells
           if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve ) then

!DIR$ IVDEP
              !$acc loop vector
              do k=1,nVertLevels
                 pgrad = ((rtheta_pp(k,cell2)-rtheta_pp(k,cell1))*invDcE
                 pgrad = cqu(k,iEdge)*0.5*c2*(exner(k,cell1)+exner(k,cel
                 pgrad = pgrad + 0.5*zxu(k,iEdge)*gravity*(rho_pp(k,cell
                 ru_p(k,iEdge) = ru_p(k,iEdge) + dts*(tend_ru(k,iEdge) -
              end do

              ! accumulate ru_p for use later in scalar transport
!DIR$ IVDEP
              !$acc loop vector
              do k=1,nVertLevels
                 ruAvg(k,iEdge) = ruAvg(k,iEdge) + ru_p(k,iEdge)
              end do

           end if ! end test for block-owned cells

        end do ! end loop over edges
        !$acc end parallel

      else !  this is all that us needed for ru_p update for first acous

        !$acc parallel default(present)
        !$acc loop gang worker
        do iEdge=edgeStart,edgeEnd ! MGD do we really just need edges to

           cell1 = cellsOnEdge(1,iEdge)
           cell2 = cellsOnEdge(2,iEdge)

           ! update edges for block-owned cells
           if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve ) then

!DIR$ IVDEP
              !$acc loop vector
              do k=1,nVertLevels
                 ru_p(k,iEdge) = dts*tend_ru(k,iEdge)
              end do
!DIR$ IVDEP
              !$acc loop vector
              do k=1,nVertLevels
                 ruAvg(k,iEdge) = ru_p(k,iEdge)
              end do

           end if ! end test for block-owned cells

        end do ! end loop over edges
        !$acc end parallel

      end if ! test for first acoustic step

      if (small_step == 1) then  ! initialize here on first small timest
         !$acc parallel default(present)
         !$acc loop gang worker vector collapse(2)
         do iCell=cellStart,cellEnd
            do k=1,nVertLevels
               rtheta_pp_old(k,iCell) = 0.0
            end do
         end do
         !$acc end parallel
      else
         !$acc parallel default(present)
         !$acc loop gang worker collapse(2)
         do iCell=cellStart,cellEnd
            do k=1,nVertLevels
               rtheta_pp_old(k,iCell) = rtheta_pp(k,iCell)
            end do
         end do
         !$acc end parallel
      end if

!$OMP BARRIER

      !$acc parallel default(present)
      !$acc loop gang worker private(ts,rs)
      do iCell=cellSolveStart,cellSolveEnd  ! loop over all owned cells 

         if(small_step == 1) then  ! initialize here on first small time
            !$acc loop vector
            do k=1,nVertLevels
               wwAvg(k,iCell) = 0.0
               rho_pp(k,iCell) = 0.0
               rtheta_pp(k,iCell) = 0.0
               rw_p(k,iCell) = 0.0
            end do
            wwAvg(nVertLevels+1,iCell) = 0.0
            rw_p(nVertLevels+1,iCell) = 0.0
         end if

         if(specZoneMaskCell(iCell) == 0.0) then  ! not specified zone, 

            !$acc loop vector
            do k=1,nVertLevels
               ts(k) = 0.0
               rs(k) = 0.0
            end do

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
               !$acc loop vector
               do k=1,nVertLevels
                  flux = edgesOnCell_sign(i,iCell)*dts*dvEdge(iEdge)*ru_
                  rs(k) = rs(k)-flux
                  ts(k) = ts(k)-flux*0.5*(theta_m(k,cell2)+theta_m(k,cel
               end do
            end do

            ! vertically implicit acoustic and gravity wave integration.
            ! this follows Klemp et al MWR 2007, with the addition of an
            ! serves as a gravity-wave absorbing layer, from Klemp et al

!DIR$ IVDEP
            !$acc loop vector
            do k=1, nVertLevels
               rs(k) = rho_pp(k,iCell) + dts*tend_rho(k,iCell) + rs(k)  
                               - dts*cofrz(k)*(ewm(k+1)*rw_p(k+1,iCell)-
               ts(k) = rtheta_pp(k,iCell) + dts*tend_rt(k,iCell) + ts(k)
                                       - dts*rdzw(k)*( ewm(k+1)*coftz(k+
                                                      -ewm(k  )*coftz(k,
            end do

!DIR$ IVDEP
            !$acc loop vector
            do k=2, nVertLevels
               wwavg(k,iCell) = wwavg(k,iCell) + ewm(k)*rw_p(k,iCell)
            end do

!DIR$ IVDEP
            !$acc loop vector
            do k=2, nVertLevels
               rw_p(k,iCell) = rw_p(k,iCell) +  dts*(tend_rw(k,iCell)   
                          - cofwz(k,iCell)*(( etp(k  )*zz(k  ,iCell)*ts(
                                             -etp(k-1)*zz(k-1,iCell)*ts(
                                    + ( etm(k  )*zz(k  ,iCell)*rtheta_pp
                                       -etm(k-1)*zz(k-1,iCell)*rtheta_pp
                          - cofwr(k,iCell)*((etp(k)*rs(k)+etp(k-1)*rs(k-
                                           +( etm(k  )*rho_pp(k  ,iCell)
                                             +etm(k-1)*rho_pp(k-1,iCell)
                          + cofwt(k  ,iCell)*(etp(k  )*ts(k  )+etm(k  )*
                          + cofwt(k-1,iCell)*(etp(k-1)*ts(k-1)+etm(k-1)*
            end do

            ! tridiagonal solve sweeping up and then down the column

!MGD VECTOR DEPENDENCE
            !$acc loop seq
            do k=2,nVertLevels
               rw_p(k,iCell) = (rw_p(k,iCell)-(dts**2)*a_tri(k,iCell)*rw
            end do

!MGD VECTOR DEPENDENCE
            !$acc loop seq
            do k=nVertLevels,1,-1
               rw_p(k,iCell) = rw_p(k,iCell) - gamma_tri(k,iCell)*rw_p(k
            end do

            ! the implicit Rayleigh damping on w (gravity-wave absorbing

!DIR$ IVDEP
            !$acc loop vector
            do k=2,nVertLevels
               rw_p(k,iCell) = (rw_p(k,iCell) + (rw_save(k  ,iCell) - rw
                           (fzm(k)*zz (k,iCell)+fzp(k)*zz (k-1,iCell))  
                           *(fzm(k)*rho_zz(k,iCell)+fzp(k)*rho_zz(k-1,iC
                                    *w(k,iCell)    )/(1.0+dts*dss(k,iCel
                            - (rw_save(k  ,iCell) - rw(k  ,iCell))
            end do

            ! accumulate (rho*omega)' for use later in scalar transport
!DIR$ IVDEP
            !$acc loop vector
            do k=2,nVertLevels
               wwAvg(k,iCell) = wwAvg(k,iCell) + ewp(k)*rw_p(k,iCell)
            end do

            ! update rho_pp and theta_pp given updated rw_p

!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               rho_pp(k,iCell) = rs(k) - dts*cofrz(k) *( ewp(k+1)*rw_p(k
                                                        -ewp(k  )*rw_p(k
               rtheta_pp(k,iCell) = ts(k) - dts*rdzw(k)*( ewp(k+1)*coftz
                                                         -ewp(k  )*coftz
            end do

         else ! specifed zone in regional_MPAS

            !$acc loop vector
            do k=1,nVertLevels
               rho_pp(k,iCell) = rho_pp(k,iCell) + dts*tend_rho(k,iCell)
               rtheta_pp(k,iCell) = rtheta_pp(k,iCell) + dts*tend_rt(k,i
               rw_p(k,iCell) = rw_p(k,iCell) + dts*tend_rw(k,iCell)
               wwAvg(k,iCell) = wwAvg(k,iCell) + ewp(k)*rw_p(k,iCell)
            end do

         end if

      end do !  end of loop over cells
      !$acc end parallel


   end subroutine atm_advance_acoustic_step_work


   subroutine atm_divergence_damping_3d( state, diag, mesh, configs, dts

      !  This subroutine updates the horizontal momentum with the 3d div

      implicit none

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(inout) :: mesh
      type (mpas_pool_type), intent(in) :: configs
      real (kind=RKIND), intent(in) :: dts
      integer, intent(in) :: edgeStart, edgeEnd

      real (kind=RKIND), dimension(:,:), pointer :: theta_m, ru_p, rthet
!      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), pointer :: smdiv, config_len_disp
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge

      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: nCellsSolve_ptr
      integer, pointer :: nVertLevels_ptr
      integer :: nCellsSolve
      integer :: nVertLevels

      real (kind=RKIND) :: divCell1, divCell2, rdts, coef_divdamp
      integer :: cell1, cell2, iEdge, k

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdg
!      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 1)
      call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call mpas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      call mpas_pool_get_array(diag, 'ru_p', ru_p)

      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve_ptr)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels_ptr)

      call mpas_pool_get_config(configs, 'config_smdiv', smdiv) 
      call mpas_pool_get_config(configs, 'config_len_disp', config_len_d

      rdts = 1.0_RKIND / dts
      coef_divdamp = 2.0_RKIND * smdiv * config_len_disp * rdts

      nCellsSolve = nCellsSolve_ptr
      nVertLevels = nVertLevels_ptr


      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge=edgeStart,edgeEnd ! MGD do we really just need edges touc

         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         ! update edges for block-owned cells
         if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve ) then

!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels

!!  unscaled 3d divergence damping
!!               divCell1 = -(rtheta_pp(k,cell1)-rtheta_pp_old(k,cell1))
!!               divCell2 = -(rtheta_pp(k,cell2)-rtheta_pp_old(k,cell2))
!!               ru_p(k,iEdge) = ru_p(k,iEdge) + 2.*smdiv*dcEdge(iEdge)*
!!                                                      /(theta_m(k,cell

!!  scaled 3d divergence damping
               divCell1 = -(rtheta_pp(k,cell1)-rtheta_pp_old(k,cell1))
               divCell2 = -(rtheta_pp(k,cell2)-rtheta_pp_old(k,cell2))
               ru_p(k,iEdge) = ru_p(k,iEdge) + coef_divdamp*(divCell2-di
                                                      /(theta_m(k,cell1)

            end do
         end if ! edges for block-owned cells
      end do ! end loop over edges
      !$acc end parallel

      

   end subroutine atm_divergence_damping_3d


   subroutine atm_recover_large_step_variables( state, diag, tend, mesh,
                                       cellStart, cellEnd, vertexStart, 
                                       cellSolveStart, cellSolveEnd, ver

      ! reconstitute state variables from acoustic-step perturbation var
      ! after the acoustic steps.  The perturbation variables were origi
      ! subroutine atm_set_smlstep_pert_variables prior to their acousti
      ! we are also computing a few other state-derived variables here.

      implicit none

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), intent(inout) :: mesh
      type (mpas_pool_type), intent(in) :: configs
      integer, intent(in) :: ns, rk_step
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt


      real (kind=RKIND), dimension(:,:), pointer :: wwAvg, rw_save, w, r
                                                    rtheta_p_save, rt_di
                                                    rho_pp, rho_zz, rho_
                                                    exner, exner_base, r
                                                    zz, theta_m, pressur
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, 
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      integer, dimension(:), pointer :: nEdgesOnCell

      integer :: i, iCell, iEdge, k, cell1, cell2
      integer, pointer :: nVertLevels, nCells, nCellsSolve, nEdges, nEdg
      real (kind=RKIND) :: invNs, rcv, p0, flux
      real (kind=RKIND), pointer :: cf1, cf2, cf3

      integer, dimension(:), pointer :: bdyMaskCell  ! MPAS_regional add

      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(diag, 'rw_p', rw_p)
      call mpas_pool_get_array(state, 'w', w, 2)

      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call mpas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call mpas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call mpas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      call mpas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_ten
      call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
      call mpas_pool_get_array(state, 'scalars', scalars, 2)

      call mpas_pool_get_array(state, 'rho_zz', rho_zz, 2)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      call mpas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call mpas_pool_get_array(diag, 'rho_pp', rho_pp)
      call mpas_pool_get_array(diag, 'rho_base', rho_base)

      call mpas_pool_get_array(diag, 'ruAvg', ruAvg)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      call mpas_pool_get_array(diag, 'ru_p', ru_p)
      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(state, 'u', u, 2)

      call mpas_pool_get_array(diag, 'exner', exner)
      call mpas_pool_get_array(diag, 'exner_base', exner_base)

      call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
      call mpas_pool_get_array(diag, 'pressure_base', pressure_b)

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)  ! addi

      call mpas_pool_get_array(mesh, 'zz', zz)
      call mpas_pool_get_array(mesh, 'zb', zb)
      call mpas_pool_get_array(mesh, 'zb3', zb3)
      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)

      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve)

      call mpas_pool_get_array(mesh, 'cf1', cf1)
      call mpas_pool_get_array(mesh, 'cf2', cf2)
      call mpas_pool_get_array(mesh, 'cf3', cf3)


      call atm_recover_large_step_variables_work(nCells, nEdges, nCellsS
                             wwAvg, rw_save, w, rw, rw_p, rtheta_p, rthe
                             rho_p_save, rho_pp, rho_zz, rho_base, ruAvg
                             rtheta_base, pressure_p, zz, theta_m, press
                             zb, zb3, zb_cell, zb3_cell, edgesOnCell_sig
                             cf1, cf2, cf3, &
                             bdyMaskCell, &  !  addition for regional_MP
                             cellStart, cellEnd, vertexStart, vertexEnd,
                             cellSolveStart, cellSolveEnd, vertexSolveSt

   end subroutine atm_recover_large_step_variables


   subroutine atm_recover_large_step_variables_work(nCells, nEdges, nCel
                             wwAvg, rw_save, w, rw, rw_p, rtheta_p, rthe
                             rho_p_save, rho_pp, rho_zz, rho_base, ruAvg
                             rtheta_base, pressure_p, zz, theta_m, press
                             zb, zb3, zb_cell, zb3_cell, edgesOnCell_sig
                             cf1, cf2, cf3, &
                             bdyMaskCell, &  ! addition for regional_MPA
                             cellStart, cellEnd, vertexStart, vertexEnd,
                             cellSolveStart, cellSolveEnd, vertexSolveSt

      use mpas_atm_dimensions

      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, nEdges, nCellsSolve, nEdgesSolve
      integer, intent(in) :: ns, rk_step
      real (kind=RKIND), intent(in) :: dt

      integer, dimension(nCells+1), intent(in) :: bdyMaskCell

      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: wwAvg
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_save
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: w
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_p_sav
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rt_diabatic_
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_p_save
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_base
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ruAvg
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_save
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_p
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: u
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: exner
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: exner_base
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_base
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pressure_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: theta_m
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pressure_b
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1) :: 
      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb3
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: z
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: z
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sig
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      integer, dimension(nCells+1) :: nEdgesOnCell

      real (kind=RKIND) :: cf1, cf2, cf3

      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt


      !
      ! Local variables
      !
      integer :: i, iCell, iEdge, k, cell1, cell2
      real (kind=RKIND) :: invNs, rcv, p0, flux


      rcv = rgas/(cp-rgas)
      p0 = 1.0e+05  ! this should come from somewhere else...

      ! Avoid FP errors caused by a potential division by zero below by
      ! initializing the "garbage cell" of rho_zz to a non-zero value
      !$acc parallel default(present)
      !$acc loop gang vector
      do k=1,nVertLevels
         rho_zz(k,nCells+1) = 1.0
      end do
      !$acc end parallel

      ! compute new density everywhere so we can compute u from ru.
      ! we will also need it to compute theta_m below

      invNs = 1 / real(ns,RKIND)

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell=cellStart,cellEnd

!DIR$ IVDEP
         !$acc loop vector
         do k = 1, nVertLevels
            rho_p(k,iCell) = rho_p_save(k,iCell) + rho_pp(k,iCell)

            rho_zz(k,iCell) = rho_p(k,iCell) + rho_base(k,iCell)
         end do

         rw(1,iCell) = 0.0
         w(1,iCell) = 0.0

!DIR$ IVDEP
         !$acc loop vector
         do k = 2, nVertLevels
            wwAvg(k,iCell) = rw_save(k,iCell) + (wwAvg(k,iCell) * invNs)
            rw(k,iCell) = rw_save(k,iCell) + rw_p(k,iCell)

          ! pick up part of diagnosed w from omega - divide by density l
            w(k,iCell) = rw(k,iCell)/(fzm(k)*zz(k,iCell)+fzp(k)*zz(k-1,i

         end do

         rw(nVertLevels+1,iCell) = 0.0
         w(nVertLevels+1,iCell) = 0.0
      end do
      !$acc end parallel

      if (rk_step == 3) then
         !$acc parallel default(present)
         !$acc loop collapse(2)
         do iCell=cellStart,cellEnd
!DIR$ IVDEP
            do k = 1, nVertLevels
               rtheta_p(k,iCell) = rtheta_p_save(k,iCell) + rtheta_pp(k,
                                 - dt * rho_zz(k,iCell) * rt_diabatic_te
               theta_m(k,iCell) = (rtheta_p(k,iCell) + rtheta_base(k,iCe
               exner(k,iCell) = (zz(k,iCell)*(rgas/p0)*(rtheta_p(k,iCell
               ! pressure_p is perturbation pressure
               pressure_p(k,iCell) = zz(k,iCell) * rgas * (exner(k,iCell
                                                          * (exner(k,iCe
            end do
         end do
         !$acc end parallel
      else
         !$acc parallel default(present)
         !$acc loop collapse(2)
         do iCell=cellStart,cellEnd
!DIR$ IVDEP
            do k = 1, nVertLevels
               rtheta_p(k,iCell) = rtheta_p_save(k,iCell) + rtheta_pp(k,
               theta_m(k,iCell) = (rtheta_p(k,iCell) + rtheta_base(k,iCe
            end do
         end do
         !$acc end parallel
      end if

      ! recover time-averaged ruAvg on all edges of owned cells (for upc
      ! we solved for these in the acoustic-step loop.
      ! we will compute ru and u here also, given we are here, even thou

!$OMP BARRIER

      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge=edgeStart,edgeEnd

         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

!DIR$ IVDEP
         !$acc loop vector
         do k = 1, nVertLevels
            ruAvg(k,iEdge) = ru_save(k,iEdge) + (ruAvg(k,iEdge) * invNs)
            ru(k,iEdge) = ru_save(k,iEdge) + ru_p(k,iEdge)
            u(k,iEdge) = 2.*ru(k,iEdge)/(rho_zz(k,cell1)+rho_zz(k,cell2)
         end do
      end do
      !$acc end parallel

!$OMP BARRIER

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell=cellStart,cellEnd

         !  finish recovering w from (rho*omega)_p.  as when we formed (
         !  to use the same flux-divergence operator as is used for the 
         !  (See Klemp et al 2003).

         if (bdyMaskCell(iCell) <= nRelaxZone) then  ! addition for regi

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge=edgesOnCell(i,iCell)

               flux = (cf1*ru(1,iEdge) + cf2*ru(2,iEdge) + cf3*ru(3,iEdg
               w(1,iCell) = w(1,iCell) + edgesOnCell_sign(i,iCell) * &
                                      (zb_cell(1,i,iCell) + sign(1.0_RKI

!DIR$ IVDEP
               !$acc loop vector
               do k = 2, nVertLevels
                  flux = (fzm(k)*ru(k,iEdge)+fzp(k)*ru(k-1,iEdge))
                  w(k,iCell) = w(k,iCell) + edgesOnCell_sign(i,iCell) * 
                                       (zb_cell(k,i,iCell)+sign(1.0_RKIN
               end do

            end do

            w(1,iCell) = w(1,iCell)/(cf1*rho_zz(1,iCell)+cf2*rho_zz(2,iC


            !DIR$ IVDEP
            !$acc loop vector
            do k = 2, nVertLevels
              w(k,iCell) = w(k,iCell)/(fzm(k)*rho_zz(k,iCell)+fzp(k)*rho
            end do

         end if ! addition for regional_MPAS, no spec zone update

      end do
      !$acc end parallel


   end subroutine atm_recover_large_step_variables_work


   !--------------------------------------------------------------------
   !  routine atm_advance_scalars
   !
   !> \brief Integrate scalar equations - explicit transport plus other 
   !> \date 18 November 2014
   !> \details
   !>  This routine is a wrapper for atm_advance_scalars_work and is pri
   !>  intended to allow pointers to fields to be dereferenced through t
   !>  to the work routine.
   !
   !--------------------------------------------------------------------
   subroutine atm_advance_scalars(field_name, tend, state, diag, mesh, c
                                  edgeStart, edgeEnd, &
                                  cellSolveStart, cellSolveEnd, &
                                  horiz_flux_arr, rk_step, config_time_i

      implicit none

      ! Arguments
      character(len=*), intent(in) :: field_name
      type (mpas_pool_type), intent(in) :: tend
      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(in) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      type (mpas_pool_type), intent(in) :: configs
      integer, intent(in) :: rk_step    !  rk substep we are integrating
      integer, intent(in) :: config_time_integration_order  ! time integ
      real (kind=RKIND) :: dt
      integer, intent(in) :: edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      logical, intent(in), optional :: advance_density


      ! Local variables
      real (kind=RKIND), dimension(:), pointer :: invAreaCell

      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_old, scalar
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, r
      real (kind=RKIND), dimension(:), pointer :: dvEdge
      integer, dimension(:,:), pointer :: cellsOnEdge
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: horiz_flux_a

      integer, dimension(:,:), pointer :: advCellsForEdge, edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge, nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs

      integer, pointer :: nCells
      integer, pointer :: nEdges
      integer, pointer :: num_scalars

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw
      real (kind=RKIND), pointer :: coef_3rd_order

      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge    ! re

      logical :: local_advance_density


      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      call mpas_pool_get_config(configs, 'config_coef_3rd_order', coef_3

      call mpas_pool_get_array(state, trim(field_name), scalar_old, 1)
      call mpas_pool_get_array(state, trim(field_name), scalar_new, 2)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)

      call mpas_pool_get_array(diag, 'ruAvg', uhAvg)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)

      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call mpas_pool_get_array(tend, trim(field_name)//'_tend', scalar_t
      
      call mpas_pool_get_array(mesh, 'fzm', fnm)
      call mpas_pool_get_array(mesh, 'fzp', fnp)
      call mpas_pool_get_array(mesh, 'rdzw', rdnw)

      call mpas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdg
      call mpas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call mpas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call mpas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(state, 'num_'//trim(field_name), num_

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

      call atm_advance_scalars_work(nCells, num_scalars, dt, &
             edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_
             uhAvg, wwAvg, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, i
             scalar_tend_save, fnm, fnp, rdnw, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd
             nEdges, horiz_flux_arr, rk_step, config_time_integration_or
             local_advance_density)

   end subroutine atm_advance_scalars


   !--------------------------------------------------------------------
   !  routine atm_advance_scalars_work
   !
   !> \brief Integrate scalar equations - explicit transport plus other 
   !> \date 18 November 2014
   !> \details
   !>  This transport routine is similar to the original atm_advance_sca
   !>  it also advances (re-integrates) the density.  This re-integratio
   !>  transport routine to use a different timestep than the dry dynami
   !>  possible a spatial splitting of the scalar transport integration 
   !>  integration).  The current integration is, however, not spatially
   !>
   !>  WCS 18 November 2014
   !>
   !>  Input: s - current model state, 
   !>             including tendencies from sources other than resolved 
   !>         grid - grid metadata
   !>
   !>  input scalars in state are uncoupled (i.e. not mulitplied by dens
   !>
   !>  Output: updated uncoupled scalars (scalars in state).
   !>  Note: scalar tendencies are also modified by this routine.
   !>
   !>  This routine DOES NOT apply any positive definite or monotonic re
   !>
   !>  The transport scheme is from Skamarock and Gassmann MWR 2011.
   !
   !--------------------------------------------------------------------
   subroutine atm_advance_scalars_work(nCells, num_scalars, dt, &
             edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_
             uhAvg, wwAvg, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, i
             scalar_tend_save, fnm, fnp, rdnw, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd
             nEdges, horiz_flux_arr, rk_step, config_time_integration_or
             advance_density)

      use mpas_atm_dimensions, only : nVertLevels

      implicit none

      integer, intent(in) :: nCells           ! for allocating stack var
      integer, intent(in) :: nEdges            ! for allocating stack va
      integer, intent(in) :: num_scalars
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, intent(in) :: rk_step, config_time_integration_order
      logical, intent(in) :: advance_density
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalar_old
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalar_new
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), in
      real (kind=RKIND), dimension(:,:), intent(in) :: rho_zz_old
      real (kind=RKIND), dimension(:,:), intent(in) :: uhAvg, wwAvg, rho
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge
      integer, dimension(:,:), intent(in) :: cellsOnEdge
      integer, dimension(:,:), intent(in) :: advCellsForEdge, edgesOnCel
      integer, dimension(:), intent(in) :: nAdvCellsForEdge, nEdgesOnCel
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_co
      real (kind=RKIND), dimension(:), intent(in) :: fnm, fnp, rdnw
      real (kind=RKIND), intent(in) :: coef_3rd_order
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nEdges+1), in
      real (kind=RKIND), dimension(:), intent(in) :: invAreaCell
      integer, dimension(:), intent(in) :: bdyMaskCell, bdyMaskEdge ! re

      integer :: i, j, iCell, iAdvCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: rho_zz_new_inv

      real (kind=RKIND) :: scalar_weight

      real (kind=RKIND), dimension( num_scalars, nVertLevels + 1 ) :: wd

      real (kind=RKIND), dimension(nVertLevels,10) :: scalar_weight2
      integer, dimension(10) :: ica

      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3

      logical :: local_advance_density

      real (kind=RKIND) :: weight_time_old, weight_time_new
      real (kind=RKIND), dimension(num_scalars,nVertLevels) :: scalar_te
      real (kind=RKIND) :: u_direction, u_positive, u_negative

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      local_advance_density = advance_density

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new va
      !


      !  horiz_flux_arr stores the value of the scalar at the edge.
      !  a better name perhaps would be scalarEdge

      !  weights for the time interpolation of the input density
      !
      if (.not. advance_density ) then
         weight_time_new = 1.
      else
         if((rk_step == 1) .and. config_time_integration_order == 3) wei
         if((rk_step == 1) .and. config_time_integration_order == 2) wei
         if(rk_step == 2) weight_time_new = 1./2
         if(rk_step == 3) weight_time_new = 1.
      end if
      weight_time_old = 1. - weight_time_new


      !$acc parallel async
      !$acc loop gang worker private(scalar_weight2, ica)
      do iEdge=edgeStart,edgeEnd

         if ((.not.config_apply_lbcs) &
             .or. (bdyMaskEdge(iEdge) < nRelaxZone-1)) then  ! full flux

            select case(nAdvCellsForEdge(iEdge))

            case(10)

               !$acc loop vector collapse(2)
               do j=1,10
                  do k=1,nVertLevels
                     scalar_weight2(k,j) = adv_coefs(j,iEdge) + sign(1.0
                  end do
               end do

               !$acc loop vector
               do j=1,10
                  ica(j) = advCellsForEdge(j,iEdge)
               end do

               !$acc loop vector collapse(2)
               do k = 1,nVertLevels
                  do iScalar = 1,num_scalars
                     horiz_flux_arr(iScalar,k,iEdge) = &
                          scalar_weight2(k,1)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,2)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,3)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,4)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,5)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,6)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,7)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,8)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,9)  * scalar_new(iScalar,k,ic
                          scalar_weight2(k,10) * scalar_new(iScalar,k,ic
                  end do
               end do

            case default

               !$acc loop vector collapse(2)
               do k=1,nVertLevels
                  do iScalar=1,num_scalars
                     horiz_flux_arr(iScalar,k,iEdge) = 0.0_RKIND
                  end do
               end do

               !$acc loop seq
               do j=1,nAdvCellsForEdge(iEdge)
                  iAdvCell = advCellsForEdge(j,iEdge)

                  !$acc loop vector collapse(2)
                  do k=1,nVertLevels
                     do iScalar=1,num_scalars
                        scalar_weight = adv_coefs(j,iEdge) + sign(1.0_RK
                        horiz_flux_arr(iScalar,k,iEdge) = horiz_flux_arr
                                                        + scalar_weight 
                     end do
                  end do
               end do
            end select

         else if(config_apply_lbcs &
                 .and. (bdyMaskEdge(iEdge) >= nRelaxZone-1) &
                 .and. (bdyMaskEdge(iEdge) <= nRelaxZone)) then

            !  upwind flux evaluation for outermost 2 edges in specified
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=1,num_scalars
                  u_direction = sign(0.5_RKIND,uhAvg(k,iEdge))
                  u_positive = dvEdge(iEdge)*abs(u_direction + 0.5_RKIND
                  u_negative = dvEdge(iEdge)*abs(u_direction - 0.5_RKIND
                  horiz_flux_arr(iScalar,k,iEdge) = u_positive*scalar_ne
               end do
            end do

          end if ! end of regional MPAS test
      end do
      !$acc end parallel

!$OMP BARRIER

      !
      ! scalar update, for each column sum fluxes over horizontal edges,
      ! and add vertical flux divergence in update.
      !

      MPAS_ACC_TIMER_START('atm_advance_scalars [ACC_data_xfer]')
      !$acc enter data create(scalar_tend_column)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars [ACC_data_xfer]')

      !$acc parallel wait
      !$acc loop gang worker private(scalar_tend_column, wdtn)
      do iCell=cellSolveStart,cellSolveEnd

         if(bdyMaskCell(iCell) <= nRelaxZone) then  ! specified zone for

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
            do iScalar=1,num_scalars
               scalar_tend_column(iScalar,k) = 0.0_RKIND
#ifndef DO_PHYSICS
               scalar_tend_save(iScalar,k,iCell) = 0.0_RKIND  !  testing
#endif
            end do
            end do

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               ! here we add the horizontal flux divergence into the sca
               ! note that the scalar tendency is modified.
               !$acc loop vector collapse(2)
               do k=1,nVertLevels
                  do iScalar=1,num_scalars
                        scalar_tend_column(iScalar,k) = scalar_tend_colu
                               - edgesOnCell_sign(i,iCell) * uhAvg(k,iEd
                  end do
               end do

            end do

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=1,num_scalars
                     scalar_tend_column(iScalar,k) = scalar_tend_column(
                                                   + scalar_tend_save(iS
               end do
            end do


            !
            !  vertical flux divergence and update of the scalars
            !

            !$acc loop vector
            do iScalar=1,num_scalars
               wdtn(iScalar,1) = 0.0
               wdtn(iScalar,2) = wwAvg(2,iCell)*(fnm(2)*scalar_new(iScal
               wdtn(iScalar,nVertLevels) = wwAvg(nVertLevels,iCell) * &
                                           ( fnm(nVertLevels)*scalar_new
                                            +fnp(nVertLevels)*scalar_new
               wdtn(iScalar,nVertLevels+1) = 0.0
            end do

            !$acc loop vector collapse(2)
            do k=3,nVertLevels-1
               do iScalar=1,num_scalars
                  wdtn(iScalar,k) = flux3( scalar_new(iScalar,k-2,iCell)
                                           scalar_new(iScalar,k  ,iCell)
                                           wwAvg(k,iCell), coef_3rd_orde
               end do
            end do

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=1,num_scalars
                  rho_zz_new_inv = 1.0_RKIND / (weight_time_old*rho_zz_o
                  scalar_new(iScalar,k,iCell) = (   scalar_old(iScalar,k
                        + dt*( scalar_tend_column(iScalar,k) -rdnw(k)*(w
               end do
            end do

         end if ! specified zone regional_MPAS test

      end do
      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_advance_scalars [ACC_data_xfer]')
      !$acc exit data delete(scalar_tend_column)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars [ACC_data_xfer]')

   end subroutine atm_advance_scalars_work


   !--------------------------------------------------------------------
   !  routine atm_advance_scalars_mono
   !
   !> \brief Integrate scalar equations - transport plus other tendencie
   !> \date 18 November 2014
   !> \details
   !>  This routine is a wrapper for atm_advance_scalars_mono_work and i
   !>  intended to allow pointers to fields to be dereferenced through t
   !>  to the work routine.
   !
   !--------------------------------------------------------------------
   subroutine atm_advance_scalars_mono(field_name, block, tend, state, d
                                       cellStart, cellEnd, edgeStart, ed
                                       cellSolveStart, cellSolveEnd, &
                                       scalar_old, scalar_new, s_max, s_
                                       flux_upwind_tmp, flux_tmp, config

      implicit none

      ! Arguments
      character(len=*), intent(in) :: field_name
      type (block_type), intent(inout), target :: block
      type (mpas_pool_type), intent(in)    :: tend
      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(in)    :: diag
      type (mpas_pool_type), intent(in)    :: mesh
      type (mpas_pool_type), intent(in)    :: halo_scratch
      type (mpas_pool_type), intent(in)    :: configs
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      real (kind=RKIND), dimension(:,:), intent(inout) :: scalar_old, sc
      real (kind=RKIND), dimension(:,:), intent(inout) :: s_max, s_min
      real (kind=RKIND), dimension(:,:), intent(inout) :: wdtn
      real (kind=RKIND), dimension(:,:), intent(inout) :: flux_arr
      real (kind=RKIND), dimension(:,:), intent(inout) :: flux_upwind_tm
      logical, intent(in) :: config_gpu_aware_mpi
      procedure (halo_exchange_routine) :: exchange_halo_group
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(:,:), intent(inout), optional :: rho_

      ! Local variables
      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_tend
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, r
      real (kind=RKIND), dimension(:), pointer :: dvEdge, invAreaCell
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnCell, edge
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:), pointer :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_old, scala

      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge  ! regi

      integer, pointer :: nCells
      integer, pointer :: nEdges
      integer, pointer :: nCellsSolve
      integer, pointer :: num_scalars

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), pointer :: coef_3rd_order

      type (field3DReal), pointer :: scale
      real (kind=RKIND), dimension(:,:,:), pointer :: scale_arr


      call mpas_pool_get_config(configs, 'config_coef_3rd_order', coef_3

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(state, 'num_'//trim(field_name), num_

      call mpas_pool_get_array(diag, 'ruAvg', uhAvg)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)

      call mpas_pool_get_array(tend, trim(field_name)//'_tend', scalar_t

      call mpas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)
      call mpas_pool_get_array(state, trim(field_name), scalars_old, 1)
      call mpas_pool_get_array(state, trim(field_name), scalars_new, 2)

      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'fzm', fnm)
      call mpas_pool_get_array(mesh, 'fzp', fnp)
      call mpas_pool_get_array(mesh, 'rdzw', rdnw)
      call mpas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdg
      call mpas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call mpas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call mpas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)  ! MPAS
      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)  ! MPAS

      call mpas_pool_get_field(halo_scratch, 'scale', scale)
      call mpas_allocate_scratch_field(scale)
      call mpas_pool_get_array(halo_scratch, 'scale', scale_arr)

      call atm_advance_scalars_mono_work(field_name, block, state, nCell
                                   cellStart, cellEnd, edgeStart, edgeEn
                                   cellSolveStart, cellSolveEnd, &
                                   coef_3rd_order, nCellsSolve, uhAvg, w
                                   rho_zz_new, scalars_old, scalars_new,
                                   edgesOnCell, edgesOnCell_sign, nEdges
                                   advCellsForEdge, adv_coefs, adv_coefs
                                   wdtn, scale_arr, flux_arr, flux_upwin
                                   bdyMaskCell, bdyMaskEdge, config_gpu_
                                   exchange_halo_group, advance_density,

      call mpas_deallocate_scratch_field(scale)

   end subroutine atm_advance_scalars_mono


   !--------------------------------------------------------------------
   !  routine atm_advance_scalars_mono_work
   !
   !> \brief Integrate scalar equations - transport plus other tendencie
   !> \date 18 November 2014
   !> \details
   !>  This transport routine is similar to the original atm_advance_sca
   !>  except it also advances (re-integrates) the density.  This re-int
   !>  the scalar transport routine to use a different timestep than the
   !>  and also makes possible a spatial splitting of the scalar transpo
   !>  (and density integration).  The current integration is, however, 
   !>
   !>  WCS 18 November 2014
   !>
   !>
   !>  Input: s - current model state, 
   !>             including tendencies from sources other than resolved 
   !>         grid - grid metadata
   !>
   !>  input scalars in state are uncoupled (i.e. not mulitplied by dens
   !>
   !>  Output: updated uncoupled scalars (scalars in s_new).
   !>  Note: scalar tendencies are also modified by this routine.
   !>
   !>  This routine DOES apply positive definite or monotonic renormaliz
   !>
   !>  The transport scheme is from Skamarock and Gassmann MWR 2011.
   !>
   !>  The positive-definite or monotonic renormalization is from Zalesa
   !>  as used in the RK3 scheme as described in Wang et al MWR 2009
   !
   !--------------------------------------------------------------------
   subroutine atm_advance_scalars_mono_work(field_name, block, state, nC
                                   cellStart, cellEnd, edgeStart, edgeEn
                                   cellSolveStart, cellSolveEnd, &
                                   coef_3rd_order, nCellsSolve, uhAvg, w
                                   rho_zz_new, scalars_old, scalars_new,
                                   edgesOnCell, edgesOnCell_sign, nEdges
                                   advCellsForEdge, adv_coefs, adv_coefs
                                   wdtn, scale_arr, flux_arr, flux_upwin
                                   bdyMaskCell, bdyMaskEdge, config_gpu_
                                   exchange_halo_group, advance_density,

      use mpas_atm_dimensions, only : nVertLevels

      implicit none

      character(len=*), intent(in) :: field_name
      type (block_type), intent(inout), target :: block
      type (mpas_pool_type), intent(inout) :: state
      integer, intent(in)                  :: nCells           ! for all
      integer, intent(in)                  :: nEdges           ! for all
      integer, intent(in)                  :: num_scalars
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      logical, intent(in) :: config_gpu_aware_mpi
      procedure (halo_exchange_routine) :: exchange_halo_group
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(:,:), intent(inout), optional :: rho_

      integer :: ii,jj
      integer, dimension(10) :: ica
      real (kind=RKIND), dimension(10,2) :: swa

      integer :: i, iCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: flux, scalar_weight

      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), in
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: 
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: 
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invAreaCell
      integer, dimension(:,:), intent(in) :: cellsOnEdge, cellsOnCell, e
      integer, dimension(:) :: bdyMaskCell, bdyMaskEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign

      integer, dimension(:,:), intent(in) :: advCellsForEdge
      integer, dimension(:), intent(in) :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_co
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), in
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) 
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) 
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout
      real (kind=RKIND), dimension(nVertLevels,2,nCells+1), intent(inout
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) 
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) 

      integer, parameter :: SCALE_IN = 1, SCALE_OUT = 2

      integer, intent(in) :: nCellsSolve
#ifdef DEBUG_TRANSPORT
      integer :: icellmax, kmax
#endif

      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fnm, fnp,
      integer, dimension(:), intent(in) :: nEdgesOnCell
      real (kind=RKIND), intent(in) :: coef_3rd_order


      real (kind=RKIND), dimension(nVertLevels) :: flux_upwind_arr
      real (kind=RKIND) :: flux3, flux4, flux_upwind
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3
#ifdef DEBUG_TRANSPORT
      real (kind=RKIND) :: scmin,scmax
#endif
      real (kind=RKIND) :: scale_factor

      logical :: local_advance_density

      real (kind=RKIND), parameter :: eps=1.e-20

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      !  for positive-definite or monotonic option, we first update scal
      !  the resolved transport (these should constitute a positive defi
      !  Note, however, that we enforce positive-definiteness in this up
      !  The transport will maintain this positive definite solution and


      !$acc parallel

      !$acc loop gang worker
      do iCell=cellSolveStart,cellSolveEnd

         !$acc loop vector collapse(2)
         do k = 1,nVertLevels
            do iScalar = 1,num_scalars

#ifndef DO_PHYSICS
               scalar_tend(iScalar,k,iCell) = 0.0_RKIND  !  testing purp
#endif
               scalars_old(iScalar,k,iCell) = scalars_old(iScalar,k,iCel
               scalar_tend(iScalar,k,iCell) = 0.0_RKIND
         end do
      end do

      end do

      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      !$acc update self(scalars_old) if (.not. config_gpu_aware_mpi)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

!$OMP BARRIER
!$OMP MASTER
      call exchange_halo_group(block % domain, 'dynamics:'//trim(field_n
!$OMP END MASTER
!$OMP BARRIER

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      !$acc update device(scalars_old) if (.not. config_gpu_aware_mpi)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new va
      !

      if (local_advance_density) then
         if (.not.present(rho_zz_int)) then
            call mpas_log_write('Error: rho_zz_int not supplied to atm_a
         end if

         !$acc parallel

         !  begin with update of density

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = 0.0_RKIND
            end do

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
   
               !$acc loop vector
               do k=1,nVertLevels
                  rho_zz_int(k,iCell) = rho_zz_int(k,iCell) - edgesOnCel
                                                            * uhAvg(k,iE
               end do
               
            end do
         end do

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = rho_zz_old(k,iCell) + dt*(rho_zz_in
            end do
         end do

         !$acc end parallel

!$OMP BARRIER

      end if

      !$acc enter data create(scale_arr)

      do iScalar = 1, num_scalars

         !$acc parallel

         !$acc loop gang worker
         do iCell=cellStart,cellEnd

            !$acc loop vector
            do k=1,nVertLevels
               scalar_old(k,iCell) = scalars_old(iScalar,k,iCell)
               scalar_new(k,iCell) = scalars_new(iScalar,k,iCell)
            end do
         end do

#ifndef MPAS_OPENACC
         do k=1,nVertLevels
            scalar_old(k,nCells+1) = 0.0_RKIND
            scalar_new(k,nCells+1) = 0.0_RKIND
         end do
#endif

         !$acc end parallel

!$OMP BARRIER

#ifdef DEBUG_TRANSPORT
         !$acc update self(scalar_old)

         scmin = scalar_old(1,1)
         scmax = scalar_old(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,scalar_old(k,iCell))
            scmax = max(scmax,scalar_old(k,iCell))
         end do
         end do
         call mpas_log_write(' scmin, scmin old in $r $r', realArgs=(/sc

         !$acc update self(scalar_new)

         scmin = scalar_new(1,1)
         scmax = scalar_new(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,scalar_new(k,iCell))
            scmax = max(scmax,scalar_new(k,iCell))
         end do
         end do
         call mpas_log_write(' scmin, scmin new in ', realArgs=(/scmin,s
#endif

         !$acc parallel

         !
         !  vertical flux divergence, and min and max bounds for flux li
         !
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            ! zero flux at top and bottom
            wdtn(1,iCell) = 0.0_RKIND
            wdtn(nVertLevels+1,iCell) = 0.0_RKIND

            k = 1
            s_max(k,iCell) = max(scalar_old(1,iCell),scalar_old(2,iCell)
            s_min(k,iCell) = min(scalar_old(1,iCell),scalar_old(2,iCell)

            k = 2
            wdtn(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+f
            s_max(k,iCell) = max(scalar_old(k-1,iCell),scalar_old(k,iCel
            s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,iCel
             
            !$acc loop vector
            do k=3,nVertLevels-1
               wdtn(k,iCell) = flux3( scalar_new(k-2,iCell),scalar_new(k
                                      scalar_new(k  ,iCell),scalar_new(k
                                      wwAvg(k,iCell), coef_3rd_order )
               s_max(k,iCell) = max(scalar_old(k-1,iCell),scalar_old(k,i
               s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,i
            end do
 
            k = nVertLevels
            wdtn(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+f
            s_max(k,iCell) = max(scalar_old(k,iCell),scalar_old(k-1,iCel
            s_min(k,iCell) = min(scalar_old(k,iCell),scalar_old(k-1,iCel

            !
            ! pull s_min and s_max from the (horizontal) surrounding cel
            !

            ! speclal treatment of calculations involving hexagonal cell
            ! original code retained in select "default" case
            select case(nEdgesOnCell(iCell))
            case(6)
               !$acc loop vector
               do k=1, nVertLevels
                  s_max(k,iCell) = max(s_max(k,iCell), &
                       scalar_old(k, cellsOnCell(1,iCell)), &
                       scalar_old(k, cellsOnCell(2,iCell)), &
                       scalar_old(k, cellsOnCell(3,iCell)), &
                       scalar_old(k, cellsOnCell(4,iCell)), &
                       scalar_old(k, cellsOnCell(5,iCell)), &
                       scalar_old(k, cellsOnCell(6,iCell)))
                  s_min(k,iCell) = min(s_min(k,iCell), &
                       scalar_old(k, cellsOnCell(1,iCell)), &
                       scalar_old(k, cellsOnCell(2,iCell)), &
                       scalar_old(k, cellsOnCell(3,iCell)), &
                       scalar_old(k, cellsOnCell(4,iCell)), &
                       scalar_old(k, cellsOnCell(5,iCell)), &
                       scalar_old(k, cellsOnCell(6,iCell)))
               end do

            case default
               !$acc loop seq
               do i=1, nEdgesOnCell(iCell)

                  !$acc loop vector
                  do k=1, nVertLevels
                     s_max(k,iCell) = max(s_max(k,iCell),scalar_old(k, c
                     s_min(k,iCell) = min(s_min(k,iCell),scalar_old(k, c
                  end do
               end do
            end select

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel

         !
         !  horizontal flux divergence
         !
         !$acc loop gang worker private(ica, swa)
         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! 
  
               ! special treatment of calculations involving edges betwe
               ! original code retained in select "default" case
               ! be sure to see additional declarations near top of subr
               select case(nAdvCellsForEdge(iEdge))
               case(10)
                  !$acc loop vector
                  do jj=1,10
                     ica(jj)    = advCellsForEdge(jj,iEdge)
                     swa(jj,1)  = adv_coefs(jj,iEdge) + adv_coefs_3rd(jj
                     swa(jj,2)  = adv_coefs(jj,iEdge) - adv_coefs_3rd(jj
                  end do

                  !$acc loop vector
                  do k=1,nVertLevels
                     ii = merge(1, 2, uhAvg(k,iEdge) > 0)
                     flux_arr(k,iEdge) = uhAvg(k,iEdge)*( &
                          swa(1,ii)*scalar_new(k,ica(1)) + swa(2,ii)*sca
                          swa(3,ii)*scalar_new(k,ica(3)) + swa(4,ii)*sca
                          swa(5,ii)*scalar_new(k,ica(5)) + swa(6,ii)*sca
                          swa(7,ii)*scalar_new(k,ica(7)) + swa(8,ii)*sca
                          swa(9,ii)*scalar_new(k,ica(9)) + swa(10,ii)*sc
                  end do

               case default
                  !$acc loop vector
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  end do

                  !$acc loop seq
                  do i=1,nAdvCellsForEdge(iEdge)
                     iCell = advCellsForEdge(i,iEdge)

                     !$acc loop vector
                     do k=1,nVertLevels
                        scalar_weight = uhAvg(k,iEdge)*(adv_coefs(i,iEdg
                        flux_arr(k,iEdge) = flux_arr(k,iEdge) + scalar_w
                     end do
                  end do
               end select

            else

               !$acc loop vector
               do k=1,nVertLevels
                  flux_arr(k,iEdge) = 0.0_RKIND
               end do

            end if

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel

         !
         !  vertical flux divergence for upwind update, we will put upwi
         !

         !$acc loop gang worker private(flux_upwind_arr)
         do iCell=cellSolveStart,cellSolveEnd

            k = 1
            scalar_new(k,iCell) = scalar_old(k,iCell) * rho_zz_old(k,iCe

            !$acc loop vector
            do k = 2, nVertLevels
               scalar_new(k,iCell) = scalar_old(k,iCell)*rho_zz_old(k,iC
               flux_upwind_arr(k) = dt*(max(0.0_RKIND,wwAvg(k,iCell))*sc
            end do

            !$acc loop vector
            do k = 1, nVertLevels-1
               scalar_new(k,iCell) = scalar_new(k,iCell) - flux_upwind_a
            end do

            !$acc loop vector
            do k = 2, nVertLevels
               scalar_new(k  ,iCell) = scalar_new(k  ,iCell) + flux_upwi
               wdtn(k,iCell) = dt*wdtn(k,iCell) - flux_upwind_arr(k)
            end do

            !
            ! scale_arr(SCALE_IN,:,:) and scale_arr(SCALE_OUT:,:) are us
            ! contributions to the update:  first the vertical flux comp
            !

            !$acc loop vector
            do k=1,nVertLevels
               scale_arr(k,SCALE_IN, iCell) = - rdnw(k)*(min(0.0_RKIND,w
               scale_arr(k,SCALE_OUT,iCell) = - rdnw(k)*(max(0.0_RKIND,w
            end do

         end do

         !
         !  horizontal flux divergence for upwind update
         !

         !  upwind flux computation
         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            !$acc loop vector
            do k=1,nVertLevels
               flux_upwind_tmp(k,iEdge) = dvEdge(iEdge) * dt *   &
                      (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell1)
               flux_tmp(k,iEdge) = dt * flux_arr(k,iEdge) - flux_upwind_
            end do

            if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZon
               !$acc loop vector
               do k=1,nVertLevels
                  flux_tmp(k,iEdge) = 0.0_RKIND
                  flux_arr(k,iEdge) = flux_upwind_tmp(k,iEdge)
               end do
            end if

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               !$acc loop vector
               do k=1, nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCel
 
                  scale_arr(k,SCALE_OUT,iCell) = scale_arr(k,SCALE_OUT,i
                                                 - max(0.0_RKIND,edgesOn
                  scale_arr(k,SCALE_IN, iCell) = scale_arr(k,SCALE_IN, i
                                                 - min(0.0_RKIND,edgesOn
               end do

            end do
         end do


         !
         !  next, the limiter
         !

         ! simplification of limiter calculations
         ! worked through algebra and found equivalent form
         ! added benefit that it should address ifort single prec overfl
         if (local_advance_density) then
            !$acc loop gang worker
            do iCell=cellSolveStart,cellSolveEnd

               !$acc loop vector
               do k = 1, nVertLevels
                  scale_factor = (s_max(k,iCell)*rho_zz_int(k,iCell) - s
                       (scale_arr(k,SCALE_IN,iCell)  + eps)
                  scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0

                  scale_factor = (s_min(k,iCell)*rho_zz_int(k,iCell) - s
                       (scale_arr(k,SCALE_OUT,iCell) - eps)
                  scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.
               end do
            end do
         else
            !$acc loop gang worker
            do iCell=cellSolveStart,cellSolveEnd

               !$acc loop vector
               do k = 1, nVertLevels
                  scale_factor = (s_max(k,iCell)*rho_zz_new(k,iCell) - s
                       (scale_arr(k,SCALE_IN,iCell)  + eps)
                  scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0

                  scale_factor = (s_min(k,iCell)*rho_zz_new(k,iCell) - s
                       (scale_arr(k,SCALE_OUT,iCell) - eps)
                  scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.
               end do
            end do
         end if

         !$acc end parallel

         !
         !  communicate scale factors here.
         !  communicate only first halo row in these next two exchanges
         !

         MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]'
         !$acc update self(scale_arr) if (.not. config_gpu_aware_mpi)
         MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

!$OMP BARRIER
!$OMP MASTER
         call exchange_halo_group(block % domain, 'dynamics:scale', conf
!$OMP END MASTER
!$OMP BARRIER

         MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]'
         !$acc update device(scale_arr) if (.not. config_gpu_aware_mpi)
         MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

         !$acc parallel

         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! 

               !$acc loop vector
               do k=1, nVertLevels
                  flux_upwind = dvEdge(iEdge) * dt *   &
                         (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cel
                  flux_arr(k,iEdge) = dt*flux_arr(k,iEdge) - flux_upwind
               end do

               if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelax
                  !$acc loop vector
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  end do
               end if

            end if
         end do

         !
         !  rescale the fluxes
         !

         ! moved assignment to scalar_new from separate loop (see commen
         ! into the following loops. Avoids having to save elements of f
         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then

               !$acc loop vector
               do k = 1, nVertLevels
                  flux = flux_arr(k,iEdge)
                  flux = max(0.0_RKIND,flux) * min(scale_arr(k,SCALE_OUT
                       + min(0.0_RKIND,flux) * min(scale_arr(k,SCALE_IN,
                  flux_arr(k,iEdge) = flux
               end do
            end if
         end do

         !$acc end parallel

         !
         ! rescale the vertical flux
         !

!$OMP BARRIER

         !$acc parallel
 
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k = 2, nVertLevels
               flux = wdtn(k,iCell)
               flux = max(0.0_RKIND,flux) * min(scale_arr(k-1,SCALE_OUT,
                    + min(0.0_RKIND,flux) * min(scale_arr(k  ,SCALE_OUT,
               wdtn(k,iCell) = flux
            end do
         end do

         !
         !  do the scalar update now that we have the fluxes
         !
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCel
               end do
            end do

            if (local_advance_density) then
               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = (scalar_new(k,iCell) + (-rdnw(k)
               end do
            else
               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = (scalar_new(k,iCell) + (-rdnw(k)
               end do
            end if
         end do

         !$acc end parallel

#ifdef DEBUG_TRANSPORT
         !$acc update self(scalar_new)
         !$acc update self(s_max)
         !$acc update self(s_min)

         scmin = scalar_new(1,1)
         scmax = scalar_new(1,1)
         do iCell = 1, nCellsSolve
         do k=1, nVertLevels
            scmax = max(scmax,scalar_new(k,iCell))
            scmin = min(scmin,scalar_new(k,iCell))
            if (s_max(k,iCell) < scalar_new(k,iCell)) then
               call mpas_log_write(' over - k,iCell,s_min,s_max,scalar_n
            end if
            if (s_min(k,iCell) > scalar_new(k,iCell)) then
               call mpas_log_write(' under - k,iCell,s_min,s_max,scalar_
            end if
         end do
         end do
         call mpas_log_write(' scmin, scmax new out $r $r', realArgs=(/s
         call mpas_log_write(' icell_min, k_min ', intArgs=(/icellmax, k
#endif

         ! the update should be positive definite. but roundoff can some
         ! hence the enforcement of PD in the copy back to the model sta
!$OMP BARRIER

         !$acc parallel

         !$acc loop gang worker
         do iCell=cellStart,cellEnd
            if(bdyMaskCell(iCell) <= nSpecZone) then ! regional_MPAS doe
               !$acc loop vector
               do k=1,nVertLevels
                  scalars_new(iScalar,k,iCell) = max(0.0_RKIND,scalar_ne
               end do
            end if
         end do

         !$acc end parallel

      end do !  loop over scalars

      !$acc exit data delete(scale_arr)

   end subroutine atm_advance_scalars_mono_work


   subroutine atm_compute_dyn_tend(tend, tend_physics, state, diag, mesh
                                   cellStart, cellEnd, vertexStart, vert
                                   cellSolveStart, cellSolveEnd, vertexS
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Compute height and normal wind tendencies, as well as diagnostic va
   !
   ! Input: state - current model state
   !        mesh - grid metadata
   !        diag - some grid diagnostics
   !
   ! Output: tend - tendencies: tend_u, tend_w, tend_theta and tend_rho
   !                these are all coupled-variable tendencies.
   !         various other quantities in diag: Smagorinsky eddy viscosit
   !                
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      use mpas_atm_dissipation_models, only : les_model_from_string, les

      implicit none

      !
      ! Dummy arguments
      !
      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), pointer, intent(in) :: tend_physics
      type (mpas_pool_type), intent(in) :: state
      type (mpas_pool_type), intent(in) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      type (mpas_pool_type), pointer, intent(in) :: diag_physics
      type (mpas_pool_type), intent(in) :: configs
      integer, intent(in) :: nVertLevels              ! for allocating s
      integer, intent(in) :: rk_step, dynamics_substep
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt

      !
      ! Local variables
      !
      integer, pointer :: nCells, nEdges, nVertices, nCellsSolve, nEdges
      integer, pointer :: moist_start, moist_end, num_scalars

      real (kind=RKIND), dimension(:), pointer ::  fEdge, dvEdge, dcEdge
                                                   meshScalingDel2, mesh
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge, zgrid
                                                    divergence, vorticit
                                                    rt_diabatic_tend, te
                                                    h_divergence, bn2, e

      real (kind=RKIND), dimension(:,:), pointer :: eddy_visc_horz, eddy

      real (kind=RKIND), dimension(:,:), pointer :: theta_m_save

      real (kind=RKIND), dimension(:,:), pointer :: exner

      real (kind=RKIND), dimension(:,:), pointer :: rr_save

      real (kind=RKIND), dimension(:,:), pointer :: rthdynten

      real (kind=RKIND), dimension(:,:,:), pointer :: scalars, tend_scal

      real (kind=RKIND), dimension(:,:), pointer :: tend_u_euler, tend_w

      real (kind=RKIND), dimension(:,:,:), pointer :: deriv_two
      integer, dimension(:,:), pointer :: cellsOnEdge, verticesOnEdge, e
      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge
      real (kind=RKIND), dimension(:), pointer :: latCell, latEdge, angl

      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:), pointer :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs

      real (kind=RKIND), dimension(:), pointer :: rdzu, rdzw, fzm, fzp, 
      real (kind=RKIND), dimension(:,:), pointer :: t_init 
      real (kind=RKIND), dimension(:), pointer:: ustm, hfx, qfx

      real (kind=RKIND), pointer :: cf1, cf2, cf3

      real (kind=RKIND), pointer :: r_earth
      real (kind=RKIND), dimension(:,:), pointer :: ur_cell, vr_cell

      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c2,
      real (kind=RKIND), dimension(:,:), pointer :: deformation_coef_c, 
      real (kind=RKIND), dimension(:,:), pointer :: prandtl_3d_inv


      real(kind=RKIND), dimension(:,:), pointer :: tend_w_pgf, tend_w_bu

      real (kind=RKIND), pointer :: coef_3rd_order, c_s
      logical, pointer :: config_mix_full
      logical, pointer :: config_mix_scalars
      character (len=StrKIND), pointer :: config_horiz_mixing
      character (len=StrKIND), pointer :: config_les_model
      character (len=StrKIND), pointer :: config_les_surface
      integer :: les_model_opt, les_surface_opt
      real (kind=RKIND), pointer :: config_surface_heat_flux
      real (kind=RKIND), pointer :: config_surface_moisture_flux
      real (kind=RKIND), pointer :: config_surface_drag_coefficient
      real (kind=RKIND), pointer :: config_del4u_div_factor
      real (kind=RKIND), pointer :: config_h_theta_eddy_visc4
      real (kind=RKIND), pointer :: config_h_mom_eddy_visc4
      real (kind=RKIND), pointer :: config_visc4_2dsmag
      real (kind=RKIND), pointer :: config_len_disp
      real (kind=RKIND), pointer :: config_h_mom_eddy_visc2, config_v_mo
      real (kind=RKIND), pointer :: config_h_theta_eddy_visc2, config_v_

      real (kind=RKIND), pointer :: config_mpas_cam_coef
      logical, pointer :: config_rayleigh_damp_u
      real (kind=RKIND), pointer :: config_rayleigh_damp_u_timescale_day
      integer, pointer :: config_number_rayleigh_damp_u_levels, config_n
      integer, pointer :: index_qv, index_qc, index_tke

      logical :: inactive_rthdynten
      logical :: nopbl


      call mpas_pool_get_config(mesh, 'sphere_radius', r_earth)
      call mpas_pool_get_config(configs, 'config_coef_3rd_order', coef_3
      call mpas_pool_get_config(configs, 'config_mix_full', config_mix_f
      call mpas_pool_get_config(configs, 'config_mix_scalars', config_mi
      call mpas_pool_get_config(configs, 'config_horiz_mixing', config_h
      call mpas_pool_get_config(configs, 'config_les_model', config_les_
      call mpas_pool_get_config(configs, 'config_les_surface', config_le
      call mpas_pool_get_config(configs, 'config_surface_heat_flux', con
      call mpas_pool_get_config(configs, 'config_surface_moisture_flux',
      call mpas_pool_get_config(configs, 'config_surface_drag_coefficien
      call mpas_pool_get_config(configs, 'config_del4u_div_factor', conf
      call mpas_pool_get_config(configs, 'config_h_theta_eddy_visc4', co
      call mpas_pool_get_config(configs, 'config_h_mom_eddy_visc4', conf
      call mpas_pool_get_config(configs, 'config_h_theta_eddy_visc2', co
      call mpas_pool_get_config(configs, 'config_h_mom_eddy_visc2', conf
      call mpas_pool_get_config(configs, 'config_v_theta_eddy_visc2', co
      call mpas_pool_get_config(configs, 'config_v_mom_eddy_visc2', conf
      call mpas_pool_get_config(configs, 'config_visc4_2dsmag', config_v
      call mpas_pool_get_config(configs, 'config_len_disp', config_len_d
      call mpas_pool_get_config(configs, 'config_smagorinsky_coef', c_s)
      call mpas_pool_get_config(configs, 'config_mpas_cam_coef', config_
      call mpas_pool_get_config(configs, 'config_rayleigh_damp_u', confi
      call mpas_pool_get_config(configs, 'config_rayleigh_damp_u_timesca
      call mpas_pool_get_config(configs, 'config_number_rayleigh_damp_u_
      call mpas_pool_get_config(configs, 'config_number_cam_damping_leve

      call mpas_pool_get_array(state, 'rho_zz', rho_zz, 2)
      call mpas_pool_get_array(state, 'u', u, 2)
      call mpas_pool_get_array(state, 'w', w, 2)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
      call mpas_pool_get_array(state, 'theta_m', theta_m_save, 1)
      call mpas_pool_get_array(state, 'scalars', scalars, 2)

      call mpas_pool_get_array(diag, 'uReconstructZonal', ur_cell)
      call mpas_pool_get_array(diag, 'uReconstructMeridional', vr_cell)
      call mpas_pool_get_array(diag, 'rho_edge', rho_edge)
      call mpas_pool_get_array(diag, 'rho_base', rb)
      call mpas_pool_get_array(diag, 'rho_p', rr)
      call mpas_pool_get_array(diag, 'rho_p_save', rr_save)
      call mpas_pool_get_array(diag, 'v', v)
      call mpas_pool_get_array(diag, 'eddy_visc_horz', eddy_visc_horz)
      call mpas_pool_get_array(diag, 'eddy_visc_vert', eddy_visc_vert)
      call mpas_pool_get_array(diag, 'bn2', bn2)
      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      call mpas_pool_get_array(diag, 'divergence', divergence)
      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      call mpas_pool_get_array(diag, 'ke', ke)
      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      call mpas_pool_get_array(diag, 'pressure_p', pp)
      call mpas_pool_get_array(diag, 'pressure_base', pressure_b)
      call mpas_pool_get_array(diag, 'h_divergence', h_divergence)
      call mpas_pool_get_array(diag, 'exner', exner)
      call mpas_pool_get_array(diag, 'prandtl_3d_inv', prandtl_3d_inv)


      call mpas_pool_get_array(tend_physics, 'rthdynten', rthdynten)

      nullify(ustm)
      nullify(hfx)
      nullify(qfx)

#ifdef DO_PHYSICS
      call mpas_pool_get_array(diag_physics,'ustm',ustm)
      call mpas_pool_get_array(diag_physics,'hfx',hfx)
      call mpas_pool_get_array(diag_physics,'qfx',qfx)
#endif

      nopbl = .false.
      if (.not. associated(ustm) &
          .or. .not. associated(hfx) &
          .or. .not. associated(qfx)) then

          allocate(ustm(1))
          allocate(hfx(1))
          allocate(qfx(1))
          nopbl = .true.
      end if

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call mpas_pool_get_array(mesh, 'fEdge', fEdge)
      call mpas_pool_get_array(mesh, 'deriv_two', deriv_two)
      call mpas_pool_get_array(mesh, 'zz', zz)
      call mpas_pool_get_array(mesh, 'zxu', zxu)
      call mpas_pool_get_array(mesh, 'latCell', latCell)
      call mpas_pool_get_array(mesh, 'latEdge', latEdge)
      call mpas_pool_get_array(mesh, 'angleEdge', angleEdge)
      call mpas_pool_get_array(mesh, 'deformation_coef_c2', deformation_
      call mpas_pool_get_array(mesh, 'deformation_coef_s2', deformation_
      call mpas_pool_get_array(mesh, 'deformation_coef_cs', deformation_
      call mpas_pool_get_array(mesh, 'deformation_coef_c', deformation_c
      call mpas_pool_get_array(mesh, 'deformation_coef_s', deformation_c
      call mpas_pool_get_array(mesh, 'meshScalingDel2', meshScalingDel2)
      call mpas_pool_get_array(mesh, 'meshScalingDel4', meshScalingDel4)
      call mpas_pool_get_array(mesh, 'u_init', u_init)
      call mpas_pool_get_array(mesh, 'v_init', v_init)
      call mpas_pool_get_array(mesh, 't_init', t_init)
      call mpas_pool_get_array(mesh, 'qv_init', qv_init)

      call mpas_pool_get_array(mesh, 'rdzu', rdzu)
      call mpas_pool_get_array(mesh, 'rdzw', rdzw)
      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'zgrid', zgrid)

      call mpas_pool_get_array(tend, 'u', tend_u)
      call mpas_pool_get_array(tend, 'theta_m', tend_theta)
      call mpas_pool_get_array(tend, 'w', tend_w)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      call mpas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_ten
      call mpas_pool_get_array(tend, 'u_euler', tend_u_euler)
      call mpas_pool_get_array(tend, 'theta_euler', tend_theta_euler)
      call mpas_pool_get_array(tend, 'w_euler', tend_w_euler)
      call mpas_pool_get_array(tend, 'w_pgf', tend_w_pgf)
      call mpas_pool_get_array(tend, 'w_buoy', tend_w_buoy)
      call mpas_pool_get_array(tend, 'scalars_tend', tend_scalars)


      call mpas_pool_get_array(diag, 'cqw', cqw)
      call mpas_pool_get_array(diag, 'cqu', cqu)

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nVertices', nVertices)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree)
      call mpas_pool_get_dimension(mesh, 'maxEdges', maxEdges)
      call mpas_pool_get_dimension(mesh, 'maxEdges2', maxEdges2)

      call mpas_pool_get_dimension(state, 'num_scalars', num_scalars)
      call mpas_pool_get_dimension(state, 'moist_start', moist_start)
      call mpas_pool_get_dimension(state, 'moist_end', moist_end)
      call mpas_pool_get_dimension(state, 'index_qv', index_qv)
      call mpas_pool_get_dimension(state, 'index_qc', index_qc)
      call mpas_pool_get_dimension(state, 'index_tke', index_tke)

      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdg
      call mpas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call mpas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call mpas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call mpas_pool_get_array(mesh, 'cf1', cf1)
      call mpas_pool_get_array(mesh, 'cf2', cf2)
      call mpas_pool_get_array(mesh, 'cf3', cf3)

      les_model_opt = les_model_from_string(config_les_model)
      les_surface_opt = les_surface_from_string(config_les_surface)

      call atm_compute_dyn_tend_work(nCells, nEdges, nVertices, nVertLev
         nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, nu
         tend_scalars, &
         fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAr
         weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
         divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
         rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, press
         h_divergence, bn2, eddy_visc_horz, eddy_visc_vert, index_tke, &
         edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
         theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_eul
         cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnC
         latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, n
         rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, 
         deformation_coef_c2,deformation_coef_s2,deformation_coef_cs,def
         tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, 
         les_surface_opt, prandtl_3d_inv, config_del4u_div_factor, &
         config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_thet
         config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc
         config_mpas_cam_coef, &
         config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, 
         config_number_rayleigh_damp_u_levels, config_number_cam_damping
         config_surface_heat_flux, config_surface_moisture_flux, config_
         rthdynten, ustm, hfx, qfx, &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd,
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd,

         if (nopbl) then
             deallocate(ustm)
             deallocate(hfx)
             deallocate(qfx)
         end if

   end subroutine atm_compute_dyn_tend


   subroutine atm_compute_dyn_tend_work(nCells, nEdges, nVertices, nVert
      nCellsSolve, nEdgesSolve, vertexDegree, maxEdges_dummy, maxEdges2_
      tend_scalars, &
      fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaT
      weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
      divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
      rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure
      h_divergence, bn2, eddy_visc_horz, eddy_visc_vert, index_tke, &
      edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
      theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_euler,
      cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell
      latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, nAdv
      rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, ur_
      deformation_coef_c2,deformation_coef_s2,deformation_coef_cs,deform
      tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, con
      les_surface_opt, prandtl_3d_inv, config_del4u_div_factor, &
      config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_e
      config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2
      config_mpas_cam_coef, &
      config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, &
      config_number_rayleigh_damp_u_levels, config_number_cam_damping_le
      config_surface_heat_flux, config_surface_moisture_flux, config_sur
      rthdynten, ustm, hfx, qfx, &
      cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, ed


      use mpas_atm_dimensions
      use mpas_atm_dissipation_models, only : LES_MODEL_NONE


      implicit none


      !
      ! Dummy arguments
      !
      integer :: nCells, nEdges, nVertices, nVertLevels_dummy, nCellsSol
                 maxEdges_dummy, maxEdges2_dummy, num_scalars_dummy, ind

      real (kind=RKIND), dimension(nEdges+1) :: fEdge
      real (kind=RKIND), dimension(nEdges+1) :: dvEdge
      real (kind=RKIND), dimension(nEdges+1) :: dcEdge
      real (kind=RKIND), dimension(nEdges+1) :: invDcEdge
      real (kind=RKIND), dimension(nEdges+1) :: invDvEdge
      real (kind=RKIND), dimension(nCells+1) :: invAreaCell
      real (kind=RKIND), dimension(nVertices+1) :: invAreaTriangle
      real (kind=RKIND), dimension(nEdges+1) :: meshScalingDel2
      real (kind=RKIND), dimension(nEdges+1) :: meshScalingDel4
      real (kind=RKIND), dimension(maxEdges2,nEdges+1) :: weightsOnEdge
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: zgrid
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: rho_edge
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_zz
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: u
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: v
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: tend_u
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: divergence
      real (kind=RKIND), dimension(nVertLevels,nVertices+1) :: vorticity
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: ke
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: pv_edge
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: theta_m
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: tend_rho
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rt_diabatic_
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: tend_theta
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: tend_w
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: w
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cqw
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rr
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pressure_b
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: zxu
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: cqu
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: h_divergence
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: eddy_visc_ho
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: eddy_visc_ve
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: bn2
      real (kind=RKIND), dimension(:) :: ustm, hfx, qfx
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: prandtl_3d_i
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sig
      real (kind=RKIND), dimension(vertexDegree,nVertices+1) :: edgesOnV
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_save
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_save

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: theta_m_save
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: exner
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rr_save
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1) :: 
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1) :: 
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: tend_u_euler
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: tend_w_eul
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: tend_theta_e
      real (kind=RKIND), dimension(15,2,nEdges+1) :: deriv_two
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(2,nEdges+1) :: verticesOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      integer, dimension(maxEdges2,nEdges+1) :: edgesOnEdge
      integer, dimension(maxEdges,nCells+1) :: cellsOnCell
      integer, dimension(vertexDegree,nVertices+1) :: edgesOnVertex
      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(nEdges+1) :: nEdgesOnEdge
      real (kind=RKIND), dimension(nCells+1) :: latCell
      real (kind=RKIND), dimension(nEdges+1) :: latEdge
      real (kind=RKIND), dimension(nEdges+1) :: angleEdge
      real (kind=RKIND), dimension(nVertLevels) :: u_init, v_init

      integer, dimension(15,nEdges+1) :: advCellsForEdge
      integer, dimension(nEdges+1) :: nAdvCellsForEdge
      real (kind=RKIND), dimension(15,nEdges+1) :: adv_coefs
      real (kind=RKIND), dimension(15,nEdges+1) :: adv_coefs_3rd

      real (kind=RKIND), dimension(nVertLevels) :: rdzu
      real (kind=RKIND), dimension(nVertLevels) :: rdzw
      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels) :: qv_init
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: t_init 

      real (kind=RKIND) :: cf1, cf2, cf3
      real (kind=RKIND) :: prandtl_inv, r_areaCell, rgas_cprcv

      real (kind=RKIND) :: r_earth
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: ur_cell
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: vr_cell

      real (kind=RKIND), dimension(maxEdges,nCells+1) :: deformation_coe
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: deformation_coe

      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: tend_w_pgf
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: tend_w_buo

      real (kind=RKIND) :: coef_3rd_order, c_s
      logical :: config_mix_full, config_mix_scalars
      character (len=StrKIND) :: config_horiz_mixing
      integer, intent(in) :: les_model_opt
      integer, intent(in) :: les_surface_opt
      real (kind=RKIND) :: config_surface_heat_flux
      real (kind=RKIND) :: config_surface_moisture_flux
      real (kind=RKIND) :: config_surface_drag_coefficient
      real (kind=RKIND) :: config_del4u_div_factor
      real (kind=RKIND) :: config_h_theta_eddy_visc4
      real (kind=RKIND) :: config_h_mom_eddy_visc4
      real (kind=RKIND) :: config_visc4_2dsmag
      real (kind=RKIND) :: config_len_disp
      real (kind=RKIND) :: config_h_mom_eddy_visc2, config_v_mom_eddy_vi

      integer, intent(in) :: rk_step, dynamics_substep
      real (kind=RKIND), intent(in) :: dt

      real (kind=RKIND) :: config_mpas_cam_coef

      logical, intent(in) :: config_rayleigh_damp_u
      real (kind=RKIND), intent(in) :: config_rayleigh_damp_u_timescale_
      integer, intent(in) :: config_number_rayleigh_damp_u_levels, confi

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rthdynten

      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt


      !
      ! Local variables
      !
      integer :: iEdge, iCell, iVertex, k, cell1, cell2, vertex1, vertex

      !real (kind=RKIND), parameter :: c_s = 0.125
      real (kind=RKIND), dimension( nVertLevels+1 ) :: d_diag, d_off_dia
      real (kind=RKIND), dimension( nVertLevels + 1 ) :: wduz, wdwz, wdt
      real (kind=RKIND), dimension( nVertLevels ) :: ru_edge_w, q, u_mix

!      real (kind=RKIND), dimension( nVertLevels+1 ) :: d_11, d_22, d_12
!      real (kind=RKIND), dimension( nVertLevels+1 ) :: dudx, dudy, dvdx

      real (kind=RKIND) :: theta_turb_flux, w_turb_flux, r
      real (kind=RKIND) :: scalar_weight
      real (kind=RKIND) :: inv_r_earth

      real (kind=RKIND) :: invDt, flux, workpv
      real (kind=RKIND) :: edge_sign, pr_scale, r_dc, r_dv, u_mix_scale
      real (kind=RKIND) :: h_mom_eddy_visc4, v_mom_eddy_visc2
      real (kind=RKIND) :: h_theta_eddy_visc4, v_theta_eddy_visc2
      real (kind=RKIND) :: u_diffusion

      real (kind=RKIND) :: kdiffu, z1, z2, z3, z4, zm, z0, zp, rayleigh_

      real (kind=RKIND), dimension( nVertLevels ) :: rayleigh_damp_coef

      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3

      logical, parameter :: perturbation_coriolis = .true.
      real (kind=RKIND) :: reference_u

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
                ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0


      MPAS_ACC_TIMER_START('atm_compute_dyn_tend_work [ACC_data_xfer]')
      if (les_model_opt /= LES_MODEL_NONE) then
         !$acc enter data copyin(bn2)
      end if
      !$acc enter data copyin(ustm, hfx, qfx)
      !$acc enter data create(rayleigh_damp_coef)
      !$acc enter data create(eddy_visc_horz)
      !$acc enter data create(eddy_visc_vert)
      !$acc enter data create(prandtl_3d_inv)
      MPAS_ACC_TIMER_STOP('atm_compute_dyn_tend_work [ACC_data_xfer]')

      prandtl_inv = 1.0_RKIND / prandtl
      invDt = 1.0_RKIND / dt
      inv_r_earth = 1.0_RKIND / r_earth

      v_mom_eddy_visc2   = config_v_mom_eddy_visc2
      v_theta_eddy_visc2 = config_v_theta_eddy_visc2

      if (rk_step == 1) then

         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge = edgeStart, edgeEnd
            !$acc loop vector
            do k = 1, nVertLevels
               tend_u_euler(k,iEdge) = 0.0_RKIND
            end do
         end do
         !$acc end parallel

         ! Smagorinsky eddy viscosity, based on horizontal deformation (
         ! The integration coefficients were precomputed and stored in d

         if(les_model_opt == LES_MODEL_NONE) then

            if(config_horiz_mixing == "2d_smagorinsky") then

               call smagorinsky_2d( eddy_visc_horz, u, v, c_s, config_le
                                    deformation_coef_c2, deformation_coe
                                    invDt, h_mom_eddy_visc4, config_visc
                                    cellStart, cellEnd, nEdgesOnCell, ed
                                    nCells, nEdges                      

            else if(config_horiz_mixing == "2d_fixed") then

               !$acc parallel default(present)
               !$acc loop gang worker
               do iCell = cellStart, cellEnd
                  !$acc loop vector
                  do k = 1, nVertLevels
                      eddy_visc_horz(k,iCell) = config_h_theta_eddy_visc
                  end do
               end do
               !$acc end parallel

               h_mom_eddy_visc4 = config_h_mom_eddy_visc4
               h_theta_eddy_visc4 = config_h_theta_eddy_visc4

            end if

         else if (les_model_opt /= LES_MODEL_NONE) then

            ! call mpas_log_write(' BV call, index qv, qc, tke $i $i $i 

            call calculate_n2( bn2, theta_m, exner, pressure_b, pp, zgri
                               cellStart, cellEnd, nCells)
      
            call les_models( les_model_opt, les_surface_opt, dynamics_su
                             u, v, ur_cell, vr_cell,                    
                             w, c_s, bn2, zgrid, config_len_disp,       
                             deformation_coef_c2, deformation_coef_s2, d
                             deformation_coef_c, deformation_coef_s, pra
                             invDt, h_mom_eddy_visc4, config_visc4_2dsma
                             scalars, tend_scalars, index_tke, rho_zz, m
                             cellStart, cellEnd, nEdgesOnCell, edgesOnCe
                             nCells, nEdges, nVertLevels, maxEdges, num_

         end if

         if (config_mpas_cam_coef > 0.0) then

            !$acc parallel default(present)
            !$acc loop gang worker
            do iCell = cellStart,cellEnd
               !
               ! 2nd-order filter for top absorbing layer similar to tha
               ! From MPAS-CAM V4.0 code, with addition to config-specif
               !
               !$acc loop vector
               do k = nVertLevels-config_number_cam_damping_levels + 1, 
                  visc2cam = 4.0*2.0833*config_len_disp*config_mpas_cam_
                  visc2cam = visc2cam*(1.0-real(nVertLevels-k)/real(conf
                  eddy_visc_horz(k,iCell) = max(eddy_visc_horz(k,iCell),
               end do
            end do
            !$acc end parallel

         end if
            
      end if

      ! tendency for density.
      ! accumulate horizontal mass-flux

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell=cellStart,cellEnd

         !$acc loop vector
         do k=1,nVertLevels
            h_divergence(k,iCell) = 0.0_RKIND
         end do

         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               h_divergence(k,iCell) = h_divergence(k,iCell) + edge_sign
            end do
         end do
      end do
      !$acc end parallel

      ! compute horiontal mass-flux divergence, add vertical mass flux d

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellStart,cellEnd
         r = invAreaCell(iCell)
         !$acc loop vector
         do k = 1,nVertLevels
            h_divergence(k,iCell) = h_divergence(k,iCell) * r
         end do
      end do
      !$acc end parallel

      !
      ! dp / dz and tend_rho
      !
      ! only needed on first rk_step with pert variables defined a pert 
      !
      if(rk_step == 1) then

        rgas_cprcv = rgas*cp/cv

        !$acc parallel default(present)
        !$acc loop gang worker
        do iCell = cellStart,cellEnd

!DIR$ IVDEP
          !$acc loop vector
          do k = 1,nVertLevels
            tend_rho(k,iCell) = -h_divergence(k,iCell)-rdzw(k)*(rw(k+1,i
            dpdz(k,iCell) = -gravity*(rb(k,iCell)*(qtot(k,iCell)) + rr_s
          end do
        end do
        !$acc end parallel

      end if

!$OMP BARRIER

      !
      ! Compute u (normal) velocity tendency for each edge (cell face)
      !

      !$acc parallel default(present)
      !$acc loop gang worker private(wduz, q)
      do iEdge=edgeSolveStart,edgeSolveEnd

         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         ! horizontal pressure gradient 

         if(rk_step == 1) then
!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               tend_u_euler(k,iEdge) =  - cqu(k,iEdge)*( (pp(k,cell2)-pp
                                              -0.5*zxu(k,iEdge)*(dpdz(k,
            end do

         end if

         ! vertical transport of u

         wduz(1) = 0.

         k = 2
         wduz(k) =  0.5*( rw(k,cell1)+rw(k,cell2))*(fzm(k)*u(k,iEdge)+fz
         !$acc loop vector
         do k=3,nVertLevels-1
            wduz(k) = flux3( u(k-2,iEdge),u(k-1,iEdge),u(k,iEdge),u(k+1,
         end do
         k = nVertLevels
         wduz(k) =  0.5*( rw(k,cell1)+rw(k,cell2))*(fzm(k)*u(k,iEdge)+fz

         wduz(nVertLevels+1) = 0.

!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            tend_u(k,iEdge) = - rdzw(k)*(wduz(k+1)-wduz(k)) !  first use
         end do

         ! Next, nonlinear Coriolis term (q) following Ringler et al JCP

         !$acc loop vector
         do k=1,nVertLevels
            q(k) = 0.0_RKIND
         end do

         !$acc loop seq
         do j = 1,nEdgesOnEdge(iEdge)
            eoe = edgesOnEdge(j,iEdge)

            !$acc loop vector
            do k=1,nVertLevels
               workpv = 0.5 * (pv_edge(k,iEdge) + pv_edge(k,eoe))
!  the original definition of pv_edge had a factor of 1/density.  We hav
!  given that it was not integral to any conservation property of the sy
               q(k) = q(k) + weightsOnEdge(j,iEdge) * u(k,eoe) * workpv
            end do
         end do

         if (perturbation_coriolis) then  !  this is correct only for co
            !$acc loop seq
            do j = 1,nEdgesOnEdge(iEdge)
               eoe = edgesOnEdge(j,iEdge)

               !$acc loop vector
               do k=1,nVertLevels
                  reference_u = u_init(k) * cos(angleEdge(eoe)) -  v_ini
                  q(k) = q(k) - weightsOnEdge(j,iEdge) * reference_u * f
!                 q(k) = q(k) - weightsOnEdge(j,iEdge) * reference_u * 0
               end do
            end do
         end if

!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels

            ! horizontal ke gradient and vorticity terms in the vector i
            ! of the horizontal momentum equation
            tend_u(k,iEdge) = tend_u(k,iEdge) + rho_edge(k,iEdge)* (q(k)
                                                                 * invDc
                                             - u(k,iEdge)*0.5*(h_diverge
#ifdef CURVATURE
            ! curvature terms for the sphere
            tend_u(k,iEdge) = tend_u(k,iEdge) &
                             - 2.*omega*cos(angleEdge(iEdge))*cos(latEdg
                               *rho_edge(k,iEdge)*.25*(w(k,cell1)+w(k+1,
                             - u(k,iEdge)*.25*(w(k+1,cell1)+w(k,cell1)+w
                               *rho_edge(k,iEdge) * inv_r_earth
#endif
         end do

      end do
      !$acc end parallel

      !
      !  horizontal mixing for u
      !  mixing terms are integrated using forward-Euler, so this tenden
      !  first Runge-Kutta substep and saved for use in later RK substep
      !

      if (rk_step == 1) then

!$OMP BARRIER

         call  u_dissipation_3d( edgeStart, edgeEnd, edgeSolveStart, edg
                                 cellStart, cellEnd, nCells, nEdges, nVe
                                 cellsOnEdge, verticesOnEdge, edgesOnCel
                                 nEdgesOnCell, edgesOnCell_sign, edgesOn
                                 invAreaCell, invAreaTriangle, invDvEdge
                                 angleEdge, dcEdge, dvEdge, meshScalingD
                                 config_mix_full, h_mom_eddy_visc4, v_mo
                                 config_del4u_div_factor, zgrid,        
                                 eddy_visc_horz, eddy_visc_vert, zz, rdz
                                 fzm, fzp, les_model_opt, les_surface_op
                                 config_surface_drag_coefficient,       
                                 delsq_u, delsq_vorticity, delsq_diverge
                                 u, v, divergence, vorticity, rho_edge, 


      end if ! (rk_step 1 test for computing mixing terms)

!$OMP BARRIER

!  add in mixing and physics tendency for u

!  Rayleigh damping on u
      if (config_rayleigh_damp_u) then

         !$acc parallel default(present)
         rayleigh_coef_inverse = 1.0 / ( real(config_number_rayleigh_dam
                                         * (config_rayleigh_damp_u_times

         !$acc loop gang vector
         do k=nVertLevels-config_number_rayleigh_damp_u_levels+1,nVertLe
            rayleigh_damp_coef(k) = real(k - (nVertLevels-config_number_
         end do
         !$acc end parallel

         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge=edgeSolveStart,edgeSolveEnd
!DIR$ IVDEP
            !$acc loop vector
            do k=nVertlevels-config_number_rayleigh_damp_u_levels+1,nVer
               tend_u(k,iEdge) = tend_u(k,iEdge) - rho_edge(k,iEdge)*u(k
            end do
         end do
         !$acc end parallel

      end if

      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge=edgeSolveStart,edgeSolveEnd
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
!            tend_u(k,iEdge) = tend_u(k,iEdge) + tend_u_euler(k,iEdge)
            tend_u(k,iEdge) = tend_u(k,iEdge) + tend_u_euler(k,iEdge) + 
         end do
      end do
      !$acc end parallel


!----------- rhs for w

      !
      !  horizontal advection for w
      !

      !$acc parallel default(present)
      !$acc loop gang worker private(ru_edge_w, flux_arr)
      do iCell=cellSolveStart,cellSolveEnd    ! Technically updating few

         !$acc loop vector
         do k=1,nVertLevels+1
            tend_w(k,iCell) = 0.0_RKIND
         end do

         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)

            iEdge = edgesOnCell(i,iCell)
            edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * 0.5

            !$acc loop vector
            do k=2,nVertLevels
               ru_edge_w(k) = fzm(k)*ru(k,iEdge) + fzp(k)*ru(k-1,iEdge)
            end do

            !$acc loop vector
            do k=1,nVertLevels
               flux_arr(k) = 0.0_RKIND
            end do

            ! flux_arr stores the value of w at the cell edge used in th

            !$acc loop seq
            do j=1,nAdvCellsForEdge(iEdge)
               iAdvCell = advCellsForEdge(j,iEdge)

               !$acc loop vector
               do k=2,nVertLevels
                  scalar_weight = adv_coefs(j,iEdge) + sign(1.0_RKIND,ru
                  flux_arr(k) = flux_arr(k) + scalar_weight * w(k,iAdvCe
               end do
            end do

!DIR$ IVDEP
            !$acc loop vector
            do k=2,nVertLevels
               tend_w(k,iCell) = tend_w(k,iCell) - edgesOnCell_sign(i,iC
            end do

         end do
      end do
      !$acc end parallel

#ifdef CURVATURE
      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd
!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            tend_w(k,iCell) = tend_w(k,iCell) + (rho_zz(k,iCell)*fzm(k)+
                                      ( (fzm(k)*ur_cell(k,iCell)+fzp(k)*
                                       +(fzm(k)*vr_cell(k,iCell)+fzp(k)*
                                + 2.*omega*cos(latCell(iCell))          
                                       *(fzm(k)*ur_cell(k,iCell)+fzp(k)*
                                       *(rho_zz(k,iCell)*fzm(k)+rho_zz(k

         end do
      end do
      !$acc end parallel

#endif

      !
      !  horizontal mixing for w - we could combine this with advection 
      !  but here we can also code in hyperdiffusion if we wish (2nd ord
      !

      if (rk_step == 1) then

         call  w_dissipation_3d( cellStart, cellEnd, cellSolveStart, cel
                                 nCells, nEdges,                        
                                 nEdgesOnCell, edgesOnCell, cellsOnEdge,
                                 invAreaCell, invDcEdge, dvEdge,        
                                 meshScalingDel2, meshScalingDel4,      
                                 rdzw, rdzu,                            
                                 v_mom_eddy_visc2, h_mom_eddy_visc4,    
                                 delsq_w,                               
                                 w, rho_edge, rho_zz, divergence, zz,   
                                 eddy_visc_horz, eddy_visc_vert,        
                                 les_model_opt, les_surface_opt,        
                                 tend_w_euler                           

      end if ! mixing for w computed in first rk_step

! Note for OpenMP parallelization: We could avoid allocating the delsq_w
!   array, and just use the delsq_theta array as was previously done; ho
!   particularly when oversubscribing cores with threads, there is the r
!   some threads may reach code further below that re-uses the delsq_the
!   in which case we would need a barrier somewhere between here and tha
!   below to ensure correct behavior.

      !
      !  vertical advection, pressure gradient and buoyancy for w
      !

      !$acc parallel default(present)
      !$acc loop gang worker private(wdwz)
      do iCell=cellSolveStart,cellSolveEnd

         wdwz(1) = 0.0

         k = 2
         wdwz(k) =  0.25*(rw(k,icell)+rw(k-1,iCell))*(w(k,iCell)+w(k-1,i

         !$acc loop vector
         do k=3,nVertLevels-1
            wdwz(k) = flux3( w(k-2,iCell),w(k-1,iCell),w(k,iCell),w(k+1,
         end do

         k = nVertLevels
         wdwz(k) =  0.25*(rw(k,icell)+rw(k-1,iCell))*(w(k,iCell)+w(k-1,i

         wdwz(nVertLevels+1) = 0.0

      !  Note: next we are also dividing through by the cell area after 

!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            tend_w(k,iCell) = tend_w(k,iCell) * invAreaCell(iCell) -rdzu
         end do

         if(rk_step == 1) then
!DIR$ IVDEP
            !$acc loop vector
            do k=2,nVertLevels
              tend_w_euler(k,iCell) = tend_w_euler(k,iCell) - cqw(k,iCel
                                           rdzu(k)*(pp(k,iCell)-pp(k-1,i
                                         - (fzm(k)*dpdz(k,iCell) + fzp(k
            end do
          end if

      end do
      !$acc end parallel

      ! add in mixing terms for w

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart,cellSolveEnd
!DIR$ IVDEP
         !$acc loop vector
         do k=2,nVertLevels
            tend_w(k,iCell) = tend_w(k,iCell) + tend_w_euler(k,iCell)
         end do
      end do
      !$acc end parallel

!----------- rhs for theta

      !
      !  horizontal advection for theta
      !

      !$acc parallel default(present)
      !$acc loop gang worker private(flux_arr)
      do iCell=cellSolveStart,cellSolveEnd    ! Technically updating few

         !$acc loop vector
         do k=1,nVertLevels
            tend_theta(k,iCell) = 0.0_RKIND
         end do

         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)

            !$acc loop vector
            do k=1,nVertLevels
               flux_arr(k) = 0.0_RKIND
            end do

            !$acc loop seq
            do j=1,nAdvCellsForEdge(iEdge)
               iAdvCell = advCellsForEdge(j,iEdge)

               !$acc loop vector
               do k=1,nVertLevels
                  scalar_weight = adv_coefs(j,iEdge) + sign(1.0_RKIND,ru
                  flux_arr(k) = flux_arr(k) + scalar_weight* theta_m(k,i
               end do
            end do

!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               tend_theta(k,iCell) = tend_theta(k,iCell) - edgesOnCell_s
            end do

         end do
      end do
      !$acc end parallel

!  addition to pick up perturbation flux for rtheta_pp equation

      if(rk_step > 1) then

        !$acc parallel default(present)
        !$acc loop gang worker
        do iCell=cellSolveStart,cellSolveEnd

          !$acc loop seq
          do i=1,nEdgesOnCell(iCell) 
            iEdge = edgesOnCell(i,iCell)
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               flux = edgesOnCell_sign(i,iCell)*dvEdge(iEdge)*(ru_save(k
               tend_theta(k,iCell) = tend_theta(k,iCell)-flux  ! divisio
            end do
          end do
        end do
        !$acc end parallel

      end if

      !
      !  horizontal mixing for theta_m - we could combine this with adve
      !  but here we can also code in hyperdiffusion if we wish (2nd ord
      !

      if (rk_step == 1) then

         call scalar_dissipation_3d_les( cellStart, cellEnd, cellSolveSt
                                         nCells, nEdges,                
                                         nEdgesOnCell, edgesOnCell, cell
                                         invAreaCell, invDcEdge, dvEdge,
                                         meshScalingDel2, meshScalingDel
                                         config_mix_full, t_init, zgrid,
                                         rdzw, rdzu, fzm, fzp,          
                                         v_theta_eddy_visc2, h_theta_edd
                                         prandtl_3d_inv,                
                                         delsq_theta,                   
                                         theta_m, rho_edge, rho_zz, zz, 
                                         eddy_visc_horz, eddy_visc_vert,
                                         bn2, config_len_disp, scalars, 
                                         index_tke, index_qv, num_scalar
                                         les_model_opt, les_surface_opt,
                                         config_surface_heat_flux, confi
                                         ur_cell, vr_cell,              
                                         hfx, qfx,                      
                                         tend_theta_euler, dynamics_subs

      end if ! theta mixing calculated first rk_step

      !
      !  vertical advection plus diabatic term
      !  Note: we are also dividing through by the cell area after the h
      !


      !$acc parallel default(present)
      !$acc loop gang worker private(wdtz)
      do iCell = cellSolveStart,cellSolveEnd

         wdtz(1) = 0.0

         k = 2
         wdtz(k) =  rw(k,icell)*(fzm(k)*theta_m(k,iCell)+fzp(k)*theta_m(
         wdtz(k) =  wdtz(k)+(rw_save(k,icell)-rw(k,icell))*(fzm(k)*theta

         !$acc loop vector
         do k=3,nVertLevels-1
            wdtz(k) = flux3( theta_m(k-2,iCell),theta_m(k-1,iCell),theta
            wdtz(k) =  wdtz(k) + (rw_save(k,icell)-rw(k,iCell))*(fzm(k)*
         end do

         k = nVertLevels
         wdtz(k) =  rw_save(k,icell)*(fzm(k)*theta_m(k,iCell)+fzp(k)*the

         wdtz(nVertLevels+1) = 0.0

!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            tend_theta(k,iCell) = tend_theta(k,iCell)*invAreaCell(iCell)
            rthdynten(k,iCell)  = (tend_theta(k,iCell)-tend_rho(k,iCell)
            tend_theta(k,iCell) = tend_theta(k,iCell) + rho_zz(k,iCell)*
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart,cellSolveEnd
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            tend_theta(k,iCell) = tend_theta(k,iCell) + tend_theta_euler
         end do
      end do
      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_compute_dyn_tend_work [ACC_data_xfer]')
      if (les_model_opt /= LES_MODEL_NONE) then
         !$acc exit data copyout(bn2)
      end if
      !$acc exit data delete(ustm, hfx, qfx)
      !$acc exit data delete(rayleigh_damp_coef)
      !$acc exit data delete(eddy_visc_horz)
      !$acc exit data delete(eddy_visc_vert)
      !$acc exit data delete(prandtl_3d_inv)
      MPAS_ACC_TIMER_STOP('atm_compute_dyn_tend_work [ACC_data_xfer]')

   end subroutine atm_compute_dyn_tend_work


   subroutine atm_compute_solve_diagnostics(dt, state, time_lev, diag, m
                                            cellStart, cellEnd, vertexSt
                                            rk_step )
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Compute diagnostic fields used in the tendency computations
   !
   ! Input: state (s), grid - grid metadata
   !
   ! Output: diag - computed diagnostics
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      real (kind=RKIND), intent(in) :: dt
      type (mpas_pool_type), intent(inout) :: state
      integer, intent(in) :: time_lev                   ! which time lev
      integer, intent(in), optional :: rk_step          ! which rk_step
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      type (mpas_pool_type), intent(in) :: configs
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,


      integer, pointer :: nCells, nEdges, nVertices, nVertLevels, vertex
      real (kind=RKIND), dimension(:), pointer :: fVertex, fEdge, invAre
      real (kind=RKIND), dimension(:), pointer :: dvEdge, dcEdge, invDvE
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge, kiteA
                                                    vorticity, ke, pv_ed
                                                    divergence
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnVertex, ve
                                          kiteForCell, verticesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign, 
      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge

      real (kind=RKIND), pointer :: config_apvm_upwinding


      call mpas_pool_get_config(configs, 'config_apvm_upwinding', config

      call mpas_pool_get_array(state, 'rho_zz', h, time_lev)
      call mpas_pool_get_array(state, 'u', u, time_lev)

      call mpas_pool_get_array(diag, 'v', v)
      call mpas_pool_get_array(diag, 'rho_edge', h_edge)
      call mpas_pool_get_array(diag, 'vorticity', vorticity)
      call mpas_pool_get_array(diag, 'divergence', divergence)
      call mpas_pool_get_array(diag, 'ke', ke)
      call mpas_pool_get_array(diag, 'pv_edge', pv_edge)
      call mpas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      call mpas_pool_get_array(diag, 'pv_cell', pv_cell)
      call mpas_pool_get_array(diag, 'gradPVn', gradPVn)
      call mpas_pool_get_array(diag, 'gradPVt', gradPVt)

      call mpas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      call mpas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVer
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'cellsOnVertex', cellsOnVertex)
      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      call mpas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call mpas_pool_get_array(mesh, 'fVertex', fVertex)
      call mpas_pool_get_array(mesh, 'fEdge', fEdge)

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nVertices', nVertices)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree)

      call atm_compute_solve_diagnostics_work(nCells, nEdges, nVertices,
               vertexDegree, dt, config_apvm_upwinding, &
               fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcE
               weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vortic
               gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex,
               edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex
               cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, ed
               rk_step)

   end subroutine atm_compute_solve_diagnostics


   subroutine atm_compute_solve_diagnostics_work(nCells, nEdges, nVertic
            vertexDegree, dt, config_apvm_upwinding, &
            fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcEdge
            weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vorticity
            gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex, ve
            edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex_si
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeE
            rk_step)

      use mpas_atm_dimensions

      implicit none

      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, nEdges, nVertices, vertexDegree
      real (kind=RKIND), intent(in) :: dt, config_apvm_upwinding
      real (kind=RKIND), dimension(nVertices+1) :: fVertex
      real (kind=RKIND), dimension(nEdges+1) :: fEdge
      real (kind=RKIND), dimension(nVertices+1) :: invAreaTriangle
      real (kind=RKIND), dimension(nCells+1) :: invAreaCell
      real (kind=RKIND), dimension(nEdges+1) :: dvEdge
      real (kind=RKIND), dimension(nEdges+1) :: dcEdge
      real (kind=RKIND), dimension(nEdges+1) :: invDvEdge
      real (kind=RKIND), dimension(nEdges+1) :: invDcEdge
      real (kind=RKIND), dimension(maxEdges2,nEdges+1) :: weightsOnEdge
      real (kind=RKIND), dimension(3,nVertices+1) :: kiteAreasOnVertex
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: h_edge
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: h
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: u
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: v
      real (kind=RKIND), dimension(nVertLevels,nVertices+1) :: vorticity
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: ke
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: pv_edge
      real (kind=RKIND), dimension(nVertLevels,nVertices+1) :: pv_vertex
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pv_cell
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: gradPVn
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: gradPVt
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: divergence
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(3,nVertices+1) :: cellsOnVertex
      integer, dimension(2,nEdges+1) :: verticesOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      integer, dimension(maxEdges2,nEdges+1) :: edgesOnEdge
      integer, dimension(3,nVertices+1) :: edgesOnVertex
      integer, dimension(maxEdges,nCells+1) :: kiteForCell
      integer, dimension(maxEdges,nCells+1) :: verticesOnCell
      real (kind=RKIND), dimension(3,nVertices+1) :: edgesOnVertex_sign
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sig
      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(nEdges+1) :: nEdgesOnEdge

      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,

      integer, intent(in), optional :: rk_step

      !
      ! Local variables
      !
      integer :: iEdge, iCell, iVertex, k, cell1, cell2, eoe, i, j
      real (kind=RKIND) :: h_vertex, r, s
      real (kind=RKIND) :: r1, r2

      logical, parameter :: hollingsworth=.true.
      real (kind=RKIND) :: ke_fact, efac
      logical :: reconstruct_v



      !
      ! Compute height on cell edges at velocity locations
      !
      !$acc parallel default(present)
      !$acc loop gang
      do iEdge=edgeStart,edgeEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            h_edge(k,iEdge) = 0.5 * (h(k,cell1) + h(k,cell2))
         end do

!  the first openmp barrier below is set so that ke_edge is computed
!  it would be good to move this somewhere else?

         efac = dcEdge(iEdge)*dvEdge(iEdge)
         !$acc loop vector
         do k=1,nVertLevels
            ke_edge(k,iEdge) = efac*u(k,iEdge)**2
         end do

      end do

      !
      ! Compute circulation and relative vorticity at each vertex
      !
      !$acc loop gang
      do iVertex=vertexStart,vertexEnd
         !$acc loop vector
         do k=1,nVertLevels
            vorticity(k,iVertex) = 0.0_RKIND
         end do
         !$acc loop seq
         do i=1,vertexDegree
            iEdge = edgesOnVertex(i,iVertex)
            s = edgesOnVertex_sign(i,iVertex) * dcEdge(iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
               vorticity(k,iVertex) = vorticity(k,iVertex) + s * u(k,iEd
            end do
         end do
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            vorticity(k,iVertex) = vorticity(k,iVertex) * invAreaTriangl
         end do
      end do


      !
      ! Compute the divergence at each cell center
      !
      !$acc loop gang
      do iCell=cellStart,cellEnd
         !$acc loop vector
         do k=1,nVertLevels
            divergence(k,iCell) = 0.0_RKIND
         end do
         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            s = edgesOnCell_sign(i,iCell) * dvEdge(iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k=1,nVertLevels
              divergence(k,iCell) = divergence(k,iCell) + s * u(k,iEdge)
            end do
         end do
         r = invAreaCell(iCell)
         !$acc loop vector
         do k = 1,nVertLevels
            divergence(k,iCell) = divergence(k,iCell) * r
         end do
      end do
      !$acc end parallel


!$OMP BARRIER

      !
      ! Compute kinetic energy in each cell (Ringler et al JCP 2009)
      !
      ! Replace 2.0 with 2 in exponentiation to avoid outside chance tha
      ! compiler will actually allow "float raised to float" operation
      !$acc parallel default(present)
      !$acc loop gang
      do iCell=cellStart,cellEnd
         !$acc loop vector
         do k=1,nVertLevels
            ke(k,iCell) = 0.0_RKIND
         end do
         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            !$acc loop vector
            do k=1,nVertLevels
!               ke(k,iCell) = ke(k,iCell) + 0.25 * dcEdge(iEdge) * dvEdg
               ke(k,iCell) = ke(k,iCell) + 0.25 * ke_edge(k,iEdge)
            end do
         end do
!DIR$ IVDEP
         !$acc loop vector
         do k=1,nVertLevels
            ke(k,iCell) = ke(k,iCell) * invAreaCell(iCell)
         end do
      end do
      !$acc end parallel


      if (hollingsworth) then

         ! Compute ke at cell vertices - AG's new KE construction, part 
         ! *** approximation here because we don't have inner triangle a
         !

         ! Replace 2.0 with 2 in exponentiation to avoid outside chance 
         ! compiler will actually allow "float raised to float" operatio
         !$acc parallel default(present)
         !$acc loop gang
         do iVertex=vertexStart,vertexEnd
            r = 0.25 * invAreaTriangle(iVertex) 
            !$acc loop vector
            do k=1,nVertLevels

!               ke_vertex(k,iVertex) = (  dcEdge(EdgesOnVertex(1,iVertex
!                                        +dcEdge(EdgesOnVertex(2,iVertex
!                                        +dcEdge(EdgesOnVertex(3,iVertex
!                                      ) * r

               ke_vertex(k,iVertex) = (  ke_edge(k,EdgesOnVertex(1,iVert

            end do
         end do
         !$acc end parallel

!$OMP BARRIER

         ! adjust ke at cell vertices - AG's new KE construction, part 2
         !

         ke_fact = 1.0 - .375

         !$acc parallel default(present)
         !$acc loop collapse(2)
         do iCell=cellStart,cellEnd
            do k=1,nVertLevels
               ke(k,iCell) = ke_fact * ke(k,iCell)
            end do
         end do


         !$acc loop gang
         do iCell=cellStart,cellEnd
            r = invAreaCell(iCell)
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iVertex = verticesOnCell(i,iCell)
               j = kiteForCell(i,iCell)
!DIR$ IVDEP
               !$acc loop vector
               do k = 1,nVertLevels
                  ke(k,iCell) = ke(k,iCell) + (1.-ke_fact)*kiteAreasOnVe
               end do
            end do
         end do
         !$acc end parallel

      end if

      !
      ! Compute v (tangential) velocities following Thuburn et al JCP 20
      ! The tangential velocity is only used to compute the Smagorinsky 

      reconstruct_v = .true.
      if(present(rk_step)) then
        if(rk_step /= 3) reconstruct_v = .false.
      end if

      if (reconstruct_v) then
        !$acc parallel default(present)
        !$acc loop gang
        do iEdge = edgeStart,edgeEnd
          !$acc loop vector
          do k = 1,nVertLevels
            v(k,iEdge) = 0.0_RKIND
          end do
          !$acc loop seq
          do i=1,nEdgesOnEdge(iEdge)
            eoe = edgesOnEdge(i,iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k = 1,nVertLevels
              v(k,iEdge) = v(k,iEdge) + weightsOnEdge(i,iEdge) * u(k, eo
            end do
          end do
        end do
        !$acc end parallel
      end if

      !
      ! Compute height at vertices, pv at vertices, and average pv to ed
      !  ( this computes pv_vertex at all vertices bounding real cells )
      !
      ! Avoid dividing h_vertex by areaTriangle and move areaTriangle in
      ! numerator for the pv_vertex calculation
      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iVertex = vertexStart,vertexEnd
!DIR$ IVDEP
         do k=1,nVertLevels
!
! the following commented code is for the PV conserving shallow water so
!            h_vertex = 0.0
!            do i=1,vertexDegree
!               h_vertex = h_vertex + h(k,cellsOnVertex(i,iVertex)) * ki
!            end do
!            pv_vertex(k,iVertex) = (fVertex(iVertex) + vorticity(k,iVer
            pv_vertex(k,iVertex) = (fVertex(iVertex) + vorticity(k,iVert
         end do
      end do
      !$acc end parallel

!$OMP BARRIER

      !
      ! Compute pv at the edges
      !   ( this computes pv_edge at all edges bounding real cells )
      !
      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iEdge = edgeStart,edgeEnd
!DIR$ IVDEP
         do k=1,nVertLevels
            pv_edge(k,iEdge) =  0.5 * (pv_vertex(k,verticesOnEdge(1,iEdg
         end do
      end do
      !$acc end parallel

      if (config_apvm_upwinding > 0.0) then

         !
         ! Compute pv at cell centers
         !    ( this computes pv_cell for all real cells )
         !  only needed for APVM upwinding
         !
         !$acc parallel default(present)
         !$acc loop gang
         do iCell=cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels
               pv_cell(k,iCell) = 0.0_RKIND
            end do
            r = invAreaCell(iCell)
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iVertex = verticesOnCell(i,iCell)
               j = kiteForCell(i,iCell)
!DIR$ IVDEP
               !$acc loop vector
               do k = 1,nVertLevels
                  pv_cell(k,iCell) = pv_cell(k,iCell) + kiteAreasOnVerte
               end do
            end do
         end do
         !$acc end parallel


!$OMP BARRIER

         !
         ! Modify PV edge with upstream bias. 
         !
         ! Compute gradient of PV in the tangent direction
         !   ( this computes gradPVt at all edges bounding real cells )
         !
         ! Compute gradient of PV in normal direction
         !   (tdr: 2009-10-02: this is not correct because the pv_cell i
         !
         ! Modify PV edge with upstream bias.
         !
         ! Merged loops for calculating gradPVt, gradPVn and pv_edge
         ! Also precomputed inverses of dvEdge and dcEdge to avoid repea
         !
         r = config_apvm_upwinding * dt
         !$acc parallel default(present)
         !$acc loop gang
         do iEdge = edgeStart,edgeEnd
            r1 = 1.0_RKIND * invDvEdge(iEdge)
            r2 = 1.0_RKIND * invDcEdge(iEdge)
!DIR$ IVDEP
            !$acc loop vector
            do k = 1,nVertLevels
               gradPVt(k,iEdge) = (pv_vertex(k,verticesOnEdge(2,iEdge)) 
               gradPVn(k,iEdge) = (pv_cell(k,cellsOnEdge(2,iEdge)) - pv_
               pv_edge(k,iEdge) = pv_edge(k,iEdge) - r * (v(k,iEdge) * g
            end do
         end do
         !$acc end parallel


      end if  ! apvm upwinding


   end subroutine atm_compute_solve_diagnostics_work


   subroutine atm_init_coupled_diagnostics(state, time_lev, diag, mesh, 
                                       cellStart, cellEnd, vertexStart, 
                                       cellSolveStart, cellSolveEnd, ver

      implicit none
   
      type (mpas_pool_type), intent(inout) :: state
      integer, intent(in) :: time_lev                    ! which time le
      type (mpas_pool_type), intent(inout) :: diag
      type (mpas_pool_type), intent(inout) :: mesh
      type (mpas_pool_type), intent(in) :: configs
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt

      integer :: i, k, iCell, iEdge, cell1, cell2
      integer, pointer :: nVertLevels_ptr
      integer, pointer :: index_qv_ptr
      integer          :: nVertLevels
      integer          :: index_qv
      real (kind=RKIND) :: p0, rcv, flux
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:,:), pointer :: theta_m
      real (kind=RKIND), dimension(:,:), pointer :: theta
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz
      real (kind=RKIND), dimension(:,:), pointer :: rho
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_base
      real (kind=RKIND), dimension(:,:), pointer :: theta_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: u
      real (kind=RKIND), dimension(:,:), pointer :: w
      real (kind=RKIND), dimension(:,:), pointer :: pressure_p
      real (kind=RKIND), dimension(:,:), pointer :: pressure_base
      real (kind=RKIND), dimension(:,:), pointer :: exner
      real (kind=RKIND), dimension(:,:), pointer :: exner_base
      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, 


      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels_ptr)
      call mpas_pool_get_dimension(state, 'index_qv', index_qv_ptr)

      ! Dereference integer pointers for OpenACC
      nVertLevels = nVertLevels_ptr
      index_qv = index_qv_ptr

      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig

      call mpas_pool_get_array(state, 'theta_m', theta_m, time_lev)
      call mpas_pool_get_array(diag, 'theta', theta)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz, time_lev)
      call mpas_pool_get_array(diag, 'rho', rho)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      call mpas_pool_get_array(diag, 'rho_base', rho_base)
      call mpas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      call mpas_pool_get_array(diag, 'theta_base', theta_base)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call mpas_pool_get_array(mesh, 'zz', zz)
      call mpas_pool_get_array(state, 'scalars', scalars, time_lev)
      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(state, 'u', u, time_lev)
      call mpas_pool_get_array(state, 'w', w, time_lev)
      call mpas_pool_get_array(diag, 'pressure_p', pressure_p)
      call mpas_pool_get_array(diag, 'pressure_base', pressure_base)
      call mpas_pool_get_array(diag, 'exner', exner)
      call mpas_pool_get_array(diag, 'exner_base', exner_base)
      call mpas_pool_get_array(mesh, 'fzm', fzm)
      call mpas_pool_get_array(mesh, 'fzp', fzp)
      call mpas_pool_get_array(mesh, 'zb', zb)
      call mpas_pool_get_array(mesh, 'zb3', zb3)
      call mpas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call mpas_pool_get_array(mesh, 'zb3_cell', zb3_cell)

      MPAS_ACC_TIMER_START('atm_init_coupled_diagnostics [ACC_data_xfer]

      ! copyin the data that is only on the right-hand side
      !$acc enter data copyin(scalars(index_qv,:,:),w,rho,theta, &
      !$acc                           rho_base,theta_base)

      ! copyin the data that will be modified in this routine
      !$acc enter data create(theta_m,ru,rw,rho_p,rtheta_base, &
      !$acc                   rtheta_p,exner,exner_base,pressure_p, &
      !$acc                   pressure_base)
      MPAS_ACC_TIMER_STOP('atm_init_coupled_diagnostics [ACC_data_xfer]'



      rcv = rgas / (cp-rgas)
      p0 = 1.e5  ! this should come from somewhere else...

      !$acc parallel default(present)
      !$acc loop gang
      do iCell=cellStart,cellEnd
         !$acc loop vector
         do k=1,nVertLevels
            theta_m(k,iCell) = theta(k,iCell) * (1._RKIND + rvord * scal
            rho_zz(k,iCell) = rho(k,iCell) / zz(k,iCell)
         end do
      end do
      !$acc end parallel

!$OMP BARRIER

      !$acc parallel default(present)
      !$acc loop gang
      do iEdge=edgeStart,edgeEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         !$acc loop vector
         do k=1,nVertLevels
            ru(k,iEdge) = 0.5 * u(k,iEdge) * (rho_zz(k,cell1) + rho_zz(k
         end do
      end do
      !$acc end parallel

!$OMP BARRIER

      ! Compute rw (i.e. rho_zz * omega) from rho_zz, w, and ru.
      ! We are reversing the procedure we use in subroutine atm_recover_
      ! first, the piece that depends on w.
      !$acc parallel default(present)
      !$acc loop gang
      do iCell=cellStart,cellEnd
         rw(1,iCell) = 0.0
         rw(nVertLevels+1,iCell) = 0.0
         !$acc loop vector
         do k=2,nVertLevels
            rw(k,iCell) = w(k,iCell)     &
                          * (fzp(k) * rho_zz(k-1,iCell) + fzm(k) * rho_z
                          * (fzp(k) * zz(k-1,iCell) + fzm(k) * zz(k,iCel
         end do
      end do
      !$acc end parallel
  
      ! next, the piece that depends on ru
      !$acc parallel default(present)
      !$acc loop gang
      do iCell=cellStart,cellEnd
         !$acc loop seq
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            !$acc loop vector
            do k = 2,nVertLevels
               flux = (fzm(k)*ru(k,iEdge) + fzp(k)*ru(k-1,iEdge))
               rw(k,iCell) = rw(k,iCell)   &
                             - edgesOnCell_sign(i,iCell) * (zb_cell(k,i,
                             * (fzp(k) * zz(k-1,iCell) + fzm(k) * zz(k,i
            end do
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rho_p(k,iCell) = rho_zz(k,iCell) - rho_base(k,iCell)
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rtheta_base(k,iCell) = theta_base(k,iCell) * rho_base(k,iCel
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rtheta_p(k,iCell) = theta_m(k,iCell) * rho_p(k,iCell)  &
                                             + rho_base(k,iCell)   * (th
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            exner(k,iCell) = (zz(k,iCell) * (rgas/p0) * (rtheta_p(k,iCel
            exner_base(k,iCell) = (zz(k,iCell) * (rgas/p0) * (rtheta_bas
         end do
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop collapse(2)
      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            pressure_p(k,iCell) = zz(k,iCell) * rgas &
                                               * (  exner(k,iCell) * rth
                                                  + rtheta_base(k,iCell)
                                                 )
            pressure_base(k,iCell) = zz(k,iCell) * rgas * exner_base(k,i
         end do
      end do
      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_init_coupled_diagnostics [ACC_data_xfer]
      ! delete the data that is only on the right-hand side
      !$acc exit data delete(scalars(index_qv,:,:),w,rho,theta, &
      !$acc                           rho_base,theta_base)

      ! copyout the data that will be modified in this routine
      !$acc exit data copyout(theta_m,ru,rw,rho_p,rtheta_base, &
      !$acc                   rtheta_p,exner,exner_base,pressure_p, &
      !$acc                   pressure_base)
      MPAS_ACC_TIMER_STOP('atm_init_coupled_diagnostics [ACC_data_xfer]'

   end subroutine atm_init_coupled_diagnostics


   subroutine atm_rk_dynamics_substep_finish( state, diag, nVertLevels, 
                                       cellStart, cellEnd, vertexStart, 
                                       cellSolveStart, cellSolveEnd, ver

      implicit none

      !  this routine resets the dry dynamics variables at the end of an
      !  where the dry dynamics is split from the scalar transport (i.e.
      !  using a different, usually smaller, timestep.
      !
      !  WCS 18 November 2014

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: diag
      integer, intent(in) :: nVertLevels, dynamics_substep, dynamics_spl
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd,
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveSt

      real (kind=RKIND) :: inv_dynamics_split
      
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save

      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2, 
      real (kind=RKIND), dimension(:,:), pointer :: ruAvg, wwAvg, ruAvg_
      integer :: iCell, iEdge, j, k

      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(diag, 'ru_save', ru_save)
      call mpas_pool_get_array(diag, 'rw', rw)
      call mpas_pool_get_array(diag, 'rw_save', rw_save)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call mpas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call mpas_pool_get_array(diag, 'rho_p', rho_p)
      call mpas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call mpas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_spli
      call mpas_pool_get_array(diag, 'ruAvg', ruAvg)
      call mpas_pool_get_array(diag, 'ruAvg_split', ruAvg_split)
      call mpas_pool_get_array(diag, 'wwAvg', wwAvg)
      call mpas_pool_get_array(diag, 'wwAvg_split', wwAvg_split)

      call mpas_pool_get_array(state, 'u', u_1, 1)
      call mpas_pool_get_array(state, 'u', u_2, 2)
      call mpas_pool_get_array(state, 'w', w_1, 1)
      call mpas_pool_get_array(state, 'w', w_2, 2)
      call mpas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      call mpas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)

      ! Interim fix for the atm_compute_dyn_tend_work subroutine accessi
      ! in garbage cells of theta_m
      !$acc kernels
      theta_m_1(:,cellEnd+1) = 0.0_RKIND
      !$acc end kernels

      inv_dynamics_split = 1.0_RKIND / real(dynamics_split)

      if (dynamics_substep < dynamics_split) then
         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge = edgeStart,edgeEnd
            !$acc loop vector
            do k = 1,nVertLevels
               ru_save(k,iEdge) = ru(k,iEdge)
               u_1(k,iEdge) = u_2(k,iEdge)
            end do
         end do


         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels
               rtheta_p_save(k,iCell) = rtheta_p(k,iCell)
               rho_p_save(k,iCell) = rho_p(k,iCell)
               theta_m_1(k,iCell) = theta_m_2(k,iCell)
               rho_zz_1(k,iCell) = rho_zz_2(k,iCell)
            end do
         end do

         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels+1
               rw_save(k,iCell) = rw(k,iCell)
               w_1(k,iCell) = w_2(k,iCell)
            end do
         end do
         !$acc end parallel
      end if

      if (dynamics_substep == 1) then
         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge = edgeStart,edgeEnd
            !$acc loop vector
            do k = 1,nVertLevels
               ruAvg_split(k,iEdge) = ruAvg(k,iEdge)
            end do
         end do
         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels+1
               wwAvg_split(k,iCell) = wwAvg(k,iCell)
            end do
         end do
         !$acc end parallel
      else
         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge = edgeStart,edgeEnd
            !$acc loop vector
            do k = 1,nVertLevels
               ruAvg_split(k,iEdge) = ruAvg(k,iEdge) + ruAvg_split(k,iEd
            end do
         end do
         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels+1
               wwAvg_split(k,iCell) = wwAvg(k,iCell) + wwAvg_split(k,iCe
            end do
         end do
         !$acc end parallel
      end if

      if (dynamics_substep == dynamics_split) then
         !$acc parallel default(present)
         !$acc loop gang worker
         do iEdge = edgeStart,edgeEnd
            !$acc loop vector
            do k = 1,nVertLevels
               ruAvg(k,iEdge) = ruAvg_split(k,iEdge) * inv_dynamics_spli
            end do
         end do
         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels+1
               wwAvg(k,iCell) = wwAvg_split(k,iCell) * inv_dynamics_spli
            end do
         end do
         !$acc loop gang worker
         do iCell = cellStart,cellEnd
            !$acc loop vector
            do k = 1,nVertLevels           
               rho_zz_1(k,iCell) = rho_zz_old_split(k,iCell)
            end do
         end do
         !$acc end parallel
      end if


   end subroutine atm_rk_dynamics_substep_finish


!-----------------------------------------------------------------------
!
! these next 2 routines set an approximate zero gradient boundary condit
!   
   subroutine atm_zero_gradient_w_bdy( state, mesh, cellSolveStart, cell

      ! reconstitute state variables from acoustic-step perturbation var
      ! after the acoustic steps.  The perturbation variables were origi
      ! subroutine atm_set_smlstep_pert_variables prior to their acousti
      ! we are also computing a few other state-derived variables here.

      implicit none

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(inout) :: mesh
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:), pointer :: w

      integer, dimension(:), pointer :: bdyMaskCell, nearestRelaxationCe
      integer, pointer :: nCells

      call mpas_pool_get_array(state, 'w', w, 2)
      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(mesh, 'nearestRelaxationCell', nearestRel
      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      
      call atm_zero_gradient_w_bdy_work( w, bdyMaskCell, nearestRelaxati

   end subroutine atm_zero_gradient_w_bdy

!-----------------------------------------------------------------------

   subroutine atm_zero_gradient_w_bdy_work( w, bdyMaskCell, nearestRelax

      use mpas_atm_dimensions

      implicit none

      !
      ! Dummy arguments
      !
      integer, intent(in) :: cellSolveStart, cellSolveEnd, nCells
      integer, dimension(nCells+1), intent(in) :: bdyMaskCell, nearestRe
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout

      ! local variables

      integer :: iCell, k


      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell=cellSolveStart,cellSolveEnd
         if (bdyMaskCell(iCell) > nRelaxZone) then
!DIR$ IVDEP
            !$acc loop vector
            do k = 2, nVertLevels
               ! w(k,iCell) = w(k,nearestRelaxationCell(iCell))
               w(k,iCell) = 0.0  ! WCS fix for instabilities caused by z
            end do
         end if  
      end do
      !$acc end parallel



   end subroutine atm_zero_gradient_w_bdy_work

!-----------------------------------------------------------------------

   subroutine atm_bdy_adjust_dynamics_speczone_tend( tend, mesh, config,
                                                     ru_driving_tend, rt
                                                     cellStart, cellEnd,
                                                     cellSolveStart, cel

      implicit none

      !  this routine resets the dry dynamics variables at the end of an
      !  where the dry dynamics is split from the scalar transport (i.e.
      !  using a different, usually smaller, timestep.
      !
      !  WCS Fall 2016

      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), intent(in) :: mesh
      type (mpas_pool_type), intent(in) :: config
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStar

      real (kind=RKIND), dimension(:,:), intent(in) :: ru_driving_tend, 
      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, te
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge

      integer :: iCell, iEdge, k

      call mpas_pool_get_array(tend, 'u', tend_ru)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      call mpas_pool_get_array(tend, 'theta_m', tend_rt)
      call mpas_pool_get_array(tend, 'w', tend_rw)
      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)
      call mpas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_ten

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd
         if(bdyMaskCell(iCell) > nRelaxZone) then
            !$acc loop vector
            do k=1, nVertLevels
               tend_rho(k,iCell) = rho_driving_tend(k,iCell)
               tend_rt(k,iCell) = rt_driving_tend(k,iCell)
               tend_rw(k,iCell) = 0.
               rt_diabatic_tend(k,iCell) = 0.
            end do
         end if
      end do
      !$acc end parallel

      !$acc parallel default(present)
      !$acc loop gang worker
      do iEdge = edgeSolveStart, edgeSolveEnd
         if(bdyMaskEdge(iEdge) > nRelaxZone) then
            !$acc loop vector
            do k=1, nVertLevels
               tend_ru(k,iEdge) = ru_driving_tend(k,iEdge)
            end do
         end if
      end do
      !$acc end parallel
      
    end subroutine atm_bdy_adjust_dynamics_speczone_tend

!-----------------------------------------------------------------------

   subroutine atm_bdy_adjust_dynamics_relaxzone_tend( config, tend, stat
                                                      ru_driving_values,
                                                      cellStart, cellEnd
                                                      cellSolveStart, ce

      implicit none

      !  this routine resets the dry dynamics variables at the end of an
      !  where the dry dynamics is split from the scalar transport (i.e.
      !  using a different, usually smaller, timestep.
      !
      !  WCS Fall 2016

      type (mpas_pool_type), intent(in) :: config
      type (mpas_pool_type), intent(in) :: state
      type (mpas_pool_type), intent(inout) :: tend
      type (mpas_pool_type), intent(in) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStar

      real (kind=RKIND), intent(in) :: dt

      real (kind=RKIND), dimension(:,:), intent(in) :: ru_driving_values

      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, te
      real (kind=RKIND), dimension(:), pointer :: dcEdge, dvEdge, invDcE
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign, ed
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge, nEdges
      integer, dimension(:,:), pointer :: cellsOnEdge, verticesOnEdge, e
      integer, pointer :: vertexDegree_ptr
      integer :: vertexDegree
      

      real (kind=RKIND) :: edge_sign, laplacian_filter_coef, rayleigh_da
      real (kind=RKIND), pointer :: divdamp_coef_ptr
      real (kind=RKIND) :: divdamp_coef
      real (kind=RKIND), dimension(nVertLevels) :: divergence1, divergen
      integer :: iCell, iEdge, i, k, cell1, cell2, iEdge_vort, iEdge_div
      integer :: vertex1, vertex2, iVertex

      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalCel

      call mpas_pool_get_array(tend, 'u', tend_ru)
      call mpas_pool_get_array(tend, 'rho_zz', tend_rho)
      call mpas_pool_get_array(tend, 'theta_m', tend_rt)
      call mpas_pool_get_array(tend, 'w', tend_rw)
      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

      call mpas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScal
      call mpas_pool_get_array(mesh, 'meshScalingRegionalEdge', meshScal

      call mpas_pool_get_array(diag, 'ru', ru)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
      call mpas_pool_get_array(state, 'rho_zz', rho_zz, 2)

      call mpas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree_pt
      call mpas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call mpas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call mpas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call mpas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig
      call mpas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell',nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)

      call mpas_pool_get_config(config, 'config_relax_zone_divdamp_coef'

      ! De-referencing scalar pointers so that acc parallel regions corr
      ! scalars onto the device
      divdamp_coef = divdamp_coef_ptr
      vertexDegree = vertexDegree_ptr

      !$acc enter data create(divergence1, divergence2, vorticity1, vort
      
      !  First, Rayleigh damping terms for ru, rtheta_m and rho_zz
      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd
         if( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRela
            rayleigh_damping_coef = (real(bdyMaskCell(iCell)) - 1.)/real
            !$acc loop vector
            do k=1, nVertLevels
               tend_rho(k,iCell) = tend_rho(k,iCell) - rayleigh_damping_
               tend_rt(k,iCell)  = tend_rt(k,iCell)  - rayleigh_damping_
            end do
         end if
      end do

      !$acc loop gang worker
      do iEdge = edgeStart, edgeEnd
         if( (bdyMaskEdge(iEdge) > 1) .and. (bdyMaskEdge(iEdge) <= nRela
            rayleigh_damping_coef = (real(bdyMaskEdge(iEdge)) - 1.)/real
            !$acc loop vector
            do k=1, nVertLevels
               tend_ru(k,iEdge) = tend_ru(k,iEdge) - rayleigh_damping_co
            end do
         end if
      end do
      !$acc end parallel

      !  Second, the horizontal filter for rtheta_m and rho_zz
      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRel

            laplacian_filter_coef = (real(bdyMaskCell(iCell)) - 1.)/real
            !
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               !  edge_sign = r_areaCell*edgesOnCell_sign(i,iCell) * dvE
               ! this is a dimensionless laplacian, so we leave out the 
               edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * i
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
               !$acc loop vector
               do k=1,nVertLevels
                  tend_rt(k,iCell)  = tend_rt(k,iCell)  + edge_sign*(   
                                                                    - (r
                  tend_rho(k,iCell) = tend_rho(k,iCell) + edge_sign*(   
                                                                    - (r
               end do
            end do

         end if

      end do
      !$acc end parallel

      !  Third (and last), the horizontal filter for ru
      !$acc parallel default(present)
      !$acc loop gang worker private(divergence1, divergence2, vorticity
      do iEdge = edgeStart, edgeEnd

         if ( (bdyMaskEdge(iEdge) > 1) .and. (bdyMaskEdge(iEdge) <= nRel

            laplacian_filter_coef = dcEdge(iEdge)**2 * (real(bdyMaskEdge
                                                real(nRelaxZone)/(10.*dt

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            vertex1 = verticesOnEdge(1,iEdge)
            vertex2 = verticesOnEdge(2,iEdge)
            r_dc = invDcEdge(iEdge)
            r_dv = min(invDvEdge(iEdge), 4*invDcEdge(iEdge))

            iCell = cell1
            invArea = invAreaCell(iCell)
            !$acc loop vector
            do k=1,nVertLevels
               divergence1(k) = 0.
               divergence2(k) = 0.
               vorticity1(k) = 0.
               vorticity2(k) = 0.
            end do
            
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge_div = edgesOnCell(i,iCell)
               edge_sign = invArea * dvEdge(iEdge_div) * edgesOnCell_sig
               !$acc loop vector
               do k=1,nVertLevels
                  divergence1(k) = divergence1(k) + edge_sign * (ru(k,iE
               end do
            end do

            iCell = cell2
            invArea = invAreaCell(iCell)
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge_div = edgesOnCell(i,iCell)
               edge_sign = invArea * dvEdge(iEdge_div) * edgesOnCell_sig
               !$acc loop vector
               do k=1,nVertLevels
                  divergence2(k) = divergence2(k) + edge_sign * (ru(k,iE
               end do
            end do
            
            iVertex = vertex1
            !$acc loop seq
            do i=1,vertexDegree
               iEdge_vort = edgesOnVertex(i,iVertex)
               edge_sign = invAreaTriangle(iVertex) * dcEdge(iEdge_vort)
               !$acc loop vector
               do k=1,nVertLevels
                  vorticity1(k) = vorticity1(k) + edge_sign * (ru(k,iEdg
               end do
            end do

            iVertex = vertex2
            !$acc loop seq
            do i=1,vertexDegree
               iEdge_vort = edgesOnVertex(i,iVertex)
               edge_sign = invAreaTriangle(iVertex) * dcEdge(iEdge_vort)
               !$acc loop vector
               do k=1,nVertLevels
                  vorticity2(k) = vorticity2(k) + edge_sign * (ru(k,iEdg
               end do
            end do

            ! Compute diffusion, computed as \nabla divergence - k \time
            !
            !$acc loop vector
             do k=1,nVertLevels
                tend_ru(k,iEdge) = tend_ru(k,iEdge) + laplacian_filter_c
                                                      * (divdamp_coef * 
                                                                       -
             end do

          end if  !  end test for relaxation-zone edge

       end do  !  end of loop over edges
       !$acc end parallel

      !$acc exit data delete(divergence1, divergence2, vorticity1, vorti
       
   end subroutine atm_bdy_adjust_dynamics_relaxzone_tend
      

   subroutine atm_bdy_reset_speczone_values( state, diag, mesh, nVertLev
                                             rt_driving_values, rho_driv
                                             cellStart, cellEnd, &
                                             cellSolveStart, cellSolveEn

      implicit none

      !  this routine resets theta_m and rtheta_m after the microphysics
      !
      !  WCS 24 February 2017

      type (mpas_pool_type), intent(in) :: state
      type (mpas_pool_type), intent(in) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:), intent(in) :: rt_driving_values

      real (kind=RKIND), dimension(:,:), pointer :: theta_m, rtheta_p, r
      integer, dimension(:), pointer :: bdyMaskCell
      
      integer :: iCell, k

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 2)
      call mpas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call mpas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      
      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd
         if( bdyMaskCell(iCell) > nRelaxZone) then
            !$acc loop vector
            do k=1, nVertLevels
              theta_m(k,iCell) = rt_driving_values(k,iCell)/rho_driving_
              rtheta_p(k,iCell) = rt_driving_values(k,iCell) - rtheta_ba
            end do
         end if
      end do
      !$acc end parallel

   end subroutine atm_bdy_reset_speczone_values

!-----------------------------------------------------------------------
   subroutine atm_bdy_adjust_scalars( state, diag, mesh, config, scalars
                                       cellStart, cellEnd, &
                                       cellSolveStart, cellSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an
      !  where the dry dynamics is split from the scalar transport (i.e.
      !  using a different, usually smaller, timestep.
      !
      !  WCS 24 February 2017

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(in) :: diag
      type (mpas_pool_type), intent(in) :: mesh
      type (mpas_pool_type), intent(in) :: config
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), intent(in) :: dt, dt_rk
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_new
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      real (kind=RKIND), dimension(:), pointer :: invDcEdge, dvEdge, mes
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnEdge
      integer, pointer :: nCells, maxEdges, num_scalars
      integer, dimension(:), pointer :: bdyMaskCell

      call mpas_pool_get_array(state, 'scalars', scalars_new, 2)

      call mpas_pool_get_array(mesh, 'invDcEdge', invDcEdge )
      call mpas_pool_get_array(mesh, 'dvEdge', dvEdge )
      call mpas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call mpas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScal
      call mpas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sig

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'maxEdges', maxEdges)

      call mpas_pool_get_dimension(state, 'num_scalars', num_scalars)

      call atm_bdy_adjust_scalars_work( scalars_new, scalars_driving, dt
                                        nVertLevels, nCells, num_scalars
                                        nEdgesOnCell, edgesOnCell, Edges
                                        meshScalingRegionalCell,  &
                                        cellStart, cellEnd, &
                                        cellSolveStart, cellSolveEnd )

   end subroutine atm_bdy_adjust_scalars

!-----------------------------------------------------------------------

   subroutine atm_bdy_adjust_scalars_work( scalars_new, scalars_driving,
                                           nVertLevels, nCells, num_scal
                                           nEdgesOnCell, edgesOnCell, Ed
                                           meshScalingRegionalCell,  &
                                           cellStart, cellEnd, &
                                           cellSolveStart, cellSolveEnd 

      implicit none

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalars_new
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign
      integer, intent(in) :: nVertLevels, nCells, num_scalars
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, dimension(:), intent(in) :: nEdgesOnCell, bdyMaskCell
      integer, dimension(:,:), intent(in) :: edgesOnCell, cellsOnEdge
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invDcEdge, 
      real (kind=RKIND), intent(in) :: dt, dt_rk

      ! local variables

      real (kind=RKIND), dimension(1:num_scalars,1:nVertLevels, cellSolv
      real (kind=RKIND) :: edge_sign, laplacian_filter_coef, rayleigh_da
      integer :: iCell, iEdge, iScalar, i, k, cell1, cell2

      !---
      !$acc enter data create(scalars_tmp)

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRel

            laplacian_filter_coef = dt_rk*(real(bdyMaskCell(iCell)) - 1.
            rayleigh_damping_coef = laplacian_filter_coef/5.0
            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=1,num_scalars
                  scalars_tmp(iScalar,k,iCell) = scalars_new(iScalar,k,i
               end do
            end do

            !  first, we compute the 2nd-order laplacian filter
            !
            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               !  edge_sign = r_areaCell*edgesOnCell_sign(i,iCell) * dvE
               ! this is a dimensionless laplacian, so we leave out the 
               edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * i
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
               !$acc loop vector collapse(2)
               do k=1,nVertLevels
                  do iScalar = 1, num_scalars
                     filter_flux = edge_sign*(   (scalars_new(iScalar,k,
                                               - (scalars_new(iScalar,k,
                     scalars_tmp(iScalar,k,iCell) = scalars_tmp(iScalar,
                  end do
               end do
            end do

            !  second, we compute the Rayleigh damping component
            !
!DIR$ IVDEP
            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_tmp(iScalar,k,iCell) =scalars_tmp(iScalar,k,iC
               end do
            end do

         else  if ( bdyMaskCell(iCell) > nRelaxZone) then ! specified zo

            !  update the specified-zone values
            !
!DIR$ IVDEP
            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_tmp(iScalar,k,iCell) = scalars_driving(iScalar
               end do
            end do

         end if

      end do  ! updates now in temp storage
      !$acc end parallel

!$OMP BARRIER

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells
         if (bdyMaskCell(iCell) > 1) then ! update values
!DIR$ IVDEP
            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_new(iScalar,k,iCell) = scalars_tmp(iScalar,k,i
               end do
            end do
         end if
      end do
      !$acc end parallel

      !$acc exit data delete(scalars_tmp)

   end subroutine atm_bdy_adjust_scalars_work

!-----------------------------------------------------------------------

   subroutine atm_bdy_set_scalars( state, mesh, scalars_driving, nVertLe
                                   cellStart, cellEnd, &
                                   cellSolveStart, cellSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an
      !  where the dry dynamics is split from the scalar transport (i.e.
      !  using a different, usually smaller, timestep.
      !
      !  WCS 24 February 2017

      type (mpas_pool_type), intent(inout) :: state
      type (mpas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving

      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_new
      integer, pointer :: nCells, num_scalars
      integer, dimension(:), pointer :: bdyMaskCell

      call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)

      call mpas_pool_get_dimension(state, 'num_scalars', num_scalars)

      call mpas_pool_get_array(state, 'scalars', scalars_new, 2)

      call atm_bdy_set_scalars_work( scalars_driving, scalars_new, &
                                        nVertLevels, nCells, num_scalars
                                        bdyMaskCell, &
                                        cellStart, cellEnd, &
                                        cellSolveStart, cellSolveEnd )

   end subroutine atm_bdy_set_scalars

!-----------------------------------------------------------------------

   subroutine atm_bdy_set_scalars_work( scalars_driving, scalars_new, &
                                           nVertLevels, nCells, num_scal
                                           bdyMaskCell, &
                                           cellStart, cellEnd, &
                                           cellSolveStart, cellSolveEnd 

      implicit none

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalars_new
      integer, intent(in) :: nVertLevels, nCells, num_scalars
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, dimension(:), intent(in) :: bdyMaskCell

      ! local variables

      real (kind=RKIND) :: laplacian_filter_coef, rayleigh_damping_coef,
      integer :: iCell, iScalar, i, k, cell1, cell2

      !---

      !$acc parallel default(present)
      !$acc loop gang worker
      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( bdyMaskCell(iCell) > nRelaxZone) then ! specified zone
            
            !  update the specified-zone values
            !
!DIR$ IVDEP
           !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_new(iScalar,k,iCell) = scalars_driving(iScalar
               end do
            end do

         end if

      end do  ! updates now in temp storage
      !$acc end parallel
            
   end subroutine atm_bdy_set_scalars_work

!-----------------------------------------------------------------------

   subroutine summarize_timestep(domain)

       use ieee_arithmetic, only : ieee_is_nan

       implicit none

       type (domain_type), intent(inout) :: domain

       real (kind=RKIND), parameter :: pi_const = 2.0_RKIND*asin(1.0_RKI

       logical, pointer :: config_print_global_minmax_vel
       logical, pointer :: config_print_detailed_minmax_vel
       logical, pointer :: config_print_global_minmax_sca

       integer :: iCell, k, iEdge, iScalar
       integer, pointer :: num_scalars_ptr, nCellsSolve_ptr, nEdgesSolve
       integer :: num_scalars, nCellsSolve, nEdgesSolve, nVertLevels

       type (mpas_pool_type), pointer :: state
       type (mpas_pool_type), pointer :: diag
       type (mpas_pool_type), pointer :: mesh

       real (kind=RKIND) :: scalar_min, scalar_max
       real (kind=RKIND) :: global_scalar_min, global_scalar_max

       real (kind=RKIND), dimension(:), pointer :: latCell
       real (kind=RKIND), dimension(:), pointer :: lonCell
       real (kind=RKIND), dimension(:), pointer :: latEdge
       real (kind=RKIND), dimension(:), pointer :: lonEdge
       integer, dimension(:), pointer :: indexToCellID
       integer :: indexMax, indexMax_global
       integer :: kMax, kMax_global
       integer :: offset_1d ! Offset into a multi-dimensional array, as 
       real (kind=RKIND) :: latMax, latMax_global
       real (kind=RKIND) :: lonMax, lonMax_global
       real (kind=RKIND), dimension(5) :: localVals, globalVals

       real (kind=RKIND), dimension(:,:), allocatable :: spd
       !$acc declare create(spd)
       real (kind=RKIND), dimension(:,:), pointer :: w
       real (kind=RKIND), dimension(:,:), pointer :: u, v, uReconstructZ
       real (kind=RKIND), dimension(:,:,:), pointer :: scalars, scalars_

       logical :: found_NaN

       call mpas_pool_get_config(block % configs, 'config_print_global_m
       call mpas_pool_get_config(block % configs, 'config_print_detailed
       call mpas_pool_get_config(block % configs, 'config_print_global_m

      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)
      call mpas_pool_get_array(state, 'w', w, 2)
      call mpas_pool_get_array(state, 'u', u, 2)
      call mpas_pool_get_array(diag, 'v', v)
      call mpas_pool_get_array(state, 'scalars', scalars, 2)
      call mpas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve_ptr
      call mpas_pool_get_dimension(state, 'nEdgesSolve', nEdgesSolve_ptr
      call mpas_pool_get_dimension(state, 'nVertLevels', nVertLevels_ptr
      call mpas_pool_get_dimension(state, 'num_scalars', num_scalars_ptr
      nCellsSolve = nCellsSolve_ptr
      nEdgesSolve = nEdgesSolve_ptr
      nVertLevels = nVertLevels_ptr
      num_scalars = num_scalars_ptr


      if (config_print_detailed_minmax_vel) then
         call mpas_log_write('')

         call mpas_pool_get_subpool(block % structs, 'mesh', mesh)

         call mpas_pool_get_array(mesh, 'indexToCellID', indexToCellID)
         call mpas_pool_get_array(mesh, 'latCell', latCell)
         call mpas_pool_get_array(mesh, 'lonCell', lonCell)
         call mpas_pool_get_array(mesh, 'latEdge', latEdge)
         call mpas_pool_get_array(mesh, 'lonEdge', lonEdge)

         allocate(spd(nVertLevels,nEdgesSolve))

         scalar_min = 1.0e20
         offset_1d = huge(1)
         indexMax = -1
         kMax = -1
         latMax = 0.0
         lonMax = 0.0
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:scalar_min)
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            scalar_min = min(scalar_min, w(k,iCell))
         end do
         end do
         !$acc end parallel

         ! This second loop using offset_1d ensures the same (kMax,index
         ! Especially when using OpenACC
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:offset_1d)
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            if (w(k,iCell) == scalar_min) then
               ! In case 2 locations tie, only save the minimum value
               offset_1d = min(offset_1d, (k-1) + size(w,1)*(iCell-1))
            end if
         end do
         end do
         !$acc end parallel
         kMax = mod(offset_1d, size(w,1)) + 1
         indexMax = (offset_1d / size(w,1)) + 1 ! Integer divide
         latMax = latCell(indexMax)
         lonMax = lonCell(indexMax)
         localVals(1) = scalar_min
         localVals(2) = real(indexMax,kind=RKIND)
         localVals(3) = real(kMax,kind=RKIND)
         localVals(4) = latMax
         localVals(5) = lonMax
         call mpas_dmpar_minattributes_real(domain % dminfo, scalar_min,
         global_scalar_min = globalVals(1)
         indexMax_global = int(globalVals(2))
         kMax_global = int(globalVals(3))
         latMax_global = globalVals(4)
         lonMax_global = globalVals(5)
         latMax_global = latMax_global * 180.0_RKIND / pi_const
         lonMax_global = lonMax_global * 180.0_RKIND / pi_const
         if (lonMax_global > 180.0) then
            lonMax_global = lonMax_global - 360.0
         end if
         ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
         call mpas_log_write(' global min w: $r k=$i, $r lat, $r lon', i
                             realArgs=(/global_scalar_min, latMax_global

         scalar_max = -1.0e20
         offset_1d = huge(1)
         indexMax = -1
         kMax = -1
         latMax = 0.0
         lonMax = 0.0
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(max:scalar_max)
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            scalar_max = max(scalar_max, w(k,iCell))
         end do
         end do
         !$acc end parallel

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:offset_1d)
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            if (w(k,iCell) == scalar_max) then
               offset_1d = min(offset_1d, (k-1) + size(w,1)*(iCell-1))
            end if
         end do
         end do
         !$acc end parallel
         kMax = mod(offset_1d, size(w,1)) + 1
         indexMax = (offset_1d / size(w,1)) + 1
         latMax = latCell(indexMax)
         lonMax = lonCell(indexMax)
         localVals(1) = scalar_max
         localVals(2) = real(indexMax,kind=RKIND)
         localVals(3) = real(kMax,kind=RKIND)
         localVals(4) = latMax
         localVals(5) = lonMax
         call mpas_dmpar_maxattributes_real(domain % dminfo, scalar_max,
         global_scalar_max = globalVals(1)
         indexMax_global = int(globalVals(2))
         kMax_global = int(globalVals(3))
         latMax_global = globalVals(4)
         lonMax_global = globalVals(5)
         latMax_global = latMax_global * 180.0_RKIND / pi_const
         lonMax_global = lonMax_global * 180.0_RKIND / pi_const
         if (lonMax_global > 180.0) then
            lonMax_global = lonMax_global - 360.0
         end if
         ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
         call mpas_log_write(' global max w: $r k=$i, $r lat, $r lon', i
                             realArgs=(/global_scalar_max, latMax_global

         scalar_min = 1.0e20
         offset_1d = huge(1)
         indexMax = -1
         kMax = -1
         latMax = 0.0
         lonMax = 0.0
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:scalar_min)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            scalar_min = min(scalar_min, u(k,iEdge))
         end do
         end do
         !$acc end parallel

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:offset_1d)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            if (u(k,iEdge) == scalar_min) then
               offset_1d = min(offset_1d, (k-1) + size(u,1)*(iEdge-1))
            end if
         end do
         end do
         !$acc end parallel
         kMax = mod(offset_1d, size(u,1)) + 1
         indexMax = (offset_1d / size(u,1)) + 1
         latMax = latEdge(indexMax)
         lonMax = lonEdge(indexMax)
         localVals(1) = scalar_min
         localVals(2) = real(indexMax,kind=RKIND)
         localVals(3) = real(kMax,kind=RKIND)
         localVals(4) = latMax
         localVals(5) = lonMax
         call mpas_dmpar_minattributes_real(domain % dminfo, scalar_min,
         global_scalar_min = globalVals(1)
         indexMax_global = int(globalVals(2))
         kMax_global = int(globalVals(3))
         latMax_global = globalVals(4)
         lonMax_global = globalVals(5)
         latMax_global = latMax_global * 180.0_RKIND / pi_const
         lonMax_global = lonMax_global * 180.0_RKIND / pi_const
         if (lonMax_global > 180.0) then
            lonMax_global = lonMax_global - 360.0
         end if
         ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
         call mpas_log_write(' global min u: $r k=$i, $r lat, $r lon', i
                             realArgs=(/global_scalar_min, latMax_global

         scalar_max = -1.0e20
         offset_1d = huge(1)
         indexMax = -1
         kMax = -1
         latMax = 0.0
         lonMax = 0.0
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(max:scalar_max)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            scalar_max = max(scalar_max, u(k,iEdge))
         end do
         end do
         !$acc end parallel

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:offset_1d)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            if (u(k,iEdge) == scalar_max) then
               offset_1d = min(offset_1d, (k-1) + size(u,1)*(iEdge-1))
            end if
         end do
         end do
         !$acc end parallel
         kMax = mod(offset_1d, size(u,1)) + 1
         indexMax = (offset_1d / size(u,1)) + 1
         latMax = latEdge(indexMax)
         lonMax = lonEdge(indexMax)
         localVals(1) = scalar_max
         localVals(2) = real(indexMax,kind=RKIND)
         localVals(3) = real(kMax,kind=RKIND)
         localVals(4) = latMax
         localVals(5) = lonMax
         call mpas_dmpar_maxattributes_real(domain % dminfo, scalar_max,
         global_scalar_max = globalVals(1)
         indexMax_global = int(globalVals(2))
         kMax_global = int(globalVals(3))
         latMax_global = globalVals(4)
         lonMax_global = globalVals(5)
         latMax_global = latMax_global * 180.0_RKIND / pi_const
         lonMax_global = lonMax_global * 180.0_RKIND / pi_const
         if (lonMax_global > 180.0) then
            lonMax_global = lonMax_global - 360.0
         end if
         ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
         call mpas_log_write(' global max u: $r k=$i, $r lat, $r lon', i
                             realArgs=(/global_scalar_max, latMax_global

         scalar_max = -1.0e20
         offset_1d = huge(1)
         indexMax = -1
         kMax = -1
         latMax = 0.0
         lonMax = 0.0
         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(max:scalar_max)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            spd(k,iEdge) = sqrt(u(k,iEdge)*u(k,iEdge) + v(k,iEdge)*v(k,i
            scalar_max = max(scalar_max, spd(k,iEdge))
         end do
         end do
         !$acc end parallel

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(min:offset_1d)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            if (spd(k,iEdge) == scalar_max) then
               offset_1d = min(offset_1d, (k-1) + size(spd,1)*(iEdge-1))
            end if
         end do
         end do
         !$acc end parallel
         kMax = mod(offset_1d, size(spd,1)) + 1
         indexMax = (offset_1d / size(spd,1)) + 1
         latMax = latEdge(indexMax)
         lonMax = lonEdge(indexMax)
         localVals(1) = scalar_max
         localVals(2) = real(indexMax,kind=RKIND)
         localVals(3) = real(kMax,kind=RKIND)
         localVals(4) = latMax
         localVals(5) = lonMax
         call mpas_dmpar_maxattributes_real(domain % dminfo, scalar_max,
         global_scalar_max = globalVals(1)
         indexMax_global = int(globalVals(2))
         kMax_global = int(globalVals(3))
         latMax_global = globalVals(4)
         lonMax_global = globalVals(5)
         latMax_global = latMax_global * 180.0_RKIND / pi_const
         lonMax_global = lonMax_global * 180.0_RKIND / pi_const
         if (lonMax_global > 180.0) then
            lonMax_global = lonMax_global - 360.0
         end if
         ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
         call mpas_log_write(' global max wsp: $r k=$i, $r lat, $r lon',
                             realArgs=(/global_scalar_max, latMax_global

         !
         ! Check for NaNs
         !
         found_NaN = .false.

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(.or.:found_NaN)
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            if (ieee_is_nan(w(k,iCell))) then
               found_NaN = .true.
            end if
         end do
         end do
         !$acc end parallel
         if (found_NaN) then
            call mpas_log_write('NaN detected in ''w'' field.', messageT
         end if

         found_NaN = .false.

         !$acc parallel default(present)
         !$acc loop collapse(2) gang vector reduction(.or.:found_NaN)
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            if (ieee_is_nan(u(k,iEdge))) then
               found_NaN = .true.
            end if
         end do
         end do
         !$acc end parallel
         if (found_NaN) then
            call mpas_log_write('NaN detected in ''u'' field.', messageT
         end if

         deallocate(spd)

      else if (config_print_global_minmax_vel) then
         call mpas_log_write('')

         scalar_min = 0.0
         scalar_max = 0.0
         !$acc parallel default(present)
         !$acc loop gang vector collapse(2) reduction(min:scalar_min) re
         do iCell = 1, nCellsSolve
         do k = 1, nVertLevels
            scalar_min = min(scalar_min, w(k,iCell))
            scalar_max = max(scalar_max, w(k,iCell))
         end do
         end do
         !$acc end parallel
         call mpas_dmpar_min_real(domain % dminfo, scalar_min, global_sc
         call mpas_dmpar_max_real(domain % dminfo, scalar_max, global_sc
         call mpas_log_write('global min, max w $r $r', realArgs=(/globa

         scalar_min = 0.0
         scalar_max = 0.0
         !$acc parallel default(present)
         !$acc loop gang vector collapse(2) reduction(min:scalar_min) re
         do iEdge = 1, nEdgesSolve
         do k = 1, nVertLevels
            scalar_min = min(scalar_min, u(k,iEdge))
            scalar_max = max(scalar_max, u(k,iEdge))
         end do
         end do
         !$acc end parallel
         call mpas_dmpar_min_real(domain % dminfo, scalar_min, global_sc
         call mpas_dmpar_max_real(domain % dminfo, scalar_max, global_sc
         call mpas_log_write('global min, max u $r $r', realArgs=(/globa
      end if

      if (config_print_global_minmax_sca) then
         if (.not. (config_print_global_minmax_vel .or. config_print_det
            call mpas_log_write('')
         end if

         do iScalar = 1, num_scalars
            scalar_min = 0.0
            scalar_max = 0.0
            !$acc parallel default(present)
            !$acc loop gang vector collapse(2) reduction(min:scalar_min)
            do iCell = 1, nCellsSolve
            do k = 1, nVertLevels
               scalar_min = min(scalar_min, scalars(iScalar,k,iCell))
               scalar_max = max(scalar_max, scalars(iScalar,k,iCell))
            end do
            end do
            !$acc end parallel
            call mpas_dmpar_min_real(domain % dminfo, scalar_min, global
            call mpas_dmpar_max_real(domain % dminfo, scalar_max, global
            call mpas_log_write(' global min, max scalar $i $r $r', intA
         end do

      end if

   end subroutine summarize_timestep

end module atm_time_integration
