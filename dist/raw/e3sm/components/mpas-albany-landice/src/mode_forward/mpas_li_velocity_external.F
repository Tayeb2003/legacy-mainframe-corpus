! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_velocity_external
!
!> \MPAS land-ice velocity driver for external dycores
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id:$
!> \details
!>  This module contains the routines for interfacing with
!>  external velocity solvers.  These currently are LifeV (L1L2, First o
!>  Albany (First order), and PHG (Stokes).
!>
!
!-----------------------------------------------------------------------

module li_velocity_external

   use, intrinsic :: iso_c_binding

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use mpas_log

   use li_setup
   use li_constants
   use li_mask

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

   public :: li_velocity_external_init, &
             li_velocity_external_block_init, &
             li_velocity_external_solve, &
             li_velocity_external_finalize, &
             li_velocity_external_write_albany_mesh

   interface
      ! Note: Could add all interface routines to this interface...
      ! For now, just trying it with this new routine.
      subroutine velocity_solver_set_parameters(gravity, config_ice_dens
         config_default_flowParamA, &
         config_flowLawExponent, config_dynamic_thickness, iceMeltingPoi
         config_thermal_thickness, &
         li_mask_ValueDynamicIce, li_mask_ValueIce, config_use_glp, use_
         bind(C, name="velocity_solver_set_parameters")

         use iso_c_binding, only: C_INT, C_DOUBLE

         ! config_use_glp and use_ismip7_fem_extension are passed as 0 o
         ! not as LOGICAL(C_BOOL): some compilers (e.g. Intel's ifx) giv
         ! .true. the value -1, which is not a valid C++ bool
         INTEGER(C_INT) :: li_mask_ValueDynamicIce, li_mask_ValueIce, &
                           config_use_glp, use_ismip7_fem_extension
         REAL(C_DOUBLE) :: config_ice_density, config_ocean_density, con
                           config_flowLawExponent, config_dynamic_thickn
                           iceMeltingPointPressureDependence, &
                           config_thermal_thickness
      end subroutine velocity_solver_set_parameters

   end interface

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************



contains



!***********************************************************************
!
!  routine li_velocity_external_init
!
!> \brief   Initializes velocity solver
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine initializes the ice velocity solver in
!>  external velocity solvers.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_init(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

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

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer, pointer :: config_num_halos, config_number_of_blocks
      character (len=StrKIND), pointer :: config_velocity_solver
      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_num_halos', config_nu
      call mpas_pool_get_config(liConfigs, 'config_number_of_blocks', co
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      ! Check for configuration options that are incompatible with exter
      if (config_num_halos < 3) then
         call mpas_log_write("External velocity solvers require that con
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      if (config_number_of_blocks /= 0) then
         call mpas_log_write("External velocity solvers require that con
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      ! Check if we are on a sphere - not supported by external dycores
      if (domain % on_a_sphere) then
         call mpas_log_write("External velocity solvers cannot be run wi
         err_tmp = 1
      endif
      err = ior(err,err_tmp)

      ! These calls are needed for setting up the external velocity solv
#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      !call external first order solver to set the grid of the velocity 
      call mpas_log_write("Initializing external velocity solver.", flus

      call velocity_solver_init_mpi(domain % dminfo % comm)

      call interface_init_log()!domain % logInfo % outputLog % isActive,

#else
      err = 1
      call mpas_log_write("To run with an external velocity solver you m
#endif


      if (config_velocity_solver == 'Stokes') then
#ifdef USE_EXTERNAL_STOKES
          call interface_phg_init(domain, err)
#else
          call mpas_log_write("External Stokes library needed to run Sto
          err = 1
          return
#endif
      endif
      err = ior(err,err_tmp)


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_exte
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_init



!***********************************************************************
!
!  routine li_velocity_external_block_init
!
!> \brief   Initializes blocks for external velocity solver use
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine initializes each block of the ice velocity solver in th
!>  external velocity solver.
!>   Note: LifeV/Albany/PHG only support one block per processor, but th
!>   been written to work if that were to change.  (That's why all these
!>   calls are in li_velocity_external_block_init instead of li_velocity
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_block_init(block, err)

      use iso_c_binding, only: C_INT
      use li_mask

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (block_type), intent(in) :: &
         block          !< Input: mesh information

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

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: meshPool
      integer, pointer :: nCells, nEdges, nVertices, nCellsSolve, nEdges
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnVertex, ve
      integer, dimension(:), pointer :: indexToCellID, indexToEdgeID, in
      real (kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell, x
      real (kind=RKIND), pointer :: radius
      type (field1DInteger), pointer :: indexToCellIDField, indexToEdgeI
      real (kind=RKIND), pointer :: config_ice_density, config_ocean_den
                                    config_thermal_thickness, config_flo
      logical, pointer :: config_use_glp
      character (len=StrKIND), pointer :: femExtensionMethod
      logical :: use_ismip7_fem_extension

      ! halo exchange arrays
      integer, dimension(:), pointer :: sendCellsArray, &
                                        recvCellsArray, &
                                        sendVerticesArray, &
                                        recvVerticesArray, &
                                        sendEdgesArray, &
                                        recvEdgesArray

      err = 0

      !extract data from domain
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVertices
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
      call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertInt
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxNEdgesOnCell
      call mpas_pool_get_config(meshPool, 'sphere_radius', radius)

      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex)
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCel
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)
      call mpas_pool_get_array(meshPool, 'indexToVertexID', indexToVerte
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'xCell', xCell)
      call mpas_pool_get_array(meshPool, 'yCell', yCell)
      call mpas_pool_get_array(meshPool, 'zCell', zCell)
      call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
      call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
      call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
      call mpas_pool_get_array(meshPool, 'areaTriangle', areaTriangle)

      call mpas_pool_get_field(meshPool, 'indexToCellID', indexToCellIDF
      call mpas_pool_get_field(meshPool, 'indexToEdgeID', indexToEdgeIDF
      call mpas_pool_get_field(meshPool, 'indexToVertexID', indexToVerte

      ! build send and receive arrays using exchange_list
      call array_from_exchange_list(indexToCellIDField, sendCellsArray, 
      call array_from_exchange_list(indexToEdgeIDField, sendEdgesArray, 
      call array_from_exchange_list(indexToVertexIDField, sendVerticesAr


#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      ! These calls are needed for using any of the external velocity so

      !zCell is supposed to be zero when working on planar geometries (r
      !nVertLevels should be equal to nVertLevelsSolve (no splitting of 
      call mpas_timer_start("velocity_solver_set_grid_data")
      call mpas_log_write("Initializing external velocity solver grid da

      call interface_redirect_stdout(-1) ! time level of -1 prevents mes

      call velocity_solver_set_grid_data(nCells, nEdges, nVertices, nVer
              nCellsSolve, nEdgesSolve, nVerticesSolve, maxNEdgesOnCell,
              cellsOnEdge, cellsOnVertex, verticesOnCell, verticesOnEdge
              nEdgesOnCell, indexToCellID, indexToEdgeID, indexToVertexI
              xCell, yCell, zCell, xVertex, yVertex, zVertex, areaTriang
              sendCellsArray, recvCellsArray, &
              sendEdgesArray, recvEdgesArray, &
              sendVerticesArray, recvVerticesArray)
      call mpas_timer_stop("velocity_solver_set_grid_data")
#else
      call mpas_log_write("To run with an external velocity solver you m
      err = 1
#endif

      !these can be deallocated because they have been copied on the c++
      deallocate(sendCellsArray, &
                 recvCellsArray, &
                 sendVerticesArray, &
                 recvVerticesArray, &
                 sendEdgesArray, &
                 recvEdgesArray)

      ! Set physical parameters needed on the other side
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_default_flowParamA', 
      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', con
      call mpas_pool_get_config(liConfigs, 'config_thermal_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_use_glp', config_use_
      ! femExtensionMethod is resolved (never 'auto') by li_core_init be
      ! runs, and stored per-block in meshPool rather than read from con
      call mpas_pool_get_array(meshPool, 'femExtensionMethod', femExtens
      if (trim(femExtensionMethod) /= 'ismip6-era' .and. trim(femExtensi
         call mpas_log_write(trim(femExtensionMethod) // ' is not a vali
            MPAS_LOG_ERR)
         err = 1
      end if
      use_ismip7_fem_extension = (trim(femExtensionMethod) == 'ismip7-er
#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      call velocity_solver_set_parameters(gravity, config_ice_density, c
         config_default_flowParamA, &
         config_flowLawExponent, config_dynamic_thickness, &
         iceMeltingPointPressureDependence, &
         config_thermal_thickness, &
         li_mask_ValueAlbanyActive, li_mask_ValueIce, &
         merge(1_C_INT, 0_C_INT, config_use_glp), &
         merge(1_C_INT, 0_C_INT, use_ismip7_fem_extension) )

      call interface_reset_stdout()
#endif


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_exte
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_block_init



!***********************************************************************
!
!  routine li_velocity_external_solve
!
!> \brief   Interface to call external velocity solvers
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine calls external first-order velocity solvers and/or Stok
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_solve(meshPool, geometryPool, thermal

       use li_mask

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
          meshPool !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
          geometryPool !< Input: geometry information

      type (mpas_pool_type), intent(in) :: &
          thermalPool !< Input: thermal information

      type (mpas_pool_type), intent(in) :: &
          hydroPool !< Input: hydro information

      type (mpas_pool_type), intent(in) :: &
          scratchPool !< Input: scratch information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
         velocityPool          !< Input/Output: velocity information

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

      real (kind=RKIND), dimension(:), pointer :: &
         thickness, bedTopography, lowerSurface, upperSurface, layerThic
      real (kind=RKIND), dimension(:), pointer :: drivingStressVert
      real (kind=RKIND), dimension(:), pointer :: drivingStress
      real (kind=RKIND), dimension(:,:), pointer :: &
         normalVelocity, uReconstructX, uReconstructY, uReconstructZ
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: effectivePressureLimit
      real (kind=RKIND), dimension(:), pointer :: muFriction
      real (kind=RKIND), dimension(:), pointer :: bedRoughnessRC
      real (kind=RKIND), dimension(:), pointer :: bulkFriction
      real (kind=RKIND), dimension(:), pointer :: basalDebrisFactor
      real (kind=RKIND), pointer :: deltat
      integer, dimension(:), pointer :: vertexMask, cellMask, edgeMask
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      character (len=StrKIND), pointer :: config_velocity_solver
      logical, pointer :: config_always_compute_fem_grid
      logical, pointer :: config_output_external_velocity_solver_data
      logical, pointer :: config_nonconvergence_error
      real (kind=RKIND), pointer :: config_ice_density
      real (kind=RKIND), pointer :: config_effective_pressure_max
      integer, pointer :: anyDynamicVertexMaskChanged
      integer, pointer :: dirichletMaskChanged
      integer, pointer :: nEdges
      integer, pointer :: nCells
      integer, pointer :: nVertLevels
      integer, pointer :: timestepNumber
      type (field2dReal), pointer :: dissipationVertexField
      real (kind=RKIND), dimension(:,:), pointer :: heatDissipation  ! o
      integer :: iEdge
      integer :: iCell
      integer :: albanyVelocityErrorTmp
      real(kind=RKIND), parameter :: secondsInYear = 365.0_RKIND * 24.0_
         !< The value of seconds in a year assumed by external dycores
      integer, pointer :: albanyVelocityError

      err = 0

      ! configs
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con
      call mpas_pool_get_config(liConfigs, 'config_always_compute_fem_gr
      call mpas_pool_get_config(liConfigs, 'config_output_external_veloc
         config_output_external_velocity_solver_data)
      call mpas_pool_get_config(liConfigs, 'config_nonconvergence_error'
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_effective_pressure_ma

      ! Mesh variables
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye
      call mpas_pool_get_array(meshPool, 'deltat', deltat)
      call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNumbe
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

      ! Geometry variables
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurfac
      call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurfac
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)

      ! Thermal variables
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'heatDissipation', heatDissi

      ! Velocity variables
      call mpas_pool_get_array(velocityPool, 'normalVelocity', normalVel
      call mpas_pool_get_array(velocityPool, 'uReconstructX', uReconstru
      call mpas_pool_get_array(velocityPool, 'uReconstructY', uReconstru
      call mpas_pool_get_array(velocityPool, 'uReconstructZ', uReconstru
      call mpas_pool_get_array(velocityPool, 'betaSolve', betaSolve)
      call mpas_pool_get_array(velocityPool, 'drivingStressVert', drivin
      call mpas_pool_get_array(velocityPool, 'drivingStress', drivingStr
      call mpas_pool_get_array(velocityPool, 'muFriction', muFriction)
      call mpas_pool_get_array(velocityPool, 'bedRoughnessRC', bedRoughn
      call mpas_pool_get_array(velocityPool, 'bulkFriction', bulkFrictio
      call mpas_pool_get_array(velocityPool, 'basalDebrisFactor', basalD
      call mpas_pool_get_array(velocityPool, 'anyDynamicVertexMaskChange
      call mpas_pool_get_array(velocityPool, 'dirichletMaskChanged', dir
      call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask', di
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnes
      call mpas_pool_get_array(velocityPool, 'albanyVelocityError', alba

      ! Hydro variables
      call mpas_pool_get_array(hydroPool, 'effectivePressure', effective
      call mpas_pool_get_array(velocityPool, 'effectivePressureLimited',

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      ! Capture Albany output
      call interface_redirect_stdout(timestepNumber)
#endif

      ! Create version of effectivePressure field with limits applied
      do iCell = 1, nCells
         effectivePressureLimited(iCell) = max(0.0_RKIND, effectivePress
         effectivePressureLimited(iCell) = min(config_effective_pressure
      enddo

      ! ================================================================
      ! External dycore calls to be made only when vertex mask changes
      ! ================================================================

      ! Note these functions will always be called on the first solve be
      ! initialize vertexMask to garbage which sets anyDynamicVertexMask
      if ((anyDynamicVertexMaskChanged == 1) .or. (config_always_compute
          (dirichletMaskChanged == 1) ) then
         call mpas_log_write("Generating new external velocity solver FE
         call generate_fem_grid(config_velocity_solver, vertexMask, cell
              layerThicknessFractions, lowerSurface, thickness, err)
      endif


      ! ================================================================
      ! External dycore calls to be made every time step (solve velocity
      ! ================================================================

      ! convert from m/s (used by MPAS) to m/yr (used by external dycore
      normalVelocity = normalVelocity * secondsInYear  ! this is intent(
      uReconstructX =  uReconstructX  * secondsInYear
      uReconstructY =  uReconstructY  * secondsInYear

      call mpas_log_write("Beginning velocity solve using external veloc

      select case (config_velocity_solver)
      case ('L1L2') ! ===============================================
#ifdef USE_EXTERNAL_L1L2
          call mpas_timer_start("velocity_solver_solve_L1L2")
          call velocity_solver_solve_L1L2(lowerSurface, thickness, betaS
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary v
                normalVelocity, uReconstructX, uReconstructY)  ! return 
          call mpas_timer_stop("velocity_solver_solve_L1L2")

          if (config_output_external_velocity_solver_data) then
             ! Optional calls to have LifeV output data files
             call mpas_timer_start("velocity_solver export")
             call velocity_solver_export_2d_data(lowerSurface, thickness
             call velocity_solver_export_L1L2_velocity();
             call mpas_timer_stop("velocity_solver export")
          endif
#else
              call mpas_log_write("External LifeV library needed to run 
              err = 1
              return
#endif

      case ('FO') ! ===============================================
#ifdef USE_EXTERNAL_FIRSTORDER

          ! Allocate scratch var for dissipation on vertices
          ! (Since it is a 3d field, making it scratch)
          call mpas_pool_get_field(scratchPool, 'workLevelVertex', dissi
          call mpas_allocate_scratch_field(dissipationVertexField, .true


          call mpas_timer_start("velocity_solver_solve_FO")
          albanyVelocityErrorTmp = 0
          call velocity_solver_solve_FO(bedTopography, lowerSurface, thi
                betaSolve, sfcMassBal, temperature, stiffnessFactor, &
                effectivePressureLimited, muFriction, &
                bedRoughnessRC, bulkFriction, basalDebrisFactor, &
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary v
                normalVelocity, drivingStressVert, dissipationVertexFiel
                deltat, albanyVelocityErrorTmp)  ! return values
          call mpas_timer_stop("velocity_solver_solve_FO")

          ! this error code is accumulated here because the velocity sol
          ! when using the RK time-stepper.
          albanyVelocityError = albanyVelocityError + albanyVelocityErro

          if (albanyVelocityErrorTmp >= 1) then
             if (config_nonconvergence_error) then
                call mpas_log_write("Albany velocity solve failed to con
                   "Check log.albany.0000.out for more information.", MP
                err = ior(err, albanyVelocityErrorTmp)
             else
                call mpas_log_write("Albany velocity solve failed to con
                   "Check log.albany.0000.out for more information.", MP
             endif
          endif


          ! Now interpolate from vertices to cell centers
          if (albanyVelocityErrorTmp == 0) then
             ! the dissipationVertexField can have garbage if the solver
             ! so keep previous timestep's field if nonconvergence
             call li_interpolate_vertex_to_cell_2d(meshPool, dissipation
             heatDissipation = heatDissipation / (config_ice_density * c
          endif
          call mpas_deallocate_scratch_field(dissipationVertexField, .tr

          call li_interpolate_vertex_to_cell_1d(meshPool, drivingStressV

          if (config_output_external_velocity_solver_data) then
             call mpas_timer_start("velocity_solver export")
             call velocity_solver_export_FO_velocity()
             call mpas_timer_stop("velocity_solver export")
          endif
#else
              call mpas_log_write("External library needed to run FO dyc
              err = 1
              return
#endif

      case ('Stokes') ! ===============================================
#ifdef USE_EXTERNAL_STOKES
          call mpas_timer_start("velocity_solver_solve_stokes")
          call velocity_solver_solve_stokes(lowerSurface, thickness, bet
                uReconstructX, uReconstructY,  &  ! Dirichlet boundary v
                normalVelocity, uReconstructX, uReconstructY, uReconstru
          uReconstructZ = uReconstructZ / (365.0_RKIND * 24.0_RKIND * 36
          call mpas_timer_stop("velocity_solver_solve_stokes")
#else
          call mpas_log_write("External Stokes library needed to run sto
          err = 1
          return
#endif
      end select
      call mpas_log_write("Completed velocity solve using external veloc

      ! convert from m/yr (used by external dycores) to m/s (used by MPA
      normalVelocity = normalVelocity / secondsInYear
      uReconstructX =  uReconstructX  / secondsInYear
      uReconstructY =  uReconstructY  / secondsInYear

      ! The external solver will calculate normalVelocity for all edges,
      ! but some of those edges are not dynamically active according to 
      ! Voronoi grid conventions.  This zeros velocity on those edges.
      ! (Note: the choice of edges to get reconstructed used to be contr
      !  inside the interface, but as logic got more complicated with Di
      !  b.c., that became unwieldly.  Look in the mask routine to see t
      !  for which edges are dynamic.)
      do iEdge = 1, nEdges
         if (.not. li_mask_is_dynamic_ice(edgeMask(iEdge)) ) normalVeloc
      end do

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      call interface_reset_stdout()
#endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_exte
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_solve



!***********************************************************************
!
!  routine li_velocity_external_finalize
!
!> \brief   Finalizes external velocity solvers
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine finalizes the ice velocity solver in the external libra
!
!-----------------------------------------------------------------------

   subroutine li_velocity_external_finalize(err)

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

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      ! This call is needed for using any of the external velocity solve
      call velocity_solver_finalize()
#else
      call mpas_log_write("To run with an external velocity solver you m
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_finalize


!***********************************************************************
!
!  routine li_velocity_external_write_albany_mesh
!
!> \brief   Calls C++ code to write albany mesh in ascii format
!> \author Matt Hoffman
!> \date   4 May 2017
!> \version SVN:$Id$
!> \details
!>
!
!-----------------------------------------------------------------------

subroutine li_velocity_external_write_albany_mesh(domain)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      logical, pointer :: config_write_albany_ascii_mesh
      character (len=StrKIND), pointer :: config_velocity_solver
      real (kind=RKIND), dimension(:), pointer :: &
         bedTopography, lowerSurface, upperSurface, layerThicknessFracti
      real (kind=RKIND), dimension(:), pointer :: thickness, thicknessUn
      real (kind=RKIND), dimension(:), pointer :: sfcMassBal, sfcMassBal
      real (kind=RKIND), dimension(:), pointer :: floatingBasalMassBal, 
      real (kind=RKIND), dimension(:), pointer :: &
         observedSurfaceVelocityX, observedSurfaceVelocityY, observedSur
      real (kind=RKIND), dimension(:), pointer :: observedThicknessTende
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:), pointer :: surfaceAirTemperature,
      integer, dimension(:), pointer :: vertexMask, cellMask, edgeMask, 
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor
      real (kind=RKIND), dimension(:), pointer :: effectivePressure
      real (kind=RKIND), dimension(:), pointer :: muFriction
      real (kind=RKIND), dimension(:), pointer :: bedRoughnessRC
      real (kind=RKIND), dimension(:), pointer :: bulkFriction
      real (kind=RKIND), dimension(:), pointer :: basalDebrisFactor
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      type (mpas_pool_type), pointer :: meshPool, geometryPool, thermalP
      real (kind=RKIND), pointer :: config_sea_level, config_ice_density
      integer :: iCell
      integer :: err

      call mpas_pool_get_config(liConfigs, 'config_write_albany_ascii_me
      if (.not. config_write_albany_ascii_mesh) then
         return ! do nothing
      endif

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
      ! Capture Albany output
      call interface_redirect_stdout(-1) ! time level of -1 prevents mes

      ! ---
      ! Call C++ routine to calculate FEM mesh and write it out
      ! ---

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi

      if (trim(config_velocity_solver) /= 'FO') then
         call mpas_log_write("config_velocity solver needs to be set to 
            MPAS_LOG_CRIT)
      endif
      ! check nBlocks
      if (domain % dminfo % total_blocks /= 1) then
         call mpas_log_write("config_write_albany_ascii_mesh currently o
      endif

      ! get the needed fields out of pools
      ! NOTE: Assuming one block per processor!
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'thermal'
      call mpas_pool_get_subpool(domain % blocklist % structs, 'hydro', 
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity
      call mpas_pool_get_subpool(domain % blocklist % structs, 'observat
      call mpas_pool_get_subpool(domain % blocklist % structs, 'scratch'

      ! Mesh variables
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

      ! Geometry variables
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurfac
      call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)
      call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', flo
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic

      ! Velocity variables
      call mpas_pool_get_array(velocityPool, 'beta', beta)
      call mpas_pool_get_array(velocityPool, 'muFriction', muFriction)
      call mpas_pool_get_array(velocityPool, 'bedRoughnessRC', bedRoughn
      call mpas_pool_get_array(velocityPool, 'bulkFriction', bulkFrictio
      call mpas_pool_get_array(velocityPool, 'basalDebrisFactor', basalD
      call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask', di
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnes

      ! Thermal variables
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'surfaceAirTemperature', sur
      call mpas_pool_get_array(thermalPool, 'basalHeatFlux', basalHeatFl

      ! hydro variables
      call mpas_pool_get_array(hydroPool, 'effectivePressure', effective

      ! Observation variables
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocit
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocit
      call mpas_pool_get_array(observationsPool, 'observedSurfaceVelocit
      call mpas_pool_get_array(observationsPool, 'observedThicknessTende
      call mpas_pool_get_array(observationsPool, 'observedThicknessTende
      call mpas_pool_get_array(observationsPool, 'thicknessUncertainty',
      call mpas_pool_get_array(observationsPool, 'sfcMassBalUncertainty'
      call mpas_pool_get_array(observationsPool, 'floatingBasalMassBalUn

      !----

      ! Calculate diagnostic variables to get 1. lowerSurface, 2. mask f
      ! We could call diagnostic_solve_before_velocity to do all that, b
      ! code is currently organized, that would be a circular dependency

      call li_calculate_mask(meshPool, velocityPool, geometryPool, err)

      ! Lower surface is based on floatation for floating ice.  For grou
      where ( li_mask_is_floating_ice(cellMask) )
         lowerSurface = config_sea_level - thickness * (config_ice_densi
      elsewhere
         lowerSurface = bedTopography
      end where

      ! Ensure BMB uncertainty is 0 for grounded ice (and no ice locatio
      where (.not. (li_mask_is_floating_ice(cellMask)))
         floatingBasalMassBalUncertainty = 0.0_RKIND
      end where

      ! Create FEM mesh
      call mpas_log_write("Generating new external velocity solver FEM g
      call generate_fem_grid(config_velocity_solver, vertexMask, cellMas
              layerThicknessFractions, lowerSurface, thickness, err)

      ! call the C++ routine to write the mesh
      call mpas_log_write("Writing Albany ASCII mesh.", flushNow=.true.)
      call write_ascii_mesh(indexToCellID, bedTopography, lowerSurface, 
              beta, temperature, &
              surfaceAirTemperature, basalHeatFlux, &
              stiffnessFactor, &
              effectivePressure, muFriction, &
              bedRoughnessRC, bulkFriction, basalDebrisFactor, &
              thickness, thicknessUncertainty, &
              sfcMassBal, sfcMassBalUncertainty, &
              floatingBasalMassBal, floatingBasalMassBalUncertainty, &
              observedSurfaceVelocityX, observedSurfaceVelocityY, observ
              observedThicknessTendency, observedThicknessTendencyUncert

      !----

      call interface_reset_stdout()


      ! kill the model so we don't actually run the forward model
      call mpas_log_write("Write of Albany ASCII mesh complete. Terminat

#else
      call mpas_log_write("To run with an external velocity solver you m
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_external_write_albany_mesh




!***********************************************************************
!  private subroutines
!***********************************************************************



!***********************************************************************
!
!  routine interface_stokes_init
!
!> \brief   Initializes stokes external velocity solver
!> \author Matt Hoffman
!> \date   3 October 2013
!> \details
!>  This routine initializes the ice velocity solver in the stokes
!>  external library (currently only PHG).
!
!-----------------------------------------------------------------------

   subroutine interface_stokes_init(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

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

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

#ifdef USE_EXTERNAL_STOKES
      ! This call is needed for using any of the PHG velocity solvers
      call phg_init(domain % dminfo % comm)
#else
      call mpas_log_write("External Stokes library needed to run stokes 
      err = 1
      return
#endif

   !--------------------------------------------------------------------
   end subroutine interface_stokes_init



!***********************************************************************
!
!  routine generate_fem_grid
!
!> \brief   Calls to interface to set FEM grid
!> \author Matt Hoffman
!> \date   2 April 2015
!> \details
!>  This routine calls functions in the C interface that generate the FE
!
!-----------------------------------------------------------------------

   subroutine generate_fem_grid(config_velocity_solver, vertexMask, cell
              layerThicknessFractions, lowerSurface, thickness, err)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      character (len=StrKIND), pointer :: config_velocity_solver
      integer, pointer, dimension(:), intent(in) :: vertexMask, cellMask
      integer, pointer, dimension(:,:), intent(in) :: dirichletVelocityM
      real(kind=RKIND), pointer, dimension(:), intent(in) :: layerThickn
             lowerSurface, thickness

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      err = 0

#if defined(USE_EXTERNAL_L1L2) || defined(USE_EXTERNAL_FIRSTORDER) || de
          call mpas_timer_start("velocity_solver_compute_2d_grid")
          call velocity_solver_compute_2d_grid(vertexMask, cellMask, dir
          call mpas_timer_stop("velocity_solver_compute_2d_grid")
#else
          call mpas_log_write("To run with an external velocity solver y
          err = 1
          return
#endif

          select case (config_velocity_solver)
          case ('L1L2')  ! =============================================
#ifdef USE_EXTERNAL_L1L2
              call mpas_timer_start("velocity_solver_init_L1L2")
              !call velocity_solver_extrude_3d_grid(layerThicknessFracti
              call velocity_solver_init_L1L2(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_L1L2")
#else
              call mpas_log_write("External LifeV library needed to run 
              err = 1
              return
#endif

          case ('FO') ! ===============================================
#ifdef USE_EXTERNAL_FIRSTORDER
              call mpas_timer_start("velocity_solver_extrude_3d_grid")
              call velocity_solver_extrude_3d_grid(layerThicknessFractio
              call mpas_timer_stop("velocity_solver_extrude_3d_grid")
              call mpas_timer_start("velocity_solver_init_FO")
              call velocity_solver_init_FO(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_FO")
#else
              call mpas_log_write("External library needed to run FO dyc
              err = 1
              return
#endif

          case ('Stokes') ! ============================================
#ifdef USE_EXTERNAL_STOKES
              call mpas_timer_start("velocity_solver_extrude_3d_grid")
              call velocity_solver_extrude_3d_grid(layerThicknessFractio
              call mpas_timer_stop("velocity_solver_extrude_3d_grid")
              call mpas_timer_start("velocity_solver_init_stokes")
              call velocity_solver_init_stokes(layerThicknessFractions)
              call mpas_timer_stop("velocity_solver_init_stokes")
#else
              call mpas_log_write("External Stokes library needed to run
              err = 1
              return
#endif
          end select

   !--------------------------------------------------------------------
   end subroutine generate_fem_grid



!***********************************************************************
!
!  routine array_from_exchange_list
!
!> \brief   Converts the MPAS Exchange Lists to flat arrays for external
!> \author Matt Hoffman
!> \date   3 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine converts the MPAS Exchange Lists (type mpas_multihalo_e
!>  to flat arrays for use by external dycores.
!-----------------------------------------------------------------------

   subroutine array_from_exchange_list(field, sendArray, recvArray)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (field1DInteger), pointer, intent(in) :: field   !< Input: th
      ! Any 1d integer fields will work, but it is suggested to use one 

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      integer, dimension(:), pointer :: sendArray !< Input/Output: the f
                                                  !< should be unallocat
      integer, dimension(:), pointer :: recvArray !< Input/Output: the f
                                                  !< should be unallocat

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
!      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (mpas_communication_list), pointer :: sendCommList, recvCommL
         !from mpas_multihalo_exchange_list's as an intermediate step to
      type (mpas_communication_list), pointer :: commListPtr  ! A tempor
      integer :: nHaloLayers, iHalo
      integer, dimension(:), pointer :: haloLayers  ! an array of halo l
      type (field1DInteger), pointer :: fieldCursor
      integer :: nAdded, bufferOffset, i
      type (mpas_exchange_list), pointer :: exchListPtr


      ! ================================================================
      ! Step 1: Generate communication lists from the mpas_multihalo_exc
      !   (this step is written to be compatible with multiple blocks pe
      !    even though that is not supported for external dycores.)
      !   This is done because communication lists have the various halo
      !   into a single list.
      ! ================================================================

      ! == First prepare communication lists
      nHaloLayers = size(field % sendList % halos)
      allocate(haloLayers(nHaloLayers))
      do iHalo = 1, nHaloLayers
         haloLayers(iHalo) = iHalo
      end do
      ! Built new send/receive communication lists that have procID & nL
      call mpas_dmpar_build_comm_lists(field % sendList, field % recvLis
         field % dimsizes, sendCommList, recvCommList)


      ! == Next populate the commLists' ibuffer field with the element i

      ! NOTE:  Looping over the various block's via the field linked lis
      !  because packing the communication list with indices will be gar
      !  if there is more than one block per processor since the indices
      !  External dycores currently only support one block per processor
      !  this subroutine would need substantial modification to support 
      !  However I am keeping the code that traverses blocks
      !  because this section is taken from mpas_dmpar_exch_halo_field1d
      !  and retaining it makes comparison to that subroutine easier.  T
      !  difference is the assignements to the ibuffers.
      !  A check for 1 block per proc is in li_velocity_external_init.


      ! Allocate space in send lists, and copy data into buffer
      commListPtr => sendCommList
      do while(associated(commListPtr))  ! Traverse all the processors t
        allocate(commListPtr % ibuffer(commListPtr % nList))
        nullify(commListPtr % rbuffer)
        bufferOffset = 0
        do iHalo = 1, nHaloLayers
          nAdded = 0

          fieldCursor => field
          do while(associated(fieldCursor))  ! This is the linked list t
            exchListPtr => fieldCursor % sendList % halos(haloLayers(iHa
            do while(associated(exchListPtr))
              if (exchListPtr % endPointID == commListPtr % procID) then
                do  i = 1, exchListPtr % nList
                  commListPtr % ibuffer(exchListPtr % destList(i) + buff
                     ! local indices to go into the send communication l

                  nAdded = nAdded + 1

                end do
              end if

              exchListPtr => exchListPtr % next
            end do

            fieldCursor => fieldCursor % next
          end do
          bufferOffset = bufferOffset + nAdded
        end do

        commListPtr => commListPtr % next
      end do


      ! Allocate space in recv lists, and copy data into buffer
      commListPtr => recvCommList
      do while(associated(commListPtr))  ! Traverse all the processors t
        allocate(commListPtr % ibuffer(commListPtr % nList))
        nullify(commListPtr % rbuffer)
        bufferOffset = 0
        do iHalo = 1, nHaloLayers
          nAdded = 0
          fieldCursor => field
          do while(associated(fieldCursor))  ! This is the linked list t
            exchListPtr => fieldCursor % recvList % halos(haloLayers(iHa
            do while(associated(exchListPtr))
              if (exchListPtr % endPointID == commListPtr % procID) then
                do i = 1, exchListPtr % nList
                  commListPtr % ibuffer( exchListPtr % srcList(i) + buff
                     ! buffer index to go into the receive communication

                end do
                nAdded = max(nAdded, maxval(exchListPtr % srcList))
              end if
              exchListPtr => exchListPtr % next
            end do

            fieldCursor => fieldCursor % next
          end do
          bufferOffset = bufferOffset + nAdded
        end do
        commListPtr => commListPtr % next
      end do


      ! ================================================================
      ! Step 2: Flatten the communication lists to flat arrays
      ! ================================================================
      call fill_exchange_array(sendCommList, sendArray)
      call fill_exchange_array(recvCommList, recvArray)


      ! Clean up
      call mpas_dmpar_destroy_communication_list(sendCommList)
      call mpas_dmpar_destroy_communication_list(recvCommList)
      deallocate(haloLayers)

   end subroutine array_from_exchange_list
!***********************************************************************


!***********************************************************************
!
!  routine fill_exchange_array
!
!> \brief   Fills the flat array for external use with information from 
!> \author Matt Hoffman
!> \date   15 October 2013
!> \version SVN:$Id$
!> \details
!>  This routine converts the MPAS Communication Lists (type mpas_commun
!>  to flat arrays for use by external dycores.  The arrays have this fo
!>
!>  Pos 1: total size of array
!>  For each processor to be communicated with:
!>    Pos 1: processor ID
!>    Pos 2: nList (number of elements in this processor's sub-list
!>    Pos 3 to 3+nList-1:  local indices of elements to be communicated 
!-----------------------------------------------------------------------
   subroutine fill_exchange_array(commList, commArray)
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_communication_list), pointer, intent(in) :: &
         commList  !< Input: Communication list to be flattened

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      integer, dimension(:), pointer :: commArray !< Input/Output: the f
                                                  !< should be unallocat

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
!      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: arraySize ! size of array to house the send or receive 
      integer :: offset !  offset for adding metadata about each process
      integer :: i
      type (mpas_communication_list), pointer :: commListPtr
         !< A temporary comm list pointer for traversing linked lists

      arraySize = 1 !in first position we will store the size of the arr
      commListPtr => commList
      do while (associated(commListPtr))
         ! for each processor to be communicated with, we will store the
         ! and then the list of local indices to be communicated
         arraySize = arraySize + commListPtr % nlist + 2
         commListPtr => commListPtr % next
      end do

      allocate(commArray(arraySize))

      commArray(1) = arraySize
      offset = 2    ! we will store the procID, nList before the list of
      commListPtr => commList
      do while (associated(commListPtr))
         commArray(offset) = commListPtr % procID  ! store procID
         offset = offset + 1
         commArray(offset) = commListPtr % nlist   ! store nList
         do i = 1 , commListPtr % nlist
            commArray(i+offset) = commListPtr % ibuffer(i) -1
              ! add the list of elements to be communicated, switching t
         end do
         offset = offset + commListPtr % nlist + 1

         commListPtr => commListPtr % next
      end do

   end subroutine fill_exchange_array
!***********************************************************************


end module li_velocity_external

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
