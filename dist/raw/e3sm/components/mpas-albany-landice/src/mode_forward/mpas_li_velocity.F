! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_velocity
!
!> \MPAS land-ice velocity driver
!> \author William Lipscomb
!> \date   10 January 2012
!> \details
!>  This module contains the routines for calling dycores
!>  for calculating ice velocity.
!>
!
!-----------------------------------------------------------------------


module li_velocity

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use mpas_log

   use li_velocity_external
   use li_velocity_simple
   use li_sia
   use li_setup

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

   public :: li_velocity_init, &
             li_velocity_finalize, &
             li_velocity_block_init, &
             li_velocity_solve

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! Masks that the external dycore's FEM grid was last generated from. 
   ! block's masks: external dycores support one block per task, which
   ! li_velocity_external_init enforces by requiring config_number_of_bl
   integer, dimension(:), allocatable :: femVertexDynamicMask, femCellDy
   integer, dimension(:,:), allocatable :: femDirichletMask

!***********************************************************************

contains

!***********************************************************************
!
!  routine li_velocity_init
!
!> \brief   Initializes velocity solver
!> \author  Xylar Asay-Davis
!> \date    18 January 2012
!> \details
!>  This routine initializes the ice velocity solver.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_init(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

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
      character (len=StrKIND), pointer :: config_velocity_solver
      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      call mpas_log_write('Using ' // trim(config_velocity_solver) // ' 
      select case (config_velocity_solver)
      case ('none')
         ! Do nothing
      case ('sia')
          call li_sia_init(domain, err)
      case ('simple')
          call li_velocity_simple_init(domain, err)
      case ('L1L2', 'FO', 'Stokes')
          call li_velocity_external_init(domain, err)
      case default
          call mpas_log_write(trim(config_velocity_solver) // ' is not a
          err = 1
      end select

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_init
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_init



!***********************************************************************
!
!  routine li_velocity_block_init
!
!> \brief   Initializes velocity solver
!> \author  William Lipscomb
!> \date    10 January 2012
!> \details
!>  This routine initializes each block of the ice velocity solver.
!
!-----------------------------------------------------------------------
   subroutine li_velocity_block_init(block, err)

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

      type (block_type), intent(inout) :: &
         block          !< Input/Output: block object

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

      character (len=StrKIND), pointer :: config_velocity_solver
      type (mpas_pool_type), pointer :: velocityPool

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      select case (config_velocity_solver)
      case ('none')
         ! Do nothing
      case ('sia')
          call li_sia_block_init(block, err)
      case ('simple')
          call li_velocity_simple_block_init(block, err)
      case ('L1L2', 'FO', 'Stokes')
          call li_velocity_external_block_init(block, err)
      case default
          call mpas_log_write(trim(config_velocity_solver) // ' is not a
          err = 1
      end select

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_bloc
      endif

   !--------------------------------------------------------------------

   end subroutine li_velocity_block_init



!***********************************************************************
!
!  routine li_velocity_solve
!
!> \brief   Solver for calculating ice velocity
!> \author  William Lipscomb
!> \date    10 January 2012
!> \details
!>  This routine calls velocity solvers.
!
!-----------------------------------------------------------------------
   subroutine li_velocity_solve(domain, solveVelo, updateMask, err)

      use mpas_vector_reconstruction
      use li_mask
      use li_advection
      use li_thermal

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      logical, intent(in) :: solveVelo !< Input: logical determining if
      !< velocity should be solved, or if an existing solution should be
      !< used to calculate the diagnostic fields related to velocty
      !< (e.g. on a restart)
      logical, intent(in) :: updateMask !< Input: update mask before
      !< velocity solve only if outside of RK loop.

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma
      ! Note: domain is passed in because halo updates are needed in thi
      ! and halo updates have to happen outside block loops, which requi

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
      type (mpas_pool_type), pointer :: hydroPool
      ! pointers to get from pools
      character (len=StrKIND), pointer :: config_velocity_solver
      logical, pointer :: config_do_velocity_reconstruction_for_external
      logical, pointer :: config_print_velocity_cleanup_details
      real (kind=RKIND), pointer :: config_dynamic_thickness
      logical, pointer :: config_always_compute_fem_grid
      logical, pointer :: config_adaptive_timestep_include_DCFL
      integer, pointer :: nEdgesSolve
      integer, pointer :: nEdges
      integer, pointer :: nVertInterfaces
      integer, pointer :: nCells
      integer, dimension(:), pointer :: edgeMask, cellMask, vertexMask
      integer, dimension(:,:), pointer :: dirichletVelocityMask
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity, norm
      real (kind=RKIND), dimension(:,:), pointer :: uReconstructX, uReco
         uReconstructZonal, uReconstructMeridional
      real (kind=RKIND), dimension(:,:), pointer :: edgeNormalVectors
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: surfaceSpeed, basalSpe
      real (kind=RKIND), dimension(:), pointer :: xvelmean, yvelmean
      real (kind=RKIND), dimension(:), pointer :: normalSlopeEdge
      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), dimension(:), pointer :: layerInterfaceFraction
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: upperSurface
      integer, dimension(:), pointer :: indexToEdgeID
      integer, pointer :: anyDynamicVertexMaskChanged
      integer, pointer :: dirichletMaskChanged
      ! truly local variables
      integer :: cell1, cell2
      integer :: cell3, cell4, thisCell
      integer :: vertex1, vertex2
      integer :: iEdge
      integer :: iCell
      integer :: uphillMarginEdgesFixed
      integer :: err_tmp
      integer :: k
      real (kind=RKIND) :: maxThicknessOnProc, maxThicknessAllProcs
      real (kind=RKIND) :: xVelEdge, yVelEdge
      integer :: blockDynamicVertexMaskChanged, procDynamicVertexMaskCha
      integer :: blockDirichletMaskChanged, procDirichletMaskChanged

      call mpas_timer_start("velocity solve")

      err_tmp = 0
      err = 0

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con
      call mpas_pool_get_config(liConfigs, 'config_do_velocity_reconstru
         config_do_velocity_reconstruction_for_external_dycore)
      call mpas_pool_get_config(liConfigs, 'config_print_velocity_cleanu
      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_always_compute_fem_gr
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc

      uphillMarginEdgesFixed = 0


      ! In some situations (first time level of a restart), we don't wan
      ! velocity again, but we do want to calculate the diagnostic field
      if (solveVelo) then


      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'thickness')
      call mpas_timer_stop("halo updates")

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         ! Only update mask outside of RK loop
         if ( updateMask ) then
             call li_calculate_mask(meshPool, velocityPool, geometryPool
         endif
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      ! Update halos on masks - the outermost cells/edges/vertices may b
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'cellMask')
      call mpas_dmpar_field_halo_exch(domain, 'edgeMask')
      call mpas_dmpar_field_halo_exch(domain, 'vertexMask')
      call mpas_timer_stop("halo updates")

      !   This first block for calculating normalSlopeEdge is also neede
      !   that could occur with any velocity solver
      if ( (trim(config_velocity_solver) == 'sia') .or. (config_adaptive
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_array(geometryPool, 'normalSlopeEdge', no
            call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
            call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
            call mpas_pool_get_array(geometryPool, 'upperSurface', upper
            call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdg
            call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

            ! Calculate normal slope
            do iEdge = 1, nEdges
               ! Only calculate slope for edges that have ice on at leas
               if ( li_mask_is_dynamic_ice(edgeMask(iEdge)) ) then
                  cell1 = cellsOnEdge(1,iEdge)
                  cell2 = cellsOnEdge(2,iEdge)
                  ! Calculate slope at edge
                  normalSlopeEdge(iEdge) = (upperSurface(cell1) - upperS
               else
                  normalSlopeEdge(iEdge) = 0.0_RKIND
               endif
            end do  ! edges

            block => block % next
         end do
      endif

      if ( (trim(config_velocity_solver) == 'L1L2') .or. &
           (trim(config_velocity_solver) == 'FO') .or. &
           (trim(config_velocity_solver) == 'Stokes') ) then

         ! External solvers may not be able to cope with no ice in the d
         ! Don't bother checking this with SIA because it requires an ex
         maxThicknessOnProc = 0.0_RKIND  ! initialize to
         procDynamicVertexMaskChanged = 0
         procDirichletMaskChanged = 0

         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'velocity', velo

            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            maxThicknessOnProc = max(maxThicknessOnProc, maxval(thicknes

            ! The interface expects an array where 1's are floating edge
            call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
            call mpas_pool_get_array(geometryPool, 'vertexMask', vertexM

            ! Determine if the masks the external dycore's FEM grid depe
            ! the grid was last generated.  The grid uses the dynamic-ic
            ! (FEM triangles) and cells (ice-margin edges), so both coun
            call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
            call mpas_pool_get_array(velocityPool, 'dirichletVelocityMas
            if (config_always_compute_fem_grid) then
                ! The FEM grid is generated for every solve, so no masks
                blockDynamicVertexMaskChanged = 1
                blockDirichletMaskChanged = 1
            elseif (.not. allocated(femVertexDynamicMask)) then
                blockDynamicVertexMaskChanged = 1
                blockDirichletMaskChanged = 1
            else
                if ( any(li_mask_is_dynamic_ice_int(vertexMask) /= femVe
                     any(li_mask_is_dynamic_ice_int(cellMask) /= femCell
                    blockDynamicVertexMaskChanged = 1
                else
                    blockDynamicVertexMaskChanged = 0
                endif
                if ( any(dirichletVelocityMask /= femDirichletMask) ) th
                    blockDirichletMaskChanged = 1
                else
                    blockDirichletMaskChanged = 0
                endif
            endif
            ! Determine if any blocks on this processor had a change to 
            procDynamicVertexMaskChanged = max(procDynamicVertexMaskChan
            ! Determine if any blocks on this processor had a change to 
            procDirichletMaskChanged = max(procDirichletMaskChanged, blo

            ! Set beta for solver to use
            ! (this could potentially be applied to an SIA solver, so it
            call calculate_beta(block, err_tmp)
            err = ior(err, err_tmp)


            block => block % next
         end do

         ! check for thickness on any proc
         call mpas_dmpar_max_real(domain % dminfo, maxThicknessOnProc, m

         ! Determine if the vertex mask has changed on any processor and
         ! (need to exit the block loop to do so)
         ! TODO Update all blocks with result (if ever support multiple 
         call mpas_pool_get_array(velocityPool, 'anyDynamicVertexMaskCha
         call mpas_dmpar_max_int(domain % dminfo, procDynamicVertexMaskC
         !print *,'anyDynamicVertexMaskChanged', anyDynamicVertexMaskCha
         ! Do the same for the Dirichlet b.c. mask
         call mpas_pool_get_array(velocityPool, 'dirichletMaskChanged', 
         call mpas_dmpar_max_int(domain % dminfo, procDirichletMaskChang
         !print *,'dirichletMaskChanged', dirichletMaskChanged

         ! A new FEM grid will be generated from the current masks, so r
         ! generated when there is too little ice to solve for velocity,
         if ((.not. config_always_compute_fem_grid) .and. &
             (maxThicknessAllProcs >= config_dynamic_thickness) .and. &
             ((anyDynamicVertexMaskChanged == 1) .or. (dirichletMaskChan
            call save_fem_grid_masks(vertexMask, cellMask, dirichletVelo
         endif

      endif



      ! External solvers do not support multiple blocks but the MPAS SIA
      block => domain % blocklist
      do while (associated(block))
         ! Get variables from pools
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)

         call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSol
         call mpas_pool_get_array(velocityPool, 'normalVelocity', normal
         call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
         call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdge
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVert
         call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOn
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'upperSurface', upperSur


         ! Solve velocity
         select case (config_velocity_solver)
         case ('none')

            ! Do nothing

         case ('sia')

             call li_sia_solve(meshPool, geometryPool, thermalPool, velo

         case ('L1L2', 'FO', 'Stokes')

             if (maxThicknessAllProcs < config_dynamic_thickness) then
                ! External dycores may not be able to handle case when t
                call mpas_pool_get_array(velocityPool, 'uReconstructX', 
                call mpas_pool_get_array(velocityPool, 'uReconstructY', 
                call mpas_pool_get_array(velocityPool, 'uReconstructZ', 
                normalVelocity = 0.0_RKIND
                uReconstructX = 0.0_RKIND
                uReconstructY = 0.0_RKIND
                uReconstructZ = 0.0_RKIND
                call mpas_log_write("Notice: Skipping velocity solve bec
             else
                call li_velocity_external_solve(meshPool, geometryPool, 
             endif

         case('simple')

            ! Set the normal velocities to the values computed at initia
            ! Note: The reason these velocities are reset to the initial
            !       they may have been altered during the previous time 
            call mpas_pool_get_array(velocityPool, 'normalVelocityInitia
            normalVelocity = normalVelocityInitial

            ! Fix up these velocities by setting them to zero on non-dyn
            do iEdge = 1, nEdgesSolve
               if (.not.(li_mask_is_dynamic_ice(edgeMask(iEdge)))) then
                  normalVelocity(:,iEdge) = 0.0_RKIND
               endif
            enddo

        case default

             call mpas_log_write(trim(config_velocity_solver) // ' is no
             err = 1
             call mpas_timer_stop("velocity solve")
             return

         end select
         err = ior(err, err_tmp)

         ! Some "quality control" of normalVelocity
         do iEdge = 1, nEdgesSolve

            ! Don't allow normalVelocity on edges where an unglaciated c
            ! higher elevation neighbors a glaciated cell.  Some velocit
            ! could generate a nonzero velocity on these edges.  In the 
            ! velocity directed into the ice sheet, this probably does n
            ! for advection because there is no ice to advect in, but it
            ! in overly restrictive advective CFL conditions.  In the ca
            ! directed out of the ice sheet, this would result in uphill
            ! highly unlikely to be physically correct.  (It could be po
            ! stress balance where stress transfer 'overrides' the drivi
            ! this seems unlikely to be significant.)  Therefore, always
            ! in these situations.
            if ( li_mask_is_dynamic_margin(edgeMask(iEdge)) ) then
               cell1 = cellsOnEdge(1, iEdge)
               cell2 = cellsOnEdge(2, iEdge)
               if ( ( li_mask_is_dynamic_ice(cellMask(cell1)) .and.     
                      upperSurface(cell2) > upperSurface(cell1) ) .or.  
                    ( li_mask_is_dynamic_ice(cellMask(cell2)) .and.     
                      upperSurface(cell1) > upperSurface(cell2) ) ) then
                  if (config_print_velocity_cleanup_details) then
                     call mpas_log_write("Notice: Nonzero velocity has b
                        "normalVelocity here has been set to 0.  Locatio
                  endif
                  normalVelocity(:, iEdge) = 0.0_RKIND
                  uphillMarginEdgesFixed = uphillMarginEdgesFixed + 1
               endif
            endif

         enddo

         block => block % next
      end do

     if (uphillMarginEdgesFixed > 0) then
          call mpas_log_write("Notice: Nonzero velocity has been calcula
                            // "been set to 0 at these location(s).  Num
                            intArgs=(/uphillMarginEdgesFixed/))
      endif

      ! ---
      ! --- update halos on velocity
      ! ---
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'normalVelocity')
      call mpas_timer_stop("halo updates")

      endif  ! if solveVelo


      ! -- Now that velocity is solved, update diagnostic fields related

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         ! ---
         ! --- Calculate reconstructed velocities
         ! ---
         ! do this after velocity halo update in case velocities on the 
         ! Still do this even if we didn't calculate velocity because on
         call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVert
         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(meshPool, 'layerInterfaceFractions', l
         call mpas_pool_get_array(velocityPool, 'normalVelocity', normal
         call mpas_pool_get_array(velocityPool, 'uReconstructX', uRecons
         call mpas_pool_get_array(velocityPool, 'uReconstructY', uRecons
         call mpas_pool_get_array(velocityPool, 'uReconstructZ', uRecons
         call mpas_pool_get_array(velocityPool, 'uReconstructZonal', uRe
         call mpas_pool_get_array(velocityPool, 'uReconstructMeridional'
         call mpas_pool_get_array(velocityPool, 'surfaceSpeed', surfaceS
         call mpas_pool_get_array(velocityPool, 'basalSpeed', basalSpeed
         call mpas_pool_get_array(velocityPool, 'xvelmean', xvelmean)
         call mpas_pool_get_array(velocityPool, 'yvelmean', yvelmean)

         ! Velocities need to be reconstructed at cell centers for the n
         ! External dycores return their native velocities at cell cente
         ! but these can optionally be overwritten by reconstructed velo
         if ( (trim(config_velocity_solver) == 'sia') .or.       &
              (trim(config_velocity_solver) == 'simple') .or.    &
               config_do_velocity_reconstruction_for_external_dycore ) t
            call mpas_reconstruct(meshPool, normalVelocity,             
                             uReconstructX, uReconstructY, uReconstructZ
                             uReconstructZonal, uReconstructMeridional )
         elseif (trim(config_velocity_solver) == 'none') then
            ! The none velocity solver may have data velocity in uRecons
            ! Fill out normalVelocity in case we want to advect with thi
            call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
            call mpas_pool_get_array(meshPool, 'edgeNormalVectors', edge
            call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdg
            do iEdge=1,nEdges
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
               do k=1,nVertInterfaces
                 ! average neighboring cell-centered vectors to the edge
                 xVelEdge = 0.5_RKIND*(uReconstructX(k,cell1) + uReconst
                 yVelEdge = 0.5_RKIND*(uReconstructY(k,cell1) + uReconst
                 ! normal component at edge: take dot products with unit
                 normalVelocity(k,iEdge) = xVelEdge * edgeNormalVectors(
               enddo
            enddo
         else
            ! For 2-d meshes, these are set by mpas_reconstruct, so set 
            uReconstructZonal = uReconstructX
            uReconstructMeridional = uReconstructY
         end if

         ! ---
         ! --- Remove floating ice where velocity is unrealistically fas
         ! --- (Removed ice is added to calving flux)
         ! --- (TODO: make this a namelist option?)
         ! ---
         call limit_fast_ice(meshPool, uReconstructX, uReconstructY, nor
         err = ior(err, err_tmp)

         ! ---
         ! --- Calculate diagnostic speed arrays
         ! ---
         surfaceSpeed = sqrt(uReconstructX(1,:)**2 + uReconstructY(1,:)*
         basalSpeed   = sqrt(uReconstructX(nVertInterfaces,:)**2 + uReco

         ! calculate vertical mean velocity
         do iCell = 1, nCells
            xvelmean(iCell) = sum(uReconstructX(:,iCell) * layerInterfac
            yvelmean(iCell) = sum(uReconstructY(:,iCell) * layerInterfac
         enddo
         ! ---
         ! --- Calculate strain rates on cell centers
         ! ---
         call calculate_strain_rates_and_stresses(meshPool, geometryPool
         err = ior(err, err_tmp)

         block => block % next
      end do

      ! calculate velocity-related thermal source term fields
      ! (do it here to make restarts easier - this way only the fields n
      !  variables, rather than the fields that are input to the calcula
      if (solveVelo .and. (trim(config_velocity_solver) /= 'none')) then

         ! (on a restart value, do not try to calculate these - instead 
         call li_basal_friction(domain, err_tmp)
         err = ior(err, err_tmp)

         if (trim(config_velocity_solver) == 'sia') then
            ! For FO solver, heatDissipation is passed back from Albany
            call li_heat_dissipation_sia(domain, err_tmp)
            err = ior(err, err_tmp)
         endif
      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_solv
      endif

      call mpas_timer_stop("velocity solve")

   !--------------------------------------------------------------------
   end subroutine li_velocity_solve



!***********************************************************************
!
!  routine li_velocity_finalize
!
!> \brief   Finalizes velocity solver
!> \author  Xylar Asay-Davis
!> \date    18 January 2012
!> \details
!>  This routine finalizes the ice velocity solver.
!
!-----------------------------------------------------------------------

   subroutine li_velocity_finalize(domain, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain   !< Input/Output: dom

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
      character (len=StrKIND), pointer :: config_velocity_solver

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      select case (config_velocity_solver)
      case ('none')
         ! Do nothing
      case ('sia')
          call li_sia_finalize(domain, err)
      case ('simple')
          call li_velocity_simple_finalize(err)
      case ('L1L2', 'FO', 'Stokes')
          call li_velocity_external_finalize(err)
      case default
          call mpas_log_write(trim(config_velocity_solver) // ' is not a
          err = 1
          return
      end select

      if (allocated(femVertexDynamicMask)) then
         deallocate(femVertexDynamicMask, femCellDynamicMask, femDirichl
      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_velocity_fina
      endif

   !--------------------------------------------------------------------
   end subroutine li_velocity_finalize



!***********************************************************************
!  private subroutines
!***********************************************************************


!***********************************************************************
!
!  routine calculate_beta
!
!> \brief  Calulates the beta field to be used by velocity solver
!> \author Matt Hoffman
!> \date   3 October 2013
!> \details
!>  This routine calculates the beta field to be used by the velocity so
!>  The resulting field to be used is stored as 'betaSolve'.
!>  Additional methods for calculating beta can be added as they are dev
!
!-----------------------------------------------------------------------

   subroutine calculate_beta(block, err)

      use li_mask

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), pointer, intent(inout) :: block

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: hydroPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: meshPool
      real (kind=RKIND), dimension(:), pointer :: betaSolve, beta
      real (kind=RKIND), dimension(:), pointer :: basalTemperature, basa
      integer, dimension(:), pointer :: cellMask
      logical, pointer :: config_use_glp
      logical, pointer :: config_beta_thawed_only
      logical, pointer :: hydroActive
      real (kind=RKIND) :: betaAccum
      integer :: nBetaValues
      integer :: iCell, iCell2
      integer :: neighbor
      integer, pointer :: nCells
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnCell

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_use_glp', config_use_
      call mpas_pool_get_config(liConfigs, 'config_beta_thawed_only', co

      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_subpool(block % structs, 'velocity', velocityPo
      call mpas_pool_get_subpool(block % structs, 'thermal', thermalPool
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_array(velocityPool, 'betaSolve', betaSolve)
      call mpas_pool_get_array(velocityPool, 'beta', beta)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)

      betaSolve = beta

      if (config_beta_thawed_only) then
         call mpas_pool_get_array(thermalPool, 'basalTemperature', basal
         call mpas_pool_get_array(thermalPool, 'basalPmpTemperature', ba
         where (basalPmpTemperature - basalTemperature > 0.01_RKIND)
            ! Use a small difference to account for roundoff.  0.01 is v
            betaSolve = 1.0e6_RKIND  ! no-slip value for frozen bed loca
         end where
      endif

   !--------------------------------------------------------------------
   end subroutine calculate_beta


!***********************************************************************
!
!  routine calculate_strain_rates_and_stresses
!
!> \brief  Calulates strain rates and stresses on cell centers
!> \author Matt Hoffman
!> \date   Feb. 2018
!> \details
!>  This routine calculates strain rates and stresses on cell centers.
!
!-----------------------------------------------------------------------

   subroutine calculate_strain_rates_and_stresses(meshPool, geometryPool

      use li_setup
      use li_diagnostic_vars

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: &
         meshPool                                     !< Input: mesh obj

      type (mpas_pool_type), intent(in) :: &
         geometryPool                                 !< Input: geometry
      type (mpas_pool_type), intent(in) :: &
         thermalPool                                  !< Input: thermal 
      type (mpas_pool_type), intent(in) :: &
         scratchPool                                  !< Input: scratch 

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: &
         velocityPool                                     !< Input: mesh

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      real(kind=RKIND), dimension(:), pointer :: exx, eyy, exy, eTheta, 
      real(kind=RKIND), dimension(:), pointer :: xvelmean, yvelmean
      real(kind=RKIND), dimension(:), pointer :: tauxx, tauyy, tauxy, ta
      integer :: err_tmp

      real(kind=RKIND), pointer :: config_flowLawExponent

      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:), pointer :: layerThicknessFraction
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:,:), pointer :: flowParamA
      real (kind=RKIND), dimension(:), pointer :: effectiveViscosity
      real (kind=RKIND), dimension(:), pointer :: stiffnessFactor

      type (field1dReal), pointer :: meanFlowParamAVar
      real (kind=RKIND), dimension(:), pointer :: meanFlowParamA

      integer, pointer :: nVertLevels
      integer, pointer :: nCells

      integer :: iCell

      real(kind=RKIND) :: eEff

      err = 0

      call mpas_pool_get_array(velocityPool, 'xvelmean', xvelmean)
      call mpas_pool_get_array(velocityPool, 'yvelmean', yvelmean)

      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', con

      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye

      call mpas_pool_get_array(velocityPool, 'exx', exx)
      call mpas_pool_get_array(velocityPool, 'eyy', eyy)
      call mpas_pool_get_array(velocityPool, 'dudy', dudy)
      call mpas_pool_get_array(velocityPool, 'dvdx', dvdx)
      call mpas_pool_get_array(velocityPool, 'exy', exy)
      call mpas_pool_get_array(velocityPool, 'eTheta', eTheta)
      call mpas_pool_get_array(velocityPool, 'eMax', eMax)
      call mpas_pool_get_array(velocityPool, 'eMin', eMin)

      call mpas_pool_get_array(velocityPool, 'tauxx', tauxx)
      call mpas_pool_get_array(velocityPool, 'tauyy', tauyy)
      call mpas_pool_get_array(velocityPool, 'tauxy', tauxy)
      call mpas_pool_get_array(velocityPool, 'tauMax', tauMax)
      call mpas_pool_get_array(velocityPool, 'tauMin', tauMin)

      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA)
      call mpas_pool_get_array(velocityPool, 'stiffnessFactor', stiffnes

      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'effectiveViscosity', effec

      call mpas_pool_get_field(scratchPool, 'meanFlowParamA', meanFlowPa
      call mpas_allocate_scratch_field(meanFlowParamAVar, .true.)
      meanFlowParamA => meanFlowParamAVar % array

      ! Calculate strain rates
      call li_compute_gradient_2d(meshPool, xvelmean, exx, dudy, err_tmp
      err = ior(err, err_tmp)

      call li_compute_gradient_2d(meshPool, yvelmean, dvdx, eyy, err_tmp
      err = ior(err, err_tmp)

      exy = 0.5_RKIND * (dudy + dvdx)

      ! Calculate principal strain rate angle
      eTheta = 0.5_RKIND * atan( (2.0_RKIND * exy) / (exx - eyy + 1.0e-4

      ! Calculate principal strain rates
      eMax = 0.5_RKIND * (exx + eyy) + sqrt( (0.5_RKIND * (exx - eyy))**
      eMin = 0.5_RKIND * (exx + eyy) - sqrt( (0.5_RKIND * (exx - eyy))**

      call li_calculate_flowParamA(meshPool, temperature, thickness, flo
      err = ior(err, err_tmp)

      ! calculate the depth-averaged flow parameter A
      do iCell = 1, nCells
         meanFlowParamA(iCell) = sum(flowParamA(:,iCell) * layerThicknes
      enddo

      ! calculate effective viscosity from strain rate and flow param.
      do iCell = 1, nCells
         eEff = sqrt(0.5_RKIND * (eMax(iCell)**2.0_RKIND + eMin(iCell)**
         if ( (eEff == 0.0_RKIND) .or. (meanFlowParamA(iCell) == 0.0_RKI
            effectiveViscosity(iCell) = 0.0_RKIND
         else
            effectiveViscosity(iCell) = &
            0.5_RKIND*stiffnessFactor(iCell)*meanFlowParamA(iCell)**(-1.
            eEff**((1.0_RKIND-config_flowLawExponent)/config_flowLawExpo
         endif
      enddo

      ! calculate deviatoric stresses
      tauxx(:) = 2.0_RKIND*effectiveViscosity(:)*exx(:)
      tauyy(:) = 2.0_RKIND*effectiveViscosity(:)*eyy(:)
      tauxy(:) = 2.0_RKIND*effectiveViscosity(:)*exy(:)

      ! calculate principal stresses
      tauMin(:) = (tauxx(:)+tauyy(:))/2.0_RKIND - sqrt(((tauxx(:)-tauyy(
      tauMax(:) = (tauxx(:)+tauyy(:))/2.0_RKIND + sqrt(((tauxx(:)-tauyy(

      call mpas_deallocate_scratch_field(meanFlowParamAVar, .true.)

   !--------------------------------------------------------------------
   end subroutine calculate_strain_rates_and_stresses

!***********************************************************************
!
!  routine limit_fast_ice
!
!> \brief  Limits maximum ice velocity
!> \author Matt Hoffman, Trevor Hillebrand
!> \date   March 2018, updated Jan 2023
!> \details
!>  Inspired by BISICLES/Dan Martin and Penn State Ice Sheet model.  Cou
!
!-----------------------------------------------------------------------

   subroutine limit_fast_ice(meshPool, uReconstructX, uReconstructY, nor

      use li_mask

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      real(kind=RKIND), dimension(:,:), intent(inout) :: uReconstructX
      real(kind=RKIND), dimension(:,:), intent(inout) :: uReconstructY
      real(kind=RKIND), dimension(:,:), intent(inout) :: normalVelocity
      type (mpas_pool_type), intent(inout) :: geometryPool

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      real(kind=RKIND), pointer :: config_unrealistic_velocity
      integer, pointer :: nCells, nEdges, nVertInterfaces
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer :: iCell, iEdge, cell1, cell2, iInt
      integer :: cellCount
      real(kind=RKIND), dimension(:), allocatable :: scaling_factor
      real(kind=RKIND) :: maxVeloHere
      real(kind=RKIND), dimension(:), allocatable :: v1, v2

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_unrealistic_velocity'
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertInt
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)

      allocate(scaling_factor(nCells + 1))
      scaling_factor(:) = 1.0_RKIND

      allocate(v1(nVertInterfaces))
      allocate(v2(nVertInterfaces))

      ! Make sure we aren't going to divide by zero
      if (config_unrealistic_velocity <= 0.0_RKIND) then
         call mpas_log_write("Invalid value of $r set for config_unreali
            realArgs=(/config_unrealistic_velocity/))
         err = 1
      endif

      cellCount = 0
      do iCell = 1, nCells
         maxVeloHere = maxval(sqrt(uReconstructX(:,iCell)**2 + uReconstr
         if (maxVeloHere > config_unrealistic_velocity) then
            scaling_factor(iCell) = config_unrealistic_velocity / maxVel
            cellCount = cellCount + 1
         endif
      end do

      ! normalVelocity is the average of the velocity at the two neighbo
      ! cell centers, due to the Voronoi definition of edges being halfw
      ! neighoring cell centers.
      ! Note that technically is true only for the component of velocity
      ! Rather than recalculate that velocity component, make the assump
      ! scaling applied here is independent of direction (which is fair 
      ! arbitrary nature of the max operation).
      ! Thus, we can make use of the following relations,
      ! with n being the normal velocity, v1 and v2 being the velocity
      ! at the two neighboring cell centers, and s1 and s2 being the sca
      ! factor at the two cells, assumed constant with depth.
      ! Original normal velocity: n = 0.5 * (v1 + v2)
      ! New normal velocity: n' = 0.5 * (s1*v1 + s1*v2)
      ! We don't want to recalculate the new n from the scaled neighbori
      ! velocities, so instead we calculate a scaling factor for the edg
      ! n'/n = 0.5*(s1*v1 + s2*v2) / (0.5*(v1 + v2))
      ! thus:
      ! n' = n * (s1*v1 + s2*v2) / (v1 + v2)
      ! (Note that one of s1 or s2 may be 1.0)
      ! As applied below, v1 and v2 vary with depth, but s1 and s2 do no
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)
         if ((scaling_factor(cell1) < 1.0_RKIND) .or. &
             (scaling_factor(cell2) < 1.0_RKIND)) then
            v1(:) = sqrt(uReconstructX(:,cell1)**2 + uReconstructY(:,cel
            v2(:) = sqrt(uReconstructX(:,cell2)**2 + uReconstructY(:,cel
            do iInt = 1, nVertInterfaces
               if (v1(iInt) + v2(iInt) > 0.0_RKIND) then  ! make sure we
                  normalVelocity(iInt,iEdge) = normalVelocity(iInt,iEdge
                     (scaling_factor(cell1) * v1(iInt) + scaling_factor(
               endif
            enddo
         endif
      enddo

      ! Now actually scale the cell center velocities after we finished 
      ! fields in their unaltered state for the edge velocity adjustment
      do iInt = 1, nVertInterfaces
         uReconstructX(iInt,:) = uReconstructX(iInt,:) * scaling_factor(
         uReconstructY(iInt,:) = uReconstructY(iInt,:) * scaling_factor(
      end do

      if (cellCount > 0) then
         call mpas_log_write("Limited velocity in $i cells to $r m/s.", 
            intArgs=(/cellCount/), realArgs=(/config_unrealistic_velocit
      endif

      deallocate(scaling_factor)
      deallocate(v1)
      deallocate(v2)

   !--------------------------------------------------------------------
   end subroutine limit_fast_ice

!***********************************************************************
!
!  routine save_fem_grid_masks
!
!> \brief  Saves the masks an external dycore's FEM grid is generated fr
!> \author Xylar Asay-Davis
!> \date   October 2026
!> \details
!>  li_velocity_solve compares the current masks with these copies to de
!>  whether the FEM grid needs to be generated again.
!
!-----------------------------------------------------------------------

   subroutine save_fem_grid_masks(vertexMask, cellMask, dirichletVelocit

      use li_mask

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, dimension(:), intent(in) :: vertexMask
      integer, dimension(:), intent(in) :: cellMask
      integer, dimension(:,:), intent(in) :: dirichletVelocityMask

      if (allocated(femVertexDynamicMask)) then
         deallocate(femVertexDynamicMask, femCellDynamicMask, femDirichl
      endif
      allocate(femVertexDynamicMask(size(vertexMask)))
      allocate(femCellDynamicMask(size(cellMask)))
      allocate(femDirichletMask(size(dirichletVelocityMask, 1), size(dir

      femVertexDynamicMask(:) = li_mask_is_dynamic_ice_int(vertexMask)
      femCellDynamicMask(:) = li_mask_is_dynamic_ice_int(cellMask)
      femDirichletMask(:,:) = dirichletVelocityMask(:,:)

   !--------------------------------------------------------------------
   end subroutine save_fem_grid_masks

!***********************************************************************

end module li_velocity

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
