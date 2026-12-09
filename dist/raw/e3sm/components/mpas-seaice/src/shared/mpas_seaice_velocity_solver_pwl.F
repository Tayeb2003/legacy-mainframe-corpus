!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_velocity_solver_pwl
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

module seaice_velocity_solver_pwl

  use mpas_derived_types
  use mpas_pool_routines
  use mpas_timer

  implicit none

  private
  save

  public :: &
       seaice_init_velocity_solver_pwl

contains

!-----------------------------------------------------------------------
! Initialization
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_velocity_solver_pwl
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_velocity_solver_pwl(domain)!{{{

    use seaice_numerics, only: &
         seaice_solve_linear_basis_system

    use seaice_mesh, only: &
         seaice_wrapped_index, &
         seaice_calc_local_coords

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    type(block_type), pointer :: &
         blockPtr

    logical, pointer :: &
         on_a_sphere, &
         config_rotate_cartesian_grid

    real(kind=RKIND), pointer :: &
         sphere_radius

    type(MPAS_pool_type), pointer :: &
         meshPool, &
         velocityVariationalPool

    integer, pointer :: &
         nCells, &
         maxEdges

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         verticesOnCell, &
         cellsOnVertex, &
         edgesOnCell

    real(kind=RKIND), dimension(:), pointer :: &
         xVertex, &
         yVertex, &
         zVertex, &
         xCell, &
         yCell, &
         zCell, &
         areaCell, &
         dvEdge

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         basisGradientU, &
         basisGradientV, &
         basisIntegralsMetric, &
         basisIntegralsU, &
         basisIntegralsV

    real(kind=RKIND) :: &
         xPWLCentre, &
         yPWLCentre, &
         alphaPWL, &
         a, b, c, s, &
         basisIntegral, &
         basisIntegralsMetricSubCell, &
         basisSubAreaSum

    integer :: &
         iCell, &
         iVertexOnCell, &
         iEdgeOnCell, &
         iEdge, &
         iVertexOnCell1, &
         iVertexOnCell2, &
         iSubCell, &
         iBasisVertex, &
         iGradientVertex, &
         iSubCell1, &
         iSubCell2, &
         iStressVertex, &
         iVelocityVertex, &
         subCellTypeStress, &
         subCellTypeVelocity

    real(kind=RKIND), dimension(3,3) :: &
         leftMatrix

    real(kind=RKIND), dimension(3) :: &
         rightHandSide, &
         solutionVector

    real(kind=RKIND), dimension(:,:), allocatable :: &
         xLocal, &
         yLocal, &
         subBasisGradientU, &
         subBasisGradientV, &
         subBasisConstant, &
         subCellgradientU, &
         subCellgradientV

    real(kind=RKIND), dimension(:), allocatable :: &
         basisSubArea
call MPAS_pool_get_config(domain % configs, "config_rotate_cartesian_gri

    blockPtr => domain % blocklist
    do while (associated(blockPtr))

       call MPAS_pool_get_subpool(blockPtr % structs, "mesh", meshPool)
       call MPAS_pool_get_subpool(blockPtr % structs, "velocity_variatio

       call MPAS_pool_get_config(meshPool, "on_a_sphere", on_a_sphere)
       call MPAS_pool_get_config(meshPool, "sphere_radius", sphere_radiu

       call MPAS_pool_get_dimension(meshPool, "nCells", nCells)
       call MPAS_pool_get_dimension(meshPool, "maxEdges", maxEdges)

       call MPAS_pool_get_array(meshPool, "nEdgesOnCell", nEdgesOnCell)
       call MPAS_pool_get_array(meshPool, "verticesOnCell", verticesOnCe
       call MPAS_pool_get_array(meshPool, "edgesOnCell", edgesOnCell)
       call MPAS_pool_get_array(meshPool, "xVertex", xVertex)
       call MPAS_pool_get_array(meshPool, "yVertex", yVertex)
       call MPAS_pool_get_array(meshPool, "zVertex", zVertex)
       call MPAS_pool_get_array(meshPool, "xCell", xCell)
       call MPAS_pool_get_array(meshPool, "yCell", yCell)
       call MPAS_pool_get_array(meshPool, "zCell", zCell)
       call MPAS_pool_get_array(meshPool, "areaCell", areaCell)
       call MPAS_pool_get_array(meshPool, "dvEdge", dvEdge)

       call MPAS_pool_get_array(velocityVariationalPool, "basisGradientU
       call MPAS_pool_get_array(velocityVariationalPool, "basisGradientV
       call MPAS_pool_get_array(velocityVariationalPool, "basisIntegrals
       call MPAS_pool_get_array(velocityVariationalPool, "basisIntegrals
       call MPAS_pool_get_array(velocityVariationalPool, "basisIntegrals

       call mpas_timer_start("variational calc_local_coords")
       allocate(xLocal(maxEdges,nCells))
       allocate(yLocal(maxEdges,nCells))

       call seaice_calc_local_coords(&
            xLocal, &
            yLocal, &
            nCells, &
            nEdgesOnCell, &
            verticesOnCell, &
            xVertex, &
            yVertex, &
            zVertex, &
            xCell, &
            yCell, &
            zCell, &
            config_rotate_cartesian_grid, &
            on_a_sphere)
       call mpas_timer_stop("variational calc_local_coords")

       allocate(subBasisGradientU(maxEdges,3))
       allocate(subBasisGradientV(maxEdges,3))
       allocate(subBasisConstant(maxEdges,3))
       allocate(subCellgradientU(maxEdges,maxEdges))
       allocate(subCellgradientV(maxEdges,maxEdges))
       allocate(basisSubArea(maxEdges))

       ! loop over cells
       do iCell = 1, nCells

          alphaPWL = 1.0_RKIND / real(nEdgesOnCell(iCell),RKIND)

          ! determine cell centre for piecewise linear basis
          xPWLCentre = 0.0_RKIND
          yPWLCentre = 0.0_RKIND

          do iVertexOnCell = 1, nEdgesOnCell(iCell)

             xPWLCentre = xPWLCentre + alphaPWL * xLocal(iVertexOnCell,i
             yPWLCentre = yPWLCentre + alphaPWL * yLocal(iVertexOnCell,i

          enddo ! iVertexOnCell

          ! calculate the area of the subcells
          basisSubAreaSum = 0.0_RKIND

          do iSubCell = 1, nEdgesOnCell(iCell)

             iEdge = edgesOnCell(iSubCell,iCell)
             iVertexOnCell1 = seaice_wrapped_index(iSubCell - 1, nEdgesO
             iVertexOnCell2 = iSubCell

             c = dvEdge(iEdge)
             a = sqrt((xLocal(iVertexOnCell1,iCell) - xPWLCentre)**2 + &
                  (yLocal(iVertexOnCell1,iCell) - yPWLCentre)**2)
             b = sqrt((xLocal(iVertexOnCell2,iCell) - xPWLCentre)**2 + &
                  (yLocal(iVertexOnCell2,iCell) - yPWLCentre)**2)

             s = (a + b + c) * 0.5_RKIND

             ! Heron's formula
             basisSubArea(iSubCell) = sqrt(s * (s-a) * (s-b) * (s-c))

             basisSubAreaSum = basisSubAreaSum + basisSubArea(iSubCell)

          enddo ! iSubCell

          ! ensure sum of subareas equals the area of the cell
          basisSubArea(:) = basisSubArea(:) * (areaCell(iCell) / basisSu

          ! calculate the linear basis on the sub triangle
          do iSubCell = 1, nEdgesOnCell(iCell)

             iVertexOnCell1 = seaice_wrapped_index(iSubCell - 1, nEdgesO
             iVertexOnCell2 = iSubCell

             ! set up left hand matrix
             leftMatrix(1,1) = xLocal(iVertexOnCell1,iCell) - xPWLCentre
             leftMatrix(1,2) = yLocal(iVertexOnCell1,iCell) - yPWLCentre
             leftMatrix(1,3) = 1.0_RKIND

             leftMatrix(2,1) = xLocal(iVertexOnCell2,iCell) - xPWLCentre
             leftMatrix(2,2) = yLocal(iVertexOnCell2,iCell) - yPWLCentre
             leftMatrix(2,3) = 1.0_RKIND

             leftMatrix(3,1) = 0.0_RKIND
             leftMatrix(3,2) = 0.0_RKIND
             leftMatrix(3,3) = 1.0_RKIND

             ! first basis
             rightHandSide(1) = 1.0_RKIND
             rightHandSide(2) = 0.0_RKIND
             rightHandSide(3) = 0.0_RKIND

             call seaice_solve_linear_basis_system(leftMatrix, rightHand

             subBasisGradientU(iSubCell,1) = solutionVector(1)
             subBasisGradientV(iSubCell,1) = solutionVector(2)
             subBasisConstant(iSubCell,1)  = solutionVector(3)

             ! second basis
             rightHandSide(1) = 0.0_RKIND
             rightHandSide(2) = 1.0_RKIND
             rightHandSide(3) = 0.0_RKIND

             call seaice_solve_linear_basis_system(leftMatrix, rightHand

             subBasisGradientU(iSubCell,2) = solutionVector(1)
             subBasisGradientV(iSubCell,2) = solutionVector(2)
             subBasisConstant(iSubCell,2)  = solutionVector(3)

             ! third basis
             subBasisGradientU(iSubCell,3) = -subBasisGradientU(iSubCell
             subBasisGradientV(iSubCell,3) = -subBasisGradientV(iSubCell
             subBasisConstant(iSubCell,3)  = 1.0_RKIND - subBasisConstan

          enddo ! iSubCell

          ! use the linear sub area basis to calculate the PWL basis
          do iBasisVertex = 1, nEdgesOnCell(iCell)

             ! loop over subcells
             do iSubCell = 1, nEdgesOnCell(iCell)

                ! array (index of the basis vertex, subarea value)
                subCellGradientU(iBasisVertex,iSubCell) = subBasisGradie
                subCellGradientV(iBasisVertex,iSubCell) = subBasisGradie

                if (iSubCell == seaice_wrapped_index(iBasisVertex + 1, n

                   subCellGradientU(iBasisVertex,iSubCell) = subCellGrad
                   subCellGradientV(iBasisVertex,iSubCell) = subCellGrad

                else if (iSubCell == iBasisVertex) then

                   subCellGradientU(iBasisVertex,iSubCell) = subCellGrad
                   subCellGradientV(iBasisVertex,iSubCell) = subCellGrad

                endif

             enddo ! iSubCell

          enddo ! iEdgeOnCell

          ! calculate the gradients at the cell corners
          do iBasisVertex = 1, nEdgesOnCell(iCell)

             do iGradientVertex = 1, nEdgesOnCell(iCell)

                iSubCell1 = iGradientVertex
                iSubCell2 = seaice_wrapped_index(iGradientVertex + 1, nE

                basisGradientU(iBasisVertex,iGradientVertex,iCell) = &
                     0.5_RKIND * (subCellGradientU(iBasisVertex,iSubCell
                basisGradientV(iBasisVertex,iGradientVertex,iCell) = &
                     0.5_RKIND * (subCellGradientV(iBasisVertex,iSubCell

             enddo ! iGradientVertex

          enddo ! iBasisVertex

          ! calculate the basis integrals
          do iStressVertex = 1, nEdgesOnCell(iCell)
             do iVelocityVertex = 1, nEdgesOnCell(iCell)

                basisIntegralsU(iStressVertex,iVelocityVertex,iCell) = 0
                basisIntegralsV(iStressVertex,iVelocityVertex,iCell) = 0

                do iSubCell = 1, nEdgesOnCell(iCell)

                   if (iSubCell == iStressVertex .or. iSubCell == seaice
                      basisIntegral = ((alphaPWL + 1) * basisSubArea(iSu
                   else
                      basisIntegral = ( alphaPWL      * basisSubArea(iSu
                   endif

                   basisIntegralsU(iStressVertex,iVelocityVertex,iCell) 
                        subCellGradientU(iVelocityVertex,iSubCell) * bas

                   basisIntegralsV(iStressVertex,iVelocityVertex,iCell) 
                        subCellGradientV(iVelocityVertex,iSubCell) * bas

                enddo ! iSubCell

             enddo ! iVelocityVertex
          enddo ! iStressVertex

          ! basis integrals for the metric terms
          do iStressVertex = 1, nEdgesOnCell(iCell)
             do iVelocityVertex = 1, nEdgesOnCell(iCell)

                basisIntegralsMetric(iStressVertex,iVelocityVertex,iCell

                do iSubCell = 1, nEdgesOnCell(iCell)

                   ! determine stress subcell type
                   if (iSubCell == seaice_wrapped_index(iStressVertex + 
                      subCellTypeStress = 1
                   else if (iSubCell == iStressVertex) then
                      subCellTypeStress = 2
                   else
                      subCellTypeStress = 3
                   endif

                   ! determine velocity subcell type
                   if (iSubCell == seaice_wrapped_index(iVelocityVertex 
                      subCellTypeVelocity = 1
                   else if (iSubCell == iVelocityVertex) then
                      subCellTypeVelocity = 2
                   else
                      subCellTypeVelocity = 3
                   endif

                   ! set the subcell integral value
                   if      ((subCellTypeStress == 1 .and. subCellTypeVel
                        (subCellTypeStress == 2 .and. subCellTypeVelocit

                      basisIntegralsMetricSubCell = 2.0_RKIND * alphaPWL

                   else if ((subCellTypeStress == 1 .and. subCellTypeVel
                        (subCellTypeStress == 2 .and. subCellTypeVelocit

                      basisIntegralsMetricSubCell = 2.0_RKIND * alphaPWL

                   else if ((subCellTypeStress == 1 .and. subCellTypeVel
                        (subCellTypeStress == 3 .and. subCellTypeVelocit
                        (subCellTypeStress == 2 .and. subCellTypeVelocit
                        (subCellTypeStress == 3 .and. subCellTypeVelocit

                      basisIntegralsMetricSubCell = 2.0_RKIND * alphaPWL

                   else if  (subCellTypeStress == 3 .and. subCellTypeVel

                      basisIntegralsMetricSubCell = 2.0_RKIND * alphaPWL

                   end if

                   basisIntegralsMetricSubCell = basisIntegralsMetricSub
                        basisSubArea(iSubCell) / 12.0_RKIND

                   basisIntegralsMetric(iStressVertex,iVelocityVertex,iC
                        basisIntegralsMetric(iStressVertex,iVelocityVert
                        basisIntegralsMetricSubCell

                enddo ! iSubCell

             enddo ! iVelocityVertex
          enddo ! iStressVertex

       enddo ! iCell

       deallocate(subBasisGradientU)
       deallocate(subBasisGradientV)
       deallocate(subBasisConstant)
       deallocate(subCellgradientU)
       deallocate(subCellgradientV)
       deallocate(basisSubArea)

       blockPtr => blockPtr % next
    enddo

  end subroutine seaice_init_velocity_solver_pwl!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  pwl_basis_gradient
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  function pwl_basis_gradient(&
       nEdgesOnCell, &
       basisGradient, &
       alphaPWL, &
       basisVertexOnCell, &
       iSubCell) &
       result(grad)!{{{

    use seaice_mesh, only: &
         seaice_wrapped_index

    integer, intent(in) :: &
         nEdgesOnCell, &      !< Input:
         basisVertexOnCell, & !< Input: basis function vertex
         iSubCell             !< Input: subcell to calculate

    real(kind=RKIND), intent(in) :: &
         alphaPWL !< Input:

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         basisGradient !< Input:

    real(kind=RKIND) :: grad

    grad = basisGradient(1,iSubCell) * &
           (alphaPWL + merge(1.0_RKIND, 0.0_RKIND, iSubCell == basisVert
           basisGradient(2,iSubCell) * &
           (alphaPWL + merge(1.0_RKIND, 0.0_RKIND, iSubCell == seaice_wr

  end function pwl_basis_gradient!}}}

!-----------------------------------------------------------------------

end module seaice_velocity_solver_pwl
