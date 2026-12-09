! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!***********************************************************************
!
!  mpas_rbf_interpolation
!
!> \brief   MPAS Radial basis function interpolation module
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This module provides routines for performing interpolation with radia
!> It performs interpolation of scalar and vector functions in 2 and 3 d
!
!-----------------------------------------------------------------------
module mpas_rbf_interpolation
   use mpas_dmpar
   use mpas_derived_types
   use mpas_vector_operations

   implicit none
   private
   save

   ! Initialize the geometry that will be useful from interpolation
  public :: mpas_rbf_interp_initialize

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  ! Routines for perofrming interpolation in 2D (including Jacobian and 
  !  at locations that vary using a function that is fixed.  This is use
  !  for finding the location on the the RBF reconstruction of a functio
  !  (e.g., a height field) that minimizes the distance to a point in 3D
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  public :: mpas_rbf_interp_loc_2D_sca_const_comp_coeffs, &
    mpas_rbf_interp_loc_2D_sca_lin_comp_coeffs, &
    mpas_rbf_interp_loc_2D_sca_const_eval_with_derivs, &
    mpas_rbf_interp_loc_2D_sca_lin_eval_with_derivs

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  ! Routines for computing scalar interpolaiton coefficients in 3D (copl
  !  in 3D) with support for either constant or constant and linear basi
  !  functions in addition to RBFs.  In constrast to the two subroutines
  !  above, these coefficients are valid for computing the value of the
  !  interpolant at a fixe point in space using function values that may
  !  vary (e.g., in time) at each of the interpolation "source" points.
  !  The last 3 routines can be used to compute coefficients for imposin
  !  and Dirichlet boundary conditions.
  ! Pseudocode for function reconstruction at the destinationPoint is as
  !  Dirichlet:  functionAtDestination = sum(functionAtSources*dirichlet
  !  Neumann:    functionAtDestination = sum(functionOrDerivAtSources*ne
  !    where functionOrDerivAtSource = functionAtSources where .not.(isI
  !                                  = functionNormalDerivAtSources wher
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  public :: mpas_rbf_interp_func_3D_sca_const_dir_comp_coeffs, &
    mpas_rbf_interp_func_3D_plane_sca_lin_dir_comp_coeffs, &
    mpas_rbf_interp_func_3D_sca_lin_dir_comp_coeffs, &
    mpas_rbf_interp_func_3D_sca_const_dir_neu_comp_coeffs, &
    mpas_rbf_interp_func_3D_plane_sca_lin_dir_neu_comp_coeffs, &
    mpas_rbf_interp_func_3D_sca_lin_dir_neu_comp_coeffs

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  ! Routines for computing vector interpolaiton coefficients in 3D (copl
  !  in 3D) with support for only constant basis functions in addition t
  !  (Linear basis functions can cause problems: a linear vortex flow u 
  !  cannot be reconstructed from vectors that are only normal to the ce
  !  Therefore, we don't support them). As with the scalar 3D subroutine
  !  above, these coefficients are valid for computing the value of the
  !  interpolant at a fixe point in space using function values that may
  !  vary (e.g., in time) at each of the interpolation "source" points.
  !  The user supplies to these routines a set of sourcePoints and unitV
  !  as well as a destinationPoint and, for the last 2 routines, flags f
  !  which points are tangent to the interface and which of the supplied
  !  is the normal at the corresponding point.
  !
  ! The first two routines compute coefficients that can be used to inte
  !  a vector function to the destination point given "function dot unit
  !  at each source point.  These routines are useful, for example, for 
  !  the full vector velocity at cell centers from the normal components
  !  at cell faces (or cell edges in 2D), or for computing the full velo
  !  immersed boundary image point based on the normal velocity at sever
  !  the full velocity at boundary points (e.g., a no-slip boundary cond
  !
  ! The last two routines compute coefficients that can be used to inter
  !  a vector function to the destination point given "function dot unit
  !  at non-tangent source point and "dFunction/dn dot unitVector" value
  !  tangent source point.  These routines are useful, for example, for 
  !  full velocity at an immersed boundary image point based on the norm
  !  several faces, the normal velocity at boundary points (e.g., u dot 
  !  no-penetration boundary condition on a fixed boundary), and the nor
  !  of the tangential components of velocity at the boundary points (e.
  !  boundary condition).
  ! Pseudocode for function reconstruction at the destinationPoint is as
  !  dirichlet:  functionAtDestination_i = sum_j(functionDotUnitVectorAt
  !    for i = x,y,z
  !  tangentNeumann:    functionAtDestination_i &
  !    = sum_(j where .not isTangent) (functionDotUnitVectorAtSources_j*
  !    + sum_(j where isTangent) ((dFunction/dn dot UnitVector)_j*coeffi
  !    for i = x,y,z
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  public :: mpas_rbf_interp_func_3D_vec_const_dir_comp_coeffs, &
    mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs!, &
    !mpas_rbf_interp_func_3D_vec_const_tan_neu_comp_coeffs, &
    !mpas_rbf_interp_func_3D_plane_vec_const_tan_neu_comp_coeffs

  contains


!***********************************************************************
!
!  routine mpas_rbf_interp_initialize
!
!> \brief   MPAS RBF interpolation initialization routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine computes geometric fields that will be potentially usefu
!> the interpolation routines.
!> Input: the grid
!> Output:
!>      edgeNormalVector - the unit vector at the center of each edge ta
!>      cellTangentPlane - 2 orthogonal unit vectors in the tangent plan
!>                         The first unit vector is chosen to point towa
!>                         edge on the cell.
!>      localVerticalUnitVectors - the unit normal vector of the tangent
!>                         of each cell
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_initialize(meshPool)!{{{

    implicit none

    type (mpas_pool_type), intent(inout) :: meshPool  !< Input/Output: G

    call mpas_initialize_vectors(meshPool)

  end subroutine mpas_rbf_interp_initialize!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_loc_2D_sca_const_comp_coeffs
!
!> \brief   MPAS 2D scalar constant interpolation coefficient routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 2D that can be u
!>  This is useful for finding the location on the RBF reconstruction of
!>  to a point in 3D space. The reconstruction is performed with basis f
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   coeffCount - the size of coefficients, must be at least pointCount 
!>   points - the location of the "source" points in the 2D space where 
!>     the function are known
!>   fieldValues - the values of the function of interest at the points
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   coefficients - the coefficients needed to perform interpolation of 
!>     at destination points yet to be specified       
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_loc_2D_sca_const_comp_coeffs(pointCount, co
    points, fieldValues, alpha, coefficients)
 
    integer, intent(in) :: pointCount !< Input: Number of points
    integer, intent(in) :: coeffCount !< Input: Number of coefficients
    real(kind=RKIND), dimension(pointCount,2), intent(in) :: points !< I
    real(kind=RKIND), dimension(pointCount), intent(in) :: fieldValues !
    real(kind=RKIND), intent(in) :: alpha !< Input: Charachteristic leng
    real(kind=RKIND), dimension(coeffCount), intent(out) :: coefficients

    integer :: i, j, matrixSize
    real(kind=RKIND), dimension(pointCount+1,pointCount+1) :: matrix
    real(kind=RKIND), dimension(pointCount+1) :: rhs
    integer, dimension(pointCount+1) :: pivotIndices
    real(kind=RKIND) :: rSquared

    matrixSize = pointCount+1
    coefficients = 0.0
    matrix = 0.0
    rhs = 0.0

    rhs(1:pointCount) = fieldValues

    do j=1,pointCount
      do i=j,pointCount
        rSquared = sum((points(j,:) - points(i,:))**2)/alpha**2
        matrix(i,j) = evaluate_rbf(rSquared)
        matrix(j,i) = matrix(i,j)
      end do
    end do
    do j=1,pointCount
      matrix(pointCount+1,j) = 1.0
      matrix(j,pointCount+1) = 1.0
    end do

    call mpas_legs(matrix(1:matrixSize,1:matrixSize), matrixSize, rhs(1:
      coefficients(1:matrixSize), pivotIndices(1:matrixSize))

  end subroutine mpas_rbf_interp_loc_2D_sca_const_comp_coeffs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_loc_2D_sca_lin_comp_coeffs
!
!> \brief   MPAS 2D scalar linear interpolation coefficient routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine computes interpolation coefficients in 2D that can be us
!>  reconstruct a given scalar function at varying locations. This is us
!>  for finding the location on the the RBF reconstruction of a function
!>  (e.g., a height field) that minimizes the distance to a point in 3D 
!>  The reconstruction is performed with basis functions that are RBFs p
!>  and linear 
!> Input:
!>  pointCount - the number of "source" points and functionValues suppli
!>  coeffCount - the size of coefficients, must be at least pointCount +
!>  points - the location of the "source" points in the 2D space where t
!>    the function are known
!>  fieldValues - the values of the function of interest at the points
!>  alpha - a constant that give the characteristic length scale of the 
!>    should be on the order of the distance between points
!> Output:
!>  coefficients - the coefficients needed to perform interpolation of t
!>    at destination points yet to be specified
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_loc_2D_sca_lin_comp_coeffs(pointCount, coef
    points, fieldValues, alpha, coefficients)
 
    integer, intent(in) :: pointCount !< Input: Number of points
    integer, intent(in) :: coeffCount !< Input: Number of coefficients
    real(kind=RKIND), dimension(pointCount,2), intent(in) :: points !< I
    real(kind=RKIND), dimension(pointCount), intent(in) :: fieldValues !
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(coeffCount), intent(out) :: coefficients

    integer :: i, j, matrixSize
    real(kind=RKIND), dimension(pointCount+3,pointCount+3) :: matrix
    real(kind=RKIND), dimension(pointCount+3) :: rhs
    integer, dimension(pointCount+3) :: pivotIndices
    real(kind=RKIND) :: rSquared

    coefficients = 0.0
    matrix = 0.0
    rhs = 0.0

    rhs(1:pointCount) = fieldValues

    do j=1,pointCount
      do i=j,pointCount
        rSquared = sum((points(j,:) - points(i,:))**2)/alpha**2
        matrix(i,j) = evaluate_rbf(rSquared)
        matrix(j,i) = matrix(i,j)
      end do
    end do
    matrixSize = pointCount+3
    do j=1,pointCount
      matrix(pointCount+1,j) = 1.0
      matrix(pointCount+2,j) = points(j,1)
      matrix(pointCount+3,j) = points(j,2)
      matrix(j,pointCount+1:pointCount+3) = matrix(pointCount+1:pointCou
    end do
    call mpas_legs(matrix(1:matrixSize,1:matrixSize), matrixSize, rhs(1:
      coefficients(1:matrixSize), pivotIndices(1:matrixSize))

  end subroutine mpas_rbf_interp_loc_2D_sca_lin_comp_coeffs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_loc_2D_sca_const_eval_with_derivs
!
!> \brief   MPAS 2D scalar constant evaulation routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine evalutes a scalar function in 2D using coefficients com
!>   rbfInterp_loc_2D_sca_const_compCoeffs.  This 
!>   function can be called repeatedly with different destination points
!>   to quickly evaluate the interpolating function using the same
!>   coefficients.  This is useful for finding the location on the the 
!>   RBF reconstruction of a function (e.g., a height field) that minimi
!>   the distance to a point in 3D space. The reconstruction is performe
!>   with basis functions that are RBFs and constant 
!>  Input:
!>   fieldCount - the number fields to be evaluated.  This is useful for
!>     for example, the x-, y- and z-components of a vector field at the
!>     point in 2D
!>   coeffCount - the size of coefficients, must be at least pointCount 
!>   pointCount - the number of "source" points and functionValues suppl
!>   coefficients - the coefficients needed to perform interpolation of 
!>     at the evaluationPoint
!>   evaluationPoint - the point in 2D where the function is to be recon
!>   points - the location of the "source" points in the 2D space where 
!>     the function are known
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   derivs - the value of the function, the 2 components of its Jacobia
!>     the 3 unique components of its Hessian at the evaluationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_loc_2D_sca_const_eval_with_derivs(fieldCoun
    pointCount, coefficients, evaluationPoint, points, alpha, derivs)
    integer, intent(in) :: fieldCount !< Input: Number of fields
    integer, intent(in) :: coeffCount !< Input: Number of coefficients
    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(coeffCount, fieldCount), intent(in) :: c
    real(kind=RKIND), dimension(2), intent(in) :: evaluationPoint !< Inp
    real(kind=RKIND), dimension(pointCount,2), intent(in) :: points !< I
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt

    real(kind=RKIND), dimension(6,fieldCount), intent(out) :: derivs !< 

    integer :: pointIndex
    real(kind=RKIND) :: x, y, rSquared, rbfValue, rbfDerivOverR, rbfSeco

    derivs = 0.0
    do pointIndex = 1, pointCount
      x = (evaluationPoint(1) - points(pointIndex,1))
      y = (evaluationPoint(2) - points(pointIndex,2))
      rSquared = x**2 + y**2
      call mpas_evaluate_rbf_and_derivs(rSquared/alpha**2,  rbfValue, rb
      rbfDerivOverR = rbfDerivOverR/alpha**2
      rbfSecondDeriv = rbfSecondDeriv/alpha**2
      if(rSquared/alpha**2 < 1e-7) then
        ! terms 2,3 and 5 are zero by radial symmetry of the RBF
        derivs(1,:) = derivs(1,:) + coefficients(pointIndex,:)*rbfValue
        derivs(4,:) = derivs(4,:) + coefficients(pointIndex,:)*rbfSecond
        derivs(6,:) = derivs(6,:) + coefficients(pointIndex,:)*rbfSecond
      else
        call mpas_evaluate_rbf_and_derivs(rSquared,  rbfValue, rbfDerivO
        derivs(1,:) = derivs(1,:) + coefficients(pointIndex,:)*rbfValue
        derivs(2,:) = derivs(2,:) + coefficients(pointIndex,:)*rbfDerivO
        derivs(3,:) = derivs(3,:) + coefficients(pointIndex,:)*rbfDerivO
        derivs(4,:) = derivs(4,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv*x**2 + rbfDerivOverR*y**2)/rSquared
        derivs(5,:) = derivs(5,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv - rbfDerivOverR)*x*y/rSquared
        derivs(6,:) = derivs(6,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv*y**2 + rbfDerivOverR*x**2)/rSquared
      end if
    end do
    derivs(1,:) = derivs(1,:) + coefficients(pointCount+1,:)
  end subroutine mpas_rbf_interp_loc_2D_sca_const_eval_with_derivs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_loc_2D_sca_lin_eval_with_derivs
!
!> \brief   MPAS 2D scalar linear evaluation routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine evalutes a scalar function in 2D using coefficients com
!>   rbfInterp_loc_2D_sca_const_compCoeffs.  This 
!>   function can be called repeatedly with different destination points
!>   to quickly evaluate the interpolating function using the same
!>   coefficients.  This is useful for finding the location on the the 
!>   RBF reconstruction of a function (e.g., a height field) that minimi
!>   the distance to a point in 3D space. The reconstruction is performe
!>   with basis functions that are RBFs, constant and linear
!>  Input:
!>   fieldCount - the number fields to be evaluated.  This is useful for
!>     for example, the x-, y- and z-components of a vector field at the
!>     point in 2D
!>   coeffCount - the size of coefficients, must be at least pointCount 
!>   pointCount - the number of "source" points and functionValues suppl
!>   coefficients - the coefficients needed to perform interpolation of 
!>     at the evaluationPoint
!>   evaluationPoint - the point in 2D where the function is to be recon
!>   points - the location of the "source" points in the 2D space where 
!>     the function are known
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   derivs - the value of the function, the 2 components of its Jacobia
!>     the 3 unique components of its Hessian at the evaluationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_loc_2D_sca_lin_eval_with_derivs(fieldCount,
    pointCount, coefficients, evaluationPoint, points, alpha, derivs)
    integer, intent(in) :: fieldCount !< Input: Number of fields
    integer, intent(in) :: coeffCount !< Input: Number of coefficients
    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(coeffCount, fieldCount), intent(in) :: c
    real(kind=RKIND), dimension(2), intent(in) :: evaluationPoint !< Inp
    real(kind=RKIND), dimension(pointCount,2), intent(in) :: points !< I
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt

    real(kind=RKIND), dimension(6,fieldCount), intent(out) :: derivs !< 

    integer :: pointIndex
    real(kind=RKIND) :: x, y, rSquared, rbfValue, rbfDerivOverR, rbfSeco

    derivs = 0.0
    do pointIndex = 1, pointCount
      x = (evaluationPoint(1) - points(pointIndex,1))
      y = (evaluationPoint(2) - points(pointIndex,2))
      rSquared = x**2 + y**2
      call mpas_evaluate_rbf_and_derivs(rSquared/alpha**2,  rbfValue, rb
      rbfDerivOverR = rbfDerivOverR/alpha**2
      rbfSecondDeriv = rbfSecondDeriv/alpha**2
      if(rSquared/alpha**2 < 1e-7) then
        ! terms 2,3 and 5 are zero by radial symmetry of the RBF
        derivs(1,:) = derivs(1,:) + coefficients(pointIndex,:)*rbfValue
        derivs(4,:) = derivs(4,:) + coefficients(pointIndex,:)*rbfSecond
        derivs(6,:) = derivs(6,:) + coefficients(pointIndex,:)*rbfSecond
      else
        call mpas_evaluate_rbf_and_derivs(rSquared,  rbfValue, rbfDerivO
        derivs(1,:) = derivs(1,:) + coefficients(pointIndex,:)*rbfValue
        derivs(2,:) = derivs(2,:) + coefficients(pointIndex,:)*rbfDerivO
        derivs(3,:) = derivs(3,:) + coefficients(pointIndex,:)*rbfDerivO
        derivs(4,:) = derivs(4,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv*x**2 + rbfDerivOverR*y**2)/rSquared
        derivs(5,:) = derivs(5,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv - rbfDerivOverR)*x*y/rSquared
        derivs(6,:) = derivs(6,:) + coefficients(pointIndex,:) &
          * (rbfSecondDeriv*y**2 + rbfDerivOverR*x**2)/rSquared
      end if
    end do
    derivs(1,:) = derivs(1,:) + coefficients(pointCount+1,:) &
      + coefficients(pointCount+2,:)*evaluationPoint(1) &
      + coefficients(pointCount+3,:)*evaluationPoint(2)
    derivs(2,:) = derivs(2,:) + coefficients(pointCount+2,:)
    derivs(3,:) = derivs(3,:) + coefficients(pointCount+3,:)

  end subroutine mpas_rbf_interp_loc_2D_sca_lin_eval_with_derivs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_sca_const_dir_comp_coeffs
!
!> \brief   MPAS 3D scalar constant coefficients routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling Dirichlet
!>   conditions (or no boundaries).  The interpolation is performed with
!>   that are RBFs plus a constant.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_sca_const_dir_comp_coeffs( &!{{{
    pointCount, sourcePoints, destinationPoint, alpha, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount), intent(out) :: coefficients

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+1, pointCount+1) :: dirichlet
    real(kind=RKIND), dimension(pointCount+1) :: rhs, coeffs
    integer, dimension(pointCount+1) :: pivotIndices

    matrixSize = pointCount+1 !! 1 extra space for constant 

    dirichletMatrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs(pointCount, sou
      alpha, dirichletMatrix(1:pointCount,1:pointCount), rhs(1:pointCoun

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      dirichletMatrix(pointCount+1,i) = dirichletMatrix(i,pointCount+1)
    end do

    rhs(pointCount+1) = 1.0

    ! solve each linear system
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    coefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_sca_const_dir_comp_coeffs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_plane_sca_lin_dir_comp_coeffs
!
!> \brief   MPAS 3D planar scalar linear coefficients routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in a plane in 3D th
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling both Diri
!>   boundary conditions.  The interpolation is performed with basis fun
!>   RBFs plus constant and linear.  All points are projected into the p
!>   planeBasisVectors.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known.  The points will be projected into the pl
!>     planeBasisVectors
!>   destinationPoint - the point in 3D where the interpolation will be 
!>     destinationPoint will be projected into the plane given by planeB
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>   planeBasisVectors - the basis fectors for the plane where interpola
!>     All points are projected into this plane. 
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_plane_sca_lin_dir_comp_coeffs( &!{{
    pointCount, sourcePoints, destinationPoint, &
    alpha, planeBasisVectors, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(2,3) :: planeBasisVectors !< Input: Basi
    real(kind=RKIND), dimension(pointCount), intent(out) :: coefficients

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+3, pointCount+3) :: dirichlet
    real(kind=RKIND), dimension(pointCount+3) :: rhs, coeffs
    integer, dimension(pointCount+3) :: pivotIndices

    matrixSize = pointCount+3 !! 3 extra space for constant and 2 planar

    dirichletMatrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs(pointCount, sou
      alpha, dirichletMatrix(1:pointCount,1:pointCount), rhs(1:pointCoun

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      dirichletMatrix(i,pointCount+2) = sum(sourcePoints(i,1:3)*planeBas
      dirichletMatrix(i,pointCount+3) = sum(sourcePoints(i,1:3)*planeBas
      dirichletMatrix(pointCount+1:pointCount+3,i) &
        = dirichletMatrix(i,pointCount+1:pointCount+3)
    end do

    rhs(pointCount+1) = 1.0
    rhs(pointCount+2) = sum(destinationPoint(1:3)*planeBasisVectors(1,:)
    rhs(pointCount+3) = sum(destinationPoint(1:3)*planeBasisVectors(2,:)

    ! solve each linear system
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    coefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_plane_sca_lin_dir_comp_coeffs!}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_sca_lin_dir_comp_coeffs
!
!> \brief   MPAS 3D scalar linear coefficients routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling both Diri
!>   boundary conditions.  The interpolation is performed with basis fun
!>   RBFs plus constant and linear.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_sca_lin_dir_comp_coeffs(pointCount,
    sourcePoints, destinationPoint, alpha, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount), intent(out) :: coefficients

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+4, pointCount+4) :: dirichlet
    real(kind=RKIND), dimension(pointCount+4) :: rhs, coeffs
    integer, dimension(pointCount+4) :: pivotIndices

    matrixSize = pointCount+4 !! 4 extra space for constant and linear i

    dirichletMatrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs(pointCount, sou
      alpha, dirichletMatrix(1:pointCount,1:pointCount), rhs(1:pointCoun

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      dirichletMatrix(i,pointCount+2:pointCount+4) = sourcePoints(i,1:3)
      dirichletMatrix(pointCount+1:pointCount+4,i) &
        = dirichletMatrix(i,pointCount+1:pointCount+4)
    end do

    rhs(pointCount+1) = 1.0
    rhs(pointCount+2:pointCount+4) = destinationPoint(1:3)

    ! solve each linear system
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    coefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_sca_lin_dir_comp_coeffs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_sca_const_dir_neu_comp_coeffs
!
!> \brief   MPAS 3D scalar constant Dirichlet and Neumann coefficients r
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling both Diri
!>   boundary conditions.  The interpolation is performed with basis fun
!>   RBFs plus a constant.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   isInterface - a logical array indicating which of the source points
!>     at the domain interface.  These points and their normals will be 
!>     neumannCoefficients below
!>   interfaceNormals - a 3D normal vector for each sourcePoint.  These 
!>     at points where isInterface == .true., and can take arbitrary val
!>     normal vector is used to compute coefficients for the normal deri
!>     interpolating function in order to impose the Neumann Boundary co
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   dirichletCoefficients - the coefficients used to interpolate a func
!>     boundary conditions to the specified destinationPoint
!>   neumannCoefficients - the coefficients used to interpolate a functi
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_sca_const_dir_neu_comp_coeffs( &!{{
    pointCount, sourcePoints, isInterface, interfaceNormals, destination
    alpha, dirichletCoefficients, neumannCoefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isInterface !< Input: 
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: interfaceNo
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount), intent(out) :: dirichletCoe
    real(kind=RKIND), dimension(pointCount), intent(out) :: neumannCoeff

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+1, pointCount+1) :: dirichlet
    real(kind=RKIND), dimension(pointcount+1) :: rhs, rhsCopy, coeffs
    integer, dimension(pointCount+1) :: pivotIndices

    matrixSize = pointCount+1 !! 1 extra space for constant 

    dirichletMatrix = 0.0
    neumannMatrix = 0.0
    rhs = 0.0
    rhsCopy = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_matrix_and_rhs(pointCount, &
      sourcePoints, isInterface, interfaceNormals, destinationPoint, &
      alpha, dirichletMatrix(1:pointCount,1:pointCount), &
      neumannMatrix(1:pointCount,1:pointCount), rhs(1:pointCount))

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      if(isInterface(i)) then
        neumannMatrix(i,pointCount+1) = 0.0
      else
        neumannMatrix(i,pointCount+1) = dirichletMatrix(i,pointCount+1)
      end if
      dirichletMatrix(pointCount+1,i) = dirichletMatrix(i,pointCount+1)
      neumannMatrix(pointCount+1,i) = neumannMatrix(i,pointCount+1)
    end do

    rhs(pointCount+1) = 1.0

    ! solve each linear system
    rhsCopy = rhs
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    dirichletCoefficients = coeffs(1:pointCount)

    call mpas_legs(neumannMatrix, matrixSize, rhsCopy, coeffs, pivotIndi
    neumannCoefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_sca_const_dir_neu_comp_coeffs!}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_plane_sca_lin_dir_neu_comp_coeffs
!
!> \brief   MPAS 3D scalar planar linear Dirichlet and Neumann coefficie
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in a plane in 3D th
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling both Diri
!>   boundary conditions.  The interpolation is performed with basis fun
!>   RBFs plus constant and linear.  All points are projected into the p
!>   planeBasisVectors.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known.  The sourcePoints will be projected into 
!>     planeBasisVectors
!>   isInterface - a logical array indicating which of the source points
!>     at the domain interface.  These points and their normals will be 
!>     neumannCoefficients below
!>   interfaceNormals - a 3D normal vector for each sourcePoint.  These 
!>     at points where isInterface == .true., and can take arbitrary val
!>     normal vector is used to compute coefficients for the normal deri
!>     interpolating function in order to impose the Neumann Boundary co
!>   destinationPoint - the point in 3D where the interpolation will be 
!>     destinationPoint will be projected into the plane given by planeB
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>   planeBasisVectors - the basis fectors for the plane where interpola
!>     All points are projected into this plane. 
!>  Output:
!>   dirichletCoefficients - the coefficients used to interpolate a func
!>     boundary conditions to the specified destinationPoint
!>   neumannCoefficients - the coefficients used to interpolate a functi
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_plane_sca_lin_dir_neu_comp_coeffs( 
    pointCount, sourcePoints, isInterface, interfaceNormals, destination
    alpha, planeBasisVectors, dirichletCoefficients, neumannCoefficients

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isInterface !< Input: 
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: interfaceNo
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(2,3) :: planeBasisVectors !< Input: Basi
    real(kind=RKIND), dimension(pointCount), intent(out) :: dirichletCoe
    real(kind=RKIND), dimension(pointCount), intent(out) :: neumannCoeff

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+3, pointCount+3) :: dirichlet
    real(kind=RKIND), dimension(pointCount+3) :: rhs, rhsCopy, coeffs
    integer, dimension(pointCount+3) :: pivotIndices

    matrixSize = pointCount+3 !! 3 extra space for constant and 2 planar

    dirichletMatrix = 0.0
    neumannMatrix = 0.0
    rhs = 0.0
    rhsCopy = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_matrix_and_rhs(pointCount, &
      sourcePoints, isInterface, interfaceNormals, destinationPoint, &
      alpha, dirichletMatrix(1:pointCount,1:pointCount), &
      neumannMatrix(1:pointCount,1:pointCount), rhs(1:pointCount))

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      dirichletMatrix(i,pointCount+2) = sum(sourcePoints(i,1:3)*planeBas
      dirichletMatrix(i,pointCount+3) = sum(sourcePoints(i,1:3)*planeBas
      if(isInterface(i)) then
        neumannMatrix(i,pointCount+1) = 0.0
        neumannMatrix(i,pointCount+2) = sum(interfaceNormals(i,1:3)*plan
        neumannMatrix(i,pointCount+3) = sum(interfaceNormals(i,1:3)*plan
      else
        neumannMatrix(i,pointCount+1:pointCount+3) &
          = dirichletMatrix(i,pointCount+1:pointCount+3)
      end if
      dirichletMatrix(pointCount+1:pointCount+3,i) &
        = dirichletMatrix(i,pointCount+1:pointCount+3)
      neumannMatrix(pointCount+1:pointCount+3,i) &
        = neumannMatrix(i,pointCount+1:pointCount+3)
    end do

    rhs(pointCount+1) = 1.0
    rhs(pointCount+2) = sum(destinationPoint(1:3)*planeBasisVectors(1,:)
    rhs(pointCount+3) = sum(destinationPoint(1:3)*planeBasisVectors(2,:)

    ! solve each linear system
    rhsCopy = rhs
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    dirichletCoefficients = coeffs(1:pointCount)

    call mpas_legs(neumannMatrix, matrixSize, rhsCopy, coeffs, pivotIndi
    neumannCoefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_plane_sca_lin_dir_neu_comp_coef

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_sca_lin_dir_neu_comp_coeffs
!
!> \brief   MPAS 3D scalar linear Dirichlet and Neumann coefficients rou
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of scalar functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the f
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling both Diri
!>   boundary conditions.  The interpolation is performed with basis fun
!>   RBFs plus constant and linear.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   isInterface - a logical array indicating which of the source points
!>     at the domain interface.  These points and their normals will be 
!>     neumannCoefficients below
!>   interfaceNormals - a 3D normal vector for each sourcePoint.  These 
!>     at points where isInterface == .true., and can take arbitrary val
!>     normal vector is used to compute coefficients for the normal deri
!>     interpolating function in order to impose the Neumann Boundary co
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   dirichletCoefficients - the coefficients used to interpolate a func
!>     boundary conditions to the specified destinationPoint
!>   neumannCoefficients - the coefficients used to interpolate a functi
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_sca_lin_dir_neu_comp_coeffs(pointCo
    sourcePoints, isInterface, interfaceNormals, destinationPoint, &
    alpha, dirichletCoefficients, neumannCoefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isInterface !< Input: 
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: interfaceNo
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount), intent(out) :: dirichletCoe
    real(kind=RKIND), dimension(pointCount), intent(out) :: neumannCoeff

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+4, pointCount+4) :: dirichlet
    real(kind=RKIND), dimension(pointCount+4) :: rhs, rhsCopy, coeffs
    integer, dimension(pointCount+4) :: pivotIndices

    matrixSize = pointCount+4 !! 4 extra space for constant and linear i

    dirichletMatrix = 0.0
    neumannMatrix = 0.0
    rhs = 0.0
    rhsCopy = 0.0
    coeffs = 0.0

    call mpas_set_up_scalar_rbf_matrix_and_rhs(pointCount, &
      sourcePoints, isInterface, interfaceNormals, destinationPoint, &
      alpha, dirichletMatrix(1:pointCount,1:pointCount), &
      neumannMatrix(1:pointCount,1:pointCount), rhs(1:pointCount))

    do i = 1, pointCount
      dirichletMatrix(i,pointCount+1) = 1.0
      dirichletMatrix(i,pointCount+2:pointCount+4) = sourcePoints(i,1:3)
      if(isInterface(i)) then
        neumannMatrix(i,pointCount+1) = 0.0
        neumannMatrix(i,pointCount+2:pointCount+4) = interfaceNormals(i,
      else
        neumannMatrix(i,pointCount+1:pointCount+4) &
          = dirichletMatrix(i,pointCount+1:pointCount+4)
      end if
      dirichletMatrix(pointCount+1:pointCount+4,i) &
        = dirichletMatrix(i,pointCount+1:pointCount+4)
      neumannMatrix(pointCount+1:pointCount+4,i) &
        = neumannMatrix(i,pointCount+1:pointCount+4)
    end do

    rhs(pointCount+1) = 1.0
    rhs(pointCount+2:pointCount+4) = destinationPoint(1:3)

    ! solve each linear system
    rhsCopy = rhs
    call mpas_legs(dirichletMatrix, matrixSize, rhs, coeffs, pivotIndice
    dirichletCoefficients = coeffs(1:pointCount)

    call mpas_legs(neumannMatrix, matrixSize, rhsCopy, coeffs, pivotIndi
    neumannCoefficients = coeffs(1:pointCount)

  end subroutine mpas_rbf_interp_func_3D_sca_lin_dir_neu_comp_coeffs!}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_vec_const_dir_comp_coeffs
!
!> \brief   MPAS 3D vector constant Dirichlet coefficients routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of vector functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the v
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling Dirichlet
!>   conditions (or no boundaries).  The interpolation is performed with
!>   that are RBFs plus a constant.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   unitVectors - the unit vectors associated with each of the sourcePo
!>     is performed by supplying the value of the vector function dotted
!>     vectors.  If multiple unit vectors are supplied at the same sourc
!>     orthogonal for the interpolation to succeed.
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_vec_const_dir_comp_coeffs(pointCoun
    sourcePoints, unitVectors, destinationPoint, &
    alpha, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: unitVectors
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount, 3), intent(out) :: coefficie

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+3,pointCount+3) :: matrix, ma
    real(kind=RKIND), dimension(pointCount,pointCount) :: matrixWork
    real(kind=RKIND), dimension(pointCount+3, 3) :: rhs, coeffs
    real(kind=RKIND), dimension(pointCount, 3) :: rhsWork
    integer, dimension(pointCount+3) :: pivotIndices

    matrixSize = pointCount+3 ! extra space for constant vector 

    matrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    call mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs(pointCount, 3, 
      sourcePoints, unitVectors, destinationPoint, &
      alpha, matrixWork, rhsWork)

    rhs(1:pointCount,:) = rhsWork
    matrix(1:pointCount,1:pointCount) = matrixWork

    do i = 1, pointCount
      matrix(i,pointCount+1:pointCount+3) = unitVectors(i,:)
      matrix(pointCount+1:pointCount+3,i) &
        = matrix(i,pointCount+1:pointCount+3)
    end do
    do i = 1, 3
      rhs(pointCount+i,i) = 1.0 ! the unit vector in the ith direction
    end do

    ! solve each linear system
    do i = 1, 3
      matrixCopy = matrix
      call mpas_legs(matrixCopy, matrixSize, rhs(:,i), coeffs(:,i), pivo
    end do
    coefficients = coeffs(1:pointCount,:)

  end subroutine mpas_rbf_interp_func_3D_vec_const_dir_comp_coeffs !}}}

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs
!
!> \brief   MPAS 3D vector planar constant Dirichlet coefficients routin
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>   This routine computes interpolation coefficients in 3D that can be 
!>    interpolate a number of vector functions at a given locations. Thi
!>    if the interpolation location does not change with time, or if sev
!>    fields are to be interpolated at a given time step.  (If both the 
!>    and the interpolation locations vary with time, there is no clear 
!>    using either this method or the method for 2D interpoaltion above;
!>    and because we foresee more uses for the method of this subroutine
!>    implemented a 3D version of the fixed field, variable interpolatio
!>    as we have in 2D.) Coefficients are produced for handling Dirichle
!>    conditions (or no boundaries).  The interpolation is performed wit
!>    that are RBFs plus a constant.
!>   Input:
!>    pointCount - the number of "source" points and functionValues supp
!>    sourcePoints - the location of the "source" points in the 3D space
!>      the function are known.  The sourcePoints are projected into the
!>      planeBasisVectors
!>    unitVectors - the unit vectors associated with each of the sourceP
!>      is performed by supplying the value of the vector function dotte
!>      vectors.  If multiple unit vectors are supplied at the same sour
!>      orthogonal for the interpolation to succeed.  The unitVectors ar
!>      plane given by planeBasisVectors
!>    destinationPoint - the point where the interpolation will be perfo
!>      is projected into the plane given by planeBasisVectors
!>    alpha - a constant that give the characteristic length scale of th
!>      should be on the order of the distance between points
!>    planeBasisVectors - the basis fectors for the plane where interpol
!>      All points are projected into this plane. 
!>   Output:
!>    coefficients - the coefficients used to interpolate a function wit
!>      boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs(poi
    sourcePoints, unitVectors, destinationPoint, &
    alpha, planeBasisVectors, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: unitVectors
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(2,3) :: planeBasisVectors !< Input: Basi
    real(kind=RKIND), dimension(pointCount, 3), intent(out) :: coefficie

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount,2) :: planarSourcePoints
    real(kind=RKIND), dimension(pointCount,2) :: planarUnitVectors
    real(kind=RKIND), dimension(2) :: planarDestinationPoint

    real(kind=RKIND), dimension(pointCount+2, pointCount+2) :: matrix, m
    real(kind=RKIND), dimension(pointCount, pointCount) :: matrixWork
    real(kind=RKIND), dimension(pointCount+2, 2) :: rhs, coeffs
    real(kind=RKIND), dimension(pointCount,2) :: rhsWork
    integer, dimension(pointCount+2) :: pivotIndices

    matrixSize = pointCount+2 ! space for constant vector in plane

    matrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    do i = 1, pointCount
      planarSourcePoints(i,1) = sum(sourcePoints(i,:)*planeBasisVectors(
      planarSourcePoints(i,2) = sum(sourcePoints(i,:)*planeBasisVectors(
      planarUnitVectors(i,1) = sum(unitVectors(i,:)*planeBasisVectors(1,
      planarUnitVectors(i,2) = sum(unitVectors(i,:)*planeBasisVectors(2,
    end do
    planarDestinationPoint(1) = sum(destinationPoint*planeBasisVectors(1
    planarDestinationPoint(2) = sum(destinationPoint*planeBasisVectors(2

    call mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs(pointCount, 2, 
      planarSourcePoints, planarUnitVectors, planarDestinationPoint, &
      alpha, matrixWork, rhsWork)

    matrix(1:pointCount,1:pointCount) = matrixWork
    rhs(1:pointCount,:) = rhsWork

    do i = 1, pointCount
      matrix(i,pointCount+1:pointCount+2) = planarUnitVectors(i,:) 
      matrix(pointCount+1:pointCount+2,i) = matrix(i,pointCount+1:pointC
    end do
    do i = 1,2 
      rhs(pointCount+i,i) = 1.0 ! the unit vector in the ith direction
    end do

    ! solve each linear system
    matrixCopy = matrix
    call mpas_legs(matrix, matrixSize, rhs(:,1), coeffs(:,1), pivotIndic
    call mpas_legs(matrixCopy, matrixSize, rhs(:,2), coeffs(:,2), pivotI


    do i = 1,3 
      coefficients(:,i) = planeBasisVectors(1,i)*coeffs(1:pointCount,1) 
        + planeBasisVectors(2,i)*coeffs(1:pointCount,2) 
    end do

  end subroutine mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_vec_const_tan_neu_comp_coeffs
!
!> \brief   MPAS 3D vector constant tangent Neumann coefficients routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of vector functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the v
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling Dirichlet
!>   Neumann tangential boundary conditions (such as free slip).  The in
!>   performed with basis functions that are RBFs plus a constant.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known
!>   isTangentToInterface - a logical array indicating which sourcePoint
!>     tangent to the interface where the boundary condition will be app
!>     boundary condition will be applied at these points in these direc
!>   normalVectorIndex - where isTangentToInterface == .true., the index
!>     gives the normal vector at the same sourcePoint.  This informatio
!>     the Neumann boundary condition at this point.
!>   unitVectors - the unit vectors associated with each of the sourcePo
!>     is performed by supplying the value of the vector function dotted
!>     vectors.  If multiple unit vectors are supplied at the same sourc
!>     orthogonal for the interpolation to succeed.  A normal vector and
!>     are needed at each interface point in order to satisfy the Dirich
!>     condition and the Neumann tangential boundary conditions at these
!>   destinationPoint - the point where the interpolation will be perfor
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------
  subroutine mpas_rbf_interp_func_3D_vec_const_tan_neu_comp_coeffs(point
    sourcePoints, isTangentToInterface, normalVectorIndex, unitVectors, 
    alpha, coefficients)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isTangentToInterface !
    integer, dimension(pointCount), intent(in) :: normalVectorIndex !< I
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: unitVectors
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount, 3), intent(out) :: coefficie

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount+3, pointCount+3) :: matrix, m
    real(kind=RKIND), dimension(pointCount+3, 3) :: rhs, coeffs
    integer, dimension(pointCount+3) :: pivotIndices

    matrixSize = pointCount+3 ! extra space for constant vector 

    matrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    call mpas_set_up_vector_free_slip_rbf_matrix_and_rhs(pointCount, 3, 
      sourcePoints, isTangentToInterface, normalVectorIndex, unitVectors
      alpha, matrix(1:pointCount,1:pointCount), rhs(1:pointCount,:))

    do i = 1, pointCount
      matrix(pointCount+1:pointCount+3,i) = unitVectors(i,:)
      if(.not. isTangentToInterface(i)) then
        matrix(i,pointCount+1:pointCount+3) = matrix(pointCount+1:pointC
      end if
    end do
    do i = 1, 3
      rhs(pointCount+i,i) = 1.0 ! the unit vector in the ith direction
    end do

    ! solve each linear system
    do i = 1, 3
      matrixCopy = matrix
      call mpas_legs(matrixCopy, matrixSize, rhs(:,i), coeffs(:,i), pivo
    end do
    coefficients = coeffs(1:pointCount,:)

  end subroutine mpas_rbf_interp_func_3D_vec_const_tan_neu_comp_coeffs !

!***********************************************************************
!
!  routine mpas_rbf_interp_func_3D_plane_vec_const_tan_neu_comp_coeffs
!
!> \brief   MPAS 3D vector planar constant tangent Neumann coefficients 
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!>  This routine computes interpolation coefficients in 3D that can be u
!>   interpolate a number of vector functions at a given locations. This
!>   if the interpolation location does not change with time, or if seve
!>   fields are to be interpolated at a given time step.  (If both the v
!>   and the interpolation locations vary with time, there is no clear a
!>   using either this method or the method for 2D interpoaltion above; 
!>   and because we foresee more uses for the method of this subroutine,
!>   implemented a 3D version of the fixed field, variable interpolation
!>   as we have in 2D.) Coefficients are produced for handling Dirichlet
!>   Neumann tangential boundary conditions (such as free slip).  The in
!>   performed with basis functions that are RBFs plus a constant.
!>  Input:
!>   pointCount - the number of "source" points and functionValues suppl
!>   sourcePoints - the location of the "source" points in the 3D space 
!>     the function are known.  The sourcePoints are projected into the 
!>     planeBasisVectors
!>   isTangentToInterface - a logical array indicating which sourcePoint
!>     tangent to the interface where the boundary condition will be app
!>     boundary condition will be applied at these points in these direc
!>   normalVectorIndex - where isTangentToInterface == .true., the index
!>     gives the normal vector at the same sourcePoint.  This informatio
!>     the Neumann boundary condition at this point.
!>   unitVectors - the unit vectors associated with each of the sourcePo
!>     is performed by supplying the value of the vector function dotted
!>     vectors.  If multiple unit vectors are supplied at the same sourc
!>     orthogonal for the interpolation to succeed.  A normal vector and
!>     are needed at each interface point in order to satisfy the Dirich
!>     condition and the Neumann tangential boundary conditions at these
!>     are projected into the plane given by planeBasisVectors
!>   destinationPoint - the point where the interpolation will be perfor
!>     is projected into the plane given by planeBasisVectors
!>   alpha - a constant that give the characteristic length scale of the
!>     should be on the order of the distance between points
!>   planeBasisVectors - the basis fectors for the plane where interpola
!>     All points are projected into this plane. 
!>  Output:
!>   coefficients - the coefficients used to interpolate a function with
!>     boundary conditions to the specified destinationPoint
!-----------------------------------------------------------------------

  subroutine mpas_rbf_interp_func_3D_plane_vec_const_tan_neu_comp_coeffs
    pointCount, sourcePoints, isTangentToInterface, normalVectorIndex, u
    destinationPoint, alpha, planeBasisVectors, coefficients)

    integer, intent(in) :: pointCount !< input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isTangentToInterface !
    integer, dimension(pointCount), intent(in) :: normalVectorIndex !< I
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: unitVectors
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(2,3), intent(in) :: planeBasisVectors !<
    real(kind=RKIND), dimension(pointCount, 3), intent(out) :: coefficie

    integer :: i
    integer :: matrixSize

    real(kind=RKIND), dimension(pointCount,2) :: planarSourcePoints
    real(kind=RKIND), dimension(pointCount,2) :: planarUnitVectors
    real(kind=RKIND), dimension(2) :: planarDestinationPoint

    real(kind=RKIND), dimension(pointCount+2, pointCount+2) :: matrix, m
    real(kind=RKIND), dimension(pointCount+2, 2) :: rhs, coeffs
    integer, dimension(pointCount+2) :: pivotIndices

    matrixSize = pointCount+2 ! space for constant vector in plane

    matrix = 0.0
    rhs = 0.0
    coeffs = 0.0

    do i = 1, pointCount
      planarSourcePoints(i,1) = sum(sourcePoints(i,:)*planeBasisVectors(
      planarSourcePoints(i,2) = sum(sourcePoints(i,:)*planeBasisVectors(
      planarUnitVectors(i,1) = sum(unitVectors(i,:)*planeBasisVectors(1,
      planarUnitVectors(i,2) = sum(unitVectors(i,:)*planeBasisVectors(2,
    end do
    planarDestinationPoint(1) = sum(destinationPoint*planeBasisVectors(1
    planarDestinationPoint(2) = sum(destinationPoint*planeBasisVectors(2
    call mpas_set_up_vector_free_slip_rbf_matrix_and_rhs(pointCount, 2, 
      planarSourcePoints, isTangentToInterface, normalVectorIndex, plana
      planarDestinationPoint, alpha, matrix(1:pointCount,1:pointCount), 

    do i = 1, pointCount
      matrix(pointCount+1,i) = sum(unitVectors(i,:)*planeBasisVectors(1,
      matrix(pointCount+2,i) = sum(unitVectors(i,:)*planeBasisVectors(2,
      if(.not. isTangentToInterface(i)) then
        matrix(i,pointCount+1:pointCount+2) = matrix(pointCount+1:pointC
      end if
    end do
    do i = 1,2 
      rhs(pointCount+i,i) = 1.0 ! the unit vector in the ith direction
    end do

    ! solve each linear system
    matrixCopy = matrix
    call mpas_legs(matrix, matrixSize, rhs(:,1), coeffs(:,1), pivotIndic
    call mpas_legs(matrixCopy, matrixSize, rhs(:,2), coeffs(:,2), pivotI

    coefficients(:,1) = planeBasisVectors(1,1)*coeffs(1:pointCount,1) &
      + planeBasisVectors(2,1)*coeffs(1:pointCount,2) 
    coefficients(:,2) = planeBasisVectors(1,2)*coeffs(1:pointCount,1) &
      + planeBasisVectors(2,2)*coeffs(1:pointCount,2) 
    coefficients(:,3) = planeBasisVectors(1,3)*coeffs(1:pointCount,1) &
      + planeBasisVectors(2,3)*coeffs(1:pointCount,2) 

   end subroutine mpas_rbf_interp_func_3D_plane_vec_const_tan_neu_comp_c


!!!!!!!!!!!!!!!!!!!!!
! private subroutines
!!!!!!!!!!!!!!!!!!!!!

!***********************************************************************
!
!  function evaluate_rbf
!
!> \brief   MPAS RBF Evaluation function
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This function evaluates an RBF and returns the value.
!-----------------------------------------------------------------------
  function evaluate_rbf(rSquared) result(rbfValue)!{{{
    real(kind=RKIND), intent(in) :: rSquared !< Input: Squared value of 
    real(kind=RKIND) :: rbfValue

    ! inverse multiquadratic
    rbfValue = 1/sqrt(1 + rSquared)

  end function evaluate_rbf!}}}

!***********************************************************************
!
!  routine mpas_evaluate_rbf_and_deriv
!
!> \brief   MPAS RBF Evaluation and derivative routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine computes the value and derivative of a RBF.
!-----------------------------------------------------------------------
  subroutine mpas_evaluate_rbf_and_deriv(rSquared, rbfValue, rbfDerivOve
    real(kind=RKIND), intent(in) :: rSquared !< Input: Squared value of 
    real(kind=RKIND), intent(out) :: rbfValue !< Output: Value of RBF
    real(kind=RKIND), intent(out) :: rbfDerivOverR  !< Outut: Derivative

    ! inverse multiquadratic
    rbfValue = 1/sqrt(1 + rSquared)
    rbfDerivOverR = -rbfValue**3

  end subroutine mpas_evaluate_rbf_and_deriv!}}}

!***********************************************************************
!
!  routine mpas_evaluate_rbf_and_derivs
!
!> \brief   MPAS RBF Evaluation and first and second derivative routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine computes the value and the first two derivatives of a RB
!-----------------------------------------------------------------------
  subroutine mpas_evaluate_rbf_and_derivs(rSquared, rbfValue, rbfDerivOv
    real(kind=RKIND), intent(in) :: rSquared !< Input: Squared value of 
    real(kind=RKIND), intent(out) :: rbfValue !< Output: Value of RBF
    real(kind=RKIND), intent(out) :: rbfDerivOverR !< Output: Value of f
    real(kind=RKIND), intent(out) :: rbfSecondDeriv !< Output: Value of 

    ! inverse multiquadratic
    rbfValue = 1/sqrt(1 + rSquared)
    rbfDerivOverR = -rbfValue**3
    rbfSecondDeriv = (2*rSquared-1)*rbfValue**5

  end subroutine mpas_evaluate_rbf_and_derivs!}}}

!***********************************************************************
!
!  routine mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs
!
!> \brief   MPAS RBF Scalar Matrix and RHS setup routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine sets up the matrix and RHS for scalar Dirichlet RBF inte
!-----------------------------------------------------------------------
  subroutine mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs(pointCount,
    alpha, dirichletMatrix, rhs)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount,pointCount), intent(out) :: d
    real(kind=RKIND), dimension(pointCount), intent(out) :: rhs !< Outpu

    integer :: i, j

    real(kind=RKIND) :: rSquared, rbfValue

    do j = 1, pointCount
      do i = 1, pointCount
        rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha**
        rbfValue = evaluate_rbf(rSquared)
        dirichletMatrix(i,j) = rbfValue
      end do
    end do

    do j = 1, pointCount
      rSquared = sum((destinationPoint-sourcePoints(j,:))**2)/alpha**2
      rhs(j) = evaluate_rbf(rSquared)
    end do

  end subroutine mpas_set_up_scalar_rbf_dirichlet_matrix_and_rhs!}}}

!***********************************************************************
!
!  routine mpas_set_up_scalar_rbf_matrix_and_rhs
!
!> \brief   MPAS RBF Scalar Matrix and RHS setup routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine sets up the matrix and RHS for scalar Dirichlet and Neum
!-----------------------------------------------------------------------
  subroutine mpas_set_up_scalar_rbf_matrix_and_rhs(pointCount, &!{{{
    sourcePoints, isInterface, interfaceNormals, destinationPoint, &
    alpha, dirichletMatrix, neumannMatrix, rhs)

    integer, intent(in) :: pointCount !< Input: Number of points
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: sourcePoint
    logical, dimension(pointCount), intent(in) :: isInterface !< Input: 
    real(kind=RKIND), dimension(pointCount,3), intent(in) :: interfaceNo
    real(kind=RKIND), dimension(3), intent(in) :: destinationPoint !< In
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount,pointCount), intent(out) :: d
    real(kind=RKIND), dimension(pointCount,pointCount), intent(out) :: n
    real(kind=RKIND), dimension(pointCount), intent(out) :: rhs !< Outpu

    integer :: i, j

    real(kind=RKIND) :: rSquared, rbfValue, rbfDerivOverR, normalDotX

    do j = 1, pointCount
      if(isInterface(j)) then
        do i = 1, pointCount 
          rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha
          normalDotX = sum(interfaceNormals(j,:) &
            * (sourcePoints(j,:)-sourcePoints(i,:)))
          call mpas_evaluate_rbf_and_deriv(rSquared, rbfValue, rbfDerivO
          rbfDerivOverR = rbfDerivOverR/alpha**2
          dirichletMatrix(i,j) = rbfValue
          neumannMatrix(i,j) = rbfDerivOverR*normalDotX
        end do
      else
        do i = 1, pointCount
          rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha
          rbfValue = evaluate_rbf(rSquared)
          dirichletMatrix(i,j) = rbfValue
          neumannMatrix(i,j) = rbfValue
        end do
      end if
    end do

    do j = 1, pointCount
      rSquared = sum((destinationPoint-sourcePoints(j,:))**2)/alpha**2
      rhs(j) = evaluate_rbf(rSquared)
    end do

  end subroutine mpas_set_up_scalar_rbf_matrix_and_rhs!}}}

!***********************************************************************
!
!  routine mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs
!
!> \brief   MPAS RBF Vector Matrix and RHS setup routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine sets up the matrix and RHS for vector Dirichlet RBF inte
!-----------------------------------------------------------------------
  subroutine mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs(pointCount,
    sourcePoints, unitVectors, destinationPoint, &
    alpha, matrix, rhs)

    integer, intent(in) :: pointCount !< Input: Number of points
    integer, intent(in) :: dimensions !< Input: Number of dimensions
    real(kind=RKIND), dimension(pointCount,dimensions), intent(in) :: so
    real(kind=RKIND), dimension(pointCount,dimensions), intent(in) :: un
    real(kind=RKIND), dimension(dimensions), intent(in) :: destinationPo
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount,pointCount), intent(out) :: m
    real(kind=RKIND), dimension(pointCount,dimensions), intent(out) :: r

    integer :: i, j

    real(kind=RKIND) :: rSquared, rbfValue, unitVectorDotProduct

    do j = 1, pointCount
      do i = j, pointCount
        rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha**
        rbfValue = evaluate_rbf(rSquared)
        unitVectorDotProduct = sum(unitVectors(i,:)*unitVectors(j,:))
        matrix(i,j) = rbfValue*unitVectorDotProduct
        matrix(j,i) = matrix(i,j)
      end do
    end do

    do j = 1, pointCount
      rSquared = sum((destinationPoint-sourcePoints(j,:))**2)/alpha**2
      rhs(j,:) = evaluate_rbf(rSquared)*unitVectors(j,:)
    end do

  end subroutine mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs!}}}

!***********************************************************************
!
!  routine mpas_set_up_vector_free_slip_rbf_matrix_and_rhs
!
!> \brief   MPAS RBF Vector Matrix and RHS setup routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine sets up the matrix and RHS for vector Free Slip RBF inte
!-----------------------------------------------------------------------
  subroutine mpas_set_up_vector_free_slip_rbf_matrix_and_rhs(pointCount,
    sourcePoints, isTangentToInterface, normalVectorIndex, unitVectors, 
    alpha, matrix, rhs)

    integer, intent(in) :: pointCount !< Input: Number of points
    integer, intent(in) :: dimensions !< Input: Number of dimensions
    real(kind=RKIND), dimension(pointCount,dimensions), intent(in) :: so
    logical, dimension(pointCount), intent(in) :: isTangentToInterface !
    integer, dimension(pointCount), intent(in) :: normalVectorIndex !< I
    real(kind=RKIND), dimension(pointCount,dimensions), intent(in) :: un
    real(kind=RKIND), dimension(dimensions), intent(in) :: destinationPo
    real(kind=RKIND), intent(in) :: alpha !< Input: Characteristic lengt
    real(kind=RKIND), dimension(pointCount,pointCount), intent(out) :: m
    real(kind=RKIND), dimension(pointCount,dimensions), intent(out) :: r

    integer :: i, j

    real(kind=RKIND) :: rSquared, rbfValue, rbfDerivOverR, normalVector(
      normalDotX, unitVectorDotProduct

    do j = 1, pointCount
      if(isTangentToInterface(j)) then
         do i = 1, pointCount
          rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha
          normalVector = unitVectors(normalVectorIndex(j),:) 
          normalDotX = sum(normalVector * (sourcePoints(j,:)-sourcePoint
          call mpas_evaluate_rbf_and_deriv(rSquared, rbfValue, rbfDerivO
          rbfDerivOverR = rbfDerivOverR/alpha**2
          unitVectorDotProduct = sum(unitVectors(i,:)*unitVectors(j,:))
          matrix(i,j) = rbfDerivOverR*normalDotX*unitVectorDotProduct
        end do
      else
        do i = 1, pointCount
          rSquared = sum((sourcePoints(i,:)-sourcePoints(j,:))**2)/alpha
          rbfValue = evaluate_rbf(rSquared)
          unitVectorDotProduct = sum(unitVectors(i,:)*unitVectors(j,:))
          matrix(i,j) = rbfValue*unitVectorDotProduct
        end do
      end if
    end do

    do j = 1, pointCount
      rSquared = sum((destinationPoint-sourcePoints(j,:))**2)/alpha**2
      rhs(j,:) = evaluate_rbf(rSquared)*unitVectors(j,:)
    end do

  end subroutine mpas_set_up_vector_free_slip_rbf_matrix_and_rhs!}}}

! Updated 10/24/2001.
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!   Program 4.3   !!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                       
! Please Note:                                                          
!                                                                       
! (1) This computer program is written by Tao Pang in conjunction with  
!     his book, "An Introduction to Computational Physics," published   
!     by Cambridge University Press in 1997.                            
!                                                                       
! (2) No warranties, express or implied, are made for this program.     
!                                                                       
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!PROGRAM EX43
!
!
! An example of solving linear equation set A(N,N)*X(N) = B(N)
! with the partial-pivoting Gaussian elimination scheme.  The
! numerical values are for the Wheatstone bridge example discussed
! in Section 4.1 in the book with all resistances being 100 ohms
! and the voltage 200 volts.
!
!  IMPLICIT NONE
!  INTEGER, PARAMETER :: N=3
!  INTEGER :: I,J
!  INTEGER, DIMENSION (N) :: INDX
!  REAL, DIMENSION (N) :: X,B
!  REAL, DIMENSION (N,N) :: A
!  DATA B /200.0,0.0,0.0/, &
!       ((A(I,J), J=1,N),I=1,N) /100.0,100.0,100.0,-100.0, &
!                         300.0,-100.0,-100.0,-100.0, 300.0/
!
!  call mpas_legs (A,N,B,X,INDX)
!
!  WRITE (6, "(F16.8)") (X(I), I=1,N)
!END PROGRAM EX43

!***********************************************************************
!
!  routine mpas_legs
!
!> \brief   MPAS Gaussian elimination solver routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine solves the equation A(N,N)*X(N) = B(N) with the partial-
!> Gaussian Elimination scheme. Copyright (c) Tao Pang 2001.
!-----------------------------------------------------------------------
subroutine mpas_legs (A,N,B,X,INDX)!{{{

  IMPLICIT NONE
  integer, INTENT (IN) :: N !< Input: Size of matrix and vectors
  integer, INTENT (OUT), DIMENSION (N) :: INDX !< Output: Pivot vector
  real(kind=RKIND), INTENT (INOUT), DIMENSION (N,N) :: A !< Input/Output
  real(kind=RKIND), INTENT (INOUT), DIMENSION (N) :: B !< Input/Output: 
  real(kind=RKIND), INTENT (OUT), DIMENSION (N) :: X !< Output: Solution

  integer :: I,J 
!
  CALL elgs (A,N,INDX)
!
  DO I = 1, N-1
    DO J = I+1, N
      B(INDX(J)) = B(INDX(J))-A(INDX(J),I)*B(INDX(I))
    END DO
  END DO
!
  X(N) = B(INDX(N))/A(INDX(N),N)
  DO I = N-1, 1, -1
    X(I) = B(INDX(I))
    DO J = I+1, N
      X(I) = X(I)-A(INDX(I),J)*X(J)
    END DO
    X(I) =  X(I)/A(INDX(I),I)
  END DO
!
END subroutine mpas_legs!}}}
!



! Updated 10/24/2001.
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!   Program 4.4   !!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                                       
! Please Note:                                                          
!                                                                       
! (1) This computer program is written by Tao Pang in conjunction with  
!     his book, "An Introduction to Computational Physics," published   
!     by Cambridge University Press in 1997.                            
!                                                                       
! (2) No warranties, express or implied, are made for this program.     
!                                                                       
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!***********************************************************************
!
!  routine migs
!
!> \brief   Matrix inversion routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine inverts the matrix A(N,N) and stores it in X(N,B)
!> Copyright (c) Tao Pang 2001.
!-----------------------------------------------------------------------
subroutine migs (A,N,X,INDX)!{{{
  IMPLICIT NONE
  integer, INTENT (IN) :: N !< Input: Size of matrix and inverse
  integer, INTENT (OUT), DIMENSION (N) :: INDX !< Output: Pivot vector
  real(kind=RKIND), INTENT (INOUT), DIMENSION (N,N):: A !< Input/Output:
  real(kind=RKIND), INTENT (OUT), DIMENSION (N,N):: X !< Output: Inverse
  real(kind=RKIND), DIMENSION (N,N) :: B
  integer :: I,J,K
!
  DO I = 1, N
    DO J = 1, N
      B(I,J) = 0.0
    END DO
  END DO
  DO I = 1, N
    B(I,I) = 1.0
  END DO
!
  CALL elgs (A,N,INDX)
!
  DO I = 1, N-1
    DO J = I+1, N
      DO K = 1, N
        B(INDX(J),K) = B(INDX(J),K)-A(INDX(J),I)*B(INDX(I),K)
      END DO
    END DO
  END DO
!
  DO I = 1, N
    X(N,I) = B(INDX(N),I)/A(INDX(N),N)
    DO J = N-1, 1, -1
      X(J,I) = B(INDX(J),I)
      DO K = J+1, N
        X(J,I) = X(J,I)-A(INDX(J),K)*X(K,I)
      END DO
      X(J,I) =  X(J,I)/A(INDX(J),J)
    END DO
  END DO
END subroutine migs!}}}

!***********************************************************************
!
!  routine elgs
!
!> \brief   Partial-pivoting Gaussian elimination routine
!> \author  Xylar Asay-Davis
!> \date    03/28/13
!> \details 
!> This routine performs the partial-pivoting Gaussian elimination.
!> Copyright (c) Tao Pang 2001.
!-----------------------------------------------------------------------

subroutine elgs (A,N,INDX)!{{{
!
! subroutine to perform the partial-pivoting Gaussian elimination.
! A(N,N) is the original matrix in the input and transformed matrix
! plus the pivoting element ratios below the diagonal in the output.
! INDX(N) records the pivoting order.  Copyright (c) Tao Pang 2001.
!
  IMPLICIT NONE
  integer, INTENT (IN) :: N !< Input: Size of matrix
  integer, INTENT (OUT), DIMENSION (N) :: INDX !< Output: Pivot vector
  real(kind=RKIND), INTENT (INOUT), DIMENSION (N,N) :: A !< Input/Output
  integer :: I,J,K,ITMP
  real(kind=RKIND) :: C1,PI,PI1,PJ
  real(kind=RKIND), DIMENSION (N) :: C
!
! Initialize the index
!
  DO I = 1, N
    INDX(I) = I
  END DO
!
! Find the rescaling factors, one from each row
!
  DO I = 1, N
    C1= 0.0
    DO J = 1, N
      !C1 = AMAX1(C1,ABS(A(I,J)))
      C1 = MAX(C1,ABS(A(I,J)))
    END DO
    C(I) = C1
  END DO
!
! Search the pivoting (largest) element from each column
!
  DO J = 1, N-1
    PI1 = 0.0
    DO I = J, N
      PI = ABS(A(INDX(I),J))/C(INDX(I))
      IF (PI.GT.PI1) THEN
        PI1 = PI
        K   = I
      ENDIF
    END DO
!
! Interchange the rows via INDX(N) to record pivoting order
!
    ITMP    = INDX(J)
    INDX(J) = INDX(K)
    INDX(K) = ITMP
    DO I = J+1, N
      PJ  = A(INDX(I),J)/A(INDX(J),J)
!
! Record pivoting ratios below the diagonal
!
      A(INDX(I),J) = PJ
!
! Modify other elements accordingly
!
      DO K = J+1, N
        A(INDX(I),K) = A(INDX(I),K)-PJ*A(INDX(J),K)
      END DO
    END DO
  END DO
!
END subroutine elgs!}}}

end module mpas_rbf_interpolation

