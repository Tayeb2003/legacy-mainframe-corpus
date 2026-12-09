!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_seaice_advection_incremental_remap_tracers
!
!> \brief  tracer setup for incremental remapping transport scheme
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This module contains routines for setting up the tracer data structu
!>  required by the incremental remapping scheme.
!
!-----------------------------------------------------------------------
module seaice_advection_incremental_remap_tracers

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_log, only: mpas_log_write

   implicit none
   private
   save

   public :: seaice_add_tracers_to_linked_list, &
             seaice_set_tracer_array_pointers,  &
             seaice_update_tracer_halo, &
             seaice_init_update_tracer_halo_exch_group

   ! the type that makes up each element in the linked list
   type, public :: tracer_type

      character(len=strKIND) :: tracerName
      character(len=strKIND) :: parentName

      integer :: ndims     ! number of dimensions in the tracer array
                           ! (nCategories, nCells) for 2D
                           ! (nLayer1, nCategories, nCells) for 3D
                           ! (nLayer1, nLayer2, nCategories, nCells) for

      ! tracer arrays
      real(kind=RKIND), dimension(:,:),   pointer :: array2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: array3D => null()

      ! mass*tracer products
      ! = mass for mass field
      ! = mass*tracer1 for tracers with one parent
      ! = mass*tracer1*tracer2 for tracers with two parents
      ! = mass*tracer1*tracer2*tracer3 for tracers with three parents
      real(kind=RKIND), dimension(:,:),   pointer :: massTracerProduct2D
      real(kind=RKIND), dimension(:,:,:), pointer :: massTracerProduct3D

      !TODO - Replace with one field, 2 time levels?
      ! global sums (over all cells)
      real(kind=RKIND), dimension(:), pointer :: globalSumInit2D => null
      real(kind=RKIND), dimension(:), pointer :: globalSumFinal2D => nul
      real(kind=RKIND), dimension(:,:), pointer :: globalSumInit3D => nu
      real(kind=RKIND), dimension(:,:), pointer :: globalSumFinal3D => n

      ! max/min tracer values in a local neighborhood
      real(kind=RKIND), dimension(:,:), pointer :: localMin2D => null()
      real(kind=RKIND), dimension(:,:), pointer :: localMax2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: localMin3D => null(
      real(kind=RKIND), dimension(:,:,:), pointer :: localMax3D => null(

      ! mask: = 1 if hasChild = T and tracer value is physically meaning
      !       set at runtime in IR subroutine
      integer, dimension(:,:),     pointer :: arrayMask2D => null()
      integer, dimension(:,:,:),   pointer :: arrayMask3D => null()

      ! fluxes across cell edges
      !                   (nCategories, nEdges) for 2D
      !          (nLayers, nCategories, nEdges) for 3D
      real(kind=RKIND), dimension(:,:),   pointer :: edgeFlux2D => null(
      real(kind=RKIND), dimension(:,:,:), pointer :: edgeFlux3D => null(

      ! tracer values at each quadrature point of departure triangles
      !                  (nCategories, nQuadPoints, nTriPerEdge, nEdges)
      !          (nLayers,nCategories, nQuadPoints, nTriPerEdge, nEdges)
      real(kind=RKIND), dimension(:,:,:,:),   pointer :: triangleValue2D
      real(kind=RKIND), dimension(:,:,:,:,:), pointer :: triangleValue3D

      ! coordinates of barycenter associated with this tracer
      ! The term 'barycenter' refers to a center of mass or related quan
      ! A mass-type field (0 parents) is defined to have its barycenter 
      ! A tracer with 1 parent has its barycenter at the center of mass*
      ! A tracer with 2 parents has its barycenter at the center of mass
      ! And so on.
      ! The barycenter for this tracer is the location where the child t
      ! Only mass-type fields (nParents = 0) are located at the geometri

      real(kind=RKIND), dimension(:,:),   pointer :: xBarycenter2D => nu
      real(kind=RKIND), dimension(:,:,:), pointer :: xBarycenter3D => nu

      real(kind=RKIND), dimension(:,:),   pointer :: yBarycenter2D => nu
      real(kind=RKIND), dimension(:,:,:), pointer :: yBarycenter3D => nu

      ! quantities needed for linear reconstruction (value at cell cente
      ! Note: The center value is the value at the geometric cell center
      !  difference from the value at the barycenter.
      ! xGrad and yGrad are the gradient components defined at the cell 

      real(kind=RKIND), dimension(:,:),   pointer :: center2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: center3D => null()

      real(kind=RKIND), dimension(:,:),   pointer :: xGrad2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: xGrad3D => null()

      real(kind=RKIND), dimension(:,:),   pointer :: yGrad2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: yGrad3D => null()

      ! pointer to parent tracer
      type(tracer_type), pointer :: parent => null()

      logical :: hasChild     ! true if this tracer has a child tracer

      integer :: nParents     ! = 1, 2 or 3 depending on place in tracer
                              ! = 0 for mass-like field

      logical :: isActive     ! true if tracer is active for this run

      ! initial pointer to the next element in the linked list (not yet 
      type(tracer_type), pointer :: nextInitial => null()

      ! pointer to the next element in the ordered linked list
      type(tracer_type), pointer :: next => null()

      ! some diagnostic arrays defined locally (for a single cell or a t
      real(kind=RKIND), dimension(:),   pointer :: massTracerProductTria
      real(kind=RKIND), dimension(:,:), pointer :: massTracerProductTria

      real(kind=RKIND), dimension(:),   pointer :: massTracerProductCell
      real(kind=RKIND), dimension(:,:), pointer :: massTracerProductCell

      real(kind=RKIND), dimension(:,:),   pointer :: valueQP2D => null()
      real(kind=RKIND), dimension(:,:,:), pointer :: valueQP3D => null()

   end type tracer_type

   type(tracer_type), pointer, public :: tracersHead ! the linked list, 

   logical, parameter :: verboseTracers = .false.
!   logical, parameter :: verboseTracers = .true.

contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_add_tracers_to_linked_list
!
!> \brief  construct a linked list of tracers
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine constructs a linked list of tracers, with iceAreaCatego
!>  at the head of the list.
!-----------------------------------------------------------------------

  subroutine seaice_add_tracers_to_linked_list(domain)

    type(domain_type), intent(in) :: &
         domain   !< Input:

    logical, pointer :: &
         pkgColumnTracerIceAgeActive, &
         pkgColumnTracerFirstYearIceActive, &
         pkgColumnTracerLevelIceActive, &
         pkgColumnTracerPondsActive, &
         pkgColumnTracerLidThicknessActive, &
         pkgColumnTracerEffectiveSnowDensityActive, &
         pkgColumnTracerSnowGrainRadiusActive, &
         pkgColumnTracerAerosolsActive, &
         pkgColumnBiogeochemistryActive, &
         pkgTracerBrineActive, &
         pkgTracerMobileFractionActive, &
         pkgTracerSkeletalAlgaeActive, &
         pkgTracerSkeletalNitrateActive, &
         pkgTracerSkeletalCarbonActive, &
         pkgTracerSkeletalAmmoniumActive, &
         pkgTracerSkeletalSilicateActive, &
         pkgTracerSkeletalDMSActive, &
         pkgTracerSkeletalNonreactiveActive, &
         pkgTracerSkeletalHumicsActive, &
         pkgTracerSkeletalDONActive, &
         pkgTracerSkeletalIronActive, &
         pkgTracerVerticalAlgaeActive, &
         pkgTracerVerticalNitrateActive, &
         pkgTracerVerticalCarbonActive, &
         pkgTracerVerticalAmmoniumActive, &
         pkgTracerVerticalSilicateActive, &
         pkgTracerVerticalDMSActive, &
         pkgTracerVerticalNonreactiveActive, &
         pkgTracerVerticalHumicsActive, &
         pkgTracerVerticalDONActive, &
         pkgTracerVerticalIronActive, &
         pkgTracerZAerosolsActive

    logical, pointer :: &
         config_use_level_meltponds, &
         config_use_floe_size_distribution

    type (mpas_pool_type), pointer :: configPool

    type(tracer_type), pointer :: thisTracer  ! diagnostic only

    nullify(tracersHead)
    nullify(thisTracer)

    ! add all the tracers to the linked list
    ! Note: These can be added in any order. They are reordered later to
    ! Note: The fractional ice area (iceAreaCategory) is actually a mass
    !       It is included here because it is the parent (or grandparent
    !        and is part of the tracer pool.
    ! Note: The ice and snow volume are not tracers (since volume = area
    !       but they are converted to thickness before being transported

    ! First the tracers that are always included:

    call add_tracer_to_tracer_linked_list(tracersHead, 'iceAreaCategory'
    call add_tracer_to_tracer_linked_list(tracersHead, 'iceVolumeCategor
    call add_tracer_to_tracer_linked_list(tracersHead, 'snowVolumeCatego
    call add_tracer_to_tracer_linked_list(tracersHead, 'surfaceTemperatu
    call add_tracer_to_tracer_linked_list(tracersHead, 'iceEnthalpy',   
    call add_tracer_to_tracer_linked_list(tracersHead, 'iceSalinity',   
    call add_tracer_to_tracer_linked_list(tracersHead, 'snowEnthalpy',  

    ! Next the tracers that might be included, depending on column packa

    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgColumn
                                                               pkgColumn
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer
    call MPAS_pool_get_package(domain % blocklist % packages, 'pkgTracer
                                                               pkgTracer

    configPool => domain % blocklist % configs
    call MPAS_pool_get_config(configPool, "config_use_level_meltponds", 
    call MPAS_pool_get_config(configPool, "config_use_floe_size_distribu

    if (pkgColumnTracerIceAgeActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'iceAge',     
    endif

    if (pkgColumnTracerFirstYearIceActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'firstYearIceA
    endif

    if (config_use_floe_size_distribution) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'floeSizeDist'
    endif

    if (pkgColumnTracerLevelIceActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'levelIceArea'
       call add_tracer_to_tracer_linked_list(tracersHead, 'levelIceVolum
    endif

    if (pkgColumnTracerPondsActive) then
       if (config_use_level_meltponds) then
          call add_tracer_to_tracer_linked_list(tracersHead, 'pondArea',
       else ! topo and sea-level ponds
          call add_tracer_to_tracer_linked_list(tracersHead, 'pondArea',
       endif
       call add_tracer_to_tracer_linked_list(tracersHead, 'pondDepth',  
    endif

    if (pkgColumnTracerLidThicknessActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'pondLidThickn
    endif

    ! snow density
    if (pkgColumnTracerEffectiveSnowDensityActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowIceMass',
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowLiquidMas
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowDensity',
    endif

    ! snow grain radius
    if (pkgColumnTracerSnowGrainRadiusActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowGrainRadi
    endif

    if (pkgColumnTracerAerosolsActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowScatterin
       call add_tracer_to_tracer_linked_list(tracersHead, 'snowBodyAeros
       call add_tracer_to_tracer_linked_list(tracersHead, 'iceScattering
       call add_tracer_to_tracer_linked_list(tracersHead, 'iceBodyAeroso
    endif

    ! brine height tracer
    if (pkgTracerBrineActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'brineFraction

    ! skeletal layer biogeochemistry
    if (pkgTracerSkeletalAlgaeActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalAlgae

    ! nitrate
    if (pkgTracerSkeletalNitrateActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalNitra

    ! carbon (DOC and DIC)
    if (pkgTracerSkeletalCarbonActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDOCCo
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDICCo
    endif

    ! DON (proteins...)
    if (pkgTracerSkeletalDONActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDONCo

    ! ammonium
    if (pkgTracerSkeletalAmmoniumActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalAmmon

    ! silicate
    if (pkgTracerSkeletalSilicateActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalSilic

    ! DMS and products
    if (pkgTracerSkeletalDMSActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDMSCo
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDMSPp
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDMSPd
    endif

    ! nonreactive mobile tracer
    if (pkgTracerSkeletalNonreactiveActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalNonre

    ! humic material
    if (pkgTracerSkeletalHumicsActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalHumic

    ! iron
    if (pkgTracerSkeletalIronActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalParti
       call add_tracer_to_tracer_linked_list(tracersHead, 'skeletalDisso
    endif

    ! vertical biogeochemistry
    ! fraction of tracer in the mobile phase
    if (pkgTracerMobileFractionActive) &
       call add_tracer_to_tracer_linked_list(tracersHead, 'mobileFractio

    ! algal nitrogen
    if (pkgTracerVerticalAlgaeActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAlgae
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAlgae
    endif

    ! nitrate
    if (pkgTracerVerticalNitrateActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalNitra
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalNitra
    endif

    ! carbon
    if (pkgTracerVerticalCarbonActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDOCSn
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDICSn
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDOCIc
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDICIc
    endif

    ! DON (proteins...)
    if (pkgTracerVerticalDONActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDONSn
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDONIc
    endif

    ! ammonium
    if (pkgTracerVerticalAmmoniumActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAmmon
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAmmon
    endif

    ! silicate
    if (pkgTracerVerticalSilicateActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalSilic
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalSilic
    endif

    ! DMS and related products
    if (pkgTracerVerticalDMSActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSSn
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSPp
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSPd
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSIc
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSPp
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDMSPd
    endif

    ! nonreactive mobile tracer
    if (pkgTracerVerticalNonreactiveActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalNonre
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalNonre
    endif

    ! humic material
    if (pkgTracerVerticalHumicsActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalHumic
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalHumic
    endif

    ! iron
    if (pkgTracerVerticalIronActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalParti
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDisso
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalParti
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalDisso
    endif

    ! vertical aerosols
    if (pkgTracerZAerosolsActive) then
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAeros
       call add_tracer_to_tracer_linked_list(tracersHead, 'verticalAeros
    endif

    if (verboseTracers) then
       thisTracer => tracersHead
       call mpas_log_write(' ')
       call mpas_log_write('Tracers in initial list:')
       call mpas_log_write(' ')
       do while (associated(thisTracer))
          call mpas_log_write('Tracer: '//trim(thisTracer % tracerName))
          if (associated(thisTracer % nextInitial)) then
             call mpas_log_write('next: '//trim(thisTracer % nextInitial
          endif
          call mpas_log_write(' ')
          thisTracer => thisTracer % nextInitial
       enddo
    endif

    ! set the connectivity in the list
    call create_tracers_connectivity(tracersHead)

    ! calculate the number of parents for each tracer
    call set_parent_numbers(tracersHead)

    ! remove inactive tracers from the list
    call remove_inactive_tracers(domain, tracersHead)

    ! set the ordered list
    ! The resulting list will have the Type 1 tracers first, followed by
    ! IR requires this order so as to compute parent properties before t
    call set_tracer_order(tracersHead)

    !WHL - debug
    if (verboseTracers) then
       thisTracer => tracersHead
       call mpas_log_write(' ')
       call mpas_log_write('Tracers in ordered list:')
       call mpas_log_write(' ')
       do while (associated(thisTracer))
          call mpas_log_write('Tracer: '//trim(thisTracer % tracerName))
          call mpas_log_write('Parent: '//trim(thisTracer % parentName))
          call mpas_log_write('hasChild: $l', logicArgs=(/thisTracer % h
          call mpas_log_write('nParents: $i', intArgs=(/thisTracer % nPa
          if (associated(thisTracer % next)) then
             call mpas_log_write('next: '//trim(thisTracer % next % trac
          endif
          call mpas_log_write(' ')
          thisTracer => thisTracer % next
       enddo
       if (associated(tracersHead)) call mpas_log_write('tracersHead:'//
    endif

  end subroutine seaice_add_tracers_to_linked_list

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine add_tracer_to_tracer_linked_list
!
!> \brief  add a tracer to the linked list
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine adds a tracer to the linked list.
!-----------------------------------------------------------------------

  subroutine add_tracer_to_tracer_linked_list(tracersHead, &
                                              tracerName,  &
                                              parentName)

    type(tracer_type), pointer :: &
         tracersHead ! pointer to first element of linked list

    character(len=*), intent(in) :: &
         tracerName, &
         parentName

    type(tracer_type), pointer :: &
         newTracer

    ! see if the linked list has any elements yet
    if (.not. associated(tracersHead)) then

       ! no elements yet
       allocate(tracersHead)
       nullify(tracersHead % nextInitial)
       newTracer => tracersHead

    else

       ! already have elements in linked list

       ! do this so we do not alter the original pointer; it is always t
       newTracer => tracersHead

       ! search for the end of the list
       do while (associated(newTracer % nextInitial))
          newTracer => newTracer % nextInitial
       enddo

       ! found the end so allocate
       allocate(newTracer % nextInitial)
       newTracer => newTracer % nextInitial
       nullify(newTracer % nextInitial)

    endif

    ! newTracer is the new linked list element ready to have stuff done 
    newTracer % tracerName = trim(tracerName)
    newTracer % parentName = trim(parentName)

    ! initialize hasChild and nParents; these are modified below
    newTracer % hasChild = .false.
    newTracer % nParents = 0

  end subroutine add_tracer_to_tracer_linked_list

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine create_tracers_connectivity
!
!> \brief  set pointer from child to parent tracers
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine sets pointers from each child tracer to its parent trac
!-----------------------------------------------------------------------

  subroutine create_tracers_connectivity(tracersHead)

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(tracer_type), pointer :: &
         thisTracer,  &
         parentTracer

    ! loop over the tracers in the linked list
    thisTracer => tracersHead
    do while (associated(thisTracer))

       ! loop over potential parent tracers
       parentTracer => tracersHead
       do while (associated(parentTracer))

          ! see if the potential parent tracer is the parent of the chil
          if (trim(parentTracer % tracerName) == trim(thisTracer % paren

             ! set the child parent pointer to the parent tracer
             thisTracer % parent => parentTracer

             ! set the parent tracer to have children
             parentTracer % hasChild = .true.

          endif

          parentTracer => parentTracer % nextInitial

       enddo

       thisTracer => thisTracer % nextInitial

    enddo  ! associated(thisTracer)

  end subroutine create_tracers_connectivity

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine set_parent_numbers
!
!> \brief  compute the number of parents for each tracer
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine determines the number of parents of each tracer.
!-----------------------------------------------------------------------

  subroutine set_parent_numbers(tracersHead)

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(tracer_type), pointer :: &
         thisTracer, &
         thisTracerParent

    ! loop over the tracers in the linked list
    thisTracer => tracersHead
    do while (associated(thisTracer))

       thisTracer % nParents = 0

       thisTracerParent => thisTracer % parent

       do while (associated(thisTracerParent))

          thisTracer % nParents = thisTracer % nParents + 1

          thisTracerParent => thisTracerParent % parent

       enddo

       thisTracer => thisTracer % nextInitial

    enddo

  end subroutine set_parent_numbers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine set_tracers_active
!
!> \brief  determine which tracers are active
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine determines whether each tracer is active.
!-----------------------------------------------------------------------

  subroutine set_tracers_active(domain, tracersHead)

    type(domain_type), intent(in) :: domain

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(tracer_type), pointer :: &
         tracer

    type (mpas_pool_type), pointer :: tracerPool

    type(MPAS_pool_field_info_type) :: fieldInfo

    ! loop over the tracers in the linked list
    tracer => tracersHead
    do while (associated(tracer))

       call MPAS_pool_get_subpool(domain % blocklist % structs, 'tracers

       call MPAS_pool_get_field_info(tracerPool, trim(tracer % tracerNam

       tracer % isActive = fieldInfo % isActive

       tracer => tracer % nextInitial

    enddo

  end subroutine set_tracers_active

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine remove_inactive_tracers
!
!> \brief  remove inactive tracers from the linked list
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine removes inactive tracers from the linked list.
!-----------------------------------------------------------------------

  subroutine remove_inactive_tracers(domain, tracersHead)

    type(domain_type), intent(in) :: domain

    type(tracer_type), pointer, intent(inout) :: &
         tracersHead ! this pointer should always point to the first ele
                     ! if the first element is inactive, it will be move

    type(tracer_type), pointer :: &
         tracer, &
         tracerPrev,  &
         childTracer

    type (mpas_pool_type), pointer :: tracerPool

    type(MPAS_pool_field_info_type) :: fieldInfo

    logical :: first ! initially true; set to false after the first acti

    call MPAS_pool_get_subpool(domain % blocklist % structs, 'tracers', 

    ! loop over the tracers in the linked list, and identify the active 
    tracer => tracersHead
    do while (associated(tracer))

       call MPAS_pool_get_field_info(tracerPool, trim(tracer % tracerNam

       tracer % isActive = fieldInfo % isActive

       tracer => tracer % nextInitial

    enddo

    ! loop over the tracers again, removing inactive tracers from the li

    first = .true.
    tracer => tracersHead
    tracerPrev => tracersHead

    do while (associated(tracer))

       if (tracer % isActive) then

          if (verboseTracers) then
             call mpas_log_write('Active tracer: '//trim(tracer % tracer
          endif

          ! move pointer to the next tracer
          tracerPrev => tracer
          tracer => tracer % nextInitial
          first = .false.

       else

          ! point the previous tracer to the next tracer (if not null) a
          ! remove this tracer from the list

          if (verboseTracers) then
             call mpas_log_write('Inactive tracer:'//trim(tracer % trace
          endif

          if (associated(tracer % nextInitial)) then
             tracerPrev % nextInitial => tracer % nextInitial

             if (first) then   ! this is the first element; move tracers
                tracersHead => tracer % nextInitial
             endif

             ! make sure the tracer to be nullified has no active childr
             if (tracer % hasChild) then

                ! loop over potential child tracers
                childTracer => tracersHead
                do while (associated(childTracer))

                   if (childTracer % nParents > 1) then  ! potential chi
                      if (trim(childTracer % parent % tracerName) == tri

                         ! this is a child of the tracer to be nullified
                         if (childTracer % isActive) then
                            call mpas_log_write('IR tracers: Cannot have
                            call mpas_log_write('Inactive parent:'//trim
                            call mpas_log_write('Active child:'//trim(ch
                         endif
                      endif
                   endif     ! nParents > 1

                   childTracer => childTracer % nextInitial

                enddo

             endif  ! tracer has child

             nullify(tracer)

             tracer => tracerPrev % nextInitial

          else  ! tracer % nextInitial is not associated; this is the en

             nullify(tracerPrev % nextInitial)
             nullify(tracer)

             if (first) then ! the list is empty; something is wrong
                nullify(tracersHead)
                call mpas_log_write('IR tracers: No active tracers for I
             endif

          endif  ! associated(tracer % nextInitial)

       endif     ! tracer is active

    enddo        ! tracer loop

  end subroutine remove_inactive_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine set_tracer_order
!
!> \brief  order the tracer linked list
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine orders the tracer linked list such that parent tracers
!>  always appear before their children.
!-----------------------------------------------------------------------

  subroutine set_tracer_order(tracersHead)

    type(tracer_type), pointer :: &
         tracersHead ! pointer to the first element of the linked list
                     ! altered here to point to the first element of the

    type(tracer_type), pointer :: &
         tracer, &
         tracerPrev, &
         tracerFirst

    integer :: &
         maxLevels, &
         tracerLevel

    ! determine the number of levels (1, 2 or 3, from max value of nPare

    maxLevels = 0

    tracer => tracersHead
    do while (associated(tracer))

       maxLevels = max(maxLevels,tracer % nParents)

       tracer => tracer % nextInitial

    enddo

    ! loop over the levels making sure the order is by levels
    nullify(tracerPrev)

    do tracerLevel = 0, maxLevels

       ! loop over tracers
       tracer => tracersHead
       do while (associated(tracer))

          ! see if the tracer is at the current level
          if (tracer % nParents == tracerLevel) then

             ! see if the previous tracer pointer is associated
             if (associated(tracerPrev)) then
                ! the previous tracer is associated so set the next poin
                tracerPrev % next => tracer   ! make this the next trace
                tracerPrev => tracer          ! make tracerPrev point to
             else
                ! set the first pointer in the new order
                tracerFirst => tracer
                tracerPrev => tracer
             endif

          endif

          tracer => tracer % nextInitial

       enddo

    enddo

    ! make the tracer object point to the new start of the list
    tracersHead => tracerFirst

  end subroutine set_tracer_order

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_set_tracer_array_pointers
!
!> \brief  set tracer pointers to the appropriate field objects
!> \author Adrian Turner and William Lipscomb
!> \date   March 2015
!> \details
!>  This routine sets tracer pointers to field objects retrieved from
!>  the appropriate pools.
!-----------------------------------------------------------------------

  subroutine seaice_set_tracer_array_pointers(tracersHead, block, timeLe

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(block_type), intent(inout) :: block

    integer, intent(in), optional :: timeLevelIn

    type(tracer_type), pointer :: &
         thisTracer

    type(MPAS_pool_type), pointer :: &
         tracerPool,              &! ice area plus tracer fields
         tracerMaskPool,          &! integer mask for each tracer
         tracerEdgeFluxPool,      &! edge flux for each tracer
         tracerProductPool,       &! mass-tracer products for each trace
         tracerTrianglePool,      &! tracer values at quadrature points 
         tracerBarycenterPool,    &! coordinates of barycenter associate
         tracerReconstructionPool,&! quantities needed for linear recons
         tracerConservationPool,  &! conserved quantities for each trace
         tracerMonotonicityPool    ! local max/min tracer values for che

    type(MPAS_pool_field_info_type) :: thisFieldInfo

    type(field1DReal), pointer :: tracerField1DReal
    type(field2DReal), pointer :: tracerField2DReal
    type(field3DReal), pointer :: tracerField3DReal
    type(field4DReal), pointer :: tracerField4DReal
    type(field5DReal), pointer :: tracerField5DReal

    type(field2DInteger), pointer :: tracerField2DInteger
    type(field3DInteger), pointer :: tracerField3DInteger

    integer :: timeLevel

    if (present(timeLevelIn)) then
       timeLevel = timeLevelIn
    else
       timeLevel = 1
    endif

    call MPAS_pool_get_subpool(block % structs, 'tracers', tracerPool)
    call MPAS_pool_get_subpool(block % structs, 'tracer_masks', tracerMa
    call MPAS_pool_get_subpool(block % structs, 'tracer_edge_fluxes', tr
    call MPAS_pool_get_subpool(block % structs, 'tracer_products', trace
    call MPAS_pool_get_subpool(block % structs, 'tracer_triangles', trac
    call MPAS_pool_get_subpool(block % structs, 'tracer_barycenter', tra
    call MPAS_pool_get_subpool(block % structs, 'tracer_reconstruction',
    call MPAS_pool_get_subpool(block % structs, 'tracer_conservation', t
    call MPAS_pool_get_subpool(block % structs, 'tracer_monotonicity', t

    ! loop over the tracers in the linked list

    thisTracer => tracersHead

    do while (associated(thisTracer))

       call MPAS_pool_get_field_info(tracerPool, trim(thisTracer % trace

       !NOTE: As of Aug. 2015, all tracers are formally 3D. But some (e.
       !       with a first (layer) index of dimension 1.
       !      For purposes of IR, it is easier to define a 2D pointer to
       !       a 3D pointer to iceAreaCategory(:,:,:).  This avoids some
       !       subroutines to handle parent and child tracers that are b
       !TODO - Remove this extra logic when fields like iceAreaCategory 

       if (thisFieldInfo%nDims == 2) then

          thisTracer % nDims = 2

       elseif (thisFieldInfo%nDims == 3) then   ! check whether the laye

          call MPAS_pool_get_field(tracerPool, trim(thisTracer % tracerN

          if (size(tracerField3DReal % array, 1) == 1) then   ! treat th
             thisTracer % nDims = 2
          else   ! size > 1; treat this as a 3D tracer
             thisTracer % nDims = 3
          endif

       endif

       if (thisFieldInfo%nDims == 2 .and. thisTracer % nDims == 2) then 

          call MPAS_pool_get_field(tracerPool, trim(thisTracer % tracerN
          thisTracer % array2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerMaskPool, trim(thisTracer % tra
          thisTracer % arrayMask2D => tracerField2DInteger % array
          call MPAS_pool_get_field(tracerEdgeFluxPool, trim(thisTracer %
          thisTracer % edgeFlux2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerProductPool, trim(thisTracer % 
          thisTracer % massTracerProduct2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerTrianglePool, trim(thisTracer %
          thisTracer % triangleValue2D => tracerField4DReal % array
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % xBarycenter2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % yBarycenter2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % center2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % xGrad2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % yGrad2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumInit2D => tracerField1DReal % array
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumFinal2D => tracerField1DReal % array
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMin2D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMax2D => tracerField2DReal % array

       elseif (thisFieldInfo%nDims == 3 .and. thisTracer % nDims == 2) t

          call MPAS_pool_get_field(tracerPool, trim(thisTracer % tracerN
          thisTracer % array2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerMaskPool, trim(thisTracer % tra
          thisTracer % arrayMask2D => tracerField3DInteger % array(1,:,:
          call MPAS_pool_get_field(tracerEdgeFluxPool, trim(thisTracer %
          thisTracer % edgeFlux2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerProductPool, trim(thisTracer % 
          thisTracer % massTracerProduct2D => tracerField3DReal % array(
          call MPAS_pool_get_field(tracerTrianglePool, trim(thisTracer %
          thisTracer % triangleValue2D => tracerField5DReal % array(1,:,
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % xBarycenter2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % yBarycenter2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % center2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % xGrad2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % yGrad2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumInit2D => tracerField2DReal % array(1,:)
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumFinal2D => tracerField2DReal % array(1,:
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMin2D => tracerField3DReal % array(1,:,:)
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMax2D => tracerField3DReal % array(1,:,:)

       elseif (thisFieldInfo%nDims == 3 .and. thisTracer % nDims == 3) t

          call MPAS_pool_get_field(tracerPool, trim(thisTracer % tracerN
          thisTracer % array3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerMaskPool, trim(thisTracer % tra
          thisTracer % arrayMask3D => tracerField3DInteger % array
          call MPAS_pool_get_field(tracerEdgeFluxPool, trim(thisTracer %
          thisTracer % edgeFlux3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerProductPool, trim(thisTracer % 
          thisTracer % massTracerProduct3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerTrianglePool, trim(thisTracer %
          thisTracer % triangleValue3D => tracerField5DReal % array
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % xBarycenter3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerBarycenterPool, trim(thisTracer
          thisTracer % yBarycenter3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % center3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % xGrad3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerReconstructionPool, trim(thisTr
          thisTracer % yGrad3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumInit3D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerConservationPool, trim(thisTrac
          thisTracer % globalSumFinal3D => tracerField2DReal % array
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMin3D => tracerField3DReal % array
          call MPAS_pool_get_field(tracerMonotonicityPool, trim(thisTrac
          thisTracer % localMax3D => tracerField3DReal % array

       endif  ! nDims

       thisTracer => thisTracer % next

    enddo   ! associated(tracer)

  end subroutine seaice_set_tracer_array_pointers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_update_tracer_halo
!
!> \brief  halo update for tracers
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine does a halo update for each tracer in the linked list.
!-----------------------------------------------------------------------

  subroutine seaice_update_tracer_halo(tracersHead, domain, timeLevelIn)

    use mpas_dmpar

    use seaice_diagnostics, only: &
         seaice_load_balance_timers

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(domain_type), intent(inout) :: domain

    integer, intent(in), optional :: timeLevelIn

    logical, pointer :: &
         config_use_halo_exch, &
         config_aggregate_halo_exch

    call seaice_load_balance_timers(domain, "advection before")

    call MPAS_pool_get_config(domain % configs, "config_use_halo_exch", 
    if (config_use_halo_exch) then

       call MPAS_pool_get_config(domain % configs, "config_aggregate_hal
       if (config_aggregate_halo_exch) then

          call update_tracer_halo_exch_group(tracersHead, domain, timeLe

       else

          call update_tracer_halo(tracersHead, domain, timeLevelIn)

       endif

    endif ! config_use_halo_exch

    call seaice_load_balance_timers(domain, "advection after")

  end subroutine seaice_update_tracer_halo

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_update_tracer_halo
!
!> \brief  halo update for tracers
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine does a halo update for each tracer in the linked list.
!-----------------------------------------------------------------------

  subroutine update_tracer_halo(tracersHead, domain, timeLevelIn)

    use mpas_dmpar

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(domain_type), intent(inout) :: domain

    integer, intent(in), optional :: timeLevelIn

    type(tracer_type), pointer :: &
         thisTracer

    integer :: timeLevel

    if (present(timeLevelIn)) then
       timeLevel = timeLevelIn
    else
       timeLevel = 1
    endif

    thisTracer => tracersHead   ! point to first element of linked list
    do while(associated(thisTracer))

       if (verboseTracers) call mpas_log_write('Halo update:'//trim(this

       call MPAS_dmpar_field_halo_exch(domain, trim(thisTracer % tracerN

       thisTracer => thisTracer % next

    enddo  ! associated(thisTracer)

  end subroutine update_tracer_halo

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_init_update_tracer_halo_exch_group
!
!> \brief  halo update for tracers
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine does a halo update for each tracer in the linked list.
!-----------------------------------------------------------------------

  subroutine seaice_init_update_tracer_halo_exch_group(tracersHead, doma

    use mpas_dmpar

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(domain_type), intent(inout) :: domain

    type(tracer_type), pointer :: &
         thisTracer

    character(len=strKIND) :: &
         exchangeGroupName

    integer :: &
         iTimeLevel, &
         ierr

    logical, pointer :: &
         config_aggregate_halo_exch, &
         config_reuse_halo_exch

    call MPAS_pool_get_config(domain % configs, "config_aggregate_halo_e
    call MPAS_pool_get_config(domain % configs, "config_reuse_halo_exch"

    if (config_aggregate_halo_exch) then

       do iTimeLevel = 1, 2

          write(exchangeGroupName,fmt='(a,i1)') 'tracerAdvectionHaloExch

          call mpas_dmpar_exch_group_create(domain, trim(exchangeGroupNa
          if (ierr /= MPAS_DMPAR_NOERR) then
             call MPAS_log_write("failure to create "//trim(exchangeGrou
          endif

          thisTracer => tracersHead   ! point to first element of linked
          do while(associated(thisTracer))

             if (verboseTracers) call mpas_log_write('Halo update:'//tri

             call mpas_dmpar_exch_group_add_field(domain, trim(exchangeG
             if (ierr /= MPAS_DMPAR_NOERR) then
                call MPAS_log_write("failure to add "//trim(thisTracer %
             endif

             thisTracer => thisTracer % next

          enddo  ! associated(thisTracer)

          ! halo reuse
          if (config_reuse_halo_exch) then

             call mpas_dmpar_exch_group_build_reusable_buffers(domain, t
             if (ierr /= MPAS_DMPAR_NOERR) then
                call MPAS_log_write("failure to build reusable buffers f
             endif

          endif ! config_reuse_halo_exch

       enddo ! iTimeLevel

    endif ! config_aggregate_halo_exch

  end subroutine seaice_init_update_tracer_halo_exch_group

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_update_tracer_halo
!
!> \brief  halo update for tracers
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine does a halo update for each tracer in the linked list.
!-----------------------------------------------------------------------

  subroutine update_tracer_halo_exch_group(tracersHead, domain, timeLeve

    use mpas_dmpar

    type(tracer_type), pointer, intent(in) :: &
         tracersHead ! do not alter this pointer - it should always poin

    type(domain_type), intent(inout) :: domain

    integer, intent(in), optional :: timeLevelIn

    integer :: timeLevel

    character(len=strKIND) :: &
         exchangeGroupName

    integer :: &
         ierr

    logical, pointer :: &
         config_reuse_halo_exch

    if (present(timeLevelIn)) then
       timeLevel = timeLevelIn
    else
       timeLevel = 1
    endif

    write(exchangeGroupName,fmt='(a,i1)') 'tracerAdvectionHaloExchangeGr

    if (verboseTracers) call mpas_log_write('Halo group update:'//trim(e

    ! aggregated halo exchange
    call MPAS_pool_get_config(domain % configs, "config_reuse_halo_exch"
    if (.not. config_reuse_halo_exch) then

       ! without reuse
       call mpas_dmpar_exch_group_full_halo_exch(domain, trim(exchangeGr
       if (ierr /= MPAS_DMPAR_NOERR) then
          call MPAS_log_write("failure to perform halo exchange for "//t
       endif

    else

       ! with reuse
       call mpas_dmpar_exch_group_reuse_halo_exch(domain, trim(exchangeG
       if (ierr /= MPAS_DMPAR_NOERR) then
          call MPAS_log_write("failure to perform reuse halo exchange fo
       endif

    endif ! config_reuse_halo_exch

  end subroutine update_tracer_halo_exch_group

  !-----------------------------------------------

end module seaice_advection_incremental_remap_tracers
