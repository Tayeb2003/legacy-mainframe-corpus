module ocn_comp_mct

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!BOP
! !MODULE: ocn_comp_mct
! !INTERFACE:

! !DESCRIPTION:
!  This is the main driver for the Model for Predication Across Scales O
!
! !USES:
   use mct_mod
   use esmf
   use seq_flds_mod
   use seq_cdata_mod
   use seq_infodata_mod
   use seq_timemgr_mod
   use seq_comm_mct,      only : seq_comm_suffix, seq_comm_inst, seq_com
   use shr_file_mod
   use shr_cal_mod,       only : shr_cal_date2ymd
   use shr_sys_mod
   use shr_taskmap_mod,   only : shr_taskmap_write
   use shr_pio_mod
   use perf_mod

   use mpaso_cpl_indices
   use mpaso_mct_vars

   use mpas_framework
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_stream_manager
   use mpas_kind_types
   use mpas_io_units
   use mpas_timekeeping
   use mpas_bootstrapping
   use mpas_dmpar
   use mpas_constants
   use mpas_log
#ifdef HAVE_MOAB
   use shr_kind_mod    , only: cxx => SHR_KIND_CXX
   use mpas_moabmesh
   use seq_comm_mct, only: MPOID
   use seq_comm_mct,      only: num_moab_exports
   use iMOAB, only: iMOAB_DefineTagStorage, iMOAB_SetDoubleTagStorage, i
#endif
   use iso_c_binding, only : c_char, c_loc, c_ptr, c_int
   use mpas_c_interfacing, only : mpas_f_to_c_string, mpas_c_to_f_string

   use ocn_core
   use ocn_core_interface
   use ocn_forcing
   use ocn_constants
   use ocn_analysis_driver
   use ocn_time_integration
   use ocn_time_average_coupled
   use ocn_frazil_forcing
   use ocn_equation_of_state
   use ocn_surface_land_ice_fluxes
   use ocn_diagnostics
   use ocn_diagnostics_variables
   use ocn_tracer_short_wave_absorption
   use ocn_tracer_short_wave_absorption_variable
   use ocn_tracer_ecosys
   use ocn_tracer_CFC
   use ocn_tracer_surface_restoring
   use ocn_gm
   use ocn_config
   use ocn_submesoscale_eddies
   use ocn_eddy_parameterization_helpers
   use ocn_scaled_dismf
   use ocn_scaled_sfwf
!
! !PUBLIC MEMBER FUNCTIONS:
  implicit none
  public :: ocn_init_mct
  public :: ocn_run_mct
  public :: ocn_final_mct
  SAVE
  private                              ! By default make data private

!
! ! PUBLIC DATA:
!
! !REVISION HISTORY:
! Author: Doug Jacobsen
!
!EOP
! !PRIVATE MODULE FUNCTIONS:
  private :: ocn_export_mct
  private :: ocn_import_mct
  private :: ocn_SetGSMap_mct
  private :: ocn_domain_mct
!
! !PRIVATE MODULE VARIABLES
#ifdef HAVE_MOAB
  integer , private :: mblsize, totalmbls, totalmbls_r
  real (kind=RKIND) , allocatable, private :: o2x_om(:,:)
  real (kind=RKIND) , allocatable, private :: o2x_om2(:,:)

  real (kind=RKIND) , allocatable, private :: x2o_om(:,:)
  real (kind=RKIND) , allocatable, private :: x2o_om2(:,:)
#endif

  ! Module variable to save accumulatedFrazilIceMass values before they 
  real (kind=RKIND), allocatable, private :: saved_accumulatedFrazilIceM
  real (kind=RKIND), allocatable, private :: saved_accumulatedFrazilIceE
  real (kind=RKIND), allocatable, private :: saved_accumulatedFrazilIceS
  integer, private :: saved_frazil_allocated_size = 0
  logical, private :: saved_frazil_initialized = .false.


  integer, private ::   &
      my_task

   integer  :: nsend, nrecv

   character(len=StrKIND) :: runtype, coupleTimeStamp

   type(seq_infodata_type), pointer :: infodata
   type (iosystem_desc_t), pointer :: io_system
   integer :: ocnLogUnit ! unit number for ocn log

   !! MPASO Datatypes
   type (core_type), pointer :: corelist => null()
   type (domain_type), pointer:: domain
   integer :: itimestep, &  ! time step number for MPAS
              ocn_cpl_dt    ! length of coupling interval in seconds - s

   real (kind=RKIND) :: precFactor

!=======================================================================

contains

!***********************************************************************
!BOP
!
! !IROUTINE: ocn_init_mct
!
! !INTERFACE:
  subroutine ocn_init_mct( EClock, cdata_o, x2o_o, o2x_o, NLFilename )!{
!
! !DESCRIPTION:
! Initialize MPASO
!
! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock), intent(inout) :: EClock
    type(seq_cdata), intent(inout) :: cdata_o
    type(mct_aVect), intent(inout) :: x2o_o, o2x_o
    character(len=*), optional, intent(in) :: NLFilename ! Namelist file

! !REVISION HISTORY:
! Author: Doug Jacobsen
!EOP
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

    type (domain_type), pointer :: domain_ptr

    integer :: OCNID, mpicom_o, lsize, start_ymd, start_tod, start_year,
       start_month, start_hour, iyear, mpas_o_cpl_dt, pio_iotype
    integer :: shrloglev, shrlogunit !< shr log level and log unit
    integer :: ocnPossibleErrUnit !< unit number to reserve for if a err

    type(mct_gsMap), pointer :: gsMap_o

    type(mct_gGrid), pointer :: dom_o

    integer :: errorCode  ! error code
    integer :: ioerr
    character(len=StrKIND) :: ioerrstr, scratchFName

    character(len=StrKIND) :: cpl_seq_option

    type (MPAS_Time_Type) :: currTime
    integer :: iam, npes, ierr, ierr_local
    integer :: iyear0, imonth0
    character(len=StrKIND)  :: starttype          ! infodata start type
    character(len=StrKIND)  :: timeStamp
    character(len=StrKIND)  :: nml_filename
    character(len=16) :: inst_suffix
    integer :: inst_index
    integer :: lbnum

    type (MPAS_Time_Type) :: alarmStartTime
    type (MPAS_TimeInterval_Type) :: alarmTimeStep
    type (block_type), pointer :: block_ptr

    type (mpas_pool_type), pointer :: meshPool, statePool, &
                                      forcingPool, &
                                      ecosysFrazilForcingPool, &
                                      averagePool, scratchPool

    logical :: exists
    logical :: verbose_taskmap_output                ! true then use ver

    character(kind=c_char), dimension(StrKIND+1) :: c_filename       ! S
    integer(kind=c_int) :: c_comm
    integer(kind=c_int) :: c_ierr
    type (c_ptr) :: mgr_p
    character(len=StrKIND) :: mesh_stream
    character(len=StrKIND) :: mesh_filename
    character(len=StrKIND) :: mesh_filename_temp
    character(len=StrKIND) :: ref_time_temp
    character(len=StrKIND) :: filename_interval_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_mesh_stream
    character(kind=c_char), dimension(StrKIND+1) :: c_mesh_filename_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_ref_time_temp
    character(kind=c_char), dimension(StrKIND+1) :: c_filename_interval_
    character(kind=c_char), dimension(StrKIND+1) :: c_iotype
    character(len=8) :: c_inst_index ! instance number
    character(len=8) :: c_npes       ! number of pes
    type (MPAS_Time_type) :: start_time
    type (MPAS_Time_type) :: ref_time
    type (MPAS_TimeInterval_type) :: filename_interval
    type (MPAS_TimeInterval_type) :: denInterval, remInterval, zeroInter
    integer (kind=I8KIND) :: numDivs
    character(len=StrKIND) :: start_timestamp
    character(len=StrKIND) :: iotype
    logical :: streamsExists
    integer :: mesh_iotype
    logical :: ocn_c2_glcshelf

    logical, pointer :: tempLogicalConfig
    character(len=StrKIND), pointer :: tempCharConfig

    logical, pointer :: config_use_ecosysTracers
    logical, pointer :: config_use_ecosys_frazil_tendencies
    logical, pointer :: config_use_CFCTracers
    logical, pointer :: config_use_activeTracers_surface_restoring
    logical, pointer :: config_use_surface_salinity_monthly_restoring
    logical, pointer :: config_scale_dismf_by_removed_ice_runoff
    character (len=StrKIND), pointer :: config_land_ice_flux_mode

    ! ssh coupling interval initialization
    integer, pointer :: index_avgZonalSSHGradient, index_avgMeridionalSS
    real (kind=RKIND), dimension(:,:), pointer :: avgSSHGradient
    real (kind=RKIND), pointer :: &
       runningMeanRemovedIceRunoff ! the area integrated, running mean o

    ! freshwater balance adjustment
    logical, pointer :: config_use_precip_scaling
    character (len=StrKIND), pointer :: config_precip_scaling_mode
    real (kind=RKIND), pointer :: SFWFScalingFactor ! scaling factor on 
    real(kind=RKIND), pointer :: scalingFactor

#ifdef HAVE_MOAB
    character*100 outfile, wopts
     integer :: ierrmb, numco, tagtype, tagindex, ent_type
    character(CXX) :: tagname

#endif
    interface
       subroutine xml_stream_parser(xmlname, mgr_p, comm, ierr) bind(c)
          use iso_c_binding, only : c_char, c_ptr, c_int
          character(kind=c_char), dimension(*), intent(in) :: xmlname
          type (c_ptr), intent(inout) :: mgr_p
          integer(kind=c_int), intent(inout) :: comm
          integer(kind=c_int), intent(out) :: ierr
       end subroutine xml_stream_parser

       subroutine xml_stream_get_attributes(xmlname, streamname, comm, f
          use iso_c_binding, only : c_char, c_int
          character(kind=c_char), dimension(*), intent(in) :: xmlname
          character(kind=c_char), dimension(*), intent(in) :: streamname
          integer(kind=c_int), intent(inout) :: comm
          character(kind=c_char), dimension(*), intent(out) :: filename
          character(kind=c_char), dimension(*), intent(out) :: ref_time
          character(kind=c_char), dimension(*), intent(out) :: filename_
          character(kind=c_char), dimension(*), intent(out) :: io_type
          integer(kind=c_int), intent(out) :: ierr
       end subroutine xml_stream_get_attributes
    end interface

!-----------------------------------------------------------------------
!
!   setup mpaso data structures
!
!-----------------------------------------------------------------------
    allocate(corelist)
    nullify(corelist % next)

    allocate(corelist % domainlist)
    nullify(corelist % domainlist % next)

    domain => corelist % domainlist
    domain % core => corelist

    call mpas_allocate_domain(domain)

!-----------------------------------------------------------------------
!
!   set cdata pointers
!
!-----------------------------------------------------------------------
    errorCode = 0

    call seq_cdata_setptrs(cdata_o, ID=OCNID, mpicom=mpicom_o, &
         gsMap=gsMap_o, dom=dom_o, infodata=infodata)

    MPASO_MCT_OCNID =  OCNID
    MPASO_MCT_gsMap_o => gsMap_o
    MPASO_MCT_dom_o   => dom_o

    call MPI_comm_rank(mpicom_o,iam,ierr)
#if (defined _MEMTRACE)
    if(iam == 0) then
        lbnum=1
        call memmon_dump_fort('memmon.out','ocn_init_mct:start::',lbnum)
    endif
#endif

    ! Determine coupling type
    call seq_infodata_GetData(infodata, cpl_seq_option=cpl_seq_option)


!-----------------------------------------------------------------------
!
!   initialize the model run
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!
!   first initializaiton phase of mpaso
!   initialize mpaso because grid information is needed for
!   creation of GSMap_ocn.
!   call mpaso initialization routines
!
!-----------------------------------------------------------------------

    call t_startf('mpaso_init1')

    io_system => shr_pio_getiosys(ocnid)

    pio_iotype = shr_pio_getiotype(ocnid)
!    call MPAS_io_set_iotype(domain % iocontext, pio_iotype)
    call MPAS_io_unset_iotype(domain % iocontext)

    ! ----------------
    ! Set up log file information
    ! ----------------
    inst_suffix = seq_comm_suffix(ocnID) ! a suffix to append to log fil
    ocnLogUnit = shr_file_getUnit() ! reserve unit number for log unit
    ocnPossibleErrUnit = shr_file_getUnit() ! reserve unit number for po

    ! Note: In following code, a file ocn_modelio.nml is queried to dete
    ! This file is generated when a case is created.  The default file n
    if (iam==0) then
       inquire(file='ocn_modelio.nml'//trim(inst_suffix),exist=exists)
       call shr_file_setio('ocn_modelio.nml'//trim(inst_suffix), ocnLogU
    endif

    ! Store shr log unit and level so we can reassign them later when OC
    call shr_file_getLogUnit(shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    ! Set the shr log unit to be the ocnLogUnit
    call shr_file_setLogUnit(ocnLogUnit)

    domain_ptr => domain

    ! Write to ocnLogUnit here, because the log module is not open yet.
    if (iam==0) write(ocnLogUnit,'(a,i6)') '=== Beginning ocn_init_mct: 

    call mpas_framework_init_phase1(domain % dminfo, mpicom_o)

    ! Identify SMP nodes and process/SMP mapping for this instance
    ! (Assume that processor names are SMP node names on SMP clusters.)
    inst_index = seq_comm_inst(ocnID)
    write(c_inst_index,'(i8)') inst_index

    if (info_taskmap_comp > 0) then

       if (info_taskmap_comp == 1) then
          verbose_taskmap_output = .false.
       else
          verbose_taskmap_output = .true.
       endif

       call MPI_comm_size(mpicom_o,npes,ierr)
       write(c_npes,'(i8)') npes

       if (iam==0) then
          write(ocnLogUnit,'(/,3A)') &
             trim(adjustl(c_npes)), &
             ' pes participating in computation of MPAS-OCEAN instance #
             trim(adjustl(c_inst_index))
          call shr_sys_flush(ocnLogUnit)
       endif

       call t_startf("shr_taskmap_write")
       call shr_taskmap_write(ocnLogUnit, mpicom_o,                 &
                              'OCN #'//trim(adjustl(c_inst_index)), &
                              verbose=verbose_taskmap_output        )
       call t_stopf("shr_taskmap_write")

    endif

    ! Setup function pointers for MPASO core and domain types
    call ocn_setup_core(corelist)
    call ocn_setup_domain(domain_ptr)
    domain_ptr % domainID = 0

    ! ===========
    ! Initialize log manager
    call mpas_log_init(domain % logInfo, domain, unitNumbers=(/ocnLogUni
    if ( ierr /= 0 ) then
       write(ocnLogUnit,*) 'ERROR: log init failed for core ' // trim(do
       call mpas_dmpar_abort(domain % dminfo)
    end if

    ! Set core specific options here
    ! Disable output from all but the master task for E3SM!
    ! (This overrides the default set by mpas_log_init based on MPAS_DEB
    if (iam /= 0) then
       domain % logInfo % outputLog % isActive = .false.
    endif

    ! After core has had a chance to modify log defaults, open the outpu
    call mpas_log_open(err=ierr)
    if ( ierr /= 0 ) then
       write(ocnLogUnit,*) 'ERROR: log open failed for core ' // trim(do
       call mpas_dmpar_abort(domain % dminfo)
    end if
    ! ===========


    ! ----------
    ! Process namelist and streams files
    ! ----------
    ! Override the names of the stream and namelist files
    domain_ptr % namelist_filename = 'mpaso_in' // trim(inst_suffix)
    domain_ptr % streams_filename = 'streams.ocean' // trim(inst_suffix)

    ! Setup namelist variables, and read the namelist
    ierr = domain_ptr % core % setup_namelist(domain_ptr % configs, doma
    if ( ierr /= 0 ) then
       call mpas_log_write('Namelist setup failed for core ' // trim(dom
    end if

    call mpas_framework_init_phase2(domain_ptr, io_system)

    ! Define package variables
    ierr = domain_ptr % core % define_packages(domain_ptr % packages)
    if ( ierr /= 0 ) then
       call mpas_log_write('Package definition failed for core ' // trim
    end if

    ! Setup packages (i.e. determine if they should be on or off)
    ierr = domain_ptr % core % setup_packages(domain_ptr % configs, doma
    if ( ierr /= 0 ) then
       call mpas_log_write('Package setup failed for core ' // trim(doma
    end if

    ! Setup decompositions available for dimensions
    ierr = domain_ptr % core % setup_decompositions(domain_ptr % decompo
    if ( ierr /= 0 ) then
       call mpas_log_write('Decomposition setup failed for core ' // tri
    end if


    ! ----------
    ! Override namelist options based on start type
    ! ----------
    call mpaso_cpl_indices_set()
    call seq_infodata_GetData( infodata, start_type=starttype)
    if (     trim(starttype) == trim(seq_infodata_start_type_start)) the
       runtype = "initial"
    else if (trim(starttype) == trim(seq_infodata_start_type_cont) ) the
       runtype = "continue"
    else if (trim(starttype) == trim(seq_infodata_start_type_brnch)) the
       runtype = "branch"
    else
       call mpas_log_write('ocn_comp_mct ERROR: infodata provided unknow
    end if
    if (runtype == "initial") then ! Start up run
        ! Turn off restart
        call mpas_pool_get_config(domain_ptr % configs, "config_do_resta
        tempLogicalConfig = .false.

        ! Setup start time. Will be over written later when clocks are s
        call mpas_pool_get_config(domain_ptr % configs, "config_start_ti
        tempCharConfig = trim(tempCharConfig) // "0:00:00"

        ! Setup run duration. Will be ignored in coupled run, since coup
        call mpas_pool_get_config(domain_ptr % configs, "config_run_dura
        tempCharConfig = "0001-00-00_00:00:00"
    else if (runtype == "continue" .or. runtype == "branch") then ! Rest
        ! Turn on restart
        call mpas_pool_get_config(domain_ptr % configs, "config_do_resta
        tempLogicalConfig = .true.

        ! Set start time to be read from file
        call mpas_pool_get_config(domain_ptr % configs, "config_start_ti
        tempCharConfig = "file"

        ! Setup run duration. Will be ignored in coupled run, since coup
        call mpas_pool_get_config(domain_ptr % configs, "config_run_dura
        tempCharConfig = "0001-00-00_00:00:00"
    end if

    ! Setup MPASO simulation clock
    ierr = domain_ptr % core % setup_clock(domain_ptr % clock, domain_pt
    if ( ierr /= 0 ) then
       call mpas_log_write('Clock setup failed for core ' // trim(domain
    end if

    call mpas_log_write('Reading streams configuration from file '//trim
    inquire(file=trim(domain % streams_filename), exist=streamsExists)

    if ( .not. streamsExists ) then
       call mpas_log_write('Streams file '//trim(domain % streams_filena
    end if

    !
    ! Using information from the namelist, a graph.info file, and a file
    !    mesh fields, build halos and allocate blocks in the domain
    !
    ierr = domain_ptr % core % get_mesh_stream(domain_ptr % configs, mes
    if ( ierr /= 0 ) then
       call mpas_log_write('Failed to find mesh stream for core ' // tri
    end if


    call mpas_f_to_c_string(domain % streams_filename, c_filename)
    call mpas_f_to_c_string(mesh_stream, c_mesh_stream)
    c_comm = domain_ptr % dminfo % comm
    call xml_stream_get_attributes(c_filename, c_mesh_stream, c_comm, &
                                   c_mesh_filename_temp, c_ref_time_temp
                                   c_filename_interval_temp, c_iotype, c
    if (c_ierr /= 0) then
       call mpas_log_write('xml_stream_get_attributes failed.', MPAS_LOG
    end if
    call mpas_c_to_f_string(c_mesh_filename_temp, mesh_filename_temp)
    call mpas_c_to_f_string(c_ref_time_temp, ref_time_temp)
    call mpas_c_to_f_string(c_filename_interval_temp, filename_interval_
    call mpas_c_to_f_string(c_iotype, iotype)

    if (trim(iotype) == 'pnetcdf') then
       mesh_iotype = MPAS_IO_PNETCDF
    else if (trim(iotype) == 'pnetcdf,cdf5') then
       mesh_iotype = MPAS_IO_PNETCDF5
    else if (trim(iotype) == 'netcdf') then
       mesh_iotype = MPAS_IO_NETCDF
    else if (trim(iotype) == 'netcdf4') then
       mesh_iotype = MPAS_IO_NETCDF4
    else if (trim(iotype) == 'adios') then
       mesh_iotype = MPAS_IO_ADIOS
    else if (trim(iotype) == 'adiosc') then
       mesh_iotype = MPAS_IO_ADIOSC
    else
       mesh_iotype = MPAS_IO_PNETCDF
    end if

    start_time = mpas_get_clock_time(domain_ptr % clock, MPAS_START_TIME
    if ( trim(ref_time_temp) == 'initial_time' ) then
        call mpas_get_time(start_time, dateTimeString=ref_time_temp, ier
    end if

    if ( trim(filename_interval_temp) == 'none' ) then
        call mpas_expand_string(ref_time_temp, -1, mesh_filename_temp, m
    else
        call mpas_set_time(ref_time, dateTimeString=ref_time_temp, ierr=
        call mpas_set_timeInterval(filename_interval, timeString=filenam
        call mpas_build_stream_filename(ref_time, start_time, filename_i
    end if

    ! Bootstrap framework (1). Here data structures are setup, but dimen
    call mpas_log_write(' ** Attempting to bootstrap MPAS framework usin
    call mpas_bootstrap_framework_phase1(domain_ptr, mesh_filename, mesh

    !
    ! Set up run-time streams
    !
    call MPAS_stream_mgr_init(domain_ptr % streamManager, domain_ptr % i
                              domain_ptr % blocklist % allFields, domain

    call add_stream_attributes(domain_ptr)

    ! Setup all immutable streams for the core
    ierr = domain_ptr % core % setup_immutable_streams(domain_ptr % stre
    if ( ierr /= 0 ) then
       call mpas_log_write('Immutable streams setup failed for core ' //
    end if

    ! Parse / read all streams configuration
    mgr_p = c_loc(domain_ptr % streamManager)
    call xml_stream_parser(c_filename, mgr_p, c_comm, c_ierr)
    if (c_ierr /= 0) then
       call mpas_log_write('xml_stream_parser failed.', MPAS_LOG_CRIT)
    end if

    my_task = domain_ptr % dminfo % my_proc_id

    !
    ! Finalize the setup of blocks and fields
    !
    call mpas_bootstrap_framework_phase2(domain_ptr)
    call t_stopf('mpaso_init1')

    call t_startf('mpaso_init2')
    ! Initialize the MPASO core
    ierr = domain_ptr % core % core_init(domain_ptr, timeStamp)
    if ( ierr /= 0 ) then
       call mpas_log_write('Core init failed for core ' // trim(domain %
    end if
    call t_stopf('mpaso_init2')


!-----------------------------------------------------------------------
!
!   initialize time-stamp information
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!
!   check for consistency of mpaso and sync clock initial time
!
!-----------------------------------------------------------------------

    if (runtype == 'initial') then
       call seq_timemgr_EClockGetData(EClock, ECurrTime=currTime % t)
       call mpas_set_clock_time(domain_ptr % clock, currTime, MPAS_START
       call mpas_set_clock_time(domain_ptr % clock, currTime, MPAS_NOW, 
    else if (runtype == 'continue' .or. runtype == 'branch') then
       call seq_timemgr_EClockGetData(EClock, ECurrTime=currTime % t)
       call mpas_set_clock_time(domain_ptr % clock, currTime, MPAS_START
       call mpas_set_clock_time(domain_ptr % clock, currTime, MPAS_NOW, 
    end if
    ! Doublecheck that clocks are synced here.
    ! (Note that if this is an initial run, a section below will advance
    ! by one coupling interval, at which point we expect the clocks to b
    call check_clocks_sync(domain % clock, Eclock, ierr)

!-----------------------------------------------------------------------
!
!   initialize MCT attribute vectors and indices
!
!-----------------------------------------------------------------------

    call t_startf ('mpaso_mct_init')

    call ocn_SetGSMap_mct( mpicom_o, OCNID, GSMap_o )
    lsize = mct_gsMap_lsize(gsMap_o, mpicom_o)

    ! Initialize mct ocn domain (needs ocn initialization info)
    call ocn_domain_mct( lsize, gsMap_o, dom_o )

    ! Inialize mct attribute vectors

    call mct_aVect_init(x2o_o, rList=seq_flds_x2o_fields, lsize=lsize)
    call mct_aVect_zero(x2o_o)

    call mct_aVect_init(o2x_o, rList=seq_flds_o2x_fields, lsize=lsize)
    call mct_aVect_zero(o2x_o)

    nsend = mct_avect_nRattr(o2x_o)
    nrecv = mct_avect_nRattr(x2o_o)
#ifdef HAVE_MOAB
    call init_moab_mpas(domain_ptr, OCNID, MPOID) ! should return MPOID 
    call mpas_log_write('initialized MOAB MPAS ocean instance... ')

    ! initialize moab tag fields array
   mblsize = lsize
   totalmbls = mblsize * nsend ! size of the double array for exporting 
   allocate (o2x_om(lsize, nsend) )
   o2x_om = 0._r8
   allocate (o2x_om2(nsend, lsize) )
   o2x_om2 = 0._r8

  ! define tags according to the seq_flds_o2x_fields
   tagtype = 1  ! dense, double
   numco = 1 !  one value per cell / entity
   tagname = trim(seq_flds_o2x_fields)//C_NULL_CHAR
   ierrmb = iMOAB_DefineTagStorage(MPOID, tagname, tagtype, numco,  tagi
   if ( ierrmb == 1 ) then
      call mpas_log_write('cannot define tags for MOAB o2x fields ' // t
   endif
   !  set all tags to 0 in one method
   ent_type = 1! cells
   ierr = iMOAB_SetDoubleTagStorage ( MPOID, tagname, totalmbls , ent_ty
   if ( ierr /= 0 ) then
      write(ocnLogUnit,*) 'Fail to set MOAB fields '
   endif

  ! define tags according to the seq_flds_x2o_fields
   totalmbls_r = mblsize * nrecv ! size of the double array for importin
   allocate (x2o_om(lsize, nrecv) )
   x2o_om = 0._r8
   allocate (x2o_om2(nrecv, lsize) )
   x2o_om2 = 0._r8

   tagname = trim(seq_flds_x2o_fields)//C_NULL_CHAR
   ierrmb = iMOAB_DefineTagStorage(MPOID, tagname, tagtype, numco,  tagi
   if ( ierrmb == 1 ) then
      call mpas_log_write('cannot define tags for MOAB x2o fields ' // t
   endif
   !  set all tags to 0 in one method
   ierr = iMOAB_SetDoubleTagStorage ( MPOID, tagname, totalmbls_r , ent_
   if ( ierr /= 0 ) then
      write(ocnLogUnit,*) 'Fail to set MOAB fields '
   endif

   ! add domain tags
   tagname=trim(seq_flds_dom_fields)//C_NULL_CHAR
   tagtype = 1
   ierr = iMOAB_DefineTagStorage(MPOID, tagname, tagtype, numco,  tagind
   if ( ierr /= 0 ) then
      write(ocnLogUnit,*) 'Fail to set define dom fields '
   endif
   ent_type = 1 ! cells

   call ocn_domain_moab(MPOID)
#endif
!-----------------------------------------------------------------------
!
!   initialize necessary  coupling info
!
!-----------------------------------------------------------------------

    call seq_timemgr_EClockGetData(EClock, dtime=ocn_cpl_dt)
    call mpas_set_timeInterval(alarmTimeStep, S=ocn_cpl_dt, ierr=ierr)
    call mpas_get_timeInterval(alarmTimeStep, timeString=coupleTimeStamp

    ! Verify the mpas time step fits into a coupling interval
    call mpas_pool_get_config(domain % configs, 'config_dt', tempCharCon
    call mpas_set_timeInterval(denInterval, timeString=tempCharConfig, i
    call mpas_set_timeInterval(zeroInterval, S=0, ierr=ierr)
    call mpas_interval_division(start_time, alarmTimeStep, denInterval, 

    ierr = 0

    if ( alarmTimeStep < denInterval ) then
       ierr = 1
    end if
    ierr_local = ierr
    call mpas_dmpar_max_int(domain % dminfo, ierr_local, ierr)

    if ( ierr == 1 ) then
       call mpas_log_write('Coupling interval is: ' // trim(coupleTimeSt
       call mpas_log_write('        OCN Model time step is: ' // trim(te
       call mpas_log_write('        The model time step cannot be longer
       call mpas_log_write('Model is not properly configured for couplin
    end if

    if ( remInterval > zeroInterval ) then
       ierr = 1
    end if

    ierr_local = ierr
    call mpas_dmpar_max_int(domain % dminfo, ierr_local, ierr)

    if ( ierr == 1 ) then
       call mpas_log_write('Coupling interval is: ' // trim(coupleTimeSt
       call mpas_log_write('        OCN Model time step is: ' // trim(te
       call mpas_log_write('        These are not synchronized, so time 
       call mpas_log_write('        Please reconfigure either the coupli
       call mpas_log_write('Model is not properly configured for couplin
    end if

    ! set coupling alarm
    alarmStartTime = currTime
    call mpas_add_clock_alarm(domain % clock, coupleAlarmID, alarmStartT
    call mpas_reset_clock_alarm(domain_ptr % clock, coupleAlarmID, ierr=

    ! Build forcing arrays.
    call mpas_pool_get_config(domain % configs, 'config_use_ecosysTracer
    call mpas_pool_get_config(domain % configs, 'config_use_ecosys_frazi
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci
        call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scrat

        call ocn_forcing_build_fraction_absorbed_array(meshPool, statePo
        call ocn_frazil_forcing_build_arrays(domain, meshPool, forcingPo
        if (config_use_ecosysTracers .and. config_use_ecosys_frazil_tend
           call mpas_pool_get_subpool(forcingPool, 'ecosysFrazilForcing'
           call ocn_frazil_forcing_build_ecosys_arrays(domain, meshPool,
              ecosysFrazilForcingPool,ierr)
        end if
        call mpas_timer_start("land_ice_build_arrays", .false.)
        call ocn_surface_land_ice_fluxes_build_arrays(meshPool, forcingP
                                                      statePool, err=ier
        call mpas_timer_stop("land_ice_build_arrays")

        block_ptr => block_ptr % next
    end do

    currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr)
    call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, ier
    call mpas_log_write( 'Initial time '//trim(timeStamp))

    ! read initial data required for variable shortwave
    call mpas_timer_start('io_shortwave',.false.)
    call ocn_get_shortWaveData(domain_ptr % streamManager, domain, domai
    call mpas_timer_stop('io_shortwave')

    ! read initial data required for ecosys forcing
    if (config_use_ecosysTracers) then
        call mpas_timer_start('io_ecosys',.false.)
        call ocn_get_ecosysData(domain_ptr % streamManager, domain, doma
        call mpas_timer_stop('io_ecosys')
    endif

    ! read initial data required for CFC forcing
    call mpas_pool_get_config(domain % configs, 'config_use_CFCTracers',
    if (config_use_CFCTracers) then
        call mpas_timer_start('io_CFC',.false.)
        call ocn_get_CFCData(domain_ptr % streamManager, domain, domain 
        call mpas_timer_stop('io_CFC')
    endif

    ! read initial data required for monthly surface salinity restoring
    call mpas_pool_get_config(domain % configs, 'config_use_activeTracer
                                                 config_use_activeTracer
    call mpas_pool_get_config(domain % configs, 'config_use_surface_sali
                                                 config_use_surface_sali
    if (config_use_activeTracers_surface_restoring .and.  config_use_sur
        call mpas_timer_start('io_monthly_surface_salinity',.false.)
        call ocn_get_surfaceSalinityData(domain_ptr % streamManager, dom
        call mpas_timer_stop('io_monthly_surface_salinity')
    endif

    ! Setup clock for initial runs
    if ( runtype == 'initial' ) then
       ! Advance clock one coupling interval to be in sync with the coup
       do while (.not. mpas_is_alarm_ringing(domain_ptr % clock, coupleA
          itimestep = itimestep + 1
          call mpas_advance_clock(domain_ptr % clock)
       end do

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for

          call ocn_time_average_coupled_init(forcingPool)
          call ocn_time_average_coupled_accumulate(statePool, forcingPoo
          block_ptr => block_ptr % next
       end do

       ! initialize scaled data ice-shelf melt fluxes based on remove ic
       call ocn_init_scaled_dismf(domain)

       ! Initialize the precipitation scaling scheme
       call ocn_scaled_sfwf_init(domain)
       ! Ensure a valid first guess at the initial time
       call mpas_pool_get_config(domain % configs, 'config_use_precip_sc
       if (config_use_precip_scaling) then
          call mpas_pool_get_config(domain % configs, 'config_precip_sca
          ! independent of space so should be no need to loop over block
          block_ptr => domain % blocklist
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_array(forcingPool, "SFWFScalingFactor", SFW
          if (trim(config_precip_scaling_mode) == 'time-dependent') then
            call mpas_pool_get_config(domain % configs, 'config_precip_s
          else if (trim(config_precip_scaling_mode) == 'constant') then
            call mpas_pool_get_config(domain % configs, 'config_precip_s
          end if
          ! Broadcast the scalar to the field
          SFWFScalingFactor = scalingFactor
       end if
    end if

!-----------------------------------------------------------------------
!
!   initialize coupling variables
!   NOTE: could be moved to subroutine
!
!-----------------------------------------------------------------------

    if ( runtype == "initial") then
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradien
          call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradien
          call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSH
          block_ptr => block_ptr % next
       end do
    endif

!-----------------------------------------------------------------------
!
!   send intial state to driver
!
!-----------------------------------------------------------------------

#ifdef HAVE_MOAB
    ! initial state has to be exported to moab too
    o2x_om2 = 0.0_RKIND
    call ocn_export_mct(o2x_om2, errorCode)
    o2x_om = transpose(o2x_om2)
    tagname = trim(seq_flds_o2x_fields)//C_NULL_CHAR
    ent_type = 1 ! cells
    ierr = iMOAB_SetDoubleTagStorage(MPOID, tagname, totalmbls, ent_type
    if (ierr /= 0) then
       write(ocnLogUnit,*) 'Fail to set o2x MOAB fields '
    endif
#else
    call ocn_export_mct(o2x_o%rAttr, errorCode)
#endif
    if (errorCode /= 0) then
       call mpas_log_write('ERROR in ocn_export_mct', MPAS_LOG_CRIT)
    endif

    ! Setup clock for initial runs
    if (runtype == "continue" .or. runtype == "branch" ) then
       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for

          call ocn_time_average_coupled_init(forcingPool)
          call ocn_time_average_coupled_accumulate(statePool, forcingPoo
          block_ptr => block_ptr % next
       end do

      ! initialize scaled data ice-shelf melt fluxes based on remove ice
       call ocn_init_scaled_dismf(domain)

      ! initialize scaled data freshwater fluxes based on water balance 
       call ocn_scaled_sfwf_init(domain)

    end if

    call t_stopf ('mpaso_mct_init')

    ocn_c2_glcshelf = .false.
    call seq_infodata_PutData(infodata, ocn_prognostic=.true., ocnrof_pr
                              ocn_c2_glcshelf=ocn_c2_glcshelf)

    call mpas_pool_get_config(domain % configs, 'config_scale_dismf_by_r
                              config_scale_dismf_by_removed_ice_runoff)
    if (config_scale_dismf_by_removed_ice_runoff) then
       ! independent of space so should be no need to loop over blocks
       block_ptr => domain % blocklist
       call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcin
       call MPAS_pool_get_array(forcingPool, "runningMeanRemovedIceRunof
                                runningMeanRemovedIceRunoff)
       call seq_infodata_PutData(infodata, rmean_rmv_ice_runoff=runningM
    end if

    ! initialize glc z-levels, if necessary
    ! these are used for ocn-glc thermal forcing coupling
    call init_glc_z_levels(domain, ierr_local)
    ierr = ior(ierr, ierr_local)

    !configuration for freshwater conservation
    call mpas_pool_get_config(domain % configs, 'config_use_precip_scali
    if (config_use_precip_scaling) then
      ! independent of space so should be no need to loop over blocks
      block_ptr => domain % blocklist
      call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcing
      call mpas_pool_get_array(forcingPool, "SFWFScalingFactor", SFWFSca
      call seq_infodata_PutData(infodata, precip_fact=SFWFScalingFactor)
    end if

!-----------------------------------------------------------------------
!
!   get initial state from driver
!
!-----------------------------------------------------------------------

#ifdef HAVE_MOAB
    tagname = trim(seq_flds_x2o_fields)//C_NULL_CHAR
    ent_type = 1 ! cells
    ierr = iMOAB_GetDoubleTagStorage(MPOID, tagname, totalmbls_r, ent_ty
    if (ierr /= 0) then
       write(ocnLogUnit,*) 'Fail to get MOAB fields '
    endif
    x2o_om2 = transpose(x2o_om)
    call ocn_import_mct(x2o_om2, errorCode)
#else
    call ocn_import_mct(x2o_o%rAttr, errorCode)
#endif
    if (errorCode /= 0) then
       call mpas_log_write('Error in ocn_import_mct', MPAS_LOG_CRIT)
    endif


    itimestep = 0

    ! Reset all output alarms, to prevent intial time step from writing 
    call mpas_stream_mgr_reset_alarms(domain_ptr % streamManager, direct
    call mpas_stream_mgr_reset_alarms(domain_ptr % streamManager, direct

!-----------------------------------------------------------------------
!   Reset shr logging to original values
!-----------------------------------------------------------------------
    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

#if defined (_MEMTRACE)
    if(iam  == 0) then
        lbnum=1
        call memmon_dump_fort('memmon.out','ocn_init_mct:end::',lbnum)
        call memmon_reset_addr()
    endif
#endif

    call mpas_log_write('=== Completed ocn_init_mct ===', flushNow=.true

!-----------------------------------------------------------------------
!EOC

 end subroutine ocn_init_mct!}}}

!***********************************************************************
!BOP
!
! !IROUTINE: ocn_run_mct
!
! !INTERFACE:
  subroutine ocn_run_mct( EClock, cdata_o, x2o_o, o2x_o)!{{{

#ifdef HAVE_MOAB
   use iMOAB,  only       : iMOAB_SetDoubleTagStorage, iMOAB_WriteMesh
#endif

!
! !DESCRIPTION:
! Run MPASO for one coupling interval
!
! !INPUT/OUTPUT PARAMETERS:
      type(ESMF_Clock)            , intent(inout) :: EClock
      type(seq_cdata)             , intent(inout) :: cdata_o
      type(mct_aVect)             , intent(inout) :: x2o_o
      type(mct_aVect)             , intent(inout) :: o2x_o

!! !REVISION HISTORY:
!! Author: Doug Jacobsen
!!EOP
!!----------------------------------------------------------------------
!!
!!  local variables
!!
!!----------------------------------------------------------------------
      integer :: ymd, tod, ihour, iminute, isecond
      integer :: iyear, imonth, iday, curr_ymd, curr_tod
      integer :: shrloglev, shrlogunit
      real (kind=RKIND) :: dt, current_wallclock_time

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool, statePool, forcingPool
      type (mpas_pool_type), pointer :: ecosysFrazilForcingPool

      type (MPAS_Time_Type) :: currTime
      type (domain_type), pointer :: domain_ptr
      character(len=StrKIND) :: timeStamp, streamName, WCstring
      type (MPAS_timeInterval_type) :: timeStep
      integer :: iam, ierr, streamDirection, errorCode
      logical :: streamActive, debugOn
      logical, pointer :: config_write_output_on_startup
      logical, pointer :: config_use_ecosysTracers
      logical, pointer :: config_use_ecosys_frazil_tendencies
      logical, pointer :: config_use_CFCTracers
      logical, pointer :: config_use_activeTracers_surface_restoring
      logical, pointer :: config_use_surface_salinity_monthly_restoring
      logical, pointer :: config_scale_dismf_by_removed_ice_runoff
      character (len=StrKIND), pointer :: config_restart_timestamp_name
      character (len=StrKIND), pointer :: config_sw_absorption_type

      ! Added for coupling interval initialization
      integer, pointer :: index_avgZonalSSHGradient, index_avgMeridional
      real (kind=RKIND), dimension(:,:), pointer :: avgSSHGradient
      real (kind=RKIND), pointer :: &
         runningMeanRemovedIceRunoff ! the area integrated, running mean

      ! freshwater balance adjustment
      logical, pointer :: config_use_precip_scaling
      real (kind=RKIND), pointer :: SFWFScalingFactor ! scaling factor o

#ifdef HAVE_MOAB
    integer :: ent_type
    character(CXX) :: tagname

#ifdef MOABDEBUG
    integer :: cur_ocn_stepno
    character*100 outfile, wopts, lnum
#endif

#endif
      iam = domain % dminfo % my_proc_id

      debugOn = .false.
#ifdef MPAS_DEBUG
      debugOn = .true.
#endif
      errorCode = 0

      domain_ptr => domain

      ! Set MPAS Log module instance
      mpas_log_info => domain % logInfo
      if (debugOn) call mpas_log_write("=== Beginning ocn_run_mct ===")

      call mpas_pool_get_config(domain_ptr % configs, 'config_restart_ti
      call mpas_pool_get_config(domain_ptr % configs, 'config_sw_absorpt

      ! Setup log information.
      call shr_file_getLogUnit (shrlogunit)
      call shr_file_getLogLevel(shrloglev)
      call shr_file_setLogUnit (ocnLogUnit)

      timeStep = mpas_get_clock_timestep(domain_ptr % clock, ierr=ierr)
      call mpas_get_timeInterval(timeStep, dt=dt)
      call mpas_reset_clock_alarm(domain_ptr % clock, coupleAlarmID, ier


      ! Import state from coupler
#ifdef HAVE_MOAB
      ! Import state from moab coupler
      tagname = trim(seq_flds_x2o_fields)//C_NULL_CHAR
      ent_type = 1 ! cells
      ierr = iMOAB_GetDoubleTagStorage(MPOID, tagname, totalmbls_r, ent_
      if (ierr /= 0) then
         write(ocnLogUnit,*) 'Fail to get MOAB fields '
      endif
      x2o_om2 = transpose(x2o_om)
      call ocn_import_mct(x2o_om2, errorCode)
#else
      ! Import state from mct coupler
      call ocn_import_mct(x2o_o % rAttr, errorCode)
#endif
      if (errorCode /= 0) then
         call mpas_log_write('Error in ocn_import_mct', MPAS_LOG_CRIT)
      endif


      ! Ensures MPAS AM write/compute startup steps are performed
      call ocn_analysis_compute_startup(domain_ptr, ierr)

      ! Handle writing initial state
      call mpas_pool_get_config(domain_ptr % configs, 'config_write_outp
      if (config_write_output_on_startup) then
         call mpas_stream_mgr_write(domain_ptr % streamManager, 'output'

         ! Reset config to false, so we don't write the state every coup
         config_write_output_on_startup = .false.
      end if

      ! Initialize time average fields
      block_ptr => domain_ptr % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forc
         call ocn_time_average_coupled_init(forcingPool)
         block_ptr => block_ptr % next
      end do

      call mpas_pool_get_config(domain % configs, 'config_use_ecosysTrac
      call mpas_pool_get_config(domain % configs, 'config_use_ecosys_fra
      ! During integration, time level 1 stores the model state at the b
      !   time step, and time level 2 stores the state advanced dt in ti
      ! This integration loop continues for a single coupling interval.
      do while (.not. mpas_is_alarm_ringing(domain_ptr % clock, coupleAl
         call mpas_stream_mgr_read(domain_ptr % streamManager, ierr=ierr
         call mpas_stream_mgr_reset_alarms(domain_ptr % streamManager, d

         ! Build forcing arrays.
         if (debugOn) call mpas_log_write('   Building forcing arrays')
         block_ptr => domain_ptr % blocklist
         do while(associated(block_ptr))
            call mpas_pool_get_subpool(block_ptr % structs, 'mesh', mesh
            call mpas_pool_get_subpool(block_ptr % structs, 'state', sta
            call mpas_pool_get_subpool(block_ptr % structs, 'forcing', f
            call mpas_pool_get_subpool(block_ptr % structs, 'scratch', s

            call ocn_forcing_build_fraction_absorbed_array(meshPool, sta
            call ocn_frazil_forcing_build_arrays(domain, meshPool, forci
            if (config_use_ecosysTracers .and. config_use_ecosys_frazil_
               call mpas_pool_get_subpool(forcingPool, 'ecosysFrazilForc
               call ocn_frazil_forcing_build_ecosys_arrays(domain, meshP
                  ecosysFrazilForcingPool, ierr)
            end if
            call mpas_timer_start("land_ice_build_arrays", .false.)
            call ocn_surface_land_ice_fluxes_build_arrays(meshPool, &
                                                          forcingPool, s
            call mpas_timer_stop("land_ice_build_arrays")
            call ocn_surface_land_ice_fluxes_accumulate_fluxes(meshPool,
                                                               statePool

            call ocn_eddy_compute_mixed_layer_depth(statePool, forcingPo
            if (config_use_GM .or. config_submesoscale_enable) then
                call ocn_eddy_compute_buoyancy_gradient()
            end if

            if (config_submesoscale_enable) then
                call mpas_timer_start("submesoscale eddy velocity comput
                call ocn_submesoscale_compute_velocity(forcingPool)
                call mpas_timer_stop("submesoscale eddy velocity compute
            end if
            ! Compute normalGMBolusVelocity, relativeSlope and RediDiffV
            if (config_use_Redi.or.config_use_GM) then
              call ocn_gm_compute_Bolus_velocity(statePool, meshPool, sc
            endif

            block_ptr => block_ptr % next
         end do
         if (debugOn) call mpas_log_write('   Finished building forcing 

         ! Read forcing streams for next timestep
         if (iam==0.and.debugOn) then
            call mpas_log_write('   Reading forcing streams')
         endif

         ! read next time level data required for variable shortwave
         call mpas_timer_start('io_shortwave',.false.)
         call ocn_get_shortWaveData(domain % streamManager, domain, doma
         call mpas_timer_stop('io_shortwave')

         ! read next time level data required for ecosys forcing
         if (config_use_ecosysTracers) then
           call mpas_timer_start('io_ecosys',.false.)
           call ocn_get_ecosysData(domain % streamManager, domain, domai
           call mpas_timer_stop('io_ecosys')
         endif

         ! read next time level data required for CFC forcing
         call mpas_pool_get_config(domain % configs, 'config_use_CFCTrac
         if (config_use_CFCTracers) then
           call mpas_timer_start('io_CFC',.false.)
           call ocn_get_CFCData(domain % streamManager, domain, domain_p
           call mpas_timer_stop('io_CFC')
         endif

         ! read next time level data required for monthly surface salini
         call mpas_pool_get_config(domain % configs, 'config_use_activeT
                                                      config_use_activeT
         call mpas_pool_get_config(domain % configs, 'config_use_surface
                                                      config_use_surface
         if (config_use_activeTracers_surface_restoring .and.  config_us
             if ( mpas_is_alarm_ringing(domain % clock, 'salinityDataRea
                 call mpas_reset_clock_alarm(domain % clock, 'salinityDa
                 call mpas_timer_start('io_monthly_surface_salinity',.fa
                 call ocn_get_surfaceSalinityData(domain % streamManager
                 call mpas_timer_stop('io_monthly_surface_salinity')
             endif
         endif
         if (iam==0.and.debugOn) then
            call mpas_log_write('   Finished reading forcing streams')
         endif

         itimestep = itimestep + 1
         call mpas_advance_clock(domain_ptr % clock)

         currTime = mpas_get_clock_time(domain_ptr % clock, MPAS_NOW, ie
         call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp
         ! write time stamp at every step
         call mpas_dmpar_get_time(current_wallclock_time)
         write (WCstring,'(F18.3)') current_wallclock_time
         call mpas_log_write(trim(timeStamp) // '  WC time:' // WCstring

        ! pre-timestep analysis computation
        if (debugOn) call mpas_log_write('   Starting analysis precomput
        call ocn_analysis_precompute(domain, ierr)
        if (debugOn) call mpas_log_write('   Finished analysis precomput

         if (debugOn) call mpas_log_write('   Performing forward update'
         call mpas_timer_start("time integration", .false.)
         call ocn_timestep(domain, dt, timeStamp)
         call mpas_timer_stop("time integration")
         if (debugOn) call mpas_log_write('   Finished performing forwar

         ! Move time level 2 fields back into time level 1 for next time
         block_ptr => domain_ptr % blocklist
         do while(associated(block_ptr))
            call mpas_pool_get_subpool(block_ptr % structs, 'state', sta
            call mpas_pool_shift_time_levels(statePool)
            block_ptr => block_ptr % next
         end do

        ! update scaled data ice-shelf melt fluxes based on remove ice r
        call ocn_update_scaled_dismf(domain)

         if (debugOn) call mpas_log_write('   Computing analysis members
         call ocn_analysis_compute(domain_ptr, ierr)
         if (iam==0.and.debugOn) then
            call mpas_log_write( '   Finished computing analysis members
            call mpas_log_write('   Preparing analysis members for resta
         endif
         call ocn_analysis_restart(domain_ptr, ierr)
         if (iam==0.and.debugOn) then
            call mpas_log_write('   Finished preparing analysis members 
            call mpas_log_write('   Writing analysis member output')
         endif
         call ocn_analysis_write(domain_ptr, ierr)
         if (debugOn) call mpas_log_write('   Finished writing analysis 

         ! Reset any restart alarms to prevent restart files being writt
         if (debugOn) call mpas_log_write('   Resetting restart alarms')
         call mpas_stream_mgr_begin_iteration(domain % streamManager)

         do while ( mpas_stream_mgr_get_next_stream( domain % streamMana
                    directionProperty=streamDirection, activeProperty=st

            if ( streamActive .and. streamDirection == MPAS_STREAM_INPUT
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
            end if
         end do
         if (debugOn) call mpas_log_write('   Finished resetting restart

         if (debugOn) call mpas_log_write('   Writing output streams')
         call mpas_stream_mgr_write(domain % streamManager, streamID='ou
         call mpas_stream_mgr_reset_alarms(domain % streamManager, strea

         call mpas_stream_mgr_write(domain % streamManager, ierr=ierr)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direc
         if (iam==0.and.debugOn) then
            call mpas_log_write('   Finished writing output streams')
            call mpas_log_write('   Validating ocean state')
         endif

        ! update scalling factors for freshwater fluxes
        call ocn_update_scaling_factor(domain, timeLevel=1)

         call ocn_validate_state(domain, timeLevel=1)
         if (debugOn) call mpas_log_write('   Completed validating ocean

         if (debugOn) call mpas_log_write('Completed timestep '//trim(ti
      end do

      ! update coupled variables that are calculated on coupling interva
      block_ptr => domain_ptr % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forc
         call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradient
         call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradient
         call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHG
         block_ptr => block_ptr % next
      end do

      ! Check if coupler wants us to write a restart file.
      ! We only write restart files at the end of a coupling interval
      if (seq_timemgr_RestartAlarmIsOn(EClock)) then
         if(trim(config_sw_absorption_type)=='ohlmann00') call ocn_short

         if (config_use_ecosysTracers) call ocn_ecosys_forcing_write_res

         if (config_use_CFCTracers) call ocn_CFC_forcing_write_restart(d

         if (config_use_activeTracers_surface_restoring .and. config_use
             call ocn_salinity_restoring_forcing_write_restart(domain_pt
         ! Write a restart file, because the coupler asked for it.
         if (debugOn) call mpas_log_write('Writing restart streams')
         call mpas_stream_mgr_begin_iteration(domain % streamManager)

         do while ( mpas_stream_mgr_get_next_stream( domain % streamMana
                    directionProperty=streamDirection, activeProperty=st

            if ( streamActive .and. streamDirection == MPAS_STREAM_INPUT
               if (debugOn) call mpas_log_write('   Writing stream ' // 
               call mpas_stream_mgr_write(domain % streamManager, forceW
               if (debugOn) call mpas_log_write('   Finished writing str
            end if
         end do

         if ( iam == 0 ) then
            open(22, file=config_restart_timestamp_name, form='formatted
            write(22, *) trim(timeStamp)
            close(22)
         end if

         if (debugOn) call mpas_log_write('Finished writing restart stre
      end if

      ! Export state to coupler
      if (debugOn) call mpas_log_write('Exporting ocean state')
#ifdef HAVE_MOAB
      o2x_om2 = 0.0_RKIND
      call ocn_export_mct(o2x_om2, errorCode)
      o2x_om = transpose(o2x_om2)
      tagname = trim(seq_flds_o2x_fields)//C_NULL_CHAR
      ent_type = 1 ! cells
      ierr = iMOAB_SetDoubleTagStorage(MPOID, tagname, totalmbls, ent_ty
      if (ierr /= 0) then
         write(ocnLogUnit,*) 'Fail to set o2x MOAB fields '
      endif
#ifdef MOABDEBUG
      call seq_timemgr_EClockGetData( EClock, stepno=cur_ocn_stepno )
      write(lnum,"(I0.2)")cur_ocn_stepno
      outfile = 'ocn_export_'//trim(lnum)//'.h5m'//C_NULL_CHAR
      wopts   = 'PARALLEL=WRITE_PART'//C_NULL_CHAR
      ierr = iMOAB_WriteMesh(MPOID, outfile, wopts)
#endif

#else
      call ocn_export_mct(o2x_o % rAttr, errorCode)
#endif
      if (errorCode /= 0) then
         call mpas_log_write('ERROR in ocn_export_mct', MPAS_LOG_CRIT)
      endif
      if (debugOn) call mpas_log_write('Finished exporting ocean state')
      call check_clocks_sync(domain % clock, Eclock, ierr)

      call mpas_pool_get_config(domain % configs, 'config_scale_dismf_by
                                config_scale_dismf_by_removed_ice_runoff
      if (config_scale_dismf_by_removed_ice_runoff) then
         ! independent of space so should be no need to loop over blocks
         block_ptr => domain % blocklist
         call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forc
         call MPAS_pool_get_array(forcingPool, "runningMeanRemovedIceRun
                                  runningMeanRemovedIceRunoff)
         call seq_infodata_PutData(infodata, rmean_rmv_ice_runoff=runnin
      end if

      !configuration for freshwater conservation
      call mpas_pool_get_config(domain % configs, 'config_use_precip_sca
      if (config_use_precip_scaling) then
         ! independent of space so should be no need to loop over blocks
         block_ptr => domain % blocklist
         call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forc
         call mpas_pool_get_array(forcingPool, "SFWFScalingFactor", SFWF
         call seq_infodata_PutData(infodata, precip_fact=SFWFScalingFact
      end if

      ! Reset I/O logs
      call shr_file_setLogUnit (shrlogunit)
      call shr_file_setLogLevel(shrloglev)

      call mpas_log_write('=== Completed coupling interval in ocn_run_mc


!-----------------------------------------------------------------------
!EOC

  end subroutine ocn_run_mct!}}}

!***********************************************************************
!BOP
!
! !IROUTINE: ocn_final_mct
!
! !INTERFACE:
  subroutine ocn_final_mct( EClock, cdata_o, x2o_o, o2x_o)!{{{

!
! !DESCRIPTION:
! Finalize MPASO
!
! !USES:
! !ARGUMENTS:
    type(ESMF_Clock)            , intent(inout) :: EClock
    type(seq_cdata)             , intent(inout) :: cdata_o
    type(mct_aVect)             , intent(inout) :: x2o_o
    type(mct_aVect)             , intent(inout) :: o2x_o
!
! !REVISION HISTORY:
! Author: Doug Jacobsen
!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------


    integer :: shrloglev, shrlogunit
    integer :: ioerr
    character(len=StrKIND) :: ioerrstr

    type (domain_type), pointer :: domain_ptr

    integer :: ierr, iam

!-----------------------------------------------------------------------
    iam = domain % dminfo % my_proc_id

    domain_ptr => domain

    ! Set MPAS Log module instance
    mpas_log_info => domain % logInfo

    ! Setup I/O logs
    call shr_file_getLogUnit (shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (ocnLogUnit)

    ! Finalize MPASO
    iErr = domain_ptr % core % core_finalize(domain_ptr)
    if ( iErr /= 0 ) then
       call mpas_log_write('Core finalize failed for core ' // trim(doma
    end if

    call mpas_timer_write()

    call MPAS_stream_mgr_finalize(domain % streamManager)

    call mpas_log_finalize(iErr)
    if ( iErr /= 0 ) then
       write(ocnLogUnit,*) 'ERROR: log finalize failed for core ' // tri
       call mpas_dmpar_abort(domain % dminfo)
    end if

    call mpas_framework_finalize(domain % dminfo, domain, io_system)
#ifdef HAVE_MOAB
    ! deallocate moab fields array
     deallocate (o2x_om)
     deallocate (o2x_om2)
     deallocate (x2o_om2)
#endif
    ! deallocate saved frazil ice mass and energy array
    if (allocated(saved_accumulatedFrazilIceMass)) then
       deallocate(saved_accumulatedFrazilIceMass)
       if (allocated(saved_accumulatedFrazilIceEnergy)) then
          deallocate(saved_accumulatedFrazilIceEnergy)
       end if
       if (allocated(saved_accumulatedFrazilIceSalinity)) then
          deallocate(saved_accumulatedFrazilIceSalinity)
       end if
       saved_frazil_initialized = .false.
       saved_frazil_allocated_size = 0
    end if
    ! Reset I/O logs
    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

  end subroutine ocn_final_mct!}}}

!***********************************************************************
!BOP
!IROUTINE: ocn_SetGSMap_mct
! !INTERFACE:

 subroutine ocn_SetGSMap_mct( mpicom_ocn, OCNID, gsMap_ocn )!{{{

! !DESCRIPTION:
!  This routine sets up the MPASO grid numbering for MCT
!
! !REVISION HISTORY:
!  same as module

! !INPUT/OUTPUT PARAMETERS:

    implicit none
    integer        , intent(in)    :: mpicom_ocn
    integer        , intent(in)    :: OCNID
    type(mct_gsMap), intent(inout) :: gsMap_ocn

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

    integer,allocatable :: gindex(:)

    integer :: i, n, lsize, gsize, ier

    type (block_type), pointer :: block_ptr
    type (mpas_pool_type), pointer :: meshPool

    integer, dimension(:), pointer :: indexToCellID

    integer, pointer :: nCellsSolve

    ! Loop over all cells in all blocks to determine total number.
    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      n = n + nCellsSolve
      block_ptr => block_ptr % next
    end do

    ! Determine total number of cells across all processors
    lsize = n
    call mpas_dmpar_sum_int(domain % dminfo, lsize, gsize)
    allocate(gindex(lsize),stat=ier)

    ! Setup the mapping (gindex)
    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

      do i = 1, nCellsSolve
        n = n + 1
        gindex(n) = indexToCellID(i)
      end do
      block_ptr => block_ptr % next
    end do

    ! Init the gsMap with gindex
    call mct_gsMap_init( gsMap_ocn, gindex, mpicom_ocn, OCNID, lsize, gs

    deallocate(gindex)

!-----------------------------------------------------------------------
!EOC

  end subroutine ocn_SetGSMap_mct!}}}

!***********************************************************************
!BOP
! !IROUTINE: ocn_domain_mct
! !INTERFACE:

 subroutine ocn_domain_mct( lsize, gsMap_o, dom_o )!{{{

! !DESCRIPTION:
!  This routine sets up the MCT domain for MPASO
!
! !REVISION HISTORY:
!  same as module
!
! !INPUT/OUTPUT PARAMETERS:

    integer        , intent(in)    :: lsize
    type(mct_gsMap), intent(in)    :: gsMap_o
    type(mct_ggrid), intent(inout) :: dom_o

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------
    integer, pointer :: idata(:)
    real(kind=RKIND), pointer :: data(:)
    real(kind=RKIND) :: r2d

    integer :: i, n, ier

    type (block_type), pointer :: block_ptr

    type (mpas_pool_type), pointer :: meshPool, forcingPool

    integer, pointer :: nCellsSolve

    real (kind=RKIND), dimension(:), pointer :: lonCell, latCell, areaCe

    integer, dimension(:), pointer :: landIceMask

    real (kind=RKIND), pointer :: sphere_radius

    r2d = 180.0/pii

!-------------------------------------------------------------------
!
!  initialize mct domain type
!
!-------------------------------------------------------------------

    call mct_gGrid_init( GGrid=dom_o, CoordChars=trim(seq_flds_dom_coord
       OtherChars=trim(seq_flds_dom_other), lsize=lsize )
    call mct_aVect_zero(dom_o%data)
    allocate(data(lsize))

!-------------------------------------------------------------------
!
! Determine global gridpoint number attribute, GlobGridNum, which is set
!
!-------------------------------------------------------------------

    call mct_gsMap_orderedPoints(gsMap_o, my_task, idata)
    call mct_gGrid_importIAttr(dom_o,'GlobGridNum',idata,lsize)

!-------------------------------------------------------------------
!
! Determine domain
! Initialize attribute vector with special value
!
!-------------------------------------------------------------------

    data(:) = -9999.0_R8
    call mct_gGrid_importRAttr(dom_o,"lat"  ,data,lsize)
    call mct_gGrid_importRAttr(dom_o,"lon"  ,data,lsize)
    call mct_gGrid_importRAttr(dom_o,"area" ,data,lsize)
    call mct_gGrid_importRAttr(dom_o,"aream",data,lsize)
    data(:) = 1.0_R8
    call mct_gGrid_importRAttr(dom_o,"mask",data,lsize)
    call mct_gGrid_importRAttr(dom_o,"frac",data,lsize)

!-------------------------------------------------------------------
!
! Fill in correct values for domain components
!
!-------------------------------------------------------------------

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

       do i = 1, nCellsSolve
          n = n + 1
          data(n) = lonCell(i) * r2d
       end do

       block_ptr => block_ptr % next
    end do
    call mct_gGrid_importRattr(dom_o,"lon",data,lsize)

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'latCell', latCell)

       do i = 1, nCellsSolve
          n = n + 1
          data(n) = latCell(i) * r2d
       end do
       block_ptr => block_ptr % next
    end do
    call mct_gGrid_importRattr(dom_o,"lat",data,lsize)

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

       call mpas_pool_get_config(meshPool, 'sphere_radius', sphere_radiu
       do i = 1, nCellsSolve
          n = n + 1
          data(n) = areaCell(i) / (sphere_radius * sphere_radius)
       end do
       block_ptr => block_ptr % next
    end do
    call mct_gGrid_importRattr(dom_o,"area",data,lsize)

    ! Build mask and frac based on landIceMask
    block_ptr => domain % blocklist
    do while (associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
       call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcin

       call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       if ( associated(landIceMask) ) then
          do i = 1, nCellsSolve
             if ( landIceMask(i) == 1 ) then
                 data(i) = 0.0_RKIND
             else
                 data(i) = 1.0_RKIND
             end if
          end do
       else
          do i = 1, nCellsSolve
             data(i) = 1.0_RKIND
          end do
       end if

       block_ptr => block_ptr % next
    end do

    call mct_gGrid_importRattr(dom_o,"mask",data,lsize)
    call mct_gGrid_importRattr(dom_o,"frac",data,lsize)

    deallocate(data)
    deallocate(idata)

!-----------------------------------------------------------------------
!EOC

  end subroutine ocn_domain_mct!}}}

#ifdef HAVE_MOAB
!***********************************************************************
!BOP
! !IROUTINE: ocn_domain_moab
! !INTERFACE:

 subroutine ocn_domain_moab( mbid )!{{{

  use iso_c_binding, only : C_NULL_CHAR
! !DESCRIPTION:
!  This routine sets up the MOAB domain-related info for MPASO
!
! !REVISION HISTORY:
!  2025-01-21: initial version is copy from ocn_domain_mct
!
! !INPUT/OUTPUT PARAMETERS:

    integer        , intent(in)    :: mbid

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------
    real(kind=RKIND), pointer :: data(:)
    real(kind=RKIND) :: r2d

    integer :: i, n, ier, ierr
    character(CXX)           :: tagname

    type (block_type), pointer :: block_ptr

    type (mpas_pool_type), pointer :: meshPool, forcingPool

    integer, pointer :: nCellsSolve

    real (kind=RKIND), dimension(:), pointer :: lonCell, latCell, areaCe

    integer, dimension(:), pointer :: landIceMask

    real (kind=RKIND), pointer :: sphere_radius

    integer nvert(3), nvise(3), nbl(3), nsurf(3), nvisBC(3)
    integer arrsize, ent_type

    r2d = 180.0/pii

!-------------------------------------------------------------------
!
! Determine local grid size
!
!-------------------------------------------------------------------
    ierr  = iMOAB_GetMeshInfo ( mbid, nvert, nvise, nbl, nsurf, nvisBC )

    arrsize = nvise(1)

    allocate(data(arrsize))


!-------------------------------------------------------------------
!
! Fill in correct values for domain tags
!
!-------------------------------------------------------------------

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'lonCell', lonCell)

       do i = 1, nCellsSolve
          n = n + 1
          data(n) = lonCell(i) * r2d
       end do

       block_ptr => block_ptr % next
    end do
    tagname = "lon"//C_NULL_CHAR
    ent_type=1
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrSize , ent_type

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'latCell', latCell)

       do i = 1, nCellsSolve
          n = n + 1
          data(n) = latCell(i) * r2d
       end do
       block_ptr => block_ptr % next
    end do
    tagname = "lat"//C_NULL_CHAR
    ent_type=1
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrSize , ent_type

    n = 0
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

       call mpas_pool_get_config(meshPool, 'sphere_radius', sphere_radiu
       do i = 1, nCellsSolve
          n = n + 1
          data(n) = areaCell(i) / (sphere_radius * sphere_radius)
       end do
       block_ptr => block_ptr % next
    end do
    tagname = "area"//C_NULL_CHAR
    ent_type=1
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrSize , ent_type

    ! Build mask and frac based on landIceMask
    block_ptr => domain % blocklist
    do while (associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
       call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcin

       call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)

       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve

       if ( associated(landIceMask) ) then
          do i = 1, nCellsSolve
             if ( landIceMask(i) == 1 ) then
                 data(i) = 0.0_RKIND
             else
                 data(i) = 1.0_RKIND
             end if
          end do
       else
          do i = 1, nCellsSolve
             data(i) = 1.0_RKIND
          end do
       end if

       block_ptr => block_ptr % next
    end do
    tagname = "mask"//C_NULL_CHAR
    ent_type=1
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrSize , ent_type
    tagname = "frac"//C_NULL_CHAR
    ent_type=1
    ierr = iMOAB_SetDoubleTagStorage ( mbid, tagname, arrSize , ent_type

    deallocate(data)

!-----------------------------------------------------------------------
!EOC
  end subroutine ocn_domain_moab !}}}
#endif


!***********************************************************************
!BOP
! !IROUTINE: ocn_import_mct
! !INTERFACE:

 subroutine ocn_import_mct(x2o_o, errorCode)!{{{

! !DESCRIPTION:
!-----------------------------------------------------------------------
!  This routine receives message from cpl7 driver
!
!    The following fields are always received from the coupler:
!
!    o  taux   -- zonal wind stress (taux)                 (W/m2   )
!    o  tauy   -- meridonal wind stress (tauy)             (W/m2   )
!    o  snow   -- water flux due to snow                   (kg/m2/s)
!    o  rain   -- water flux due to rain                   (kg/m2/s)
!    o  evap   -- evaporation flux                         (kg/m2/s)
!    o  meltw  -- snow melt flux                           (kg/m2/s)
!    o  salt   -- salt                                     (kg(salt)/m2/
!    o  swnet  -- net short-wave heat flux                 (W/m2   )
!    o  sen    -- sensible heat flux                       (W/m2   )
!    o  lwup   -- longwave radiation (up)                  (W/m2   )
!    o  lwdn   -- longwave radiation (down)                (W/m2   )
!    o  melth  -- heat flux from snow&ice melt             (W/m2   )
!    o  ifrac  -- ice fraction                             (%)
!    o  rofl   -- river runoff flux                        (kg/m2/s)
!    o  rofi   -- ice runoff flux                          (kg/m2/s)
!    o  rofDIN -- DIN runoff flux                          (kg/m2/s)
!    o  rofDIP -- DIP runoff flux                          (kg/m2/s)
!    o  rofDON -- DON runoff flux                          (kg/m2/s)
!    o  rofDOP -- DOP runoff flux                          (kg/m2/s)
!    o  rofDOC -- DOC runoff flux                          (kg/m2/s)
!    o  rofPP  -- PP  runoff flux                          (kg/m2/s)
!    o  rofDSi -- DSi runoff flux                          (kg/m2/s)
!    o  rofPOC -- POC runoff flux                          (kg/m2/s)
!    o  rofPN  -- PN  runoff flux                          (kg/m2/s)
!    o  rofDIC -- DIC runoff flux                          (kg/m2/s)
!    o  rofFe  -- Fe  runoff flux                          (kg/m2/s)
!
!    The following fields are sometimes received from the coupler,
!      depending on model options:
!
!    o  pslv   -- atmospheric pressure at sea level        (Pa)
!    o  duu10n -- 10m wind speed squared                   (m^2/s^2)
!    o  co2prog-- bottom atm level prognostic co2
!    o  co2diag-- bottom atm level diagnostic co2
!
!-----------------------------------------------------------------------
!
! !REVISION HISTORY:
!  same as module

! !INPUT/OUTPUT PARAMETERS:

    real (kind=RKIND), intent(in) :: x2o_o(:,:)

! !OUTPUT PARAMETERS:

   integer, intent(out) :: &
      errorCode              ! returned error code

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   character (len=StrKIND) ::   &
      label,                 &
      message

   integer ::  &
      i,n

   integer, pointer :: indexIT, indexIS

   logical, pointer :: config_use_ecosysTracers, &
                       config_use_ecosysTracers_sea_ice_coupling, &
                       config_use_DMSTracers,    &
                       config_use_DMSTracers_sea_ice_coupling,  &
                       config_use_MacroMoleculesTracers,  &
                       config_use_MacroMoleculesTracers_sea_ice_coupling
                       config_use_CFCTracers,  &
                       config_remove_ais_river_runoff, &
                       config_remove_ais_ice_runoff, &
                       config_cvmix_kpp_use_theory_wave, &
                       config_eke_correction_enable

   character(len=StrKIND), pointer :: config_ecosys_atm_co2_option, &
                                      config_ecosys_atm_alt_co2_option

   real (kind=RKIND), pointer :: config_ecosys_atm_co2_constant_value


   type (block_type), pointer :: block_ptr

   type (mpas_pool_type), pointer :: meshPool,             &
                                     forcingPool,          &
                                     ecosysAuxiliary,      &
                                     ecosysSeaIceCoupling, &
                                     DMSSeaIceCoupling,    &
                                     MacroMoleculesSeaIceCoupling,      
                                     CFCAuxiliary, &
                                     conservationCheckEnergyAMPool, &
                                     conservationCheckMassAMPool, &
                                     conservationCheckSaltAMPool, &
                                     conservationCheckCarbonAMPool

   integer, pointer :: nCellsSolve

   type (field1DReal), pointer :: windStressZonalField, windStressMeridi
                                  latentHeatFluxField, sensibleHeatFluxF
                                  longWaveHeatFluxUpField, &
                                  longWaveHeatFluxDownField, &
                                  evaporationFluxField, seaIceHeatFluxFi
                                  snowFluxField, seaIceFreshWaterFluxFie
                                  seaIceSalinityFluxField, &
                                  riverRunoffFluxField, iceRunoffFluxFie
                                  removedRiverRunoffFluxField, removedIc
                                  shortWaveHeatFluxField, rainFluxField,
                                  atmosphericPressureField, iceFractionF
                                  seaIcePressureField, windSpeedSquared1
                                  atmosphericCO2Field, atmosphericCO2_AL
                                  dust_FLUX_WETField, &
                                  dust_FLUX_DRYField, &
                                  dust_FLUX_INField, &
                                  iceFluxDICField, &
                                  iceFluxDONField, &
                                  iceFluxNO3Field, &
                                  iceFluxSiO3Field, &
                                  iceFluxNH4Field, &
                                  iceFluxDMSField, &
                                  iceFluxDMSPField, &
                                  iceFluxDOCrField, &
                                  iceFluxFeParticulateField, &
                                  iceFluxFeDissolvedField, &
                                  iceFluxDustField, &
                                  riverFluxNO3Field,  &
                                  riverFluxPO4Field,  &
                                  riverFluxSiO3Field, &
                                  riverFluxDOCField,  &
                                  riverFluxDONField,  &
                                  riverFluxDOPField,  &
                                  riverFluxDICField,  &
                                  riverFluxALKField,  &
                                  riverFluxFeField,   &
                                  landIceFreshwaterFluxField, &
                                  landIceFractionField, &
                                  windSpeed10mField, &
                                  significantWaveHeightField, &
                                  peakWaveFrequencyField, &
                                  peakWaveDirectionField, &
                                  z0wavField, &
                                  ustarwavField, &
                                  charnockSeaStateField, &
                                  waveSupportedZonalWindStressField, &
                                  waveSupportedMeridionalWindStressField
                                  waveToOceanZonalWindStressField, &
                                  waveToOceanMeridionalWindStressField, 
                                  waveNetOceanZonalWindStressField, &
                                  waveNetOceanMeridionalWindStressField
                                  !landIcePressureField

   type (field2DReal), pointer :: iceFluxPhytoCField, &
                                  iceFluxDOCField

   type (field2DReal), pointer :: landIceInterfaceTracersField

   type (field2DReal), pointer :: stokesDriftZonalWavenumberField, &
                                  stokesDriftMeridionalWavenumberField

   real (kind=RKIND), dimension(:), pointer :: windStressZonal, windStre
                                               latentHeatFlux, sensibleH
                                               longWaveHeatFluxUp, &
                                               longWaveHeatFluxDown, &
                                               evaporationFlux, seaIceHe
                                               snowFlux, seaIceFreshWate
                                               seaIceSalinityFlux, &
                                               riverRunoffFlux, iceRunof
                                               removedRiverRunoffFlux, r
                                               shortWaveHeatFlux, rainFl
                                               atmosphericPressure, iceF
                                               seaIcePressure, windSpeed
                                               atmosphericCO2, atmospher
                                               windSpeedSquared10mCFC, &
                                               dust_FLUX_WET, &
                                               dust_FLUX_DRY, &
                                               dust_FLUX_IN,  &
                                               iceFluxDIC,       &
                                               iceFluxDON, &
                                               iceFluxNO3, &
                                               iceFluxSiO3, &
                                               iceFluxNH4, &
                                               iceFluxDMS, &
                                               iceFluxDMSP, &
                                               iceFluxDOCr, &
                                               iceFluxFeParticulate, &
                                               iceFluxFeDissolved, &
                                               iceFluxDust, &
                                               riverFluxNO3,  &
                                               riverFluxPO4,  &
                                               riverFluxSiO3, &
                                               riverFluxDOC,  &
                                               riverFluxDON,  &
                                               riverFluxDOP,  &
                                               riverFluxDIC,  &
                                               riverFluxALK,  &
                                               riverFluxFe,   &
                                               landIceFreshwaterFlux, &
                                               landIceFraction, &
                                               areaCell, &
                                               windSpeed10m, &
                                               significantWaveHeight, &
                                               peakWaveFrequency, &
                                               peakWaveDirection, &
                                               z0wav, &
                                               ustarwav, &
                                               charnockSeaState, &
                                               waveSupportedZonalWindStr
                                               waveSupportedMeridionalWi
                                               waveToOceanZonalWindStres
                                               waveToOceanMeridionalWind
                                               waveNetOceanZonalWindStre
                                               waveNetOceanMeridionalWin
                                               !landIcePressure

   real (kind=RKIND), dimension(:), pointer :: latCell

   real (kind=RKIND), dimension(:,:), pointer :: iceFluxPhytoC, &
                                                 iceFluxDOC, &
                                                 stokesDriftZonalWavenum
                                                 stokesDriftMeridionalWa

   real (kind=RKIND) :: removedRiverRunoffFluxThisProc, removedIceRunoff
   real (kind=RKIND) :: removedRiverRunoffFluxReduced, removedIceRunoffF

   real (kind=RKIND), dimension(:,:), pointer :: landIceInterfaceTracers

   real (kind=RKIND) :: riverFactor

   ! freshwater balance adjustment
   logical, pointer :: config_use_precip_scaling

!-----------------------------------------------------------------------
!
!  zero out padded cells
!
!-----------------------------------------------------------------------

   errorCode = 0

!-----------------------------------------------------------------------
!
!  unpack and distribute wind stress, then convert to correct units
!  and rotate components to local coordinates
!
!-----------------------------------------------------------------------

   ! get configure options
   call mpas_pool_get_config(domain % configs, 'config_use_ecosysTracers
   call mpas_pool_get_config(domain % configs, 'config_use_DMSTracers', 
   call mpas_pool_get_config(domain % configs, 'config_use_MacroMolecule
   call mpas_pool_get_config(domain % configs, 'config_use_ecosysTracers
                                                config_use_ecosysTracers
   call mpas_pool_get_config(domain % configs, 'config_use_DMSTracers_se
                                                config_use_DMSTracers_se
   call mpas_pool_get_config(domain % configs, 'config_use_MacroMolecule
                                                config_use_MacroMolecule
   call mpas_pool_get_config(domain % configs, 'config_use_CFCTracers', 
   call mpas_pool_get_config(domain % configs, 'config_remove_ais_river_
   call mpas_pool_get_config(domain % configs, 'config_remove_ais_ice_ru
   call mpas_pool_get_config(domain % configs, 'config_cvmix_kpp_use_the
   call mpas_pool_get_config(domain % configs, 'config_eke_correction_en

   precFactor = 1.0_RKIND  ! Default to no scaling
   !configuration for freshwater balance constrains
   call mpas_pool_get_config(domain % configs, 'config_use_precip_scalin
   if (config_use_precip_scaling) then
      !extract scaling factors
      call seq_infodata_GetData(infodata, precip_fact=precFactor)
   end if

   n = 0
   removedRiverRunoffFluxThisProc = 0.0_RKIND
   removedIceRunoffFluxThisProc = 0.0_RKIND

   block_ptr => domain % blocklist
   do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh',    meshPoo
      call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcing

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      call mpas_pool_get_field(forcingPool, 'windStressZonal', windStres
      call mpas_pool_get_field(forcingPool, 'windStressMeridional', wind
      call mpas_pool_get_field(forcingPool, 'latentHeatFlux', latentHeat
      call mpas_pool_get_field(forcingPool, 'sensibleHeatFlux', sensible
      call mpas_pool_get_field(forcingPool, 'longWaveHeatFluxUp', longWa
      call mpas_pool_get_field(forcingPool, 'longWaveHeatFluxDown', long
      call mpas_pool_get_field(forcingPool, 'evaporationFlux', evaporati
      call mpas_pool_get_field(forcingPool, 'seaIceHeatFlux', seaIceHeat
      call mpas_pool_get_field(forcingPool, 'icebergHeatFlux', icebergHe
      call mpas_pool_get_field(forcingPool, 'snowFlux', snowFluxField)
      call mpas_pool_get_field(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_field(forcingPool, 'icebergFreshWaterFlux', ice
      call mpas_pool_get_field(forcingPool, 'seaIceSalinityFlux', seaIce
      call mpas_pool_get_field(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_field(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_field(forcingPool, 'shortWaveHeatFlux', shortWa
      call mpas_pool_get_field(forcingPool, 'rainFlux', rainFluxField)
      call mpas_pool_get_field(forcingPool, 'atmosphericPressure', atmos
      call mpas_pool_get_field(forcingPool, 'seaIcePressure', seaIcePres
      call mpas_pool_get_field(forcingPool, 'iceFraction', iceFractionFi
      call mpas_pool_get_field(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_field(forcingPool, 'removedRiverRunoffFlux', re
      call mpas_pool_get_field(forcingPool, 'removedIceRunoffFlux', remo
      call mpas_pool_get_field(forcingPool, 'stokesDriftZonalWavenumber'
      call mpas_pool_get_field(forcingPool, 'stokesDriftMeridionalWavenu
      call mpas_pool_get_field(forcingPool, 'significantWaveHeight', sig
      call mpas_pool_get_field(forcingPool, 'peakWaveFrequency', peakWav
      call mpas_pool_get_field(forcingPool, 'peakWaveDirection', peakWav
      call mpas_pool_get_field(forcingPool, 'z0wav', z0wavField)
      call mpas_pool_get_field(forcingPool, 'ustarwav', ustarwavField)
      call mpas_pool_get_field(forcingPool, 'charnockSeaState', charnock
      call mpas_pool_get_field(forcingPool, 'waveSupportedZonalWindStres
      call mpas_pool_get_field(forcingPool, 'waveSupportedMeridionalWind
      call mpas_pool_get_field(forcingPool, 'waveToOceanZonalWindStress'
      call mpas_pool_get_field(forcingPool, 'waveToOceanMeridionalWindSt
      call mpas_pool_get_field(forcingPool, 'waveNetOceanZonalWindStress
      call mpas_pool_get_field(forcingPool, 'waveNetOceanMeridionalWindS

      call mpas_pool_get_field(forcingPool, 'landIceFreshwaterFlux', lan
      call mpas_pool_get_field(forcingPool, 'landIceFraction', landIceFr
      call mpas_pool_get_field(forcingPool, 'landIceInterfaceTracers', l

      call mpas_pool_get_field(forcingPool, 'windSpeed10m', windSpeed10m

      call mpas_pool_get_dimension(forcingPool, 'index_landIceInterfaceT
      call mpas_pool_get_dimension(forcingPool, 'index_landIceInterfaceS

   !call mpas_pool_get_field(forcingPool, 'landIcePressure', landIcePres

      windStressZonal => windStressZonalField % array
      windStressMeridional => windStressMeridionalField % array
      latentHeatFlux => latentHeatFluxField % array
      sensibleHeatFlux => sensibleHeatFluxField % array
      longWaveHeatFluxUp => longWaveHeatFluxUpField % array
      longWaveHeatFluxDown => longWaveHeatFluxDownField % array
      evaporationFlux => evaporationFluxField % array
      seaIceHeatFlux => seaIceHeatFluxField % array
      icebergHeatFlux => icebergHeatFluxField % array
      snowFlux => snowFluxField % array
      seaIceFreshWaterFlux => seaIceFreshWaterFluxField % array
      icebergFreshWaterFlux => icebergFreshWaterFluxField % array
      seaIceSalinityFlux => seaIceSalinityFluxField % array
      riverRunoffFlux => riverRunoffFluxField % array
      iceRunoffFlux => iceRunoffFluxField % array
      shortWaveHeatFlux => shortWaveHeatFluxField % array
      rainFlux => rainFluxField % array
      atmosphericPressure => atmosphericPressureField % array
      seaIcePressure => seaIcePressureField % array
      iceFraction => iceFractionField % array
      iceRunoffFlux => iceRunoffFluxField % array
      removedRiverRunoffFlux => removedRiverRunoffFluxField % array
      removedIceRunoffFlux => removedIceRunoffFluxField % array
      landIceFreshwaterFlux => landIceFreshwaterFluxField % array
      landIceInterfaceTracers => landIceInterfaceTracersField % array
      landIceFraction => landIceFractionField % array
      windSpeed10m => windSpeed10mField % array
      stokesDriftZonalWavenumber => stokesDriftZonalWavenumberField % ar
      stokesDriftMeridionalWavenumber => stokesDriftMeridionalWavenumber
      significantWaveHeight => significantWaveHeightField % array
      peakWaveFrequency => peakWaveFrequencyField % array
      peakWaveDirection => peakWaveDirectionField % array
      z0wav => z0wavField % array
      ustarwav => ustarwavField % array
      charnockSeaState => charnockSeaStateField % array
      waveSupportedZonalWindStress => waveSupportedZonalWindStressField 
      waveSupportedMeridionalWindStress => waveSupportedMeridionalWindSt
      waveToOceanZonalWindStress => waveToOceanZonalWindStressField % ar
      waveToOceanMeridionalWindStress => waveToOceanMeridionalWindStress
      waveNetOceanZonalWindStress => waveNetOceanZonalWindStressField % 
      waveNetOceanMeridionalWindStress => waveNetOceanMeridionalWindStre
      !landIcePressure => landIcePressureField % array

      call mpas_pool_get_array(meshPool, 'latCell', latCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

      ! BGC fields
      if (config_use_ecosysTracers) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecos

         call mpas_pool_get_field(ecosysAuxiliary, 'windSpeedSquared10m'
         windSpeedSquared10m => windSpeedSquared10mField % array
         call mpas_pool_get_field(ecosysAuxiliary, 'atmosphericCO2', atm
         atmosphericCO2 => atmosphericCO2Field % array
         call mpas_pool_get_field(ecosysAuxiliary, 'atmosphericCO2_ALT_C
         atmosphericCO2_ALT_CO2 => atmosphericCO2_ALT_CO2Field % array

         if (config_use_ecosysTracers_river_inputs_from_coupler) then
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxNO3' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxPO4' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDON' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDOP' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxSiO3', ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDOC' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDIC' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxALK' , ri
           call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxFe'  , ri
           riverFluxNO3  => riverFluxNO3Field  % array
           riverFluxPO4  => riverFluxPO4Field  % array
           riverFluxDON  => riverFluxDONField  % array
           riverFluxDOP  => riverFluxDOPField  % array
           riverFluxSiO3 => riverFluxSiO3Field % array
           riverFluxDOC  => riverFluxDOCField  % array
           riverFluxDIC  => riverFluxDICField  % array
           riverFluxALK  => riverFluxALKField  % array
           riverFluxFe   => riverFluxFeField   % array
         endif

         call mpas_pool_get_config(domain % configs, 'config_ecosys_atm_
            config_ecosys_atm_co2_option)
         call mpas_pool_get_config(domain % configs, 'config_ecosys_atm_
            config_ecosys_atm_alt_co2_option)
         call mpas_pool_get_config(domain % configs, 'config_ecosys_atm_
            config_ecosys_atm_co2_constant_value)

         if (config_use_ecosysTracers_sea_ice_coupling) then
            call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCouplin

            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxPhyto
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDIC',
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxNO3',
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxSiO3'
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxNH4',
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDOCr'
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxFePar
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxFeDis
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDust'
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDOC',
            call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDON',
            iceFluxPhytoC => iceFluxPhytoCField % array
            iceFluxDIC => iceFluxDICField % array
            iceFluxNO3 => iceFluxNO3Field % array
            iceFluxSiO3 => iceFluxSiO3Field % array
            iceFluxNH4 => iceFluxNH4Field % array
            iceFluxDOCr => iceFluxDOCrField % array
            iceFluxFeParticulate => iceFluxFeParticulateField % array
            iceFluxFeDissolved => iceFluxFeDissolvedField % array
            iceFluxDust => iceFluxDustField % array
            iceFluxDOC => iceFluxDOCField % array
            iceFluxDON => iceFluxDONField % array

            if (config_use_ecosysTracers_atm_dust_from_coupler) then
              call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_WET' 
              call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_DRY' 
              call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_IN'  
              dust_FLUX_WET => dust_FLUX_WETField % array
              dust_FLUX_DRY => dust_FLUX_DRYField % array
              dust_FLUX_IN  => dust_FLUX_INField % array
            endif

         endif
      endif
      if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_coup
         call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', DM

         call mpas_pool_get_field(DMSSeaIceCoupling, 'iceFluxDMS', iceFl
         call mpas_pool_get_field(DMSSeaIceCoupling, 'iceFluxDMSP', iceF

         iceFluxDMS => iceFluxDMSField % array
         iceFluxDMSP => iceFluxDMSPField % array
      endif

      ! CFC fields
      if (config_use_CFCTracers) then
         call mpas_pool_get_subpool(forcingPool, 'CFCAuxiliary', CFCAuxi
         call mpas_pool_get_field(CFCAuxiliary, 'windSpeedSquared10mCFC'
         windSpeedSquared10mCFC => windSpeedSquared10mField % array
      endif

      if (config_remove_ais_river_runoff) then
         ! Initialize this field
         removedRiverRunoffFlux(:) = 0.0_RKIND
      endif

      if (config_remove_ais_ice_runoff) then
         ! Initialize this field
         removedIceRunoffFlux(:) = 0.0_RKIND
      endif

      if (config_cvmix_kpp_use_theory_wave .or. config_eke_correction_en
         ! Initialize this field
         windSpeed10m(:) = 0.0_RKIND
      endif

      do i = 1, nCellsSolve
        n = n + 1
        if ( windStressZonalField % isActive ) then
           if (config_momentum_use_active_wave) then
              windStressZonal(i) = x2o_o(index_x2o_Foxx_taux, n) - (x2o_
           else
              windStressZonal(i) = x2o_o(index_x2o_Foxx_taux, n)
           endif
        end if
        if ( windStressMeridionalField % isActive ) then
           if (config_momentum_use_active_wave) then
              windStressMeridional(i) = x2o_o(index_x2o_Foxx_tauy, n) - 
           else
              windStressMeridional(i) = x2o_o(index_x2o_Foxx_tauy, n)
           endif
        end if

        if ( latentHeatFluxField % isActive ) then
           latentHeatFlux(i) = x2o_o(index_x2o_Foxx_lat, n)
        end if
        if ( sensibleHeatFluxField % isActive ) then
           sensibleHeatFlux(i) = x2o_o(index_x2o_Foxx_sen, n)
        end if
        if ( longWaveHeatFluxUpField % isActive ) then
           longWaveHeatFluxUp(i) = x2o_o(index_x2o_Foxx_lwup, n)
        end if
        if ( longWaveHeatFluxDownField % isActive ) then
           longWaveHeatFluxDown(i) = x2o_o(index_x2o_Faxa_lwdn, n)
        end if
        if ( evaporationFluxField % isActive ) then
           evaporationFlux(i) = x2o_o(index_x2o_Foxx_evap, n)
        end if
        if ( seaIceHeatFluxField % isActive ) then
           seaIceHeatFlux(i) = x2o_o(index_x2o_Fioi_melth, n)
        end if
        if ( icebergHeatFluxField % isActive ) then
           icebergHeatFlux(i) = x2o_o(index_x2o_Fioi_bergh, n)
        end if
        if ( snowFluxField % isActive ) then
           snowFlux(i) = x2o_o(index_x2o_Faxa_snow, n)
        end if
        if ( seaIceFreshWaterFluxField % isActive ) then
           seaIceFreshWaterFlux(i) = x2o_o(index_x2o_Fioi_meltw, n)
        end if
        if ( icebergFreshWaterFluxField % isActive ) then
           icebergFreshWaterFlux(i) = x2o_o(index_x2o_Fioi_bergw, n)
        end if
        if ( seaIceSalinityFluxField % isActive ) then
           seaIceSalinityFlux(i) = x2o_o(index_x2o_Fioi_salt, n)
        end if

        if ( riverRunoffFluxField % isActive ) then
           riverRunoffFlux(i) = x2o_o(index_x2o_Foxx_rofl, n)
           if (config_remove_ais_river_runoff) then
              if (latCell(i) < -1.04719666667_RKIND) then ! 60S in radia
                 removedRiverRunoffFlux(i) = riverRunoffFlux(i)
                 riverRunoffFlux(i) = 0.0_RKIND
                 removedRiverRunoffFluxThisProc = removedRiverRunoffFlux
               endif
           endif
        end if
        if ( iceRunoffFluxField % isActive ) then
           iceRunoffFlux(i) = x2o_o(index_x2o_Foxx_rofi, n)
           if (config_remove_ais_ice_runoff) then
              if (latCell(i) < -0.99483767345_RKIND) then ! 57S in radia
                 removedIceRunoffFlux(i) = iceRunoffFlux(i)
                 iceRunoffFlux(i) = 0.0_RKIND
                 removedIceRunoffFluxThisProc = removedIceRunoffFluxThis
              endif
           endif
        end if
        if ( shortWaveHeatFluxField % isActive ) then
           shortWaveHeatFlux(i) = max(x2o_o(index_x2o_Foxx_swnet, n), 0.
        end if

        if ( rainFluxField % isActive ) then
           rainFlux(i) = x2o_o(index_x2o_Faxa_rain, n) * precFactor
        end if
        if ( atmosphericPressureField % isActive ) then
           atmosphericPressure(i) = x2o_o(index_x2o_Sa_pslv,   n)
        end if
        if ( seaIcePressureField % isActive ) then
           ! Set seaIcePressure to be limited to 5m of pressure
           seaIcePressure(i) =  min( x2o_o(index_x2o_Si_bpress, n), rho_
        end if
        if ( iceFractionField % isActive ) then
           iceFraction(i) = x2o_o(index_x2o_Si_ifrac, n)
        end if

        if (wav_ocn_coup == 'twoway') then
           if ( stokesDriftZonalWavenumberField % isActive ) then
              stokesDriftZonalWavenumber(1,i) = x2o_o(index_x2o_Sw_ustok
              stokesDriftZonalWavenumber(2,i) = x2o_o(index_x2o_Sw_ustok
              stokesDriftZonalWavenumber(3,i) = x2o_o(index_x2o_Sw_ustok
              stokesDriftZonalWavenumber(4,i) = x2o_o(index_x2o_Sw_ustok
              stokesDriftZonalWavenumber(5,i) = x2o_o(index_x2o_Sw_ustok
              stokesDriftZonalWavenumber(6,i) = x2o_o(index_x2o_Sw_ustok
           end if
           if ( stokesDriftMeridionalWavenumberField % isActive ) then
              stokesDriftMeridionalWavenumber(1,i) = x2o_o(index_x2o_Sw_
              stokesDriftMeridionalWavenumber(2,i) = x2o_o(index_x2o_Sw_
              stokesDriftMeridionalWavenumber(3,i) = x2o_o(index_x2o_Sw_
              stokesDriftMeridionalWavenumber(4,i) = x2o_o(index_x2o_Sw_
              stokesDriftMeridionalWavenumber(5,i) = x2o_o(index_x2o_Sw_
              stokesDriftMeridionalWavenumber(6,i) = x2o_o(index_x2o_Sw_
           end if
           if ( significantWaveHeightField % isActive ) then
              significantWaveHeight(i) = x2o_o(index_x2o_Sw_Hs, n)
           end if
           if ( peakWaveFrequencyField % isActive ) then
              peakWaveFrequency(i) = x2o_o(index_x2o_Sw_Fp, n)
           end if
           if ( peakWaveDirectionField % isActive ) then
              peakWaveDirection(i) = x2o_o(index_x2o_Sw_Dp, n)
           end if
           if ( z0wavField % isActive ) then
              z0wav(i) = x2o_o(index_x2o_Sw_Z0, n)
           end if
           if ( ustarwavField % isActive ) then
              ustarwav(i) = x2o_o(index_x2o_Sw_Ustar, n)
           end if
           if ( charnockSeaStateField % isActive ) then
              charnockSeaState(i) = x2o_o(index_x2o_Sw_Charn, n)
           end if
           if ( waveSupportedZonalWindStressField  % isActive ) then
              waveSupportedZonalWindStress(i) = x2o_o(index_x2o_Faww_Taw
           end if
           if ( waveSupportedMeridionalWindStressField  % isActive ) the
              waveSupportedMeridionalWindStress(i) = x2o_o(index_x2o_Faw
           end if
           if ( waveToOceanZonalWindStressField  % isActive ) then
              waveToOceanZonalWindStress(i) = x2o_o(index_x2o_Fwow_Twox,
           end if
           if ( waveToOceanMeridionalWindStressField  % isActive ) then
              waveToOceanMeridionalWindStress(i) = x2o_o(index_x2o_Fwow_
           end if
           if ( waveNetOceanZonalWindStressField  % isActive ) then
              waveNetOceanZonalWindStress(i) = x2o_o(index_x2o_Faow_Tocx
           end if
           if ( waveNetOceanMeridionalWindStressField  % isActive ) then
              waveNetOceanMeridionalWindStress(i) = x2o_o(index_x2o_Faow
           end if
        endif

        if (config_cvmix_kpp_use_theory_wave .or. config_eke_correction_
           if ( windSpeed10mField% isActive ) then
              windSpeed10m(i) = sqrt( x2o_o(index_x2o_So_duu10n, n))
           end if
        endif

        if ( landIceFreshwaterFluxField % isActive ) then
           !landIceFreshwaterFlux(i) = x2o_o(index_x2o_Fogx_qicelo, n)
        end if
        if ( landIceInterfaceTracersField % isActive ) then
           !landIceInterfaceTracers(indexIT, i) = x2o_o(index_x2o_Sg_bli
           !landIceInterfaceTracers(indexIS, i) = x2o_o(index_x2o_Sg_bli
        end if
        if ( landIceFractionField % isActive ) then
           !landIceFraction(i) = x2o_o(index_x2o_Sg_icemask, n)
        end if
        !if ( landIcePressureField % isActive ) then
           !landIcePressure(i) = x2o_o(index_x2o_Sg_lithop, n)
        !end if

        ! BGC fields
        if (config_use_ecosysTracers) then
           if ( windSpeedSquared10mField % isActive ) then
              windSpeedSquared10m(i) = x2o_o(index_x2o_So_duu10n, n)
           end if
           if ( atmosphericCO2Field % isActive ) then
              if ( config_ecosys_atm_co2_option == 'prognostic') then
                 atmosphericCO2(i) = x2o_o(index_x2o_Sa_co2prog, n)
              else if ( config_ecosys_atm_co2_option == 'diagnostic') th
                 atmosphericCO2(i) = x2o_o(index_x2o_Sa_co2diag, n)
              else if ( config_ecosys_atm_co2_option == 'bcrc') then
                 atmosphericCO2(i) = config_ecosys_atm_co2_constant_valu
              else if ( config_ecosys_atm_co2_option == 'bcrd') then
                 atmosphericCO2(i) = config_ecosys_atm_co2_constant_valu
              else if ( config_ecosys_atm_co2_option == 'bdrc') then
                 atmosphericCO2(i) = x2o_o(index_x2o_Sa_co2diag, n)
              else if ( config_ecosys_atm_co2_option == 'bdrd') then
                 atmosphericCO2(i) = x2o_o(index_x2o_Sa_co2diag, n)
              else
                 atmosphericCO2(i) = config_ecosys_atm_co2_constant_valu
              end if
           end if
           if ( atmosphericCO2_ALT_CO2Field % isActive ) then
              if ( config_ecosys_atm_alt_co2_option == 'prognostic') the
                 atmosphericCO2_ALT_CO2(i) = x2o_o(index_x2o_Sa_co2prog,
              else if ( config_ecosys_atm_alt_co2_option == 'diagnostic'
                 atmosphericCO2_ALT_CO2(i) = x2o_o(index_x2o_Sa_co2diag,
              else if ( config_ecosys_atm_alt_co2_option == 'bcrc') then
                 atmosphericCO2_ALT_CO2(i) = config_ecosys_atm_co2_const
              else if ( config_ecosys_atm_alt_co2_option == 'bcrd') then
                 atmosphericCO2_ALT_CO2(i) = x2o_o(index_x2o_Sa_co2diag,
              else if ( config_ecosys_atm_alt_co2_option == 'bdrc') then
                 atmosphericCO2_ALT_CO2(i) = config_ecosys_atm_co2_const
              else if ( config_ecosys_atm_alt_co2_option == 'bdrd') then
                 atmosphericCO2_ALT_CO2(i) = x2o_o(index_x2o_Sa_co2diag,
              else
                 atmosphericCO2_ALT_CO2(i) = config_ecosys_atm_co2_const
              end if
           end if

           if (config_use_ecosysTracers_river_inputs_from_coupler) then
             riverFluxNO3(i)  = x2o_o(index_x2o_Foxx_rofDIN, n)
             riverFluxPO4(i)  = x2o_o(index_x2o_Foxx_rofDIP, n)
             riverFluxDON(i)  = x2o_o(index_x2o_Foxx_rofDON, n)
             riverFluxDOP(i)  = x2o_o(index_x2o_Foxx_rofDOP, n)
             riverFluxSiO3(i) = x2o_o(index_x2o_Foxx_rofDSi, n)
             riverFluxDOC(i)  = x2o_o(index_x2o_Foxx_rofDOC, n)
             riverFluxDIC(i)  = x2o_o(index_x2o_Foxx_rofDIC, n)
             riverFluxFe(i)   = x2o_o(index_x2o_Foxx_rofFe , n)

! convert from kgNutrient/(m2-s) to mmol/m3 m/s
             riverFactor = 1.e6_RKIND
             riverFluxNO3(i)  = riverFluxNO3(i)*riverFactor/14.007_RKIND
             riverFluxPO4(i)  = riverFluxPO4(i)*riverFactor/30.974_RKIND
             riverFluxDON(i)  = riverFluxDON(i)*riverFactor/14.007_RKIND
             riverFluxDOP(i)  = riverFluxDOP(i)*riverFactor/30.974_RKIND
             riverFluxSiO3(i) = riverFluxSiO3(i)*riverFactor/28.085_RKIN
             riverFluxDOC(i)  = riverFluxDOC(i)*riverFactor/12.001_RKIND
             riverFluxDIC(i)  = riverFluxDIC(i)*riverFactor/12.001_RKIND
             riverFluxFe(i)   = riverFluxFe(i)*riverFactor/molecular_wei

             riverFluxALK(i)  = riverFluxDIC(i)
           endif

           if (config_use_ecosysTracers_sea_ice_coupling) then
              if ( iceFluxPhytoCField % isActive ) then
                 iceFluxPhytoC(1,i) = x2o_o(index_x2o_Fioi_algae1, n)
                 iceFluxPhytoC(2,i) = x2o_o(index_x2o_Fioi_algae2, n)
                 iceFluxPhytoC(3,i) = x2o_o(index_x2o_Fioi_algae3, n)
              endif
              if ( iceFluxDICField % isActive ) then
                 iceFluxDIC(i) = x2o_o(index_x2o_Fioi_dic1, n)
              endif
              if ( iceFluxNO3Field % isActive ) then
                 iceFluxNO3(i) = x2o_o(index_x2o_Fioi_no3, n)
              endif
              if ( iceFluxSiO3Field % isActive ) then
                 iceFluxSiO3(i) = x2o_o(index_x2o_Fioi_sio3, n)
              endif
              if ( iceFluxNH4Field % isActive ) then
                 iceFluxNH4(i) = x2o_o(index_x2o_Fioi_nh4, n)
              endif
              if ( iceFluxDOCrField % isActive ) then
                 iceFluxDOCr(i) = x2o_o(index_x2o_Fioi_docr, n)
              endif
              if ( iceFluxFeParticulateField % isActive ) then
                 iceFluxFeParticulate(i) = x2o_o(index_x2o_Fioi_fep1, n)
              endif
              if ( iceFluxFeDissolvedField % isActive ) then
                 iceFluxFeDissolved(i) = x2o_o(index_x2o_Fioi_fed1, n)
              endif
              if ( config_use_ecosysTracers_iron_solubility_file .and. &
                   config_use_ecosystracers_sea_ice_coupling .and. &
                   iceFluxDustField % isActive ) then
                 iceFluxDust(i) = x2o_o(index_x2o_Fioi_dust1, n)
              endif
! do not want atmospheric deposition on 100% land ice to enter the ocean
              if ( config_use_ecosysTracers_atm_dust_from_coupler ) then
                 if ( dust_FLUX_WETField % isActive ) then
                    dust_FLUX_WET(i) = max(0.0_RKIND,( x2o_o(index_x2o_F
                                       + x2o_o(index_x2o_Faxa_dstwet2, n
                                       + x2o_o(index_x2o_Faxa_dstwet3, n
                                       + x2o_o(index_x2o_Faxa_dstwet4, n
                                     * (1.0_RKIND - landIceFraction(i)))
                 endif
                 if ( dust_FLUX_DRYField % isActive ) then
                    dust_FLUX_DRY(i) = max(0.0_RKIND,( x2o_o(index_x2o_F
                                       + x2o_o(index_x2o_Faxa_dstdry2, n
                                       + x2o_o(index_x2o_Faxa_dstdry3, n
                                       + x2o_o(index_x2o_Faxa_dstdry4, n
                                     * (1.0_RKIND - landIceFraction(i)))
                 endif
                 if ( dust_FLUX_INField % isActive ) then
                    dust_FLUX_IN(i) = dust_FLUX_WET(i) + dust_FLUX_DRY(i
                 endif
              endif

              if ( iceFluxDOCField % isActive ) then
                 iceFluxDOC(1,i) = x2o_o(index_x2o_Fioi_doc1, n)
                 iceFluxDOC(2,i) = x2o_o(index_x2o_Fioi_doc2, n)
                 iceFluxDOC(3,i) = x2o_o(index_x2o_Fioi_doc3, n)
              endif
              if ( iceFluxDONField % isActive ) then
                 iceFluxDON(i) = x2o_o(index_x2o_Fioi_don1, n)
              endif
            endif
         endif
         if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_c
           if ( iceFluxDMSField % isActive ) then
              iceFluxDMS(i) = x2o_o(index_x2o_Fioi_dms, n)
           endif
           if ( iceFluxDMSPField % isActive ) then
              !JW TODO: dmspp? dmspd? the sum?
              iceFluxDMSP(i) = x2o_o(index_x2o_Fioi_dmspp, n)
           endif
         endif

        ! CFC fields
        if (config_use_CFCTracers) then
           if ( windSpeedSquared10mField % isActive ) then
              windSpeedSquared10mCFC(i) = x2o_o(index_x2o_So_duu10n, n)
           end if
        end if

      end do

      block_ptr => block_ptr % next
   end do

   call mpas_pool_get_subpool(domain % blocklist % structs, 'forcing', f

   call mpas_pool_get_field(forcingPool, 'windStressZonal', windStressZo
   call mpas_pool_get_field(forcingPool, 'windStressMeridional', windStr
   call mpas_pool_get_field(forcingPool, 'latentHeatFlux', latentHeatFlu
   call mpas_pool_get_field(forcingPool, 'sensibleHeatFlux', sensibleHea
   call mpas_pool_get_field(forcingPool, 'longWaveHeatFluxUp', longWaveH
   call mpas_pool_get_field(forcingPool, 'longWaveHeatFluxDown', longWav
   call mpas_pool_get_field(forcingPool, 'evaporationFlux', evaporationF
   call mpas_pool_get_field(forcingPool, 'seaIceHeatFlux', seaIceHeatFlu
   call mpas_pool_get_field(forcingPool, 'icebergHeatFlux', icebergHeatF
   call mpas_pool_get_field(forcingPool, 'snowFlux', snowFluxField)
   call mpas_pool_get_field(forcingPool, 'seaIceFreshWaterFlux', seaIceF
   call mpas_pool_get_field(forcingPool, 'icebergFreshWaterFlux', iceber
   call mpas_pool_get_field(forcingPool, 'seaIceSalinityFlux', seaIceSal
   call mpas_pool_get_field(forcingPool, 'riverRunoffFlux', riverRunoffF
   call mpas_pool_get_field(forcingPool, 'iceRunoffFlux', iceRunoffFluxF
   call mpas_pool_get_field(forcingPool, 'shortWaveHeatFlux', shortWaveH
   call mpas_pool_get_field(forcingPool, 'rainFlux', rainFluxField)
   call mpas_pool_get_field(forcingPool, 'atmosphericPressure', atmosphe
   call mpas_pool_get_field(forcingPool, 'seaIcePressure', seaIcePressur
   call mpas_pool_get_field(forcingPool, 'iceFraction', iceFractionField
   call mpas_pool_get_field(forcingPool, 'stokesDriftZonalWavenumber', s
   call mpas_pool_get_field(forcingPool, 'stokesDriftMeridionalWavenumbe
   call mpas_pool_get_field(forcingPool, 'significantWaveHeight', signif
   call mpas_pool_get_field(forcingPool, 'peakWaveFrequency', peakWaveFr
   call mpas_pool_get_field(forcingPool, 'peakWaveDirection', peakWaveDi
   call mpas_pool_get_field(forcingPool, 'z0wav', z0wavField)
   call mpas_pool_get_field(forcingPool, 'ustarwav', ustarwavField)
   call mpas_pool_get_field(forcingPool, 'charnockSeaState', charnockSea
   call mpas_pool_get_field(forcingPool, 'waveSupportedZonalWindStress',
   call mpas_pool_get_field(forcingPool, 'waveSupportedMeridionalWindStr
   call mpas_pool_get_field(forcingPool, 'waveToOceanZonalWindStress', w
   call mpas_pool_get_field(forcingPool, 'waveToOceanMeridionalWindStres
   call mpas_pool_get_field(forcingPool, 'waveNetOceanZonalWindStress', 
   call mpas_pool_get_field(forcingPool, 'waveNetOceanMeridionalWindStre

   call mpas_pool_get_field(forcingPool, 'landIceFreshwaterFlux', landIc
   call mpas_pool_get_field(forcingPool, 'landIceFraction', landIceFract
   call mpas_pool_get_field(forcingPool, 'landIceInterfaceTracers', land

   call mpas_pool_get_field(forcingPool, 'windSpeed10m', windSpeed10mFie

   call mpas_pool_get_dimension(forcingPool, 'index_landIceInterfaceTemp
   call mpas_pool_get_dimension(forcingPool, 'index_landIceInterfaceSali
   !call mpas_pool_get_field(forcingPool, 'landIcePressure', landIcePres

   ! BGC fields
   if (config_use_ecosysTracers) then
      call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosysA

      call mpas_pool_get_field(ecosysAuxiliary, 'windSpeedSquared10m', w
      call mpas_pool_get_field(ecosysAuxiliary, 'atmosphericCO2', atmosp
      call mpas_pool_get_field(ecosysAuxiliary, 'atmosphericCO2_ALT_CO2'

      if (config_use_ecosysTracers_river_inputs_from_coupler) then
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxNO3' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxPO4' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDON' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDOP' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxSiO3', river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDOC' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxDIC' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxALK' , river
        call mpas_pool_get_field(ecosysAuxiliary, 'riverFluxFe'  , river
      endif

      if (config_use_ecosysTracers_sea_ice_coupling) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling',

         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxPhytoC',
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDIC', ic
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxNO3', ic
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxSiO3', i
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxNH4', ic
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDOCr', i
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxFePartic
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxFeDissol
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDust', i
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDOC', ic
         call mpas_pool_get_field(ecosysSeaIceCoupling, 'iceFluxDON', ic

         if (config_use_ecosysTracers_atm_dust_from_coupler) then
            call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_WET'  ,
            call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_DRY'  ,
            call mpas_pool_get_field(ecosysAuxiliary, 'dust_FLUX_IN'  , 
         endif
      endif
   endif
   if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_couplin
      call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', DMSSe

      call mpas_pool_get_field(DMSSeaIceCoupling, 'iceFluxDMS', iceFluxD
      call mpas_pool_get_field(DMSSeaIceCoupling, 'iceFluxDMSP', iceFlux
   endif

   ! CFC fields
   if (config_use_CFCTracers) then
      call mpas_pool_get_subpool(forcingPool, 'CFCAuxiliary', CFCAuxilia
      call mpas_pool_get_field(CFCAuxiliary, 'windSpeedSquared10mCFC', w
   endif

   if ( windStressMeridionalField % isActive ) then
      call mpas_dmpar_exch_halo_field(windStressMeridionalField)
   end if
   if ( windStressZonalField % isActive ) then
      call mpas_dmpar_exch_halo_field(windStressZonalField)
   end if
   if ( latentHeatFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(latentHeatFluxField)
   end if
   if ( sensibleHeatFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(sensibleHeatFluxField)
   end if
   if ( longWaveHeatFluxUpField % isActive ) then
      call mpas_dmpar_exch_halo_field(longWaveHeatFluxUpField)
   end if
   if ( longWaveHeatFluxDownField % isActive ) then
      call mpas_dmpar_exch_halo_field(longWaveHeatFluxDownField)
   end if
   if ( evaporationFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(evaporationFluxField)
   end if
   if ( seaIceHeatFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(seaIceHeatFluxField)
   end if
   if ( icebergHeatFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(icebergHeatFluxField)
   end if
   if ( snowFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(snowFluxField)
   end if
   if ( seaIceFreshWaterFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(seaIceFreshWaterFluxField)
   end if
   if ( icebergFreshWaterFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(icebergFreshWaterFluxField)
   end if
   if ( seaIceSalinityFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(seaIceSalinityFluxField)
   end if
   if ( riverRunoffFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(riverRunoffFluxField)
   end if
   if ( iceRunoffFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(iceRunoffFluxField)
   end if
   if ( shortWaveHeatFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(shortWaveHeatFluxField)
   end if
   if ( rainFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(rainFluxField)
   end if
   if ( atmosphericPressureField % isActive ) then
      call mpas_dmpar_exch_halo_field(atmosphericPressureField)
   end if
   if ( seaIcePressureField % isActive ) then
      call mpas_dmpar_exch_halo_field(seaIcePressureField)
   end if
   if ( iceFractionField % isActive ) then
      call mpas_dmpar_exch_halo_field(iceFractionField)
   end if
   if ( stokesDriftZonalWavenumberField % isActive ) then
      call mpas_dmpar_exch_halo_field(stokesDriftZonalWavenumberField)
   end if
   if ( stokesDriftMeridionalWavenumberField % isActive ) then
      call mpas_dmpar_exch_halo_field(stokesDriftMeridionalWavenumberFie
   end if
   if ( significantWaveHeightField % isActive ) then
      call mpas_dmpar_exch_halo_field(significantWaveHeightField)
   end if
   if ( peakWaveFrequencyField % isActive ) then
      call mpas_dmpar_exch_halo_field(peakWaveFrequencyField)
   end if
   if ( peakWaveDirectionField % isActive ) then
      call mpas_dmpar_exch_halo_field(peakWaveDirectionField)
   end if
   if ( z0wavField % isActive ) then
      call mpas_dmpar_exch_halo_field(z0wavField)
   end if
   if ( ustarwavField % isActive ) then
      call mpas_dmpar_exch_halo_field(ustarwavField)
   end if
   if ( charnockSeaStateField % isActive ) then
      call mpas_dmpar_exch_halo_field(charnockSeaStateField)
   end if
   if ( waveSupportedZonalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveSupportedZonalWindStressField)
   end if
   if ( waveSupportedMeridionalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveSupportedMeridionalWindStressF
   end if
   if ( waveToOceanZonalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveToOceanZonalWindStressField)
   end if
   if ( waveToOceanMeridionalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveToOceanMeridionalWindStressFie
   end if
   if ( waveNetOceanZonalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveNetOceanZonalWindStressField)
   end if
   if ( waveNetOceanMeridionalWindStressField % isActive ) then
      call mpas_dmpar_exch_halo_field(waveNetOceanMeridionalWindStressFi
   end if

   if ( landIceFreshwaterFluxField % isActive ) then
      call mpas_dmpar_exch_halo_field(landIceFreshwaterFluxField)
   end if
   if ( landIceInterfaceTracersField % isActive ) then
      call mpas_dmpar_exch_halo_field(landIceInterfaceTracersField)
   end if
   if ( landIceFractionField % isActive ) then
      call mpas_dmpar_exch_halo_field(landIceFractionField)
   end if
!   if ( landIcePressureField % isActive ) then
!      call mpas_dmpar_exch_halo_field(landIcePressureField)
!   end if

   if ( windSpeed10mField % isActive ) then
      call mpas_dmpar_exch_halo_field(windSpeed10mField)
   end if

   ! BGC fields
   if (config_use_ecosysTracers) then

      if ( windSpeedSquared10mField % isActive ) then
         call mpas_dmpar_exch_halo_field(windSpeedSquared10mField)
      end if
      if ( atmosphericCO2Field % isActive ) then
         call mpas_dmpar_exch_halo_field(atmosphericCO2Field)
      end if
      if ( atmosphericCO2_ALT_CO2Field % isActive ) then
         call mpas_dmpar_exch_halo_field(atmosphericCO2_ALT_CO2Field)
      end if

      if (config_use_ecosysTracers_river_inputs_from_coupler) then
        if ( riverFluxNO3Field % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxNO3Field)
        end if
        if ( riverFluxPO4Field % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxPO4Field)
        end if
        if ( riverFluxDONField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxDONField)
        end if
        if ( riverFluxDOPField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxDOPField)
        end if
        if ( riverFluxSiO3Field % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxSiO3Field)
        end if
        if ( riverFluxDOCField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxDOCField)
        end if
        if ( riverFluxDICField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxDICField)
        end if
        if ( riverFluxALKField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxALKField)
        end if
        if ( riverFluxFeField % isActive ) then
           call mpas_dmpar_exch_halo_field(riverFluxFeField)
        end if
      endif

      if (config_use_ecosysTracers_sea_ice_coupling) then
         if ( iceFluxPhytoCField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxPhytoCField)
         endif
         if ( iceFluxDICField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxDICField)
         endif
         if ( iceFluxNO3Field % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxNO3Field)
         endif
         if ( iceFluxSiO3Field % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxSiO3Field)
         endif
         if ( iceFluxNH4Field % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxNH4Field)
         endif
         if ( iceFluxDOCrField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxDOCrField)
         endif
         if ( iceFluxFeParticulateField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxFeParticulateField)
         endif
         if ( iceFluxFeDissolvedField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxFeDissolvedField)
         endif
         if ( iceFluxDustField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxDustField)
         endif
         if ( config_use_ecosysTracers_atm_dust_from_coupler ) then
            if ( dust_FLUX_WETField % isActive ) then
               call mpas_dmpar_exch_halo_field(dust_FLUX_WETField)
            endif
            if ( dust_FLUX_DRYField % isActive ) then
               call mpas_dmpar_exch_halo_field(dust_FLUX_DRYField)
            endif
            if ( dust_FLUX_INField % isActive ) then
               call mpas_dmpar_exch_halo_field(dust_FLUX_INField)
            endif
         endif
         if ( iceFluxDOCField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxDOCField)
         endif
         if ( iceFluxDONField % isActive ) then
            call mpas_dmpar_exch_halo_field(iceFluxDONField)
         endif
      endif
   endif
   if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_couplin
      if ( iceFluxDMSField % isActive ) then
         call mpas_dmpar_exch_halo_field(iceFluxDMSField)
      endif
      if ( iceFluxDMSPField % isActive ) then
         call mpas_dmpar_exch_halo_field(iceFluxDMSPField)
      endif
   endif

   ! CFC fields
   if (config_use_CFCTracers .and. .not. config_use_ecosysTracers) then
      if ( windSpeedSquared10mField % isActive ) then
         call mpas_dmpar_exch_halo_field(windSpeedSquared10mField)
      end if
   endif

!-----------------------------------------------------------------------
!EOC

 end subroutine ocn_import_mct!}}}
!***********************************************************************
!BOP
! !IROUTINE: ocn_export_mct
! !INTERFACE:

 subroutine ocn_export_mct(o2x_o, errorCode)   !{{{

! !DESCRIPTION:
!  This routine calls the routines necessary to send MPASO fields to
!  the CCSM cpl7 driver
!
! !REVISION HISTORY:
!  same as module
!
! !INPUT/OUTPUT PARAMETERS:

   real (kind=RKIND), intent(inout) :: o2x_o(:,:)

! !OUTPUT PARAMETERS:

   integer, intent(out) :: &
      errorCode              ! returned error code

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer :: i, n, iLevel
   integer, pointer :: nCellsSolve, index_temperatureSurfaceValue, index
                       index_avgZonalSurfaceVelocity, index_avgMeridiona
                       index_avgZonalSSHGradient, index_avgMeridionalSSH
                       nGlcZLevels

   type (block_type), pointer :: block_ptr

   type (mpas_pool_type), pointer :: meshPool,             &
                                     forcingPool,          &
                                     statePool,            &
                                     tracersPool,          &
                                     ecosysAuxiliary,      &
                                     ecosysSeaIceCoupling, &
                                     DMSSeaIceCoupling,    &
                                     MacroMoleculesSeaIceCoupling

   integer, dimension(:), pointer :: landIceMask

   real (kind=RKIND), dimension(:), pointer :: seaIceEnergy, accumulated
                                               accumulatedFrazilIceEnerg
                                               avgTotalFreshWaterTempera
                                               avgCO2_gas_flux, DMSFlux,
                                               avgOceanSurfaceDIC, &
                                               avgOceanSurfaceDON, &
                                               avgOceanSurfaceNO3, &
                                               avgOceanSurfaceSiO3, &
                                               avgOceanSurfaceNH4, &
                                               avgOceanSurfaceDMS, &
                                               avgOceanSurfaceDMSP, &
                                               avgOceanSurfaceDOCr, &
                                               avgOceanSurfaceDOCSemiLab
                                               avgOceanSurfaceFeParticul
                                               avgOceanSurfaceFeDissolve
                                               ssh, &
                                               avgLandIceFreshwaterFlux,
                                               avgRemovedRiverRunoffFlux
                                               avgRemovedIceRunoffFlux, 
                                               avgLandIceHeatFlux, &
                                               avgRemovedIceRunoffHeatFl

   real (kind=RKIND), dimension(:,:), pointer :: avgTracersSurfaceValue,
                                                 avgSSHGradient, avgOcea
                                                 avgOceanSurfaceDOC, lay
                                                 avgThermalForcingAtZLev
                                                 avgThermalForcingAtZLev

   real (kind=RKIND) :: surfaceFreezingTemp

   logical, pointer :: frazilIceActive,          &
                       config_remove_ais_river_runoff, &
                       config_remove_ais_ice_runoff, &
                       config_use_ecosysTracers, &
                       config_use_DMSTracers,    &
                       config_use_MacroMoleculesTracers,  &
                       config_use_ecosysTracers_sea_ice_coupling, &
                       config_use_DMSTracers_sea_ice_coupling,  &
                       config_use_MacroMoleculesTracers_sea_ice_coupling

   character (len=StrKIND), pointer :: config_land_ice_flux_mode
   character (len=StrKIND), pointer :: config_glc_thermal_forcing_coupli

   logical :: keepFrazil

   logical :: ocn_c2_glctf           ! .true.  => ocn to glc thermal for

   integer :: total_cells_needed

   ! get configure options
   call mpas_pool_get_package(domain % packages, 'frazilIceActive', fraz
   call mpas_pool_get_config(domain % configs, 'config_use_ecosysTracers
   call mpas_pool_get_config(domain % configs, 'config_land_ice_flux_mod
   call mpas_pool_get_config(domain % configs, 'config_remove_ais_river_
   call mpas_pool_get_config(domain % configs, 'config_remove_ais_ice_ru
   call mpas_pool_get_config(domain % configs, 'config_glc_thermal_forci
                                                config_glc_thermal_forci
   call mpas_pool_get_config(domain % configs, 'config_use_DMSTracers', 
   call mpas_pool_get_config(domain % configs, 'config_use_MacroMolecule
   call mpas_pool_get_config(domain % configs, 'config_use_ecosysTracers
                                                config_use_ecosysTracers
   call mpas_pool_get_config(domain % configs, 'config_use_DMSTracers_se
                                                config_use_DMSTracers_se
   call mpas_pool_get_config(domain % configs, 'config_use_MacroMolecule
                                                config_use_MacroMolecule

   ! Determine if ocn to glc thermal forcing coupling is on
   call seq_infodata_GetData(infodata, ocn_c2_glctf=ocn_c2_glctf)

   ! This code needed to support MOAB coupler and its export call.
   ! will be removed when couplers are separated.
   ! First pass: calculate total cells needed for saved_accumulatedFrazi
   total_cells_needed = 0
   block_ptr => domain % blocklist
   do while(associated(block_ptr))
     call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
     call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
     total_cells_needed = total_cells_needed + nCellsSolve
     block_ptr => block_ptr % next
   end do

   ! Allocate saved_accumulatedFrazilIceMass if needed
   if (frazilIceActive .and. total_cells_needed > 0) then
      if (.not. allocated(saved_accumulatedFrazilIceMass) .or. saved_fra
         if (allocated(saved_accumulatedFrazilIceMass)) deallocate(saved
         allocate(saved_accumulatedFrazilIceMass(total_cells_needed))
         if (allocated(saved_accumulatedFrazilIceEnergy)) deallocate(sav
         allocate(saved_accumulatedFrazilIceEnergy(total_cells_needed))
         if (allocated(saved_accumulatedFrazilIceSalinity)) deallocate(s
         allocate(saved_accumulatedFrazilIceSalinity(total_cells_needed)
         saved_frazil_allocated_size = total_cells_needed
         saved_frazil_initialized = .true.
      end if
   end if

   n = 0
   block_ptr => domain % blocklist
   do while(associated(block_ptr))
     call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
     call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcingP
     call mpas_pool_get_subpool(block_ptr % structs, 'state', statePool)

     call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

     call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

     call mpas_pool_get_dimension(forcingPool, 'index_avgTemperatureSurf
     call mpas_pool_get_dimension(forcingPool, 'index_avgSalinitySurface
     call mpas_pool_get_dimension(forcingPool, 'index_avgSurfaceVelocity
     call mpas_pool_get_dimension(forcingPool, 'index_avgSurfaceVelocity
     call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradientZona
     call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradientMeri

     call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
     call mpas_pool_get_array(statePool, 'layerThickness', layerThicknes

     call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)
     call mpas_pool_get_array(forcingPool, 'avgTracersSurfaceValue', avg
     call mpas_pool_get_array(forcingPool, 'avgSurfaceVelocity', avgSurf
     call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHGradi
     call mpas_pool_get_array(forcingPool, 'avgTotalFreshWaterTemperatur

     if ( frazilIceActive ) then
        call mpas_pool_get_array(forcingPool, 'seaIceEnergy', seaIceEner
        call mpas_pool_get_array(forcingPool, 'frazilSurfacePressure', f
        call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMass', 
        call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEnergy'
        call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSalinit
     end if

     ! Cryo fields
     if (trim(config_land_ice_flux_mode) == 'active' .or. trim(config_la
        call mpas_pool_get_array(forcingPool, 'avgLandIceFreshwaterFlux'
        call mpas_pool_get_array(forcingPool, 'avgLandIceHeatFlux', avgL
     endif
     if (config_remove_ais_river_runoff) then
        call mpas_pool_get_array(forcingPool, 'avgRemovedRiverRunoffFlux
     endif
     if (config_remove_ais_ice_runoff) then
        call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffFlux',
        call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffHeatFl
     endif
     if (trim(config_glc_thermal_forcing_coupling_mode) == '3d') then
        call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLevel
        call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLevel
        call mpas_pool_get_dimension(forcingPool, 'nGlcZLevels', nGlcZLe
     endif

     ! BGC fields
     if (config_use_ecosysTracers) then

        call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosy
        call mpas_pool_get_array(ecosysAuxiliary, 'avgCO2_gas_flux', avg

     end if

     if (config_use_ecosysTracers .and. config_use_ecosysTracers_sea_ice
        call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling', 

        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceP
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceD
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceN
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceS
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceN
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceD
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceD
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceF
        call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfaceF
     endif
     if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_coupl
        call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', DMS

        call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceDMS'
        call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceDMSP
     endif
     if (config_use_MacroMoleculesTracers .and. config_use_MacroMolecule
        call mpas_pool_get_subpool(forcingPool, 'MacroMoleculesSeaIceCou

        call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOcean
        call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOcean
     endif
!    call mpas_pool_get_array(forcingPool, 'CO2Flux', CO2Flux)
!    call mpas_pool_get_array(forcingPool, 'DMSFlux', DMSFlux)
!    call mpas_pool_get_array(forcingPool, 'surfaceUpwardCO2Flux', surfa

     do i = 1, nCellsSolve
       n = n + 1

       o2x_o(index_o2x_So_t, n) = avgTracersSurfaceValue(index_temperatu
       o2x_o(index_o2x_So_s, n) = avgTracersSurfaceValue(index_salinityS
       o2x_o(index_o2x_So_u, n) = avgSurfaceVelocity(index_avgZonalSurfa
       o2x_o(index_o2x_So_v, n) = avgSurfaceVelocity(index_avgMeridional

       o2x_o(index_o2x_So_ssh, n)  = ssh(i)
       o2x_o(index_o2x_So_dhdx, n) = avgSSHGradient(index_avgZonalSSHGra
       o2x_o(index_o2x_So_dhdy, n) = avgSSHGradient(index_avgMeridionalS

       o2x_o(index_o2x_Faoo_h2otemp, n) = avgTotalFreshWaterTemperatureF

       ! Cryo fields
       if (trim(config_land_ice_flux_mode) == 'active' .or. trim(config_
          o2x_o(index_o2x_Foxo_ismw, n)  = avgLandIceFreshwaterFlux(i)
          o2x_o(index_o2x_Foxo_ismh, n)  = avgLandIceHeatFlux(i)
       endif
       if (config_remove_ais_river_runoff) then
          o2x_o(index_o2x_Foxo_rrofl, n) = avgRemovedRiverRunoffFlux(i)
       endif
       if (config_remove_ais_ice_runoff) then
          o2x_o(index_o2x_Foxo_rrofi, n) = avgRemovedIceRunoffFlux(i)
          o2x_o(index_o2x_Foxo_rrofih, n) = avgRemovedIceRunoffHeatFlux(
       endif

       if ( frazilIceActive ) then
          ! Save accumulatedFrazilIceMass value before it is used and re
          if (saved_frazil_initialized .and. n <= saved_frazil_allocated
             saved_accumulatedFrazilIceMass(n) = accumulatedFrazilIceMas
             saved_accumulatedFrazilIceEnergy(n) = accumulatedFrazilIceE
             saved_accumulatedFrazilIceSalinity(n) = accumulatedFrazilIc
          end if

          ! negative when frazil ice can be melted
          keepFrazil = .true.
          if ( associated(landIceMask) ) then
             if ( landIceMask(i) == 1 ) then
                keepFrazil = .false.
             end if
          end if

          o2x_o(index_o2x_Fioo_q, n)  = 0.0_RKIND
          o2x_o(index_o2x_Fioo_frazilh, n)  = 0.0_RKIND
          if ( keepFrazil) then

             if ( accumulatedFrazilIceMass(i) > 0.0_RKIND ) then

                ! Calculate energy associated with frazil mass transfer 

                seaIceEnergy(i) = accumulatedFrazilIceEnergy(i)
                o2x_o(index_o2x_Fioo_frazilh, n) = seaIceEnergy(i)/ocn_c

                ! Otherwise calculate the melt potential where avgTracer
                ! top layer of the ocean
             else

                surfaceFreezingTemp = ocn_freezing_temperature(salinity=
                   pressure=0.0_RKIND,  inLandIceCavity=.false.)

                seaIceEnergy(i) = min(rho_sw*cp_sw*layerThickness(1, i)*
                              - avgTracersSurfaceValue(index_temperature

                o2x_o(index_o2x_Fioo_q, n)  = seaIceEnergy(i) / ocn_cpl_
             endif

             o2x_o(index_o2x_Fioo_frazilm, n) = accumulatedFrazilIceMass
             o2x_o(index_o2x_Fioo_frazils, n) = accumulatedFrazilIceSali

          else

             o2x_o(index_o2x_Fioo_frazilm, n) = 0.0_RKIND
             o2x_o(index_o2x_Fioo_frazils, n) = 0.0_RKIND
             if (trim(config_land_ice_flux_mode) == 'active' .or. trim(c
                o2x_o(index_o2x_Foxo_q_li, n) = accumulatedFrazilIceEner
                o2x_o(index_o2x_Foxo_frazil_li, n) = accumulatedFrazilIc
             endif

          end if

          ! Reset SeaIce Energy and Accumulated Frazil Ice
          seaIceEnergy(i) = 0.0_RKIND
          accumulatedFrazilIceMass(i) = 0.0_RKIND
          accumulatedFrazilIceEnergy(i) = 0.0_RKIND
          accumulatedFrazilIceSalinity(i) = 0.0_RKIND
          frazilSurfacePressure(i) = 0.0_RKIND
       end if

       ! BGC fields
       if (config_use_ecosysTracers .and. index_o2x_Faoo_fco2_ocn /= 0) 
          ! convert from mmolC/m2/s to kg CO2/m2/s
          o2x_o(index_o2x_Faoo_fco2_ocn, n) = avgCO2_gas_flux(i)*44.e-6_
       endif
       if (config_use_ecosysTracers .and. config_use_ecosysTracers_sea_i
          o2x_o(index_o2x_So_algae1, n) = max(0.0_RKIND,avgOceanSurfaceP
          o2x_o(index_o2x_So_algae2, n) = max(0.0_RKIND,avgOceanSurfaceP
          o2x_o(index_o2x_So_algae3, n) = max(0.0_RKIND,avgOceanSurfaceP
          o2x_o(index_o2x_So_dic1,   n) = max(0.0_RKIND,avgOceanSurfaceD
          o2x_o(index_o2x_So_doc1,   n) = max(0.0_RKIND,avgOceanSurfaceD
          o2x_o(index_o2x_So_doc2,   n) = max(0.0_RKIND,avgOceanSurfaceD
          o2x_o(index_o2x_So_doc3,   n) = max(0.0_RKIND,avgOceanSurfaceD
          o2x_o(index_o2x_So_don1,   n) = 0.0_RKIND
          o2x_o(index_o2x_So_no3,    n) = max(0.0_RKIND,avgOceanSurfaceN
          o2x_o(index_o2x_So_sio3,   n) = max(0.0_RKIND,avgOceanSurfaceS
          o2x_o(index_o2x_So_nh4,    n) = max(0.0_RKIND,avgOceanSurfaceN
          o2x_o(index_o2x_So_docr,   n) = max(0.0_RKIND,avgOceanSurfaceD
          o2x_o(index_o2x_So_fep1,   n) = max(0.0_RKIND,avgOceanSurfaceF
          o2x_o(index_o2x_So_fed1,   n) = max(0.0_RKIND,avgOceanSurfaceF
       endif
       if (config_use_DMSTracers .and. config_use_DMSTracers_sea_ice_cou
          o2x_o(index_o2x_So_dms,  n) = max(0.0_RKIND,avgOceanSurfaceDMS
          o2x_o(index_o2x_So_dmsp, n) = max(0.0_RKIND,avgOceanSurfaceDMS
       endif
       if (config_use_MacroMoleculesTracers .and. config_use_MacroMolecu
          o2x_o(index_o2x_So_doc1, n) = max(0.0_RKIND,avgOceanSurfaceDOC
          o2x_o(index_o2x_So_doc2, n) = max(0.0_RKIND,avgOceanSurfaceDOC
          o2x_o(index_o2x_So_doc3, n) = max(0.0_RKIND,avgOceanSurfaceDOC
          o2x_o(index_o2x_So_don1, n) = 0.0_RKIND
       endif
!      o2x_o(index_o2x_Faoo_fco2_ocn, n) = CO2Flux(i)
!      o2x_o(index_o2x_Faoo_fdms_ocn, n) = DMSFlux(i)
!      o2x_o(index_o2x_Faoo_fco2_ocn, n) = surfaceUpwardCO2Flux(i)

!JW       o2x_o(index_o2x_So_blt, n) = landIceBoundaryLayerTemperature(i
!JW       o2x_o(index_o2x_So_bls, n) = landIceBoundaryLayerSalinity(i)
!JW       o2x_o(index_o2x_So_htv, n) = landIceHeatTransferVelocity(i)
!JW       o2x_o(index_o2x_So_stv, n) = landIceSaltTransferVelocity(i)

!       if ( trim(config_land_ice_flux_mode) .eq. 'active' ) then
!          o2x_o(index_o2x_So_blt, n) = landIceBoundaryLayerTracers(inde
!          o2x_o(index_o2x_So_bls, n) = landIceBoundaryLayerTracers(inde
!          o2x_o(index_o2x_So_htv, n) = landIceTracerTransferVelocities(
!          o2x_o(index_o2x_So_stv, n) = landIceTracerTransferVelocities(
!       endif

       if (trim(config_glc_thermal_forcing_coupling_mode) == '3d') then
          do iLevel = 1, nGlcZLevels
             if (avgThermalForcingAtZLevelsMask(ilevel, i) > 0.9_RKIND) 
                ! Only use this time average if it is available almost a
                ! Otherwise the time average is not representative.
                o2x_o(index_o2x_So_tf3d(iLevel), n) = avgThermalForcingA
                        avgThermalForcingAtZLevelsMask(ilevel, i)
                ! Consider this ocean cell valid (no need to continue ca
                o2x_o(index_o2x_So_tf3d_mask(iLevel), n) = 1.0_RKIND
             else
                ! If we're not using this location, set value and mask t
                o2x_o(index_o2x_So_tf3d(iLevel), n) = 0.0_RKIND
                o2x_o(index_o2x_So_tf3d_mask(iLevel), n) = 0.0_RKIND
             endif
          enddo
       endif


       !Fyke: test
       !write(stderrUnit,*) 'n=',n
       !write(stderrUnit,*) 'o2x_o(index_o2x_So_blt, n)=',o2x_o(index_o2
       !write(stderrUnit,*) 'o2x_o(index_o2x_So_bls, n)=',o2x_o(index_o2
       !write(stderrUnit,*) 'o2x_o(index_o2x_So_htv, n)=',o2x_o(index_o2
       !write(stderrUnit,*) 'o2x_o(index_o2x_So_stv, n)=',o2x_o(index_o2
       !o2x_o(index_o2x_So_blt, n) = 0._r8
       !o2x_o(index_o2x_So_bls, n) = 34.5_r8
       !o2x_o(index_o2x_So_htv, n) = 1.e-4_r8
       !o2x_o(index_o2x_So_stv, n) = 3.e-6_r8

     end do

     block_ptr => block_ptr % next
   end do

   errorCode = 0

!-----------------------------------------------------------------------
!EOC

 end subroutine ocn_export_mct!}}}

 subroutine check_clocks_sync(MPASclock, Eclock, err)
    type (MPAS_Clock_type), intent(in) :: MPASclock
    type(ESMF_Clock), intent(in)       :: EClock
    integer, intent(out)               :: err
    ! local variables
    type (MPAS_Time_Type) :: currTime
    integer :: iyear, imonth, iday, ihour, iminute, isecond
    integer :: ymd, tod
    integer :: curr_ymd, curr_tod
    integer :: err_tmp

    err = 0

    ! Check if clocks are in sync
    currTime = mpas_get_clock_time(MPASclock, MPAS_NOW, err_tmp)
    err = ior(err,err_tmp)
    call mpas_get_time(curr_time=currTime, YYYY=iyear, MM=imonth, DD=ida
    err = ior(err,err_tmp)
    ymd = iyear * 10000 + imonth * 100 + iday
    tod = ihour * 3600 + iminute * 60 + isecond

    call seq_timemgr_EClockGetData(EClock, curr_ymd=curr_ymd, curr_tod=c

    if (.not. seq_timemgr_EClockDateInSync( EClock, ymd, tod)) then
       call mpas_log_write('MPAS ymd=$i  MPAS tod=$i', MPAS_LOG_ERR, int
       call mpas_log_write('sync ymd=$i  sync tod=$i', MPAS_LOG_ERR, int
       call mpas_log_write('Internal mpas clock not in sync with sync cl
       call mpas_log_write("Internal MPAS clock not in sync with E3SM sy
    end if

 end subroutine check_clocks_sync

 subroutine convert_seconds_to_timestamp(seconds, timeStamp)!{{{
   integer, intent(in) :: seconds
   character (len=StrKIND), intent(out) :: timeStamp
   real (kind=RKIND) :: secondsPerHour, secondsPerMinute, remaining
   integer :: minutes, hours, secondsLeft

   secondsPerHour = 3600
   secondsPerMinute = 60

   if(seconds < 0 .or. seconds > 86400) then
     secondsLeft = 00
     minutes = 00
     hours = 00
   else
     hours = int(seconds/secondsPerHour)
     remaining = seconds - real(hours) * secondsPerHour

     minutes = int(remaining/secondsPerMinute)
     remaining = remaining - real(minutes) * secondsPerMinute

     secondsLeft = int(remaining)
   end if

   write(timeStamp,"(a,i2.2,a,i2.2,a,i2.2)") "00_",hours,":",minutes,":"
   timeStamp = trim(timeStamp)

 end subroutine convert_seconds_to_timestamp!}}}

   subroutine add_stream_attributes(domain)!{{{

      type (domain_type), intent(inout) :: domain

      type (MPAS_Pool_iterator_type) :: itr
      integer, pointer :: intAtt
      logical, pointer :: logAtt
      character (len=StrKIND), pointer :: charAtt
      real (kind=RKIND), pointer :: realAtt
      character (len=StrKIND) :: histAtt
      character (len=StrKIND) :: caseid, model_version, hostname, userna
                                 timeString
      character (len=8) :: curdate, curtime

      integer :: local_ierr

      if (domain % dminfo % nProcs < 10) then
          write(histAtt, '(A,I1,A,A,A)') 'mpirun -n ', domain % dminfo %
      else if (domain % dminfo % nProcs < 100) then
          write(histAtt, '(A,I2,A,A,A)') 'mpirun -n ', domain % dminfo %
      else if (domain % dminfo % nProcs < 1000) then
          write(histAtt, '(A,I3,A,A,A)') 'mpirun -n ', domain % dminfo %
      else if (domain % dminfo % nProcs < 10000) then
          write(histAtt, '(A,I4,A,A,A)') 'mpirun -n ', domain % dminfo %
      else if (domain % dminfo % nProcs < 100000) then
          write(histAtt, '(A,I5,A,A,A)') 'mpirun -n ', domain % dminfo %
      else
          write(histAtt, '(A,I6,A,A,A)') 'mpirun -n ', domain % dminfo %
      end if

      call seq_infodata_GetData(infodata,case_name=caseid, &
                                model_version=model_version, &
                                username=username, &
                                hostname=hostname)

      !Add E3SM run specific variables to MPAS output files
      call MPAS_stream_mgr_add_att(domain % streamManager, 'title', 'MPA
      call MPAS_stream_mgr_add_att(domain % streamManager, 'source', 'MP
      call MPAS_stream_mgr_add_att(domain % streamManager, 'source_id', 
      call MPAS_stream_mgr_add_att(domain % streamManager, 'product', 'm
      call MPAS_stream_mgr_add_att(domain % streamManager, 'realm', 'oce
      call MPAS_stream_mgr_add_att(domain % streamManager, 'case', trim(
      call MPAS_stream_mgr_add_att(domain % streamManager, 'username', t
      call MPAS_stream_mgr_add_att(domain % streamManager, 'hostname', t
      call MPAS_stream_mgr_add_att(domain % streamManager, 'git_version'
      call datetime(curdate, curtime)
      timeString = 'created on ' // curdate // ' ' // curtime
      call MPAS_stream_mgr_add_att(domain % streamManager, 'history', tr
      call MPAS_stream_mgr_add_att(domain % streamManager, 'Conventions'
      call MPAS_stream_mgr_add_att(domain % streamManager, 'institution_
      call MPAS_stream_mgr_add_att(domain % streamManager, 'institution'
          'LLNL (Lawrence Livermore National Laboratory); &
          &ANL (Argonne National Laboratory); &
          &BNL (Brookhaven National Laboratory); &
          &LANL (Los Alamos National Laboratory); &
          &LBNL (Lawrence Berkeley National Laboratory); &
          &ORNL (Oak Ridge National Laboratory); &
          &PNNL (Pacific Northwest National Laboratory); &
          &SNL (Sandia National Laboratories). &
          &Mailing address: LLNL Climate Program, c/o Peter M. Caldwell,
          &Principal Investigator, L-103, 7000 East Avenue, Livermore, C
      call MPAS_stream_mgr_add_att(domain % streamManager, 'contact', &
          'e3sm-data-support@llnl.gov')
      call MPAS_stream_mgr_add_att(domain % streamManager, 'license', &
          'http://spdx.org/licenses/CC-BY-4.0 (CC-BY-4.0)')

      call MPAS_stream_mgr_add_att(domain % streamManager, 'on_a_sphere'
      call MPAS_stream_mgr_add_att(domain % streamManager, 'sphere_radiu
      call MPAS_stream_mgr_add_att(domain % streamManager, 'model_name',
      call MPAS_stream_mgr_add_att(domain % streamManager, 'core_name', 
      ! DWJ 10/01/2014: Eventually add the real history attribute, for n
      ! add a shortened version.
      call MPAS_stream_mgr_add_att(domain % streamManager, 'parent_id', 
      call MPAS_stream_mgr_add_att(domain % streamManager, 'mesh_spec', 

      call mpas_pool_begin_iteration(domain % configs)

      do while (mpas_pool_get_next_member(domain % configs, itr))

         if ( itr % memberType == MPAS_POOL_CONFIG) then

            if ( itr % dataType == MPAS_POOL_REAL ) then
               call mpas_pool_get_config(domain % configs, itr % memberN
               call MPAS_stream_mgr_add_att(domain % streamManager, itr 
            else if ( itr % dataType == MPAS_POOL_INTEGER ) then
               call mpas_pool_get_config(domain % configs, itr % memberN
               call MPAS_stream_mgr_add_att(domain % streamManager, itr 
            else if ( itr % dataType == MPAS_POOL_CHARACTER ) then
               call mpas_pool_get_config(domain % configs, itr % memberN
               call MPAS_stream_mgr_add_att(domain % streamManager, itr 
            else if ( itr % dataType == MPAS_POOL_LOGICAL ) then
               call mpas_pool_get_config(domain % configs, itr % memberN
               if (logAtt) then
                  call MPAS_stream_mgr_add_att(domain % streamManager, i
               else
                  call MPAS_stream_mgr_add_att(domain % streamManager, i
               end if
            end if

          end if
      end do

   end subroutine add_stream_attributes!}}}

   subroutine datetime(cdate, ctime)!{{{

      implicit none

      character, intent(out) :: cdate*8, ctime*8

      integer, dimension(8) :: values
      character :: date*8, time*10, zone*5

      call date_and_time (date, time, zone, values)
      cdate(1:2) = date(5:6)
      cdate(3:3) = '/'
      cdate(4:5) = date(7:8)
      cdate(6:6) = '/'
      cdate(7:8) = date(3:4)
      ctime(1:2) = time(1:2)
      ctime(3:3) = ':'
      ctime(4:5) = time(3:4)
      ctime(6:6) = ':'
      ctime(7:8) = time(5:6)

   end subroutine datetime!}}}


   subroutine init_glc_z_levels(domain, err)
      use glc_zocnclass_mod

      implicit none
      type (domain_type), pointer, intent(inout) :: domain
      integer, intent(out) :: err

      ! local vars
      type (block_type), pointer :: block_ptr
      type (mpas_pool_type), pointer :: forcingPool
      integer, pointer :: nGlcZLevels
      real (kind=RKIND), dimension(:), pointer :: glcZLevels
      integer :: cpl_num_zocn, iLev

      err = 0

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forc
         call mpas_pool_get_dimension(forcingPool, 'nGlcZLevels', nGlcZL
         if (nGlcZLevels > 0) then
            call mpas_pool_get_array(forcingPool, 'glcZLevels', glcZLeve

            cpl_num_zocn = glc_get_num_zocn_classes()

            ! check that the num z-levels in the coupler matches what MA
            if (nGlcZLevels /= cpl_num_zocn) then
               call mpas_log_write("nGlcZLevels=$i does not match glc_ge
                                   MPAS_LOG_ERR, intArgs=(/nGlcZLevels, 
               err = ior(err, 1)
            endif

            glcZLevels = glc_get_zlevels()

            call mpas_log_write("Using $i levels for glcZLevels", intArg
            do iLev = 1, nGlcZLevels
               call mpas_log_write("-- z-level $i: $r", intArgs=(/iLev/)
                    realArgs=(/glcZLevels(iLev)/))
            enddo
         endif

         block_ptr => block_ptr % next
      end do
   end subroutine init_glc_z_levels

end module ocn_comp_mct

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
