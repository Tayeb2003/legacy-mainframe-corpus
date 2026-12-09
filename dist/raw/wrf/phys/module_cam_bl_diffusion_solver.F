#define WRF_PORT
#define MODAL_AERO
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov
  module diffusion_solver

  !---------------------------------------------------------------------
  ! Module to solve vertical diffusion equations using a tri-diagonal so
  ! The module will also apply countergradient fluxes, and apply molecul
  ! diffusion for constituents.                                         
  !                                                                     
  ! Public interfaces :                                                 
  !    init_vdiff       initializes time independent coefficients       
  !    compute_vdiff    solves diffusion equations                      
  !    vd_lu_solve      tridiagonal solver also used by gwd (should be p
  !    vd_lu_decomp     tridiagonal solver also used by gwd (should be p
  !    vdiff_selector   type for storing fields selected to be diffused 
  !    vdiff_select     selects fields to be diffused                   
  !    operator(.not.)  extends .not. to operate on type vdiff_selector 
  !    any              provides functionality of intrinsic any for type
  !                                                                     
  !------------------------------------ Code History -------------------
  ! Initial subroutines :  B. Boville and others, 1991-2004             
  ! Modularization      :  J. McCaa, September 2004                     
  ! Most Recent Code    :  Sungsu Park, Aug. 2006, Dec. 2008, Jan. 2010.
  !---------------------------------------------------------------------
#ifndef WRF_PORT
  use cam_logfile,   only : iulog
#else
  use module_cam_support,   only : iulog
#endif

  implicit none
  private       
  save

  integer, parameter :: r8 = selected_real_kind(12)      ! 8 byte real

  ! ----------------- !
  ! Public interfaces !
  ! ----------------- !

  public init_vdiff                                      ! Initializatio
  public compute_vdiff                                   ! Full routine
  public vd_lu_solve                                     ! Tridiagonal s
  public vd_lu_decomp                                    ! Tridiagonal s
  public vdiff_selector                                  ! Type for stor
  public vdiff_select                                    ! Selects field
  public operator(.not.)                                 ! Extends .not.
  public any                                             ! Provides func

  integer, public   :: nbot_molec                        ! Bottom level 
 
  ! Below stores logical array of fields to be diffused

  type vdiff_selector 
       private
       logical, pointer, dimension(:) :: fields
  end type vdiff_selector

  ! Below extends .not. to operate on type vdiff_selector

  interface operator(.not.)
       module procedure not
  end interface

  ! Below provides functionality of intrinsic any for type vdiff_selecto

  interface any                           
       module procedure my_any
  end interface

  ! ------------ !
  ! Private data !
  ! ------------ !

  real(r8), private   :: cpair                           ! Specific heat
  real(r8), private   :: gravit                          ! Acceleration 
  real(r8), private   :: rair                            ! Gas constant 
  real(r8), private   :: zvir                            ! rh2o/rair - 1
  real(r8), private   :: latvap                          ! Latent heat o
  real(r8), private   :: karman                          ! von Karman co

  ! Parameters used for Turbulent Mountain Stress

  real(r8), parameter :: z0fac   = 0.025_r8              ! Factor determ
  real(r8), parameter :: z0max   = 100._r8               ! Max value of 
  real(r8), parameter :: horomin = 10._r8                ! Min value of 
  real(r8), parameter :: dv2min  = 0.01_r8               ! Minimum shear
  real(r8), private   :: oroconst                        ! Converts from

  contains

  ! ====================================================================
  !                                                                     
  ! ====================================================================

  subroutine init_vdiff( kind, ncnst, rair_in, gravit_in, fieldlist_wet,

    integer,              intent(in)  :: kind            ! Kind used for
    integer,              intent(in)  :: ncnst           ! Number of con
    real(r8),             intent(in)  :: rair_in         ! Input gas con
    real(r8),             intent(in)  :: gravit_in       ! Input graviti
    type(vdiff_selector), intent(out) :: fieldlist_wet   ! List of field
    type(vdiff_selector), intent(out) :: fieldlist_dry   ! List of field
    character(128),       intent(out) :: errstring       ! Output status
    
    errstring = ''
    if( kind .ne. r8 ) then
        write(iulog,*) 'KIND of reals passed to init_vdiff -- exiting.'
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif        
        errstring = 'init_vdiff'
        return
    endif

    rair   = rair_in     
    gravit = gravit_in 

    allocate( fieldlist_wet%fields( 3 + ncnst ) )
    fieldlist_wet%fields(:) = .false.

    allocate( fieldlist_dry%fields( 3 + ncnst ) )
    fieldlist_dry%fields(:) = .false.

  end subroutine init_vdiff

  ! ====================================================================
  !                                                                     
  ! ====================================================================

  subroutine compute_vdiff( lchnk           ,                           
                            pcols           , pver               , ncnst
                            pint            , rpdel              , t    
                            tauy            , shflx              , cflx 
                            kvh             , kvm                , kvq  
                            zi              , ksrftms            , qminc
                            u               , v                  , q    
                            tautmsx         , tautmsy            , dtk  
                            tauresx         , tauresy            , itaur
                            do_molec_diff   , compute_molec_diff , vd_lu

    !-------------------------------------------------------------------
    ! Driver routine to compute vertical diffusion of momentum, moisture
    ! constituents and dry static energy. The new temperature is compute
    ! the diffused dry static energy.                                   
    ! Turbulent diffusivities and boundary layer nonlocal transport term
    ! obtained from the turbulence module.                              
    !-------------------------------------------------------------------
#ifndef WRF_PORT 
    use phys_debug_util,    only : phys_debug_col
    use time_manager,       only : is_first_step, get_nstep
    use phys_control,       only : phys_getopts
#endif
  
  ! Modification : Ideally, we should diffuse 'liquid-ice static energy'
  !                Also, vertical diffusion of cloud droplet number conc
  !                concentration should be done very carefully in the fu

    ! --------------- !
    ! Input Arguments !
    ! --------------- !

    integer,  intent(in)    :: lchnk                   
    integer,  intent(in)    :: pcols
    integer,  intent(in)    :: pver
    integer,  intent(in)    :: ncnst
    integer,  intent(in)    :: ncol                      ! Number of atm
    integer,  intent(in)    :: ntop                      ! Top    interf
    integer,  intent(in)    :: nbot                      ! Bottom interf
    integer,  intent(in)    :: itaures                   ! Indicator det

    real(r8), intent(in)    :: pmid(pcols,pver)          ! Mid-point pre
    real(r8), intent(in)    :: pint(pcols,pver+1)        ! Interface pre
    real(r8), intent(in)    :: rpdel(pcols,pver)         ! 1./pdel
    real(r8), intent(in)    :: t(pcols,pver)             ! Temperature [
    real(r8), intent(in)    :: ztodt                     ! 2 delta-t [ s
    real(r8), intent(in)    :: taux(pcols)               ! Surface zonal
    real(r8), intent(in)    :: tauy(pcols)               ! Surface merid
    real(r8), intent(in)    :: shflx(pcols)              ! Surface sensi
    real(r8), intent(in)    :: cflx(pcols,ncnst)         ! Surface const
    real(r8), intent(in)    :: zi(pcols,pver+1)          ! Interface hei
    real(r8), intent(in)    :: ksrftms(pcols)            ! Surface drag 
    real(r8), intent(in)    :: qmincg(ncnst)             ! Minimum const

    logical,  intent(in)         :: do_molec_diff        ! Flag indicati
    integer,  external, optional :: compute_molec_diff   ! Constituent-i
    integer,  external, optional :: vd_lu_qdecomp        ! Constituent-d
    type(vdiff_selector), intent(in) :: fieldlist        ! Array of flag

    ! ---------------------- !
    ! Input-Output Arguments !
    ! ---------------------- !

    real(r8), intent(inout) :: kvh(pcols,pver+1)         ! Eddy diffusiv
    real(r8), intent(inout) :: kvm(pcols,pver+1)         ! Eddy viscosit
    real(r8), intent(inout) :: kvq(pcols,pver+1)         ! Eddy diffusiv
    real(r8), intent(inout) :: cgs(pcols,pver+1)         ! Counter-gradi
    real(r8), intent(inout) :: cgh(pcols,pver+1)         ! Counter-gradi

    real(r8), intent(inout) :: u(pcols,pver)             ! U wind. This 
    real(r8), intent(inout) :: v(pcols,pver)             ! V wind. This 
    real(r8), intent(inout) :: q(pcols,pver,ncnst)       ! Moisture and 
    real(r8), intent(inout) :: dse(pcols,pver)           ! Dry static en

    real(r8), intent(inout) :: tauresx(pcols)            ! Input  : Rese
    real(r8), intent(inout) :: tauresy(pcols)            ! Output : Rese

    ! ---------------- !
    ! Output Arguments !
    ! ---------------- !

    real(r8), intent(out)   :: dtk(pcols,pver)           ! T tendency fr
    real(r8), intent(out)   :: tautmsx(pcols)            ! Implicit zona
    real(r8), intent(out)   :: tautmsy(pcols)            ! Implicit meri
    real(r8), intent(out)   :: topflx(pcols)             ! Molecular hea
    character(128), intent(out) :: errstring             ! Output status

    ! --------------- !
    ! Local Variables ! 
    ! --------------- !

    integer  :: i, k, m, icol                            ! Longitude, le
    integer  :: status                                   ! Status indica
    integer  :: ntop_molec                               ! Top level whe
    logical  :: lqtst(pcols)                             ! Adjust vertic
    logical  :: need_decomp                              ! Whether to co
    logical  :: cnst_fixed_ubc(ncnst)                    ! Whether upper
    logical  :: do_iss                                   ! Use implicit 

    real(r8) :: tmpm(pcols,pver)                         ! Potential tem
    real(r8) :: ca(pcols,pver)                           ! - Upper diag 
    real(r8) :: cc(pcols,pver)                           ! - Lower diag 
    real(r8) :: dnom(pcols,pver)                         ! 1./(1. + ca(k

    real(r8) :: tmp1(pcols)                              ! Temporary sto
    real(r8) :: tmpi1(pcols,pver+1)                      ! Interface KE 
    real(r8) :: tint(pcols,pver+1)                       ! Interface tem
    real(r8) :: rhoi(pcols,pver+1)                       ! rho at interf
    real(r8) :: tmpi2(pcols,pver+1)                      ! dt*(g*rho)**2
    real(r8) :: rrho(pcols)                              ! 1./bottom lev

    real(r8) :: zero(pcols)                              ! Zero array fo
    real(r8) :: tautotx(pcols)                           ! Total surface
    real(r8) :: tautoty(pcols)                           ! Total surface

    real(r8) :: dinp_u(pcols,pver+1)                     ! Vertical diff
    real(r8) :: dinp_v(pcols,pver+1)                     ! Vertical diff
    real(r8) :: dout_u                                   ! Vertical diff
    real(r8) :: dout_v                                   ! Vertical diff
    real(r8) :: dse_top(pcols)                           ! dse on top bo
    real(r8) :: cc_top(pcols)                            ! Lower diagona
    real(r8) :: cd_top(pcols)                            ! 
    real(r8) :: rghd(pcols,pver+1)                       ! (1/H_i - 1/H)

    real(r8) :: qtm(pcols,pver)                          ! Temporary cop
    real(r8) :: kq_scal(pcols,pver+1)                    ! kq_fac*sqrt(T
    real(r8) :: mw_fac(ncnst)                            ! sqrt(1/M_q + 
    real(r8) :: cnst_mw(ncnst)                           ! Molecular wei
    real(r8) :: ubc_mmr(pcols,ncnst)                     ! Upper boundar
    real(r8) :: ubc_t(pcols)                             ! Upper boundar

    real(r8) :: ws(pcols)                                ! Lowest-level 
    real(r8) :: tau(pcols)                               ! Turbulent sur
    real(r8) :: ksrfturb(pcols)                          ! Surface drag 
    real(r8) :: ksrf(pcols)                              ! Surface drag 
    real(r8) :: usum_in(pcols)                           ! Vertical inte
    real(r8) :: vsum_in(pcols)                           ! Vertical inte
    real(r8) :: usum_mid(pcols)                          ! Vertical inte
    real(r8) :: vsum_mid(pcols)                          ! Vertical inte
    real(r8) :: usum_out(pcols)                          ! Vertical inte
    real(r8) :: vsum_out(pcols)                          ! Vertical inte
    real(r8) :: tauimpx(pcols)                           ! Actual net st
    real(r8) :: tauimpy(pcols)                           ! Actual net st
    real(r8) :: wsmin                                    ! Minimum sfc w
    real(r8) :: ksrfmin                                  ! Minimum surfa
    real(r8) :: timeres                                  ! Relaxation ti
    real(r8) :: ramda                                    ! dt/timeres [ 
    real(r8) :: psum
    real(r8) :: u_in, u_res, tauresx_in
    real(r8) :: v_in, v_res, tauresy_in  

    ! ------------------------------------------------ !
    ! Parameters for implicit surface stress treatment !
    ! ------------------------------------------------ !

    wsmin    = 1._r8                                     ! Minimum wind 
    ksrfmin  = 1.e-4_r8                                  ! Minimum surfa
    timeres  = 7200._r8                                  ! Relaxation ti
#ifndef WRF_PORT 
    call phys_getopts( do_iss_out = do_iss )
#else
    do_iss = .true. !hardwired to true
#endif

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    errstring = ''
    if( ( diffuse(fieldlist,'u') .or. diffuse(fieldlist,'v') ) .and. .no
          errstring = 'diffusion_solver.compute_vdiff: must diffuse s if
          return
    end if
    zero(:) = 0._r8

    ! Compute 'rho' and 'dt*(g*rho)^2/dp' at interfaces

    tint(:ncol,1) = t(:ncol,1)
    rhoi(:ncol,1) = pint(:ncol,1) / (rair*tint(:ncol,1))
    do k = 2, pver
       do i = 1, ncol
          tint(i,k)  = 0.5_r8 * ( t(i,k) + t(i,k-1) )
          rhoi(i,k)  = pint(i,k) / (rair*tint(i,k))
          tmpi2(i,k) = ztodt * ( gravit*rhoi(i,k) )**2 / ( pmid(i,k) - p
       end do
    end do
    tint(:ncol,pver+1) = t(:ncol,pver)
    rhoi(:ncol,pver+1) = pint(:ncol,pver+1) / ( rair*tint(:ncol,pver+1) 

    rrho(:ncol) = rair  * t(:ncol,pver) / pmid(:ncol,pver)
    tmp1(:ncol) = ztodt * gravit * rpdel(:ncol,pver)

    !--------------------------------------- !
    ! Computation of Molecular Diffusivities !
    !--------------------------------------- !

  ! Modification : Why 'kvq' is not changed by molecular diffusion ? 

    if( do_molec_diff ) then

        if( (.not.present(compute_molec_diff)) .or. (.not.present(vd_lu_
              errstring = 'compute_vdiff: do_molec_diff true but compute
              return
        endif

      ! The next subroutine 'compute_molec_diff' :
      !     Modifies : kvh, kvm, tint, rhoi, and tmpi2
      !     Returns  : kq_scal, ubc_t, ubc_mmr, dse_top, cc_top, cd_top,
      !                cnst_fixed_ubc , mw_fac , ntop_molec 

        status = compute_molec_diff( lchnk          ,                   
                                     pcols          , pver    , ncnst   
                                     zi             , ztodt   , kvh     
                                     kq_scal        , ubc_t   , ubc_mmr 
                                     cnst_fixed_ubc , mw_fac  , ntop_mol

    else

        kq_scal(:,:) = 0._r8
        cd_top(:)    = 0._r8
        cc_top(:)    = 0._r8

    endif

    !---------------------------- !
    ! Diffuse Horizontal Momentum !
    !---------------------------- !

    if( diffuse(fieldlist,'u') .or. diffuse(fieldlist,'v') ) then

        ! Compute the vertical upward differences of the input u,v for K
        ! at each interface.
        ! Velocity = 0 at surface, so difference at the bottom interface
        ! These 'dinp_u, dinp_v' are computed using the non-diffused inp

        do i = 1, ncol
           dinp_u(i,1) = 0._r8
           dinp_v(i,1) = 0._r8
           dinp_u(i,pver+1) = -u(i,pver)
           dinp_v(i,pver+1) = -v(i,pver)
        end do
        do k = 2, pver
           do i = 1, ncol
              dinp_u(i,k) = u(i,k) - u(i,k-1)
              dinp_v(i,k) = v(i,k) - v(i,k-1)
           end do
        end do

       ! -------------------------------------------------------------- 
       ! Do 'Implicit Surface Stress' treatment for numerical stability 
       ! in the lowest model layer.                                     
       ! -------------------------------------------------------------- 

       if( do_iss ) then

         ! Compute surface drag coefficient for implicit diffusion 
         ! including turbulent turbulent mountain stress. 

           do i = 1, ncol
              ws(i)       = max( sqrt( u(i,pver)**2._r8 + v(i,pver)**2._
              tau(i)      = sqrt( taux(i)**2._r8 + tauy(i)**2._r8 )
              ksrfturb(i) = max( tau(i) / ws(i), ksrfmin )
           end do              
           ksrf(:ncol) = ksrfturb(:ncol) + ksrftms(:ncol)  ! Do all surf

         ! Vertical integration of input momentum. 
         ! This is total horizontal momentum per unit area [ kg*m/s/m2 ]
         ! Note (u,v) are the raw input to the PBL scheme, not the
         ! provisionally-marched ones within the iteration loop of the P

           do i = 1, ncol
              usum_in(i) = 0._r8
              vsum_in(i) = 0._r8
              do k = 1, pver
                 usum_in(i) = usum_in(i) + (1._r8/gravit)*u(i,k)/rpdel(i
                 vsum_in(i) = vsum_in(i) + (1._r8/gravit)*v(i,k)/rpdel(i
              end do
           end do              

         ! Add residual stress of previous time step explicitly into the
         ! model layer with a relaxation time scale of 'timeres'.

           ramda         = ztodt / timeres
           u(:ncol,pver) = u(:ncol,pver) + tmp1(:ncol)*tauresx(:ncol)*ra
           v(:ncol,pver) = v(:ncol,pver) + tmp1(:ncol)*tauresy(:ncol)*ra

         ! Vertical integration of momentum after adding explicit residu
         ! into the lowest model layer.

           do i = 1, ncol
              usum_mid(i) = 0._r8
              vsum_mid(i) = 0._r8
              do k = 1, pver
                 usum_mid(i) = usum_mid(i) + (1._r8/gravit)*u(i,k)/rpdel
                 vsum_mid(i) = vsum_mid(i) + (1._r8/gravit)*v(i,k)/rpdel
              end do
           end do              

         ! Debug 
         ! icol = phys_debug_col(lchnk) 
         ! if ( icol > 0 .and. get_nstep() .ge. 1 ) then
         !      tauresx_in = tauresx(icol)
         !      tauresy_in = tauresy(icol)
         !      u_in  = u(icol,pver) - tmp1(icol) * tauresx(icol) * ramd
         !      v_in  = v(icol,pver) - tmp1(icol) * tauresy(icol) * ramd
         !      u_res = u(icol,pver)
         !      v_res = v(icol,pver)
         ! endif
         ! Debug

       else

         ! In this case, do 'turbulent mountain stress' implicitly, 
         ! but do 'normal turbulent stress' explicitly.
         ! In this case, there is no 'redisual stress' as long as 'tms' 
         ! treated in a fully implicit wway, which is true.

         ! 1. Do 'tms' implicitly

           ksrf(:ncol) = ksrftms(:ncol) 

         ! 2. Do 'normal stress' explicitly

           u(:ncol,pver) = u(:ncol,pver) + tmp1(:ncol)*taux(:ncol)
           v(:ncol,pver) = v(:ncol,pver) + tmp1(:ncol)*tauy(:ncol)

       end if  ! End of 'do iss' ( implicit surface stress )

       ! ---------------------------------------------------------------
       ! Diffuse horizontal momentum implicitly using tri-diagnonal matr
       ! The 'u,v' are input-output: the output 'u,v' are implicitly dif
       !    For implicit 'normal' stress : ksrf = ksrftms + ksrfturb,   
       !                                   u(pver) : explicitly include 
       !    For explicit 'normal' stress : ksrf = ksrftms               
       !                                   u(pver) : explicitly include 
       ! Note that in all the two cases above, 'tms' is fully implicitly
       ! ---------------------------------------------------------------

       call vd_lu_decomp( pcols , pver , ncol  ,                        
                          ksrf  , kvm  , tmpi2 , rpdel , ztodt , zero , 
                          ca    , cc   , dnom  , tmpm  , ntop  , nbot )

       call vd_lu_solve(  pcols , pver , ncol  ,                        
                          u     , ca   , tmpm  , dnom  , ntop  , nbot , 

       call vd_lu_solve(  pcols , pver , ncol  ,                        
                          v     , ca   , tmpm  , dnom  , ntop  , nbot , 

       ! ---------------------------------------------------------------
       ! Calculate 'total' ( tautotx ) and 'tms' ( tautmsx ) stresses th
       ! have been actually added into the atmosphere at the current tim
       ! Also, update residual stress, if required.                     
       ! ---------------------------------------------------------------

       do i = 1, ncol

          ! Compute the implicit 'tms' using the updated winds.
          ! Below 'tautmsx(i),tautmsy(i)' are pure implicit mountain str
          ! that has been actually added into the atmosphere both for ex
          ! and implicit approach. 

          tautmsx(i) = -ksrftms(i)*u(i,pver)
          tautmsy(i) = -ksrftms(i)*v(i,pver)

          if( do_iss ) then

            ! Compute vertical integration of final horizontal momentum

              usum_out(i) = 0._r8
              vsum_out(i) = 0._r8
              do k = 1, pver
                 usum_out(i) = usum_out(i) + (1._r8/gravit)*u(i,k)/rpdel
                 vsum_out(i) = vsum_out(i) + (1._r8/gravit)*v(i,k)/rpdel
              end do

            ! Compute net stress added into the atmosphere at the curren
            ! Note that the difference between 'usum_in' and 'usum_out' 
            ! by 'explicit residual stress + implicit total stress' for 
            ! by 'explicit normal   stress + implicit tms   stress' for 
            ! Here, 'tautotx(i)' is net stress added into the air at the

              tauimpx(i) = ( usum_out(i) - usum_in(i) ) / ztodt
              tauimpy(i) = ( vsum_out(i) - vsum_in(i) ) / ztodt

              tautotx(i) = tauimpx(i) 
              tautoty(i) = tauimpy(i) 

            ! Compute redisual stress and update if required.
            ! Note that the total stress we should have added at the cur
            ! the sum of 'taux(i) - ksrftms(i)*u(i,pver) + tauresx(i)'.

              if( itaures .eq. 1 ) then
                  tauresx(i) = taux(i) + tautmsx(i) + tauresx(i) - tauim
                  tauresy(i) = tauy(i) + tautmsy(i) + tauresy(i) - tauim
              endif

          else

              tautotx(i) = tautmsx(i) + taux(i)
              tautoty(i) = tautmsy(i) + tauy(i)
              tauresx(i) = 0._r8
              tauresy(i) = 0._r8

          end if  ! End of 'do_iss' routine

       end do ! End of 'do i = 1, ncol' routine

     ! Debug 
     ! icol = phys_debug_col(lchnk) 
     ! if ( icol > 0 .and. get_nstep() .ge. 1 ) then
     !      write(iulog,*)
     !      write(iulog,*)  'diffusion_solver debug'  
     !      write(iulog,*)
     !      write(iulog,*)  'u_in, u_res, u_out'
     !      write(iulog,*)   u_in, u_res, u(icol,pver)
     !      write(iulog,*)  'tauresx_in, tautmsx, tauimpx(actual), tauim
     !      write(iulog,*)   tauresx_in, tautmsx(icol), tauimpx(icol), -
     !      write(iulog,*)
     !      write(iulog,*)  'v_in, v_res, v_out'
     !      write(iulog,*)   v_in, v_res, v(icol,pver)
     !      write(iulog,*)  'tauresy_in, tautmsy, tauimpy(actual), tauim
     !      write(iulog,*)   tauresy_in, tautmsy(icol), tauimpy(icol), -
     !      write(iulog,*)
     !      write(iulog,*)  'itaures, ksrf, ksrfturb, ksrftms'
     !      write(iulog,*)   itaures, ksrf(icol), ksrfturb(icol), ksrftm
     !      write(iulog,*) 
     ! endif
     ! Debug

       ! ------------------------------------ !
       ! Calculate kinetic energy dissipation !
       ! ------------------------------------ !       

     ! Modification : In future, this should be set exactly same as 
     !                the ones in the convection schemes 

       ! 1. Compute dissipation term at interfaces
       !    Note that 'u,v' are already diffused wind, and 'tautotx,taut
       !    implicit stress that has been actually added. On the other h
       !    'dinp_u, dinp_v' were computed using non-diffused input wind

     ! Modification : I should check whether non-consistency between 'u'
     !                is correctly intended approach. I think so.

       k = pver + 1
       do i = 1, ncol
          tmpi1(i,1) = 0._r8
          tmpi1(i,k) = 0.5_r8 * ztodt * gravit * &
                       ( (-u(i,k-1) + dinp_u(i,k))*tautotx(i) + (-v(i,k-
       end do

       do k = 2, pver
          do i = 1, ncol
             dout_u = u(i,k) - u(i,k-1)
             dout_v = v(i,k) - v(i,k-1)
             tmpi1(i,k) = 0.25_r8 * tmpi2(i,k) * kvm(i,k) * &
                          ( dout_u**2 + dout_v**2 + dout_u*dinp_u(i,k) +
          end do
       end do

       ! 2. Compute dissipation term at midpoints, add to dry static ene

       do k = 1, pver
          do i = 1, ncol
             dtk(i,k) = ( tmpi1(i,k+1) + tmpi1(i,k) ) * rpdel(i,k)
             dse(i,k) = dse(i,k) + dtk(i,k)
          end do
       end do

    end if ! End of diffuse horizontal momentum, diffuse(fieldlist,'u') 

    !-------------------------- !
    ! Diffuse Dry Static Energy !
    !-------------------------- !

  ! Modification : In future, we should diffuse the fully conservative 
  !                moist static energy,not the dry static energy.

    if( diffuse(fieldlist,'s') ) then

      ! Add counter-gradient to input static energy profiles

        do k = 1, pver
           dse(:ncol,k) = dse(:ncol,k) + ztodt * rpdel(:ncol,k) * gravit
                                       ( rhoi(:ncol,k+1) * kvh(:ncol,k+1
                                       - rhoi(:ncol,k  ) * kvh(:ncol,k  
       end do

     ! Add the explicit surface fluxes to the lowest layer

       dse(:ncol,pver) = dse(:ncol,pver) + tmp1(:ncol) * shflx(:ncol)

     ! Diffuse dry static energy

       call vd_lu_decomp( pcols , pver , ncol  ,                        
                          zero  , kvh  , tmpi2 , rpdel , ztodt , cc_top,
                          ca    , cc   , dnom  , tmpm  , ntop  , nbot   

       call vd_lu_solve(  pcols , pver , ncol  ,                        
                          dse   , ca   , tmpm  , dnom  , ntop  , nbot  ,

     ! Calculate flux at top interface
     
     ! Modification : Why molecular diffusion does not work for dry stat

       if( do_molec_diff ) then
           topflx(:ncol) =  - kvh(:ncol,ntop_molec) * tmpi2(:ncol,ntop_m
                            ( dse(:ncol,ntop_molec) - dse_top(:ncol) )
       end if

    endif

    !---------------------------- !
    ! Diffuse Water Vapor Tracers !
    !---------------------------- !

  ! Modification : For aerosols, I need to use separate treatment 
  !                for aerosol mass and aerosol number. 

    ! Loop through constituents

    need_decomp = .true.

    do m = 1, ncnst

       if( diffuse(fieldlist,'q',m) ) then

           ! Add the nonlocal transport terms to constituents in the PBL
           ! Check for neg q's in each constituent and put the original 
           ! profile back if a neg value is found. A neg value implies t
           ! quasi-equilibrium conditions assumed for the countergradien
           ! strongly violated.

           qtm(:ncol,:pver) = q(:ncol,:pver,m)

           do k = 1, pver
              q(:ncol,k,m) = q(:ncol,k,m) + &
                             ztodt * rpdel(:ncol,k) * gravit  * ( cflx(:
                           ( rhoi(:ncol,k+1) * kvh(:ncol,k+1) * cgs(:nco
                           - rhoi(:ncol,k  ) * kvh(:ncol,k  ) * cgs(:nco
           end do
           lqtst(:ncol) = all(q(:ncol,1:pver,m) >= qmincg(m), 2)
           do k = 1, pver
              q(:ncol,k,m) = merge( q(:ncol,k,m), qtm(:ncol,k), lqtst(:n
           end do

           ! Add the explicit surface fluxes to the lowest layer

           q(:ncol,pver,m) = q(:ncol,pver,m) + tmp1(:ncol) * cflx(:ncol,

           ! Diffuse constituents.

           if( need_decomp ) then

               call vd_lu_decomp( pcols , pver , ncol  ,                
                                  zero  , kvq  , tmpi2 , rpdel , ztodt ,
                                  ca    , cc   , dnom  , tmpm  , ntop  ,

               if( do_molec_diff ) then

                 ! Update decomposition in molecular diffusion range, in

                   status = vd_lu_qdecomp( pcols , pver   , ncol      , 
                                           kvq   , kq_scal, mw_fac(m) , 
                                           ca    , cc     , dnom      , 
                                           tint  , ztodt  , ntop_molec, 
               else
                   need_decomp =  .false.
               endif
           end if

           call vd_lu_solve(  pcols , pver , ncol  ,                    
                              q(1,1,m) , ca, tmpm  , dnom  , ntop  , nbo
       end if
    end do

    return
  end subroutine compute_vdiff

  ! ====================================================================
  !                                                                     
  ! ====================================================================

  subroutine vd_lu_decomp( pcols, pver, ncol ,                        &
                           ksrf , kv  , tmpi , rpdel, ztodt , cc_top, &
                           ca   , cc  , dnom , ze   , ntop  , nbot    )
    !-------------------------------------------------------------------
    ! Determine superdiagonal (ca(k)) and subdiagonal (cc(k)) coeffs of 
    ! tridiagonal diffusion matrix.                                     
    ! The diagonal elements (1+ca(k)+cc(k)) are not required by the solv
    ! Also determine ze factor and denominator for ze and zf (see solver
    !-------------------------------------------------------------------

    ! --------------------- !
    ! Input-Output Argument !
    ! --------------------- !

    integer,  intent(in)  :: pcols                 ! Number of allocated
    integer,  intent(in)  :: pver                  ! Number of allocated
    integer,  intent(in)  :: ncol                  ! Number of computed 
    integer,  intent(in)  :: ntop                  ! Top level to operat
    integer,  intent(in)  :: nbot                  ! Bottom level to ope
    real(r8), intent(in)  :: ksrf(pcols)           ! Surface "drag" coef
    real(r8), intent(in)  :: kv(pcols,pver+1)      ! Vertical diffusion 
    real(r8), intent(in)  :: tmpi(pcols,pver+1)    ! dt*(g/R)**2/dp*pi(k
    real(r8), intent(in)  :: rpdel(pcols,pver)     ! 1./pdel  (thickness
    real(r8), intent(in)  :: ztodt                 ! 2 delta-t [ s ]
    real(r8), intent(in)  :: cc_top(pcols)         ! Lower diagonal on t

    real(r8), intent(out) :: ca(pcols,pver)        ! Upper diagonal
    real(r8), intent(out) :: cc(pcols,pver)        ! Lower diagonal
    real(r8), intent(out) :: dnom(pcols,pver)      ! 1./(1. + ca(k) + cc
    real(r8), intent(out) :: ze(pcols,pver)        ! Term in tri-diag. m

    ! --------------- !
    ! Local Variables !
    ! --------------- !

    integer :: i                                   ! Longitude index
    integer :: k                                   ! Vertical  index

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    ! Determine superdiagonal (ca(k)) and subdiagonal (cc(k)) coeffs of 
    ! tridiagonal diffusion matrix. The diagonal elements  (cb=1+ca+cc) 
    ! a combination of ca and cc; they are not required by the solver.

    do k = nbot - 1, ntop, -1
       do i = 1, ncol
          ca(i,k  ) = kv(i,k+1) * tmpi(i,k+1) * rpdel(i,k  )
          cc(i,k+1) = kv(i,k+1) * tmpi(i,k+1) * rpdel(i,k+1)
       end do
    end do

    ! The bottom element of the upper diagonal (ca) is zero (element not
    ! The subdiagonal (cc) is not needed in the solver.

    do i = 1, ncol
       ca(i,nbot) = 0._r8
    end do

    ! Calculate e(k).  This term is 
    ! required in solution of tridiagonal matrix defined by implicit dif

    do i = 1, ncol
       dnom(i,nbot) = 1._r8/(1._r8 + cc(i,nbot) + ksrf(i)*ztodt*gravit*r
       ze(i,nbot)   = cc(i,nbot)*dnom(i,nbot)
    end do

    do k = nbot - 1, ntop + 1, -1
       do i = 1, ncol
          dnom(i,k) = 1._r8/(1._r8 + ca(i,k) + cc(i,k) - ca(i,k)*ze(i,k+
          ze(i,k)   = cc(i,k)*dnom(i,k)
       end do
    end do

    do i = 1, ncol
       dnom(i,ntop) = 1._r8/(1._r8 + ca(i,ntop) + cc_top(i) - ca(i,ntop)
    end do

    return
  end subroutine vd_lu_decomp

  ! ====================================================================
  !                                                                     
  ! ====================================================================

  subroutine vd_lu_solve( pcols , pver , ncol , &
                          q     , ca   , ze   , dnom , ntop , nbot , cd_
    !-------------------------------------------------------------------
    ! Solve the implicit vertical diffusion equation with zero flux boun
    ! Procedure for solution of the implicit equation follows Richtmyer 
    ! Morton (1967,pp 198-200).                                         
    !                                                                   
    ! The equation solved is                                            
    !                                                                   
    !     -ca(k)*q(k+1) + cb(k)*q(k) - cc(k)*q(k-1) = d(k),             
    !                                                                   
    ! where d(k) is the input profile and q(k) is the output profile    
    !                                                                   
    ! The solution has the form                                         
    !                                                                   
    !     q(k) = ze(k)*q(k-1) + zf(k)                                   
    !                                                                   
    !     ze(k) = cc(k) * dnom(k)                                       
    !                                                                   
    !     zf(k) = [d(k) + ca(k)*zf(k+1)] * dnom(k)                      
    !                                                                   
    !     dnom(k) = 1/[cb(k) - ca(k)*ze(k+1)] =  1/[1 + ca(k) + cc(k) - 
    !                                                                   
    ! Note that the same routine is used for temperature, momentum and t
    ! and that input variables are replaced.                            
    ! ------------------------------------------------------------------

    ! --------------------- !
    ! Input-Output Argument !
    ! --------------------- !

    integer,  intent(in)    :: pcols                  ! Number of alloca
    integer,  intent(in)    :: pver                   ! Number of alloca
    integer,  intent(in)    :: ncol                   ! Number of comput
    integer,  intent(in)    :: ntop                   ! Top level to ope
    integer,  intent(in)    :: nbot                   ! Bottom level to 
    real(r8), intent(in)    :: ca(pcols,pver)         ! -Upper diag coef
    real(r8), intent(in)    :: ze(pcols,pver)         ! Term in tri-diag
    real(r8), intent(in)    :: dnom(pcols,pver)       ! 1./(1. + ca(k) +
    real(r8), intent(in)    :: cd_top(pcols)          ! cc_top * ubc val

    real(r8), intent(inout) :: q(pcols,pver)          ! Constituent fiel

    ! --------------- !
    ! Local Variables ! 
    ! --------------- !

    real(r8)                :: zf(pcols,pver)         ! Term in tri-diag
    integer                    i, k                   ! Longitude, verti

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    ! Calculate zf(k). Terms zf(k) and ze(k) are required in solution of
    ! tridiagonal matrix defined by implicit diffusion equation.
    ! Note that only levels ntop through nbot need be solved for.

    do i = 1, ncol
       zf(i,nbot) = q(i,nbot)*dnom(i,nbot)
    end do

    do k = nbot - 1, ntop + 1, -1
       do i = 1, ncol
          zf(i,k) = (q(i,k) + ca(i,k)*zf(i,k+1))*dnom(i,k)
       end do
    end do

    ! Include boundary condition on top element

    k = ntop
    do i = 1, ncol
       zf(i,k) = (q(i,k) + cd_top(i) + ca(i,k)*zf(i,k+1))*dnom(i,k)
    end do

    ! Perform back substitution

    do i = 1, ncol
       q(i,ntop) = zf(i,ntop)
    end do

    do k = ntop + 1, nbot, +1
       do i = 1, ncol
          q(i,k) = zf(i,k) + ze(i,k)*q(i,k-1)
       end do
    end do

    return
  end subroutine vd_lu_solve

  ! ====================================================================
  !                                                                     
  ! ====================================================================
  
  character(128) function vdiff_select( fieldlist, name, qindex )
    ! ------------------------------------------------------------------
    ! This function sets the field with incoming name as one to be diffu
    ! ------------------------------------------------------------------
    type(vdiff_selector), intent(inout)        :: fieldlist
    character(*),         intent(in)           :: name
    integer,              intent(in), optional :: qindex
    
    vdiff_select = ''
    select case (name)
    case ('u','U')
       fieldlist%fields(1) = .true.
    case ('v','V')
       fieldlist%fields(2) = .true.
    case ('s','S')
       fieldlist%fields(3) = .true.
    case ('q','Q')
       if( present(qindex) ) then
           fieldlist%fields(3 + qindex) = .true.
       else
           fieldlist%fields(4) = .true.
       endif
    case default
       write(vdiff_select,*) 'Bad argument to vdiff_index: ', name
    end select
    return
    
  end function vdiff_select

  type(vdiff_selector) function not(a)
    ! ------------------------------------------------------------- !
    ! This function extends .not. to operate on type vdiff_selector !
    ! ------------------------------------------------------------- !   
    type(vdiff_selector), intent(in)  :: a
    allocate(not%fields(size(a%fields)))
    not%fields(:) = .not. a%fields(:)
  end function not

  logical function my_any(a)
    ! -------------------------------------------------- !
    ! This function extends the intrinsic function 'any' ! 
    ! to operate on type vdiff_selector                  ! 
    ! -------------------------------------------------- !
    type(vdiff_selector), intent(in) :: a
    my_any = any(a%fields)
  end function my_any

  logical function diffuse(fieldlist,name,qindex)
    ! ------------------------------------------------------------------
    ! This function reports whether the field with incoming name is to b
    ! ------------------------------------------------------------------
    type(vdiff_selector), intent(in)           :: fieldlist
    character(*),         intent(in)           :: name
    integer,              intent(in), optional :: qindex
    
    select case (name)
    case ('u','U')
       diffuse = fieldlist%fields(1)
    case ('v','V')
       diffuse = fieldlist%fields(2)
    case ('s','S')
       diffuse = fieldlist%fields(3)
    case ('q','Q')
       if( present(qindex) ) then
           diffuse = fieldlist%fields(3 + qindex)
       else
           diffuse = fieldlist%fields(4)
       endif
    case default
       diffuse = .false.
    end select
    return
  end function diffuse

end module diffusion_solver
