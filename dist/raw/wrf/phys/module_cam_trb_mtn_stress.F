#define WRF_PORT
#define MODAL_AERO
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov
  module trb_mtn_stress

  use shr_kind_mod,  only : r8 => shr_kind_r8
#ifndef WRF_PORT
  use cam_logfile,   only : iulog
#else
  use module_cam_support,   only: iulog
#endif

  implicit none
  private      
  save

  public init_tms                             ! Initialization
  public compute_tms                          ! Full routine

  ! ------------ !
  ! Private data !
  ! ------------ !

  real(r8), parameter :: horomin= 1._r8       ! Minimum value of subgrid
  real(r8), parameter :: z0max  = 100._r8     ! Maximum value of z_0 for
  real(r8), parameter :: dv2min = 0.01_r8     ! Minimum shear squared [ 
  real(r8)            :: orocnst              ! Converts from standard d
  real(r8)            :: z0fac                ! Factor determining z_0 f
  real(r8)            :: karman               ! von Karman constant
  real(r8)            :: gravit               ! Acceleration due to grav
  real(r8)            :: rair                 ! Gas constant for dry air

  contains

  !=====================================================================
  !                                                                     
  !=====================================================================

  subroutine init_tms( kind, oro_in, z0fac_in, karman_in, gravit_in, rai
    
    integer,  intent(in) :: kind   
    real(r8), intent(in) :: oro_in, z0fac_in, karman_in, gravit_in, rair
    
    if( kind .ne. r8 ) then
        write(iulog,*) 'KIND of reals passed to init_tms -- exiting.'
        stop 'compute_tms'
    endif

    orocnst  = oro_in
    z0fac    = z0fac_in
    karman   = karman_in
    gravit   = gravit_in
    rair     = rair_in
    
    return
  end subroutine init_tms

  !=====================================================================
  !                                                                     
  !=====================================================================

  subroutine compute_tms( pcols    , pver    , ncol    ,                
                          u        , v       , t       , pmid    , exner
                          zm       , sgh     , ksrf    , taux    , tauy 
                          landfrac )

    !-------------------------------------------------------------------
    ! Turbulent mountain stress parameterization                        
    !                                                                   
    ! Returns surface drag coefficient and stress associated with subgri
    ! For points where the orographic variance is small ( including ocea
    ! the returned surface drag coefficient and stress is zero.         
    !                                                                   
    ! Lastly arranged : Sungsu Park. Jan. 2010.                         
    !-------------------------------------------------------------------

    ! ---------------------- !
    ! Input-Output Arguments ! 
    ! ---------------------- !

    integer,  intent(in)  :: pcols                 ! Number of columns d
    integer,  intent(in)  :: pver                  ! Number of model lay
    integer,  intent(in)  :: ncol                  ! Number of columns a

    real(r8), intent(in)  :: u(pcols,pver)         ! Layer mid-point zon
    real(r8), intent(in)  :: v(pcols,pver)         ! Layer mid-point mer
    real(r8), intent(in)  :: t(pcols,pver)         ! Layer mid-point tem
    real(r8), intent(in)  :: pmid(pcols,pver)      ! Layer mid-point pre
    real(r8), intent(in)  :: exner(pcols,pver)     ! Layer mid-point exn
    real(r8), intent(in)  :: zm(pcols,pver)        ! Layer mid-point hei
    real(r8), intent(in)  :: sgh(pcols)            ! Standard deviation 
    real(r8), intent(in)  :: landfrac(pcols)       ! Land fraction [ fra
    
    real(r8), intent(out) :: ksrf(pcols)           ! Surface drag coeffi
    real(r8), intent(out) :: taux(pcols)           ! Surface zonal      
    real(r8), intent(out) :: tauy(pcols)           ! Surface meridional 

    ! --------------- !
    ! Local Variables !
    ! --------------- !

    integer  :: i                                  ! Loop index
    integer  :: kb, kt                             ! Bottom and top of s
    
    real(r8) :: horo                               ! Orographic height [
    real(r8) :: z0oro                              ! Orographic z0 for m
    real(r8) :: dv2                                ! (delta v)**2 [ m2/s
    real(r8) :: ri                                 ! Richardson number [
    real(r8) :: stabfri                            ! Instability functio
    real(r8) :: rho                                ! Density [ kg/m3 ]
    real(r8) :: cd                                 ! Drag coefficient [ 
    real(r8) :: vmag                               ! Velocity magnitude 

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !
       
    do i = 1, ncol

     ! determine subgrid orgraphic height ( mean to peak )

       horo = orocnst * sgh(i)

     ! No mountain stress if horo is too small

       if( horo < horomin ) then

           ksrf(i) = 0._r8
           taux(i) = 0._r8
           tauy(i) = 0._r8

       else

         ! Determine z0m for orography

           z0oro = min( z0fac * horo, z0max )

         ! Calculate neutral drag coefficient

           cd = ( karman / log( ( zm(i,pver) + z0oro ) / z0oro) )**2

         ! Calculate the Richardson number over the lowest 2 layers

           kt  = pver - 1
           kb  = pver
           dv2 = max( ( u(i,kt) - u(i,kb) )**2 + ( v(i,kt) - v(i,kb) )**

         ! Modification : Below computation of Ri is wrong. Note that 'E
         !                inverse exner function. Here, exner function i
         !                the denominator. Also, we should use moist Ri 
         !                Also, this approach using the two lowest model
         !                sensitive to the vertical resolution.  
         ! OK. I only modified the part associated with exner function.

           ri  = 2._r8 * gravit * ( t(i,kt) * exner(i,kt) - t(i,kb) * ex
                                / ( ( t(i,kt) * exner(i,kt) + t(i,kb) * 

         ! ri  = 2._r8 * gravit * ( t(i,kt) * exner(i,kt) - t(i,kb) * ex
         !                      / ( ( t(i,kt) + t(i,kb) ) * dv2 )

         ! Calculate the instability function and modify the neutral dra
         ! We should probably follow more elegant approach like Louis et
         ! but for now we use very crude approach : just 1 for ri < 0, 0

           stabfri = max( 0._r8, min( 1._r8, 1._r8 - ri ) )
           cd      = cd * stabfri

         ! Compute density, velocity magnitude and stress using bottom l

           rho     = pmid(i,pver) / ( rair * t(i,pver) ) 
           vmag    = sqrt( u(i,pver)**2 + v(i,pver)**2 )
           ksrf(i) = rho * cd * vmag * landfrac(i)
           taux(i) = -ksrf(i) * u(i,pver)
           tauy(i) = -ksrf(i) * v(i,pver)

       end if

    end do
    
    return
  end subroutine compute_tms

  end module trb_mtn_stress
