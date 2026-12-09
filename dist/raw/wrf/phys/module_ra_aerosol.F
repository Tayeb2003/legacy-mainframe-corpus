! Aerosol optical properties from AOD at 550 nm, aerosol type and relati
! Author: Jose A. Ruiz-Arias
! Init date: 11/2012
!
! Changes:
!    12/2012, jararias: re-inception using aer_*_opt and aer_*_val optio
! 16/07/2013, jararias: Angstrom exponent limited to values greater than
!                       communication con Chris Gueymard
! 16/07/2013, jararias: Added generation of mean values of angexp, ssa a
!                       and 1 um to be promoted to the wrfout when param
! 12/2013, jararias: integration in the official WRFv3.6

module module_ra_aerosol

! global variables

contains


!--------------------------------------------------------------
!       INDICES CONVENTION
!--------------------------------------------------------------       
!       kms:kme define the range for full-level indices
!       kts:kte define the range for half-level indices
!       
!       kms=1 is the first full level at surface
!       kts=1 is the first half level at surface
!       
!       kme is the last full level at toa
!       kte is the last half level at toa
!       
!       There is one more full level than half levels.
!       Therefore, kme=kte+1. I checked it in one of my
!       simulations:
!       
!         namelist.input:
!              s_vert=1  e_vert=28        
!         code:
!              kms= 1    kts= 1
!              kms=28    kte=27
!       
!       In the vertical dimension there is no tiling for
!       parallelization as in the horizontal dimensions.
!       For i-dim and j-dim, the t-indices define the
!       range of indices over which each tile runs.
!--------------------------------------------------------------
!
!  namelist options:
!    aer_aod550_opt = [1,2] : 
!        1 = input constant value for AOD at 550 nm from namelist. 
!            In this case, the value is read from aer_aod550_val; 
!        2 = input value from auxiliary input 15. It is a time-varying 2
!            format. The default operation is aer_aod550_opt=1 and aer_a
!    aer_angexp_opt = [1,2,3] : 
!        1 = input constant value for Angstrom exponent from namelist. I
!            from aer_angexp_val; 
!        2 = input value from auxiliary input 15, as in aer_aod550_opt; 
!        3 = Angstrom exponent value estimated from the aerosol type def
!            with the RH in WRF. Default operation is aer_angexp_opt = 1
!    aer_ssa_opt and aer_asy_opt are similar to aer_angexp_opt.
!
!    aer_type = [1,2,3] : 1 for rural, 2 is urban and 3 is maritime.
!--------------------------------------------------------------

subroutine calc_aerosol_goddard_sw(ht,dz8w,p,t3d,qv3d,aer_type,         
                                   aer_aod550_opt, aer_angexp_opt, aer_s
                                   aer_aod550_val, aer_angexp_val, aer_s
                                   aod5502d, angexp2d, aerssa2d, aerasy2
                                   ims,ime,jms,jme,kms,kme,its,ite,jts,j
                                   tauaer, ssaaer, asyaer               

    USE module_wrf_error , ONLY : wrf_err_message
    
    implicit none

    ! constants
    integer, parameter :: N_BANDS=11

    ! mid-band wavelength / 550. nm
    real :: lower_wvl(N_BANDS),upper_wvl(N_BANDS)
    integer :: kk
    data (lower_wvl(kk),kk=1,N_BANDS) /0.175,0.225,0.245,0.280,0.295,0.3
    data (upper_wvl(kk),kk=1,N_BANDS) /0.225,0.245,0.280,0.295,0.310,0.3

    ! I/O variables
    integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                           its,ite,jts,jte,kts,kte
    real, dimension(ims:ime, kms:kme, jms:jme), intent(in) :: p,     & !
                                                              t3d,   & !
                                                              dz8w,  & !
                                                              qv3d     !
    integer, intent(in) :: aer_type
    integer, intent(in) :: aer_aod550_opt, aer_angexp_opt, aer_ssa_opt, 
    real, intent(in)    :: aer_aod550_val, aer_angexp_val, aer_ssa_val, 

    real, dimension(ims:ime, jms:jme),                     intent(in)   
    real, dimension(ims:ime, jms:jme),           optional, intent(inout)
    real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout)

    ! local variables
    integer :: i,j,k,nb
    real :: aod_rate,angexp_val,x,xy,xx
    real, dimension(ims:ime, jms:jme, 1:N_BANDS) :: aod550spc
    real, dimension(ims:ime, kms:kme, jms:jme)   :: rh  ! relative humid

    call calc_relative_humidity(p,t3d,qv3d,                 &
                                ims,ime,jms,jme,kms,kme,    &
                                its,ite,jts,jte,kts,kte,    &
                                rh                          )

    aer_aod550_opt_select: select case(aer_aod550_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if (aer_aod550_val .lt. 0 ) then
             write(wrf_err_message,'("aer_aod550_val must be positive. N
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message, '("aer_aod550_opt=",I1,": AOD@550 nm f
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                aod5502d(i,j)=aer_aod550_val
             end do
          end do

       case(2) 
          if (.not.(present(aod5502d))) then
             write(wrf_err_message,*) 'Expected gridded total AOD@550 nm
             call wrf_error_fatal(wrf_err_message)
          end if
          if (minval(aod5502d) .lt. 0) then
             call wrf_error_fatal('AOD@550 must be positive. Negative va
          end if
          write( wrf_err_message, '("aer_aod550_opt=",I1,": AOD@550 nm r
                                  aer_aod550_opt,minval(aod5502d),maxval
          call wrf_debug(100, wrf_err_message )

       case default
          write(wrf_err_message,*) 'Expected aer_aod550_opt=[1,2]. Got',
          call wrf_error_fatal(wrf_err_message)
    end select aer_aod550_opt_select


    ! here, the 3d aod550 is calculated according to the aer_angexp_opt 
    aer_angexp_opt_select: select case(aer_angexp_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if (aer_angexp_val .lt. -0.3) then
             write(wrf_err_message,'("WARNING: aer_angexp_val limited to
             call wrf_debug(100,wrf_err_message)
          end if
          if (aer_angexp_val .gt. 2.5) then
             write(wrf_err_message,'("WARNING: aer_angexp_val limited to
             call wrf_debug(100,wrf_err_message)
          end if
          write( wrf_err_message , '("aer_angexp_opt=",I1,": Aerosol Ang
                                      aer_angexp_opt,aer_angexp_val
          call wrf_debug(100, wrf_err_message )
          angexp_val=min(2.5,max(-0.3,aer_angexp_val))
          do nb=1,N_BANDS
             if ((angexp_val .lt. 0.999) .or. (angexp_val .gt. 1.001)) t
                aod_rate=((0.55**angexp_val)*(upper_wvl(nb)**(1.-angexp_
                          lower_wvl(nb)**(1.-angexp_val)))/((1.-angexp_v
             else
                aod_rate=(0.55/(upper_wvl(nb)-lower_wvl(nb)))*log(upper_
             end if
             do j=jts,jte
                do i=its,ite
                   aod550spc(i,j,nb)=aod5502d(i,j)*aod_rate
                end do
             end do
          end do
          do j=jts,jte
             do i=its,ite
                angexp2d(i,j)=angexp_val
             end do
          end do
       case(2)
          if (.not.(present(angexp2d))) then
             write(wrf_err_message,*) 'Expected gridded aerosol Angstrom
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message, '("aer_angexp_opt=",I1,": Angstrom exp
                                  aer_angexp_opt,minval(angexp2d),maxval
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                angexp_val=min(2.5,max(-0.3,angexp2d(i,j)))
                do nb=1,N_BANDS
                   if ((angexp_val .lt. 0.999) .or. (angexp_val .gt. 1.0
                      aod_rate=((0.55**angexp_val)*(upper_wvl(nb)**(1.-a
                                lower_wvl(nb)**(1.-angexp_val)))/((1.-an
                   else
                      aod_rate=(0.55/(upper_wvl(nb)-lower_wvl(nb)))*log(
                   end if
                   aod550spc(i,j,nb)=aod5502d(i,j)*aod_rate
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on prescribed aerosol type and
          write( wrf_err_message, '("aer_angexp_opt=",I1,": Angstrom exp
                                     aer_angexp_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_aod_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                            its,ite,jts,jte,kts,kte,  &
                                            rh,aer_type,aod5502d,     &
                                            aod550spc                 )
          ! added July, 16th, 2013: angexp2d is in the wrfout when aer_a
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                xy=0
                xx=0
                do nb=8,9  ! bands between 0.4 and  1.0 um
                   ! the slope of a linear regression with intercept=0 i
                   x=log(0.5*(lower_wvl(nb)+upper_wvl(nb))/0.55)
                   xy=xy+x*log(aod550spc(i,j,nb)/aod5502d(i,j))
                   xx=xx+x*x
                end do
                angexp2d(i,j)=-xy/xx
             end do
          end do

       case default
          write(wrf_err_message,*) 'Expected aer_angexp_opt=[1,2,3]. Got
          call wrf_error_fatal(wrf_err_message)
    end select aer_angexp_opt_select

    ! exponental -vertical- profile
    call aod_profiler(ht,dz8w,aod550spc,n_bands,ims,ime,jms,jme,kms,kme,
                      its,ite,jts,jte,kts,kte,tauaer                    

    aer_ssa_opt_select: select case(aer_ssa_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if ((aer_ssa_val .lt. 0) .or. (aer_ssa_val .gt. 1)) then
             write(wrf_err_message,'("aer_ssa_val must be within [0,1]. 
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message , '("aer_ssa_opt=",I1,": single-scatter
                                      aer_ssa_opt,aer_ssa_val
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      ! no spectral disaggregation
                      ssaaer(i,k,j,nb)=aer_ssa_val
                   end do
                end do
             end do
          end do

          do j = jts, jte
             do i = its, ite
                aerssa2d(i, j) = aer_ssa_val
             end do
          end do

       case(2)
          if (.not.(present(aerssa2d))) then
             write(wrf_err_message,*) &
                  'Expected gridded aerosol single-scattering albedo, bu
             call wrf_error_fatal(wrf_err_message)
          end if
          if ((minval(aerssa2d) .lt. 0) .or. (maxval(aerssa2d) .gt. 1)) 
             call wrf_error_fatal('Aerosol single-scattering albedo must
                                  'Out of bounds value(s) found in auxin
          end if
          write( wrf_err_message, &
              '("aer_ssa_opt=",I1,": single-scattering albedo read from 
                                  aer_ssa_opt,minval(aerssa2d),maxval(ae
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      ! no spectral disaggregation
                      ssaaer(i,k,j,nb)=aerssa2d(i,j)
                   end do
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on prescribed aerosol type and
          write( wrf_err_message, '("aer_ssa_opt=",I1,": single-scatteri
                                     aer_ssa_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_ssa_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                            its,ite,jts,jte,kts,kte,  &
                                            rh,aer_type,ssaaer        )
          ! added July, 16th, 2013: aerssa2d is in the wrfout when aer_s
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                aerssa2d(i,j)=0
             end do
          end do
          do j=jts,jte
             do i=its,ite
                do nb=8,9  ! bands between 0.4 and 1.0 um
                   aerssa2d(i,j)=aerssa2d(i,j)+ssaaer(i,kts,j,nb)
                end do
                aerssa2d(i,j)=aerssa2d(i,j)/2.
             end do
          end do

       case default
          write(wrf_err_message,*) 'Expected aer_ssa_opt=[1,2,3]. Got',a
          call wrf_error_fatal(wrf_err_message)
    end select aer_ssa_opt_select

    aer_asy_opt_select: select case(aer_asy_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if ((aer_asy_val .lt. -1) .or. (aer_asy_val .gt. 1)) then
             write(wrf_err_message,'("aer_asy_val must be withing [-1,1]
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message , '("aer_asy_opt=",I1,": asymmetry para
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      asyaer(i,k,j,nb)=aer_asy_val
                   end do
                end do
             end do
          end do

          do j = jts, jte
             do i = its, ite
                aerasy2d(i, j) = aer_asy_val
             end do
          end do

       case(2)
          if (.not.(present(aerasy2d))) then
             write(wrf_err_message,*) 'Expected gridded aerosol asymmetr
             call wrf_error_fatal(wrf_err_message)
          end if
          if ((minval(aerasy2d) .lt. -1) .or. (maxval(aerasy2d) .gt. 1))
             call wrf_error_fatal('Aerosol asymmetry parameter must be w
          end if
          write( wrf_err_message, '("aer_asy_opt=",I1,": asymmetry param
                                  aer_asy_opt,minval(aerasy2d),maxval(ae
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      asyaer(i,k,j,nb)=aerasy2d(i,j)
                   end do
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on a prescribed aerosol type a
          write( wrf_err_message, '("aer_asy_opt=",I1,": asymmetry param
                                     aer_asy_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_asy_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                            its,ite,jts,jte,kts,kte,  &
                                            rh,aer_type,asyaer        )
          ! added July, 16th, 2013: aerasy2d is in the wrfout when aer_a
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                aerasy2d(i,j)=0
             end do
          end do
          do j=jts,jte
             do i=its,ite
                do nb=8,9  ! bands between 0.4 and 1.0 um
                   aerasy2d(i,j)=aerasy2d(i,j)+asyaer(i,kts,j,nb)
                end do
                aerasy2d(i,j)=aerasy2d(i,j)/2.
             end do
          end do

       case default
          write(wrf_err_message,*) 'Expected aer_asy_opt=[1,2,3]. Got',a
          call wrf_error_fatal(wrf_err_message)
    end select aer_asy_opt_select
end subroutine calc_aerosol_goddard_sw


subroutine calc_aerosol_rrtmg_sw(ht,dz8w,p,t3d,qv3d,aer_type,           
                                 aer_aod550_opt, aer_angexp_opt, aer_ssa
                                 aer_aod550_val, aer_angexp_val, aer_ssa
                                 aod5502d, angexp2d, aerssa2d, aerasy2d,
                                 ims,ime,jms,jme,kms,kme,its,ite,jts,jte
                                 tauaer, ssaaer, asyaer, aod5503d       

    USE module_wrf_error , ONLY : wrf_err_message
    
    implicit none

    ! constants
    integer, parameter :: N_BANDS=14
    ! local index variables
    integer :: i,j,k,nb

    real :: lower_wvl(N_BANDS),upper_wvl(N_BANDS)
    data (lower_wvl(i),i=1,N_BANDS) /3.077,2.500,2.150,1.942,1.626,1.299
    data (upper_wvl(i),i=1,N_BANDS) /3.846,3.077,2.500,2.150,1.942,1.626

    ! I/O variables
    real, dimension(ims:ime, kms:kme, jms:jme), intent(in) :: p,     & !
                                                              t3d,   & !
                                                              dz8w,  & !
                                                              qv3d     !
    integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                           its,ite,jts,jte,kts,kte
    integer, intent(in) :: aer_type
    integer, intent(in) :: aer_aod550_opt, aer_angexp_opt, aer_ssa_opt, 
    real, intent(in)    :: aer_aod550_val, aer_angexp_val, aer_ssa_val, 

    real, dimension(ims:ime, jms:jme), intent(in)    :: ht
    real, dimension(ims:ime, jms:jme), optional, intent(inout) :: aod550
    real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout)

    real, dimension(ims:ime, kms:kme, jms:jme), optional, intent(in) :: 

    ! local variables
    real :: angexp_val,aod_rate,x,xy,xx
    real, dimension(ims:ime, jms:jme, 1:N_BANDS) :: aod550spc
    real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS) :: aod550spc3d
    real, dimension(ims:ime, kms:kme, jms:jme)   :: rh  ! relative humid

    call calc_relative_humidity(p,t3d,qv3d,                 &
                                ims,ime,jms,jme,kms,kme,    &
                                its,ite,jts,jte,kts,kte,    &
                                rh                          )

    aer_aod550_opt_select: select case(aer_aod550_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if (aer_aod550_val .lt. 0) then
             write(wrf_err_message,'("aer_aod550_val must be positive. N
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message, '("aer_aod550_opt=",I1,": AOD@550 nm f
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                aod5502d(i,j)=aer_aod550_val
             end do
          end do

       case(2) 
          if (.not.(present(aod5502d))) then
             write(wrf_err_message,*) 'Expected gridded total AOD@550 nm
             call wrf_error_fatal(wrf_err_message)
          end if
          if (minval(aod5502d) .lt. 0) then
             call wrf_error_fatal('AOD@550 must be positive. Negative va
          end if
          write( wrf_err_message, '("aer_aod550_opt=",I1,": AOD@550 nm r
                                  aer_aod550_opt,minval(aod5502d),maxval
          call wrf_debug(100, wrf_err_message )

       case default
          write(wrf_err_message,*) 'Expected aer_aod550_opt=[1,2]. Got',
          call wrf_error_fatal(wrf_err_message)
    end select aer_aod550_opt_select


    ! here, the 3d aod550 is calculated according to the aer_angexp_opt 
    aer_angexp_opt_select: select case(aer_angexp_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if (aer_angexp_val .lt. -0.3) then
             write(wrf_err_message,'("WARNING: aer_angexp_val limited to
             call wrf_debug(100,wrf_err_message)
          end if
          if (aer_angexp_val .gt. 2.5) then
             write(wrf_err_message,'("WARNING: aer_angexp_val limited to
             call wrf_debug(100,wrf_err_message)
          end if
          write( wrf_err_message , '("aer_angexp_opt=",I1,": Aerosol Ang
                                      aer_angexp_opt,aer_angexp_val
          call wrf_debug(100, wrf_err_message )
          angexp_val=min(2.5,max(-0.3,aer_angexp_val))
          do nb=1,N_BANDS
             if ((angexp_val .lt. 0.999) .or. (angexp_val .gt. 1.001)) t
                aod_rate=((0.55**angexp_val)*(upper_wvl(nb)**(1.-angexp_
                          lower_wvl(nb)**(1.-angexp_val)))/((1.-angexp_v
             else
                aod_rate=(0.55/(upper_wvl(nb)-lower_wvl(nb)))*log(upper_
             end if
             do j=jts,jte
                do i=its,ite
                   aod550spc(i,j,nb)=aod5502d(i,j)*aod_rate
                end do
             end do
          end do
          do j=jts,jte
             do i=its,ite
                angexp2d(i,j)=angexp_val
             end do
          end do
       case(2)
          if (.not.(present(angexp2d))) then
             write(wrf_err_message,*) 'Expected gridded aerosol Angstrom
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message, '("aer_angexp_opt=",I1,": Angstrom exp
                                  aer_angexp_opt,minval(angexp2d),maxval
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                angexp_val=min(2.5,max(-0.3,angexp2d(i,j)))
                do nb=1,N_BANDS
                   if ((angexp_val .lt. 0.999) .or. (angexp_val .gt. 1.0
                      aod_rate=((0.55**angexp_val)*(upper_wvl(nb)**(1.-a
                                lower_wvl(nb)**(1.-angexp_val)))/((1.-an
                   else
                      aod_rate=(0.55/(upper_wvl(nb)-lower_wvl(nb)))*log(
                   end if
                   aod550spc(i,j,nb)=aod5502d(i,j)*aod_rate
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on a prescribed aerosol type a
          write( wrf_err_message, '("aer_angexp_opt=",I1,": Angstrom exp
                                     aer_angexp_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_aod_rrtmg_sw(ims,ime,jms,jme,kms,kme,      
                                          its,ite,jts,jte,kts,kte,      
                                          rh,aer_type,aod5502d,         
                                          aod550spc,                    
                                          aod5503d, aod550spc3d)        

          do j=jts,jte
            do i=its,ite
              angexp2d(i,j) = 0.0
            enddo
          enddo

          if (present(aod5503d)) then
            do j=jts,jte
             do k=kts,kte
              do i=its,ite
                xy=0
                xx=0
                do nb=8,N_BANDS-3  ! bands between 0.4 and  1.0 um
                   ! the slope of a linear regression with intercept=0 i
                   x=log(0.5*(lower_wvl(nb)+upper_wvl(nb))/0.55)
                   xy=xy+x*log(aod550spc3d(i,k,j,nb)/aod5503d(i,k,j))
                   xx=xx+x*x
                end do
                angexp2d(i,j) = angexp2d(i,j) - (xy/(N_BANDS-3-8+1))/(xx
              enddo
             enddo
            enddo
          else

          ! added July, 16th, 2013: angexp2d is in the wrfout when aer_a
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                xy=0
                xx=0
                do nb=8,N_BANDS-3  ! bands between 0.4 and  1.0 um
                   ! the slope of a linear regression with intercept=0 i
                   x=log(0.5*(lower_wvl(nb)+upper_wvl(nb))/0.55)
                   xy=xy+x*log(aod550spc(i,j,nb)/aod5502d(i,j))
                   xx=xx+x*x
                end do
                angexp2d(i,j)=-(xy/(N_BANDS-3-8+1))/(xx/(N_BANDS-3-8+1))
             end do
          end do
          endif

       case default
          write(wrf_err_message,*) 'Expected aer_angexp_opt=[1,2,3]. Got
          call wrf_error_fatal(wrf_err_message)
    end select aer_angexp_opt_select

!..If 3D AOD (at 550nm) was provided explicitly, then no need to assume 
!.. vertical distribution, just use what was provided.  (Trude)

      if (present(aod5503d)) then
         do nb=1,N_BANDS
          do j=jts,jte
           do k=kts,kte
            do i=its,ite
               tauaer(i,k,j,nb) = aod550spc3d(i,k,j,nb)
            enddo
           enddo
          enddo
         enddo
      else
         ! exponental -vertical- profile
         call aod_profiler(ht,dz8w,aod550spc,n_bands,ims,ime,jms,jme,kms
                      its,ite,jts,jte,kts,kte,tauaer                    
      endif

    aer_ssa_opt_select: select case(aer_ssa_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if ((aer_ssa_val .lt. 0) .or. (aer_ssa_val .gt. 1)) then
             write(wrf_err_message,'("aer_ssa_val must be within [0,1]. 
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message, &
                '("aer_ssa_opt=",I1,": single-scattering albedo fixed to
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      ! no spectral disaggregation
                      ssaaer(i,k,j,nb)=aer_ssa_val
                   end do
                end do
             end do
          end do
          do j=jts,jte
             do i=its,ite
                aerssa2d(i,j)=aer_ssa_val
             end do
          end do

       case(2)
          if (.not.(present(aerssa2d))) then
             write(wrf_err_message,*) 'Expected gridded aerosol single-s
             call wrf_error_fatal(wrf_err_message)
          end if
          if ((minval(aerssa2d) .lt. 0) .or. (maxval(aerssa2d) .gt. 1)) 
             call wrf_error_fatal('Aerosol single-scattering albedo must
                                  'Out of bounds value(s) found in auxin
          end if
          write( wrf_err_message, '("aer_ssa_opt=",I1,": single-scatteri
                                  aer_ssa_opt,minval(aerssa2d),maxval(ae
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      ! no spectral disaggregation
                      ssaaer(i,k,j,nb)=aerssa2d(i,j)
                   end do
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on a prescribed aerosol type a
          write( wrf_err_message, '("aer_ssa_opt=",I1,": single-scatteri
                                     aer_ssa_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_ssa_rrtmg_sw(ims,ime,jms,jme,kms,kme,  &
                                          its,ite,jts,jte,kts,kte,  &
                                          rh,aer_type,ssaaer        )
          ! added July, 16th, 2013: aerssa2d is in the wrfout when aer_s
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                aerssa2d(i,j)=0
             end do
          end do
          do j=jts,jte
             do i=its,ite
                do nb=8,N_BANDS-3  ! bands between 0.4 and 1.0 um
                   aerssa2d(i,j)=aerssa2d(i,j)+ssaaer(i,kts,j,nb)
                end do
                aerssa2d(i,j)=aerssa2d(i,j)/(N_BANDS-3-8+1)
             end do
          end do

       case default
          write(wrf_err_message,*) 'Expected aer_ssa_opt=[1,2,3]. Got',a
          call wrf_error_fatal(wrf_err_message)
    end select aer_ssa_opt_select

    aer_asy_opt_select: select case(aer_asy_opt)
       !case(0)
       ! reserved for climatology
       case(1)
          if ((aer_asy_val .lt. 0) .or. (aer_asy_val .gt. 1)) then
             write(wrf_err_message,'("aer_asy_val must be withing [-1,1]
             call wrf_error_fatal(wrf_err_message)
          end if
          write( wrf_err_message , '("aer_asy_opt=",I1,": asymmetry para
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      asyaer(i,k,j,nb)=aer_asy_val
                   end do
                end do
             end do
          end do
          do j=jts,jte
             do i=its,ite
                aerasy2d(i,j)=aer_asy_val
             end do
          end do

       case(2)
          if (.not.(present(aerasy2d))) then
             write(wrf_err_message,*) 'Expected gridded aerosol asymmetr
             call wrf_error_fatal(wrf_err_message)
          end if
          if ((minval(aerasy2d) .lt. -1) .or. (maxval(aerasy2d) .gt. 1))
             call wrf_error_fatal('Aerosol asymmetry parameter must be w
          end if
          write( wrf_err_message, '("aer_asy_opt=",I1,": asymmetry param
                                  aer_asy_opt,minval(aerasy2d),maxval(ae
          call wrf_debug(100, wrf_err_message )
          do j=jts,jte
             do i=its,ite
                do k=kts,kte
                   do nb=1,N_BANDS
                      asyaer(i,k,j,nb)=aerasy2d(i,j)
                   end do
                end do
             end do
          end do

       case(3)
          ! spectral disaggregation based on a prescribed aerosol type a
          write( wrf_err_message, '("aer_asy_opt=",I1,": asymmetry param
                                     aer_asy_opt,aer_type
          call wrf_debug(100, wrf_err_message )
          call calc_spectral_asy_rrtmg_sw(ims,ime,jms,jme,kms,kme,  &
                                          its,ite,jts,jte,kts,kte,  &
                                          rh,aer_type,asyaer        )
          ! added July, 16th, 2013: aerasy2d is in the wrfout when aer_a
          ! value in the spectral bands between 0.4 and 1. um
          do j=jts,jte
             do i=its,ite
                aerasy2d(i,j)=0
             end do
          end do
          do j=jts,jte
             do i=its,ite
                do nb=8,N_BANDS-3  ! bands between 0.4 and 1.0 um
                   aerasy2d(i,j)=aerasy2d(i,j)+asyaer(i,kts,j,nb)
                end do
                aerasy2d(i,j)=aerasy2d(i,j)/(N_BANDS-3-8+1)
             end do
          end do

       case default
          write(wrf_err_message,*) 'Expected aer_asy_opt=[1,2,3]. Got',a
          call wrf_error_fatal(wrf_err_message)
    end select aer_asy_opt_select
end subroutine calc_aerosol_rrtmg_sw


subroutine calc_spectral_aod_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                        its,ite,jts,jte,kts,kte,  &
                                        rh,aer_type,aod550,       &
                                        tauaer                    )
   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=11
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),   intent(in) :: rh       
   real, dimension(ims:ime, jms:jme),            intent(in) :: aod550   
   real, dimension(ims:ime, jms:jme, 1:N_BANDS), intent(inout) :: tauaer

   ! local variables
   integer :: i,j,k,ib,imax,imin,ii,jj
   real    :: rhs(N_RH),lj
   real    :: raod_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (raod_lut(1,ib,1),ib=1,N_BANDS) /2.5849,2.2217,2.0768,1.8320,1.7
   data (raod_lut(1,ib,2),ib=1,N_BANDS) /2.5645,2.2070,2.0642,1.8228,1.7
   data (raod_lut(1,ib,3),ib=1,N_BANDS) /2.5285,2.1809,2.0419,1.8064,1.7
   data (raod_lut(1,ib,4),ib=1,N_BANDS) /2.4861,2.1501,2.0155,1.7871,1.7
   data (raod_lut(1,ib,5),ib=1,N_BANDS) /2.3824,2.0745,1.9505,1.7392,1.6
   data (raod_lut(1,ib,6),ib=1,N_BANDS) /2.2463,1.9744,1.8642,1.6752,1.6
   data (raod_lut(1,ib,7),ib=1,N_BANDS) /2.0619,1.8373,1.7452,1.5861,1.5
   data (raod_lut(1,ib,8),ib=1,N_BANDS) /1.9550,1.7568,1.6751,1.5332,1.4

   ! aer_type = 2 : urban (SF79)
   data (raod_lut(2,ib,1),ib=1,N_BANDS) /2.3427,2.0454,1.9254,1.7206,1.6
   data (raod_lut(2,ib,2),ib=1,N_BANDS) /2.3288,2.0352,1.9166,1.7141,1.6
   data (raod_lut(2,ib,3),ib=1,N_BANDS) /2.3033,2.0164,1.9004,1.7021,1.6
   data (raod_lut(2,ib,4),ib=1,N_BANDS) /2.2717,1.9931,1.8803,1.6872,1.6
   data (raod_lut(2,ib,5),ib=1,N_BANDS) /2.1862,1.9299,1.8256,1.6464,1.5
   data (raod_lut(2,ib,6),ib=1,N_BANDS) /2.0524,1.8301,1.7390,1.5814,1.5
   data (raod_lut(2,ib,7),ib=1,N_BANDS) /1.8164,1.6516,1.5830,1.4630,1.4
   data (raod_lut(2,ib,8),ib=1,N_BANDS) /1.6384,1.5144,1.4622,1.3699,1.3

   ! aer_type = 3 : maritime (SF79)
   data (raod_lut(3,ib,1),ib=1,N_BANDS) /1.6325,1.5098,1.4581,1.3667,1.3
   data (raod_lut(3,ib,2),ib=1,N_BANDS) /1.5338,1.4327,1.3898,1.3135,1.2
   data (raod_lut(3,ib,3),ib=1,N_BANDS) /1.4227,1.3449,1.3117,1.2520,1.2
   data (raod_lut(3,ib,4),ib=1,N_BANDS) /1.3439,1.2821,1.2554,1.2073,1.1
   data (raod_lut(3,ib,5),ib=1,N_BANDS) /1.2451,1.2023,1.1837,1.1499,1.1
   data (raod_lut(3,ib,6),ib=1,N_BANDS) /1.1867,1.1548,1.1408,1.1153,1.1
   data (raod_lut(3,ib,7),ib=1,N_BANDS) /1.1485,1.1234,1.1124,1.0923,1.0
   data (raod_lut(3,ib,8),ib=1,N_BANDS) /1.1352,1.1124,1.1025,1.0842,1.0

   ! this spectral disaggregation is only at surface (k=kts)
   do j=jts,jte
      do i=its,ite
         ! common part of the Lagrange's interpolator
         !   only depends on the relative humidity value
         ii=1
         do while ( (ii.le.N_RH) .and. (rh(i,kts,j).gt.rhs(ii)) )
            ii=ii+1
         end do
         imin=max(1,ii-N_INT_POINTS/2-1)
         imax=min(N_RH,ii+N_INT_POINTS/2)

         do ib=1,N_BANDS
            tauaer(i,j,ib)=0.
            do jj=imin,imax
               lj=1.
               do k=imin,imax
                  if (k.ne.jj) lj=lj*(rh(i,kts,j)-rhs(k))/(rhs(jj)-rhs(k
               end do
               tauaer(i,j,ib)=tauaer(i,j,ib)+lj*raod_lut(aer_type,ib,jj)
            end do
         end do
      end do
   end do
end subroutine calc_spectral_aod_goddard_sw

subroutine calc_spectral_ssa_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                        its,ite,jts,jte,kts,kte,  &
                                        rh,aer_type,              &
                                        ssaaer                    )
   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=11
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),            intent(in)    
   real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout) 

   ! local variables
   integer :: i,j,k,kk,ib,imax,imin,ii,jj
   real    :: rhs(N_RH),lj
   real    :: ssa_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (ssa_lut(1,ib,1),ib=1,N_BANDS) /0.6719,0.8192,0.8657,0.9223,0.93
   data (ssa_lut(1,ib,2),ib=1,N_BANDS) /0.6813,0.8251,0.8703,0.9251,0.93
   data (ssa_lut(1,ib,3),ib=1,N_BANDS) /0.6929,0.8322,0.8760,0.9292,0.93
   data (ssa_lut(1,ib,4),ib=1,N_BANDS) /0.7437,0.8626,0.8997,0.9445,0.95
   data (ssa_lut(1,ib,5),ib=1,N_BANDS) /0.7987,0.8951,0.9249,0.9602,0.96
   data (ssa_lut(1,ib,6),ib=1,N_BANDS) /0.8232,0.9089,0.9353,0.9665,0.97
   data (ssa_lut(1,ib,7),ib=1,N_BANDS) /0.8472,0.9205,0.9435,0.9712,0.97
   data (ssa_lut(1,ib,8),ib=1,N_BANDS) /0.8645,0.9322,0.9530,0.9771,0.98

   ! aer_type = 2: urban (SF79)
   data (ssa_lut(2,ib,1),ib=1,N_BANDS) /0.5832,0.6144,0.6244,0.6368,0.63
   data (ssa_lut(2,ib,2),ib=1,N_BANDS) /0.5933,0.6244,0.6343,0.6467,0.64
   data (ssa_lut(2,ib,3),ib=1,N_BANDS) /0.6444,0.6823,0.6917,0.6999,0.70
   data (ssa_lut(2,ib,4),ib=1,N_BANDS) /0.7195,0.7490,0.7587,0.7714,0.77
   data (ssa_lut(2,ib,5),ib=1,N_BANDS) /0.7791,0.8071,0.8163,0.8287,0.83
   data (ssa_lut(2,ib,6),ib=1,N_BANDS) /0.8230,0.8486,0.8573,0.8690,0.87
   data (ssa_lut(2,ib,7),ib=1,N_BANDS) /0.8653,0.8877,0.8953,0.9059,0.90
   data (ssa_lut(2,ib,8),ib=1,N_BANDS) /0.8861,0.9064,0.9134,0.9233,0.92

   ! aer_type = 3 : maritime (SF79)
   data (ssa_lut(3,ib,1),ib=1,N_BANDS) /0.7849,0.8895,0.9221,0.9610,0.96
   data (ssa_lut(3,ib,2),ib=1,N_BANDS) /0.7965,0.8962,0.9271,0.9639,0.97
   data (ssa_lut(3,ib,3),ib=1,N_BANDS) /0.8250,0.9116,0.9384,0.9701,0.97
   data (ssa_lut(3,ib,4),ib=1,N_BANDS) /0.8907,0.9464,0.9635,0.9834,0.98
   data (ssa_lut(3,ib,5),ib=1,N_BANDS) /0.9147,0.9595,0.9730,0.9884,0.99
   data (ssa_lut(3,ib,6),ib=1,N_BANDS) /0.9336,0.9689,0.9795,0.9915,0.99
   data (ssa_lut(3,ib,7),ib=1,N_BANDS) /0.9543,0.9788,0.9861,0.9944,0.99
   data (ssa_lut(3,ib,8),ib=1,N_BANDS) /0.9669,0.9848,0.9902,0.9962,0.99

   do j=jts,jte
      do i=its,ite
         do k=kts,kte
            ! common part of the Lagrange's interpolator
            !   only depends on the relative humidity value
            ii=1
            do while ( (ii.le.N_RH) .and. (rh(i,k,j).gt.rhs(ii)) )
               ii=ii+1
            end do
            imin=max(1,ii-N_INT_POINTS/2-1)
            imax=min(N_RH,ii+N_INT_POINTS/2)

            do ib=1,N_BANDS
               ssaaer(i,k,j,ib)=0.
               do jj=imin,imax
                  lj=1.
                  do kk=imin,imax
                     if (kk.ne.jj) lj=lj*(rh(i,k,j)-rhs(kk))/(rhs(jj)-rh
                  end do
                  ssaaer(i,k,j,ib)=ssaaer(i,k,j,ib)+lj*ssa_lut(aer_type,
               end do
            end do
         end do
      end do
   end do
end subroutine calc_spectral_ssa_goddard_sw

subroutine calc_spectral_asy_goddard_sw(ims,ime,jms,jme,kms,kme,  &
                                        its,ite,jts,jte,kts,kte,  &
                                        rh,aer_type,              &
                                        asyaer                    )
   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=11
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),            intent(in)    
   real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout) 

   ! local variables
   integer :: i,j,k,kk,ib,imax,imin,ii,jj
   real    :: rhs(N_RH),lj
   real    :: asy_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (asy_lut(1,ib,1),ib=1,N_BANDS) /0.7602,0.7152,0.7007,0.6820,0.67
   data (asy_lut(1,ib,2),ib=1,N_BANDS) /0.7617,0.7191,0.7052,0.6870,0.68
   data (asy_lut(1,ib,3),ib=1,N_BANDS) /0.7651,0.7250,0.7122,0.6958,0.69
   data (asy_lut(1,ib,4),ib=1,N_BANDS) /0.7738,0.7460,0.7372,0.7260,0.72
   data (asy_lut(1,ib,5),ib=1,N_BANDS) /0.7765,0.7627,0.7581,0.7518,0.75
   data (asy_lut(1,ib,6),ib=1,N_BANDS) /0.7761,0.7683,0.7656,0.7615,0.76
   data (asy_lut(1,ib,7),ib=1,N_BANDS) /0.7773,0.7754,0.7746,0.7730,0.77
   data (asy_lut(1,ib,8),ib=1,N_BANDS) /0.7777,0.7792,0.7795,0.7794,0.77

   ! aer_type = 2: urban (SF79)
   data (asy_lut(2,ib,1),ib=1,N_BANDS) /0.7794,0.7504,0.7395,0.7223,0.71
   data (asy_lut(2,ib,2),ib=1,N_BANDS) /0.7820,0.7543,0.7439,0.7275,0.72
   data (asy_lut(2,ib,3),ib=1,N_BANDS) /0.7912,0.7711,0.7634,0.7507,0.74
   data (asy_lut(2,ib,4),ib=1,N_BANDS) /0.7951,0.7851,0.7809,0.7733,0.77
   data (asy_lut(2,ib,5),ib=1,N_BANDS) /0.7923,0.7905,0.7892,0.7858,0.78
   data (asy_lut(2,ib,6),ib=1,N_BANDS) /0.7879,0.7924,0.7932,0.7927,0.79
   data (asy_lut(2,ib,7),ib=1,N_BANDS) /0.7828,0.7925,0.7951,0.7973,0.79
   data (asy_lut(2,ib,8),ib=1,N_BANDS) /0.7808,0.7921,0.7954,0.7989,0.79

   ! aer_type = 3 : maritime (SF79)
   data (asy_lut(3,ib,1),ib=1,N_BANDS) /0.7532,0.7204,0.7102,0.6980,0.69
   data (asy_lut(3,ib,2),ib=1,N_BANDS) /0.7604,0.7321,0.7225,0.7092,0.70
   data (asy_lut(3,ib,3),ib=1,N_BANDS) /0.7717,0.7491,0.7415,0.7309,0.72
   data (asy_lut(3,ib,4),ib=1,N_BANDS) /0.7956,0.7875,0.7844,0.7794,0.77
   data (asy_lut(3,ib,5),ib=1,N_BANDS) /0.8009,0.7963,0.7948,0.7927,0.79
   data (asy_lut(3,ib,6),ib=1,N_BANDS) /0.8081,0.8051,0.8043,0.8036,0.80
   data (asy_lut(3,ib,7),ib=1,N_BANDS) /0.8143,0.8179,0.8186,0.8185,0.81
   data (asy_lut(3,ib,8),ib=1,N_BANDS) /0.8205,0.8252,0.8264,0.8271,0.82

   do j=jts,jte
      do i=its,ite
         do k=kts,kte
            ! common part of the Lagrange's interpolator
            !   only depends on the relative humidity value
            ii=1
            do while ( (ii.le.N_RH) .and. (rh(i,k,j).gt.rhs(ii)) )
               ii=ii+1
            end do
            imin=max(1,ii-N_INT_POINTS/2-1)
            imax=min(N_RH,ii+N_INT_POINTS/2)

            do ib=1,N_BANDS
               asyaer(i,k,j,ib)=0.
               do jj=imin,imax
                  lj=1.
                  do kk=imin,imax
                     if (kk.ne.jj) lj=lj*(rh(i,k,j)-rhs(kk))/(rhs(jj)-rh
                  end do
                  asyaer(i,k,j,ib)=asyaer(i,k,j,ib)+lj*asy_lut(aer_type,
               end do
            end do
         end do
      end do
   end do
end subroutine calc_spectral_asy_goddard_sw

subroutine calc_spectral_aod_rrtmg_sw(ims,ime,jms,jme,kms,kme,          
                                      its,ite,jts,jte,kts,kte,          
                                      rh,aer_type,aod550,               
                                      tauaer,                           
                                      aod550_3d, tauaer3d)              

   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=14
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),   intent(in) :: rh       
   real, dimension(ims:ime, jms:jme),            intent(in) :: aod550   
   real, dimension(ims:ime, jms:jme, 1:N_BANDS), intent(inout) :: tauaer

   ! ++ Trude
   real, dimension(ims:ime, kms:kme, jms:jme), optional, intent(in) :: a
   real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), optional, inte
   ! -- Trude

   ! local variables
   integer :: i,j,k,ib,imax,imin,ii,jj,kk
   real    :: rhs(N_RH),lj
   real    :: raod_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (raod_lut(1,ib,1),ib=1,N_BANDS) /0.0735,0.0997,0.1281,0.1529,0.1
                                         1.3582,1.6760,2.2523,0.0582/
   data (raod_lut(1,ib,2),ib=1,N_BANDS) /0.0741,0.1004,0.1289,0.1537,0.1
                                         1.3547,1.6687,2.2371,0.0587/
   data (raod_lut(1,ib,3),ib=1,N_BANDS) /0.0752,0.1017,0.1304,0.1554,0.1
                                         1.3485,1.6559,2.2102,0.0596/
   data (raod_lut(1,ib,4),ib=1,N_BANDS) /0.0766,0.1034,0.1323,0.1575,0.1
                                         1.3411,1.6407,2.1785,0.0608/
   data (raod_lut(1,ib,5),ib=1,N_BANDS) /0.0807,0.1083,0.1379,0.1635,0.1
                                         1.3227,1.6031,2.1006,0.0644/
   data (raod_lut(1,ib,6),ib=1,N_BANDS) /0.0884,0.1174,0.1482,0.1746,0.2
                                         1.2977,1.5525,1.9976,0.0712/
   data (raod_lut(1,ib,7),ib=1,N_BANDS) /0.1072,0.1391,0.1724,0.2006,0.2
                                         1.2622,1.4818,1.8565,0.0878/
   data (raod_lut(1,ib,8),ib=1,N_BANDS) /0.1286,0.1635,0.1991,0.2288,0.2
                                         1.2407,1.4394,1.7739,0.1072/

   ! aer_type = 2 : urban (SF79)
   data (raod_lut(2,ib,1),ib=1,N_BANDS) /0.1244,0.1587,0.1939,0.2233,0.2
                                         1.3155,1.5885,2.0706,0.1033/
   data (raod_lut(2,ib,2),ib=1,N_BANDS) /0.1159,0.1491,0.1834,0.2122,0.2
                                         1.3130,1.5833,2.0601,0.0956/
   data (raod_lut(2,ib,3),ib=1,N_BANDS) /0.1093,0.1416,0.1752,0.2035,0.2
                                         1.3083,1.5739,2.0408,0.0898/
   data (raod_lut(2,ib,4),ib=1,N_BANDS) /0.1062,0.1381,0.1712,0.1993,0.2
                                         1.3025,1.5620,2.0168,0.0870/
   data (raod_lut(2,ib,5),ib=1,N_BANDS) /0.1045,0.1361,0.1690,0.1970,0.2
                                         1.2864,1.5297,1.9518,0.0854/
   data (raod_lut(2,ib,6),ib=1,N_BANDS) /0.1065,0.1384,0.1716,0.1997,0.2
                                         1.2603,1.4780,1.8492,0.0872/
   data (raod_lut(2,ib,7),ib=1,N_BANDS) /0.1147,0.1478,0.1820,0.2107,0.2
                                         1.2116,1.3830,1.6658,0.0946/
   data (raod_lut(2,ib,8),ib=1,N_BANDS) /0.1247,0.1590,0.1943,0.2237,0.2
                                         1.1719,1.3075,1.5252,0.1036/

   ! aer_type = 3 : maritime (SF79)
   data (raod_lut(3,ib,1),ib=1,N_BANDS) /0.3053,0.3507,0.3932,0.4261,0.4
                                         1.1705,1.3049,1.5205,0.2748/
   data (raod_lut(3,ib,2),ib=1,N_BANDS) /0.3566,0.4023,0.4443,0.4765,0.5
                                         1.1472,1.2614,1.4415,0.3256/
   data (raod_lut(3,ib,3),ib=1,N_BANDS) /0.4359,0.4803,0.5203,0.5505,0.5
                                         1.1198,1.2109,1.3518,0.4051/
   data (raod_lut(3,ib,4),ib=1,N_BANDS) /0.5128,0.5544,0.5913,0.6187,0.6
                                         1.0995,1.1740,1.2875,0.4835/
   data (raod_lut(3,ib,5),ib=1,N_BANDS) /0.6479,0.6816,0.7108,0.7320,0.7
                                         1.0728,1.1263,1.2061,0.6236/
   data (raod_lut(3,ib,6),ib=1,N_BANDS) /0.7582,0.7831,0.8043,0.8196,0.8
                                         1.0564,1.0973,1.1576,0.7399/
   data (raod_lut(3,ib,7),ib=1,N_BANDS) /0.8482,0.8647,0.8785,0.8884,0.9
                                         1.0454,1.0780,1.1256,0.8360/
   data (raod_lut(3,ib,8),ib=1,N_BANDS) /0.8836,0.8965,0.9073,0.9149,0.9
                                         1.0415,1.0712,1.1145,0.8741/


!   ++ Trude    ;  if 3D AOD, disaggreaget at all levels.
   if (present(aod550_3d)) then
      do j=jts,jte
         do i=its,ite
            !   common part of the Lagrange's interpolator
            !   only depends on the relative humidity value
            do kk = kts,kte
               ii=1
               do while ( (ii.le.N_RH) .and. (rh(i,kk,j).gt.rhs(ii)) )
                  ii=ii+1
               end do
               imin=max(1,ii-N_INT_POINTS/2-1)
               imax=min(N_RH,ii+N_INT_POINTS/2)

               do ib=1,N_BANDS
                  tauaer3d(i,kk,j,ib)=0.
                  do jj=imin,imax
                     lj=1.
                     do k=imin,imax
                        if (k.ne.jj) lj=lj*(rh(i,kk,j)-rhs(k))/(rhs(jj)-
                     end do
                     tauaer3d(i,kk,j,ib)=tauaer3d(i,kk,j,ib)+lj*raod_lut
                  end do
               end do
            end do
         end do
      end do
    else
! -- Trude

   do j=jts,jte
      do i=its,ite
         ! common part of the Lagrange's interpolator
         !   only depends on the relative humidity value
         ii=1
         do while ( (ii.le.N_RH) .and. (rh(i,kts,j).gt.rhs(ii)) )
            ii=ii+1
         end do
         imin=max(1,ii-N_INT_POINTS/2-1)
         imax=min(N_RH,ii+N_INT_POINTS/2)

         do ib=1,N_BANDS
            tauaer(i,j,ib)=0.
            do jj=imin,imax
               lj=1.
               do k=imin,imax
                  if (k.ne.jj) lj=lj*(rh(i,kts,j)-rhs(k))/(rhs(jj)-rhs(k
               end do
               tauaer(i,j,ib)=tauaer(i,j,ib)+lj*raod_lut(aer_type,ib,jj)
            end do
         end do
      end do
   end do
   endif

end subroutine calc_spectral_aod_rrtmg_sw

subroutine calc_spectral_ssa_rrtmg_sw(ims,ime,jms,jme,kms,kme,  &
                                      its,ite,jts,jte,kts,kte,  &
                                      rh,aer_type,              &
                                      ssaaer                    )
   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=14
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),            intent(in)    
   real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout) 

   ! local variables
   integer :: i,j,k,kk,ib,imax,imin,ii,jj
   real    :: rhs(N_RH),lj
   real    :: ssa_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (ssa_lut(1,ib,1),ib=1,N_BANDS) /0.8730,0.6695,0.8530,0.8601,0.83
                                        0.9532,0.9395,0.8007,0.8634/
   data (ssa_lut(1,ib,2),ib=1,N_BANDS) /0.8428,0.6395,0.8571,0.8645,0.84
                                        0.9545,0.9416,0.8070,0.8589/
   data (ssa_lut(1,ib,3),ib=1,N_BANDS) /0.8000,0.6025,0.8668,0.8740,0.85
                                        0.9577,0.9451,0.8146,0.8548/
   data (ssa_lut(1,ib,4),ib=1,N_BANDS) /0.7298,0.5666,0.9030,0.9049,0.88
                                        0.9677,0.9576,0.8476,0.8578/
   data (ssa_lut(1,ib,5),ib=1,N_BANDS) /0.7010,0.5606,0.9312,0.9288,0.91
                                        0.9772,0.9699,0.8829,0.8590/
   data (ssa_lut(1,ib,6),ib=1,N_BANDS) /0.6933,0.5620,0.9465,0.9393,0.93
                                        0.9813,0.9750,0.8980,0.8594/
   data (ssa_lut(1,ib,7),ib=1,N_BANDS) /0.6842,0.5843,0.9597,0.9488,0.94
                                        0.9864,0.9794,0.9113,0.8648/
   data (ssa_lut(1,ib,8),ib=1,N_BANDS) /0.6786,0.5897,0.9658,0.9522,0.95
                                        0.9883,0.9835,0.9236,0.8618/

   ! aer_type = 2: urban (SF79)
   data (ssa_lut(2,ib,1),ib=1,N_BANDS) /0.4063,0.3663,0.4093,0.4205,0.44
                                        0.6442,0.6408,0.6105,0.4094/
   data (ssa_lut(2,ib,2),ib=1,N_BANDS) /0.4113,0.3654,0.4215,0.4330,0.46
                                        0.6542,0.6507,0.6205,0.4196/
   data (ssa_lut(2,ib,3),ib=1,N_BANDS) /0.4500,0.3781,0.4924,0.5050,0.52
                                        0.7308,0.7027,0.6772,0.4820/
   data (ssa_lut(2,ib,4),ib=1,N_BANDS) /0.5075,0.4139,0.5994,0.6127,0.63
                                        0.7821,0.7762,0.7454,0.5709/
   data (ssa_lut(2,ib,5),ib=1,N_BANDS) /0.5596,0.4570,0.7009,0.7118,0.73
                                        0.8406,0.8337,0.8036,0.6525/
   data (ssa_lut(2,ib,6),ib=1,N_BANDS) /0.6008,0.4971,0.7845,0.7906,0.80
                                        0.8815,0.8739,0.8455,0.7179/
   data (ssa_lut(2,ib,7),ib=1,N_BANDS) /0.6401,0.5407,0.8681,0.8664,0.87
                                        0.9182,0.9105,0.8849,0.7796/
   data (ssa_lut(2,ib,8),ib=1,N_BANDS) /0.6567,0.5618,0.9073,0.9077,0.91
                                        0.9355,0.9278,0.9039,0.8040/

   ! aer_type = 3 : maritime (SF79)
   data (ssa_lut(3,ib,1),ib=1,N_BANDS) /0.9697,0.9183,0.9749,0.9820,0.97
                                        0.9826,0.9723,0.8763,0.9716/
   data (ssa_lut(3,ib,2),ib=1,N_BANDS) /0.9070,0.8491,0.9730,0.9816,0.98
                                        0.9838,0.9744,0.8836,0.9546/
   data (ssa_lut(3,ib,3),ib=1,N_BANDS) /0.8378,0.7761,0.9797,0.9827,0.98
                                        0.9871,0.9791,0.9006,0.9348/
   data (ssa_lut(3,ib,4),ib=1,N_BANDS) /0.7866,0.7249,0.9890,0.9822,0.98
                                        0.9933,0.9887,0.9393,0.9204/
   data (ssa_lut(3,ib,5),ib=1,N_BANDS) /0.7761,0.7164,0.9959,0.9822,0.98
                                        0.9951,0.9922,0.9538,0.9152/
   data (ssa_lut(3,ib,6),ib=1,N_BANDS) /0.7671,0.7114,0.9902,0.9786,0.98
                                        0.9964,0.9943,0.9644,0.9158/
   data (ssa_lut(3,ib,7),ib=1,N_BANDS) /0.7551,0.7060,0.9890,0.9743,0.98
                                        0.9978,0.9964,0.9757,0.9122/
   data (ssa_lut(3,ib,8),ib=1,N_BANDS) /0.7439,0.7000,0.9870,0.9695,0.97
                                        0.9984,0.9975,0.9825,0.9076/

   do j=jts,jte
      do i=its,ite
         do k=kts,kte
            ! common part of the Lagrange's interpolator
            !   only depends on the relative humidity value
            ii=1
            do while ( (ii.le.N_RH) .and. (rh(i,k,j).gt.rhs(ii)) )
               ii=ii+1
            end do
            imin=max(1,ii-N_INT_POINTS/2-1)
            imax=min(N_RH,ii+N_INT_POINTS/2)

            do ib=1,N_BANDS
               ssaaer(i,k,j,ib)=0.
               do jj=imin,imax
                  lj=1.
                  do kk=imin,imax
                     if (kk.ne.jj) lj=lj*(rh(i,k,j)-rhs(kk))/(rhs(jj)-rh
                  end do
                  ssaaer(i,k,j,ib)=ssaaer(i,k,j,ib)+lj*ssa_lut(aer_type,
               end do
            end do
         end do
      end do
   end do
end subroutine calc_spectral_ssa_rrtmg_sw

subroutine calc_spectral_asy_rrtmg_sw(ims,ime,jms,jme,kms,kme,  &
                                      its,ite,jts,jte,kts,kte,  &
                                      rh,aer_type,              &
                                      asyaer                    )
   implicit none
   
   ! constants
   integer, parameter :: N_AER_TYPES=3
   integer, parameter :: N_RH=8
   integer, parameter :: N_BANDS=14
   integer, parameter :: N_INT_POINTS=4

   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   integer, intent(in) :: aer_type
   real, dimension(ims:ime, kms:kme, jms:jme),            intent(in)    
   real, dimension(ims:ime, kms:kme, jms:jme, 1:N_BANDS), intent(inout) 

   ! local variables
   integer :: i,j,k,kk,ib,imax,imin,ii,jj
   real    :: rhs(N_RH),lj
   real    :: asy_lut(N_AER_TYPES,N_BANDS,N_RH)

   ! relative humidity steps
   data (rhs(i),i=1,8) /0.,50.,70.,80.,90.,95.,98.,99./

   ! aer_type = 1 : rural (SF79)
   data (asy_lut(1,ib,1),ib=1,N_BANDS) /0.7444,0.7711,0.7306,0.7103,0.66
                                        0.6630,0.6748,0.7208,0.7419/
   data (asy_lut(1,ib,2),ib=1,N_BANDS) /0.7444,0.7747,0.7314,0.7110,0.67
                                        0.6680,0.6799,0.7244,0.7436/
   data (asy_lut(1,ib,3),ib=1,N_BANDS) /0.7438,0.7845,0.7341,0.7137,0.67
                                        0.6790,0.6896,0.7300,0.7477/
   data (asy_lut(1,ib,4),ib=1,N_BANDS) /0.7336,0.7934,0.7425,0.7217,0.69
                                        0.7139,0.7218,0.7495,0.7574/
   data (asy_lut(1,ib,5),ib=1,N_BANDS) /0.7111,0.7865,0.7384,0.7198,0.69
                                        0.7427,0.7489,0.7644,0.7547/
   data (asy_lut(1,ib,6),ib=1,N_BANDS) /0.7009,0.7828,0.7366,0.7196,0.70
                                        0.7542,0.7593,0.7692,0.7522/
   data (asy_lut(1,ib,7),ib=1,N_BANDS) /0.7226,0.8127,0.7621,0.7434,0.72
                                        0.7688,0.7719,0.7756,0.7706/
   data (asy_lut(1,ib,8),ib=1,N_BANDS) /0.7296,0.8219,0.7651,0.7513,0.74
                                        0.7771,0.7789,0.7790,0.7760/

   ! aer_type = 2: urban (SF79)
   data (asy_lut(2,ib,1),ib=1,N_BANDS) /0.7399,0.7372,0.7110,0.6916,0.65
                                        0.6910,0.7124,0.7538,0.7395/
   data (asy_lut(2,ib,2),ib=1,N_BANDS) /0.7400,0.7419,0.7146,0.6952,0.66
                                        0.6974,0.7180,0.7575,0.7432/
   data (asy_lut(2,ib,3),ib=1,N_BANDS) /0.7363,0.7614,0.7303,0.7100,0.68
                                        0.7255,0.7430,0.7735,0.7580/
   data (asy_lut(2,ib,4),ib=1,N_BANDS) /0.7180,0.7701,0.7358,0.7163,0.69
                                        0.7553,0.7681,0.7862,0.7623/
   data (asy_lut(2,ib,5),ib=1,N_BANDS) /0.7013,0.7733,0.7374,0.7203,0.70
                                        0.7739,0.7827,0.7906,0.7596/
   data (asy_lut(2,ib,6),ib=1,N_BANDS) /0.6922,0.7773,0.7404,0.7264,0.71
                                        0.7851,0.7909,0.7918,0.7562/
   data (asy_lut(2,ib,7),ib=1,N_BANDS) /0.6928,0.7875,0.7491,0.7393,0.73
                                        0.7944,0.7970,0.7912,0.7555/
   data (asy_lut(2,ib,8),ib=1,N_BANDS) /0.7021,0.7989,0.7590,0.7512,0.76
                                        0.7988,0.7994,0.7906,0.7600/

   ! aer_type = 3 : maritime (SF79)
   data (asy_lut(3,ib,1),ib=1,N_BANDS) /0.6620,0.7011,0.7111,0.7068,0.69
                                        0.6863,0.6940,0.7245,0.6719/
   data (asy_lut(3,ib,2),ib=1,N_BANDS) /0.6880,0.7394,0.7297,0.7240,0.71
                                        0.6952,0.7035,0.7356,0.6977/
   data (asy_lut(3,ib,3),ib=1,N_BANDS) /0.7266,0.7970,0.7666,0.7593,0.75
                                        0.7212,0.7265,0.7519,0.7340/
   data (asy_lut(3,ib,4),ib=1,N_BANDS) /0.7683,0.8608,0.8120,0.8030,0.78
                                        0.7726,0.7767,0.7884,0.7768/
   data (asy_lut(3,ib,5),ib=1,N_BANDS) /0.7776,0.8727,0.8182,0.8083,0.79
                                        0.7899,0.7918,0.7969,0.7870/
   data (asy_lut(3,ib,6),ib=1,N_BANDS) /0.7878,0.8839,0.8231,0.8130,0.80
                                        0.8025,0.8035,0.8055,0.7956/
   data (asy_lut(3,ib,7),ib=1,N_BANDS) /0.8005,0.8957,0.8273,0.8179,0.81
                                        0.8143,0.8174,0.8174,0.8042/
   data (asy_lut(3,ib,8),ib=1,N_BANDS) /0.8104,0.9034,0.8294,0.8212,0.81
                                        0.8239,0.8265,0.8246,0.8095/

   do j=jts,jte
      do i=its,ite
         do k=kts,kte
            ! common part of the Lagrange's interpolator
            !   only depends on the relative humidity value
            ii=1
            do while ( (ii.le.N_RH) .and. (rh(i,k,j).gt.rhs(ii)) )
               ii=ii+1
            end do
            imin=max(1,ii-N_INT_POINTS/2-1)
            imax=min(N_RH,ii+N_INT_POINTS/2)

            do ib=1,N_BANDS
               asyaer(i,k,j,ib)=0.
               do jj=imin,imax
                  lj=1.
                  do kk=imin,imax
                     if (kk.ne.jj) lj=lj*(rh(i,k,j)-rhs(kk))/(rhs(jj)-rh
                  end do
                  asyaer(i,k,j,ib)=asyaer(i,k,j,ib)+lj*asy_lut(aer_type,
               end do
            end do
         end do
      end do
   end do
end subroutine calc_spectral_asy_rrtmg_sw

subroutine aod_profiler(ht,dz8w,taod550,n_bands,   &
                        ims,ime,jms,jme,kms,kme,   &
                        its,ite,jts,jte,kts,kte,   &
                        aod550                     &
                                                   )
   use module_wrf_error , only : wrf_err_message
   
   implicit none
   
   ! constants
   real, parameter :: scale_height=2500. ! meters

   ! I/O variables
   integer, intent(in) :: n_bands
   integer, intent(in) :: ims,ime,jms,jme,kms,kme, &
                          its,ite,jts,jte,kts,kte
   real, dimension( ims:ime, jms:jme),            intent(in) :: ht
   real, dimension( ims:ime, kms:kme, jms:jme ),  intent(in) :: dz8w
   real, dimension( ims:ime, jms:jme, 1:n_bands), intent(in) :: taod550
   real, dimension( ims:ime, kms:kme, jms:jme, 1:n_bands ), intent(inout

   ! local variables
   real, dimension(its:ite,kts:kte) :: z2d,aod5502d
   real, dimension(its:ite)         :: htoa
   real :: aod_scale
   real :: aod_acum
   integer :: i,j,k,nb

   ! input variables from driver are defined such as kms is sfc and
   ! kme is toa. Equivalently, kts is sfc and kte is toa
   do j=jts,jte
      ! heigth profile
      !   kts=surface, kte=toa
      do i=its,ite
         z2d(i,kts)=ht(i,j)+0.5*dz8w(i,kts,j)
         do k=kts+1,kte
            z2d(i,k)=z2d(i,k-1)+0.5*(dz8w(i,k-1,j)+dz8w(i,k,j))
         end do
         htoa(i)=z2d(i,kte)+0.5*dz8w(i,kte,j)
      end do

      do nb=1,n_bands
         ! AOD exponential profile
         do i=its,ite
            aod_scale=taod550(i,j,nb)/(scale_height*(exp(-ht(i,j)/scale_
            do k=kts,kte
               aod550(i,k,j,nb)=aod_scale*dz8w(i,k,j)*exp(-z2d(i,k)/scal
            end do
         end do 
      end do ! nb-loop
   end do ! j-loop
end subroutine aod_profiler

subroutine calc_relative_humidity(p,t3d,qv3d,                 &
                                  ims,ime,jms,jme,kms,kme,    &
                                  its,ite,jts,jte,kts,kte,    &
                                  rh                          )
   implicit none
   
   ! I/O variables
   integer, intent(in) :: ims,ime,jms,jme,kms,kme,its,ite,jts,jte,kts,kt
   ! Naming convention: 8~at => p8w reads as "p-at-w" (w=full levels)
   real, dimension(ims:ime, kms:kme, jms:jme), intent(in)    :: p,    & 
                                                                t3d,  & 
                                                                qv3d    
   real, dimension(ims:ime, kms:kme, jms:jme), intent(inout) :: rh      

   ! local variables
   real    :: tc,rv,es,e
   integer :: i,j,k

   do j=jts,jte
      do i=its,ite
         do k=kts,kte                               ! only calculations 
            tc=t3d(i,k,j)-273.15                    ! temperature (C)
            rv=max(0.,qv3d(i,k,j))                  ! water vapor mixing
            es=6.112*exp((17.6*tc)/(tc+243.5))      ! saturation vapor p
            e =0.01*rv*p(i,k,j)/(rv+0.62197)        ! vapor pressure, hP
                                                    ! rv=eps * e/(p-e) -
            rh(i,k,j)=min(99.,max(0.,100.*e/es))    ! relative humidity 
         end do
      end do
   end do
end subroutine calc_relative_humidity

end module module_ra_aerosol

