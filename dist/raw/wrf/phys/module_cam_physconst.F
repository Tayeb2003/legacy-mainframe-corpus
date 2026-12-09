#define WRF_PORT
#define MODAL_AERO
!-----------------------------------------------------------------------
! Based on physconst.F90 from CAM
! Ported to WRF by William.Gustafson@pnl.gov, Nov. 2009
! Updated to version from CESM 1.0.1 Nov. 2010
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov
!-----------------------------------------------------------------------
module physconst

   ! Physical constants.  Use CCSM shared values whenever available.

   use shr_kind_mod, only: r8 => shr_kind_r8
   use shr_const_mod, only: shr_const_g,      shr_const_stebol, shr_cons
                            shr_const_mwdair, shr_const_rdair,  shr_cons
                            shr_const_latice, shr_const_latvap, shr_cons
                            shr_const_rhofw,  shr_const_cpwv,   shr_cons
                            shr_const_karman, shr_const_pstd,   shr_cons
                            shr_const_avogad, shr_const_boltz,  shr_cons
                            shr_const_rwv,    shr_const_zvir,   shr_cons
                            shr_const_rearth, shr_const_sday,   shr_cons
                            shr_const_spval         
   implicit none
   private
   public  :: physconst_readnl
   save
   ! Constants based off share code or defined in physconst
   real(r8), public, parameter :: avogad      = shr_const_avogad     ! A
   real(r8), public, parameter :: boltz       = shr_const_boltz      ! B
   real(r8), public, parameter :: cday        = shr_const_cday       ! s
   real(r8), public, parameter :: cpair       = shr_const_cpdair     ! s
   real(r8), public, parameter :: cpliq       = shr_const_cpfw       ! s
   real(r8), public, parameter :: karman      = shr_const_karman     ! V
   real(r8), public, parameter :: latice      = shr_const_latice     ! L
   real(r8), public, parameter :: latvap      = shr_const_latvap     ! L
   real(r8), public, parameter :: pi          = shr_const_pi         ! 3
   real(r8), public, parameter :: pstd        = shr_const_pstd       ! S
   real(r8), public, parameter :: r_universal = shr_const_rgas       ! U
   real(r8), public, parameter :: rhoh2o      = shr_const_rhofw      ! D
   real(r8), public, parameter :: spval       = shr_const_spval      !sp
   real(r8), public, parameter :: stebol      = shr_const_stebol     ! S

   real(r8), public, parameter :: c0          = 2.99792458e8_r8      ! S
   real(r8), public, parameter :: planck      = 6.6260755e-34_r8     ! P

   ! Molecular weights
   real(r8), public, parameter :: mwco2       =  44._r8             ! mo
   real(r8), public, parameter :: mwn2o       =  44._r8             ! mo
   real(r8), public, parameter :: mwch4       =  16._r8             ! mo
   real(r8), public, parameter :: mwf11       = 136._r8             ! mo
   real(r8), public, parameter :: mwf12       = 120._r8             ! mo
   real(r8), public, parameter :: mwo3        =  48._r8             ! mo
   real(r8), public, parameter :: mwso2       =  64._r8
   real(r8), public, parameter :: mwso4       =  96._r8
   real(r8), public, parameter :: mwh2o2      =  34._r8
   real(r8), public, parameter :: mwdms       =  62._r8


   ! modifiable physical constants for aquaplanet

   real(r8), public           :: gravit       = shr_const_g     ! gravit
   real(r8), public           :: sday         = shr_const_sday  ! sec in
   real(r8), public           :: mwh2o        = shr_const_mwwv  ! molecu
   real(r8), public           :: cpwv         = shr_const_cpwv  ! specif
   real(r8), public           :: mwdry        = shr_const_mwdair! molecu
   real(r8), public           :: rearth       = shr_const_rearth! radius
   real(r8), public           :: tmelt        = shr_const_tkfrz ! Freezi

!---------------  Variables below here are derived from those above ----

   real(r8), public           :: rga          = 1._r8/shr_const_g       
   real(r8), public           :: ra           = 1._r8/shr_const_rearth  
   real(r8), public           :: omega        = 2.0_R8*shr_const_pi/shr_
   real(r8), public           :: rh2o         = shr_const_rgas/shr_const
   real(r8), public           :: rair         = shr_const_rdair   ! Dry 
   real(r8), public           :: epsilo       = shr_const_mwwv/shr_const
   real(r8), public           :: zvir         = (shr_const_rwv/shr_const
   real(r8), public           :: cpvir        = (shr_const_cpwv/shr_cons
   real(r8), public           :: rhodair      = shr_const_pstd/(shr_cons
   real(r8), public           :: cappa        = (shr_const_rgas/shr_cons
   real(r8), public           :: ez           ! Coriolis expansion coeff
   real(r8), public           :: Cpd_on_Cpv   = shr_const_cpdair/shr_con
                         
!=======================================================================
contains
!=======================================================================

   ! Read namelist variables.
   subroutine physconst_readnl(nlfile)
#ifndef WRF_PORT
      use namelist_utils,  only: find_group_name
      use units,           only: getunit, freeunit
      use mpishorthand
      use spmd_utils,      only: masterproc
      use abortutils,      only: endrun
      use cam_logfile,     only: iulog
#endif   
      character(len=*), intent(in) :: nlfile  ! filepath for file contai
#ifndef WRF_PORT
      ! Local variables
      integer :: unitn, ierr
      character(len=*), parameter :: subname = 'physconst_readnl'
      logical       newg, newsday, newmwh2o, newcpwv, newmwdry, newreart

      ! Physical constants needing to be reset (ie. for aqua planet expe
      namelist /physconst_nl/  cpwv, gravit, mwdry, mwh2o, rearth, sday,

      !-----------------------------------------------------------------

      if (masterproc) then
         unitn = getunit()
         open( unitn, file=trim(nlfile), status='old' )
         call find_group_name(unitn, 'physconst_nl', status=ierr)
         if (ierr == 0) then
            read(unitn, physconst_nl, iostat=ierr)
            if (ierr /= 0) then
               call endrun(subname // ':: ERROR reading namelist')
            end if
         end if
         close(unitn)
         call freeunit(unitn)
      end if

#ifdef SPMD
      ! Broadcast namelist variables
      call mpibcast(cpwv,      1,                   mpir8,   0, mpicom)
      call mpibcast(gravit,    1,                   mpir8,   0, mpicom)
      call mpibcast(mwdry,     1,                   mpir8,   0, mpicom)
      call mpibcast(mwh2o,     1,                   mpir8,   0, mpicom)
      call mpibcast(rearth,    1,                   mpir8,   0, mpicom)
      call mpibcast(sday,      1,                   mpir8,   0, mpicom)
      call mpibcast(tmelt,     1,                   mpir8,   0, mpicom)
#endif


      
      newg     =  gravit .ne. shr_const_g 
      newsday  =  sday   .ne. shr_const_sday
      newmwh2o =  mwh2o  .ne. shr_const_mwwv
      newcpwv  =  cpwv   .ne. shr_const_cpwv
      newmwdry =  mwdry  .ne. shr_const_mwdair
      newrearth=  rearth .ne. shr_const_rearth
      newtmelt =  tmelt  .ne. shr_const_tkfrz
      
      
      
      if (newg .or. newsday .or. newmwh2o .or. newcpwv .or. newmwdry .or
         if (masterproc) then
            write(iulog,*)'*********************************************
#ifdef WRF_PORT
            call wrf_message(iulog)
#endif 
            write(iulog,*)'***    New Physical Constant Values set via n
#ifdef WRF_PORT
            call wrf_message(iulog)
#endif 
            write(iulog,*)'***                                          
#ifdef WRF_PORT
            call wrf_message(iulog)
#endif 
            write(iulog,*)'***    Physical Constant    Old Value        
#ifdef WRF_PORT
            call wrf_message(iulog)
#endif 
            if (newg)       write(iulog,*)'***       GRAVITY   ',shr_con
            if (newsday)    write(iulog,*)'***       SDAY      ',shr_con
            if (newmwh2o)   write(iulog,*)'***       MWH20     ',shr_con
            if (newcpwv)    write(iulog,*)'***       CPWV      ',shr_con
            if (newmwdry)   write(iulog,*)'***       MWDRY     ',shr_con
            if (newrearth)  write(iulog,*)'***       REARTH    ',shr_con
            if (newtmelt)   write(iulog,*)'***       TMELT     ',shr_con
            write(iulog,*)'*********************************************
#ifdef WRF_PORT
            call wrf_message(iulog)
#endif 
         end if
         rga         = 1._r8/gravit 
         ra          = 1._r8/rearth
         omega       = 2.0_R8*pi/sday
         cpvir       = cpwv/cpair - 1._r8
         epsilo      = mwh2o/mwdry      
         
         !  rair and rh2o have to be defined before any of the variables
         
         rair        = r_universal/mwdry
         rh2o        = r_universal/mwh2o  
         
         cappa       = rair/cpair       
         rhodair     = pstd/(rair*tmelt)
         zvir        =  (rh2o/rair)-1.0_R8
         ez          = omega / sqrt(0.375_r8)
         Cpd_on_Cpv  = cpair/cpwv
         
      else	
         ez          = omega / sqrt(0.375_r8)
      end if
#endif     
    end subroutine physconst_readnl
  end module physconst
