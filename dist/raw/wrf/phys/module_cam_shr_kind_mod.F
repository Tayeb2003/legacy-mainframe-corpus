#define WRF_PORT
#define MODAL_AERO
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov
!-----------------------------------------------------------------------
! Based on csm_share/shr/shr_kind_mod.F90 from CAM
! Ported to WRF by William.Gustafson@pnl.gov, Nov. 2009
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov
!-----------------------------------------------------------------------
!=======================================================================
! SVN $Id: shr_kind_mod.F90 11926 2008-09-25 21:10:40Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/csm_share/branch_tags/c
!=======================================================================

MODULE shr_kind_mod

   !--------------------------------------------------------------------
   ! precision/kind constants add data public
   !--------------------------------------------------------------------
   public
   integer,parameter :: SHR_KIND_R8 = selected_real_kind(12) ! 8 byte re
   integer,parameter :: SHR_KIND_R4 = selected_real_kind( 6) ! 4 byte re
   integer,parameter :: SHR_KIND_RN = kind(1.0)              ! native re
   integer,parameter :: SHR_KIND_I8 = selected_int_kind (13) ! 8 byte in
   integer,parameter :: SHR_KIND_I4 = selected_int_kind ( 6) ! 4 byte in
   integer,parameter :: SHR_KIND_IN = kind(1)                ! native in
   integer,parameter :: SHR_KIND_CS = 80                     ! short cha
   integer,parameter :: SHR_KIND_CL = 256                    ! long char
   integer,parameter :: SHR_KIND_CX = 512                    ! extra-lon

END MODULE shr_kind_mod
