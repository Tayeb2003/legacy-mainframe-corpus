  module module_mosaic_aerchem_intr


  implicit none


  contains


  !---------------------------------------------------------------------
  subroutine aerchemistry(                                    &
     idiagbb_host,                                            & !intent-
     hostgridinfo, it_host, it_mosaic, dtchem_in,             & !intent-
     pr_atm, rh, te, cair_mol_m3, cair_mol_cc, swdownbox,     &
     jaerosolstate, jaerosolstate_bgn, jhyst_leg,             & !intent-
     rbox, dp_dry_a, dp_wet_a, sigmag_a,                      & 
     gas_avg, gas_netprod_otrproc,                            & 
     mass_dry_a_bgn, mass_dry_a, dens_dry_a_bgn, dens_dry_a,  &
     aH2O_a, gam_ratio, iter_mesa_out                         ) !intent-
!
! *** eventually need to pass some performance stats back to mosaic driv
!
  use module_data_mosaic_kind, only: r8
  use module_data_mosaic_main, only: &
       m_partmc_mosaic, ntot_max, ntot_used
  use module_data_mosaic_aero, only : &
       mosaic_vars_aa_type, &
       dens_aer_mac, &
       mw_aer_mac, mw_comp_a, msectional, msize_framework, &
       naer, nbin_a, nbin_a_max, ngas_aerchtot, ngas_volatile, &
       nmax_astem, nmax_mesa, nsalt, &
       use_cam5mam_soa_params, use_cam5mam_accom_coefs
  use module_mosaic_box_aerchem, only: mosaic_box_aerchemistry


  !Subroutine arguments
  integer,  intent(in)  :: idiagbb_host
  integer,  intent(in)  :: hostgridinfo(6), it_host, it_mosaic
  real(r8), intent(in)  :: dtchem_in, pr_atm, rh, te, cair_mol_m3, cair_

  integer, intent(inout),  dimension(nbin_a_max) :: jaerosolstate, jaero
  integer, intent(inout),  dimension(nbin_a_max) :: jhyst_leg

  real(r8), intent(inout), dimension(ntot_used)     :: rbox
  real(r8), intent(inout), dimension(nbin_a_max)    :: dp_dry_a, dp_wet_
  real(r8), intent(inout), dimension(ngas_aerchtot) :: gas_avg  ! averag
  real(r8), intent(inout), dimension(ngas_aerchtot) :: gas_netprod_otrpr
            ! gas_netprod_otrproc = gas net production rate from other p
            !    such as gas-phase chemistry and emissions (nmol/m3/s)
            ! NOTE - currently in the mosaic box model, gas_netprod_otrp
            !        species, so mosaic_aerchemistry does not apply prod
  real(r8), intent(inout), dimension(nbin_a_max)    :: mass_dry_a_bgn, m
  real(r8), intent(inout), dimension(nbin_a_max)    :: dens_dry_a_bgn, d

  integer,  intent(out),   dimension(nbin_a_max)    :: iter_mesa_out
  real(r8), intent(out),   dimension(nbin_a_max)    :: aH2O_a, gam_ratio

  !Local variables
  character(len=250) :: infile, tmp_str

  logical :: debug_mosaic = .false.

  integer :: ierr, ibin, igas, iaer, istate, iaer_in, istate_in, ibin_in
  integer :: ierror_grp1, ierror_grp2, istop_mosaic_error_grp1, istop_mo
  integer :: mcall_load_mosaic_parameters, mcall_print_aer_in
  integer :: n
  integer :: unitn

  real(r8) :: dtchem, RH_pc, aH2O, P_atm, T_K, aer_tmp
  real(r8), dimension(naer,3,nbin_a_max) :: aer
  real(r8), dimension(ngas_aerchtot)     :: gas
  real(r8), dimension(nbin_a_max)        :: num_a, water_a, water_a_hyst
  real(r8), dimension(naer)              :: kappa_nonelectro
  real(r8)                               :: uptkrate_h2so4  ! rate of h2

  real(r8)                               :: xsv_misc(5)
  real(r8), dimension(naer,3,nbin_a_max) :: xsv_aer
  real(r8), dimension(ngas_aerchtot)     :: xsv_gas, xsv_gasavg, xsv_gas
  real(r8), dimension(nbin_a_max)        :: xsv_num, xsv_water, xsv_dpdr
  integer,  dimension(nbin_a_max)        :: jsv_jhyst, jsv_jstate

  type (mosaic_vars_aa_type) :: mosaic_vars_aa


  dtchem      = dtchem_in
  RH_pc       = RH                                    ! RH(%)
  aH2O        = 0.01_r8*RH_pc                         ! aH2O (aerosol wa
  P_atm       = pr_atm                                ! P(atm)
  T_K         = te                                    ! T(K)

  ! for box model
  !    on first time step, call load_mosaic_parameters and call print_ae
  !    after first time step, just call print_aer once
  ! for cam5 or wrfchem, this routine will loop over multiple grid boxes
  !    call load_mosaic_parameters for first grid box (and all time step
  !    call print_aer never
  if (it_mosaic <= 1) then
     mcall_load_mosaic_parameters = 1
     mcall_print_aer_in = 2
  else
     mcall_load_mosaic_parameters = 0
     mcall_print_aer_in = 1
  end if

  call set_kappa_nonelectro( kappa_nonelectro )

  ! map variables from rbox (and other) arrays to mosaic aerchem working
  call map_mosaic_species_aerchem_box( 0, jaerosolstate,  &          
       rbox, aer, gas, jhyst_leg, num_a, Dp_dry_a,        &
       sigmag_a, water_a, water_a_hyst, cair_mol_m3       )

  
  ! save values for possible dump
  xsv_misc(1) = ah2o
  xsv_misc(2) = t_k
  xsv_misc(3) = p_atm
  xsv_misc(4) = rh_pc
  xsv_misc(5) = dtchem
  xsv_num(1:nbin_a_max)    = num_a(1:nbin_a_max)
  xsv_water(1:nbin_a_max)  = water_a(1:nbin_a_max)
  xsv_dpdry(1:nbin_a_max)  = dp_dry_a(1:nbin_a_max)
  xsv_dpwet(1:nbin_a_max)  = dp_wet_a(1:nbin_a_max)
  xsv_sigmag(1:nbin_a_max) = sigmag_a(1:nbin_a_max)
  jsv_jhyst(1:nbin_a_max)  = jhyst_leg(1:nbin_a_max)
  jsv_jstate(1:nbin_a_max) = jaerosolstate(1:nbin_a_max)
  xsv_gas(1:ngas_aerchtot)     = gas(1:ngas_aerchtot)
  xsv_gasavg(1:ngas_aerchtot)  = gas_avg(1:ngas_aerchtot)
  xsv_gasprod(1:ngas_aerchtot) = gas_netprod_otrproc(1:ngas_aerchtot)
  xsv_aer(1:naer,1:3,1:nbin_a_max) = aer(1:naer,1:3,1:nbin_a_max)


  !BSINGH - Following block is introduced to reproduce errors Mosaic
  !         model encounters in other models (CAM,WRF etc.). This block 
  !         all the information which is going into the mosaic box (inte
  !         intent-inouts). It is a binary read to preserve the accuracy
  if(debug_mosaic) then
     call wrf_error_fatal( 'module_mosaic_aerchem_intr - debug_mosaic mu

     ! set these control variables
     use_cam5mam_soa_params  = 1
     use_cam5mam_accom_coefs = 1

     !Read a binary file which has all the inputs to the mosaic box
     !and stop the model
     
     unitn = 101
     infile = 'mosaic_error_48.bin'
     open( unitn, file=trim(infile), status='old', form='unformatted', C
     
     read(unitn)aH2O
     read(unitn)T_K
     read(unitn)P_atm
     read(unitn)RH_pc
     read(unitn)dtchem
     
     do ibin = 1, nbin_a_max
        read(unitn)num_a(ibin),water_a(ibin),Dp_dry_a(ibin),        &
             sigmag_a(ibin),dp_wet_a(ibin),jhyst_leg(ibin),          &
             jaerosolstate(ibin)
     end do
     
     do igas = 1, ngas_aerchtot
        if (igas <= ngas_volatile) then
           read(unitn) gas(igas), gas_avg(igas), gas_netprod_otrproc(iga
        else
           gas(igas) = 0.0 ; gas_avg(igas) = 0.0 ; gas_netprod_otrproc(i
        end if
     enddo
     
     do ibin = 1, nbin_a_max
        do istate = 1, 3
           do iaer = 1 , naer
              read(unitn)iaer_in,istate_in,ibin_in, aer_tmp
              aer(iaer_in,istate_in,ibin_in) = aer_tmp                  
           end do
        end do
     end do
     close(unitn)

  endif
  !BSINGH -----xxx ENDS reading file for debugging mosaic xxxx----
  


  ! calculate gas-aerosol exchange over timestep dtchem
  ! (during this calculation there is no transfer of particles between b

 ! aH2O = 0.999 ! min(0.99, aH2O)	! RAZ 2/14/2014
 ! RH_pc = 99.9


  allocate( mosaic_vars_aa%iter_mesa(nbin_a_max), stat=ierr )
  if (ierr /= 0) then
     call wrf_error_fatal('*** subr aerchemistry - allocate error for mo
  end if
  mosaic_vars_aa%it_host = it_host
  mosaic_vars_aa%it_mosaic = it_mosaic
  mosaic_vars_aa%hostgridinfo(1:6) = hostgridinfo(1:6)
  mosaic_vars_aa%idiagbb_host = idiagbb_host
  mosaic_vars_aa%f_mos_fail = -1
  mosaic_vars_aa%isteps_astem = 0
  mosaic_vars_aa%isteps_astem_max = 0
  mosaic_vars_aa%jastem_call = 0
  mosaic_vars_aa%jastem_fail = -1
  mosaic_vars_aa%jmesa_call = 0
  mosaic_vars_aa%jmesa_fail = 0
  mosaic_vars_aa%niter_mesa_max = 0
  mosaic_vars_aa%nmax_astem = nmax_astem
  mosaic_vars_aa%nmax_mesa = nmax_mesa
  mosaic_vars_aa%fix_astem_negative = 0
  mosaic_vars_aa%fix_astem_negative = 1
  !BSINGH - flag_itr_kel becomes true when kelvin iteration in mdofule_m
  mosaic_vars_aa%flag_itr_kel = .false.
  !BSINGH - zero_water_flag becomes .true. if water is zero in liquid ph
  mosaic_vars_aa%zero_water_flag = .false.
  mosaic_vars_aa%cumul_steps_astem = 0.0_r8
  mosaic_vars_aa%niter_mesa = 0.0_r8
  mosaic_vars_aa%xnerr_astem_negative(:,:) = 0.0_r8
  mosaic_vars_aa%iter_mesa(1:nbin_a_max) = 0
  mosaic_vars_aa%swdown = swdownbox


  call mosaic_box_aerchemistry(              aH2O,               T_K,   
       P_atm,                  RH_pc,        dtchem,                    
       mcall_load_mosaic_parameters,         mcall_print_aer_in, sigmag_
       kappa_nonelectro,                                                
       jaerosolstate,          aer,                                     
       num_a,                  water_a,      gas,                       
       gas_avg,                gas_netprod_otrproc,              Dp_dry_
       dp_wet_a,               jhyst_leg,                               
       mosaic_vars_aa,                                                  
       mass_dry_a_bgn,         mass_dry_a,                              
       dens_dry_a_bgn,         dens_dry_a,   water_a_hyst,       aH2O_a,
       uptkrate_h2so4,         gam_ratio,    jaerosolstate_bgn          


     istop_mosaic_error_grp1 = 0
     istop_mosaic_error_grp2 = 0
     ierror_grp1 = 0
     ierror_grp2 = 0

! if (jASTEM_fail > 0 .or. zero_water_flag .or. f_mos_fail > 0 ) then
  if (mosaic_vars_aa%jastem_fail > 0 .or. mosaic_vars_aa%zero_water_flag
     !Write error message and stop the model.
     print '(2a/8i12)', '*** subr aerchemistry - ', &
        'astem_fail or zero_water error', &
        it_host, it_mosaic, hostgridinfo(1:6)
     write(tmp_str,*) 'Error in Mosaic,jASTEM_fail= ', mosaic_vars_aa%jA
        ' zero_water_flag: ', mosaic_vars_aa%zero_water_flag, &
        '  f_mos_fail:', mosaic_vars_aa%f_mos_fail
     print*, trim(adjustl(tmp_str))
     ierror_grp1 = 1
  endif

  iter_mesa_out(1:nbin_a_max) = mosaic_vars_aa%iter_mesa(1:nbin_a_max)

  if ( sum(mosaic_vars_aa%xnerr_astem_negative(:,:)) > 0.0_r8 ) then
     print '(2a/8i12)', '*** subr aerchemistry - ', &
        'astem_negative error', &
        it_host, it_mosaic, hostgridinfo(1:6)
     do n = 1, 4
        print '(i2,1p,5e10.2)', n, mosaic_vars_aa%xnerr_astem_negative(:
     end do
     ierror_grp2 = 1
  end if

  if ( it_mosaic <= 3       .and.  hostgridinfo(2) == 1 .and. &
       hostgridinfo(3) == 1 .and.  hostgridinfo(4) == 1 ) then
     print '(2a/8i12)', '*** subr aerchemistry - ', &
        'artificial error', &
        it_host, it_mosaic, hostgridinfo(1:6)
     do n = 1, 4
        print '(i2,1p,5e10.2)', n, mosaic_vars_aa%xnerr_astem_negative(:
     end do
     ierror_grp2 = 1
  end if

  if (ierror_grp1 > 0 .or. ierror_grp2 > 0) then
     ! dump initial and final/current values for offline debugging
     print '(a)', 'naer, nbin, ngas'
     print '(8i14      )', naer, nbin_a, ngas_aerchtot
     print '(a)', 'jhyst'
     print '(8i14      )', jsv_jhyst(1:nbin_a)
     print '(8i14      )', jhyst_leg(1:nbin_a)
     print '(a)', 'jstate'
     print '(8i14      )', jsv_jstate(1:nbin_a)
     print '(8i14      )', jaerosolstate(1:nbin_a)
     print '(a)', 'misc'
     print '(1p,4e28.20)', xsv_misc(1:5)
     print '(1p,4e28.20)', ah2o, t_k, p_atm, rh_pc, dtchem
     print '(a)', 'num'
     print '(1p,4e28.20)', xsv_num(1:nbin_a)
     print '(1p,4e28.20)', num_a(1:nbin_a)
     print '(a)', 'water'
     print '(1p,4e28.20)', xsv_water(1:nbin_a)
     print '(1p,4e28.20)', water_a(1:nbin_a)
     print '(a)', 'dpdry'
     print '(1p,4e28.20)', xsv_dpdry(1:nbin_a)
     print '(1p,4e28.20)', dp_dry_a(1:nbin_a)
     print '(a)', 'dpwet'
     print '(1p,4e28.20)', xsv_dpwet(1:nbin_a)
     print '(1p,4e28.20)', dp_wet_a(1:nbin_a)
     print '(a)', 'sigmag'
     print '(1p,4e28.20)', xsv_sigmag(1:nbin_a)
     print '(1p,4e28.20)', sigmag_a(1:nbin_a)
     print '(a)', 'gas'
     print '(1p,4e28.20)', xsv_gas(1:ngas_aerchtot)
     print '(1p,4e28.20)', gas(1:ngas_aerchtot)
     print '(a)', 'gasavg'
     print '(1p,4e28.20)', xsv_gasavg(1:ngas_aerchtot)
     print '(1p,4e28.20)', gas_avg(1:ngas_aerchtot)
     print '(a)', 'gasprod'
     print '(1p,4e28.20)', xsv_gasprod(1:ngas_aerchtot)
     print '(1p,4e28.20)', gas_netprod_otrproc(1:ngas_aerchtot)
     print '(a)', 'aer'
     print '(1p,4e28.20)', xsv_aer(1:naer,1:3,1:nbin_a)
     print '(1p,4e28.20)', aer(1:naer,1:3,1:nbin_a)
  end if

  if ( (istop_mosaic_error_grp1 > 0 .and. ierror_grp1 > 0) .or. &
       (istop_mosaic_error_grp2 > 0 .and. ierror_grp1 > 0) ) then
     ! stop if error encountered and the istop... is > 0
     call wrf_error_fatal('Fortran Stop in subr aerchemistry')
     
  end if

  deallocate( mosaic_vars_aa%iter_mesa, stat=ierr )
  if (ierr /= 0) then
     print '(2a/8i12)', '*** subr aerchemistry - ', &
        'deallocate error for mosaic_vars_aa%iter_mesa', &
        it_host, it_mosaic, hostgridinfo(1:6)
     call wrf_error_fatal('Fortran Stop in subr aerchemistry')
     
  end if


  ! map variables to rbox (and other) arrays from mosaic aerchem working
  call map_mosaic_species_aerchem_box( 1, jaerosolstate, &          
       rbox, aer, gas, jhyst_leg, num_a, Dp_dry_a,       &
       sigmag_a, water_a, water_a_hyst, cair_mol_m3      )


  return
  end subroutine aerchemistry




      !-----------------------------------------------------------------
      subroutine set_kappa_nonelectro( kappa_nonelectro )

      use module_data_mosaic_kind, only : r8

      use module_data_mosaic_aero, only : &
           ibc_a, ioc_a, ilim2_a, ioin_a, &
           ipcg1_b_c_a,  ipcg2_b_c_a,  ipcg3_b_c_a,  ipcg4_b_c_a, &
           ipcg5_b_c_a,  ipcg6_b_c_a,  ipcg7_b_c_a,  ipcg8_b_c_a,  ipcg9
           ipcg1_b_o_a,  ipcg2_b_o_a,  ipcg3_b_o_a,  ipcg4_b_o_a, &
           ipcg5_b_o_a,  ipcg6_b_o_a,  ipcg7_b_o_a,  ipcg8_b_o_a,  ipcg9
           iopcg1_b_c_a, iopcg2_b_c_a, iopcg3_b_c_a, iopcg4_b_c_a, &
           iopcg5_b_c_a, iopcg6_b_c_a, iopcg7_b_c_a, iopcg8_b_c_a, &
           iopcg1_b_o_a, iopcg2_b_o_a, iopcg3_b_o_a, iopcg4_b_o_a, &
           iopcg5_b_o_a, iopcg6_b_o_a, iopcg7_b_o_a, iopcg8_b_o_a, &
           ipcg1_f_c_a,  ipcg2_f_c_a,  ipcg3_f_c_a,  ipcg4_f_c_a, &
           ipcg5_f_c_a,  ipcg6_f_c_a,  ipcg7_f_c_a,  ipcg8_f_c_a,  ipcg9
           ipcg1_f_o_a,  ipcg2_f_o_a,  ipcg3_f_o_a,  ipcg4_f_o_a, &
           ipcg5_f_o_a,  ipcg6_f_o_a,  ipcg7_f_o_a,  ipcg8_f_o_a,  ipcg9
           iopcg1_f_c_a, iopcg2_f_c_a, iopcg3_f_c_a, iopcg4_f_c_a, &
           iopcg5_f_c_a, iopcg6_f_c_a, iopcg7_f_c_a, iopcg8_f_c_a, &
           iopcg1_f_o_a, iopcg2_f_o_a, iopcg3_f_o_a, iopcg4_f_o_a, &
           iopcg5_f_o_a, iopcg6_f_o_a, iopcg7_f_o_a, iopcg8_f_o_a, &
           iant1_c_a,  iant2_c_a,  iant3_c_a,  iant4_c_a, &
           iant1_o_a,  iant2_o_a,  iant3_o_a,  iant4_o_a, &
           ibiog1_c_a, ibiog2_c_a, ibiog3_c_a, ibiog4_c_a, &
           ibiog1_o_a, ibiog2_o_a, ibiog3_o_a, ibiog4_o_a, &
           ismpa_a, ismpbb_a, &
           msoa_flag1, naer

      use module_data_mosaic_asect, only: &
         hygro_oin_aer, hygro_oc_aer, hygro_bc_aer,  &
         hygro_pcg1_b_c_aer,  hygro_pcg2_b_c_aer,  hygro_pcg3_b_c_aer,  
         hygro_pcg4_b_c_aer,  hygro_pcg5_b_c_aer,  hygro_pcg6_b_c_aer,  
         hygro_pcg7_b_c_aer,  hygro_pcg8_b_c_aer,  hygro_pcg9_b_c_aer,  
         hygro_pcg1_b_o_aer,  hygro_pcg2_b_o_aer,  hygro_pcg3_b_o_aer,  
         hygro_pcg4_b_o_aer,  hygro_pcg5_b_o_aer,  hygro_pcg6_b_o_aer,  
         hygro_pcg7_b_o_aer,  hygro_pcg8_b_o_aer,  hygro_pcg9_b_o_aer,  
         hygro_opcg1_b_c_aer, hygro_opcg2_b_c_aer, hygro_opcg3_b_c_aer, 
         hygro_opcg4_b_c_aer, hygro_opcg5_b_c_aer, hygro_opcg6_b_c_aer, 
         hygro_opcg7_b_c_aer, hygro_opcg8_b_c_aer,  &
         hygro_opcg1_b_o_aer, hygro_opcg2_b_o_aer, hygro_opcg3_b_o_aer, 
         hygro_opcg4_b_o_aer, hygro_opcg5_b_o_aer, hygro_opcg6_b_o_aer, 
         hygro_opcg7_b_o_aer, hygro_opcg8_b_o_aer,  &
         hygro_pcg1_f_c_aer,  hygro_pcg2_f_c_aer,  hygro_pcg3_f_c_aer,  
         hygro_pcg4_f_c_aer,  hygro_pcg5_f_c_aer,  hygro_pcg6_f_c_aer,  
         hygro_pcg7_f_c_aer,  hygro_pcg8_f_c_aer,  hygro_pcg9_f_c_aer,  
         hygro_pcg1_f_o_aer,  hygro_pcg2_f_o_aer,  hygro_pcg3_f_o_aer,  
         hygro_pcg4_f_o_aer,  hygro_pcg5_f_o_aer,  hygro_pcg6_f_o_aer,  
         hygro_pcg7_f_o_aer,  hygro_pcg8_f_o_aer,  hygro_pcg9_f_o_aer,  
         hygro_opcg1_f_c_aer, hygro_opcg2_f_c_aer, hygro_opcg3_f_c_aer, 
         hygro_opcg4_f_c_aer, hygro_opcg5_f_c_aer, hygro_opcg6_f_c_aer, 
         hygro_opcg7_f_c_aer, hygro_opcg8_f_c_aer,  &
         hygro_opcg1_f_o_aer, hygro_opcg2_f_o_aer, hygro_opcg3_f_o_aer, 
         hygro_opcg4_f_o_aer, hygro_opcg5_f_o_aer, hygro_opcg6_f_o_aer, 
         hygro_opcg7_f_o_aer, hygro_opcg8_f_o_aer,  &
         hygro_ant1_c_aer,  hygro_ant2_c_aer,  hygro_ant3_c_aer,  hygro_
         hygro_ant1_o_aer,  hygro_ant2_o_aer,  hygro_ant3_o_aer,  hygro_
         hygro_biog1_c_aer, hygro_biog2_c_aer, hygro_biog3_c_aer, hygro_
         hygro_biog1_o_aer, hygro_biog2_o_aer, hygro_biog3_o_aer, hygro_
         hygro_smpa_aer, hygro_smpbb_aer

      real(r8), dimension(naer), intent(inout) :: kappa_nonelectro

      real(r8) :: kappa_soa

      kappa_nonelectro(1:naer) = 0.0_r8

      if (msoa_flag1 < 1000) then
      ! non-vbs soa treatment
      kappa_nonelectro(ibc_a  ) = 0.0001  ! previously kappa_poa = 0.000
      kappa_nonelectro(ioc_a  ) = 0.0001  ! previously kappa_bc  = 0.000
      if (1 <= ilim2_a .and. ilim2_a <= naer) &
      kappa_nonelectro(ilim2_a) = 0.1     ! previously kappa_soa = 0.1
      kappa_nonelectro(ioin_a ) = 0.06    ! previously kappa_oin = 0.06

      else
      ! vbs soa treatment



      if (ioin_a        > 0) kappa_nonelectro(ioin_a       ) = hygro_oin
      if (ioc_a         > 0) kappa_nonelectro(ioc_a        ) = hygro_oc_
      if (ibc_a         > 0) kappa_nonelectro(ibc_a        ) = hygro_bc_

      if (ipcg1_b_c_a   > 0) kappa_nonelectro(ipcg1_b_c_a  ) = hygro_pcg
      if (ipcg2_b_c_a   > 0) kappa_nonelectro(ipcg2_b_c_a  ) = hygro_pcg
      if (ipcg3_b_c_a   > 0) kappa_nonelectro(ipcg3_b_c_a  ) = hygro_pcg
      if (ipcg4_b_c_a   > 0) kappa_nonelectro(ipcg4_b_c_a  ) = hygro_pcg
      if (ipcg5_b_c_a   > 0) kappa_nonelectro(ipcg5_b_c_a  ) = hygro_pcg
      if (ipcg6_b_c_a   > 0) kappa_nonelectro(ipcg6_b_c_a  ) = hygro_pcg
      if (ipcg7_b_c_a   > 0) kappa_nonelectro(ipcg7_b_c_a  ) = hygro_pcg
      if (ipcg8_b_c_a   > 0) kappa_nonelectro(ipcg8_b_c_a  ) = hygro_pcg
      if (ipcg9_b_c_a   > 0) kappa_nonelectro(ipcg9_b_c_a  ) = hygro_pcg
      if (ipcg1_b_o_a   > 0) kappa_nonelectro(ipcg1_b_o_a  ) = hygro_pcg
      if (ipcg2_b_o_a   > 0) kappa_nonelectro(ipcg2_b_o_a  ) = hygro_pcg
      if (ipcg3_b_o_a   > 0) kappa_nonelectro(ipcg3_b_o_a  ) = hygro_pcg
      if (ipcg4_b_o_a   > 0) kappa_nonelectro(ipcg4_b_o_a  ) = hygro_pcg
      if (ipcg5_b_o_a   > 0) kappa_nonelectro(ipcg5_b_o_a  ) = hygro_pcg
      if (ipcg6_b_o_a   > 0) kappa_nonelectro(ipcg6_b_o_a  ) = hygro_pcg
      if (ipcg7_b_o_a   > 0) kappa_nonelectro(ipcg7_b_o_a  ) = hygro_pcg
      if (ipcg8_b_o_a   > 0) kappa_nonelectro(ipcg8_b_o_a  ) = hygro_pcg
      if (ipcg9_b_o_a   > 0) kappa_nonelectro(ipcg9_b_o_a  ) = hygro_pcg
      if (iopcg1_b_c_a  > 0) kappa_nonelectro(iopcg1_b_c_a ) = hygro_opc
      if (iopcg2_b_c_a  > 0) kappa_nonelectro(iopcg2_b_c_a ) = hygro_opc
      if (iopcg3_b_c_a  > 0) kappa_nonelectro(iopcg3_b_c_a ) = hygro_opc
      if (iopcg4_b_c_a  > 0) kappa_nonelectro(iopcg4_b_c_a ) = hygro_opc
      if (iopcg5_b_c_a  > 0) kappa_nonelectro(iopcg5_b_c_a ) = hygro_opc
      if (iopcg6_b_c_a  > 0) kappa_nonelectro(iopcg6_b_c_a ) = hygro_opc
      if (iopcg7_b_c_a  > 0) kappa_nonelectro(iopcg7_b_c_a ) = hygro_opc
      if (iopcg8_b_c_a  > 0) kappa_nonelectro(iopcg8_b_c_a ) = hygro_opc
      if (iopcg1_b_o_a  > 0) kappa_nonelectro(iopcg1_b_o_a ) = hygro_opc
      if (iopcg2_b_o_a  > 0) kappa_nonelectro(iopcg2_b_o_a ) = hygro_opc
      if (iopcg3_b_o_a  > 0) kappa_nonelectro(iopcg3_b_o_a ) = hygro_opc
      if (iopcg4_b_o_a  > 0) kappa_nonelectro(iopcg4_b_o_a ) = hygro_opc
      if (iopcg5_b_o_a  > 0) kappa_nonelectro(iopcg5_b_o_a ) = hygro_opc
      if (iopcg6_b_o_a  > 0) kappa_nonelectro(iopcg6_b_o_a ) = hygro_opc
      if (iopcg7_b_o_a  > 0) kappa_nonelectro(iopcg7_b_o_a ) = hygro_opc
      if (iopcg8_b_o_a  > 0) kappa_nonelectro(iopcg8_b_o_a ) = hygro_opc
      if (ipcg1_f_c_a   > 0) kappa_nonelectro(ipcg1_f_c_a  ) = hygro_pcg
      if (ipcg2_f_c_a   > 0) kappa_nonelectro(ipcg2_f_c_a  ) = hygro_pcg
      if (ipcg3_f_c_a   > 0) kappa_nonelectro(ipcg3_f_c_a  ) = hygro_pcg
      if (ipcg4_f_c_a   > 0) kappa_nonelectro(ipcg4_f_c_a  ) = hygro_pcg
      if (ipcg5_f_c_a   > 0) kappa_nonelectro(ipcg5_f_c_a  ) = hygro_pcg
      if (ipcg6_f_c_a   > 0) kappa_nonelectro(ipcg6_f_c_a  ) = hygro_pcg
      if (ipcg7_f_c_a   > 0) kappa_nonelectro(ipcg7_f_c_a  ) = hygro_pcg
      if (ipcg8_f_c_a   > 0) kappa_nonelectro(ipcg8_f_c_a  ) = hygro_pcg
      if (ipcg9_f_c_a   > 0) kappa_nonelectro(ipcg9_f_c_a  ) = hygro_pcg
      if (ipcg1_f_o_a   > 0) kappa_nonelectro(ipcg1_f_o_a  ) = hygro_pcg
      if (ipcg2_f_o_a   > 0) kappa_nonelectro(ipcg2_f_o_a  ) = hygro_pcg
      if (ipcg3_f_o_a   > 0) kappa_nonelectro(ipcg3_f_o_a  ) = hygro_pcg
      if (ipcg4_f_o_a   > 0) kappa_nonelectro(ipcg4_f_o_a  ) = hygro_pcg
      if (ipcg5_f_o_a   > 0) kappa_nonelectro(ipcg5_f_o_a  ) = hygro_pcg
      if (ipcg6_f_o_a   > 0) kappa_nonelectro(ipcg6_f_o_a  ) = hygro_pcg
      if (ipcg7_f_o_a   > 0) kappa_nonelectro(ipcg7_f_o_a  ) = hygro_pcg
      if (ipcg8_f_o_a   > 0) kappa_nonelectro(ipcg8_f_o_a  ) = hygro_pcg
      if (ipcg9_f_o_a   > 0) kappa_nonelectro(ipcg9_f_o_a  ) = hygro_pcg
      if (iopcg1_f_c_a  > 0) kappa_nonelectro(iopcg1_f_c_a ) = hygro_opc
      if (iopcg2_f_c_a  > 0) kappa_nonelectro(iopcg2_f_c_a ) = hygro_opc
      if (iopcg3_f_c_a  > 0) kappa_nonelectro(iopcg3_f_c_a ) = hygro_opc
      if (iopcg4_f_c_a  > 0) kappa_nonelectro(iopcg4_f_c_a ) = hygro_opc
      if (iopcg5_f_c_a  > 0) kappa_nonelectro(iopcg5_f_c_a ) = hygro_opc
      if (iopcg6_f_c_a  > 0) kappa_nonelectro(iopcg6_f_c_a ) = hygro_opc
      if (iopcg7_f_c_a  > 0) kappa_nonelectro(iopcg7_f_c_a ) = hygro_opc
      if (iopcg8_f_c_a  > 0) kappa_nonelectro(iopcg8_f_c_a ) = hygro_opc
      if (iopcg1_f_o_a  > 0) kappa_nonelectro(iopcg1_f_o_a ) = hygro_opc
      if (iopcg2_f_o_a  > 0) kappa_nonelectro(iopcg2_f_o_a ) = hygro_opc
      if (iopcg3_f_o_a  > 0) kappa_nonelectro(iopcg3_f_o_a ) = hygro_opc
      if (iopcg4_f_o_a  > 0) kappa_nonelectro(iopcg4_f_o_a ) = hygro_opc
      if (iopcg5_f_o_a  > 0) kappa_nonelectro(iopcg5_f_o_a ) = hygro_opc
      if (iopcg6_f_o_a  > 0) kappa_nonelectro(iopcg6_f_o_a ) = hygro_opc
      if (iopcg7_f_o_a  > 0) kappa_nonelectro(iopcg7_f_o_a ) = hygro_opc
      if (iopcg8_f_o_a  > 0) kappa_nonelectro(iopcg8_f_o_a ) = hygro_opc

      if (iant1_c_a     > 0) kappa_nonelectro(iant1_c_a    ) = hygro_ant
      if (iant2_c_a     > 0) kappa_nonelectro(iant2_c_a    ) = hygro_ant
      if (iant3_c_a     > 0) kappa_nonelectro(iant3_c_a    ) = hygro_ant
      if (iant4_c_a     > 0) kappa_nonelectro(iant4_c_a    ) = hygro_ant
      if (iant1_o_a     > 0) kappa_nonelectro(iant1_o_a    ) = hygro_ant
      if (iant2_o_a     > 0) kappa_nonelectro(iant2_o_a    ) = hygro_ant
      if (iant3_o_a     > 0) kappa_nonelectro(iant3_o_a    ) = hygro_ant
      if (iant4_o_a     > 0) kappa_nonelectro(iant4_o_a    ) = hygro_ant
      if (ibiog1_c_a    > 0) kappa_nonelectro(ibiog1_c_a   ) = hygro_bio
      if (ibiog2_c_a    > 0) kappa_nonelectro(ibiog2_c_a   ) = hygro_bio
      if (ibiog3_c_a    > 0) kappa_nonelectro(ibiog3_c_a   ) = hygro_bio
      if (ibiog4_c_a    > 0) kappa_nonelectro(ibiog4_c_a   ) = hygro_bio
      if (ibiog1_o_a    > 0) kappa_nonelectro(ibiog1_o_a   ) = hygro_bio
      if (ibiog2_o_a    > 0) kappa_nonelectro(ibiog2_o_a   ) = hygro_bio
      if (ibiog3_o_a    > 0) kappa_nonelectro(ibiog3_o_a   ) = hygro_bio
      if (ibiog4_o_a    > 0) kappa_nonelectro(ibiog4_o_a   ) = hygro_bio

      if (ismpa_a       > 0) kappa_nonelectro(ismpa_a      ) = hygro_smp
      if (ismpbb_a      > 0) kappa_nonelectro(ismpbb_a     ) = hygro_smp

      end if ! if (msoa_flag1 < 1000) then

      return
      end subroutine set_kappa_nonelectro


  !*********************************************************************
  ! maps gas and aerosol information between
  !    rbox, jhyst_leg, ... AND
  !    aerchemistry working arrays (gas, aer, num_a, water_a, ...)
  !
  ! author: Rahul A. Zaveri
  ! update: nov 2001
  !---------------------------------------------------------------------
  subroutine map_mosaic_species_aerchem_box( imap, jaerosolstate,  &
       rbox, aer, gas, jhyst_leg, num_a, Dp_dry_a,                 &
       sigmag_a, water_a, water_a_hyst, cair_mol_m3                )

    use module_data_mosaic_kind, only: r8
    use module_data_mosaic_aero, only: &
         nbin_a_max, naer, ngas_aerchtot, jtotal,       & !Parameters
         nbin_a,                                        & !Input
         jhyst_lo, jhyst_up, jhyst_undefined,           &
         mhyst_method, mhyst_uporlo_waterhyst,          &
         mw_aer_mac,                                    &
         all_solid, all_liquid, mixed, no_aerosol
    use module_data_mosaic_asecthp, only: &
         rbox_aer_ptr, rbox_gas_ptr
    use module_data_mosaic_main, only: &
         m_partmc_mosaic, naer_tot, ngas_max, ntot_used, &
         avogad, mw_air, piover6


    ! subr arguments
    integer, intent(in) :: imap
    integer, intent(inout), dimension(nbin_a_max) :: jaerosolstate, jhys

    real(r8), intent(in) :: cair_mol_m3
    real(r8), intent(inout), dimension(ntot_used) :: rbox
    real(r8), intent(inout), dimension(nbin_a_max) :: num_a, Dp_dry_a, s
    real(r8), intent(inout), dimension(ngas_aerchtot) :: gas
    real(r8), intent(inout), dimension(naer,3,nbin_a_max) :: aer

    ! local variables
    character(len=256) :: errmsg
    integer :: ibin, iaer, igas, l, noffset
    real(r8) :: conv_aer, conv_aerinv
    real(r8) :: conv_gas, conv_gasinv
    real(r8) :: conv_num, conv_numinv
    real(r8) :: conv_wat, conv_watinv
    real(r8) :: tmpa


    if ((imap < 0) .or. (imap > 1)) then
       write(errmsg,*)'*** map_mosaic_species_BOX fatal error - bad imap
       call wrf_error_fatal(trim(adjustl(errmsg)))
    end if


    ! define conversion factors
    ! BOX
    ! gases -- rbox = umol/mol,   gas = rbox*conv_gas = nmol/m^3
    conv_gas = 1.e3_r8*cair_mol_m3
    conv_gasinv = 1.0_r8/conv_gas

    ! aerosol mass -- rbox = ug/kg,   aer = rbox*conv_aer/mw_aer = nmol/
    conv_aer = mw_air*cair_mol_m3
    conv_aerinv = 1.0_r8/conv_aer

    ! aerosol water -- rbox = ug/kg,   water_a = rbox*conv_wat = kg/m^3
    conv_wat = 1.e-12_r8*mw_air*cair_mol_m3
    conv_watinv = 1.0_r8/conv_wat

    ! aerosol number -- rbox = #/kg,   num_a = rbox*conv_num = #/cm^3
    conv_num = 1.e-9_r8*mw_air*cair_mol_m3
    conv_numinv = 1.0_r8/conv_num


    if (imap == 0) then    
       ! map from host code arrays (rbox in this case) to 
       ! mosaic aerchem working arrays (gas, aer, num_a, etc)
       gas(1:ngas_aerchtot) = 0.0_r8
       aer(1:naer,3,1:nbin_a_max) = 0.0_r8
       num_a(1:nbin_a_max) = 0.0_r8
       water_a(1:nbin_a_max) = 0.0_r8
       water_a_hyst(1:nbin_a_max) = 0.0_r8

       ! gases -- rbox = mol/mol,   gas = nmol/m^3
       do igas = 1, ngas_aerchtot
          l = rbox_gas_ptr( igas )
          if (l > 0) gas(igas) = rbox(l)*conv_gas
       end do

       !print*,'BALLI:in-map:', gas(inh3_g),cnn(knh3),conv1,knh3
       ! aerosol
       !BSINGH - 05/28/2013(RCE updates)
       if (m_partmc_mosaic <= 0) then
        ! do this only for mosaic box-model (skip for partmc_mosaic)
          !BSINGH - 05/28/2013(RCE updates ENDS)
          do ibin = 1, nbin_a
!            noffset = ngas_max + naer_tot*(ibin - 1)
             l = rbox_aer_ptr( -1, ibin )
             if (l > 0) &
             num_a(ibin)      = rbox(l)*conv_num    ! aerosol number -- 
!            num_a(ibin)      = rbox(noffset + knum_a)*conv_num    ! aer

             l = rbox_aer_ptr( -2, ibin )
             if (l > 0) &
             water_a(ibin)    = rbox(l)*conv_wat  ! aerosol water -- rbo
!            water_a(ibin)    = rbox(noffset + kwater_a)*conv_wat  ! aer

             if (mhyst_method == mhyst_uporlo_waterhyst) then
                ! in this case, rbox holds water_a_hyst
                l = rbox_aer_ptr( -3, ibin )
                if (l > 0) &
                water_a_hyst(ibin) = rbox(l)*conv_wat ! rbox = ug/kg,   
!               water_a_hyst(ibin) = rbox(noffset + kjhyst_a)*conv_wat !
                ! value of jhyst_leg should not matter, so set it to und
                jhyst_leg(ibin) = jhyst_undefined
             else
                ! in this case, use the incoming jhyst_leg value (unchan
                ! also, input value of water_a_hyst should not be import
                water_a_hyst(ibin) = 0.0_r8
             end if

             do iaer = 1, naer
                ! aerosol mass components -- rbox = ug/kg,   aer = nmol/
                !    (for oin, bc, oc, molecular weight = 1.0 so moles =
                l = rbox_aer_ptr( iaer, ibin )
                if (l > 0) &
                aer(iaer,jtotal,ibin) = rbox(l)*conv_aer/mw_aer_mac(iaer
!               aer(iaer,jtotal,ibin) = rbox(noffset+kwater_a+iaer)*conv
             enddo
             
          enddo
        endif!BSINGH - 05/28/2013(RCE updates)

    else if (imap == 1) then
       ! map from mosaic aerchem working arrays (gas, aer, num_a, etc)
       ! back to host code arrays (rbox in this case)

       do igas = 1, ngas_aerchtot
          l = rbox_gas_ptr( igas )
          if (l > 0) rbox(l) = gas(igas)*conv_gasinv
       end do

       ! aerosol
       !BSINGH - 05/28/2013(RCE updates)
       if (m_partmc_mosaic <= 0) then
          ! do this only for mosaic box-model (skip for partmc_mosaic)
          !BSINGH - 05/28/2013(RCE updates ENDS)
          do ibin = 1, nbin_a
             
!            noffset = ngas_max + naer_tot*(ibin - 1)
             l = rbox_aer_ptr( -1, ibin )
             if (l > 0) &
             rbox(l)                   = num_a(ibin)*conv_numinv
!            rbox(noffset + knum_a)    = num_a(ibin)*conv_numinv

             l = rbox_aer_ptr( -2, ibin )
             if (l > 0) &
             rbox(l)                   = water_a(ibin)*conv_watinv
!            rbox(noffset + kwater_a)  = water_a(ibin)*conv_watinv

             if (mhyst_method == mhyst_uporlo_waterhyst) then
                ! in this case, rbox holds water_a_hyst
                l = rbox_aer_ptr( -3, ibin )
                if ( jaerosolstate(ibin) == all_solid  .or. &
                     jaerosolstate(ibin) == all_liquid .or. &
                     jaerosolstate(ibin) == mixed      ) then
                   if (l > 0) &
                   rbox(l) = water_a_hyst(ibin)*conv_watinv
!                  rbox(noffset + kjhyst_a) = water_a_hyst(ibin)*conv_wa
                else
                   if (l > 0) &
                   rbox(l) = 0.0_r8
!                  rbox(noffset + kjhyst_a) = 0.0_r8
                end if
                ! value of jhyst_leg should not matter, so leave it unch
             else
                ! when mhyst_method /= mhyst_uporlo_waterhyst, do nothin
                ! leave both jhyst_leg and rbox unchanged
                if ( jaerosolstate(ibin) == all_solid  .or. &
                     jaerosolstate(ibin) == all_liquid .or. &
                     jaerosolstate(ibin) == mixed      ) then
                   continue
!                  jhyst_leg(ibin) = jhyst_leg(ibin)
                else
                   jhyst_leg(ibin) = jhyst_undefined
                end if
             end if
             
             do iaer = 1, naer
                l = rbox_aer_ptr( iaer, ibin )
                if (l > 0) &
                rbox(l)                     = aer(iaer,jtotal,ibin)*conv
!               rbox(noffset+kwater_a+iaer) = aer(iaer,jtotal,ibin)*conv
             enddo
             
          enddo
       endif!BSINGH - 05/28/2013(RCE updates)

    endif

    return
  end subroutine map_mosaic_species_aerchem_box



  end module module_mosaic_aerchem_intr
