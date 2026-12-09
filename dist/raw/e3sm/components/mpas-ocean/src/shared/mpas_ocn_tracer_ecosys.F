! copyright (c) 2013,  los alamos national security, llc (lans)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_tracer_ecosys
!
!> \brief MPAS ocean ecosys
!> \author Mathew Maltrud
!> \date   11/01/2015
!> \details
!>  This module contains routines for computing tracer forcing due to ec
!
!-----------------------------------------------------------------------

module ocn_tracer_ecosys

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use mpas_timekeeping
   use mpas_forcing
   use mpas_stream_manager
   use mpas_log
   use ocn_constants
   use ocn_config
   use ocn_framework_forcing
   use ocn_diagnostics_variables

   use marbl_logging             , only : marbl_log_type
   use marbl_interface           , only : marbl_interface_class

   implicit none

   type(marbl_interface_class) :: marbl_instances(1)
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_tracer_ecosys_compute, &
             ocn_tracer_ecosys_surface_flux_compute,  &
             ocn_get_ecosysData,  &
             ocn_ecosys_forcing_write_restart,  &
             ocn_tracer_ecosys_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer, parameter ::  &
      ecosys_tracer_cnt = 32,  &
      autotroph_cnt     = 3,   &
      zooplankton_cnt   = 1

   integer ::  &
      ecosys_interior_diagnostics_cnt, &
      ecosys_surface_forcing_diagnostics_cnt

! Bioavailability is already included in surface Fe flux
   real (kind=RKIND) :: &
      parm_Fe_bioavail = 1.0_RKIND

   integer, public:: &
      numColumnsMax

   integer, public ::         &
      po4_ind_MPAS,           &
      no3_ind_MPAS,           &
      sio3_ind_MPAS,          &
      nh4_ind_MPAS,           &
      fe_ind_MPAS,            &
      lig_ind_MPAS,           &
      o2_ind_MPAS,            &
      dic_ind_MPAS,           &
      dic_alt_co2_ind_MPAS,   &
      alk_ind_MPAS,           &
      alk_alt_co2_ind_MPAS,   &
      doc_ind_MPAS,           &
      don_ind_MPAS,           &
      dop_ind_MPAS,           &
      dopr_ind_MPAS,          &
      donr_ind_MPAS,          &
      docr_ind_MPAS,          &
      zooC_ind_MPAS,          &
      spChl_ind_MPAS,         &
      spC_ind_MPAS,           &
      spFe_ind_MPAS,          &
      spP_ind_MPAS,           &
      spCaCO3_ind_MPAS,       &
      diatChl_ind_MPAS,       &
      diatC_ind_MPAS,         &
      diatFe_ind_MPAS,        &
      diatP_ind_MPAS,         &
      diatSi_ind_MPAS,        &
      diazChl_ind_MPAS,       &
      diazC_ind_MPAS,         &
      diazFe_ind_MPAS,        &
      diazP_ind_MPAS

      integer, allocatable, dimension(:) :: &
         ecosysIndexMARBLtoMPASO,  &
         ecosysIndexMPASOtoMARBL

      integer ::  &
         dustFlux_indexInMARBL,          &
         shortwave_indexInMARBL,         &
         PAR_col_frac_indexInMARBL,      &
         temperature_indexInMARBL,       &
         salinity_indexInMARBL,          &
         pressure_indexInMARBL,          &
         fesedFlux_indexInMARBL,         &
         u10sqr_indexInMARBL,            &
         ifrac_indexInMARBL,             &
         sst_indexInMARBL,               &
         sss_indexInMARBL,               &
         atmPressure_indexInMARBL,       &
         atmCO2_indexInMARBL,            &
         atmAltCO2_indexInMARBL,         &
         dustFluxSurface_indexInMARBL,   &
         ironFlux_indexInMARBL,          &
         noxFlux_indexInMARBL,           &
         nhyFlux_indexInMARBL,           &
         co2_flux_indexInMARBL,          &
         co2_flux_alt_co2_indexInMARBL,  &
         totalChl_indexInMARBL,          &
         surface_pH_indexInMARBL,        &
         surface_pH_altCO2_indexInMARBL, &
         interior_pH_indexInMARBL,       &
         interior_pH_altCO2_indexInMARBL

      ! indices for level 1 diagnostics, no depth dependence (nx)
      integer :: &
         ecosys_diag_photoC_TOT_zint_indexInMARBL,  &
         ecosys_diag_photoC_NO3_TOT_zint_indexInMARBL,  &
         ecosys_diag_O2_ZMIN_indexInMARBL,  &
         ecosys_diag_O2_ZMIN_DEPTH_indexInMARBL,  &
         ecosys_diag_calcToSed_indexInMARBL,      &
         ecosys_diag_calcToSed_ALT_CO2_indexInMARBL,      &
         ecosys_diag_pocToSed_indexInMARBL,       &
         ecosys_diag_pfeToSed_indexInMARBL,       &
         ecosys_diag_SedDenitrif_indexInMARBL,    &
         ecosys_diag_Jint_Ctot_indexInMARBL,  &
         ecosys_diag_Jint_Ntot_indexInMARBL,  &
         ecosys_diag_Jint_Ptot_indexInMARBL,  &
         ecosys_diag_Jint_Sitot_indexInMARBL,  &
         ecosys_diag_Jint_Fetot_indexInMARBL
      logical :: &
         ecosys_diag_photoC_TOT_zint_allocatedInMARBL = .false.,  &
         ecosys_diag_photoC_NO3_TOT_zint_allocatedInMARBL = .false.,  &
         ecosys_diag_O2_ZMIN_allocatedInMARBL = .false.,  &
         ecosys_diag_O2_ZMIN_DEPTH_allocatedInMARBL = .false.,  &
         ecosys_diag_calcToSed_allocatedInMARBL = .false.,      &
         ecosys_diag_calcToSed_ALT_CO2_allocatedInMARBL = .false.,      
         ecosys_diag_pocToSed_allocatedInMARBL = .false.,       &
         ecosys_diag_pfeToSed_allocatedInMARBL = .false.,       &
         ecosys_diag_SedDenitrif_allocatedInMARBL = .false.,    &
         ecosys_diag_Jint_Ctot_allocatedInMARBL = .false.,  &
         ecosys_diag_Jint_Ntot_allocatedInMARBL = .false.,  &
         ecosys_diag_Jint_Ptot_allocatedInMARBL = .false.,  &
         ecosys_diag_Jint_Sitot_allocatedInMARBL = .false.,  &
         ecosys_diag_Jint_Fetot_allocatedInMARBL = .false.

      ! indices for level 1 diagnostics, each autotroph, no depth depend
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_photoC_zint_indexInMARBL,    &
         ecosys_diag_photoC_NO3_zint_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_photoC_zint_allocatedInMARBL = .false.,    &
         ecosys_diag_photoC_NO3_zint_allocatedInMARBL = .false.

      ! indices for level 1 diagnostics, full depth dependence (nx,nz)
      integer :: &
         ecosys_diag_PAR_avg_indexInMARBL,  &
         ecosys_diag_POC_FLUX_IN_indexInMARBL,  &
         ecosys_diag_CaCO3_FLUX_IN_indexInMARBL,  &
         ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_indexInMARBL,  &
         ecosys_diag_graze_auto_TOT_indexInMARBL,  &
         ecosys_diag_zoo_loss_indexInMARBL,  &
         ecosys_diag_zoo_loss_poc_indexInMARBL,  &
         ecosys_diag_zoo_loss_doc_indexInMARBL,  &
         ecosys_diag_graze_zoo_indexInMARBL,  &
         ecosys_diag_graze_zoo_poc_indexInMARBL,  &
         ecosys_diag_graze_zoo_doc_indexInMARBL,  &
         ecosys_diag_graze_zoo_zoo_indexInMARBL,  &
         ecosys_diag_x_graze_zoo_indexInMARBL,  &
         ecosys_diag_photoC_TOT_indexInMARBL,  &
         ecosys_diag_photoC_NO3_TOT_indexInMARBL,  &
         ecosys_diag_NITRIF_indexInMARBL,  &
         ecosys_diag_DENITRIF_indexInMARBL,  &
         ecosys_diag_tot_Nfix_indexInMARBL
      logical :: &
         ecosys_diag_PAR_avg_allocatedInMARBL = .false.,  &
         ecosys_diag_POC_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_CaCO3_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_allocatedInMARBL = .false.,  
         ecosys_diag_graze_auto_TOT_allocatedInMARBL = .false.,  &
         ecosys_diag_zoo_loss_allocatedInMARBL = .false.,  &
         ecosys_diag_zoo_loss_poc_allocatedInMARBL = .false.,  &
         ecosys_diag_zoo_loss_doc_allocatedInMARBL = .false.,  &
         ecosys_diag_graze_zoo_allocatedInMARBL = .false.,  &
         ecosys_diag_graze_zoo_poc_allocatedInMARBL = .false.,  &
         ecosys_diag_graze_zoo_doc_allocatedInMARBL = .false.,  &
         ecosys_diag_graze_zoo_zoo_allocatedInMARBL = .false.,  &
         ecosys_diag_x_graze_zoo_allocatedInMARBL = .false.,  &
         ecosys_diag_photoC_TOT_allocatedInMARBL = .false.,  &
         ecosys_diag_photoC_NO3_TOT_allocatedInMARBL = .false.,  &
         ecosys_diag_NITRIF_allocatedInMARBL = .false.,  &
         ecosys_diag_DENITRIF_allocatedInMARBL = .false.,  &
         ecosys_diag_tot_Nfix_allocatedInMARBL = .false.

      ! indices for level 2 diagnostics, surface fields (nx)
      integer :: &
         ecosys_diag_pistonVel_O2_indexInMARBL,  &
         ecosys_diag_pistonVel_CO2_indexInMARBL,  &
         ecosys_diag_Schmidt_O2_indexInMARBL,  &
         ecosys_diag_Schmidt_CO2_indexInMARBL,  &
         ecosys_diag_O2_saturation_indexInMARBL,  &
         ecosys_diag_xkw_indexInMARBL,  &
         ecosys_diag_u10sqr_indexInMARBL,  &
         ecosys_diag_CO2star_indexInMARBL,  &
         ecosys_diag_dCO2star_indexInMARBL,  &
         ecosys_diag_pCO2surface_indexInMARBL,  &
         ecosys_diag_dpCO2_indexInMARBL,  &
         ecosys_diag_CO2star_ALT_CO2_indexInMARBL,  &
         ecosys_diag_dCO2star_ALT_CO2_indexInMARBL,  &
         ecosys_diag_pCO2surface_ALT_CO2_indexInMARBL,  &
         ecosys_diag_dpCO2_ALT_CO2_indexInMARBL,        &
         ecosys_diag_atmPressure_indexInMARBL,            &
         ecosys_diag_ifrac_indexInMARBL
      logical :: &
         ecosys_diag_pistonVel_O2_allocatedInMARBL = .false.,  &
         ecosys_diag_pistonVel_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_Schmidt_O2_allocatedInMARBL = .false.,  &
         ecosys_diag_Schmidt_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_O2_saturation_allocatedInMARBL = .false.,  &
         ecosys_diag_xkw_allocatedInMARBL = .false.,  &
         ecosys_diag_u10sqr_allocatedInMARBL = .false.,  &
         ecosys_diag_ifrac_allocatedInMARBL = .false.,  &
         ecosys_diag_atmPressure_allocatedInMARBL = .false.,  &
         ecosys_diag_CO2star_allocatedInMARBL = .false.,  &
         ecosys_diag_dCO2star_allocatedInMARBL = .false.,  &
         ecosys_diag_pCO2surface_allocatedInMARBL = .false.,  &
         ecosys_diag_dpCO2_allocatedInMARBL = .false.,  &
         ecosys_diag_CO2star_ALT_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_dCO2star_ALT_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_pCO2surface_ALT_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_dpCO2_ALT_CO2_allocatedInMARBL = .false.

      ! indices for level 2 diagnostics, each autotroph, no depth depend
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_N_lim_surf_indexInMARBL,          &
         ecosys_diag_P_lim_surf_indexInMARBL,          &
         ecosys_diag_Fe_lim_surf_indexInMARBL,         &
         ecosys_diag_SiO3_lim_surf_indexInMARBL,       &
         ecosys_diag_light_lim_surf_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_N_lim_surf_allocatedInMARBL = .false.,          &
         ecosys_diag_P_lim_surf_allocatedInMARBL = .false.,          &
         ecosys_diag_Fe_lim_surf_allocatedInMARBL = .false.,         &
         ecosys_diag_SiO3_lim_surf_allocatedInMARBL = .false.,       &
         ecosys_diag_light_lim_surf_allocatedInMARBL = .false.

      ! indices for level 2 diagnostics, full depth dependence (nx,nz)
      integer :: &
         ecosys_diag_O2_PRODUCTION_indexInMARBL,  &
         ecosys_diag_O2_CONSUMPTION_indexInMARBL,  &
         ecosys_diag_AOU_indexInMARBL,          &
         ecosys_diag_pH_3D_indexInMARBL,     &
         ecosys_diag_POC_PROD_indexInMARBL,  &
         ecosys_diag_POC_REMIN_DOCr_indexInMARBL,  &
         ecosys_diag_POC_REMIN_DIC_indexInMARBL,  &
         ecosys_diag_POP_FLUX_IN_indexInMARBL,  &
         ecosys_diag_POP_PROD_indexInMARBL,  &
         ecosys_diag_POP_REMIN_DOPr_indexInMARBL,  &
         ecosys_diag_POP_REMIN_PO4_indexInMARBL,  &
         ecosys_diag_PON_REMIN_DONr_indexInMARBL, &
         ecosys_diag_PON_REMIN_NH4_indexInMARBL
      logical :: &
         ecosys_diag_O2_PRODUCTION_allocatedInMARBL = .false.,  &
         ecosys_diag_O2_CONSUMPTION_allocatedInMARBL = .false.,  &
         ecosys_diag_AOU_allocatedInMARBL = .false.,          &
         ecosys_diag_pH_3D_allocatedInMARBL = .false.,     &
         ecosys_diag_POC_PROD_allocatedInMARBL = .false.,  &
         ecosys_diag_POC_REMIN_DOCr_allocatedInMARBL = .false.,  &
         ecosys_diag_POC_REMIN_DIC_allocatedInMARBL = .false.,  &
         ecosys_diag_POP_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_POP_PROD_allocatedInMARBL = .false.,  &
         ecosys_diag_POP_REMIN_DOPr_allocatedInMARBL = .false.,  &
         ecosys_diag_POP_REMIN_PO4_allocatedInMARBL = .false.,  &
         ecosys_diag_PON_REMIN_DONr_allocatedInMARBL = .false., &
         ecosys_diag_PON_REMIN_NH4_allocatedInMARBL = .false.

      ! indices for level 2 diagnostics, each autotroph, full depth depe
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_Qp_indexInMARBL,             &
         ecosys_diag_photoC_indexInMARBL,         &
         ecosys_diag_photoC_NO3_indexInMARBL,     &
         ecosys_diag_photoFe_indexInMARBL,        &
         ecosys_diag_photoNO3_indexInMARBL,       &
         ecosys_diag_photoNH4_indexInMARBL,       &
         ecosys_diag_DOP_uptake_indexInMARBL,     &
         ecosys_diag_PO4_uptake_indexInMARBL,     &
         ecosys_diag_auto_graze_indexInMARBL,     &
         ecosys_diag_auto_graze_poc_indexInMARBL,     &
         ecosys_diag_auto_graze_doc_indexInMARBL,     &
         ecosys_diag_auto_graze_zoo_indexInMARBL,     &
         ecosys_diag_auto_loss_indexInMARBL,          &
         ecosys_diag_auto_loss_poc_indexInMARBL,      &
         ecosys_diag_auto_loss_doc_indexInMARBL,      &
         ecosys_diag_auto_agg_indexInMARBL,           &
         ecosys_diag_Nfix_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_Qp_allocatedInMARBL = .false.,             &
         ecosys_diag_photoC_allocatedInMARBL = .false.,         &
         ecosys_diag_photoC_NO3_allocatedInMARBL = .false.,     &
         ecosys_diag_photoFe_allocatedInMARBL = .false.,        &
         ecosys_diag_photoNO3_allocatedInMARBL = .false.,       &
         ecosys_diag_photoNH4_allocatedInMARBL = .false.,       &
         ecosys_diag_DOP_uptake_allocatedInMARBL = .false.,     &
         ecosys_diag_PO4_uptake_allocatedInMARBL = .false.,     &
         ecosys_diag_auto_graze_allocatedInMARBL = .false.,     &
         ecosys_diag_auto_graze_poc_allocatedInMARBL = .false.,     &
         ecosys_diag_auto_graze_doc_allocatedInMARBL = .false.,     &
         ecosys_diag_auto_graze_zoo_allocatedInMARBL = .false.,     &
         ecosys_diag_auto_loss_allocatedInMARBL = .false.,          &
         ecosys_diag_auto_loss_poc_allocatedInMARBL = .false.,      &
         ecosys_diag_auto_loss_doc_allocatedInMARBL = .false.,      &
         ecosys_diag_auto_agg_allocatedInMARBL = .false.,           &
         ecosys_diag_Nfix_allocatedInMARBL = .false.

      ! indices for level 3 diagnostics, no depth dependence (nx)
      integer :: &
         ecosys_diag_ponToSed_indexInMARBL,       &
         ecosys_diag_popToSed_indexInMARBL,       &
         ecosys_diag_bsiToSed_indexInMARBL,       &
         ecosys_diag_dustToSed_indexInMARBL,      &
         ecosys_diag_OtherRemin_indexInMARBL
      logical :: &
         ecosys_diag_ponToSed_allocatedInMARBL = .false.,       &
         ecosys_diag_popToSed_allocatedInMARBL = .false.,       &
         ecosys_diag_bsiToSed_allocatedInMARBL = .false.,       &
         ecosys_diag_dustToSed_allocatedInMARBL = .false.,      &
         ecosys_diag_OtherRemin_allocatedInMARBL = .false.

      ! indices for level 3 diagnostics, full depth dependence (nx,nz)
      integer :: &
         ecosys_diag_SiO2_FLUX_IN_indexInMARBL,  &
         ecosys_diag_SiO2_PROD_indexInMARBL,  &
         ecosys_diag_SiO2_REMIN_indexInMARBL,  &
         ecosys_diag_dust_FLUX_IN_indexInMARBL,  &
         ecosys_diag_dust_REMIN_indexInMARBL,  &
         ecosys_diag_P_iron_FLUX_IN_indexInMARBL,  &
         ecosys_diag_P_iron_PROD_indexInMARBL,  &
         ecosys_diag_P_iron_REMIN_indexInMARBL,  &
         ecosys_diag_DOC_prod_indexInMARBL,  &
         ecosys_diag_DOC_remin_indexInMARBL,  &
         ecosys_diag_DOCr_remin_indexInMARBL,  &
         ecosys_diag_DON_prod_indexInMARBL,  &
         ecosys_diag_DON_remin_indexInMARBL,  &
         ecosys_diag_DOP_prod_indexInMARBL,  &
         ecosys_diag_DOP_remin_indexInMARBL,  &
         ecosys_diag_Fe_scavenge_indexInMARBL,  &
         ecosys_diag_Fe_scavenge_rate_indexInMARBL,  &
         ecosys_diag_Lig_prod_indexInMARBL,  &
         ecosys_diag_Lig_loss_indexInMARBL,  &
         ecosys_diag_Lig_scavenge_indexInMARBL,  &
         ecosys_diag_Fefree_indexInMARBL,  &
         ecosys_diag_Lig_photochem_indexInMARBL,  &
         ecosys_diag_Lig_deg_indexInMARBL,  &
         ecosys_diag_DONr_remin_indexInMARBL,     &
         ecosys_diag_DOPr_remin_indexInMARBL,     &
         ecosys_diag_tot_bSi_form_indexInMARBL
      logical :: &
         ecosys_diag_SiO2_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_SiO2_PROD_allocatedInMARBL = .false.,  &
         ecosys_diag_SiO2_REMIN_allocatedInMARBL = .false.,  &
         ecosys_diag_dust_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_dust_REMIN_allocatedInMARBL = .false.,  &
         ecosys_diag_P_iron_FLUX_IN_allocatedInMARBL = .false.,  &
         ecosys_diag_P_iron_PROD_allocatedInMARBL = .false.,  &
         ecosys_diag_P_iron_REMIN_allocatedInMARBL = .false.,  &
         ecosys_diag_DOC_prod_allocatedInMARBL = .false.,  &
         ecosys_diag_DOC_remin_allocatedInMARBL = .false.,  &
         ecosys_diag_DOCr_remin_allocatedInMARBL = .false.,  &
         ecosys_diag_DON_prod_allocatedInMARBL = .false.,  &
         ecosys_diag_DON_remin_allocatedInMARBL = .false.,  &
         ecosys_diag_DOP_prod_allocatedInMARBL = .false.,  &
         ecosys_diag_DOP_remin_allocatedInMARBL = .false.,  &
         ecosys_diag_Fe_scavenge_allocatedInMARBL = .false.,  &
         ecosys_diag_Fe_scavenge_rate_allocatedInMARBL = .false.,  &
         ecosys_diag_Lig_prod_allocatedInMARBL = .false.,  &
         ecosys_diag_Lig_loss_allocatedInMARBL = .false.,  &
         ecosys_diag_Lig_scavenge_allocatedInMARBL = .false.,  &
         ecosys_diag_Fefree_allocatedInMARBL = .false.,  &
         ecosys_diag_Lig_photochem_allocatedInMARBL = .false.,  &
         ecosys_diag_Lig_deg_allocatedInMARBL = .false.,  &
         ecosys_diag_DONr_remin_allocatedInMARBL = .false.,     &
         ecosys_diag_DOPr_remin_allocatedInMARBL = .false.,     &
         ecosys_diag_tot_bSi_form_allocatedInMARBL = .false.

      ! indices for level 3 diagnostics, each autotroph, full depth depe
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_bSi_form_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_bSi_form_allocatedInMARBL = .false.

      ! indices for level 4 diagnostics, no depth dependence (nx)
      integer :: &
         ecosys_diag_tot_CaCO3_form_zint_indexInMARBL, &
         ecosys_diag_zsatcalc_indexInMARBL,            &
         ecosys_diag_zsatarag_indexInMARBL
      logical :: &
         ecosys_diag_tot_CaCO3_form_zint_allocatedInMARBL, &
         ecosys_diag_zsatcalc_allocatedInMARBL,            &
         ecosys_diag_zsatarag_allocatedInMARBL

      ! indices for level 4 diagnostics, each autotroph, no depth depend
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_CaCO3_form_zint_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_CaCO3_form_zint_allocatedInMARBL = .false.

      ! indices for level 4 diagnostics, full depth dependence (nx,nz)
      integer :: &
         ecosys_diag_CaCO3_PROD_indexInMARBL,     &
         ecosys_diag_CaCO3_REMIN_indexInMARBL,    &
         ecosys_diag_CaCO3_ALT_CO2_PROD_indexInMARBL,     &
         ecosys_diag_CaCO3_ALT_CO2_REMIN_indexInMARBL,    &
         ecosys_diag_tot_CaCO3_form_indexInMARBL, &
         ecosys_diag_CO3_indexInMARBL,            &
         ecosys_diag_HCO3_indexInMARBL,           &
         ecosys_diag_H2CO3_indexInMARBL,          &
         ecosys_diag_CO3_ALT_CO2_indexInMARBL,    &
         ecosys_diag_HCO3_ALT_CO2_indexInMARBL,   &
         ecosys_diag_H2CO3_ALT_CO2_indexInMARBL,  &
         ecosys_diag_pH_3D_ALT_CO2_indexInMARBL,  &
         ecosys_diag_co3_sat_calc_indexInMARBL,   &
         ecosys_diag_co3_sat_arag_indexInMARBL
      logical :: &
         ecosys_diag_CaCO3_PROD_allocatedInMARBL = .false.,     &
         ecosys_diag_CaCO3_REMIN_allocatedInMARBL = .false.,    &
         ecosys_diag_CaCO3_ALT_CO2_PROD_allocatedInMARBL = .false.,     
         ecosys_diag_CaCO3_ALT_CO2_REMIN_allocatedInMARBL = .false.,    
         ecosys_diag_tot_CaCO3_form_allocatedInMARBL = .false., &
         ecosys_diag_CO3_allocatedInMARBL = .false.,            &
         ecosys_diag_HCO3_allocatedInMARBL = .false.,           &
         ecosys_diag_H2CO3_allocatedInMARBL = .false.,          &
         ecosys_diag_CO3_ALT_CO2_allocatedInMARBL = .false.,    &
         ecosys_diag_HCO3_ALT_CO2_allocatedInMARBL = .false.,   &
         ecosys_diag_H2CO3_ALT_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_pH_3D_ALT_CO2_allocatedInMARBL = .false.,  &
         ecosys_diag_co3_sat_calc_allocatedInMARBL = .false.,   &
         ecosys_diag_co3_sat_arag_allocatedInMARBL = .false.

      ! indices for level 4 diagnostics, each autotroph, full depth depe
      integer, dimension(autotroph_cnt) :: &
         ecosys_diag_CaCO3_form_indexInMARBL
      logical, dimension(autotroph_cnt) :: &
         ecosys_diag_CaCO3_form_allocatedInMARBL = .false.

      ! indices for level 5 diagnostics, full depth dependence (nx,nz)
      integer :: &
         ecosys_diag_PO4_RESTORE_indexInMARBL,  &
         ecosys_diag_NO3_RESTORE_indexInMARBL,  &
         ecosys_diag_SiO3_RESTORE_indexInMARBL
      logical :: &
         ecosys_diag_PO4_RESTORE_allocatedInMARBL = .false.,  &
         ecosys_diag_NO3_RESTORE_allocatedInMARBL = .false.,  &
         ecosys_diag_SiO3_RESTORE_allocatedInMARBL = .false.

      real (kind=RKIND) :: ecosysMissingValue = -999.

      real (kind=RKIND) :: &
         PascalsToAtmospheres = 1.0_RKIND/101.325e+3_RKIND

      ! flux routine wants CGS units
      ! then convert back to MKS after
      real (kind=RKIND) :: convertLengthMKStoCGS = 100.0_RKIND
      real (kind=RKIND) :: convertLengthCGStoMKS = 0.01_RKIND
      real (kind=RKIND) :: convertLengthSquaredMKStoCGS = 1.0e4_RKIND
      real (kind=RKIND) :: convertLengthSquaredCGStoMKS = 1.0e-4_RKIND

      logical :: verbose = .false.
      character(strKIND) :: logMessage

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_tracer_ecosys_compute
!
!> \brief   computes a tracer tendency due to ecosys
!> \author  Mathew Maltrud
!> \date    11/01/2015
!> \details
!>  This routine computes a tracer tendency due to ecosys
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_ecosys_compute(activeTracers, ecosysTracers, fo
      latCell, minLevelCell, maxLevelCell, nVertLevels, layerThickness, 
      ecosysTracersTend, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      ! one dimensional arrays
      integer, dimension(:), intent(in) :: &
         minLevelCell, maxLevelCell
      real (kind=RKIND), dimension(:), intent(in) :: &
         latCell

      ! two dimensional arrays
      real (kind=RKIND), dimension(:,:), intent(in) :: &
         zMid, layerThickness

      ! three dimensional arrays
      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         ecosysTracers
      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         activeTracers

      ! scalars
      integer, intent(in) :: nTracers, nCellsSolve, nVertLevels, indexTe

      type (mpas_pool_type), intent(inout) :: forcingPool

      !
      ! two dimensional pointers
      !
      real (kind=RKIND), dimension(:), pointer :: &
         dust_FLUX_IN, PAR_surface, shortWaveHeatFlux, iceFluxDust, iceF

      ! two dimensional arrays
      real (kind=RKIND), dimension(:,:), pointer :: &
         PH_PREV_3D, PH_PREV_ALT_CO2_3D, FESEDFLUX

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: &
        ecosysTracersTend

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: ecosysAuxiliary  ! additional fo
      type (mpas_pool_type), pointer :: ecosysDiagFieldsLevel1,  &  ! di
                                        ecosysDiagFieldsLevel2,  &
                                        ecosysDiagFieldsLevel3,  &
                                        ecosysDiagFieldsLevel4,  &
                                        ecosysDiagFieldsLevel5

      type (mpas_pool_type), pointer :: ecosysSeaIceCoupling
      !
      ! level 1 diagnostics
      !

      real (kind=RKIND), dimension(:), pointer :: &
         ecosys_diag_photoC_TOT_zint,  &
         ecosys_diag_photoC_NO3_TOT_zint,  &
         ecosys_diag_O2_ZMIN,  &
         ecosys_diag_O2_ZMIN_DEPTH,  &
         ecosys_diag_Chl_TOT_zint_100m,  &
         ecosys_diag_calcToSed,      &
         ecosys_diag_calcToSed_ALT_CO2,      &
         ecosys_diag_pocToSed,       &
         ecosys_diag_pfeToSed,       &
         ecosys_diag_SedDenitrif,    &
         ecosys_diag_Jint_Ctot,  &
         ecosys_diag_Jint_Ntot,  &
         ecosys_diag_Jint_Ptot,  &
         ecosys_diag_Jint_Sitot,  &
         ecosys_diag_Jint_Fetot

      ! one dimensional arrays for each autotroph (nx,autotroph_cnt)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_photoC_zint,    &
         ecosys_diag_photoC_NO3_zint

      ! two dimensional arrays (nx,nz)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_PAR_avg,  &
         ecosys_diag_POC_FLUX_IN,  &
         ecosys_diag_CaCO3_FLUX_IN,  &
         ecosys_diag_CaCO3_ALT_CO2_FLUX_IN,  &
         ecosys_diag_graze_auto_TOT,  &
         ecosys_diag_zoo_loss,  &
         ecosys_diag_zoo_loss_poc,  &
         ecosys_diag_zoo_loss_doc,  &
         ecosys_diag_graze_zoo,  &
         ecosys_diag_graze_zoo_poc,  &
         ecosys_diag_graze_zoo_doc,  &
         ecosys_diag_graze_zoo_zoo,  &
         ecosys_diag_x_graze_zoo,  &
         ecosys_diag_photoC_TOT,  &
         ecosys_diag_photoC_NO3_TOT,  &
         ecosys_diag_NITRIF,  &
         ecosys_diag_DENITRIF,  &
         ecosys_diag_tot_Nfix

      !
      ! level 2 diagnostics
      !

      ! two dimensional arrays (nx,nz)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_O2_PRODUCTION,  &
         ecosys_diag_O2_CONSUMPTION,  &
         ecosys_diag_AOU,          &
         ecosys_diag_pH_3D,     &
         ecosys_diag_POC_PROD,  &
         ecosys_diag_POC_REMIN_DOCr,  &
         ecosys_diag_POC_REMIN_DIC,  &
         ecosys_diag_POP_FLUX_IN,  &
         ecosys_diag_POP_PROD,  &
         ecosys_diag_POP_REMIN_DOPr,  &
         ecosys_diag_POP_REMIN_PO4,  &
         ecosys_diag_PON_REMIN_DONr, &
         ecosys_diag_PON_REMIN_NH4

      ! one dimensional arrays for each autotroph (nx,autotroph_cnt)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_N_lim_surf,          &
         ecosys_diag_P_lim_surf,          &
         ecosys_diag_Fe_lim_surf,         &
         ecosys_diag_SiO3_lim_surf,       &
         ecosys_diag_light_lim_surf

      ! two dimensional arrays for each autotroph (nx,nz,autotroph_cnt)
      real (kind=RKIND), dimension(:,:,:), pointer :: &
         ecosys_diag_Qp,             &
         ecosys_diag_photoC,         &
         ecosys_diag_photoC_NO3,     &
         ecosys_diag_photoFe,        &
         ecosys_diag_photoNO3,       &
         ecosys_diag_photoNH4,       &
         ecosys_diag_DOP_uptake,     &
         ecosys_diag_PO4_uptake,     &
         ecosys_diag_auto_graze,     &
         ecosys_diag_auto_graze_poc,     &
         ecosys_diag_auto_graze_doc,     &
         ecosys_diag_auto_graze_zoo,     &
         ecosys_diag_auto_loss,          &
         ecosys_diag_auto_loss_poc,      &
         ecosys_diag_auto_loss_doc,      &
         ecosys_diag_auto_agg,           &
         ecosys_diag_Nfix

      !
      ! level 3 diagnostics
      !

      ! one dimensional arrays (nx)
      real (kind=RKIND), dimension(:), pointer :: &
         ecosys_diag_ponToSed,       &
         ecosys_diag_popToSed,       &
         ecosys_diag_bsiToSed,       &
         ecosys_diag_dustToSed,      &
         ecosys_diag_OtherRemin

      ! two dimensional arrays (nx,nz)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_SiO2_FLUX_IN,  &
         ecosys_diag_SiO2_PROD,  &
         ecosys_diag_SiO2_REMIN,  &
         ecosys_diag_dust_FLUX_IN,  &
         ecosys_diag_dust_REMIN,  &
         ecosys_diag_P_iron_FLUX_IN,  &
         ecosys_diag_P_iron_PROD,  &
         ecosys_diag_P_iron_REMIN,  &
         ecosys_diag_DOC_prod,  &
         ecosys_diag_DOC_remin,  &
         ecosys_diag_DOCr_remin,  &
         ecosys_diag_DON_prod,  &
         ecosys_diag_DON_remin,  &
         ecosys_diag_DOP_prod,  &
         ecosys_diag_DOP_remin,  &
         ecosys_diag_Fe_scavenge,  &
         ecosys_diag_Fe_scavenge_rate,  &
         ecosys_diag_Lig_prod,       &
         ecosys_diag_Lig_loss,       &
         ecosys_diag_Lig_scavenge,   &
         ecosys_diag_Fefree,         &
         ecosys_diag_Lig_photochem,  &
         ecosys_diag_Lig_deg,        &
         ecosys_diag_DONr_remin,     &
         ecosys_diag_DOPr_remin,     &
         ecosys_diag_tot_bSi_form

      ! two dimensional arrays for each autotroph (nx,nz,autotroph_cnt)
      real (kind=RKIND), dimension(:,:,:), pointer :: &
         ecosys_diag_bSi_form

      !
      ! level 4 diagnostics
      !

      ! one dimensional arrays (nx)
      real (kind=RKIND), dimension(:), pointer :: &
         ecosys_diag_tot_CaCO3_form_zint, &
         ecosys_diag_zsatcalc,            &
         ecosys_diag_zsatarag

      ! one dimensional arrays for each autotroph (nx,autotroph_cnt)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_CaCO3_form_zint  ! diag array for CaCO3 formation v

      ! two dimensional arrays (nx,nz)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_CaCO3_PROD,     &
         ecosys_diag_CaCO3_REMIN,    &
         ecosys_diag_CaCO3_ALT_CO2_PROD,     &
         ecosys_diag_CaCO3_ALT_CO2_REMIN,    &
         ecosys_diag_tot_CaCO3_form, &
         ecosys_diag_CO3,            &
         ecosys_diag_HCO3,           &
         ecosys_diag_H2CO3,          &
         ecosys_diag_CO3_ALT_CO2,    &
         ecosys_diag_HCO3_ALT_CO2,   &
         ecosys_diag_H2CO3_ALT_CO2,  &
         ecosys_diag_pH_3D_ALT_CO2,  &
         ecosys_diag_co3_sat_calc,   &
         ecosys_diag_co3_sat_arag

      ! two dimensional arrays for each autotroph (nx,nz,autotroph_cnt)
      real (kind=RKIND), dimension(:,:,:), pointer :: &
         ecosys_diag_CaCO3_form

      !
      !
      ! level 5 diagnostics
      !

      ! two dimensional arrays (nx,nz)
      real (kind=RKIND), dimension(:,:), pointer :: &
         ecosys_diag_PO4_RESTORE,  &
         ecosys_diag_NO3_RESTORE,  &
         ecosys_diag_SiO3_RESTORE

      real (kind=RKIND) :: zTop, zBot

      integer :: iCell, iLevel, numColumns, column, autotroph, n

      err = 0

      call mpas_timer_start("ecosys source-sink")

      call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosysA

      call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_3D', PH_PREV_3D
      call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2_3D', PH
      call mpas_pool_get_array(ecosysAuxiliary, 'FESEDFLUX', FESEDFLUX)
      call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_IN', dust_FLU
      call mpas_pool_get_array(ecosysAuxiliary, 'PAR_surface', PAR_surfa

      call mpas_pool_get_array(forcingPool, 'shortWaveHeatFlux', shortWa

      if (config_ecosysTracers_diagnostic_fields_level1) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel1
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_J

         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p

         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_C
            ecosys_diag_CaCO3_ALT_CO2_FLUX_IN)
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_g
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_z
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_z
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_z
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_g
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_g
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_g
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_g
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_x
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_N
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_c
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_c
            ecosys_diag_calcToSed_ALT_CO2)
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel1, 'ecosys_diag_t

      endif

      if (config_ecosysTracers_diagnostic_fields_level2) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel2
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_A
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p

         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P

         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_N
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_F
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_l

         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_Q
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_N
      endif

      if (config_ecosysTracers_diagnostic_fields_level3) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel3

         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_t

         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_D
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_F
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_F
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_b
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_L
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_L
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_L
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_F
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_L
         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_L

         call mpas_pool_get_array(ecosysDiagFieldsLevel3, 'ecosys_diag_b
      endif

      if (config_ecosysTracers_diagnostic_fields_level4) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel4
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_t
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_z
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_z

         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C

         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
            ecosys_diag_CaCO3_ALT_CO2_PROD)
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
            ecosys_diag_CaCO3_ALT_CO2_REMIN)
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_t
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_H
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_H
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_H
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_H
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_c
         call mpas_pool_get_array(ecosysDiagFieldsLevel4, 'ecosys_diag_c
      endif

      if (config_ecosysTracers_diagnostic_fields_level5) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel5
         call mpas_pool_get_array(ecosysDiagFieldsLevel5, 'ecosys_diag_P
         call mpas_pool_get_array(ecosysDiagFieldsLevel5, 'ecosys_diag_N
         call mpas_pool_get_array(ecosysDiagFieldsLevel5, 'ecosys_diag_S
      endif

      if (config_use_ecosystracers_sea_ice_coupling) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling',
         call mpas_pool_get_array(forcingPool, 'iceFraction', iceFractio
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDust', i
      endif

      numColumns = 1
      column = 1
      !DWJ 08/05/2016: This loop needs OpenMP added to it.
      do iCell=1,nCellsSolve
         if(config_use_ecosystracers_sea_ice_coupling) &
            dust_FLUX_IN(iCell) = (1.0_RKIND - iceFraction(iCell))*dust_
                                + max(0.0_RKIND,iceFluxDust(iCell))

         marbl_instances(1)%domain%kmt = maxLevelCell(iCell)
         marbl_instances(1)%interior_tendency_forcings(dustFlux_indexInM
! NOTE shortwave has a second (subcolumn) index, so use field1d instead 
!  also we need to define the PAR column fraction (always 1 for now)
         marbl_instances(1)%interior_tendency_forcings(shortwave_indexIn
         if (PAR_col_frac_indexInMARBL > 0) &
         marbl_instances(1)%interior_tendency_forcings(PAR_col_frac_inde

! make sure full column is free of garbage values--even below the bottom
         marbl_instances(1)%interior_tendency_forcings(temperature_index
         marbl_instances(1)%interior_tendency_forcings(salinity_indexInM
         marbl_instances(1)%interior_tendency_forcings(pressure_indexInM
         marbl_instances(1)%interior_tendency_forcings(fesedFlux_indexIn
         marbl_instances(1)%domain%delta_z(:) = 100.0_RKIND
         marbl_instances(1)%domain%zw(:) = 100.0_RKIND
         marbl_instances(1)%interior_tendency_saved_state%state(interior
         marbl_instances(1)%interior_tendency_saved_state%state(interior
         do n = 1, ecosys_tracer_cnt
            marbl_instances(1)%tracers(n, :) = 0.0_RKIND
         end do

! NOTE we will likely have to modify logic for under ice shelves
! for now ASSUME NO ICE SHELF CAVITIES
         zTop = 0.0_RKIND
         do iLevel=minLevelCell(iCell),maxLevelCell(iCell)
            marbl_instances(1)%interior_tendency_forcings(temperature_in
               activeTracers(indexTemperature,iLevel,iCell)
            marbl_instances(1)%interior_tendency_forcings(salinity_index
               activeTracers(indexSalinity,iLevel,iCell)
            marbl_instances(1)%interior_tendency_forcings(pressure_index
               pressure(iLevel,iCell)*PascalsToAtmospheres
            marbl_instances(1)%interior_tendency_forcings(fesedFlux_inde
               FESEDFLUX(iLevel,iCell)

            marbl_instances(1)%domain%zt(iLevel) = -1.0_RKIND*zMid(iLeve

            marbl_instances(1)%domain%delta_z(iLevel) = layerThickness(i
            zBot = zTop + layerThickness(iLevel,iCell)
            marbl_instances(1)%domain%zw(iLevel) = zBot*convertLengthMKS
            zTop = zBot

! load pH fields into saved state
            marbl_instances(1)%interior_tendency_saved_state%state(inter
               PH_PREV_3D(iLevel,iCell)
            marbl_instances(1)%interior_tendency_saved_state%state(inter
               PH_PREV_ALT_CO2_3D(iLevel,iCell)

! load BGC fields
            do n = 1, ecosys_tracer_cnt
               marbl_instances(1)%tracers(n, iLevel) = ecosysTracers(eco
            end do

         enddo  !  iLevel

! compute source-sink terms
         call marbl_instances(1)%interior_tendency_compute()

         if (marbl_instances(1)%StatusLog%labort_marbl) &
! NJ: ignore abort for MARBL warnings. NOTE: problem needs debugging.
!       call mpas_log_write("WARNING: problem in MARBL interior_tendency
        marbl_instances(1)%StatusLog%labort_marbl = .false.
        call marbl_instances(1)%StatusLog%erase()

         do iLevel=minLevelCell(iCell),maxLevelCell(iCell)

! load tendencies
            do n = 1, ecosys_tracer_cnt
               ecosysTracersTend(ecosysIndexMARBLtoMPASO(n),iLevel,iCell
                  ecosysTracersTend(ecosysIndexMARBLtoMPASO(n),iLevel,iC
                  + marbl_instances(1)%interior_tendencies(n,iLevel)*lay
            end do

! load pH
            PH_PREV_3D(iLevel,iCell) = &
               marbl_instances(1)%interior_tendency_saved_state%state(in
            PH_PREV_ALT_CO2_3D(iLevel,iCell) = &
               marbl_instances(1)%interior_tendency_saved_state%state(in

            !
            ! level 1 diagnostics, full depth
            !

            if (config_ecosysTracers_diagnostic_fields_level1) then

              ecosys_diag_PAR_avg(iLevel,iCell) = merge(marbl_instances(
                diags(ecosys_diag_PAR_avg_indexInMARBL)%field_3d(iLevel,
                ecosysMissingValue, ecosys_diag_PAR_avg_allocatedInMARBL

              ecosys_diag_POC_FLUX_IN(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_POC_FLUX_IN_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_POC_FLUX_IN_allocatedInM

              ecosys_diag_CaCO3_FLUX_IN(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_CaCO3_FLUX_IN_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_CaCO3_FLUX_IN_allocatedI

              ecosys_diag_CaCO3_ALT_CO2_FLUX_IN(iLevel,iCell) = merge(ma
                diags(ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_indexInMARBL)%fi
                ecosysMissingValue, ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_al

              ecosys_diag_graze_auto_TOT(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_graze_auto_TOT_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_graze_auto_TOT_allocated

              ecosys_diag_zoo_loss(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_zoo_loss_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_zoo_loss_allocatedInMARB

              ecosys_diag_zoo_loss_poc(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_zoo_loss_poc_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_zoo_loss_poc_allocatedIn

              ecosys_diag_zoo_loss_doc(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_zoo_loss_doc_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_zoo_loss_doc_allocatedIn

              ecosys_diag_graze_zoo(iLevel,iCell) = merge(marbl_instance
                diags(ecosys_diag_graze_zoo_indexInMARBL)%field_3d(iLeve
                ecosysMissingValue, ecosys_diag_graze_zoo_allocatedInMAR

              ecosys_diag_graze_zoo_poc(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_graze_zoo_poc_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_graze_zoo_poc_allocatedI

              ecosys_diag_graze_zoo_doc(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_graze_zoo_doc_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_graze_zoo_doc_allocatedI

              ecosys_diag_graze_zoo_zoo(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_graze_zoo_zoo_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_graze_zoo_zoo_allocatedI

              ecosys_diag_x_graze_zoo(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_x_graze_zoo_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_x_graze_zoo_allocatedInM

              ecosys_diag_photoC_TOT(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_photoC_TOT_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_photoC_TOT_allocatedInMA

              ecosys_diag_photoC_NO3_TOT(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_photoC_NO3_TOT_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_photoC_NO3_TOT_allocated

              ecosys_diag_NITRIF(iLevel,iCell) = merge(marbl_instances(1
                diags(ecosys_diag_NITRIF_indexInMARBL)%field_3d(iLevel,c
                ecosysMissingValue, ecosys_diag_NITRIF_allocatedInMARBL)

              ecosys_diag_DENITRIF(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_DENITRIF_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_DENITRIF_allocatedInMARB

              ecosys_diag_tot_Nfix(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_tot_Nfix_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_tot_Nfix_allocatedInMARB

            endif  !  config_ecosysTracers_diagnostic_fields_level1

            !
            ! level 2 diagnostics, full depth
            !
            if (config_ecosysTracers_diagnostic_fields_level2) then

              ecosys_diag_O2_PRODUCTION(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_O2_PRODUCTION_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_O2_PRODUCTION_allocatedI

              ecosys_diag_O2_CONSUMPTION(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_O2_CONSUMPTION_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_O2_CONSUMPTION_allocated

              ecosys_diag_AOU(iLevel,iCell) = merge(marbl_instances(1)%i
                diags(ecosys_diag_AOU_indexInMARBL)%field_3d(iLevel,colu
                ecosysMissingValue, ecosys_diag_AOU_allocatedInMARBL)

              ecosys_diag_pH_3D(iLevel,iCell) = merge(marbl_instances(1)
                diags(ecosys_diag_pH_3D_indexInMARBL)%field_3d(iLevel,co
                ecosysMissingValue, ecosys_diag_pH_3D_allocatedInMARBL)

              ecosys_diag_POC_PROD(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_POC_PROD_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_POC_PROD_allocatedInMARB

              ecosys_diag_POC_REMIN_DOCr(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_POC_REMIN_DOCr_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_POC_REMIN_DOCr_allocated

              ecosys_diag_POC_REMIN_DIC(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_POC_REMIN_DIC_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_POC_REMIN_DIC_allocatedI

              ecosys_diag_POP_FLUX_IN(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_POP_FLUX_IN_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_POP_FLUX_IN_allocatedInM

              ecosys_diag_POP_PROD(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_POP_PROD_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_POP_PROD_allocatedInMARB

              ecosys_diag_POP_REMIN_DOPr(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_POP_REMIN_DOPr_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_POP_REMIN_DOPr_allocated

              ecosys_diag_POP_REMIN_PO4(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_POP_REMIN_PO4_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_POP_REMIN_PO4_allocatedI

              ecosys_diag_PON_REMIN_DONr(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_PON_REMIN_DONr_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_PON_REMIN_DONr_allocated

              ecosys_diag_PON_REMIN_NH4(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_PON_REMIN_NH4_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_PON_REMIN_NH4_allocatedI

              do autotroph = 1, autotroph_cnt

                ecosys_diag_Qp(autotroph,iLevel,iCell) = merge(marbl_ins
                  diags(ecosys_diag_Qp_indexInMARBL(autotroph))%field_3d
                  ecosysMissingValue, ecosys_diag_Qp_allocatedInMARBL(au

                ecosys_diag_photoC(autotroph,iLevel,iCell) = merge(marbl
                  diags(ecosys_diag_photoC_indexInMARBL(autotroph))%fiel
                  ecosysMissingValue, ecosys_diag_photoC_allocatedInMARB

                ecosys_diag_photoC_NO3(autotroph,iLevel,iCell) = merge(m
                  diags(ecosys_diag_photoC_NO3_indexInMARBL(autotroph))%
                  ecosysMissingValue, ecosys_diag_photoC_NO3_allocatedIn

                ecosys_diag_photoFe(autotroph,iLevel,iCell) = merge(marb
                  diags(ecosys_diag_photoFe_indexInMARBL(autotroph))%fie
                  ecosysMissingValue, ecosys_diag_photoFe_allocatedInMAR

                ecosys_diag_photoNO3(autotroph,iLevel,iCell) = merge(mar
                  diags(ecosys_diag_photoNO3_indexInMARBL(autotroph))%fi
                  ecosysMissingValue, ecosys_diag_photoNO3_allocatedInMA

                ecosys_diag_photoNH4(autotroph,iLevel,iCell) = merge(mar
                  diags(ecosys_diag_photoNH4_indexInMARBL(autotroph))%fi
                  ecosysMissingValue, ecosys_diag_photoNH4_allocatedInMA

                ecosys_diag_DOP_uptake(autotroph,iLevel,iCell) = merge(m
                  diags(ecosys_diag_DOP_uptake_indexInMARBL(autotroph))%
                  ecosysMissingValue, ecosys_diag_DOP_uptake_allocatedIn

                ecosys_diag_PO4_uptake(autotroph,iLevel,iCell) = merge(m
                  diags(ecosys_diag_PO4_uptake_indexInMARBL(autotroph))%
                  ecosysMissingValue, ecosys_diag_PO4_uptake_allocatedIn

                ecosys_diag_auto_graze(autotroph,iLevel,iCell) = merge(m
                  diags(ecosys_diag_auto_graze_indexInMARBL(autotroph))%
                  ecosysMissingValue, ecosys_diag_auto_graze_allocatedIn

                ecosys_diag_auto_graze_poc(autotroph,iLevel,iCell) = mer
                  diags(ecosys_diag_auto_graze_poc_indexInMARBL(autotrop
                  ecosysMissingValue, ecosys_diag_auto_graze_poc_allocat

                ecosys_diag_auto_graze_doc(autotroph,iLevel,iCell) = mer
                  diags(ecosys_diag_auto_graze_doc_indexInMARBL(autotrop
                  ecosysMissingValue, ecosys_diag_auto_graze_doc_allocat

                ecosys_diag_auto_graze_zoo(autotroph,iLevel,iCell) = mer
                  diags(ecosys_diag_auto_graze_zoo_indexInMARBL(autotrop
                  ecosysMissingValue, ecosys_diag_auto_graze_zoo_allocat

                ecosys_diag_auto_loss(autotroph,iLevel,iCell) = merge(ma
                  diags(ecosys_diag_auto_loss_indexInMARBL(autotroph))%f
                  ecosysMissingValue, ecosys_diag_auto_loss_allocatedInM

                ecosys_diag_auto_loss_poc(autotroph,iLevel,iCell) = merg
                  diags(ecosys_diag_auto_loss_poc_indexInMARBL(autotroph
                  ecosysMissingValue, ecosys_diag_auto_loss_poc_allocate

                ecosys_diag_auto_loss_doc(autotroph,iLevel,iCell) = merg
                  diags(ecosys_diag_auto_loss_doc_indexInMARBL(autotroph
                  ecosysMissingValue, ecosys_diag_auto_loss_doc_allocate

                ecosys_diag_auto_agg(autotroph,iLevel,iCell) = merge(mar
                  diags(ecosys_diag_auto_agg_indexInMARBL(autotroph))%fi
                  ecosysMissingValue, ecosys_diag_auto_agg_allocatedInMA

! Nfix only defined for N-fixers
                if (ecosys_diag_Nfix_indexInMARBL(autotroph) > 0) then
                ecosys_diag_Nfix(autotroph,iLevel,iCell) = merge(marbl_i
                  diags(ecosys_diag_Nfix_indexInMARBL(autotroph))%field_
                  ecosysMissingValue, ecosys_diag_Nfix_allocatedInMARBL(
                endif

              end do  !  autotroph

            endif  !  config_ecosysTracers_diagnostic_fields_level2

            !
            ! level 3 diagnostics, full depth
            !

            if (config_ecosysTracers_diagnostic_fields_level3) then

              ecosys_diag_SiO2_FLUX_IN(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_SiO2_FLUX_IN_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_SiO2_FLUX_IN_allocatedIn

              ecosys_diag_SiO2_PROD(iLevel,iCell) = merge(marbl_instance
                diags(ecosys_diag_SiO2_PROD_indexInMARBL)%field_3d(iLeve
                ecosysMissingValue, ecosys_diag_SiO2_PROD_allocatedInMAR

              ecosys_diag_SiO2_REMIN(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_SiO2_REMIN_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_SiO2_REMIN_allocatedInMA

              ecosys_diag_dust_FLUX_IN(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_dust_FLUX_IN_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_dust_FLUX_IN_allocatedIn

              ecosys_diag_dust_REMIN(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_dust_REMIN_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_dust_REMIN_allocatedInMA

              ecosys_diag_P_iron_FLUX_IN(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_P_iron_FLUX_IN_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_P_iron_FLUX_IN_allocated

              ecosys_diag_P_iron_PROD(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_P_iron_PROD_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_P_iron_PROD_allocatedInM

              ecosys_diag_P_iron_REMIN(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_P_iron_REMIN_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_P_iron_REMIN_allocatedIn

              ecosys_diag_DOC_prod(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_DOC_prod_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_DOC_prod_allocatedInMARB

              ecosys_diag_DOC_remin(iLevel,iCell) = merge(marbl_instance
                diags(ecosys_diag_DOC_remin_indexInMARBL)%field_3d(iLeve
                ecosysMissingValue, ecosys_diag_DOC_remin_allocatedInMAR

              ecosys_diag_DOCr_remin(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_DOCr_remin_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_DOCr_remin_allocatedInMA

              ecosys_diag_DON_prod(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_DON_prod_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_DON_prod_allocatedInMARB

              ecosys_diag_DON_remin(iLevel,iCell) = merge(marbl_instance
                diags(ecosys_diag_DON_remin_indexInMARBL)%field_3d(iLeve
                ecosysMissingValue, ecosys_diag_DON_remin_allocatedInMAR

              ecosys_diag_DONr_remin(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_DONr_remin_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_DONr_remin_allocatedInMA

              ecosys_diag_DOP_prod(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_DOP_prod_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_DOP_prod_allocatedInMARB

              ecosys_diag_DOP_remin(iLevel,iCell) = merge(marbl_instance
                diags(ecosys_diag_DOP_remin_indexInMARBL)%field_3d(iLeve
                ecosysMissingValue, ecosys_diag_DOP_remin_allocatedInMAR

              ecosys_diag_DOPr_remin(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_DOPr_remin_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_DOPr_remin_allocatedInMA

              ecosys_diag_Fe_scavenge(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_Fe_scavenge_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_Fe_scavenge_allocatedInM

              ecosys_diag_Fe_scavenge_rate(iLevel,iCell) = merge(marbl_i
                diags(ecosys_diag_Fe_scavenge_rate_indexInMARBL)%field_3
                ecosysMissingValue, ecosys_diag_Fe_scavenge_rate_allocat

              ecosys_diag_Lig_prod(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_Lig_prod_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_Lig_prod_allocatedInMARB

              ecosys_diag_Lig_loss(iLevel,iCell) = merge(marbl_instances
                diags(ecosys_diag_Lig_loss_indexInMARBL)%field_3d(iLevel
                ecosysMissingValue, ecosys_diag_Lig_loss_allocatedInMARB

              ecosys_diag_Lig_scavenge(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_Lig_scavenge_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_Lig_scavenge_allocatedIn

              ecosys_diag_Fefree(iLevel,iCell) = merge(marbl_instances(1
                diags(ecosys_diag_Fefree_indexInMARBL)%field_3d(iLevel,c
                ecosysMissingValue, ecosys_diag_Fefree_allocatedInMARBL)

              ecosys_diag_Lig_photochem(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_Lig_photochem_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_Lig_photochem_allocatedI

              ecosys_diag_Lig_deg(iLevel,iCell) = merge(marbl_instances(
                diags(ecosys_diag_Lig_deg_indexInMARBL)%field_3d(iLevel,
                ecosysMissingValue, ecosys_diag_Lig_deg_allocatedInMARBL

              ecosys_diag_tot_bSi_form(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_tot_bSi_form_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_tot_bSi_form_allocatedIn

              do autotroph = 1, autotroph_cnt
! bSi_form only defined for silicifiers
                if (ecosys_diag_bSi_form_indexInMARBL(autotroph) > 0) th
                ecosys_diag_bSi_form(autotroph,iLevel,iCell) = merge(mar
                  diags(ecosys_diag_bSi_form_indexInMARBL(autotroph))%fi
                  ecosysMissingValue, ecosys_diag_bSi_form_allocatedInMA
                endif
              enddo  !  autotroph loop

            endif  !  config_ecosysTracers_diagnostic_fields_level3

            !
            ! level 4 diagnostics
            !
            if (config_ecosysTracers_diagnostic_fields_level4) then

              ecosys_diag_CaCO3_PROD(iLevel,iCell) = merge(marbl_instanc
                diags(ecosys_diag_CaCO3_PROD_indexInMARBL)%field_3d(iLev
                ecosysMissingValue, ecosys_diag_CaCO3_PROD_allocatedInMA

              ecosys_diag_CaCO3_REMIN(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_CaCO3_REMIN_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_CaCO3_REMIN_allocatedInM

              ecosys_diag_CaCO3_ALT_CO2_PROD(iLevel,iCell) = merge(marbl
                diags(ecosys_diag_CaCO3_ALT_CO2_PROD_indexInMARBL)%field
                ecosysMissingValue, ecosys_diag_CaCO3_ALT_CO2_PROD_alloc

              ecosys_diag_CaCO3_ALT_CO2_REMIN(iLevel,iCell) = merge(marb
                diags(ecosys_diag_CaCO3_ALT_CO2_REMIN_indexInMARBL)%fiel
                ecosysMissingValue, ecosys_diag_CaCO3_ALT_CO2_REMIN_allo

              ecosys_diag_tot_CaCO3_form(iLevel,iCell) = merge(marbl_ins
                diags(ecosys_diag_tot_CaCO3_form_indexInMARBL)%field_3d(
                ecosysMissingValue, ecosys_diag_tot_CaCO3_form_allocated

              ecosys_diag_CO3(iLevel,iCell) = merge(marbl_instances(1)%i
                diags(ecosys_diag_CO3_indexInMARBL)%field_3d(iLevel,colu
                ecosysMissingValue, ecosys_diag_CO3_allocatedInMARBL)

              ecosys_diag_HCO3(iLevel,iCell) = merge(marbl_instances(1)%
                diags(ecosys_diag_HCO3_indexInMARBL)%field_3d(iLevel,col
                ecosysMissingValue, ecosys_diag_HCO3_allocatedInMARBL)

              ecosys_diag_H2CO3(iLevel,iCell) = merge(marbl_instances(1)
                diags(ecosys_diag_H2CO3_indexInMARBL)%field_3d(iLevel,co
                ecosysMissingValue, ecosys_diag_H2CO3_allocatedInMARBL)

              ecosys_diag_CO3_ALT_CO2(iLevel,iCell) = merge(marbl_instan
                diags(ecosys_diag_CO3_ALT_CO2_indexInMARBL)%field_3d(iLe
                ecosysMissingValue, ecosys_diag_CO3_ALT_CO2_allocatedInM

              ecosys_diag_HCO3_ALT_CO2(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_HCO3_ALT_CO2_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_HCO3_ALT_CO2_allocatedIn

              ecosys_diag_H2CO3_ALT_CO2(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_H2CO3_ALT_CO2_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_H2CO3_ALT_CO2_allocatedI

              ecosys_diag_pH_3D_ALT_CO2(iLevel,iCell) = merge(marbl_inst
                diags(ecosys_diag_pH_3D_ALT_CO2_indexInMARBL)%field_3d(i
                ecosysMissingValue, ecosys_diag_pH_3D_ALT_CO2_allocatedI

              ecosys_diag_co3_sat_calc(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_co3_sat_calc_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_co3_sat_calc_allocatedIn

              ecosys_diag_co3_sat_arag(iLevel,iCell) = merge(marbl_insta
                diags(ecosys_diag_co3_sat_arag_indexInMARBL)%field_3d(iL
                ecosysMissingValue, ecosys_diag_co3_sat_arag_allocatedIn

              do autotroph = 1, autotroph_cnt
! CaCO3_form only defined for calcifiers
                if (ecosys_diag_CaCO3_form_indexInMARBL(autotroph) > 0) 
                ecosys_diag_CaCO3_form(autotroph,iLevel,iCell) = merge(m
                  diags(ecosys_diag_CaCO3_form_indexInMARBL(autotroph))%
                  ecosysMissingValue, ecosys_diag_CaCO3_form_allocatedIn
                endif
              enddo  !  autotroph

            endif  !  config_ecosysTracers_diagnostic_fields_level4

            !
            ! level 5 diagnostics, full depth
            !

            if (config_ecosysTracers_diagnostic_fields_level5) then

! nutrient restoring is currently not implemented

!             ecosys_diag_PO4_RESTORE(iLevel,iCell) = merge(marbl_instan
!               diags(ecosys_diag_PO4_RESTORE_indexInMARBL)%field_3d(iLe
!               ecosysMissingValue, ecosys_diag_PO4_RESTORE_allocatedInM

!             ecosys_diag_NO3_RESTORE(iLevel,iCell) = merge(marbl_instan
!               diags(ecosys_diag_NO3_RESTORE_indexInMARBL)%field_3d(iLe
!               ecosysMissingValue, ecosys_diag_NO3_RESTORE_allocatedInM

!             ecosys_diag_SiO3_RESTORE(iLevel,iCell) = merge(marbl_insta
!               diags(ecosys_diag_SiO3_RESTORE_indexInMARBL)%field_3d(iL
!               ecosysMissingValue, ecosys_diag_SiO3_RESTORE_allocatedIn

            endif  !  config_ecosysTracers_diagnostic_fields_level5

         enddo  !  iLevel

         !
         ! level 1 diagnostics with no depth dependence
         !
         if (config_ecosysTracers_diagnostic_fields_level1) then

           ecosys_diag_photoC_TOT_zint(iCell) = merge(marbl_instances(1)
             diags(ecosys_diag_photoC_TOT_zint_indexInMARBL)%field_2d(co
             ecosysMissingValue, ecosys_diag_photoC_TOT_zint_allocatedIn

           ecosys_diag_photoC_NO3_TOT_zint(iCell) = merge(marbl_instance
             diags(ecosys_diag_photoC_NO3_TOT_zint_indexInMARBL)%field_2
             ecosysMissingValue, ecosys_diag_photoC_NO3_TOT_zint_allocat

           ecosys_diag_O2_ZMIN(iCell) = merge(marbl_instances(1)%interio
             diags(ecosys_diag_O2_ZMIN_indexInMARBL)%field_2d(column),  
             ecosysMissingValue, ecosys_diag_O2_ZMIN_allocatedInMARBL)

           ecosys_diag_O2_ZMIN_DEPTH(iCell) = merge(marbl_instances(1)%i
             diags(ecosys_diag_O2_ZMIN_DEPTH_indexInMARBL)%field_2d(colu
             ecosysMissingValue, ecosys_diag_O2_ZMIN_DEPTH_allocatedInMA

           ecosys_diag_calcToSed(iCell) = merge(marbl_instances(1)%inter
             diags(ecosys_diag_calcToSed_indexInMARBL)%field_2d(column),
             ecosysMissingValue, ecosys_diag_calcToSed_allocatedInMARBL)

           ecosys_diag_calcToSed_ALT_CO2(iCell) = merge(marbl_instances(
             diags(ecosys_diag_calcToSed_ALT_CO2_indexInMARBL)%field_2d(
             ecosysMissingValue, ecosys_diag_calcToSed_ALT_CO2_allocated

           ecosys_diag_pocToSed(iCell) = merge(marbl_instances(1)%interi
             diags(ecosys_diag_pocToSed_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_pocToSed_allocatedInMARBL)

           ecosys_diag_pfeToSed(iCell) = merge(marbl_instances(1)%interi
             diags(ecosys_diag_pfeToSed_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_pfeToSed_allocatedInMARBL)

           ecosys_diag_SedDenitrif(iCell) = merge(marbl_instances(1)%int
             diags(ecosys_diag_SedDenitrif_indexInMARBL)%field_2d(column
             ecosysMissingValue, ecosys_diag_SedDenitrif_allocatedInMARB

           ecosys_diag_Jint_Ctot(iCell) = merge(marbl_instances(1)%inter
             diags(ecosys_diag_Jint_Ctot_indexInMARBL)%field_2d(column),
             ecosysMissingValue, ecosys_diag_Jint_Ctot_allocatedInMARBL)

           ecosys_diag_Jint_Ptot(iCell) = merge(marbl_instances(1)%inter
             diags(ecosys_diag_Jint_Ptot_indexInMARBL)%field_2d(column),
             ecosysMissingValue, ecosys_diag_Jint_Ptot_allocatedInMARBL)

           ecosys_diag_Jint_Sitot(iCell) = merge(marbl_instances(1)%inte
             diags(ecosys_diag_Jint_Sitot_indexInMARBL)%field_2d(column)
             ecosysMissingValue, ecosys_diag_Jint_Sitot_allocatedInMARBL

           ecosys_diag_Jint_Fetot(iCell) = merge(marbl_instances(1)%inte
             diags(ecosys_diag_Jint_Fetot_indexInMARBL)%field_2d(column)
             ecosysMissingValue, ecosys_diag_Jint_Fetot_allocatedInMARBL

           do autotroph = 1, autotroph_cnt

             ecosys_diag_photoC_zint(autotroph,iCell) = merge(marbl_inst
               diags(ecosys_diag_photoC_zint_indexInMARBL(autotroph))%fi
               ecosysMissingValue, ecosys_diag_photoC_zint_allocatedInMA

             ecosys_diag_photoC_NO3_zint(autotroph,iCell) = merge(marbl_
               diags(ecosys_diag_photoC_NO3_zint_indexInMARBL(autotroph)
               ecosysMissingValue, ecosys_diag_photoC_NO3_zint_allocated

           enddo  ! autotroph

         endif  !  config_ecosysTracers_diagnostic_fields_level1

         !
         ! level 2 diagnostics with no depth dependence
         !
         if (config_ecosysTracers_diagnostic_fields_level2) then

           do autotroph = 1, autotroph_cnt

             ecosys_diag_N_lim_surf(autotroph,iCell) = merge(marbl_insta
               diags(ecosys_diag_N_lim_surf_indexInMARBL(autotroph))%fie
               ecosysMissingValue, ecosys_diag_N_lim_surf_allocatedInMAR

             ecosys_diag_P_lim_surf(autotroph,iCell) = merge(marbl_insta
               diags(ecosys_diag_P_lim_surf_indexInMARBL(autotroph))%fie
               ecosysMissingValue, ecosys_diag_P_lim_surf_allocatedInMAR

             ecosys_diag_Fe_lim_surf(autotroph,iCell) = merge(marbl_inst
               diags(ecosys_diag_Fe_lim_surf_indexInMARBL(autotroph))%fi
               ecosysMissingValue, ecosys_diag_Fe_lim_surf_allocatedInMA

             if(ecosys_diag_SiO3_lim_surf_indexInMARBL(autotroph) > 0)  
               ecosys_diag_SiO3_lim_surf(autotroph,iCell) = merge(marbl_
               diags(ecosys_diag_SiO3_lim_surf_indexInMARBL(autotroph))%
               ecosysMissingValue, ecosys_diag_SiO3_lim_surf_allocatedIn

             ecosys_diag_light_lim_surf(autotroph,iCell) = merge(marbl_i
               diags(ecosys_diag_light_lim_surf_indexInMARBL(autotroph))
               ecosysMissingValue, ecosys_diag_light_lim_surf_allocatedI

           enddo  ! autotroph

         endif  !  config_ecosysTracers_diagnostic_fields_level2

         !
         ! level 3 diagnostics with no depth dependence
         !
         if (config_ecosysTracers_diagnostic_fields_level3) then
           ecosys_diag_ponToSed(iCell) = merge(marbl_instances(1)%interi
             diags(ecosys_diag_ponToSed_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_ponToSed_allocatedInMARBL)

           ecosys_diag_popToSed(iCell) = merge(marbl_instances(1)%interi
             diags(ecosys_diag_popToSed_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_popToSed_allocatedInMARBL)

           ecosys_diag_bsiToSed(iCell) = merge(marbl_instances(1)%interi
             diags(ecosys_diag_bsiToSed_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_bsiToSed_allocatedInMARBL)

           ecosys_diag_dustToSed(iCell) = merge(marbl_instances(1)%inter
             diags(ecosys_diag_dustToSed_indexInMARBL)%field_2d(column),
             ecosysMissingValue, ecosys_diag_dustToSed_allocatedInMARBL)

           ecosys_diag_OtherRemin(iCell) = merge(marbl_instances(1)%inte
             diags(ecosys_diag_OtherRemin_indexInMARBL)%field_2d(column)
             ecosysMissingValue, ecosys_diag_OtherRemin_allocatedInMARBL
         endif  !  config_ecosysTracers_diagnostic_fields_level3

         !
         ! level 4 diagnostics with no depth dependence
         !
         if (config_ecosysTracers_diagnostic_fields_level4) then

            ecosys_diag_tot_CaCO3_form_zint(iCell) = merge(marbl_instanc
              diags(ecosys_diag_tot_CaCO3_form_zint_indexInMARBL)%field_
              ecosysMissingValue, ecosys_diag_tot_CaCO3_form_zint_alloca

            ecosys_diag_zsatcalc(iCell) = merge(marbl_instances(1)%inter
              diags(ecosys_diag_zsatcalc_indexInMARBL)%field_2d(column),
              ecosysMissingValue, ecosys_diag_zsatcalc_allocatedInMARBL)

            ecosys_diag_zsatarag(iCell) = merge(marbl_instances(1)%inter
              diags(ecosys_diag_zsatarag_indexInMARBL)%field_2d(column),
              ecosysMissingValue, ecosys_diag_zsatarag_allocatedInMARBL)

            do autotroph = 1, autotroph_cnt
! CaCO3_form_zint only defined for calcifiers
                if (ecosys_diag_CaCO3_form_zint_indexInMARBL(autotroph) 
              ecosys_diag_CaCO3_form_zint(autotroph,iCell) = merge(marbl
                diags(ecosys_diag_CaCO3_form_zint_indexInMARBL(autotroph
                ecosysMissingValue, ecosys_diag_CaCO3_form_zint_allocate
                endif
            enddo  !  autotroph

         endif  !  config_ecosysTracers_diagnostic_fields_level4

      enddo  !  iCell

      call mpas_timer_stop("ecosys source-sink")

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_ecosys_compute!}}}

!***********************************************************************
!
!  routine ocn_tracer_ecosys_surface_flux_compute
!
!> \brief   computes a tracer tendency due to ecosys
!> \author  Mathew Maltrud
!> \date    11/01/2015
!> \details
!>  This routine computes a tracer tendency due to ecosys
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_ecosys_surface_flux_compute(activeTracers, ecos
      nTracers, nCellsSolve, zMid, minLevelCell, indexTemperature, index

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      ! two dimensional arrays
      real (kind=RKIND), dimension(:,:), intent(in) :: &
         zMid
      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         ecosysSurfaceFlux

      ! three dimensional arrays
      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         ecosysTracers
      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         activeTracers

      ! scalars
      integer, intent(in) :: nTracers, nCellsSolve, indexTemperature, in
      integer, dimension(:), intent(in) :: minLevelCell

      type (mpas_pool_type), intent(inout) :: forcingPool

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: ecosysAuxiliary,  &  ! additiona
                                        ecosysSeaIceCoupling

      integer :: numColumns, column, iCell, iLevelSurface, n

! input flux components in forcing pool
      real (kind=RKIND), dimension(:), pointer :: &
         atmosphericPressure,   &
         iceFraction,          &
         landIceFraction


! input flux components in ecosysAuxiliary
      real (kind=RKIND), dimension(:), pointer :: &
         windSpeedSquared10m,  &
         depositionFluxNO3,    &
         depositionFluxNH4,    &
         IRON_FLUX_IN,         &
         IRON_Solubility_wet,  &
         IRON_Solubility_dry,  &
         IRON_in_dust_fraction,&
         dust_FLUX_IN,         &
         dust_FLUX_WET,        &
         dust_FLUX_DRY,        &
         riverFluxNO3,         &
         riverFluxPO4,         &
         riverFluxDON,         &
         riverFluxDOP,         &
         riverFluxSiO3,        &
         riverFluxFe,          &
         riverFluxDIC,         &
         riverFluxALK,         &
         riverFluxDOC,         &
         atmosphericCO2,       &
         atmosphericCO2_ALT_CO2

! input flux components in ecosysSeaIceCoupling
      real (kind=RKIND), dimension(:), pointer :: &
         iceFluxDIC,           &
         iceFluxDON,           &
         iceFluxNO3,           &
         iceFluxSiO3,          &
         iceFluxNH4,           &
         iceFluxDOCr,          &
         iceFluxDust,          &
         iceFluxFeDissolved

   real (kind=RKIND), dimension(:,:), pointer :: iceFluxPhytoC, &
                                                 iceFluxDOC


! specific output fluxes
      real (kind=RKIND), dimension(:), pointer :: &
         CO2_gas_flux,             &
         CO2_alt_gas_flux,         &
         total_Chl

! input/output terms
      real (kind=RKIND), dimension(:), pointer :: &
         PH_PREV,              &
         PH_PREV_ALT_CO2

      !
      ! level 2 diagnostics
      !

      type (mpas_pool_type), pointer ::  &
         ecosysDiagFieldsLevel2

      real (kind=RKIND), dimension(:), pointer :: &
         ecosys_diag_pistonVel_O2,         &
         ecosys_diag_pistonVel_CO2,        &
         ecosys_diag_Schmidt_O2,           &
         ecosys_diag_Schmidt_CO2,          &
         ecosys_diag_O2_saturation,        &
         ecosys_diag_xkw,                  &
         ecosys_diag_u10sqr,               &
         ecosys_diag_CO2star,              &
         ecosys_diag_dCO2star,             &
         ecosys_diag_pCO2surface,          &
         ecosys_diag_dpCO2,                &
         ecosys_diag_CO2star_ALT_CO2,      &
         ecosys_diag_dCO2star_ALT_CO2,     &
         ecosys_diag_pCO2surface_ALT_CO2,  &
         ecosys_diag_dpCO2_ALT_CO2,        &
         ecosys_diag_atmPressure,          &
         ecosys_diag_ifrac

      call mpas_timer_start("ecosys surface flux")
      err = 0

      call mpas_pool_get_array(forcingPool, 'atmosphericPressure', atmos
      call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction)
      call mpas_pool_get_array(forcingPool, 'landIceFraction', landIceFr

      call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosysA

      call mpas_pool_get_array(ecosysAuxiliary, 'windSpeedSquared10m', w
      call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV', PH_PREV)
      call mpas_pool_get_array(ecosysAuxiliary, 'PH_PREV_ALT_CO2', PH_PR
      call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNO3', dep
      call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNH4', dep
      call mpas_pool_get_array(ecosysAuxiliary, 'IRON_FLUX_IN', IRON_FLU
      call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_IN', dust_FLU
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxNO3', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxPO4', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDON', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOP', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxSiO3', riverFl
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxFe', riverFlux
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDIC', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxALK', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOC', riverFlu
      call mpas_pool_get_array(ecosysAuxiliary, 'atmosphericCO2', atmosp
      call mpas_pool_get_array(ecosysAuxiliary, 'atmosphericCO2_ALT_CO2'

      call mpas_pool_get_array(ecosysAuxiliary, 'CO2_gas_flux', CO2_gas_
      call mpas_pool_get_array(ecosysAuxiliary, 'CO2_alt_gas_flux', CO2_
      call mpas_pool_get_array(ecosysAuxiliary, 'total_Chl', total_Chl)

      if (config_use_ecosysTracers_sea_ice_coupling) then

         call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling',

         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxPhytoC',
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDIC', ic
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxNO3', ic
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxSiO3', i
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxNH4', ic
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDOCr', i
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDOC', ic
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDON', ic
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxDust', i
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'iceFluxFeDissol

      endif
      if (config_use_ecosysTracers_iron_solubility_file) then
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_wet',
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_dry',
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_in_dust_fraction
        call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_WET', dust_
        call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_DRY', dust_
      endif

      if (config_ecosysTracers_diagnostic_fields_level2) then
         call mpas_pool_get_subpool(forcingPool, 'ecosysDiagFieldsLevel2
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_S
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_O
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_x
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_u
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_i
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_a
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_C
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_d
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_p
         call mpas_pool_get_array(ecosysDiagFieldsLevel2, 'ecosys_diag_d
      endif

!  for surface fluxes, marbl does all surface points in 1 call
      numColumns = 1
      column = 1
      !DWJ 08/05/2016: This loop needs OpenMP added to it.
      do iCell=1,nCellsSolve

         iLevelSurface = minLevelCell(iCell)

! load pH into saved state
         marbl_instances(1)%surface_flux_saved_state%state(surface_pH_in
            PH_PREV(iCell)
         marbl_instances(1)%surface_flux_saved_state%state(surface_pH_al
            PH_PREV_ALT_CO2(iCell)

! load surface forcing fields
         marbl_instances(1)%surface_flux_forcings(atmPressure_indexInMAR
            atmosphericPressure(iCell)*PascalsToAtmospheres
         marbl_instances(1)%surface_flux_forcings(ifrac_indexInMARBL)%fi
            iceFraction(iCell)
         marbl_instances(1)%surface_flux_forcings(u10sqr_indexInMARBL)%f
            windSpeedSquared10m(iCell)*convertLengthSquaredMKStoCGS
         marbl_instances(1)%surface_flux_forcings(atmCO2_indexInMARBL)%f
            atmosphericCO2(iCell)
         marbl_instances(1)%surface_flux_forcings(atmAltCO2_indexInMARBL
            atmosphericCO2_ALT_CO2(iCell)
         marbl_instances(1)%surface_flux_forcings(sst_indexInMARBL)%fiel
            activeTracers(indexTemperature,iLevelSurface,iCell)
         marbl_instances(1)%surface_flux_forcings(sss_indexInMARBL)%fiel
            activeTracers(indexSalinity,iLevelSurface,iCell)
         marbl_instances(1)%surface_flux_forcings(noxFlux_indexInMARBL)%
            depositionFluxNO3(iCell)
         marbl_instances(1)%surface_flux_forcings(nhyFlux_indexInMARBL)%
            depositionFluxNH4(iCell)

         if (config_use_ecosysTracers_iron_solubility_file) &
            IRON_FLUX_IN(iCell) = ( dust_FLUX_WET(iCell)*IRON_Solubility
                                    + dust_FLUX_DRY(iCell)*IRON_Solubili
                                    * IRON_in_dust_fraction(iCell)*1.e6_
         if (config_use_ecosystracers_sea_ice_coupling) &
            IRON_FLUX_IN(iCell) = (1.0_RKIND - iceFraction(iCell))*IRON_
                                + iceFluxFeDissolved(iCell)

! NOTE pass in total Fe and mult by parm_Fe_bioavail inside the flux rou
         marbl_instances(1)%surface_flux_forcings(ironFlux_indexInMARBL)
            IRON_FLUX_IN(iCell)
         marbl_instances(1)%surface_flux_forcings(dustFluxSurface_indexI
            dust_FLUX_IN(iCell)

! load surface values of all BGC prognostic variables
         do n = 1,ecosys_tracer_cnt
            marbl_instances(1)%tracers_at_surface(iCell,n) = &
                  ecosysTracers(ecosysIndexMARBLtoMPASO(n),iLevelSurface
         end do

      end do   !  iCell

! add in other fluxes after call to surface forcing
! marbl flux routine calculates:
!  gas fluxes of dic, dic_alt, o2
!  alk, alk_alt fluxes related to no3, nh4 deposition
!  can modify nh4 fluxes if the ocean EMITS them (not turned on yet in m
!  copies no3, nh4, iron deposition fluxes into output flux arrays
!  uses dust flux to calculate po4 and sio3 deposition fluxes

      call marbl_instances(1)%surface_flux_compute()

      if (marbl_instances(1)%StatusLog%labort_marbl) &
! NJ: ignore abort for MARBL warnings. NOTE: problem needs debugging.
!       call mpas_log_write("WARNING: problem in MARBL surface_flux_comp
        marbl_instances(1)%StatusLog%labort_marbl = .false.
        call marbl_instances(1)%StatusLog%erase()

! copy marbl output into mpas arrays

      column = 1
      do iCell=1,nCellsSolve

! copy updated surface fluxes
         do n = 1, ecosys_tracer_cnt
            ecosysSurfaceFlux(ecosysIndexMARBLtoMPASO(n),iCell) =  &
               marbl_instances(1)%surface_fluxes(iCell,n)
         end do

! gas fluxes (co2, o2) come back in CGS units
         ecosysSurfaceFlux(dic_ind_MPAS,iCell) = ecosysSurfaceFlux(dic_i
         ecosysSurfaceFlux(dic_alt_co2_ind_MPAS,iCell) = ecosysSurfaceFl
         ecosysSurfaceFlux(o2_ind_MPAS,iCell) = ecosysSurfaceFlux(o2_ind

! po4 and sio3 deposition fluxes come back in CGS units because they are
         ecosysSurfaceFlux(po4_ind_MPAS,iCell) = ecosysSurfaceFlux(po4_i
         ecosysSurfaceFlux(sio3_ind_MPAS,iCell) = ecosysSurfaceFlux(sio3

! copy updated pH
         PH_PREV(iCell) = marbl_instances(1)%surface_flux_saved_state%st
         PH_PREV_ALT_CO2(iCell) = &
            marbl_instances(1)%surface_flux_saved_state%state(surface_pH

! copy updated CO2 flux and total Chl
! gas fluxes come back in CGS units
         CO2_gas_flux(iCell) = marbl_instances(1)%surface_flux_output%sf

! marbl doesnt return alt_co2_flux anymore !?!?
!        CO2_alt_gas_flux(iCell) = marbl_instances(1)%surface_flux_outpu
         CO2_alt_gas_flux(iCell) = 0.0_RKIND
         total_Chl(iCell) = marbl_instances(1)%surface_flux_output%sfo(t

! add contribution from river fluxes
         ecosysSurfaceFlux(no3_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(no3_ind_MPAS,iCell) + riverFluxNO3(iCell)
         ecosysSurfaceFlux(po4_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(po4_ind_MPAS,iCell) + riverFluxPO4(iCell)
         ecosysSurfaceFlux(don_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(don_ind_MPAS,iCell) + riverFluxDON(iCell) 
         ecosysSurfaceFlux(donr_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(donr_ind_MPAS,iCell) + riverFluxDON(iCell)
         ecosysSurfaceFlux(dop_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(dop_ind_MPAS,iCell) + riverFluxDOP(iCell) 
         ecosysSurfaceFlux(dopr_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(dopr_ind_MPAS,iCell) + riverFluxDOP(iCell)
         ecosysSurfaceFlux(sio3_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(sio3_ind_MPAS,iCell) + riverFluxSiO3(iCell
         ecosysSurfaceFlux(fe_ind_MPAS,iCell) =  &
!  divide river Fe by bioavail since it is already the available to make
            ecosysSurfaceFlux(fe_ind_MPAS,iCell) + riverFluxFe(iCell) / 
         ecosysSurfaceFlux(dic_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(dic_ind_MPAS,iCell) + riverFluxDIC(iCell)
         ecosysSurfaceFlux(dic_alt_co2_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(dic_alt_co2_ind_MPAS,iCell) + riverFluxDIC
         ecosysSurfaceFlux(alk_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(alk_ind_MPAS,iCell) + riverFluxALK(iCell)
         ecosysSurfaceFlux(alk_alt_co2_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(alk_alt_co2_ind_MPAS,iCell) + riverFluxALK
         ecosysSurfaceFlux(doc_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(doc_ind_MPAS,iCell) + riverFluxDOC(iCell) 
         ecosysSurfaceFlux(docr_ind_MPAS,iCell) =  &
            ecosysSurfaceFlux(docr_ind_MPAS,iCell) + riverFluxDOC(iCell)

! now add contribution from sea ice fluxes if available (assume MKS)
         if (config_use_ecosysTracers_sea_ice_coupling) then
            ecosysSurfaceFlux(no3_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(no3_ind_MPAS,iCell) + iceFluxNO3(iCell)
            ecosysSurfaceFlux(don_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(don_ind_MPAS,iCell) + iceFluxDON(iCell)
            ecosysSurfaceFlux(nh4_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(nh4_ind_MPAS,iCell) + iceFluxNH4(iCell)
            ecosysSurfaceFlux(sio3_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(sio3_ind_MPAS,iCell) + iceFluxSiO3(iCel
            ecosysSurfaceFlux(fe_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(fe_ind_MPAS,iCell) + iceFluxFeDissolved
            ecosysSurfaceFlux(dic_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(dic_ind_MPAS,iCell) + iceFluxDIC(iCell)
            ecosysSurfaceFlux(alk_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(alk_ind_MPAS,iCell) + iceFluxDIC(iCell)
            ecosysSurfaceFlux(dic_alt_co2_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(dic_alt_co2_ind_MPAS,iCell) + iceFluxDI
            ecosysSurfaceFlux(doc_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(doc_ind_MPAS,iCell) + iceFluxDOC(1,iCel
               + iceFluxDOC(3,iCell)
! this is just a placeholder
            ecosysSurfaceFlux(donr_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(donr_ind_MPAS,iCell) + iceFluxDOCr(iCel

            ecosysSurfaceFlux(diatC_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(diatC_ind_MPAS,iCell) + iceFluxPhytoC(1
            ecosysSurfaceFlux(spC_ind_MPAS,iCell) =  &
               ecosysSurfaceFlux(spC_ind_MPAS,iCell) + iceFluxPhytoC(2,i
         endif

!explicitly set the rest of the fluxes to 0
         ecosysSurfaceFlux(lig_ind_MPAS,iCell)      = 0.0_RKIND
         ecosysSurfaceFlux(zooC_ind_MPAS,iCell)     = 0.0_RKIND
         ecosysSurfaceFlux(spChl_ind_MPAS,iCell)    = 0.0_RKIND
         ecosysSurfaceFlux(spFe_ind_MPAS,iCell)     = 0.0_RKIND
         ecosysSurfaceFlux(spCaCO3_ind_MPAS,iCell)  = 0.0_RKIND
         ecosysSurfaceFlux(spP_ind_MPAS,iCell)      = 0.0_RKIND
         ecosysSurfaceFlux(diatChl_ind_MPAS,iCell)  = 0.0_RKIND
         ecosysSurfaceFlux(diatFe_ind_MPAS,iCell)   = 0.0_RKIND
         ecosysSurfaceFlux(diatSi_ind_MPAS,iCell)   = 0.0_RKIND
         ecosysSurfaceFlux(diatP_ind_MPAS,iCell)    = 0.0_RKIND
         ecosysSurfaceFlux(diazC_ind_MPAS,iCell)    = 0.0_RKIND
         ecosysSurfaceFlux(diazChl_ind_MPAS,iCell)  = 0.0_RKIND
         ecosysSurfaceFlux(diazFe_ind_MPAS,iCell)   = 0.0_RKIND
         ecosysSurfaceFlux(diazP_ind_MPAS,iCell)    = 0.0_RKIND

! level 2 diagnostics of surface fields

         if (config_ecosysTracers_diagnostic_fields_level2) then

           ecosys_diag_pistonVel_O2(iCell) = merge(marbl_instances(1)%su
             diags(ecosys_diag_pistonVel_O2_indexInMARBL)%field_2d(colum
             ecosysMissingValue, ecosys_diag_pistonVel_O2_allocatedInMAR

           ecosys_diag_pistonVel_CO2(iCell) = merge(marbl_instances(1)%s
             diags(ecosys_diag_pistonVel_CO2_indexInMARBL)%field_2d(colu
             ecosysMissingValue, ecosys_diag_pistonVel_CO2_allocatedInMA

           ecosys_diag_Schmidt_O2(iCell) = merge(marbl_instances(1)%surf
             diags(ecosys_diag_Schmidt_O2_indexInMARBL)%field_2d(column)
             ecosysMissingValue, ecosys_diag_Schmidt_O2_allocatedInMARBL

           ecosys_diag_Schmidt_CO2(iCell) = merge(marbl_instances(1)%sur
             diags(ecosys_diag_Schmidt_CO2_indexInMARBL)%field_2d(column
             ecosysMissingValue, ecosys_diag_Schmidt_CO2_allocatedInMARB

           ecosys_diag_O2_saturation(iCell) = merge(marbl_instances(1)%s
             diags(ecosys_diag_O2_saturation_indexInMARBL)%field_2d(colu
             ecosysMissingValue, ecosys_diag_O2_saturation_allocatedInMA

           ecosys_diag_xkw(iCell) = merge(marbl_instances(1)%surface_flu
             diags(ecosys_diag_xkw_indexInMARBL)%field_2d(column),  &
             ecosysMissingValue, ecosys_diag_xkw_allocatedInMARBL)

! no u10sqr diagnostic in marbl so use forcing field
           ecosys_diag_u10sqr(iCell) = marbl_instances(1)%surface_flux_f

           ecosys_diag_ifrac(iCell) = merge(marbl_instances(1)%surface_f
             diags(ecosys_diag_ifrac_indexInMARBL)%field_2d(column),  &
             ecosysMissingValue, ecosys_diag_ifrac_allocatedInMARBL)

! convert back to Pa
           ecosys_diag_atmPressure(iCell) = merge(marbl_instances(1)%sur
             diags(ecosys_diag_atmPressure_indexInMARBL)%field_2d(column
             ecosysMissingValue, ecosys_diag_atmPressure_allocatedInMARB

           ecosys_diag_CO2star(iCell) = merge(marbl_instances(1)%surface
             diags(ecosys_diag_CO2star_indexInMARBL)%field_2d(column),  
             ecosysMissingValue, ecosys_diag_CO2star_allocatedInMARBL)

           ecosys_diag_dCO2star(iCell) = merge(marbl_instances(1)%surfac
             diags(ecosys_diag_dCO2star_indexInMARBL)%field_2d(column), 
             ecosysMissingValue, ecosys_diag_dCO2star_allocatedInMARBL)

           ecosys_diag_pCO2surface(iCell) = merge(marbl_instances(1)%sur
             diags(ecosys_diag_pCO2surface_indexInMARBL)%field_2d(column
             ecosysMissingValue, ecosys_diag_pCO2surface_allocatedInMARB

           ecosys_diag_dpCO2(iCell) = merge(marbl_instances(1)%surface_f
             diags(ecosys_diag_dpCO2_indexInMARBL)%field_2d(column),  &
             ecosysMissingValue, ecosys_diag_dpCO2_allocatedInMARBL)

           ecosys_diag_CO2star_ALT_CO2(iCell) = merge(marbl_instances(1)
             diags(ecosys_diag_CO2star_ALT_CO2_indexInMARBL)%field_2d(co
             ecosysMissingValue, ecosys_diag_CO2star_ALT_CO2_allocatedIn

           ecosys_diag_dCO2star_ALT_CO2(iCell) = merge(marbl_instances(1
             diags(ecosys_diag_dCO2star_ALT_CO2_indexInMARBL)%field_2d(c
             ecosysMissingValue, ecosys_diag_dCO2star_ALT_CO2_allocatedI

           ecosys_diag_pCO2surface_ALT_CO2(iCell) = merge(marbl_instance
             diags(ecosys_diag_pCO2surface_ALT_CO2_indexInMARBL)%field_2
             ecosysMissingValue, ecosys_diag_pCO2surface_ALT_CO2_allocat

           ecosys_diag_dpCO2_ALT_CO2(iCell) = merge(marbl_instances(1)%s
             diags(ecosys_diag_dpCO2_ALT_CO2_indexInMARBL)%field_2d(colu
             ecosysMissingValue, ecosys_diag_dpCO2_ALT_CO2_allocatedInMA

         endif  !  level 2 diagnostics

         column = column + 1
      enddo  !  iCell

      call mpas_timer_stop("ecosys surface flux")

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_ecosys_surface_flux_compute!}}}

!***********************************************************************
!
!  routine ocn_tracer_ecosys_init
!
!> \brief   Initializes ocean surface restoring
!> \author  Mathew Maltrud
!> \date    11/01/2015
!> \details
!>  This routine initializes fields required for tracer surface flux res
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_ecosys_init(domain,err)!{{{

      type (domain_type), intent(inout) :: domain !< Input/Output: domai

      integer, intent(out) :: err !< Output: error flag

      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: ecosysAuxiliary
      type (mpas_pool_type), pointer :: ecosysMonthlyForcing
      type (mpas_pool_type), pointer :: verticalMeshPool

      ! three dimensional pointers
      real (kind=RKIND), dimension(:,:,:), pointer :: &
        ecosysTracers

      real (kind=RKIND), dimension(:), pointer :: &
         refZMid, refLayerThickness

! input flux components in ecosysAuxiliary
      real (kind=RKIND), dimension(:), pointer :: &
         depositionFluxNO3,    &
         depositionFluxNH4,    &
         IRON_FLUX_IN,         &
         IRON_Solubility_wet,  &
         IRON_Solubility_dry,  &
         IRON_in_dust_fraction,&
         dust_FLUX_IN,         &
         dust_FLUX_WET,        &
         dust_FLUX_DRY,        &
         riverFluxNO3,         &
         riverFluxPO4,         &
         riverFluxDON,         &
         riverFluxDOP,         &
         riverFluxSiO3,        &
         riverFluxFe,          &
         riverFluxDIC,         &
         riverFluxALK,         &
         riverFluxDOC

! input flux components in ecosysMonthlyForcing
      real (kind=RKIND), dimension(:), pointer :: &
         depositionFluzNO3,    &
         depositionFluzNH4,    &
         IRON_FLUZ_IN,         &
         IRON_Zolubility_wet,  &
         IRON_Zolubility_dry,  &
         IRON_in_duzt_fraction,&
         dust_FLUZ_IN,         &
         dust_FLUZ_WET,        &
         dust_FLUZ_DRY,        &
         riverFluzNO3,         &
         riverFluzPO4,         &
         riverFluzDON,         &
         riverFluzDOP,         &
         riverFluzSiO3,        &
         riverFluzFe,          &
         riverFluzDIC,         &
         riverFluzALK,         &
         riverFluzDOC

      ! scalars
      integer :: nTracers, numColumnsMax, iLevel, n

      ! scalar pointers
      integer, pointer :: nVertLevels, index_dummy, nCellsSolve

      character(len=strKIND) :: &
         forcingIntervalMonthly,  &
         forcingReferenceTimeMonthly,  &
         fieldIndexNameForMPAS,  &
         fieldNameForMPAS

! maltrud marbl char_len = 384
      character(len=384) :: &
         fieldNameInMARBL

      logical :: foundIndex

      real (kind=RKIND) :: &
         zTop, zBot

      real (kind=RKIND), allocatable, dimension(:) :: &
         zt, zw, dz

      real (kind=RKIND) :: &
         convertLengthScale = 100.0_RKIND

      !
      ! get tracers pools
      !

      err = 0

      if (config_use_ecosysTracers) then

      !
      ! Get tracer group so we can get the number of tracers in it
      !

      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTrace

    !-------------------------------------------------------------------
    !  MARBL setup is 3 steps:
    !  1) Configure (set variables that affect tracer count / other parm
    !  2) Initialize ("lock" config vars so the aren't changed during in
    !     or in the time loop; write config vars to log; set parameters)
    !  3) Complete setup ("lock" parmameters so they aren't changed duri
    !     time loop; write parameters to log)
    !
    !  can set up saved state, tracers, and forcing fields after (3)
    !-------------------------------------------------------------------

    !-------------------------------------------------------------------
    !  get necessary vertical mesh quantities
    !  for init, just use the reference vertical grid
    !-------------------------------------------------------------------

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nCe
      call mpas_pool_get_subpool(domain % blocklist % structs, 'vertical
      call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
      call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness', re

      allocate(zt(nVertLevels), zw(nVertLevels), dz(nVertLevels))
      zTop = 0.0_RKIND
      do iLevel=1, nVertLevels
         zt(iLevel) = -1.0_RKIND*refZMid(iLevel)*convertLengthScale
         dz(iLevel) = refLayerThickness(iLevel)*convertLengthScale
         zBot = zTop + refLayerThickness(iLevel)
         zw(iLevel) = zBot*convertLengthScale
         zTop = zBot
      enddo


    !-------------------------------------------------------------------
    !  Configure marbl
    !-------------------------------------------------------------------

! NOTE below didnt work so hardwired in marbl_settings_mod.F90
!    call marbl_instances%put_setting('ciso_on', .false.)
!    call marbl_instances%put_setting('ciso_lsource_sink', .false.)

    !-------------------------------------------------------------------
    !  Initialize marbl
    !-------------------------------------------------------------------

     call marbl_instances(1)%init(                      &
          gcm_num_levels = nVertLevels,                 &
          gcm_num_PAR_subcols = 1,                      &
          gcm_num_elements_surface_flux = nCellsSolve,  &
          gcm_delta_z = dz,                             &
          gcm_zw = zw,                                  &
          gcm_zt = zt,                                  &
          lgcm_has_global_ops = .false.)

     if (marbl_instances(1)%StatusLog%labort_marbl) &
        call mpas_log_write("WARNING: problem in MARBL initialization", 
        call marbl_instances(1)%StatusLog%erase()

     ! Make sure MARBL tracer count lines up with what MPASO expects
      nTracers = size(ecosysTracers, dim=1)

! NOTE we dont actually have a value for marbl_actual_tracer_cnt
!     if (marbl_actual_tracer_cnt /= nTracers) then
!      write(log_message,"(A,I0,A,I0)") 'MARBL is computing tendencies f
!                 marbl_actual_tracer_cnt, ' tracers, but MPAS-OCEAN is 
!                 ecosys_tracer_cnt
!        err = 1
!        return
!     endif

      deallocate(zt, zw, dz)

    !-------------------------------------------------------------------
    !  make connections between marbl and mpaso
    !-------------------------------------------------------------------

! figure out correspondence of marbl to mpaso specific indices
     allocate(ecosysIndexMARBLtoMPASO(ecosys_tracer_cnt))
     allocate(ecosysIndexMPASOtoMARBL(ecosys_tracer_cnt))
     ecosysIndexMARBLtoMPASO = -999
     ecosysIndexMPASOtoMARBL = -999

     do n = 1, ecosys_tracer_cnt

        fieldNameInMARBL = marbl_instances(1)%tracer_metadata(n)%short_n
        fieldNameForMPAS = trim(fieldNameInMARBL)
        fieldIndexNameForMPAS = 'index_'//trim(fieldNameInMARBL)
        logMessage = ' looking for '//trim(fieldIndexNameForMPAS)
        if (verbose) call mpas_log_write(trim(logMessage))
        call mpas_pool_get_dimension(tracersPool, trim(fieldIndexNameFor
        if (index_dummy > 0) then
           ecosysIndexMARBLtoMPASO(n) = index_dummy
           ecosysIndexMPASOtoMARBL(index_dummy) = n
           logMessage = ' found '//trim(fieldIndexNameForMPAS)
           if (verbose) call mpas_log_write(trim(logMessage))
!          write(*,*)' MARBL index = ', n
!          write(*,*)' MPASO index = ', ecosysIndexMARBLtoMPASO(n)
           call ocn_ecosys_assign_MPAS_indices_prognostic(fieldNameForMP
        endif
    end do

! make sure all field indices were found
    do n = 1, ecosys_tracer_cnt
       if (ecosysIndexMARBLtoMPASO(n) == -999) call mpas_log_write(  &
          "' could not find MARBL index for '//trim(marbl_instances(1)%t
    enddo
    if (any(ecosysIndexMARBLtoMPASO <= 0)) then
       err = 1
       return
    endif

! set indices for surface forcing
    u10sqr_indexInMARBL          = marbl_instances(1)%surface_flux_forci
    ifrac_indexInMARBL           = marbl_instances(1)%surface_flux_forci
    sst_indexInMARBL             = marbl_instances(1)%surface_flux_forci
    sss_indexInMARBL             = marbl_instances(1)%surface_flux_forci
    atmPressure_indexInMARBL     = marbl_instances(1)%surface_flux_forci
    atmCO2_indexInMARBL          = marbl_instances(1)%surface_flux_forci
    atmAltCO2_indexInMARBL       = marbl_instances(1)%surface_flux_forci
    dustFluxSurface_indexInMARBL = marbl_instances(1)%surface_flux_forci
    ironFlux_indexInMARBL        = marbl_instances(1)%surface_flux_forci
    noxFlux_indexInMARBL         = marbl_instances(1)%surface_flux_forci
    nhyFlux_indexInMARBL         = marbl_instances(1)%surface_flux_forci

! set indices for interior forcing
    dustFlux_indexInMARBL    = marbl_instances(1)%interior_tendency_forc
    shortwave_indexInMARBL   = marbl_instances(1)%interior_tendency_forc
    PAR_col_frac_indexInMARBL = marbl_instances(1)%interior_tendency_for
    temperature_indexInMARBL = marbl_instances(1)%interior_tendency_forc
    salinity_indexInMARBL    = marbl_instances(1)%interior_tendency_forc
    pressure_indexInMARBL    = marbl_instances(1)%interior_tendency_forc
    fesedFlux_indexInMARBL   = marbl_instances(1)%interior_tendency_forc

    call ocn_ecosys_init_indices

! search for interior diagnostic field indices
    ecosys_interior_diagnostics_cnt = size(marbl_instances(1)%interior_t
    do n = 1, ecosys_interior_diagnostics_cnt
       fieldNameInMARBL = marbl_instances(1)%interior_tendency_diags%dia
       fieldNameForMPAS = trim(fieldNameInMARBL)
       index_dummy = n
       foundIndex = .false.
       call ocn_ecosys_assign_MPAS_indices_diagnostic(fieldNameForMPAS, 
       logMessage = ' could not find MARBL interior diagnostic index for
       if (.not. foundIndex) call mpas_log_write(trim(logMessage))
    end do

! search for surface diagnostic field indices
    ecosys_surface_forcing_diagnostics_cnt = size(marbl_instances(1)%sur
    do n = 1, ecosys_surface_forcing_diagnostics_cnt
       fieldNameInMARBL = marbl_instances(1)%surface_flux_diags%diags(n)
       fieldNameForMPAS = trim(fieldNameInMARBL)
       index_dummy = n
       foundIndex = .false.
       call ocn_ecosys_assign_MPAS_indices_diagnostic(fieldNameForMPAS, 
       logMessage = ' could not find MARBL surface diagnostic index for 
       if (.not. foundIndex) call mpas_log_write(trim(logMessage))
    end do

! no marbl diagnostic for u10sqr so use the forcing index instead
    ecosys_diag_u10sqr_indexInMARBL = u10sqr_indexInMARBL

    if (verbose) call ocn_ecosys_echo_indices

      !
      ! for now only do 1 column at a time
      !
    numColumnsMax = 1

      ! identify saved state indices as defined by MARBL
    surface_pH_indexInMARBL = marbl_instances(1)%surf_state_ind%ph_surf
    surface_pH_altCO2_indexInMARBL = marbl_instances(1)%surf_state_ind%p
    interior_pH_indexInMARBL = marbl_instances(1)%interior_state_ind%ph_
    interior_pH_altCO2_indexInMARBL = marbl_instances(1)%interior_state_

      ! tell MARBL we want CO2 flux and total Chl field for (short-wave 

    call marbl_instances(1)%surface_flux_output%add_sfo(   &
          num_elements = nCellsSolve,                      &
          field_name   = "flux_co2",                       &
          sfo_id       = co2_flux_indexInMARBL,            &
          marbl_status_log = marbl_instances(1)%StatusLog)

    if (marbl_instances(1)%StatusLog%labort_marbl) &
        call mpas_log_write("WARNING: problem in MARBL flux_co2 initiali
        call marbl_instances(1)%StatusLog%erase()

! marbl doesnt return flux_alt_co2 anymore ???!!!
!      call marbl_instances(1)%surface_flux_output%add_sfo(  &
!             num_elements = nCellsSolve,                    &
!             field_name   = "flux_alt_co2",                 &
!             sfo_id       = co2_flux_alt_co2_indexInMARBL,  &
!             marbl_status_log = marbl_instances(1)%StatusLog)

    call marbl_instances(1)%surface_flux_output%add_sfo(  &
          num_elements = nCellsSolve,                    &
          field_name   = "totalChl",                     &
          sfo_id       = totalChl_indexInMARBL,          &
          marbl_status_log = marbl_instances(1)%StatusLog)

      if (marbl_instances(1)%StatusLog%labort_marbl) &
        call mpas_log_write("WARNING: problem in MARBL totalChl initiali
        call marbl_instances(1)%StatusLog%erase()

! initialize monthly forcing to be read from file

      forcingIntervalMonthly = "0000-01-00_00:00:00"
      forcingReferenceTimeMonthly = "0000-01-15_00:00:00"

      call MPAS_forcing_init_group( forcingGroupHead,  &
                "ecosysMonthlyClimatology", &
                domain, &
                '0000-01-01_00:00:00', &
                '0000-01-01_00:00:00', &
                '0001-00-00_00:00:00', &
                config_do_restart)

      call mpas_pool_get_subpool(domain % blocklist % structs, 'forcing'
      call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosysA

! make sure that if config_use_ecosysTracers_atm_dust_from_coupler is tr
!  config_use_ecosysTracers_iron_solubility_file is also true

      if (config_use_ecosysTracers_atm_dust_from_coupler .and.  &
          .not. config_use_ecosysTracers_iron_solubility_file) then
        call mpas_log_write('Abort: In ocn_tracer_ecosys_init' // &
            ' must have config_use_ecosysTracers_iron_solubility_file tr
            'config_use_ecosysTracers_atm_dust_from_coupler is true', MP
      endif

      call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNO3', dep
      call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNH4', dep
      call mpas_pool_get_array(ecosysAuxiliary, 'IRON_FLUX_IN', IRON_FLU
      call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_IN', dust_FLU
      if (config_use_ecosysTracers_iron_solubility_file) then
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_wet',
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_dry',
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_in_dust_fraction
        call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_WET', dust_
        call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_DRY', dust_
      endif
      if (.not. config_use_ecosysTracers_river_inputs_from_coupler) then
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxNO3', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxPO4', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDON', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOP', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxSiO3', river
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxFe', riverFl
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDIC', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxALK', riverF
        call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOC', riverF
      endif

      call mpas_pool_get_subpool(domain % blocklist % structs, 'ecosysMo

      call mpas_pool_get_array(ecosysMonthlyForcing, 'depositionFluzNO3'
      call mpas_pool_get_array(ecosysMonthlyForcing, 'depositionFluzNH4'
      call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_FLUZ_IN', IRO
      call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_IN', dus
      if (config_use_ecosysTracers_iron_solubility_file) then
        call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_Zolubility_
        call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_Zolubility_
        call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_in_duzt_fra
        call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_WET', 
        call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_DRY', 
      endif
      if (.not. config_use_ecosysTracers_river_inputs_from_coupler) then
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzNO3', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzPO4', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDON', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDOP', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzSiO3', 
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzFe', ri
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDIC', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzALK', r
        call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDOC', r
      endif

      call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'depositionFluzNO3', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'depositionFluzNO3',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

      call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'depositionFluzNH4', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'depositionFluzNH4',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

      if (.not. config_use_ecosysTracers_iron_solubility_file) then
        call MPAS_forcing_init_field( domain % streamManager, &
                  forcingGroupHead, &
                  'ecosysMonthlyClimatology', &
                  'IRON_FLUZ_IN', &
                  'ecosys_monthly_flux', &
                  'ecosysMonthlyForcing',  &
                  'IRON_FLUZ_IN',  &
                  'linear',  &
                  forcingReferenceTimeMonthly,  &
                  forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                  forcingGroupHead, &
                  'ecosysMonthlyClimatology', &
                  'dust_FLUZ_IN', &
                  'ecosys_monthly_flux', &
                  'ecosysMonthlyForcing',  &
                  'dust_FLUZ_IN',  &
                  'linear',  &
                  forcingReferenceTimeMonthly,  &
                  forcingIntervalMonthly)
      else
        call MPAS_forcing_init_field( domain % streamManager, &
                  forcingGroupHead, &
                  'ecosysMonthlyClimatology', &
                  'IRON_Zolubility_wet', &
                  'ecosys_monthly_flux', &
                  'ecosysMonthlyForcing',  &
                  'IRON_Zolubility_wet',  &
                  'linear',  &
                  forcingReferenceTimeMonthly,  &
                  forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                  forcingGroupHead, &
                  'ecosysMonthlyClimatology', &
                  'IRON_Zolubility_dry', &
                  'ecosys_monthly_flux', &
                  'ecosysMonthlyForcing',  &
                  'IRON_Zolubility_dry',  &
                  'linear',  &
                  forcingReferenceTimeMonthly,  &
                  forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                  forcingGroupHead, &
                  'ecosysMonthlyClimatology', &
                  'IRON_in_duzt_fraction', &
                  'ecosys_monthly_flux', &
                  'ecosysMonthlyForcing',  &
                  'IRON_in_duzt_fraction',  &
                  'linear',  &
                  forcingReferenceTimeMonthly,  &
                  forcingIntervalMonthly)
      endif

! only read in river fluxes if not getting them from coupler
      if (.not. config_use_ecosysTracers_river_inputs_from_coupler) then

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzNO3', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzNO3',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzPO4', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzPO4',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzDON', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzDON',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzDOP', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzDOP',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzSiO3', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzSiO3',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzFe', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzFe',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzDIC', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzDIC',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzALK', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzALK',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

        call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'ecosysMonthlyClimatology', &
                'riverFluzDOC', &
                'ecosys_monthly_flux', &
                'ecosysMonthlyForcing',  &
                'riverFluzDOC',  &
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

      endif  ! config_use_ecosysTracers_river_inputs_from_coupler

      call MPAS_forcing_init_field_data( forcingGroupHead, &
        'ecosysMonthlyClimatology',  &
         domain % streamManager,  &
         config_do_restart, &
         .false.)

      end if  !  config_use_ecosysTracers)

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_ecosys_init!}}}

!***********************************************************************

!***********************************************************************
!
!  routine get_ecosysData
!
!> \brief   retrieve data needed to compute ecosys deposition and runoff
!> \author  Mathew Maltrud
!> \date    03/07/16
!> \details
!>  This routine calls mpas_forcing routines to acquire needed ecosys fo
!>    between time levels.  directly copied from ocn_get_shortWaveData.
!
!-----------------------------------------------------------------------

    subroutine ocn_get_ecosysData( streamManager, &
        domain, &
        simulationClock, &
        firstTimeStep) !{{{

        type (MPAS_streamManager_type), intent(inout) :: streamManager

        type (domain_type) :: domain
        type (MPAS_timeInterval_type) :: timeStepEco
        type (MPAS_clock_type) :: simulationClock

        logical, intent(in) :: firstTimeStep
        real(kind=RKIND) :: dt

        type (mpas_pool_type), pointer :: forcingPool
        type (mpas_pool_type), pointer :: meshPool
        type (mpas_pool_type), pointer :: ecosysAuxiliary
        type (mpas_pool_type), pointer :: ecosysMonthlyForcing

        real (kind=RKIND), dimension(:), pointer :: &
         depositionFluxNO3,    &
         depositionFluxNH4,    &
         IRON_FLUX_IN,         &
         dust_FLUX_IN,         &
         dust_FLUX_WET,        &
         dust_FLUX_DRY,        &
         IRON_Solubility_wet,  &
         IRON_Solubility_dry,  &
         IRON_in_dust_fraction,&
         riverFluxNO3,         &
         riverFluxPO4,         &
         riverFluxDON,         &
         riverFluxDOP,         &
         riverFluxSiO3,        &
         riverFluxFe,          &
         riverFluxDIC,         &
         riverFluxALK,         &
         riverFluxDOC

! input flux components in ecosysMonthlyForcing
        real (kind=RKIND), dimension(:), pointer :: &
         depositionFluzNO3,    &
         depositionFluzNH4,    &
         IRON_FLUZ_IN,         &
         dust_FLUZ_IN,         &
         dust_FLUZ_WET,        &
         dust_FLUZ_DRY,        &
         IRON_Zolubility_wet,  &
         IRON_Zolubility_dry,  &
         IRON_in_duzt_fraction,&
         riverFluzNO3,         &
         riverFluzPO4,         &
         riverFluzDON,         &
         riverFluzDOP,         &
         riverFluzSiO3,        &
         riverFluzFe,          &
         riverFluzDIC,         &
         riverFluzALK,         &
         riverFluzDOC

        integer, pointer :: nCells
        integer :: iCell

        call mpas_set_timeInterval(timeStepEco,timeString=config_dt)
        call mpas_get_timeInterval(timeStepEco,dt=dt)

        if (firstTimeStep .and. config_do_restart) then
          call MPAS_forcing_get_forcing(forcingGroupHead, &
             'ecosysMonthlyClimatology', streamManager, 0.0_RKIND)
        else
          call MPAS_forcing_get_forcing(forcingGroupHead, &
             'ecosysMonthlyClimatology', streamManager, dt)
        endif

        call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh',
        call mpas_pool_get_subpool(domain % blocklist % structs, 'forcin
        call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecosy
        call mpas_pool_get_subpool(domain % blocklist % structs, 'ecosys

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNO3', d
        call mpas_pool_get_array(ecosysAuxiliary, 'depositionFluxNH4', d
        call mpas_pool_get_array(ecosysAuxiliary, 'IRON_FLUX_IN', IRON_F
        call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_IN', dust_F
        if (config_use_ecosysTracers_iron_solubility_file) then
          call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_wet
          call mpas_pool_get_array(ecosysAuxiliary, 'IRON_Solubility_dry
          call mpas_pool_get_array(ecosysAuxiliary, 'IRON_in_dust_fracti
          call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_WET', dus
          call mpas_pool_get_array(ecosysAuxiliary, 'dust_FLUX_DRY', dus
        endif
        if (.not. config_use_ecosysTracers_river_inputs_from_coupler) th
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxNO3', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxPO4', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDON', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOP', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxSiO3', riv
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxFe', river
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDIC', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxALK', rive
          call mpas_pool_get_array(ecosysAuxiliary, 'riverFluxDOC', rive
        endif

        call mpas_pool_get_array(ecosysMonthlyForcing, 'depositionFluzNO
        call mpas_pool_get_array(ecosysMonthlyForcing, 'depositionFluzNH
        call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_FLUZ_IN', I
        call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_IN', d
        if (config_use_ecosysTracers_iron_solubility_file) then
          call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_Zolubilit
          call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_Zolubilit
          call mpas_pool_get_array(ecosysMonthlyForcing, 'IRON_in_duzt_f
          call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_WET'
          call mpas_pool_get_array(ecosysMonthlyForcing, 'dust_FLUZ_DRY'
        endif
        if (.not. config_use_ecosysTracers_river_inputs_from_coupler) th
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzNO3',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzPO4',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDON',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDOP',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzSiO3'
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzFe', 
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDIC',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzALK',
          call mpas_pool_get_array(ecosysMonthlyForcing, 'riverFluzDOC',
        endif

        do iCell = 1, nCells
           depositionFluxNO3(iCell) = depositionFluzNO3(iCell)
           depositionFluxNH4(iCell) = depositionFluzNH4(iCell)
           if (config_use_ecosysTracers_iron_solubility_file) then
! calculate Fe flux from dust, solubility, fraction
! Fe flux units are mmol/m2/s, dust is kg/m2/s
! use same value for atomic weight of Fe as mpas-seaice and MarBL
             IRON_Solubility_wet(iCell)   = IRON_Zolubility_wet(iCell)
             IRON_Solubility_dry(iCell)   = IRON_Zolubility_dry(iCell)
             IRON_in_dust_fraction(iCell) = IRON_in_duzt_fraction(iCell)

! only use dust fluxes from file if not coming from the coupler
             if (.not. config_use_ecosysTracers_atm_dust_from_coupler) t
               dust_FLUX_WET(iCell) = dust_FLUZ_WET(iCell)
               dust_FLUX_DRY(iCell) = dust_FLUZ_DRY(iCell)
               dust_FLUX_IN(iCell)  = dust_FLUX_WET(iCell) + dust_FLUX_D
             endif

           else
             IRON_FLUX_IN(iCell)   = IRON_FLUZ_IN(iCell)
             dust_FLUX_IN(iCell)   = dust_FLUZ_IN(iCell)
           endif
        enddo

        if (.not. config_use_ecosysTracers_river_inputs_from_coupler) th
          do iCell = 1, nCells
            riverFluxNO3(iCell)      = riverFluzNO3(iCell)
            riverFluxPO4(iCell)      = riverFluzPO4(iCell)
            riverFluxDON(iCell)      = riverFluzDON(iCell)
            riverFluxDOP(iCell)      = riverFluzDOP(iCell)
            riverFluxSiO3(iCell)     = riverFluzSiO3(iCell)
            riverFluxFe(iCell)       = riverFluzFe(iCell)
            riverFluxDIC(iCell)      = riverFluzDIC(iCell)
            riverFluxALK(iCell)      = riverFluzALK(iCell)
            riverFluxDOC(iCell)      = riverFluzDOC(iCell)
          enddo
        endif

    end subroutine ocn_get_ecosysData!}}}

!***********************************************************************
!
!  routine ocn_ecosys_forcing_write_restart
!
!> \brief   writes restart timestamp for ecosys data to be read in on fu
!> \author  Mathew Maltrud
!> \date    03/07/2016

!
!-----------------------------------------------------------------------

   subroutine ocn_ecosys_forcing_write_restart(domain)!{{{

      type(domain_type) :: domain

      call MPAS_forcing_write_restart_times(forcingGroupHead)

    end subroutine ocn_ecosys_forcing_write_restart!}}}

!***********************************************************************
!
!  routine ocn_ecosys_assign_MPAS_indices_prognostic
!
!> \brief   find the specific field index corresponding to what is assig
!> \author  Mathew Maltrud
!> \date    07/20/2017

!
!-----------------------------------------------------------------------

   subroutine ocn_ecosys_assign_MPAS_indices_prognostic(field_name, inde

      character(len=strKIND), intent(in) :: field_name
      integer, intent(inout) :: index_dummy

      if (trim(field_name) == 'PO4')      po4_ind_MPAS            = inde
      if (trim(field_name) == 'NO3')      no3_ind_MPAS            = inde
      if (trim(field_name) == 'SiO3')     sio3_ind_MPAS           = inde
      if (trim(field_name) == 'NH4')      nh4_ind_MPAS            = inde
      if (trim(field_name) == 'Fe')       fe_ind_MPAS             = inde
      if (trim(field_name) == 'Lig')      lig_ind_MPAS            = inde
      if (trim(field_name) == 'O2')       o2_ind_MPAS             = inde
      if (trim(field_name) == 'DIC')      dic_ind_MPAS            = inde
      if (trim(field_name) == 'DIC_ALT_CO2') dic_alt_co2_ind_MPAS = inde
      if (trim(field_name) == 'ALK')      alk_ind_MPAS            = inde
      if (trim(field_name) == 'ALK_ALT_CO2') alk_alt_co2_ind_MPAS = inde
      if (trim(field_name) == 'DOC')      doc_ind_MPAS            = inde
      if (trim(field_name) == 'DON')      don_ind_MPAS            = inde
      if (trim(field_name) == 'DOP')      dop_ind_MPAS            = inde
      if (trim(field_name) == 'DOPr')     dopr_ind_MPAS           = inde
      if (trim(field_name) == 'DONr')     donr_ind_MPAS           = inde
      if (trim(field_name) == 'DOCr')     docr_ind_MPAS           = inde
      if (trim(field_name) == 'zooC')     zooC_ind_MPAS           = inde
      if (trim(field_name) == 'spChl')    spChl_ind_MPAS          = inde
      if (trim(field_name) == 'spC')      spC_ind_MPAS            = inde
      if (trim(field_name) == 'spFe')     spFe_ind_MPAS           = inde
      if (trim(field_name) == 'spP')      spP_ind_MPAS            = inde
      if (trim(field_name) == 'spCaCO3')  spCaCO3_ind_MPAS        = inde
      if (trim(field_name) == 'diatChl')  diatChl_ind_MPAS        = inde
      if (trim(field_name) == 'diatC')    diatC_ind_MPAS          = inde
      if (trim(field_name) == 'diatFe')   diatFe_ind_MPAS         = inde
      if (trim(field_name) == 'diatP')    diatP_ind_MPAS          = inde
      if (trim(field_name) == 'diatSi')   diatSi_ind_MPAS         = inde
      if (trim(field_name) == 'diazChl')  diazChl_ind_MPAS        = inde
      if (trim(field_name) == 'diazC')    diazC_ind_MPAS          = inde
      if (trim(field_name) == 'diazFe')   diazFe_ind_MPAS         = inde
      if (trim(field_name) == 'diazP')    diazP_ind_MPAS          = inde

    end subroutine ocn_ecosys_assign_MPAS_indices_prognostic!}}}

!***********************************************************************
!
!  routine ocn_ecosys_assign_MPAS_indices_diagnostic
!
!> \brief   find the specific field index corresponding to what is assig
!> \author  Mathew Maltrud
!> \date    07/20/2017

!
!-----------------------------------------------------------------------

   subroutine ocn_ecosys_assign_MPAS_indices_diagnostic(field_name, inde

      character(strKIND), intent(in) :: field_name
      integer, intent(inout) :: indexInMARBL
      logical, intent(inout) :: found

! level 1 diagnostics, no depth dependence

      if (trim(field_name) == 'photoC_TOT_zint') then
         ecosys_diag_photoC_TOT_zint_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_TOT_zint_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_TOT_zint') then
         ecosys_diag_photoC_NO3_TOT_zint_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_TOT_zint_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'O2_ZMIN') then
         ecosys_diag_O2_ZMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_O2_ZMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'O2_ZMIN_DEPTH') then
         ecosys_diag_O2_ZMIN_DEPTH_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_O2_ZMIN_DEPTH_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'calcToSed') then
         ecosys_diag_calcToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_calcToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'calcToSed_ALT_CO2') then
         ecosys_diag_calcToSed_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_calcToSed_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pocToSed') then
         ecosys_diag_pocToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_pocToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pfeToSed') then
         ecosys_diag_pfeToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_pfeToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'SedDenitrif') then
         ecosys_diag_SedDenitrif_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SedDenitrif_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Jint_Ctot') then
         ecosys_diag_Jint_Ctot_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Jint_Ctot_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Jint_Ntot') then
         ecosys_diag_Jint_Ntot_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Jint_Ntot_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Jint_Ptot') then
         ecosys_diag_Jint_Ptot_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Jint_Ptot_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Jint_Sitot') then
         ecosys_diag_Jint_Sitot_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Jint_Sitot_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Jint_Fetot') then
         ecosys_diag_Jint_Fetot_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Jint_Fetot_allocatedInMARBL = .true.
         found = .true.
      endif

! small
      if (trim(field_name) == 'photoC_sp_zint') then
         ecosys_diag_photoC_zint_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_zint_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_sp_zint') then
         ecosys_diag_photoC_NO3_zint_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_zint_allocatedInMARBL(1) = .true.
         found = .true.
      endif
! diat
      if (trim(field_name) == 'photoC_diat_zint') then
         ecosys_diag_photoC_zint_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_zint_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_diat_zint') then
         ecosys_diag_photoC_NO3_zint_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_zint_allocatedInMARBL(2) = .true.
         found = .true.
      endif
! diaz
      if (trim(field_name) == 'photoC_diaz_zint') then
         ecosys_diag_photoC_zint_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_zint_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_diaz_zint') then
         ecosys_diag_photoC_NO3_zint_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_zint_allocatedInMARBL(3) = .true.
         found = .true.
      endif

! level 1 diagnostics, full depth

      if (trim(field_name) == 'PAR_avg') then
         ecosys_diag_PAR_avg_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PAR_avg_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POC_FLUX_IN') then
         ecosys_diag_POC_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POC_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_FLUX_IN') then
         ecosys_diag_CaCO3_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_ALT_CO2_FLUX_IN') then
         ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_auto_TOT') then
         ecosys_diag_graze_auto_TOT_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_graze_auto_TOT_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'zoo_loss') then
         ecosys_diag_zoo_loss_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_zoo_loss_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'zoo_loss_poc') then
         ecosys_diag_zoo_loss_poc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_zoo_loss_poc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'zoo_loss_doc') then
         ecosys_diag_zoo_loss_doc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_zoo_loss_doc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_zoo') then
         ecosys_diag_graze_zoo_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_graze_zoo_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_zoo_poc') then
         ecosys_diag_graze_zoo_poc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_graze_zoo_poc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_zoo_doc') then
         ecosys_diag_graze_zoo_doc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_graze_zoo_doc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_zoo_zoo') then
         ecosys_diag_graze_zoo_zoo_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_graze_zoo_zoo_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'x_graze_zoo') then
         ecosys_diag_x_graze_zoo_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_x_graze_zoo_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_TOT') then
         ecosys_diag_photoC_TOT_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_TOT_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_TOT') then
         ecosys_diag_photoC_NO3_TOT_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_TOT_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'NITRIF') then
         ecosys_diag_NITRIF_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_NITRIF_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DENITRIF') then
         ecosys_diag_DENITRIF_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DENITRIF_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Nfix') then
         ecosys_diag_tot_Nfix_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_tot_Nfix_allocatedInMARBL = .true.
         found = .true.
      endif

! level 2 diagnostics, no depth dependence

      if (trim(field_name) == 'PV_O2') then
         ecosys_diag_pistonVel_O2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_pistonVel_O2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PV_CO2') then
         ecosys_diag_pistonVel_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_pistonVel_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'SCHMIDT_O2') then
         ecosys_diag_Schmidt_O2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_Schmidt_O2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'SCHMIDT_CO2') then
         ecosys_diag_Schmidt_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_Schmidt_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'O2SAT') then
         ecosys_diag_O2_saturation_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_O2_saturation_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'ECOSYS_XKW') then
         ecosys_diag_xkw_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_xkw_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CO2STAR') then
         ecosys_diag_CO2star_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_CO2star_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DCO2STAR') then
         ecosys_diag_dCO2star_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_dCO2star_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pCO2SURF') then
         ecosys_diag_pCO2surface_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_pCO2surface_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DpCO2') then
         ecosys_diag_dpCO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_dpCO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CO2STAR_ALT_CO2') then
         ecosys_diag_CO2star_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_CO2star_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DCO2STAR_ALT_CO2') then
         ecosys_diag_dCO2star_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_dCO2star_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pCO2SURF_ALT_CO2') then
         ecosys_diag_pCO2surface_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_pCO2surface_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DpCO2_ALT_CO2') then
         ecosys_diag_dpCO2_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_dpCO2_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif

      if (trim(field_name) == 'ECOSYS_IFRAC') then
         ecosys_diag_ifrac_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_ifrac_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'ECOSYS_ATM_PRESS') then
         ecosys_diag_atmPressure_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%surface_flux_diags%diags(ind
            ecosys_diag_atmPressure_allocatedInMARBL = .true.
         found = .true.
      endif

! level 2 diagnostics, full depth

      if (trim(field_name) == 'O2_PRODUCTION') then
         ecosys_diag_O2_PRODUCTION_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_O2_PRODUCTION_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'O2_CONSUMPTION') then
         ecosys_diag_O2_CONSUMPTION_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_O2_CONSUMPTION_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'AOU') then
         ecosys_diag_AOU_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_AOU_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pH_3D') then
         ecosys_diag_pH_3D_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_pH_3D_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POC_PROD') then
         ecosys_diag_POC_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POC_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POC_REMIN_DOCr') then
         ecosys_diag_POC_REMIN_DOCr_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POC_REMIN_DOCr_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POC_REMIN_DIC') then
         ecosys_diag_POC_REMIN_DIC_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POC_REMIN_DIC_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POP_FLUX_IN') then
         ecosys_diag_POP_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POP_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POP_PROD') then
         ecosys_diag_POP_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POP_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POP_REMIN_DOPr') then
         ecosys_diag_POP_REMIN_DOPr_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POP_REMIN_DOPr_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'POP_REMIN_PO4') then
         ecosys_diag_POP_REMIN_PO4_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_POP_REMIN_PO4_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PON_REMIN_DONr') then
         ecosys_diag_PON_REMIN_DONr_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PON_REMIN_DONr_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PON_REMIN_NH4') then
         ecosys_diag_PON_REMIN_NH4_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PON_REMIN_NH4_allocatedInMARBL = .true.
         found = .true.
      endif

! small
      if (trim(field_name) == 'sp_Qp') then
         ecosys_diag_Qp_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Qp_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_N_lim_surf') then
         ecosys_diag_N_lim_surf_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_N_lim_surf_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_P_lim_surf') then
         ecosys_diag_P_lim_surf_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_lim_surf_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_Fe_lim_surf') then
         ecosys_diag_Fe_lim_surf_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fe_lim_surf_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_SiO3_lim_surf') then
         ecosys_diag_SiO3_lim_surf_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO3_lim_surf_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_light_lim_surf') then
         ecosys_diag_light_lim_surf_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_light_lim_surf_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_sp') then
         ecosys_diag_photoC_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_sp') then
         ecosys_diag_photoC_NO3_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoFe_sp') then
         ecosys_diag_photoFe_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoFe_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNO3_sp') then
         ecosys_diag_photoNO3_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNO3_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNH4_sp') then
         ecosys_diag_photoNH4_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNH4_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOP_sp_uptake') then
         ecosys_diag_DOP_uptake_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOP_uptake_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PO4_sp_uptake') then
         ecosys_diag_PO4_uptake_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PO4_uptake_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_sp') then
         ecosys_diag_auto_graze_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_sp_poc') then
         ecosys_diag_auto_graze_poc_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_poc_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_sp_doc') then
         ecosys_diag_auto_graze_doc_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_doc_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_sp_zoo') then
         ecosys_diag_auto_graze_zoo_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_zoo_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_loss') then
         ecosys_diag_auto_loss_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_loss_poc') then
         ecosys_diag_auto_loss_poc_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_poc_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_loss_doc') then
         ecosys_diag_auto_loss_doc_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_doc_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_agg') then
         ecosys_diag_auto_agg_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_agg_allocatedInMARBL(1) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'sp_Nfix') then
         ecosys_diag_Nfix_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Nfix_allocatedInMARBL(1) = .true.
         found = .true.
      endif
! diat
      if (trim(field_name) == 'diat_Qp') then
         ecosys_diag_Qp_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Qp_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_N_lim_surf') then
         ecosys_diag_N_lim_surf_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_N_lim_surf_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_P_lim_surf') then
         ecosys_diag_P_lim_surf_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_lim_surf_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_Fe_lim_surf') then
         ecosys_diag_Fe_lim_surf_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fe_lim_surf_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_SiO3_lim_surf') then
         ecosys_diag_SiO3_lim_surf_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO3_lim_surf_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_light_lim_surf') then
         ecosys_diag_light_lim_surf_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_light_lim_surf_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_diat') then
         ecosys_diag_photoC_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_diat') then
         ecosys_diag_photoC_NO3_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoFe_diat') then
         ecosys_diag_photoFe_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoFe_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNO3_diat') then
         ecosys_diag_photoNO3_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNO3_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNH4_diat') then
         ecosys_diag_photoNH4_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNH4_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOP_diat_uptake') then
         ecosys_diag_DOP_uptake_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOP_uptake_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PO4_diat_uptake') then
         ecosys_diag_PO4_uptake_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PO4_uptake_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diat') then
         ecosys_diag_auto_graze_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diat_poc') then
         ecosys_diag_auto_graze_poc_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_poc_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diat_doc') then
         ecosys_diag_auto_graze_doc_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_doc_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diat_zoo') then
         ecosys_diag_auto_graze_zoo_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_zoo_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_loss') then
         ecosys_diag_auto_loss_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_loss_poc') then
         ecosys_diag_auto_loss_poc_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_poc_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_loss_doc') then
         ecosys_diag_auto_loss_doc_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_doc_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_agg') then
         ecosys_diag_auto_agg_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_agg_allocatedInMARBL(2) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diat_Nfix') then
         ecosys_diag_Nfix_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Nfix_allocatedInMARBL(2) = .true.
         found = .true.
      endif
! diaz
      if (trim(field_name) == 'diaz_Qp') then
         ecosys_diag_Qp_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Qp_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_N_lim_surf') then
         ecosys_diag_N_lim_surf_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_N_lim_surf_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_P_lim_surf') then
         ecosys_diag_P_lim_surf_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_lim_surf_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_Fe_lim_surf') then
         ecosys_diag_Fe_lim_surf_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fe_lim_surf_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_SiO3_lim_surf') then
         ecosys_diag_SiO3_lim_surf_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO3_lim_surf_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_light_lim_surf') then
         ecosys_diag_light_lim_surf_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_light_lim_surf_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_diaz') then
         ecosys_diag_photoC_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoC_NO3_diaz') then
         ecosys_diag_photoC_NO3_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoC_NO3_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoFe_diaz') then
         ecosys_diag_photoFe_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoFe_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNO3_diaz') then
         ecosys_diag_photoNO3_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNO3_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'photoNH4_diaz') then
         ecosys_diag_photoNH4_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_photoNH4_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOP_diaz_uptake') then
         ecosys_diag_DOP_uptake_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOP_uptake_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'PO4_diaz_uptake') then
         ecosys_diag_PO4_uptake_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PO4_uptake_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diaz') then
         ecosys_diag_auto_graze_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diaz_poc') then
         ecosys_diag_auto_graze_poc_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_poc_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diaz_doc') then
         ecosys_diag_auto_graze_doc_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_doc_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'graze_diaz_zoo') then
         ecosys_diag_auto_graze_zoo_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_graze_zoo_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_loss') then
         ecosys_diag_auto_loss_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_loss_poc') then
         ecosys_diag_auto_loss_poc_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_poc_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_loss_doc') then
         ecosys_diag_auto_loss_doc_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_loss_doc_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_agg') then
         ecosys_diag_auto_agg_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_auto_agg_allocatedInMARBL(3) = .true.
         found = .true.
      endif
      if (trim(field_name) == 'diaz_Nfix') then
         ecosys_diag_Nfix_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Nfix_allocatedInMARBL(3) = .true.
         found = .true.
      endif

! level 3 diagnostics, no depth dependence

      if (trim(field_name) == 'ponToSed') then
         ecosys_diag_ponToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_ponToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'popToSed') then
         ecosys_diag_popToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_popToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'bsiToSed') then
         ecosys_diag_bsiToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_bsiToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'dustToSed') then
         ecosys_diag_dustToSed_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_dustToSed_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'OtherRemin') then
         ecosys_diag_OtherRemin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_OtherRemin_allocatedInMARBL = .true.
         found = .true.
      endif

! level 3 diagnostics, full depth

      if (trim(field_name) == 'SiO2_FLUX_IN') then
         ecosys_diag_SiO2_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO2_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'SiO2_PROD') then
         ecosys_diag_SiO2_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO2_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'SiO2_REMIN') then
         ecosys_diag_SiO2_REMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO2_REMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'dust_FLUX_IN') then
         ecosys_diag_dust_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_dust_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'dust_REMIN') then
         ecosys_diag_dust_REMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_dust_REMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'P_iron_FLUX_IN') then
         ecosys_diag_P_iron_FLUX_IN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_iron_FLUX_IN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'P_iron_PROD') then
         ecosys_diag_P_iron_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_iron_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'P_iron_REMIN') then
         ecosys_diag_P_iron_REMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_P_iron_REMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOC_prod') then
         ecosys_diag_DOC_prod_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOC_prod_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOC_remin') then
         ecosys_diag_DOC_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOC_remin_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOCr_remin') then
         ecosys_diag_DOCr_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOCr_remin_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DON_prod') then
         ecosys_diag_DON_prod_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DON_prod_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DON_remin') then
         ecosys_diag_DON_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DON_remin_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOP_prod') then
         ecosys_diag_DOP_prod_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOP_prod_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOP_remin') then
         ecosys_diag_DOP_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOP_remin_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Fe_scavenge') then
         ecosys_diag_Fe_scavenge_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fe_scavenge_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Fe_scavenge_rate') then
         ecosys_diag_Fe_scavenge_rate_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fe_scavenge_rate_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Lig_prod') then
         ecosys_diag_Lig_prod_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Lig_prod_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Lig_loss') then
         ecosys_diag_Lig_loss_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Lig_loss_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Lig_scavenge') then
         ecosys_diag_Lig_scavenge_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Lig_scavenge_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Fefree') then
         ecosys_diag_Fefree_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Fefree_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Lig_photochem') then
         ecosys_diag_Lig_photochem_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Lig_photochem_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'Lig_deg') then
         ecosys_diag_Lig_deg_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_Lig_deg_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DONr_remin') then
         ecosys_diag_DONr_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DONr_remin_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'DOPr_remin') then
         ecosys_diag_DOPr_remin_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_DOPr_remin_allocatedInMARBL = .true.
         found = .true.
      endif

      if (trim(field_name) == 'bSi_form') then
         ecosys_diag_tot_bSi_form_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_tot_bSi_form_allocatedInMARBL = .true.
         found = .true.
      endif

! small
      if (trim(field_name) == 'sp_bSi_form') then
         ecosys_diag_bSi_form_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_bSi_form_allocatedInMARBL(1) = .true.
         found = .true.
      endif
! diat
      if (trim(field_name) == 'diat_bSi_form') then
         ecosys_diag_bSi_form_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_bSi_form_allocatedInMARBL(2) = .true.
         found = .true.
      endif
! diaz
      if (trim(field_name) == 'diaz_bSi_form') then
         ecosys_diag_bSi_form_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_bSi_form_allocatedInMARBL(3) = .true.
         found = .true.
      endif

! level 4 diagnostics, no depth dependence

      if (trim(field_name) == 'CaCO3_form_zint') then
         ecosys_diag_tot_CaCO3_form_zint_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_tot_CaCO3_form_zint_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'zsatcalc') then
         ecosys_diag_zsatcalc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_zsatcalc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'zsatarag') then
         ecosys_diag_zsatarag_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_zsatarag_allocatedInMARBL = .true.
         found = .true.
      endif

! level 4 diagnostics, no depth dependence, each autotroph

! small
      if (trim(field_name) == 'sp_CaCO3_form_zint') then
         ecosys_diag_CaCO3_form_zint_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_zint_allocatedInMARBL(1) = .true.
         found = .true.
      endif
! diat
      if (trim(field_name) == 'diat_CaCO3_form_zint') then
         ecosys_diag_CaCO3_form_zint_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_zint_allocatedInMARBL(2) = .true.
         found = .true.
      endif
! diaz
      if (trim(field_name) == 'diaz_CaCO3_form_zint') then
         ecosys_diag_CaCO3_form_zint_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_zint_allocatedInMARBL(3) = .true.
         found = .true.
      endif

! level 4 diagnostics, full depth

      if (trim(field_name) == 'CaCO3_PROD') then
         ecosys_diag_CaCO3_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_REMIN') then
         ecosys_diag_CaCO3_REMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_REMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_ALT_CO2_PROD') then
         ecosys_diag_CaCO3_ALT_CO2_PROD_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_ALT_CO2_PROD_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_ALT_CO2_REMIN') then
         ecosys_diag_CaCO3_ALT_CO2_REMIN_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_ALT_CO2_REMIN_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CaCO3_form') then
         ecosys_diag_tot_CaCO3_form_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_tot_CaCO3_form_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CO3') then
         ecosys_diag_CO3_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CO3_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'HCO3') then
         ecosys_diag_HCO3_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_HCO3_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'H2CO3') then
         ecosys_diag_H2CO3_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_H2CO3_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'CO3_ALT_CO2') then
         ecosys_diag_CO3_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CO3_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'HCO3_ALT_CO2') then
         ecosys_diag_HCO3_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_HCO3_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'H2CO3_ALT_CO2') then
         ecosys_diag_H2CO3_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_HCO3_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'pH_3D_ALT_CO2') then
         ecosys_diag_pH_3D_ALT_CO2_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_pH_3D_ALT_CO2_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'co3_sat_calc') then
         ecosys_diag_co3_sat_calc_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_co3_sat_calc_allocatedInMARBL = .true.
         found = .true.
      endif
      if (trim(field_name) == 'co3_sat_arag') then
         ecosys_diag_co3_sat_arag_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_co3_sat_calc_allocatedInMARBL = .true.
         found = .true.
      endif

! level 4 diagnostics, full depth, each autotroph

! small
      if (trim(field_name) == 'sp_CaCO3_form') then
         ecosys_diag_CaCO3_form_indexInMARBL(1) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_allocatedInMARBL(1) = .true.
         found = .true.
      endif
! diat
      if (trim(field_name) == 'diat_CaCO3_form') then
         ecosys_diag_CaCO3_form_indexInMARBL(2) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_allocatedInMARBL(2) = .true.
         found = .true.
      endif
! diaz
      if (trim(field_name) == 'diaz_CaCO3_form') then
         ecosys_diag_CaCO3_form_indexInMARBL(3) = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_CaCO3_form_allocatedInMARBL(3) = .true.
         found = .true.
      endif

! level 5 diagnostics, full depth

      if (trim(field_name) == 'PO4_RESTORE') then
         ecosys_diag_PO4_RESTORE_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_PO4_RESTORE_allocatedInMARBL = .true.
         found = .true.
      endif

      if (trim(field_name) == 'NO3_RESTORE') then
         ecosys_diag_NO3_RESTORE_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_NO3_RESTORE_allocatedInMARBL = .true.
         found = .true.
      endif

      if (trim(field_name) == 'SiO3_RESTORE') then
         ecosys_diag_SiO3_RESTORE_indexInMARBL = indexInMARBL
         if ( allocated( marbl_instances(1)%interior_tendency_diags%diag
            ecosys_diag_SiO3_RESTORE_allocatedInMARBL = .true.
         found = .true.
      endif

    end subroutine ocn_ecosys_assign_MPAS_indices_diagnostic!}}}

!***********************************************************************
!
!  routine ocn_ecosys_init_indices
!
!-----------------------------------------------------------------------

   subroutine ocn_ecosys_init_indices!{{{

! initialize indices so we can check to see if any have not been defined

   ecosys_diag_photoC_TOT_zint_indexInMARBL = -999
   ecosys_diag_photoC_NO3_TOT_zint_indexInMARBL = -999
   ecosys_diag_O2_ZMIN_indexInMARBL = -999
   ecosys_diag_O2_ZMIN_DEPTH_indexInMARBL = -999
   ecosys_diag_calcToSed_indexInMARBL = -999
   ecosys_diag_calcToSed_ALT_CO2_indexInMARBL = -999
   ecosys_diag_pocToSed_indexInMARBL = -999
   ecosys_diag_pfeToSed_indexInMARBL = -999
   ecosys_diag_SedDenitrif_indexInMARBL = -999
   ecosys_diag_Jint_Ctot_indexInMARBL = -999
   ecosys_diag_Jint_Ntot_indexInMARBL = -999
   ecosys_diag_Jint_Ptot_indexInMARBL = -999
   ecosys_diag_Jint_Sitot_indexInMARBL = -999
   ecosys_diag_Jint_Fetot_indexInMARBL = -999

   ecosys_diag_photoC_zint_indexInMARBL(1) = -999
   ecosys_diag_photoC_NO3_zint_indexInMARBL(1) = -999
   ecosys_diag_photoC_zint_indexInMARBL(2) = -999
   ecosys_diag_photoC_NO3_zint_indexInMARBL(2) = -999
   ecosys_diag_photoC_zint_indexInMARBL(3) = -999
   ecosys_diag_photoC_NO3_zint_indexInMARBL(3) = -999

   ecosys_diag_PAR_avg_indexInMARBL = -999
   ecosys_diag_POC_FLUX_IN_indexInMARBL = -999
   ecosys_diag_CaCO3_FLUX_IN_indexInMARBL = -999
   ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_indexInMARBL = -999
   ecosys_diag_graze_auto_TOT_indexInMARBL = -999
   ecosys_diag_zoo_loss_indexInMARBL = -999
   ecosys_diag_zoo_loss_poc_indexInMARBL = -999
   ecosys_diag_zoo_loss_doc_indexInMARBL = -999
   ecosys_diag_graze_zoo_indexInMARBL = -999
   ecosys_diag_graze_zoo_poc_indexInMARBL = -999
   ecosys_diag_graze_zoo_doc_indexInMARBL = -999
   ecosys_diag_graze_zoo_zoo_indexInMARBL = -999
   ecosys_diag_x_graze_zoo_indexInMARBL = -999
   ecosys_diag_photoC_TOT_indexInMARBL = -999
   ecosys_diag_photoC_NO3_TOT_indexInMARBL = -999
   ecosys_diag_NITRIF_indexInMARBL = -999
   ecosys_diag_DENITRIF_indexInMARBL = -999
   ecosys_diag_tot_Nfix_indexInMARBL = -999

   ecosys_diag_pistonVel_O2_indexInMARBL = -999
   ecosys_diag_pistonVel_CO2_indexInMARBL = -999
   ecosys_diag_Schmidt_O2_indexInMARBL = -999
   ecosys_diag_Schmidt_CO2_indexInMARBL = -999
   ecosys_diag_O2_saturation_indexInMARBL = -999
   ecosys_diag_xkw_indexInMARBL = -999
   ecosys_diag_CO2star_indexInMARBL = -999
   ecosys_diag_dCO2star_indexInMARBL = -999
   ecosys_diag_pCO2surface_indexInMARBL = -999
   ecosys_diag_dpCO2_indexInMARBL = -999
   ecosys_diag_CO2star_ALT_CO2_indexInMARBL = -999
   ecosys_diag_dCO2star_ALT_CO2_indexInMARBL = -999
   ecosys_diag_pCO2surface_ALT_CO2_indexInMARBL = -999
   ecosys_diag_dpCO2_ALT_CO2_indexInMARBL = -999

   ecosys_diag_ifrac_indexInMARBL = -999
   ecosys_diag_atmPressure_indexInMARBL = -999

   ecosys_diag_O2_PRODUCTION_indexInMARBL = -999
   ecosys_diag_O2_CONSUMPTION_indexInMARBL = -999
   ecosys_diag_AOU_indexInMARBL = -999
   ecosys_diag_pH_3D_indexInMARBL = -999
   ecosys_diag_POC_PROD_indexInMARBL = -999
   ecosys_diag_POC_REMIN_DOCr_indexInMARBL = -999
   ecosys_diag_POC_REMIN_DIC_indexInMARBL = -999
   ecosys_diag_POP_FLUX_IN_indexInMARBL = -999
   ecosys_diag_POP_PROD_indexInMARBL = -999
   ecosys_diag_POP_REMIN_DOPr_indexInMARBL = -999
   ecosys_diag_POP_REMIN_PO4_indexInMARBL = -999
   ecosys_diag_PON_REMIN_DONr_indexInMARBL = -999
   ecosys_diag_PON_REMIN_NH4_indexInMARBL = -999

   ecosys_diag_Qp_indexInMARBL(1) = -999
   ecosys_diag_N_lim_surf_indexInMARBL(1) = -999
   ecosys_diag_P_lim_surf_indexInMARBL(1) = -999
   ecosys_diag_Fe_lim_surf_indexInMARBL(1) = -999
   ecosys_diag_SiO3_lim_surf_indexInMARBL(1) = -999
   ecosys_diag_light_lim_surf_indexInMARBL(1) = -999
   ecosys_diag_photoC_indexInMARBL(1) = -999
   ecosys_diag_photoC_NO3_indexInMARBL(1) = -999
   ecosys_diag_photoFe_indexInMARBL(1) = -999
   ecosys_diag_photoNO3_indexInMARBL(1) = -999
   ecosys_diag_photoNH4_indexInMARBL(1) = -999
   ecosys_diag_DOP_uptake_indexInMARBL(1) = -999
   ecosys_diag_PO4_uptake_indexInMARBL(1) = -999
   ecosys_diag_auto_graze_indexInMARBL(1) = -999
   ecosys_diag_auto_graze_poc_indexInMARBL(1) = -999
   ecosys_diag_auto_graze_doc_indexInMARBL(1) = -999
   ecosys_diag_auto_graze_zoo_indexInMARBL(1) = -999
   ecosys_diag_auto_loss_indexInMARBL(1) = -999
   ecosys_diag_auto_loss_poc_indexInMARBL(1) = -999
   ecosys_diag_auto_loss_doc_indexInMARBL(1) = -999
   ecosys_diag_auto_agg_indexInMARBL(1) = -999
   ecosys_diag_Nfix_indexInMARBL(2) = -999
   ecosys_diag_Qp_indexInMARBL(2) = -999
   ecosys_diag_N_lim_surf_indexInMARBL(2) = -999
   ecosys_diag_P_lim_surf_indexInMARBL(2) = -999
   ecosys_diag_Fe_lim_surf_indexInMARBL(2) = -999
   ecosys_diag_SiO3_lim_surf_indexInMARBL(2) = -999
   ecosys_diag_light_lim_surf_indexInMARBL(2) = -999
   ecosys_diag_photoC_indexInMARBL(2) = -999
   ecosys_diag_photoC_NO3_indexInMARBL(2) = -999
   ecosys_diag_photoFe_indexInMARBL(2) = -999
   ecosys_diag_photoNO3_indexInMARBL(2) = -999
   ecosys_diag_photoNH4_indexInMARBL(2) = -999
   ecosys_diag_DOP_uptake_indexInMARBL(2) = -999
   ecosys_diag_PO4_uptake_indexInMARBL(2) = -999
   ecosys_diag_auto_graze_indexInMARBL(2) = -999
   ecosys_diag_auto_graze_poc_indexInMARBL(2) = -999
   ecosys_diag_auto_graze_doc_indexInMARBL(2) = -999
   ecosys_diag_auto_graze_zoo_indexInMARBL(2) = -999
   ecosys_diag_auto_loss_indexInMARBL(2) = -999
   ecosys_diag_auto_loss_poc_indexInMARBL(2) = -999
   ecosys_diag_auto_loss_doc_indexInMARBL(2) = -999
   ecosys_diag_auto_agg_indexInMARBL(2) = -999
   ecosys_diag_Nfix_indexInMARBL(2) = -999
   ecosys_diag_Qp_indexInMARBL(3) = -999
   ecosys_diag_N_lim_surf_indexInMARBL(3) = -999
   ecosys_diag_P_lim_surf_indexInMARBL(3) = -999
   ecosys_diag_Fe_lim_surf_indexInMARBL(3) = -999
   ecosys_diag_SiO3_lim_surf_indexInMARBL(3) = -999
   ecosys_diag_light_lim_surf_indexInMARBL(3) = -999
   ecosys_diag_photoC_indexInMARBL(3) = -999
   ecosys_diag_photoC_NO3_indexInMARBL(3) = -999
   ecosys_diag_photoFe_indexInMARBL(3) = -999
   ecosys_diag_photoNO3_indexInMARBL(3) = -999
   ecosys_diag_photoNH4_indexInMARBL(3) = -999
   ecosys_diag_DOP_uptake_indexInMARBL(3) = -999
   ecosys_diag_PO4_uptake_indexInMARBL(3) = -999
   ecosys_diag_auto_graze_indexInMARBL(3) = -999
   ecosys_diag_auto_graze_poc_indexInMARBL(3) = -999
   ecosys_diag_auto_graze_doc_indexInMARBL(3) = -999
   ecosys_diag_auto_graze_zoo_indexInMARBL(3) = -999
   ecosys_diag_auto_loss_indexInMARBL(3) = -999
   ecosys_diag_auto_loss_poc_indexInMARBL(3) = -999
   ecosys_diag_auto_loss_doc_indexInMARBL(3) = -999
   ecosys_diag_auto_agg_indexInMARBL(3) = -999
   ecosys_diag_Nfix_indexInMARBL(3) = -999

   ecosys_diag_ponToSed_indexInMARBL = -999
   ecosys_diag_popToSed_indexInMARBL = -999
   ecosys_diag_bsiToSed_indexInMARBL = -999
   ecosys_diag_dustToSed_indexInMARBL = -999
   ecosys_diag_OtherRemin_indexInMARBL = -999
   ecosys_diag_tot_bSi_form_indexInMARBL = -999

   ecosys_diag_SiO2_FLUX_IN_indexInMARBL = -999
   ecosys_diag_SiO2_PROD_indexInMARBL = -999
   ecosys_diag_SiO2_REMIN_indexInMARBL = -999
   ecosys_diag_dust_FLUX_IN_indexInMARBL = -999
   ecosys_diag_dust_REMIN_indexInMARBL = -999
   ecosys_diag_P_iron_FLUX_IN_indexInMARBL = -999
   ecosys_diag_P_iron_PROD_indexInMARBL = -999
   ecosys_diag_P_iron_REMIN_indexInMARBL = -999
   ecosys_diag_DOC_prod_indexInMARBL = -999
   ecosys_diag_DOC_remin_indexInMARBL = -999
   ecosys_diag_DOCr_remin_indexInMARBL = -999
   ecosys_diag_DON_prod_indexInMARBL = -999
   ecosys_diag_DON_remin_indexInMARBL = -999
   ecosys_diag_DOP_prod_indexInMARBL = -999
   ecosys_diag_DOP_remin_indexInMARBL = -999
   ecosys_diag_Fe_scavenge_indexInMARBL = -999
   ecosys_diag_Fe_scavenge_rate_indexInMARBL = -999
   ecosys_diag_Lig_prod_indexInMARBL = -999
   ecosys_diag_Lig_loss_indexInMARBL = -999
   ecosys_diag_Lig_scavenge_indexInMARBL = -999
   ecosys_diag_Fefree_indexInMARBL = -999
   ecosys_diag_Lig_photochem_indexInMARBL = -999
   ecosys_diag_Lig_deg_indexInMARBL = -999
   ecosys_diag_DONr_remin_indexInMARBL = -999
   ecosys_diag_DOPr_remin_indexInMARBL = -999

   ecosys_diag_bSi_form_indexInMARBL(1) = -999
   ecosys_diag_bSi_form_indexInMARBL(2) = -999
   ecosys_diag_bSi_form_indexInMARBL(3) = -999

   ecosys_diag_tot_CaCO3_form_zint_indexInMARBL = -999
   ecosys_diag_zsatcalc_indexInMARBL = -999
   ecosys_diag_zsatarag_indexInMARBL = -999

   ecosys_diag_CaCO3_form_zint_indexInMARBL(1) = -999
   ecosys_diag_CaCO3_form_zint_indexInMARBL(2) = -999
   ecosys_diag_CaCO3_form_zint_indexInMARBL(3) = -999

   ecosys_diag_CaCO3_PROD_indexInMARBL = -999
   ecosys_diag_CaCO3_REMIN_indexInMARBL = -999
   ecosys_diag_CaCO3_ALT_CO2_PROD_indexInMARBL = -999
   ecosys_diag_CaCO3_ALT_CO2_REMIN_indexInMARBL = -999
   ecosys_diag_tot_CaCO3_form_indexInMARBL = -999
   ecosys_diag_CO3_indexInMARBL = -999
   ecosys_diag_HCO3_indexInMARBL = -999
   ecosys_diag_H2CO3_indexInMARBL = -999
   ecosys_diag_CO3_ALT_CO2_indexInMARBL = -999
   ecosys_diag_HCO3_ALT_CO2_indexInMARBL = -999
   ecosys_diag_H2CO3_ALT_CO2_indexInMARBL = -999
   ecosys_diag_pH_3D_ALT_CO2_indexInMARBL = -999
   ecosys_diag_co3_sat_calc_indexInMARBL = -999
   ecosys_diag_co3_sat_arag_indexInMARBL = -999

   ecosys_diag_CaCO3_form_indexInMARBL(1) = -999
   ecosys_diag_CaCO3_form_indexInMARBL(2) = -999
   ecosys_diag_CaCO3_form_indexInMARBL(3) = -999

    end subroutine ocn_ecosys_init_indices!}}}

!***********************************************************************
!
!  routine ocn_ecosys_echo_indices
!
!-----------------------------------------------------------------------

   subroutine ocn_ecosys_echo_indices!{{{

! check for any indices that have not been defined
! NOTE this writes to ALL processors

 write(*,*) 'ecosys_diag_photoC_TOT_zint_indexInMARBL = ', 	ecosys_diag_
 write(*,*) 'ecosys_diag_photoC_NO3_TOT_zint_indexInMARBL = ', 	ecosys_d
 write(*,*) 'ecosys_diag_O2_ZMIN_indexInMARBL = ', 	ecosys_diag_O2_ZMIN_
 write(*,*) 'ecosys_diag_O2_ZMIN_DEPTH_indexInMARBL = ', 	ecosys_diag_O2
 write(*,*) 'ecosys_diag_Jint_Ctot_indexInMARBL = ', 	ecosys_diag_Jint_C
 write(*,*) 'ecosys_diag_Jint_Ntot_indexInMARBL = ', 	ecosys_diag_Jint_N
 write(*,*) 'ecosys_diag_Jint_Ptot_indexInMARBL = ', 	ecosys_diag_Jint_P
 write(*,*) 'ecosys_diag_Jint_Sitot_indexInMARBL = ', 	ecosys_diag_Jint_
 write(*,*) 'ecosys_diag_Jint_Fetot_indexInMARBL = ', 	ecosys_diag_Jint_
	
 write(*,*) 'ecosys_diag_photoC_zint_indexInMARBL(1) = ', 	ecosys_diag_p
 write(*,*) 'ecosys_diag_photoC_NO3_zint_indexInMARBL(1) = ', 	ecosys_di
 write(*,*) 'ecosys_diag_photoC_zint_indexInMARBL(2) = ', 	ecosys_diag_p
 write(*,*) 'ecosys_diag_photoC_NO3_zint_indexInMARBL(2) = ', 	ecosys_di
 write(*,*) 'ecosys_diag_photoC_zint_indexInMARBL(3) = ', 	ecosys_diag_p
 write(*,*) 'ecosys_diag_photoC_NO3_zint_indexInMARBL(3) = ', 	ecosys_di
	
 write(*,*) 'ecosys_diag_PAR_avg_indexInMARBL = ', 	ecosys_diag_PAR_avg_
 write(*,*) 'ecosys_diag_POC_FLUX_IN_indexInMARBL = ', 	ecosys_diag_POC_
 write(*,*) 'ecosys_diag_CaCO3_FLUX_IN_indexInMARBL = ', 	ecosys_diag_Ca
 write(*,*) 'ecosys_diag_CaCO3_ALT_CO2_FLUX_IN_indexInMARBL = ', 	ecosys
 write(*,*) 'ecosys_diag_graze_auto_TOT_indexInMARBL = ', 	ecosys_diag_g
 write(*,*) 'ecosys_diag_zoo_loss_indexInMARBL = ', 	ecosys_diag_zoo_los
 write(*,*) 'ecosys_diag_zoo_loss_poc_indexInMARBL = ', 	ecosys_diag_zoo
 write(*,*) 'ecosys_diag_zoo_loss_doc_indexInMARBL = ', 	ecosys_diag_zoo
 write(*,*) 'ecosys_diag_graze_zoo_indexInMARBL = ', 	ecosys_diag_graze_
 write(*,*) 'ecosys_diag_graze_zoo_poc_indexInMARBL = ', 	ecosys_diag_gr
 write(*,*) 'ecosys_diag_graze_zoo_doc_indexInMARBL = ', 	ecosys_diag_gr
 write(*,*) 'ecosys_diag_graze_zoo_zoo_indexInMARBL = ', 	ecosys_diag_gr
 write(*,*) 'ecosys_diag_x_graze_zoo_indexInMARBL = ', 	ecosys_diag_x_gr
 write(*,*) 'ecosys_diag_photoC_TOT_indexInMARBL = ', 	ecosys_diag_photo
 write(*,*) 'ecosys_diag_photoC_NO3_TOT_indexInMARBL = ', 	ecosys_diag_p
 write(*,*) 'ecosys_diag_NITRIF_indexInMARBL = ', 	ecosys_diag_NITRIF_in
 write(*,*) 'ecosys_diag_DENITRIF_indexInMARBL = ', 	ecosys_diag_DENITRI
 write(*,*) 'ecosys_diag_calcToSed_indexInMARBL = ', 	ecosys_diag_calcTo
 write(*,*) 'ecosys_diag_calcToSed_ALT_CO2_indexInMARBL = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_pocToSed_indexInMARBL = ', 	ecosys_diag_pocToSe
 write(*,*) 'ecosys_diag_pfeToSed_indexInMARBL = ', 	ecosys_diag_pfeToSe
 write(*,*) 'ecosys_diag_SedDenitrif_indexInMARBL = ', 	ecosys_diag_SedD
 write(*,*) 'ecosys_diag_tot_Nfix_indexInMARBL = ', 	ecosys_diag_tot_Nfi
	
 write(*,*) 'ecosys_diag_pistonVel_O2_indexInMARBL = ', 	ecosys_diag_pis
 write(*,*) 'ecosys_diag_pistonVel_CO2_indexInMARBL = ', 	ecosys_diag_pi
 write(*,*) 'ecosys_diag_Schmidt_O2_indexInMARBL = ', 	ecosys_diag_Schmi
 write(*,*) 'ecosys_diag_Schmidt_CO2_indexInMARBL = ', 	ecosys_diag_Schm
 write(*,*) 'ecosys_diag_O2_saturation_indexInMARBL = ', 	ecosys_diag_O2
 write(*,*) 'ecosys_diag_xkw_indexInMARBL = ', 	ecosys_diag_xkw_indexInM
 write(*,*) 'ecosys_diag_CO2star_indexInMARBL = ', 	ecosys_diag_CO2star_
 write(*,*) 'ecosys_diag_dCO2star_indexInMARBL = ', 	ecosys_diag_dCO2sta
 write(*,*) 'ecosys_diag_pCO2surface_indexInMARBL = ', 	ecosys_diag_pCO2
 write(*,*) 'ecosys_diag_dpCO2_indexInMARBL = ', 	ecosys_diag_dpCO2_inde
 write(*,*) 'ecosys_diag_CO2star_ALT_CO2_indexInMARBL = ', 	ecosys_diag_
 write(*,*) 'ecosys_diag_dCO2star_ALT_CO2_indexInMARBL = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_pCO2surface_ALT_CO2_indexInMARBL = ', 	ecosys_d
 write(*,*) 'ecosys_diag_dpCO2_ALT_CO2_indexInMARBL = ', 	ecosys_diag_dp

 write(*,*) 'ecosys_diag_ifrac_indexInMARBL = ',  ecosys_diag_ifrac_inde
 write(*,*) 'ecosys_diag_atmPressure_indexInMARBL = ', ecosys_diag_atmPr
	
 write(*,*) 'ecosys_diag_O2_PRODUCTION_indexInMARBL = ', 	ecosys_diag_O2
 write(*,*) 'ecosys_diag_O2_CONSUMPTION_indexInMARBL = ', 	ecosys_diag_O
 write(*,*) 'ecosys_diag_AOU_indexInMARBL = ', 	ecosys_diag_AOU_indexInM
 write(*,*) 'ecosys_diag_pH_3D_indexInMARBL = ', 	ecosys_diag_pH_3D_inde
 write(*,*) 'ecosys_diag_POC_PROD_indexInMARBL = ', 	ecosys_diag_POC_PRO
 write(*,*) 'ecosys_diag_POC_REMIN_DOCr_indexInMARBL = ', 	ecosys_diag_P
 write(*,*) 'ecosys_diag_POC_REMIN_DIC_indexInMARBL = ', 	ecosys_diag_PO
 write(*,*) 'ecosys_diag_POP_FLUX_IN_indexInMARBL = ', 	ecosys_diag_POP_
 write(*,*) 'ecosys_diag_POP_PROD_indexInMARBL = ', 	ecosys_diag_POP_PRO
 write(*,*) 'ecosys_diag_POP_REMIN_DOPr_indexInMARBL = ', 	ecosys_diag_P
 write(*,*) 'ecosys_diag_POP_REMIN_PO4_indexInMARBL = ', 	ecosys_diag_PO
 write(*,*) 'ecosys_diag_PON_REMIN_DONr_indexInMARBL = ', 	ecosys_diag_P
 write(*,*) 'ecosys_diag_PON_REMIN_NH4_indexInMARBL = ', 	ecosys_diag_PO
	
 write(*,*) 'ecosys_diag_Qp_indexInMARBL(1) = ', 	ecosys_diag_Qp_indexIn
 write(*,*) 'ecosys_diag_N_lim_surf_indexInMARBL(1) = ', 	ecosys_diag_N_
 write(*,*) 'ecosys_diag_P_lim_surf_indexInMARBL(1) = ', 	ecosys_diag_P_
 write(*,*) 'ecosys_diag_Fe_lim_surf_indexInMARBL(1) = ', 	ecosys_diag_F
 write(*,*) 'ecosys_diag_SiO3_lim_surf_indexInMARBL(1) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_light_lim_surf_indexInMARBL(1) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_photoC_indexInMARBL(1) = ', 	ecosys_diag_photoC
 write(*,*) 'ecosys_diag_photoC_NO3_indexInMARBL(1) = ', 	ecosys_diag_ph
 write(*,*) 'ecosys_diag_photoFe_indexInMARBL(1) = ', 	ecosys_diag_photo
 write(*,*) 'ecosys_diag_photoNO3_indexInMARBL(1) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_photoNH4_indexInMARBL(1) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_DOP_uptake_indexInMARBL(1) = ', 	ecosys_diag_DO
 write(*,*) 'ecosys_diag_PO4_uptake_indexInMARBL(1) = ', 	ecosys_diag_PO
 write(*,*) 'ecosys_diag_auto_graze_indexInMARBL(1) = ', 	ecosys_diag_au
 write(*,*) 'ecosys_diag_auto_graze_poc_indexInMARBL(1) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_doc_indexInMARBL(1) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_zoo_indexInMARBL(1) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_loss_indexInMARBL(1) = ', 	ecosys_diag_aut
 write(*,*) 'ecosys_diag_auto_loss_poc_indexInMARBL(1) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_loss_doc_indexInMARBL(1) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_agg_indexInMARBL(1) = ', 	ecosys_diag_auto
 write(*,*) 'ecosys_diag_Nfix_indexInMARBL(2) = ', 	ecosys_diag_Nfix_ind
 write(*,*) 'ecosys_diag_Qp_indexInMARBL(2) = ', 	ecosys_diag_Qp_indexIn
 write(*,*) 'ecosys_diag_N_lim_surf_indexInMARBL(2) = ', 	ecosys_diag_N_
 write(*,*) 'ecosys_diag_P_lim_surf_indexInMARBL(2) = ', 	ecosys_diag_P_
 write(*,*) 'ecosys_diag_Fe_lim_surf_indexInMARBL(2) = ', 	ecosys_diag_F
 write(*,*) 'ecosys_diag_SiO3_lim_surf_indexInMARBL(2) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_light_lim_surf_indexInMARBL(2) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_photoC_indexInMARBL(2) = ', 	ecosys_diag_photoC
 write(*,*) 'ecosys_diag_photoC_NO3_indexInMARBL(2) = ', 	ecosys_diag_ph
 write(*,*) 'ecosys_diag_photoFe_indexInMARBL(2) = ', 	ecosys_diag_photo
 write(*,*) 'ecosys_diag_photoNO3_indexInMARBL(2) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_photoNH4_indexInMARBL(2) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_DOP_uptake_indexInMARBL(2) = ', 	ecosys_diag_DO
 write(*,*) 'ecosys_diag_PO4_uptake_indexInMARBL(2) = ', 	ecosys_diag_PO
 write(*,*) 'ecosys_diag_auto_graze_indexInMARBL(2) = ', 	ecosys_diag_au
 write(*,*) 'ecosys_diag_auto_graze_poc_indexInMARBL(2) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_doc_indexInMARBL(2) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_zoo_indexInMARBL(2) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_loss_indexInMARBL(2) = ', 	ecosys_diag_aut
 write(*,*) 'ecosys_diag_auto_loss_poc_indexInMARBL(2) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_loss_doc_indexInMARBL(2) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_agg_indexInMARBL(2) = ', 	ecosys_diag_auto
 write(*,*) 'ecosys_diag_Nfix_indexInMARBL(2) = ', 	ecosys_diag_Nfix_ind
 write(*,*) 'ecosys_diag_Qp_indexInMARBL(3) = ', 	ecosys_diag_Qp_indexIn
 write(*,*) 'ecosys_diag_N_lim_surf_indexInMARBL(3) = ', 	ecosys_diag_N_
 write(*,*) 'ecosys_diag_P_lim_surf_indexInMARBL(3) = ', 	ecosys_diag_P_
 write(*,*) 'ecosys_diag_Fe_lim_surf_indexInMARBL(3) = ', 	ecosys_diag_F
 write(*,*) 'ecosys_diag_SiO3_lim_surf_indexInMARBL(3) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_light_lim_surf_indexInMARBL(3) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_photoC_indexInMARBL(3) = ', 	ecosys_diag_photoC
 write(*,*) 'ecosys_diag_photoC_NO3_indexInMARBL(3) = ', 	ecosys_diag_ph
 write(*,*) 'ecosys_diag_photoFe_indexInMARBL(3) = ', 	ecosys_diag_photo
 write(*,*) 'ecosys_diag_photoNO3_indexInMARBL(3) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_photoNH4_indexInMARBL(3) = ', 	ecosys_diag_phot
 write(*,*) 'ecosys_diag_DOP_uptake_indexInMARBL(3) = ', 	ecosys_diag_DO
 write(*,*) 'ecosys_diag_PO4_uptake_indexInMARBL(3) = ', 	ecosys_diag_PO
 write(*,*) 'ecosys_diag_auto_graze_indexInMARBL(3) = ', 	ecosys_diag_au
 write(*,*) 'ecosys_diag_auto_graze_poc_indexInMARBL(3) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_doc_indexInMARBL(3) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_graze_zoo_indexInMARBL(3) = ', 	ecosys_dia
 write(*,*) 'ecosys_diag_auto_loss_indexInMARBL(3) = ', 	ecosys_diag_aut
 write(*,*) 'ecosys_diag_auto_loss_poc_indexInMARBL(3) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_loss_doc_indexInMARBL(3) = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_auto_agg_indexInMARBL(3) = ', 	ecosys_diag_auto
 write(*,*) 'ecosys_diag_Nfix_indexInMARBL(3) = ', 	ecosys_diag_Nfix_ind
	
 write(*,*) 'ecosys_diag_tot_bSi_form_indexInMARBL = ', 	ecosys_diag_tot
	
 write(*,*) 'ecosys_diag_SiO2_FLUX_IN_indexInMARBL = ', 	ecosys_diag_SiO
 write(*,*) 'ecosys_diag_SiO2_PROD_indexInMARBL = ', 	ecosys_diag_SiO2_P
 write(*,*) 'ecosys_diag_SiO2_REMIN_indexInMARBL = ', 	ecosys_diag_SiO2_
 write(*,*) 'ecosys_diag_dust_FLUX_IN_indexInMARBL = ', 	ecosys_diag_dus
 write(*,*) 'ecosys_diag_dust_REMIN_indexInMARBL = ', 	ecosys_diag_dust_
 write(*,*) 'ecosys_diag_P_iron_FLUX_IN_indexInMARBL = ', 	ecosys_diag_P
 write(*,*) 'ecosys_diag_P_iron_PROD_indexInMARBL = ', 	ecosys_diag_P_ir
 write(*,*) 'ecosys_diag_P_iron_REMIN_indexInMARBL = ', 	ecosys_diag_P_i
 write(*,*) 'ecosys_diag_DOC_prod_indexInMARBL = ', 	ecosys_diag_DOC_pro
 write(*,*) 'ecosys_diag_DOC_remin_indexInMARBL = ', 	ecosys_diag_DOC_re
 write(*,*) 'ecosys_diag_DOCr_remin_indexInMARBL = ', 	ecosys_diag_DOCr_
 write(*,*) 'ecosys_diag_DON_prod_indexInMARBL = ', 	ecosys_diag_DON_pro
 write(*,*) 'ecosys_diag_DON_remin_indexInMARBL = ', 	ecosys_diag_DON_re
 write(*,*) 'ecosys_diag_DOP_prod_indexInMARBL = ', 	ecosys_diag_DOP_pro
 write(*,*) 'ecosys_diag_DOP_remin_indexInMARBL = ', 	ecosys_diag_DOP_re
 write(*,*) 'ecosys_diag_Fe_scavenge_indexInMARBL = ', 	ecosys_diag_Fe_s
 write(*,*) 'ecosys_diag_Fe_scavenge_rate_indexInMARBL = ', 	ecosys_diag
 write(*,*) 'ecosys_diag_Lig_prod_indexInMARBL = ', 	ecosys_diag_Lig_pro
 write(*,*) 'ecosys_diag_Lig_loss_indexInMARBL = ', 	ecosys_diag_Lig_los
 write(*,*) 'ecosys_diag_Lig_scavenge_indexInMARBL = ', 	ecosys_diag_Lig
 write(*,*) 'ecosys_diag_Fefree_indexInMARBL = ', 	ecosys_diag_Fefree_in
 write(*,*) 'ecosys_diag_Lig_photochem_indexInMARBL = ', 	ecosys_diag_Li
 write(*,*) 'ecosys_diag_Lig_deg_indexInMARBL = ', 	ecosys_diag_Lig_deg_
 write(*,*) 'ecosys_diag_DONr_remin_indexInMARBL = ', 	ecosys_diag_DONr_
 write(*,*) 'ecosys_diag_DOPr_remin_indexInMARBL = ', 	ecosys_diag_DOPr_
 write(*,*) 'ecosys_diag_ponToSed_indexInMARBL = ', 	ecosys_diag_ponToSe
 write(*,*) 'ecosys_diag_popToSed_indexInMARBL = ', 	ecosys_diag_popToSe
 write(*,*) 'ecosys_diag_bsiToSed_indexInMARBL = ', 	ecosys_diag_bsiToSe
 write(*,*) 'ecosys_diag_dustToSed_indexInMARBL = ', 	ecosys_diag_dustTo
 write(*,*) 'ecosys_diag_OtherRemin_indexInMARBL = ', 	ecosys_diag_Other
	
 write(*,*) 'ecosys_diag_bSi_form_indexInMARBL(1) = ', 	ecosys_diag_bSi_
 write(*,*) 'ecosys_diag_bSi_form_indexInMARBL(2) = ', 	ecosys_diag_bSi_
 write(*,*) 'ecosys_diag_bSi_form_indexInMARBL(3) = ', 	ecosys_diag_bSi_
	
 write(*,*) 'ecosys_diag_tot_CaCO3_form_zint_indexInMARBL = ', 	ecosys_d
 write(*,*) 'ecosys_diag_zsatcalc_indexInMARBL = ', 	ecosys_diag_zsatcal
 write(*,*) 'ecosys_diag_zsatarag_indexInMARBL = ', 	ecosys_diag_zsatara
	
 write(*,*) 'ecosys_diag_CaCO3_form_zint_indexInMARBL(1) = ', 	ecosys_di
 write(*,*) 'ecosys_diag_CaCO3_form_zint_indexInMARBL(2) = ', 	ecosys_di
 write(*,*) 'ecosys_diag_CaCO3_form_zint_indexInMARBL(3) = ', 	ecosys_di
	
 write(*,*) 'ecosys_diag_CaCO3_PROD_indexInMARBL = ', 	ecosys_diag_CaCO3
 write(*,*) 'ecosys_diag_CaCO3_REMIN_indexInMARBL = ', 	ecosys_diag_CaCO
 write(*,*) 'ecosys_diag_CaCO3_ALT_CO2_PROD_indexInMARBL = ', 	ecosys_di
 write(*,*) 'ecosys_diag_CaCO3_ALT_CO2_REMIN_indexInMARBL = ', 	ecosys_d
 write(*,*) 'ecosys_diag_tot_CaCO3_form_indexInMARBL = ', 	ecosys_diag_t
 write(*,*) 'ecosys_diag_CO3_indexInMARBL = ', 	ecosys_diag_CO3_indexInM
 write(*,*) 'ecosys_diag_HCO3_indexInMARBL = ', 	ecosys_diag_HCO3_indexI
 write(*,*) 'ecosys_diag_H2CO3_indexInMARBL = ', 	ecosys_diag_H2CO3_inde
 write(*,*) 'ecosys_diag_CO3_ALT_CO2_indexInMARBL = ', 	ecosys_diag_CO3_
 write(*,*) 'ecosys_diag_HCO3_ALT_CO2_indexInMARBL = ', 	ecosys_diag_HCO
 write(*,*) 'ecosys_diag_H2CO3_ALT_CO2_indexInMARBL = ', 	ecosys_diag_H2
 write(*,*) 'ecosys_diag_pH_3D_ALT_CO2_indexInMARBL = ', 	ecosys_diag_pH
 write(*,*) 'ecosys_diag_co3_sat_calc_indexInMARBL = ', 	ecosys_diag_co3
 write(*,*) 'ecosys_diag_co3_sat_arag_indexInMARBL = ', 	ecosys_diag_co3
	
 write(*,*) 'ecosys_diag_CaCO3_form_indexInMARBL(1) = ', 	ecosys_diag_Ca
 write(*,*) 'ecosys_diag_CaCO3_form_indexInMARBL(2) = ', 	ecosys_diag_Ca
 write(*,*) 'ecosys_diag_CaCO3_form_indexInMARBL(3) = ', 	ecosys_diag_Ca

    end subroutine ocn_ecosys_echo_indices!}}}

end module ocn_tracer_ecosys

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
