! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Fortran interfaces & wrapper for ICON/src/testbed ragnarok functionality
! BIND(C) interfaces correspond to ragnarok_testbed.hpp extern "C" declarations
MODULE mo_ragnarok_testbed
  USE mo_ragnarok_f2c, ONLY: t_f2c_repr5, wp
  USE mo_ragnarok_f2c_config, ONLY: t_f2c_turb_vdiff_config, &
      &                             t_f2c_aes_phy_config, t_f2c_cloud_mig_config, &
      &                             t_f2c_tracer_config
  USE ISO_C_BINDING, ONLY: c_int, c_float, c_double
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: ragnarok_icon_bridge_testbed_check_init, ragnarok_icon_bridge_testbed_message
  PUBLIC :: ragnarok_icon_bridge_testbed_repr5sum
  PUBLIC :: ragnarok_icon_bridge_get_patch_info
  PUBLIC :: ragnarok_icon_bridge_get_domain_info
  PUBLIC :: ragnarok_icon_bridge_avg_stencil_2d
  PUBLIC :: ragnarok_icon_bridge_scan_2d
  PUBLIC :: ragnarok_icon_bridge_collapse_3d
  PUBLIC :: ragnarok_icon_bridge_testbed_get_indices
  PUBLIC :: ragnarok_icon_bridge_testbed_get_blocks
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_cells
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_edges
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_verts
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_int_state_cells
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_int_state_edges
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_int_state_verts
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_int_state_extents
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_nh_metrics_cells
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_nh_metrics_edges
  PUBLIC :: ragnarok_icon_bridge_testbed_probe_nh_metrics_les_extents
  PUBLIC :: ragnarok_icon_bridge_testbed_bounds_cells
  PUBLIC :: ragnarok_icon_bridge_testbed_bounds_edges
  PUBLIC :: ragnarok_icon_bridge_testbed_bounds_verts
  PUBLIC :: ragnarok_icon_bridge_testbed_get_aes_vdf_config
  PUBLIC :: ragnarok_icon_bridge_testbed_timer
  PUBLIC :: ragnarok_icon_bridge_testbed_timer_team
  PUBLIC :: ragnarok_icon_bridge_testbed_get_aes_phy_config
  PUBLIC :: ragnarok_icon_bridge_testbed_get_cloud_mig_config
  PUBLIC :: ragnarok_icon_bridge_testbed_get_tracer_config

  INTERFACE
    SUBROUTINE ragnarok_icon_bridge_testbed_check_init() BIND(c)
    END SUBROUTINE ragnarok_icon_bridge_testbed_check_init


    SUBROUTINE ragnarok_icon_bridge_testbed_message() BIND(c)
    END SUBROUTINE ragnarok_icon_bridge_testbed_message

  END INTERFACE

  INTERFACE ragnarok_icon_bridge_testbed_repr5sum
    SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_i(rep,sum) BIND(c)
      IMPORT t_f2c_repr5, c_int
      TYPE(t_f2c_repr5), INTENT(IN) :: rep
      INTEGER(c_int), INTENT(OUT) :: sum
    END SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_i


    SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_s(rep,sum) BIND(c)
      IMPORT t_f2c_repr5, c_float
      TYPE(t_f2c_repr5), INTENT(IN) :: rep
      REAL(c_float), INTENT(OUT) :: sum
    END SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_s


    SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_d(rep,sum) BIND(c)
      IMPORT t_f2c_repr5, c_double
      TYPE(t_f2c_repr5), INTENT(IN) :: rep
      REAL(c_double), INTENT(OUT) :: sum
    END SUBROUTINE ragnarok_icon_bridge_testbed_repr5sum_d

  END INTERFACE ragnarok_icon_bridge_testbed_repr5sum

  INTERFACE
    SUBROUTINE ragnarok_icon_bridge_get_patch_info(id, nlev, nblks_c, nblks_e, nblks_v) BIND(c)
      IMPORT c_int
      INTEGER(c_int), INTENT(OUT) :: id, nlev, nblks_c, nblks_e, nblks_v
    END SUBROUTINE ragnarok_icon_bridge_get_patch_info


    SUBROUTINE ragnarok_icon_bridge_get_domain_info(nproma, id_min, id_max) BIND(c)
      IMPORT c_int
      INTEGER(c_int), INTENT(OUT) :: nproma, id_min, id_max
    END SUBROUTINE ragnarok_icon_bridge_get_domain_info


    SUBROUTINE ragnarok_icon_bridge_avg_stencil_2d(pid, frep_2d_in, frep_2d_out) BIND(c)
      IMPORT c_int, t_f2c_repr5
      INTEGER(c_int), VALUE :: pid
      TYPE(t_f2c_repr5) :: frep_2d_in
      TYPE(t_f2c_repr5) :: frep_2d_out
    END SUBROUTINE ragnarok_icon_bridge_avg_stencil_2d


    SUBROUTINE ragnarok_icon_bridge_scan_2d(pid, frep_2d_in, frep_2d_out) BIND(c)
      IMPORT c_int, t_f2c_repr5
      INTEGER(c_int), VALUE :: pid
      TYPE(t_f2c_repr5) :: frep_2d_in
      TYPE(t_f2c_repr5) :: frep_2d_out
    END SUBROUTINE ragnarok_icon_bridge_scan_2d


    SUBROUTINE ragnarok_icon_bridge_collapse_3d(pid, frep_3d_in, frep_3d_out) BIND(c)
      IMPORT c_int, t_f2c_repr5
      INTEGER(c_int), VALUE :: pid
      TYPE(t_f2c_repr5) :: frep_3d_in
      TYPE(t_f2c_repr5) :: frep_3d_out
    END SUBROUTINE ragnarok_icon_bridge_collapse_3d


    SUBROUTINE ragnarok_icon_bridge_testbed_get_indices(pid, entity, jb, i_startidx, i_endidx, rl_start, rl_end) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, entity, jb, rl_start, rl_end
      INTEGER(c_int), INTENT(OUT) :: i_startidx, i_endidx
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_indices


    SUBROUTINE ragnarok_icon_bridge_testbed_get_blocks(pid, entity, i_startblk, i_endblk, rl_start, rl_end) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, entity, rl_start, rl_end
      INTEGER(c_int), INTENT(OUT) :: i_startblk, i_endblk
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_blocks


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_cells(pid, jc, jb, area, center_lon, &
        &                                              edge1_idx, edge1_blk) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, jc, jb
      REAL(wp), INTENT(OUT) :: area, center_lon
      INTEGER(c_int), INTENT(OUT) :: edge1_idx, edge1_blk
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_cells


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_edges(pid, je, jb, primal_normal_cell1_v1, &
        &                                              inv_dual_edge_length, edge_cell_length1, &
        &                                              cell1_idx, cell1_blk) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, je, jb
      REAL(wp), INTENT(OUT) :: primal_normal_cell1_v1, inv_dual_edge_length, edge_cell_length1
      INTEGER(c_int), INTENT(OUT) :: cell1_idx, cell1_blk
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_edges


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_verts(pid, jv, jb, vertex_lon, cell1_idx, cell1_blk) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, jv, jb
      REAL(wp), INTENT(OUT) :: vertex_lon
      INTEGER(c_int), INTENT(OUT) :: cell1_idx, cell1_blk
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_verts


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_cells(pid, jc, jb, rbf1_idx, rbf1_blk, &
        &                                                        e_bln1, geofac1, coeff22) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, jc, jb
      INTEGER(c_int), INTENT(OUT) :: rbf1_idx, rbf1_blk
      REAL(wp), INTENT(OUT) :: e_bln1, geofac1, coeff22
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_cells


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_edges(pid, je, jb, rbf1_idx, rbf1_blk, &
        &                                                        c_lin1, coeff1) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, je, jb
      INTEGER(c_int), INTENT(OUT) :: rbf1_idx, rbf1_blk
      REAL(wp), INTENT(OUT) :: c_lin1, coeff1
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_edges


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_verts(pid, jv, jb, rbf1_idx, rbf1_blk, &
        &                                                        aw_verts1, coeff22) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, jv, jb
      INTEGER(c_int), INTENT(OUT) :: rbf1_idx, rbf1_blk
      REAL(wp), INTENT(OUT) :: aw_verts1, coeff22
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_verts


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_extents(pid, coeff_c_ext, coeff_v_ext) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid
      INTEGER(c_int), INTENT(OUT) :: coeff_c_ext(4), coeff_v_ext(4)
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_int_state_extents


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_cells(pid, jc, jb, wgtfac2, wgtfacq1_3) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, jc, jb
      REAL(wp), INTENT(OUT) :: wgtfac2, wgtfacq1_3
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_cells


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_edges(pid, je, jb, wgtfac2, &
        &                                                          wgtfacq3, wgtfacq1_1) BIND(c)
      IMPORT c_int, wp
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, je, jb
      REAL(wp), INTENT(OUT) :: wgtfac2, wgtfacq3, wgtfacq1_1
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_edges


    SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_les_extents(pid, half_ext, half_e_ext, &
        &                                                                half_v_ext, full_e_ext) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid
      INTEGER(c_int), INTENT(OUT) :: half_ext(3), half_e_ext(3), half_v_ext(3), full_e_ext(3)
    END SUBROUTINE ragnarok_icon_bridge_testbed_probe_nh_metrics_les_extents


    SUBROUTINE ragnarok_icon_bridge_testbed_bounds_cells(pid, rl, start_blk, end_blk, start_idx, end_idx) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, rl
      INTEGER(c_int), INTENT(OUT) :: start_blk, end_blk, start_idx, end_idx
    END SUBROUTINE ragnarok_icon_bridge_testbed_bounds_cells


    SUBROUTINE ragnarok_icon_bridge_testbed_bounds_edges(pid, rl, start_blk, end_blk, start_idx, end_idx) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, rl
      INTEGER(c_int), INTENT(OUT) :: start_blk, end_blk, start_idx, end_idx
    END SUBROUTINE ragnarok_icon_bridge_testbed_bounds_edges


    SUBROUTINE ragnarok_icon_bridge_testbed_bounds_verts(pid, rl, start_blk, end_blk, start_idx, end_idx) BIND(c)
      IMPORT c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: pid, rl
      INTEGER(c_int), INTENT(OUT) :: start_blk, end_blk, start_idx, end_idx
    END SUBROUTINE ragnarok_icon_bridge_testbed_bounds_verts


    SUBROUTINE ragnarok_icon_bridge_testbed_get_aes_vdf_config(jg, cfg) BIND(c)
      IMPORT t_f2c_turb_vdiff_config, c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: jg
      TYPE(t_f2c_turb_vdiff_config), INTENT(OUT) :: cfg
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_aes_vdf_config


    SUBROUTINE ragnarok_icon_bridge_testbed_timer(sleep_seconds, value) BIND(c)
      IMPORT c_double
      REAL(c_double), VALUE, INTENT(IN) :: sleep_seconds
      REAL(c_double), INTENT(OUT) :: value
    END SUBROUTINE ragnarok_icon_bridge_testbed_timer


    SUBROUTINE ragnarok_icon_bridge_testbed_timer_team(id, nthreads, ncalls) BIND(c)
      IMPORT c_int
      INTEGER(c_int), INTENT(OUT) :: id, nthreads, ncalls
    END SUBROUTINE ragnarok_icon_bridge_testbed_timer_team


    SUBROUTINE ragnarok_icon_bridge_testbed_get_aes_phy_config(jg, cfg) BIND(c)
      IMPORT t_f2c_aes_phy_config, c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: jg
      TYPE(t_f2c_aes_phy_config), INTENT(OUT) :: cfg
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_aes_phy_config


    SUBROUTINE ragnarok_icon_bridge_testbed_get_cloud_mig_config(jg, cfg) BIND(c)
      IMPORT t_f2c_cloud_mig_config, c_int
      INTEGER(c_int), VALUE, INTENT(IN) :: jg
      TYPE(t_f2c_cloud_mig_config), INTENT(OUT) :: cfg
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_cloud_mig_config


    SUBROUTINE ragnarok_icon_bridge_testbed_get_tracer_config(cfg) BIND(c)
      IMPORT t_f2c_tracer_config
      TYPE(t_f2c_tracer_config), INTENT(OUT) :: cfg
    END SUBROUTINE ragnarok_icon_bridge_testbed_get_tracer_config
  END INTERFACE

END MODULE mo_ragnarok_testbed
