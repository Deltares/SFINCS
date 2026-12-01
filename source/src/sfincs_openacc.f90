module sfincs_openacc
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! OpenACC (GPU) memory management: copies the model arrays to the device and removes them
   ! again.
   !
   ! Subroutines / functions:
   !
   !   initialize_openacc()
   !     Copy the model arrays to GPU memory.
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   finalize_openacc()
   !     Delete the model arrays from GPU memory.
   !     Called from: sfincs_finalize (sfincs_lib)
   !
   ! ------------ Copyright notice SFINCS ------------
   !
   ! Copyright (C)  Stichting Deltares, 2016-2026.
   !
   ! This file is part of SFINCS.
   !
   ! SFINCS is free software: you can redistribute it and/or modify
   ! it under the terms of the GNU General Public License as
   ! published by the Free Software Foundation version 3.
   !
   ! SFINCS is distributed in the hope that it will be useful,
   ! but WITHOUT ANY WARRANTY; without even the implied warranty of
   ! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   ! GNU General Public License for more details.
   !
   ! You should have received a copy of the GNU General Public License
   ! along with SFINCS.  If not, see <http://www.gnu.org/licenses/>.
   !
   ! contact: software@deltares.nl
   ! Stichting Deltares
   ! P.O. Box 177
   ! 2600 MH Delft, The Netherlands
   !
   ! All indications, logos of, and references to, "SFINCS"
   ! remain the property of Stichting Deltares. All rights reserved.
   !
   ! ------------ Copyright notice SFINCS ------------
   !
   use sfincs_data
   use sfincs_src_structures
   use sfincs_discharges,      only: qtsrc, nmindsrc
   use sfincs_rule_expression, only: rule_opcode, rule_atom, rule_cmp, rule_threshold, &
                                     rule_start, rule_length
   use sfincs_urban_drainage,  only: urban_drainage_zone_indices, urban_drainage_outfall_index, &
                                     urban_drainage_qmax, urban_drainage_backflow_coef, &
                                     urban_drainage_q_total, urban_drainage_cumulative_volume, &
                                     urb_zone_type_id, urb_zone_injection_rate, urb_zone_maximum_capacity, &
                                     urb_zone_cumulative_injection, &
                                     urb_zone_h_threshold, urb_zone_check_valve, urb_zone_include_outfall, &
                                     urb_zone_dh_design_min
   !
   implicit none
   !
contains
   !
   subroutine initialize_openacc()
   !
   ! Copy the model arrays to GPU memory.
   !
   ! Called from: sfincs_initialize (sfincs_lib)
   !
   !call acc_init( acc_device_nvidia )
   !
   ! Copy arrays to GPU memory
   ! 
   !$acc enter data, copyin( kcs, kfuv, kcuv, zs, zs0, zsderv, z_wetfrac, z_hwet, z_wface, slope_ratio_uv, w_uv, iup_uv, subgrid_z_dzbdm, subgrid_z_dzbdn, q, q0, uv, uv0, zb, zbuv, zbuvmx, zsmax, zvolmax, maxzsm, qmax, vmax, twet, t_zsmax, zsm, z_volume, &
   !$acc               z_flags_iref, uv_flags_iref, uv_flags_type, uv_flags_dir, mask_adv, &
   !$acc               index_kcuv2, nmikcuv2, nmbkcuv2, ibkcuv2, zsb, zsb0, ibuvdir, uvmean, &
   !$acc               subgrid_uv_zmin, subgrid_uv_zmax, subgrid_uv_havg, subgrid_uv_nrep, subgrid_uv_pwet, &
   !$acc               subgrid_uv_havg_zmax, subgrid_uv_nrep_zmax, subgrid_uv_fnfit, subgrid_uv_navg_w, &
   !$acc               subgrid_z_zmin,  subgrid_z_zmax, subgrid_z_dep, subgrid_z_volmax, &
   !$acc               z_index_uv_md, z_index_uv_nd, z_index_uv_mu, z_index_uv_nu, &
   !$acc               uv_index_z_nm, uv_index_z_nmu, uv_index_u_nmd, uv_index_u_nmu, uv_index_u_ndm, uv_index_u_num, &
   !$acc               uv_index_v_ndm, uv_index_v_ndmu, uv_index_v_nm, uv_index_v_nmu, &
   !$acc               qsrc, qtsrc, qsrc_ts, src_struc_q_now, nmindsrc, src_struc_nm_s1, src_struc_nm_s2, src_struc_type, &
   !$acc               src_struc_direction, src_struc_shape, &
   !$acc               src_struc_nm_o1, src_struc_nm_o2, &
   !$acc               src_struc_q, src_struc_flow_coef, &
   !$acc               src_struc_width, src_struc_sill_elevation, src_struc_mannings_n, &
   !$acc               src_struc_opening_duration, src_struc_closing_duration, &
   !$acc               src_struc_height, &
   !$acc               src_struc_invert_1, src_struc_invert_2, &
   !$acc               src_struc_length, &
   !$acc               src_struc_submergence_ratio, &
   !$acc               src_struc_z_crest, src_struc_t_breach, src_struc_z_min, &
   !$acc               src_struc_B0, src_struc_t0, src_struc_dike_core, &
   !$acc               src_struc_breach_width, src_struc_breach_level, &
   !$acc               src_struc_distance, src_struc_fraction_open, &
   !$acc               src_struc_rule_start, src_struc_rule_count, rule_list_op, rule_list_id, &
   !$acc               rule_opcode, rule_atom, rule_cmp, rule_threshold, rule_start, rule_length, &
   !$acc               z_index_wavemaker, wavemaker_uvmean, wavemaker_nmd, wavemaker_nmu, wavemaker_ndm, wavemaker_num, &
   !$acc               wavemaker_index_uv, wavemaker_index_nmi, wavemaker_index_nmb, wavemaker_index_type, &
   !$acc               wavemaker_idir, wavemaker_angfac, wavemaker_uvtrend, &
   !$acc               wavemaker_index_wmfp1, wavemaker_index_wmfp2, wavemaker_fac_wmfp, &
   !$acc               wavemaker_forcing_hm0_ig_t, wavemaker_forcing_tp_ig_t, wavemaker_forcing_setup_t, &
   !$acc               structure_uv_index, structure_parameters, structure_type, structure_length, &
   !$acc               fwuv, hm0, hm0_ig, &
   !$acc               tauwu, tauwv, tauwu0, tauwv0, tauwu1, tauwv1, &
   !$acc               windu, windv, windu0, windv0, windu1, windv1, windmax, &
   !$acc               patm, patm0, patm1, patmb, nmindbnd, &
   !$acc               nmi_gbp, index_bdr_gbp, index_zsi_bdr, dzs_bdr, &
   !$acc               prcp, prcp0, prcp1, cumprcp, netprcp, qext, &
   !$acc               dxminv, dxrinv, dyrinv, dxm2inv, dxr2inv, dyr2inv, dxrinvc, dyrinvc, dxm, dxrm, dyrm, cell_area_m2, cell_area, &
   !$acc               gn2uv, fcorio2d, storage_volume, nuvisc, &
   !$acc               cuv_index_uv, cuv_index_uv1, cuv_index_uv2, &
   !$acc               gnapp2, &
   !$acc               timestep_analysis_required_timestep, timestep_analysis_average_required_timestep, timestep_analysis_times_wet, timestep_analysis_times_limiting, &
   !$acc               qinffield, qinfmap, cuminf, scs_rain, scs_Se, scs_P1, scs_F1, scs_S1, rain_T1, &
   !$acc               ksfield, GA_head, GA_sigma, GA_sigma_max, GA_F, GA_Lu, inf_kr, horton_kd, horton_fc, horton_f0, &
   !$acc               bucket_volume, bucket_capacity, bucket_k, bucket_drain_rate, bucket_loss, bucket_runoff, &
   !$acc               urban_drainage_zone_indices, urban_drainage_outfall_index, urban_drainage_qmax, urban_drainage_backflow_coef, &
   !$acc               urban_drainage_q_total, urban_drainage_cumulative_volume, &
   !$acc               urb_zone_type_id, urb_zone_injection_rate, urb_zone_maximum_capacity, &
   !$acc               urb_zone_cumulative_injection, &
   !$acc               urb_zone_h_threshold, urb_zone_check_valve, urb_zone_include_outfall, urb_zone_dh_design_min )
   !
   end subroutine
   !
   subroutine finalize_openacc()
   !
   ! Delete the model arrays from GPU memory.
   !
   ! Called from: sfincs_finalize (sfincs_lib)
   !
   !$acc exit data delete( kcs, kfuv, kcuv, zs, zs0, zsderv, z_wetfrac, z_hwet, z_wface, slope_ratio_uv, w_uv, iup_uv, subgrid_z_dzbdm, subgrid_z_dzbdn, q, q0, uv, uv0, zb, zbuv, zbuvmx, zsmax, zvolmax, maxzsm, qmax, vmax, twet, t_zsmax, zsm, z_volume, &
   !$acc               z_flags_iref, uv_flags_iref, uv_flags_type, uv_flags_dir, mask_adv, &
   !$acc               index_kcuv2, nmikcuv2, nmbkcuv2, ibkcuv2, zsb, zsb0, ibuvdir, uvmean, &
   !$acc               subgrid_uv_zmin, subgrid_uv_zmax, subgrid_uv_havg, subgrid_uv_nrep, subgrid_uv_pwet, &
   !$acc               subgrid_uv_havg_zmax, subgrid_uv_nrep_zmax, subgrid_uv_fnfit, subgrid_uv_navg_w, &
   !$acc               subgrid_z_zmin,  subgrid_z_zmax, subgrid_z_dep, subgrid_z_volmax, &
   !$acc               z_index_uv_md, z_index_uv_nd, z_index_uv_mu, z_index_uv_nu, &
   !$acc               uv_index_z_nm, uv_index_z_nmu, uv_index_u_nmd, uv_index_u_nmu, uv_index_u_ndm, uv_index_u_num, &
   !$acc               uv_index_v_ndm, uv_index_v_ndmu, uv_index_v_nm, uv_index_v_nmu, &
   !$acc               qsrc, qtsrc, qsrc_ts, src_struc_q_now, nmindsrc, src_struc_nm_s1, src_struc_nm_s2, src_struc_type, &
   !$acc               src_struc_direction, src_struc_shape, &
   !$acc               src_struc_nm_o1, src_struc_nm_o2, &
   !$acc               src_struc_q, src_struc_flow_coef, &
   !$acc               src_struc_width, src_struc_sill_elevation, src_struc_mannings_n, &
   !$acc               src_struc_opening_duration, src_struc_closing_duration, &
   !$acc               src_struc_height, &
   !$acc               src_struc_invert_1, src_struc_invert_2, &
   !$acc               src_struc_length, &
   !$acc               src_struc_submergence_ratio, &
   !$acc               src_struc_z_crest, src_struc_t_breach, src_struc_z_min, &
   !$acc               src_struc_B0, src_struc_t0, src_struc_dike_core, &
   !$acc               src_struc_breach_width, src_struc_breach_level, &
   !$acc               src_struc_distance, src_struc_fraction_open, &
   !$acc               src_struc_rule_start, src_struc_rule_count, rule_list_op, rule_list_id, &
   !$acc               rule_opcode, rule_atom, rule_cmp, rule_threshold, rule_start, rule_length, &
   !$acc               z_index_wavemaker, wavemaker_uvmean, wavemaker_nmd, wavemaker_nmu, wavemaker_ndm, wavemaker_num, &
   !$acc               wavemaker_index_uv, wavemaker_index_nmi, wavemaker_index_nmb, wavemaker_index_type, &
   !$acc               wavemaker_idir, wavemaker_angfac, wavemaker_uvtrend, &
   !$acc               wavemaker_index_wmfp1, wavemaker_index_wmfp2, wavemaker_fac_wmfp, &
   !$acc               wavemaker_forcing_hm0_ig_t, wavemaker_forcing_tp_ig_t, wavemaker_forcing_setup_t, &
   !$acc               structure_uv_index, structure_parameters, structure_type, structure_length, &
   !$acc               fwuv, hm0, hm0_ig, &
   !$acc               tauwu, tauwv, tauwu0, tauwv0, tauwu1, tauwv1, &
   !$acc               windu, windv, windu0, windv0, windu1, windv1, windmax, &
   !$acc               patm, patm0, patm1, patmb, nmindbnd, &
   !$acc               nmi_gbp, index_bdr_gbp, index_zsi_bdr, dzs_bdr, &
   !$acc               prcp, prcp0, prcp1, cumprcp, netprcp, qext, &
   !$acc               dxminv, dxrinv, dyrinv, dxm2inv, dxr2inv, dyr2inv, dxrinvc, dyrinvc, dxm, dxrm, dyrm, cell_area_m2, cell_area, &
   !$acc               gn2uv, fcorio2d, storage_volume, nuvisc, &
   !$acc               cuv_index_uv, cuv_index_uv1, cuv_index_uv2, &
   !$acc               gnapp2, &
   !$acc               timestep_analysis_required_timestep, timestep_analysis_average_required_timestep, timestep_analysis_times_wet, timestep_analysis_times_limiting, &   
   !$acc               qinffield, qinfmap, cuminf, scs_rain, scs_Se, scs_P1, scs_F1, scs_S1, rain_T1, &
   !$acc               ksfield, GA_head, GA_sigma, GA_sigma_max, GA_F, GA_Lu, inf_kr, horton_kd, horton_fc, horton_f0, &
   !$acc               bucket_volume, bucket_capacity, bucket_k, bucket_drain_rate, bucket_loss, bucket_runoff, &
   !$acc               urban_drainage_zone_indices, urban_drainage_outfall_index, urban_drainage_qmax, urban_drainage_backflow_coef, &
   !$acc               urban_drainage_q_total, urban_drainage_cumulative_volume, &
   !$acc               urb_zone_type_id, urb_zone_injection_rate, urb_zone_maximum_capacity, &
   !$acc               urb_zone_cumulative_injection, &
   !$acc               urb_zone_h_threshold, urb_zone_check_valve, urb_zone_include_outfall, urb_zone_dh_design_min )
   !
   end
   !
end module
