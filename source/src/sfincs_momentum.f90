module sfincs_momentum
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Momentum equation: computes the fluxes and velocities at the uv points every time step.
   !
   ! Subroutines / functions:
   !
   !   compute_fluxes(dt)
   !     Compute the fluxes q and velocities uv at all uv points (regular and subgrid).
   !     Called from: sfincs_update (sfincs_lib)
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
   use sfincs_timers
   !
   implicit none
   !
contains
   !
   subroutine compute_fluxes(dt)
   !
   ! Computes fluxes over subgrid u and v points
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: sfincs_update (sfincs_lib)
   !
   real*4    :: dt
   !
   integer   :: ip
   integer   :: nm
   integer   :: nmu
   integer   :: n
   integer   :: m
   !
   integer   :: idir
   integer   :: iref
   integer   :: itype
   integer   :: iuv
   integer   :: ind
   integer   :: icuv
   integer   :: iuv1
   integer   :: iuv2
   !
   real*4    :: hu
   real*4    :: dxuvinv
   real*4    :: dxuv2inv
   real*4    :: dyuvinv
   real*4    :: dyuv2inv
   real*4    :: adv
   real*4    :: fcoriouv
   real*4    :: frc
   real*4    :: gammax
   real*4    :: facmax
   real*4    :: wsumax
   !
   real*4    :: qx_nm
   real*4    :: qx_nmd
   real*4    :: qx_nmu
   real*4    :: qy_nm
   real*4    :: qy_nmu
   real*4    :: qy_ndm
   real*4    :: qy_ndmu
   real*4    :: qfr
   real*4    :: qsm
   !   
   real*4    :: uu_nm
   real*4    :: uu_nmd
   real*4    :: uu_nmu
   real*4    :: uu_ndm
   real*4    :: uu_num
   real*4    :: vu
   real*4    :: qvt
   !
   real*4    :: zsu
   real*4    :: dzuv
   real*4    :: facint
   real*4    :: gnavg2
   real*4    :: fwmax
   real*4    :: zmax
   real*4    :: zmin
   !
   real*4    :: dqxudx
   real*4    :: dqyudy
   real*4    :: qu
   real*4    :: qd
   real*4    :: uu
   real*4    :: ud
   real*4    :: qy
   real*4    :: dzdx
   real*4    :: q_abs                           ! |q0| at this uv point (floored), for the partner weights
   real*4    :: q_k                             ! |q0| at a partner face
   real*4    :: q_ref                           ! flux below which a partner gets a weight below 1
   real*4    :: wt_nmd, wt_nmu, wt_ndm, wt_num  ! weights of the four partner faces in the advection stencil
   !
   real*4    :: hwet
   real*4    :: tauw                            ! wind stress along the uv point
   real*4    :: phi
   !
   real*4    :: mdrv                            ! wiggle suppression driver
   real*4    :: phiz                            ! wet-area fraction of the least wet neighbouring cell
   real*4    :: fac                             ! under-relaxation factor for wiggle suppression
   real*4    :: hu73
   real*4    :: hu13                            ! hu**(1/3), fast approximation or exact (keyword cbrt)
   !
   ! Slope-driven flow (slope_driven_flow)
   !
   integer   :: iup                             ! upwind cell of the uv point
   integer   :: idn                             ! downstream cell of the uv point
   real*4    :: slope_weight                    ! regime weight of the face (0 level-driven, 1 slope-driven)
   real*4    :: bed_slope                       ! bed-plane slope of the upwind cell along the face normal
   real*4    :: bed_drop                        ! bed drop per unit length from the upwind cell towards the face
   logical   :: upwind_is_nm                    ! the upwind cell is nm (else nmu)
   real*4    :: hwet_up                         ! depth over the wet part of the upwind cell (floored)
   real*4    :: hmean_up                        ! mean depth over the whole upwind cell
   real*4    :: tol_edge                        ! tolerance on "the face is at the low edge of the upwind cell"
   real*4    :: bed_drop_ref                    ! bed drop per unit length at which the regime weight is 0.5
   real*4    :: hu_fric                         ! (blended) depth in the friction term
   real*4    :: q_lim                           ! flux after the wiggle limiter
   real*4    :: q_vel                           ! velocity of the previous time step times the present depth
   real*4    :: dzdx_eff                        ! driving water level gradient
   integer*4 :: i_cbrt                          ! bit pattern of hu for the cube-root seed
   !
   real*4    :: min_dt_ip
   !
   real*4, dimension(:), allocatable :: swap                 ! work array to swap q and q0, uv and uv0
   !
   logical   :: iok
   !
   call timer_start('momentum')
   !
   min_dt = dtmax
   !
   if (timestep_analysis) then
       !
       ! Do in loop for updating on GPU
       !
       !$acc parallel, present( timestep_analysis_required_timestep )
       !$omp parallel &
       !$omp private ( ip )
       !$omp do
       !$acc loop gang vector       
       do ip = 1, npuv
          ! 
          timestep_analysis_required_timestep(ip) = dtmax ! Reset per-cell limits; dry cells will retain dtmax
          !
       enddo
       !$acc end parallel
       !$omp end do
       !$omp end parallel       
       !
   endif   
   !
   ! Flux and velocity from the previous time step. The arrays are swapped instead of copied:
   ! q0 and uv0 now hold the previous time step, q and uv hold older values and are overwritten
   ! below at every point. Points that are not computed here (open boundaries, structures, wave
   ! makers, inactive points) get the previous-step value, as with a copy. The dummy point
   ! npuv + ncuv + 1 is 0.0 in both sets of arrays.
   !
   call move_alloc(q0, swap)
   call move_alloc(q, q0)
   call move_alloc(swap, q)
   !
   call move_alloc(uv0, swap)
   call move_alloc(uv, uv0)
   call move_alloc(swap, uv)
   !
   ! For some reason, it is necessary to set num_gangs here! Without, the program launches only 1 gang, and everything becomes VERY slow!
   !
   !$acc parallel, present( kcuv, kfuv, zs, q, q0, uv, uv0, zsderv, z_wetfrac, &
   !$acc                    z_hwet, z_hmean, subgrid_z_dzbdm, subgrid_z_dzbdn, subgrid_z_zmin, &
   !$acc                    uv_flags_iref, uv_flags_type, uv_flags_dir, mask_adv, &
   !$acc                    subgrid_uv_zmin, subgrid_uv_zmax, subgrid_uv_havg, subgrid_uv_nrep, subgrid_uv_pwet, &
   !$acc                    subgrid_uv_havg_zmax, subgrid_uv_nrep_zmax, subgrid_uv_fnfit, subgrid_uv_navg_w, &
   !$acc                    uv_index_z_nm, uv_index_z_nmu, uv_index_u_nmd, uv_index_u_nmu, uv_index_u_ndm, uv_index_u_num, &
   !$acc                    uv_index_v_ndm, uv_index_v_ndmu, uv_index_v_nm, uv_index_v_nmu, cuv_index_uv, cuv_index_uv1, cuv_index_uv2, &
   !$acc                    zb, zbuv, zbuvmx, tauwu, tauwv, patm, fwuv, gn2uv, dxminv, dxrinv, dyrinv, dxm2inv, dxr2inv, dyr2inv, &
   !$acc                    dxrinvc, dyrinvc, fcorio2d, nuvisc, z_volume, gnapp2, timestep_analysis_required_timestep ) num_gangs( 1024 ) vector_length( 128 )
   !$omp parallel &
   !$omp private ( ip,hu,qfr,qsm,qx_nm,nm,nmu,dzdx,frc,idir,itype,iref,dxuvinv,dxuv2inv,dyuvinv,dyuv2inv, &
   !$omp           qx_nmd,qx_nmu,qy_nm,qy_ndm,qy_nmu,qy_ndmu,uu_nm,uu_nmd,uu_nmu,uu_num,uu_ndm,vu, & 
   !$omp           fcoriouv,gnavg2,iok,zsu,dzuv,iuv,facint,fwmax,zmax,zmin,dqxudx,dqyudy,uu,ud,qu,qd,qy,hwet,phi,adv,mdrv,phiz,fac,hu73,hu13,i_cbrt,min_dt_ip, &
   !$omp           q_abs,q_k,q_ref,wt_nmd,wt_nmu,wt_ndm,wt_num,tauw, &
   !$omp           iup,idn,upwind_is_nm,slope_weight,bed_slope,bed_drop,hwet_up,tol_edge,hmean_up,bed_drop_ref, &
   !$omp           hu_fric,dzdx_eff,q_lim,q_vel ) &
   !$omp reduction ( min : min_dt  )
   !$omp do schedule ( dynamic, 256 )
   !$acc loop, reduction( min : min_dt ), gang, vector
   do ip = 1, npuv
      !
      if (kcuv(ip) == 1 .or. kcuv(ip) == 6) then
         !
         ! Regular UV point (or a coastal lateral boundary point)
         !
         ! Indices of surrounding water level points
         !
         nm  = uv_index_z_nm(ip)
         nmu = uv_index_z_nmu(ip)
         !
         iok  = .false.
         !
         zsu = max(zs(nm), zs(nmu)) ! water level at u point
         !
         if (subgrid) then
            !
            zmin = subgrid_uv_zmin(ip)
            zmax = subgrid_uv_zmax(ip)
            !
            if (zsu>zmin + huthresh) then ! In the 'new' subgrid formulations, zmin is lowest pixel + huthresh. Huthresh was already applied when building the subgrid tables. In sfincs_domain, huthresh is set to 0.0 to account for this.
               iok = .true.
            endif   
            !
         else
            !            
            if (zsu>zbuvmx(ip)) then ! zbuvmx = max(zb(nm), zb(nmu)) + huthresh
               iok = .true.
            endif   
            !            
         endif
         !
         if (iok) then
            !
            ! UV point is wet 
            !
            if (use_quadtree) then
               iref  = uv_flags_iref(ip) ! refinement level
               itype = uv_flags_type(ip) ! -1 is fine to coarse, 0 is normal, 1 is coarse to fine
            else
               iref  = 1
               itype = 0
            endif
            !
            idir  = uv_flags_dir(ip) ! 0 is u, 1 is v
            !
            ! Determine grid spacing (and coriolis factor fcoriouv): dxuvinv is 1 / the distance between
            ! the two cell centres of the uv point, dyuvinv 1 / the width of the uv point, and dxuv2inv
            ! and dyuv2inv are their squares for the viscosity term. The selections are written with
            ! merge and not with if blocks: the compile time of this loop grows very fast with every
            ! branch in it.
            !
            if (crsgeo) then
               !
               ! Geographic coordinate system
               !
               dxuvinv  = merge(dxminv(ip),   dyrinv(iref),  idir == 0)
               dyuvinv  = merge(dyrinv(iref), dxminv(ip),    idir == 0)
               dxuv2inv = merge(dxm2inv(ip),  dyr2inv(iref), idir == 0)
               dyuv2inv = merge(dyr2inv(iref), dxm2inv(ip),  idir == 0)
               !
               ! Fine to coarse or coarse to fine: the cell centres are 1.5 fine cells apart
               !
               dxuvinv  = merge(dxuvinv, 1.0 / (3*(1.0/dxuvinv)/2), itype == 0)
               !
               fcoriouv = fcorio2d(nm)
               !
            else
               !
               ! Projected coordinate system
               !
               dxuvinv  = merge(dxrinv(iref),  dyrinv(iref),  idir == 0)
               dyuvinv  = merge(dyrinv(iref),  dxrinv(iref),  idir == 0)
               dxuv2inv = merge(dxr2inv(iref), dyr2inv(iref), idir == 0)
               dyuv2inv = merge(dyr2inv(iref), dxr2inv(iref), idir == 0)
               !
               ! Fine to coarse or coarse to fine: the cell centres are 1.5 fine cells apart
               !
               dxuvinv  = merge(dxuvinv, merge(dxrinvc(iref), dyrinvc(iref), idir == 0), itype == 0)
               !
               fcoriouv = fcorio
               !
            endif
            !
            ! No viscosity term along the uv point at a refinement transition
            !
            dxuv2inv = merge(dxuv2inv, 0.0, itype == 0)
            !
            ! Get fluxes and velocities from previous time step
            !
            qx_nm = q0(ip)
            !
            if (advection .or. coriolis .or. viscosity .or. friction2d .or. thetasmoothing) then
               !
               ! Get the neighbors
               !
               qx_nmd  = q0(uv_index_u_nmd(ip))
               qx_nmu  = q0(uv_index_u_nmu(ip))
               qy_nm   = q0(uv_index_v_nm(ip))
               qy_nmu  = q0(uv_index_v_nmu(ip))
               qy_ndm  = q0(uv_index_v_ndm(ip))
               qy_ndmu = q0(uv_index_v_ndmu(ip))
               !
               uu_nm   = uv0(ip)
               uu_nmd  = uv0(uv_index_u_nmd(ip))
               uu_nmu  = uv0(uv_index_u_nmu(ip))
               uu_ndm  = uv0(uv_index_u_ndm(ip))
               uu_num  = uv0(uv_index_u_num(ip))
               vu      = (uv0(uv_index_v_ndm(ip)) + uv0(uv_index_v_ndmu(ip)) + uv0(uv_index_v_nm(ip)) + uv0(uv_index_v_nmu(ip))) / 4
               !
            endif
            !
            ! Wet fraction phi (for non-subgrid or original subgrid approach phi should be 1.0)
            !
            phi  = 1.0
            !
            ! Compute water depth at uv point
            !
            if (subgrid) then
               !
               if (zsu > zmax) then
                  !
                  ! Entire cell is wet, no interpolation from table needed for depth hu
                  !
                  hu = subgrid_uv_havg_zmax(ip) + zsu
                  !
                  if (wave_enhanced_roughness) then
                     !
                     ! Apparent roughness is computed in sfincs_wave_enhanced_roughness.f90. It is called by sfincs_bmi.f90.
                     ! Note: wave enhanced roughness is only done for uv points that are completely wet!
                     !
                     gnavg2 = gnapp2(ip)
                     !
                  else
                     ! 
                     ! Use fitting function for gnavg2 
                     !
                     gnavg2 = subgrid_uv_navg_w(ip) - (subgrid_uv_navg_w(ip) - subgrid_uv_nrep_zmax(ip)) / (subgrid_uv_fnfit(ip) * (zsu - zmax) + 1.0)
                     ! 
                  endif
                  !
               else
                  !
                  ! Interpolation required
                  !
                  dzuv   = (zmax - zmin) / (subgrid_nlevels - 1)                                                          ! level size (is storing this in memory faster?)
                  iuv    = min(int((zsu - zmin) / dzuv) + 1, subgrid_nlevels - 1)                                         ! index of level below zsu 
                  facint = (zsu - (zmin + (iuv - 1) * dzuv) ) / dzuv                                                        ! 1d interpolation coefficient
                  !
                  hu     = subgrid_uv_havg(iuv, ip) + (subgrid_uv_havg(iuv + 1, ip) - subgrid_uv_havg(iuv, ip)) * facint   ! grid-average depth
                  gnavg2 = subgrid_uv_nrep(iuv, ip) + (subgrid_uv_nrep(iuv + 1, ip) - subgrid_uv_nrep(iuv, ip)) * facint   ! representative g*n^2
                  phi    = subgrid_uv_pwet(iuv, ip) + (subgrid_uv_pwet(iuv + 1, ip) - subgrid_uv_pwet(iuv, ip)) * facint   ! wet fraction
                  !
               endif
               !
            else
               !
               hu     = max(zsu - zbuvmx(ip), huthresh)
               gnavg2 = gn2uv(ip)
               !
            endif
            !
            ! Compute wet average depth hwet (used in wind and wave forcing)
            !
            hwet = hu / phi
            !
            ! FORCING TERMS
            !
            ! Pressure term 
            !
            ! Apply slope limiter to dzdx (turned off by default)
            !
            if (slopelim < 9999.0) then
               !
               dzdx = min(max((zs(nmu) - zs(nm)) * dxuvinv, -slopelim), slopelim) 
               !
            else
               !
               dzdx = (zs(nmu) - zs(nm)) * dxuvinv
               !
            endif
            !
            ! Slope-driven flow (slope_driven_flow, subgrid only). The subgrid tables of a uv point
            ! describe a water level that is the same on both sides. A thin sheet that runs down a
            ! slope does not fit that picture: it leaves the upwind cell over its low edge, into a
            ! cell whose water level is below the bed at the face. A face is slope-driven when (1) it
            ! is at the low edge of the upwind cell, (2) the water level of the downstream cell is
            ! below the bed at the face and (3) the bed of the upwind cell falls towards the face.
            !
            ! The weight slope_weight (0.0 level-driven, 1.0 slope-driven) follows from the bed drop
            ! over the face stencil relative to the depth over the wet part of the upwind cell. The
            ! depth of the flux and the depth and g*n^2 of the friction term are blended with those
            ! of a sheet over the upwind cell (mean depth of the cell, g*n^2 of deep water), the
            ! driving gradient is at least the bed slope, and advection and the wiggle suppression
            ! fade out with 1 - slope_weight. At all other faces slope_weight = 0.0 and the
            ! expressions below give exactly the value they give without the option.
            !
            ! There are no branches in this block: every branch that is added to this loop makes
            ! the compile time of the loop grow very fast.
            !
            slope_weight = 0.0
            hu_fric      = hu
            dzdx_eff     = dzdx
            !
            if (slope_driven_flow) then
               !
               ! Upwind cell: from the sign of the velocity of the previous time step, else the
               ! cell with the higher water level
               !
               upwind_is_nm = uv0(ip) > 1.0e-6 .or. (uv0(ip) >= -1.0e-6 .and. zs(nm) >= zs(nmu))
               iup          = merge(nm, nmu, upwind_is_nm)
               idn          = merge(nmu, nm, upwind_is_nm)
               !
               ! Bed slope of the upwind cell along the face normal (bed_slope, sign convention of
               ! dzdx) and the bed drop per unit length from the upwind cell towards the face
               ! (bed_drop, positive when the bed falls towards the face)
               !
               bed_slope    = merge(subgrid_z_dzbdm(iup), subgrid_z_dzbdn(iup), idir == 0)
               bed_drop     = merge(- bed_slope, bed_slope, upwind_is_nm)
               !
               ! The depth over the wet part of the upwind cell has a floor, also when
               ! slope_driven_hmin = 0.0, so that the ratio stays finite for an empty cell
               !
               hwet_up      = max(z_hwet(iup), slope_driven_hmin, 1.0e-6)
               tol_edge     = max(5.0 * slope_driven_hmin, 0.25 * hwet_up)
               !
               ! slope_weight = r**2 / (r**2 + slope_driven_ratio0**2), with r the bed drop over the
               ! face stencil (bed_drop / dxuvinv) relative to hwet_up. Written with one division:
               ! numerator and denominator are both multiplied by (hwet_up * dxuvinv)**2, so that
               ! bed_drop_ref is the bed drop per unit length at which the weight is 0.5. The bed
               ! drop is set to 0.0 at a face that is not slope-driven.
               !
               bed_drop     = merge(bed_drop, 0.0, &
                                    zmin - subgrid_z_zmin(iup) <= tol_edge .and. zs(idn) < zmin .and. bed_drop > 1.0e-6)
               bed_drop_ref = slope_driven_ratio0 * hwet_up * dxuvinv
               slope_weight = bed_drop**2 / max(bed_drop**2 + bed_drop_ref**2, tiny(slope_weight))
               !
               ! Flux over the blended depth hu, friction over the blended depth hu_fric
               !
               hmean_up     = z_hmean(iup)
               hu_fric      = (1.0 - slope_weight) * hu + slope_weight * max(hmean_up, slope_driven_hmin)
               hu           = (1.0 - slope_weight) * hu + slope_weight * hmean_up
               gnavg2       = (1.0 - slope_weight) * gnavg2 + slope_weight * subgrid_uv_navg_w(ip)
               !
               ! The water downstream is below the face and cannot push back: at a slope-driven
               ! face the driving gradient is at least the bed slope. This lower bound comes in
               ! with slope_weight, like the blends above, so that a face with a small weight is
               ! not given the full bed slope. The water level gradient already points down the
               ! slope here, because the downstream level is below the bed at the face and the
               ! level of the upwind cell is above it.
               !
               dzdx_eff     = sign(abs(dzdx) + slope_weight * max(abs(bed_slope) - abs(dzdx), 0.0), dzdx)
               !
            endif
            !
            frc = - g * hu * dzdx_eff
            !
            ! Advection term
            !
            if (advection) then
               !
               ! Turn off advection next to open boundaries
               !
               if (mask_adv(ip) == 1) then
                  ! 
                  dqxudx = 0.0  
                  dqyudy = 0.0  
                  !
                  if (advection_scheme == 0) then
                     !
                     ! Original (not very good, but reasonably robust)
                     !
                     ! Upwind side from the sign of the flux (selections with merge, no branches)
                     !
                     dqxudx = merge((qx_nm*uu_nm - qx_nmd*uu_nmd) * dxuvinv, &
                                    merge((qx_nmu*uu_nmu - qx_nm*uu_nm) * dxuvinv, 0.0, qx_nm < -1.0e-6), qx_nm > 1.0e-6)
                     !
                     qy = qy_ndm + qy_ndmu + qy_nm + qy_nmu
                     !
                     dqyudy = merge(( qy_ndm + qy_ndmu ) * (uu_nm - uu_ndm) * dyuvinv / 2, &
                                    merge((qy_nm + qy_nmu) * (uu_num - uu_nm) * dyuvinv / 2, 0.0, qy < -1.0e-6), qy > 1.0e-6)
                     !
                  elseif (advection_scheme == 1) then
                     !
                     ! 1st order upwind (upw1)
                     !
                     ! d qu u / dx = qu du / dx + u d qu / dx
                     ! d qv u / dy = qv du / dy + u d qv / dy
                     !
                     ! Weights of the four partner faces (advection_bank_correction, off by default). A dry partner
                     ! face has u = 0, so the velocity differences below treat every staircase step of a bank as a
                     ! real 90 degree corner and slow the face down. Each difference is therefore scaled with the
                     ! larger of the depth ratio and the flux ratio between partner and face (at most 1):
                     ! wt = min(1, max(hu_k / hu, |q_k| / |q|)) with the partner depth hu_k = q_k / u_k,
                     ! written as |q_k| / q_ref with q_ref = min(|u_k| * hu, |q|). Only the terms with du/dx
                     ! and du/dy are weighted. The terms with dqu/dx and dqv/dy add up to u times the flux
                     ! divergence of the upwind cell, which is zero in steady flow.
                     !
                     wt_nmd = 1.0
                     wt_nmu = 1.0
                     wt_ndm = 1.0
                     wt_num = 1.0
                     !
                     if (advection_bank_correction) then
                        !
                        q_abs = max(abs(qx_nm), 1.0e-9)
                        !
                        ! wt = 0.0 for a dry partner, q_k / q_ref below the reference flux, else 1.0
                        ! (max(q_ref, tiny) only keeps the division defined where it is not used)
                        !
                        q_k    = abs(qx_nmd)
                        q_ref  = min(abs(uu_nmd) * hu, q_abs)
                        wt_nmd = merge(0.0, merge(q_k / max(q_ref, tiny(q_ref)), 1.0, q_k < q_ref), q_k <= 0.0)
                        !
                        q_k    = abs(qx_nmu)
                        q_ref  = min(abs(uu_nmu) * hu, q_abs)
                        wt_nmu = merge(0.0, merge(q_k / max(q_ref, tiny(q_ref)), 1.0, q_k < q_ref), q_k <= 0.0)
                        !
                        q_k    = abs(q0(uv_index_u_ndm(ip)))
                        q_ref  = min(abs(uu_ndm) * hu, q_abs)
                        wt_ndm = merge(0.0, merge(q_k / max(q_ref, tiny(q_ref)), 1.0, q_k < q_ref), q_k <= 0.0)
                        !
                        q_k    = abs(q0(uv_index_u_num(ip)))
                        q_ref  = min(abs(uu_num) * hu, q_abs)
                        wt_num = merge(0.0, merge(q_k / max(q_ref, tiny(q_ref)), 1.0, q_k < q_ref), q_k <= 0.0)
                        !
                     endif
                     !
                     ! d qu u / dx
                     !
                     qd = (qx_nmd + qx_nm) / 2
                     qu = (qx_nm + qx_nmu) / 2
                     !
                     ! Each term only counts for the upwind side (selections with merge, no branches)
                     !
                     ud = (uu_nmd + uu_nm) / 2
                     uu = (uu_nm + uu_nmu) / 2
                     !
                     dqxudx = merge(( qd * wt_nmd * (uu_nm - uu_nmd) + ud * (qx_nm - qx_nmd) ) * dxuvinv, 0.0, qd > 1.0e-6)
                     dqxudx = dqxudx + &
                              merge(( qu * wt_nmu * (uu_nmu - uu_nm) + uu * (qx_nmu - qx_nm) ) * dxuvinv, 0.0, qu < -1.0e-6)
                     !
                     ! d qv u / dy
                     !
                     ! qv d u / d y
                     !
                     qu = (qy_nm + qy_nmu) / 2
                     qd = (qy_ndm + qy_ndmu) / 2
                     !
                     dqyudy = merge(qd * wt_ndm * (uu_nm - uu_ndm) * dyuvinv, 0.0, qd > 1.0e-6)
                     dqyudy = dqyudy + merge(qu * wt_num * (uu_num - uu_nm) * dyuvinv, 0.0, qu < -1.0e-6)
                     !
                     ! u d qv / dy
                     !
                     dqyudy = dqyudy + merge(ud * ( qy_nm - qy_ndm ) * dyuvinv, 0.0, ud > 1.0e-6)
                     dqyudy = dqyudy + merge(uu * ( qy_nmu - qy_ndmu ) * dyuvinv, 0.0, uu < -1.0e-6)
                     !
                  endif
                  !
                  adv = - phi * (dqxudx + dqyudy)
                  !
                  ! Limit advection term such that horizontal acceleration due to advection does not exceed
                  ! advlim (default 1.0 m/s2; a value like 9999.9 is so high that the limiter has no effect)
                  !
                  adv = min(max(adv, - advlim * hu), advlim * hu) 
                  !
                  ! No inertia in the slope-driven (kinematic) limit
                  !
                  adv = (1.0 - slope_weight) * adv
                  !
                  frc = frc + adv
                  !
               endif
               !   
            endif   
            !
            ! Viscosity term
            !
            if (viscosity) then
               !
               if (itype == 0) then
                  ! 
                  frc = frc + nuvisc(iref) * hu * ( (uu_nmu - 2*uu_nm + uu_nmd ) * dxuv2inv + (uu_num - 2*uu_nm + uu_ndm ) * dyuv2inv )
                  !
               else
                  !
                  ! Increase viscosity to prevent instabilities on refinement (related to advection?)
                  !
                  frc = frc + nuviscfac * nuvisc(iref) * hu * ( (uu_nmu - 2*uu_nm + uu_nmd ) * dxuv2inv + (uu_num - 2*uu_nm + uu_ndm ) * dyuv2inv )
                  !
               endif               
               !
            endif
            !
            ! Coriolis term
            !
            if (coriolis) then
               !
               ! Plus for a u point, minus for a v point
               !
               frc = frc + merge(fcoriouv, - fcoriouv, idir == 0) * hu * vu
               !
            endif            
            !
            ! Wind forcing
            !
            if (wind) then
               !
               ! Wind stress along the uv point. The wind drag is reduced at water depths < 0.25 m
               ! (phi * tauw * hwet * 4, which is tauw * hu * 4).
               !
               tauw = merge(tauwu(nm), tauwv(nm), idir == 0)
               frc  = frc + merge(phi * tauw, tauw * hu * 4, hwet > 0.25)
               !
            endif            
            !
            ! Atmospheric pressure
            !
            if (patmos) then
               !
               frc = frc + hu * (patm(nm) - patm(nmu)) * dxuvinv / rhow
               !
            endif
            !
            ! Wave forcing
            !
            if (snapwave) then
               !
               ! Limited wave forces in shallow water 
               !
               ! facmax = 0.25*sqrt(g)*rhow*gammax**2
               ! fmax = facmax*hu*sqrt(hu)/tp/rhow (we already divided by rhow in sfincs_snapwave)
               !
               ! old: fwmax = 0.8 * hwet * sqrt(hwet) / 15
               ! fix for lab cases: fwmax = 999
               !
               fwmax = fwmaxfac * hwet * sqrt(hwet)     
               ! Note, fwmaxfac is determined in sfincs_snapwave every 'update_wave_field' call
               !
               frc = frc + phi * sign(min(abs(fwuv(ip)), fwmax), fwuv(ip))               
               !
            endif
            !
            ! hu**(1/3) for the Manning friction (of the friction depth hu_fric, which is hu except at
            ! a slope-driven face). hu13 gives hu**(7/3) and, in the newly-wet estimate, hu**(5/3).
            !
            if (cbrt_fast) then
               !
               ! Fast cube root (cbrt = fast): an integer bit-hack seed (magic constant
               ! 709921077) refined by one Newton iteration (y <- y - (y^3 - hu) / (3 y^2)).
               ! At most 0.13 % off over the depth range, always slightly too high
               ! (overestimates hu**(1/3)), no pow, no table. max(hu, tiny(hu)) avoids a NaN
               ! seed for negative hu (including -0.0).
               !
               i_cbrt = transfer(max(hu_fric, tiny(hu_fric)), i_cbrt)
               i_cbrt = i_cbrt / 3 + 709921077
               hu13   = transfer(i_cbrt, hu13)
               hu13   = hu13 - (hu13 * hu13 * hu13 - hu_fric) / (3.0 * hu13 * hu13)
               !
            else
               !
               ! Exact cube root (cbrt = exact, default)
               !
               hu13 = hu_fric**(1.0 / 3.0)
               !
            endif
            !
            ! Compute flux qfr used for friction term
            !
            if (kfuv(ip) == 0) then
               !
               ! This uv point just became wet, so estimate equilibrium flux
               ! with the gradient, the flux depth and the friction depth that the friction term below
               ! uses (hu * hu13 * hu13 is hu**(5/3), and hu * hu_fric**(2/3) at a slope-driven face).
               ! With another depth here the first flux of a newly wet face is too large, and a thin
               ! sheet then empties its cell in one time step and the face falls dry again.
               !
               qfr = sqrt(abs(dzdx_eff) / (max(gnavg2, 1.0e-5) / 10)) * hu * hu13 * hu13
               !
            else   
               !
               if (friction2d) then
                  !
                  ! Computed friction term with both qx and qy
                  !
                  qfr = sqrt(qx_nm**2 + (hu * vu)**2)
                  !
               else
                  !
                  ! Computed friction term with only qx (original Bates et al. (2010))
                  !
                  qfr = abs(qx_nm) ! flux to be used in the friction term
                  !
               endif
               !
            endif
            !
            ! Apply some smoothing if theta < 1.0 (not recommended anymore!)
            !
            qsm = qx_nm
            !
            if (thetasmoothing) then
               ! 
               ! Apply theta smoothing 
               ! 
               if ( kcuv(uv_index_u_nmd(ip))==1 .and. kcuv(uv_index_u_nmu(ip))==1 ) then 
                  !
                  ! But only at regular points
                  ! 
                  if (abs(qx_nmd) > 1.0e-6 .and. abs(qx_nmu) > 1.0e-6) then
                     ! if (kfu(uv_index_u_nmd(ip))==1 .and. kfu(uv_index_u_nmu(ip))==1) then
                     !
                     ! And if both uv neighbors are active
                     ! 
                     qsm = theta*qx_nm + 0.5 * (1.0 - theta) * (qx_nmu + qx_nmd)
                     ! 
                  endif
                  ! 
               endif
               !
            endif            
            !
            ! Compute new flux for this uv point (Bates et al., 2010)
            ! 
            ! At a slope-driven face it is the velocity of the previous time step that is carried
            ! over, not the flux: the flux then follows the depth of the upwind cell at once.
            ! With the flux carried over, a face that drains its upwind cell keeps the flux of the
            ! deeper cell for one more time step and the flux alternates between two values.
            !
            q_vel = uv0(ip) * hu
            qsm   = qsm + slope_weight * (q_vel - qsm)
            qfr   = qfr + slope_weight * merge(abs(q_vel) - abs(qx_nm), 0.0, kfuv(ip) == 1)
            !
            hu73 = hu * hu_fric * hu13   ! hu**(7/3); hu * hu_fric**(4/3) at a slope-driven face
            !
            q(ip) = (qsm + frc * dt) / (1.0 + gnavg2 * dt * qfr / hu73)
            !
            if (subgrid .and. wiggle_suppression) then
               !
               if (wiggle_detect) then
                  !
                  ! Original limiter (wiggle_detect = 1, default). If the acceleration of water level in cell nm is large and positive
                  ! and in nmu large and negative, or vice versa, apply limiter to the flux.
                  !
                  mdrv = abs(zsderv(nm) - zsderv(nmu)) - wiggle_threshold
                  !
                  if (mdrv > 0.0) then
                     !
                     ! The limiter fades out at slope-driven faces
                     !
                     q_lim = q(ip) * wiggle_threshold / (wiggle_factor * mdrv + wiggle_threshold)
                     q(ip) = q_lim + slope_weight * (q(ip) - q_lim)
                     !
                  endif
                  !
               else
                  !
                  ! Wiggle suppression for cells in which only a few subgrid pixels are wet (large dzs/dV).
                  ! There the local gravity-wave speed is sqrt(g * hu / phiz) with phiz the wet-area
                  ! fraction of the cell, which exceeds the speed sqrt(g * hu) the time step was set for.
                  ! Under-relax the flux increment with fac = phiz / alfa**2 (floored at wiggle_facmin).
                  ! A flux that does not change (q = qsm) is not affected, 2*dt modes are damped. Fully wet cells give fac = 1.
                  !
                  phiz = min(z_wetfrac(nm), z_wetfrac(nmu))
                  !
                  fac  = min(max(phiz / alfa**2, wiggle_facmin), 1.0)
                  !
                  ! The relaxation fades out at slope-driven faces
                  !
                  fac = fac + slope_weight * (1.0 - fac)
                  !
                  if (fac < 1.0) then
                     !
                     q(ip) = qsm + fac * (q(ip) - qsm)
                     !
                  endif
                  !
               endif
               !
            endif
            !
            ! Making sure that no water can flow out of a cell when its water depth is negative
            !            
            if (subgrid) then
               !
               if (z_volume(nm) < 0.0) then
                  q(ip) = min(q(ip), 0.0)
               endif
               !
               if (z_volume(nmu) < 0.0) then
                  q(ip) = max(q(ip), 0.0)
               endif
               !
            else
               !
               if (zs(nm) < zb(nm)) then
                  q(ip) = min(q(ip), 0.0)
               endif
               !
               if (zs(nmu) < zb(nmu)) then
                  q(ip) = max(q(ip), 0.0)
               endif
               !
            endif
            !
            ! Apply flux limiter (default 10 m/s)
            !
            q(ip) = min(max(q(ip), - hu * uvlim), hu * uvlim)
            !
            ! Compute wet-averaged velocity. hu can become extremely small in subgrid mode,
            ! so use huvmin to prevent unrealistically high velocities.
            !
            uv(ip) = q(ip) / max(hu, huvmin)
            !
            kfuv(ip) = 1
            !
            ! Determine minimum time step (alpha is added later on in sfincs_lib.f90) of all uv points
            ! Use maximum of sqrt(gh) and current velocity
            !
            min_dt_ip = 1.0 / ( max(sqrt(g * hu), abs(uv(ip)) ) * dxuvinv)
            !
            min_dt = min(min_dt, min_dt_ip)
            !
            ! Compute timestep per grid cell
            !
            if (timestep_analysis) then
                !
                timestep_analysis_required_timestep(ip) = min_dt_ip
                !
            endif
            !
         else
            !
            q(ip)  = 0.0
            uv(ip) = 0.0
            kfuv(ip) = 0
            !
         endif
         !
      else
         !
         ! Not computed here (open boundary, structure, wave maker or inactive point): keep the
         ! value of the previous time step
         !
         q(ip)  = q0(ip)
         uv(ip) = uv0(ip)
         !
      endif
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   ! Diagnostic of the slope-driven flow option (map output wface), commented out for now. It needs the regime
   ! weight and the upwind cell of every uv point (w_uv, iup_uv), which are no longer stored.
   !
   ! if (store_slope_regime) then
   !
   !    ! Diagnostic z_wface (map output only, store_slope_regime): face regime weight used above,
   !    ! flux-weighted over the outflow faces of each cell, i.e. the faces for which the cell is the
   !    ! upwind cell (combined quadtree uv points via their two sub-faces). A cell without outflow
   !    ! faces gets 0. Cell-parallel, no atomics.
   !
   !    !$omp parallel &
   !    !$omp private ( nm,iside,iface,jface,icuv,wq_sum,q_sum )
   !    !$omp do schedule ( dynamic, 256 )
   !    !$acc parallel present( z_wface, w_uv, iup_uv, q, z_index_uv_md, z_index_uv_mu, z_index_uv_nd, z_index_uv_nu, &
   !    !$acc                   cuv_index_uv1, cuv_index_uv2 )
   !    !$acc loop gang vector
   !    do nm = 1, np
   !
   !       wq_sum = 0.0
   !       q_sum  = 0.0
   !
   !       do iside = 1, 4
   !
   !          if (iside == 1) then
   !             iface = z_index_uv_md(nm)
   !          elseif (iside == 2) then
   !             iface = z_index_uv_mu(nm)
   !          elseif (iside == 3) then
   !             iface = z_index_uv_nd(nm)
   !          else
   !             iface = z_index_uv_nu(nm)
   !          endif
   !
   !          if (iface <= npuv) then
   !
   !             if (iup_uv(iface) == nm) then
   !                wq_sum = wq_sum + w_uv(iface) * abs(q(iface))
   !                q_sum  = q_sum + abs(q(iface))
   !             endif
   !
   !          elseif (iface <= npuv + ncuv) then
   !
   !             icuv  = iface - npuv
   !             jface = cuv_index_uv1(icuv)
   !
   !             if (jface <= npuv .and. iup_uv(min(jface, npuv)) == nm) then
   !                wq_sum = wq_sum + w_uv(jface) * abs(q(jface))
   !                q_sum  = q_sum + abs(q(jface))
   !             endif
   !
   !             jface = cuv_index_uv2(icuv)
   !
   !             if (jface <= npuv .and. iup_uv(min(jface, npuv)) == nm) then
   !                wq_sum = wq_sum + w_uv(jface) * abs(q(jface))
   !                q_sum  = q_sum + abs(q(jface))
   !             endif
   !
   !          endif
   !
   !       enddo
   !
   !       z_wface(nm) = wq_sum / max(q_sum, 1.0e-12)
   !
   !    enddo
   !    !$omp end do
   !    !$omp end parallel
   !    !$acc end parallel
   !
   ! endif
   !
   if (ncuv > 0) then
      !
      ! Loop through combined uv points and determine average uv and q
      ! The combined q and uv values are used in the continuity equation and in the netcdf output
      !
      !$omp parallel &
      !$omp private ( icuv )
      !$omp do
      !$acc parallel, present( q, uv, cuv_index_uv, cuv_index_uv1, cuv_index_uv2  )
      !$acc loop gang vector
      do icuv = 1, ncuv
         !
         ! Average of the two uv points
         !
         q(cuv_index_uv(icuv))  = (q(cuv_index_uv1(icuv)) + q(cuv_index_uv2(icuv))) / 2
         uv(cuv_index_uv(icuv)) = (uv(cuv_index_uv1(icuv)) + uv(cuv_index_uv2(icuv))) / 2
         !
      enddo
      !$acc end parallel
      !$omp end do
      !$omp end parallel
      !
   endif
   !
   call timer_stop('momentum')
   !
   end subroutine
   !
end module
