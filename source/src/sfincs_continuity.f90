module sfincs_continuity
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Water-level / volume update stage of the SFINCS time step. Runs after
   ! sfincs_momentum has produced the face fluxes q on each cell edge and
   ! is responsible for closing the volume balance on every active cell.
   !
   ! See the breakdown at the top of update_continuity for exactly
   ! which terms are accumulated into qsrc, which operate on qinfmap, and
   ! which come from the hydrodynamic fluxes q already computed upstream.
   !
   ! Data flow per step:
   !   input  : q(nuv), qext(np) (optional BMI), river/structure state,
   !            qinfmap, storage_volume (subgrid), zs/z_volume at t
   !   output : zs (all paths) and z_volume (subgrid path) advanced to
   !            t+dt; optional zsmax, vmax, qmax, twet accumulators
   !
   ! Subroutines:
   !
   !   update_continuity(t, dt)
   !     Main per-timestep entry. Orchestrates river discharges, drainage
   !     structures, optional BMI qext, infiltration, and dispatches the
   !     water-level update. Called from sfincs_lib (main time-stepping
   !     loop).
   !
   !   compute_water_levels_regular(dt, t)
   !     Non-subgrid (bathtub / simple bathy) water-level update. Called
   !     from update_continuity.
   !
   !   compute_water_levels_subgrid(dt, t)
   !     Subgrid-tables water-level update with storage-volume
   !     bookkeeping. Called from update_continuity.
   !
   !   compute_store_variables(dt)
   !     Update optional per-cell vmax / qmax / twet diagnostics. Called
   !     from update_continuity only when any of store_maximum_velocity,
   !     store_maximum_flux or store_twet is enabled.
   !
   !   compute_zs_variance(dt)
   !     Running variance of zs around its filtered level, for the Hm0
   !     output (storehm0zs). Called from update_continuity.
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
contains
   !
   !-----------------------------------------------------------------------------------------------------!
   !
   subroutine update_continuity(t, dt)
      !
      ! Unified continuity update: orchestrates all water balance terms
      ! for one time step. Advances zs (and z_volume on the subgrid path),
      ! and optionally updates the store_* running maxima.
      !
      ! Input:
      !   t  : current model time [s since tref]
      !   dt : time step [s]
      !
      ! Called from: sfincs_lib (main time-stepping loop).
      !
      ! Sources and sinks (all accumulated into qsrc, in m3/s):
      !    1. Precipitation (+)                    => update_meteo_forcing (prcp * cell area),
      !                                              already done before entering this routine
      !    2. River discharges (+/-)               => update_discharges (adds to qsrc)
      !    3. Drainage structures (+/-)            => update_src_structures (adds to qsrc)
      !    4. Infiltration rate field qinfmap (-)  => update_infiltration_map (-qinfmap * cell area,
      !                                              flavors: con, c2d, cna, cnb, gai, hor, bkt, r2d)
      !    5. Urban drainage (+/-)                 => update_urban_drainage
      !    6. External source/sink qext (+/-)      => added to qsrc here (BMI coupling)
      !
      ! qsrc itself is cleared at the end of compute_water_levels_{regular,
      ! subgrid} (per active cell), so steps 1-6 above start from zero every
      ! step without an explicit reset here.
      !
      ! Hydrodynamic fluxes q                      => computed in sfincs_momentum
      !
      ! compute_water_levels_{regular,subgrid} then updates zs/z_volume using:
      !    - qsrc * dt                             => all sources/sinks above
      !    - div(q) * dt                           => horizontal flux divergence
      !    - storage volume                        => absorbs excess volume (subgrid only)
      !
      use sfincs_data
      use sfincs_infiltration
      use sfincs_discharges
      use sfincs_src_structures
      use sfincs_urban_drainage
      use sfincs_timers
      !
      implicit none
      !
      real*8           :: t
      real*4           :: dt
      !
      integer          :: nm
      !
      ! Source terms 2-5 each have their own timer (only registered when the
      ! feature is active), so they are not counted under 'continuity'.
      !
      ! 1. Precipitation was already accumulated into qsrc by
      !    update_meteo_forcing (called from sfincs_lib before this routine).
      !
      ! 2. River discharges => update_discharges (adds to qsrc)
      !
      if (nr_discharge_points > 0) then
         !
         call timer_start('discharges')
         call update_discharges(t, dt)
         call timer_stop('discharges')
         !
      endif
      !
      ! 3. Drainage structures (pumps/gates/culverts/...) => update_src_structures (adds to qsrc)
      !
      if (nr_src_structures > 0) then
         !
         call timer_start('drainage structures')
         call update_src_structures(t, dt)
         call timer_stop('drainage structures')
         !
      endif
      !
      ! 4. Compute infiltration rates; update_infiltration_map also subtracts
      !    qinfmap * cell_area from qsrc.
      !
      if (infiltration) then
         !
         call timer_start('infiltration')
         call update_infiltration_map(dt)
         call timer_stop('infiltration')
         !
      endif
      !
      ! 5. Urban drainage => update_urban_drainage (adds to qsrc)
      !
      if (urban_drainage) then
         !
         call timer_start('urban drainage')
         call update_urban_drainage(t, dt)
         call timer_stop('urban drainage')
         !
      endif
      !
      call timer_start('continuity')
      !
      ! 6. External source/sink (+/-) => add qext to qsrc (set via BMI coupling)
      !
      if (use_qext) then
         !
         !$acc parallel loop present( qsrc, qext )
         !$omp parallel do private( nm ) schedule( static )
         do nm = 1, np
            !
            qsrc(nm) = qsrc(nm) + qext(nm)
            !
         enddo
         !$omp end parallel do
         !
      endif
      !
      ! Update water levels: applies qsrc * dt and flux divergence to zs/z_volume
      !
      if (subgrid) then
         !
         call compute_water_levels_subgrid(dt, t)
         !
      else
         !
         call compute_water_levels_regular(dt, t)
         !
      endif
      !
      ! Put non-default store options in a separate subroutine (all but zsmax) to save computation time when not used (both regular and subgrid):
      !
      if ((store_maximum_velocity .eqv. .true.) .or. (store_maximum_flux .eqv. .true.) .or. (store_twet .eqv. .true.)) then
         !
         call compute_store_variables(dt)
         !
      endif
      !
      call timer_stop('continuity')
      !
      ! Running water-level variance for the Hm0 output (own timer, only registered when active).
      ! To save computation time, it is only updated once at least hm0zs_update_interval has
      ! passed since the last update (every time step when dt is larger than that).
      !
      if (store_hm0_zs) then
         !
         zs_variance_dt = zs_variance_dt + dt
         !
         if (zs_variance_dt >= hm0zs_update_interval) then
            !
            call timer_start('zs variance')
            call compute_zs_variance(zs_variance_dt)
            call timer_stop('zs variance')
            !
            zs_variance_dt = 0.0
            !
         endif
         !
      endif
      !
   end subroutine
   !
   !-----------------------------------------------------------------------------------------------------!
   !
   subroutine compute_water_levels_regular(dt, t)
      !
      ! Advance zs(np) by dt on the non-subgrid (bathtub / simple bathy)
      ! path. Applies cell-wise qsrc contributions and the horizontal
      ! flux divergence, handles the optional wavemaker cells (kcs == 4),
      ! updates the filtered water level zsm (wave makers), and accumulates
      ! zsmax / t_zsmax when requested.
      !
      ! Input:
      !   dt : time step [s]
      !   t  : current model time [s since tref]
      !
      ! Called from: update_continuity (when subgrid is false).
      !
      use sfincs_data
      !
      implicit none
      !
      real*4           :: dt
      real*8           :: t
      !
      integer          :: nm
      !
      integer          :: iwm
      !
      integer          :: nmu
      integer          :: nmd
      integer          :: num
      integer          :: ndm
      !
      real*4           :: qnmu
      real*4           :: qnmd
      real*4           :: qnum
      real*4           :: qndm
      real*4           :: factime
      !
      if (wavemaker) then ! need to compute filtered water levels zsm for wave makers
         !
         if (wavemaker_filter_time > 0.0) then
            !
            factime = min(dt / wavemaker_filter_time, 1.0)
            !
         else
            !
            ! No filtering, zsm follows zs
            !
            factime = 1.0
            !
         endif
         !
      endif
      !
      !$acc parallel present( kcs, zs, zb, q, qext, zsmax, t_zsmax, zsm, maxzsm, &
      !$acc                   z_flags_iref, uv_flags_iref, &
      !$acc                   z_index_uv_md, z_index_uv_nd, z_index_uv_mu, z_index_uv_nu, &
      !$acc                   dxm, dxrm, dyrm, dxminv, dxrinv, dyrinv, cell_area_m2, cell_area,  &
      !$acc                   qsrc, &
      !$acc                   z_index_wavemaker, wavemaker_uvmean, wavemaker_nmd, wavemaker_nmu, wavemaker_ndm, wavemaker_num )
      !
      !$omp parallel &
      !$omp private ( nm, nmd, nmu, ndm, num, qnmd, qnmu, qndm, qnum, iwm )
      !$omp do schedule ( dynamic, 256 )
      !$acc loop gang vector
      do nm = 1, np
         !
         if (kcs(nm) == 1) then ! Regular point
            !
            ! Apply cell-wise discharges qsrc (rivers, drainage structures, qext)
            !
            if (qsrc(nm) /= 0.0) then
               !
               if (crsgeo) then
                  zs(nm) = max(zs(nm) + qsrc(nm) * dt / cell_area_m2(nm), zb(nm))
               else
                  zs(nm) = max(zs(nm) + qsrc(nm) * dt / cell_area(z_flags_iref(nm)), zb(nm))
               endif
               !
            endif
            !
            nmd = z_index_uv_md(nm)
            nmu = z_index_uv_mu(nm)
            ndm = z_index_uv_nd(nm)
            num = z_index_uv_nu(nm)
            !
            if (crsgeo) then
               !
               ! Use cell width dxm (which varies with latitude)
               !
               zs(nm)   = zs(nm) + ( (q(nmd) - q(nmu)) / dxm(nm) + (q(ndm) - q(num)) * dyrinv(z_flags_iref(nm)) ) * dt
               !
               ! Should really be:
               !
               ! zs(nm)   = zs(nm) + ( (q(nmd) - q(nmu)) / dxm(nm) + (q(ndm) * f - q(num) / f) * dyrinv(z_flags_iref(nm)) ) * dt
               !
               ! Where f if a correction factor for the ratio between cell width at cell centre and cell bottom:
               !
               ! f = cos(y - 0.5*dy) / cos(y) (this holds both in northern and southern hemisphere)
               !
            else
               !
               zs(nm)   = zs(nm) + ( (q(nmd) - q(nmu)) * dxrinv(z_flags_iref(nm)) + (q(ndm) - q(num)) * dyrinv(z_flags_iref(nm)) ) * dt
               !
            endif
            !
         endif
         !
         if (wavemaker) then
            !
            if (kcs(nm) == 4) then
               !
               ! Wave maker point (seaward of wave maker)
               ! Here we use the mean flux at the location of the wave maker
               !
               iwm = z_index_wavemaker(nm)
               !
               if (wavemaker_nmd(iwm) > 0) then
                  !
                  ! Wave paddle on the left
                  !
                  qnmd = wavemaker_uvmean(wavemaker_nmd(iwm))
                  !
               else
                  !
                  qnmd = q(z_index_uv_md(nm))
                  !
               endif
               !
               if (wavemaker_nmu(iwm) > 0) then
                  !
                  ! Wave paddle on the right
                  !
                  qnmu = wavemaker_uvmean(wavemaker_nmu(iwm))
                  !
               else
                  !
                  qnmu = q(z_index_uv_mu(nm))
                  !
               endif
               !
               if (wavemaker_ndm(iwm) > 0) then
                  !
                  ! Wave paddle below
                  !
                  qndm = wavemaker_uvmean(wavemaker_ndm(iwm))
                  !
               else
                  !
                  qndm = q(z_index_uv_nd(nm))
                  !
               endif
               !
               if (wavemaker_num(iwm) > 0) then
                  !
                  ! Wave paddle above
                  !
                  qnum = wavemaker_uvmean(wavemaker_num(iwm))
                  !
               else
                  !
                  qnum = q(z_index_uv_nu(nm))
                  !
               endif
               !
               zs(nm)   = zs(nm) + (((qnmd - qnmu) * dxrinv(z_flags_iref(nm)) + (qndm - qnum) * dyrinv(z_flags_iref(nm)))) * dt
               !
            endif
            !
         endif
         !
         if (wavemaker) then
            !
            ! Time-averaged water level used for SnapWave (with wave makers) using exponential filter
            !
            ! Would double exponential filtering be better?
            !
            zsm(nm) = factime * zs(nm) + (1.0 - factime) * zsm(nm)
            !
            if (store_maximum_waterlevel) then
                !
                maxzsm(nm) = max(maxzsm(nm), zsm(nm))
                !
            endif
            !
         endif
         !
         ! No continuity update but keeping track of variables
         ! zsmax used by default, therefore keep in standard continuity loop:
         !
         if (store_maximum_waterlevel) then
            !
            ! Store when the maximum water level changed
            !
            if (store_t_zsmax) then
                if (zs(nm) > zsmax(nm)) then
                    if ( (zs(nm) - zb(nm)) > huthresh) then
                       t_zsmax(nm) = t
                    endif
                endif
            endif
            !
            ! Store the maximum water level itself
            !
            zsmax(nm) = max(zsmax(nm), zs(nm))
            !
         endif
         !
         ! Reset qsrc to zero for the next time step
         !
         qsrc(nm) = 0.0
         !
      enddo
      !$omp end do
      !$omp end parallel
      !$acc end parallel
      !
   end subroutine
   !
   !-----------------------------------------------------------------------------------------------------!
   !
   subroutine compute_water_levels_subgrid(dt,t)
      !
      ! Advance z_volume(np) and zs(np) by dt on the subgrid-tables path.
      ! Accumulates the cell volume change dvol from qsrc and the
      ! horizontal flux divergence, routes excess volume through
      ! storage_volume (when use_storage_volume is set), updates
      ! z_volume, and recovers the new water level via subgrid table
      ! interpolation. Also handles wavemaker cells (kcs == 4), the
      ! filtered water level zsm (wave makers), and zsmax / t_zsmax accumulation.
      !
      ! Input:
      !   dt : time step [s]
      !   t  : current model time [s since tref]
      !
      ! Called from: update_continuity (when subgrid is true).
      !
      use sfincs_data
      !
      implicit none
      !
      real*4           :: dt
      real*8           :: t
      !
      integer          :: nm
      !
      integer          :: iwm
      !
      integer          :: nmu
      integer          :: nmd
      integer          :: num
      integer          :: ndm
      !
      real*4           :: factime
      real*4           :: dvol
      !
      real*4           :: qnmu
      real*4           :: qnmd
      real*4           :: qnum
      real*4           :: qndm
      !
      integer          :: iuv
      real*4           :: dzvol
      real*4           :: facint
      real*4           :: a
      real*4           :: dv
      real*4           :: zs00
      real*4           :: zs11
      !
      if (wavemaker) then ! need to compute filtered water levels zsm for wave makers
         !
         if (wavemaker_filter_time > 0.0) then
            !
            factime = min(dt / wavemaker_filter_time, 1.0)
            !
         else
            !
            ! No filtering, zsm follows zs
            !
            factime = 1.0
            !
         endif
         !
      endif
      !
      !$omp parallel &
      !$omp private ( dvol, nmd, nmu, ndm, num, a, iuv, facint, dzvol, iwm, &
      !$omp           qnmd, qnmu, qndm, qnum, dv, zs00, zs11 )
      !$omp do schedule ( dynamic, 256 )
      !$acc parallel present( kcs, zs, zs0, zb, z_volume, zsmax, t_zsmax, zvolmax, zsm, maxzsm, zsderv, z_wetfrac, &
      !$acc                   subgrid_z_zmin,  subgrid_z_zmax, subgrid_z_dep, subgrid_z_volmax, &
      !$acc                   q, qext, z_flags_iref, uv_flags_iref, &
      !$acc                   z_index_uv_md, z_index_uv_nd, z_index_uv_mu, z_index_uv_nu, &
      !$acc                   dxm, dxrm, dyrm, dxminv, dxrinv, dyrinv, cell_area_m2, cell_area, &
      !$acc                   z_index_wavemaker, wavemaker_uvmean, &
      !$acc                   wavemaker_nmd, wavemaker_nmu, wavemaker_ndm, wavemaker_num, storage_volume)
      !$acc loop gang vector
      do nm = 1, np
         !
         ! And now water level changes due to horizontal fluxes
         !
         dvol = 0.0
         !
         if (kcs(nm) == 1) then
            !
            ! Apply cell-wise discharges qsrc (rivers, drainage structures, qext)
            !
            if (qsrc(nm) /= 0.0) then
               !
               dvol = dvol + qsrc(nm) * dt
               !
            endif
            !
            nmd = z_index_uv_md(nm)
            nmu = z_index_uv_mu(nm)
            ndm = z_index_uv_nd(nm)
            num = z_index_uv_nu(nm)
            !
            if (crsgeo) then
               !
               ! dxm  = size of cell in x - direction (it varies for all cells)
               ! dyrm = size of cell in y - direction (it varies for all zoom levels)
               !
               dvol = dvol + ( (q(nmd) - q(nmu)) * dyrm(z_flags_iref(nm)) + (q(ndm) - q(num)) * dxm(nm) ) * dt
               !
               ! Should really be:
               !
               ! dvol = dvol + ( (q(nmd) - q(nmu)) * dyrm(z_flags_iref(nm)) + (q(ndm) * f - q(num) / f) * dxm(nm) ) * dt
               !
               ! where f if a correction factor for the ratio between cell width at cell centre and cell bottom:
               !
               ! f = cos(y - 0.5*dy) / cos(y) (this holds both in northern and southern hemisphere)
               !
               ! This assumes that we can use the same factor f for q(ndm) and q(num), i.e.:
               !
               ! cos(y - 0.5*dy) / cos(y) ~= cos(y + 0.5*dy) / cos(y) or: cos(y - 0.5*dy) ~= cos(y + 0.5*dy) which is pretty much true for dy < 1.0 degree
               !
            else
               !
               if (use_quadtree) then
                  !
                  ! dxrm = size of cell in x - direction (it varies for all zoom levels)
                  ! dyrm = size of cell in y - direction (it varies for all zoom levels)
                  !
                  dvol = dvol + ( (q(nmd) - q(nmu)) * dyrm(z_flags_iref(nm)) + (q(ndm) - q(num)) * dxrm(z_flags_iref(nm)) ) * dt
                  !
               else
                  !
                  dvol = dvol + ( (q(nmd) - q(nmu)) * dy + (q(ndm) - q(num)) * dx ) * dt
                  !
               endif
               !
            endif
         endif ! kcs==1
         !
         if (wavemaker .and. kcs(nm) == 4) then
            !
            ! Wave maker point (seaward of wave maker)
            ! Here we use the mean flux at the location of the wave maker
            !
            iwm = z_index_wavemaker(nm)
            !
            if (wavemaker_nmd(iwm) > 0) then
               !
               ! Wave paddle on the left
               !
               qnmd = wavemaker_uvmean(wavemaker_nmd(iwm))
               !
            else
               !
               qnmd = q(z_index_uv_md(nm))
               !
            endif
            !
            if (wavemaker_nmu(iwm) > 0) then
               !
               ! Wave paddle on the right
               !
               qnmu = wavemaker_uvmean(wavemaker_nmu(iwm))
               !
            else
               !
               qnmu = q(z_index_uv_mu(nm))
               !
            endif
            !
            if (wavemaker_ndm(iwm) > 0) then
               !
               ! Wave paddle below
               !
               qndm = wavemaker_uvmean(wavemaker_ndm(iwm))
               !
            else
               !
               qndm = q(z_index_uv_nd(nm))
               !
            endif
            !
            if (wavemaker_num(iwm) > 0) then
               !
               ! Wave paddle above
               !
               qnum = wavemaker_uvmean(wavemaker_num(iwm))
               !
            else
               !
               qnum = q(z_index_uv_nu(nm))
               !
            endif
            !
            if (use_quadtree) then
               !
               dvol = dvol + ( (qnmd - qnmu) * dyrm(z_flags_iref(nm)) + (qndm - qnum) * dxrm(z_flags_iref(nm)) ) * dt
               !
            else
               !
               dvol = dvol + ( (qnmd - qnmu) * dy + (qndm - qnum) * dx ) * dt
               !
            endif
            !
         endif
         !
         ! We got the volume change dvol in each active cell from fluxes
         ! Now first add precip and qext
         ! Then adjust for storage volume
         ! Then update the volume and compute new water level
         !
         if (kcs(nm) == 1 .or. kcs(nm) == 4) then
            !
            ! Obtain cell area
            !
            if (crsgeo) then
               !
               a = cell_area_m2(nm)
               !
            else
               !
               a = cell_area(z_flags_iref(nm))
               !
            endif
            !
            ! C5. Storage volume
            !
            if (use_storage_volume) then
               !
               ! If water enters the cell through a point discharge, it will NOT end up in storage volume !
               !
               if (storage_volume(nm) > 1.0e-6 .and. dvol > 0.0) then
                  !
                  ! There is still some storage left, and water is entering the cell
                  !
                  ! Compute remaining storage volume
                  !
                  dv = storage_volume(nm) - dvol
                  !
                  ! Update storage volume (it cannot become negative))
                  !
                  storage_volume(nm) = max(dv, 0.0)
                  !
                  if (dv < 0.0) then
                     !
                     ! Overshoot, so add remaining volume to z_volume
                     !
                     dvol = - dv
                     !
                  else
                     !
                     ! Everything went into storage
                     !
                     dvol = 0.0
                     !
                  endif
                  !
               endif
               !
            endif
            !
            ! Update volume
            !
            z_volume(nm) = z_volume(nm) + dvol
            !
            if (wiggle_suppression .and. wiggle_detect) then
               !
               ! Store previous water level to determine gradient (original limiter, wiggle_detect = 1)
               !
               zs00    = zs0(nm) ! previous time step
               zs11    = zs(nm)  ! current time step before updating
               zs0(nm) = zs11    ! next previous time step
               !
            endif
            !
            ! Obtain new water level from subgrid tables. With the under-relaxation method of the wiggle
            ! suppression (wiggle_detect = 0), the wet-area fraction of the cell z_wetfrac is set as well.
            ! It is used in the momentum update.
            !
            if (z_volume(nm) >= subgrid_z_volmax(nm) * 0.999) then
               !
               ! Entire cell is wet, no interpolation needed
               !
               zs(nm) = max(subgrid_z_zmax(nm), -20.0) + (z_volume(nm) - subgrid_z_volmax(nm)) / a
               !
               if (wiggle_suppression .and. .not. wiggle_detect) then
                  !
                  z_wetfrac(nm) = 1.0
                  !
               endif
               !
            elseif (z_volume(nm) <= 1.0e-6) then
               !
               ! No water in this cell. Set zs to z_zmin.
               !
               zs(nm) = max(subgrid_z_zmin(nm), -20.0)
               !
               if (wiggle_suppression .and. .not. wiggle_detect) then
                  !
                  z_wetfrac(nm) = 0.0
                  !
               endif
               !
            else
               !
               ! Interpolation from subgrid tables needed.
               !
               dzvol    = subgrid_z_volmax(nm) / (subgrid_nlevels - 1)
               iuv      = int(z_volume(nm) / dzvol) + 1
               facint   = (z_volume(nm) - (iuv - 1) * dzvol ) / dzvol
               zs(nm)   = subgrid_z_dep(iuv, nm) + (subgrid_z_dep(iuv + 1, nm) - subgrid_z_dep(iuv, nm)) * facint
               !
               if (wiggle_suppression .and. .not. wiggle_detect) then
                  !
                  ! Wet-area fraction (dV/dzs) / A from the same segment of the volume table
                  !
                  z_wetfrac(nm) = min(dzvol / (max(subgrid_z_dep(iuv + 1, nm) - subgrid_z_dep(iuv, nm), 1.0e-6) * a), 1.0)
                  !
               endif
               !
            endif
            !
            ! Effective bed for subgrid models with non-hydrostatics: zb = zs - V/A, the bed
            ! consistent with the volume that continuity conserves (the subgrid tables give no
            ! single bed level per cell). The non-hydrostatic solver takes the depth and the
            ! bed-slope term from this zb every time step, so both follow the water level.
            !
            if (zb_effective) then
               !
               zb(nm) = zs(nm) - max(z_volume(nm) / a, 0.0)
               !
            endif
            !
            if (wiggle_suppression .and. wiggle_detect) then
               !
               zsderv(nm) = zs(nm) - 2 * zs11 + zs00
               !
            endif
            !
         endif
         !
         if (wavemaker) then
            !
            ! Time-averaged water level used for SnapWave (with wave makers) using exponential filter
            !
            ! Would double exponential filtering be better?
            !
            zsm(nm) = factime * zs(nm) + (1.0 - factime) * zsm(nm)
            !
            if (store_maximum_waterlevel) then
                !
                maxzsm(nm) = max(maxzsm(nm), zsm(nm))
                !
            endif
            !
         endif
         !
         ! No continuity update but keeping track of variables
         ! zsmax used by default, therefore keep in standard continuity loop:
         !
         if (store_maximum_waterlevel) then
            !
            ! Store when the maximum water level changed
            !
            if (store_t_zsmax) then
                if (zs(nm) > zsmax(nm)) then
                    if ( (zs(nm) - subgrid_z_zmin(nm)) > huthresh) then
                       t_zsmax(nm) = t
                    endif
                endif
            endif
            !
            ! Store the maximum water level itself
            !
            zsmax(nm) = max(zsmax(nm), zs(nm))
            !
            ! Store the maximum subgrid volume (written with zsmax per dtmaxout)
            !
            if (store_zvolume_max) then
               !
               zvolmax(nm) = max(zvolmax(nm), real(z_volume(nm), 4))
               !
            endif
            !
         endif
         !
         ! Reset qsrc to zero for the next time step
         !
         qsrc(nm) = 0.0
         !
      enddo
      !$omp end do
      !$omp end parallel
      !
      !$acc end parallel
      !
   end subroutine
   !
   !-----------------------------------------------------------------------------------------------------!
   !
   subroutine compute_store_variables(dt)
      !
      ! Update the optional per-cell running diagnostics vmax, qmax and
      ! twet from the edge-centred uv / q fields at the current step.
      ! Cell-centred vmax / qmax are reconstructed as the 2D magnitude
      ! of the mean of the four surrounding edge values. twet is the
      ! cumulative time a cell has been wet above twet_threshold. Kept
      ! in a separate routine to avoid the overhead when unused.
      !
      ! Input:
      !   dt : time step [s]
      !
      ! Called from: update_continuity (only when any of
      ! store_maximum_velocity, store_maximum_flux or store_twet is
      ! enabled).
      !
      use sfincs_data
      !
      implicit none
      !
      real*4           :: dt
      !
      integer          :: nm
      !
      integer          :: nmu
      integer          :: nmd
      integer          :: num
      integer          :: ndm
      !
      real*4           :: quz
      real*4           :: qvz
      real*4           :: qz
      real*4           :: uvz
      !
      !$omp parallel &
      !$omp private ( nmd, nmu, ndm, num, quz, qvz, qz, uvz )
      !$omp do schedule ( dynamic, 256 )
      !$acc parallel present( kcs, zs, zb, subgrid_z_zmin, q, uv, vmax, qmax, twet, &
      !$acc                   z_index_uv_md, z_index_uv_nd, z_index_uv_mu, z_index_uv_nu )
      !$acc loop gang vector
      do nm = 1, np
         !
         ! And now water level changes due to horizontal fluxes
         !
         qz = 0.0
         uvz = 0.0
         !
         if (kcs(nm) == 1 .or. kcs(nm) == 4) then ! TL: kcs(nm)==4 also correct for regular?
            !
            ! Regular point with four surrounding cells of the same size
            !
            nmd = z_index_uv_md(nm)
            nmu = z_index_uv_mu(nm)
            ndm = z_index_uv_nd(nm)
            num = z_index_uv_nu(nm)
            !
            if (store_maximum_velocity) then
               quz = (uv(nmd) + uv(nmu)) / 2
               qvz = (uv(ndm) + uv(num)) / 2
               uvz = sqrt(quz**2 + qvz**2)
            endif
            !
            if (store_maximum_flux) then
               quz = (q(nmd) + q(nmu)) / 2
               qvz = (q(ndm) + q(num)) / 2
               qz = sqrt(quz**2 + qvz**2)
            endif
            !
            ! No continuity update but keeping track of variables
            ! 1. store vmax
            if (store_maximum_velocity) then
               !
               vmax(nm) = max(vmax(nm), uvz)
               !
            endif
            !
            ! 2. store qmax
            if (store_maximum_flux) then
               !
               qmax(nm) = max(qmax(nm), qz)
               !
            endif
            !
            ! 3. store Twet
            if (store_twet) then
               if (subgrid) then
                 !
                 if ( (zs(nm) - subgrid_z_zmin(nm)) > twet_threshold) then
                    twet(nm) = twet(nm) + dt
                 endif
                 !
               else
                 !
                 if ( (zs(nm) - zb(nm)) > twet_threshold) then
                    !
                    twet(nm) = twet(nm) + dt
                    !
                 endif
                 !
               endif
            endif
            !
         endif
      enddo
      !$omp end do
      !$omp end parallel
      !$acc end parallel
      !
   end subroutine
   !
   !
   subroutine compute_zs_variance(dt)
      !
      ! Update the running variance of the water level zs around its slowly
      ! varying level (storehm0zs). Hm0 = 4 * sqrt(variance) is written with
      ! the regular map and his output.
      !
      ! To save computation time, this is not done every time step, but about
      ! every hm0zs_update_interval, which must be short enough to sample the
      ! waves. Each update uses the water level at that moment.
      !
      ! All filters are exponential, with fac = dt / hm0zs_filter_time, where
      ! dt is the time since the last update:
      !
      !   m1  = m1 + fac * (zs - m1)
      !   m2  = m2 + fac * (m1 - m2)
      !   var = (1 - fac) * var + fac * (zs - (2 * m1 - m2))**2
      !
      ! Why the level is filtered twice: a single filter (like zsm) lags
      ! behind a tide that changes at a rate r by r * hm0zs_filter_time. With
      ! zs - m1, that lag would end up in the variance: 0.5 m/hour and 1800 s
      ! give a lag of 0.25 m, so an Hm0 of 1 m without any waves. m2 lags
      ! behind m1 by the same amount, so 2 * m1 - m2 has no lag for a steady
      ! rise or fall, while incident and infragravity waves are kept. zsm is
      ! not used, so that this also works without a wave maker and does not
      ! depend on wavemaker_filter_time.
      !
      ! This is Brown's double exponential filter (one time scale). The wave
      ! maker uses a different one for its mean flux (a separate trend filter
      ! and wavemaker_filter_fred), which would overshoot for water levels.
      !
      ! m1 and m2 are real*8, because the change per update can be smaller
      ! than the real*4 precision of a high water level (e.g. in rivers).
      !
      ! Cells are only updated when wet at the update (depth > huthresh, as in
      ! the map output), so dry periods in the swash zone do not count. The
      ! filters start at the first wet update. zs_variance_time is the total
      ! wet time, used to leave out the spin-up in the output (get_hm0_zs).
      !
      ! Input:
      !   dt : time since the last update [s]
      !
      ! Called from: update_continuity (only when store_hm0_zs is enabled)
      !
      use sfincs_data
      !
      implicit none
      !
      real*4           :: dt
      !
      integer          :: nm
      !
      real*4           :: fac
      real*4           :: dzs
      real*4           :: hloc
      !
      fac = min(dt / hm0zs_filter_time, 1.0)
      !
      !$acc parallel loop present( zs, zb, subgrid_z_zmin, zs_filtered1, zs_filtered2, zs_variance, zs_variance_time ) &
      !$acc private( dzs, hloc )
      !$omp parallel do private( nm, dzs, hloc ) schedule( static )
      do nm = 1, np
         !
         if (subgrid) then
            !
            hloc = zs(nm) - subgrid_z_zmin(nm)
            !
         else
            !
            hloc = zs(nm) - zb(nm)
            !
         endif
         !
         if (hloc > huthresh) then
            !
            if (zs_variance_time(nm) <= 0.0) then
               !
               ! First wet update
               !
               zs_filtered1(nm) = zs(nm)
               zs_filtered2(nm) = zs(nm)
               !
            endif
            !
            zs_filtered1(nm)     = zs_filtered1(nm) + fac * (zs(nm) - zs_filtered1(nm))
            zs_filtered2(nm)     = zs_filtered2(nm) + fac * (zs_filtered1(nm) - zs_filtered2(nm))
            dzs                  = zs(nm) - (2 * zs_filtered1(nm) - zs_filtered2(nm))
            zs_variance(nm)      = (1.0 - fac) * zs_variance(nm) + fac * dzs**2
            zs_variance_time(nm) = zs_variance_time(nm) + dt
            !
         endif
         !
      enddo
      !$omp end parallel do
      !
   end subroutine compute_zs_variance
   !
end module
