module sfincs_wave_statistics
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Statistics of the waves that SFINCS resolves itself (e.g. behind a wave
   ! maker or in a non-hydrostatic run). For now this is the significant wave
   ! height Hm0 = 4 * sqrt(variance of zs) (storehm0zs), written as hm0_zs in
   ! the map output and point_hm0_zs in the his output. The module holds its
   ! own arrays and copies them to the GPU itself.
   !
   ! Subroutines:
   !
   !   initialize_wave_statistics()
   !     Check the input, allocate and initialise the arrays, copy them to the GPU
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   update_wave_statistics(dt)
   !     Update the running water-level variance after the water levels
   !     Called from: sfincs_update (sfincs_lib)
   !
   !   compute_hm0_zs_map(hm0)
   !     Hm0 in all cells, or the fill value, for the map output
   !     Called from: ncoutput_update_map (sfincs_ncoutput)
   !
   !   compute_hm0_zs_points(nmindex, hm0, npoints)
   !     Hm0 in a list of cells, or the fill value, for the his output
   !     Called from: ncoutput_update_his (sfincs_ncoutput)
   !
   !   finalize_wave_statistics()
   !     Remove the arrays from the GPU and deallocate them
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
   !
   implicit none
   !
   ! m1 and m2 are real*8, because the change per update can be smaller than
   ! the real*4 precision of a high water level (e.g. in rivers).
   !
   real*8, dimension(:), allocatable :: zs_filtered1     ! filtered zs (m1) [m]
   real*8, dimension(:), allocatable :: zs_filtered2     ! filtered zs_filtered1 (m2) [m]
   real*4, dimension(:), allocatable :: zs_variance      ! running variance of zs around its filtered level [m2]
   real*4, dimension(:), allocatable :: zs_variance_time ! total wet time used for zs_variance [s]
   !
contains
   !
   !
   subroutine initialize_wave_statistics()
      !
      ! Check the input for storehm0zs, allocate and initialise the arrays and
      ! copy them to the GPU. storehm0zs is switched off (with a warning) when
      ! hm0zs_filter_time <= 0 or when there is no netCDF map or his output.
      ! The time from which Hm0 is written (spin-up) is reported in the log.
      !
      ! Called from: sfincs_initialize (sfincs_lib)
      !
      use sfincs_log
      !
      implicit none
      !
      if (.not. store_hm0_zs) return
      !
      if (hm0zs_filter_time <= 0.0 .or. (outputtype_map /= 'net' .and. outputtype_his /= 'net')) then
         !
         call write_log('Warning : storehm0zs requires hm0zs_filter_time > 0 and netCDF map or his output, it is switched off', 1)
         !
         store_hm0_zs = .false.
         !
         return
         !
      endif
      !
      if (t1out - t0 < 2 * hm0zs_filter_time) then
         !
         write(logstr,'(a,f0.1,a)')'Warning : storehm0zs : output ends before 2 * hm0zs_filter_time (', &
            2 * hm0zs_filter_time, ' s) after the start, so no Hm0 will be written. Use a smaller hm0zs_filter_time'
         call write_log(logstr, 1)
         !
      else
         !
         write(logstr,'(a,f0.1,a)')'Info    : storehm0zs : Hm0 is written from ', 2 * hm0zs_filter_time, &
            ' s after the start of the simulation (2 * hm0zs_filter_time), or later for cells that are not always wet'
         call write_log(logstr, 0)
         !
      endif
      !
      if (allocated(zs_filtered1)) deallocate(zs_filtered1)
      if (allocated(zs_filtered2)) deallocate(zs_filtered2)
      if (allocated(zs_variance)) deallocate(zs_variance)
      if (allocated(zs_variance_time)) deallocate(zs_variance_time)
      !
      allocate(zs_filtered1(np))
      allocate(zs_filtered2(np))
      allocate(zs_variance(np))
      allocate(zs_variance_time(np))
      !
      zs_filtered1     = 0.0
      zs_filtered2     = 0.0
      zs_variance      = 0.0
      zs_variance_time = 0.0
      !
      !$acc enter data copyin( zs_filtered1, zs_filtered2, zs_variance, zs_variance_time )
      !
   end subroutine initialize_wave_statistics
   !
   !
   subroutine update_wave_statistics(dt)
      !
      ! Update the running variance of the water level zs around its slowly
      ! varying level, every time step. Hm0 = 4 * sqrt(variance) is written
      ! with the regular map and his output.
      !
      ! All filters are exponential, with fac = dt / hm0zs_filter_time:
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
      ! Cells are only updated when wet (depth > huthresh, as in the map
      ! output), so dry periods in the swash zone do not count. The filters
      ! start at the first wet time step. zs_variance_time is the total wet
      ! time, used to leave out the spin-up in the output.
      !
      ! Input:
      !   dt : time step [s]
      !
      ! Called from: sfincs_update (sfincs_lib), only when store_hm0_zs is enabled
      !
      implicit none
      !
      real*4, intent(in) :: dt
      !
      integer            :: nm
      !
      real*4             :: fac
      real*4             :: dzs
      real*4             :: hloc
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
               ! First wet time step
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
   end subroutine update_wave_statistics
   !
   !
   subroutine compute_hm0_zs_map(hm0)
      !
      ! Hm0 = 4 * sqrt(running variance of zs) in all cells, for the map
      ! output. The fill value is given for inactive cells, for cells that are
      ! dry now (like zs in the map output), and during the spin-up of the
      ! filters: until the cell has been wet for 2 * hm0zs_filter_time. On the
      ! GPU, Hm0 is computed on the device, so that only hm0 is copied to the
      ! host instead of the variance arrays.
      !
      ! Output:
      !   hm0 : Hm0 wave height per cell [m], or FILL_VALUE
      !
      ! Called from: ncoutput_update_map (sfincs_ncoutput)
      !
      use sfincs_ncoutput_helpers, only: FILL_VALUE
      !
      implicit none
      !
      real*4, dimension(np), intent(out) :: hm0
      !
      integer                            :: nm
      !
      real*4                             :: hloc
      real*4                             :: tspinup
      !
      tspinup = 2 * hm0zs_filter_time
      !
      !$acc parallel loop present( kcs, zs, zb, subgrid_z_zmin, zs_variance, zs_variance_time ) copyout( hm0 ) &
      !$acc private( hloc )
      !$omp parallel do private( nm, hloc ) schedule( static )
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
         if (kcs(nm) > 0 .and. hloc > huthresh .and. zs_variance_time(nm) >= tspinup) then
            !
            hm0(nm) = 4 * sqrt(zs_variance(nm))
            !
         else
            !
            hm0(nm) = FILL_VALUE
            !
         endif
         !
      enddo
      !$omp end parallel do
      !
   end subroutine compute_hm0_zs_map
   !
   !
   subroutine compute_hm0_zs_points(nmindex, hm0, npoints)
      !
      ! Hm0 = 4 * sqrt(running variance of zs) in a list of cells, for the his
      ! output, with the same fill values as compute_hm0_zs_map (and for points
      ! outside the model, nmindex = 0). On the GPU, only the cell indices are
      ! copied to the device and Hm0 back to the host, not the full variance
      ! arrays.
      !
      ! Input:
      !   nmindex : cell index per point (0 if the point lies outside the model)
      !   npoints : number of points
      !
      ! Output:
      !   hm0     : Hm0 wave height per point [m], or FILL_VALUE
      !
      ! Called from: ncoutput_update_his (sfincs_ncoutput)
      !
      use sfincs_ncoutput_helpers, only: FILL_VALUE
      !
      implicit none
      !
      integer,                     intent(in)  :: npoints
      integer, dimension(npoints), intent(in)  :: nmindex
      real*4,  dimension(npoints), intent(out) :: hm0
      !
      integer                                  :: ip
      integer                                  :: nm
      !
      real*4                                   :: hloc
      real*4                                   :: tspinup
      !
      tspinup = 2 * hm0zs_filter_time
      !
      !$acc parallel loop present( kcs, zs, zb, subgrid_z_zmin, zs_variance, zs_variance_time ) copyin( nmindex ) copyout( hm0 ) &
      !$acc private( nm, hloc )
      do ip = 1, npoints
         !
         hm0(ip) = FILL_VALUE
         nm      = nmindex(ip)
         !
         if (nm > 0) then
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
            if (kcs(nm) > 0 .and. hloc > huthresh .and. zs_variance_time(nm) >= tspinup) then
               !
               hm0(ip) = 4 * sqrt(zs_variance(nm))
               !
            endif
            !
         endif
         !
      enddo
      !
   end subroutine compute_hm0_zs_points
   !
   !
   subroutine finalize_wave_statistics()
      !
      ! Remove the arrays from the GPU and deallocate them.
      !
      ! Called from: sfincs_finalize (sfincs_lib)
      !
      implicit none
      !
      if (.not. allocated(zs_variance)) return
      !
      !$acc exit data delete( zs_filtered1, zs_filtered2, zs_variance, zs_variance_time )
      !
      deallocate(zs_filtered1)
      deallocate(zs_filtered2)
      deallocate(zs_variance)
      deallocate(zs_variance_time)
      !
   end subroutine finalize_wave_statistics
   !
end module sfincs_wave_statistics
