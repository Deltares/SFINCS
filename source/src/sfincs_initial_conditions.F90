#define NF90(nf90call) call handle_err(nf90call,__FILE__,__LINE__)
module sfincs_initial_conditions
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Initial conditions: sets the initial water levels and fluxes, from sfincs.inp, an
   ! initial water level file or a restart file, and writes the restart files.
   !
   ! Subroutines / functions:
   !
   !   set_initial_conditions()
   !     Set the initial water levels, fluxes and velocities for the chosen type of initial
   !     condition.
   !     Called from: initialize_hydro (sfincs_domain)
   !
   !   apply_restart_states()
   !     Set the states read from a netCDF restart file that initialize_hydro gives default
   !     values after set_initial_conditions (velocities, subgrid volumes, storage volumes,
   !     wiggle suppression arrays, filtered water level).
   !     Called from: initialize_hydro (sfincs_domain)
   !
   !   apply_restart_process_states()
   !     Set the states read from a netCDF restart file that the initialization of infiltration,
   !     urban drainage and wave makers resets (cumulative rainfall and infiltration, bucket
   !     storage, cumulative injection of the urban drainage zones, wave maker filter and phases).
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   set_restart_time(t, min_dt)
   !     Continue from the model time, time step and meteo update time stored in a netCDF restart
   !     file, when tstart is the time of the restart file.
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   read_binary_restart_file()
   !     Read the binary restart file.
   !     Called from: set_initial_conditions (sfincs_initial_conditions)
   !
   !   read_netcdf_restart_file()
   !     Read the netCDF restart file.
   !     Called from: set_initial_conditions (sfincs_initial_conditions)
   !
   !   read_zsini_file()
   !     Read the binary initial water level file.
   !     Called from: set_initial_conditions (sfincs_initial_conditions)
   !
   !   write_restart_file(t, t_model)
   !     Write a restart file for time t, binary or netCDF (keyword restart_file_format).
   !     Called from: write_output (sfincs_output)
   !
   !   write_binary_restart_file(t)
   !     Write a binary restart file sfincs.yyyymmdd.HHMMSS.rst for time t.
   !     Called from: write_restart_file (sfincs_initial_conditions)
   !
   !   write_netcdf_restart_file(t, t_model)
   !     Write a netCDF restart file sfincs_restart.yyyymmdd.HHMMSS.nc for time t.
   !     Called from: write_restart_file (sfincs_initial_conditions)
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
   use sfincs_log
   use sfincs_error
   use netcdf
   !
   real*8, dimension(:),   allocatable :: inizs
   real*4, dimension(:),   allocatable :: inizs4
   real*4, dimension(:),   allocatable :: iniq
   !
   ! States read from a netCDF restart file that initialize_hydro would otherwise overwrite with
   ! their defaults after set_initial_conditions. They are set in apply_restart_states.
   !
   real*4, dimension(:),   allocatable :: restart_uv
   real*8, dimension(:),   allocatable :: restart_z_volume
   real*4, dimension(:),   allocatable :: restart_storage_volume
   real*4, dimension(:),   allocatable :: restart_zs0
   real*4, dimension(:),   allocatable :: restart_zsderv
   real*4, dimension(:),   allocatable :: restart_z_wetfrac
   real*4, dimension(:),   allocatable :: restart_zsm
   !
   ! States read from a netCDF restart file that the initialization of infiltration and urban
   ! drainage (after initialize_hydro) sets to zero. They are set in apply_restart_process_states.
   !
   real*4, dimension(:),   allocatable :: restart_cumprcp
   real*4, dimension(:),   allocatable :: restart_cuminf
   real*4, dimension(:),   allocatable :: restart_bucket_volume
   real*4, dimension(:),   allocatable :: restart_urb_zone_cumulative_injection
   real*4, dimension(:),   allocatable :: restart_urban_drainage_cumulative_volume
   real*4, dimension(:),   allocatable :: restart_wavemaker_uvmean
   real*4, dimension(:),   allocatable :: restart_wavemaker_uvtrend
   real*4, dimension(:),   allocatable :: restart_wavemaker_phi_ig
   real*4, dimension(:),   allocatable :: restart_wavemaker_phi_inc
   real*4, dimension(:),   allocatable :: restart_src_struc_fraction_open
   real*4, dimension(:),   allocatable :: restart_src_struc_breach_width
   real*4, dimension(:),   allocatable :: restart_src_struc_breach_level
   real*4, dimension(:),   allocatable :: restart_src_struc_q_now
   !
   ! Time of a netCDF restart file (output time), the model time of the time step at which it was
   ! written (the first time step at or after the output time), the time step of that moment and
   ! the start of the meteo update interval of that moment
   !
   logical :: restart_time_read        = .false.
   logical :: restart_meteo_time_read  = .false.
   real*8  :: restart_output_time
   real*8  :: restart_model_time
   real*4  :: restart_min_dt
   real*4  :: restart_meteo_update_time
   !
   ! Fill value of inactive cells in the netCDF restart file
   !
   real*8,    parameter :: restart_fill_value_real8 = -99999.0d0
   real*4,    parameter :: restart_fill_value       = -99999.0
   integer*4, parameter :: restart_fill_value_int4  = -99999
   !
   private :: restart_dimension_length, restart_variable_exists, use_restart_variable
   private :: read_restart_cell_real4, read_restart_cell_real8, read_restart_uv_real4, read_restart_uv_int1
   private :: write_restart_cell_real4, write_restart_cell_real8, write_restart_uv_real4, write_restart_uv_int1
   private :: write_restart_cell_int4, write_restart_uv_int4, cell_int4_on_grid
   private :: check_restart_grid, same_real4_attribute, same_int4_attribute
   private :: same_cell_int4_variable, same_uv_int4_variable
   private :: write_restart_vector_real4, read_restart_vector_real4, check_restart_vector_size
   private :: apply_restart_structure_state, reset_restart_input
   !
contains
   !
   !
   subroutine set_initial_conditions()
      !
      ! Set the initial water levels, fluxes and velocities for the chosen type of initial
      ! condition.
      !
      ! Called from: initialize_hydro (sfincs_domain)
      !
      use sfincs_ncinput
      use sfincs_read, only: is_netcdf_file
      !
      ! Initialize SFINCS variables (qx, qy, zs etc.)
      !
      implicit none
      !
      integer    :: nm, nmu, ip, iuv
      real*4     :: facint
      real*4     :: dzuv
      real*4     :: zmax
      real*4     :: zmin
      real*4     :: huv
      real*4     :: zsuv
      !
      logical   :: iok
      logical   :: netcdf_restart
      character*256 :: varname
      !
      netcdf_restart = .false.
      !
      ! Clear what a previous initialization (BMI) may have left from its restart file
      !
      call reset_restart_input()
      !
      allocate(inizs(np))
      allocate(inizs4(np))
      allocate(iniq(npuv+ncuv+1)) ! Note: q is actually larger than npuv! It has size npuv + ncuv + 1
      !
      inizs = zini
      inizs4 = zini
      iniq  = 0.0
      !
      ! Check the type of initial conditions
      !
      if (rstfile(1:4) /= 'none') then
         !
         write(logstr,'(a,a)')'Info    : reading restart file ', trim(rstfile)
         call write_log(logstr, 0)
         !
         iok = check_file_exists(rstfile, 'Restart file', .true.)
         !
         if (is_netcdf_file(rstfile)) then
            !
            ! NetCDF restart file (extension .nc)
            !
            call read_netcdf_restart_file()
            !
            netcdf_restart = .true.
            !
         else
            !
            ! Binary restart file
            ! Note - older type real*4 for zs
            !
            call read_binary_restart_file()
            !
         endif
         !
      elseif (zsinifile(1:4) /= 'none') then
         !
         write(logstr,'(a)')'Info    : initializing initial water level input'
         call write_log(logstr, 0)
         !
         iok = check_file_exists(zsinifile, 'Initial conditions ini file', .true.)
         !
         if (is_netcdf_file(zsinifile)) then
            !
            ! Read netcdf (!) initial water level file
            ! Note - newer type real*8 for zs
            !
            ! NetCDF file
            !
            write(logstr,'(a,a)')'Info    : reading NetCDF initial conditions file ', trim(zsinifile)
            call write_log(logstr, 0)
            !
            !call read_nc_ini_file()
            ! Call the generic quadtree nc file reader function - in real*8
            varname = 'zs'
            call read_netcdf_quadtree_to_sfincs_real8(zsinifile, varname, inizs) !ncfile, varname, varout)
            !
         else
            !
            ! Read binary (!) initial water level file
            ! Note - older type real*4 for zs
            !
            write(logstr,'(a,a)')'Info    : reading binary initial conditions file ', trim(zsinifile)
            call write_log(logstr, 0)
            !
            call read_zsini_file()
            !
         endif
         !
      else
         !
         ! No initial conditions provided
         !
      endif
      !
      ! Water levels. Those of a netCDF restart file are taken as they are: in a dry cell the water
      ! level can lie below the bed, and the run must continue from the same state.
      !
      do nm = 1, np
         !
         if (netcdf_restart) then
            zs(nm) = inizs(nm)
         elseif (subgrid) then
            zs(nm) = max(subgrid_z_zmin(nm), inizs(nm)) ! Water level at zini or bed level (whichever is higher)
         else
            zs(nm) = max(zb(nm), inizs(nm)) ! Water level at zini or bed level (whichever is higher)
         endif
         !
      enddo
      !
      ! Flux q
      !
      do ip = 1, npuv
         !
         q(ip) = iniq(ip)
         !
         ! Also need to compute initial uv
         ! Use same method as used in sfincs_momentum.f90
         !
         nm  = uv_index_z_nm(ip)
         nmu = uv_index_z_nmu(ip)
         !
         zsuv = max(zs(nm), zs(nmu)) ! water level at uv point
         !
         iok = .false.
         !
         if (subgrid) then
            !
            zmin = subgrid_uv_zmin(ip)
            zmax = subgrid_uv_zmax(ip)
            !
            if (zsuv>zmin + huthresh) then
               iok = .true.
            endif
            !
         else
            !
            if (zsuv>zbuvmx(ip)) then
               iok = .true.
            endif
            !
         endif
         !
         if (iok) then
            !
            if (subgrid) then
               !
               if (zsuv>zmax - 1.0e-4) then
                  !
                  ! Entire cell is wet, no interpolation from table needed
                  !
                  huv    = subgrid_uv_havg_zmax(ip) + zsuv
                  !
               else
                  !
                  ! Interpolation required
                  !
                  dzuv   = (subgrid_uv_zmax(ip) - subgrid_uv_zmin(ip)) / (subgrid_nlevels - 1)
                  iuv    = int((zsuv - subgrid_uv_zmin(ip))/dzuv) + 1
                  facint = (zsuv - (subgrid_uv_zmin(ip) + (iuv - 1)*dzuv) ) / dzuv
                  huv    = subgrid_uv_havg(iuv, ip) + (subgrid_uv_havg(iuv + 1, ip) - subgrid_uv_havg(iuv, ip))*facint
                  !
               endif
               !
               huv    = max(huv, huthresh)
               !
            else
               !
               huv    = max(zsuv - zbuv(ip), huthresh)
               !
            endif
            !
            uv(ip)   = max(min(q(ip)/huv, 4.0), -4.0)
            !
         endif
         !
      enddo
      !
      deallocate(inizs)
      deallocate(iniq)
      !
   end subroutine set_initial_conditions
   !
   !
   subroutine apply_restart_states()
      !
      ! Set the states read from a netCDF restart file that initialize_hydro gives default
      ! values after set_initial_conditions: velocities (initialize_hydro sets uv to zero),
      ! subgrid volumes (compute_initial_subgrid_volumes derives them from zs), storage volumes
      ! (reduced by the initial volume there), the arrays of the wiggle suppression and the
      ! filtered water level zsm of the wave maker and SnapWave (set to zs there).
      ! Must be called after these defaults are set.
      !
      ! Called from: initialize_hydro (sfincs_domain)
      !
      implicit none
      !
      integer :: icuv
      !
      if (allocated(restart_uv)) then
         !
         uv(1:npuv) = restart_uv
         !
         ! Combined uv points at refinement transitions, as at the end of sfincs_momentum
         !
         do icuv = 1, ncuv
            !
            uv(cuv_index_uv(icuv)) = (uv(cuv_index_uv1(icuv)) + uv(cuv_index_uv2(icuv))) / 2
            !
         enddo
         !
         deallocate(restart_uv)
         !
      endif
      !
      if (allocated(restart_z_volume)) then
         !
         z_volume = restart_z_volume
         deallocate(restart_z_volume)
         !
      endif
      !
      if (allocated(restart_storage_volume)) then
         !
         storage_volume = restart_storage_volume
         deallocate(restart_storage_volume)
         !
      endif
      !
      if (allocated(restart_zs0)) then
         !
         zs0 = restart_zs0
         deallocate(restart_zs0)
         !
      endif
      !
      if (allocated(restart_zsderv)) then
         !
         zsderv = restart_zsderv
         deallocate(restart_zsderv)
         !
      endif
      !
      if (allocated(restart_z_wetfrac)) then
         !
         z_wetfrac = restart_z_wetfrac
         deallocate(restart_z_wetfrac)
         !
      endif
      !
      if (allocated(restart_zsm)) then
         !
         zsm = restart_zsm
         deallocate(restart_zsm)
         !
      endif
      !
   end subroutine apply_restart_states
   !
   !
   subroutine apply_restart_process_states()
      !
      ! Set the states read from a netCDF restart file that initialize_infiltration,
      ! initialize_urban_drainage and initialize_wavemakers reset: cumulative rainfall and
      ! infiltration (the state of the Curve Number method without recovery, cna), the bucket
      ! storage (bkt), the cumulative injection of the urban drainage zones and the filter history
      ! and spectral phases of the wave makers, and the states of the structures of the drn file
      ! (initialize_src_structures). Must be called after these routines. SFINCS stops when the
      ! number of zones, wave maker points, frequencies or structures differs from the model.
      !
      ! Called from: sfincs_initialize (sfincs_lib)
      !
      use sfincs_urban_drainage, only: nr_urban_drainage_zones, urb_zone_cumulative_injection, &
                                       urban_drainage_cumulative_volume
      use sfincs_src_structures, only: src_struc_fraction_open, src_struc_breach_width, src_struc_breach_level, &
                                       src_struc_q_now
      !
      implicit none
      !
      if (allocated(restart_cumprcp)) then
         !
         if (allocated(cumprcp)) cumprcp = restart_cumprcp
         deallocate(restart_cumprcp)
         !
      endif
      !
      if (allocated(restart_cuminf)) then
         !
         if (allocated(cuminf)) cuminf = restart_cuminf
         deallocate(restart_cuminf)
         !
      endif
      !
      if (allocated(restart_bucket_volume)) then
         !
         if (size(bucket_volume) == np) bucket_volume = restart_bucket_volume
         deallocate(restart_bucket_volume)
         !
      endif
      !
      if (allocated(restart_urb_zone_cumulative_injection)) then
         !
         call check_restart_vector_size('urb_zone_cumulative_injection', size(restart_urb_zone_cumulative_injection), nr_urban_drainage_zones)
         !
         urb_zone_cumulative_injection = restart_urb_zone_cumulative_injection
         deallocate(restart_urb_zone_cumulative_injection)
         !
      endif
      !
      if (allocated(restart_urban_drainage_cumulative_volume)) then
         !
         if (allocated(urban_drainage_cumulative_volume)) then
            urban_drainage_cumulative_volume = restart_urban_drainage_cumulative_volume
         endif
         !
         deallocate(restart_urban_drainage_cumulative_volume)
         !
      endif
      !
      if (allocated(restart_wavemaker_uvmean)) then
         !
         call check_restart_vector_size('wavemaker_uvmean', size(restart_wavemaker_uvmean), size(wavemaker_uvmean))
         !
         wavemaker_uvmean = restart_wavemaker_uvmean
         deallocate(restart_wavemaker_uvmean)
         !
      endif
      !
      if (allocated(restart_wavemaker_uvtrend)) then
         !
         call check_restart_vector_size('wavemaker_uvtrend', size(restart_wavemaker_uvtrend), size(wavemaker_uvtrend))
         !
         wavemaker_uvtrend = restart_wavemaker_uvtrend
         deallocate(restart_wavemaker_uvtrend)
         !
      endif
      !
      if (allocated(restart_wavemaker_phi_ig)) then
         !
         call check_restart_vector_size('wavemaker_phi_ig', size(restart_wavemaker_phi_ig), size(wavemaker_phi_ig))
         !
         wavemaker_phi_ig = restart_wavemaker_phi_ig
         deallocate(restart_wavemaker_phi_ig)
         !
      endif
      !
      if (allocated(restart_wavemaker_phi_inc)) then
         !
         call check_restart_vector_size('wavemaker_phi_inc', size(restart_wavemaker_phi_inc), size(wavemaker_phi_inc))
         !
         wavemaker_phi_inc = restart_wavemaker_phi_inc
         deallocate(restart_wavemaker_phi_inc)
         !
      endif
      !
      ! Structures of the drn file: gate opening, dike breach and the discharge of the previous
      ! time step (relaxation)
      !
      call apply_restart_structure_state('src_struc_fraction_open', restart_src_struc_fraction_open, src_struc_fraction_open)
      call apply_restart_structure_state('src_struc_breach_width',  restart_src_struc_breach_width,  src_struc_breach_width)
      call apply_restart_structure_state('src_struc_breach_level',  restart_src_struc_breach_level,  src_struc_breach_level)
      call apply_restart_structure_state('src_struc_q_now',         restart_src_struc_q_now,         src_struc_q_now)
      !
   end subroutine apply_restart_process_states
   !
   !
   subroutine set_restart_time(t, min_dt)
      !
      ! A netCDF restart file holds the model time and the time step of the time step at which it
      ! was written, which can be later than the output time in its name. When tstart is the time
      ! of the restart file, the run continues from this model time and time step, so that it
      ! repeats the time steps of the run that wrote the file. With spatially varying meteo, the
      ! meteo update time twindupd is set to the start of the update interval of that time step.
      ! Must be called after twindupd is initialized.
      !
      ! Input/output:
      !   t      : model time [s since tref], t0 on input
      !   min_dt : time step without alpha [s]
      !
      ! Called from: sfincs_initialize (sfincs_lib)
      !
      implicit none
      !
      real*8, intent(inout) :: t
      real*4, intent(inout) :: min_dt
      !
      if (.not. restart_time_read) return
      !
      if (abs(restart_output_time - t) < 1.0e-3) then
         !
         t      = restart_model_time
         min_dt = restart_min_dt
         !
         write(logstr,'(a,f0.4,a)')'Info    : continuing from the model time of the restart file, ', restart_model_time - restart_output_time, ' s after tstart'
         call write_log(logstr, 0)
         !
         ! Spatially varying meteo: continue with the update interval of the run that wrote the
         ! file (the fields are updated in the first time step, for the same interval)
         !
         if (meteo3d .and. restart_meteo_time_read) then
            !
            twindupd = restart_meteo_update_time
            !
         endif
         !
      else
         !
         write(logstr,'(a)')'Warning : tstart is not the time of the restart file, the model time and time step of the restart file are not used'
         call write_log(logstr, 1)
         !
      endif
      !
   end subroutine set_restart_time
   !
   !
   subroutine read_binary_restart_file()
      !
      ! Binary restart file
      !
      ! The infiltration states are allocated here when needed, because the restart file is read
      ! before initialize_infiltration. That routine keeps a state that is already allocated.
      !
      ! Called from: set_initial_conditions (sfincs_initial_conditions)
      !
      use sfincs_infiltration, only: infiltration_method
      !
      implicit none
      !
      integer          :: rsttype
      real*4           :: rdummy
      character(len=3) :: infiltration_type
      !
      ! Infiltration method of this run (inftype is not set yet for the legacy input files)
      !
      infiltration_type = infiltration_method()
      !
      open(unit = 500, file = trim(rstfile), form = 'unformatted', access = 'stream')
      !
      ! Restartfile flavours:
      ! 1: zs, q, uvmean
      ! 2: zs, q
      ! 3: zs  -
      ! 4: zs, q, uvmean and cnb infiltration (writing scs_Se)
      ! 5: zs, q, uvmean and gai infiltration (writing GA_sigma & GA_F)
      ! 6: zs, q, uvmean and hor infiltration (writing rain_T1)
      !
      read(500)rdummy
      read(500)rsttype
      read(500)rdummy
      !
      write(logstr,'(a,i0)')'Info    : found rsttype = ', rsttype
      call write_log(logstr, 0)
      !
      if (rsttype < 1 .or. rsttype > 6) then
         !
         ! Give warning, rstfile input rsttype not recognized
         !
         write(logstr,'(a,i0)')'Warning! rstfile not recognized, skipping restart file input! rsttype should be 1-6, but found rsttype = ', rsttype
         call write_log(logstr, 1)
         !
         close(500)
         !
      else
         ! Always read in inizs
         !
         read(500)rdummy
         read(500)inizs4
         read(500)rdummy
         !
         ! Read fluxes q
         !
         if (rsttype==1 .or. rsttype==2 .or. rsttype==4 .or. rsttype==5 .or. rsttype==6) then
            read(500)rdummy
            read(500)iniq
            read(500)rdummy
            !
            read(500)rdummy
            read(500)uvmean
            read(500)rdummy
         endif
         !
         if (rsttype==4) then ! Infiltration method cnb
            !
            if (.not. allocated(scs_Se)) allocate(scs_Se(np))
            !
            read(500)rdummy
            read(500)scs_Se
            ! write(*,*)'Reading scs_Se from rstfile, overwrites input values of: ',trim(sefffile)
            !
         elseif (rsttype==5) then ! Infiltration method gai
            !
            if (.not. allocated(GA_sigma)) allocate(GA_sigma(np))
            if (.not. allocated(GA_F))     allocate(GA_F(np))
            !
            ! End marker of the GA_sigma record and start marker of the GA_F record between the two
            !
            read(500)rdummy
            read(500)GA_sigma
            read(500)rdummy
            read(500)rdummy
            read(500)GA_F
            write(logstr,'(a,a)')'Info    : reading GA_sigma from rstfile, overwrites input values of ', trim(sigmafile)
            call write_log(logstr, 0)
            !
         elseif (rsttype==6) then ! Infiltration method horton
            !
            if (.not. allocated(rain_T1)) allocate(rain_T1(np))
            !
            read(500)rdummy
            read(500)rain_T1
            write(logstr,'(a,a)')'Info    : reading rain_T1 from rstfile, complements input values of ', trim(fcfile)
            call write_log(logstr, 0)
            !
         endif
         !
         close(500)
         !
         ! States of another infiltration method than the one of this run are not used
         !
         if (rsttype == 4 .and. infiltration_type /= 'cnb') deallocate(scs_Se)
         if (rsttype == 5 .and. infiltration_type /= 'gai') deallocate(GA_sigma, GA_F)
         if (rsttype == 6 .and. infiltration_type /= 'hor') deallocate(rain_T1)
         !
         ! remap zs from real*4 to real*8
         inizs = inizs4
         !
      endif
      !
   end subroutine read_binary_restart_file
   !
   !
   subroutine read_netcdf_restart_file()
      !
      ! Read a netCDF restart file, as written by write_netcdf_restart_file. Cell variables are
      ! stored for all cells of the grid (dimension mesh2d_nFaces), the fluxes and velocities
      ! on the uv points (dimension nuv). The water level is required. Every other state that
      ! the run uses is taken from the file when the file holds it, and otherwise starts from
      ! its default value with a warning. The grid sizes in the file must match the model.
      !
      ! The infiltration states are allocated here, because the restart file is read before
      ! initialize_infiltration. That routine keeps a state that is already allocated.
      !
      ! Called from: set_initial_conditions (sfincs_initial_conditions)
      !
      use sfincs_ncinput,        only: handle_err
      use quadtree,              only: quadtree_nr_points
      use sfincs_infiltration,   only: infiltration_method
      use sfincs_src_structures, only: drnfile, dkbfile
      !
      implicit none
      !
      integer          :: ncid
      integer          :: ikcuv2
      character(len=3) :: infiltration_type
      logical          :: structures_in_run
      !
      real*4, dimension(:), allocatable :: uv_values
      real*4, dimension(:), allocatable :: cell_values
      !
      ! Infiltration method of this run (inftype is not set yet for the legacy input files)
      !
      infiltration_type = infiltration_method()
      !
      write(logstr,'(a)')'Info    : restart file is netCDF'
      call write_log(logstr, 0)
      !
      NF90(nf90_open(trim(rstfile), NF90_NOWRITE, ncid))
      !
      ! The file must be written for the same grid and mask
      !
      call check_restart_grid(ncid)
      !
      ! Water level (required)
      !
      if (.not. restart_variable_exists(ncid, 'zs')) then
         !
         call stop_sfincs('Error    : netCDF restart file ' // trim(rstfile) // ' does not contain the water level zs !', 1)
         !
      endif
      !
      call read_restart_cell_real8(ncid, 'zs', inizs)
      !
      ! Fluxes and velocities on the uv points
      !
      if (use_restart_variable(ncid, 'q', .true.)) then
         !
         call read_restart_uv_real4(ncid, 'q', iniq)
         !
      endif
      !
      if (use_restart_variable(ncid, 'uv', .true.)) then
         !
         allocate(restart_uv(npuv))
         call read_restart_uv_real4(ncid, 'uv', restart_uv)
         !
      endif
      !
      ! Wet flags of the uv points (a uv point that becomes wet gets an equilibrium flux for the
      ! friction term in sfincs_momentum)
      !
      if (use_restart_variable(ncid, 'kfuv', .true.)) then
         !
         call read_restart_uv_int1(ncid, 'kfuv', kfuv)
         !
      endif
      !
      if (use_restart_variable(ncid, 'uvmean', nkcuv2 > 0)) then
         !
         allocate(uv_values(npuv))
         call read_restart_uv_real4(ncid, 'uvmean', uv_values)
         !
         do ikcuv2 = 1, nkcuv2
            !
            uvmean(ikcuv2) = uv_values(index_kcuv2(ikcuv2))
            !
         enddo
         !
      endif
      !
      ! Subgrid volumes and storage volumes
      !
      if (use_restart_variable(ncid, 'z_volume', subgrid)) then
         !
         allocate(restart_z_volume(np))
         call read_restart_cell_real8(ncid, 'z_volume', restart_z_volume)
         !
      endif
      !
      if (use_restart_variable(ncid, 'storage_volume', use_storage_volume)) then
         !
         allocate(restart_storage_volume(np))
         call read_restart_cell_real4(ncid, 'storage_volume', restart_storage_volume)
         !
      endif
      !
      ! Wiggle suppression
      !
      if (use_restart_variable(ncid, 'zs0', wiggle_suppression)) then
         !
         allocate(restart_zs0(np))
         call read_restart_cell_real4(ncid, 'zs0', restart_zs0)
         !
      endif
      !
      if (use_restart_variable(ncid, 'zsderv', wiggle_suppression)) then
         !
         allocate(restart_zsderv(np))
         call read_restart_cell_real4(ncid, 'zsderv', restart_zsderv)
         !
      endif
      !
      if (use_restart_variable(ncid, 'z_wetfrac', wiggle_suppression)) then
         !
         allocate(restart_z_wetfrac(np))
         call read_restart_cell_real4(ncid, 'z_wetfrac', restart_z_wetfrac)
         !
      endif
      !
      ! Filtered water level of the wave maker and SnapWave
      !
      if (use_restart_variable(ncid, 'zsm', wavemaker .or. snapwave)) then
         !
         allocate(restart_zsm(np))
         call read_restart_cell_real4(ncid, 'zsm', restart_zsm)
         !
      endif
      !
      ! Infiltration states
      !
      if (use_restart_variable(ncid, 'scs_Se', infiltration_type == 'cnb')) then
         !
         if (.not. allocated(scs_Se)) allocate(scs_Se(np))
         call read_restart_cell_real4(ncid, 'scs_Se', scs_Se)
         !
      endif
      !
      if (use_restart_variable(ncid, 'scs_P1', infiltration_type == 'cnb')) then
         !
         if (.not. allocated(scs_P1)) allocate(scs_P1(np))
         call read_restart_cell_real4(ncid, 'scs_P1', scs_P1)
         !
      endif
      !
      if (use_restart_variable(ncid, 'scs_F1', infiltration_type == 'cnb')) then
         !
         if (.not. allocated(scs_F1)) allocate(scs_F1(np))
         call read_restart_cell_real4(ncid, 'scs_F1', scs_F1)
         !
      endif
      !
      if (use_restart_variable(ncid, 'scs_S1', infiltration_type == 'cnb')) then
         !
         if (.not. allocated(scs_S1)) allocate(scs_S1(np))
         call read_restart_cell_real4(ncid, 'scs_S1', scs_S1)
         !
      endif
      !
      if (use_restart_variable(ncid, 'scs_rain', infiltration_type == 'cnb')) then
         !
         ! Stored as float in the file (0 or 1)
         !
         allocate(cell_values(np))
         call read_restart_cell_real4(ncid, 'scs_rain', cell_values)
         !
         if (.not. allocated(scs_rain)) allocate(scs_rain(np))
         scs_rain = int(nint(cell_values), 1)
         !
      endif
      !
      if (use_restart_variable(ncid, 'GA_sigma', infiltration_type == 'gai')) then
         !
         if (.not. allocated(GA_sigma)) allocate(GA_sigma(np))
         call read_restart_cell_real4(ncid, 'GA_sigma', GA_sigma)
         !
      endif
      !
      if (use_restart_variable(ncid, 'GA_F', infiltration_type == 'gai')) then
         !
         if (.not. allocated(GA_F)) allocate(GA_F(np))
         call read_restart_cell_real4(ncid, 'GA_F', GA_F)
         !
      endif
      !
      ! Infiltration rate of the last time step (Green-Ampt keeps it when the rain stops)
      !
      if (use_restart_variable(ncid, 'qinfmap', infiltration_type == 'cnb' .or. infiltration_type == 'gai' .or. infiltration_type == 'hor')) then
         !
         if (.not. allocated(qinfmap)) allocate(qinfmap(np))
         call read_restart_cell_real4(ncid, 'qinfmap', qinfmap)
         !
      endif
      !
      if (use_restart_variable(ncid, 'rain_T1', infiltration_type == 'cnb' .or. infiltration_type == 'gai' .or. infiltration_type == 'hor')) then
         !
         if (.not. allocated(rain_T1)) allocate(rain_T1(np))
         call read_restart_cell_real4(ncid, 'rain_T1', rain_T1)
         !
      endif
      !
      ! Cumulative rainfall and infiltration (the state of cna) and the bucket storage (bkt). These
      ! are set in apply_restart_process_states, after initialize_infiltration.
      !
      if (use_restart_variable(ncid, 'cumprcp', precip)) then
         !
         allocate(restart_cumprcp(np))
         call read_restart_cell_real4(ncid, 'cumprcp', restart_cumprcp)
         !
      endif
      !
      if (use_restart_variable(ncid, 'cuminf', precip)) then
         !
         allocate(restart_cuminf(np))
         call read_restart_cell_real4(ncid, 'cuminf', restart_cuminf)
         !
      endif
      !
      if (use_restart_variable(ncid, 'bucket_volume', infiltration_type == 'bkt')) then
         !
         allocate(restart_bucket_volume(np))
         call read_restart_cell_real4(ncid, 'bucket_volume', restart_bucket_volume)
         !
      endif
      !
      ! Cumulative injection of the urban drainage zones, set in apply_restart_process_states after
      ! initialize_urban_drainage (which checks the number of zones)
      !
      if (use_restart_variable(ncid, 'urb_zone_cumulative_injection', urbfile(1:4) /= 'none')) then
         !
         call read_restart_vector_real4(ncid, 'urb_zone_cumulative_injection', restart_urb_zone_cumulative_injection)
         !
      endif
      !
      if (use_restart_variable(ncid, 'urban_drainage_cumulative_volume', urbfile(1:4) /= 'none')) then
         !
         allocate(restart_urban_drainage_cumulative_volume(np))
         call read_restart_cell_real4(ncid, 'urban_drainage_cumulative_volume', restart_urban_drainage_cumulative_volume)
         !
      endif
      !
      ! Wave makers: filter history of the mean flux and phases of the spectral signal, set in
      ! apply_restart_process_states after initialize_wavemakers (which checks the sizes)
      !
      if (use_restart_variable(ncid, 'wavemaker_uvmean', wavemaker)) then
         !
         call read_restart_vector_real4(ncid, 'wavemaker_uvmean', restart_wavemaker_uvmean)
         !
      endif
      !
      if (use_restart_variable(ncid, 'wavemaker_uvtrend', wavemaker)) then
         !
         call read_restart_vector_real4(ncid, 'wavemaker_uvtrend', restart_wavemaker_uvtrend)
         !
      endif
      !
      if (use_restart_variable(ncid, 'wavemaker_phi_ig', wavemaker .and. wavemaker_spectrum)) then
         !
         call read_restart_vector_real4(ncid, 'wavemaker_phi_ig', restart_wavemaker_phi_ig)
         !
      endif
      !
      if (use_restart_variable(ncid, 'wavemaker_phi_inc', wavemaker .and. wavemaker_spectrum .and. wavemaker_hinc)) then
         !
         call read_restart_vector_real4(ncid, 'wavemaker_phi_inc', restart_wavemaker_phi_inc)
         !
      endif
      !
      ! Structures of the drn and dkb files, set in apply_restart_process_states after
      ! initialize_src_structures (which checks the number of structures)
      !
      structures_in_run = drnfile(1:4) /= 'none' .or. dkbfile(1:4) /= 'none'
      !
      if (use_restart_variable(ncid, 'src_struc_fraction_open', structures_in_run)) then
         call read_restart_vector_real4(ncid, 'src_struc_fraction_open', restart_src_struc_fraction_open)
      endif
      !
      if (use_restart_variable(ncid, 'src_struc_breach_width', structures_in_run)) then
         call read_restart_vector_real4(ncid, 'src_struc_breach_width', restart_src_struc_breach_width)
      endif
      !
      if (use_restart_variable(ncid, 'src_struc_breach_level', structures_in_run)) then
         call read_restart_vector_real4(ncid, 'src_struc_breach_level', restart_src_struc_breach_level)
      endif
      !
      if (use_restart_variable(ncid, 'src_struc_q_now', structures_in_run)) then
         call read_restart_vector_real4(ncid, 'src_struc_q_now', restart_src_struc_q_now)
      endif
      !
      ! Model time and time step at which the file was written
      !
      restart_time_read = nf90_get_att(ncid, nf90_global, 'time',       restart_output_time) == nf90_noerr .and. &
                          nf90_get_att(ncid, nf90_global, 'model_time', restart_model_time)  == nf90_noerr .and. &
                          nf90_get_att(ncid, nf90_global, 'min_dt',     restart_min_dt)      == nf90_noerr
      !
      ! Start of the meteo update interval at that time step (spatially varying meteo)
      !
      if (meteo3d) then
         !
         restart_meteo_time_read = nf90_get_att(ncid, nf90_global, 'meteo_update_time', restart_meteo_update_time) == nf90_noerr
         !
         if (.not. restart_meteo_time_read) then
            !
            write(logstr,'(a)')'Warning : restart file does not contain meteo_update_time, the meteo update interval starts at tstart'
            call write_log(logstr, 1)
            !
         endif
         !
      endif
      !
      NF90(nf90_close(ncid))
      !
   end subroutine read_netcdf_restart_file
   !
   !
   subroutine read_zsini_file()
      !
      ! Binary zs ini file
      !
      ! Called from: set_initial_conditions (sfincs_initial_conditions)
      !
      implicit none
      !
      write(logstr,'(a,a)')'Info    : reading zsini file ', trim(zsinifile)
      call write_log(logstr, 0)
      !
      call write_log('Warning : binary ini files from SFINCS v2.1.1 and older are not compatible with SFINCS v2.1.2+, remake your inifile containing zs as real*8 double precision', 0)
      !
      open(unit = 500, file = trim(zsinifile), form = 'unformatted', access = 'stream')
      read(500)inizs4
      close(500)
      !
      ! remap from real*4 to real*8
      inizs = inizs4
      !
   end subroutine read_zsini_file
   !
   !
   subroutine write_restart_file(t, t_model)
      !
      ! Write a restart file for time t, in the format set with the keyword restart_file_format
      ! (bin or net).
      !
      ! Input:
      !   t       : output time of the restart file [s since tref]
      !   t_model : model time of the time step [s since tref], at or after t
      !
      ! Called from: write_output (sfincs_output)
      !
      implicit none
      !
      real*8, intent(in) :: t
      real*8, intent(in) :: t_model
      !
      if (restart_file_format == 'net') then
         !
         call write_netcdf_restart_file(t, t_model)
         !
      else
         !
         call write_binary_restart_file(t)
         !
      endif
      !
   end subroutine write_restart_file
   !
   !
   subroutine write_binary_restart_file(t)
      !
      ! Write a binary restart file for time t.
      !
      ! Input:
      !   t : current model time [s since tref]
      !
      ! Called from: write_restart_file (sfincs_initial_conditions)
      !
      use sfincs_date
      !
      implicit none
      !
      real*8, intent(in) :: t
      !
      character*256 :: file_name
      character*15  :: tstring
      real*8        :: tt
      !
      real*4, dimension(:),   allocatable :: zs4
      !
      allocate(zs4(np))
      !
      ! Map from real*8 to real*4
      !
      zs4 = zs
      !
      tt      = 1.0*int(t)
      tstring = time_to_string(tt, trefstr)
      write(file_name,'(A,A,A)')'sfincs.',tstring,'.rst'
      !
      open(unit = 911, status = 'replace', file = trim(file_name), form = 'unformatted')
      !
      ! Restartfile flavours:
      ! 1: zs, q, uvmean
      ! 2: zs, q
      ! 3: zs  -
      ! 4: zs, q, uvmean and cnb infiltration (writing scs_Se)
      ! 5: zs, q, uvmean and gai infiltration (writing GA_sigma & GA_F)
      ! 6: zs, q, uvmean and hor infiltration (writing rain_T1)
      !
      ! Write for Infiltration methods (rsttype 4 or 5 or 6)
      !
      if (inftype == 'cnb' .or. inftype == 'gai' .or. inftype == 'hor') then
         !
         if (inftype == 'cnb') then
            !
            write(911)4
            write(911)zs4
            write(911)q
            write(911)uvmean
            write(911)scs_Se
            !
         elseif (inftype == 'gai') then
            !
            write(911)5
            write(911)zs4
            write(911)q
            write(911)uvmean
            write(911)GA_sigma
            write(911)GA_F
            !
         elseif (inftype == 'hor') then
            !
            write(911)6
            write(911)zs4
            write(911)q
            write(911)uvmean
            write(911)rain_T1
            !
         endif
         !
      else ! default option remains type 1 without infiltration in restart
         !
         write(911)1
         write(911)zs4
         write(911)q ! Note: q is actually larger than npuv! It has size npuv + ncuv + 1
         write(911)uvmean
         !
      endif
      !
      close(911)
      !
   end subroutine write_binary_restart_file
   !
   !
   subroutine write_netcdf_restart_file(t, t_model)
      !
      ! Write a netCDF restart file sfincs_restart.yyyymmdd.HHMMSS.nc for time t. Cell variables
      ! are stored for all cells of the grid (dimension mesh2d_nFaces, as the quadtree input
      ! files; inactive cells hold the fill value). Fluxes and velocities are stored on the uv
      ! points (dimension nuv). Only the states that the run has are written.
      !
      ! Input:
      !   t       : output time of the restart file [s since tref]
      !   t_model : model time of the time step [s since tref], at or after t
      !
      ! Called from: write_restart_file (sfincs_initial_conditions)
      !
      use sfincs_date
      use sfincs_ncinput,        only: handle_err
      use quadtree,              only: quadtree_nr_points
      use sfincs_urban_drainage, only: nr_urban_drainage_zones, urb_zone_cumulative_injection, &
                                       urban_drainage_cumulative_volume
      use sfincs_src_structures, only: nr_src_structures, src_struc_fraction_open, src_struc_breach_width, &
                                       src_struc_breach_level, src_struc_q_now
      !
      implicit none
      !
      real*8, intent(in) :: t
      real*8, intent(in) :: t_model
      !
      character*256 :: file_name
      character*15  :: tstring
      character*8   :: grid_type
      real*8        :: tt
      integer       :: ncid
      integer       :: cell_dimid
      integer       :: uv_dimid
      integer       :: ikcuv2
      !
      real*4,    dimension(:), allocatable :: uv_values
      integer*4, dimension(:), allocatable :: uv_cells
      !
      ! File name sfincs_restart.yyyymmdd.HHMMSS.nc
      !
      tt      = 1.0*int(t)
      tstring = time_to_string(tt, trefstr)
      write(file_name,'(a,a,a)')'sfincs_restart.', tstring, '.nc'
      !
      if (use_quadtree) then
         grid_type = 'quadtree'
      else
         grid_type = 'regular'
      endif
      !
      NF90(nf90_create(trim(file_name), ior(NF90_CLOBBER, NF90_NETCDF4), ncid))
      !
      NF90(nf90_def_dim(ncid, 'mesh2d_nFaces', quadtree_nr_points, cell_dimid))
      NF90(nf90_def_dim(ncid, 'nuv',           npuv,               uv_dimid))
      !
      NF90(nf90_put_att(ncid, nf90_global, 'title',             'SFINCS restart file'))
      NF90(nf90_put_att(ncid, nf90_global, 'Build-Revision',    trim(build_revision)))
      NF90(nf90_put_att(ncid, nf90_global, 'Build-Date',        trim(build_date)))
      NF90(nf90_put_att(ncid, nf90_global, 'time',              t))
      NF90(nf90_put_att(ncid, nf90_global, 'time_units',        'seconds since ' // trim(trefstr)))
      NF90(nf90_put_att(ncid, nf90_global, 'model_time',        t_model))
      NF90(nf90_put_att(ncid, nf90_global, 'min_dt',            min_dt))
      NF90(nf90_put_att(ncid, nf90_global, 'grid_type',         trim(grid_type)))
      NF90(nf90_put_att(ncid, nf90_global, 'nr_active_cells',   np))
      NF90(nf90_put_att(ncid, nf90_global, 'nr_uv_points',      npuv))
      NF90(nf90_put_att(ncid, nf90_global, 'subgrid',           merge(1, 0, subgrid)))
      NF90(nf90_put_att(ncid, nf90_global, 'infiltration_type', trim(inftype)))
      NF90(nf90_put_att(ncid, nf90_global, 'x0',                x0))
      NF90(nf90_put_att(ncid, nf90_global, 'y0',                y0))
      NF90(nf90_put_att(ncid, nf90_global, 'dx',                dx))
      NF90(nf90_put_att(ncid, nf90_global, 'dy',                dy))
      NF90(nf90_put_att(ncid, nf90_global, 'rotation',          rotation))
      NF90(nf90_put_att(ncid, nf90_global, 'nmax',              nmax))
      NF90(nf90_put_att(ncid, nf90_global, 'mmax',              mmax))
      !
      if (meteo3d) then
         !
         ! Start of the meteo update interval of this time step
         !
         NF90(nf90_put_att(ncid, nf90_global, 'meteo_update_time', meteo_t0))
         !
      endif
      !
      NF90(nf90_enddef(ncid))
      !
      ! Grid identity: grid indices and refinement level of the active cells (fill value in the
      ! inactive cells) and the two cells of each uv point, as (1-based) cell numbers of the file
      !
      call write_restart_cell_int4(ncid, cell_dimid, 'cell_n',     'row index of the cell',        z_index_z_n)
      call write_restart_cell_int4(ncid, cell_dimid, 'cell_m',     'column index of the cell',     z_index_z_m)
      call write_restart_cell_int4(ncid, cell_dimid, 'cell_level', 'refinement level of the cell', int(z_flags_iref, 4))
      !
      allocate(uv_cells(npuv))
      !
      uv_cells = index_quadtree_in_sfincs(uv_index_z_nm(1:npuv))
      call write_restart_uv_int4(ncid, uv_dimid, 'uv_cell_1', 'first cell of the uv point (nm)', uv_cells)
      !
      uv_cells = index_quadtree_in_sfincs(uv_index_z_nmu(1:npuv))
      call write_restart_uv_int4(ncid, uv_dimid, 'uv_cell_2', 'second cell of the uv point (nmu)', uv_cells)
      !
      ! Water level, fluxes and velocities
      !
      call write_restart_cell_real8(ncid, cell_dimid, 'zs', 'm', 'water level', zs)
      call write_restart_uv_real4(ncid, uv_dimid, 'q', 'm2 s-1', 'flux per unit width at the uv points', q)
      call write_restart_uv_real4(ncid, uv_dimid, 'uv', 'm s-1', 'velocity at the uv points', uv)
      call write_restart_uv_int1(ncid, uv_dimid, 'kfuv', '1', 'wet flag of the uv points', kfuv)
      !
      if (nkcuv2 > 0) then
         !
         ! Mean velocity at the boundary uv points, fill value elsewhere
         !
         allocate(uv_values(npuv))
         uv_values = restart_fill_value
         !
         do ikcuv2 = 1, nkcuv2
            !
            uv_values(index_kcuv2(ikcuv2)) = uvmean(ikcuv2)
            !
         enddo
         !
         call write_restart_uv_real4(ncid, uv_dimid, 'uvmean', 'm s-1', 'mean velocity at the boundary uv points', uv_values)
         !
      endif
      !
      ! Subgrid volumes and storage volumes
      !
      if (subgrid) then
         !
         call write_restart_cell_real8(ncid, cell_dimid, 'z_volume', 'm3', 'water volume in the cell', z_volume)
         !
      endif
      !
      if (use_storage_volume) then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'storage_volume', 'm3', 'remaining storage volume', storage_volume)
         !
      endif
      !
      ! Wiggle suppression
      !
      if (wiggle_suppression) then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'zs0',       'm', 'water level of the previous time step', zs0)
         call write_restart_cell_real4(ncid, cell_dimid, 'zsderv',    'm', 'second time difference of the water level', zsderv)
         call write_restart_cell_real4(ncid, cell_dimid, 'z_wetfrac', '1', 'wet fraction of the cell', z_wetfrac)
         !
      endif
      !
      ! Filtered water level of the wave maker and SnapWave
      !
      if (wavemaker .or. snapwave) then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'zsm', 'm', 'filtered water level', zsm)
         !
      endif
      !
      ! Infiltration states
      !
      if (inftype == 'cnb' .or. inftype == 'gai' .or. inftype == 'hor') then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'qinfmap', 'm s-1', 'infiltration rate of the last time step', qinfmap)
         !
      endif
      !
      if (inftype == 'cnb') then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'scs_Se',   'm', 'effective soil moisture storage capacity', scs_Se)
         call write_restart_cell_real4(ncid, cell_dimid, 'scs_P1',   'm', 'cumulative rainfall of the event', scs_P1)
         call write_restart_cell_real4(ncid, cell_dimid, 'scs_F1',   'm', 'cumulative infiltration of the event', scs_F1)
         call write_restart_cell_real4(ncid, cell_dimid, 'scs_S1',   'm', 'soil moisture storage capacity of the event', scs_S1)
         call write_restart_cell_real4(ncid, cell_dimid, 'scs_rain', '1', 'event ongoing (1) or not (0)', real(scs_rain, 4))
         call write_restart_cell_real4(ncid, cell_dimid, 'rain_T1',  'h', 'time without rain', rain_T1)
         !
      elseif (inftype == 'gai') then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'GA_sigma', '1', 'soil moisture deficit', GA_sigma)
         call write_restart_cell_real4(ncid, cell_dimid, 'GA_F',     'm', 'cumulative infiltration', GA_F)
         call write_restart_cell_real4(ncid, cell_dimid, 'rain_T1',  'h', 'time without rain', rain_T1)
         !
      elseif (inftype == 'hor') then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'rain_T1', 's', 'infiltration (negative) or recovery (positive) time', rain_T1)
         !
      elseif (inftype == 'bkt') then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'bucket_volume', 'm', 'bucket storage', bucket_volume)
         !
      endif
      !
      ! Cumulative rainfall and infiltration (the state of cna, and output)
      !
      if (allocated(cumprcp)) then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'cumprcp', 'm', 'cumulative rainfall', cumprcp)
         call write_restart_cell_real4(ncid, cell_dimid, 'cuminf',  'm', 'cumulative infiltration', cuminf)
         !
      endif
      !
      ! Cumulative injection of the urban drainage zones and cumulative drained volume per cell
      ! (output)
      !
      if (nr_urban_drainage_zones > 0) then
         !
         call write_restart_vector_real4(ncid, 'nr_urban_drainage_zones', 'urb_zone_cumulative_injection', 'm3', &
            'cumulative injection of the urban drainage zone', urb_zone_cumulative_injection)
         !
      endif
      !
      if (allocated(urban_drainage_cumulative_volume)) then
         !
         call write_restart_cell_real4(ncid, cell_dimid, 'urban_drainage_cumulative_volume', 'm3', &
            'cumulative urban drainage volume', urban_drainage_cumulative_volume)
         !
      endif
      !
      ! Wave makers: filter history of the mean flux and phases of the spectral signal
      !
      if (wavemaker) then
         !
         call write_restart_vector_real4(ncid, 'nr_wavemaker_points', 'wavemaker_uvmean', 'm2 s-1', &
            'filtered mean flux at the wave maker points', wavemaker_uvmean)
         call write_restart_vector_real4(ncid, 'nr_wavemaker_points', 'wavemaker_uvtrend', 'm2 s-1', &
            'trend of the filtered mean flux at the wave maker points', wavemaker_uvtrend)
         !
         if (wavemaker_spectrum .and. allocated(wavemaker_phi_ig)) then
            !
            call write_restart_vector_real4(ncid, 'nr_wavemaker_frequencies_ig', 'wavemaker_phi_ig', 'rad', &
               'phase of the infragravity wave components', wavemaker_phi_ig)
            !
         endif
         !
         if (wavemaker_spectrum .and. allocated(wavemaker_phi_inc)) then
            !
            call write_restart_vector_real4(ncid, 'nr_wavemaker_frequencies_inc', 'wavemaker_phi_inc', 'rad', &
               'phase of the incident wave components', wavemaker_phi_inc)
            !
         endif
         !
      endif
      !
      ! Structures of the drn and dkb files: gate opening, dike breach and discharge of the
      ! previous time step (relaxation)
      !
      if (nr_src_structures > 0) then
         !
         call write_restart_vector_real4(ncid, 'nr_src_structures', 'src_struc_fraction_open', '1', &
            'open fraction of the gate', src_struc_fraction_open)
         call write_restart_vector_real4(ncid, 'nr_src_structures', 'src_struc_breach_width', 'm', &
            'width of the dike breach', src_struc_breach_width)
         call write_restart_vector_real4(ncid, 'nr_src_structures', 'src_struc_breach_level', 'm', &
            'crest level of the dike breach', src_struc_breach_level)
         call write_restart_vector_real4(ncid, 'nr_src_structures', 'src_struc_q_now', 'm3 s-1', &
            'discharge of the structure in the last time step', src_struc_q_now)
         !
      endif
      !
      NF90(nf90_close(ncid))
      !
   end subroutine write_netcdf_restart_file
   !
   !
   function restart_dimension_length(ncid, dimension_name) result(dimension_length)
      !
      ! Length of a dimension in a netCDF restart file, -1 when the file does not have it.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: dimension_name
      integer                      :: dimension_length
      !
      integer :: dimid
      integer :: status
      !
      status = nf90_inq_dimid(ncid, dimension_name, dimid)
      !
      if (status == nf90_noerr) then
         !
         NF90(nf90_inquire_dimension(ncid, dimid, len = dimension_length))
         !
      else
         !
         dimension_length = -1
         !
      endif
      !
   end function restart_dimension_length
   !
   !
   function restart_variable_exists(ncid, varname) result(exists)
      !
      ! Whether a netCDF restart file holds a variable.
      !
      ! Called from: read_netcdf_restart_file, use_restart_variable (sfincs_initial_conditions)
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: varname
      logical                      :: exists
      !
      integer :: varid
      !
      exists = nf90_inq_varid(ncid, varname, varid) == nf90_noerr
      !
   end function restart_variable_exists
   !
   !
   function use_restart_variable(ncid, varname, used_in_run) result(use_it)
      !
      ! Whether to read a variable from a netCDF restart file: the run must use it and the file
      ! must hold it. A variable the run uses but the file lacks gives a warning (the state
      ! starts from its default value); a variable the file holds but the run does not use
      ! gives an info line.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: varname
      logical,          intent(in) :: used_in_run
      logical                      :: use_it
      !
      logical :: found
      !
      found = restart_variable_exists(ncid, varname)
      !
      if (used_in_run .and. .not. found) then
         !
         write(logstr,'(a,a,a)')'Warning : restart file does not contain ', trim(varname), ', it starts from its default value'
         call write_log(logstr, 1)
         !
      elseif (found .and. .not. used_in_run) then
         !
         write(logstr,'(a,a,a)')'Info    : restart file variable ', trim(varname), ' is not used in this run'
         call write_log(logstr, 0)
         !
      endif
      !
      use_it = used_in_run .and. found
      !
   end function use_restart_variable
   !
   !
   subroutine read_restart_cell_real4(ncid, varname, values)
      !
      ! Read a cell variable from a netCDF restart file (all cells of the grid) and map it to the
      ! active cells.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in)    :: ncid
      character(len=*), intent(in)    :: varname
      real*4,           intent(inout) :: values(np)
      !
      integer :: varid
      integer :: nm
      !
      real*4, dimension(:), allocatable :: values_full
      !
      allocate(values_full(quadtree_nr_points))
      !
      NF90(nf90_inq_varid(ncid, varname, varid))
      NF90(nf90_get_var(ncid, varid, values_full))
      !
      do nm = 1, np
         !
         values(nm) = values_full(index_quadtree_in_sfincs(nm))
         !
      enddo
      !
   end subroutine read_restart_cell_real4
   !
   !
   subroutine read_restart_cell_real8(ncid, varname, values)
      !
      ! Read a double precision cell variable from a netCDF restart file (all cells of the grid)
      ! and map it to the active cells.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in)    :: ncid
      character(len=*), intent(in)    :: varname
      real*8,           intent(inout) :: values(np)
      !
      integer :: varid
      integer :: nm
      !
      real*8, dimension(:), allocatable :: values_full
      !
      allocate(values_full(quadtree_nr_points))
      !
      NF90(nf90_inq_varid(ncid, varname, varid))
      NF90(nf90_get_var(ncid, varid, values_full))
      !
      do nm = 1, np
         !
         values(nm) = values_full(index_quadtree_in_sfincs(nm))
         !
      enddo
      !
   end subroutine read_restart_cell_real8
   !
   !
   subroutine read_restart_uv_real4(ncid, varname, values)
      !
      ! Read a uv point variable from a netCDF restart file.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in)    :: ncid
      character(len=*), intent(in)    :: varname
      real*4,           intent(inout) :: values(npuv)
      !
      integer :: varid
      !
      NF90(nf90_inq_varid(ncid, varname, varid))
      NF90(nf90_get_var(ncid, varid, values))
      !
   end subroutine read_restart_uv_real4
   !
   !
   subroutine read_restart_uv_int1(ncid, varname, values)
      !
      ! Read a one-byte integer uv point variable from a netCDF restart file.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in)    :: ncid
      character(len=*), intent(in)    :: varname
      integer*1,        intent(inout) :: values(npuv)
      !
      integer :: varid
      !
      NF90(nf90_inq_varid(ncid, varname, varid))
      NF90(nf90_get_var(ncid, varid, values))
      !
   end subroutine read_restart_uv_int1
   !
   !
   subroutine write_restart_cell_real4(ncid, dimid, varname, units, long_name, values)
      !
      ! Write a cell variable to a netCDF restart file, for all cells of the grid (fill value in
      ! inactive cells).
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      real*4,           intent(in) :: values(np)
      !
      integer :: varid
      integer :: nm
      !
      real*4, dimension(:), allocatable :: values_full
      !
      allocate(values_full(quadtree_nr_points))
      !
      values_full = restart_fill_value
      !
      do nm = 1, np
         !
         values_full(index_quadtree_in_sfincs(nm)) = values(nm)
         !
      enddo
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_FLOAT, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, '_FillValue', restart_fill_value))
      NF90(nf90_put_att(ncid, varid, 'units',      units))
      NF90(nf90_put_att(ncid, varid, 'long_name',  long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values_full))
      !
   end subroutine write_restart_cell_real4
   !
   !
   subroutine write_restart_cell_real8(ncid, dimid, varname, units, long_name, values)
      !
      ! Write a double precision cell variable to a netCDF restart file, for all cells of the
      ! grid (fill value in inactive cells).
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      real*8,           intent(in) :: values(np)
      !
      integer :: varid
      integer :: nm
      !
      real*8, dimension(:), allocatable :: values_full
      !
      allocate(values_full(quadtree_nr_points))
      !
      values_full = restart_fill_value_real8
      !
      do nm = 1, np
         !
         values_full(index_quadtree_in_sfincs(nm)) = values(nm)
         !
      enddo
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_DOUBLE, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, '_FillValue', restart_fill_value_real8))
      NF90(nf90_put_att(ncid, varid, 'units',      units))
      NF90(nf90_put_att(ncid, varid, 'long_name',  long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values_full))
      !
   end subroutine write_restart_cell_real8
   !
   !
   subroutine write_restart_uv_real4(ncid, dimid, varname, units, long_name, values)
      !
      ! Write a uv point variable to a netCDF restart file.
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      real*4,           intent(in) :: values(npuv)
      !
      integer :: varid
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_FLOAT, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, '_FillValue', restart_fill_value))
      NF90(nf90_put_att(ncid, varid, 'units',      units))
      NF90(nf90_put_att(ncid, varid, 'long_name',  long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values))
      !
   end subroutine write_restart_uv_real4
   !
   !
   subroutine write_restart_uv_int1(ncid, dimid, varname, units, long_name, values)
      !
      ! Write a one-byte integer uv point variable to a netCDF restart file.
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      integer*1,        intent(in) :: values(npuv)
      !
      integer :: varid
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_BYTE, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, 'units',     units))
      NF90(nf90_put_att(ncid, varid, 'long_name', long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values))
      !
   end subroutine write_restart_uv_int1
   !
   !
   subroutine write_restart_cell_int4(ncid, dimid, varname, long_name, values)
      !
      ! Write an integer cell variable to a netCDF restart file, for all cells of the grid (fill
      ! value in inactive cells).
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: long_name
      integer*4,        intent(in) :: values(np)
      !
      integer :: varid
      !
      integer*4, dimension(:), allocatable :: values_full
      !
      call cell_int4_on_grid(values, values_full)
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_INT, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, '_FillValue', restart_fill_value_int4))
      NF90(nf90_put_att(ncid, varid, 'long_name',  long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values_full))
      !
   end subroutine write_restart_cell_int4
   !
   !
   subroutine write_restart_uv_int4(ncid, dimid, varname, long_name, values)
      !
      ! Write an integer uv point variable to a netCDF restart file.
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      integer,          intent(in) :: dimid
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: long_name
      integer*4,        intent(in) :: values(npuv)
      !
      integer :: varid
      !
      NF90(nf90_redef(ncid))
      NF90(nf90_def_var(ncid, varname, NF90_INT, (/dimid/), varid))
      NF90(nf90_def_var_deflate(ncid, varid, 1, 1, nc_deflate_level))
      NF90(nf90_put_att(ncid, varid, 'long_name', long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values))
      !
   end subroutine write_restart_uv_int4
   !
   !
   subroutine cell_int4_on_grid(values, values_full)
      !
      ! Integer cell values of the active cells on all cells of the grid, with the fill value in
      ! the inactive cells.
      !
      ! Called from: write_restart_cell_int4, check_restart_grid (sfincs_initial_conditions)
      !
      use quadtree, only: quadtree_nr_points
      !
      implicit none
      !
      integer*4,                            intent(in)  :: values(np)
      integer*4, dimension(:), allocatable, intent(out) :: values_full
      !
      integer :: nm
      !
      allocate(values_full(quadtree_nr_points))
      !
      values_full = restart_fill_value_int4
      !
      do nm = 1, np
         !
         values_full(index_quadtree_in_sfincs(nm)) = values(nm)
         !
      enddo
      !
   end subroutine cell_int4_on_grid
   !
   !
   subroutine check_restart_grid(ncid)
      !
      ! Stop when a netCDF restart file was written for another grid or mask than the one of the
      ! model: the numbers of cells, active cells and uv points, the origin, spacing, rotation
      ! and size of the grid, the grid indices and refinement levels of the active cells (which
      ! also fix the mask) and the two cells of each uv point must all be the same.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer, intent(in) :: ncid
      !
      integer :: nr_cells
      integer :: nr_uv_points
      integer :: nr_active_cells
      integer :: status
      logical :: identical
      !
      integer*4, dimension(:), allocatable :: uv_cells
      !
      ! Numbers of cells, active cells and uv points
      !
      nr_cells     = restart_dimension_length(ncid, 'mesh2d_nFaces')
      nr_uv_points = restart_dimension_length(ncid, 'nuv')
      !
      status = nf90_get_att(ncid, nf90_global, 'nr_active_cells', nr_active_cells)
      !
      if (status /= nf90_noerr) then
         !
         nr_active_cells = -1
         !
      endif
      !
      if (nr_cells /= quadtree_nr_points .or. nr_active_cells /= np .or. nr_uv_points /= npuv) then
         !
         write(logstr,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)')'Error    : restart file has ', nr_cells, ' cells, ', nr_active_cells, &
            ' active cells and ', nr_uv_points, ' uv points, but the model has ', quadtree_nr_points, ', ', np, ' and ', npuv, ' !'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
      ! Grid geometry
      !
      identical = same_real4_attribute(ncid, 'x0', x0) .and. same_real4_attribute(ncid, 'y0', y0) .and. &
                  same_real4_attribute(ncid, 'dx', dx) .and. same_real4_attribute(ncid, 'dy', dy) .and. &
                  same_real4_attribute(ncid, 'rotation', rotation) .and. &
                  same_int4_attribute(ncid, 'nmax', nmax) .and. same_int4_attribute(ncid, 'mmax', mmax)
      !
      if (.not. identical) then
         !
         call stop_sfincs('Error    : restart file was written for a grid with another origin, spacing, rotation or size !', 1)
         !
      endif
      !
      ! Grid indices and refinement levels of the active cells
      !
      identical = same_cell_int4_variable(ncid, 'cell_n', z_index_z_n) .and. &
                  same_cell_int4_variable(ncid, 'cell_m', z_index_z_m) .and. &
                  same_cell_int4_variable(ncid, 'cell_level', int(z_flags_iref, 4))
      !
      if (.not. identical) then
         !
         call stop_sfincs('Error    : restart file was written for another grid or mask (active cells differ) !', 1)
         !
      endif
      !
      ! Cells of the uv points
      !
      allocate(uv_cells(npuv))
      !
      uv_cells  = index_quadtree_in_sfincs(uv_index_z_nm(1:npuv))
      identical = same_uv_int4_variable(ncid, 'uv_cell_1', uv_cells)
      !
      uv_cells  = index_quadtree_in_sfincs(uv_index_z_nmu(1:npuv))
      identical = identical .and. same_uv_int4_variable(ncid, 'uv_cell_2', uv_cells)
      !
      if (.not. identical) then
         !
         call stop_sfincs('Error    : restart file was written for another grid or mask (uv points differ) !', 1)
         !
      endif
      !
   end subroutine check_restart_grid
   !
   !
   function same_real4_attribute(ncid, attribute_name, model_value) result(same)
      !
      ! Whether a real global attribute of a netCDF restart file equals the value of the model.
      ! SFINCS stops when the attribute is missing.
      !
      ! Called from: check_restart_grid (sfincs_initial_conditions)
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: attribute_name
      real*4,           intent(in) :: model_value
      logical                      :: same
      !
      real*4 :: file_value
      !
      if (nf90_get_att(ncid, nf90_global, attribute_name, file_value) == nf90_noerr) then
         !
         same = file_value == model_value
         !
      else
         !
         call stop_sfincs('Error    : restart file does not contain the grid attribute ' // attribute_name // ' !', 1)
         !
         same = .false.
         !
      endif
      !
   end function same_real4_attribute
   !
   !
   function same_int4_attribute(ncid, attribute_name, model_value) result(same)
      !
      ! Whether an integer global attribute of a netCDF restart file equals the value of the
      ! model. SFINCS stops when the attribute is missing.
      !
      ! Called from: check_restart_grid (sfincs_initial_conditions)
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: attribute_name
      integer,          intent(in) :: model_value
      logical                      :: same
      !
      integer :: file_value
      !
      if (nf90_get_att(ncid, nf90_global, attribute_name, file_value) == nf90_noerr) then
         !
         same = file_value == model_value
         !
      else
         !
         call stop_sfincs('Error    : restart file does not contain the grid attribute ' // attribute_name // ' !', 1)
         !
         same = .false.
         !
      endif
      !
   end function same_int4_attribute
   !
   !
   function same_cell_int4_variable(ncid, varname, model_values) result(same)
      !
      ! Whether an integer cell variable of a netCDF restart file (all cells of the grid) equals
      ! the values of the active cells of the model, with the fill value in the inactive cells.
      ! SFINCS stops when the variable is missing.
      !
      ! Called from: check_restart_grid (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: varname
      integer*4,        intent(in) :: model_values(np)
      logical                      :: same
      !
      integer :: varid
      !
      integer*4, dimension(:), allocatable :: file_values
      integer*4, dimension(:), allocatable :: model_values_full
      !
      if (nf90_inq_varid(ncid, varname, varid) == nf90_noerr) then
         !
         allocate(file_values(quadtree_nr_points))
         NF90(nf90_get_var(ncid, varid, file_values))
         !
         call cell_int4_on_grid(model_values, model_values_full)
         !
         same = all(file_values == model_values_full)
         !
      else
         !
         call stop_sfincs('Error    : restart file does not contain the grid variable ' // varname // ' !', 1)
         !
         same = .false.
         !
      endif
      !
   end function same_cell_int4_variable
   !
   !
   function same_uv_int4_variable(ncid, varname, model_values) result(same)
      !
      ! Whether an integer uv point variable of a netCDF restart file equals the values of the
      ! model. SFINCS stops when the variable is missing.
      !
      ! Called from: check_restart_grid (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: varname
      integer*4,        intent(in) :: model_values(npuv)
      logical                      :: same
      !
      integer :: varid
      !
      integer*4, dimension(:), allocatable :: file_values
      !
      if (nf90_inq_varid(ncid, varname, varid) == nf90_noerr) then
         !
         allocate(file_values(npuv))
         NF90(nf90_get_var(ncid, varid, file_values))
         !
         same = all(file_values == model_values)
         !
      else
         !
         call stop_sfincs('Error    : restart file does not contain the grid variable ' // varname // ' !', 1)
         !
         same = .false.
         !
      endif
      !
   end function same_uv_int4_variable
   !
   !
   subroutine write_restart_vector_real4(ncid, dimension_name, varname, units, long_name, values)
      !
      ! Write a one-dimensional variable that is not on the cells or uv points (urban drainage
      ! zones, wave maker points or frequencies) to a netCDF restart file. The dimension is
      ! defined when the file does not have it yet.
      !
      ! Called from: write_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: dimension_name
      character(len=*), intent(in) :: varname
      character(len=*), intent(in) :: units
      character(len=*), intent(in) :: long_name
      real*4,           intent(in) :: values(:)
      !
      integer :: dimid
      integer :: varid
      !
      NF90(nf90_redef(ncid))
      !
      if (nf90_inq_dimid(ncid, dimension_name, dimid) /= nf90_noerr) then
         !
         NF90(nf90_def_dim(ncid, dimension_name, size(values), dimid))
         !
      endif
      !
      NF90(nf90_def_var(ncid, varname, NF90_FLOAT, (/dimid/), varid))
      NF90(nf90_put_att(ncid, varid, 'units',     units))
      NF90(nf90_put_att(ncid, varid, 'long_name', long_name))
      NF90(nf90_enddef(ncid))
      !
      NF90(nf90_put_var(ncid, varid, values))
      !
   end subroutine write_restart_vector_real4
   !
   !
   subroutine read_restart_vector_real4(ncid, varname, values)
      !
      ! Read a one-dimensional variable that is not on the cells or uv points from a netCDF
      ! restart file, with the length of its own dimension.
      !
      ! Called from: read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_ncinput, only: handle_err
      !
      implicit none
      !
      integer,                           intent(in)  :: ncid
      character(len=*),                  intent(in)  :: varname
      real*4, dimension(:), allocatable, intent(out) :: values
      !
      integer :: varid
      integer :: ndims
      integer :: dimids(1)
      integer :: length
      !
      NF90(nf90_inq_varid(ncid, varname, varid))
      NF90(nf90_inquire_variable(ncid, varid, ndims = ndims))
      !
      if (ndims /= 1) then
         !
         call stop_sfincs('Error    : restart file variable ' // varname // ' is not one-dimensional !', 1)
         !
      endif
      !
      NF90(nf90_inquire_variable(ncid, varid, dimids = dimids))
      NF90(nf90_inquire_dimension(ncid, dimids(1), len = length))
      !
      allocate(values(length))
      NF90(nf90_get_var(ncid, varid, values))
      !
   end subroutine read_restart_vector_real4
   !
   !
   subroutine check_restart_vector_size(varname, file_size, model_size)
      !
      ! Stop when a one-dimensional variable of a netCDF restart file has another size than the
      ! array of the model.
      !
      ! Called from: apply_restart_process_states (sfincs_initial_conditions)
      !
      implicit none
      !
      character(len=*), intent(in) :: varname
      integer,          intent(in) :: file_size
      integer,          intent(in) :: model_size
      !
      if (file_size /= model_size) then
         !
         write(logstr,'(a,a,a,i0,a,i0,a)')'Error    : restart file variable ', varname, ' has ', file_size, &
            ' values, but the model has ', model_size, ' !'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
   end subroutine check_restart_vector_size
   !
   !
   subroutine apply_restart_structure_state(varname, restart_values, model_values)
      !
      ! Set a state of the structures of the drn and dkb files from a netCDF restart file. SFINCS
      ! stops when the model has another number of structures.
      !
      ! Called from: apply_restart_process_states (sfincs_initial_conditions)
      !
      implicit none
      !
      character(len=*),                  intent(in)    :: varname
      real*4, dimension(:), allocatable, intent(inout) :: restart_values
      real*4, dimension(:), allocatable, intent(inout) :: model_values
      !
      integer :: model_size
      !
      if (.not. allocated(restart_values)) return
      !
      model_size = 0
      if (allocated(model_values)) model_size = size(model_values)
      !
      call check_restart_vector_size(varname, size(restart_values), model_size)
      !
      model_values = restart_values
      deallocate(restart_values)
      !
   end subroutine apply_restart_structure_state
   !
   !
   subroutine reset_restart_input()
      !
      ! Clear the states and times of a netCDF restart file that a previous initialization (BMI)
      ! read but did not apply, so that a run without a netCDF restart file does not use them.
      !
      ! Called from: set_initial_conditions (sfincs_initial_conditions)
      !
      implicit none
      !
      restart_time_read       = .false.
      restart_meteo_time_read = .false.
      !
      if (allocated(restart_uv))                               deallocate(restart_uv)
      if (allocated(restart_z_volume))                         deallocate(restart_z_volume)
      if (allocated(restart_storage_volume))                   deallocate(restart_storage_volume)
      if (allocated(restart_zs0))                              deallocate(restart_zs0)
      if (allocated(restart_zsderv))                           deallocate(restart_zsderv)
      if (allocated(restart_z_wetfrac))                        deallocate(restart_z_wetfrac)
      if (allocated(restart_zsm))                              deallocate(restart_zsm)
      if (allocated(restart_cumprcp))                          deallocate(restart_cumprcp)
      if (allocated(restart_cuminf))                           deallocate(restart_cuminf)
      if (allocated(restart_bucket_volume))                    deallocate(restart_bucket_volume)
      if (allocated(restart_urb_zone_cumulative_injection))    deallocate(restart_urb_zone_cumulative_injection)
      if (allocated(restart_urban_drainage_cumulative_volume)) deallocate(restart_urban_drainage_cumulative_volume)
      if (allocated(restart_wavemaker_uvmean))                 deallocate(restart_wavemaker_uvmean)
      if (allocated(restart_wavemaker_uvtrend))                deallocate(restart_wavemaker_uvtrend)
      if (allocated(restart_wavemaker_phi_ig))                 deallocate(restart_wavemaker_phi_ig)
      if (allocated(restart_wavemaker_phi_inc))                deallocate(restart_wavemaker_phi_inc)
      if (allocated(restart_src_struc_fraction_open))          deallocate(restart_src_struc_fraction_open)
      if (allocated(restart_src_struc_breach_width))           deallocate(restart_src_struc_breach_width)
      if (allocated(restart_src_struc_breach_level))           deallocate(restart_src_struc_breach_level)
      if (allocated(restart_src_struc_q_now))                  deallocate(restart_src_struc_q_now)
      !
   end subroutine reset_restart_input
   !
end module sfincs_initial_conditions
