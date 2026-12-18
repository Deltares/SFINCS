#define NF90(nf90call) call handle_err(nf90call,__FILE__,__LINE__)   
module sfincs_ncinput
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! netCDF input: FEWS-compatible boundary, discharge and meteo files, and generic readers
   ! for variables stored on the quadtree mesh.
   !
   ! Subroutines / functions:
   !
   !   read_netcdf_boundary_data()
   !     Read the water level boundary points and time series from a FEWS-compatible netCDF
   !     file.
   !     Called from: read_boundary_data (sfincs_boundaries)
   !
   !   read_netcdf_discharge_data(netsrcdisfile, nr_discharge_points)
   !     Read the river discharge points and time series from a FEWS-compatible netCDF file.
   !     Called from: initialize_discharges (sfincs_discharges)
   !
   !   read_netcdf_storage_volume()
   !     Empty placeholder for reading the storage volume.
   !     Called from: not called (currently unused)
   !
   !   read_netcdf_quadtree_get_dimension(ncfile, varname, var)
   !     Return the size of a dimension in a quadtree netCDF file.
   !     Called from: initialize_vegetation (sfincs_vegetation)
   !
   !   open_netcdf_quadtree_file(ncfile, nrcells)
   !     Open a quadtree-format netCDF input file and return its number of cells.
   !     Called from: open_netcdf_quadtree_variable (sfincs_ncinput)
   !
   !   open_netcdf_quadtree_variable(ncfile, varname)
   !     Open a quadtree-format netCDF input file, check its number of cells and look up a
   !     variable in it.
   !     Called from: read_netcdf_quadtree_values (sfincs_ncinput),
   !       read_netcdf_quadtree_integer (sfincs_ncinput)
   !
   !   read_netcdf_quadtree_values(ncfile, varname, nlayers, values)
   !     Read a real*4 variable (1D, or 2D with layers) on all quadtree cells, without mapping.
   !     Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
   !       read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
   !       initialize_vegetation (sfincs_vegetation),
   !       read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
   !
   !   read_netcdf_quadtree_to_sfincs(ncfile, varname, var)
   !     Read a real*4 cell variable from a quadtree netCDF file and map it to the active
   !     SFINCS cells. Stops if the variable has NaN values in active cells.
   !     Called from: initialize_roughness (sfincs_domain),
   !       initialize_storage_volume (sfincs_domain),
   !       initialize_bucket_model (sfincs_infiltration),
   !       initialize_infiltration_r2d (sfincs_infiltration),
   !       read_infiltration_field (sfincs_infiltration)
   !
   !   read_netcdf_quadtree_to_sfincs_real8(ncfile, varname, var)
   !     Read a real*8 cell variable from a quadtree netCDF file and map it to the active
   !     SFINCS cells. Stops if the variable has NaN values in active cells.
   !     Called from: set_initial_conditions (sfincs_initial_conditions)
   !
   !   is_nan_real4(x)
   !     True if a real*4 value is NaN (bit-pattern test).
   !     Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
   !       read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
   !       read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
   !
   !   stop_on_nan_values(ncfile, varname, nr_nan, cells)
   !     Stop SFINCS if a quadtree netCDF input variable has NaN values in the used cells.
   !     Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
   !       read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
   !       read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
   !
   !   read_netcdf_quadtree_integer(ncfile, varname, var)
   !     Read an integer variable on all quadtree cells, without mapping.
   !     Called from: initialize_vegetation (sfincs_vegetation)
   !
   !   read_netcdf_flag_meanings(ncfile, varname, flag_values, flag_meanings, nflags)
   !     Read the CF flag_values and flag_meanings attributes of a netCDF variable.
   !     Called from: initialize_vegetation (sfincs_vegetation)
   !
   !   read_netcdf_amuv_data()
   !     Read gridded wind (u, v) from a netCDF file.
   !     Called from: read_meteo_data (sfincs_meteo)
   !
   !   read_netcdf_amp_data()
   !     Read gridded atmospheric pressure from a netCDF file.
   !     Called from: read_meteo_data (sfincs_meteo)
   !
   !   read_netcdf_ampr_data()
   !     Read gridded precipitation from a netCDF file.
   !     Called from: read_meteo_data (sfincs_meteo)
   !
   !   read_netcdf_spw_data()
   !     Read spiderweb (tropical cyclone) data from a netCDF file.
   !     Called from: read_meteo_data (sfincs_meteo)
   !
   !   handle_err(status, file, line)
   !     Report a netCDF error with file name and line number.
   !     Called from: the NF90 preprocessor macro, used throughout this module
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
   use netcdf       
   use sfincs_spiderweb
   use sfincs_log
   !
   implicit none
   !
   type net_type_bndbzsbzi
       integer :: ncid
       integer :: points_dimid
       integer :: time_dimid
       integer :: x_varid, y_varid
       integer :: time_varid, zs_varid, zi_varid
   end type
   type net_type_srcdis
       integer :: ncid
       integer :: points_dimid
       integer :: time_dimid
       integer :: x_varid, y_varid
       integer :: time_varid, q_varid
   end type
   type net_type_amuv
       integer :: ncid
       integer :: ncols_dimid, nrows_dimid
       integer :: time_dimid
       integer :: wx_varid, wy_varid
       integer :: time_varid
       integer :: wu_varid, wv_varid      
   end type   
   type net_type_amp
       integer :: ncid
       integer :: ncols_dimid, nrows_dimid
       integer :: time_dimid
       integer :: px_varid, py_varid
       integer :: time_varid
       integer :: patm_varid     
   end type      
   type net_type_ampr
       integer :: ncid
       integer :: ncols_dimid, nrows_dimid
       integer :: time_dimid
       integer :: px_varid, py_varid
       integer :: time_varid
       integer :: prcp_varid     
   end type    
   type net_type_spw
       integer :: ncid
       integer :: ncols_dimid, nrows_dimid
       integer :: time_dimid
       integer :: time_varid
       integer :: range_varid,azimuth_varid
       integer :: xeye_varid, yeye_varid, peye_varid
       integer :: wind_x_varid, wind_y_varid, pressure_varid, precip_varid
   end type      
   type net_type_vol
       integer :: ncid
       integer :: np_dimid
       integer :: vol_varid
   end type
   type net_type_generic
       integer :: ncid
       integer :: np_dimid
       integer :: gen_varid
   end type   
   !
   type(net_type_bndbzsbzi) :: net_file_bndbzsbzi        
   type(net_type_srcdis)    :: net_file_srcdis        
   type(net_type_amuv)      :: net_file_amuv     
   type(net_type_amp)       :: net_file_amp 
   type(net_type_ampr)      :: net_file_ampr              
   type(net_type_spw)       :: net_file_spw              
   type(net_type_vol)       :: net_file_vol  
   type(net_type_generic)   :: net_file_generic                

   contains   
   
   subroutine read_netcdf_boundary_data()
   !
   ! Read the water level boundary points and time series from a FEWS-compatible netCDF
   ! file.
   !
   ! Called from: read_boundary_data (sfincs_boundaries)
   !
   use sfincs_date   
   use netcdf
   use sfincs_data   
   !
   implicit none   
   !
   ! Variable names for Fews compatible netcdf input
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname = 'time'
   character (len=256), parameter :: zs_varname   = 'zs'
   character (len=256), parameter :: zi_varname   = 'zi'
   character (len=256), parameter :: units        = 'units'
   integer                        :: status
   !
   real*8, dimension(:), allocatable :: time_nc   ! netcdf time as read (real*8 to keep fractional units)
   !
   !   if (crsgeo) then
   !      x_varname    = 'lon'
   !      y_varname    = 'lat'
   !   else
   x_varname    = 'x'
   y_varname    = 'y'
   !   endif
   !
   call write_log('Info    : reading FEWS compatible netcdf type water level boundaries (bnd, bzs, bzi)...', 0)
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netbndbzsbzifile), NF90_CLOBBER, net_file_bndbzsbzi%ncid))
   !          
   ! Get dimensions id's: time, stations      
   NF90(nf90_inq_dimid(net_file_bndbzsbzi%ncid, "time", net_file_bndbzsbzi%time_dimid))
   NF90(nf90_inq_dimid(net_file_bndbzsbzi%ncid, "stations", net_file_bndbzsbzi%points_dimid))
   !
   ! Get dimensions sizes: time, stations      
   NF90(nf90_inquire_dimension(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%time_dimid, len = ntbnd))   !nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%points_dimid, len = nbnd))  !nr of boundary points     
   !
   ! Get variable id's
   NF90(nf90_inq_varid(net_file_bndbzsbzi%ncid, x_varname, net_file_bndbzsbzi%x_varid) )  ! Has to be in the same UTM zone as SFINCS grid
   NF90(nf90_inq_varid(net_file_bndbzsbzi%ncid, y_varname, net_file_bndbzsbzi%y_varid) )
   NF90(nf90_inq_varid(net_file_bndbzsbzi%ncid, time_varname, net_file_bndbzsbzi%time_varid) )
   NF90(nf90_inq_varid(net_file_bndbzsbzi%ncid, zs_varname, net_file_bndbzsbzi%zs_varid) )    
   !
   ! zi is optional — query without the NF90 error macro so absence is not treated as an error
   !
   bziwaves = .true.
   !
   status = nf90_inq_varid(net_file_bndbzsbzi%ncid, zi_varname, net_file_bndbzsbzi%zi_varid)
   !
   if (status /= nf90_noerr) then
      !
      bziwaves = .false.   ! turn off flag
      !
      call write_log('Info    : no zi variable in netbndbzsbzifile; bziwaves disabled.', 0)
      !
   endif
   !
   ! Allocate variables   
   allocate(x_bnd(nbnd))
   allocate(y_bnd(nbnd)) 
   allocate(t_bnd(ntbnd))
   allocate(time_nc(ntbnd))
   allocate(zs_bnd(nbnd,ntbnd))
   allocate(zst_bnd(nbnd))
   !
   ! Read values
   NF90(nf90_get_var(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%x_varid, x_bnd(:)) )
   NF90(nf90_get_var(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%y_varid, y_bnd(:)) )
   NF90(nf90_get_var(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%time_varid, time_nc(:)) )
   NF90(nf90_get_var(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%zs_varid, zs_bnd(:,:)) )   
   !   
   if (bziwaves) then     ! Allocate and read if bzi data is present      
      !      
      allocate(zsi_bnd(nbnd,ntbnd))
      allocate(zsit_bnd(nbnd))
      !      
      NF90(nf90_get_var(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%zi_varid, zsi_bnd(:,:)) )
      !
   endif      
   !
   ! Read time attribute
   NF90(nf90_get_att(net_file_bndbzsbzi%ncid, net_file_bndbzsbzi%time_varid, UNITS, treftimefews))
   !      
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   t_bnd = convert_fewsdate(time_nc, ntbnd, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_bndbzsbzi%ncid))
   ! 
   end subroutine

   
   
   subroutine read_netcdf_discharge_data(netsrcdisfile, nr_discharge_points)
   !
   ! Read FEWS-compatible netCDF river-discharge input. netsrcdisfile is
   ! passed in rather than pulled from a module to avoid a circular
   ! dependency (the owning module sfincs_discharges `use`s this module
   ! for the procedure).
   !
   ! Input:
   !   netsrcdisfile       : name of the netCDF discharge file
   !
   ! Output:
   !   nr_discharge_points : number of discharge points in the file
   !
   ! Called from: initialize_discharges (sfincs_discharges)
   !
   use sfincs_date
   use netcdf
   use sfincs_data
   !
   implicit none
   !
   character(len=*), intent(in)  :: netsrcdisfile
   integer,          intent(out) :: nr_discharge_points
   !
   ! Variable names for Fews compatible netcdf input
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname = 'time'
   character (len=256), parameter :: q_varname    = 'discharge'
   character (len=256), parameter :: units        = 'units'
   !
   real*8, dimension(:), allocatable :: time_nc   ! netcdf time as read (real*8 to keep fractional units)
   !
   !   if (crsgeo) then
   !      x_varname    = 'lon'
   !      y_varname    = 'lat'  
   !   else
   x_varname    = 'x'
   y_varname    = 'y'  
   !   endif   
   !
   call write_log('Reading FEWS compatible netcdf type discharges', 0)
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netsrcdisfile), NF90_CLOBBER, net_file_srcdis%ncid))
   !          
   ! Get dimensions id's: time, stations      
   NF90(nf90_inq_dimid(net_file_srcdis%ncid, "time", net_file_srcdis%time_dimid))
   NF90(nf90_inq_dimid(net_file_srcdis%ncid, "stations", net_file_srcdis%points_dimid))
   !
   ! Get dimensions sizes: time, stations      
   NF90(nf90_inquire_dimension(net_file_srcdis%ncid, net_file_srcdis%time_dimid,   len = ntsrc))   !nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_srcdis%ncid, net_file_srcdis%points_dimid, len = nr_discharge_points))  !nr of discharge points
   !
   ! Get variable id's
   NF90(nf90_inq_varid(net_file_srcdis%ncid, x_varname,    net_file_srcdis%x_varid) )  ! Has to be in the same UTM zone as SFINCS grid
   NF90(nf90_inq_varid(net_file_srcdis%ncid, y_varname,    net_file_srcdis%y_varid) )
   NF90(nf90_inq_varid(net_file_srcdis%ncid, time_varname, net_file_srcdis%time_varid) )
   NF90(nf90_inq_varid(net_file_srcdis%ncid, q_varname,    net_file_srcdis%q_varid) )    
   !
   ! Allocate variables   
   allocate(xsrc(nr_discharge_points))
   allocate(ysrc(nr_discharge_points))
   allocate(tsrc(ntsrc))
   allocate(time_nc(ntsrc))
   allocate(qsrc_ts(nr_discharge_points,ntsrc))
   !
   ! Read values
   NF90(nf90_get_var(net_file_srcdis%ncid, net_file_srcdis%x_varid,    xsrc(:)) )
   NF90(nf90_get_var(net_file_srcdis%ncid, net_file_srcdis%y_varid,    ysrc(:)) )
   NF90(nf90_get_var(net_file_srcdis%ncid, net_file_srcdis%time_varid, time_nc(:)) )
   NF90(nf90_get_var(net_file_srcdis%ncid, net_file_srcdis%q_varid,    qsrc_ts(:,:)) )
   !   
   ! Read time attribute
   !
   NF90(nf90_get_att(net_file_srcdis%ncid, net_file_srcdis%time_varid, UNITS, treftimefews))
   !      
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   !
   tsrc = convert_fewsdate(time_nc, ntsrc, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_srcdis%ncid))
   ! 
   end subroutine


   subroutine read_netcdf_storage_volume()
   !
   ! Empty placeholder for reading the storage volume.
   !
   ! Called from: not called (currently unused)
   !
   !use netcdf
   use sfincs_data
   use quadtree
   !
   implicit none   
   !

   ! 
   end subroutine
   
   subroutine read_netcdf_quadtree_get_dimension(ncfile, varname, var)
   !
   ! Return the size of a dimension in a quadtree netCDF file.
   !
   ! Input:
   !   ncfile  : name of the netCDF file
   !   varname : name of the dimension in the file
   !
   ! Input/output:
   !   var     : size of the dimension
   !
   ! Called from: initialize_vegetation (sfincs_vegetation)
   !
   ! For instance: vegetationfile, nsec, vegetation_vertical_segments
   !
   use netcdf
   use sfincs_data
   use quadtree
   !
   implicit none   
   !
   integer :: nm, ip, nrcells, status
   !
   character*256 :: ncfile   
   character*256 :: varname  
   !
   integer, intent(inout)       :: var ! variable that we are mapping to
   !
   real*4, dimension(:), allocatable :: vartmp
   !
   ! Open netcdf file
   !
   NF90(nf90_open(trim(ncfile), NF90_CLOBBER, net_file_generic%ncid))
   !
   ! Get dimensions id's: nr points  
   !
   NF90(nf90_inq_dimid(net_file_generic%ncid, varname, net_file_generic%np_dimid))
   !
   ! Get dimensions sizes    
   !
   status = nf90_inquire_dimension(net_file_generic%ncid, net_file_generic%np_dimid, len = var)
   !
   ! Stop SFINCS if wanted variable was not found
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a,a,a)')'Error    : netcdf input file ',trim(ncfile),' does not contain needed variable: ',trim(varname),' !'       
       call stop_sfincs(trim(logstr), 1)
   endif
   !   
   NF90(nf90_close(net_file_generic%ncid))       
   ! 
   end subroutine   
   
   subroutine open_netcdf_quadtree_file(ncfile, nrcells)
   !
   ! Open a quadtree-format netcdf input file (e.g. inffile, volfile)
   ! into net_file_generic and return its number of cells (dimension mesh2d_nFaces).
   ! Stops SFINCS with a clear message if the file cannot be opened as netcdf
   ! (e.g. a legacy binary file) or does not contain the mesh2d_nFaces dimension.
   !
   ! Input:
   !   ncfile  : name of the netCDF file
   !
   ! Output:
   !   nrcells : number of cells in the file (dimension mesh2d_nFaces)
   !
   ! Called from: open_netcdf_quadtree_variable (sfincs_ncinput)
   !
   use netcdf
   use sfincs_error
   !
   implicit none
   !
   character*256, intent(in) :: ncfile
   integer, intent(out)      :: nrcells
   !
   integer :: status
   !
   status = nf90_open(trim(ncfile), NF90_NOWRITE, net_file_generic%ncid)
   !
   if (status /= nf90_noerr) then
      write(logstr,'(a,a,a,a)')'Error    : could not open ', trim(ncfile), ' as netcdf file: ', trim(nf90_strerror(status))
      call stop_sfincs(trim(logstr), 1)
   endif
   !
   status = nf90_inq_dimid(net_file_generic%ncid, "mesh2d_nFaces", net_file_generic%np_dimid)
   !
   if (status /= nf90_noerr) then
      write(logstr,'(a,a,a)')'Error    : netcdf input file ', trim(ncfile), ' does not contain dimension mesh2d_nFaces !'
      call stop_sfincs(trim(logstr), 1)
   endif
   !
   NF90(nf90_inquire_dimension(net_file_generic%ncid, net_file_generic%np_dimid, len = nrcells))
   !
   end subroutine


   subroutine open_netcdf_quadtree_variable(ncfile, varname)
      !
      ! Open a quadtree-format netCDF input file and look up a variable in it, into
      ! net_file_generic. Stops SFINCS with a clear message if the file is not a valid quadtree
      ! netCDF file, its number of cells differs from the quadtree grid, or the variable is
      ! missing. The caller reads the variable and closes the file.
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !
      ! Called from: read_netcdf_quadtree_values (sfincs_ncinput),
      !   read_netcdf_quadtree_integer (sfincs_ncinput)
      !
      use netcdf
      use sfincs_error
      use quadtree
      !
      implicit none
      !
      character*256, intent(in) :: ncfile
      character*256, intent(in) :: varname
      !
      integer                   :: nrcells, status
      !
      ! Open netcdf file and get nr of cells (stops with a clear message if not a valid quadtree netcdf file)
      !
      call open_netcdf_quadtree_file(ncfile, nrcells)
      !
      ! Check that number of values matches quadtree_nr_points (all quadtree cells, not just the active ones)
      !
      if (nrcells /= quadtree_nr_points) then
         !
         write(logstr,*)'Error    : netcdf input file ', trim(ncfile), ' contains: ', nrcells, 'input points, while expected is: ', quadtree_nr_points, ' as in sfincs.nc quadtree grid'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
      status = nf90_inq_varid(net_file_generic%ncid, varname, net_file_generic%gen_varid)
      !
      ! Stop SFINCS if wanted variable was not found
      !
      if (status /= nf90_noerr) then
         !
         write(logstr,'(a,a,a,a,a)')'Error    : netcdf input file ', trim(ncfile), ' does not contain needed variable: ', trim(varname), ' !'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
   end subroutine open_netcdf_quadtree_variable
   !
   !
   subroutine read_netcdf_quadtree_values(ncfile, varname, nlayers, values)
      !
      ! Read a real*4 variable on all quadtree cells from a quadtree netCDF file, without
      ! mapping to a model mesh. The variable is either 1D (mesh2d_nFaces, nlayers = 1) or 2D
      ! with one extra dimension of length nlayers (e.g. nsec), in either dimension order.
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !   nlayers : expected length of the extra dimension (1 for a 1D variable)
      !
      ! Output:
      !   values  : values on all quadtree cells, per layer
      !
      ! Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
      !   read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
      !   initialize_vegetation (sfincs_vegetation),
      !   read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
      !
      use netcdf
      use sfincs_error
      use quadtree
      !
      implicit none
      !
      character*256, intent(in)                                    :: ncfile
      character*256, intent(in)                                    :: varname
      integer, intent(in)                                          :: nlayers
      real*4, dimension(quadtree_nr_points, nlayers), intent(out)  :: values
      !
      integer                                                      :: ndims, nlay_file
      integer, dimension(nf90_max_var_dims)                        :: dimids
      real*4, dimension(:,:), allocatable                          :: vartmp
      !
      call open_netcdf_quadtree_variable(ncfile, varname)
      !
      NF90(nf90_inquire_variable(net_file_generic%ncid, net_file_generic%gen_varid, ndims = ndims, dimids = dimids))
      !
      if (ndims == 1 .and. nlayers == 1) then
         !
         ! The only dimension must be mesh2d_nFaces, not another dimension of the same length
         !
         if (dimids(1) /= net_file_generic%np_dimid) then
            !
            write(logstr,'(a,a,a,a,a)')'variable ', trim(varname), ' in netcdf input file ', trim(ncfile), &
                                       ' does not have dimension mesh2d_nFaces !'
            call stop_sfincs(trim(logstr), 1)
            !
         endif
         !
         NF90(nf90_get_var(net_file_generic%ncid, net_file_generic%gen_varid, values(:, 1)))
         !
      elseif (ndims == 2) then
         !
         ! Note: dimids are in Fortran order (fastest varying first)
         !
         if (dimids(1) == net_file_generic%np_dimid) then
            !
            NF90(nf90_inquire_dimension(net_file_generic%ncid, dimids(2), len = nlay_file))
            !
         else
            !
            NF90(nf90_inquire_dimension(net_file_generic%ncid, dimids(1), len = nlay_file))
            !
         endif
         !
         if (nlay_file /= nlayers) then
            !
            write(logstr,'(a,a,a,a,a,i0,a,i0)')'Error    : variable ', trim(varname), ' in netcdf input file ', trim(ncfile), ' has ', nlay_file, ' layers, while expected is: ', nlayers
            call stop_sfincs(trim(logstr), 1)
            !
         endif
         !
         if (dimids(1) == net_file_generic%np_dimid) then
            !
            ! Stored as (nlayers, mesh2d_nFaces) in C order
            !
            NF90(nf90_get_var(net_file_generic%ncid, net_file_generic%gen_varid, values))
            !
         elseif (dimids(2) == net_file_generic%np_dimid) then
            !
            ! Stored as (mesh2d_nFaces, nlayers) in C order
            !
            allocate(vartmp(nlayers, quadtree_nr_points))
            !
            NF90(nf90_get_var(net_file_generic%ncid, net_file_generic%gen_varid, vartmp))
            !
            values = transpose(vartmp)
            !
            deallocate(vartmp)
            !
         else
            !
            write(logstr,'(a,a,a,a,a)')'Error    : variable ', trim(varname), ' in netcdf input file ', trim(ncfile), ' does not have dimension mesh2d_nFaces !'
            call stop_sfincs(trim(logstr), 1)
            !
         endif
         !
      else
         !
         write(logstr,'(a,a,a,a,a,i0,a)')'Error    : variable ', trim(varname), ' in netcdf input file ', trim(ncfile), ' has an unexpected shape (', ndims, ' dimensions) !'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
      NF90(nf90_close(net_file_generic%ncid))
      !
   end subroutine read_netcdf_quadtree_values
   !
   !
   subroutine read_netcdf_quadtree_to_sfincs(ncfile, varname, var)
      !
      ! Read a real*4 cell variable from a quadtree netCDF file and map it to the active SFINCS
      ! cells.
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !
      ! Input/output:
      !   var     : values in the active SFINCS cells
      !
      ! Called from: initialize_roughness (sfincs_domain),
      !   initialize_storage_volume (sfincs_domain),
      !   initialize_bucket_model (sfincs_infiltration),
      !   initialize_infiltration_r2d (sfincs_infiltration),
      !   read_infiltration_field (sfincs_infiltration)
      !
      ! For instance: storage_volume.nc, vol, storage_volume
      !
      use sfincs_data
      use quadtree
      !
      implicit none
      !
      character*256, intent(in)            :: ncfile
      character*256, intent(in)            :: varname
      real*4, dimension(np), intent(inout) :: var
      !
      integer                              :: nm, ip, nr_nan
      real*4, dimension(:,:), allocatable  :: vartmp
      !
      allocate(vartmp(quadtree_nr_points, 1))
      !
      call read_netcdf_quadtree_values(ncfile, varname, 1, vartmp)
      !
      ! Map quadtree to sfincs variable, and count NaN values in active cells (NaN outside the
      ! active cells is allowed)
      !
      nr_nan = 0
      !
      do ip = 1, quadtree_nr_points
         !
         nm = index_sfincs_in_quadtree(ip)
         !
         if (nm > 0) then
            !
            var(nm) = vartmp(ip, 1)
            !
            if (is_nan_real4(vartmp(ip, 1))) nr_nan = nr_nan + 1
            !
         endif
         !
      enddo
      !
      deallocate(vartmp)
      !
      call stop_on_nan_values(ncfile, varname, nr_nan, 'active cells')
      !
   end subroutine read_netcdf_quadtree_to_sfincs
   !
   !
   subroutine read_netcdf_quadtree_to_sfincs_real8(ncfile, varname, var)
      !
      ! Read a real*8 cell variable from a quadtree netCDF file and map it to the active SFINCS
      ! cells (values are read as real*4).
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !
      ! Input/output:
      !   var     : values in the active SFINCS cells
      !
      ! Called from: set_initial_conditions (sfincs_initial_conditions)
      !
      use sfincs_data
      use quadtree
      !
      implicit none
      !
      character*256, intent(in)            :: ncfile
      character*256, intent(in)            :: varname
      real*8, dimension(np), intent(inout) :: var
      !
      integer                              :: nm, ip, nr_nan
      real*4, dimension(:,:), allocatable  :: vartmp
      !
      allocate(vartmp(quadtree_nr_points, 1))
      !
      call read_netcdf_quadtree_values(ncfile, varname, 1, vartmp)
      !
      ! Map quadtree to sfincs variable, and count NaN values in active cells (NaN outside the
      ! active cells is allowed)
      !
      nr_nan = 0
      !
      do ip = 1, quadtree_nr_points
         !
         nm = index_sfincs_in_quadtree(ip)
         !
         if (nm > 0) then
            !
            var(nm) = vartmp(ip, 1)
            !
            if (is_nan_real4(vartmp(ip, 1))) nr_nan = nr_nan + 1
            !
         endif
         !
      enddo
      !
      deallocate(vartmp)
      !
      call stop_on_nan_values(ncfile, varname, nr_nan, 'active cells')
      !
   end subroutine read_netcdf_quadtree_to_sfincs_real8
   !
   !
   elemental logical function is_nan_real4(x)
      !
      ! True if x is NaN. NaN is detected from the bit pattern (exponent all ones, non-zero
      ! mantissa), so the test does not depend on floating-point compiler settings and does not
      ! need ieee_arithmetic (which gives a link error in the Visual Studio ifx build).
      !
      ! Input:
      !   x : real*4 value
      !
      ! Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
      !   read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
      !   read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
      !
      implicit none
      !
      real*4, intent(in)            :: x
      !
      integer*4, parameter          :: sign_off = 2147483647 ! Z'7FFFFFFF', all bits except the sign bit
      integer*4, parameter          :: exp_ones = 2139095040 ! Z'7F800000', exponent all ones (infinity)
      !
      is_nan_real4 = iand(transfer(x, 0_4), sign_off) > exp_ones
      !
   end function is_nan_real4
   !
   !
   subroutine stop_on_nan_values(ncfile, varname, nr_nan, cells)
      !
      ! Stop SFINCS with a clear message if a variable read from a quadtree netCDF file contains
      ! NaN values in the cells or nodes that the model uses (NaN elsewhere is allowed).
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !   nr_nan  : number of NaN values found in the used cells or nodes
      !   cells   : description of those cells or nodes, used in the message
      !
      ! Called from: read_netcdf_quadtree_to_sfincs (sfincs_ncinput),
      !   read_netcdf_quadtree_to_sfincs_real8 (sfincs_ncinput),
      !   read_netcdf_quadtree_to_snapwave (snapwave_ncinput)
      !
      use sfincs_error
      !
      implicit none
      !
      character*256, intent(in)    :: ncfile
      character*256, intent(in)    :: varname
      integer, intent(in)          :: nr_nan
      character(len=*), intent(in) :: cells
      !
      if (nr_nan > 0) then
         !
         write(logstr,'(a,a,a,a,a,i0,a,a,a)')'netcdf input file ', trim(ncfile), ' variable ', trim(varname), &
                                             ' contains ', nr_nan, ' NaN values in ', cells, ' !'
         call stop_sfincs(trim(logstr), 1)
         !
      endif
      !
   end subroutine stop_on_nan_values
   !
   !
   subroutine read_netcdf_quadtree_integer(ncfile, varname, var)
      !
      ! Read a 1D integer variable on all quadtree cells from a quadtree netCDF file, without
      ! mapping to a model mesh.
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !
      ! Output:
      !   var     : values on all quadtree cells
      !
      ! Called from: initialize_vegetation (sfincs_vegetation)
      !
      use netcdf
      use quadtree
      !
      implicit none
      !
      character*256, intent(in)                          :: ncfile
      character*256, intent(in)                          :: varname
      integer, dimension(quadtree_nr_points), intent(out) :: var
      !
      call open_netcdf_quadtree_variable(ncfile, varname)
      !
      NF90(nf90_get_var(net_file_generic%ncid, net_file_generic%gen_varid, var))
      !
      NF90(nf90_close(net_file_generic%ncid))
      !
   end subroutine read_netcdf_quadtree_integer


   subroutine read_netcdf_flag_meanings(ncfile, varname, flag_values, flag_meanings, nflags)
   ! Read CF convention flag_values (integer array) and flag_meanings (space-separated string)
   ! attributes from a NetCDF variable and return them as separate arrays.
   !
   ! Input:
   !   ncfile        : name of the netCDF file
   !   varname       : name of the variable in the file
   !
   ! Output:
   !   flag_values   : flag_values attribute
   !   flag_meanings : flag_meanings attribute, one entry per flag
   !   nflags        : number of flags
   !
   ! Called from: initialize_vegetation (sfincs_vegetation)
   !
   use netcdf
   use sfincs_error
   use sfincs_log
   !
   implicit none
   !
   character*256, intent(in)                             :: ncfile
   character*256, intent(in)                             :: varname
   integer,            allocatable, intent(out)          :: flag_values(:)
   character(len=64),  allocatable, intent(out)          :: flag_meanings(:)
   integer,                         intent(out)          :: nflags
   !
   integer            :: ncid, varid, status, att_len
   character(len=4096) :: meanings_str
   integer            :: i, istart, itype
   !
   ! Open file in read-only mode
   !
   status = nf90_open(trim(ncfile), NF90_NOWRITE, ncid)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a)')'Error    : cannot open NetCDF file ', trim(ncfile), ' !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   status = nf90_inq_varid(ncid, trim(varname), varid)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a,a,a)')'Error    : NetCDF file ',trim(ncfile), &
           ' does not contain variable: ',trim(varname),' !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   ! flag_values: CF attribute giving the integer id for each type; its length is nflags
   !
   status = nf90_inquire_attribute(ncid, varid, 'flag_values', len=nflags)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a)')'Error    : variable ',trim(varname), &
           ' in vegetation NetCDF has no flag_values attribute !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   allocate(flag_values(nflags))
   status = nf90_get_att(ncid, varid, 'flag_values', flag_values)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a)')'Error    : cannot read flag_values attribute from variable ', &
           trim(varname), ' !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   ! flag_meanings: CF attribute with space-separated type names
   !
   status = nf90_inquire_attribute(ncid, varid, 'flag_meanings', len=att_len)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a)')'Error    : variable ',trim(varname), &
           ' in vegetation NetCDF has no flag_meanings attribute !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   meanings_str = ' '
   status = nf90_get_att(ncid, varid, 'flag_meanings', meanings_str)
   if (status /= nf90_noerr) then
       write(logstr,'(a,a,a)')'Error    : cannot read flag_meanings attribute from variable ', &
           trim(varname), ' !'
       call stop_sfincs(trim(logstr), 1)
   endif
   !
   status = nf90_close(ncid)
   !
   ! Split space-separated flag_meanings string into individual name strings
   !
   allocate(flag_meanings(nflags))
   flag_meanings = ' '
   itype = 0
   istart = 1
   do i = 1, len_trim(meanings_str) + 1
       if (i > len_trim(meanings_str) .or. meanings_str(i:i) == ' ') then
           if (i > istart) then
               itype = itype + 1
               if (itype <= nflags) flag_meanings(itype) = meanings_str(istart:i-1)
           endif
           istart = i + 1
       endif
   enddo
   !
   end subroutine


   subroutine read_netcdf_amuv_data()
   !
   ! Read gridded wind (u, v) from a netCDF file.
   !
   ! Called from: read_meteo_data (sfincs_meteo)
   !
   ! Output is made exactly the same as original read_amuv_dimensions & read_amuv_file subroutines but then with data given by netcdf file
   !
   use sfincs_date   
   use netcdf
   use sfincs_data   
   !
   implicit none   
   !
   integer nt   
   !
   real*4, dimension(:,:,:),   allocatable :: wu 
   real*4, dimension(:,:,:),   allocatable :: wv
   real*4, dimension(:,:,:),   allocatable :: wutmp 
   real*4, dimension(:,:,:),   allocatable :: wvtmp   
   real*4, dimension(:,:,:),   allocatable :: amuv_wutmp 
   real*4, dimension(:,:,:),   allocatable :: amuv_wvtmp     
   !
   real*4, dimension(:),     allocatable :: wx
   real*4, dimension(:),     allocatable :: wy
   !
   real*8, dimension(:), allocatable :: time_nc   ! netcdf time as read (real*8 to keep fractional units)
   !
   ! Variable names for Fews compatible netcdf input for amu/amv
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname   = 'time'
   character (len=256), parameter :: wv_varname     = 'northward_wind'    
   character (len=256), parameter :: wu_varname     = 'eastward_wind'     
   character (len=256), parameter :: units          = 'units'     
   !
   !   if (crsgeo) then
   !      x_varname    = 'lon'
   !      y_varname    = 'lat'  
   !   else
   x_varname    = 'x'
   y_varname    = 'y'  
   !   endif   
   !
   call write_log('Info    : reading FEWS compatible NetCDF type wind input', 0)
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netamuamvfile), NF90_CLOBBER, net_file_amuv%ncid))     
   !
   ! Get dimensions id's: time, stations      
   NF90(nf90_inq_dimid(net_file_amuv%ncid, "time",    net_file_amuv%time_dimid))
   NF90(nf90_inq_dimid(net_file_amuv%ncid, x_varname, net_file_amuv%ncols_dimid))
   NF90(nf90_inq_dimid(net_file_amuv%ncid, y_varname, net_file_amuv%nrows_dimid))
   !
   ! Get dimensions sizes: time, cols, rows      
   NF90(nf90_inquire_dimension(net_file_amuv%ncid, net_file_amuv%time_dimid,  len = amuv_nt))     ! nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_amuv%ncid, net_file_amuv%ncols_dimid, len = amuv_ncols))  ! nr of cols    
   NF90(nf90_inquire_dimension(net_file_amuv%ncid, net_file_amuv%nrows_dimid, len = amuv_nrows))  ! nr of rows    
   !
   ! Get variable id's
   NF90(nf90_inq_varid(net_file_amuv%ncid, x_varname,    net_file_amuv%wx_varid) )  ! Has to be in the same UTM zone as SFINCS grid
   NF90(nf90_inq_varid(net_file_amuv%ncid, y_varname,    net_file_amuv%wy_varid) )  ! Also, has to be a rectilinear raster, not curvilinear! 
   NF90(nf90_inq_varid(net_file_amuv%ncid, time_varname, net_file_amuv%time_varid) )
   NF90(nf90_inq_varid(net_file_amuv%ncid, wu_varname,   net_file_amuv%wu_varid) )      
   NF90(nf90_inq_varid(net_file_amuv%ncid, wv_varname,   net_file_amuv%wv_varid) )         
   !
   ! Allocate
   !
   allocate(amuv_times(amuv_nt))
   allocate(time_nc(amuv_nt))
   allocate(wu(amuv_ncols, amuv_nrows, amuv_nt))
   allocate(wv(amuv_ncols, amuv_nrows, amuv_nt))    
   allocate(wutmp(amuv_ncols, amuv_nrows, 1))
   allocate(wvtmp(amuv_ncols, amuv_nrows, 1))       
   allocate(amuv_wu(amuv_nt, amuv_nrows, amuv_ncols))
   allocate(amuv_wv(amuv_nt, amuv_nrows, amuv_ncols))   
   allocate(amuv_wutmp(1, amuv_nrows, amuv_ncols))
   allocate(amuv_wvtmp(1, amuv_nrows, amuv_ncols))      
   !
   allocate(wx(amuv_ncols))
   allocate(wy(amuv_nrows))     
   !
   ! Read values 
   NF90(nf90_get_var(net_file_amuv%ncid, net_file_amuv%time_varid, time_nc(:)))
   NF90(nf90_get_var(net_file_amuv%ncid, net_file_amuv%wx_varid, wx(:)))
   NF90(nf90_get_var(net_file_amuv%ncid, net_file_amuv%wy_varid, wy(:)))   
   !
   do nt = 1, amuv_nt 
      !      
      ! Read wind data per time frame to reduce chance of memory errors       
      !
      NF90(nf90_get_var(net_file_amuv%ncid, net_file_amuv%wu_varid, wutmp, start = (/ 1, 1, nt /), count = (/ amuv_ncols, amuv_nrows, 1 /))) ! be aware of start indices
      NF90(nf90_get_var(net_file_amuv%ncid, net_file_amuv%wv_varid, wvtmp, start = (/ 1, 1, nt /), count = (/ amuv_ncols, amuv_nrows, 1 /))) ! be aware of start indices      
      !                 
      ! First reshape wind input in the dimensions nt, nrows, ncols        
      !
      amuv_wutmp = reshape( wutmp, (/ 1, amuv_nrows, amuv_ncols /), ORDER = (/ 3, 2, 1 /))     
      amuv_wvtmp = reshape( wvtmp, (/ 1, amuv_nrows, amuv_ncols /), ORDER = (/ 3, 2, 1 /))                  
      !
      ! Then flip order of rows so it is 'nrows' to 1 as in reading of original ampr file instead of 1 to 'nrows'
      !
      amuv_wutmp = amuv_wutmp(:,amuv_nrows:1:-1,:)
      amuv_wvtmp = amuv_wvtmp(:,amuv_nrows:1:-1,:)      
      !
      amuv_wu(nt,:,:) = amuv_wutmp(1,:,:)  
      amuv_wv(nt,:,:) = amuv_wvtmp(1,:,:)            
      !
   enddo                   
   !
   ! Determine other needed characteristics from grid input
   !
   amuv_x_llcorner = wx(1)
   amuv_y_llcorner = wy(1)
   !
   amuv_dx = wx(2) - wx(1)   ! Input grid has to be a rectilinear, not curvilinear! So amuv_dx/dy is constant
   amuv_dy = wy(2) - wy(1)   
   !
   ! Read time attribute
   !
   NF90(nf90_get_att(net_file_amuv%ncid, net_file_amuv%time_varid, UNITS, treftimefews))
   !      
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   !
   amuv_times = convert_fewsdate(time_nc, amuv_nt, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_amuv%ncid))
   !
   end subroutine

   
   
   subroutine read_netcdf_amp_data()
   !
   ! Read gridded atmospheric pressure from a netCDF file.
   !
   ! Called from: read_meteo_data (sfincs_meteo)
   ! 
   ! Output is made exactly the same as original read_amp_dimensions & read_amp_file subroutines but then with data given by netcdf file
   ! 
   use sfincs_date   
   use netcdf
   use sfincs_data   
   !
   implicit none   
   !
   integer nt
   !
   real*8, dimension(:), allocatable :: time_nc   ! netcdf time as read (real*8 to keep fractional units)
   !
   real*4, dimension(:,:,:),   allocatable :: patmtmp
   real*4, dimension(:,:,:),   allocatable :: amp_patmtmp 
   !
   real*4, dimension(:),     allocatable :: px
   real*4, dimension(:),     allocatable :: py
   !
   ! Variable names for Fews compatible netcdf input for prcp
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname   = 'time'
   character (len=256), parameter :: patm_varname   = 'barometric_pressure'
   character (len=256), parameter :: units          = 'units'     
   !
   !   if (crsgeo) then
   !      x_varname    = 'lon'
   !      y_varname    = 'lat'  
   !   else
   x_varname    = 'x'
   y_varname    = 'y'  
   !   endif   
   !
   call write_log('Info    : reading FEWS compatible NetCDF type barometric pressure input', 0)
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netampfile), NF90_CLOBBER, net_file_amp%ncid))     
   !
   ! Get dimensions id's: time, stations      
   !         
   NF90(nf90_inq_dimid(net_file_amp%ncid, time_varname,  net_file_amp%time_dimid))
   NF90(nf90_inq_dimid(net_file_amp%ncid, x_varname,     net_file_amp%ncols_dimid))
   NF90(nf90_inq_dimid(net_file_amp%ncid, y_varname,     net_file_amp%nrows_dimid))
   !
   ! Get dimensions sizes: time, cols, rows      
   !         
   NF90(nf90_inquire_dimension(net_file_amp%ncid, net_file_amp%time_dimid,  len = amp_nt))      ! nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_amp%ncid, net_file_amp%ncols_dimid, len = amp_ncols))   ! nr of cols    
   NF90(nf90_inquire_dimension(net_file_amp%ncid, net_file_amp%nrows_dimid, len = amp_nrows))   ! nr of rows    
   !
   ! Get variable id's
   !
   NF90(nf90_inq_varid(net_file_amp%ncid, x_varname,    net_file_amp%px_varid) )  ! Has to be the same as SFINCS grid
   NF90(nf90_inq_varid(net_file_amp%ncid, y_varname,    net_file_amp%py_varid) )  ! Also, has to be a rectilinear raster, not curvilinear! 
   NF90(nf90_inq_varid(net_file_amp%ncid, time_varname, net_file_amp%time_varid) )
   NF90(nf90_inq_varid(net_file_amp%ncid, patm_varname, net_file_amp%patm_varid) )      
   !   
   ! Allocate
   !
   allocate(amp_times(amp_nt))
   allocate(time_nc(amp_nt))
   allocate(patmtmp(amp_ncols, amp_nrows, 1))
   allocate(amp_patm(amp_nt, amp_nrows, amp_ncols))   
   allocate(amp_patmtmp(1, amp_nrows, amp_ncols))   
   !
   allocate(px(amp_ncols))
   allocate(py(amp_nrows))   
   !
   ! Read values 
   !
   NF90(nf90_get_var(net_file_amp%ncid, net_file_amp%time_varid, time_nc(:)))
   NF90(nf90_get_var(net_file_amp%ncid, net_file_amp%px_varid, px(:)))
   NF90(nf90_get_var(net_file_amp%ncid, net_file_amp%py_varid, py(:)))
   !
   do nt = 1, amp_nt 
      !      
      ! Read precipitation data per time frame to reduce chance of memory errors       
      !         
      NF90(nf90_get_var(net_file_amp%ncid, net_file_amp%patm_varid, patmtmp, start = (/ 1, 1, nt /), count = (/ amp_ncols, amp_nrows, 1 /))) ! be aware of start indices
      !                 
      ! First reshape prcp input in the dimensions nt, nrows, ncols        
      amp_patmtmp = reshape( patmtmp, (/ 1, amp_nrows, amp_ncols /), ORDER = (/ 3, 2, 1 /))            
      !
      ! Then flip order of rows so it is 'nrows' to 1 as in reading of original amp file instead of 1 to 'nrows'
      !
      amp_patmtmp = amp_patmtmp(:,amp_nrows:1:-1,:)
      !
      amp_patm(nt,:,:) = amp_patmtmp(1,:,:)      
      !
   enddo
   !
   ! Determine other needed characteristics from grid input
   !
   amp_x_llcorner = px(1)
   amp_y_llcorner = py(1)
   !
   amp_dx = px(2) - px(1)   ! Input grid has to be a rectilinear, not curvilinear! So amp_dx/dy is constant
   amp_dy = py(2) - py(1)   
   !   
   ! Read time attribute
   !
   NF90(nf90_get_att(net_file_amp%ncid, net_file_amp%time_varid, UNITS, treftimefews))
   !         
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   !         
   amp_times = convert_fewsdate(time_nc, amp_nt, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_amp%ncid))
   !
   end subroutine

   
   
   subroutine read_netcdf_ampr_data()
   !
   ! Read gridded precipitation from a netCDF file.
   !
   ! Called from: read_meteo_data (sfincs_meteo)
   ! 
   ! Output is made exactly the same as original read_amuv_dimensions & read_amuv_file subroutines but then with data given by netcdf file
   ! 
   use sfincs_date   
   use netcdf
   use sfincs_data   
   !
   implicit none   
   !
   integer nt
   !
   real*4, dimension(:,:,:),   allocatable :: prtmp
   real*4, dimension(:,:,:),   allocatable :: ampr_prtmp
   !
   real*4, dimension(:),     allocatable :: px
   real*4, dimension(:),     allocatable :: py
   !
   real*8, dimension(:), allocatable :: time_nc   ! netcdf time as read (real*8 to keep fractional units)
   !
   ! Variable names for Fews compatible netcdf input for prcp
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname   = 'time'
   character (len=256), parameter :: prcp_varname   = 'Precipitation' 
   ! We first check for 'Precipitation' with uppercase 'P', but if not found, we will try 'precipitation' with lowercase 'p'
   character (len=256), parameter :: units          = 'units'
   !
   !   if (crsgeo) then
   !      x_varname    = 'lon'
   !      y_varname    = 'lat'  
   !   else
   x_varname    = 'x'
   y_varname    = 'y'  
   !   endif   
   !
   call write_log('Info    : reading FEWS compatible NetCDF type precipitation input', 0)
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netamprfile), NF90_CLOBBER, net_file_ampr%ncid))     
   !
   ! Get dimensions id's: time, stations
   !
   NF90(nf90_inq_dimid(net_file_ampr%ncid, "time",    net_file_ampr%time_dimid))
   NF90(nf90_inq_dimid(net_file_ampr%ncid, x_varname, net_file_ampr%ncols_dimid))
   NF90(nf90_inq_dimid(net_file_ampr%ncid, y_varname, net_file_ampr%nrows_dimid))
   !
   ! Get dimensions sizes: time, cols, rows      
   !
   NF90(nf90_inquire_dimension(net_file_ampr%ncid, net_file_ampr%time_dimid,  len = ampr_nt))      !nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_ampr%ncid, net_file_ampr%ncols_dimid, len = ampr_ncols))   !nr of cols    
   NF90(nf90_inquire_dimension(net_file_ampr%ncid, net_file_ampr%nrows_dimid, len = ampr_nrows))   !nr of rows    
   !
   ! Get variable id's
   !
   NF90(nf90_inq_varid(net_file_ampr%ncid, x_varname,    net_file_ampr%px_varid) )  ! Has to be same as SFINCS grid
   NF90(nf90_inq_varid(net_file_ampr%ncid, y_varname,    net_file_ampr%py_varid) )  ! Also, has to be a rectilinear raster, not curvilinear! 
   NF90(nf90_inq_varid(net_file_ampr%ncid, time_varname, net_file_ampr%time_varid) )
   NF90(nf90_inq_varid(net_file_ampr%ncid, prcp_varname, net_file_ampr%prcp_varid) )
   !
   if (net_file_ampr%prcp_varid == 0) then
      !
      ! Tried with uppercase 'P' but not found, so try lowercase 'p' now
      !
      NF90(nf90_inq_varid(net_file_ampr%ncid, 'precipitation', net_file_ampr%prcp_varid) )
      !
   endif
   !   
   ! Allocate
   !
   allocate(ampr_times(ampr_nt))
   allocate(time_nc(ampr_nt))
   allocate(prtmp(ampr_ncols, ampr_nrows,1))
   allocate(ampr_pr(ampr_nt, ampr_nrows, ampr_ncols))   
   allocate(ampr_prtmp(1, ampr_nrows, ampr_ncols))   
   !
   allocate(px(ampr_ncols))
   allocate(py(ampr_nrows))   
   !
   ! Read values 
   !
   NF90(nf90_get_var(net_file_ampr%ncid, net_file_ampr%time_varid, time_nc(:)))
   NF90(nf90_get_var(net_file_ampr%ncid, net_file_ampr%px_varid, px(:)))
   NF90(nf90_get_var(net_file_ampr%ncid, net_file_ampr%py_varid, py(:)))
   !
   do nt = 1, ampr_nt 
      !      
      ! Read precipitation data per time frame to reduce chance of memory errors       
      NF90(nf90_get_var(net_file_ampr%ncid, net_file_ampr%prcp_varid, prtmp, start = (/ 1, 1, nt /), count = (/ ampr_ncols, ampr_nrows, 1 /))) ! be aware of start indices
      !                 
      ! First reshape prcp input in the dimensions nt, nrows, ncols        
      ampr_prtmp = reshape( prtmp, (/ 1, ampr_nrows, ampr_ncols /), ORDER = (/ 3, 2, 1 /))            
      !
      ! Then flip order of rows so it is 'nrows' to 1 as in reading of original ampr file instead of 1 to 'nrows'
      ampr_prtmp = ampr_prtmp(:,ampr_nrows:1:-1,:)
      !
      ampr_pr(nt,:,:) = ampr_prtmp(1,:,:)      
      !
   enddo                   
   ! Determine other needed characteristics from grid input
   ampr_x_llcorner = px(1)
   ampr_y_llcorner = py(1)
   !
   ampr_dx = px(2) - px(1)   ! Input grid has to be a rectilinear, not curvilinear! So ampr_dx/dy is constant
   ampr_dy = py(2) - py(1)   
   !   
   ! Read time attribute
   NF90(nf90_get_att(net_file_ampr%ncid, net_file_ampr%time_varid, UNITS, treftimefews))
   !         
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   ampr_times = convert_fewsdate(time_nc, ampr_nt, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_ampr%ncid))
   !
   end subroutine
   !
   ! 
   subroutine read_netcdf_spw_data()
    !
    ! Read spiderweb (tropical cyclone) data from a netCDF file.
    !
    ! Called from: read_meteo_data (sfincs_meteo)
    !
    ! Read the original (Bert) implementation
    ! 
    use sfincs_date   
    use netcdf
    use sfincs_data   
    use sfincs_spiderweb
    !
    implicit none   
    !
    integer status, it
    character*256                           :: line
    integer*8                               :: dtsec
    real*4, dimension(:,:,:),   allocatable :: prtmp 
    real*4, dimension(:,:,:),   allocatable :: ampr_prtmp 
    !
    ! Actual reading of data
    !
    NF90(nf90_open(trim(netspwfile), NF90_CLOBBER, net_file_spw%ncid))     
    !
    ! Get dimensions id's: time, range and azimuth
    !
    NF90(nf90_inq_dimid(net_file_spw%ncid, "time",    net_file_spw%time_dimid))
    NF90(nf90_inq_dimid(net_file_spw%ncid, "range",   net_file_spw%nrows_dimid)) 
    NF90(nf90_inq_dimid(net_file_spw%ncid, "azimuth", net_file_spw%ncols_dimid))
    !
    ! Get dimensions sizes: time, cols, rows      
    !
    NF90(nf90_inquire_dimension(net_file_spw%ncid, net_file_spw%time_dimid,  len = spw_nt))      !nr of timesteps in file
    NF90(nf90_inquire_dimension(net_file_spw%ncid, net_file_spw%nrows_dimid, len = spw_nrows))   !nr of rows    
    NF90(nf90_inquire_dimension(net_file_spw%ncid, net_file_spw%ncols_dimid, len = spw_ncols))   !nr of cols    
    !
    ! Get variable id's
    !
    NF90(nf90_inq_varid(net_file_spw%ncid, "time",              net_file_spw%time_varid) )
    NF90(nf90_inq_varid(net_file_spw%ncid, "range",             net_file_spw%range_varid) )
    NF90(nf90_inq_varid(net_file_spw%ncid, "azimuth",           net_file_spw%azimuth_varid) )
    NF90(nf90_inq_varid(net_file_spw%ncid, "longitude_eye",     net_file_spw%xeye_varid) )  
    NF90(nf90_inq_varid(net_file_spw%ncid, "latitude_eye",      net_file_spw%yeye_varid) )  
    NF90(nf90_inq_varid(net_file_spw%ncid, "wind_x",            net_file_spw%wind_x_varid) )  
    NF90(nf90_inq_varid(net_file_spw%ncid, "wind_y",            net_file_spw%wind_y_varid) )  
    NF90(nf90_inq_varid(net_file_spw%ncid, "pressure",          net_file_spw%pressure_varid) )   ! Note: absolute pressure, not pressure drop
    !
    ! Attempt to get the variable ID for "precipitation"
    !
    status = NF90_INQ_VARID(net_file_spw%ncid, "precipitation", net_file_spw%precip_varid)
    !
    ! Check the status
    !
    if (status /= NF90_NOERR) then
       !
       ! Handle error: variable does not exist
       ! 
       call write_log('Warning: variable precipitation does not exist in the NetCDF file !', 0)
       ! 
       spw_precip   = .false.
       precip       = .false.
       !
    else
       !
       NF90(nf90_inq_varid(net_file_spw%ncid, "precipitation",          net_file_spw%precip_varid) )
       spw_precip   = .true.
       precip       = .true.
       call write_log('Info    : turning on precipitation from spw file', 0)
       !
    endif
    !
    ! Allocate
    !
    allocate(spw_times(spw_nt))
    allocate(spw_xe(spw_nt))
    allocate(spw_ye(spw_nt))
    allocate(spw_pressure_eye(spw_nt))
    allocate(spw_radia(spw_nrows))
    allocate(spw_wu(spw_nt, spw_nrows, spw_ncols))
    allocate(spw_wv(spw_nt, spw_nrows, spw_ncols))
    allocate(spw_pabs(spw_nt, spw_nrows, spw_ncols))
    allocate(spw_prcp(spw_nt, spw_nrows, spw_ncols))
    allocate(spw_pabs01(spw_nrows, spw_ncols))
    allocate(spw_prcp01(spw_nrows, spw_ncols))
    allocate(spw_wu01(spw_nrows, spw_ncols))
    allocate(spw_wv01(spw_nrows, spw_ncols))
    !      
    ! Support variables
    !      
    allocate(prtmp(spw_nrows, spw_ncols,1))
    allocate(ampr_prtmp(1, spw_nrows, spw_ncols))   
    !
    ! Read values from netcdf
    NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%time_varid, spw_times(:)))
    NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%xeye_varid, spw_xe(:)))
    NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%yeye_varid, spw_ye(:)))
    NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%range_varid, spw_radia(:)))
    !
    ! We only need to know the maxima
    spw_radius = spw_radia(spw_nrows)
    dradspw    = spw_radius/spw_nrows
    dphispw    = 2 * pi / spw_ncols
    !
    ! Read matrix values
    !
    do it = 1, spw_nt 
       !
       ! Read wind_x
       !
       NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%wind_x_varid, prtmp, start = (/ 1, 1, it /), count = (/ spw_ncols, spw_nrows, 1 /))) ! be aware of start indices
       ampr_prtmp = reshape( prtmp, (/ 1, spw_nrows, spw_ncols /), ORDER = (/ 3, 2, 1 /))            
       spw_wu(it,:,:) = ampr_prtmp(1,:,:)
       !
       ! Read wind_y
       !
       NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%wind_y_varid, prtmp, start = (/ 1, 1, it /), count = (/ spw_ncols, spw_nrows, 1 /))) ! be aware of start indices
       ampr_prtmp = reshape( prtmp, (/ 1, spw_nrows, spw_ncols /), ORDER = (/ 3, 2, 1 /))            
       spw_wv(it,:,:) = ampr_prtmp(1,:,:)
       !
       ! Read pressure (stored as absolute, NOTE: different than in original ascii spwfile)
       !
       NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%pressure_varid, prtmp, start = (/ 1, 1, it /), count = (/ spw_ncols, spw_nrows, 1 /))) ! be aware of start indices
       ampr_prtmp = reshape( prtmp, (/ 1, spw_nrows, spw_ncols /), ORDER = (/ 3, 2, 1 /))            
       spw_pabs(it,:,:) = ampr_prtmp(1,:,:)       
       !
       ! Read rainfall
       !
       if (spw_precip) then
          NF90(nf90_get_var(net_file_spw%ncid, net_file_spw%precip_varid, prtmp, start = (/ 1, 1, it /), count = (/ spw_ncols, spw_nrows, 1 /))) ! be aware of start indices
          ampr_prtmp = reshape( prtmp, (/ 1, spw_nrows, spw_ncols /), ORDER = (/ 3, 2, 1 /))            
          spw_prcp(it,:,:) = ampr_prtmp(1,:,:)
       endif
       !
    enddo
    ! 
    ! Read time attribute and convert time to seconds since tref
    ! 
    NF90(nf90_get_att(net_file_spw%ncid, net_file_spw%time_varid, 'units', treftimefews))
    !
    do it = 1, spw_nt
       ! 
       write(line, '(a,f0.2,a,a)') 'TIME           = ', spw_times(it), ' ', treftimefews
       call compute_time_in_seconds(line,trefstr,dtsec)
       spw_times(it) = dtsec * 1.0
       ! 
    enddo    
    !
    ! Close netcdf
    !       
    NF90(nf90_close(net_file_spw%ncid))
    !
   end subroutine
   !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine handle_err(status,file,line)
      !
      ! Report a netCDF error with file name and line number.
      !
      ! Input:
      !   status : netCDF status code returned by the call
      !   file   : name of the source file of the call
      !   line   : line number of the call
      !
      ! Called from: the NF90 preprocessor macro, used throughout this module
      !
      integer, intent ( in)    :: status
      character(*), intent(in) :: file
      integer, intent ( in)    :: line
      !   
      if(status /= nf90_noerr) then
      !   !UNIT=6 for stdout and UNIT=0 for stderr.
         write(0,'("NETCDF ERROR: ",a,i6,":",a)') file,line,trim(nf90_strerror(status))
      end if
   end subroutine handle_err
   !
   end module