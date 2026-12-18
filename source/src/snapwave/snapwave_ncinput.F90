#define NF90(nf90call) call handle_err(nf90call,__FILE__,__LINE__)   
module snapwave_ncinput
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! netCDF input for SnapWave: FEWS-compatible wave boundary conditions and variables stored
   ! on the quadtree mesh.
   !
   ! Subroutines / functions:
   !
   !   read_netcdf_wave_boundary_data()
   !     Read the wave boundary points and time series from a FEWS-compatible netCDF file.
   !     Called from: read_boundary_data (snapwave_boundaries)
   !
   !   read_netcdf_quadtree_to_snapwave(ncfile, varname, var)
   !     Read a real*4 cell variable from a quadtree netCDF file and map it to the active
   !     SnapWave nodes. Stops if the variable has NaN values at SnapWave nodes.
   !     Called from: initialize_snapwave_domain (snapwave_domain)
   !
   !   handle_err(status, file, line)
   !     Report a netCDF error with file name and line number.
   !     Called from: the NF90 preprocessor macro, used throughout this module
   !
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  Stichting Deltares, 2024-2026.
   !
   ! This file is part of SnapWave as coupled with SFINCS.
   !
   ! SnapWave is free software: you can redistribute it and/or modify
   ! it under the terms of the GNU Lesser General Public License as
   ! published by the Free Software Foundation version 2.1.
   !
   ! SnapWave is distributed in the hope that it will be useful,
   ! but WITHOUT ANY WARRANTY; without even the implied warranty of
   ! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   ! GNU Lesser General Public License for more details.
   !
   ! You should have received a copy of the GNU Lesser General Public
   ! License along with SnapWave.  If not, see <http://www.gnu.org/licenses/>.
   !
   ! contact: software@deltares.nl
   ! Stichting Deltares
   ! P.O. Box 177
   ! 2600 MH Delft, The Netherlands
   !
   ! ------------ Copyright notice SnapWave ------------
   !
   use sfincs_log
   use netcdf       
   !
   implicit none
   !
   type net_type_snapwave
       integer :: ncid
       integer :: points_dimid
       integer :: time_dimid
       integer :: x_varid, y_varid
       integer :: time_varid, hs_varid, tp_varid, wd_varid, ds_varid
   end type   
   !          
   type(net_type_snapwave)  :: net_file_snapwave              
   !
   contains   
    
   
    
   subroutine read_netcdf_wave_boundary_data()
   !
   ! Read the wave boundary points and time series from a FEWS-compatible netCDF file.
   !
   ! Called from: read_boundary_data (snapwave_boundaries)
   !
   use sfincs_date   
   use netcdf
   use snapwave_data      
   !
   implicit none   
   !
   ! Wanted variable names for snapwave netcdf input (FEWS style)
   !
   character (len=256)            :: x_varname
   character (len=256)            :: y_varname
   character (len=256), parameter :: time_varname = 'time'
   character (len=256), parameter :: hs_varname   = 'hs'
   character (len=256), parameter :: tp_varname   = 'tp'   
   character (len=256), parameter :: wd_varname   = 'wd'   
   character (len=256), parameter :: ds_varname   = 'ds'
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
   write(logstr,*)'Reading netcdf type SnapWave input boundaries (bnd, bhs, btp, bwd, bds)...'
   call write_log(logstr, 0)   
   !
   ! Actual reading of data
   !
   NF90(nf90_open(trim(netsnapwavefile), NF90_CLOBBER, net_file_snapwave%ncid))
   !          
   ! Get dimensions id's: time, stations      
   NF90(nf90_inq_dimid(net_file_snapwave%ncid, "time", net_file_snapwave%time_dimid))
   NF90(nf90_inq_dimid(net_file_snapwave%ncid, "stations", net_file_snapwave%points_dimid))
   !
   ! Get dimensions sizes: time, stations      
   NF90(nf90_inquire_dimension(net_file_snapwave%ncid, net_file_snapwave%time_dimid, len = ntwbnd))   !nr of timesteps in file
   NF90(nf90_inquire_dimension(net_file_snapwave%ncid, net_file_snapwave%points_dimid, len = nwbnd))  !nr of boundary points     
   !
   ! Get variable id's
   NF90(nf90_inq_varid(net_file_snapwave%ncid, x_varname, net_file_snapwave%x_varid) )  ! Has to be in the same UTM zone as SnapWave grid
   NF90(nf90_inq_varid(net_file_snapwave%ncid, y_varname, net_file_snapwave%y_varid) )
   NF90(nf90_inq_varid(net_file_snapwave%ncid, time_varname, net_file_snapwave%time_varid) )
   NF90(nf90_inq_varid(net_file_snapwave%ncid, hs_varname, net_file_snapwave%hs_varid) )    
   NF90(nf90_inq_varid(net_file_snapwave%ncid, tp_varname, net_file_snapwave%tp_varid) )    
   NF90(nf90_inq_varid(net_file_snapwave%ncid, wd_varname, net_file_snapwave%wd_varid) )    
   NF90(nf90_inq_varid(net_file_snapwave%ncid, ds_varname, net_file_snapwave%ds_varid) )  
   !
   ! Allocate variables   
   !
   allocate(x_bwv(nwbnd))
   allocate(y_bwv(nwbnd)) 
   allocate(t_bwv(ntwbnd))
   allocate(time_nc(ntwbnd))
   allocate(hs_bwv(nwbnd, ntwbnd))
   allocate(tp_bwv(nwbnd, ntwbnd))
   allocate(wd_bwv(nwbnd, ntwbnd))
   allocate(ds_bwv(nwbnd, ntwbnd))
   !
   ! Read values
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%x_varid, x_bwv(:)) )
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%y_varid, y_bwv(:)) )
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%time_varid, time_nc(:)) )
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%hs_varid, hs_bwv(:,:)) )   
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%tp_varid, tp_bwv(:,:)) )   
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%wd_varid, wd_bwv(:,:)) )   
   NF90(nf90_get_var(net_file_snapwave%ncid, net_file_snapwave%ds_varid, ds_bwv(:,:)) )      
   !
   ! Read time attribute
   NF90(nf90_get_att(net_file_snapwave%ncid, net_file_snapwave%time_varid, UNITS, treftimefews))
   !      
   ! Convert input time to sfincs time wrt treftime, time in same timezone as sfincs (UTC)
   t_bwv = convert_fewsdate(time_nc, ntwbnd, treftimefews, trefstr)
   !
   deallocate(time_nc)
   !
   NF90(nf90_close(net_file_snapwave%ncid))
   ! 
   end subroutine
   !
   !
   subroutine read_netcdf_quadtree_to_snapwave(ncfile, varname, var)
      !
      ! Read a real*4 cell variable from a quadtree netCDF file and map it to the active
      ! SnapWave nodes. Uses the same reader and file checks as read_netcdf_quadtree_to_sfincs
      ! (sfincs_ncinput), and stops if the variable has NaN values at SnapWave nodes (these can
      ! lie outside the SFINCS mask, so the SFINCS check does not cover them).
      !
      ! Input:
      !   ncfile  : name of the netCDF file
      !   varname : name of the variable in the file
      !
      ! Input/output:
      !   var     : values in the active SnapWave nodes
      !
      ! Called from: initialize_snapwave_domain (snapwave_domain)
      !
      use sfincs_ncinput, only: read_netcdf_quadtree_values, is_nan_real4, stop_on_nan_values
      use snapwave_data,  only: no_nodes, index_quadtree_in_snapwave
      use quadtree,       only: quadtree_nr_points
      !
      implicit none
      !
      character*256, intent(in)                  :: ncfile
      character*256, intent(in)                  :: varname
      real*4, dimension(no_nodes), intent(inout) :: var
      !
      integer                                    :: k, nr_nan
      real*4, dimension(:,:), allocatable        :: vartmp
      !
      allocate(vartmp(quadtree_nr_points, 1))
      !
      call read_netcdf_quadtree_values(ncfile, varname, 1, vartmp)
      !
      ! Map quadtree to SnapWave nodes, and count NaN values
      !
      nr_nan = 0
      !
      do k = 1, no_nodes
         !
         var(k) = vartmp(index_quadtree_in_snapwave(k), 1)
         !
         if (is_nan_real4(var(k))) nr_nan = nr_nan + 1
         !
      enddo
      !
      deallocate(vartmp)
      !
      call stop_on_nan_values(ncfile, varname, nr_nan, 'SnapWave nodes')
      !
   end subroutine read_netcdf_quadtree_to_snapwave
   !
   !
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
      integer :: status2
   
      if(status /= nf90_noerr) then
      !   !UNIT=6 for stdout and UNIT=0 for stderr.
         write(0,'("NETCDF ERROR: ",a,i6,":",a)') file,line,trim(nf90_strerror(status))
      end if
   end subroutine handle_err
   !
   end module    