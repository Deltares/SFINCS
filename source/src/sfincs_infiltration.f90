module sfincs_infiltration
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Infiltration: constant, Curve Number (with and without recovery), Green-Ampt, Horton
   ! and run-off coefficient methods, plus the bucket model. Computes the infiltration rate
   ! per cell every time step.
   !
   ! Subroutines / functions:
   !
   !   initialize_infiltration()
   !     Select the infiltration method and call its initialization routine.
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   infiltration_method()
   !     Infiltration method of the run, before initialize_infiltration has set inftype.
   !     Called from: read_binary_restart_file (sfincs_initial_conditions),
   !       read_netcdf_restart_file (sfincs_initial_conditions)
   !
   !   update_infiltration_map(dt)
   !     Update the infiltration rate in each cell for the active method.
   !     Called from: update_continuity (sfincs_continuity)
   !
   !   initialize_infiltration_con()
   !     Initialize spatially-uniform constant infiltration.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_c2d()
   !     Initialize spatially-varying constant infiltration.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_cna()
   !     Initialize Curve Number infiltration without recovery.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_cnb()
   !     Initialize Curve Number infiltration with recovery.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_gai()
   !     Initialize Green-Ampt infiltration.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_hor()
   !     Initialize modified Horton infiltration.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   initialize_infiltration_r2d()
   !     Initialize the spatially-varying run-off coefficient.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   read_infiltration_field(varname, binfile, field)
   !     Read one spatially-varying infiltration parameter from netCDF or binary file.
   !     Called from: initialize_infiltration_c2d (sfincs_infiltration),
   !       initialize_infiltration_cna (sfincs_infiltration),
   !       initialize_infiltration_cnb (sfincs_infiltration),
   !       initialize_infiltration_gai (sfincs_infiltration),
   !       initialize_infiltration_hor (sfincs_infiltration)
   !
   !   compute_infiltration_constant(dt)
   !     Infiltration rate for the constant methods (con and c2d).
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   compute_infiltration_cna(dt)
   !     Infiltration rate with the Curve Number method without recovery.
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   compute_infiltration_cnb(dt)
   !     Infiltration rate with the Curve Number method with recovery.
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   compute_infiltration_gai(dt)
   !     Infiltration rate with the Green-Ampt model.
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   compute_infiltration_hor(dt)
   !     Infiltration rate with the modified Horton model.
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   compute_infiltration_r2d(dt)
   !     Infiltration rate from the run-off coefficient.
   !     Called from: update_infiltration_map (sfincs_infiltration)
   !
   !   initialize_bucket_model()
   !     Read the bucket model parameters and allocate its arrays.
   !     Called from: initialize_infiltration (sfincs_infiltration)
   !
   !   compute_bucket_drainage(dt)
   !     Fill, drain and spill the bucket (linear reservoir with loss) in each cell.
   !     Called from: update_infiltration_map (sfincs_infiltration)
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

   use sfincs_log
   use sfincs_error
    
contains

   subroutine initialize_infiltration()
   !
   ! Select the infiltration method and call its initialization routine.
   !
   ! Called from: sfincs_initialize (sfincs_lib)
   !
   use sfincs_data
   !
   implicit none
   !
   logical :: ok
   !
   character(len=3), parameter :: allowed_types(7) = &
        ['c2d', 'cna', 'cnb', 'gai', 'hor', 'bkt', 'r2d']   

   logical :: inftype_exists   
   !
   ! INFILTRATION
   !
   ! Infiltration only works when rainfall is activated ! If you want infiltration without rainfall, use a precip file with 0.0s
   !
   ! Note, infiltration methods not designed to be stacked
   !
   infiltration   = .false.
   netcdf_infiltration   = .false.   
   !
   ! Eight infiltration flavors (inftype):
   !
   ! 1) 'con' - Spatially-uniform constant infiltration
   !    Requires: qinf (mm/hr in sfincs.inp)
   ! 2) 'c2d' - Spatially-varying constant infiltration
   !    Requires: qinffile or inffile
   ! 3) 'cna' - SCS Curve Number (old, no recovery)
   !    Requires: scsfile or inffile
   ! 4) 'cnb' - SCS Curve Number (new, with recovery)
   !    Requires: sefffile or inffile
   ! 5) 'gai' - Green-Ampt infiltration
   !    Requires: psifile or inffile
   ! 6) 'hor' - Modified Horton equation
   !    Requires: f0file or inffile
   ! 7) 'bkt' - Bucket model (linear reservoir, HBV/wflow style)
   !    Requires: inffile with bucket_smax, bucket_k and bucket_loss
   ! 8) 'r2d' - Spatially-varying constant run-off coefficient (% of rainfall that runs off)
   !    Requires: inffile with runoff
   !
   ! cumprcp and cuminf are stored in the netcdf output if store_cumulative_precipitation == .true. (storecumprcp = 1)
   !
   ! We need to keep cumprcp and cuminf updated when:
   !   a) store_cumulative_precipitation == .true.
   ! or:
   !   b) inftype == 'cna' or inftype == 'cnb' (store_cumulative_precipitation is then forced to .true.)
   !   
   !!!!!!!!!!!!!!!!!!!!!
   ! Initializing steps:
   !!!!!!!!!!!!!!!!!!!!!
   !
   ! 1) First we determine infiltration type
   !
   if (precip) then
      !
      if (inftype == 'bkt' .and. inffile == 'none') then
         !
         call stop_sfincs('Error ! Bucket model requires inffile together with inftype = bkt !', 1)
         !
      endif
      !
      if (inftype == 'r2d' .and. inffile == 'none') then
         !
         call stop_sfincs('Error ! Run-off coefficient method requires inffile together with inftype = r2d !', 1)
         !
      endif
      !
      if (inffile  /= 'none') then
         !
         ! inftype is user defined, keyword: 'inftype' in sfincs.inp:
         !
         ! inftype is either: c2d, cna, cnb, gai, hor, bkt, r2d
         ! 'inftype = con' is not relevant for netcdf input
         !
         ! Check if specified type is correct
         !
         inftype_exists = any(inftype == allowed_types)
         !
         if (inftype_exists) then
            !
            infiltration = .true.
            netcdf_infiltration = .true.  
            !
            write(logstr,'(a,a)')'Info    : specified inftype is ', trim(inftype)
            call write_log(logstr, 0)
            !
            ! Curve Number methods need cumprcp and cuminf to be updated (same as binary input path)
            !
            if (inftype == 'cna' .or. inftype == 'cnb') then
               store_cumulative_precipitation = .true.
            endif
            !
         else
            !
            write(logstr,*)'Error    : infiltration input type ',trim(inftype),' is not part of supported types c2d cna cnb gai hor bkt r2d !'
            call stop_sfincs(trim(logstr), 1)   
            !
         end if        
         !
         !
      elseif (qinf > 0.0) then   
         !
         ! Spatially-uniform constant infiltration (specified as +mm/hr)
         !
         inftype = 'con'
         infiltration = .true.
         ! 
      elseif (qinffile /= 'none') then
         !
         ! Spatially-varying constant infiltration
         !
         inftype = 'c2d'
         infiltration = .true.      
         !
      elseif (scsfile /= 'none') then
         !
         ! Spatially-varying infiltration with CN numbers (old)
         !
         inftype = 'cna'
         infiltration = .true.     
         store_cumulative_precipitation = .true.         
         !
      elseif (sefffile /= 'none') then  
         !
         ! Spatially-varying infiltration with CN numbers (new)
         !
         inftype = 'cnb'
         infiltration = .true.      
         store_cumulative_precipitation = .true.         
         !
      elseif (psifile /= 'none') then  
         !
         ! The Green-Ampt (GA) model for infiltration
         !
         inftype = 'gai'
         infiltration = .true.      
         !
      elseif (f0file /= 'none') then
         !
         ! The Horton Equation model for infiltration
         !
         inftype        = 'hor'
         infiltration   = .true.
         store_meteo    = .true.
         !
      endif
      !
      ! 2) We need cumprcp and cuminf
      !
      allocate(cumprcp(np))
      cumprcp = 0.0
      !
      allocate(cuminf(np))
      cuminf = 0.0
      !
      ! 3) Now allocate and read spatially-varying inputs 
      !
      if (infiltration .and. .not. allocated(qinfmap)) then
         !
         ! An infiltration rate read from a restart file is kept
         !
         allocate(qinfmap(np))
         qinfmap = 0.0
         !
      endif
      !
      ! 4) Pre-check whether netcdf infiltration file exists - once
      !
      if (netcdf_infiltration) then
         !      
         write(logstr,'(a)')'Info    : turning on infiltration from netcdf input file'      
         call write_log(logstr, 0)
         !
         write(logstr,'(a,a)')'Info    : reading netcdf infiltration file ', trim(inffile)
         call write_log(logstr, 0)
         !
         ok = check_file_exists(inffile, 'Infiltration netcdf file', .true.)
         !
      endif
      !
      ! 5) Check whether infiltration input type (original vs netcdf) are correctly matched to grid type (regular vs quadtree)
      !
      if (infiltration .and. inftype /= 'con') then !constant uniform works for both options
         !
         ! Netcdf infiltration works for both regular and quadtree grids
         ! (regular grids populate quadtree_nr_points and index_sfincs_in_quadtree
         !  via make_quadtree_from_indices)
         !
         if (.not. netcdf_infiltration) then
            !
            if (use_quadtree .eqv. .true.) then
               !
               call stop_sfincs('Error ! Infiltration input for quadtree mesh model can only be specified using the inffile Netcdf format! !', 1)
               !
            endif
            !
         endif
         !
      endif      
      !      
      ! 6) Read in data per type, either from ascii or general netcdf file
      !
      if (inftype == 'con') then
         !
         call initialize_infiltration_con()
         !
      elseif (inftype == 'c2d') then
         !
         call initialize_infiltration_c2d()
         !
      elseif (inftype == 'cna') then
         !
         call initialize_infiltration_cna()
         !
      elseif (inftype == 'cnb') then
         !
         call initialize_infiltration_cnb()
         !
      elseif (inftype == 'gai') then
         !
         call initialize_infiltration_gai()
         !
      elseif (inftype == 'hor') then
         !
         call initialize_infiltration_hor()
         !
      elseif (inftype == 'bkt') then
         !
         ! Bucket model (linear reservoir) - mimics hydrology models like wflow/HBV
         !
         call write_log('Info    : turning on process infiltration (via bucket model)', 0)
         !
         call initialize_bucket_model()
         !
      elseif (inftype == 'r2d') then
         !
         call initialize_infiltration_r2d()
         !
      endif
      !
   else
      !
      ! Overrule input
      !
      store_cumulative_precipitation = .false.
      !
   endif
   !
   end subroutine


   function infiltration_method() result(method)
      !
      ! Infiltration method of this run, selected in the same order as in
      ! initialize_infiltration: inftype when inffile is given, otherwise from the legacy input
      ! files. Returns 'non' without infiltration. The restart file readers need the method
      ! before initialize_infiltration has set inftype.
      !
      ! Called from: read_binary_restart_file, read_netcdf_restart_file (sfincs_initial_conditions)
      !
      use sfincs_data
      !
      implicit none
      !
      character(len=3) :: method
      !
      method = 'non'
      !
      if (.not. precip) return
      !
      if (inffile /= 'none') then
         method = inftype
      elseif (qinf > 0.0) then
         method = 'con'
      elseif (qinffile /= 'none') then
         method = 'c2d'
      elseif (scsfile /= 'none') then
         method = 'cna'
      elseif (sefffile /= 'none') then
         method = 'cnb'
      elseif (psifile /= 'none') then
         method = 'gai'
      elseif (f0file /= 'none') then
         method = 'hor'
      endif
      !
   end function infiltration_method


   subroutine update_infiltration_map(dt)
   !
   ! Update infiltration rates in each grid cell
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_continuity (sfincs_continuity)
   !
   use sfincs_data
   !
   implicit none
   !
   integer nm
   !
   real*4  :: dt
   !
   if (inftype == 'con' .or. inftype == 'c2d') then
      !
      call compute_infiltration_constant(dt)
      !
   elseif (inftype == 'cna') then
      !
      call compute_infiltration_cna(dt)
      !
   elseif (inftype == 'cnb') then
      !
      call compute_infiltration_cnb(dt)
      !
   elseif (inftype == 'gai') then
      !
      call compute_infiltration_gai(dt)
      !
   elseif (inftype == 'hor') then
      !
      call compute_infiltration_hor(dt)
      !
   elseif (inftype == 'bkt') then
      !
      call compute_bucket_drainage(dt)
      !
   elseif (inftype == 'r2d') then
      !
      call compute_infiltration_r2d(dt)
      !
   endif
   !
   ! Apply the resulting infiltration-rate field to the point-source field
   ! qsrc (m3/s). qinfmap is m/s, so multiply by cell area and subtract.
   ! qsrc already holds this step's prcp*area contribution (from
   ! update_meteo_forcing) plus any discharges / src-structures updates
   ! done earlier in update_continuity.
   !
   ! Also keep track of the cumulative infiltration (m), for all infiltration types
   !
   !$acc parallel loop present( qsrc, qinfmap, cuminf, cell_area, cell_area_m2, z_flags_iref )
   !$omp parallel do default(shared) private(nm) schedule(static)
   do nm = 1, np
      !
      if (crsgeo) then
         qsrc(nm) = qsrc(nm) - qinfmap(nm) * cell_area_m2(nm)
      else
         qsrc(nm) = qsrc(nm) - qinfmap(nm) * cell_area(z_flags_iref(nm))
      endif
      !
      if (store_cumulative_precipitation) then
         cuminf(nm) = cuminf(nm) + qinfmap(nm) * dt
      endif
      !
   enddo
   !$omp end parallel do
   !
   end subroutine


   subroutine initialize_infiltration_con()
   !
   ! Spatially-uniform constant infiltration (specified as +mm/hr)
   !
   ! Note : Input directly in sfincs.inp, so no file needs to be read
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   integer :: nm
   !
   call write_log('Info    : turning on spatially-uniform constant infiltration', 0)
   !
   allocate(qinffield(np))
   !
   ! Note : qinf has already been converted to m/s in sfincs_input.f90 !
   !
   do nm = 1, np
      if (subgrid) then
         if (subgrid_z_zmin(nm) > qinf_zmin) then
            qinffield(nm) = qinf
         else
            qinffield(nm) = 0.0
         endif
      else
         if (zb(nm) > qinf_zmin) then
            qinffield(nm) = qinf
         else
            qinffield(nm) = 0.0
         endif
      endif
   enddo
   !
   end subroutine


   subroutine initialize_infiltration_c2d()
   !
   ! Spatially-varying constant infiltration (specified as +mm/hr)
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   call write_log('Info    : turning on spatially-varying constant infiltration', 0)
   !
   allocate(qinffield(np))
   qinffield = 0.0
   !
   call read_infiltration_field('qinf', qinffile, qinffield)
   !
   qinffield = qinffield / 3600 / 1000   ! convert to +m/s
   !
   end subroutine


   subroutine initialize_infiltration_cna()
   !
   ! Spatially-varying infiltration with CN numbers (old, no recovery)
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   call write_log('Info    : turning on infiltration (via Curve Number method - A)', 0)
   !
   ! qinffield is S (input in inches)
   !
   allocate(qinffield(np))
   qinffield = 0.0
   !
   call read_infiltration_field('scs', scsfile, qinffield)
   !
   qinffield = qinffield * 0.0254   ! inches to m
   !
   end subroutine


   subroutine initialize_infiltration_cnb()
   !
   ! Spatially-varying infiltration with CN numbers (new, with recovery)
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   call write_log('Info    : turning on infiltration (via Curve Number method - B)', 0)
   !
   ! Smax (stored in qinffield), Se and Ks
   !
   allocate(qinffield(np))
   qinffield = 0.0
   call read_infiltration_field('smax', smaxfile, qinffield)
   !
   ! States read from a restart file are kept (here and below)
   !
   if (.not. allocated(scs_Se)) then
      !
      allocate(scs_Se(np))
      scs_Se = 0.0
      call read_infiltration_field('seff', sefffile, scs_Se)
      !
   endif
   !
   allocate(ksfield(np))
   ksfield = 0.0
   call read_infiltration_field('ks', ksfile, ksfield)
   !
   ! Compute recovery                     ! Equation 4-36
   !
   allocate(inf_kr(np))
   inf_kr = sqrt(ksfield/25.4) / 75       ! Note that we assume ksfield to be in mm/hr, convert it here to inch/hr (/25.4)
                                          ! /75 is conversion to recovery rate (in days)
   !
   ! Allocate support variables
   !
   if (.not. allocated(scs_P1)) then
      !
      allocate(scs_P1(np))
      scs_P1 = 0.0
      !
   endif
   !
   if (.not. allocated(scs_F1)) then
      !
      allocate(scs_F1(np))
      scs_F1 = 0.0
      !
   endif
   !
   if (.not. allocated(rain_T1)) then
      !
      allocate(rain_T1(np))
      rain_T1 = 0.0
      !
   endif
   !
   if (.not. allocated(scs_S1)) then
      !
      allocate(scs_S1(np))
      scs_S1 = 0.0
      !
   endif
   !
   if (.not. allocated(scs_rain)) then
      !
      allocate(scs_rain(np))
      scs_rain = 0
      !
   endif
   !
   end subroutine


   subroutine initialize_infiltration_gai()
   !
   ! Spatially-varying infiltration with the Green-Ampt (GA) model
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   call write_log('Info    : turning on process infiltration (via Green-Ampt)', 0)
   !
   ! Suction head at the wetting front (psi), maximum soil moisture deficit (sigma)
   ! and saturated hydraulic conductivity (ks)
   !
   allocate(GA_head(np))
   GA_head = 0.0
   call read_infiltration_field('psi', psifile, GA_head)
   !
   allocate(GA_sigma_max(np))
   GA_sigma_max = 0.0
   call read_infiltration_field('sigma', sigmafile, GA_sigma_max)
   !
   allocate(ksfield(np))
   ksfield = 0.0
   call read_infiltration_field('ks', ksfile, ksfield)
   !
   ! Compute recovery                         ! Equation 4-36
   !
   allocate(inf_kr(np))
   inf_kr     = sqrt(ksfield/25.4) / 75       ! Note that we assume ksfield to be in mm/hr, convert it here to inch/hr (/25.4)
                                              ! /75 is conversion to recovery rate (in days)
   !
   ! States read from a restart file are kept
   !
   if (.not. allocated(rain_T1)) then
      !
      allocate(rain_T1(np))                   ! minimum amount of time that a soil must remain in recovery
      rain_T1 = 0.0
      !
   endif
   !
   ! Allocate support variables
   !
   if (.not. allocated(GA_sigma)) then
      !
      allocate(GA_sigma(np))                  ! variable for sigma_max_du
      GA_sigma = GA_sigma_max
      !
   endif
   !
   if (.not. allocated(GA_F)) then
      !
      allocate(GA_F(np))                      ! total infiltration
      GA_F = 0.0
      !
   endif
   !
   allocate(GA_Lu(np))                        ! depth of upper soil recovery zone
   GA_Lu      = 4 * sqrt(25.4) * sqrt(ksfield) ! Equation 4-33
   !
   ! Input values for green-ampt are in mm and mm/hr, but computation is in m and m/s
   !
   GA_head    = GA_head / 1000                ! from mm to m
   GA_Lu      = GA_Lu / 1000                  ! from mm to m
   ksfield    = ksfield / 1000 / 3600         ! from mm/hr to m/s
   !
   ! First time step doesn't have an estimate yet
   !
   allocate(qinffield(np))
   qinffield = 0.0
   !
   end subroutine


   subroutine initialize_infiltration_hor()
   !
   ! Spatially-varying infiltration with the modified Horton Equation
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   call write_log('Info    : turning on process infiltration (via modified Horton)', 0)
   !
   ! Final infiltration capacity (fc), initial infiltration capacity (f0) and
   ! empirical constant kd (1/hr) => note that kd is different than ks used in Curve Number and Green-Ampt
   !
   allocate(horton_fc(np))
   horton_fc = 0.0
   call read_infiltration_field('fc', fcfile, horton_fc)
   !
   allocate(horton_f0(np))
   horton_f0 = 0.0
   call read_infiltration_field('f0', f0file, horton_f0)
   !
   allocate(horton_kd(np))
   horton_kd = 0.0
   call read_infiltration_field('kd', kdfile, horton_kd)
   !
   write(logstr,'(a,a)')'Info    : Using constant recovery rate that is based on constant factor relative to ',trim(kdfile)
   call write_log(logstr, 0)
   !
   ! Prescribe the current estimate (for output only; initial capacity)
   !
   allocate(qinffield(np))
   qinffield = horton_f0/3600/1000
   !
   ! Estimate of time; read from a restart file it is kept
   !
   if (.not. allocated(rain_T1)) then
      !
      allocate(rain_T1(np))
      rain_T1 = 0.0
      !
   endif
   !
   end subroutine


   subroutine initialize_infiltration_r2d()
   !
   ! Spatially-varying constant run-off coefficient (specified as % of rainfall that runs off)
   !
   ! Note : Only available through the netcdf inffile, there is no binary file equivalent
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   use sfincs_ncinput
   !
   implicit none
   !
   character*256 :: varname
   !
   call write_log('Info    : turning on spatially-varying constant run-off coefficient', 0)
   !
   ! Run-off coefficient (input in %), converted below to the fraction of rainfall that infiltrates (stored in qinffield)
   !
   allocate(qinffield(np))
   qinffield = 0.0
   !
   varname = 'runoff'
   call read_netcdf_quadtree_to_sfincs(inffile, varname, qinffield)
   !
   if (minval(qinffield) < 0.0 .or. maxval(qinffield) > 100.0) then
      !
      call stop_sfincs('Error ! Run-off coefficients should be specified as a percentage between 0 and 100 !', 1)
      !
   endif
   !
   qinffield = 1.0 - qinffield / 100.0   ! convert run-off coefficient in % to infiltrating fraction (-)
   !
   end subroutine


   subroutine read_infiltration_field(varname, binfile, field)
   !
   ! Read one spatially-varying infiltration parameter, either from the netcdf
   ! inffile (variable varname) or from a legacy binary file (regular grids only)
   !
   ! Input:
   !   varname : name of the variable in the netCDF infiltration file
   !   binfile : name of the legacy binary file
   !
   ! Input/output:
   !   field   : parameter value in each cell
   !
   ! Called from: initialize_infiltration_c2d (sfincs_infiltration),
   !   initialize_infiltration_cna (sfincs_infiltration),
   !   initialize_infiltration_cnb (sfincs_infiltration),
   !   initialize_infiltration_gai (sfincs_infiltration),
   !   initialize_infiltration_hor (sfincs_infiltration)
   !
   use sfincs_data
   use sfincs_ncinput
   !
   implicit none
   !
   character(len=*), intent(in)         :: varname
   character(len=*), intent(in)         :: binfile
   real*4, dimension(np), intent(inout) :: field
   !
   character*256 :: ncvarname
   logical       :: ok
   !
   if (netcdf_infiltration) then
      !
      ncvarname = varname
      call read_netcdf_quadtree_to_sfincs(inffile, ncvarname, field)
      !
   else
      !
      write(logstr,'(a,a,a,a)')'Info    : reading ', trim(varname), ' file ', trim(binfile)
      call write_log(logstr, 0)
      !
      ok = check_file_exists(binfile, 'Infiltration '//trim(varname)//' file', .true.)
      !
      open(unit = 500, file = trim(binfile), form = 'unformatted', access = 'stream')
      read(500)field
      close(500)
      !
   endif
   !
   end subroutine


   subroutine compute_infiltration_constant(dt)
   !
   ! Constant infiltration (con and c2d): infiltration rate map stays constant
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   !
   !$omp parallel &
   !$omp private ( nm )
   !$omp do
   !$acc parallel present( qinfmap, qinffield, z_volume, zs, zb )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      qinfmap(nm) = qinffield(nm) ! Set spatially varying infiltration field
      !
      ! No infiltration if there is no water
      !  
      if (subgrid) then
         !
         if (z_volume(nm) <= 0.0) then
            qinfmap(nm) = 0.0
         endif
         !
      else
         !
         if (zs(nm) <= zb(nm)) then
            qinfmap(nm) = 0.0
         endif
         !
      endif
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine compute_infiltration_cna(dt)
   !
   ! Infiltration rate with Curve Number (old method; no recovery)
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   real*4  :: Qq
   real*4  :: I
   !
   !$omp parallel &
   !$omp private ( Qq,I,nm )
   !$omp do
   !$acc parallel present( qinfmap, qinffield, prcp, cumprcp, cuminf )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      ! Check if Ia (0.2 x S) is larger than cumulative rainfall
      !
      if (cumprcp(nm) > sfacinf * qinffield(nm)) then ! qinffield is S
         ! 
         ! Compute runoff as function of rain
         !
         Qq  = (cumprcp(nm) - sfacinf * qinffield(nm))**2 / (cumprcp(nm) + (1.0 - sfacinf) * qinffield(nm))  ! cumulative runoff in m
         I   = cumprcp(nm) - Qq                        ! cumulative infiltration in m
         qinfmap(nm) = (I - cuminf(nm)) / dt           ! infiltration in m/s
         !
      else
         !
         ! Everything still infiltrating
         !
         qinfmap(nm) = prcp(nm)
         !
      endif   
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine compute_infiltration_cnb(dt)
   !
   ! Infiltration rate with Curve Number with recovery
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   real*4  :: Qq
   real*4  :: I
   !
   !$omp parallel &
   !$omp private ( Qq,I,nm )       
   !$omp do       
   !$acc parallel present( qinfmap, prcp, scs_rain, scs_Se, scs_P1, scs_F1, scs_S1, rain_T1, qinffield, inf_kr )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      ! If there is precip in this grid cell for this time step  
      !
      if (prcp(nm) > 0.0) then
         !
         ! Is raining now
         !
         if (scs_rain(nm) == 1) then
            !
            ! It was raining before; do nothing
            !
         else
            !
            ! Initialise these variables for new rainfall event
            !
            scs_P1(nm)          = 0.0               ! cumulative rainfall for this 'event'
            scs_F1(nm)          = 0.0               ! cumulative infiltration for this 'event'
            scs_S1(nm)          = scs_Se(nm)        ! S for this 'event'
            scs_rain(nm)        = 1                 ! logic used to determine if there is an event ongoing
            !
         endif
         ! 
         !  Compute cum rainfall
         ! 
         scs_P1(nm) = scs_P1(nm) + prcp(nm) * dt
         ! 
         ! Compute runoff
         ! 
         if (scs_P1(nm) > (sfacinf * scs_S1(nm)) ) then ! scs_S1 is S
            !
            Qq          = (scs_P1(nm) - (sfacinf * scs_S1(nm)))**2 / (scs_P1(nm) + (1.0 - sfacinf) * scs_S1(nm))  ! cumulative runoff in m
            I           = scs_P1(nm) - Qq                       ! cum infiltration this event
            qinfmap(nm) = (I - scs_F1(nm))/dt                   ! infiltration in m/s
            scs_F1(nm)  = I                                     ! cum infiltration this event
            !
         else
            !
            Qq          = 0.0                                   ! no runoff
            scs_F1(nm)  = scs_P1(nm)                            ! all rainfall is infiltrated
            qinfmap(nm) = prcp(nm)                              ! infiltration rate = rainfall rate
            !
         endif
         ! 
         ! Compute "remaining S", but note that scs_Se is not used in computation
         ! 
         scs_Se(nm)  = max(scs_Se(nm) - qinfmap(nm) * dt, 0.0)
         qinfmap(nm) = max(qinfmap(nm), 0.0)
         !
      else
         ! 
         ! It is not raining here
         !
         if (scs_rain(nm) == 1) then
            !
            ! if it was raining before; change logic and set rate to 0
            !
            scs_rain(nm)   = 0
            qinfmap(nm)    = 0.0
            rain_T1(nm)    = 0.0
            !
         endif
         !
         ! Add to recovery time
         !
         rain_T1(nm) = rain_T1(nm) + dt / 3600
         !
         ! compute recovery of S if time is larger than this
         !
         if (rain_T1(nm) > (0.06 / inf_kr(nm)) ) then	! Equation 4-37 from SWMM
            !
            ! note that scs_Se is S and qinffield is Smax
            !
            scs_Se(nm)  = scs_Se(nm) + (inf_kr(nm) * qinffield(nm) * dt / 3600)  ! scs_kr is recovery in hours 
            scs_Se(nm)  = min(scs_Se(nm), qinffield(nm))
            !
         endif
         !
      endif
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine compute_infiltration_gai(dt)
   !
   ! Infiltration rate with the Green-Ampt (GA) model
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   !
   !$omp parallel &
   !$omp private ( nm )
   !$omp do              
   !$acc parallel present( qinfmap, prcp, rain_T1,  &
   !$acc                  ksfield, GA_head, GA_sigma, GA_sigma_max, GA_F, GA_Lu, inf_kr )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      ! If there is precip in this grid cell for this time step?
      !
      if (prcp(nm) > 0.0) then
         !
         ! Is raining now
         !
         if (prcp(nm) < ksfield(nm)) then
            !
            ! Small amounts of rainfall - infiltration is same as soil
            !
            qinfmap(nm) = prcp(nm)                       ! infiltration is same as rainfall
            !
         else
            !
            ! Larger amounts of rainfall - Equation 4-27 from SWMM manual
            !
            if (GA_F(nm) < 1.0e-10) then
               !
               ! No cumulative infiltration yet (first timestep) - all rainfall infiltrates
               !
               qinfmap(nm) = prcp(nm)
               !
            else
               !
               qinfmap(nm) = (ksfield(nm) * (1.0 + (GA_head(nm) * GA_sigma(nm)) / GA_F(nm)))
               qinfmap(nm) = max(min(qinfmap(nm), prcp(nm)), 0.0)     ! never more than rainfall and never negative
               !
            endif
            !
         endif
         !
         ! Update sigma 
         !
         GA_sigma(nm) = max(GA_sigma(nm) - (qinfmap(nm) * dt / GA_Lu(nm)), 0.0)
         ! 
         ! Update others
         !
         GA_F(nm)    = GA_F(nm) + qinfmap(nm) * dt   ! internal cumulative rainfall from Green-Ampt
         rain_T1(nm) = 0.0                           ! recovery time not started
         !
      else
         ! 
         ! Not raining here
         !
         ! Add to recovery time
         !
         rain_T1(nm)     = rain_T1(nm) + dt / 3600      
         !
         ! Compute recovery of S if time is larger than this
         !
         if (rain_T1(nm) > (0.06 / inf_kr(nm)) ) then			! Equation 4-37 from SWMM
            ! 
            ! Update sigma 
            !
            GA_sigma(nm) = GA_sigma(nm) + (inf_kr(nm) * GA_sigma_max(nm) * dt / 3600)       ! Equation 4-35
            GA_sigma(nm) = min(GA_sigma(nm), GA_sigma_max(nm))                              ! never more than max
            !
            ! Update internal cumulative rainfall
            !
            GA_F(nm)    = max(GA_F(nm) - (inf_kr(nm) * GA_sigma_max(nm) * dt / 3600 * GA_Lu(nm)), 0.0)    ! Page 112 SWMM
            !
         endif
      endif
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine compute_infiltration_hor(dt)
   !
   ! Infiltration rate with the modified Horton model
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   real*4  :: Qq
   real*4  :: I
   real*4  :: hh_local
   !
   !$omp parallel &
   !$omp private  ( nm, Qq, I, hh_local )
   !$omp do              
   !$acc parallel present( qinfmap, prcp, cell_area_m2, cell_area, z_flags_iref, z_volume, zs, zb, rain_T1,  &
   !$acc                  horton_kd, horton_fc, horton_f0 )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      ! Get local water depth estimate
      !
      if (subgrid) then
         !
         if (crsgeo) then
            !
            hh_local = z_volume(nm) / cell_area_m2(nm)
            !
         else   
            !
            hh_local = z_volume(nm) / cell_area(z_flags_iref(nm))
            !
         endif
         !
      else
         !
         hh_local = zs(nm) - zb(nm)
         !
      endif
      !
      ! Check if there is water
      !
      if (hh_local> 0.0 .or. prcp(nm) > 0.0) then
         !
         ! Infiltrating here
         !
         ! Count how long this is already going.
         ! If rain_T1 was positive (recovery phase), reset it to 0 for this storm onset
         ! and do NOT apply the decrement yet — otherwise the first time step of a new
         ! storm would start with rain_T1 = -dt, underestimating infiltration capacity.
         !
         if (rain_T1(nm) > 0.0) then
            !
            rain_T1(nm) = 0.0
            !
         else
            !
            rain_T1(nm) = rain_T1(nm) - dt                                           ! negative amount of how long it is infiltrating
            !
         endif
         ! 
         ! Compute estimate of infiltration                                          ! Note that qinffield = horton_fc
         !
         I = exp(horton_kd(nm) * rain_T1(nm) / 3600)                                 ! note that horton_kd is factor in hours while dt is seconds
         !
         ! Stop keeping track of this when less than 1% left (same for time)
         !
         if (I < 0.01) then
            !
            I           = 0.0                           ! which reduces qinfmap to horton_fc
            rain_T1(nm) = rain_T1(nm) + dt              ! also make sure time doesn't further decrease
            qinfmap(nm) = horton_fc(nm) / 3600 / 1000   ! from mm/hr to m/s
            !
         else
            !
            qinfmap(nm) = (horton_fc(nm) + (horton_f0(nm) - horton_fc(nm)) * I) / 3600 / 1000 ! from mm/hr to m/s
            !
         endif
         !
         ! Check how much there can infiltrate
         !
         if (hh_local > 0.0) then
            !
            ! Qq = prcp(nm) * dt + (zs(nm) - zb(nm))  ! Qq is estimate in meter of how much water there is
            Qq = prcp(nm) * dt + hh_local             ! Qq is estimate in meter of how much water there is (MvO: using hh_local instead?)
            !
         else
            !
            Qq = prcp(nm) * dt                        ! if no water; only compare with rainfall
            !
         endif
         !
         ! Compare how much Horton wants to infiltrate
         !
         I = qinfmap(nm) * dt                                              ! I is estimate in meter of how much Horton allows
         !
         if (I > Qq) then
            !
            qinfmap(nm) = qinfmap(nm) * Qq / I                             ! scale Horton if capacity > available
            !
         endif
         !
      else
         !
         ! Not raining here NOR ponding
         !
         rain_T1(nm) = rain_T1(nm) + dt / horton_kr_kd                 ! positive amount of how long it is infiltrating
         qinfmap(nm) = 0.0
         !
      endif
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine compute_infiltration_r2d(dt)
   !
   ! Run-off coefficient: fixed percentage of the rainfall runs off, the remainder infiltrates
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4  :: dt
   !
   integer :: nm
   !
   !$omp parallel &
   !$omp private ( nm )
   !$omp do
   !$acc parallel present( qinfmap, qinffield, prcp )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      ! qinffield is the fraction of the rainfall that infiltrates (1 - run-off coefficient)
      ! Only acts on the rainfall of this time step, so never on water that is already in the cell
      !
      qinfmap(nm) = qinffield(nm) * max(prcp(nm), 0.0)   ! infiltration in m/s
      !
   enddo
   !$omp end do
   !$omp end parallel
   !$acc end parallel
   !
   end subroutine


   subroutine initialize_bucket_model()
   !
   ! Read the bucket model parameters and allocate its arrays.
   !
   ! Called from: initialize_infiltration (sfincs_infiltration)
   !
   use sfincs_data
   use sfincs_ncinput
   !
   implicit none
   !
   character*256 :: varname
   !
   if (netcdf_infiltration) then
      !
      write(logstr,'(a)')'Info    : turning on bucket model (linear reservoir)'
      call write_log(logstr, 0)
      !
      allocate(bucket_capacity(np))
      allocate(bucket_k(np))
      allocate(bucket_volume(np))
      allocate(bucket_drain_rate(np))
      allocate(bucket_loss(np))
      allocate(bucket_runoff(np))
      !
      bucket_capacity   = 0.0
      bucket_k          = 0.0
      bucket_volume     = 0.0
      bucket_drain_rate = 0.0
      bucket_loss       = 0.0
      bucket_runoff     = 0.0
      !
      ! Read from inffile (netcdf) - works for both regular and quadtree grids
      ! (read_netcdf_quadtree_to_sfincs stops if a variable is missing)
      !
      varname = 'bucket_smax'
      call read_netcdf_quadtree_to_sfincs(inffile, varname, bucket_capacity)
      bucket_capacity = bucket_capacity / 1000.0   ! mm to m
      !
      varname = 'bucket_k'
      call read_netcdf_quadtree_to_sfincs(inffile, varname, bucket_k)
      bucket_k = bucket_k / 3600.0   ! 1/hr to 1/s
      !
      varname = 'bucket_loss'
      call read_netcdf_quadtree_to_sfincs(inffile, varname, bucket_loss)
      !
      write(logstr,'(a,f10.4,a)')'Info    : bucket max capacity = ', maxval(bucket_capacity) * 1000.0, ' mm'
      call write_log(logstr, 0)
      write(logstr,'(a,f10.4,a)')'Info    : bucket max k        = ', maxval(bucket_k) * 3600.0, ' 1/hr'
      call write_log(logstr, 0)
      write(logstr,'(a,f6.3)')'Info    : bucket loss fraction = ', maxval(bucket_loss)
      call write_log(logstr, 0)
      !
   else
      !
      ! Allocate minimal arrays for OpenACC compatibility
      !
      allocate(bucket_capacity(1))
      allocate(bucket_k(1))
      allocate(bucket_volume(1))
      allocate(bucket_drain_rate(1))
      allocate(bucket_loss(1))
      allocate(bucket_runoff(1))
      bucket_capacity   = 0.0
      bucket_k          = 0.0
      bucket_volume     = 0.0
      bucket_drain_rate = 0.0
      bucket_loss       = 0.0
      bucket_runoff     = 0.0
      !
   endif
   !
   end subroutine


   subroutine compute_bucket_drainage(dt)
   !
   ! Bucket model with loss: linear reservoir + loss fraction (HBV/wflow style)
   !
   ! Steps per cell:
   !   1. P_eff = P * (1 - loss)       -- fraction lost to ET/deep percolation
   !   2. Fill bucket with P_eff (up to Smax capacity)
   !   3. Drain bucket: S(t+dt) = S(t)*exp(-k*dt), drainage returned as runoff
   !   4. qinfmap = P - runoff         -- net removal from surface
   !
   ! In continuity: zs += prcp*dt - qinfmap*dt = bucket_runoff*dt
   ! => Only bucket drainage reaches the surface water level
   !
   ! Literature: Linear reservoir (Nash, 1957), HBV soil moisture bucket (Bergstrom, 1995)
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: update_infiltration_map (sfincs_infiltration)
   !
   use sfincs_data
   !
   implicit none
   !
   real*4           :: dt
   integer          :: nm
   real*4           :: exp_factor
   real*4           :: drain_vol
   real*4           :: P_eff
   real*4           :: available_cap
   real*4           :: actual_inflow
   real*4           :: precip_rate
   !
   !$omp parallel do private(nm, exp_factor, drain_vol, P_eff, available_cap, actual_inflow, precip_rate)
   !$acc parallel present( kcs, prcp, qinfmap, bucket_volume, bucket_capacity, bucket_k, &
   !$acc                   bucket_drain_rate, bucket_loss, bucket_runoff )
   !$acc loop independent gang vector
   do nm = 1, np
      !
      if (kcs(nm) == 1 .and. bucket_k(nm) > 0.0) then
         !
         ! Step 1: Compute effective precipitation (after loss)
         !
         precip_rate = max(prcp(nm), 0.0)
         P_eff = precip_rate * (1.0 - bucket_loss(nm))             ! m/s after loss
         !
         ! Step 2: Fill bucket with effective precip (up to capacity)
         !
         if (bucket_capacity(nm) > 0.0) then
            available_cap = bucket_capacity(nm) - bucket_volume(nm)
            actual_inflow = min(P_eff * dt, available_cap)          ! m
         else
            ! No capacity limit (Smax = 0 means infinite)
            actual_inflow = P_eff * dt                              ! m
         endif
         bucket_volume(nm) = bucket_volume(nm) + actual_inflow
         !
         ! Step 3: Drain bucket (analytical linear reservoir)
         ! S(t+dt) = S(t) * exp(-k*dt), drainage = S(t) - S(t+dt)
         !
         exp_factor = exp(-bucket_k(nm) * dt)
         drain_vol = bucket_volume(nm) * (1.0 - exp_factor)        ! m drained this step
         bucket_volume(nm) = bucket_volume(nm) * exp_factor
         !
         ! Step 4: Bucket drainage becomes runoff returned to surface
         !
         bucket_runoff(nm) = drain_vol / dt                         ! m/s
         !
         ! Step 5: Set qinfmap = loss + what entered bucket - what drained back
         ! In continuity: zs += prcp*dt - qinfmap*dt
         ! Water balance: qinfmap = prcp*loss + actual_inflow/dt - bucket_runoff
         ! When bucket has room:  actual_inflow = P_eff*dt => qinfmap = prcp - bucket_runoff
         ! When bucket is full:   actual_inflow = 0       => qinfmap can be negative (drainage > inflow)
         !
         qinfmap(nm) = precip_rate * bucket_loss(nm) + actual_inflow / dt - bucket_runoff(nm)
         !
         bucket_drain_rate(nm) = bucket_runoff(nm)
         !
      else
         !
         qinfmap(nm) = 0.0
         bucket_drain_rate(nm) = 0.0
         bucket_runoff(nm) = 0.0
         !
      endif
      !
   enddo
   !$acc end parallel
   !$omp end parallel do
   !
   end subroutine

end module
