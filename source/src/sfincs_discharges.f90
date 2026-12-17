module sfincs_discharges
   
   use sfincs_log
   use sfincs_error
   
   type :: NormalFlow
     real*4 :: n    ! velocity exponent
     real*4 :: stt  ! sediment total transport capacity
     real*4 :: normal_water_depth
     real*4 :: normal_flow_velocity
     real*4 :: friction_coeff
     real*4 :: water_depth
     real*4 :: slope_flow_velocity
     real*4 :: discharge
     real*4 :: t1
     real*4 :: t2
     real*4 :: breach_width_waterline
     real*4 :: breach_width_total
     real*4 :: gamma0
     real*4 :: breach_bottom
     real*4 :: breach_level
     
   end type NormalFlow


contains
   !
   subroutine read_discharges()
   !
   ! Reads discharge files
   !
   use sfincs_data
   use sfincs_ncinput
   use quadtree
   !
   implicit none
   !
   real*4, dimension(:),     allocatable :: xsnk
   real*4, dimension(:),     allocatable :: ysnk
   real*4 :: xsnk_neighbor_tmp_right, ysnk_neighbor_tmp_right
   real*4 :: xsnk_neighbor_tmp_left, ysnk_neighbor_tmp_left
   real*4 :: xsnk_neighbor_tmp_up, ysnk_neighbor_tmp_up
   real*4 :: xsnk_neighbor_tmp_down, ysnk_neighbor_tmp_down
   real*4 :: xsnk_neighbor_tmp_upright, ysnk_neighbor_tmp_upright
   real*4 :: xsnk_neighbor_tmp_upleft, ysnk_neighbor_tmp_upleft
   real*4 :: xsnk_neighbor_tmp_downright, ysnk_neighbor_tmp_downright
   real*4 :: xsnk_neighbor_tmp_downleft, ysnk_neighbor_tmp_downleft, x_str, y_str
   !
   real*4 dummy, xsnk_tmp, ysnk_tmp, xsrc_tmp, ysrc_tmp
   !
   integer isrc, itsrc, idrn, nm, m, n, stat, j, iref, nmq, npars, ip,istruc
   integer nmq_right
   integer nmq_left, nmq_up, nmq_down, nmq_upright, nmq_upleft, nmq_downright, nmq_downleft
   
   real,    parameter :: target_length = 1000.0
   integer, parameter :: max_candidates = 100
   ! Temporary arrays for sorting
   real    :: dist_arr(nrstructures)
   integer :: idx_arr(nrstructures)
   integer :: k, n_closest, n_valid
   real    :: temp_dist,dist, total_length
   integer :: temp_idx
   logical :: found 
   
   !
   logical :: ok
   !
   character(len=256) :: drainage_line, message 
   !
   ! Read discharge points
   !
   nsrc  = 0
   ndrn  = 0
   ntsrc = 0
   itsrclast = 1
   !
   if (srcfile(1:4) /= 'none') then
      !
      ok = check_file_exists(srcfile, 'Source points file', .true.)
      !
      write(logstr,'(a)')'Info    : reading discharges'
      call write_log(logstr, 0)
      
      
      !
      ok = check_file_exists(srcfile, 'River input locations src file', .true.)      
      !
      open(500, file=trim(srcfile))
      do while(.true.)
         read(500,*,iostat = stat)dummy
         if (stat < 0) exit
         nsrc = nsrc + 1
      enddo
      rewind(500)
      !
   elseif (netsrcdisfile(1:4) /= 'none') then    ! FEWS compatible Netcdf discharge time-series input
      !
      ok = check_file_exists(netsrcdisfile, 'Netcdf river input netsrcdis file', .true.)       
      !
      call read_netcdf_discharge_data()  ! reads nsrc, ntsrc, xsrc, ysrc, qsrc, and tsrc
      !
      if ((tsrc(1) > (t0 + 1.0)) .or. (tsrc(ntsrc) < (t1 - 1.0))) then
         !
         write(logstr,'(a)')' WARNING! Times in discharge file do not cover entire simulation period!'
         call write_log(logstr, 1)
         !
      endif         
      !
   endif   
   !
   if (drnfile(1:4) /= 'none') then
      !
      write(logstr,'(a)')'Info    : reading drainage file'
      call write_log(logstr, 0)
      !
      ok = check_file_exists(drnfile, 'Drainage points drn file', .true.)
      !
      open(501, file=trim(drnfile))
      do while(.true.)
         read(501,*,iostat = stat)dummy
         if (stat < 0) exit
         ndrn = ndrn + 1
      enddo
      rewind(501)
   endif
   !
   nsrcdrn = nsrc + 2 * ndrn
   !
   if (nsrcdrn > 0) then
      allocate(nmindsrc(nsrcdrn))
      allocate(qtsrc(nsrcdrn))
      allocate(nmindsrc_neighbor_right(ndrn))
      allocate(nmindsrc_neighbor_left(ndrn))
      allocate(nmindsrc_neighbor_up(ndrn))
      allocate(nmindsrc_neighbor_down(ndrn))
      allocate(nmindsrc_neighbor_upright(ndrn))
      allocate(nmindsrc_neighbor_upleft(ndrn))
      allocate(nmindsrc_neighbor_downright(ndrn))
      allocate(nmindsrc_neighbor_downleft(ndrn))
      
      nmindsrc = 0
      nmindsrc_neighbor_right=0
      nmindsrc_neighbor_left=0
      nmindsrc_neighbor_up=0
      nmindsrc_neighbor_down=0
      nmindsrc_neighbor_upright=0
      nmindsrc_neighbor_upleft=0
      nmindsrc_neighbor_downright=0
      nmindsrc_neighbor_downleft=0
      qtsrc = 0.0
      ! These are needed to remember the previous breach width and write the breach width and breach level as output
      allocate(breach_width(ndrn))
      allocate(breach_width_old(ndrn))
      allocate(breach_level_gather(ndrn))
      breach_width = 0.0
      breach_width_old = 0.0
      breach_level_gather = 0.0
      
      ! These are needed to know if breach has started or not
      allocate(breach_started(ndrn))
      breach_started = 0.0
      allocate(breach_initial_duration(ndrn))
      breach_initial_duration = 0.0
      allocate(dtwave_log(ndrn))
      dtwave_log=3600
      
   endif
   !
   if (srcfile(1:4) /= 'none') then
      !
      ! Actually read src and dis files
      !
      allocate(xsrc(nsrc))
      allocate(ysrc(nsrc))
      !
      do n = 1, nsrc
         read(500,*)xsrc(n), ysrc(n)
      enddo
      close(500)
      !
      ! Read discharge time series
      !
      ok = check_file_exists(disfile, 'River discharge timeseries dis file', .true.)      
      !      
      open(502, file=trim(disfile))
      do while(.true.)
         read(502,*,iostat = stat)dummy
         if (stat < 0) exit
         ntsrc = ntsrc + 1
      enddo
      rewind(502)
      allocate(tsrc(ntsrc))
      allocate(qsrc(nsrc,ntsrc))
      do itsrc = 1, ntsrc
         read(502,*)tsrc(itsrc), (qsrc(isrc, itsrc), isrc = 1, nsrc)
      enddo
      close(502)
      !
      if ((tsrc(1) > (t0 + 1.0)) .or. (tsrc(ntsrc) < (t1 - 1.0))) then
         ! 
         write(logstr,'(a)')'Warning! Times in discharge file do not cover entire simulation period !'
         call write_log(logstr, 1)
         !
         if (tsrc(1) > (t0 + 1.0)) then
            ! 
            write(logstr,'(a)')'Warning! Adjusting first time in discharge time series !'
            call write_log(logstr, 1)
            !
            tsrc(1) = t0 - 1.0
            !
         else
            ! 
            write(logstr,'(a)')'Warning! Adjusting last time in discharge time series !'
            call write_log(logstr, 1)
            !
            tsrc(ntsrc) = t1 + 1.0
            !
         endif
         !
      endif   
      !
   endif  
   !
   if (nsrc > 0) then
      !
      ! Determine m and n indices of sources
      !
      do isrc = 1, nsrc
         !
         ! Find cell in quadtree first
         !
         nmq = find_quadtree_cell(xsrc(isrc), ysrc(isrc))
         !
         if (nmq > 0) then
            !
            nmindsrc(isrc) = index_sfincs_in_quadtree(nmq)
            !
         endif
         !         
      enddo
      !
      ! Don't need coordinates anymore, and xsrc and ysrc may be used for drainage points as well
      !
      deallocate(xsrc)
      deallocate(ysrc)
      !
   endif   
   !
   ! And now the drainage points
   !
   if (ndrn>0) then
      !
      write(logstr,'(a,a,a,i0,a)')' Reading ',trim(drnfile),' (', ndrn, ' drainage points found) ...'
      call write_log(logstr, 0)
      !         
      allocate(xsrc(ndrn))
      allocate(ysrc(ndrn))
      allocate(xsnk(ndrn))
      allocate(ysnk(ndrn))
      
      
      !
      allocate(drainage_type(ndrn))
      allocate(drainage_params(ndrn, 6))
      allocate(drainage_status(ndrn))
      allocate(drainage_status2(ndrn))

      allocate(drainage_distance(ndrn))
      allocate(drainage_fraction_open(ndrn))
      allocate(drainage_fraction_open2(ndrn))

      !
      drainage_params = 0.0
      drainage_distance = 0.0
      drainage_fraction_open = 1.0   ! initially fully open (should fix this based on zmin and zmax in params)
      drainage_fraction_open2 = 0.0   ! initially fully closed (should fix this based on zmin and zmax in params)

      drainage_status = 1            ! open (0=closed, 1=open, 2=closing, 3=opening)
      drainage_status2 = 0            ! closed (0=closed, 1=open, 2=closing, 3=opening)


             
      ! These are needed for Visser
      allocate(Initial_Visser(ndrn))
      allocate(running_Visser_phase2(ndrn))
      allocate(discharge_t1(ndrn))
      allocate(t1_Visser(ndrn))
      allocate(breach_bottom_Visser(ndrn))
      allocate(breach_width_waterline_Visser(ndrn))
      allocate(breach_width_avg_water_depth_Visser(ndrn))
      allocate(gamma0_Visser(ndrn))
      allocate(discharge_t2(ndrn))
      allocate(t2_Visser(ndrn))
      allocate(end_breaching(ndrn)) ! After phase 5 is done you can't go back to phase 4
      
      ! For finding the closest structure points to the drainage point
      allocate(drn_structure_indices(max_candidates, ndrn))
      allocate(drn_n_structures(ndrn))
      drn_structure_indices = 0
      drn_n_structures      = 0
      
      
      t2_Visser = 9e+38
      
      
      !
      do idrn = 1, ndrn
         !
         read(501, '(a)') drainage_line
         !
         ! First find out what type of drainage structure it is (integer 5th item in line)
         !
         read(drainage_line,*,iostat=stat)xsnk_tmp, ysnk_tmp, xsrc_tmp, ysrc_tmp, drainage_type(idrn)
         !
         npars = 0 ! Default (if npars stays 0, throw error)
         !
         if (drainage_type(idrn) == 1 .or. drainage_type(idrn) == 2 .or. drainage_type(idrn) == 3) then
            !
            ! Pump, culvert or check valve (1 parameter)
            !
            npars = 1
            !
         elseif (drainage_type(idrn) == 4 .or. drainage_type(idrn) == 5 .or. drainage_type(idrn)==6 .OR. drainage_type(idrn)==7) then
            !
            ! Controlled gate (6 parameters : width, sill elevation, manning, zmin, zmax, closing time)
            !
            npars = 6
            !
         elseif (drainage_type(idrn)==8 .or. drainage_type(idrn)==9 .or. drainage_type(idrn)==10 .or. drainage_type(idrn)==11 .or. drainage_type(idrn)==12 .or. drainage_type(idrn)==13) then
            !
			! Dike breaching
            ! Drainage_type 6: Verheij with submerge or free flow formula (6 parameters: z_crest, tbreach, z_min, B0, t_0, dike_core)
            ! Drainage_type 7: Verheij with Bates or free flow formula (6 parameters: z_crest, tbreach, z_min, B0, t_0, dike_core)
            ! Drainage_type 8: Tadesse with submerge or free flow formula (6 parameters: time of breaching, breach duration, final_breach_width, z_min, crest level of the dike, initial breach width)
            ! Drainage_type 9: Visser with submerge or free flow formula (working progress)
            

            
            npars = 6
            !
         endif
         !
         if (npars == 0) then
            !
            write(logstr,'(a,i0,a)')'Drainage type ', drainage_type(idrn), ' not recognized !'
            call stop_sfincs(logstr, -1)
            !
         endif               
         !
         if (npars == 1) then
            !
            ! Pump, culvert or check valve
            !
            read(drainage_line,*,iostat=stat)xsnk(idrn), ysnk(idrn), xsrc(idrn), ysrc(idrn), drainage_type(idrn), drainage_params(idrn,1)
            write(logstr,'(a)')'Warning ! These points will be skipped, please check your input!'
            call write_log(logstr, 0)
            !
         elseif (npars == 6) then
            !
            ! Controlled gate or dike breaching, needs 6 parameters
            !
            read(drainage_line,*,iostat=stat)xsnk(idrn), ysnk(idrn), xsrc(idrn), ysrc(idrn), drainage_type(idrn), drainage_params(idrn,1), drainage_params(idrn,2), drainage_params(idrn,3), drainage_params(idrn,4), drainage_params(idrn,5), drainage_params(idrn,6)
            !
         endif
         !
         if (stat /= 0) then
            !
            write(logstr,'(a,i0,a,i0,a)')'Drainage type ', drainage_type(idrn), ' requires ', npars, ' parameters !'
            call stop_sfincs(logstr, -1)
            !
         endif
         !
      enddo
      !
      close(501)
      !
      ! Determine nm indices of source and sinks
      !
      do idrn = 1, ndrn
         !
         ! Determine index of sink first
         !
         j = nsrc + idrn*2 - 1
         !
         nmq = find_quadtree_cell(xsnk(idrn), ysnk(idrn))
         !
         if (nmq > 0) then
            !
            nmindsrc(j) = index_sfincs_in_quadtree(nmq)
            !
         endif
         !
         ! And now the index of the source
         !
         j = nsrc + idrn * 2
         !
         nmq = find_quadtree_cell(xsrc(idrn), ysrc(idrn))
         !
         if (nmq > 0) then
            !
            nmindsrc(j) = index_sfincs_in_quadtree(nmq)
            !
         endif
         
         
         ! Choosing neighbor cells for the inside polder water level 
         !
         if (drainage_type(idrn) ==10) then
             xsnk_neighbor_tmp_right = z_xz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)
             ysnk_neighbor_tmp_right = z_yz(nmindsrc(nsrc + idrn*2))
             
             xsnk_neighbor_tmp_left = z_xz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)
             ysnk_neighbor_tmp_left = z_yz(nmindsrc(nsrc + idrn*2))
             
             xsnk_neighbor_tmp_up = z_xz(nmindsrc(nsrc + idrn*2)) 
             ysnk_neighbor_tmp_up = z_yz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)
             
             xsnk_neighbor_tmp_down = z_xz(nmindsrc(nsrc + idrn*2)) 
             ysnk_neighbor_tmp_down = z_yz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)
             
             xsnk_neighbor_tmp_upright = z_xz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)
             ysnk_neighbor_tmp_upright = z_yz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)  
             
             xsnk_neighbor_tmp_upleft = z_xz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)
             ysnk_neighbor_tmp_upleft = z_yz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)
             
             xsnk_neighbor_tmp_downright = z_xz(nmindsrc(nsrc + idrn*2)) + drainage_params(idrn, 4)
             ysnk_neighbor_tmp_downright = z_yz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)      
             
             xsnk_neighbor_tmp_downleft = z_xz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)
             ysnk_neighbor_tmp_downleft = z_yz(nmindsrc(nsrc + idrn*2)) - drainage_params(idrn, 4)
             
             nmq_right = find_quadtree_cell(xsnk_neighbor_tmp_right, ysnk_neighbor_tmp_right)
             nmq_left = find_quadtree_cell(xsnk_neighbor_tmp_left, ysnk_neighbor_tmp_left)
             nmq_up = find_quadtree_cell(xsnk_neighbor_tmp_up, ysnk_neighbor_tmp_up)
             nmq_down = find_quadtree_cell(xsnk_neighbor_tmp_down, ysnk_neighbor_tmp_down)
             nmq_upright = find_quadtree_cell(xsnk_neighbor_tmp_upright, ysnk_neighbor_tmp_upright)
             nmq_upleft = find_quadtree_cell(xsnk_neighbor_tmp_upleft, ysnk_neighbor_tmp_upleft)
             nmq_downright = find_quadtree_cell(xsnk_neighbor_tmp_downright, ysnk_neighbor_tmp_downright)
             nmq_downleft = find_quadtree_cell(xsnk_neighbor_tmp_downleft, ysnk_neighbor_tmp_downleft)
             !
             if (nmq > 0) then
                nmindsrc_neighbor_right(idrn) = index_sfincs_in_quadtree(nmq_right)
                nmindsrc_neighbor_left(idrn) = index_sfincs_in_quadtree(nmq_left)
                nmindsrc_neighbor_up(idrn) = index_sfincs_in_quadtree(nmq_up)
                nmindsrc_neighbor_down(idrn) = index_sfincs_in_quadtree(nmq_down)
                nmindsrc_neighbor_upright(idrn) = index_sfincs_in_quadtree(nmq_upright)
                nmindsrc_neighbor_upleft(idrn) = index_sfincs_in_quadtree(nmq_upleft)
                nmindsrc_neighbor_downright(idrn) = index_sfincs_in_quadtree(nmq_downright)
                nmindsrc_neighbor_downleft(idrn) = index_sfincs_in_quadtree(nmq_downleft)
             else
                nmindsrc_neighbor_right(idrn) = 0
                nmindsrc_neighbor_left(idrn) = 0
                nmindsrc_neighbor_up(idrn) = 0
                nmindsrc_neighbor_down(idrn) = 0
                nmindsrc_neighbor_upright(idrn) = 0
                nmindsrc_neighbor_upleft(idrn) = 0
                nmindsrc_neighbor_downright(idrn) = 0
                nmindsrc_neighbor_downleft(idrn) = 0
             endif
         else
             nmindsrc_neighbor_right(idrn) = 0
             nmindsrc_neighbor_left(idrn) = 0
             nmindsrc_neighbor_up(idrn) = 0
             nmindsrc_neighbor_down(idrn) = 0
             nmindsrc_neighbor_upright(idrn) = 0
             nmindsrc_neighbor_upleft(idrn) = 0
             nmindsrc_neighbor_downright(idrn) = 0
             nmindsrc_neighbor_downleft(idrn) = 0
         end if
         
         
         !
         ! Get coords of source and sink points, and compute distance between them
         ! This is needed for controlled gates (type 4)
         !
         xsnk_tmp = z_xz(nmindsrc(nsrc + idrn * 2 - 1))
         ysnk_tmp = z_yz(nmindsrc(nsrc + idrn * 2 - 1))
         xsrc_tmp = z_xz(nmindsrc(nsrc + idrn * 2))
         ysrc_tmp = z_yz(nmindsrc(nsrc + idrn * 2)) 
         !
         drainage_distance(idrn) = sqrt( (xsrc_tmp - xsnk_tmp)**2 + (ysrc_tmp - ysnk_tmp)**2 )
         !
         
         
         if (drainage_type(idrn) >5) then
             !
             ! Find per drainage point the closest structure points with total length >= 500m
             !
             do istruc = 1, nrstructures
                ip    = structure_uv_index(istruc)
                nm    = uv_index_z_nm(ip)
                x_str = z_xz(nm)
                y_str = z_yz(nm)
                dist_arr(istruc) = SQRT((xsnk_tmp - x_str)**2 + (ysnk_tmp - y_str)**2)
                idx_arr(istruc)  = istruc
            
            enddo
        
            ! Partial selection sort to find the max_candidates closest points
            n_closest = MIN(max_candidates, nrstructures)

            do k = 1, n_closest
                ! Find minimum distance from position k onwards
                n_valid = k
                do istruc = k + 1, nrstructures
                    if (dist_arr(istruc) < dist_arr(n_valid)) then
                        n_valid = istruc
                    endif
                enddo
                ! Swap k and n_valid
            
                temp_dist          = dist_arr(k)
                temp_idx           = idx_arr(k)
                dist_arr(k)        = dist_arr(n_valid)
                idx_arr(k)         = idx_arr(n_valid)
                dist_arr(n_valid)  = temp_dist
                idx_arr(n_valid)   = temp_idx
            enddo
        
            ! Now idx_arr(1:n_closest) are the n_closest structure indices sorted by distance
            ! Accumulate lengths until we reach target_length
            total_length = 0.0
            found        = .false.
            n_valid      = 0


            do k = 1, n_closest
                istruc       = idx_arr(k)
                total_length = total_length + structure_length_original(istruc)
                n_valid      = k
                if (total_length >= target_length) then
                    found = .true.
                    exit
                endif
                !write(logstr,'(a,i4,a,i4,a,f12.4,a,f12.4)') &
                !                            'Drainage: ', idrn, &
                !                            ' - idx_arr(k): ', idx_arr(k), &
                !                            ' -  structure_length_original(istruc)', structure_length_original(istruc), ' - total_length: ', total_length
                !call write_log(logstr, 1)
            enddo
        
            ! Check if we reached target length
            if (.not. found) then
                write(logstr,'(a,i0,a,f10.2,a,f10.2,a,f10.2,a,i0,a)') &
                    'WARNING: drainage point ', idrn, &
                    ' at (', xsnk_tmp, ',', ysnk_tmp, ') — could not reach target length of ', target_length, 'm with ', &
                    max_candidates, ' closest structure points. Increase max_candidates.'
                call write_log(logstr, 1)
            endif

            ! Store results
            drn_n_structures(idrn) = n_valid
            do k = 1, n_valid
                drn_structure_indices(k, idrn) = idx_arr(k)
            !    write(logstr,'(a,i4,a,i4,a,i4,a,f12.4)') &
            !                                'Drainage: ', idrn, &
            !                                ' - k: ', k, &
            !                                ' - idx_arr(k) ', idx_arr(k), ' - dist_arr(k): ', dist_arr(k)
           !     call write_log(logstr, 1)
            enddo
        end if
      enddo
      !

      
      deallocate(xsrc)
      deallocate(ysrc)
      deallocate(xsnk)
      deallocate(ysnk)
      !
      ! Check if all sink/source points have found an index
      if (any(nmindsrc == 0)) then
         !
         write(logstr,'(a)')'Warning ! For some sink/source drainage points no matching active grid cell was found!'
         call write_log(logstr, 0)
         write(logstr,'(a)')'Warning ! These points will be skipped, please check your input!'
         call write_log(logstr, 0)
         !
      endif      
      !
   endif
   !
   
   
   

   
   
   
   
   end subroutine
   !
   !
   !
   subroutine update_discharges(t, dt, tloop)
   !
   ! Update discharges
   !
   use sfincs_data
   use sfincs_Visser
   !
   implicit none
   !
   
   integer  :: count0
   integer  :: count1
   integer  :: count_rate
   integer  :: count_max
   real     :: tloop
   !
   real*8           :: t
   real*4           :: dt
   real*4           :: qq
   real*4           :: qq0
   !
   real*4           :: dzds, frac, wdt, zsill, zmin, zmax, mng, hgate, dfrac, tcls, topen, tclose
   real*4           :: m_afvoercoeff, dike_core, tbreach, z_crest, z_min, t_0, t_phase1, B0, Z, B, f1, f2, uc, dB, B_old, denom
   real*4           :: breach_duration, final_breach_width, t_end, dt_hr, tau_hr, H, dBdt
   real*4           :: stage, beta, beta1, beta0, breach_bottom, breach_level, test_value
   real*4           :: alpha, crest_level, W, polder_level, t0_Visser, crest_width
   real*4           :: d50, d90, Cf, Kappa, water_temperature, p, phi
   real*4           :: sediment_density, water_density, delta, dyn_viscosity, sediment_fall_velocity
   real*4           :: dstar, theta_crit, ni, k, breach_width_waterline, breach_width_total
   real*4           :: outside_water_level, polder_water_level, gamma0, gamma1, outside_level, h_breach, dike_width
   real*4           :: discharge_coeff, crit_water_depth, flow_velocity, water_depth, breach_width_avg_water_depth
   real*4           :: cell_width,zs_polder, r,h_crit
   real*4           :: hm01, tm01, Rc, Lm01, sm10, breaker_parameter, Cd, dike_normal_deg, wave_direction_deg,uc_cumbelas
   real*4           :: Ru2, Ru2_max, u, Pov, N_ow, D_step, angle_dike_wave, gamma_beta, gamma_f, gamma_b, include_discharge
   real*4           :: dh, h_up, h_down, h_breach_sub, h_diff, threshold, epsilon, qq_free, qq_sub, smooth_sign,mu_A
   character*256 :: formula
   type(NormalFlow) :: results_t1,results_t2,results_t3,results_t4,results_t5
   
   
   !
   integer          :: idir
   !
   integer isrc, itsrc, idrn, jin, jout, nmin, nmout 
   !
   call system_clock(count0, count_rate, count_max)
   !
   ! Compute instantaneous discharges from point sources
   !
   
   if (nsrc > 0) then
      do itsrc = itsrclast, ntsrc
         ! Find first point in time series large than t
         if (tsrc(itsrc) > t) then
            do isrc = 1, nsrc
               qtsrc(isrc) = qsrc(isrc, itsrc - 1) + (qsrc(isrc, itsrc) - qsrc(isrc, itsrc - 1)) * (t - tsrc(itsrc - 1)) / (tsrc(itsrc) - tsrc(itsrc - 1))
            enddo
            itsrclast = itsrc - 1
            exit
         endif
      enddo
      !
      !$acc update device(qtsrc)
      !
   endif
   !
   if (ndrn > 0) then
      !
      !$acc serial, present( z_volume, zs, zb, nmindsrc, qtsrc, drainage_type, drainage_params )
      do idrn = 1, ndrn
          breach_width_old(idrn) = breach_width(idrn)
         !
         jin  = nsrc + idrn * 2 - 1
         jout = nsrc + idrn * 2
         !
         nmin  = nmindsrc(jin)
         nmout = nmindsrc(jout)
         !
         if (nmin > 0 .and. nmout > 0) then
            !
            select case(drainage_type(idrn))
               !
               case(1)
                  !
                  ! Pump
                  !
                  qq = drainage_params(idrn, 1)
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
               case(2)
                  !
                  ! Culvert
                  !
                  if (zs(nmin)>zs(nmout)) then
                     !
                     qq  = drainage_params(idrn, 1) * sqrt(zs(nmin) - zs(nmout))
                     !
                  else
                     !
                     qq  = -drainage_params(idrn, 1) * sqrt(zs(nmout) - zs(nmin))
                     !
                  endif
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
               case(3)
                  !
                  ! Check valve (same as culvert, but only works in one direction)
                  !
                  if (zs(nmin) > zs(nmout)) then
                     !
                     qq = drainage_params(idrn, 1) * sqrt(zs(nmin) - zs(nmout))
                     !
                  else
                     !
                     qq = -drainage_params(idrn, 1) * sqrt(zs(nmout) - zs(nmin))
                     !
                  endif  
                  !
                  ! Make sure it can only flow from intake to outfall point
                  !
                  qq = max(qq, 0.0)
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
               case(4)
                  !
                  ! Controlled gate. Gate opens when water level at intake point is between zmin and zmax.
                  !
                  wdt   = drainage_params(idrn, 1)                        ! width
                  zsill = drainage_params(idrn, 2)                        ! sill elevation
                  mng   = drainage_params(idrn, 3)                        ! Manning's n
                  zmin  = drainage_params(idrn, 4)                        ! min water level for open
                  zmax  = drainage_params(idrn, 5)                        ! max water level for open
                  tcls  = drainage_params(idrn, 6)                        ! closing time (seconds)
                  !
                  dzds = (zs(nmout) - zs(nmin)) / drainage_distance(idrn) ! water level slope
                  frac = drainage_fraction_open(idrn)                     ! fraction open (from previous time step)
                  hgate = max(max(zs(nmin), zs(nmout)) - zsill, 0.0)      ! water depth
                  dfrac = dt / tcls                                       ! change in fraction open per time step
                  !
                  qq0 = -qtsrc(jin) / (wdt * max(frac, 0.001))            ! discharge (in m2/s) from previous time step, excluding fraction open
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
                  ! Get status of gate
                  !
                  if (drainage_status(idrn) == 0) then
                     !
                     ! Gate fully closed
                     !
                     if (zs(nmin) > zmin .and. zs(nmin) < zmax) then
                        !
                        ! Water level is in allowable range, so need to open the gate
                        !
                        drainage_status(idrn) = 3
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Opening structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 1) then
                     !
                     ! Gate fully open
                     !
                     if (zs(nmin) <= zmin .or. zs(nmin) >= zmax) then
                        !
                        ! Water level is NOT in allowable range, so need to close the gate
                        !
                        drainage_status(idrn) = 2
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Closing structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !                        
                     endif
                     !
                  endif                        
                  !
                  ! Update fraction open
                  !
                  if (drainage_status(idrn) == 2) then
                     !
                     ! Gate is closing
                     !
                     frac = frac - dfrac
                     !
                     if (frac < 0.0) then
                        !
                        ! Gate is now fully closed
                        !
                        frac = 0.0
                        drainage_status(idrn) = 0
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 3) then
                     !
                     ! Gate is opening
                     !
                     frac = frac + dfrac
                     !
                     if (frac > 1.0) then
                        !
                        ! Gate is now fully open
                        !
                        frac = 1.0
                        drainage_status(idrn) = 1
                        !
                     endif
                     !
                  endif
                  !
                  drainage_fraction_open(idrn) = frac
                  !
                  ! Use Bates et al. (2010) formulation to include inertia effects
                  !
                  qq = (qq0 - g * hgate * dzds * dt) / (1.0 + g * mng**2 * dt * abs(qq0) / hgate**(7.0 / 3.0))
                  !
                  ! Multiply with width and fraction open to get discharge in m3/s
                  !
                  qq = qq * wdt * frac
                  !
               case(5)
                  !
                  ! Controlled gate starts open. Gate opens and closes at set user input times (only, and once), still using closing time.
                  !
                  wdt   = drainage_params(idrn, 1)                        ! width
                  zsill = drainage_params(idrn, 2)                        ! sill elevation
                  mng   = drainage_params(idrn, 3)                        ! Manning's n
                  tclose = drainage_params(idrn, 4)                       ! time wrt tref for closing gate
                  topen  = drainage_params(idrn, 5)                       ! time wrt tref for opening gate
                  tcls  = drainage_params(idrn, 6)                        ! closing time (seconds)
                  !
                  dzds = (zs(nmout) - zs(nmin)) / drainage_distance(idrn) ! water level slope
                  frac = drainage_fraction_open(idrn)                     ! fraction open (from previous time step)
                  hgate = max(max(zs(nmin), zs(nmout)) - zsill, 0.0)      ! water depth
                  dfrac = dt / tcls                                       ! change in fraction open per time step
                  !
                  qq0 = -qtsrc(jin) / (wdt * max(frac, 0.001))            ! discharge (in m2/s) from previous time step, excluding fraction open
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
                  ! Get status of gate
                  !
                  if (drainage_status(idrn) == 0) then
                     !
                     ! Gate fully closed
                     !
                     if (t >= topen) then
                        !
                        ! Time has passed 'topen', so need to open the gate
                        !
                        drainage_status(idrn) = 3
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Opening structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 1) then
                     !
                     ! Gate fully open
                     !
                     if (t >= tclose .and. t < topen) then
                        !
                        ! Time has passed 'tclose', so need to close the gate
                        !
                        drainage_status(idrn) = 2
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Closing structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !                        
                     endif
                     !
                  endif                        
                  !
                  ! Update fraction open
                  !
                  if (drainage_status(idrn) == 2) then
                     !
                     ! Gate is closing
                     !
                     frac = frac - dfrac
                     !
                     if (frac < 0.0) then
                        !
                        ! Gate is now fully closed
                        !
                        frac = 0.0
                        drainage_status(idrn) = 0
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 3) then
                     !
                     ! Gate is opening
                     !
                     frac = frac + dfrac
                     !
                     if (frac > 1.0) then
                        !
                        ! Gate is now fully open
                        !
                        frac = 1.0
                        drainage_status(idrn) = 1
                        !
                     endif
                     !
                  endif
                  !
                  drainage_fraction_open(idrn) = frac
                  
                  !
                  ! Use Bates et al. (2010) formulation to include inertia effects
                  !
                  qq = (qq0 - g * hgate * dzds * dt) / (1.0 + g * mng**2 * dt * abs(qq0) / hgate**(7.0 / 3.0))
                  !
                  ! Multiply with width and fraction open to get discharge in m3/s
                  !
                  qq = qq * wdt * frac
                  ! 
               case(6)
                  !
                  ! Controlled gate starts closed. Gate opens and closes at set user input times (only, and once), still using closing time.
                  !
                  mu_A   = drainage_params(idrn, 1)                        ! width
                  zsill = drainage_params(idrn, 2)                        ! sill elevation
                  mng   = drainage_params(idrn, 3)                        ! Manning's n
                  tclose = drainage_params(idrn, 4)                       ! time wrt tref for closing gate
                  topen  = drainage_params(idrn, 5)                       ! time wrt tref for opening gate
                  tcls  = drainage_params(idrn, 6)                        ! closing time (seconds)
                  !
                  dzds = (zs(nmout) - zs(nmin)) / drainage_distance(idrn) ! water level slope
                  frac = drainage_fraction_open2(idrn)                     ! fraction open (from previous time step)
                  hgate = max(max(zs(nmin), zs(nmout)) - zsill, 0.0)      ! water depth
                  dfrac = dt / tcls                                       ! change in fraction open per time step
                  !
                  qq0 = -qtsrc(jin) / (wdt * max(frac, 0.001))            ! discharge (in m2/s) from previous time step, excluding fraction open
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
                  ! Get status of gate
                  !
                  if (drainage_status2(idrn) == 0) then
                     !
                     ! Gate fully closed
                     !
                     if (t >= topen .and. t < tclose) then
                        !
                        ! Time has passed 'topen', so need to open the gate
                        !
                        drainage_status2(idrn) = 3
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Opening structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !
                     endif
                     !
                  elseif (drainage_status2(idrn) == 1) then
                     !
                     ! Gate fully open
                     !
                     if (t >= tclose) then
                        !
                        ! Time has passed 'tclose', so need to close the gate
                        !
                        drainage_status2(idrn) = 2
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Closing structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !                        
                     endif
                     !
                  endif                        
                  !
                  ! Update fraction open
                  !
                  if (drainage_status2(idrn) == 2) then
                     !
                     ! Gate is closing
                     !
                     frac = frac - dfrac
                     !
                     if (frac < 0.0) then
                        !
                        ! Gate is now fully closed
                        !
                        frac = 0.0
                        drainage_status2(idrn) = 0
                        !
                     endif
                     !
                  elseif (drainage_status2(idrn) == 3) then
                     !
                     ! Gate is opening
                     !
                     frac = frac + dfrac
                     !
                     if (frac > 1.0) then
                        !
                        ! Gate is now fully open
                        !
                        frac = 1.0
                        drainage_status2(idrn) = 1
                        !
                     endif
                     !
                  endif
                  !
                  drainage_fraction_open2(idrn) = frac
                  
                  !! Submerged-orifice relation works beter for Katse Heule because the culvert is submerged all the time. so the discharge only depends on the water level difference and not the sill level.
                  h_diff = zs(nmin) - zs(nmout)
                  !mu_A = 19.6 Katse and 72,9 Brouwer
                  qq = sign(1.0, h_diff) * mu_A * frac * sqrt(2.0 * 9.81 * abs(h_diff))   ! m3/s
                  !
                  ! Use Bates et al. (2010) formulation to include inertia effects
                  !
                  !qq = (qq0 - g * hgate * dzds * dt) / (1.0 + g * mng**2 * dt * abs(qq0) / hgate**(7.0 / 3.0))
                  !
                  ! Multiply with width and fraction open to get discharge in m3/s
                  !
                  !qq = qq * wdt * frac

                   ! ---- write discharge to log ----

               case(7)
                  !
                  ! Controlled gate based on submerged flow formula. Gate opens when water level at intake point is between zmin and zmax.
                  !
                  mu_A   = drainage_params(idrn, 1)                        ! width
                  zsill = drainage_params(idrn, 2)                        ! sill elevation
                  mng   = drainage_params(idrn, 3)                        ! Manning's n
                  zmin  = drainage_params(idrn, 4)                        ! min water level for open
                  zmax  = drainage_params(idrn, 5)                        ! max water level for open
                  tcls  = drainage_params(idrn, 6)                        ! closing time (seconds)
                  !
                  dzds = (zs(nmout) - zs(nmin)) / drainage_distance(idrn) ! water level slope
                  frac = drainage_fraction_open(idrn)                     ! fraction open (from previous time step)
                  hgate = max(max(zs(nmin), zs(nmout)) - zsill, 0.0)      ! water depth
                  dfrac = dt / tcls                                       ! change in fraction open per time step
                  !
                  qq0 = -qtsrc(jin) / (wdt * max(frac, 0.001))            ! discharge (in m2/s) from previous time step, excluding fraction open
                  breach_width(idrn)=0.0
                  breach_level_gather(idrn)=0.0
                  !
                  ! Get status of gate
                  !
                  if (drainage_status(idrn) == 0) then
                     !
                     ! Gate fully closed
                     !
                     if (zs(nmin) > zmin .and. zs(nmin) < zmax) then
                        !
                        ! Water level is in allowable range, so need to open the gate
                        !
                        drainage_status(idrn) = 3
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Opening structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 1) then
                     !
                     ! Gate fully open
                     !
                     if (zs(nmin) <= zmin .or. zs(nmin) >= zmax) then
                        !
                        ! Water level is NOT in allowable range, so need to close the gate
                        !
                        drainage_status(idrn) = 2
                        !
                        write(logstr,'(a,i0,a,f0.1)')'INFO Gates - Closing structure ',idrn,' at t= ',t
                        call write_log(logstr, 0)                        
                        !                        
                     endif
                     !
                  endif                        
                  !
                  ! Update fraction open
                  !
                  if (drainage_status(idrn) == 2) then
                     !
                     ! Gate is closing
                     !
                     frac = frac - dfrac
                     !
                     if (frac < 0.0) then
                        !
                        ! Gate is now fully closed
                        !
                        frac = 0.0
                        drainage_status(idrn) = 0
                        !
                     endif
                     !
                  elseif (drainage_status(idrn) == 3) then
                     !
                     ! Gate is opening
                     !
                     frac = frac + dfrac
                     !
                     if (frac > 1.0) then
                        !
                        ! Gate is now fully open
                        !
                        frac = 1.0
                        drainage_status(idrn) = 1
                        !
                     endif
                     !
                  endif
                  !
                  drainage_fraction_open(idrn) = frac
                  
                  !! Submerged-orifice relation works beter for Katse Heule because the culvert is submerged all the time. so the discharge only depends on the water level difference and not the sill level.
                  h_diff = zs(nmin) - zs(nmout)
                  !mu_A = 19.6 Katse and 72,9 Brouwer
                  qq = sign(1.0, h_diff) * mu_A * frac * sqrt(2.0 * 9.81 * abs(h_diff))   ! m3/s
                  
               case(8)
                  !
                  ! Dike breaching based on Tadesse et al (2014)
                  ! Discharge through breach based on submerge and free flow equations
                  ! Flow through breach has a defined time limitation breach_duration, breach widening is not dependent on outside or inside water levels
                  ! Return flow is included
                  !
                  z_crest  = drainage_params(idrn, 1)              ! crest level of the dike
                  tbreach   = drainage_params(idrn, 2)             ! time of breaching, 
                  breach_duration   = drainage_params(idrn, 3)     ! breach_duration
                  z_min   = drainage_params(idrn, 4)               ! final_breach_level
                  final_breach_width = drainage_params(idrn, 5)    ! final_breach_width
                  B0 = drainage_params(idrn, 6)                    ! initial breach width
                  
                  
                  t_0  = breach_duration/10.0                      ! Time of phase 1 (lowering of crest), 1/10th of the total breach duration
                  t_phase1 = tbreach + t_0
                  t_end = tbreach + breach_duration
                  m_afvoercoeff = 1.0   ! afvoercoefficient, 
                  !
                  ! Updating dike dimensions (crest height and breach width)
                  !
                  if (t < tbreach ) then
                      !
                      ! Before breaching time, no changes
                      !
                      breach_level_gather(idrn) = z_crest
                      breach_width(idrn) = 0.0
                  elseif (t >= tbreach .and. t < t_phase1) then
                     !
                     ! Start of phase 1: lowering of the crest
                     !
                     Z = z_crest - (z_crest - z_min)*(t-tbreach)/t_0 ! lowering of the crest lineair with time at 1/10th of the breach duration
                     breach_level_gather(idrn) = Z
                     B = B0 + (final_breach_width - B0)*(t-tbreach)/breach_duration ! widening of the breach
                     breach_width(idrn) = B
                  elseif (t >= t_phase1 .and. t<=t_end) then
                     B = B0 + (final_breach_width - B0)*(t-tbreach)/breach_duration ! widening of the breach
                     breach_width(idrn) = B
                     breach_level_gather(idrn) = Z
                  else
                      ! After breach end time, final dimensions
                      breach_level_gather(idrn) = z_min
                      breach_width(idrn) = final_breach_width
                  endif
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                  if (t >= tbreach) then
                      
                        dh = zs(nmin) - zs(nmout)   ! signed, negative = return flow
                        h_up = max(zs(nmin), zs(nmout))   ! upstream level
                        h_down = min(zs(nmin), zs(nmout)) ! downstream level

                        ! h_breach based on upstream head (always positive), no flow if h_up < breach_level
                        h_breach = max(h_up - breach_level_gather(idrn), 0.0)
                        h_breach_sub = max(h_down - breach_level_gather(idrn), 0.0)

                        ! submergence ratio determines free vs submerged
                        h_diff = max(h_up - h_down, 0.0)  ! always >= 0
                        
                        threshold = (2.0/3.0) * h_up
                        epsilon = 1.0e-1  !
                        smooth_sign = dh / (abs(dh) + epsilon)

                        if (h_breach == 0.0) then
                            qq = 0.0
                        else if (h_down <= breach_level_gather(idrn) .or. h_down < threshold - epsilon) then
                            ! Free flow - either downstream below crest, or below submergence threshold
                            qq = 1.71 * breach_width(idrn)  * h_breach**1.5
                        else if (h_down > threshold + epsilon) then
                            ! Submerged flow
                            qq = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                        else
                            ! Transition zone
                            alpha = (h_down - (threshold - epsilon)) / (2.0 * epsilon)
                            qq_free = 1.71 * breach_width(idrn)  * h_breach**1.5
                            qq_sub  = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            qq = (1.0 - alpha) * qq_free + alpha * qq_sub
                        end if

                        qq = qq * smooth_sign 
                        
                        
                      
                  else
                      !
                      ! No discharge through dike if t<tbreach 
			          !
                      qq = 0.0 
                  endif
                   
               case(9)                 
                  ! Breaching based on BRES model (Visser 1998)
                  outside_level= drainage_params(idrn, 1)       ! outside groundlevel, called Zw in Visser
                  polder_level = drainage_params(idrn, 2)       ! polder groundlevel, called Zp in Visser
                  crest_level = drainage_params(idrn, 3)        ! crest level of the dike
                  crest_width   = drainage_params(idrn, 4)      ! Crest width of the dike
                  breach_level = drainage_params(idrn, 5)       ! Initial breach level
                  t0_Visser = drainage_params(idrn, 6)          ! Time of initiation of breaching
                  
                  !
                  outside_water_level = zs(nmin)
                  polder_water_level = zs(nmout)
                  m_afvoercoeff = 1.0   ! afvoercoefficient, 
                  !
                  ! Input parameters 
                  ! 
                  breach_bottom = 10.0 ! initial breach width
                  beta0 = 18.0  * 3.141592653589793 / 180.0 ! Inner slope angle of the dike (radians)
                  alpha =  15.0 * 3.141592653589793 / 180.0 ! Outside slope angle of the dike (radians), originally 32    
                  beta1 =  40 * 3.141592653589793 / 180.0 ! critical inside slope angle of the dike (radians)
                  d50 = 217.0/10**6 ! m, adjusted to 217 (from sommen Mario) adjusted for plaatzand 150, before it was 220
                  d90 = 331.0/10**6 ! m, adjusted to 331 instead of 350 from sommen Mario
                  Cf = 0.025 ! Friction coefficient
                  Kappa = 0.41 ! Von Karman constant
                  water_temperature = 17.0 ! degrees Celsius
                  water_density = 1025.0 ! kg/m3
                  p = 0.4 ! porosity
                  phi = 32.0 * 3.141592653589793 / 180.0! angle of repose (radian)
                  gamma0 = 80* 3.141592653589793 / 180.0 ! Breach slope (radian), aangepast naar 80 (op basis van sommen Mario), aangepast naar 60, eerst was het 32
                  gamma1 = 80* 3.141592653589793 / 180.0 ! Critical breach slope (radian), aangepast naar 80 (op basis van sommen Mario), aangepast naar 85, eerst was het 60
                  sediment_density = 2650
                  water_density = 1025
                  delta = (sediment_density - water_density) / water_density
                  dyn_viscosity = dynamic_viscosity(water_temperature, water_density)
                  sediment_fall_velocity = calc_sediment_fall_velocity(d50, delta, dyn_viscosity)
                  dstar = dimensionless_diameter(d50, delta, dyn_viscosity) 
                  formula = 'Shields'
                  theta_crit = critical_shields_parameter(dstar, formula)
                  ni = 0.48 ! Sheared porosity
                  k = 0.000231 ! permeability, adjusted to 2.31e-4 from 3.75e-4 based on sommen Mario might be different but probably not too much influence. can make a little smaller
                  
                  !
                  ! Calculating breaching geometry for phase 1 and 2, only needs to be done once
                  !
                  
                  !write(logstr,'(a,f12.1,a,f12.1)')'Phase 1 -- t2_Visser(idrn): ', t2_Visser(idrn),' and breach_width(idrn): ',breach_width(idrn)
                            !call write_log(logstr, 0)
                  if (t >= t0_Visser .AND. Initial_Visser(idrn) == 0.0) then
                        !
                        ! Needed for Phase 1, calculate only once
                        !
                        W = breach_crest_length(crest_width, crest_level, breach_level, alpha, beta0)
                        results_t1 = stage_1(t0_Visser, breach_bottom, polder_level, polder_water_level, breach_level, beta1, beta0, outside_water_level, gamma0, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)
                        t1_Visser(idrn) = results_t1%t1
                        Initial_Visser(idrn) = 1.0
                        results_t2 = stage_2(t1_Visser(idrn),polder_level, breach_bottom, breach_level, polder_water_level,beta1, outside_water_level, gamma0, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)
                        t2_Visser(idrn) = results_t2%t2
                        breach_bottom_Visser(idrn) = breach_bottom
                        breach_level_gather(idrn) = breach_level
                        write(logstr,'(a)') ' ----------------- DONE WITH INITIATION ----------------- '
                        call write_log(logstr, 0) 
                            
                  end if
                            
                  if (t >= t0_Visser .AND. Initial_Visser(idrn)==1) then
                      if (t0_Visser < t .and. t < t1_Visser(idrn)  .AND. outside_water_level>breach_level_gather(idrn)) then
                            !
                            ! Phase 1
                            !
                            W = breach_crest_length(crest_width, crest_level, breach_level, alpha, beta0) ! W is the dike crest width at breach level in meters
                            results_t1 = stage_1(t0_Visser, breach_bottom, polder_level, polder_water_level, breach_level, beta1, beta0, outside_water_level, gamma0, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)
                            discharge_t1(idrn) = results_t1%discharge
                            breach_bottom_Visser(idrn) = breach_bottom
                            breach_level_gather(idrn) = breach_level
                            breach_width_waterline_Visser(idrn) = results_t1%breach_width_waterline
                            breach_width(idrn) = results_t1%breach_width_avg_water_depth
                            gamma0_Visser(idrn) = gamma0
                            Initial_Visser(idrn) = 1.0
                            

                            !write(logstr,'(a,f12.1,a,f12.1)')'Phase 1 -- t2_Visser(idrn): ', t2_Visser(idrn),' and breach_width(idrn): ',breach_width(idrn)
                            !call write_log(logstr, 0) 
                            !write(logstr,'(a, f12.1)') 'TIME: ', t
                            !call write_log(logstr, 0) 
                      elseif (t1_Visser(idrn) < t .AND. t < t2_Visser(idrn)  .AND. outside_water_level>breach_level_gather(idrn) ) then
                            !
                            ! Phase 2, calculate only once
                            !
                            W = breach_crest_length(crest_width, crest_level, breach_level, alpha, beta0) !! TO DO: change beta0 to beta1 for phase 2
                            results_t2 = stage_2(t1_Visser(idrn),polder_level, breach_bottom, breach_level, polder_water_level,beta1, outside_water_level, gamma0, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)
                            discharge_t2(idrn) = results_t2%discharge
                            breach_bottom_Visser(idrn) = breach_bottom
                            breach_level_gather(idrn) = breach_level
                            breach_width_waterline_Visser(idrn) = results_t2%breach_width_waterline
                            breach_width(idrn) = results_t2%breach_width_avg_water_depth
                            gamma0_Visser(idrn) = gamma0
                            !write(logstr,'(a,f12.1,a,f12.1)')'Phase 2 -- t2_Visser(idrn): ', t2_Visser(idrn),' and breach_width(idrn): ',breach_width(idrn)
                            !call write_log(logstr, 0) 
                            !write(logstr,'(a, f12.1)') 'TIME: ', t
                            !call write_log(logstr, 0) 
                      elseif (t> t2_Visser(idrn)  .AND. outside_water_level>breach_level_gather(idrn) ) then
                              !breach_bottom = breach_bottom_Visser(idrn)
                              !breach_level = breach_level_gather(idrn)
                              !gamma0 = gamma0_Visser(idrn)
                              !breach_width_waterline = breach_width_waterline_Visser(idrn)
                              !breach_width_avg_water_depth_Visser = breach_width_avg_water_depth_Visser(idrn)
                              !breach_width_total = breach_width(idrn)
                              crit_water_depth = calc_crit_water_depth(outside_water_level, breach_level_gather(idrn), breach_bottom_Visser(idrn), gamma1)

                              if (breach_level_gather(idrn) - outside_level > 0.0) then ! if the breach is above the outside groundlevel
                                    ! 
                                    ! Phase 3
                                    !
                                    !results_t3 = stage_3(dt,breach_width_total, breach_width_waterline, theta_crit, ni, dstar, k, sediment_density, water_density, outside_level, polder_level, breach_bottom, breach_level, polder_water_level,beta1, outside_water_level, gamma0,gamma1, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)
                                    results_t3 = stage_3(dt,breach_width(idrn), breach_width_waterline_Visser(idrn), theta_crit, ni, dstar, k, sediment_density, water_density, outside_level, polder_level, breach_bottom_Visser(idrn), breach_level_gather(idrn), polder_water_level,beta1, outside_water_level, gamma0_Visser(idrn),gamma1, alpha, W, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity)

                                    breach_bottom_Visser(idrn) = results_t3%breach_bottom
                                    breach_level_gather(idrn) = results_t3%breach_level
                                    breach_width_waterline_Visser(idrn) = results_t3%breach_width_waterline 
                                    breach_width(idrn) = results_t3%breach_width_avg_water_depth 
                                    gamma0_Visser(idrn) = results_t3%gamma0
                                    !write(logstr,'(a,f12.1,a,f12.1)')'Phase 3 -- discharge: ', results_t3%discharge,' and breach_width(idrn): ',breach_width(idrn)
                                    !call write_log(logstr, 0) 
                      
                              else if (polder_water_level - breach_level_gather(idrn) <= crit_water_depth) then
                                    ! 
                                    ! Phase 4
                                    !           
                                    !write(logstr,'(a,f12.4,a,f12.4,a,f12.4,a,f12.4)')'Phase 4 check -- breach_width(idrn): ', breach_width(idrn),' and breach_bottom_Visser(idrn): ',breach_bottom_Visser(idrn), ' - crest_level', crest_level, ' - breach_level_gather(idrn)', breach_level_gather(idrn)
                                    !call write_log(logstr, 0) 
                                    results_t4 = stage_4(dt, breach_width(idrn), breach_width_waterline_Visser(idrn), theta_crit, ni, dstar, k, sediment_density, water_density, outside_level, polder_level, breach_bottom_Visser(idrn), breach_level_gather(idrn), polder_water_level, outside_water_level, gamma1, alpha, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity) 
                                    breach_bottom_Visser(idrn) = results_t4%breach_bottom
                                    breach_level_gather(idrn) = results_t4%breach_level
                                    breach_width_waterline_Visser(idrn) = results_t4%breach_width_waterline 
                                    breach_width(idrn) = results_t4%breach_width_avg_water_depth 
                                    gamma0_Visser(idrn) = gamma0
                                    m_afvoercoeff = results_t4%afvoercoeff
                      
                              else if (outside_water_level > polder_water_level .AND. outside_water_level>breach_level_gather(idrn)) then
                                    ! 
                                    ! Phase 5
                                    !                            
                                    results_t5 = stage_5(dt, breach_width(idrn), breach_width_waterline_Visser(idrn), theta_crit, beta1, ni, dstar, k, sediment_density, water_density, outside_level, polder_level, breach_bottom_Visser(idrn), breach_level_gather(idrn), polder_water_level, outside_water_level, gamma1, alpha, crest_level, d50, d90, Cf, kappa, delta, p, phi, sediment_fall_velocity) 
                                    breach_bottom_Visser(idrn) = results_t5%breach_bottom
                                    breach_level_gather(idrn) = results_t5%breach_level
                                    breach_width_waterline_Visser(idrn) = results_t5%breach_width_waterline 
                                    
                                    breach_width(idrn) = results_t5%breach_width_avg_water_depth 
                                    gamma0_Visser(idrn) = gamma0
                                    m_afvoercoeff = results_t5%afvoercoeff
                                    !write(logstr,'(a,f12.1,a,f12.1)')'Phase 5 -- breach_level_gather(idrn): ', breach_level_gather(idrn),' and breach_width(idrn): ',breach_width(idrn)
                                    !call write_log(logstr, 0) 
                              
                              end if 
                        end if
                  else
                        !
                        ! Before breaching time, no changes
                        !                      
                        breach_level_gather(idrn) = crest_level
                        breach_width(idrn) = 0.0  
                  end if
                  
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                  
                  
                  if (t >= tbreach) then
                      
                        dh = zs(nmin) - zs(nmout)   ! signed, negative = return flow
                        h_up = max(zs(nmin), zs(nmout))   ! upstream level
                        h_down = min(zs(nmin), zs(nmout)) ! downstream level

                        ! h_breach based on upstream head (always positive), no flow if h_up < breach_level
                        h_breach = max(h_up - breach_level_gather(idrn), 0.0)
                        h_breach_sub = max(h_down - breach_level_gather(idrn), 0.0)

                        ! submergence ratio determines free vs submerged
                        h_diff = max(h_up - h_down, 0.0)  ! always >= 0
                        
                        threshold = (2.0/3.0) * h_up
                        epsilon = 1.0e-1  !
                        smooth_sign = dh / (abs(dh) + epsilon)

                        if (h_breach == 0.0) then
                            qq = 0.0
                        else if (h_down <= breach_level_gather(idrn) .or. h_down < threshold - epsilon) then
                            ! Free flow - either downstream below crest, or below submergence threshold
                            qq = 1.71 * breach_width(idrn)  * h_breach**1.5
                        else if (h_down > threshold + epsilon) then
                            ! Submerged flow
                            qq = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                        else
                            ! Transition zone
                            alpha = (h_down - (threshold - epsilon)) / (2.0 * epsilon)
                            qq_free = 1.71 * breach_width(idrn)  * h_breach**1.5
                            qq_sub  = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            qq = (1.0 - alpha) * qq_free + alpha * qq_sub
                        end if

                        qq = qq * smooth_sign 
                        
                        
                      
                  else
                      !
                      ! No discharge through dike if t<tbreach 
			          !
                      qq = 0.0 
                  endif
                   

            case(10)
                  ! USING NEIGHBOR CELL FOR OUTSIDE WATER LEVEL, NOT THE DRAINAGE CELL
                  ! Dike breaching based on Verheij (2003) 
                  ! Discharge through breach based on submerge and free flow equations
                  ! Return flow is included
                  ! Flow through breach has no time limitation, breach is widening if outside water level is higher than inside or vise versa
                  !   
                  z_crest  = drainage_params(idrn, 1)              ! initial crest level
                  tbreach   = drainage_params(idrn, 2)             ! time of breaching
                  z_min  = drainage_params(idrn, 3)                ! lowest elevation of breach
                  cell_width   = drainage_params(idrn, 4)          ! cell width or distance to use neighboring cell for the inside water level !! CAREFUL WITH COORDINATE SYSTEM, if EPSG29882 you can just add a width, but might not work with other coordinate systems
                  t_0  = drainage_params(idrn, 5)                  ! time to reach lowest breach elevation
                  include_discharge = drainage_params(idrn, 6)             ! 0 means does not include discharge, 1 means includes discharge
                  !
				  t_phase1 = tbreach + t_0
				  m_afvoercoeff = 1.0   ! afvoercoefficient
                  B0 = 10.0 ! initial breach width                  
                  
                  if (include_discharge == 0.0) then
                    zs_polder = (zs(nmout)+ zs(nmindsrc_neighbor_right(idrn))+ zs(nmindsrc_neighbor_left(idrn))+ zs(nmindsrc_neighbor_up(idrn))+ zs(nmindsrc_neighbor_down(idrn))+ zs(nmindsrc_neighbor_upright(idrn))+ zs(nmindsrc_neighbor_upleft(idrn))+ zs(nmindsrc_neighbor_downright(idrn))+ zs(nmindsrc_neighbor_downleft(idrn)))/9 ! inside water level
                  elseif (include_discharge == 1.0) then
                    zs_polder = (zs(nmout)+ zs(nmindsrc_neighbor_right(idrn)))/2 ! inside water level
                  elseif (include_discharge == 2.0) then
                      zs_polder = zs(nmindsrc_neighbor_right(idrn)) ! inside water level
                  end if
                  B_old = breach_width(idrn)
                  write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') 't: ', t, 'polder water level:', zs(nmout), ' - average of neighbor cells:', zs_polder
                  call write_log(logstr,0)
                  
                  dike_core = 1.0
                  
				  if (dike_core == 1.0) then
				    !
					! dike core made of sand
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.2
				  elseif (dike_core == 2.0) then
				    !
					! dike core made of clay
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.5        
                  endif
                  
                  !
                  ! Updating dike dimensions (crest height and breach width)
                  !

                  if (t >= tbreach) then ! if time is after the provided start of the breaching, update the breach geometry
                      if (t < t_phase1) then ! phase 1 only linear lowering of the crest with provided time it takes to do so, no widening yet
                        !
                        ! Start of phase 1: lowering of the crest
                        !
						breach_width(idrn) = B0 ! no widening of the breach yet
                        Z = z_crest - (z_crest - z_min)*(t-tbreach)/t_0 ! lowering of the crest lineair with time provided by t_0
                        breach_level_gather(idrn) = Z
                      elseif (t >= t_phase1) then ! phase 2, widening of the breach, crest is at minimum. No time restrictions
                        !
						! Start of phase 2: widening, Once phase 2 begins, crest is at minimum
						!
                        Z = z_min
                        breach_level_gather(idrn) = Z

                        ! Choose downstream level per your earlier logic (breach level or polder water level, depending which one is the highest!! 
                        if (zs(nmout) > z_min) then
                            H = zs(nmin) - zs_polder
                        else
                            H = zs(nmin) - z_min
                        endif

                        ! Prevent negative head (no widening if no driving head or if polder water level is higher than outisde water level) 
                        H = MAX(H, 0.0)
                        

                        ! Convert time since phase2 start to hours if your formulation expects hours
                        ! Your earlier (15) used /3600, so keep consistency here:
                        tau_hr = (t - t_phase1) / 3600.0
                        dt_hr  = dt / 3600.0

                        ! Denominator term: 1 + (f2*g/uc) * (t_i - t0)
                        denom = 1.0 + (f2 * g / uc) * tau_hr
                        denom = MAX(denom, 1.0e-12)   ! safety

                        ! dB/dt at time t_i  [units: m/hour if dt_hr used]
                        dBdt = (f1 * f2 / LOG(10.0)) * ( (g * H)**1.5 ) / (uc*uc) * (1.0 / denom)

                        ! No negative widening rate
                        dBdt = MAX(dBdt, 0.0)

                        ! update width
                        breach_width(idrn) = B_old + dBdt * dt_hr
                    endif
                    
                  else
                      ! Before breaching time, no changes
                      breach_level_gather(idrn) = z_crest
                      breach_width(idrn) = 0.0
                  endif
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                   
                    if (t >= tbreach) then
                        !if (include_discharge == 0.0) then ! does NOT include zs_polder in discharge calculations
                        !    dh = zs(nmin) - zs(nmout)   ! signed, negative = return flow
                        !    h_up = max(zs(nmin), zs(nmout))   ! upstream level
                         !   h_down = min(zs(nmin), zs(nmout)) ! downstream level
                        !elseif (include_discharge == 1.0) then ! does  include zs_polder in discharge calculations
                        dh = zs(nmin) - zs_polder   ! signed, negative = return flow
                        h_up = max(zs(nmin), zs_polder)   ! upstream level
                        h_down = min(zs(nmin), zs_polder) ! downstream level
                        !end if
                                               
                        ! h_breach based on upstream head (always positive), no flow if h_up < breach_level
                        h_breach = max(h_up - breach_level_gather(idrn), 0.0)
                        h_breach_sub = max(h_down - breach_level_gather(idrn), 0.0)

                        ! submergence ratio determines free vs submerged
                        h_diff = max(h_up - h_down, 0.0)  ! always >= 0
                        
                        threshold = (2.0/3.0) * h_up
                        epsilon = MAX(abs(h_up)*0.01,1e-1)  !
                        smooth_sign = dh / (abs(dh) + epsilon)
                            
                        if (h_breach == 0.0) then
                            qq = 0.0
                        else if (h_down <= breach_level_gather(idrn) .or. h_down < threshold - epsilon) then
                            ! Free flow - either downstream below crest, or below submergence threshold
                            qq = 1.71 * breach_width(idrn)  * h_breach**1.5
                            !write(logstr,'(a,f12.4,a,f12.4)') 'FREE FLOW -qq:', qq* smooth_sign , ' - sea water level:', zs(nmin)
                            !call write_log(logstr,0)
                        else if (h_down > threshold + epsilon) then
                            ! Submerged flow
                            qq = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            !write(logstr,'(a,f12.4,a,f12.4)') 'SUBMERGED FLOW -qq:', qq* smooth_sign , ' - sea water level:', zs(nmin)
                            !call write_log(logstr,0)    
                        else
                            ! Transition zone
                            alpha = (h_down - (threshold - epsilon)) / (2.0 * epsilon)
                            qq_free = 1.71 * breach_width(idrn)  * h_breach**1.5
                            qq_sub  = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            qq = (1.0 - alpha) * qq_free + alpha * qq_sub
                        end if
                            
                        qq = qq * smooth_sign 
                        
                    else
                        !
                        ! No discharge through dike if t<tbreach 
			            !
                        qq = 0.0 
                    endif
        
                  
             case(11)
                  ! CRITERIA FOR START OF BREACHING BASED ON CRITICAL WATER LEVEL
                  ! Dike breaching based on Verheij (2003) 
                  ! Discharge through breach based on submerge and free flow equations
                  ! Return flow is included
                  ! Flow through breach has no time limitation, breach is widening if outside water level is higher than inside or vise versa
                  !   
                  
                  z_crest  = drainage_params(idrn, 1)              ! initial crest level
                  h_crit   = drainage_params(idrn, 2)             ! critical water level after which breaching occurs
                  z_min  = drainage_params(idrn, 3)                ! lowest elevation of breach
                  B0   = drainage_params(idrn, 4)                  ! initial breach width  
                  t_0  = drainage_params(idrn, 5)                  ! time to reach lowest breach elevation
                  dike_core = drainage_params(idrn, 6)             ! material of dike core (1 = sand and 2 = clay)
                  !
				  
				  m_afvoercoeff = 1.0   ! afvoercoefficient
                  B_old = breach_width(idrn)
                  
				  if (dike_core == 1.0) then
				    !
					! dike core made of sand
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.2
				  elseif (dike_core == 2.0) then
				    !
					! dike core made of clay
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.5        
                  endif
                  
                  
                  !!!! STARTING CRITERIA FOR BREACHING, IF OUTSIDE WATER LEVEL IS HIGHER THAN CRITICAL WATER LEVEL, THEN BREACHING STARTS
                  
                  if (breach_started(idrn) == 0) then
                      if (zs(nmin)>h_crit) then                            
                          breach_started(idrn)=t ! Start breaching at this time
                            write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') 'breach_started(idrn): ', breach_started(idrn), ' - t: ', t, ' - t_phase1: ', t_phase1
                            call write_log(logstr, 1) 
                      end if
                  end if
                  
                  !
                  ! Updating dike dimensions (crest height and breach width)
                  !

                  if (breach_started(idrn)> 0.0) then ! if time is after the provided start of the breaching, update the breach geometry
                      !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- breaching -- t: ', t, ' - t_phase1: ', t_phase1, ' - tbreach: ', tbreach
                      !call write_log(logstr, 1)
                      t_phase1 = breach_started(idrn) + t_0
                      if (t < t_phase1) then ! phase 1 only linear lowering of the crest with provided time it takes to do so, no widening yet
                        !
                        ! Start of phase 1: lowering of the crest
                        !
						breach_width(idrn) = B0 ! no widening of the breach yet
                        Z = z_crest - (z_crest - z_min)*(t-breach_started(idrn))/t_0 ! lowering of the crest lineair with time provided by t_0
                        breach_level_gather(idrn) = Z
                      
                      elseif (t >= t_phase1) then ! phase 2, widening of the breach, crest is at minimum. No time restrictions
                        !
						! Start of phase 2: widening, Once phase 2 begins, crest is at minimum
						!
                        Z = z_min
                        breach_level_gather(idrn) = Z

                        ! Choose downstream level per your earlier logic (breach level or polder water level, depending which one is the highest!! 
                        if (zs(nmout) > z_min) then
                            H = zs(nmin) - zs(nmout)
                        else
                            H = zs(nmin) - z_min
                        endif

                        ! Prevent negative head (no widening if no driving head or if polder water level is higher than outisde water level) 
                        H = MAX(H, 0.0)
                        

                        ! Convert time since phase2 start to hours if your formulation expects hours
                        ! Your earlier (15) used /3600, so keep consistency here:
                        tau_hr = (t - t_phase1) / 3600.0
                        dt_hr  = dt / 3600.0

                        ! Denominator term: 1 + (f2*g/uc) * (t_i - t0)
                        denom = 1.0 + (f2 * g / uc) * tau_hr
                        denom = MAX(denom, 1.0e-12)   ! safety

                        ! dB/dt at time t_i  [units: m/hour if dt_hr used]
                        dBdt = (f1 * f2 / LOG(10.0)) * ( (g * H)**1.5 ) / (uc*uc) * (1.0 / denom)

                        ! No negative widening rate
                        dBdt = MAX(dBdt, 0.0)

                        ! update width
                        breach_width(idrn) = B_old + dBdt * dt_hr
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- t: ', t, ' - t_phase1: ', t_phase1, ' - dt: ', dt
                        !call write_log(logstr, 1) 
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- breach_width(idrn): ', breach_width(idrn), ' - breach_level_gather(idrn): ', breach_level_gather(idrn), ' - t: ', t
                        !call write_log(logstr, 1) 
                    endif
                    
                  else
                      ! Before breaching time, no changes
                      breach_level_gather(idrn) = z_crest
                      breach_width(idrn) = 0.0
                  endif
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                  
                  if (breach_started(idrn)> 0.0) then
                      !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- breach_level_gather(idrn): ', breach_level_gather(idrn), ' - zs(nmin): ', zs(nmin), ' - zs(nmout): ', zs(nmout)
                      !call write_log(logstr, 1) 
                      if (breach_level_gather(idrn) > MAX(zs(nmin), zs(nmout))) then
                            !
                            ! Dike crest higher than out- and inside water level, so no flow
                            !
                            qq = 0.0
                      elseif (min(zs(nmin),zs(nmout)) > (2.0/3.0)*max(zs(nmin),zs(nmout))) then
                            !
                            ! Fully submerged flow
                            !
                            h_breach = max(min(zs(nmin),zs(nmout))- breach_level_gather(idrn), 0.0)
				            qq = m_afvoercoeff * breach_width(idrn)  * h_breach * sqrt(2.0 * 9.81 * (max(MAX(zs(nmin), zs(nmout))-MIN(zs(nmin), zs(nmout)),0.0))) 
                            if (zs(nmout)>zs(nmin)) then
                                qq = -qq ! return flow
                            end if
                      else
                            !
                            ! Free flow
                            !
                            h_breach = max(max(zs(nmin),zs(nmout))- breach_level_gather(idrn), 0.0)
                            qq = 1.71 * breach_width(idrn)* (h_breach)**1.5 
                            if (zs(nmout)>zs(nmin)) then
                              qq = -qq ! return flow
                            end if
                      endif
                  else
                      !
                      ! No discharge through dike if t<tbreach 
			          !
                      qq = 0.0 
                  endif  
                  
              case(12)
                  ! CRITERIA FOR START OF BREACHING BASED ON CRITICAL WATER LEVEL AND DURATION
                  ! Dike breaching based on Verheij (2003) 
                  ! Discharge through breach based on submerge and free flow equations
                  ! Return flow is included
                  ! Flow through breach has no time limitation, breach is widening if outside water level is higher than inside or vise versa
                  !   
                  
                  z_crest  = drainage_params(idrn, 1)              ! initial crest level
                  h_crit   = drainage_params(idrn, 2)             ! critical water level after which breaching occurs
                  z_min  = drainage_params(idrn, 3)                ! lowest elevation of breach
                  B0   = drainage_params(idrn, 4)                  ! initial breach width  
                  t_0  = drainage_params(idrn, 5)                  ! time to reach lowest breach elevation
                  dike_core = drainage_params(idrn, 6)             ! material of dike core (1 = sand and 2 = clay)
                  !
				  
				  m_afvoercoeff = 1.0   ! afvoercoefficient
                  B_old = breach_width(idrn)
                  
				  if (dike_core == 1.0) then
				    !
					! dike core made of sand
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.2
				  elseif (dike_core == 2.0) then
				    !
					! dike core made of clay
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.5        
                  endif
                  
                  
                  !!!! STARTING CRITERIA FOR BREACHING, IF OUTSIDE WATER LEVEL IS HIGHER THAN CRITICAL WATER LEVEL, THEN BREACHING STARTS
                  
                  if (breach_started(idrn) == 0) then
                      if (zs(nmin)>h_crit) then
                          breach_initial_duration(idrn) = breach_initial_duration(idrn) + dt
                          if (breach_initial_duration(idrn)>3600) then
                              breach_started(idrn)=t ! Start breaching at this time
                          end if                          
                      else
                          breach_initial_duration(idrn) = 0.0
                      end if
                      write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') 'zs(nmin): ', zs(nmin), ' - t: ', t, ' - breach_initial_duration(idrn): ', breach_initial_duration(idrn)
                      call write_log(logstr, 1)       
                  end if
                  
                  
                  
                  !
                  ! Updating dike dimensions (crest height and breach width)
                  !

                  if (breach_started(idrn)> 0.0) then ! if time is after the provided start of the breaching, update the breach geometry
                      !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- breaching -- t: ', t, ' - t_phase1: ', t_phase1, ' - tbreach: ', tbreach
                      !call write_log(logstr, 1)
                      t_phase1 = breach_started(idrn) + t_0
                      if (t < t_phase1) then ! phase 1 only linear lowering of the crest with provided time it takes to do so, no widening yet
                        !
                        ! Start of phase 1: lowering of the crest
                        !
						breach_width(idrn) = B0 ! no widening of the breach yet
                        Z = z_crest - (z_crest - z_min)*(t-breach_started(idrn))/t_0 ! lowering of the crest lineair with time provided by t_0
                        breach_level_gather(idrn) = Z
                      
                      elseif (t >= t_phase1) then ! phase 2, widening of the breach, crest is at minimum. No time restrictions
                        !
						! Start of phase 2: widening, Once phase 2 begins, crest is at minimum
						!
                        Z = z_min
                        breach_level_gather(idrn) = Z

                        ! Choose downstream level per your earlier logic (breach level or polder water level, depending which one is the highest!! 
                        if (zs(nmout) > z_min) then
                            H = zs(nmin) - zs(nmout)
                        else
                            H = zs(nmin) - z_min
                        endif

                        ! Prevent negative head (no widening if no driving head or if polder water level is higher than outisde water level) 
                        H = MAX(H, 0.0)
                        

                        ! Convert time since phase2 start to hours if your formulation expects hours
                        ! Your earlier (15) used /3600, so keep consistency here:
                        tau_hr = (t - t_phase1) / 3600.0
                        dt_hr  = dt / 3600.0

                        ! Denominator term: 1 + (f2*g/uc) * (t_i - t0)
                        denom = 1.0 + (f2 * g / uc) * tau_hr
                        denom = MAX(denom, 1.0e-12)   ! safety

                        ! dB/dt at time t_i  [units: m/hour if dt_hr used]
                        dBdt = (f1 * f2 / LOG(10.0)) * ( (g * H)**1.5 ) / (uc*uc) * (1.0 / denom)

                        ! No negative widening rate
                        dBdt = MAX(dBdt, 0.0)

                        ! update width
                        breach_width(idrn) = B_old + dBdt * dt_hr
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- t: ', t, ' - t_phase1: ', t_phase1, ' - dt: ', dt
                        !call write_log(logstr, 1) 
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- breach_width(idrn): ', breach_width(idrn), ' - breach_level_gather(idrn): ', breach_level_gather(idrn), ' - t: ', t
                        !call write_log(logstr, 1) 
                    endif
                    
                  else
                      ! Before breaching time, no changes
                      breach_level_gather(idrn) = z_crest
                      breach_width(idrn) = 0.0
                  endif
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                  
                  if (breach_started(idrn)> 0.0) then
                      !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- breach_level_gather(idrn): ', breach_level_gather(idrn), ' - zs(nmin): ', zs(nmin), ' - zs(nmout): ', zs(nmout)
                      !call write_log(logstr, 1) 
                      if (breach_level_gather(idrn) > MAX(zs(nmin), zs(nmout))) then
                            !
                            ! Dike crest higher than out- and inside water level, so no flow
                            !
                            qq = 0.0
                      elseif (min(zs(nmin),zs(nmout)) > (2.0/3.0)*max(zs(nmin),zs(nmout))) then
                            !
                            ! Fully submerged flow
                            !
                            h_breach = max(min(zs(nmin),zs(nmout))- breach_level_gather(idrn), 0.0)
				            qq = m_afvoercoeff * breach_width(idrn)  * h_breach * sqrt(2.0 * 9.81 * (max(MAX(zs(nmin), zs(nmout))-MIN(zs(nmin), zs(nmout)),0.0))) 
                            if (zs(nmout)>zs(nmin)) then
                                qq = -qq ! return flow
                            end if
                      else
                            !
                            ! Free flow
                            !
                            h_breach = max(max(zs(nmin),zs(nmout))- breach_level_gather(idrn), 0.0)
                            qq = 1.71 * breach_width(idrn)* (h_breach)**1.5 
                            if (zs(nmout)>zs(nmin)) then
                              qq = -qq ! return flow
                            end if
                      endif
                  else
                      !
                      ! No discharge through dike if t<tbreach 
			          !
                      qq = 0.0 
                  endif      
                  
                  case(13)
                  ! CRITERIA FOR START OF BREACHING BASED ON CUMULATIEVE OVERTOPPING DISCHARGE
                  ! Dike breaching based on Verheij (2003) 
                  ! Discharge through breach based on submerge and free flow equations
                  ! Return flow is included
                  ! Flow through breach has no time limitation, breach is widening if outside water level is higher than inside or vise versa
                  !   
                  
                  z_crest  = drainage_params(idrn, 1)              ! initial crest level
                  uc_cumbelas   = drainage_params(idrn, 2)             ! critical water level after which breaching occurs
                  z_min  = drainage_params(idrn, 3)                ! lowest elevation of breach
                  B0   = drainage_params(idrn, 4)                  ! initial breach width  
                  t_0  = drainage_params(idrn, 5)                  ! time to reach lowest breach elevation
                  dike_normal_deg = drainage_params(idrn, 6)             ! Direction of the outward-facing normal of the dike (degrees). Example: a north-facing slope has normal = 0°, east-facing = 90°.

                  !
				  
				  m_afvoercoeff = 1.0   ! afvoercoefficient
                  B_old = breach_width(idrn)
                  dike_core =1.0
				  if (dike_core == 1.0) then
				    !
					! dike core made of sand
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.2
				  elseif (dike_core == 2.0) then
				    !
					! dike core made of clay
					!
					f1 = 1.3
					f2 = 0.04
					uc = 0.5        
                  endif
                  
                  !uc_cumbelas = 3.5 ! critical stroomsnelheid
                  !!!! STARTING CRITERIA FOR BREACHING, IF OUTSIDE WATER LEVEL IS HIGHER THAN CRITICAL WATER LEVEL, THEN BREACHING STARTS
                  
                  if (breach_started(idrn) == 0) then

                        Rc = z_crest - zs(nmin)

                        ! ---- OVERTOPPING (snapwave only) ----
                        if (snapwave .and. hm0(nmin) == hm0(nmin) .and. t > dtwave_log(idrn)) then

                            if (hm0(nmin) > 0.0 .and. Rc >= 0) then

                                dtwave_log(idrn) = dtwave_log(idrn) + dtwave

                                ! Wave parameters
                                hm01   = hm0(nmin)
                                tm01   = sw_tp(nmin)
                                Lm01   = g * tm01**2.0 / (2.0 * pi)
                                sm10   = hm01 / Lm01
                                alpha  = 0.523599
                                breaker_parameter = TAN(alpha) / SQRT(hm01 / Lm01)

                                ! Obliquity correction
                                angle_dike_wave = mod(mean_wave_direction(nmin) - dike_normal_deg + 180.0, 360.0) - 180.0

                                if (ABS(angle_dike_wave) > 90.0) then
                                    gamma_beta = 0.0
                                elseif (ABS(angle_dike_wave) >= 80.0) then
                                    gamma_beta = 0.736
                                else
                                    gamma_beta = 1.0 - 0.0033 * ABS(angle_dike_wave)
                                end if

                                ! Roughness correction
                                gamma_f = merge(1.15 * hm01**0.5, 1.0, hm01 < 0.75)
                                gamma_b = 1.0

                                ! Runup
                                Ru2     = MIN(1.65 * gamma_b * gamma_f * gamma_beta * breaker_parameter * hm01, &
                                              1.0  * gamma_f * gamma_beta * (4.0 - 1.5 / SQRT(gamma_b * breaker_parameter)) * hm01)

                                ! Damage accumulation from overtopping
                                if (Ru2 > Rc) then
                                    u = 1.35 * SQRT(9.81 * (Ru2 - Rc))
                                    if (u > uc_cumbelas) then
                                        Pov   = EXP(-(SQRT(-LOG(0.02)) * Rc / Ru2)**2)
                                        N_ow  = dtwave / tm01 * Pov
                                        D_step = N_ow * (u**2 - uc_cumbelas**2)
                                        breach_initial_duration(idrn) = breach_initial_duration(idrn) + D_step
                                        !write(logstr,'(a,f12.4,a,f12.4,a,i4,a,f12.4)') &
                                        !'Damage because of overtopping AT t: ', t, &
                                        !' - D: ', breach_initial_duration(idrn), &
                                        !' - Breach ID: ', idrn, ' - N_ow check: ', N_ow
                                        !call write_log(logstr, 1)
                                    end if
                                end if

                            end if

                        end if

                        ! ---- OVERFLOW (always, when Rc < 0) ----
                        if (Rc < 0) then
                            !u = 0.6 * SQRT(2.0 * 9.81 * ABS(Rc))
                            !if (u > uc_cumbelas) then
                            !    D_step = dt * (u**2 - uc_cumbelas**2)
                            !    breach_initial_duration(idrn) = breach_initial_duration(idrn) + D_step
                            !end if
                            write(logstr,'(a,f12.4,a,f12.4,a,f12.4,a,i4,a,f12.4)') &
                                    'BREACH STARTING because of overflow AT t: ', t, &
                                ' -  z_crest: ', z_crest, ' - zs(nmin): ', zs(nmin), ' - Breach ID: ', idrn, ' - Rc: ', Rc
                            call write_log(logstr, 1)
                            breach_started(idrn) = t
                        end if

                        ! ---- CHECK BREACH THRESHOLD ----
                        if (breach_initial_duration(idrn) >= 7000) then
                            if (Rc < 0) then
                                write(logstr,'(a,f12.4,a,f12.4,a,i4,a,f12.4)') &
                                    'BREACH STARTING because of overflow AT t: ', t, &
                                    ' - D: ', breach_initial_duration(idrn), &
                                    ' - Breach ID: ', idrn, ' - dt check: ', dt
                            else
                                write(logstr,'(a,f12.4,a,f12.4,a,i4,a,f12.4)') &
                                    'BREACH STARTING because of overtopping AT t: ', t, &
                                    ' - D: ', breach_initial_duration(idrn), &
                                    ' - Breach ID: ', idrn, ' - N_ow check: ', N_ow
                            end if
                            call write_log(logstr, 1)
                            breach_started(idrn) = t
                        end if

                    end if
                  
                  
                  
                  !
                  ! Updating dike dimensions (crest height and breach width)
                  !

                  if (breach_started(idrn)> 0.0) then ! if time is after the provided start of the breaching, update the breach geometry
                      
                      t_phase1 = breach_started(idrn) + t_0
                      if (t < t_phase1) then ! phase 1 only linear lowering of the crest with provided time it takes to do so, no widening yet
                        !
                        ! Start of phase 1: lowering of the crest
                        !
						breach_width(idrn) = B0 ! no widening of the breach yet
                        Z = z_crest - (z_crest - z_min)*(t-breach_started(idrn))/t_0 ! lowering of the crest lineair with time provided by t_0
                        breach_level_gather(idrn) = Z
                      
                      elseif (t >= t_phase1) then ! phase 2, widening of the breach, crest is at minimum. No time restrictions
                        !
						! Start of phase 2: widening, Once phase 2 begins, crest is at minimum
						!
                        Z = z_min
                        breach_level_gather(idrn) = Z

                        ! Choose downstream level per your earlier logic (breach level or polder water level, depending which one is the highest!! 
                        if (zs(nmout) > z_min) then
                            H = zs(nmin) - zs(nmout)
                        else
                            H = zs(nmin) - z_min
                        endif

                        ! Prevent negative head (no widening if no driving head or if polder water level is higher than outisde water level) 
                        H = MAX(H, 0.0)
                        

                        ! Convert time since phase2 start to hours if your formulation expects hours
                        ! Your earlier (15) used /3600, so keep consistency here:
                        tau_hr = (t - t_phase1) / 3600.0
                        dt_hr  = dt / 3600.0

                        ! Denominator term: 1 + (f2*g/uc) * (t_i - t0)
                        denom = 1.0 + (f2 * g / uc) * tau_hr
                        denom = MAX(denom, 1.0e-12)   ! safety

                        ! dB/dt at time t_i  [units: m/hour if dt_hr used]
                        dBdt = (f1 * f2 / LOG(10.0)) * ( (g * H)**1.5 ) / (uc*uc) * (1.0 / denom)

                        ! No negative widening rate
                        dBdt = MAX(dBdt, 0.0)

                        ! update width
                        breach_width(idrn) = B_old + dBdt * dt_hr
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- t: ', t, ' - t_phase1: ', t_phase1, ' - dt: ', dt
                        !call write_log(logstr, 1) 
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') ' -- PHASE 2 -- breach_width(idrn): ', breach_width(idrn), ' - breach_level_gather(idrn): ', breach_level_gather(idrn), ' - t: ', t
                        !call write_log(logstr, 1) 
                    endif
                    !write(logstr,'(a,i8,a,f12.4,a,f12.4,a,f12.4)') ' -- breaching ', idrn,' -- t: ', t, ' - breach_width(idrn) : ', breach_width(idrn) , ' - breach_width(idrn) : ', breach_width(idrn) 
                    !call write_log(logstr, 1)
                  else
                      ! Before breaching time, no changes
                      breach_level_gather(idrn) = z_crest
                      breach_width(idrn) = 0.0
                  endif
                  
                  !
                  ! Now that the breaching geometry is updated, compute discharge through the breach
                  !
                  
                  if (breach_started(idrn)> 0.0) then
                      
                        dh = zs(nmin) - zs(nmout)   ! signed, negative = return flow
                        h_up = max(zs(nmin), zs(nmout))   ! upstream level
                        h_down = min(zs(nmin), zs(nmout)) ! downstream level
                        !end if
                                               
                        ! h_breach based on upstream head (always positive), no flow if h_up < breach_level
                        h_breach = max(h_up - breach_level_gather(idrn), 0.0)
                        h_breach_sub = max(h_down - breach_level_gather(idrn), 0.0)

                        ! submergence ratio determines free vs submerged
                        h_diff = max(h_up - h_down, 0.0)  ! always >= 0
                        
                        threshold = (2.0/3.0) * h_up
                        epsilon = MAX(abs(h_up)*0.01,1e-1)  !
                        smooth_sign = dh / (abs(dh) + epsilon)
                            
                        if (h_breach == 0.0) then
                            qq = 0.0
                        else if (h_down <= breach_level_gather(idrn) .or. h_down < threshold - epsilon) then
                            ! Free flow - either downstream below crest, or below submergence threshold
                            qq = 1.71 * breach_width(idrn)  * h_breach**1.5
                            !write(logstr,'(a,f12.4,a,f12.4)') 'FREE FLOW -qq:', qq* smooth_sign , ' - sea water level:', zs(nmin)
                            !call write_log(logstr,0)
                        else if (h_down > threshold + epsilon) then
                            ! Submerged flow
                            qq = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            !write(logstr,'(a,f12.4,a,f12.4)') 'SUBMERGED FLOW -qq:', qq* smooth_sign , ' - sea water level:', zs(nmin)
                            !call write_log(logstr,0)    
                        else
                            ! Transition zone
                            alpha = (h_down - (threshold - epsilon)) / (2.0 * epsilon)
                            qq_free = 1.71 * breach_width(idrn)  * h_breach**1.5
                            qq_sub  = m_afvoercoeff * breach_width(idrn)  * h_breach_sub * sqrt(2.0 * 9.81 * h_diff)
                            qq = (1.0 - alpha) * qq_free + alpha * qq_sub
                        end if
                            
                        qq = qq * smooth_sign 
                        !write(logstr,'(a,i8,a,f12.4,a,f12.4,a,f12.4)') ' -- breaching ', idrn,' -- t: ', t, ' - qq: ', qq, ' - dh: ', dh
                        !call write_log(logstr, 1)
                    else
                        !
                        ! No discharge through dike if t<tbreach 
			            !
                        qq = 0.0 
                    endif     
                   ! ---- write discharge to log ----    
                  end select

            !
            ! Add some relaxation
            ! structure_relax in seconds => gives ratio between new and old discharge (default 10s)
            !   
            !if (idrn == 4) then
            !    write(logstr,'(a,f12.4)') 'Discharge before relaxation ', qq
            !    call write_log(logstr, 1)
            !end if
            qq = 1.0 / (structure_relax/dt) * qq + (1.0 - (1.0 / (structure_relax/dt))) * -qtsrc(jin)
            !if (idrn == 4) then
            !    write(logstr,'(a,f12.4)') 'Discharge after relaxation ', qq
            !    call write_log(logstr, 1)
            !end if
            !write(logstr,'(a,f12.1,a,f12.1)')' -- relax qq: ', qq,' with structure_relax: ',structure_relax
            !call write_log(logstr, 0)   
            !   
            ! Limit discharge based on available volume in cell (regular or subgrid)
            !   

            if (subgrid) then
                
               !
               if (qq > 0.0) then
                  qq = min(qq, max(z_volume(nmin), 0.0) / dt)
               else
                  qq = max(qq, -max(z_volume(nmout), 0.0) / dt)
               endif
               
               !if (idrn == 4) then
               !     write(logstr,'(a,f12.4)') 'Discharge after subgrid ', qq
               !     call write_log(logstr, 1)
               ! end if
               !write(logstr,'(a,f12.1,a,g12.4)')'limit discharge based on available volume in cel qq: ', qq,' dt: ',dt
               !call write_log(logstr, 0)  
               !write(logstr,'(a,f12.1,a,f12.4)')'volume available in:: in: ', z_volume(nmin),' out: ',z_volume(nmout)
               !call write_log(logstr, 0)
               !
            else
               !
               if (qq > 0.0) then
                  qq = min(qq, max((zs(nmin) - zb(nmin)) * cell_area(z_flags_iref(nmin)), 0.0) / dt)
               else
                  qq = max(qq, -max((zs(nmout) - zb(nmout)) * cell_area(z_flags_iref(nmout)), 0.0) / dt)
               endif
               !
            endif
            !      
            qtsrc(jin)  = -qq 
            qtsrc(jout) = qq

            !
         endif
         !
      enddo
      !$acc end serial
      !
   endif
   !
   call system_clock(count1, count_rate, count_max)
   tloop = tloop + 1.0 * (count1 - count0) / count_rate
   !
   end subroutine

end module
