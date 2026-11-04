   module sfincs_structures

   use sfincs_error
   use sfincs_log
   
   contains

   subroutine read_structures()
   !
   ! Reads all structures file
   !
   use sfincs_data
   !
   implicit none
   !
   ! First thin dams (kcs will be set to 0)
   !
   call read_thin_dams()
   !
   ! And now structures (kcs will be set to 3)
   !
   nrstructures = 0
   !
   if (weirfile(1:4) /= 'none') then
      !
      ! if Weir (type = 1), 2 parameters
      !
      ! Parameter 1 : Weir level (w.r.t. ref datum)
      ! Parameter 2 : Cd
      !
      ! if Weir (type = 2), 2 parameters
      !
      ! Parameter 1 : Weir level (w.r.t. ref datum)
       ! Parameter 2 : dike normal angle in degrees (0 degrees is north, increasing clockwise)
      if (snapwave) then
          call write_log('------------ CALCULATING OVERTOPPING AND OVERFLOW ------------', 1)
          call read_structure_file(weirfile, 2, 2) ! if there are waves, use weir type 2, which contains wave overtopping
      else
          call write_log('------------ CALCULATING OVERFLOW ------------', 1)
          call read_structure_file(weirfile, 1, 2) 
      end if
      !call read_structure_file(weirfile, 1, 2)
      !
   endif
   !
   end subroutine


   subroutine read_structure_file(filename,itype,npars)
   !
   ! Reads structures file
   !
   use sfincs_data
   use quadtree
   use geometry
   !
   implicit none
   !
   integer ip, nm, nmu, nthd, nrows, ncols, irow, stat, ithd, n, m, ii, itype
   integer nstruc, npars, ipar, iuv, nuv, irefnm, irefnmu
   !
   real      :: dummy
   real      :: xuv1
   real      :: yuv1
   real      :: xuv2
   real      :: yuv2
   real      :: xuv
   real      :: yuv
   real      :: xstr1
   real      :: ystr1
   real      :: xstr2
   real      :: ystr2
   real      :: dst1
   real      :: dst2
   real      :: wfac
   real      :: height
   real      :: x1
   real      :: y1
   real      :: x2
   real      :: y2
   real      :: x0a
   real      :: y0a
   real      :: x0b
   real      :: y0b
   real      :: d   
   integer   :: nr_points
   integer   :: indx
   integer   :: iref
   integer   :: idir
   real*4    :: xpa,xpb,ypa,ypb
   real*4    :: dxs
   logical   :: okay
   !
   character :: cdummy
   character*256 :: filename
   !
   real*4, dimension(:),   allocatable   :: xthd
   real*4, dimension(:),   allocatable   :: ythd
   real*4, dimension(:,:), allocatable   :: pars
   real*4, dimension(:,:), allocatable   :: strucpars
   real*4, dimension(:),   allocatable   :: lngth
   real*4, dimension(2)                  :: xp
   real*4, dimension(2)                  :: yp
   !
   integer,   dimension(:), allocatable  :: ipol
   integer,   dimension(:), allocatable  :: uv_indices   
   integer,   dimension(:), allocatable  :: vertices 
   integer*1, dimension(:), allocatable  :: istruc
   !
   write(logstr,'(a)')'Info    : reading weir file'
   call write_log(logstr, 0)
   !
   okay = check_file_exists(filename, 'Weir file', .true.)
   !
   ! Read structures file
   !
   nthd   = 0
   nstruc = nrstructures
   !
   allocate(istruc(npuv))
   istruc = 0
   !
   allocate(strucpars(npars,npuv))
   strucpars = 0.0
   strucpars(1,:) = -9999.0 ! height
   !
   allocate(lngth(npuv))
   lngth = 0.0
   !
   ! First count number of polylines
   !
   open(500, file=trim(filename))
   do while(.true.)
      read(500,*,iostat = stat)cdummy
      if (stat<0) exit     
      read(500,*,iostat = stat)nrows,ncols
      if (stat<0) exit
      nthd = nthd + 1
      do irow = 1, nrows
         read(500,*)dummy
      enddo
   enddo
   rewind(500)
   !
   ! Loop through polylines
   !
   do ithd = 1, nthd
      !
      read(500,*,iostat = stat)cdummy
      read(500,*,iostat = stat)nrows,ncols
      if (stat<0) exit
      allocate(xthd(nrows))
      allocate(ythd(nrows))
      allocate(pars(npars,nrows))
      select case(npars)
      case(1)
         do irow = 1, nrows
            read(500,*)xthd(irow),ythd(irow),pars(1,irow)
         enddo
      case(2)
         do irow = 1, nrows
            read(500,*)xthd(irow),ythd(irow),pars(1,irow),pars(2,irow)
         enddo
      case(3)
         do irow = 1, nrows
            read(500,*)xthd(irow),ythd(irow),pars(1,irow),pars(2,irow),pars(3,irow)
         enddo
      end select
      !
      call find_uv_points_intersected_by_polyline(uv_indices, vertices, nr_points, xthd, ythd, nrows)
      !
      ! Now loop through uv points to get the length and determine parameters
      !
      do iuv = 1, nr_points
         !
         indx = uv_indices(iuv)
         irow = vertices(iuv)
         istruc(indx) = 1
         !
         ! Projecting uv corner points onto structure segment to determine length of this uv point
         !
         nm   = uv_index_z_nm(indx)
         nmu  = uv_index_z_nmu(indx)
         !
         ! Need to find the two corner points that make up the velocity point
         !
         iref    = uv_flags_iref(indx)
         idir    = uv_flags_dir(indx)
         irefnm  = z_flags_iref(nm)
         irefnmu = z_flags_iref(nmu)
         !
         if (crsgeo) then
            ! Geographic coordinate system
            if (idir==0) then
               ! U point
               dxs = dyrm(iref)
            else
               ! V point
               dxs = 1.0 / dxminv(indx)
            endif   
         else   
            ! Projected coordinate system
            if (idir==0) then
               ! U point
               dxs  = dyrm(iref)
            else
               ! V point
               dxs  = dxrm(iref)
            endif
         endif
         !
         if (irefnm>=irefnmu) then
            !
            ! Normal point or fine to coarse
            !
            if (idir==0) then
               xuv  = z_xz(nm) + 0.5*dxs*cos(rotation) ! coordinates of uv point
               yuv  = z_yz(nm) + 0.5*dxs*sin(rotation)
            else   
               xuv  = z_xz(nm) + 0.5*dxs*cos(rotation + 0.5*pi) ! coordinates of uv point
               yuv  = z_yz(nm) + 0.5*dxs*sin(rotation + 0.5*pi)
            endif
            !
         else
            !
            if (idir==0) then
               xuv  = z_xz(nmu) + 0.5*dxs*cos(rotation - pi) ! coordinates of uv point
               yuv  = z_yz(nmu) + 0.5*dxs*sin(rotation - pi)
            else   
               xuv  = z_xz(nmu) + 0.5*dxs*cos(rotation - 0.5*pi) ! coordinates of uv point
               yuv  = z_yz(nmu) + 0.5*dxs*sin(rotation - 0.5*pi)
            endif
            !
         endif   
         !
         if (idir==0) then
            !
            ! U point
            !
            xuv1 = xuv + 0.5*dxs*cos(rotation - 0.5*pi)
            yuv1 = yuv + 0.5*dxs*sin(rotation - 0.5*pi)
            xuv2 = xuv + 0.5*dxs*cos(rotation + 0.5*pi)
            yuv2 = yuv + 0.5*dxs*sin(rotation + 0.5*pi)
            !
         else
            !
            ! V point
            !
            xuv1 = xuv + 0.5*dxs*cos(rotation - pi)
            yuv1 = yuv + 0.5*dxs*sin(rotation - pi)
            xuv2 = xuv + 0.5*dxs*cos(rotation)
            yuv2 = yuv + 0.5*dxs*sin(rotation)
            !
         endif   
         !
         ! Length
         !
         d = distance_between_points_projected_on_line_segment(xuv1, yuv1, xuv2, yuv2, xthd(irow), ythd(irow), xthd(irow + 1), ythd(irow + 1), 999999.0)
         !
         lngth(indx) = lngth(indx) + d
         !
         dst1   = sqrt((xuv - xthd(irow))**2 + (yuv - ythd(irow))**2)
         dst2   = sqrt((xuv - xthd(irow + 1))**2 + (yuv - ythd(irow + 1))**2)
         wfac   = dst1 / (dst1 + dst2)
         !
         height = pars(1, irow)*(1.0 - wfac) + pars(1, irow + 1)*wfac
         !
         strucpars(1, indx) = max(strucpars(1, indx), height)
         ! 
         do ipar = 2, npars
            strucpars(ipar, indx) = pars(ipar, irow)*(1.0 - wfac) + pars(ipar, irow + 1)*wfac
         enddo
         !
      enddo
      !
      deallocate(xthd)
      deallocate(ythd)
      deallocate(pars)
      !
   enddo
   !
   close(500)
   !
   ! Count number of structures
   !
   nstruc = 0
   !
   do ip = 1, npuv
      !
      okay = .false.
      !
      if (istruc(ip)==1) then
         !
         height = strucpars(1, ip)
         !
         if (subgrid) then
            if (height>subgrid_uv_zmin(ip)) then
               okay = .true.
            endif   
         else
            if (height>zbuvmx(ip)) then
               okay = .true.
            endif   
         endif   
      endif      
      !
      if (okay) then
         !
         nstruc = nstruc + 1
         !
      else
         !
         istruc(ip) = 0
         !
      endif   
      !
   enddo   
   !
   allocate(structure_uv_index(nstruc))
   allocate(structure_type(nstruc))
   allocate(structure_length(nstruc))
   allocate(structure_parameters(npars, nstruc))
   !
   nstruc = 0
   !
   do ip = 1, npuv
      !
      if (istruc(ip)==1) then
         !
         nstruc = nstruc + 1
         structure_type(nstruc)     = itype
         structure_uv_index(nstruc) = ip
         !
         iref  = uv_flags_iref(ip) ! refinement level
         idir  = uv_flags_dir(ip)
         !
         if (crsgeo) then
            !
            ! Geographic coordinate system
            !
            if (idir==0) then
               !
               ! U point
               !
               dxs = dyrm(iref)
               !
            else
               !
               ! V point
               !
               dxs = 1.0 / dxminv(ip)
               !
            endif   
            !
         else   
            !
            ! Projected coordinate system
            !
            if (idir==0) then
               !
               ! U point
               !
               dxs  = dyrm(iref)
               !
            else
               !
               ! V point
               !
               dxs  = dxrm(iref)
               !
            endif
            !
         endif
         !         
         structure_length(nstruc)   = lngth(ip)/dxs ! Turn into structure length relative to grid spacing
         !
         do ipar = 1, npars
            structure_parameters(ipar, nstruc) = strucpars(ipar, ip)
         enddo
         !
         kcuv(ip) = 3
         !
      endif   
      !
   enddo   
   !
   nrstructures = nstruc
   !
   write(logstr,'(a,i0,a)')'Info    : ', nrstructures, ' structure u/v points found'
   call write_log(logstr, 0)
   !
   end subroutine

   
   
   subroutine read_thin_dams()
   !
   ! Reads thd file
   !
   use sfincs_data
   use quadtree
   !
   implicit none
   !
   integer ip, nm, nthd, nstruc, nrows, ncols, irow, stat, ithd, nr_points, total_nr_points, iuv, indx
   !
   real      :: dst, dstmin, xxx, yyy, dstx, dsty
   real      :: dummy
   character :: cdummy
   logical   :: ok
   !
   real*4,  dimension(:),   allocatable :: xthd
   real*4,  dimension(:),   allocatable :: ythd
   real*4,  dimension(2)                :: xp
   real*4,  dimension(2)                :: yp
   integer, dimension(:),   allocatable :: uv_indices   
   integer, dimension(:),   allocatable :: vertices
   integer*1, dimension(:), allocatable  :: istruc  
   !
   ! Read thin dams file
   !
   nthd = 0
   total_nr_points = 0
   !
   allocate(istruc(npuv))
   istruc = 0   
   !
   if (thdfile(1:4) /= 'none') then
      !
      ok = check_file_exists(thdfile, 'Thin dams thd file', .true.)
      !
      ! First count number of polylines
      !
      open(500, file=trim(thdfile))
      do while(.true.)
         read(500,*,iostat = stat)cdummy
         if (stat<0) exit
         read(500,*,iostat = stat)nrows,ncols
         if (stat<0) exit
         nthd = nthd + 1
         do irow = 1, nrows
            read(500,*)dummy
         enddo
      enddo
      rewind(500)
      !
      ! Loop through polylines
      !
      write(logstr,'(a,a,a,i0,a)')'Info    : reading ', trim(thdfile), ' (', nthd, ' thin dams found)'
      call write_log(logstr, 0)
      !
      do ithd = 1, nthd
         !
         read(500,*,iostat = stat)cdummy
         if (stat<0) exit
         read(500,*,iostat = stat)nrows,ncols
         if (stat<0) exit
         allocate(xthd(nrows))
         allocate(ythd(nrows))
         do irow = 1, nrows
            read(500,*)xthd(irow),ythd(irow)
         enddo
         !
         call find_uv_points_intersected_by_polyline(uv_indices, vertices, nr_points, xthd, ythd, nrows)
         !
         ! Now loop through uv points to get the length and determine parameters
         !
         do iuv = 1, nr_points
            !
            indx = uv_indices(iuv)
            kcuv(indx) = 0
            istruc(indx) = 1            
            !
         enddo
         !
         deallocate(xthd)
         deallocate(ythd)
         !
         total_nr_points = total_nr_points + nr_points
         !    
      enddo
      !
      close(500)
      !
      nrthindams = total_nr_points
      !      
      allocate(thindam_uv_index(nrthindams))
      !
      nstruc = 0
      !
      do ip = 1, npuv
         !
         if (istruc(ip)==1) then
            !
            nstruc = nstruc + 1
            thindam_uv_index(nstruc) = ip
            !
         endif
      enddo      
      !
      write(logstr,'(a,i0,a)')'Info    : ', total_nr_points,' structure u/v points found'
      call write_log(logstr, 0)
      !
   endif   
   !
   end subroutine

   
   subroutine give_structure_information(struc_info)
   !
   ! Subroutine to provide structure information to output
   use sfincs_data
   !
   implicit none
   !
   integer                      :: n, m, istruc, nm, nmu, ip
   real*4, dimension(:,:), allocatable   :: struc_info
   real*4, dimension(:,:), allocatable :: xg
   real*4, dimension(:,:), allocatable :: yg
   
   ! Make empty struc_info
   allocate(struc_info(nrstructures,3))
   struc_info = 0.0
   ! 
   ! Define the grid 
   !
   allocate(xg(mmax + 1, nmax + 1))
   allocate(yg(mmax + 1, nmax + 1))
   !
   do n = 1, nmax + 1
       do m = 1, mmax + 1
           xg(m, n) = x0 + cosrot*(1.0*(m - 1))*dx - sinrot*(1.0*(n - 1))*dy
           yg(m, n) = y0 + sinrot*(1.0*(m - 1))*dx + cosrot*(1.0*(n - 1))*dy
       enddo
   enddo
   !
   ! Get coordinates and height
   !
   do istruc = 1, nrstructures
       !
       ! Get index
       ip       = structure_uv_index(istruc)
       nmu      = uv_index_z_nmu(ip)
       nm       = uv_index_z_nm(ip)
       ! 
       ! Get coordinates of face
       struc_info(istruc,1) = z_xz(nmu)*0.5 + z_xz(nm)*0.5
       struc_info(istruc,2) = z_yz(nmu)*0.5 + z_yz(nm)*0.5
       !
       ! Save height
       struc_info(istruc,3) = structure_parameters(1, istruc)
   enddo
   !
   end subroutine
   
   
   subroutine give_thindam_information(struc_info)
   !
   ! Subroutine to provide structure information to output
   use sfincs_data
   !
   implicit none
   !
   integer                      :: n, m, istruc, nm, nmu, ip
   real*4, dimension(:,:), allocatable   :: struc_info
   real*4, dimension(:,:), allocatable :: xg
   real*4, dimension(:,:), allocatable :: yg
   
   ! Make empty struc_info
   allocate(struc_info(nrthindams,2))
   struc_info = 0.0
   ! 
   ! Define the grid 
   !
   allocate(xg(mmax + 1, nmax + 1))
   allocate(yg(mmax + 1, nmax + 1))
   !
   do n = 1, nmax + 1
       do m = 1, mmax + 1
           xg(m, n) = x0 + cosrot*(1.0*(m - 1))*dx - sinrot*(1.0*(n - 1))*dy
           yg(m, n) = y0 + sinrot*(1.0*(m - 1))*dx + cosrot*(1.0*(n - 1))*dy
       enddo
   enddo
   !
   ! Get coordinates
   !
   do istruc = 1, nrthindams
       !
       ! Get index
       ip       = thindam_uv_index(istruc)
       nmu      = uv_index_z_nmu(ip)
       nm       = uv_index_z_nm(ip)
       ! 
       ! Get coordinates of face
       struc_info(istruc,1) = z_xz(nmu)*0.5 + z_xz(nm)*0.5
       struc_info(istruc,2) = z_yz(nmu)*0.5 + z_yz(nm)*0.5
       !
   enddo
   !
   end subroutine

   
   subroutine compute_fluxes_over_structures(tloop)
   !
   ! Computes fluxes over structures (THIS HAS TO BE SERIOUSLY IMPROVED!!!)
   !
   use sfincs_data
   use quadtree
   implicit none
   !
   integer                       :: ip
   integer*4                     :: nm
   integer*4                     :: nmu
   integer                       :: istruc
   integer                       :: ikf
   integer                       :: idir
   !
   real*4                       :: zsnm
   real*4                       :: zsnmu
   real*4                       :: cweir
   real*4                       :: Cd
   real*4                       :: m
   real*4                       :: h1
   real*4                       :: h2
   real*4                       :: qstruc
   real*4                       :: hm01, tm01, Lm01, breaker_parameter,alpha
   real*4                       :: sm10, q_overtopping, q_max, Rc
   real*4                       :: gamma_f,gamma_b,gamma_beta,gamma_nu,gamma_star,angle_dike_wave, wave_direction_deg, dike_normal_deg
   real*4                       :: zs_temp, hm0_temp
   real*4                       :: dike_crest, dh, h_up, h_down, h_crest, h_crest_sub, h_diff, threshold, epsilon, smooth_sign, qq, qq_free, qq_sub,m_afvoercoeff
   !
   integer  :: count0
   integer  :: count1
   integer  :: count_rate
   integer  :: count_max
   real     :: tloop
   !   
   call system_clock(count0, count_rate, count_max)
   
   
   
   !
   !$acc parallel, present(zs, q, uv, structure_uv_index, uv_index_z_nm, uv_index_z_nmu, structure_parameters, structure_type, structure_length)
   !$acc loop independent gang vector
   do istruc = 1, nrstructures
      !
      ip     = structure_uv_index(istruc)
      !
      q(ip)  = 0.0
      uv(ip) = 0.0
      !
      nm  = uv_index_z_nm(ip)
      nmu = uv_index_z_nmu(ip)
      
      !
      zsnm  = zs(nm)
      zsnmu = zs(nmu)      
      
      
      !if (qtsrc(ip) > 0) then
      !     cycle ! already draining point, no flow
      !else
        !  if (snapwave) then
        !!      if (hm0(nm) /= hm0(nm) .AND.  hm0(nmu) /= hm0(nmu)) then
        !            if (zsnm<structure_parameters(1, istruc) .and. zsnmu<structure_parameters(1, istruc)) then         
        !                !
         !               cycle ! No flow over structure
        !                !
         !           endif
       !       else
         !!         if (hm0(nm) /= hm0(nm)) then
         !             zs_temp = zsnmu
         !             hm0_temp = hm0(nmu)
         !         elseif (hm0(nmu) /= hm0(nmu)) then
         !             zs_temp = zsnm
         !             hm0_temp = hm0(nm)
         !         else 
         !             if (zsnm>zsnmu) then
         !                 zs_temp = zsnm
         !                 hm0_temp = hm0(nm)
         !             else
         !                 zs_temp = zsnmu
         !                 hm0_temp = hm0(nmu)
         !             end if
       !          end if
       !          Rc = structure_parameters(1, istruc)-zs_temp
       !          if (Rc>2*hm0_temp) then  
       !              !
       !              cycle ! No overtopping over structure
       !              !
       !          endif 

      !        end if 
      !    
      !    else
      !        if (zsnm<structure_parameters(1, istruc) .and. zsnmu<structure_parameters(1, istruc)) then         
      !              !
      !              cycle ! No flow over structure
      !              !
      !        endif   
      !    end if
      !end if    
          
      !
      select case(structure_type(istruc))
      case(1)
            
          
          
          if (zsnm<structure_parameters(1, istruc) .and. zsnmu<structure_parameters(1, istruc)) then         
                    !
                 cycle ! No flow over structure
                    !
            endif   
            !
            ! Broad-crested weir
            !
            cweir = 1.7049
            m = 0.0 ! Modular limit ...
            Cd = structure_parameters(2, istruc)
            !
            ikf   = 0
            !
            ikf   = 1  ! use flux now
            !            
            if  (zsnm>zsnmu) then
               idir = 1
               h1 = zsnm  - structure_parameters(1, istruc)
               h2 = zsnmu - structure_parameters(1, istruc)
            else
               idir = -1
               h1 = zsnmu - structure_parameters(1, istruc)
               h2 = zsnm  - structure_parameters(1, istruc)
            endif
            !
            if (h2 > 2.0 / 3.0 * h1) then
               !
               ! fully submerged
               !
               qstruc = Cd*h2*sqrt(2.0 * 9.81 * (h1 - h2)/(1.0 - m))
               !
            else
               !
               ! free flow
               !
               qstruc = Cd* cweir *h1**1.5
               !
            endif 
            !
        case(2)
           
             
            if (hm0(nm) /= hm0(nm) .AND.  hm0(nmu) /= hm0(nmu)) then
                    if (zsnm<structure_parameters(1, istruc) .and. zsnmu<structure_parameters(1, istruc)) then         
                        cycle ! No flow over structure if water level at both sides is below the structure and there is no waves
                    endif
            else
                  if (hm0(nm) /= hm0(nm)) then
                      zs_temp = zsnmu
                      hm0_temp = hm0(nmu)
                  elseif (hm0(nmu) /= hm0(nmu)) then
                      zs_temp = zsnm
                     hm0_temp = hm0(nm)
                  else 
                      if (zsnm>zsnmu) then
                          zs_temp = zsnm
                          hm0_temp = hm0(nm)
                      else
                          zs_temp = zsnmu
                          hm0_temp = hm0(nmu)
                      end if
                 end if
                 Rc = structure_parameters(1, istruc)-zs_temp
                 if (Rc>2*hm0_temp) then  
                     !
                     cycle ! No overtopping over structure
                     !
                 endif 

           end if  
             
             
            Cd = 0.6
            dike_normal_deg = structure_parameters(2, istruc) ! Direction of the outward-facing normal of the dike (degrees). Example: a north-facing slope has normal = 0°, east-facing = 90°.
            dike_crest = structure_parameters(1, istruc)
            m = 0.0 ! Modular limit ...
            m_afvoercoeff = 1
            
            if (zsnm>structure_parameters(1, istruc) .or. zsnmu>structure_parameters(1, istruc)) then ! overflow
            !if (hm0(nm) /= hm0(nm) .AND.  hm0(nmu) /= hm0(nmu)) then !! ONLY OVERFLOW
                    if  (zsnm>zsnmu) then
                       idir = 1
                    else
                       idir = -1
                    endif
                    
                    dh = zsnm - zsnmu   ! signed, negative = return flow
                    h_up = max(zsnm, zsnmu)   ! upstream level
                    h_down = min(zsnm, zsnmu) ! downstream level

                    ! h_breach based on upstream head (always positive), no flow if h_up < breach_level
                    h_crest = max(h_up - dike_crest, 0.0)
                    h_crest_sub = max(h_down - dike_crest, 0.0)

                    ! submergence ratio determines free vs submerged
                    h_diff = max(h_up - h_down, 0.0)  ! always >= 0
                        
                    threshold = (2.0/3.0) * h_up
                    epsilon = 1.0e-1  !
                    smooth_sign = dh / (abs(dh) + epsilon)

                    if (h_down <= dike_crest .or. h_down < threshold - epsilon) then
                        ! Free flow - either downstream below crest, or below submergence threshold
                        qq = 1.71 * h_crest**1.5
                    else if (h_down > threshold + epsilon) then
                        ! Submerged flow
                        qq = m_afvoercoeff  * h_crest_sub * sqrt(2.0 * 9.81 * h_diff)
                    else
                        ! Transition zone
                        alpha = (h_down - (threshold - epsilon)) / (2.0 * epsilon)
                        !write(logstr,'(a,f12.4,a,f12.4,a,f12.4,a,f12.4)') 'Transition zone, alpha: ', alpha, ' - h_down ', h_down, ' - threshold ', threshold, ' - h_up ', h_up
                        !call write_log(logstr, 1)
                        qq_free = 1.71 * h_crest**1.5
                        qq_sub  = m_afvoercoeff * h_crest_sub * sqrt(2.0 * 9.81 * h_diff)
                        qq = (1.0 - ABS(alpha)) * qq_free + ABS(alpha) * qq_sub ! takes the absolute value of alpha because below the sign of qstruc is determined by idir
                    end if

                    qstruc = qq * abs(smooth_sign) ! takes the absolute value of smooth_sign because below the sign of qstruc is determined by idir
                    !write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') 'Overflow q: ', qstruc, ' - zs(nm) ', zs(nm), ' - zs(nmu)', zs(nmu)
                    !call write_log(logstr, 1)     
                    !write(logstr,'(a,i8,a,f12.4,a,f12.4)') 'nm: ', nm, ' - z_xz(nm) ', z_xz(nm), ' - z_yz(nm)', z_yz(nm)
                    !call write_log(logstr, 1) 
                    !write(logstr,'(a,i8,a,f12.4,a,f12.4)') 'nmu: ', nmu, ' - z_xz(nmu) ', z_xz(nmu), ' - z_yz(nmu)', z_yz(nmu)
                    !call write_log(logstr, 1) 
            else                                                !! OVERTOPPING
                  if (hm0(nm) /= hm0(nm)) then
                      hm01 = hm0(nmu)
                      tm01 = sw_tp(nmu)
                      h1 = zsnmu  - structure_parameters(1, istruc)
                      idir = -1
                      Rc = structure_parameters(1, istruc) - zsnmu
                      h2 = zsnm  - structure_parameters(1, istruc)
                      wave_direction_deg = mean_wave_direction(nmu) 
                  elseif (hm0(nmu) /= hm0(nmu)) then
                      hm01 = hm0(nm)
                      tm01 = sw_tp(nm)
                      h1 = zsnm  - structure_parameters(1, istruc)
                      idir = 1
                      Rc = structure_parameters(1, istruc) - zsnm
                      h2 = zsnmu - structure_parameters(1, istruc)
                      wave_direction_deg = mean_wave_direction(nm) 
                  else 
                      if (zsnm>zsnmu) then
                          !zs_temp = zsnm
                          !hm0_temp = hm0(nm)
                          hm01 = hm0(nm)
                          tm01 = sw_tp(nm)
                          h1 = zsnm  - structure_parameters(1, istruc)
                          idir = 1
                          Rc = structure_parameters(1, istruc) - zsnm
                          h2 = zsnmu - structure_parameters(1, istruc)
                          wave_direction_deg = mean_wave_direction(nm) ! Wave direction in degrees, with 0 degrees being north and increasing clockwise    
                      else
                          !zs_temp = zsnmu
                          !hm0_temp = hm0(nmu)
                          hm01 = hm0(nmu)
                          tm01 = sw_tp(nmu)
                          h1 = zsnmu  - structure_parameters(1, istruc)
                          idir = -1
                          Rc = structure_parameters(1, istruc) - zsnmu
                          h2 = zsnm  - structure_parameters(1, istruc)
                          wave_direction_deg = mean_wave_direction(nmu)    
                      end if
                      
                 end if
                if (hm01>0.0 .AND. Rc<0) then !! Overtopping if Rc <0 and if there are waves (hm01>0)
                    Lm01 = g*tm01**2.0/(2.0*pi) ! deep water wavelength 
                    sm10 = hm01/Lm01
                    alpha = 0.523599 !slope of the front face of the structure, assuming 30 degrees here for now, TO DO: do we want to make this a parameter?
                    breaker_parameter = TAN(alpha)/(hm01/Lm01)**0.5 !Iribarren number
                    write(logstr,'(a)') 'Calculating overtopping'
                    call write_log(logstr, 1) 
                
                    ! Influence of roughness of outer slope
                    if (hm01 < 0.75) then
                        gamma_f = 1.15*hm01**0.5 ! If grass slope
                    else
                        gamma_f = 1.0 ! for grass, concrete, asphalt, closed concrete block. 0.9 for basalt, basalton, placed revetment block according to Table 5.2 EuroTop Manual 2018
                    end if
                
                    gamma_b = 1 ! no Influence of an outer berm, TO DO: add this later
                
                    angle_dike_wave = wave_direction_deg - dike_normal_deg
                    angle_dike_wave = mod(angle_dike_wave + 180.0, 360.0) - 180.0
                    if (ABS(angle_dike_wave) >90) then
                        gamma_beta=0
                        write(logstr,'(a,f12.4,a,f12.4,a,f12.4,a,f12.4,a,f12.4)') 'WARNING NO OVERTOPPING !! angle waves behind dike: ', angle_dike_wave, ' - at location: z_xz(nmu) ', z_xz(nmu), ', z_yz(nmu)', z_yz(nmu), ' - OR z_xz(nm): ',z_xz(nm), ', z_yz(nm)', z_yz(nm)
                        call write_log(logstr, 1) 
                    elseif (ABS(angle_dike_wave) >0 .and. ABS(angle_dike_wave) < 80) then
                        gamma_beta = 1 - 0.0033 * ABS(angle_dike_wave)! Influence of oblique wave attack for short crested waves based on overtopping manual see equation 5.29 
                    elseif (ABS(angle_dike_wave) >= 80) then
                        gamma_beta = 0.736                    
                    end if
                
                    gamma_nu = 1 ! No storm wall, TO DO: add this later
                    gamma_star = 1 ! No storm wall and bullnose, TO DO: add this later
                
                    if (breaker_parameter > 5 .OR. sm10>0.01) then
                        ! 
                        !normal overtopping equation, using the mean approach of the EuroTop Manual 2018, Eq.10 and 5.11
                        !
                        q_overtopping = 0.023*sqrt(g*hm01**3.0)/SQRT(TAN(alpha))*gamma_b*breaker_parameter*exp(-(2.7*Rc/(breaker_parameter*hm01*gamma_b*gamma_f*gamma_beta*gamma_nu))**1.3)
                        q_max = 0.09*SQRT(g*hm01**3.0)*exp(-(1.5*Rc/(hm01*gamma_f*gamma_beta*gamma_star))**1.3)
                        qstruc = MIN(q_overtopping, q_max)
                    else
                        !
                        ! Shallow forshore using the mean approach for shallow foreshore of the EuroTop Manual 2018, Eq. 5.15
                        !   
                        qstruc = 10**(-0.79)*SQRT(g*hm01**3.0)*exp(-Rc/(gamma_f*gamma_beta*hm01*(0.33+0.022*breaker_parameter)))
                    end if
                    write(logstr,'(a,f12.4,a,f12.4,a,f12.4)') 'Overtopping q: ', qstruc, ' - zs(nm) ', zs(nm), ' - zs(nmu)', zs(nmu)
                    call write_log(logstr, 1)     
                    write(logstr,'(a,i8,a,f12.4,a,f12.4)') 'nm: ', nm, ' - z_xz(nm) ', z_xz(nm), ' - z_yz(nm)', z_yz(nm)
                    call write_log(logstr, 1) 
                    write(logstr,'(a,i8,a,f12.4,a,f12.4)') 'nmu: ', nmu, ' - z_xz(nmu) ', z_xz(nmu), ' - z_yz(nmu)', z_yz(nmu)
                    call write_log(logstr, 1) 
                end if
            end if 
             
                
         case(3)
      end select
      !         
      qstruc = qstruc * structure_length(istruc)
      !
      q(ip)  = qstruc*idir ! Add relaxation here !!!

   enddo
   !$acc end parallel
   !
   call system_clock(count1, count_rate, count_max)
   tloop = tloop + 1.0*(count1 - count0)/count_rate
   !         
   end subroutine
   
   
   
end module
