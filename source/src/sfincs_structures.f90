   module sfincs_structures
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Structures on uv points: weirs and thin dams. Reads the structure files, snaps them to
   ! the grid and computes the fluxes over them.
   !
   ! Subroutines / functions:
   !
   !   read_structures()
   !     Read all structure files (weirs and thin dams).
   !     Called from: sfincs_initialize (sfincs_lib)
   !
   !   read_structure_file(filename, itype, npars)
   !     Read one structure file and find the uv points the structures intersect.
   !     Called from: read_structures (sfincs_structures)
   !
   !   read_thin_dams()
   !     Read the thin dams file and close the uv points the thin dams intersect.
   !     Called from: read_structures (sfincs_structures)
   !
   !   give_structure_information(struc_info)
   !     Return the structure coordinates and heights for the his output.
   !     Called from: ncoutput_his_init (sfincs_ncoutput)
   !
   !   give_thindam_information(struc_info)
   !     Return the thin dam coordinates for the his output.
   !     Called from: ncoutput_his_init (sfincs_ncoutput)
   !
   !   compute_fluxes_over_structures(dt)
   !     Compute the fluxes over the weir-type structures.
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

   use sfincs_error
   use sfincs_log
   
   contains

   subroutine read_structures()
   !
   ! Reads all structures file
   !
   ! Called from: sfincs_initialize (sfincs_lib)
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
      ! Weir (type = 1), 2 parameters
      !
      ! Parameter 1 : Weir level (w.r.t. ref datum)
      ! Parameter 2 : Cd
      !
      ! Structure type 1 is the standard weir, type 2 the inertial weir (weir_formulation = inertial)
      !
      call read_structure_file(weirfile, merge(2, 1, weir_inertial), 2)
      !
   endif
   !
   end subroutine


   subroutine read_structure_file(filename,itype,npars)
   !
   ! Reads structures file
   !
   ! Input:
   !   filename : name of the structure file
   !   itype    : structure type
   !   npars    : number of parameters per structure point
   !
   ! Called from: read_structures (sfincs_structures)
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
   integer   :: nr_overlap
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
   integer,   dimension(:), allocatable  :: nr_weirs_uv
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
   ! Number of weir polylines crossing each uv point, used to detect overlapping weirs
   !
   allocate(nr_weirs_uv(npuv))
   nr_weirs_uv = 0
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
         nr_weirs_uv(indx) = nr_weirs_uv(indx) + 1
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
         dst1   = sqrt((xuv - xthd(irow))**2 + (yuv - ythd(irow))**2)
         dst2   = sqrt((xuv - xthd(irow + 1))**2 + (yuv - ythd(irow + 1))**2)
         wfac   = dst1 / (dst1 + dst2)
         !
         height = pars(1, irow)*(1.0 - wfac) + pars(1, irow + 1)*wfac
         !
         ! When several weirs cross this uv point, only the highest one is used (length and all parameters)
         !
         if (height > strucpars(1, indx)) then
            !
            lngth(indx)        = d
            strucpars(1, indx) = height
            !
            do ipar = 2, npars
               strucpars(ipar, indx) = pars(ipar, irow)*(1.0 - wfac) + pars(ipar, irow + 1)*wfac
            enddo
            !
         endif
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
   ! Warn for uv points crossed by more than one weir: only the highest weir is used there.
   ! Only uv points that remain a weir after the height check above are counted.
   !
   nr_overlap = count(istruc == 1 .and. nr_weirs_uv > 1)
   !
   if (nr_overlap > 0) then
      !
      write(logstr,'(a,i0,a,a)')'Warning : ', nr_overlap, ' weir u/v points are crossed by more than one weir,', &
         ' only the highest weir is used, SFINCS will keep running, but check your input'
      call write_log(logstr, 1)
      !
   endif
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
   ! Called from: read_structures (sfincs_structures)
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
      ! Count unique uv points: a uv point crossed by more than one thin dam is closed only once
      !
      nrthindams = count(istruc == 1)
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
      write(logstr,'(a,i0,a)')'Info    : ', nrthindams,' structure u/v points found'
      call write_log(logstr, 0)
      !
   endif   
   !
   end subroutine

   
   subroutine give_structure_information(struc_info)
   !
   ! Subroutine to provide structure information to output
   !
   ! Output:
   !   struc_info : x, y and height of each structure point
   !
   ! Called from: ncoutput_his_init (sfincs_ncoutput)
   !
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
   !
   ! Output:
   !   struc_info : x and y of each thin dam point
   !
   ! Called from: ncoutput_his_init (sfincs_ncoutput)
   !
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

   
   subroutine compute_fluxes_over_structures(dt)
   !
   ! Computes fluxes over structures (recommended to use improved inertial formulation)
   !
   ! Structure type 1 (standard weir): the flux is set directly from the two water levels with
   ! the broad-crested weir formula (free flow, or submerged when h2 > 2/3 h1).
   !
   ! Structure type 2 (inertial weir, weir_formulation = inertial): the flux over the weir
   ! follows its own momentum equation,
   !
   !    dq/dt = g * h1 * dh / dx - r * |q| * q ,
   !
   ! with h1 the upstream head above the crest, dh = h1 - max(h2, 0) the driving head difference
   ! and dx the grid spacing across the weir. The resistance r is chosen such that the steady
   ! state is the weir formula
   !
   !    q = Cd * 1.7049 * h1**1.5 * min(1, sqrt((1 - h2/h1) / (1 - ml))) ,
   !
   ! i.e. free flow up to the modular limit ml = weir_modular_limit and a square-root reduction
   ! to zero above it. That gives r = g * max(dh, (1 - ml) * h1) / (dx * (Cd * 1.7049 * h1)**2),
   ! which stays finite when the two levels approach each other. The flux is updated as the
   ! fluxes at regular uv points, with the resistance implicit:
   !
   !    q_new = (q_old + g * h1 * dh / dx * dt) / (1 + r * dt * |q_old|) .
   !
   ! Input:
   !   dt : time step [s]
   !
   ! Called from: sfincs_update (sfincs_lib)
   !
   use sfincs_data
   use sfincs_timers
!   use quadtree
   !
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
   real*4                       :: dt
   real*4                       :: q_previous           ! flux per unit width of the previous time step (inertial weir)
   real*4                       :: head_difference      ! driving head difference (inertial weir)
   real*4                       :: forcing              ! pressure forcing (inertial weir)
   real*4                       :: resistance           ! resistance coefficient (inertial weir)
   real*4                       :: dx_inverse           ! inverse grid spacing across the structure (inertial weir)
   integer                      :: iref
   integer                      :: itype
   logical                      :: is_u_point
   !
   call timer_start('structures')
   !
   !$acc parallel, present(zs, q, uv, structure_uv_index, uv_index_z_nm, uv_index_z_nmu, structure_parameters, structure_type, structure_length, &
   !$acc                   uv_flags_iref, uv_flags_type, uv_flags_dir, dxminv, dxrinv, dyrinv, dxrinvc, dyrinvc)
   !$acc loop independent gang vector
   do istruc = 1, nrstructures
      !
      ip     = structure_uv_index(istruc)
      !
      ! Flux of the previous time step (compute_fluxes keeps it at structure points)
      !
      q_previous = q(ip)
      !
      q(ip)  = 0.0
      uv(ip) = 0.0
      !
      nm  = uv_index_z_nm(ip)
      nmu = uv_index_z_nmu(ip)
      !
      zsnm  = zs(nm)
      zsnmu = zs(nmu)      
      !
      if (zsnm<structure_parameters(1, istruc) .and. zsnmu<structure_parameters(1, istruc)) then         
         !
         cycle ! No flow over structure
         !
      endif   
      !
      select case(structure_type(istruc))
         case(1)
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
               qstruc = Cd*cweir*h1**1.5
               !
            endif 
            !
         case(2)
            !
            ! Inertial weir (see the header of this routine)
            !
            cweir = 1.7049
            Cd    = structure_parameters(2, istruc)
            !
            if  (zsnm>zsnmu) then
               !
               idir = 1
               h1   = zsnm  - structure_parameters(1, istruc)
               h2   = zsnmu - structure_parameters(1, istruc)
               !
            else
               !
               idir = -1
               h1   = zsnmu - structure_parameters(1, istruc)
               h2   = zsnm  - structure_parameters(1, istruc)
               !
            endif
            !
            ! Inverse grid spacing across the structure
            !
            if (use_quadtree) then
               !
               iref  = uv_flags_iref(ip)
               itype = uv_flags_type(ip)
               !
            else
               !
               iref  = 1
               itype = 0
               !
            endif
            !
            is_u_point = uv_flags_dir(ip) == 0
            !
            if (crsgeo) then
               !
               dx_inverse = merge(dxminv(ip), dyrinv(iref), is_u_point)
               !
               ! Fine to coarse or coarse to fine: the cell centres are 1.5 fine cells apart
               !
               dx_inverse = merge(dx_inverse, dx_inverse / 1.5, itype == 0)
               !
            else
               !
               dx_inverse = merge(dxrinv(iref), dyrinv(iref), is_u_point)
               !
               ! Fine to coarse or coarse to fine: the cell centres are 1.5 fine cells apart
               !
               dx_inverse = merge(dx_inverse, merge(dxrinvc(iref), dyrinvc(iref), is_u_point), itype == 0)
               !
            endif
            !
            ! Previous flux per unit width over the structure, signed
            !
            if (structure_length(istruc) > 1.0e-6) then
               !
               q_previous = q_previous / structure_length(istruc)
               !
            else
               !
               q_previous = 0.0
               !
            endif
            !
            if (h1 > 1.0e-4) then
               !
               head_difference = h1 - max(h2, 0.0)
               forcing         = 9.81 * h1 * head_difference * dx_inverse * idir
               resistance      = 9.81 * max(head_difference, (1.0 - weir_modular_limit) * h1) * dx_inverse / (Cd * cweir * h1)**2
               !
               qstruc = (q_previous + forcing * dt) / (1.0 + resistance * dt * abs(q_previous))
               !
            else
               !
               qstruc = 0.0
               !
            endif
            !
            ! The flux is signed for this type
            !
            idir = 1
            !
         case(3)
      end select
      !
      qstruc = qstruc * structure_length(istruc)
      !
      q(ip)  = qstruc*idir ! Add relaxation here !!!
      !
      ! Velocity over the crest of an inertial weir (flux over the upstream head above the
      ! crest), so that neighbouring uv points can use it. The standard weir keeps uv = 0.
      !
      if (structure_type(istruc) == 2) then
         !
         if (h1 > 1.0e-4) then
            !
            uv(ip) = q(ip) / max(h1, 0.01)
            !
         endif
         !
      endif
      !
   enddo
   !$acc end parallel
   !
   call timer_stop('structures')
   !
   end subroutine
   
   
   
end module
