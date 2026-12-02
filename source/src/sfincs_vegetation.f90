module sfincs_vegetation
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Vegetation: reads the vegetation properties per cell, directly or as vegetation types
   ! with a TOML lookup table.
   !
   ! Subroutines / functions:
   !
   !   initialize_vegetation()
   !     Read the vegetation input and set the vegetation parameters per cell.
   !     Called from: initialize_domain (sfincs_domain)
   !
   !   read_vegetation_toml(...)
   !     Parse the TOML vegetation lookup table into parameter arrays.
   !     Called from: initialize_vegetation (sfincs_vegetation)
   !
   !   check_vegetation_values(ncfile, varname, values, used)
   !     Stop on NaN or negative vegetation values in the used cells, and set the values in the
   !     other cells to zero.
   !     Called from: initialize_vegetation (sfincs_vegetation)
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

    subroutine initialize_vegetation()
    !
    ! Read the vegetation input and set the vegetation parameters per cell.
    !
    ! Called from: initialize_domain (sfincs_domain)
    !
    use sfincs_data
    use sfincs_ncinput
    use quadtree
    !
    implicit none
    !
    integer :: nm, flag_idx, type_idx
    integer :: max_layers, nflags
    !
    logical :: ok
    logical, allocatable :: used(:)   ! cells where the vegetation is used (active SFINCS or SnapWave cells)
    !
    character*256 :: varname
    !
    integer,           allocatable :: flag_values(:)
    character(len=64), allocatable :: flag_meanings(:)
    integer,           allocatable :: type_to_lookup(:)   ! maps flag integer -> lookup row index
    real*4,            allocatable :: veg_cd_lookup(:,:)
    real*4,            allocatable :: veg_ah_lookup(:,:)
    real*4,            allocatable :: veg_bstems_lookup(:,:)
    real*4,            allocatable :: veg_nstems_lookup(:,:)
    !
    if (store_vegetation) then
        !
        if (use_quadtree .eqv. .false.) then
            call stop_sfincs('Error ! Netcdf vegetation input format can only be specified for quadtree mesh model !', 1)
        endif        
        !
        write(logstr,'(a,a)')'Info    : reading vegetation file ',trim(veggiefile)
        call write_log(logstr, 0)
        !
        ok = check_file_exists(veggiefile, 'Vegetation file', .true.)
        !
        ! The vegetation is stored on all quadtree cells, but only used in the active SFINCS cells
        ! (map output) and the SnapWave cells (snapwave_mask > 0; the SnapWave nodes are a subset
        ! of these). The file may contain NaN or fill values in the other cells: these are not
        ! checked and set to zero (no vegetation).
        !
        allocate(used(quadtree_nr_points))
        !
        do nm = 1, quadtree_nr_points
            used(nm) = index_sfincs_in_quadtree(nm) > 0
        enddo
        !
        if (snapwave) then
            if (allocated(quadtree_snapwave_mask)) then
                used = used .or. quadtree_snapwave_mask > 0
            else
                used = .true.   ! SnapWave mask not known here, so check all cells
            endif
        endif
        !
        if (trim(veggietype_toml) == 'none') then
            !
            ! Old path: all four parameter arrays stored directly in the NetCDF per grid cell
            !
            varname = 'nsec'
            call read_netcdf_quadtree_get_dimension(veggiefile, varname, vegetation_vertical_segments)
            !
            if (vegetation_vertical_segments > 64) then
                call stop_sfincs('Error ! vegetation_vertical_segments exceeds 64, check vegfile !', 1)
            endif
            !
            ! Vegetation is stored on all quadtree cells (not only the active SFINCS cells),
            ! so that SnapWave can map it to its own nodes
            !
            allocate(vegetation_stems_cd(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_height(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_diameter(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_density(quadtree_nr_points, vegetation_vertical_segments))
            !
            varname = 'snapwave_veg_Cd'
            call read_netcdf_quadtree_values(veggiefile, varname, vegetation_vertical_segments, vegetation_stems_cd)
            call check_vegetation_values(veggiefile, varname, vegetation_stems_cd, used)
            !
            varname = 'snapwave_veg_ah'
            call read_netcdf_quadtree_values(veggiefile, varname, vegetation_vertical_segments, vegetation_stems_height)
            call check_vegetation_values(veggiefile, varname, vegetation_stems_height, used)
            !
            varname = 'snapwave_veg_bstems'
            call read_netcdf_quadtree_values(veggiefile, varname, vegetation_vertical_segments, vegetation_stems_diameter)
            call check_vegetation_values(veggiefile, varname, vegetation_stems_diameter, used)
            !
            varname = 'snapwave_veg_Nstems'
            call read_netcdf_quadtree_values(veggiefile, varname, vegetation_vertical_segments, vegetation_stems_density)
            call check_vegetation_values(veggiefile, varname, vegetation_stems_density, used)
            !
        else
            !
            ! New path: veggiefile holds only integer vegetation_type per cell (CF flag conventions)
            !           veggietype_toml holds the parameter lookup table keyed by type name
            !
            ok = check_file_exists(veggietype_toml, 'Vegetation TOML file', .true.)
            !
            write(logstr,'(a,a)')'Info    : reading vegetation TOML file ',trim(veggietype_toml)
            call write_log(logstr, 0)
            !
            ! Read CF flag attributes: flag_values=[0,1,2,...] and flag_meanings=["none","seagrass",...]
            !
            varname = 'vegetation_type'
            call read_netcdf_flag_meanings(veggiefile, varname, &
                flag_values, flag_meanings, nflags)
            !
            write(logstr,'(a,i0,a)')'Info    : found ',nflags,' vegetation type(s) in NetCDF flag attributes'
            call write_log(logstr, 0)
            !
            ! Read integer vegetation_type on all quadtree cells
            !
            allocate(vegetation_type_index(quadtree_nr_points))
            vegetation_type_index = 0
            call read_netcdf_quadtree_integer(veggiefile, varname, vegetation_type_index)
            !
            ! Parse TOML lookup table: fills veg_*_lookup(nflags, max_layers), zero-padded
            !
            call read_vegetation_toml(flag_meanings, nflags, &
                veg_cd_lookup, veg_ah_lookup, veg_bstems_lookup, veg_nstems_lookup, max_layers)
            !
            vegetation_vertical_segments = max_layers
            !
            allocate(vegetation_stems_cd(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_height(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_diameter(quadtree_nr_points, vegetation_vertical_segments))
            allocate(vegetation_stems_density(quadtree_nr_points, vegetation_vertical_segments))
            !
            vegetation_stems_cd          = 0.0
            vegetation_stems_height = 0.0
            vegetation_stems_diameter  = 0.0
            vegetation_stems_density = 0.0
            !
            ! Build a direct map from flag integer value to lookup row to avoid per-cell linear search
            !
            allocate(type_to_lookup(0:maxval(flag_values)))
            type_to_lookup = -1
            do flag_idx = 1, nflags
                type_to_lookup(flag_values(flag_idx)) = flag_idx
            enddo
            !
            ! Expand lookup table to per-cell arrays. Cells where the vegetation is not used keep
            ! zero vegetation, and their vegetation_type is not checked (it may be a fill value).
            !
            ! FIXME - parallelisation possible?
            !
            do nm = 1, quadtree_nr_points
                if (.not. used(nm)) cycle
                type_idx = vegetation_type_index(nm)
                if (type_idx == 0) cycle   ! type 0 = no vegetation
                !
                if (type_idx < 0 .or. type_idx > maxval(flag_values)) then
                    write(logstr,'(a,i0,a)')'Error    : vegetation_type ', type_idx, &
                        ' in NetCDF is outside the range of flag_values !'
                    call stop_sfincs(trim(logstr), 1)
                endif
                !
                flag_idx = type_to_lookup(type_idx)
                !
                if (flag_idx < 1) then
                    write(logstr,'(a,i0,a)')'Error    : vegetation_type ', type_idx, &
                        ' found in NetCDF but has no entry in the vegetation TOML file !'
                    call stop_sfincs(trim(logstr), 1)
                endif
                !
                vegetation_stems_cd(nm,:)       = veg_cd_lookup(flag_idx,:)
                vegetation_stems_height(nm,:)   = veg_ah_lookup(flag_idx,:)
                vegetation_stems_diameter(nm,:) = veg_bstems_lookup(flag_idx,:)
                vegetation_stems_density(nm,:)  = veg_nstems_lookup(flag_idx,:)
                !
            enddo
            !
            deallocate(vegetation_type_index)
            deallocate(flag_values, flag_meanings, type_to_lookup)
            deallocate(veg_cd_lookup, veg_ah_lookup, veg_bstems_lookup, veg_nstems_lookup)
            !
        endif
        !
        deallocate(used)
        !
    endif
    !
    end subroutine


    subroutine check_vegetation_values(ncfile, varname, values, used)
    !
    ! Check a vegetation variable read from the vegetation file. Stops SFINCS if it has NaN or
    ! negative values in the cells where the vegetation is used (a negative Cd is not supported by
    ! SnapWave). Values in the other cells are set to zero (no vegetation).
    !
    ! Input:
    !   ncfile  : name of the vegetation file
    !   varname : name of the variable in the file
    !   used    : cells where the vegetation is used
    !
    ! Input/output:
    !   values  : values on all quadtree cells, per vertical section
    !
    ! Called from: initialize_vegetation (sfincs_vegetation)
    !
    use sfincs_ncinput, only: is_nan_real4, stop_on_nan_values
    !
    implicit none
    !
    character*256, intent(in)              :: ncfile
    character*256, intent(in)              :: varname
    real*4, dimension(:,:), intent(inout)  :: values
    logical, dimension(:), intent(in)      :: used
    !
    integer                                :: ip, nr_nan, nr_neg
    !
    nr_nan = 0
    nr_neg = 0
    !
    do ip = 1, size(values, 1)
        !
        if (used(ip)) then
            !
            nr_nan = nr_nan + count(is_nan_real4(values(ip, :)))
            nr_neg = nr_neg + count(values(ip, :) < 0.0)   ! false for NaN
            !
        else
            !
            values(ip, :) = 0.0
            !
        endif
        !
    enddo
    !
    call stop_on_nan_values(ncfile, varname, nr_nan, 'active SFINCS or SnapWave cells')
    !
    if (nr_neg > 0) then
        !
        write(logstr,'(a,a,a,a,a,i0,a)')'vegetation file ', trim(ncfile), ' variable ', trim(varname), &
                                        ' contains ', nr_neg, ' negative values in active SFINCS or SnapWave cells !'
        call stop_sfincs(trim(logstr), 1)
        !
    endif
    !
    end subroutine check_vegetation_values


    subroutine read_vegetation_toml(flag_meanings, nflags, &
        veg_cd_lookup, veg_ah_lookup, veg_bstems_lookup, veg_nstems_lookup, max_layers)
    ! Parse the TOML vegetation lookup table and return parameter arrays (nflags x max_layers).
    ! Shorter types are zero-padded to max_layers so the output is rectangular.
    !
    ! Input:
    !   flag_meanings     : name of each vegetation type
    !   nflags            : number of vegetation types
    !
    ! Output:
    !   veg_cd_lookup     : drag coefficient per type and layer [-]
    !   veg_ah_lookup     : layer height per type and layer [m]
    !   veg_bstems_lookup : stem diameter per type and layer [m]
    !   veg_nstems_lookup : number of stems per unit area, per type and layer [1/m2]
    !   max_layers        : largest number of layers of any type
    !
    ! Called from: initialize_vegetation (sfincs_vegetation)
    !
    use tomlf
    use sfincs_data
    !
    implicit none
    !
    integer,            intent(in)   :: nflags
    character(len=64),  intent(in)   :: flag_meanings(nflags)
    real*4, allocatable, intent(out) :: veg_cd_lookup(:,:)
    real*4, allocatable, intent(out) :: veg_ah_lookup(:,:)
    real*4, allocatable, intent(out) :: veg_bstems_lookup(:,:)
    real*4, allocatable, intent(out) :: veg_nstems_lookup(:,:)
    integer,            intent(out)  :: max_layers
    !
    integer, parameter               :: max_layers_limit = 64
    !
    type(toml_table), allocatable    :: table
    type(toml_error), allocatable    :: parse_error
    type(toml_table), pointer        :: veg_table, type_table
    type(toml_array), pointer        :: cd_arr, ah_arr, bstems_arr, nstems_arr
    !
    real*4, allocatable              :: tmp_cd(:,:), tmp_ah(:,:), tmp_bstems(:,:), tmp_nstems(:,:)
    integer, allocatable             :: nlayers_per_type(:)
    !
    integer                          :: it, il, nlayers, stat
    real(kind=8)                     :: rval
    character(len=64)                :: typename
    !
    allocate(tmp_cd(nflags, max_layers_limit))
    allocate(tmp_ah(nflags, max_layers_limit))
    allocate(tmp_bstems(nflags, max_layers_limit))
    allocate(tmp_nstems(nflags, max_layers_limit))
    allocate(nlayers_per_type(nflags))
    !
    tmp_cd = 0.0
    tmp_ah = 0.0
    tmp_bstems = 0.0
    tmp_nstems = 0.0
    !    
    nlayers_per_type = 0
    !
    call toml_load(table, trim(veggietype_toml), error=parse_error)
    !
    if (allocated(parse_error)) then
        !
        write(logstr,'(a,a,a,a)')'Error    : failed to parse vegetation TOML file ', &
            trim(veggietype_toml), ': ', trim(parse_error%message)
        !
        call stop_sfincs(trim(logstr), 1)
        !
    endif
    !
    if (.not. allocated(table)) then
        !
        call stop_sfincs('Error    : vegetation TOML file is empty or could not be read !', 1)
        !
    endif
    !
    ! Expect a [vegetation_type] table at the root level
    !
    nullify(veg_table)
    call get_value(table, 'vegetation_type', veg_table, stat=stat)
    !
    if (.not. associated(veg_table)) then
        call stop_sfincs('Error    : vegetation TOML file missing [vegetation_type] section !', 1)
    endif
    !
    ! Loop over all names from CF flag_meanings and read their parameter arrays
    !
    do it = 1, nflags
        !
        typename = trim(flag_meanings(it))
        !
        ! Skip the no-vegetation entry; its cells are handled by the zero initialisation above
        !
        if (trim(typename) == 'none' .or. trim(typename) == '') cycle
        !
        nullify(type_table)
        call get_value(veg_table, trim(typename), type_table, stat=stat)
        !
        if (.not. associated(type_table)) then
            write(logstr,'(a,a,a)')'Warning : vegetation type "',trim(typename), &
                '" listed in NetCDF flag_meanings but absent from TOML - treated as no vegetation'
            call write_log(logstr, 0)
            cycle
        endif
        !
        ! --- vegetation_stems_cd ---
        !
        nullify(cd_arr)
        call get_value(type_table, 'vegetation_stems_cd', cd_arr, stat=stat)
        !
        if (.not. associated(cd_arr)) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML is missing vegetation_stems_cd array !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        nlayers = len(cd_arr)
        !
        if (nlayers > max_layers_limit) then
            write(logstr,'(a,a,a,i0,a,i0,a)')'Error    : vegetation type "',trim(typename), &
                '" has ',nlayers,' layers which exceeds the limit of ',max_layers_limit,' !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        nlayers_per_type(it) = nlayers
        !
        do il = 1, nlayers
            call get_value(cd_arr, il, rval, stat=stat)
            tmp_cd(it, il) = real(rval, kind=4)
        enddo
        !
        ! --- vegetation_stems_height ---
        !
        nullify(ah_arr)
        call get_value(type_table, 'vegetation_stems_height', ah_arr, stat=stat)
        !
        if (.not. associated(ah_arr)) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML is missing vegetation_stems_height array !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        if (len(ah_arr) /= nlayers) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML has inconsistent array lengths across parameters !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        do il = 1, nlayers
            call get_value(ah_arr, il, rval, stat=stat)
            tmp_ah(it, il) = real(rval, kind=4)
        enddo
        !
        ! --- vegetation_stems_diameter ---
        !
        nullify(bstems_arr)
        call get_value(type_table, 'vegetation_stems_diameter', bstems_arr, stat=stat)
        !
        if (.not. associated(bstems_arr)) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML is missing vegetation_stems_diameter array !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        if (len(bstems_arr) /= nlayers) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML has inconsistent array lengths across parameters !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        do il = 1, nlayers
            call get_value(bstems_arr, il, rval, stat=stat)
            tmp_bstems(it, il) = real(rval, kind=4)
        enddo
        !
        ! --- vegetation_stems_density ---
        !
        nullify(nstems_arr)
        call get_value(type_table, 'vegetation_stems_density', nstems_arr, stat=stat)
        !
        if (.not. associated(nstems_arr)) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML is missing vegetation_stems_density array !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        if (len(nstems_arr) /= nlayers) then
            write(logstr,'(a,a,a)')'Error    : vegetation type "',trim(typename), &
                '" in TOML has inconsistent array lengths across parameters !'
            call stop_sfincs(trim(logstr), 1)
        endif
        !
        do il = 1, nlayers
            call get_value(nstems_arr, il, rval, stat=stat)
            tmp_nstems(it, il) = real(rval, kind=4)
        enddo
        !
        write(logstr,'(a,a,a,i0,a)')'Info    : vegetation type "',trim(typename), &
            '" loaded with ',nlayers,' vertical layer(s)'
        call write_log(logstr, 0)
        !
    enddo
    !
    max_layers = maxval(nlayers_per_type)
    !
    if (max_layers == 0) then
        call stop_sfincs('Error    : no valid vegetation types found in TOML file !', 1)
    endif
    !
    allocate(veg_cd_lookup(nflags, max_layers))
    allocate(veg_ah_lookup(nflags, max_layers))
    allocate(veg_bstems_lookup(nflags, max_layers))
    allocate(veg_nstems_lookup(nflags, max_layers))
    !
    veg_cd_lookup     = tmp_cd(:, 1:max_layers)
    veg_ah_lookup     = tmp_ah(:, 1:max_layers)
    veg_bstems_lookup = tmp_bstems(:, 1:max_layers)
    veg_nstems_lookup = tmp_nstems(:, 1:max_layers)
    !
    deallocate(tmp_cd, tmp_ah, tmp_bstems, tmp_nstems, nlayers_per_type)
    !
    end subroutine


end module
