# SFINCS Fortran coding style

Complete formatting conventions for all SFINCS and HurryWave Fortran edits — apply to every edit, not just reformatting tasks.

For what to check beyond formatting when reviewing a pull request (declarations, GPU data, build files, input/output, testing), see [CODING_REVIEW.md](CODING_REVIEW.md).

## Indentation

- Module-level declarations and `contains` keyword: 3-space indent
- Subroutine/function body: 6-space indent (3 spaces relative to the `subroutine` keyword)
- Each nested control block (`if`/`do`/etc.) adds 3 more spaces

## Assignments

Align `=` signs within any logical block of assignments. The one exception is when a single outlier name is dramatically longer than the rest and would create excessive whitespace — in that case, break it into a separate sub-group or leave it unaligned:

```fortran
      ! wrong
      x1 = 313
      xx2 = 1324
      a = 123

      ! correct
      x1  = 313
      xx2 = 1324
      a   = 123

      ! correct — logical block; align even when name lengths vary
      nmindobs(iobs) = nm
      n              = quadtree_n(nm)
      m              = quadtree_m(nm)
      iref           = quadtree_level(nm)
      zobs(iobs)     = quadtree_zb(nm)
```

## Variable naming

All-lowercase snake_case. No camelCase, PascalCase, or SHOUTY_CASE:

```fortran
      drn_type, nm, isrc, it_prev, qsrc_ts   ! correct
      drnType, NM, iSrc, itPrev              ! wrong
```

Exceptions only for external library API names or well-established mathematical constants.

## Module structure

A blank `!` line goes directly after `module <name>` and directly after `contains`:

```fortran
module sfincs_continuity
   !
   use ...
   !
contains
   !
   subroutine ...
```

## Subroutine separators

Between subroutines/functions inside a module, use 2 blank `!` lines. Same banner before the first subroutine after `contains`:

```fortran
   end subroutine foo
   !
   !
   subroutine bar()
```

No other banner/divider lines anywhere (`! ---`, `! ===`, `! ***`, etc.). Use plain blank `!` lines for visual separation instead.

## Blank `!` spacers inside routines

**if-blocks**: `!` after every `then`, `!` before every `endif`/`else`/`elseif`, and `!` between logical groups inside the block:

```fortran
      if (condition) then
         !
         x = 1
         y = 2
         !
         if (other) then
            !
            z = 3
            !
         endif
         !
         call foo()
         !
      endif
```

**do-loops**: `!` after every `do`, `!` before every `enddo`. For regular (non-directive) loops also add `!` before `do` and after `enddo`. Skip the surrounding `!` when an `!$omp` / `!$acc` directive sits immediately adjacent — the directive already provides the visual break:

```fortran
      do nm = 1, np
         !
         ... body ...
         !
      enddo
```

**Exception — tight nested loop-open lines**: do NOT add `!` between consecutive bare `do` lines:

```fortran
      do nm = 1, np        ! correct: no ! between these
         do i = 1, ntheta
            do j = 1, nsigma
```

**Descriptive comments**: bracket any descriptive `! text` comment with blank `!` lines on both sides — never place code directly above or below:

```fortran
      !
      ! Compute friction term using Manning's n.
      !
      qq = ...
```

## Documentation headers

Note: most existing headers were generated automatically (October 2026) and have not all been reviewed. The code is the reference; correct a header when you find it wrong.

**Module header**: start with the line `! Headers auto-generated, ask main developers in case of doubts` (also in every new file), then list each public subroutine/function with a one-line description and its caller(s):

```fortran
module sfincs_continuity
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! Continuity solver: updates water levels each time step.
   !
   ! Subroutines:
   !
   !   update_continuity(t, dt)
   !     Main per-timestep entry
   !     Called from: sfincs_lib
   !
   !   compute_water_levels_regular(dt)
   !     Regular-grid water-level update
   !     Called from: update_continuity
   !
```

**Licence block**: the module header of every file in `source/src` (except `source/src/snapwave/`, see below) ends with the block below, unchanged. Its first and last lines are the only banner lines allowed:

```fortran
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
```

**SnapWave licence block**: files in `source/src/snapwave/` are SnapWave code, licensed under LGPL-2.1 (Deltares' modifications included). Their module header ends with the block below instead, unchanged. Its first and last lines are the only banner lines allowed. SFINCS-specific coupling code belongs in GPL files outside this folder (e.g. `sfincs_snapwave.f90`) with the SFINCS block, or in the SnapWave input and output files that were written entirely at Deltares for SFINCS (`snapwave_input.f90`, `snapwave_ncinput.F90` and `snapwave_ncoutput.F90`, see the exception below). Those files may use SFINCS modules (e.g. `sfincs_ncinput`, `sfincs_log`). The block for all other files in this folder:

```fortran
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  Dano Roelvink, IHE Delft, 2020-2026.
   !
   ! This file is part of SnapWave.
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
   ! This file has been modified by Stichting Deltares for coupling
   ! with SFINCS. The modifications are distributed under the same
   ! licence (GNU Lesser General Public License version 2.1).
   !
   ! Modifications Copyright (C)  Stichting Deltares, 2021-2026.
   !
   ! contact: software@deltares.nl
   ! Stichting Deltares
   ! P.O. Box 177
   ! 2600 MH Delft, The Netherlands
   !
   ! ------------ Copyright notice SnapWave ------------
   !
```

Exception: `snapwave_infragravity.f90` (infragravity boundary conditions and source/sink term) was written at Deltares, with parts adapted from XBeach. It gets this block instead:

```fortran
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  Stichting Deltares, 2023-2026.
   !
   ! This file is part of SnapWave as coupled with SFINCS.
   !
   ! Parts of this file are adapted from XBeach (waveparams.F90),
   ! Copyright (C)  UNESCO-IHE, Deltares and Delft University, 2007-2026,
   ! distributed under the GNU Lesser General Public License version 2.1
   ! or (at your option) any later version.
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
```

Exception: `snapwave_RFtable.f90` holds the Rienecker-Fenton table from XBeach (`RFveg.inc`), wrapped for SnapWave at Deltares. It gets this block instead:

```fortran
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  UNESCO-IHE, Deltares and Delft University, 2007-2026.
   !
   ! This file is part of SnapWave as coupled with SFINCS.
   !
   ! The Rienecker-Fenton table in this file is taken from XBeach
   ! (RFveg.inc), distributed under the GNU Lesser General Public License
   ! version 2.1 or (at your option) any later version.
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
   ! This file has been modified by Stichting Deltares for coupling
   ! with SFINCS. The modifications are distributed under the same
   ! licence (GNU Lesser General Public License version 2.1).
   !
   ! Modifications Copyright (C)  Stichting Deltares, 2025-2026.
   !
   ! contact: software@deltares.nl
   ! Stichting Deltares
   ! P.O. Box 177
   ! 2600 MH Delft, The Netherlands
   !
   ! ------------ Copyright notice SnapWave ------------
   !
```

Exception: `snapwave_vegetation.f90` holds the vegetation routines that Deltares adapted from XBeach (`vegetation.F90`). It gets this block instead:

```fortran
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  Stichting Deltares, 2024-2026.
   !
   ! This file is part of SnapWave as coupled with SFINCS.
   !
   ! The routines in this file are adapted from XBeach (vegetation.F90),
   ! Copyright (C)  UNESCO-IHE, Deltares and Delft University, 2011-2026,
   ! distributed under the GNU Lesser General Public License version 2.1
   ! or (at your option) any later version.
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
```

Exception: `interp.F90` is largely XBeach's `interp.F90`, extended by Dano Roelvink and (with the `real4` variants) by Deltares. It gets this block instead:

```fortran
   ! ------------ Copyright notice SnapWave ------------
   !
   ! Copyright (C)  Dano Roelvink, IHE Delft, 2020-2026.
   !
   ! This file is part of SnapWave.
   !
   ! Parts of this file are adapted from XBeach (interp.F90),
   ! Copyright (C)  UNESCO-IHE, Deltares and Delft University, 2007-2026,
   ! distributed under the GNU Lesser General Public License version 2.1
   ! or (at your option) any later version.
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
   ! This file has been modified by Stichting Deltares for coupling
   ! with SFINCS. The modifications are distributed under the same
   ! licence (GNU Lesser General Public License version 2.1).
   !
   ! Modifications Copyright (C)  Stichting Deltares, 2024-2026.
   !
   ! contact: software@deltares.nl
   ! Stichting Deltares
   ! P.O. Box 177
   ! 2600 MH Delft, The Netherlands
   !
   ! ------------ Copyright notice SnapWave ------------
   !
```

Exception: `snapwave_input.f90`, `snapwave_ncinput.F90` and `snapwave_ncoutput.F90` were written entirely at Deltares for SFINCS. They replace the input and output routines of the standalone SnapWave and share no code with them, and may use SFINCS modules (see above). They get this block instead, with the year the file was added to SFINCS as start year (2022 for `snapwave_input.f90` and `snapwave_ncoutput.F90`, 2024 for `snapwave_ncinput.F90`):

```fortran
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
```

**Copyright years**: the end year of every copyright line (SFINCS and SnapWave blocks alike, e.g. `2016-2026`) is the year of the latest commit to that file. When you commit a change to a file in a later year, update all end years in its licence block to that year (e.g. `-2027` for a commit in 2027). Start years never change. This is the only allowed change to the blocks above; the examples show the blocks as of 2026.

**Per-subroutine header**: describe what it does and list (module -> subroutine) who calls it:

```fortran
   subroutine update_continuity(t, dt)
      !
      ! Advance water levels over one time step.
      !
      ! Called from: sfincs_lib
      !
```

**Arguments**: when a subroutine/function has arguments, describe them between the description and `Called from:`, one line per argument with its meaning and unit. Group them under `Input:`, `Input/output:`, `Output:` and (for a function result) `Returns:`, and align the colons. Routines without arguments get no such block:

```fortran
   subroutine read_spw_dimensions(filename, nt, nrows, ncols, spwrad, nquant)
      !
      ! Read the dimensions (times, rows, columns, radius) of an ASCII spiderweb file.
      !
      ! Input:
      !   filename : name of the meteo file
      !
      ! Output:
      !   nt       : number of time blocks in the file
      !   nrows    : number of rows
      !   ncols    : number of columns
      !   spwrad   : radius of the spiderweb grid [m]
      !   nquant   : number of quantities per time block
      !
      ! Called from: read_meteo_data (sfincs_meteo)
      !
```

## Naming of end statements

Always name `end subroutine` and `end module`:

```fortran
   end subroutine update_continuity

end module sfincs_continuity
```

## implicit none

Every subroutine and function must have `implicit none`.

## Application scope

Apply all rules to every edit — bug fixes, new features, and reformatting alike. When editing existing code, fix style locally in the blocks you touch; do not sweep-format untouched files unless the user explicitly asks.

**Why:** User-defined rules developed across SFINCS and HurryWave sessions; consolidated here so both projects share one authoritative source.
