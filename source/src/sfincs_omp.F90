module sfincs_omp
   !
   ! Headers auto-generated, ask main developers in case of doubts
   !
   ! OpenMP runtime settings.
   !
   ! Subroutines / functions:
   !
   !   set_openmp_wait_policy(message)
   !     Set how long the worker threads spin after a parallel region (Intel runtime).
   !     Called from: sfincs_initialize (sfincs_lib)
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
   implicit none
   !
contains
   !
   subroutine set_openmp_wait_policy(message)
      !
      ! Set how long the OpenMP worker threads keep spinning after a parallel region before they
      ! go to sleep (Intel runtime only), and report the setting.
      !
      ! SFINCS enters thousands of short parallel regions per second. A thread that sleeps has to
      ! be woken through the operating system for the next region; on small grids that costs more
      ! than the work itself. How long a thread spins first is KMP_BLOCKTIME. Its default in the
      ! Intel runtime (libiomp5, linked by ifort and ifx) is 200 ms, but 0 ms on hybrid processors
      ! (performance and efficiency cores), where the threads then sleep after every region.
      ! Here it is set to 200 ms on every processor. The gaps between the regions of the time
      ! loop are far shorter, so the threads stay awake during the computation and are released
      ! 0.2 s after it stops, for instance between two update calls of a BMI program.
      !
      ! KMP_BLOCKTIME or OMP_WAIT_POLICY in the environment takes precedence. gfortran's libgomp
      ! has no such call and ignores KMP_BLOCKTIME; set OMP_WAIT_POLICY=active there. Spinning
      ! threads occupy their cores, so use at most one thread per physical core.
      !
      ! Output:
      !   message : line for the log file with the wait policy in use
      !
      ! Called from: sfincs_initialize (sfincs_lib)
      !
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use omp_lib, only: kmp_set_blocktime, kmp_get_blocktime
#endif
      !
      implicit none
      !
      character(len=*), intent(out) :: message
      !
      integer            :: status_blocktime
      integer            :: status_wait_policy
      integer, parameter :: blocktime_ms = 200
      !
      call get_environment_variable('KMP_BLOCKTIME',   status=status_blocktime)
      call get_environment_variable('OMP_WAIT_POLICY', status=status_wait_policy)
      !
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      !
      if (status_blocktime == 0 .or. status_wait_policy == 0) then
         !
         write(message,'(a,i0,a)') '---- OpenMP wait policy taken from the environment: threads spin ', &
                                   kmp_get_blocktime(), ' ms after a parallel region ----'
         !
      else
         !
         call kmp_set_blocktime(blocktime_ms)
         !
         write(message,'(a,i0,a)') '---- OpenMP threads spin ', kmp_get_blocktime(), &
                                   ' ms after a parallel region (KMP_BLOCKTIME) ----'
         !
      endif
      !
#else
      !
      ! KMP_BLOCKTIME is a setting of the Intel runtime only; other runtimes ignore it
      !
      if (status_wait_policy == 0) then
         !
         message = '---- OpenMP wait policy taken from the environment (OMP_WAIT_POLICY) ----'
         !
      else
         !
         message = '---- OpenMP wait policy left to the runtime (set OMP_WAIT_POLICY=active for small grids) ----'
         !
      endif
      !
#endif
      !
   end subroutine set_openmp_wait_policy
   !
end module sfincs_omp
