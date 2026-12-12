Developments
=====

SFINCS has continuously been developed since 2016 (10 years and counting!), and many great features have been added over the years.

Development status
-----

See here a table overview of the SFINCS development status at November 2026, at the time of the v2.5.0 Hautacam 2026.02 release.
Indicated are SFINCS itself (model) and model setup/post-processing using HydroMT-SFINCS (Python), green indicates existing General Available (GA) functionality and yellow existing 'stable' functionality.
See the legend for more details regarding the GA/Stable/Prototype/Concept status differentiation.

.. figure:: ./figures/SFINCS_development_status_Hautacam_2026_02_release.png
   :width: 600px
   :align: center

   Overview of SFINCS development status 2026.02 Release

Branching and release workflow
-----

**Proposed update branching and release workflow for 2027 and onward.**

To make sure that new functionality only becomes available to users once it has been tested sufficiently, SFINCS development follows the branching and release workflow below:

* **Topic branches:** larger developments are collected on long-lived topic branches named ``enh/<topic>`` (see the table of ongoing topic branches below), each with one owner. Smaller feature PRs are merged into these topic branches, and each topic branch has a draft PR to ``main`` that stays open during the year.
* **main:** only bugfixes, documentation changes and urgent requests are merged directly into ``main``, so that ``main`` is always releasable. After several of these, a patch release is tagged (e.g. v2.5.1), after which ``main`` is merged into every topic branch to keep them up to date.
* **Releases:** there are two releases a year, approximately in June (e.g. 2027.01) and in November (e.g. 2027.02). At the time of a release, topic branches that meet the Definition of Done (testbed green, baselines stored, documentation, HydroMT-SFINCS support and review) are merged into ``main`` one at a time. After a release-candidate period in which ``main`` is frozen and the full testbed is run (Windows / CPU / GPU), the new release is tagged, after which ``main`` is merged into the remaining topic branches. Topics that are not done yet stay on their topic branch until the next release.

.. figure:: ./figures/sfincs_workflow_flowchart.png
   :width: 600px
   :align: center

   SFINCS branching and release workflow

.. figure:: ./figures/sfincs_release_year.png
   :width: 700px
   :align: center

   Example of one year with two releases (2027.01 in June, 2027.02 in November): topics are merged into main when they are done, while main stays releasable

Ongoing topic branches
^^^^^

The table below lists the topic branches that are currently open. Update it when a topic branch is created, when it is merged at a release, and at the start of each release freeze.
The status levels are the same as in the development status overview above (Concept / Prototype / Stable / GA).
*Target release* is the release in which the topic is planned to be merged into ``main``. The topic must meet the Definition of Done by the start of that release's freeze; otherwise its target moves to the next release.

.. list-table::
   :header-rows: 1
   :widths: 24 30 12 10 10 14

   * - Branch
     - Scope
     - Owner
     - Status
     - Target release
     - Draft PR
   * - ``enh/subgrid_improvements``
     - Subgrid improvements
     - MvO
     - Prototype
     - tbd
     - tbd
   * - ``enh/improved_build_scripts``
     - Improved build scripts
     - TL
     - Concept
     - tbd
     - tbd
   * - ``enh/stable_GPU_version``
     - Stable GPU version
     - TL
     - Prototype
     - 2027.02
     - tbd
   * - ``enh/stable_snapwave``
     - Stable SnapWave version
     - TL
     - Prototype
     - 2027.02
     - tbd
   * - ``enh/improved_sfincs_snapwave``
     - Improved SFINCS-SnapWave coupling
     - TL
     - Concept
     - tbd
     - tbd
   * - ``enh/urban_flooding``
     - Urban flooding
     - RdG
     - Concept
     - tbd
     - tbd
   * - ``enh/groundwater``
     - Groundwater
     - KN
     - Concept
     - tbd
     - tbd
   * - ``enh/dike_breaching``
     - Dike breaching
     - KvA
     - Prototype
     - tbd
     - tbd
   * - ``enh/wave_overtopping``
     - Wave overtopping
     - TL
     - Concept
     - tbd
     - tbd
   * - ``enh/vegetation``
     - Vegetation
     - TL
     - Concept
     - tbd
     - tbd
   * - ``enh/improved_structures``
     - Improved structures
     - TL
     - Concept
     - tbd
     - tbd
   * - ``enh/nonhydrostatic_tsunami``
     - Non-hydrostatic tsunami modelling
     - MvO
     - Prototype
     - tbd
     - tbd

Known issues
-----

Known issues/warnings of the current SFINCS main version and last release are listed here:

* If you are still using restartfiles from SFINCS 2023 Cauberg release or older, you should remake your restartfiles to overcome potential issues with running the col d'Eze, mt Faber or future releaeses! 
* The BMI implementation in SFINCS is up to date with XMI (BMI + extensions - Hughes et al. 2022), to be used with 'xmipy' (https://github.com/Deltares/xmipy) and related functions (https://deltares.github.io/xmipy/xmipy.html), which is however not up to date with the latests CSDMS standard BMI implementation 2.0.
* The combination of netspwfile with large difference in reference time between the spiderweb and the SFINCS simulation itself, might not run correctly in the Docker version. Use the ascii spwfile input or the Windows build executable which work correctly.
* Docker GPU version of Deltares latest is not fully functional, and therefore removed from the repo. If you'd want to use the GPU version of SFINCS, get in touch to set up a collaboration.
* Issue in SFINCS v2.3.0 mt Faber Release AND v2.4.0 Galibier Release regarding Curve Number infiltration if storecumprcp = 0 (default), then infiltration is not processed correctly and can result to unrealistic results! Simple solution for now: put storecumprcp = 1 when using this infiltration option. This issue is fixed in the 2026.02 Release!
* Issue in SFINCS v2.4.0 and older when running coupled SnapWave model with combination of wave boundary conditions AND wind. This issue is fixed in the 2026.02 Release!
* Issue in SFINCS v2.5.0 Hautacam Release: a srcfile with more than 3 columns per line (e.g. a quoted name with a space, like "Point 001") stops SFINCS with an error. Fixed in the main version: names are now read between quotes, as in the obsfile, and further columns are ignored. Quick fix using Hautacam release: ensure names are within quotes, and without spaces.
* Change in the main version after SFINCS v2.5.0 Hautacam Release: advection is no longer switched off at uv points next to inactive cells, because the edge of the active domain is a closed wall, not an open boundary. Next to open boundaries and wave makers advection is still switched off. Models with advection = 1 on a quadtree grid or a regular grid with more than one row can therefore give slightly different results near the edge of the active domain.
* Issue in SFINCS up to v2.5.1 when running SnapWave with vegetation: the vegetation is passed to SnapWave incorrectly when the model has inactive SFINCS cells. SnapWave nodes can then get the vegetation of another cell, and nodes outside the active SFINCS domain get no vegetation. Also, only the first vertical vegetation segment is read from the vegetation netcdf input file (nsec > 1). This can affect wave damping by vegetation. A fix is in progress.

Releases Changelog
-----

Official open source version 2026.02: v2.5.0 Hautacam release
^^^^^

The second official 2026 release of SFINCS, the v2.5.0 Hautacam release, 'Higher Accuracy Using quadTree Aiding Compound floods: Advancing Modelling together', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.5.0_Hautacam_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.5.0-Hautacam-Release

Changes:

The code consists of all functionality of the 2026.01 'v2.4.0 Galibier' release, with the following main changes/additions:

* Official stable release of quadtree refinement input file sfincs.nc!
* Addition of netcdf infiltration input file, with additional options - only for quadtree input.
* New run-off coefficient infiltration method (inftype = r2d, via inffile), with thanks to IMDC!
* Improved drainage structure file in 'toml' format, with new detailed culvert (rectangular or circular barrel) and gate types.
* New output options: per-source river discharge (store_river_discharge), urban drainage discharge and cumulative depth (store_urban_drainage_discharge, store_cumulative_urban_drainage).
* Consistent fill values in the netCDF output (sfincs_map.nc and sfincs_his.nc): map, maximum and his output now use one rule, and write the fill value (read as NaN) where a cell or station is dry, where there are no waves, or where a quantity is undefined. 
  A cell or station is dry when the water depth (zs - zb, or zs - subgrid_z_zmin for subgrid) is at or below 'huthresh'.
  Exception: the water level and depth at observation points (point_zs, point_h) are only set to fill value when the station is completely dry (water depth at or below 0.1 mm), so that shallow water, for example from rainfall, still shows up in the time series.
  See the output section for the details per output type.
  **Note: this can be a breaking change for post-processing scripts that expected zeros (or the bed level) in dry cells.**
  Use e.g. NaN-aware functions or fill the NaNs where needed.
* Consistent handling of legacy keyword names in sfincs.inp: several keywords have a new(-ish) name (e.g. 'dtout' is now 'dtmapout' for consistency), and the old names are still accepted as deprecated aliases.
  When SFINCS reads an old name, it still uses its value but writes a warning to the log, e.g. 'Warning : sfincs.inp keyword "dtout" is deprecated, use "dtmapout" instead'.
  When both the new and the old name are given, only the new keyword is used and the old one is ignored.
  We recommend replacing old keyword names with the new ones in your sfincs.inp files.
* Clarified and improved documentation for quadtree grids, input parameters, output and HydroMT-SFINCS usage.

Kernel improvements:

* Clarification acceptance Deltares SFINCS freeware license when running SFINCS.
* Standardized coding_style across the codebase for linting and unified code development.
* Clarified and added copyright information and notice in the source code.
* Improved time logging in source code, for more reliable values for linux builds.
* Improved sfincs input file handling and validation in the source code.
* Improved sfincs netcdf output file handling in the source code.
* Improved and unified handling of discharges in the source code.
* Warning when a spiderweb is given in longitude/latitude for a model in a projected coordinate system without 'utmzone', which used to silently result in (near-)zero wind.
* Further improved and extended testbed.

* New Python setup tools HydroMT-SFINCS release > recommended to use this new version (v2.0.0) instead of the last release!

Bugfixes:

* Fixed bug with Curve Number infiltration if storecumprcp = 0 (default), now really.
* Fixed bug in SnapWave when supplying both wind and wave boundary conditions, with thanks to Ty Janoski for raising this issue!
* Fixed his.nc crash when weirfile points present but no observation points
* Fixed SnapWave output on dry nodes and extrapolation of water levels to SnapWave nodes next to dry cells.
* Fixed weirs in geographic models missing crossings with the grid.
* Fixed overlapping weirs on the same uv point: now only the highest weir is used.
* Fixed reading the initial water level from a quadtree netcdf file.
* Fixed cross-sections crossing more than 1000 uv points, and the uv point count of thin dams.
* Fixed division by zero for time-series forced wavemakers: 'wavemaker_tpmin' now also applies there.
* Fixed precipitation time series (precipfile) and uniform wind time series (wndfile) outside the time range of the file: the first or last value is now used, with thanks to Piotr Daldek.
* Fixed uniform wind direction (wndfile) in rotated quadtree models, which used the sfincs.inp rotation instead of the grid rotation.
* Fixed OpenMP race conditions in the SnapWave infragravity source term, which could give different results with more than one thread.
* Fixed run-up gauges with sample points outside the grid or in inactive cells, and models with a rugfile but no obsfile stopping with an error.
* Fixed the internal point of downstream river boundaries in quadtree models with inactive cells, which used the water level of an unrelated cell.
* Fixed Neumann (msk=6) and downstream river (msk=5) boundaries on GPU, which used outdated water levels: Neumann boundary cells stayed at their initial water level.
* Fixed SnapWave coupling on GPU, which used outdated water levels and wind, so the wave field ignored tide, surge and setup.

Advanced user options - currently as concept/prototype functionality:

* **NOTE - please contact Deltares-SFINCS group in case you want to use any of this functionality.**

* Time-series forced and SnapWave forced wavemakers can now be combined in one model.
* Prototype - Bucket model for infiltration and losses (inftype = bkt, via inffile).
* Prototype - Urban drainage zones (urbfile), draining zones of cells to an outfall at a design rate.
* Prototype - Dike breaches (dkbfile), with breach deepening and widening following Verheij & Van der Knaap (2003).
* **NOTE - Prototype status: Prototypes are used in pilots and internal projects, they are field-tested but still being iteratively improved. Prototype functionalities are shared with a small network of Strategic Partners & Clients.**

See here a schematic overview of the SFINCS development status at November 2026, at the time of the v2.5.0 Hautacam 2026.02 release.
Indicated are new functionality for SFINCS itself (core), and model setup/post-processing using HydroMT-SFINCS (Python).

.. figure:: ./figures/Overview_status_SFINCS-2026.02.drawio.png
   :width: 600px
   :align: center

   Overview of SFINCS development status 2026.02 Release

Official open source version 2026.01: v2.4.0 Galibier release release
^^^^^

The first official 2026 release of SFINCS, the v2.4.0 Galibier release, 'Generating Accurate Large-scale Inundation: Better Insights for Emergency Response', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.4.0_Galibier_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.4.0-Galibier-Release

Changes:

The code consists of all functionality of the 2025.02 'v2.3.0 mt. Faber' release, with the following main changes/additions:

* Added option for timestep analysis (sfincs.inp: timestep_analysis = 1). Flag to write timestep limiter variables average_required_timestep and percentage_limiting_timestep to the sfincs_map.nc file and screen to analyse what cells are limiting the global timestep.
* Quadtree netcdf output sfincs_map.nc files can now directly be loaded and visuallised in QGIS.
* Added input variable 'huvmin', minimum depth for calculating velocity (uv = q / max(hu, huvmin)), used for output and advection.
* Added input variable 'snapwave_waveforces_ratio' which you can set to 0 to turn off wave forces and thus incident wave setup.
* Made sfincs_his.nc file variables related to waves consistent with other variable (e.g. point_hm0), breaking change for post-processing scripts. Thanks to EgemenAnder for the commits!
* Renaming of wavemaker related input variables (e.g. wavemaker_wvmfile), contains legacy variables for backward compatibility.
* Added multiple validation tests in the renewed testbed report of the new quality control testbed version 2.0, now doubled in number of tests!

* New Python setup tools HydroMT-SFINCS release > recommended to use this new version (v2.0.0) instead of the last release!

Bugfixes:

* Fixed bug with Curve Number infiltration if storecumprcp = 0 (default).
* Fixed bug with wavemakers, with waves forced from the north.
* Fixed bug in old binary sbgfile for regular grid (legacy code). 
* Fixed bug in neumann boundary for sfincs (msk=6) for specific cases.
* Fixed bug in SnapWave IG source term implementation, with thanks to Yasmine Elmessary.

Advanced user options - currently as alpha/beta functionality:

* NOTE - please contact Deltares-SFINCS group in case you want to use any of this functionality.

* Improvements of the integrated SnapWave solver for wave breaking, and resulting wave-induced setup, on steeper coasts.
* Added vegetation effects in the integrated SnapWave solver.
* Added option of forcing incident wave energy at wavemaker.
* Added hyper-fast, but scandalous, bathtub option.
* Improved GPU immplementation

See here a schematic overview of the SFINCS development status at June 2026, at the time of the v2.4.0 Galibier 2026.01 release.
Indicated are new functionality for SFINCS itself (core), and model setup/post-processing using HydroMT-SFINCS (Python).

.. figure:: ./figures/Overview_status_SFINCS-2026.01.drawio.png
   :width: 600px
   :align: center

   Overview of SFINCS development status 2026.01 Release

Official open source version 2025.02: v2.3.0 mt. Faber release
^^^^^

The second official 2025 release of SFINCS, the v2.3.0 mt Faber release, 'Modernizing Tasks in Flood Assessments for Better Emergency Response', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.3.0_mt_Faber_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.3.0-mt-Faber-Release

Changes:

The code consists of all functionality of the 2025.01 'v2.2.0 col d'Eze' release, with the following main changes/additions:

* 'Check if file exists' functionality for all input files, to avoid silent failures/skipping when files are not found. SFINCS will stop if a declared filename in sfincs.inp is not found when read in.
* Storage volume option for green infrastructure "volfile", including HydroMT-SFINCS setup function.
* Flag to turn on writing away the time stamp that the maximum water elevation during simulation occurred (storetzsmax = 1).
* Flag to turn on writing away the volume in the subgrid cells (storezvolume = 1).
* Flag to turn on writing away the volume in the storage volume cells (storestoragevolume = 1).
* For thin dams now also the snapped x&y locations are written to the his-file, as for weirfiles.
* Added infiltration to logfile processes section.
* Added explanation on how to use the check valve option in drainage structures in the documentation.
* Add description for utmzone input in case of spiderwebs in latlon.

* New Python setup tools HydroMT-SFINCS release > recommended to use this new version (v1.2.1) instead of the last release!

Bugfixes:

* Fixed bug with restartfile where fluxes were not read in fully correctly due to mismatch length of variable (dummy +1). NOTE - if you are still using restartfiles from SFINCS 2023 Cauberg release or older, you should remake your restartfiles to overcome potential issues! 
* Fixed bug in quadtree variable dyrinvc use and definition.
* Fixed bug when spw_merge_frac is different from default 0.5.
* Fixed bug in use of SnapWave with IG balance in relation to definition of inner cells

Advanced user options - currently as alpha/beta functionality:

* NOTE - please contact Deltares-SFINCS group in case you want to use any of this functionality.

* Update of the integrated SnapWave solver to be consistent the latest standalone version (https://doi.org/10.5194/egusphere-2025-492).
* Option to include or exclude wind from SFINCS to SnapWave coupling, to include wind growth on wave heights or not.
* Added Neumann water level boundary condition option.
* Added downstream riverine water level boundary condition option.
* Added runup gauge option.
* Added variations on drainage structures with moveable gates, triggered by either water level exceedance or provided time.
* Added option to use bcafile astronomical boundary conditions to internally generate tidal water levels at msk=2 boundary, similar to Delft3D.
* Added option of meteo enhancement factors.
* Added wave enhanced roughness when bmi coupled with hurrywave.
* Upgraded GPU implementation for consistent results with CPU version.
* Upgraded BMI implementation exposing more variables to be altered.

Official open source version 2025.01: v2.2.0 col d'Eze release
^^^^^

The first official 2025 release of SFINCS, the v2.2.0 col d'Eze release, 'Easing over bumps in fast compound flood modelling together', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.2.0_col_dEze_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.2.0-col-dEze-Release

Changes:

The code consists of all functionality of the v2.1.1 release, with the following major changes/additions:

* Improvements on numerical stability. Achieved through additions of uvmax, hmin_cfl, uvlim, slopelim, advlim (see below) to replace the old stability criteria using 'stopdepth' with square root of gh (removed, see below). Impacts both regular gridded as subgrid model simulations.
* Improvements subgrid mode through added checks on input file, subgrid mode consistent with SFINCS subgrid paper: van Ormondt et al. (2025): https://doi.org/10.5194/gmd-18-843-2025. 
* Addition of automatic creation of a 'sfincs.log' output file. Implemented so that only a shortened output is send to screen (or in 'sfincs_log.txt' as in our examples using 'run.bat' batchfile), and a longer more elaborate version to the 'sfincs.log' file.
  NOTE - in the run.bat batchfile you can therefore not specify '/sfincs.exe>sfincs.log' anymore, since that conflicts with the automatically generated file. Any other name (as sfincs_log.txt in our examples) will do, or don't specify an output file for the messages to the screen at all!
* Added more clear overview of what parameters are turned on or off by displaying a summarizing table in the log file and to screen messages (e.g. coriolis, also see below). 
* Added option to set how frequent to show progress of SFINCS in terms of % and time remaining in sfincs.inp using percentage_done (default = 5%). So can also be said to e.g. every 1%, or 10%.
* Update of the integrated SnapWave solver to be consistent with the Roelvink et al. 2025 version (https://doi.org/10.5194/egusphere-2025-492).
* New Python setup tools HydroMT-SFINCS release > highly recommended to use this new version instead of the last release (v1.1.0)!
* Update of executable license from 'Deltares free trial copy' to 'Deltares freeware license', to be accepted upon downloading from portal (same as before). For details always read the full license (LICENSING CONDITIONS DELTARES FREEWARE EXECUTABLE.txt).

Detailed overview additions/changes:

* stopdepth - REMOVED in SFINCS v2.2.0, replaced by 'uvmax' to determine possible instabilities based on flow velocities rather than maximum water depth!
* uvmax - possibility to set maximum flux velocity (default 1000 m/s), used to determine minimum timestep, below which simulation is classified as unstable and stopped. Replaces 'stopdepth'.
* hmin_cfl - possibility to set minimum water depth to determine maximum timestep using CFL-conditions.
* uvlim - possibility to limit flux velocity (default 10 m/s).
* slopelim - possibility to apply slope limiter to dzdx (turned off by default, by setting to 9999.9).
* advlim - updated use of the advection limiter, new default is 1.0, whereby limiter is turned on by default.
* coriolis - clarification of use in model and logfile: for projected coordinate systems only turned on if a latitude is provided other than 0 (default, latitude = 0.0, means no coriolis terms used in momentum equation). For large scale applications on spherical grid, the coriolis term is turned on by default.
* waterlevel 'zs' and volume 'z_volume' internal variables in SFINCS kernel are now stored as double precision.

Bugfixes:

* Bugfix structures (pump, culvert, valve) so they cannot fall dry to NaNs in case the sink term cell becomes fully dry.
* Bugfix advection scheme. Influence on real world application cases in our testbed is small/negligible.

Advanced user options - currently as alpha/beta functionality:

* NOTE - please contact Deltares-SFINCS group in case you want to use any of this functionality.

* Upgraded BMI implementation to be compliant with that of XMI (BMI + extensions - Hughes et al. 2022), to be used with 'xmipy' (https://github.com/Deltares/xmipy) and related functions (https://deltares.github.io/xmipy/xmipy.html).
* Nonhydrostatic pressure correction (for tsunami wave modelling), keywords nonh = yes (default no) and 'nh_tstop', 'nh_fnudge', 'nh_tol', 'nh_itermax'. Also added option to specify 'nonh_mask' to turn on nonh correction only in part of the domain.
* Added lookup table for h^(7/3) term in momentum equation. Potentially faster. Keyword h73table = 1/yes/true (default: false).
* Added option to store subgrid hmean (rather than zs - z_zmin), keyword storehmean = yes (default no)

Official open source version 2024.01: v2.1.1 Dollerup release
^^^^^

The first official 2024 release of SFINCS, the v2.1.1 Dollerup release, 'Conquering challenges in compound flood modelling together', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.1.1_Dollerup_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.1.1-Dollerup-Release

Changes:

The code consists of all functionality of the v2.0.3 release, with the following major changes/additions:

Added functionality:

* New advection scheme 'advection_scheme = upw1' > new default! Old implementation still available as 'advection_scheme = original'.
* Option to include 2D component of friction term 'friction2d = true' > new default! Old implementation still available as 'friction2d = false'.
* New Python setup tools HydroMT-SFINCS release v1.1.0 > highly recommended to use this new version!
* New subgrid methodology including wet fraction as in Van Ormondt et al. (2024, in review), only available through net netcdf input file through new HydroMT-SFINCS version, recommended! Old implementation still available when providing the original binary file, then all wet fractions are assumed to be 1.
* Upgraded coupled and integrated stationary wave solver 'SnapWave' including Infragravity wave energy balance following Leijnse et al. (2024).
* New recommended default combination that with new advection scheme: alpha=0.50, theta=1.0, advection=1 (is now always 2D), viscosity=1.

Other changes:

* Improved stability for cell that from being dry becomes wet.
* Extra output variable to netcdf output files 'status', for easy checking whether a batch of simulations have all run successfully: a value of 0 means no error
* Added option to specify in case of a 1 layer model (either quadtree input, or original input), whether you want the output as mesh quadtree netcdf (1), or regular gridded netcdf (0, default). Keyword: regular_output_on_mesh (0, default, =logical)
* netspwfile input for precipitation should be absolute atmospheric pressure, not the pressure drop.
* Upgrade Windows compiler to IFX 2024.
* Upgraded Netcdf version to newer native versions of Unidata: netCDF 4.9.2 & netcdf-fortran-4.6.1
* Updated documentation.
* Added tests in skillbed report.


Official open source version Q4 2023: v2.0.3 Cauberg release
^^^^^

The last official 2023 release of SFINCS for Q4, the v2.0.3 Cauberg release, 'Climbing hills of challenges in compound flood modelling', is now available!

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.0.3_Cauberg_release.

As pre-compiled Windows executable:

https://download.deltares.nl/en/sfincs/

As Docker container:

docker pull deltares/sfincs-cpu:sfincs-v2.0.3-Cauberg

Changes:

The code consists of all functionality of the v2.0.2 release, with the following changes/additions:

Added functionality:

* Netcdf4 compliant output, for reduced file sizes
* Green & Ampt infiltration method
* Horton infiltration method
* Restartfiles including infiltration state, for the case of Curve Number with Recovery, Green&Ampt and Horton
* Netcdf Spiderweb input option
* Netcdf src+dis input option

Other changes:

* Improved culvert and drainage pipe formulations
* Updated documentation
* Added tests in skillbed report
* Compliance with new Python setup tools HydroMT-SFINCS release v1.0.2

Official open source version Q2 2023: v2.0.2 Blockhaus release
^^^^^

As the first out of 2 official 2023 releases, the v2.0.2 Blockhaus release, 'Smoothly cycling over challenges in compound flood modelling', is now available as Windows executable: https://download.deltares.nl/en/sfincs

And Docker container: docker pull deltares/sfincs-cpu:sfincs-v2.0.2-Blockhaus

This contains open access to the source code from Github: https://github.com/Deltares/SFINCS/releases/tag/v2.0.2.

The code consists of all functionality of the v2.0.0 release, with the following changes/additions:

* Potentially breaking change: flipped x&y coordinates in Netcdf map output to be Sgrid compliant. Note; might impact Matlab/Python post-processing scripts (fixed in new HydroMT-SFINCS release v1.1.0)
* Improved 2D component of advection scheme
* Option to not use rainfall in spiderweb, keyword:  usespwprecip = 0
* The x&y-coordinates of input weirfiles as snapped on grid internally in SFINCS are now written to the sfincs_his.nc file;  structure_x, structure_y & structure_height 
* Option to include viscosity, enabling running on theta=1.0,  with viscosity = 1. The values 'nuvisc' will be automatically determined based on your grid resolution, and written to the log screen. Value can still be overruled by specifying 'nuvisc = value' directly, or increased with e.g. a factor 2 using 'nuviscdim = 2'.
* Save maximum velocity proxy (in m/s) on 'dtmaxout'  interval:   storevelmax = 1
* Save maximum flux  (h * U in m^2/s) on 'dtmaxout'  interval:   storefluxmax = 1
* Save maximum discharge through drainage structure from 'drnfile' input on 'dthisout'  interval:   storeqdrain = 1
* Bugfix in weir formulation
* Updated documentation
* Added tests in skillbed report
* Compliance with new Python setup tools HydroMT-SFINCS release v1.0.1


Official open source version: v2.0.0 Alpe d'Huez release
^^^^^

On the 16th of November 2022, we have made SFINCS open source available as the SFINCS v2.0.0 Alpe d'Huez release, 'Moving Dutch Mountains in compound flood modelling'.
This contains open access to the source code and executables from Github: https://github.com/Deltares/SFINCS.
The code consists of all functionality of v1, with the large addition of the subgrid mode and first GPU functionality using openacc.
For more details, see below.

Pre-release version(s): v1 revision XXX
^^^^^

Before making SFINCS open source, version history was controlled using subversion numbering.
Therefore papers using pre-release versions of SFINCS for instance refer to 'trunk revision 141', as in Leijnse et al. 2021.
These version 1 revisions contained all standard SFINCS functionality for the regular mode.

Recent advancements in accuracy: subgrid mode
-----

Hereby some examples regarding subgrid features and GPU computing.

What are subgrid features?
^^^^^
Subgrid features are a method in which flux computations are performed on a coarser grid than the update of the water levels which is done on a much finer resolution. 
In this way computations can be sped up, while still using high resolution information of topography and bathymetry.

.. figure:: ./figures/Figure_subgrid_tables.png
   :width: 600px
   :align: center

   Example subgrid features within one grid cell

Why subgrid features?
^^^^^
Often model runtimes are too large to go to very fine resolution modelling because refining a grid size with a factor 2, leads to a 2^3 longer model runtime due to the time step limitation in the CFL-criteria. 
This can be overcome by using a subgrid approach for the continuity update. This has the benefit that larger grid domains can be used while keeping accurate results.

How does it work? 
^^^^^
The subgrid method implemented so that subgrid tables are derived in pre-processing that contain relations between the water level and volume for every grid cell. 
These tables are derived using high resolution topography and bathymetry data. 
In the SFINCS model itself, these subgrid tables are used to determine an accurate estimation of the water level after calculating fluxes on a coarser grid resolution. 
Additionally, for calculating the fluxes between cells, a representative water depth is determined.
The makes is possible to compute on a coarser grid resolution (improvement of efficiency) while still detailed information about the local elevation is incorporated when determining corresponding water levels leading to accurate results.

Increase in computational efficiency?
^^^^^
Due to this time step limitation, if one can calculate fluxes on a 200 m grid instead of a 100m grid, the computational speedup is a factor 8. 
Our case study in Houston shows that even larger increases in speed are possible!
See: https://agu2020fallmeeting-agu.ipostersessions.com/Default.aspx?s=9C-05-18-CF-F1-2B-17-F0-7A-21-93-E6-13-AE-F3-24

Recent advancements in speed: GPU enabled
-----
The SFINCS source code has now been GPU enabled to make optimal use of fast Graphics Processing Unit computers.
For more information get in touch with us!

