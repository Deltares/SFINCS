User manual - General
=======

Overview
-----

The input for SFINCS is supplied using various text (ascii), netcdf and binary files, which are linked through the main input file: sfincs.inp.
Within this section of the input description all major input settings and files are discussed.
The figure below gives an overview of all different types of input files and whether they are required or not.
Below an example is given of this file, which uses a keyword/value layout. 
For more information regarding specific parameters see the pages 'Input parameters' or 'Output parameters'.

**NOTE - In the manual below, blocks named 'Python example using HydroMT-SFINCS' are included, referring to easy setup functions of the HydroMT-SFINCS Python toolbox: https://deltares.github.io/hydromt_sfincs/latest/**

.. figure:: ./figures/SFINCS_documentation_figure1.png
   :width: 800px
   :align: center

   Overview of input file of SFINCS with indication whether they are required or not	
	
Example of sfincs.inp
-----

.. code-block:: text

	x0              = 0
	y0              = 0	
	mmax            = 100
	nmax            = 100
	dx              = 100
	dy              = 100
	rotation        = 0
	
	tref            = 20221116 000000
	tstart          = 20221116 180000
	tstop           = 20221116 235959
	
	depfile         = sfincs.dep
	mskfile         = sfincs.msk
	indexfile       = sfincs.ind

	bndfile         = sfincs.bnd
	bzsfile         = sfincs.bzs
	spwfile         = sfincs.spw
	srcfile         = sfincs.src
	disfile         = sfincs.dis

	advection	= 1
	alpha           = 0.5
	huthresh	= 0.01
	manning         = 0.04	
	theta 		= 1.0
	qinf            = 0.0
        viscosity       = 1

	dtmapout        = 3600
	dtmaxout        = 86400
	dthisout        = 600

	inputformat     = bin
	outputformat    = net	
	
	obsfile         = sfincs.obs  	

        storecumprcp    = 1
	storevelmax     = 1

**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	from datetime import datetime

	# Grid keywords (x0, y0, mmax, ...) are set by sf.grid.create, see 'Grid characteristics'
	sf.config.update(
		{
			"tref": datetime(2009, 1, 6, 21, 0, 0),
			"tstart": datetime(2009, 1, 6, 21, 0, 0),
			"tstop": datetime(2009, 1, 11, 0, 0, 0),
			"dtmapout": 3600,
			"dtmaxout": 86400,
			"dthisout": 600,
			"storevelmax": 1,
		}
	)

	# Single keywords can also be set one at a time
	sf.config.set("storecumprcp", 1)

	# Writes sfincs.inp (sf.write() writes all model files, including sfincs.inp)
	sf.config.write()

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.config.SfincsConfig.update.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html	

Domain
-----

To set up a SFINCS model a number of parameters and files need to be specified to define the domain of the location where a model is being set up for, see the figure below.
This consists of parameters of the grid characteristics in the main sfincs.inp-file and multiple separate input files.
Some of these are required (elevation, active cells, indexfile in case of binary files) and others are optional (roughness, infiltration, subgrid tables, observation points).

.. figure:: ./figures/SFINCS_documentation_domain.png
   :width: 800px
   :align: center
   
.. _grid_characteristics:

Grid characteristics
^^^^^

SFINCS uses a staggered equidistant recti-linear grid, grid sizes for x- a y-direction can be different. A projected coordinate system (e.g. UTM zone) is recommended; for geographic coordinates (longitude/latitude in degrees) specify 'crsgeo = 1'.
To use finer grid cells only where needed, the grid can be refined locally, see :ref:`quadtree`.
The grid is initialised by stating an origin location of the cell edges (x0, y0), a number of grid cells in x-&y-direction (mmax, nmax) and the grid sizes in x-&y-direction (dx,dy).
If desired the grid can also be rotated using 'rotation', in degrees from the x-axis (east) in anti-clockwise direction.

.. figure:: ./figures/SFINCS_grid_new.png
   :width: 400px
   :align: center
   
.. code-block:: text
	
	e.g. in sfincs.inp:
	
	x0              = 318650
	y0              = 5040000	
	dx              = 50
	dy              = 50	
	nmax            = 157
	mmax            = 250
	rotation        = 27
	epsg            = 32633
	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	sf.grid.create(
		x0=318650,
		y0=5040000,
		dx=50.0,
		dy=50.0,
		nmax=157,
		mmax=250,
		rotation=27,
		epsg=32633,
	)

	# Alternatively, we can also use a shape/geojson file to define the grid:

	sf.grid.create_from_region(
		region={"geom": "data/region.geojson"},
		res=50,
		rotated=True,
		crs=32633,  # or "utm" to select the UTM zone automatically
	)

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsGrid.create_from_region.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

Depth file
^^^^^

To describe the local topography and bathymetry, elevation data has be supplied to the model.
This can be of any multiple of sources, but it is advised that the transition zone between different datasets and between above/below water level are checked with care.
The elevation is described in the cell centres of the grid.

The elevation is defined in sfincs.dep based on the specified grid, positive is upwards with respect to a certain reference level (topography has positive values, bathymetry has negative values).
The reference level is not known to SFINCS (and not relevant for the computation), so a user itself must be consistent in the use of specifying elevations in different files (elevation, initial water level, boundary conditions) always to the same vertical reference level (whether it is local MSL, NAP, EGM96 etc. etc.).

**NOTE - The depfile is not actively used when running SFINCS in the subgrid mode (see below)**

**depfile = sfincs.dep**

.. code-block:: text

	<zb x0,y0> <zb x1,y0> 

	<zb x0,y1> <zb x1,y1>

	e.g.
	2.0 	2.2
	1.8	2.4
	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	# In this example we want to combine 2 elevation datasets, merit_hydro as elevation and gebco as bathymetry, in that order.

	# NOTE: from the 1st dataset (merit_hydro) only elevation above 0.001 m is used, gebco fills the remaining cells
	elevation_list = [{"elevation": "merit_hydro", "zmin": 0.001}, {"elevation": "gebco"}]

	# Add depth information to modelgrid based on these chosen datasets
	sf.elevation.create(elevation_list=elevation_list)

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsElevation.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html
	
	
.. _mask_file:

Mask file
^^^^^

To distinguish active from inactive areas and cells where boundary conditions need to be forced, a mask file needs to be supplied.
This mask indicates for every cell whether it is an inactive cell (msk=0), active cell (msk=1), water level boundary cell (msk=2), outflow boundary cell (msk=3), downstream river boundary cell (msk=5) or Neumann boundary cell (msk=6).
Setting the value per cell allows great flexibility in optimising the model domain and thereby reducing the computational runtime as much as possible.
Cells with a value of 0 are inactive and no fluxes from/to these cells are calculated.
If boundary water levels are supplied, these are only forced to the cells with a value of 2. 
At outflow cells (msk=3), the water level is not forced, but water depth at that cell is artificially kept at zero (no water).
Cells with a value of 1 are normal active cells, where the water level is calculated and fluxes are calculated to/from these cells.
At downstream river boundary cells (msk=5), the water level is taken from an internal point in the model, corrected for the river slope; these cells require a 'bdrfile'.
At Neumann boundary cells (msk=6), a zero water level gradient is imposed: the water level is taken from the neighbouring active cell (msk=1), and no input file is needed.
A Neumann cell without an open face to an active cell (msk=1) is made inactive, with a warning.
Neumann cells are meant for straight boundaries, where each cell has one open face to an active cell: with more than one (a staircase boundary, or a coarse Neumann cell next to two finer active cells in a quadtree grid), the zero gradient is only imposed at one of the faces and SFINCS gives a warning.
Any other positive mask value (including 4, which SFINCS uses internally for wave maker cells) stops the model with an error.
The file can be made with the HydroMT-SFINCS function 'mask.create_active' to define what cells should be active.
And afterwards with the function 'mask.create_boundary' to define of the active cells which ones are boundary or outflow cells.

.. figure:: ./figures/SFINCS_mask_grid.PNG
   :width: 400px
   :align: center

   Example of the different mask values on a grid.

**mskfile = sfincs.msk**

.. code-block:: text

	<msk (x0,y0)> <msk (x1,y0)>

	<msk (x0,y1)> <msk (x1,y1)>

	e.g.
	0 	1
	2	3
	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	# Choosing how to choose you active cells can be based on multiple criteria, here we only specify a minimum elevation of -5 meters
	sf.mask.create_active(zmin=-5, reset_mask=True)

	# Here we add water level cells along the coastal boundary, for cells up to an elevation of -5 meters
	sf.mask.create_boundary(btype="waterlevel", zmax=-5, reset_bounds=True)

	# Here we add outflow cells, only where clicked in shapefile along part of the lateral boundaries
	gdf_include = sf.data_catalog.get_geodataframe("data/outflow_boundary_polygon.geojson")
	sf.mask.create_boundary(btype="outflow", include_polygon=gdf_include, reset_bounds=True)

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsMask.create_active.html
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsMask.create_boundary.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html
	
Index file
^^^^^

Additionally a index file is needed when supplying binary input files (inputformat = bin).
This file is automatically generated when using the HydroMT-SFINCS function 'write'.

**indexfile = sfincs.ind**

.. code-block:: text

	<cell number 1> <cell number 2> <cell number 3>

.. _subgrid_tables:

Subgrid tables
^^^^^

The SFINCS model functionality has been extended so that SFINCS can also calculate flooding with the use of subgrid tables.
Hereby high-resolution elevation data is used to derive relations between the water level and the volume in a cell to do the continuity update, and a representative water depth used to calculate momentum fluxes.
The derivation of these subgrid tables is a pre-processing step outside of the model, that only needs to be done once!
The advantage of the subgrid version of SFINCS is that generally one can compute on coarser grid sizes, while still having accurate results utilizing the high-resolution elevation data to its full potential.
Recommended Netcdf file input option available from SFINCS 2024.01 release onwards as in Van Ormondt et al. 2025, binary file option still possible for backwards compatibility.

The subgrid file ('sbgfile') contains two types of tables, which are the same for a regular and a quadtree grid:

* a cell table for every cell (dimension 'np'), made from all subgrid pixels in that cell. It gives the water level 'z_level' at a number of equal volume steps (dimension 'levels') from 0 to 'z_volmax', the volume below the highest pixel 'z_zmax'. SFINCS uses it to convert the water volume in a cell to a water level. Below the lowest pixel 'z_zmin' the cell is dry, above 'z_zmax' the water level rises linearly with the volume.
* a uv table for every velocity point (dimension 'npuv'), made from the pixels between the centres of the two neighbouring cells (side A in one cell, side B in the other). It gives the conveyance depth 'uv_havg', the wet fraction 'uv_pwet' and a representative Manning roughness 'uv_nrep' at water levels evenly spaced from 'uv_zmin' to 'uv_zmax'. SFINCS uses these in the momentum equation. Above 'uv_zmax' the depth increases linearly with the water level, and the roughness goes from 'uv_nrep' to the average roughness 'uv_navg' with fitting coefficient 'uv_ffit'.

Between the table levels SFINCS interpolates linearly, so the number of levels ('nr_levels' in HydroMT-SFINCS, default 10) determines how well the tables follow the relations from the pixels.

**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	# Elevation datasets as in 'Depth file', roughness from a landuse map and a reclass table
	elevation_list = [{"elevation": "merit_hydro", "zmin": 0.001}, {"elevation": "gebco"}]
	roughness_list = [{"lulc": "vito_2015", "reclass_table": "vito_mapping.csv"}]

	sf.subgrid.create(
		elevation_list=elevation_list,
		roughness_list=roughness_list,
		nr_levels=10,  # number of levels in the subgrid tables
		nr_subgrid_pixels=10,  # number of subgrid pixels per grid cell (in each direction)
		write_dep_tif=True,
		write_man_tif=True,
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsSubgridTable.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

Friction
^^^^^

Different roughness values can great impact modelled flooding and thereby SFINCS allows the specification of a uniform value, differentiating land and sea with 2 different values or specifying a specific value per grid cell.

Friction is specified with a Manning roughness coefficient 'n' [s/m^{1/3}] and can be done spatially uniform, land/sea value based or spatially varying.

The following options are **ONLY** relevant for the **regular** version of SFINCS, in the subgrid version of SFINCS roughness is already included in the generation of the subgrid sbgfile, see 'subgrid.create', and supplied additional keywords and files will **NOT** be used!


Spatially uniform:
%%%%%

Specify the keyword:

.. code-block:: text

	manning = 0.04 (default)

Land/sea value:
%%%%%

For spatially varying a reference level in meters 'rgh_lev_land' is used to distinguish land 'manning_land' (elevation > rgh_lev_land) and sea 'manning_sea' (elevation < rgh_lev_land) with different friction values.

.. code-block:: text

	rgh_lev_land = 0 (default) 

	manning_land = 0.04 

	manning_Sea = 0.02

Spatially varying:
%%%%%

For spatially varying friction values per cell use the manningfile option, with the same grid based input as the depfile using a binary file.

**manningfile = sfincs.man**

.. code-block:: text

	<manning x0,y0> <manning x1,y0> 

	<manning x0,y1> <manning x1,y1>

	e.g.
	0.02 	0.02
	0.06	0.04
	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	roughness_list = [{"lulc": "vito_2015", "reclass_table": "vito_mapping.csv"}]

	sf.roughness.create(
	    roughness_list=roughness_list,
	    manning_land=0.04,
	    manning_sea=0.02,
	    rgh_lev_land=0,  # the minimum elevation of the land
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsRoughness.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

Infiltration
^^^^^

Infiltration processes play a critical role in flood mitigation as they determine the proportion of rainfall that is absorbed into the soil versus that which becomes surface runoff. The capacity of the ground to infiltrate rainwater is influenced by various factors such as soil type, vegetation cover, and land use, thereby directly influencing flood risk. If the infiltration capacity is exceeded during high-intensity rainfall events, the excess water may lead to rapid surface runoff and potential flooding, thus making it crucial to consider infiltration processes when modeling and predicting flood scenarios.

SFINCS allows the specification of the following options for accounting for infiltration:
1.	Uniform constant-in-time value
2.	Spatially varying constant-in-time value 
3.	The Curve Number method: empirical rainfall-runoff model 
4.	The Green-Ampt method: empirical rainfall-runoff model
5.	The Horton infiltration method
6.	The bucket model: linear reservoir with losses
7.	Spatially varying constant-in-time run-off coefficient

Spatially uniform infiltration is still specified directly in sfincs.inp with ``qinf``. All modern spatially varying infiltration and bucket-model input should be provided through ``inffile`` together with ``inftype``. The older binary keywords (``qinffile``, ``scsfile``, ``smaxfile``, ``sefffile``, ``ksfile``, ``psifile``, ``sigmafile``, ``f0file``, ``fcfile`` and ``kdfile``) remain available for backward compatibility only and will be removed in a future release of SFINCS.

**NOTE - Infiltration in SFINCS is only turned on when any rainfall is forced** 

**NOTE - Infiltration methods in SFINCS are not designed to be stacked**


NetCDF infiltration input (recommended):
%%%%%

**NOTE - Available from SFINCS v2026.02 Hautacam release onwards**

For all spatially varying infiltration methods the recommended interface is:

.. code-block:: text

	inffile = sfincs.infiltration.nc
	inftype = c2d | cna | cnb | gai | hor | bkt | r2d

The required variables in ``inffile`` depend on ``inftype``:

* ``c2d``: ``qinf``
* ``cna``: ``scs``
* ``cnb``: ``smax``, ``seff``, ``ks``
* ``gai``: ``psi``, ``sigma``, ``ks``
* ``hor``: ``f0``, ``fc``, ``kd``
* ``bkt``: ``bucket_smax``, ``bucket_k``, ``bucket_loss``
* ``r2d``: ``runoff``

The older separate binary infiltration keywords are still supported for backward compatibility only.


Spatially uniform constant in time:
%%%%%

Specify the keyword:

.. code-block:: text

	qinf = 1.0
	
**NOTE - To have some control that no infiltration is added to areas like the sea for this spatially uniform constant in time infiltration method, only infiltration is added to cells above a certain elevation above the bed level reference height**

**NOTE - By default this is set to 0, qinf_zmin = 0 (default), so below e.g. MSL, no infiltration is added**

Spatially varying constant in time:
%%%%%

For spatially varying infiltration values per cell use ``inffile`` with ``inftype = c2d``. The ``qinffile`` option below is kept for backward compatibility only and will be removed in a future release of SFINCS.

**qinffile = sfincs.qinf**

.. code-block:: text

	<infiltrationrate x0,y0> <infiltrationrate x1,y0> 

	<infiltrationrate x0,y1> <infiltrationrate x1,y1>

	e.g.
	1.0 	5.0
	0.0	6.0

**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	# From a raster with infiltration rates in mm/hr
	sf.infiltration.create_constant(qinf="infiltration_rates.tif")

	# Or from a landuse map with a reclass table that gives the infiltration rate per landuse class
	sf.infiltration.create_constant(lulc="vito_2015", reclass_table="infiltration_mapping.csv")

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsInfiltration.create_constant.html

The Curve Number method:
%%%%%

The Curve Number (CN) method is a popular empirical procedure developed by the USDA Soil Conservation Service for estimating direct runoff volume and peak discharge rate from rainfall events. The method takes into account characteristics of the watershed, such as land use, soil type, and hydrologic conditions, expressed as a single 'Curve Number'. This CN is used to calculate a runoff coefficient, which is then used in determining the volume of runoff from a rainfall event. Within SFINCS, the options of the Curve Number method have been included: without recovery and without recovery during dry periods. Both are described in this manual.
In its classic form, the Curve Number model uses the following equation to relate total event runoff Q to total event precipitation P as follows:

**S = (1000./CN - 10)**

**Q = (P^2/(P+Smax))**

where Smax = the soil's maximum moisture storage capacity. Smax typically derived from a tabulated 'curve number' CN that varies with soil type and antecedent condition. It should be emphasized that these equations use units of inches while in SFINCS we apply the metric system. 


**Without recovery**

For spatially varying infiltration values per cell using the Curve Number method without recovery use ``inffile`` with ``inftype = cna``. The ``scsfile`` option below is kept for backward compatibility only and will be removed in a future release of SFINCS. Note here that in pre-processing the wanted CN values should be converted to S values following:
* scsfile: maximum soil moisture storage capacity in inches

.. code-block:: text

	<curve_number_value x0,y0> <curve_number_value x1,y0> 

	<curve_number_value x0,y1> <curve_number_value x1,y1>

	e.g.
	0 	10
	5	20

**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	sf.infiltration.create_cn(
		"gcn250",
		antecedent_moisture="avg",
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsInfiltration.create_cn.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

The user can also specify the sfacinf which controls the initial abstraction or the amount of water before runoff, such as infiltration, or rainfall interception by vegetation; historically, it has generally been assumed that sfacinf = 0.2 (default, however, for urbanized watersheds lower values can be expected (e.g. 0.05). 

This option doesn't support restart functionality. 

**With recovery**

Within SFINCS, the Curve number method with recovery is preferably supplied through ``inffile`` with ``inftype = cnb``. The separate binary files listed below are kept for backward compatibility only. For all variables, one needs to specify these values per cell with the same grid based input as the depfile using a binary file:

* smaxfile: maximum soil moisture storage capacity in m
* sefffile: soil moisture storage capacity at the start in m
* ksfile: saturated hydraulic conductivity in mm/hr

Using the saturated hydraulic conductivity, a recovery variables recovery constant (kr) and minimum recovery time before a new rainfall event occurs (hours) are computed similar to SWMM. 
The Curve Number has been implemented in hydromt-SFINCS.
See https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsInfiltration.create_cn_with_recovery.html for more information.

This option does support restart functionality. 

**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	sf.infiltration.create_cn_with_recovery(
		lulc="gcn250",
		hsg="hsg_NLCD",
		ksat="ksat_NLCD",
		reclass_table="reclass_NLCD",
		effective=0.50,
		block_size=2000
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsInfiltration.create_cn_with_recovery.html

The Green-Ampt method:
%%%%%

The Green-Ampt method is a hydrological model extensively used to predict soil infiltration rates under ponded conditions, i.e., when water is freely available on the surface. This method considers important parameters such as initial soil moisture content, hydraulic conductivity, and soil capillary suction head. 

The basic form of the Green-Ampt equation is expressed as follows: 

**f(t) = K(1+ delta_theta (sigma + h0) / F(t) )**


In which t is time, K is the saturated hydraulic conductivity, delta_theta is defined as the soil capacity (the difference between the saturated and initial moisture content) and sigma is the soil suction head.

Within SFINCS, the Green-Ampt method is preferably supplied through ``inffile`` with ``inftype = gai``. The separate binary files listed below are kept for backward compatibility only. For a range of typically values see Table 1. For all variables, one needs to specify these values per cell with the same grid based input as the depfile using a binary file:

* ksfile: saturated hydraulic conductivity in mm/hr
* sigmafile: soil moisture deficit in [-]
* psifile: suction head at the wetting front in mm

Using the saturated hydraulic conductivity, recovery variables such as the moisture deficit recovery constant (kr), depth of upper soil recovery zone (Lu) and minimum recovery time before a new rainfall event occurs (hours) are computed similar to SWMM. The Green-Ampt method has not been implemented yet in hydromt-SFINCS. 

This option does support restart functionality. 


The Horton method:
%%%%%

The Horton Method is a conceptual approach used primarily in hydrology to model the rate of infiltration of water into the soil. This method was developed by Robert E. Horton in 1939, and it is foundational in the field of hydrology.

According to the Horton Method, initially, the infiltration capacity is high, but it decreases exponentially over time until it reaches a stable, steady-state value, known as the final infiltration rate. This phenomenon occurs due to the gradual saturation of the soil, and the reduction in infiltration rate continues until it equals the soil's hydraulic conductivity.

The basic form of the Horton equation is expressed as follows: 

**f_t = f_c + (f_0 - f_c) e^{-kt}**

In which f_t is the infiltration rate at time, f_c is the final, constant infiltration rate, f_0 is the initial infiltration rate, k is a decay constant and t is the time since the start of infiltration.

Within SFINCS, the Horton method is preferably supplied through ``inffile`` with ``inftype = hor``. The separate binary files listed below are kept for backward compatibility only. For all variables, one needs to specify these values per cell with the same grid based input as the depfile using a binary file:

* f0file: maximum (Initial) Infiltration Capacity in mm/hr
* fcfile: Minimum (Asymptotic) Infiltration Rate in mm/hr
* kdfile: empirical constant (hr-1) of decay

The recovery of the infiltration rate during dry weather (kr) is calculated as factor of the empirical decay constant. By default, this keyword (horton_kr_kd) is set to 10.0 meaning that the recovery goes 10 times as slow as the decay.

This option also supports restart functionality. 


The bucket model:
%%%%%

**NOTE - Available from SFINCS v2026.02 Hautacam release onwards**

**NOTE - Prototype status: Prototypes are used in pilots and internal projects, they are field-tested but still being iteratively improved. **

The bucket model is a linear-reservoir representation of infiltration and losses. It is configured with:

.. code-block:: text

	inffile = sfincs.infiltration.nc
	inftype = bkt

The ``inffile`` must contain the following variables:

* ``bucket_smax``: maximum bucket storage in mm
* ``bucket_k``: drainage coefficient in 1/hr
* ``bucket_loss``: loss fraction in the range 0-1

The map output contains the current bucket storage per cell (``bucket_volume``, in m) and the his output contains it per observation point (``point_S``).


The run-off coefficient method:
%%%%%

**NOTE - Available from SFINCS v2026.02 Hautacam release onwards**

With the run-off coefficient method, a fixed percentage of the rainfall in a cell runs off, and the remainder infiltrates.
Where the spatially varying constant in time method (``c2d``) removes an absolute infiltration rate in mm/hr, this method removes a relative part of the rainfall:

**qinf = (1 - runoff / 100) * precipitation**

A run-off coefficient of 100 % therefore means that all rainfall runs off (no infiltration), and a value of 0 % means that all rainfall infiltrates.
Values outside the range 0-100 are not accepted.
The method only acts on the rainfall of the current time step, so water that is already in a cell does not infiltrate.

For spatially varying run-off coefficients per cell use ``inffile`` with ``inftype = r2d``, for both regular and quadtree grids:

.. code-block:: text

	inffile = sfincs.infiltration.nc
	inftype = r2d

The ``inffile`` must contain the following variable:

* ``runoff``: run-off coefficient in %

**NOTE - The run-off coefficient method is only available through the NetCDF ``inffile``, there is no separate binary file option**


Storage volume
^^^^^

Storage volume for green infrastructure on the 2D grid, specifies the maximum storage volume of water per grid cell in cubic meters.
Water will be stored in this storage volume before it will contribute to surface runoff.

**NOTE - Only usable in subgrid mode (on either regular or quadtree grid)**

**volfile = sfincs.vol**

.. code-block:: text

	<vol_value x0,y0> <vol_value x1,y0> 

	<vol_value x0,y1> <vol_value x1,y1>

	e.g.
	1.0 1.2
	0.0	0.0
 	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	sf.storage_volume.create(
		storage_locs="storage_locs.geojson",
		volume=1000.0,
		height=None,
		merge=True
	)

	More information:
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsStorageVolume.create.html


Observation points
^^^^^

Observation points with water depth and water level output can be specified.
Per observation point as minimal the x-and y- coordinates are stated, an standard name will then be added per point.
Also, names of a station can be provided with quotes '' (maximum of 256 characters):

**obsfile = sfincs.obs**

.. code-block:: text

	<obs1 x1> <obs1 y1>  <obs1 'name1'>
	
	<obs2 x2> <obs2 y2>  <obs2 'name2'>

	e.g.:
	592727.98 2969420.51 'NOAA_8722548_PGABoulevardBridge,PalmBeach'
	594279.00 2961312.47 'NOAA_8722588_PortofWestPalmBeach'
 	595006.75 2944069.38 'NOAA_8722669_LakeWorthICW'
 	
**Python example using HydroMT-SFINCS**

.. code-block:: python
	
	sf.observation_points.create(
		locations="observation_points.geojson",
		merge=True
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.geometries.SfincsObservationPoints.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

Cross-sections for discharge output
^^^^^

Cross-sections to get the discharge flowing through as output can be specified.
SFINCS will keep track of the discharge in m3/s flowing through the specified cross-section(s).
Per cross-section as minimal a name, the number of points (size data) and the x-and y- coordinates are stated, using the Delft3D 'tekal' format.
You can specify more than 2 points per cross-section.

The output is available as 'crosssection_discharge' in sfincs_his.nc, see the description in "Output description".

**crsfile = sfincs.crs**

.. code-block:: text

	NAME1 
	2 2 %size data
	<x0> <y0> %start of polyline 1
	<xend> <yend> %end of polyline 1
	
	NAME2 
	2 2 %size data
	<x0> <y0> %start of polyline 2
	<xend> <yend>  %end of polyline 1
	
	e.g.
	
	CRS01
	3 2
	0 100
	10 100
	20 100
	CRS02
	2 2
	20 200
	25 200	
	
**Python example using HydroMT-SFINCS**

.. code-block:: python

	sf.cross_sections.create(
		locations="observation_lines.geojson",
		merge=True
	)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.geometries.SfincsCrossSections.create.html

Initial water level
^^^^^

The water level is by default initiated at 0 meters above mean water level, but can be changed.
In the initialisation phase within the model, all cells with an elevation below specified user value are given the specified value of 'zsini', thereby starting without a completely dry bed.
For more flexibility, this can also be prescribed spatially varying which can be relevant for coastal, riverine and tsunami cases.
This 'inifile' is now only supported using a **binary** file.

**NOTE - In pre-release versions of SFINCS this was an ascii type file**

Alternatively, you can specify initial conditions using a restart file, see below:

**zsini**

.. code-block:: text

	zsini = 1.0
	
**inifile = sfincs.ini**

.. code-block:: text

	<zsini_value x0,y0> <zsini_value x1,y0> 

	<zsini_value x0,y1> <zsini_value x1,y1>

	e.g.
	1.0 	1.2
	0.0	0.0

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# Spatially uniform: set the keyword
	sf.config.set("zsini", 1.0)

	# Spatially varying: from a raster with initial water levels
	sf.initial_conditions.create(zsini="ini_raster.tif")

	# Or with a constant value within a polygon
	sf.initial_conditions.create_from_polygon(zsini="lake.geojson", zsini_value=2.5)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.grid.SfincsInitialConditions.create.html

Restart file
^^^^^

In order to run SFINCS without spinup of water levels in a subsequent simulation, the waterlevels at the final time step of the former can be saved as binary-file using either the specification of a specific time you want to have the restartfile for (trstout = XXX seconds after 'tref'), or at a certain time internal (dtrstout = XXX seconds).
This restart file can then be specified as 'rstfile' in a subsequent SFINCS run, in order to start the simulation with the final water levels of the prior simulation.
This currently entails 'type 1', meaning both the water level, fluxes and mean velocities (1: zs, qx, qy, umean and vmean).

The restart file can also be written in netCDF format, with 'restart_file_format = net' (default 'bin', the binary file).
The netCDF file is named sfincs_restart.yyyymmdd.HHMMSS.nc and holds the state of the model, so that a run started from it continues exactly as the run that wrote it (see the exceptions below):

* cell values (dimension mesh2d_nFaces, the cells of the quadtree or index file, as in other netCDF input files): water level zs (double precision), the water volume z_volume (subgrid), the remaining storage volume storage_volume (volfile), the arrays of the wiggle suppression, the filtered water level zsm (wave maker and SnapWave), the cumulative rainfall and infiltration cumprcp and cuminf (with rainfall; the state of cna) and the state of the infiltration (infiltration rate qinfmap; cnb: scs_Se, scs_P1, scs_F1, scs_S1, scs_rain and rain_T1; gai: GA_sigma, GA_F and rain_T1; hor: rain_T1; bkt: bucket_volume);
* values on the uv points (dimension nuv): flux q, velocity uv, wet flag kfuv and, at the boundary uv points, the mean velocity uvmean;
* the cumulative injection of each urban drainage zone (urb_zone_cumulative_injection, dimension nr_urban_drainage_zones) and the cumulative urban drainage volume of each cell (urban_drainage_cumulative_volume, on mesh2d_nFaces, for the map output);
* for wave makers, the filtered mean flux and its trend at the wave maker points (wavemaker_uvmean, wavemaker_uvtrend, dimension nr_wavemaker_points) and, with a spectral signal, the phases of the wave components (wavemaker_phi_ig and wavemaker_phi_inc, dimensions nr_wavemaker_frequencies_ig and nr_wavemaker_frequencies_inc);
* for the structures of the drn and dkb files (dimension nr_src_structures), the open fraction of gates (src_struc_fraction_open), the width and crest level of dike breaches (src_struc_breach_width, src_struc_breach_level) and the discharge of the previous time step (src_struc_q_now);
* the time of the file, the model time and time step at which it was written and, with spatially varying meteo, the start of the meteo update interval at that time step (global attributes);
* the identity of the grid: origin, cell size, rotation and size (global attributes), the grid indices and refinement level of each active cell (cell_n, cell_m, cell_level) and the two cells of each uv point (uv_cell_1, uv_cell_2).

Not stored are the wave fields of SnapWave and the non-hydrostatic pressure and vertical velocities.
The spin-up (tspinup) is not part of the restart: do not write restart files within the spin-up period, and set tspinup = 0 in the restarted simulation.
The maximum values of the map output (zsmax, vmax and others) cover only the restarted simulation.
SnapWave computes the wave fields again at the start of the restarted simulation, with its update interval dtwave counted from tstart; the continuation is exact when the restart time is a wave update time of the run that wrote the file.

SFINCS writes a restart file at the first time step at or after the requested time. When the next simulation starts at the time of the restart file (tstart), it continues from the model time and time step of that time step.
A 'rstfile' that ends with '.nc' is read as netCDF, any other file as binary. The netCDF file must belong to the same grid and mask; SFINCS compares the grid identity above with that of the model and stops when they differ or when the file does not hold it.
A state that the simulation uses but the file does not hold starts from its default value, with a warning.

.. code-block:: text	

	> in the first SFINCS simulation specify:

	dtrstout 	= 86400 (restart output every 1 day)

	or:

	trstout     = 172800 (restart output 2 days after 'tref')

	and optionally:

	restart_file_format = net (netCDF restart file instead of binary)

	> in the second SFINCS simulation specify:

	rstfile 	= ./simulation_01/sfincs.rst

	or for a netCDF restart file:

	rstfile 	= ./simulation_01/sfincs_restart.20100102.000000.nc

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# First simulation: write a restart file 2 days after 'tref'
	sf.config.set("trstout", 172800)

	# Second simulation: start from that restart file
	sf.config.set("rstfile", "../simulation_01/sfincs.rst")

Bed level change during a simulation
^^^^^

The bed level can be changed while SFINCS is running, for instance to move a landslide over the bed or to apply the sea floor deformation of an earthquake over time.
This is only possible when SFINCS is run from another program through its BMI (see e.g. the Python package 'xmipy'), added from SFINCS v2.5.1 onwards.
It works on regular, subgrid and quadtree grids.

.. figure:: ./figures_prs/pr475_bed_level_change.png
   :width: 800px
   :align: center

   The calling program changes the bed, SFINCS lifts the water surface with it (smoothed over about one water depth, with the same volume), and the wave spreads in the following time steps.

The calling program does the following:

.. code-block:: text

	1) once, after 'initialize':    set_logical("dzbext", 1)         switches the option on
	                                get_value_ptr("dzbext")          array with one value per cell [m]

	2) every time the bed changes:  write the change in bed level since the previous call into 'dzbext'
	                                (positive = bed goes up), then call update_bed_level()

	3) continue with 'update' for the next time step

In 'update_bed_level' SFINCS moves the bed (the subgrid tables in subgrid mode) and lifts the water surface in the wet cells with it, so that the water volume is conserved.
The calling program should therefore not change the water level itself. Dry cells follow the bed.
Where the bed is given as a target level, compute the change against the bed level in SFINCS ('zb', or 'subgrid_z_zmin' in subgrid mode), which is stored in single precision.

A change in bed level that is narrow compared with the water depth does not appear one-to-one at the water surface.
SFINCS therefore smooths the lift of the water surface over a distance of 'movingbed_filter' times the water depth (default 0.8), while keeping its volume.
With 'movingbed_filter = 0' the water surface follows the bed change exactly.

With 'store_dynamic_bed_level = 1' the bed level 'zb' is written to the map file at every map output time.

The waves that a landslide generates are short compared with the water depth; for those, combine the bed level change with the non-hydrostatic option (see 'User manual - Non-hydrostatic').

**NOTE - 'update_bed_level' replaces the BMI function 'update_zbuv' of earlier versions**

**NOTE - A restart file does not contain the changed bed level, so restarting a simulation in which the bed has moved is not supported**

Model settings
-----

.. figure:: ./figures/SFINCS_documentation_modelsettings.png
   :width: 800px
   :align: center
   
Time management
^^^^^

The required model runtime can be specified by setting a reference date (tref), start date (tstart) and stop date (tstop). 
The format is 'yyyymmdd HHMMSS', see below:

.. code-block:: text

	tref 			= yyyymmdd HHMMSS
	tstart 			= yyyymmdd HHMMSS
	tstop 			= yyyymmdd HHMMSS
	
	e.g.
	tref            = 20180101 000000
	tstart          = 20180101 000000
	tstop           = 20180102 000000

If 'tref' is not specified, it is set to 'tstart'. All times in the input and output files are in seconds since 'tref'.

Also the output date interval can be controlled.
For the map output there is data output every 'dtmapout' seconds (the old keyword 'dtout' is still accepted), for optional observation points this is 'dthisout' seconds.
It also possible to get the maximum output data over a specific interval (e.g. every day), specify using 'dtmaxout' in seconds.
When using a spiderweb-file for the wind input, the values are updated every 'dtwnd' seconds.

.. code-block:: text

	dtmapout 	= 3600
	dtmaxout 	= 86400
	dthisout 	= 600
	dtwnd 		= 1800

**Python example using HydroMT-SFINCS**

.. code-block:: python

	from datetime import datetime

	sf.config.update(
		{
			"tref": datetime(2018, 1, 1),
			"tstart": datetime(2018, 1, 1),
			"tstop": datetime(2018, 1, 2),
			"dtmapout": 3600,
			"dtmaxout": 86400,
			"dthisout": 600,
		}
	)

Timestep analysis
^^^^^

When ``timestep_analysis = 1`` is set in ``sfincs.inp``, SFINCS tracks which grid cells
are constraining the global adaptive timestep during the simulation. At the end of the
simulation, two diagnostic variables are written to ``sfincs_map.nc``:

	average_required_timestep
	  :description:		The time-averaged CFL-limited timestep at each cell (scaled by the Courant factor ``alpha``), taking the minimum across surrounding U/V flux points. Cells that were never wet during the simulation are assigned a value of -1.
	  :units:		s

	percentage_limiting_timestep
	  :description:		The percentage of total simulation timesteps during which a cell's required timestep was the global minimum (i.e., it was the bottleneck). High values indicate cells that frequently limit the overall model performance.
	  :units:		%

Additionally, a summary is written to the log file identifying the single most limiting
U/V point, its coordinates, and how often it was the bottleneck.

Input format
^^^^^

The depth/mask/index-files of a regular grid can be binary or ASCII files (a quadtree grid is always a netcdf file).
For the former specify 'inputformat = bin' (default), for the latter specify 'inputformat = asc'.

.. code-block:: text

	inputformat = bin

Output format
^^^^^

The main map output can be netcdf, binary or ASCII files. 
For the former specify 'outputformat = net' (default), for the others specify 'outputformat = bin' or 'outputformat = asc'.

.. code-block:: text

	outputformat = net

Output files
^^^^^

In case of netcdf output the map output will be named 'sfincs_map.nc', in case observation points are provided also a second file will be created with observation point output named 'sfincs_his.nc'.

For more information about the variables saved to the netcdf output files, see the 'Output description' section.

Numerical parameters
^^^^^

For more options, see the tab 'Input parameters'.

**huthresh**

'huthresh' is the flow depth limiter in SFINCS, controlling what minimal water depth should be exceeded to call a cell wet, and start calculating fluxes.
The default is 0.05 meters, but for new models the preferred value is 0.01 meters (as written by HydroMT-SFINCS).
It is recommended to use values within the range [0.001 <> 0.1].

**alpha**

'alpha' is the additional time step limiter besides the courant criteria.
By default this is set to 0.5, in case model simulations become instable for some reason this value can be reduced.
It is recommended to use values within the range [0.1 <> 0.75].

**theta**

'theta' sets the implicitness of the numerical scheme of SFINCS.
The default value is 1.0 which is recommended for the regular version of SFINCS, however if more smoothing in you model result is needed because it might become unstable for some reason, you could set this to theta=0.9.

**advection**

'advection' sets whether to turn on or off the advection term used in the momentum equation, varying between the default of turned on (advection = 1, default), or off (advection = 0).
Recommended is to turn the advection term always on.

'advection_scheme' selects the advection scheme option. It is possible to select the new (2024.01 release) advection scheme using 'advection_scheme = upw1' = default, or the original implementation from Leijnse et al. (2021) can be selected as 'advection_scheme = original' for backwards compatibility.  NOTE - from SFINCS 2024.01 release onwards.

'advlim' sets the possibility to limit the advection term in the momentum equation for increased stability, default is set to 1 (2025.01 release onwards).

.. code-block:: text

	huthresh 	= 0.01
	alpha 		= 0.5
	theta 		= 1.0
	advection 	= 1

**friction2d**

'friction2d' sets whether to include the 2D component for determining the friction term or not (default = true). Original implementation from Leijnse et al. (2021) can be selected as 'friction2d = false' for backwards compatibility. NOTE - from SFINCS 2024.01 release onwards.

**viscosity**

'viscosity' turns on the viscosity term in the momentum equation (viscosity = 1).
It is off by default for backwards compatibility, but turning it on is preferred for new models (as written by HydroMT-SFINCS).
The recommended value of 'nuvisc', the viscosity coefficient 'per meter of grid cell length' to add to your model is 0.01.
This coefficient is multiplied internally with the grid cell size (per quadtree level in quadtree mesh mode).
For ease, this is displayed when running the model:	'Viscosity - nuvisc=   [0.1000000 - 0.5000000]'. 
Increasing the value of 'nuvisc' increases the viscosity term and effectively internal smoothing of the flow.
	
**NOTE - It is recommended to EITHER have smoothing using viscosity=1 OR through numerical smoothing with theta<1.0 BUT NOT BOTH**

.. code-block:: text

	viscosity 	= 1
	nuvisc 		= 0.01

	nuviscdim 	= Deprecated after Cauberg release of SFINCS.
	
**Drag Coefficients:**

The wind drag coefficients are varying with wind speed and implemented as in Delft3D. 
The default values are based on Vatvani et al. (2012). 
There is specified for how many points 'cdnrb' a velocity 'cdwnd' and a drag coefficient 'cdval' is specified.
If 'cdnrb' is not specified, the following default values are used:

.. code-block:: text

	cdnrb 		= 3

	cdwnd 		= 0 28 50

	cdval 		= 0.0010 0.0025 0.0015
	

