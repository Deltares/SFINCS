User manual - Forcing
=======

Overview
----------------------

The input for SFINCS is supplied using various text and binary files, which are linked through the main input file: sfincs.inp.
Within this section of the user manual all different types of forcing settings and files are discussed.
The figure below gives an overview of all different types of input files and whether they are required or not.
Below an example is given of this file, which uses a keyword/value layout. 
For more information regarding specific parameters see the pages 'Input parameters' or 'Output parameters'.

**NOTE - In the manual below, blocks named 'Python example using HydroMT-SFINCS' are included, referring to easy setup functions of the HydroMT-SFINCS Python toolbox: https://deltares.github.io/hydromt_sfincs/latest/**

.. figure:: ./figures/SFINCS_documentation_forcing.png
   :width: 800px
   :align: center

   Overview of input file of SFINCS with indication whether they are required or not

Forcing
^^^^^^^^^
SFINCS has different functionalities regarding different relevant physical processes for compound flooding and what type of model is required. 
At first nearshore/offshore water levels can be specified at the different locations along the coast to include tides and storm surge levels. 
Inland drivers of flooding like precipitation and wind can be specified in a number of ways.  
This varies from simple spatially uniform time-series to spatially varying spiderwebs or grid input types.  
Furthermore, simple implementations for discharges are included.

Discussed in this user manual are the water-level boundaries, discharge points, wind, pressure, rain and waves.

Water levels
----------------------

To specify water-level time-series to the boundary cells (msk=2), first the input locations have to be specified in 'sfincs.bnd'.
For every boundary point there is interpolated with a weighted average between the two closest input locations.

.. figure:: ./figures/SFINCS_boundary_input_grid.PNG
   :width: 400px
   :align: center

   Example of the weighted interpolation of boundary input locations to the msk=2 boundary cells.

Water level points
^^^^^^^^^

**bndfile = sfincs.bnd**

.. code-block:: text

	<bnd1 x1> <bnd1 y1>  
	
	<bnd2 x2> <bnd2 y2>  

	e.g.
	400000 	1200000
	480000 	1250000
	
Water level time-series
^^^^^^^^^

Then in the file 'sfincs.bzs' the water level time-series are specified per input location.
Times are specified in seconds with respect to SFINCS' internal reference time 'tref', as specified in sfincs.inp.

**NOTE - The time and length of values you prescribe per boundary input location should be all the same in the bzsfile**

**bzsfile = sfincs.bzs**

.. code-block:: text

	<time 1> <zs1 bnd1> <zs1 bnd2>

	<time 2> <zs2 bnd1> <zs2 bnd2>
	
	e.g.
	0 	0.50	0.75
	3600 	0.60	0.80
	7200 	0.45	0.85
	
**Python example using HydroMT-SFINCS**

.. code-block:: python

	NOTE - The python function both creates the bnd and bzs file, so you don't need to create them separately.
	
	# From a geodataset with water level time series at stations (e.g. a global tide and surge model),
	# using the stations within 5 km of the water level boundary cells (msk=2)
	sf.water_level.create(geodataset="gtsmv3_eu_era5", buffer=5000)

	# Or from a csv file with a time series per location (columns), with the locations in a geojson file
	# with an 'index' column matching the column names of the csv file
	sf.water_level.create(timeseries="waterlevels.csv", locations="waterlevel_locations.geojson")

	# Or place boundary points every 5 km along the msk=2 cells and prescribe a synthetic tide
	sf.water_level.create_boundary_points_from_mask(bnd_dist=5000)
	sf.water_level.create_timeseries(shape="sine", offset=0.0, amplitude=1.0, period=44712, timestep=600)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsWaterLevel.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html
	
Waves
----------------------

When forcing waves, besides providing a bzsfile with slowly varying water level time-series, also the same type of file with the quickly varying water level component due to waves can be prescribed as bzifile.
This can contain infragravity and/or short waves.
Do note that the forced signal should be the incoming wave component only, not including the reflecting one, since this is computed by SFINCS internally as well.
The signal should be around 0.

The incoming-wave signal can be supplied by either input route: as an ascii bzifile next to the bndfile/bzsfile, or as the optional variable 'zi' in the netcdf 'netbndbzsbzifile' (see below). Whichever route is used, SFINCS applies the signal when it is present; a bzifile keyword next to a netbndbzsbzifile has no effect.
The keyword 'bziwaves' (default 1) switches the incoming-wave signal off for both routes (bziwaves = 0), in which case only the bzs/zs water levels are applied. The log states whether an incoming-wave signal is used and from which file.

When an incoming-wave signal is applied, the water level boundary is a clean weakly-reflective (Riemann) condition: the running-mean boundary flux 'uvmean' with filter time scale 'btfilter' is not used (it would otherwise act as an integrator that doubles the incoming wave). 'btfilter' therefore only acts when no incoming-wave signal is present.

**NOTE - Specified time should be the same in both the bzs and bzi files - generally on a high frequency of seconds**

**NOTE - There is not a specific Python function yet, but one could call the water_level.create function twice with saving the files in between and changing their names**

**bzifile = sfincs.bzi**

.. code-block:: text

	<time 1> <zi1 bnd1> <zi1 bnd2>

	<time 2> <zi2 bnd1> <zi2 bnd2>
	
	e.g.
	0 	0.05	0.07
	2 	-0.02	-0.04
	4 	0.10	0.03
	
Netcdf format input
^^^^^^^^^

As alternative, the bnd/bzs/bzi data can also be specified using a single Netcdf file with FEWS input type format 'netbndbzsbzifile'.
SFINCS assumes that the input variables 'x', 'y', 'time', 'zs' (needed, for bzsfile equivalent), 'zi' (optional, for bzifile equivalent) and 'stations' are available in the netcdf file, including a reference time as UNIT in variable 'time' of the Fews time format: "minutes since 1970-01-01 00:00:00.0 +0000"
If 'zi' is present it is applied as the incoming-wave signal (no bzifile keyword needed, see above); it can be switched off with bziwaves = 0.

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# After creating the water level forcing (see above), write it as one netcdf file.
	# This writes sfincs_netbndbzsbzifile.nc and sets 'netbndbzsbzifile' in sfincs.inp (instead of bndfile/bzsfile).
	sf.water_level.write(format="netcdf")
	
Discharges
---------

A simple implementation of discharge points is added to SFINCS, specify values in m^3/s. 
First specify the locations in 'sfincs.src' and then the discharge time-series in 'sfincs.dis'.
Alternatively, you can provide this as netcdf file in the Delft-FEWS format.

.. figure:: ./figures/SFINCS_discharge_input_grid.png
   :width: 400px
   :align: center
   
   Example of how discharge input points from 2 different sources are snapped to the grid of SFINCS.

Discharge points
^^^^^^^^^   

**srcfile = sfincs.src**


.. code-block:: text

	<src1 x1> <src1 y1>  
	
	<src2 x2> <src2 y2>  

	e.g.
	300000 	1500000
	380000 	1650000

Optionally, a name per discharge point can be added between double quotes (max. 128 characters), as in the obsfile.
** The name may contain spaces - only for releases after v2.5.0 Hautacam (Hautacam has a bug that does not allow spaces in quoted names).**

If no quoted name is given, SFINCS generates the names 'discharge_0001', 'discharge_0002', etc.
A name without quotes is not read, and any further columns after x and y are ignored.

.. code-block:: text

	<src1 x1> <src1 y1> <'src1 name'>

	e.g.
	300000 	1500000	"Rhine"
	380000 	1650000	"Meuse Borgharen"

Discharge time-series
^^^^^^^^^

Then in the file 'sfincs.dis' the discharge time-series are specified per input location.
Times are specified in seconds with respect to SFINCS' internal reference time 'tref', as specified in sfincs.inp.

**disfile = sfincs.dis**

.. code-block:: text
	
	<time 1> <dis1 src1> <dis1 src2>

	<time 2> <dis2 src1> <dis2 src2>

	e.g.
	0 	100	1000
	3600 	300	1100
	7200 	0	1300
	
**Python example using HydroMT-SFINCS**

.. code-block:: python

	NOTE - The python function both creates the src and dis file, so you don't need to create them separately.
	
	# Find the locations where rivers enter the model domain from hydrography data (flow directions and upstream area),
	# for all rivers with an upstream area of at least 10 km2. This sets the src points with a discharge of 0.
	sf.rivers.create_river_inflow(hydrography="merit_hydro", river_upa=10.0)

	# Add discharge time series to these points from a geodataset with discharge at stations
	sf.discharge_points.create(geodataset="discharge_stations.nc", buffer=1000)

	# Or from a csv file with a time series per location (columns), with the locations in a geojson file
	sf.discharge_points.create(timeseries="discharges.csv", locations="discharge_locations.geojson")

	# Or add a single point by hand, with a synthetic flood wave
	sf.discharge_points.add_point(x=321483.2, y=5047503.0, value=1000.0, name="Piave_inflow")
	sf.discharge_points.create_timeseries(
		index=[0], shape="gaussian", offset=0, peak=5, tpeak=86400, duration=2 * 86400, timestep=3600
	)

	OR by subtracting results from a 2D hydrological model output like wflow (https://www.deltares.nl/en/software-and-data/products/wflow-catchment-hydrology):

	NOTE - setup_discharge_forcing_from_grid is not yet available in HydroMT-SFINCS v2.

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsDischargePoints.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html
	
Netcdf format input
^^^^^^^^^

As alternative, the src/dis data can also be specified using a single Netcdf file with FEWS input type format 'netsrcdisfile'.
SFINCS assumes that the input variables 'x', 'y', 'time', 'discharge' and 'stations' are available in the netcdf file, including a reference time as UNIT in variable 'time' of the Fews time format: "minutes since 1970-01-01 00:00:00.0 +0000"
Names are not read from the netcdf file, so the discharge points are named 'discharge_0001', 'discharge_0002', etc. in the output.

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# After creating the discharge forcing (see above), write it as one netcdf file.
	# This writes sfincs_netsrcdisfile.nc and sets 'netsrcdisfile' in sfincs.inp (instead of srcfile/disfile).
	sf.discharge_points.write(format="netcdf")

Discharge output
^^^^^^^^^

With 'store_river_discharge = 1' in sfincs.inp, the discharge per point ('river_discharge', m3/s) and the point names ('river_name') are written to 'sfincs_his.nc' at every 'dthisout' interval.
This works for both the src/dis input and the 'netsrcdisfile' input.
River discharges, drainage structures and urban drainage zones all add their discharge to the same source term in each grid cell, so the map output cannot show how much each of them contributed.
This output gives the river contribution per discharge point, next to 'drainage_discharge' (always written when drainage structures are present) and 'urban_drainage_discharge' (with 'store_urban_drainage_discharge = 1').
Because a model can have many discharge points, this output is off by default.
Note that this is the prescribed discharge, linearly interpolated to the model time (instantaneous value), and not a computed inflow.
A point that falls outside the active model domain is still reported, even though its discharge does not enter the model.
	
Meteo
---------

There are a few different options to specify wind and rain input: 

1) Use a spatially varying input in a polar coordinate system ('spiderweb'; as in Delft3D/Delft3D FM) for forcing tropical cyclones for wind and pressure input only, or also for rainfal. 

2) Use a spatially varying grid input (as in Delft3D) for u- and v- wind velocities and/or the rain and/or pressure input.

3) Use a spatially varying grid input using a netcdf file based on a FEWS input type format for wind, rain, and/or atmospheric pressure input.

4) Use a spatially uniform input for wind and rain, which is faster but also more simplified.

5) Make a combination, for instance use a spiderweb for the wind input and a spatially uniform rain-input. When combining, test whether the forcing is as wanted since not all combinations of the above options might be possible and/or changing depending on specific code version.

**NOTE - amprblock - keyword controlling whether the input precipitation rate is kept constant for the duration of the input time interval (block interpolation, amprblock = 1, default), or whether it is interpolated linearly in time (amprblock = 0).**

**NOTE - You can know how much rainfall / wind is added to the model in the output by specifying 'storecumprcp=1' and/or 'storemeteo=1', see the description in "Input parameters".**

.. figure:: ./figures/SFINCS_documentation_forcing_meteo.png
   :width: 300px
   :align: center

   Overview of possible meteo input file options and names

Spatially varying spiderweb
^^^^^^^^^

The option of forcing spiderweb files is only relevant for tropical cyclones, as these time and spatially varying wind fields are constructed and written in a polar coordinate system.
For generation of these spiderweb files use Deltares' Wind Enhancement Scheme tool (WES, see https://content.oss.deltares.nl/delft3d/manuals/Delft3D-WES_User_Manual.pdf, OET Matlab equivalent, the Coastal Hazards Toolkit or other methods).
There are two options for spatially varying spiderweb. There is the 'traditional' ASCII format and the netcdf option. Both options support the possibility to include rainfall too.
By default, it is assumed that the coordinates in the spiderweb files are in x&y (meters), in the same coordinate system as the SFINCS grid.
In case only a version with lat&lon coordinates (degrees) is available, this can be converted within SFINCS itself by specifying 'utmzone=16N' (northern hemisphere) of 'utmzone=36S' (southern hemisphere) in sfincs.inp.

**Spiderweb-input-ascii:**

.. code-block:: text

	spwfile = tropical_cyclone.spw

**Spiderweb-input-netcdf:**

.. code-block:: text

	netspwfile = tropical_cyclone.nc



Spatially varying gridded
^^^^^^^^^

Spatially varying meteo input on constant grid can be forced using the native Delft3D type meteo input files, using the same file conventions.
For wind this is wind in x-&y-direction (amu, amv), precipitation (ampr) and atmospheric pressure (amp).
The grid has a constant resolution dx&dy, which can be in the native (usually coarser than your SFINCS grid) resolution of the meteo data.
Within SFINCS this is interpolated onto the actual SFINCS grid.

**Wind:**

.. code-block:: text

	**amufile = sfincs.amu**

	within amufile:

	quantity1        = x_wind
	unit1            = m s-1
	
	**amvfile = sfincs.amv**

	within amvfile:

	quantity1        = y_wind
	unit1            = m s-1
	
**Rain:**

.. code-block:: text

	**amprfile = sfincs.ampr**
	
	within amprfile:
	
	quantity1        = precipitation
	unit1            = mm/hr
	
**Atmospheric pressure:**

.. code-block:: text

	**ampfile = sfincs.amp**

	within ampfile:
	
	quantity1        = air_pressure
	unit1            = Pa		

**Delft3D-meteo ascii type input:**

These files have this general header of **13 lines** which SFINCS expects (**Check this after creating your input files!**), after which the TIME and data blocks are given per time frame. 
Only use 1 quantity per file:

.. code-block:: text

	FileVersion      = 1.03
	filetype         = meteo_on_equidistant_grid
	n_cols           = 2
	n_rows           = 4
	grid_unit        = m
	x_llcorner       = 417328
	y_llcorner       = 3495537
	dx               = 5000
	dy               = 5000
	n_quantity       = 1
	quantity1        = x_wind
	unit1            = m s-1
	NODATA_value     = -999
	TIME = 90831.0 hours since 1970-01-01 00:00:00 +00:00  # 1980-05-12 15:00:00
 	0 0 0 0 
	0 0 0 0
	TIME = 90831.0 hours since 1970-01-01 00:00:00 +00:00  # 1980-05-12 15:00:00
 	0 0 0 0 
	0 0 0 0		
	
Spatially varying gridded netcdf
^^^^^^^^^

The same spatially varying gridded input as using Delft3d' ascii input files can be specified using FEWS compatible Netcdf input files.
Here for the wind the amu&amv files are combined into 1 Netcdf file (netamuamvfile), the precipitation is in a separate input file (netamprfile) as well as the atmospheric pressure (netampfile).

Making this format netcdf file can be easily done using HydroMT-SFINCS functions.
See those files for more information.

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# Wind (u and v components) from a gridded dataset, e.g. ERA5 hourly from the data catalog.
	# dst_res=None keeps the native resolution of the data; SFINCS interpolates it to the model grid.
	sf.wind.create(wind="era5_hourly", dst_res=None)

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsWind.create.html

**Python example using HydroMT-SFINCS**

.. code-block:: python

	sf.precipitation.create(precip="era5_hourly", dst_res=None, aggregate=False)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsPrecipitation.create.html
	https://deltares.github.io/hydromt_sfincs/latest/_examples/1_build_from_script.html

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# fill_value is used where the dataset has no data [Pa]
	sf.pressure.create(press="era5_hourly", dst_res=None, fill_value=101325)
	
	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsPressure.create.html

Spatially uniform
^^^^^^^^^

**Spatially uniform wind:**

'vmag' is the wind speed in m/s, 'vdir' is the wind direction in nautical from where the wind is coming. 
Times are specified in seconds with respect to SFINCS' internal reference time 'tref', as specified in sfincs.inp.


**wndfile = sfincs.wnd**

.. code-block:: text

	<time 1> <vmag1> <vdir1>

	<time 2> <vmag2> <vdir2>

	e.g.
	0 	5	120
	3600 	15	180
	7200 	10	165

**Python example using HydroMT-SFINCS**

.. code-block:: python

	# Constant wind of 10 m/s from the south-west
	sf.wind.create_uniform(magnitude=10.0, direction=225.0)

	# Or from a csv file with time in the first column, magnitude in the second and direction in the third
	sf.wind.create_uniform(timeseries="wind.csv")

	More information: 
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsWind.create_uniform.html

**Spatially uniform rain:**

Rain input in mm/hr, times are specified in seconds with respect to SFINCS' internal reference time 'tref', as specified in sfincs.inp.

**precipfile = sfincs.prcp**

.. code-block:: text

	<time 1> <prcp0>

	<time 2> <prcp1>

	e.g.
	0 	0
	3600 	15
	7200 	10
	
**Python example using HydroMT-SFINCS**

.. code-block:: python

	# Constant rain of 10 mm/hr
	sf.precipitation.create_uniform(magnitude=10.0)

	# Or from a csv file with time in the first column and precipitation [mm/hr] in the second
	sf.precipitation.create_uniform(timeseries="precipitation.csv")

	OR by aggregating 2D field data into 1 spatially uniform time series (mean over the model domain):

	sf.precipitation.create(precip="era5_hourly", aggregate=True)

	More information:
	https://deltares.github.io/hydromt_sfincs/latest/_generated/hydromt_sfincs.components.forcing.SfincsPrecipitation.create_uniform.html
