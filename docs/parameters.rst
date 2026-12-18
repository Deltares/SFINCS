Input parameters
=====

Different parameters for model input and output of SFINCS can be changed in **sfincs.inp**, see below.

For every keyword, ':default:' is the value SFINCS uses when the keyword is not present in sfincs.inp.
Where the recommended value for new models differs from this default, it is listed as ':preferred:'. HydroMT-SFINCS writes these preferred values to sfincs.inp when building a new model.
The defaults themselves are kept unchanged for backwards compatibility with existing models.
    
Parameters for model input
-----

	mmax
	  :description:		Number of grid cells in x-direction
	  :units:		-
	  :default:		0
	  :min:			1
	  :max:			Inf (recommended is to limit the total number of active cells to max 3 million)
	nmax
	  :description:		Number of grid cells in y-direction
	  :units:		-
	  :default:		0
	  :min:			1
	  :max:			Inf (recommended is to limit the total number of active cells to max 3 million)	  
	dx
	  :description:		Grid size in x-direction
	  :units:		m
	  :default:		0
	  :min:			1.0e-3
	  :max:			Inf (recommended is a maximum grid size of 1000 meters)
	dy
	  :description:		Grid size in y-direction
	  :units:		m
	  :default:		0
	  :min:			1.0e-3
	  :max:			Inf (recommended is a maximum grid size of 1000 meters)	  
	x0
	  :description:		X-coordinate of first grid cell corner (1,1), thus not center of grid cell, in projected UTM zone.
	  :units:		m in projected UTM zone
	  :default:		0
	  :min:			0
	  :max:			Inf 
	y0
	  :description:		Y-coordinate of first grid cell corner (1,1), thus not center of grid cell, in projected UTM zone.
	  :units:		m in projected UTM zone
	  :default:		0
	  :min:			0
	  :max:			Inf 	  
	rotation
	  :description:		Rotation of the grid in degrees from the x-axis (east) in anti-clockwise direction
	  :units:		degrees
	  :default:		0
	  :min:			0
	  :max:			359.999 	  
	advection
	  :description:		Setting for advection. Releases after Cauberg: 0 for no advection scheme (SFINCS-LIE), 1 for advection scheme on (default, SFINCS-SSWE). This replaces the old obsolete differentation between 1D part of advection (advection=1) and 2D part (advection=2).
	  :units:		-
	  :default:		1
	  :min:			0
	  :max:			1
	advection_scheme	
	  :description:		Advection scheme selection, new scheme is 'upw1', default. Original implementation from Leijnse et al. (2021) can be selected as 'advection_scheme = original' for backwards compatibility. NOTE - from SFINCS 2024.01 release onwards.
	  :units:		-	
	  :default:		upw1	
	  :min:			upw1	
	  :max:			original	  
	advlim
	  :description:		Limit advection term (when advection > 0) such that horizontal acceleration due to advection does not exceed advlim (default 1.0 m/s2, so limiter turned on by default). A high value like 9999.9 switches the limiter off.
	  :units:		m/s2
	  :default:		1.0 - updated from SFINCS v2.2.0 onwards
	  :min:			0
	  :max:			9999  
	alpha	
	  :description:		Numerical time step reduction for CFL-condition. Decrease for additional numerical stability, minimum value is 0.1 and maximum is 0.75.
	  :units:		-	
	  :default:		0.5		
	  :min:			0.1 (recommended)	
	  :max:			0.75 (recommended)		
	friction2d	
	  :description:		Option to select to include 2D component for determining friction term as well: friction2d - true, default. Original implementation from Leijnse et al. (2021) can be selected as 'friction2d = false' for backwards compatibility. NOTE - from SFINCS 2024.01 release onwards.
	  :units:		-	
	  :default:		true		
	  :min:			false	
	  :max:			true	
	huthresh	
	  :description:		Minimum flow depth limiter.
	  :units:		m
	  :default:		0.05
	  :preferred:		0.01
	  :min:			0.001 (recommended)
	  :max:			0.1 (recommended)	  
	theta
	  :description:		Numerical smoothing factor in momentum equation. Default of 1.0 means no smoothing.
	  :units:		-
	  :default:		1.0
	  :min:			0.8
	  :max:			1.0
	hmin_cfl - added from SFINCS v2.2.0 onwards	
	  :description:		Minimum water depth to determine maximum timestep using CFL-conditions. Possibility to lower the maximum timestep for increased stability by putting a larger values than the default of 0.1 m (as was default before became user option).
	  :units:		m	
	  :default:		0.1		
	  :min:			0.0001	
	  :max:			9999.9	  	  
	baro
	  :description:		Turns on the atmospheric pressure term in the momentum equation (baro = 1, default). If set to 0, all pressure input from either ampfile, netampfile, spwfile or netspwfile is ignored.
	  :units:		-
	  :default:		1
	  :min:			0
	  :max:			1
	viscosity
	  :description:		Turns on the viscosity term in the momentum equation (viscosity = 1), advised to combine with theta = 1.0.
	  :units:		-
	  :default:		0
	  :preferred:		1
	  :min:			0
	  :max:			1
	nuviscdim
	  :description:		Deprecated after Cauberg release of SFINCS.
	  :units:		-  
	nuvisc
	  :description:		Viscosity coefficient 'per meter of grid cell length', used if 'viscosity=1' and multiplied internally with the grid cell size (per quadtree level in quadtree mesh mode).
	  :units:		-
	  :default:		0.01
	  :min:			0.0
	  :max:			Inf
	nuviscfac
	  :description:		Multiplication factor on the viscosity coefficient 'nuvisc' at velocity points on a quadtree refinement level transition, where extra viscosity prevents instabilities. Only used if 'viscosity=1'.
	  :units:		-
	  :default:		100.0
	  :min:			0.0
	  :max:			Inf
	coriolis
	  :description: Turns on the Coriolis term in the momentum equation, by default turned on (coriolis = True). For projected coordinate system, if latitude is not provided (default, latitude = 0.0), coriolis is still turned off.
	  :units:		logical
	  :default:		True
	  :min:			False
	  :max:			True
	zsini
	  :description:		Initial water level in entire domain - where above bed level.
	  :units:		m above reference level
	  :default:		0
	  :min:			-Inf
	  :max:			Inf
	qinf
	  :description:		Infiltration rate, spatially uniform and constant in time. Specify in +mm/hr.
	  :units:		mm/hr
	  :default:		0
	  :min:			0
	  :max:			100  
	qinf_zmin
	  :description:		Minimum elevation level above for what cells the spatially uniform, constant in time infiltration rate 'qinf' is added.
	  :units:		m above reference level
	  :default:		0
	  :min:			-100
	  :max:			100  	  
	sfacinf
	  :description:		Curve Number infiltration initial abstraction or the amount of water before runoff, such as infiltration, or rainfall interception by vegetation. Default = 0.2.
	  :units:		-
	  :default:		0.2
	  :min:			0
	  :max:			1  		  
	manning
	  :description:		Uniform manning roughness, specify in s/m^(1/3).
	  :units:		s/m^(1/3)
	  :default:		0.04
	  :min:			0
	  :max:			0.1 (advised)  	
	rgh_lev_land
	  :description:		Elevation level to distinguish land and sea roughness (when using 'manning_land' and 'manning_sea').
	  :units:		m above reference level
	  :default:		0
	  :min:			-Inf
	  :max:			Inf  		  
	manning_land
	  :description:		Varying manning roughness based on elevation (above 'rgh_level_land', overules uniform 'manning', specify in s/m^(1/3).
	  :units:		s/m^(1/3)
	  :default:		-999 (=not used)
	  :min:			0
	  :max:			0.1 (advised)    		  
	manning_sea
	  :description:		Varying manning roughness based on elevation (below 'rgh_level_land', overules uniform 'manning', specify in s/m^(1/3).
	  :units:		s/m^(1/3)
	  :default:		-999 (=not used)
	  :min:			0
	  :max:			0.1 (advised)
	amprblock
	  :description:		Keyword controlling whether the input precipitation rate for 2D precipitation input fields is kept constant for the duration of the input time interval (block interpolation, amprblock = 1, default), or whether it is interpolated linearly in time (amprblock = 0).
	  :units:		-
	  :default:		1
	  :min:			0
	  :max:			1	      	  
	  
More parameters for model input (only for advanced users)
-----

	bndtype        
	  :description:		Boundary type for interpretation of 'sfincs.bzs' time-series. bndtype=1 is for water levels, old types 2&3 have been removed from SFINCS v2.0.2 onwards.
	  :units:		-
	  :default:		1
	  :min:			1
	  :max:			1
	rhoa
	  :description:		Density of the air
	  :units:		kg/m3
	  :default:		1.25
	  :min:			-
	  :max:			-
	rhow
	  :description:		Density of the water
	  :units:		kg/m3
	  :default:		1024
	  :min:			-
	  :max:			-
	stopdepth - removed from SFINCS v2.1.1 Dollerup onwards, replaced by 'uvmax'
	  :description:		Water depth based on which the minimal time step is determined below which the simulation is classified as unstable and stopped.
	  :units:		m
	  :default:		100
	  :min:			0
	  :max:			Inf	  
	wiggle_suppression
	  :description:		Suppresses 2*dt oscillations of the water level in subgrid cells. With wiggle_detect = 1 (default): if the acceleration of the water level in cell nm is large and positive and in nmu large and negative, or vice versa, a limiter is applied to the flux. With wiggle_detect = 0: the flux increment at a uv point is under-relaxed with the factor phi / alpha^2, where alpha is the CFL number (keyword alpha) and phi is the wet-area fraction of the least wet of the two neighbouring cells; the factor is at least wiggle_facmin and at most 1 (fully wet cells are not affected). Only for subgrid mode.
	  :units:		logical
	  :default:		True - updated from SFINCS v2.2.0 onwards
	  :min:			False
	  :max:			True
	  :limitation:	Only for subgrid mode
	cbrt
	  :description:		Cube root of the water depth in the friction term (h^(7/3), and h^(5/3) at points that just became wet). 'exact' uses the power function; 'fast' uses an approximation without the power function that overestimates h^(1/3) by at most 0.13 %. In the testbed, 'fast' reduced the run time by about 10-20 %.
	  :units:		-
	  :default:		exact
	  :min:			exact
	  :max:			fast
	wiggle_detect - added from SFINCS v2.5.1 onwards
	  :description:		Method of the wiggle suppression (when wiggle_suppression = 1). True: at uv points where the water level accelerations of the two neighbouring cells differ by more than wiggle_threshold, the flux is reduced by a factor that depends on wiggle_factor. False: under-relaxation of the flux increment with the wet-area fraction (see wiggle_suppression and wiggle_facmin).
	  :units:		logical
	  :default:		True
	  :min:			False
	  :max:			True
	wiggle_facmin - added from SFINCS v2.5.1 onwards
	  :description:		Lower bound of the under-relaxation factor of the wiggle suppression (when wiggle_suppression = 1 and wiggle_detect = 0).
	  :units:		-
	  :default:		0.1
	  :min:			0.0
	  :max:			1.0
	wiggle_threshold
	  :description:		Threshold for the difference in water level acceleration between two neighbouring cells above which the wiggle suppression is applied (only when wiggle_detect = 1).
	  :units:		m/s2
	  :default:		0.1
	  :min:			0.0
	  :max:			Inf
	wiggle_factor
	  :description:		Strength of the flux reduction of the wiggle suppression (only when wiggle_detect = 1). The flux is multiplied with wiggle_threshold / (wiggle_factor * (difference - wiggle_threshold) + wiggle_threshold), so a larger value damps more strongly.
	  :units:		-
	  :default:		0.1
	  :min:			0.0
	  :max:			Inf
	advection_bank_correction - added from SFINCS v2.5.1 onwards
	  :description:		Weights the velocity differences with the four neighbouring uv points in the advection term (advection_scheme = upw1) with the larger of the depth ratio and the flux ratio between neighbour and uv point (at most 1). A dry or shallow neighbour then no longer slows down the flow along a bank that follows the grid in steps.
	  :units:		logical
	  :default:		False
	  :min:			False
	  :max:			True
	uvlim - added from SFINCS v2.2.0 onwards
	  :description:		Limit flux velocity (default 10 m/s)
	  :units:		m/s
	  :default:		10
	  :min:			0
	  :max:			9999	  	  
	uvmax - added from SFINCS v2.2.0 onwards, replaces 'stopdepth'
	  :description:		Maximum flux velocity (default 1000 m/s), used to determine minimum timestep, below which simulation is classified as unstable and stopped.
	  :units:		m/s
	  :default:		1000
	  :min:			0
	  :max:			9999	
	slopelim - added from SFINCS v2.2.0 onwards
	  :description:		Apply slope limiter to dzdx (turned off by default, by setting to 9999.9)
	  :units:		-
	  :default:		9999.9
	  :min:			0.0001
	  :max:			9999.9	 
	huvmin - added from SFINCS v2.3.1 onwards
	  :description:		Minimum depth for calculating velocity (uv = q / max(hu, huvmin), used for output and advection
	  :units:		-
	  :default:		0.0
	  :min:			0.0
	  :max:			9999.9	  	  
	dtmax
	  :description:		Maximum allowed internal timestep.
	  :units:		s
	  :default:		60
	  :min:			1.0e-3
	  :max:			Inf
	dtmin - not a keyword, computed by SFINCS
	  :description:		Minimum allowed internal timestep. Not read from sfincs.inp, but computed as dtmin = alpha * dx_min / (1.25 * uvmax). If the timestep drops below dtmin, the simulation is classified as unstable and stopped. Change 'uvmax' to change it.
	  :units:		s
	tspinup
	  :description:		Duration of spinup period after tstart, where the water level variation at the boundary is dampened, between values in the 'bzsfile' input and the value of 'zsini' (even if using rstfile as initial condition)
	  :units:		s
	  :default:		0
	  :min:			0
	  :max:			Inf
	spinup_meteo
	  :description:		Option to also apply spinup to the meteo forcing, default is off (0)
	  :units:		0
	  :default:		0
	  :min:			0
	  :max:			1	
	utmzone
	  :description:		Option to convert the coordinates of a spiderweb with lat&lon coordinates in degrees to the x&y coordinates in meters of the UTM zone of your SFINCS model grid, 'utmzone=16N' (northern hemisphere) of 'utmzone=36S' (southern hemisphere) in sfincs.inp, default is off (nil).
	  :units:		-
	  :default:		nil
	  :min:			-
	  :max:			-
	h73table - deprecated after SFINCS v2.5.0, the keyword is ignored, replaced by 'cbrt'
	  :description:		Option to use lookup table to calculate nonlinear term h^(7/3) in momentum equation. The lookup table has been removed; a model that sets h73table gives a warning, and the keyword has no effect. Use cbrt = fast for a fast approximation instead (about 10-20 % shorter run time in the testbed).
	  :units:		logical
	  :default:		0
	  :min:			0
	  :max:			1
	nonhydrostatic - added from SFINCS v2.5.1 onwards, replaces 'nonh'
	  :description:		Turn on the non-hydrostatic pressure correction, for waves that are short compared with the water depth, such as landslide-generated waves and solitary waves on a beach. See 'User manual - Non-hydrostatic'.
	  :units:		logical
	  :default:		0
	  :min:			0
	  :max:			1
	nonh_tol - added from SFINCS v2.5.1 onwards, replaces 'nh_tol' (default was 0.001)
	  :description:		Convergence tolerance of the conjugate-gradient solver of the non-hydrostatic pressure (scaled residual norm).
	  :units:		-
	  :default:		0.01 - updated from SFINCS v2.5.1 onwards
	  :min:			-
	  :max:			-
	nonh_itermax - added from SFINCS v2.5.1 onwards, replaces 'nh_itermax'
	  :description:		Maximum number of iterations of the solver of the non-hydrostatic pressure per time step.
	  :units:		-
	  :default:		100
	  :min:			1
	  :max:			-
	nonh_tstop - added from SFINCS v2.5.1 onwards, replaces 'nh_tstop'
	  :description:		Time in seconds after tstart after which the non-hydrostatic correction is no longer applied. With the default (-999) it is applied during the whole simulation.
	  :units:		s
	  :default:		-999.0
	  :min:			-
	  :max:			-
	nonh_fnudge - added from SFINCS v2.5.1 onwards, replaces 'nh_fnudge' (default was 0.9)
	  :description:		Fraction of the non-hydrostatic correction that is applied to the velocities and fluxes (1 = full correction).
	  :units:		-
	  :default:		1.0 - updated from SFINCS v2.5.1 onwards
	  :min:			0.0
	  :max:			1.0
	nonh_pade_beta - added from SFINCS v2.5.1 onwards
	  :description:		Coefficient beta of the dispersion correction in the non-hydrostatic pressure equation. With 0.04 the linear wave speed is within about 3 % of the exact value up to kh = 6. 0 gives the [0/2] Pade approximant of the exact dispersion relation, 1/15 the [2/2] approximant.
	  :units:		-
	  :default:		0.04
	  :min:			0.0
	  :max:			0.0667
	nonh_filter - added from SFINCS v2.5.1 onwards
	  :description:		Weight of a filter that removes grid-scale (2 dx) oscillations from the non-hydrostatic pressure after each solve; 0 = no filter.
	  :units:		-
	  :default:		0.5
	  :min:			0.0
	  :max:			1.0
	nonh_brfr - added from SFINCS v2.5.1 onwards
	  :description:		Breaking criterion: the non-hydrostatic pressure is switched off in a cell where the Froude number abs(U)/sqrt(g*D) exceeds nonh_brfr, and switched on again when it has dropped below 0.3 * nonh_brfr; 0 = no breaking.
	  :units:		-
	  :default:		0.5
	  :min:			0.0
	  :max:			-
	nonh_treform - added from SFINCS v2.5.1 onwards
	  :description:		Time over which the non-hydrostatic pressure comes back after breaking; 0 = at once.
	  :units:		s
	  :default:		1.0
	  :min:			0.0
	  :max:			-
	nonh_movingbed - added from SFINCS v2.5.1 onwards
	  :description:		Add the rate of change of the bed level of a bed change through the BMI ('dzbext') to the non-hydrostatic pressure equation. The water surface is always lifted with the bed, also without this option. For landslides 0 is recommended.
	  :units:		logical
	  :default:		0
	  :min:			0
	  :max:			1
	structure_relax
	  :description:		Relaxation time constant for drainage structure discharges: the discharge follows the structure formula with a first-order lag of about structure_relax seconds (alpha = dt / (structure_relax + dt)). 0 disables the relaxation.
	  :units:		s
	  :default:		10
	  :min:			0
	  :max:			86400
	btfilter
	  :description:		Time scale of the filter for the mean flow velocity at water level boundary points, used to separate the incoming and outgoing signal. A negative value turns the filter off (mean velocity set to 0).
	  :units:		s
	  :default:		60
	  :min:			-1
	  :max:			Inf
	btrelax
	  :description:		Relaxation time scale of the mean flow velocity at water level boundary points, avoids persistent jets shooting into the model from the boundary.
	  :units:		s
	  :default:		3600
	  :min:			0
	  :max:			Inf
	pavbnd
	  :description:		Average atmospheric pressure at the water level boundary. If > 0 and spatially varying pressure is given, the boundary water levels are corrected for the inverse barometer effect: zs = zs + (pavbnd - p) / (rhow * g). Turned off by default (0).
	  :units:		Pa
	  :default:		0
	  :min:			0
	  :max:			Inf
	gapres
	  :description:		Background atmospheric pressure, used outside the spiderweb and where no pressure input is given.
	  :units:		Pa
	  :default:		101200
	  :min:			-
	  :max:			-
	epsg
	  :description:		EPSG code of the coordinate reference system of the model, written to the netcdf output files. A warning is given when not specified.
	  :units:		-
	  :default:		0 (= not specified)
	  :min:			-
	  :max:			-
	crsgeo
	  :description:		Set to 1 if the model is in a geographic coordinate system (longitude/latitude in degrees) instead of a projected one. Grid distances and areas are then computed on the sphere.
	  :units:		-
	  :default:		0
	  :min:			0
	  :max:			1
	latitude
	  :description:		Latitude used to compute the Coriolis force for models in a projected coordinate system. With latitude = 0 (default) the Coriolis term is effectively off.
	  :units:		degrees
	  :default:		0.0
	  :min:			-90
	  :max:			90
	spwmergefrac
	  :description:		Fraction of the spiderweb radius beyond which the spiderweb wind and pressure are merged linearly with the background meteo fields towards the edge of the spiderweb.
	  :units:		-
	  :default:		0.5
	  :min:			0
	  :max:			0.999
	usespwprecip
	  :description:		Use the precipitation in the spiderweb file (1, default) or ignore it (0).
	  :units:		-
	  :default:		1
	  :min:			0
	  :max:			1
	factor_wind
	  :description:		Multiplication factor applied to all wind input, for sensitivity analyses.
	  :units:		-
	  :default:		1.0
	  :min:			0
	  :max:			Inf
	factor_pres
	  :description:		Multiplication factor applied to the pressure deficit (gapres - p) of all atmospheric pressure input, for sensitivity analyses.
	  :units:		-
	  :default:		1.0
	  :min:			0
	  :max:			Inf
	factor_prcp
	  :description:		Multiplication factor applied to all precipitation input, for sensitivity analyses.
	  :units:		-
	  :default:		1.0
	  :min:			0
	  :max:			Inf
	factor_spw_size
	  :description:		Multiplication factor applied to the spiderweb radius, for sensitivity analyses.
	  :units:		-
	  :default:		1.0
	  :min:			0
	  :max:			Inf
	inputformat
	  :description:		Format of the regular grid input files (depfile, mskfile, manningfile, etc.): binary 'bin' (default) or ascii 'asc'. Not used for quadtree models.
	  :units:		-
	  :default:		bin

	**Bathtub mode:**
	
	bathtub
	  :description:		Bathtub mode: the water level in every cell is interpolated from the boundary water levels, without solving the flow. Discharges, drainage structures, infiltration, precipitation and atmospheric pressure are switched off.
	  :units:		logical
	  :default:		False
	  :min:			False
	  :max:			True
	bathtub_dt
	  :description:		Time step in bathtub mode, also used as his output interval. When not set (-999), dtmapout is used.
	  :units:		s
	  :default:		-999 (= dtmapout)
	  :min:			0
	  :max:			Inf
	bathtub_fachs
	  :description:		In bathtub mode with snapwave = 1, the boundary water levels are raised by bathtub_fachs times the wave height from the SnapWave wave boundary conditions (snapwave_bndfile, snapwave_jonswapfile or netsnapwavefile), as an estimate of wave setup. This is the only wave setup in bathtub mode, also with bathtub_snapwave = 1. The setup is on by default whenever bathtub = 1 and snapwave = 1 with wave boundary conditions; set bathtub_fachs = 0 to run without it.
	  :units:		-
	  :default:		0.2
	  :min:			0.0
	  :max:			Inf
	bathtub_snapwave - added from SFINCS v2.5.1 onwards
	  :description:		In bathtub mode with snapwave = 1, also run the full SnapWave solver on the bathtub water levels, so that the wave fields are available in the output. Wind growth in SnapWave (snapwave_wind = 1) is supported. The SnapWave results do not change the water levels: the wave setup is still bathtub_fachs times the offshore wave height from the SnapWave wave boundary conditions (e.g. snapwave_bhsfile), as without bathtub_snapwave, and not the setup that the wave forces of the SnapWave run would give. The bathtub water levels, including this setup, are the water levels SnapWave runs on.
	  :units:		logical
	  :default:		False
	  :min:			False
	  :max:			True

	**Drag coefficients:**
	
	cdnrb
	  :description:		Number of specified break points. If not specified (cdnrb = 0), SFINCS uses the built-in curve with the 3 break points given as defaults of cdwnd and cdval, and cdwnd and cdval are not read.
	  :units:		-
	  :default:		0 (= built-in curve with 3 break points)
	  :min:			2
	  :max:			-	
	cdwnd	  
	  :description:		Wind speed break points (including 0)
	  :units:		-
	  :default:		0  28  50
	  :min:			2 values
	  :max:			-
	cdval
	  :description:		Drag coefficient break points
	  :units:		-
	  :default:		0.001 0.0025 0.0015
	  :min:			2 values
	  :max:			-

	**SnapWave:**

	snapwave_wave_force - added from SFINCS v2.5.1 onwards
	  :description:		How the incident-wave force from SnapWave is computed. 'dissipation': from the wave dissipation by breaking (and vegetation), directed along the mean wave direction. 'radstress': from the gradients of the radiation-stress tensor, -div(S)/(rho*h), built from the directional wave energy. Other values stop the model with an error.
	  :units:		-
	  :default:		dissipation
	  :min:			dissipation
	  :max:			radstress

	**SnapWave infragravity waves:**
	
	snapwave_igfac_spreading - added from SFINCS v2.5.1 onwards
	  :description:		Flag to reduce the SnapWave infragravity source term for the directional spreading of the incident waves, following van Ormondt et al. (2021): f_D = exp(-0.048 * D**0.67 * (1 - tanh(0.51 * xi))), with D the directional spreading (degrees) averaged over the SnapWave boundary points and xi = snapwave_igfac_xi. The factor is uniform in space and only used when snapwave_igwaves = 1. When turned on (snapwave_igfac_spreading = 1), the factor is also written to the map output (fac_ig_spreading) and his output (point_fac_ig_spreading).
	  :units:		-
	  :default:		0
	  :min:			0
	  :max:			1
	snapwave_igfac_xi - added from SFINCS v2.5.1 onwards
	  :description:		Parameter xi in the directional spreading reduction of snapwave_igfac_spreading. In van Ormondt et al. (2021) xi is the surf similarity (Iribarren) parameter xi = tan(beta_sz) / sqrt(Hm0 / L0), with tan(beta_sz) the surf zone bed slope, Hm0 the offshore significant wave height and L0 = g * Tp**2 / (2 * pi) the deep water wave length. In SFINCS xi is for now a user-defined tuning constant, not computed from the local bed slope and wave steepness: 0 works well for mild beaches, a larger value (e.g. 0.5 or 1.0) gives less reduction of the infragravity source term.
	  :units:		-
	  :default:		0.0
	  :min:			0
	  :max:			-
	snapwave_gammaxig - added from SFINCS v2.5.1 onwards
	  :description:		Maximum ratio of infragravity wave height to water depth in SnapWave. IG wave energy is limited to this ratio. Before, the incident wave limit 'snapwave_gammax' (default 999, so effectively no limit) was used for this.
	  :units:		-
	  :default:		1.0
	
	movingbed_filter - added from SFINCS v2.5.1 onwards
	  :description:		Width factor of the depth filter applied to an external bed increment before the free surface is lifted with it (and before it is used as the non-hydrostatic moving-bed source). Gaussian with a standard deviation of movingbed_filter times the mean depth of the moving cells (Kajiura-type attenuation); 0 = raw increment, no filter.
	  :units:		-
	  :default:		0.8
	  :min:			0.0
	  :max:			-
	
Different parameters influencing the given output by SFINCS can be changed, see below. 

Parameters for model output
-----

	tref
	  :description:		Reference date in 'yyyymmdd HHMMSS'. All times in the input and output files are in seconds since 'tref'.
	  :units:		-
	  :default:		'tstart'
	tstart
	  :description:		Start date in 'yyyymmdd HHMMSS'
	  :units:		-	
	  :default:		20000101 000000				  
	tstop
	  :description:		Stop date in 'yyyymmdd HHMMSS'
	  :units:		-
	  :default:		20000101 000000
	t0out
	  :description:		Start time of the map, his and max output window, in seconds since 'tref'. Map and his output start at 't0out', and the first max output covers 't0out' until 't0out + dtmaxout' (maxima before 't0out' are discarded). Also the 'dtrstout' interval counts from 't0out'. Values before 'tstart' are set to 'tstart'.
	  					NOTE - his output and the max window start at 't0out' from SFINCS v2026.02 Hautacam release onwards.
	  :units:		s
	  :default:		'tstart' in seconds since 'tref'
	t1out
	  :description:		Stop time of the map, his and max output window, in seconds since 'tref'. No map or his output is written after 't1out', and the last max output covers the (possibly shorter) window ending at 't1out'. Restart output is not affected. Values after 'tstop' are set to 'tstop'.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		s
	  :default:		'tstop' in seconds since 'tref'
	trstout
	  :description:		Specific time in seconds since 'tref' for restart file output being written away, turned of by default.
	  :units:		s
	  :default:		-999.0	  	  
	dtmapout
	  :description:		Spatial map output interval. 0 means no map output. The old keyword 'dtout' is still accepted.
	  :units:		s
	  :default:		0
	  :preferred:		3600
	dthisout
	  :description:		Observation points output interval
	  :units:		s
	  :default:		600
	dtmaxout
	  :description:		Maximum map output interval. If not specified, the maximum over the entire simulation is calculated. If no output is wanted, specify 'dtmaxout = 0'.
	  :units:		s
	  :default:		9999999
	  :preferred:		86400
	  :min:			0
	  :max:			'tstop - start in seconds'
	dtrstout
	  :description:		Restart file output interval, turned of by default.
	  :units:		s
	  :default:		0	  	  
	dtwnd
	  :description:		Time-interval on which spatially varying meteo conditions (spiderweb, precipitation, pressure and wind) are updated from file (<v2.0.0 was only wind). When specifying input 2D fields on a finer resolution than 'dtwnd' (default 30 minutes), this value should be put smaller.
	  :units:		s
	  :default:		1800
	outputformat
	  :description:		Choice whether the SFINCS model output is given in binary 'bin', ascii 'asc' or netcdf files 'net' (default). In case of netcdf output, global output is given in 'sfincs_map.nc', point output in 'sfincs_his.nc' in case observation points are specified.
	  :units:		-
	  :default:		net
	outputtype_map
	  :description:		Choice whether the SFINCS model map output is given in binary 'bin', ascii 'asc' or netcdf files 'net'. Specify together with 'outputtype_his'; if either is missing, both follow 'outputformat'.
	  :units:		-
	  :default:		value of 'outputformat'
	outputtype_his
	  :description:		Choice whether the SFINCS model his output is given in binary 'bin', ascii 'asc' or netcdf files 'net'. Specify together with 'outputtype_map'; if either is missing, both follow 'outputformat'.
	  :units:		-
	  :default:		value of 'outputformat'
	output_on_quadtree_mesh
	  :description:		For a quadtree model with only one refinement level: write the map output on the quadtree mesh (1) or as a regular grid (0, default). Quadtree models with more than one refinement level always write their map output on the quadtree mesh. The old keyword 'regular_output_on_mesh' is still accepted.
	  :units:		-
	  :default:		0
	nc_deflate_level
	  :description:		Netcdf deflate level
	  :units:		-
	  :default:		2
	twet_threshold
	  :description:		Threshold value of water depth to count cell as flooded for keeping track of wet cells with storetwet = 1
	  :units:		m
	  :default:		0.01	  
	storetwet
	  :description:		Flag to turn on writing away duration that a cell was wet during simulation (storetwet = 1)
	  :units:		-
	  :default:		0	  
	storehm0zs - added from SFINCS v2.5.1 onwards
	  :description:		Flag to turn on writing away the significant wave height Hm0 = 4*sqrt(variance of zs) on 'dtmapout' and 'dthisout' interval (storehm0zs = 1), e.g. to determine the wave height behind a wave maker. Requires netcdf output. The variance is a running (exponentially filtered) variance around the slowly varying water level, so incident and infragravity waves are included, while the tide and slow setup changes are largely removed. That level is filtered twice, because a single filter lags behind the tide and the lag would be counted as waves. The variance is updated every time step, so the waves are sampled as finely as the model resolves them, whatever their period. Only time steps where the cell is wet (water depth above 'huthresh') are used. Values are only written after a spin-up of 2 * 'hm0zs_filter_time' (1 hour with the default, if the cell is always wet), and are recommended after 3 * 'hm0zs_filter_time' or later, see 'hm0zs_filter_time'. The spin-up starts again after a restart. When the simulation starts with a rising or falling tide, Hm0 can be too high at first (that effect fades during the following filter times). A cell that becomes wet again continues from its values before it fell dry.
	  :units:		-
	  :default:		0
	hm0zs_filter_time - added from SFINCS v2.5.1 onwards
	  :description:		Time scale of the exponential filters for 'storehm0zs', independent of 'wavemaker_filter_time'. This is not the length of an averaging window: the variance starts at 0 and builds up gradually. For steady waves, Hm0 is in theory about 20% too low after 1 filter time, 7% after 2 and 3% after 3. Hm0 is therefore only written once a cell has been wet for 2 * 'hm0zs_filter_time' in total, and values after 3 * 'hm0zs_filter_time' or later are recommended. With the default of 1800 s, for a cell that is always wet, output starts 1 hour after the start of the simulation, and values are recommended from 1.5 hours. With 900 s, this is 30 and 45 minutes. A longer time scale gives less random scatter in Hm0, but a longer spin-up and a slower response to changing waves. It should be long compared to the infragravity wave period and short compared to the tidal period. Use a smaller value for short simulations.
	  :units:		s
	  :default:		1800.0
	storevel
	  :description:		Flag to turn on writing away velocities on 'dtmapout' interval during simulation (storevel = 1)
	  :units:		-
	  :default:		0	
	storevelmax
	  :description:		Flag to turn on writing away maximum velocities on 'dtmaxout' interval during simulation (storevelmax = 1)
	  :units:		-
	  :default:		0	
	storefluxmax
	  :description:		Flag to turn on writing away maximum flux on 'dtmaxout' interval during simulation (storefluxmax = 1)
	  :units:		-
	  :default:		0		  
	storecumprcp
	  :description:		Flag to turn on writing away cumulative precipitation on 'dtmaxout' interval during simulation (storecumprcp = 1)
	  :units:		-
	  :default:		0		
	storehsubgrid
	  :description:		Flag to turn on writing away 'hmax' maximum water depth estimate (zsmax - z_zmin) for subgrid mode on 'dtmaxout' interval during simulation (storehsubgrid = 1) 
	                    NOTE - this could be perceived as an overestimation of the flooding, downscaling your floodmap to the subgrid pixel resolution using HydroMT_SFINCS function is highly recommended.
	  :units:		-
	  :default:		0		    	 
	storehmean
	  :description:		Flag to turn on writing away 'hmax' as estimated mean water depth in subgrid cell for subgrid mode on 'dtmaxout' interval during simulation (storehmean = 1)
	  					NOTE - only used if subgrid model, and if storehsubgrid = 1
	  :units:		logical
	  :default:		0		   
	store_river_discharge
	  :description:		Flag to turn on writing away per-source river discharge ('river_discharge') and source names ('river_name') to 'sfincs_his.nc' on 'dthisout' interval (only effective when 'srcfile' or 'netsrcdisfile' is specified).
	  					NOTE - this is the prescribed discharge from the dis/netsrcdis input, linearly interpolated to the model time (instantaneous value), not a computed or time-averaged inflow.
	  :units:		-
	  :default:		0
	store_urban_drainage_discharge
	  :description:		Flag to turn on writing away per-zone outfall discharge to 'sfincs_his.nc' on 'dthisout' interval (only effective when 'urbfile' is specified).
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		-
	  :default:		0
	store_cumulative_urban_drainage
	  :description:		Flag to turn on writing away cumulative urban drainage depth (drained volume / cell area, in m) per cell to 'sfincs_map.nc' on 'dtmaxout' interval (only effective when 'urbfile' is specified).
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		-
	  :default:		0
	storezvolume
	  :description:		Flag to turn on writing away water volumes 'subgrid_volume' for the subgrid mode on 'dtmapout' interval during simulation (storezvolume = 1)
	  :units:		-
	  :default:		0
	storezvolmax
	  :description:		Flag to turn on writing away the maximum water volume 'zvolmax' in subgrid cells on 'dtmaxout' interval during simulation (storezvolmax = 1). Used for improved downscaling of flood maps. Only for subgrid models, and only if dtmaxout > 0.
	  :units:		-
	  :default:		1
	store_dynamic_bed_level
	  :description:		Flag to turn on writing away the bed level 'zb' on 'dtmapout' interval during simulation (store_dynamic_bed_level = 1), for bed levels that change during the run (e.g. set through the BMI 'dzbext' array). For subgrid mode 'zb' holds the minimum subgrid bed level per cell (z_zmin). Works for regular, subgrid and quadtree grids; the bed level at observation points (used for the water depth in sfincs_his.nc) follows the moving bed as well.
	  :units:		-
	  :default:		0
	storestoragevolume
	  :description:		Flag to turn on writing away storage volumes for the subgrid mode during simulation (storestoragevolume = 1)
	  :units:		-
	  :default:		0		  	  
	storefw
	  :description:		Flag to turn on writing away the wave forces from SnapWave on 'dtmapout' interval during simulation (storefw = 1). From SFINCS v2.5.1 onwards, this also writes the his output point_cgig (infragravity wave group velocity) and point_gam (incident wave height over water depth ratio H/h used in the IG shoaling parameter alphaig: the mean of H/h at the node and at its upwind point, maximum over directions); point_gam is only computed when snapwave_igwaves = 1
	  :units:		-
	  :default:		0
	storewavdir
	  :description:		Flag to turn on writing away the wave direction from SnapWave on 'dtmapout' interval during simulation (storewavdir = 1). In the his output this also writes the directional spreading averaged over the SnapWave boundary points (point_dirspr).
	  :units:		-
	  :default:		0
	storemeteo
	  :description:Flag to turn on writing away meteo input data during simulation (storemeteo = 1)
	  :units:		-
	  :default:		0	
	storemaxwind
	  :description:		Flag to turn on writing away maximum wind speed during simulation (storemaxwind = 1)
	  :units:		-
	  :default:		0
	storetzsmax
	  :description:		Flag to turn on writing away the time stamp that the maximum water surface elevation during simulation occurred (storetzsmax = 1). Only if zsmax output is saved (dtmaxout > 0).
	  :units:		-
	  :default:		0	
	timestep_analysis
	  :description:		Flag to write timestep limiter variables `average_required_timestep` and `percentage_limiting_timestep` to the sfincs_map.nc file to analyse what cells are limiting the global timestep
	  :units:		-
	  :default:		0		  
	debug
	  :description:		Flag to turn on writing away every timestep to output as debug mode (debug = 1)
	  :units:		-
	  :default:		0	
	writeruntime
	  :description:		Flag to turn on writing a 'runtimes.txt' file at the end of the simulation (writeruntime = 1), with the wall-clock time in seconds spent in total (simulation loop), on input, and in the boundaries, meteo (fields 'meteo1' and forcing 'meteo2'), momentum, structures, continuity and output phases.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		-
	  :default:		0
	percentage_done
	  :description:		Setting of how frequent to show progress of SFINCS in terms of % and time remaining, default = 5%
	  :units:		integer
	  :default:		5	
	  :min:			1
	  :max:			100		  	
Input files
=====	 

SFINCS consists of many different input files, this overview gives a description, whether they are required or not, unit and format (bin = binary, asc = ascii and net = netcdf).

.. figure:: ./figures/SFINCS_documentation_figure1.png
   :width: 800px
   :align: center

   Overview of input file of SFINCS with indication whether they are required or not	
	

Domain
-----

	sfincs.inp
	  :description:		General input file of SFINCS describing all model settings, the domain, forcing and structures.
	  :required:		yes
	  :format:		asc	 
	qtrfile = sfincs.nc
	  :description:		Quadtree grid file with the cell locations, refinement levels, neighbour indices and mask of a quadtree model. If specified, mmax, nmax, dx, dy, depfile, mskfile and indexfile are not used. See 'User manual - quadtree'.
	  :units:		-
	  :required:		Only for quadtree models
	  :format:		net
	depfile = sfincs.dep
	  :description:		Elevation (bathymetry and topography) at grid cell centres above a reference level.
	  :units:		m above reference level
	  :required:		yes in case of regular mode, no in case of subgrid mode
	  :format:		bin or asc
	indexfile = sfincs.ind
	  :description:		File describing the indices of active grid cells within the overall grid. Not used by SFINCS with ascii input.
	  :units:		-
	  :required:		Only if 'inputformat = bin'
	  :format:		bin	  
	mskfile = sfincs.msk
	  :description:		This mask indicates for every cell whether it is an inactive cell (msk=0), active cell (msk=1), water level boundary cell (msk=2), outflow boundary cell (msk=3), downstream river boundary cell (msk=5) or Neumann boundary cell (msk=6). Other positive values stop the model with an error.
	  :units:		-
	  :required:		yes	  
	  :format:		bin or asc	  
	manningfile = sfincs.man
	  :description:		For spatially varying friction values per cell use the manningfile option, with the same grid based input as the depfile using a binary file. Not used by SFINCS in subgrid mode.
	  :units:		s/m^(1/3)
	  :required:		no in case of regular mode, ignored in case of subgrid mode	  
	  :format:		bin	 
	inffile = sfincs.infiltration.nc
	  :description:		Recommended NetCDF input for spatially varying infiltration and bucket-model losses. Use together with inftype.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		depends on selected inftype and variables in the NetCDF file
	  :required:		no
	  :format:		net
	inftype = c2d | cna | cnb | gai | hor | bkt | r2d
	  :description:		Selects which infiltration method is read from inffile. Bucket mode requires bucket_smax, bucket_k and bucket_loss in inffile. Run-off coefficient mode (r2d) requires runoff (in %) in inffile.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  :units:		-
	  :required:		Only when inffile is used
	  :format:		asc
	qinffile = sfincs.qinf
	  :description:		Backward compatibility only. For spatially varying constant in time infiltration values per cell prefer inffile with inftype = c2d.
	  :units:		mm/hr
	  :required:		no	  
	  :format:		bin	  
	scsfile = sfincs.scs
	  :description:		Backward compatibility only. For Curve Number method A (without recovery) prefer inffile with inftype = cna.
	  :units:		-
	  :required:		no	  
	  :format:		bin	  	  
	smaxfile = sfincs.smax
	  :description:		Backward compatibility only. For Curve Number method B (with recovery) prefer inffile with inftype = cnb. The smaxfile contains the maximum soil moisture storage capacity in m.
	  :units:		m
	  :required:		no	  
	  :format:		bin	  	
	sefffile = sfincs.seff
	  :description:		Backward compatibility only. For Curve Number method B (with recovery) prefer inffile with inftype = cnb. The sefffile contains soil moisture storage capacity at the start in m.
	  :units:		m
	  :required:		no	  
	  :format:		bin	  
	ksfile = sfincs.ks
	  :description:		Backward compatibility only. For Curve Number method B (with recovery) and Green & Ampt infiltration prefer inffile with inftype = cnb or gai. The ksfile contains saturated hydraulic conductivity in mm/hr.
	  :units:		mm/hr
	  :required:		no	  
	  :format:		bin	  
	sigmafile = sfincs.sigma
	  :description:		Backward compatibility only. For Green & Ampt infiltration prefer inffile with inftype = gai. The sigmafile contains soil moisture deficit in [-].
	  :units:		-
	  :required:		no	  
	  :format:		bin	 
	psifile = sfincs.psi
	  :description:		Backward compatibility only. For Green & Ampt infiltration prefer inffile with inftype = gai. The psifile contains suction head at the wetting front in mm.
	  :units:		mm
	  :required:		no	  
	  :format:		bin	 
	f0file = sfincs.f0
	  :description:		Backward compatibility only. For Horton infiltration prefer inffile with inftype = hor. The f0file contains maximum (initial) infiltration capacity in mm/hr.
	  :units:		mm/hr
	  :required:		no	  
	  :format:		bin	
	fcfile = sfincs.fc
	  :description:		Backward compatibility only. For Horton infiltration prefer inffile with inftype = hor. The fcfile contains the minimum (asymptotic) infiltration rate in mm/hr.
	  :units:		mm/hr
	  :required:		no	  
	  :format:		bin	 	
	kdfile = sfincs.kd
	  :description:		Backward compatibility only. For Horton infiltration prefer inffile with inftype = hor. The kdfile contains the empirical decay constant in hr-1.
	  :units:		hr-1
	  :required:		no	  
	  :format:		bin	 		  	   	  
	sbgfile = sfincs.sbg
	  :description:		File containing subgrid tables, only needed by SFINCS if you want to run your model in the subgrid mode. Recommended netcdf file input option available from SFINCS 2024.01 release onwards as in Van Ormondt et al. 2024, binary file option still possible for backwards compatibility.
	  :units:		-
	  :required:		Only for running SFINCS in subgrid mode	  
	  :format:		new is netcdf, old is binary		  
	obsfile = sfincs.obs
	  :description:		To get output time-series at individual point locations, observations points have to be specified.
	  :units:		m in projected UTM zone
	  :required:		no (only if point output is wanted)
	  :format:		asc		  
	crsfile = sfincs.crs
	  :description:		To get output time-series of discharge through a cross-section, cross_sections have to be specified.
	  :units:		m in projected UTM zone
	  :required:		no (only if cross-section output is wanted)
	  :format:		tekal
	volfile = sfincs.vol
	  :description:		Green infrastructure spatially varying storage volume in m3 per grid cell, with the same grid based input as the depfile using a **binary file**.
	  :units:		m3
	  :required:		no
	  :format:		**bin**
	inifile = sfincs.ini
	  :description:		For spatially varying initial water level per cell, with the same grid based input as the depfile using a **binary file**. In older version this was an ascii file still, not from official release v2.0.0 onwards!
	  :units:		m above reference level
	  :required:		no
	  :format:		**bin**		
	rstfile = sfincs.rst
	  :description:		More advanced restartfile that can also contain fluxes and velocities. As produced by SFINCS if dtrstout > 0 OR trstout > 0. Type of restart - 1: zs, qx, qy, umean and vmean  - 2: zs, qx, qy - 3: zs
	  :units:		-
	  :required:		no 
	  :format:		bin
	snapwave_fwfile = snapwave_fw.nc - added from SFINCS v2.5.1 onwards
	  :description:		Spatially varying SnapWave bottom friction factors per cell, for quadtree models only. NetCDF file with dimension mesh2d_nFaces (all cells of the quadtree grid in qtrfile, in the same order) and the variables snapwave_fw (incident waves) and snapwave_fwig (infragravity waves; only read, and then required, when snapwave_igwaves = 1). When given, these values replace the uniform snapwave_fw and snapwave_fwig and their snapwave_fw_ratio and snapwave_fwig_ratio above rgh_lev_land. Can be made with HydroMT-SFINCS (quadtree_snapwave_roughness).
	  :units:		-
	  :required:		no
	  :format:		net	

Forcing - Water levels and waves
-----

	bndfile = sfincs.bnd
	  :description:		To specify water-level time-series to the boundary cells (msk=2), first the input locations have to be specified in 'sfincs.bnd'.
	  :units:		m in projected UTM zone	  
	  :required:		Only when specifying water levels and waves.
	  :format:		asc	 
	bzsfile = sfincs.bzs
	  :description:		In the file 'sfincs.bzs' the (slowly varying) water level time-series are specified per input location. 
	  :units:		m above reference level
	  :required:		Only when specifying water levels.
	  :format:		asc	 	
	bzifile = sfincs.bzi
	  :description:		Tn the file 'sfincs.bzi' the quickly varying water level time-series due to incoming waves are specified per input location. Do note that the input timestep should be the same in both the bzs and bzi files!
	  :units:		m around mean water level of bzsfile
	  :required:		Only when specifying waves.
	  :format:		asc		
	netbndbzsbzifile = sfincs_netbndbzsbzifile.nc
	  :description:		To specify all bnd, bzs (and bzi) input in 1 FEWS compatible netcdf input file. Specify either the netcdf version or ascii, not both.
	  :units:		m in projected UTM zone, m above reference level & m around mean water level of bzsfile
	  :required:		Only when specifying water levels and waves using netcdf input file.
	  :format:		net	 
	  
Forcing - Discharges
-----

	srcfile = sfincs.src
	  :description:		To specify discharge points, first the input locations have to be specified in 'sfincs.src'.
	  :units:		m in projected UTM zone
	  :required:		Only when specifying discharges.
	  :format:		asc	 
	disfile = sfincs.dis
	  :description:		In the file 'sfincs.dis' the discharge time-series are specified per input location. 
	  :units:		m^3/s
	  :required:		Only when specifying discharges.
	  :format:		asc	 	
	netsrcdisfile = sfincs_netsrcdisfile.nc
	  :description:		To specify all src & dis input in 1 FEWS compatible netcdf input file. Specify either the netcdf version or ascii, not both.
	  :units:		m in projected UTM zone, discharge in m3/s
	  :required:		Only when specifying discharges.
	  :format:		net	 

Forcing - Meteo
-----

	spwfile = sfincs.spw
	  :description:		Spiderweb file including wind speed, direction, pressure (and possibly rainfall).
	  :units:		coordinates: m in projected UTM zone, data: m/s, wind_from_direction in degrees, p_drop in Pa (and precipitation in mm/hr).
	  :required:		no
	  :format:		asc	 
	netspwfile = spiderweb.nc
	  :description:		Spiderweb file including wind speed, direction, pressure (and possibly rainfall).
	  :units:		coordinates: m in projected UTM zone, data: m/s, wind_from_direction in degrees, p_drop in Pa (and precipitation in mm/hr).
	  :required:		no
	  :format:		netcdf	 	  
	amufile = sfincs.amu
	  :description:		Delft3D-meteo ascii type input of wind speed in x-direction.
	  :units:		coordinates: m in projected UTM zone, data: m/s
	  :required:		no
	  :format:		asc	 	
	amvfile = sfincs.amv
	  :description:		Delft3D-meteo ascii type input of wind speed in y-direction.
	  :units:		coordinates: m in projected UTM zone, data: m/s
	  :required:		no
	  :format:		asc	 	  
	ampfile = sfincs.amp
	  :description:		Delft3D-meteo ascii type input of atmospheric pressure.
	  :units:		coordinates: m in projected UTM zone, data: Pa
	  :required:		no
	  :format:		asc
	amprfile = sfincs.ampr
	  :description:		Delft3D-meteo ascii type input of precipitation intensity.
	  :units:		coordinates: m in projected UTM zone, data: mm/hr
	  :required:		no
	  :format:		asc	 
	wndfile = sfincs.wnd
	  :description:		Spatially uniform wind 
	  :units:		wind speed in m/s, wind direction in nautical from where the wind is coming
	  :required:		no
	  :format:		asc	 	 
	precipfile = sfincs.prcp
	  :description:		Spatially uniform precipitation
	  :units:		mm/hr
	  :required:		no
	  :format:		asc	
	netamuamvfile = sfincs_netamuamvfile.nc
	  :description:		FEWS type netcdf meteo input with wind speed in both x-&y-direction in m/s.
	  :units:		coordinates: m in projected UTM zone, data: m/s
	  :required:		no
	  :format:		net	 	
	netampfile = sfincs_netampfile.nc
	  :description:		FEWS type netcdf meteo input with atmospheric pressure in Pa.
	  :units:		coordinates: m in projected UTM zone, data: Pa
	  :required:		no
	  :format:		net	 		
	netamprfile = sfincs_netamprfile.nc
	  :description:		FEWS type netcdf meteo input with precipitation in mm/hr.
	  :units:		coordinates: m in projected UTM zone, data: mm/hr
	  :required:		no
	  :format:		net	 			    
	  
Structures
-----

	thdfile = sfincs.thd
	  :description:		With a thin dam flow through certain grid cells is completely blocked (i.e. an infinitely high wall).
	  :units:		coordinates: m in projected UTM zone.
	  :required:		no
	  :format:		asc	 
	weirfile = sfincs.weir
	  :description:		Weirs are in principle the same as a thin dam, but then with a certain height (levee).
	  :units:		coordinates: m in projected UTM zone, elevation in m above reference level, weir formula coefficient in [-]
	  :required:		no
	  :format:		asc	 
	drnfile = sfincs.drn
	  :description:		Drainage structures (pumps, culverts, check valves and gates), specified in a TOML file with one [[src_structure]] block per structure. The legacy fixed-column ASCII format (type=1 is drainage pump, type=2 is culvert, type=3 is check valve, type=4/5 is gate) is still accepted. See 'Drainage Structures' in the user manual for the full schema.
	  					NOTE - TOML format from SFINCS v2026.02 Hautacam release onwards.
	  :units:		coordinates: m in projected UTM zone, discharges in m^3/s.
	  :required:		no
	  :format:		toml or asc (legacy)
	dkbfile = sfincs.dkb
	  :description:		Dike breaches, specified in a TOML file with one [[src_structure]] block (type = "dike_breach") per breach. The breach deepens and then widens in time following Verheij & Van der Knaap (2003). See 'Dike breach' in the user manual for the full schema.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  					NOTE - Prototype status: field-tested, but still being improved iteratively.
	  :units:		coordinates: m in projected UTM zone, elevations in m above reference level, times in s.
	  :required:		no
	  :format:		toml

Urban drainage
-----

	urbfile = sfincs.urb
	  :description:		TOML file declaring one or more urban-drainage zones. Each zone is a polygon mapped to a single outfall cell; zone cells drain to the outfall at a design rate (specified either as design_precip in mm/hr or max_outfall_rate in m^3/s), and the outfall can push water back into the cells unless a check valve is set. See 'Urban Drainage' in the user manual for the full schema.
	  					NOTE - from SFINCS v2026.02 Hautacam release onwards.
	  					NOTE - Prototype status: field-tested, but still being improved iteratively.
	  :units:		coordinates: m in projected UTM zone; design rate in mm/hr or m^3/s; thresholds in m.
	  :required:		no
	  :format:		toml

