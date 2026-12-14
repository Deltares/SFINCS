#-------------------------------------------------------------------------------
#   Makefile for sfincs
#
#   Fedor.Baart@deltares.nl
#   11 nov 2020
#
#   Copyright (C)  Stichting Deltares, 2016-2026.
#-------------------------------------------------------------------------------

bin_PROGRAMS = sfincs
lib_LTLIBRARIES = libsfincs.la


#-------------------------------------------------------------------------------

#all sources for sfincs that go into the library (all but the program)
libsfincs_la_SOURCES = \
	../third_party_open/utils/toml-f/src/tomlf/constants.f90 \
	../third_party_open/utils/toml-f/src/tomlf/version.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de/token.f90 \
	../third_party_open/utils/toml-f/src/tomlf/utils/io.f90 \
	../third_party_open/utils/toml-f/src/tomlf/datetime.f90 \
	../third_party_open/utils/toml-f/src/tomlf/error.f90 \
	../third_party_open/utils/toml-f/src/tomlf/utils.f90 \
	../third_party_open/utils/toml-f/src/tomlf/type/value.f90 \
	../third_party_open/utils/toml-f/src/tomlf/utils/sort.f90 \
	../third_party_open/utils/toml-f/src/tomlf/terminal.f90 \
	../third_party_open/utils/toml-f/src/tomlf/diagnostic.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de/abc.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de/context.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure/list.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure/map.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure/node.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure/array_list.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure/ordered_map.f90 \
	../third_party_open/utils/toml-f/src/tomlf/structure.f90 \
	../third_party_open/utils/toml-f/src/tomlf/type/array.f90 \
	../third_party_open/utils/toml-f/src/tomlf/type/keyval.f90 \
	../third_party_open/utils/toml-f/src/tomlf/type/table.f90 \
	../third_party_open/utils/toml-f/src/tomlf/type.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de/lexer.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de/parser.f90 \
	../third_party_open/utils/toml-f/src/tomlf/de.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build/build_keyval.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build/merge.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build/build_table.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build/build_array.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build/path.f90 \
	../third_party_open/utils/toml-f/src/tomlf/build.f90 \
	../third_party_open/utils/toml-f/src/tomlf/all.f90 \
	../third_party_open/utils/toml-f/src/tomlf.f90 \
	sfincs_data.f90 \
	sfincs_timers.f90 \
	sfincs_log.f90 \
	sfincs_date.f90 \
	sfincs_read.f90 \
	sfincs_spiderweb.f90 \
        ../third_party_open/Delft3D/astro.f90 \
	../third_party_open/utils/geometry.f90 \
	../third_party_open/utils/hpsort_eps.f90 \
	sfincs_error.f90 \
	sfincs_quadtree.F90 \
	sfincs_ncinput.F90 \
	sfincs_vegetation.f90 \
	snapwave/interp.F90 \
	snapwave/snapwave_data.f90 \
	snapwave/snapwave_ncinput.F90 \
	snapwave/snapwave_ncoutput.F90 \
	snapwave/snapwave_infragravity.f90 \
	snapwave/snapwave_boundaries.f90 \
	snapwave/snapwave_input.f90 \
	snapwave/snapwave_domain.f90 \
	snapwave/snapwave_windsource.f90 \
	snapwave/snapwave_RFtable.f90 \
	snapwave/snapwave_vegetation.f90 \
	snapwave/snapwave_solver.f90 \
	sfincs_initial_conditions.F90 \
	sfincs_boundaries.f90 \
	sfincs_crosssections.f90 \
	sfincs_discharges.f90 \
	sfincs_rule_expression.f90 \
	sfincs_src_structures.f90 \
	sfincs_input.f90 \
	utils/sfincs_polygons.f90 \
	sfincs_urban_drainage.f90 \
	sfincs_subgrid.F90 \
	sfincs_timestep_analysis.f90 \
	sfincs_infiltration.f90 \
	sfincs_continuity.f90 \
	sfincs_domain.f90 \
	sfincs_structures.f90 \
	sfincs_obspoints.f90 \
	sfincs_runup_gauges.f90 \
	sfincs_wave_enhanced_roughness.f90 \
	sfincs_snapwave.f90 \
	../third_party_open/utils/deg2utm.f90 \
	sfincs_meteo.f90 \
        ../third_party_open/bicgstab/bicgstab_solver_ilu.f90 \
	sfincs_nonhydrostatic.f90 \
	sfincs_ncoutput_helpers.F90 \
	sfincs_wave_statistics.f90 \
	sfincs_ncoutput.F90 \
	sfincs_output.f90 \
	sfincs_momentum.f90 \
	sfincs_wavemaker.f90 \
	sfincs_bathtub.f90 \
	sfincs_openacc.f90 \
	sfincs_lib.f90 \
	sfincs_bmi.f90
        
libsfincs_la_LIBADD = \
	$(top_builddir)/third_party_open/netcdf/netcdf-fortran-4.6.1/fortran/libnetcdff.la
# these files are not included
# sfincs_lib_nonc.f90
# sfincs_output_nonc.f90
# sfincs_boundaries_nonc.f90
# sfincs_meteo_nonc.f90
# sfincs_nonc.f90


# only the sources for the executable (with program)
sfincs_SOURCES = sfincs.f90
# add the sfincs lib as a dependency
# TODO: add netcdf-fortran
sfincs_LDADD = $(builddir)/libsfincs.la
sfincs_LDFLAGS = -static
sfincs_DEPENDENCIES = libsfincs.la

# make sure the mod file is there
sfincs.f90: sfincs_lib.mod
sfincs_lib.mod: libsfincs.la


AM_FCFLAGS=${NETCDF_CFLAGS} ${NETCDF_FORTRAN_CFLAGS} -I$(top_builddir)/third_party_open/netcdf/netcdf-fortran-4.6.1/fortran
AM_FCFLAGS+=${OPENMP_FCFLAGS}
AM_FCFLAGS+=${OPENACC_CFLAGS}
AM_FCFLAGS+=${-O3}


# Manually add the netcdff (fortran dll), bug in pkg-config file is not fixed until in NetCDF 4.4 HEAD
LIBS+=${NETCDF_LIBS} ${NETCDF_FORTRAN_LIBS}
