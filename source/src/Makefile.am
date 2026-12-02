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
	sfincs_ncoutput.F90 \
	sfincs_output.f90 \
	sfincs_momentum.f90 \
	sfincs_wavemaker.f90 \
	sfincs_bathtub.f90 \
	sfincs_openacc.f90 \
	sfincs_source_revision.F90 \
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

# Source revision written to sfincs.log and the netCDF output (Source-Revision).
# sfincs_source_revision.inc is checked on every make and only rewritten when
# the value changes, so an unchanged tree is not recompiled. The value is
# SFINCS_GIT_REVISION when set (environment or make command line), otherwise
# "git describe --tags --always --dirty" of this source tree, otherwise unknown
# (no git, e.g. a release tarball or a Docker build context without .git).
AM_CPPFLAGS = -DHAVE_SOURCE_REVISION_INC
CLEANFILES = sfincs_source_revision.inc
sfincs_source_revision.lo: sfincs_source_revision.inc
sfincs_source_revision.inc: FORCE
	@rev="$$SFINCS_GIT_REVISION"; \
	if test -z "$$rev"; then \
	  top=`cd $(top_srcdir) && git rev-parse --show-toplevel 2>/dev/null`; \
	  if test -n "$$top" && test "`cd $$top/source 2>/dev/null && pwd -P`" = "`cd $(top_srcdir) && pwd -P`"; then \
	    rev=`cd $(top_srcdir) && git describe --tags --always --dirty 2>/dev/null`; \
	  fi; \
	fi; \
	test -n "$$rev" || rev=unknown; \
	rev=`printf '%s\n' "$$rev" | sed "s/'/''/g"`; \
	printf "   character(len=*), parameter :: build_source_revision = '%s'\n" "$$rev" > $@.tmp; \
	if cmp -s $@.tmp $@; then rm -f $@.tmp; else mv -f $@.tmp $@; echo "Source-Revision: $$rev"; fi
.PHONY: FORCE
FORCE:

# Fortran module dependencies: each object is built after the objects that
# provide the modules it uses, so that parallel make (make -j) works.
# Update this block after adding a source file or a use statement:
#   python3 build_scripts/fortran_module_deps.py
# BEGIN Fortran module dependencies (generated by build_scripts/fortran_module_deps.py)
../third_party_open/utils/toml-f/src/tomlf/utils/io.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo
../third_party_open/utils/toml-f/src/tomlf/datetime.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo
../third_party_open/utils/toml-f/src/tomlf/error.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo
../third_party_open/utils/toml-f/src/tomlf/utils.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils/io.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo
../third_party_open/utils/toml-f/src/tomlf/type/value.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils.lo
../third_party_open/utils/toml-f/src/tomlf/utils/sort.lo: \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo
../third_party_open/utils/toml-f/src/tomlf/terminal.lo: \
	../third_party_open/utils/toml-f/src/tomlf/utils.lo
../third_party_open/utils/toml-f/src/tomlf/diagnostic.lo: \
	../third_party_open/utils/toml-f/src/tomlf/terminal.lo
../third_party_open/utils/toml-f/src/tomlf/de/abc.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/token.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo
../third_party_open/utils/toml-f/src/tomlf/de/context.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/token.lo \
	../third_party_open/utils/toml-f/src/tomlf/terminal.lo \
	../third_party_open/utils/toml-f/src/tomlf/diagnostic.lo
../third_party_open/utils/toml-f/src/tomlf/structure/list.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo
../third_party_open/utils/toml-f/src/tomlf/structure/map.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo
../third_party_open/utils/toml-f/src/tomlf/structure/node.lo: \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo
../third_party_open/utils/toml-f/src/tomlf/structure/array_list.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/list.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/node.lo
../third_party_open/utils/toml-f/src/tomlf/structure/ordered_map.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/map.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/node.lo
../third_party_open/utils/toml-f/src/tomlf/structure.lo: \
	../third_party_open/utils/toml-f/src/tomlf/structure/list.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/map.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/array_list.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure/ordered_map.lo
../third_party_open/utils/toml-f/src/tomlf/type/array.lo: \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure.lo
../third_party_open/utils/toml-f/src/tomlf/type/keyval.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo
../third_party_open/utils/toml-f/src/tomlf/type/table.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure.lo
../third_party_open/utils/toml-f/src/tomlf/type.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/value.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/array.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/keyval.lo \
	../third_party_open/utils/toml-f/src/tomlf/type/table.lo
../third_party_open/utils/toml-f/src/tomlf/de/lexer.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/token.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/abc.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/context.lo
../third_party_open/utils/toml-f/src/tomlf/de/parser.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/token.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/terminal.lo \
	../third_party_open/utils/toml-f/src/tomlf/diagnostic.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/abc.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/context.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo
../third_party_open/utils/toml-f/src/tomlf/de.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/diagnostic.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/context.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/lexer.lo \
	../third_party_open/utils/toml-f/src/tomlf/de/parser.lo
../third_party_open/utils/toml-f/src/tomlf/build/build_keyval.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo
../third_party_open/utils/toml-f/src/tomlf/build/merge.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo
../third_party_open/utils/toml-f/src/tomlf/build/build_table.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/build_keyval.lo
../third_party_open/utils/toml-f/src/tomlf/build/build_array.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/build_keyval.lo
../third_party_open/utils/toml-f/src/tomlf/build/path.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/build_table.lo
../third_party_open/utils/toml-f/src/tomlf/build.lo: \
	../third_party_open/utils/toml-f/src/tomlf/build/build_keyval.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/merge.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/build_table.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/build_array.lo \
	../third_party_open/utils/toml-f/src/tomlf/build/path.lo
../third_party_open/utils/toml-f/src/tomlf/all.lo: \
	../third_party_open/utils/toml-f/src/tomlf/constants.lo \
	../third_party_open/utils/toml-f/src/tomlf/version.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils.lo \
	../third_party_open/utils/toml-f/src/tomlf/structure.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo ../third_party_open/utils/toml-f/src/tomlf/de.lo \
	../third_party_open/utils/toml-f/src/tomlf/build.lo
../third_party_open/utils/toml-f/src/tomlf.lo: ../third_party_open/utils/toml-f/src/tomlf/version.lo \
	../third_party_open/utils/toml-f/src/tomlf/datetime.lo \
	../third_party_open/utils/toml-f/src/tomlf/error.lo \
	../third_party_open/utils/toml-f/src/tomlf/utils/sort.lo \
	../third_party_open/utils/toml-f/src/tomlf/terminal.lo \
	../third_party_open/utils/toml-f/src/tomlf/type.lo ../third_party_open/utils/toml-f/src/tomlf/de.lo \
	../third_party_open/utils/toml-f/src/tomlf/build.lo
sfincs_log.lo: sfincs_data.lo sfincs_timers.lo
sfincs_read.lo: sfincs_log.lo
sfincs_spiderweb.lo: sfincs_log.lo sfincs_date.lo sfincs_read.lo
sfincs_error.lo: sfincs_data.lo sfincs_log.lo
sfincs_quadtree.lo: sfincs_data.lo sfincs_log.lo sfincs_read.lo \
	../third_party_open/utils/geometry.lo sfincs_error.lo
sfincs_ncinput.lo: sfincs_data.lo sfincs_log.lo sfincs_date.lo sfincs_spiderweb.lo sfincs_error.lo \
	sfincs_quadtree.lo
sfincs_vegetation.lo: ../third_party_open/utils/toml-f/src/tomlf.lo sfincs_data.lo sfincs_log.lo \
	sfincs_error.lo sfincs_ncinput.lo
snapwave/snapwave_ncinput.lo: sfincs_log.lo sfincs_date.lo snapwave/snapwave_data.lo
snapwave/snapwave_ncoutput.lo: sfincs_log.lo snapwave/snapwave_data.lo
snapwave/snapwave_infragravity.lo: sfincs_log.lo snapwave/interp.lo
snapwave/snapwave_boundaries.lo: sfincs_log.lo sfincs_error.lo snapwave/snapwave_data.lo \
	snapwave/snapwave_ncinput.lo snapwave/snapwave_infragravity.lo
snapwave/snapwave_input.lo: sfincs_log.lo sfincs_read.lo snapwave/snapwave_data.lo
snapwave/snapwave_domain.lo: sfincs_data.lo sfincs_log.lo sfincs_error.lo sfincs_quadtree.lo \
	snapwave/interp.lo snapwave/snapwave_data.lo snapwave/snapwave_ncoutput.lo \
	snapwave/snapwave_boundaries.lo
snapwave/snapwave_vegetation.lo: sfincs_log.lo snapwave/snapwave_domain.lo \
	snapwave/snapwave_RFtable.lo
snapwave/snapwave_solver.lo: sfincs_log.lo ../third_party_open/utils/hpsort_eps.lo \
	snapwave/snapwave_data.lo snapwave/snapwave_infragravity.lo snapwave/snapwave_windsource.lo \
	snapwave/snapwave_vegetation.lo
sfincs_initial_conditions.lo: sfincs_data.lo sfincs_log.lo sfincs_read.lo sfincs_error.lo \
	sfincs_ncinput.lo
sfincs_boundaries.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_date.lo \
	../third_party_open/Delft3D/astro.lo sfincs_error.lo sfincs_quadtree.lo sfincs_ncinput.lo
sfincs_crosssections.lo: sfincs_data.lo sfincs_log.lo ../third_party_open/utils/geometry.lo \
	sfincs_error.lo sfincs_quadtree.lo
sfincs_discharges.lo: sfincs_data.lo sfincs_log.lo sfincs_error.lo sfincs_quadtree.lo \
	sfincs_ncinput.lo
sfincs_src_structures.lo: ../third_party_open/utils/toml-f/src/tomlf.lo sfincs_data.lo sfincs_log.lo \
	sfincs_error.lo sfincs_quadtree.lo sfincs_rule_expression.lo
sfincs_input.lo: sfincs_data.lo sfincs_log.lo sfincs_date.lo sfincs_read.lo sfincs_error.lo \
	sfincs_discharges.lo sfincs_src_structures.lo
utils/sfincs_polygons.lo: sfincs_log.lo sfincs_error.lo
sfincs_urban_drainage.lo: ../third_party_open/utils/toml-f/src/tomlf.lo sfincs_data.lo sfincs_log.lo \
	sfincs_error.lo sfincs_quadtree.lo utils/sfincs_polygons.lo
sfincs_subgrid.lo: sfincs_data.lo sfincs_log.lo sfincs_error.lo sfincs_quadtree.lo
sfincs_timestep_analysis.lo: sfincs_data.lo sfincs_log.lo
sfincs_infiltration.lo: sfincs_data.lo sfincs_log.lo sfincs_error.lo sfincs_ncinput.lo
sfincs_continuity.lo: sfincs_data.lo sfincs_timers.lo sfincs_discharges.lo sfincs_src_structures.lo \
	sfincs_urban_drainage.lo sfincs_infiltration.lo
sfincs_domain.lo: sfincs_data.lo sfincs_log.lo sfincs_read.lo sfincs_error.lo sfincs_quadtree.lo \
	sfincs_ncinput.lo sfincs_vegetation.lo sfincs_initial_conditions.lo sfincs_subgrid.lo \
	sfincs_timestep_analysis.lo sfincs_infiltration.lo
sfincs_structures.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo \
	../third_party_open/utils/geometry.lo sfincs_error.lo sfincs_quadtree.lo
sfincs_obspoints.lo: sfincs_data.lo sfincs_log.lo sfincs_error.lo sfincs_quadtree.lo
sfincs_runup_gauges.lo: sfincs_data.lo sfincs_log.lo ../third_party_open/utils/geometry.lo \
	sfincs_error.lo sfincs_quadtree.lo
sfincs_wave_enhanced_roughness.lo: sfincs_data.lo
sfincs_snapwave.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_error.lo sfincs_quadtree.lo \
	snapwave/snapwave_data.lo snapwave/snapwave_boundaries.lo snapwave/snapwave_input.lo \
	snapwave/snapwave_domain.lo snapwave/snapwave_solver.lo
sfincs_meteo.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_spiderweb.lo sfincs_error.lo \
	sfincs_ncinput.lo
sfincs_nonhydrostatic.lo: sfincs_data.lo sfincs_timers.lo \
	../third_party_open/bicgstab/bicgstab_solver_ilu.lo
sfincs_ncoutput_helpers.lo: sfincs_data.lo sfincs_quadtree.lo sfincs_snapwave.lo \
	sfincs_nonhydrostatic.lo
sfincs_ncoutput.lo: sfincs_data.lo sfincs_timers.lo sfincs_date.lo sfincs_quadtree.lo \
	snapwave/snapwave_data.lo sfincs_crosssections.lo sfincs_discharges.lo sfincs_src_structures.lo \
	sfincs_urban_drainage.lo sfincs_structures.lo sfincs_runup_gauges.lo sfincs_snapwave.lo \
	sfincs_nonhydrostatic.lo sfincs_ncoutput_helpers.lo
sfincs_output.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_date.lo \
	sfincs_crosssections.lo sfincs_discharges.lo sfincs_src_structures.lo sfincs_urban_drainage.lo \
	sfincs_ncoutput.lo
sfincs_momentum.lo: sfincs_data.lo sfincs_timers.lo
sfincs_wavemaker.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_error.lo \
	sfincs_quadtree.lo sfincs_snapwave.lo
sfincs_bathtub.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo \
	../third_party_open/utils/geometry.lo sfincs_error.lo sfincs_quadtree.lo snapwave/snapwave_data.lo \
	snapwave/snapwave_boundaries.lo snapwave/snapwave_input.lo
sfincs_openacc.lo: sfincs_data.lo sfincs_discharges.lo sfincs_rule_expression.lo \
	sfincs_src_structures.lo sfincs_urban_drainage.lo
sfincs_lib.lo: sfincs_data.lo sfincs_timers.lo sfincs_log.lo sfincs_date.lo sfincs_spiderweb.lo \
	sfincs_ncinput.lo sfincs_boundaries.lo sfincs_crosssections.lo sfincs_discharges.lo \
	sfincs_src_structures.lo sfincs_input.lo sfincs_urban_drainage.lo sfincs_timestep_analysis.lo \
	sfincs_infiltration.lo sfincs_continuity.lo sfincs_domain.lo sfincs_structures.lo \
	sfincs_obspoints.lo sfincs_runup_gauges.lo sfincs_snapwave.lo sfincs_meteo.lo \
	sfincs_nonhydrostatic.lo sfincs_ncoutput.lo sfincs_output.lo sfincs_momentum.lo sfincs_wavemaker.lo \
	sfincs_bathtub.lo sfincs_openacc.lo sfincs_source_revision.lo
sfincs_bmi.lo: sfincs_data.lo sfincs_quadtree.lo sfincs_domain.lo sfincs_wave_enhanced_roughness.lo \
	sfincs_lib.lo
# END Fortran module dependencies


# only the sources for the executable (with program)
sfincs_SOURCES = sfincs.f90
# add the sfincs lib as a dependency
# TODO: add netcdf-fortran
sfincs_LDADD = $(builddir)/libsfincs.la
sfincs_LDFLAGS = -static
sfincs_DEPENDENCIES = libsfincs.la

# make sure the mod files of the library are there before sfincs.f90 is compiled
sfincs.$(OBJEXT): libsfincs.la


AM_FCFLAGS=${NETCDF_CFLAGS} ${NETCDF_FORTRAN_CFLAGS} -I$(top_builddir)/third_party_open/netcdf/netcdf-fortran-4.6.1/fortran
AM_FCFLAGS+=${OPENMP_FCFLAGS}
AM_FCFLAGS+=${OPENACC_FCFLAGS}
AM_FCFLAGS+=${-O3}


# Manually add the netcdff (fortran dll), bug in pkg-config file is not fixed until in NetCDF 4.4 HEAD
LIBS+=${NETCDF_LIBS} ${NETCDF_FORTRAN_LIBS}
