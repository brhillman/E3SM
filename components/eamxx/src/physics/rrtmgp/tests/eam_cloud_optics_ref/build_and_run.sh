#!/bin/bash
# Build the EAM Fortran reference generator and regenerate eam_cloud_optics_ref.hpp.
# Needs a Fortran compiler with netcdf-fortran. Set FC, and FFLAGS/LIBS if netcdf is not found
# automatically, e.g. on Perlmutter (PrgEnv-gnu):
#   N=/opt/cray/pe/netcdf/default/gnu/12.3; FFLAGS="-I$N/include" LIBS="-L$N/lib -lnetcdff -lnetcdf" ./build_and_run.sh ...
# Usage: ./build_and_run.sh <inputdata root>   (e.g. /global/cfs/cdirs/e3sm/inputdata)
set -e
here=$(cd "$(dirname "$0")" && pwd)
eam=$here/../../../../../../eam/src
din=${1:?usage: $0 <inputdata root>}
FC=${FC:-ftn}
bld=$(mktemp -d)
cd "$bld"
$FC -O0 $FFLAGS -c "$here/stubs.F90"
$FC -O0 $FFLAGS -c "$eam/control/interpolate_data.F90"
$FC -O0 $FFLAGS -c "$eam/physics/rrtmgp/cloud_rad_props.F90"
$FC -O0 $FFLAGS -c "$here/gen_eam_cloud_optics_ref.F90"
$FC -O0 -o gen stubs.o interpolate_data.o cloud_rad_props.o gen_eam_cloud_optics_ref.o $LIBS
./gen "$din/atm/cam/physprops/F_nwvl200_mu20_lam50_res64_t298_c080428.nc" \
      "$din/atm/cam/physprops/iceoptics_c080917.nc" > "$here/eam_cloud_optics_ref.hpp"
rm -rf "$bld"
echo "wrote $here/eam_cloud_optics_ref.hpp"
