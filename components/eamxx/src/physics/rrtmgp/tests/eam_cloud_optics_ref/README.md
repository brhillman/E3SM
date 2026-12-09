# Reference values for `rrtmgp_test_eam_cloud_optics_k`

`eam_cloud_optics_ref.hpp` holds cloud optics computed by EAM's Fortran for 40 sets of
inputs (cloud fraction, mu, lambda, rei, in-cloud LWP and IWP). The unit test checks
the C++ port (`eamxx_rrtmgp_eam_cloud_optics.hpp`, used with `cloud_optics_scheme: eam`)
against them.

The inputs are 12 hand-picked cases plus 28 pseudo-random ones. The hand-picked cases
cover: interior points; mu, lambda and diameter below and above the tables, on the table
corners and on grid nodes; cloud fraction below and exactly at EAM's 1e-4 limiter
threshold; and water paths below the 1e-80 cutoff.

## How the values are computed

`gen_eam_cloud_optics_ref.F90` compiles EAM's own table interpolation, without changes:

- `components/eam/src/control/interpolate_data.F90`
- `components/eam/src/physics/rrtmgp/cloud_rad_props.F90`

`stubs.F90` provides small stand-ins for the EAM infrastructure modules those two files
use.

A few lines live in EAM modules that cannot be built on their own, so the generator
copies them, citing the source:

- the low-cloud-fraction defaults and `dei = 2*rei` (`micro_p3_interface.F90`);
- the liquid + ice combination (`cam_optics.F90`, no snow);
- the RRTMG to RRTMGP SW band reordering (`radiation.F90`).

## Regenerating

Regenerate if EAM's cloud optics code or the tables change:

```
N=/opt/cray/pe/netcdf/default/gnu/12.3   # Perlmutter, PrgEnv-gnu
FFLAGS="-I$N/include" LIBS="-L$N/lib -lnetcdff -lnetcdf -Wl,-rpath,$N/lib" \
  ./build_and_run.sh /global/cfs/cdirs/e3sm/inputdata
```
