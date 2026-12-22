#!/usr/bin/env bash
# Use the verified external Fortran runtime for this source build only.
set -euo pipefail
lib="${CONDA_ENVS_PATH:?}/native-core/lib"
test -f "$lib/libgfortran.dylib" && test -f "$lib/libquadmath.dylib" || exit 1
export R_MAKEVARS_USER="$(mktemp "${TMPDIR:?}/SPARK.Makevars.XXXXXXXX")"
printf 'FLIBS = -L%s -Wl,-rpath,%s -lgfortran -lquadmath\n' "$lib" "$lib" >"$R_MAKEVARS_USER"
export R_LD_LIBRARY_PATH="${OMICSFLOW_R_LD_PATH:?}"
exec Rscript --vanilla scripts/install_r_packages.R SPARK
