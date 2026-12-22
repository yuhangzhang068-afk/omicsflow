#!/usr/bin/env bash
set -eu
unset R_LD_LIBRARY_PATH R_HOME R_LIBS_SITE
prefix="${CONDA_ENVS_PATH:?}/native-core"
export PATH="$prefix/bin:$PATH" CONDA_PREFIX="$prefix"
export R_LIBS_USER="$OMICSFLOW_ROOT/R-mfuzz" R_LIBS="$OMICSFLOW_ROOT/R-mfuzz"
exec "$prefix/bin/Rscript" --vanilla scripts/mfuzz_external.R "$@"
