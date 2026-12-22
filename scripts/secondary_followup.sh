#!/usr/bin/env bash
set -eu
: "${CONDA_ENVS_PATH:?}"
result=0
(
    export PATH="$CONDA_ENVS_PATH/native-extra-x11/bin:$PATH"
    export PKG_CONFIG_PATH="$CONDA_ENVS_PATH/native-taxonomy/lib/pkgconfig"
    pkg-config --modversion hdf5
    export R_MAKEVARS_USER="$(mktemp "$TMPDIR/BPCells.Makevars.XXXXXXXX")"
    printf 'LDFLAGS += -Wl,-rpath,%s/lib\n' "$CONDA_ENVS_PATH/native-taxonomy" >"$R_MAKEVARS_USER"
    Rscript --vanilla scripts/install_secondary.R BPCells
) || result=1
for mapping in RSirius:RuSirius RcisTarget:SCENIC ggalt:SPATA2 BPCells:monocle3 VISION:scMetabolism; do
    dep=${mapping%:*}
    target=${mapping#*:}
    if Rscript --vanilla -e 'source("scripts/r_catalog.R"); p <- commandArgs(TRUE)[1]; pin <- jsonlite::read_json("environments/r-secondary.json")[[p]];stopifnot(identical(utils::packageDescription(p,fields="RemoteSha"),pin$commit));invisible(loadNamespace(p))' "$dep"; then
        Rscript --vanilla scripts/install_r_packages.R "$target" || result=1
    else
        echo "$target missing dependency $dep"
        result=1
    fi
done
exit "$result"
