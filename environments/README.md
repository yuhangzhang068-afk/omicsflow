# P1 environment boundaries

Run from the repository root. The active Mac installation requires the approved external volume. See the installation commands below.

- On 2026-12-20 the external control environment was created from control-osx-arm64.yml. The 147 installed builds matched its records. Source URLs and archive checksums from conda metadata are stored in control-osx-arm64.artifacts.json. Run `python3 -B scripts/omics_volume.py .venv/bin/python -B -m scripts.verify_control` to repeat the comparison.
- Run `make workflow-smoke` to exercise Nextflow 26.10.8, Snakemake 9.27.2 and mamba 2.10.0 offline. The prior in-repository solver prefix and standalone launcher are historical.
- R dependencies are independent. The recorded bootstrap lock alone does not cover O12. Run `make doctor-r` for current availability.
- analysis.yml carries the original analysis tools into a separate solver input. It is not validated for use on macOS. QIIME 2 and plugins require the upstream distribution. Python dependencies for the project are pinned separately in requirements.lock and requirements-sc.lock. A successful control install does not satisfy O12.

## Linux solver evidence

The monolithic input failed to resolve natively and timed out on a Linux target. The nine adjacent input files divide all direct conda requirements from analysis.yml by process. Each has a corresponding Linux build list. The lists were resolved for Linux 5.15 and glibc 2.35 with conda, using the following command for each group (example for alignment).

```sh
CONDA_OVERRIDE_LINUX=5.15 CONDA_OVERRIDE_GLIBC=2.35 conda env create --platform linux-64 --dry-run --json -p "$PWD/.tools/alignment" -f environments/alignment.yml
```

These target values describe the solver target only. Run the environments on a compatible Linux host. The results exclude pip's separate resolver, QIIME 2 distribution, dataset licenses and runtime validation. Check membership with `python -m unittest tests.test_conda_groups`. Reproducing the analysis also requires dataset-specific inputs, a backend and functional tests.

## Current execution policy for the authorized Mac

The external APFS bundle supersedes the historical local setup above. Run `bash scripts/install_control.sh` for the pinned environment. All other installs must use `bash scripts/env_task.sh NAME RAM_GB DOWNLOAD_GB UNPACKED_GB TEMP_GB COMMAND ...`. It verifies the mounted image, applies resource preflight and serializes jobs. The checkout's .cache symlink must resolve to the existing repo-dot-cache in the external workspace. The installer does not attach, unmount or reconfigure the host.

For the R inventory run `bash scripts/env_task.sh r-snapshot 3 0.1 0.1 0.2 Rscript --vanilla scripts/snapshot_installed.R`. This writes the observed renv-installed.lock and a coverage record for every requested dependency. The project bootstrap lock remains separate until clean restore and full validation. Scripts with fixed revisions are verified separately. A package in this snapshot may come from an existing read-only library. A presence check is insufficient evidence of a successful namespace load.

## R 4.6 arm64 installation batch

The file r-macos-4.6.archives.json locks 129 additional archives for the environment recorded in T0.1b-2. It is incremental. The official CRAN and Bioconductor 3.23 indices supplied package versions, licenses and checksums. Downloaded bytes were verified against the index before SHA-256 was recorded. The sequence respects the dependency graph and excludes optional suggestions. Database licenses are reviewed separately before use.

```sh
bash scripts/env_task.sh r-index 2 2 5 1 Rscript --vanilla scripts/plan_r_binaries.R
bash scripts/env_task.sh r-archives 3 4 9 2 python3 -B scripts/r_archives.py
bash scripts/env_task.sh r-apply 5 0 9 2 Rscript --vanilla scripts/install_r_archives.R
make doctor-r
```

Rerunning the planner after installation selects the remaining packages. Preserve the external plan for a retry. The downloader resumes from verified archives and the installer checks package versions again. Results are recorded in Rarchives/results.json on the external volume.

## Native analysis prefixes

From the root run `bash scripts/install_native.sh`. The external control prefix supplies Python and PyYAML. Conda uses the full channel indices from the external cache and releases the resource lock after each group. Each group uses only conda-forge and bioconda. When the solver reports irreconcilable constraints the runner splits that group and retains every original request. An isolated failure remains recorded. Rerun one group by supplying only its name. The runner reuses existing verified prefixes and refuses unexpected versions or architectures. Package records are checked separately from the executable probes in doctor. Linux locks are preserved for the Linux target.

## External Python profiles

Use `bash scripts/install_python.sh` or supply selected names such as `bash scripts/install_python.sh matchms mass`. Each group uses the external Python 3.12 interpreter and a separate prefix. The resolver records a hashed input lock per group, then checks the installed dependency graph. Only groups that finish successfully are eligible for their individual import probes. The optional matchms bridge is used for SpectriPy. Import failures remain failures. Missing wheels or incompatible pinned upstreams require separate resolution and must remain listed.

The first mass profile conflicted because pyOpenMS 3.6.0 needs NumPy 2 or later while MS2Query 1.5.4 pulls a matchms release requiring NumPy below 1.25. The updated profiles separate mass and ms2. MS2Query uses the external Python 3.11 prefix. infercnvpy 0.7.0 uses Python 3.13 from the native read-qc prefix in its own copy-number virtual environment. Composition and STAGATE select the external native-variation Python 3.10 interpreter. These are installation targets. Only successful resolution, installation and direct probes establish availability.

The remaining native packages are grouped in native-supplement.yml. Use `bash scripts/install_native.sh extra-jags extra-x11 extra-qc extra-single extra-reads extra-phylogeny extra-report extra-vep extra-picrust extra-cellbender`. This stores each group's resolution outcome under extra-osx-arm64.json. The X11 packages here are libraries in their own prefix. The installer must not install XQuartz, change the system search path or run a display server. Loading the package is verified separately.
