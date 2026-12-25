"""Execute in the approved APFS bundle. Never create a missing mount point."""
from pathlib import Path
import os
import plistlib
import subprocess
import sys

# Set OMICS_VOLUME (mount point) and OMICS_BUNDLE (sparsebundle image path) for your machine.
VOLUME=Path(os.environ.get('OMICS_VOLUME','/mnt/omics-volume'))
BUNDLE=os.environ.get('OMICS_BUNDLE','/mnt/omics-bundle/OmicsEnv.sparsebundle')


def verified_root(info,mounted):
    images=info.get('images',[])
    if not mounted or not any(i.get('image-path')==BUNDLE and any(
            e.get('mount-point')==str(VOLUME) for e in i.get('system-entities',[])) for i in images):
        raise RuntimeError('OmicsEnv sparsebundle not mounted. Installation disabled.')
    return VOLUME/'omicsflow'


def prepare():
    info=plistlib.loads(subprocess.check_output(['/usr/bin/hdiutil','info','-plist']))
    root=verified_root(info,os.path.ismount(VOLUME))
    if root.is_symlink():
        raise RuntimeError('Unexpected storage root symlink')
    device=VOLUME.stat().st_dev
    cache=Path(__file__).resolve().parents[1]/'.cache'
    if cache.resolve()!=root/'repo-dot-cache':
        raise RuntimeError('Repository .cache must point to the external repo-dot-cache')
    directories={
        'OMICSFLOW_ROOT':'.', 'OMICSFLOW_R_LIB':'Rlibrary','CONDA_PKGS_DIRS':'conda/pkgs',
        'CONDA_ENVS_PATH':'conda/envs','MAMBA_ROOT_PREFIX':'mamba','NXF_HOME':'nextflow/home',
        'NXF_WORK':'nextflow/work','NXF_ASSETS':'nextflow/assets','NXF_TEMP':'tmp',
        'TMPDIR':'tmp','TEMP':'tmp','TMP':'tmp','PIP_CACHE_DIR':'cache/pip',
        'XDG_CACHE_HOME':'cache','UV_CACHE_DIR':'cache/uv','RENV_PATHS_ROOT':'cache/renv',
        'R_USER_CACHE_DIR':'cache/R','R_BIOC_CACHE':'cache/bioc','R_LIBS':'Rlibrary',
        'PYTHONPYCACHEPREFIX':'cache/pyc','GRADLE_USER_HOME':'cache/gradle','MPLCONFIGDIR':'cache/mpl',
        'SNAKEMAKE_OUTPUT_CACHE':'cache/snakemake','CONDA_BLD_PATH':'conda/build',
        'OMICSFLOW_WORK':'work','OMICSFLOW_CACHE':'repo-dot-cache'}
    for key,rel in directories.items():
        directory=root/rel
        if directory.resolve()!=directory:
            raise RuntimeError(f'Redirected directory {directory}')
        directory.mkdir(parents=True,exist_ok=True)
        if directory.stat().st_dev!=device:
            raise RuntimeError(f'Unexpected filesystem {directory}')
        os.environ[key]=str(directory)
    control=root/'conda/envs/control'
    os.environ.update(OMICSFLOW_CONTROL=str(control),NXF_ANSI_LOG='false',
                      NXF_DISABLE_CHECK_LATEST='true',CONDA_REGISTER_ENVS='false')
    if (control/'bin/nextflow').is_file():
        os.environ.update(PATH=str(control/'bin')+':'+os.environ['PATH'],NXF_JAVA_HOME=str(control/'lib/jvm'),
                          NEXTFLOW=str(control/'bin/nextflow'))
    os.environ.pop('JAVA_HOME',None)
    # R's macOS launcher reads R_LD_LIBRARY_PATH before starting the process.
    envs=root/'conda/envs'
    libs=[envs/('native-extra-'+name)/'lib' for name in ('jags','x11')]
    if all(lib.is_dir() for lib in libs):
        os.environ['OMICSFLOW_R_LD_PATH']='/Library/Frameworks/R.framework/Resources/lib:'+':'.join(map(str,libs))
    bridge=root/'python/matchms/bin/python'
    if bridge.is_file():
        os.environ['RETICULATE_PYTHON']=str(bridge)
    return root


if __name__=='__main__':
    root=prepare()
    if len(sys.argv)<2:
        raise SystemExit('Specify a command')
    if Path(sys.argv[1]).name=='Rscript' and 'OMICSFLOW_R_LD_PATH' in os.environ:
        os.environ['R_LD_LIBRARY_PATH']=os.environ['OMICSFLOW_R_LD_PATH']
    profile=Path(__file__).with_name('host_guard.sb').resolve()
    guard='/usr/bin/sandbox-exec'
    canary=root/'tmp'/'host-guard-probe'
    user_r=(Path.home()/'Library/R').resolve()
    os.execv(guard,[guard,'-D',f'USER_R={user_r}','-D',f'CANARY={canary}',
                    '-f',str(profile),*sys.argv[1:]])
