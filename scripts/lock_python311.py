"""Record the additional interpreter used by the MS2Query profile."""
import json
import os
from pathlib import Path
from scripts.native_envs import snapshot

if __name__=='__main__':
    prefix=Path(os.environ['CONDA_ENVS_PATH'])/'python311'
    if not (prefix/'conda-meta/history').is_file():
        raise SystemExit('Python 3.11 transaction incomplete')
    data=snapshot(prefix,['python=3.11'])
    Path('environments/python311-osx-arm64.artifacts.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Python 3.11 builds verified',len(data))
