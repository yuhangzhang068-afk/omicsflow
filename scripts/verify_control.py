"""Check the installed build, architecture and channel for every control package."""
import json
import os
from pathlib import Path
import re
from urllib.parse import urlparse
import yaml


def compare(locked,records):
    found={}
    for row in records:
        url=urlparse(row['url'])
        if url.scheme!='https' or url.netloc!='conda.anaconda.org' or not re.fullmatch('[0-9a-f]{64}',row['sha256']):
            raise ValueError('Unverified source for '+row['name'])
        _,channel,subdir,filename=url.path.split('/')
        if subdir!=row['subdir'] or not filename.startswith(row['name']+'-'+row['version']+'-'+row['build']+'.'):
            raise ValueError('Build identity mismatch for '+row['name'])
        k=f"{channel}/{subdir}::{row['name']}=={row['version']}={row['build']}"
        if k in found:
            raise ValueError('Duplicate build '+k)
        found[k]={'url':row['url'],'sha256':row['sha256']}
    if set(locked)!=found.keys() or len(locked)!=len(found):
        raise ValueError(sorted(set(locked)^found.keys()))
    return dict(sorted(found.items()))


if __name__=='__main__':
    root=Path(os.environ['OMICSFLOW_CONTROL'])
    data=yaml.safe_load(Path('environments/control-osx-arm64.yml').read_text())
    records=[json.loads(p.read_text()) for p in (root/'conda-meta').glob('*.json')]
    builds=compare(data['dependencies'],records)
    Path('environments/control-osx-arm64.artifacts.json').write_text(json.dumps(builds,indent=2)+'\n')
    print('Verified',len(builds),'control builds')
